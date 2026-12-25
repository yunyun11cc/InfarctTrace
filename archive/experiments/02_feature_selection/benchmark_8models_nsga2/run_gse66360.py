"""在人类急性心梗队列 GSE66360 (n=99, 49 MI vs 50 Control) 上运行 8 模型统一筛选与 CUDA 加速。

协议口径（与 benchmark_hdlss_n100/GSE66360 同源、100% 折内零泄露）：
- 数据集：datasets/hdlss_benchmarks/GSE66360/processed/expression_matrix.tsv.gz (20,848 人类基因 × 99 样本)；
- 交叉验证：5 折 × 10 次重复分层交叉验证（共 50 折，`SEED = 66360`，每折训练 79–80 / 测试 19–20）；
- 折内预处理：严格基于 train_idx 选取方差 Top-4,000 无监督 HVG，并按训练集均值与标准差做 Z-score 标准化；
- 统一外层评估器：固定 L2 逻辑回归（`C = 1.0`，`class_weight='balanced'`）；
- CUDA 加速：`PR2026 EFS-IA`（GPU 批量留一核打分）与 `AG-NSGA-II`（GPU 相关矩阵 + 批量牛顿法 L2 内部 CV）在 RTX 3080 CUDA 上执行，
  其余 6 个 scikit-learn/SciPy 模型在 CPU 多进程并行执行；
- 最终基因导出：50 折跨折入选概率投票（pi_j = count_j / 50）导出单模型 Top-8 与 8 模型跨方法共识表。
"""

import argparse
from importlib import import_module
import json
from pathlib import Path
import sys
import time

from joblib import Parallel, delayed, parallel_config
import numpy as np
import pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold
import torch

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_bench_eval = import_module('archive.experiments.02_feature_selection.benchmark_4x50.evaluate')
_bench_sel = import_module('archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors')
_go_cfg = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.config')
_go_mod = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.gotabpfn')
_mefs_cfg = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.config')

_cfg = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.config')
_cuda = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.cuda_accel')
_viz = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.visualize')

_binary_classification_metrics = _bench_eval._binary_classification_metrics
evaluate_unified_l2_logistic = _bench_eval.evaluate_unified_l2_logistic
SELECTOR_DISPATCH = _bench_sel.SELECTOR_DISPATCH

GSE66360_DATA_DIR = ROOT / 'datasets' / 'hdlss_benchmarks' / 'GSE66360' / 'processed'
DEFAULT_GSE66360_OUT = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'benchmark_8models_nsga2_gse66360'

GSE66360_FOLDS = 5
GSE66360_REPEATS = 10
GSE66360_SEED = 66360
GSE66360_HVG_TOP_N = 4000
GSE66360_TOP_K = 8


def load_gse66360() -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """读取 GSE66360 预处理后的人类基因表达矩阵（99 样本 × 20,848 基因符号）。"""
    samples = pd.read_csv(GSE66360_DATA_DIR / 'samples.csv')
    expr = pd.read_csv(GSE66360_DATA_DIR / 'expression_matrix.tsv.gz', sep='\t', index_col=0)
    expr = expr.loc[:, samples['gsm'].tolist()]
    x_full = np.ascontiguousarray(expr.to_numpy(dtype=np.float64).T)
    y_full = samples['label'].to_numpy(dtype=int)
    gene_symbols = expr.index.to_numpy(dtype=str)
    sample_ids = samples['gsm'].astype(str).tolist()
    return x_full, y_full, gene_symbols, sample_ids


def in_fold_preprocess_gse66360(
    x_full: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    *,
    hvg_top_n: int = GSE66360_HVG_TOP_N,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """严格折内无监督 Top-4,000 HVG + 折内 Z-score 标准化（测试折仅做前向变换）。"""
    x_tr_raw = x_full[train_idx]
    x_te_raw = x_full[test_idx]

    variances = np.var(x_tr_raw, axis=0, ddof=1)
    n_keep = min(int(hvg_top_n), x_tr_raw.shape[1])
    order = np.lexsort((np.arange(variances.size), -variances))[:n_keep]
    hvg_global = np.sort(order).astype(np.int64)

    x_tr_sub = x_tr_raw[:, hvg_global]
    x_te_sub = x_te_raw[:, hvg_global]

    mean = x_tr_sub.mean(axis=0, keepdims=True)
    std = x_tr_sub.std(axis=0, ddof=0, keepdims=True)
    safe_std = np.where(std > 1e-8, std, 1.0)

    x_tr_std = np.ascontiguousarray((x_tr_sub - mean) / safe_std, dtype=np.float64)
    x_te_std = np.ascontiguousarray((x_te_sub - mean) / safe_std, dtype=np.float64)
    return x_tr_std, x_te_std, hvg_global


def _run_cpu_6models_single_fold(
    split_id: int,
    x_full: np.ndarray,
    y_full: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
) -> dict:
    """在 CPU 并行 worker 上执行 5 大基线 + GOTabPFN Top-8 (Loading)。"""
    fold_seed = GSE66360_SEED + split_id * 1009
    repeat_id = (split_id - 1) // GSE66360_FOLDS + 1
    fold_in_repeat = (split_id - 1) % GSE66360_FOLDS + 1

    x_train, x_test, hvg_global = in_fold_preprocess_gse66360(x_full, train_idx, test_idx)
    y_train = y_full[train_idx]
    y_test = y_full[test_idx]

    selected_by_method: dict[str, np.ndarray] = {}
    metrics_rows: list[dict] = []

    for method in _cfg.BASELINE_5_METHODS:
        t0 = time.perf_counter()
        res = SELECTOR_DISPATCH[method](x_train, y_train, x_test, seed=fold_seed)
        elapsed = float(time.perf_counter() - t0)
        top_local = res.local_top_indices
        probs, preds = evaluate_unified_l2_logistic(
            x_train[:, top_local],
            y_train,
            x_test[:, top_local],
            c_value=_cfg.EVAL_LOGISTIC_C,
            seed=fold_seed,
        )
        m = _binary_classification_metrics(y_test, probs, preds)
        selected_by_method[method] = hvg_global[top_local].astype(np.int32)
        metrics_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Method': method,
                'Selected_K': int(top_local.size),
                'Fold_Time_Sec': elapsed,
                'Device': 'cpu',
                **m,
            }
        )

    # GOTabPFN Top-8 (Loading)：使用 benchmark_hdlss_n100 的 k=3, min_cluster_size=6
    t0 = time.perf_counter()
    golr = _go_mod.fit_golr(
        x_train,
        k=3,
        min_cluster_size=6,
        direction_select=_go_cfg.GOLR_DIRECTION_SELECT,
        refine_passes=_go_cfg.GOLR_REFINE_PASSES,
        seed=fold_seed,
    )
    nsc_model, z_train = _go_mod.fit_nsc_psp(
        x_train,
        golr.pi_star,
        golr.deltas,
        tau=_go_cfg.NSC_TAU,
        m_rule=_go_cfg.NSC_M_RULE,
        m_min=_go_cfg.NSC_M_MIN,
        m_max=_go_cfg.NSC_M_MAX,
        bypass_if_m_leq=_go_cfg.NSC_BYPASS_M_LEQ,
        segmentation=_go_cfg.NSC_SEGMENTATION,
        l_min=_go_cfg.NSC_L_MIN,
    )
    inv = _go_mod.invert_top_k_genes(
        x_train,
        y_train,
        z_train,
        nsc_model,
        top_k=GSE66360_TOP_K,
        c_value=_cfg.EVAL_LOGISTIC_C,
        seed=fold_seed,
    )
    elapsed_go = float(time.perf_counter() - t0)
    top_go = inv.loading_local_indices
    probs_go, preds_go = evaluate_unified_l2_logistic(
        x_train[:, top_go],
        y_train,
        x_test[:, top_go],
        c_value=_cfg.EVAL_LOGISTIC_C,
        seed=fold_seed,
    )
    m_go = _binary_classification_metrics(y_test, probs_go, preds_go)
    selected_by_method['GOTabPFN_Top8_Loading'] = hvg_global[top_go].astype(np.int32)
    metrics_rows.append(
        {
            'Split': int(split_id),
            'Repeat': int(repeat_id),
            'Fold': int(fold_in_repeat),
            'Method': 'GOTabPFN_Top8_Loading',
            'Selected_K': int(top_go.size),
            'Fold_Time_Sec': elapsed_go,
            'Device': 'cpu',
            **m_go,
        }
    )

    return {
        'split_id': int(split_id),
        'selected_by_method': selected_by_method,
        'metrics_rows': metrics_rows,
    }


def _fmt_mean_sd(mean_val: float, sd_val: float) -> str:
    return f'{mean_val:.3f} ± {sd_val:.3f}'


def _write_gse66360_summary(
    report_path: Path,
    *,
    perf_df: pd.DataFrame,
    top8_df: pd.DataFrame,
    consensus_df: pd.DataFrame,
    metadata: dict,
) -> None:
    lines: list[str] = []
    lines.append('# 8 种特征选择模型在人类急性心梗队列 GSE66360 上的统一基因筛选与共识报告（CUDA 加速）\n')
    lines.append('## 1. 数据集与实验协议\n')
    lines.append('- **队列**：`GSE66360`（GPL570 芯片，人类循环内皮细胞，**$n=99$**：49 例急性心肌梗死 MI vs 50 例健康对照 Control，20,848 个唯一人类基因符号）。')
    lines.append(
        f"- **零泄露交叉验证**：{GSE66360_FOLDS} 折 × {metadata['protocol']['cv_repeats']} 次重复分层交叉验证（共 **{metadata['protocol']['total_splits']} 折**，`SEED = {GSE66360_SEED}`），每折训练集严格独立执行无监督 Top-{GSE66360_HVG_TOP_N} HVG 与 Z-score 标准化，外层统一固定 L2 逻辑回归（`C = 1.0`，`class_weight='balanced'`）评估。"
    )
    lines.append(
        f"- **CUDA 加速执行**：GPU 设备 `{metadata['cuda_device']}`；`PR2026 EFS-IA`（GPU 批量留一核打分）与 `AG-NSGA-II`（GPU 相关矩阵 + 批量牛顿法内部 CV）运行于 CUDA，其余 6 模型运行于 CPU 多进程（`jobs={metadata['jobs']}`）；总挂钟耗时 **{metadata['elapsed_wall_seconds']:.1f} s**。\n"
    )

    lines.append('## 2. 8 种特征选择模型分类性能横向对比\n')
    lines.append('| 模型 | 计算设备 | 折数 | 平均基因数 | Accuracy (Mean ± SD) | AUROC (Mean ± SD) | AUPRC (Mean ± SD) | Macro-F1 (Mean ± SD) | 单折耗时 (s) |')
    lines.append('| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |')
    for _, row in perf_df.iterrows():
        k_str = f"{row['Mean_Selected_K']:.2f} ± {row['Selected_K_SD']:.2f}"
        lines.append(
            f"| {row['Method_Label']} | `{row['Device']}` | {int(row['N_Folds'])} | {k_str} | "
            f"{row['Accuracy_Mean_SD']} | {row['AUROC_Mean_SD']} | {row['AUPRC_Mean_SD']} | {row['Macro_F1_Mean_SD']} | {row['Fold_Time_Sec_Mean_SD']} |"
        )
    lines.append('')

    lines.append('## 3. 8 模型跨方法共识核心靶点基因（GSE66360 人类急性心梗）\n')
    lines.append('### 核心共识 Top-8 基因候选表\n')
    lines.append('| 共识排名 | 人类基因符号 | Top-8 共识模型数 | 8 模型平均 $\\hat{\\pi}_j$ | 入选 Top-8 的模型列表 |')
    lines.append('| ---: | --- | ---: | ---: | --- |')
    for _, r in consensus_df.head(8).iterrows():
        lines.append(
            f"| {int(r['Consensus_Rank'])} | **{r['Gene_Symbol']}** | {int(r['N_Models_In_Top8'])}/8 | {r['Mean_Selection_Prob']:.4f} | {r['Models_In_Top8'] or '—'} |"
        )
    lines.append('')

    lines.append('### 扩展备查 Top-15 跨模型共识基因表\n')
    lines.append('| 排名 | 人类基因符号 | Top-8 数 | Mean $\\hat{\\pi}_j$ | LASSO | EN | RF | SVM-RFE | Graph-EN | EFS-IA | GOTabPFN | AG-NSGA-II |')
    lines.append('| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |')
    for _, r in consensus_df.head(15).iterrows():
        lines.append(
            f"| {int(r['Consensus_Rank'])} | **{r['Gene_Symbol']}** | {int(r['N_Models_In_Top8'])}/8 | {r['Mean_Selection_Prob']:.3f} | "
            f"{r['Prob_LASSO']:.3f} | {r['Prob_ElasticNet']:.3f} | {r['Prob_RandomForest']:.3f} | {r['Prob_SVM_RFE']:.3f} | "
            f"{r['Prob_Graph_EN']:.3f} | {r['Prob_PR2026_EFS_IA']:.3f} | {r['Prob_GOTabPFN_Top8_Loading']:.3f} | {r['Prob_AG_NSGA_II']:.3f} |"
        )
    lines.append('')

    lines.append('## 4. 各模型 50 折跨折投票 Top-8 基因名单\n')
    for method in _cfg.ALL_8_METHODS:
        sub = top8_df.loc[top8_df['Method'].eq(method)]
        lines.append(f"### {_cfg.METHOD_LABELS[method]} (`{method}`)\n")
        lines.append('| 排名 | 人类基因符号 | 入选次数 | 入选概率 ($\\hat{\\pi}_j$) |')
        lines.append('| ---: | --- | ---: | ---: |')
        for _, r in sub.iterrows():
            lines.append(
                f"| {int(r['Rank'])} | **{r['Gene_Symbol']}** | {int(r['Selected_Count'])}/{int(r['Total_Folds'])} | {r['Selection_Prob']:.4f} |"
            )
        lines.append('')

    lines.append('## 5. 复现命令\n')
    lines.append('```bash')
    lines.append('uv run --locked python archive/experiments/02_feature_selection/benchmark_8models_nsga2/run_gse66360.py --repeats 10 --jobs 12 --device cuda')
    lines.append('```\n')
    report_path.write_text('\n'.join(lines), encoding='utf-8')


def run_gse66360_benchmark(
    output_dir: Path,
    *,
    repeats: int = GSE66360_REPEATS,
    jobs: int = 12,
    preferred_device: str = 'cuda',
) -> dict:
    t_start = time.perf_counter()
    tables_dir = output_dir / 'tables'
    reports_dir = output_dir / 'reports'
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    dev = _cuda.resolve_torch_device(preferred_device)
    dev_name = torch.cuda.get_device_name(0) if dev.type == 'cuda' else 'CPU'
    print(f'[GSE66360] Torch device: {dev} ({dev_name})', flush=True)

    x_full, y_full, gene_symbols, _sample_ids = load_gse66360()
    rskf = RepeatedStratifiedKFold(
        n_splits=GSE66360_FOLDS,
        n_repeats=int(repeats),
        random_state=GSE66360_SEED,
    )
    splits = [(np.asarray(tr, dtype=int), np.asarray(te, dtype=int)) for tr, te in rskf.split(x_full, y_full)]
    total_splits = len(splits)

    selections_per_method: dict[str, list[np.ndarray | None]] = {m: [None] * total_splits for m in _cfg.ALL_8_METHODS}
    all_metric_rows: list[dict] = []
    ag_fold_rows: list[dict] = []

    # Phase 1: CUDA 加速运行 PR2026 EFS-IA 与 AG-NSGA-II（单进程独占 GPU 避免显存争抢）
    t_gpu0 = time.perf_counter()
    print(f'[GSE66360] Phase 1 (CUDA): Running PR2026 EFS-IA & AG-NSGA-II on {total_splits} folds...', flush=True)
    for split_id, (tr_idx, te_idx) in enumerate(splits, start=1):
        fold_seed = GSE66360_SEED + split_id * 1009
        repeat_id = (split_id - 1) // GSE66360_FOLDS + 1
        fold_in_repeat = (split_id - 1) % GSE66360_FOLDS + 1

        x_train, x_test, hvg_global = in_fold_preprocess_gse66360(x_full, tr_idx, te_idx)
        y_train = y_full[tr_idx]
        y_test = y_full[te_idx]

        # 1a. PR2026 EFS-IA (CUDA)
        top_ia, sec_ia = _cuda.run_efs_ia_cuda(
            x_train,
            y_train,
            top_k=GSE66360_TOP_K,
            seed=fold_seed,
            device=dev,
        )
        probs_ia, preds_ia = evaluate_unified_l2_logistic(
            x_train[:, top_ia], y_train, x_test[:, top_ia], c_value=_cfg.EVAL_LOGISTIC_C, seed=fold_seed
        )
        m_ia = _binary_classification_metrics(y_test, probs_ia, preds_ia)
        selections_per_method['PR2026_EFS_IA'][split_id - 1] = hvg_global[top_ia].astype(np.int32)
        all_metric_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Method': 'PR2026_EFS_IA',
                'Selected_K': int(top_ia.size),
                'Fold_Time_Sec': float(sec_ia),
                'Device': dev.type,
                **m_ia,
            }
        )

        # 1b. AG-NSGA-II (CUDA)
        ag_res = _cuda.select_ag_nsga2_cuda(
            x_train,
            y_train,
            seed=fold_seed,
            device=dev,
        )
        top_ag = ag_res.local_selected_indices
        probs_ag, preds_ag = evaluate_unified_l2_logistic(
            x_train[:, top_ag], y_train, x_test[:, top_ag], c_value=_cfg.EVAL_LOGISTIC_C, seed=fold_seed
        )
        m_ag = _binary_classification_metrics(y_test, probs_ag, preds_ag)
        global_ag = hvg_global[top_ag].astype(np.int32)
        selections_per_method['AG_NSGA_II'][split_id - 1] = global_ag
        all_metric_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Method': 'AG_NSGA_II',
                'Selected_K': int(ag_res.selected_k),
                'Fold_Time_Sec': float(ag_res.total_time_sec),
                'Device': dev.type,
                **m_ag,
            }
        )
        ag_fold_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Selected_K': int(ag_res.selected_k),
                'Pareto_Front_Size': int(ag_res.pareto_front_size),
                'Inner_CV_Loss': float(ag_res.best_inner_cv_error),
                'Inner_CV_Acc': float(ag_res.best_inner_cv_acc),
                'Inner_CV_AUROC': float(ag_res.best_inner_cv_auroc),
                'Unique_Evals': int(ag_res.n_unique_evals),
                'AG_Time_Sec': float(ag_res.ag_time_sec),
                'NSGA2_Time_Sec': float(ag_res.nsga2_time_sec),
                'Total_Fold_Time_Sec': float(ag_res.total_time_sec),
                'Selected_Gene_Symbols': ','.join(str(gene_symbols[g]) for g in global_ag),
                **m_ag,
            }
        )

        if split_id % 10 == 0 or split_id == total_splits:
            print(
                f'  CUDA Phase: {split_id}/{total_splits} folds done ({time.perf_counter() - t_gpu0:.1f}s)',
                flush=True,
            )

    # Phase 2: CPU 多进程运行其余 6 模型（5 基线 + GOTabPFN Top-8 Loading）
    t_cpu0 = time.perf_counter()
    print(f'[GSE66360] Phase 2 (CPU jobs={jobs}): Running 5 baselines & GOTabPFN Top-8 (Loading)...', flush=True)
    with parallel_config(backend='loky', inner_max_num_threads=1):
        with Parallel(n_jobs=int(jobs), return_as='generator_unordered') as parallel:
            tasks = (
                delayed(_run_cpu_6models_single_fold)(split_id, x_full, y_full, tr_idx, te_idx)
                for split_id, (tr_idx, te_idx) in enumerate(splits, start=1)
            )
            for done, res in enumerate(parallel(tasks), start=1):
                idx0 = res['split_id'] - 1
                for m, g_arr in res['selected_by_method'].items():
                    selections_per_method[m][idx0] = g_arr
                all_metric_rows.extend(res['metrics_rows'])
                if done % 10 == 0 or done == total_splits:
                    print(
                        f'  CPU Phase: {done}/{total_splits} folds done ({time.perf_counter() - t_cpu0:.1f}s)',
                        flush=True,
                    )

    # 写出 AG-NSGA-II 逐折表
    ag_fold_df = pd.DataFrame(ag_fold_rows).sort_values('Split').reset_index(drop=True)
    ag_fold_df.to_csv(tables_dir / 'cv_gse66360_ag_nsga2_fold_metrics.tsv', sep='\t', index=False, float_format='%.8f')

    metrics_df = pd.DataFrame(all_metric_rows)

    # 性能对比汇总表
    perf_rows = []
    for method in _cfg.ALL_8_METHODS:
        sub = metrics_df.loc[metrics_df['Method'].eq(method)]
        acc_m, acc_s = float(sub['Accuracy'].mean()), float(sub['Accuracy'].std(ddof=1))
        auc_m, auc_s = float(sub['AUROC'].mean()), float(sub['AUROC'].std(ddof=1))
        prc_m, prc_s = float(sub['AUPRC'].mean()), float(sub['AUPRC'].std(ddof=1))
        f1_m, f1_s = float(sub['Macro_F1'].mean()), float(sub['Macro_F1'].std(ddof=1))
        k_m, k_s = float(sub['Selected_K'].mean()), float(sub['Selected_K'].std(ddof=1)) if len(sub) > 1 else 0.0
        t_m, t_s = float(sub['Fold_Time_Sec'].mean()), float(sub['Fold_Time_Sec'].std(ddof=1)) if len(sub) > 1 else 0.0
        dev_str = str(sub['Device'].iloc[0])

        perf_rows.append(
            {
                'Method': method,
                'Method_Label': _cfg.METHOD_LABELS[method],
                'Device': dev_str,
                'N_Folds': int(len(sub)),
                'Mean_Selected_K': k_m,
                'Selected_K_SD': k_s,
                'Accuracy_Mean_SD': _fmt_mean_sd(acc_m, acc_s),
                'AUROC_Mean_SD': _fmt_mean_sd(auc_m, auc_s),
                'AUPRC_Mean_SD': _fmt_mean_sd(prc_m, prc_s),
                'Macro_F1_Mean_SD': _fmt_mean_sd(f1_m, f1_s),
                'Fold_Time_Sec_Mean_SD': _fmt_mean_sd(t_m, t_s),
                'Accuracy_Mean': acc_m,
                'Accuracy_SD': acc_s,
                'AUROC_Mean': auc_m,
                'AUROC_SD': auc_s,
                'AUPRC_Mean': prc_m,
                'AUPRC_SD': prc_s,
                'Macro_F1_Mean': f1_m,
                'Macro_F1_SD': f1_s,
                'Fold_Time_Sec_Mean': t_m,
                'Fold_Time_Sec_SD': t_s,
            }
        )
    perf_df = pd.DataFrame(perf_rows)
    perf_df.to_csv(tables_dir / 'comparison_8models_performance.tsv', sep='\t', index=False, float_format='%.6f')

    # 单模型 Top-8 与 8 模型共识汇总
    n_genes = gene_symbols.size
    counts_by_method: dict[str, np.ndarray] = {}
    probs_by_method: dict[str, np.ndarray] = {}
    top8_sets_by_method: dict[str, set[int]] = {}
    top8_rows: list[dict] = []

    gene_syms_list = [str(s) for s in gene_symbols]
    for method in _cfg.ALL_8_METHODS:
        cnt = np.zeros(n_genes, dtype=np.int32)
        for fg in selections_per_method[method]:
            assert fg is not None
            cnt[np.unique(fg)] += 1
        prob = cnt.astype(np.float64) / float(total_splits)
        counts_by_method[method] = cnt
        probs_by_method[method] = prob

        nonzero_idx = np.flatnonzero(cnt > 0)
        ordered = sorted(nonzero_idx.tolist(), key=lambda g: (-int(cnt[g]), gene_syms_list[g]))
        top8_idx = ordered[:GSE66360_TOP_K]
        top8_sets_by_method[method] = set(top8_idx)
        for rank_i, g in enumerate(top8_idx, start=1):
            top8_rows.append(
                {
                    'Method': method,
                    'Method_Label': _cfg.METHOD_LABELS[method],
                    'Rank': int(rank_i),
                    'Gene_ID': gene_syms_list[g],
                    'Gene_Symbol': gene_syms_list[g],
                    'Selected_Count': int(cnt[g]),
                    'Total_Folds': int(total_splits),
                    'Selection_Prob': float(prob[g]),
                }
            )
    top8_df = pd.DataFrame(top8_rows)
    top8_df.to_csv(tables_dir / 'final_genes_per_model_top8.tsv', sep='\t', index=False, float_format='%.6f')

    any_sel = np.zeros(n_genes, dtype=bool)
    for m in _cfg.ALL_8_METHODS:
        any_sel |= counts_by_method[m] > 0
    cand_genes = np.flatnonzero(any_sel)

    consensus_rows: list[dict] = []
    for g in cand_genes:
        models_in_top8 = [m for m in _cfg.ALL_8_METHODS if int(g) in top8_sets_by_method[m]]
        probs_vec = [float(probs_by_method[m][g]) for m in _cfg.ALL_8_METHODS]
        n_ever = sum(1 for m in _cfg.ALL_8_METHODS if counts_by_method[m][g] > 0)
        row = {
            'Gene_ID': gene_syms_list[g],
            'Gene_Symbol': gene_syms_list[g],
            'N_Models_In_Top8': int(len(models_in_top8)),
            'Models_In_Top8': ', '.join(_cfg.METHOD_LABELS[m] for m in models_in_top8),
            'Mean_Selection_Prob': float(np.mean(probs_vec)),
            'Max_Selection_Prob': float(np.max(probs_vec)),
            'N_Models_Ever_Selected': int(n_ever),
        }
        for m in _cfg.ALL_8_METHODS:
            row[f'Prob_{m}'] = float(probs_by_method[m][g])
        for m in _cfg.ALL_8_METHODS:
            row[f'Count_{m}'] = int(counts_by_method[m][g])
        consensus_rows.append(row)

    consensus_df = pd.DataFrame(consensus_rows).sort_values(
        by=['N_Models_In_Top8', 'Mean_Selection_Prob', 'Max_Selection_Prob', 'Gene_Symbol'],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)
    consensus_df.insert(0, 'Consensus_Rank', np.arange(1, len(consensus_df) + 1, dtype=int))
    consensus_df.to_csv(tables_dir / 'final_genes_8models_consensus.tsv', sep='\t', index=False, float_format='%.6f')

    elapsed_wall = float(time.perf_counter() - t_start)
    metadata = {
        'experiment': 'benchmark_8models_nsga2_gse66360_cuda',
        'dataset': 'GSE66360 (n=99, 49 MI vs 50 Control, 20,848 human genes)',
        'cuda_device': f'{dev} ({dev_name})',
        'elapsed_wall_seconds': round(elapsed_wall, 3),
        'jobs': int(jobs),
        'protocol': {
            'cv_folds': GSE66360_FOLDS,
            'cv_repeats': int(repeats),
            'total_splits': total_splits,
            'hvg_top_n': GSE66360_HVG_TOP_N,
            'seed': GSE66360_SEED,
            'top_k': GSE66360_TOP_K,
        },
        'consensus_top8_symbols': consensus_df.head(8)['Gene_Symbol'].tolist(),
        'consensus_top15_symbols': consensus_df.head(15)['Gene_Symbol'].tolist(),
    }
    (reports_dir / 'run_metadata.json').write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + '\n', encoding='utf-8'
    )
    _write_gse66360_summary(
        reports_dir / 'summary.md',
        perf_df=perf_df,
        top8_df=top8_df,
        consensus_df=consensus_df,
        metadata=metadata,
    )
    _viz.generate_all_figures(output_dir, cv_label=f'{GSE66360_FOLDS}×{repeats} CV')
    print(f'[GSE66360] All done in {elapsed_wall:.1f}s -> {output_dir}', flush=True)
    return metadata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='Run 8-model feature selection & consensus export on GSE66360 with CUDA.')
    parser.add_argument('--repeats', type=int, default=GSE66360_REPEATS)
    parser.add_argument('--jobs', type=int, default=12)
    parser.add_argument('--device', choices=('cuda', 'cpu'), default='cuda')
    parser.add_argument('--output-dir', type=Path, default=DEFAULT_GSE66360_OUT)
    return parser.parse_args()


if __name__ == '__main__':
    args = parse_args()
    run_gse66360_benchmark(
        args.output_dir.resolve(),
        repeats=args.repeats,
        jobs=args.jobs,
        preferred_device=args.device,
    )
