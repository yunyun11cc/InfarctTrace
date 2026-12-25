"""8 模型 4×50 零泄露统一基因筛选、既有 7 模型逐折基因回放核验与跨方法共识导出引擎。"""

from importlib import import_module
import json
from pathlib import Path
import time

from joblib import Parallel, delayed, parallel_config
import numpy as np
import pandas as pd
import scipy
import sklearn

_bench_eval = import_module('archive.experiments.02_feature_selection.benchmark_4x50.evaluate')
_bench_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
_bench_sel = import_module('archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors')

_mefs_cfg = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.config')
_mefs_mod = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.mefs')

_go_cfg = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.config')
_go_mod = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.gotabpfn')

_binary_classification_metrics = _bench_eval._binary_classification_metrics
evaluate_unified_l2_logistic = _bench_eval.evaluate_unified_l2_logistic
load_raw_discovery_cohort = _bench_prep.load_raw_discovery_cohort
make_cv_splits = _bench_prep.make_cv_splits
prepare_fold_matrices = _bench_prep.prepare_fold_matrices
SELECTOR_DISPATCH = _bench_sel.SELECTOR_DISPATCH

from .ag_nsga2 import select_ag_nsga2
from .config import (
    AG_LINKAGE_METHOD,
    AG_N_CLUSTERS,
    ALL_8_METHODS,
    BASELINE_4X50_OUT,
    BASELINE_5_METHODS,
    EVAL_LOGISTIC_C,
    FOLDS,
    GOTABPFN_OUT,
    MEFS_OUT,
    METHOD_LABELS,
    METHOD_SOURCES,
    NSGA2_CROSSOVER_PROB,
    NSGA2_INNER_CV_FOLDS,
    NSGA2_INNER_CV_REPEATS,
    NSGA2_INNER_L2_C,
    NSGA2_MAX_GENES,
    NSGA2_MUTATION_PROB,
    NSGA2_N_GEN,
    NSGA2_POP_SIZE,
    SEED,
    STAGE1_OUT,
    TOP_K,
)


def load_gene_symbol_map(stage1_dir: Path = STAGE1_OUT) -> dict[str, str]:
    """从阶段 01 标准化注释表构建 Ensembl Gene ID -> 官方小鼠基因符号映射表。"""
    tables_dir = stage1_dir / 'tables'
    mapping: dict[str, str] = {}

    # 1. enrichment_gene_mapping.tsv 作为基础映射
    p_enrich = tables_dir / 'enrichment_gene_mapping.tsv'
    if p_enrich.exists():
        df_e = pd.read_csv(p_enrich, sep='\t')
        for gid, sym in zip(df_e['基因ID'], df_e['基因符号']):
            if pd.notna(gid) and pd.notna(sym) and str(sym).strip():
                mapping[str(gid).strip()] = str(sym).strip()

    # 2. timecourse_lrt.tsv.gz 补充映射
    p_lrt = tables_dir / 'timecourse_lrt.tsv.gz'
    if p_lrt.exists():
        df_l = pd.read_csv(p_lrt, sep='\t', usecols=['基因ID', '基因符号'])
        for gid, sym in zip(df_l['基因ID'], df_l['基因符号']):
            if pd.notna(gid) and pd.notna(sym) and str(sym).strip():
                mapping[str(gid).strip()] = str(sym).strip()

    # 3. d3_d7_screen_membership.tsv 覆盖确认
    p_mem = tables_dir / 'd3_d7_screen_membership.tsv'
    if p_mem.exists():
        df_m = pd.read_csv(p_mem, sep='\t', usecols=['Gene_ID', 'Gene_symbol'])
        for gid, sym in zip(df_m['Gene_ID'], df_m['Gene_symbol']):
            if pd.notna(gid) and pd.notna(sym) and str(sym).strip():
                mapping[str(gid).strip()] = str(sym).strip()

    return mapping


def _fmt_mean_sd(mean_val: float, sd_val: float) -> str:
    return f'{mean_val:.3f} ± {sd_val:.3f}'


def run_single_fold_all8(
    split_id: int,
    cohort,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
) -> dict:
    """单折端到端零泄露执行：AG-NSGA-II 新增计算 + 既有 7 模型逐折基因精确回放与评估。"""
    fold_data = prepare_fold_matrices(cohort, train_idx, test_idx)
    repeat_id = (split_id - 1) // FOLDS + 1
    fold_in_repeat = (split_id - 1) % FOLDS + 1

    selected_by_method: dict[str, np.ndarray] = {}
    metrics_by_method: dict[str, dict] = {}

    # 1. 既有 5 大基线模型（benchmark_4x50 精确同参数同种子回放）
    for method in BASELINE_5_METHODS:
        t0 = time.perf_counter()
        res = SELECTOR_DISPATCH[method](fold_data.x_train, fold_data.y_train, fold_data.x_test, seed=SEED)
        sel_sec = float(time.perf_counter() - t0)
        top_local = res.local_top_indices
        probs, preds = evaluate_unified_l2_logistic(
            fold_data.x_train[:, top_local],
            fold_data.y_train,
            fold_data.x_test[:, top_local],
            c_value=EVAL_LOGISTIC_C,
            seed=SEED,
        )
        m = _binary_classification_metrics(fold_data.y_test, probs, preds)
        selected_by_method[method] = fold_data.hvg_gene_indices[top_local].astype(np.int32)
        metrics_by_method[method] = {
            'Split': int(split_id),
            'Repeat': int(repeat_id),
            'Fold': int(fold_in_repeat),
            'Method': method,
            'Selected_K': int(top_local.size),
            'Fold_Time_Sec': sel_sec,
            **m,
        }

    # 2. PR2026 EFS-IA（仅运行共享前置层 + EFS-IA，跳过 RA/SA，100% 比特等价）
    prep_mefs = _mefs_mod.prepare_mefs_ensemble(
        fold_data.x_train,
        fold_data.y_train,
        preselect_top_n=_mefs_cfg.PRESELECT_TOP_N,
        n_hidden=_mefs_cfg.ELM_HIDDEN_L,
        n_projections=_mefs_cfg.ELM_INIT_M,
        m1=_mefs_cfg.CPSC_SELECT_M1,
        m2=_mefs_cfg.KERNEL_SELECT_M2,
        seed=_mefs_cfg.SEED,
    )
    out_ia = _mefs_mod._run_efs_ia(
        prep_mefs,
        fold_data.x_train,
        top_k=_mefs_cfg.TOP_K,
        subset_n=_mefs_cfg.EFS_IA_SUBSET_N,
        c_reg=_mefs_cfg.LSKELM_C,
    )
    top_ia = out_ia.local_top_indices
    probs_ia, preds_ia = evaluate_unified_l2_logistic(
        fold_data.x_train[:, top_ia],
        fold_data.y_train,
        fold_data.x_test[:, top_ia],
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )
    m_ia = _binary_classification_metrics(fold_data.y_test, probs_ia, preds_ia)
    selected_by_method['PR2026_EFS_IA'] = fold_data.hvg_gene_indices[top_ia].astype(np.int32)
    metrics_by_method['PR2026_EFS_IA'] = {
        'Split': int(split_id),
        'Repeat': int(repeat_id),
        'Fold': int(fold_in_repeat),
        'Method': 'PR2026_EFS_IA',
        'Selected_K': int(top_ia.size),
        'Fold_Time_Sec': float(prep_mefs.prep_elapsed_sec + out_ia.elapsed_sec),
        **m_ia,
    }

    # 3. GOTabPFN Top-8 (Loading)（仅运行 GO-LR + NSC-pSP + Loading 反推，无需跑 TabPFN，100% 比特等价）
    golr = _go_mod.fit_golr(
        fold_data.x_train,
        k=_go_cfg.GOLR_K,
        min_cluster_size=_go_cfg.GOLR_MIN_CLUSTER_SIZE,
        direction_select=_go_cfg.GOLR_DIRECTION_SELECT,
        refine_passes=_go_cfg.GOLR_REFINE_PASSES,
        seed=_go_cfg.TABPFN_SEED,
    )
    nsc_model, z_train = _go_mod.fit_nsc_psp(
        fold_data.x_train,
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
        fold_data.x_train,
        fold_data.y_train,
        z_train,
        nsc_model,
        top_k=_go_cfg.TOP_K,
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )
    top_go = inv.loading_local_indices
    probs_go, preds_go = evaluate_unified_l2_logistic(
        fold_data.x_train[:, top_go],
        fold_data.y_train,
        fold_data.x_test[:, top_go],
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )
    m_go = _binary_classification_metrics(fold_data.y_test, probs_go, preds_go)
    selected_by_method['GOTabPFN_Top8_Loading'] = fold_data.hvg_gene_indices[top_go].astype(np.int32)
    metrics_by_method['GOTabPFN_Top8_Loading'] = {
        'Split': int(split_id),
        'Repeat': int(repeat_id),
        'Fold': int(fold_in_repeat),
        'Method': 'GOTabPFN_Top8_Loading',
        'Selected_K': int(top_go.size),
        'Fold_Time_Sec': float(golr.elapsed_sec + nsc_model.elapsed_sec + inv.elapsed_sec),
        **m_go,
    }

    # 4. 新增模型：AG-NSGA-II（严格仅传入折内 x_train, y_train）
    ag_res = select_ag_nsga2(
        fold_data.x_train,
        fold_data.y_train,
        ag_n_clusters=AG_N_CLUSTERS,
        ag_linkage_method=AG_LINKAGE_METHOD,
        max_genes=NSGA2_MAX_GENES,
        pop_size=NSGA2_POP_SIZE,
        n_gen=NSGA2_N_GEN,
        crossover_prob=NSGA2_CROSSOVER_PROB,
        mutation_prob=NSGA2_MUTATION_PROB,
        inner_cv_folds=NSGA2_INNER_CV_FOLDS,
        inner_cv_repeats=NSGA2_INNER_CV_REPEATS,
        inner_l2_c=NSGA2_INNER_L2_C,
        seed=SEED,
    )
    top_ag = ag_res.local_selected_indices
    if not (1 <= top_ag.size <= NSGA2_MAX_GENES):
        raise RuntimeError(f'AG_NSGA_II 在第 {split_id} 折选中基因数越界：{top_ag.size}')

    probs_ag, preds_ag = evaluate_unified_l2_logistic(
        fold_data.x_train[:, top_ag],
        fold_data.y_train,
        fold_data.x_test[:, top_ag],
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )
    m_ag = _binary_classification_metrics(fold_data.y_test, probs_ag, preds_ag)
    global_ag = fold_data.hvg_gene_indices[top_ag].astype(np.int32)
    selected_by_method['AG_NSGA_II'] = global_ag

    ag_fold_row = {
        'Split': int(split_id),
        'Repeat': int(repeat_id),
        'Fold': int(fold_in_repeat),
        'Method': 'AG_NSGA_II',
        'Method_Label': METHOD_LABELS['AG_NSGA_II'],
        'N_Train': int(fold_data.y_train.size),
        'N_Test': int(fold_data.y_test.size),
        'Pos_Train': int(fold_data.y_train.sum()),
        'Pos_Test': int(fold_data.y_test.sum()),
        'D0_Train': int(fold_data.n_d0_train),
        'D0_Test': int(fold_data.n_d0_test),
        'HVG_Pool_Train': int(fold_data.hvg_gene_indices.size),
        'AG_Clusters_Actual': int(ag_res.ag_n_clusters_actual),
        'Selected_K': int(ag_res.selected_k),
        'Pareto_Front_Size': int(ag_res.pareto_front_size),
        'Inner_CV_Error': float(ag_res.best_inner_cv_error),
        'Inner_CV_Acc': float(ag_res.best_inner_cv_acc),
        'Inner_CV_AUROC': float(ag_res.best_inner_cv_auroc),
        'Unique_Evals': int(ag_res.n_unique_evals),
        'AG_Time_Sec': float(ag_res.ag_time_sec),
        'NSGA2_Time_Sec': float(ag_res.nsga2_time_sec),
        'Total_Fold_Time_Sec': float(ag_res.total_time_sec),
        'Accuracy': m_ag['Accuracy'],
        'AUROC': m_ag['AUROC'],
        'AUPRC': m_ag['AUPRC'],
        'Macro_F1': m_ag['Macro_F1'],
    }
    metrics_by_method['AG_NSGA_II'] = {
        'Split': int(split_id),
        'Repeat': int(repeat_id),
        'Fold': int(fold_in_repeat),
        'Method': 'AG_NSGA_II',
        'Selected_K': int(ag_res.selected_k),
        'Fold_Time_Sec': float(ag_res.total_time_sec),
        **m_ag,
    }

    return {
        'split_id': int(split_id),
        'selected_by_method': selected_by_method,
        'metrics_by_method': metrics_by_method,
        'ag_fold_row': ag_fold_row,
    }


def _load_saved_7model_fold_metrics() -> dict[str, pd.DataFrame]:
    """读取既有产物目录中已保存的 7 模型 200 折逐折指标（只读）。"""
    saved: dict[str, pd.DataFrame] = {}

    base_df = pd.read_csv(BASELINE_4X50_OUT / 'tables' / 'cv_4x50_fold_metrics.tsv', sep='\t')
    for m in BASELINE_5_METHODS:
        sub = base_df.loc[base_df['Method'].eq(m)].sort_values('Split').reset_index(drop=True)
        saved[m] = sub

    mefs_df = pd.read_csv(MEFS_OUT / 'tables' / 'cv_4x50_mefs_fold_metrics.tsv', sep='\t')
    saved['PR2026_EFS_IA'] = mefs_df.loc[mefs_df['Method'].eq('PR2026_EFS_IA')].sort_values('Split').reset_index(drop=True)

    go_df = pd.read_csv(GOTABPFN_OUT / 'tables' / 'cv_4x50_gotabpfn_fold_metrics.tsv', sep='\t')
    saved['GOTabPFN_Top8_Loading'] = (
        go_df.loc[go_df['Method'].eq('GOTabPFN_Top8_Loading')].sort_values('Split').reset_index(drop=True)
    )
    return saved


def _verify_replay_against_saved(
    replayed_df: pd.DataFrame,
    saved_map: dict[str, pd.DataFrame],
) -> dict[str, dict[str, float]]:
    """逐折核验 7 个既有模型的回放结果与既有保存的 200 折指标是否严格一致。"""
    diffs: dict[str, dict[str, float]] = {}
    metric_cols = ('Accuracy', 'AUROC', 'AUPRC', 'Macro_F1')
    for method, saved_df in saved_map.items():
        rep_sub = replayed_df.loc[replayed_df['Method'].eq(method)].sort_values('Split').reset_index(drop=True)
        if len(rep_sub) != len(saved_df):
            raise RuntimeError(f'{method} 回放折数 ({len(rep_sub)}) 与既有表 ({len(saved_df)}) 不一致')
        m_diff: dict[str, float] = {}
        for col in metric_cols:
            max_abs = float(np.max(np.abs(rep_sub[col].to_numpy(dtype=float) - saved_df[col].to_numpy(dtype=float))))
            m_diff[f'max_abs_diff_{col}'] = max_abs
        diffs[method] = m_diff
    return diffs


def _write_summary_markdown(
    report_path: Path,
    *,
    perf_df: pd.DataFrame,
    top8_df: pd.DataFrame,
    consensus_df: pd.DataFrame,
    metadata: dict,
) -> None:
    """生成结构清晰、信息完整的科研汇总报告 reports/summary.md。"""
    total_folds = metadata['protocol']['total_splits']
    ag_row = perf_df.loc[perf_df['Method'].eq('AG_NSGA_II')].iloc[0]

    lines: list[str] = []
    lines.append('# 8 种特征选择模型在 GSE252027 (4×50 零泄露协议) 上的统一基因筛选与靶点导出报告\n')

    lines.append('## 1. 实验协议与口径说明\n')
    lines.append(f"- **队列与任务**：`GSE252027` 22 份心肌成纤维细胞文库，活跃期 `[D3, D7, D14]` ($n=10$) vs 非活跃期 `[D0, D1, D28]` ($n=12$)。")
    lines.append(f"- **零泄露交叉验证**：4 折 × {metadata['protocol']['cv_repeats']} 次重复分层交叉验证（共 **{total_folds} 折**，`SEED = {SEED}`），每折内严格独立执行基因有效长度缩放、`log2(CPM+1)`、低表达过滤、无监督 Top-3,907 HVG、D0 基线锚定与训练集 SD 缩放。")
    lines.append(f"- **统一外层评估器**：固定 L2 逻辑回归（`C = {EVAL_LOGISTIC_C}`，`class_weight='balanced'`），统一计算 Accuracy、AUROC、AUPRC、Macro-F1。")
    lines.append('- **核心筛选机制**：本轮放弃 Nogueira 稳定性门槛，采用**跨折入选概率投票**（$\\hat{\\pi}_j = \\text{count}_j / M$）客观导出各模型 Top-8 基因与 8 模型跨方法共识基因。')
    lines.append(
        f"- **新增模型 `AG-NSGA-II` 固定参数**：折内绝对相关距离 $1 - |r|$ UPGMA 凝聚聚类压缩至 `{AG_N_CLUSTERS}` 簇（每簇取折内 ANOVA F 最高代表特征）；双目标 NSGA-II 种群规模 `{NSGA2_POP_SIZE}`、演化代数 `{NSGA2_N_GEN}`、交叉概率 `{NSGA2_CROSSOVER_PROB}`、变异概率 `{NSGA2_MUTATION_PROB}`、硬约束 $1 \\le |S| \\le {NSGA2_MAX_GENES}$；目标 1 为折内 {NSGA2_INNER_CV_FOLDS}×{NSGA2_INNER_CV_REPEATS} 分层 CV 固定 L2 逻辑回归（`C={NSGA2_INNER_L2_C}`）二元交叉熵分类损失（Log-Loss），目标 2 为选中基因数 $|S|$；Pareto 前沿按最低折内分类损失优先（平局取基因数更少者）确定性定选。"
    )
    lines.append(
        f"- **运行耗时**：`AG-NSGA-II` 单折平均耗时 **{ag_row['Fold_Time_Sec_Mean_SD']} s**，200 折平均选中基因数 **{ag_row['Mean_Selected_K']:.2f} ± {ag_row['Selected_K_SD']:.2f}**；整套 8 模型流程总挂钟耗时 **{metadata['elapsed_wall_seconds']:.1f} s**（并行进程数 `jobs={metadata['jobs']}`）。\n"
    )

    if metadata.get('replay_verification_against_saved'):
        lines.append('### 既有 7 模型逐折基因回放与原始保存指标核验\n')
        lines.append('既有 7 模型产物目录未导出逐折基因名（`candidate_gene_list_exported: false`），故本流程按完全一致的 200 折划分与随机种子确定性回放提取 200 折逐折基因明细，并逐折比对既有保存的性能表（`benchmark_4x50`、`repro_pr2026_mefs`、`repro_icml2026_gotabpfn`）：\n')
        lines.append('| 模型 | Max |ΔAccuracy| | Max |ΔAUROC| | Max |ΔAUPRC| | Max |ΔMacro-F1| |')
        lines.append('| --- | ---: | ---: | ---: | ---: |')
        for m, d in metadata['replay_verification_against_saved'].items():
            lines.append(
                f"| {METHOD_LABELS[m]} | {d['max_abs_diff_Accuracy']:.2e} | {d['max_abs_diff_AUROC']:.2e} | {d['max_abs_diff_AUPRC']:.2e} | {d['max_abs_diff_Macro_F1']:.2e} |"
            )
        lines.append('')

    lines.append('## 2. 8 种特征选择模型分类性能横向对比\n')
    lines.append('| 模型 | 来源 | 折数 | 平均基因数 | Accuracy (Mean ± SD) | AUROC (Mean ± SD) | AUPRC (Mean ± SD) | Macro-F1 (Mean ± SD) | 单折耗时 (s) |')
    lines.append('| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |')
    for _, row in perf_df.iterrows():
        k_str = f"{row['Mean_Selected_K']:.2f} ± {row['Selected_K_SD']:.2f}"
        lines.append(
            f"| {row['Method_Label']} | `{row['Source']}` | {int(row['N_Folds'])} | {k_str} | "
            f"{row['Accuracy_Mean_SD']} | {row['AUROC_Mean_SD']} | {row['AUPRC_Mean_SD']} | {row['Macro_F1_Mean_SD']} | {row['Fold_Time_Sec_Mean_SD']} |"
        )
    lines.append('')

    lines.append('## 3. 各模型 200 折跨折投票 Top-8 最终基因名单\n')
    for method in ALL_8_METHODS:
        sub = top8_df.loc[top8_df['Method'].eq(method)]
        lines.append(f"### {METHOD_LABELS[method]} (`{method}`)\n")
        lines.append('| 排名 | 基因符号 | Ensembl ID | 入选次数 | 入选概率 ($\\hat{\\pi}_j$) |')
        lines.append('| ---: | --- | --- | ---: | ---: |')
        for _, r in sub.iterrows():
            lines.append(
                f"| {int(r['Rank'])} | **{r['Gene_Symbol']}** | `{r['Gene_ID']}` | {int(r['Selected_Count'])}/{int(r['Total_Folds'])} | {r['Selection_Prob']:.4f} |"
            )
        lines.append('')

    lines.append('## 4. 8 模型跨方法共识靶点基因汇总\n')
    lines.append('按以下确定性共识规则排序：① 进入单模型 Top-8 的模型数（`0–8`）降序；② 8 模型平均跨折入选概率（Mean $\\hat{\\pi}_j$）降序；③ 单模型最高入选概率降序；④ 基因符号字典序。\n')

    lines.append('### 核心共识 Top-8 靶点基因候选表\n')
    lines.append('| 共识排名 | 基因符号 | Ensembl ID | Top-8 共识模型数 | 8 模型平均 $\\hat{\\pi}_j$ | 入选 Top-8 的模型列表 |')
    lines.append('| ---: | --- | --- | ---: | ---: | --- |')
    for _, r in consensus_df.head(8).iterrows():
        lines.append(
            f"| {int(r['Consensus_Rank'])} | **{r['Gene_Symbol']}** | `{r['Gene_ID']}` | {int(r['N_Models_In_Top8'])}/8 | {r['Mean_Selection_Prob']:.4f} | {r['Models_In_Top8'] or '—'} |"
        )
    lines.append('')

    lines.append('### 扩展备查 Top-15 跨模型共识基因表\n')
    lines.append('| 排名 | 基因符号 | Top-8 数 | Mean $\\hat{\\pi}_j$ | LASSO | EN | RF | SVM-RFE | Graph-EN | EFS-IA | GOTabPFN | AG-NSGA-II |')
    lines.append('| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |')
    for _, r in consensus_df.head(15).iterrows():
        lines.append(
            f"| {int(r['Consensus_Rank'])} | **{r['Gene_Symbol']}** | {int(r['N_Models_In_Top8'])}/8 | {r['Mean_Selection_Prob']:.3f} | "
            f"{r['Prob_LASSO']:.3f} | {r['Prob_ElasticNet']:.3f} | {r['Prob_RandomForest']:.3f} | {r['Prob_SVM_RFE']:.3f} | "
            f"{r['Prob_Graph_EN']:.3f} | {r['Prob_PR2026_EFS_IA']:.3f} | {r['Prob_GOTabPFN_Top8_Loading']:.3f} | {r['Prob_AG_NSGA_II']:.3f} |"
        )
    lines.append('')

    lines.append('## 5. 复现命令与产物清单\n')
    lines.append('```bash')
    lines.append('# 1. 运行单元测试（验证零泄露篡改不变性、1<=|S|<=8 约束与种子可复现性）')
    lines.append("uv run --locked python -m unittest archive/experiments/02_feature_selection/benchmark_8models_nsga2/tests/test_ag_nsga2.py -v")
    lines.append('')
    lines.append('# 2. 2 次重复冒烟测试（8 折）')
    lines.append('uv run --locked python archive/experiments/02_feature_selection/benchmark_8models_nsga2/main.py --repeats 2 --jobs 4 --output-dir archive/outputs/02_feature_selection/_smoke_8models_nsga2')
    lines.append('')
    lines.append('# 3. 完整 4×50 (200 折) 8 模型统一筛选、共识导出与科研图绘制')
    lines.append('uv run --locked python archive/experiments/02_feature_selection/benchmark_8models_nsga2/main.py --steps all --repeats 50 --jobs 12')
    lines.append('```')
    lines.append('')
    lines.append('核心交付物：')
    lines.append('- `tables/comparison_8models_performance.tsv`')
    lines.append('- `tables/final_genes_per_model_top8.tsv`')
    lines.append('- `tables/final_genes_8models_consensus.tsv`')
    lines.append('- `tables/cv_4x50_ag_nsga2_fold_metrics.tsv`')
    lines.append('- `figures/fig01_8models_performance_comparison.{png,pdf}`')
    lines.append('- `figures/fig02_8models_consensus_gene_heatmap.{png,pdf}`')
    lines.append('- `reports/summary.md` & `reports/run_metadata.json`\n')

    report_path.write_text('\n'.join(lines), encoding='utf-8')


def run_8models_benchmark(
    output_dir: Path,
    *,
    repeats: int = 50,
    jobs: int = 12,
) -> dict:
    """运行 8 模型 4×repeats 统一基准、跨折投票 Top-8 导出与跨模型共识汇总。"""
    t_start = time.perf_counter()
    tables_dir = output_dir / 'tables'
    reports_dir = output_dir / 'reports'
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    cohort = load_raw_discovery_cohort()
    gene_symbol_map = load_gene_symbol_map()
    splits = make_cv_splits(cohort, repeats=repeats, seed=SEED)
    total_splits = len(splits)

    selections_per_method: dict[str, list[np.ndarray | None]] = {m: [None] * total_splits for m in ALL_8_METHODS}
    replay_metric_rows: list[dict] = []
    ag_fold_rows: list[dict] = []

    print(f'Starting 8-model 4x{repeats} ({total_splits} folds) benchmark with jobs={jobs}...', flush=True)
    with parallel_config(backend='loky', inner_max_num_threads=1):
        with Parallel(n_jobs=int(jobs), return_as='generator_unordered') as parallel:
            tasks = (
                delayed(run_single_fold_all8)(split_id, cohort, tr, te)
                for split_id, (tr, te) in enumerate(splits, start=1)
            )
            for done, res in enumerate(parallel(tasks), start=1):
                idx0 = res['split_id'] - 1
                for m in ALL_8_METHODS:
                    selections_per_method[m][idx0] = res['selected_by_method'][m]
                    replay_metric_rows.append(res['metrics_by_method'][m])

                ag_row = dict(res['ag_fold_row'])
                g_ids = [str(cohort.gene_ids[g]) for g in res['selected_by_method']['AG_NSGA_II']]
                g_syms = [gene_symbol_map.get(gid, gid) for gid in g_ids]
                ag_row['Selected_Gene_IDs'] = ','.join(g_ids)
                ag_row['Selected_Gene_Symbols'] = ','.join(g_syms)
                ag_fold_rows.append(ag_row)

                if done % 20 == 0 or done == total_splits:
                    elapsed_so_far = time.perf_counter() - t_start
                    print(
                        f'8-Model CV: {done}/{total_splits} folds completed ({elapsed_so_far:.1f}s elapsed)',
                        flush=True,
                    )

    # 1. 保存 AG-NSGA-II 逐折详细表
    ag_fold_df = pd.DataFrame(ag_fold_rows).sort_values('Split').reset_index(drop=True)
    ag_fold_df.to_csv(tables_dir / 'cv_4x50_ag_nsga2_fold_metrics.tsv', sep='\t', index=False, float_format='%.8f')

    replayed_df = pd.DataFrame(replay_metric_rows)

    # 2. 若为完整 200 折（repeats == 50），核验既有 7 模型回放与已保存性能表的一致性，并优先采用既有保存性能指标
    replay_verification: dict[str, dict[str, float]] = {}
    saved_7_map: dict[str, pd.DataFrame] = {}
    use_saved_perf = repeats == 50
    if use_saved_perf:
        saved_7_map = _load_saved_7model_fold_metrics()
        replay_verification = _verify_replay_against_saved(replayed_df, saved_7_map)
        for m, d in replay_verification.items():
            max_err = max(d.values())
            print(f'Replay verification [{m}]: max_abs_diff = {max_err:.2e}', flush=True)

    # 3. 构建 8 模型统一分类性能对比表 comparison_8models_performance.tsv
    perf_rows = []
    for method in ALL_8_METHODS:
        rep_sub = replayed_df.loc[replayed_df['Method'].eq(method)]
        if use_saved_perf and method in saved_7_map:
            src_sub = saved_7_map[method]
        else:
            src_sub = rep_sub

        acc_m, acc_s = float(src_sub['Accuracy'].mean()), float(src_sub['Accuracy'].std(ddof=1))
        auc_m, auc_s = float(src_sub['AUROC'].mean()), float(src_sub['AUROC'].std(ddof=1))
        prc_m, prc_s = float(src_sub['AUPRC'].mean()), float(src_sub['AUPRC'].std(ddof=1))
        f1_m, f1_s = float(src_sub['Macro_F1'].mean()), float(src_sub['Macro_F1'].std(ddof=1))

        k_m = float(rep_sub['Selected_K'].mean())
        k_s = float(rep_sub['Selected_K'].std(ddof=1)) if len(rep_sub) > 1 else 0.0

        # 单折耗时：优先使用既有表中记录的单折耗时（MEFS / GOTabPFN），其余使用本次记录的单折耗时
        if use_saved_perf and method == 'PR2026_EFS_IA' and 'Total_Selector_Time_Sec' in src_sub.columns:
            t_series = src_sub['Total_Selector_Time_Sec']
        elif use_saved_perf and method == 'GOTabPFN_Top8_Loading' and 'Total_Fold_Time_Sec' in src_sub.columns:
            t_series = src_sub['Total_Fold_Time_Sec']
        else:
            t_series = rep_sub['Fold_Time_Sec']
        t_m = float(t_series.mean())
        t_s = float(t_series.std(ddof=1)) if len(t_series) > 1 else 0.0

        perf_rows.append(
            {
                'Method': method,
                'Method_Label': METHOD_LABELS[method],
                'Source': METHOD_SOURCES[method],
                'N_Folds': int(len(src_sub)),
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

    # 4. 统计 8 种模型的跨折基因入选频次与入选概率 pi_j = count_j / total_splits
    n_genes = cohort.gene_ids.size
    counts_by_method: dict[str, np.ndarray] = {}
    probs_by_method: dict[str, np.ndarray] = {}
    top8_sets_by_method: dict[str, set[int]] = {}
    top8_rows: list[dict] = []

    gene_ids_str = [str(g) for g in cohort.gene_ids]
    gene_syms_str = [gene_symbol_map.get(gid, gid) for gid in gene_ids_str]

    for method in ALL_8_METHODS:
        cnt = np.zeros(n_genes, dtype=np.int32)
        for fold_genes in selections_per_method[method]:
            assert fold_genes is not None
            # 每折去重计数（防御性）
            uniq_g = np.unique(fold_genes)
            cnt[uniq_g] += 1
        prob = cnt.astype(np.float64) / float(total_splits)
        counts_by_method[method] = cnt
        probs_by_method[method] = prob

        # 仅在至少入选过 1 次的基因中按入选概率降序、基因符号升序、Gene_ID 升序确定性排序
        nonzero_idx = np.flatnonzero(cnt > 0)
        ordered = sorted(
            nonzero_idx.tolist(),
            key=lambda g: (-int(cnt[g]), gene_syms_str[g], gene_ids_str[g]),
        )
        top8_idx = ordered[:TOP_K]
        top8_sets_by_method[method] = set(top8_idx)

        for rank_i, g in enumerate(top8_idx, start=1):
            top8_rows.append(
                {
                    'Method': method,
                    'Method_Label': METHOD_LABELS[method],
                    'Rank': int(rank_i),
                    'Gene_ID': gene_ids_str[g],
                    'Gene_Symbol': gene_syms_str[g],
                    'Selected_Count': int(cnt[g]),
                    'Total_Folds': int(total_splits),
                    'Selection_Prob': float(prob[g]),
                }
            )

    top8_df = pd.DataFrame(top8_rows)
    top8_df.to_csv(tables_dir / 'final_genes_per_model_top8.tsv', sep='\t', index=False, float_format='%.6f')

    # 5. 构建 8 模型跨方法共识基因汇总表 final_genes_8models_consensus.tsv
    any_selected_mask = np.zeros(n_genes, dtype=bool)
    for method in ALL_8_METHODS:
        any_selected_mask |= counts_by_method[method] > 0
    candidate_genes = np.flatnonzero(any_selected_mask)

    consensus_rows: list[dict] = []
    for g in candidate_genes:
        models_in_top8 = [m for m in ALL_8_METHODS if int(g) in top8_sets_by_method[m]]
        probs_vec = [float(probs_by_method[m][g]) for m in ALL_8_METHODS]
        n_ever = sum(1 for m in ALL_8_METHODS if counts_by_method[m][g] > 0)
        row = {
            'Gene_ID': gene_ids_str[g],
            'Gene_Symbol': gene_syms_str[g],
            'N_Models_In_Top8': int(len(models_in_top8)),
            'Models_In_Top8': ', '.join(METHOD_LABELS[m] for m in models_in_top8),
            'Mean_Selection_Prob': float(np.mean(probs_vec)),
            'Max_Selection_Prob': float(np.max(probs_vec)),
            'N_Models_Ever_Selected': int(n_ever),
        }
        for m in ALL_8_METHODS:
            row[f'Prob_{m}'] = float(probs_by_method[m][g])
        for m in ALL_8_METHODS:
            row[f'Count_{m}'] = int(counts_by_method[m][g])
        consensus_rows.append(row)

    consensus_df = pd.DataFrame(consensus_rows)
    consensus_df = consensus_df.sort_values(
        by=['N_Models_In_Top8', 'Mean_Selection_Prob', 'Max_Selection_Prob', 'Gene_Symbol', 'Gene_ID'],
        ascending=[False, False, False, True, True],
    ).reset_index(drop=True)
    consensus_df.insert(0, 'Consensus_Rank', np.arange(1, len(consensus_df) + 1, dtype=int))
    consensus_df.to_csv(tables_dir / 'final_genes_8models_consensus.tsv', sep='\t', index=False, float_format='%.6f')

    elapsed_wall = float(time.perf_counter() - t_start)
    metadata = {
        'experiment': 'benchmark_8models_nsga2_consensus_gene_export',
        'elapsed_wall_seconds': round(elapsed_wall, 3),
        'jobs': int(jobs),
        'environment': {
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'scikit-learn': sklearn.__version__,
        },
        'protocol': {
            'cohort': 'GSE252027 included fibroblast libraries (n=22)',
            'cv_folds': FOLDS,
            'cv_repeats': int(repeats),
            'total_splits': total_splits,
            'seed': SEED,
            'top_k': TOP_K,
            'unified_eval_classifier': f'L2 LogisticRegression (C={EVAL_LOGISTIC_C}, class_weight=balanced)',
            'methods': list(ALL_8_METHODS),
        },
        'ag_nsga2_hyperparameters': {
            'ag_n_clusters': AG_N_CLUSTERS,
            'ag_linkage_method': AG_LINKAGE_METHOD,
            'ag_distance': '1 - |Pearson r| on in-fold x_train',
            'ag_cluster_representative': 'max in-fold univariate ANOVA F-score per cluster',
            'max_genes': NSGA2_MAX_GENES,
            'pop_size': NSGA2_POP_SIZE,
            'n_gen': NSGA2_N_GEN,
            'crossover_prob': NSGA2_CROSSOVER_PROB,
            'mutation_prob': NSGA2_MUTATION_PROB,
            'inner_cv_folds': NSGA2_INNER_CV_FOLDS,
            'inner_cv_repeats': NSGA2_INNER_CV_REPEATS,
            'inner_l2_c': NSGA2_INNER_L2_C,
            'objective_1': 'inner_cv_binary_cross_entropy_logloss (L2 LogisticRegression C=1.0)',
            'objective_2': 'selected_gene_count |S|',
            'pareto_selection_rule': 'min objective_1, tie-break min |S|, tie-break lexicographical index',
        },
        'ag_nsga2_summary': {
            'mean_selected_k': float(ag_fold_df['Selected_K'].mean()),
            'sd_selected_k': float(ag_fold_df['Selected_K'].std(ddof=1)) if len(ag_fold_df) > 1 else 0.0,
            'min_selected_k': int(ag_fold_df['Selected_K'].min()),
            'max_selected_k': int(ag_fold_df['Selected_K'].max()),
            'mean_fold_time_sec': float(ag_fold_df['Total_Fold_Time_Sec'].mean()),
            'sd_fold_time_sec': float(ag_fold_df['Total_Fold_Time_Sec'].std(ddof=1)) if len(ag_fold_df) > 1 else 0.0,
            'mean_ag_time_sec': float(ag_fold_df['AG_Time_Sec'].mean()),
            'mean_nsga2_time_sec': float(ag_fold_df['NSGA2_Time_Sec'].mean()),
            'mean_pareto_front_size': float(ag_fold_df['Pareto_Front_Size'].mean()),
        },
        'replay_verification_against_saved': replay_verification,
        'consensus_top8_symbols': consensus_df.head(8)['Gene_Symbol'].tolist(),
        'consensus_top15_symbols': consensus_df.head(15)['Gene_Symbol'].tolist(),
    }
    (reports_dir / 'run_metadata.json').write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + '\n', encoding='utf-8'
    )
    _write_summary_markdown(
        reports_dir / 'summary.md',
        perf_df=perf_df,
        top8_df=top8_df,
        consensus_df=consensus_df,
        metadata=metadata,
    )
    print(f'8-model benchmark & consensus export completed in {elapsed_wall:.2f}s -> {output_dir}', flush=True)
    return metadata
