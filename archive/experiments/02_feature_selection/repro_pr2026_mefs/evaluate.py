"""PR 2026 MEFS 在 4×50 零泄露考场中的评估引擎与 5 基线同口径合并汇总。"""

from importlib import import_module
import json
from pathlib import Path
import time

from joblib import Parallel, delayed, parallel_config
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm
import sklearn

_bench_eval = import_module('archive.experiments.02_feature_selection.benchmark_4x50.evaluate')
_bench_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
_bench_stab = import_module('archive.experiments.02_feature_selection.benchmark_4x50.stability')

_binary_classification_metrics = _bench_eval._binary_classification_metrics
evaluate_unified_l2_logistic = _bench_eval.evaluate_unified_l2_logistic
load_raw_discovery_cohort = _bench_prep.load_raw_discovery_cohort
make_cv_splits = _bench_prep.make_cv_splits
prepare_fold_matrices = _bench_prep.prepare_fold_matrices
compute_nogueira_stability = _bench_stab.compute_nogueira_stability
summarize_method_stability = _bench_stab.summarize_method_stability

from .config import (
    BENCHMARK_OUT_DIR,
    CPSC_SELECT_M1,
    DPC_DC_PCT_SAMPLE,
    DPC_DC_PCT_SPACE,
    EFS_IA_SUBSET_N,
    ELM_HIDDEN_L,
    ELM_INIT_M,
    EVAL_LOGISTIC_C,
    FOLDS,
    KERNEL_SELECT_M2,
    LSKELM_C,
    MEFS_LABELS,
    MEFS_METHODS,
    PRESELECT_TOP_N,
    SEED,
    TOP_K,
)
from .mefs import run_all_mefs_variants


def nogueira_two_sample_z_test(
    phi_a: float, se_a: float, phi_b: float, se_b: float
) -> tuple[float, float]:
    """按 Nogueira et al. (2018) 定理 5 执行两样本稳定性渐近双侧 Z 检验。"""
    denom = float(np.sqrt(max(se_a * se_a + se_b * se_b, 1e-18)))
    z_stat = float((phi_a - phi_b) / denom)
    p_val = float(2.0 * norm.sf(abs(z_stat)))
    return z_stat, p_val


def run_single_fold_mefs(split_id: int, cohort, train_idx: np.ndarray, test_idx: np.ndarray) -> dict:
    """单折端到端零泄露执行：折内预处理 + MEFS 共享层 + 3 聚合变体 + 统一 L2 逻辑回归评估。"""
    fold_data = prepare_fold_matrices(cohort, train_idx, test_idx)
    repeat_id = (split_id - 1) // FOLDS + 1
    fold_in_repeat = (split_id - 1) % FOLDS + 1

    # 严格仅传入训练折矩阵与训练标签，绝不接触 x_test / y_test
    prep, outputs = run_all_mefs_variants(
        fold_data.x_train,
        fold_data.y_train,
        top_k=TOP_K,
        preselect_top_n=PRESELECT_TOP_N,
        n_hidden=ELM_HIDDEN_L,
        n_projections=ELM_INIT_M,
        m1=CPSC_SELECT_M1,
        m2=KERNEL_SELECT_M2,
        c_reg=LSKELM_C,
        seed=SEED,
    )

    fold_rows = []
    selected_by_method = {}

    for method in MEFS_METHODS:
        out = outputs[method]
        top_local = out.local_top_indices
        if top_local.size != TOP_K:
            raise RuntimeError(f'{method} 在第 {split_id} 折未严格选出 {TOP_K} 个特征（实际 {top_local.size}）')

        eval_probs, eval_preds = evaluate_unified_l2_logistic(
            fold_data.x_train[:, top_local],
            fold_data.y_train,
            fold_data.x_test[:, top_local],
            c_value=EVAL_LOGISTIC_C,
            seed=SEED,
        )
        metrics = _binary_classification_metrics(fold_data.y_test, eval_probs, eval_preds)
        global_indices = fold_data.hvg_gene_indices[top_local]
        selected_by_method[method] = global_indices

        fold_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Method': method,
                'Method_Label': MEFS_LABELS[method],
                'N_Train': int(fold_data.y_train.size),
                'N_Test': int(fold_data.y_test.size),
                'Pos_Train': int(fold_data.y_train.sum()),
                'Pos_Test': int(fold_data.y_test.sum()),
                'D0_Train': int(fold_data.n_d0_train),
                'D0_Test': int(fold_data.n_d0_test),
                'HVG_Pool_Train': int(fold_data.hvg_gene_indices.size),
                'Preselected_N': int(prep.preselected_local_indices.size),
                'Selected_K': int(top_local.size),
                'Accuracy': metrics['Accuracy'],
                'AUROC': metrics['AUROC'],
                'AUPRC': metrics['AUPRC'],
                'Macro_F1': metrics['Macro_F1'],
                'Prep_Time_Sec': prep.prep_elapsed_sec,
                'Variant_Time_Sec': out.elapsed_sec,
                'Total_Selector_Time_Sec': prep.prep_elapsed_sec + out.elapsed_sec,
                'Mean_Abs_Corr_Top8': out.mean_abs_corr_top_k,
                'Kernel_U_Mean': float(prep.kernel_diversity_selected.mean()),
                'Kernel_U_Min': float(prep.kernel_diversity_selected.min()),
                'Kernel_U_Max': float(prep.kernel_diversity_selected.max()),
            }
        )

    preselected_global = fold_data.hvg_gene_indices[prep.preselected_local_indices]
    return {
        'split_id': int(split_id),
        'rows': fold_rows,
        'selected_by_method': selected_by_method,
        'preselected_global': preselected_global,
        'hvg_gene_indices': fold_data.hvg_gene_indices,
    }


def _fmt_mean_sd(mean_val: float, sd_val: float) -> str:
    return f'{mean_val:.3f} ± {sd_val:.3f}'


def _fmt_ci(est: float, lo: float, hi: float) -> str:
    return f'{est:.3f} [{lo:.3f}, {hi:.3f}]'


def run_mefs_benchmark(
    output_dir: Path,
    *,
    repeats: int,
    jobs: int,
    baseline_dir: Path = BENCHMARK_OUT_DIR,
) -> dict:
    """运行 PR 2026 MEFS 4×repeats 基准实验并与既有 5 大基线同口径合并对比。"""
    t_start = time.perf_counter()
    tables_dir = output_dir / 'tables'
    reports_dir = output_dir / 'reports'
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    cohort = load_raw_discovery_cohort()
    splits = make_cv_splits(cohort, repeats=repeats, seed=SEED)
    total_splits = len(splits)

    all_rows = []
    selections_per_method = {m: [None] * total_splits for m in MEFS_METHODS}
    preselected_per_fold = [None] * total_splits
    hvg_union_sets = []

    with parallel_config(backend='loky', inner_max_num_threads=1):
        with Parallel(n_jobs=int(jobs), return_as='generator_unordered') as parallel:
            tasks = (
                delayed(run_single_fold_mefs)(split_id, cohort, tr, te)
                for split_id, (tr, te) in enumerate(splits, start=1)
            )
            for done, result in enumerate(parallel(tasks), start=1):
                idx0 = result['split_id'] - 1
                all_rows.extend(result['rows'])
                for method in MEFS_METHODS:
                    selections_per_method[method][idx0] = result['selected_by_method'][method]
                preselected_per_fold[idx0] = result['preselected_global']
                hvg_union_sets.append(result['hvg_gene_indices'])
                if done % 20 == 0 or done == total_splits:
                    elapsed_now = time.perf_counter() - t_start
                    print(
                        f'PR2026 MEFS CV: {done}/{total_splits} folds completed ({elapsed_now:.1f}s)',
                        flush=True,
                    )

    # 1. 保存逐折明细表（不含候选基因名）
    fold_df = pd.DataFrame(all_rows)
    method_order = {m: i for i, m in enumerate(MEFS_METHODS)}
    fold_df['_m_ord'] = fold_df['Method'].map(method_order)
    fold_df = fold_df.sort_values(['Split', '_m_ord']).drop(columns=['_m_ord']).reset_index(drop=True)
    fold_df.to_csv(tables_dir / 'cv_4x50_mefs_fold_metrics.tsv', sep='\t', index=False, float_format='%.8f')

    # 2. 整理 MEFS 自身性能汇总
    mefs_perf_rows = []
    for method in MEFS_METHODS:
        sub = fold_df.loc[fold_df['Method'].eq(method)]
        acc_m, acc_s = float(sub['Accuracy'].mean()), float(sub['Accuracy'].std(ddof=1))
        auc_m, auc_s = float(sub['AUROC'].mean()), float(sub['AUROC'].std(ddof=1))
        prc_m, prc_s = float(sub['AUPRC'].mean()), float(sub['AUPRC'].std(ddof=1))
        f1_m, f1_s = float(sub['Macro_F1'].mean()), float(sub['Macro_F1'].std(ddof=1))
        t_m, t_s = float(sub['Total_Selector_Time_Sec'].mean()), float(sub['Total_Selector_Time_Sec'].std(ddof=1))
        corr_m = float(sub['Mean_Abs_Corr_Top8'].mean())
        corr_s = float(sub['Mean_Abs_Corr_Top8'].std(ddof=1))

        mefs_perf_rows.append(
            {
                'Method': method,
                'Method_Label': MEFS_LABELS[method],
                'Source': 'PR2026_MEFS',
                'N_Folds': int(len(sub)),
                'Top_K': TOP_K,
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
                'Mean_Abs_Corr_Top8_Mean': corr_m,
                'Mean_Abs_Corr_Top8_SD': corr_s,
            }
        )
    mefs_perf_df = pd.DataFrame(mefs_perf_rows)

    # 3. 计算 MEFS 稳定性指标 + 折内 Top-300 预筛自身稳定性（用于痛点诊断）
    hvg_universe = np.unique(np.concatenate(hvg_union_sets))
    pre_stats, _ = summarize_method_stability(preselected_per_fold, hvg_universe)

    mefs_stab_rows = []
    pairwise_jaccard_cols = {}
    for method in MEFS_METHODS:
        stats, jaccards = summarize_method_stability(selections_per_method[method], hvg_universe)
        pairwise_jaccard_cols[method] = jaccards
        mefs_stab_rows.append(
            {
                'Method': method,
                'Method_Label': MEFS_LABELS[method],
                'Source': 'PR2026_MEFS',
                'M_Folds': stats['M_folds'],
                'Top_K': stats['Top_K'],
                'Candidate_Universe_d': stats['Candidate_Universe_d'],
                'Pairwise_Jaccard_Mean_SD': _fmt_mean_sd(
                    stats['Pairwise_Jaccard_Mean'], stats['Pairwise_Jaccard_SD']
                ),
                'Nogueira_Stability_CI95': _fmt_ci(
                    stats['Nogueira_Stability'],
                    stats['Nogueira_CI95_Low'],
                    stats['Nogueira_CI95_High'],
                ),
                'Pairwise_Jaccard_Mean': stats['Pairwise_Jaccard_Mean'],
                'Pairwise_Jaccard_SD': stats['Pairwise_Jaccard_SD'],
                'Pairwise_Jaccard_Median': stats['Pairwise_Jaccard_Median'],
                'Pairwise_Jaccard_Q25': stats['Pairwise_Jaccard_Q25'],
                'Pairwise_Jaccard_Q75': stats['Pairwise_Jaccard_Q75'],
                'Zero_Overlap_Pair_Ratio': stats['Zero_Overlap_Pair_Ratio'],
                'Nogueira_Stability': stats['Nogueira_Stability'],
                'Nogueira_SE': stats['Nogueira_SE'],
                'Nogueira_CI95_Low': stats['Nogueira_CI95_Low'],
                'Nogueira_CI95_High': stats['Nogueira_CI95_High'],
                'Distinct_Selected_Features': stats['Distinct_Selected_Features'],
                'Features_Freq_GE_50pct': stats['Features_Freq_GE_50pct'],
                'Features_Freq_GE_80pct': stats['Features_Freq_GE_80pct'],
                'Max_Single_Feature_Freq': stats['Max_Single_Feature_Freq'],
            }
        )
    mefs_stab_df = pd.DataFrame(mefs_stab_rows)
    pd.DataFrame(pairwise_jaccard_cols).to_csv(
        tables_dir / 'cv_4x50_mefs_pairwise_jaccard.tsv.gz', sep='\t', index=False, float_format='%.6f'
    )

    # 4. 读取既有 benchmark_4x50 5 大基线结果（严格只读）并合并输出对比表
    base_perf_path = baseline_dir / 'tables' / 'cv_4x50_performance.tsv'
    base_stab_path = baseline_dir / 'tables' / 'cv_4x50_stability.tsv'
    base_perf_df = pd.read_csv(base_perf_path, sep='\t')
    base_stab_df = pd.read_csv(base_stab_path, sep='\t')

    base_perf_aligned = pd.DataFrame(
        {
            'Method': base_perf_df['Method'],
            'Method_Label': base_perf_df['Method_Label'],
            'Source': 'Baseline_4x50',
            'N_Folds': base_perf_df['N_Folds'],
            'Top_K': base_perf_df['Top_K'],
            'Accuracy_Mean_SD': base_perf_df['Accuracy_Mean_SD'],
            'AUROC_Mean_SD': base_perf_df['AUROC_Mean_SD'],
            'AUPRC_Mean_SD': base_perf_df['AUPRC_Mean_SD'],
            'Macro_F1_Mean_SD': base_perf_df['Macro_F1_Mean_SD'],
            'Fold_Time_Sec_Mean_SD': 'N/A (baseline)',
            'Accuracy_Mean': base_perf_df['Accuracy_Mean'],
            'Accuracy_SD': base_perf_df['Accuracy_SD'],
            'AUROC_Mean': base_perf_df['AUROC_Mean'],
            'AUROC_SD': base_perf_df['AUROC_SD'],
            'AUPRC_Mean': base_perf_df['AUPRC_Mean'],
            'AUPRC_SD': base_perf_df['AUPRC_SD'],
            'Macro_F1_Mean': base_perf_df['Macro_F1_Mean'],
            'Macro_F1_SD': base_perf_df['Macro_F1_SD'],
            'Fold_Time_Sec_Mean': np.nan,
            'Fold_Time_Sec_SD': np.nan,
            'Mean_Abs_Corr_Top8_Mean': np.nan,
            'Mean_Abs_Corr_Top8_SD': np.nan,
        }
    )
    comp_perf_df = pd.concat([base_perf_aligned, mefs_perf_df], ignore_index=True)
    comp_perf_df.to_csv(tables_dir / 'comparison_performance.tsv', sep='\t', index=False, float_format='%.6f')

    base_stab_aligned = base_stab_df.copy()
    base_stab_aligned.insert(2, 'Source', 'Baseline_4x50')
    comp_stab_df = pd.concat([base_stab_aligned, mefs_stab_df], ignore_index=True)

    # 5. 计算所有方法相对于 Graph-EN 和 LASSO 的 Nogueira 稳定性显著性检验 P 值
    graph_row = comp_stab_df.loc[comp_stab_df['Method'].eq('Graph_EN')].iloc[0]
    lasso_row = comp_stab_df.loc[comp_stab_df['Method'].eq('LASSO')].iloc[0]

    z_vs_graph, p_vs_graph = [], []
    z_vs_lasso, p_vs_lasso = [], []
    for _, row in comp_stab_df.iterrows():
        zg, pg = nogueira_two_sample_z_test(
            float(row['Nogueira_Stability']),
            float(row['Nogueira_SE']),
            float(graph_row['Nogueira_Stability']),
            float(graph_row['Nogueira_SE']),
        )
        zl, pl = nogueira_two_sample_z_test(
            float(row['Nogueira_Stability']),
            float(row['Nogueira_SE']),
            float(lasso_row['Nogueira_Stability']),
            float(lasso_row['Nogueira_SE']),
        )
        z_vs_graph.append(zg)
        p_vs_graph.append(pg)
        z_vs_lasso.append(zl)
        p_vs_lasso.append(pl)

    comp_stab_df['Nogueira_Z_vs_Graph_EN'] = z_vs_graph
    comp_stab_df['Nogueira_P_vs_Graph_EN'] = p_vs_graph
    comp_stab_df['Nogueira_Z_vs_LASSO'] = z_vs_lasso
    comp_stab_df['Nogueira_P_vs_LASSO'] = p_vs_lasso
    comp_stab_df.to_csv(tables_dir / 'comparison_stability.tsv', sep='\t', index=False, float_format='%.6g')

    elapsed = float(time.perf_counter() - t_start)
    diagnostics = {
        'experiment': 'repro_pr2026_mefs_4x50_leakage_free',
        'paper': 'Xiaojian Ding et al., Multi-level ensemble feature selection for omics data, Pattern Recognition 173 (2026) 112809',
        'candidate_gene_list_exported': False,
        'elapsed_wall_seconds': round(elapsed, 3),
        'environment': {
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'scikit-learn': sklearn.__version__,
        },
        'protocol': {
            'cv_folds': FOLDS,
            'cv_repeats': int(repeats),
            'total_splits': total_splits,
            'seed': SEED,
            'top_k': TOP_K,
            'baseline_reference_dir': str(baseline_dir),
            'leakage_boundary': (
                '100% end-to-end zero leakage: reuses benchmark_4x50 per-fold preprocessing, '
                f'in-fold Top-{PRESELECT_TOP_N} ANOVA F-score preselection + z-score, '
                f'ELM random projections (M={ELM_INIT_M}, L={ELM_HIDDEN_L}), '
                f'CPSC (m1={CPSC_SELECT_M1}), kernel spectral diversity (m2={KERNEL_SELECT_M2}), '
                f'exact 1-by-1 LSKELM-RFE (C={LSKELM_C}), unified L2 logistic evaluation (C={EVAL_LOGISTIC_C}).'
            ),
        },
        'hyperparameters': {
            'preselect_top_n': PRESELECT_TOP_N,
            'elm_hidden_L': ELM_HIDDEN_L,
            'elm_init_M': ELM_INIT_M,
            'cpsc_m1': CPSC_SELECT_M1,
            'kernel_m2': KERNEL_SELECT_M2,
            'lskelm_C': LSKELM_C,
            'dpc_dc_pct_sample': DPC_DC_PCT_SAMPLE,
            'dpc_dc_pct_space': DPC_DC_PCT_SPACE,
            'efs_ia_subset_n': EFS_IA_SUBSET_N,
        },
        'prefilter_top300_diagnostics': {
            'nogueira_phi': pre_stats['Nogueira_Stability'],
            'nogueira_ci95': [pre_stats['Nogueira_CI95_Low'], pre_stats['Nogueira_CI95_High']],
            'pairwise_jaccard_mean': pre_stats['Pairwise_Jaccard_Mean'],
            'distinct_features_across_folds': pre_stats['Distinct_Selected_Features'],
        },
        'mefs_variants_summary': {
            row['Method']: {
                'accuracy': row['Accuracy_Mean_SD'],
                'auroc': row['AUROC_Mean_SD'],
                'auprc': row['AUPRC_Mean_SD'],
                'macro_f1': row['Macro_F1_Mean_SD'],
                'fold_time_sec_mean': round(float(row['Fold_Time_Sec_Mean']), 3),
                'mean_abs_corr_top8': round(float(row['Mean_Abs_Corr_Top8_Mean']), 4),
            }
            for _, row in mefs_perf_df.iterrows()
        },
        'kernel_diversity_diagnostics': {
            'kernel_u_mean_across_folds': float(fold_df.loc[fold_df['Method'].eq('PR2026_EFS_RA'), 'Kernel_U_Mean'].mean()),
            'kernel_u_min_across_folds': float(fold_df.loc[fold_df['Method'].eq('PR2026_EFS_RA'), 'Kernel_U_Min'].min()),
            'kernel_u_max_across_folds': float(fold_df.loc[fold_df['Method'].eq('PR2026_EFS_RA'), 'Kernel_U_Max'].max()),
            'prep_time_sec_mean': float(fold_df.loc[fold_df['Method'].eq('PR2026_EFS_RA'), 'Prep_Time_Sec'].mean()),
        },
    }
    (reports_dir / 'mefs_repro_summary.json').write_text(
        json.dumps(diagnostics, ensure_ascii=False, indent=2) + '\n', encoding='utf-8'
    )
    print(f'PR2026 MEFS benchmark completed in {elapsed:.2f}s -> {output_dir}', flush=True)
    return diagnostics
