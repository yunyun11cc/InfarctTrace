"""4×50 重复分层交叉验证无泄露执行引擎、统一公平下游分类评估与统计汇总。"""

import json
from pathlib import Path
import time

from joblib import Parallel, delayed, parallel_config
import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, average_precision_score, f1_score, roc_auc_score

from .config import (
    BASELINE_DAY,
    EVAL_LOGISTIC_C,
    EVAL_MAX_ITER,
    FOLDS,
    GRAPH_C,
    GRAPH_KNN,
    GRAPH_L1_RATIO,
    GRAPH_LAMBDA,
    GRAPH_MIN_CORR,
    HVG_TOP_N,
    LOGISTIC_C,
    METHOD_LABELS,
    METHODS,
    MIN_COUNT,
    MIN_TRAIN_LIBRARIES,
    NEGATIVE_DAYS,
    POSITIVE_DAYS,
    RF_MAX_FEATURES,
    RF_N_ESTIMATORS,
    SEED,
    SVM_C,
    TOP_K,
)
from .preprocessing import load_raw_discovery_cohort, make_cv_splits, prepare_fold_matrices
from .feature_selectors import SELECTOR_DISPATCH, verify_graph_solver_numerically
from .stability import compute_nogueira_stability, summarize_method_stability


def evaluate_unified_l2_logistic(
    x_train_sub: np.ndarray,
    y_train: np.ndarray,
    x_test_sub: np.ndarray,
    *,
    c_value: float = EVAL_LOGISTIC_C,
    seed: int = SEED,
) -> tuple[np.ndarray, np.ndarray]:
    """使用相同的下游固定 L2 逻辑回归在每折选出的 Top-8 特征上公平评估测试折预测。"""
    col_mean = x_train_sub.mean(axis=0)
    clf = LogisticRegression(
        C=float(c_value),
        l1_ratio=0.0,
        solver='lbfgs',
        class_weight='balanced',
        max_iter=EVAL_MAX_ITER,
        random_state=int(seed),
    ).fit(x_train_sub - col_mean, y_train)
    w = clf.coef_[0]
    b_d0 = float(clf.intercept_[0] - np.dot(col_mean, w))
    logits = np.clip(x_test_sub @ w + b_d0, -40.0, 40.0)
    probs = 1.0 / (1.0 + np.exp(-logits))
    preds = (logits >= 0.0).astype(int)
    return probs, preds


def _binary_classification_metrics(
    y_true: np.ndarray, scores: np.ndarray, preds: np.ndarray
) -> dict[str, float]:
    return {
        'Accuracy': float(accuracy_score(y_true, preds)),
        'AUROC': float(roc_auc_score(y_true, scores)),
        'AUPRC': float(average_precision_score(y_true, scores)),
        'Macro_F1': float(f1_score(y_true, preds, average='macro', zero_division=0)),
    }


def run_single_fold(split_id: int, cohort, train_idx: np.ndarray, test_idx: np.ndarray) -> dict:
    """在单折内独立完成端到端预处理、5 种特征选择器筛选与测试折评估。"""
    fold_data = prepare_fold_matrices(cohort, train_idx, test_idx)
    repeat_id = (split_id - 1) // FOLDS + 1
    fold_in_repeat = (split_id - 1) % FOLDS + 1

    fold_rows = []
    selected_by_method = {}

    for method in METHODS:
        selector_fn = SELECTOR_DISPATCH[method]
        res = selector_fn(fold_data.x_train, fold_data.y_train, fold_data.x_test, seed=SEED)
        top_local = res.local_top_indices
        if top_local.size != TOP_K:
            raise RuntimeError(f'{method} 在第 {split_id} 折未严格选出 {TOP_K} 个特征（实际 {top_local.size}）')

        eval_probs, eval_preds = evaluate_unified_l2_logistic(
            fold_data.x_train[:, top_local],
            fold_data.y_train,
            fold_data.x_test[:, top_local],
            seed=SEED,
        )
        unified_m = _binary_classification_metrics(fold_data.y_test, eval_probs, eval_preds)
        native_m = _binary_classification_metrics(
            fold_data.y_test, res.native_test_scores, res.native_test_preds
        )

        global_indices = fold_data.hvg_gene_indices[top_local]
        selected_by_method[method] = global_indices

        fold_rows.append(
            {
                'Split': int(split_id),
                'Repeat': int(repeat_id),
                'Fold': int(fold_in_repeat),
                'Method': method,
                'Method_Label': METHOD_LABELS[method],
                'N_Train': int(fold_data.y_train.size),
                'N_Test': int(fold_data.y_test.size),
                'Pos_Train': int(fold_data.y_train.sum()),
                'Pos_Test': int(fold_data.y_test.sum()),
                'D0_Train': int(fold_data.n_d0_train),
                'D0_Test': int(fold_data.n_d0_test),
                'Expressed_Genes_Train': int(fold_data.n_expressed_train),
                'HVG_Pool_Train': int(fold_data.hvg_gene_indices.size),
                'Nonzero_Candidates_Train': int(res.n_nonzero_candidates),
                'Selected_K': int(top_local.size),
                'Accuracy': unified_m['Accuracy'],
                'AUROC': unified_m['AUROC'],
                'AUPRC': unified_m['AUPRC'],
                'Macro_F1': unified_m['Macro_F1'],
                'Native_Accuracy': native_m['Accuracy'],
                'Native_AUROC': native_m['AUROC'],
                'Native_AUPRC': native_m['AUPRC'],
                'Native_Macro_F1': native_m['Macro_F1'],
                'Graph_Edges_Train': int(res.extra_diagnostics.get('graph_edges', 0)),
                'Solver_Steps': int(
                    res.extra_diagnostics.get('fista_iter', res.extra_diagnostics.get('rfe_steps', 0))
                ),
            }
        )

    return {
        'split_id': int(split_id),
        'rows': fold_rows,
        'selected_by_method': selected_by_method,
        'hvg_gene_indices': fold_data.hvg_gene_indices,
        'expressed_gene_indices': fold_data.expressed_gene_indices,
    }


def _fmt_mean_sd(mean_val: float, sd_val: float) -> str:
    return f'{mean_val:.3f} ± {sd_val:.3f}'


def _fmt_ci(est: float, lo: float, hi: float) -> str:
    return f'{est:.3f} [{lo:.3f}, {hi:.3f}]'


def run_benchmark(output_dir: Path, *, repeats: int, jobs: int) -> dict:
    """运行完整的 4×repeats 重复分层交叉验证基准对比实验并写出统计表与运行报告（不输出任何候选基因名单）。"""
    t_start = time.perf_counter()
    tables_dir = output_dir / 'tables'
    reports_dir = output_dir / 'reports'
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    # 1. 先执行图拉普拉斯 FISTA 求解器的数值梯度与 KKT 最优性检验
    grad_verification = verify_graph_solver_numerically(seed=SEED)

    # 2. 加载原始 22 文库定量输入并构建分层折下标
    cohort = load_raw_discovery_cohort()
    splits = make_cv_splits(cohort, repeats=repeats, seed=SEED)
    total_splits = len(splits)

    all_rows = []
    selections_per_method = {m: [None] * total_splits for m in METHODS}
    hvg_union_sets = []
    expressed_union_sets = []

    with parallel_config(backend='loky', inner_max_num_threads=1):
        with Parallel(n_jobs=int(jobs), return_as='generator_unordered') as parallel:
            tasks = (
                delayed(run_single_fold)(split_id, cohort, tr, te)
                for split_id, (tr, te) in enumerate(splits, start=1)
            )
            for done, result in enumerate(parallel(tasks), start=1):
                idx0 = result['split_id'] - 1
                all_rows.extend(result['rows'])
                for method in METHODS:
                    selections_per_method[method][idx0] = result['selected_by_method'][method]
                hvg_union_sets.append(result['hvg_gene_indices'])
                expressed_union_sets.append(result['expressed_gene_indices'])
                if done % 25 == 0 or done == total_splits:
                    print(f'Benchmark CV: {done}/{total_splits} folds completed', flush=True)

    # 3. 整理并写出 200 折逐折明细表
    fold_df = pd.DataFrame(all_rows)
    method_order = {m: i for i, m in enumerate(METHODS)}
    fold_df['_m_ord'] = fold_df['Method'].map(method_order)
    fold_df = fold_df.sort_values(['Split', '_m_ord']).drop(columns=['_m_ord']).reset_index(drop=True)
    fold_df.to_csv(tables_dir / 'cv_4x50_fold_metrics.tsv', sep='\t', index=False, float_format='%.8f')

    # 4. 整理并写出 4×50 CV 性能汇总表（cv_4x50_performance.tsv）
    perf_rows = []
    for method in METHODS:
        sub = fold_df.loc[fold_df['Method'].eq(method)]
        acc_m, acc_s = float(sub['Accuracy'].mean()), float(sub['Accuracy'].std(ddof=1))
        auc_m, auc_s = float(sub['AUROC'].mean()), float(sub['AUROC'].std(ddof=1))
        prc_m, prc_s = float(sub['AUPRC'].mean()), float(sub['AUPRC'].std(ddof=1))
        f1_m, f1_s = float(sub['Macro_F1'].mean()), float(sub['Macro_F1'].std(ddof=1))

        n_acc_m, n_acc_s = float(sub['Native_Accuracy'].mean()), float(sub['Native_Accuracy'].std(ddof=1))
        n_auc_m, n_auc_s = float(sub['Native_AUROC'].mean()), float(sub['Native_AUROC'].std(ddof=1))
        n_prc_m, n_prc_s = float(sub['Native_AUPRC'].mean()), float(sub['Native_AUPRC'].std(ddof=1))
        n_f1_m, n_f1_s = float(sub['Native_Macro_F1'].mean()), float(sub['Native_Macro_F1'].std(ddof=1))

        perf_rows.append(
            {
                'Method': method,
                'Method_Label': METHOD_LABELS[method],
                'N_Folds': int(len(sub)),
                'Top_K': TOP_K,
                'Accuracy_Mean_SD': _fmt_mean_sd(acc_m, acc_s),
                'AUROC_Mean_SD': _fmt_mean_sd(auc_m, auc_s),
                'AUPRC_Mean_SD': _fmt_mean_sd(prc_m, prc_s),
                'Macro_F1_Mean_SD': _fmt_mean_sd(f1_m, f1_s),
                'Accuracy_Mean': acc_m,
                'Accuracy_SD': acc_s,
                'AUROC_Mean': auc_m,
                'AUROC_SD': auc_s,
                'AUPRC_Mean': prc_m,
                'AUPRC_SD': prc_s,
                'Macro_F1_Mean': f1_m,
                'Macro_F1_SD': f1_s,
                'Native_Accuracy_Mean': n_acc_m,
                'Native_Accuracy_SD': n_acc_s,
                'Native_AUROC_Mean': n_auc_m,
                'Native_AUROC_SD': n_auc_s,
                'Native_AUPRC_Mean': n_prc_m,
                'Native_AUPRC_SD': n_prc_s,
                'Native_Macro_F1_Mean': n_f1_m,
                'Native_Macro_F1_SD': n_f1_s,
            }
        )
    perf_df = pd.DataFrame(perf_rows)
    perf_df.to_csv(tables_dir / 'cv_4x50_performance.tsv', sep='\t', index=False, float_format='%.6f')

    # 5. 计算跨折稳定性（两两 Jaccard 与 Nogueira 指数及 95% CI），保存分布数值供独立复绘（不含基因名称）
    hvg_universe = np.unique(np.concatenate(hvg_union_sets))
    expressed_universe = np.unique(np.concatenate(expressed_union_sets))

    stab_rows = []
    pairwise_jaccard_cols = {}
    nogueira_sensitivity = {}

    for method in METHODS:
        stats, jaccards = summarize_method_stability(selections_per_method[method], hvg_universe)
        pairwise_jaccard_cols[method] = jaccards

        # 额外核验若以全折表达基因并集作为特征全集 d 时 Nogueira 指数的稳健性
        z_expr = np.zeros((total_splits, expressed_universe.size), dtype=np.float64)
        for fold_i, g_idx in enumerate(selections_per_method[method]):
            pos = np.searchsorted(expressed_universe, g_idx)
            z_expr[fold_i, pos] = 1.0
        nog_expr = compute_nogueira_stability(z_expr)
        nogueira_sensitivity[method] = {
            'd_hvg_union': int(hvg_universe.size),
            'phi_hvg_union': stats['Nogueira_Stability'],
            'd_expressed_union': int(expressed_universe.size),
            'phi_expressed_union': nog_expr['nogueira_phi'],
        }

        stab_rows.append(
            {
                'Method': method,
                'Method_Label': METHOD_LABELS[method],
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

    stab_df = pd.DataFrame(stab_rows)
    stab_df.to_csv(tables_dir / 'cv_4x50_stability.tsv', sep='\t', index=False, float_format='%.6f')
    pd.DataFrame(pairwise_jaccard_cols).to_csv(
        tables_dir / 'cv_4x50_pairwise_jaccard.tsv.gz', sep='\t', index=False, float_format='%.6f'
    )

    elapsed = float(time.perf_counter() - t_start)
    report = {
        'experiment': 'benchmark_4x50_leakage_free_feature_selectors',
        'candidate_gene_list_exported': False,
        'elapsed_seconds': round(elapsed, 3),
        'environment': {
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'scikit-learn': sklearn.__version__,
        },
        'protocol': {
            'cohort': 'GSE252027 included fibroblast libraries (n=22)',
            'day_counts': {str(k): int((cohort.days == k).sum()) for k in sorted(set(cohort.days))},
            'positive_class': f'Active transition days {list(POSITIVE_DAYS)} (n=10)',
            'negative_class': f'Baseline/non-active days {list(NEGATIVE_DAYS)} (n=12)',
            'baseline_anchor_day': f'D{BASELINE_DAY} in-fold training mean subtraction + training SD scaling (with_mean=False)',
            'leakage_boundary': (
                '100% end-to-end zero leakage: per-fold training mean effective length, '
                f'per-sample log2(CPM+1), training-fold expression filter (count>={MIN_COUNT} in >={MIN_TRAIN_LIBRARIES} train libs), '
                f'training-fold unsupervised Top-{HVG_TOP_N} HVG, training-fold D0 centering & scaling, '
                f'training-fold graph W/L construction, strict Top-{TOP_K} selection, unified L2 logistic evaluation (C={EVAL_LOGISTIC_C})'
            ),
            'cv_folds': FOLDS,
            'cv_repeats': int(repeats),
            'total_splits': total_splits,
            'seed': SEED,
            'top_k': TOP_K,
        },
        'hyperparameters': {
            'LASSO': {'C': LOGISTIC_C, 'l1_ratio': 1.0, 'class_weight': 'balanced'},
            'ElasticNet': {'C': LOGISTIC_C, 'l1_ratio': 0.5, 'class_weight': 'balanced'},
            'RandomForest': {
                'n_estimators': RF_N_ESTIMATORS,
                'max_features': RF_MAX_FEATURES,
                'class_weight': 'balanced',
            },
            'SVM_RFE': {
                'C': SVM_C,
                'schedule': '20% drop (>64) -> step 4 (64..24) -> step 1 (24..8)',
                'class_weight': 'balanced',
            },
            'Graph_EN': {
                'C': GRAPH_C,
                'l1_ratio': GRAPH_L1_RATIO,
                'lambda_graph': GRAPH_LAMBDA,
                'k_neighbors': GRAPH_KNN,
                'min_corr': GRAPH_MIN_CORR,
                'solver': 'Vectorized FISTA with adaptive gradient restart',
            },
        },
        'graph_solver_verification': grad_verification,
        'nogueira_universe_sensitivity': nogueira_sensitivity,
    }
    (reports_dir / 'benchmark_summary.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + '\n', encoding='utf-8'
    )
    print(f'Benchmark completed in {elapsed:.2f}s -> {output_dir}', flush=True)
    return report
