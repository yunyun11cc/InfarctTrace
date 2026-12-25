"""ICML 2026 GOTabPFN 在 4×50 零泄露考场中的评估引擎与全方法同口径合并汇总。"""

from importlib import import_module
import json
from pathlib import Path
import time

from joblib import Parallel, delayed, parallel_config
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm, spearmanr
import sklearn
from sklearn.metrics import adjusted_rand_score

_bench_eval = import_module('archive.experiments.02_feature_selection.benchmark_4x50.evaluate')
_bench_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
_bench_stab = import_module('archive.experiments.02_feature_selection.benchmark_4x50.stability')

_binary_classification_metrics = _bench_eval._binary_classification_metrics
evaluate_unified_l2_logistic = _bench_eval.evaluate_unified_l2_logistic
load_raw_discovery_cohort = _bench_prep.load_raw_discovery_cohort
make_cv_splits = _bench_prep.make_cv_splits
prepare_fold_matrices = _bench_prep.prepare_fold_matrices
summarize_method_stability = _bench_stab.summarize_method_stability

from .config import (
    BENCHMARK_OUT_DIR,
    EVAL_A_METHODS,
    EVAL_B_METHODS,
    EVAL_LOGISTIC_C,
    FOLDS,
    GOLR_DIRECTION_SELECT,
    GOLR_K,
    GOLR_MIN_CLUSTER_SIZE,
    GOLR_REFINE_PASSES,
    GOTABPFN_LABELS,
    MEFS_OUT_DIR,
    NSC_BYPASS_M_LEQ,
    NSC_L_MIN,
    NSC_M_MAX,
    NSC_M_MIN,
    NSC_M_RULE,
    NSC_SEGMENTATION,
    NSC_TAU,
    SEED,
    TABPFN_DEVICE,
    TABPFN_DIRECT_HVG_N,
    TABPFN_SEED,
    TOP_K,
)
from .gotabpfn import (
    evaluate_frozen_tabpfn,
    evaluate_scaled_l2_logistic,
    fit_golr,
    fit_nsc_psp,
    invert_top_k_genes,
    transform_nsc_psp,
)


def nogueira_two_sample_z_test(
    phi_a: float, se_a: float, phi_b: float, se_b: float
) -> tuple[float, float]:
    """按 Nogueira et al. (2018) 定理 5 执行两样本稳定性渐近双侧 Z 检验。"""
    denom = float(np.sqrt(max(se_a * se_a + se_b * se_b, 1e-18)))
    z_stat = float((phi_a - phi_b) / denom)
    p_val = float(2.0 * norm.sf(abs(z_stat)))
    return z_stat, p_val


def _fmt_mean_sd(mean_val: float, sd_val: float) -> str:
    return f'{mean_val:.3f} ± {sd_val:.3f}'


def _fmt_ci(est: float, lo: float, hi: float) -> str:
    return f'{est:.3f} [{lo:.3f}, {hi:.3f}]'


def _build_segment_id_vector(n_features: int, pi_star: np.ndarray, segments: tuple[tuple[int, int], ...]) -> np.ndarray:
    """将每个局部特征（0..m-1）映射到所属 NSC 切块编号（0..M-1）。"""
    seg_ids = np.empty(n_features, dtype=np.int32)
    for seg_i, (a, b) in enumerate(segments):
        seg_ids[pi_star[a:b]] = seg_i
    return seg_ids


def run_single_fold_gotabpfn(
    split_id: int,
    cohort,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    *,
    run_tabpfn: bool = True,
    run_direct_hvg2000: bool = True,
) -> dict:
    """单折端到端零泄露执行：折内预处理 + GO-LR + NSC-pSP + 评测 A（压缩分类）+ 评测 B（Top-8 反推）。"""
    fold_data = prepare_fold_matrices(cohort, train_idx, test_idx)
    repeat_id = (split_id - 1) // FOLDS + 1
    fold_in_repeat = (split_id - 1) % FOLDS + 1

    # 1. GO-LR 特征排序（100% 折内 x_train）
    golr = fit_golr(
        fold_data.x_train,
        k=GOLR_K,
        min_cluster_size=GOLR_MIN_CLUSTER_SIZE,
        direction_select=GOLR_DIRECTION_SELECT,
        refine_passes=GOLR_REFINE_PASSES,
        seed=TABPFN_SEED,
    )

    # 2. NSC-pSP 局部压缩（100% 折内 x_train 拟合，x_test 仅做前向映射）
    nsc_model, z_train = fit_nsc_psp(
        fold_data.x_train,
        golr.pi_star,
        golr.deltas,
        tau=NSC_TAU,
        m_rule=NSC_M_RULE,
        m_min=NSC_M_MIN,
        m_max=NSC_M_MAX,
        bypass_if_m_leq=NSC_BYPASS_M_LEQ,
        segmentation=NSC_SEGMENTATION,
        l_min=NSC_L_MIN,
    )
    z_test = transform_nsc_psp(nsc_model, fold_data.x_test)
    frontend_time = golr.elapsed_sec + nsc_model.elapsed_sec

    fold_rows: list[dict] = []
    selected_by_method: dict[str, np.ndarray] = {}

    def _base_row(method: str, top_k_val: int, elapsed_sec: float, mean_abs_corr: float | None = None) -> dict:
        return {
            'Split': int(split_id),
            'Repeat': int(repeat_id),
            'Fold': int(fold_in_repeat),
            'Method': method,
            'Method_Label': GOTABPFN_LABELS[method],
            'N_Train': int(fold_data.y_train.size),
            'N_Test': int(fold_data.y_test.size),
            'Pos_Train': int(fold_data.y_train.sum()),
            'Pos_Test': int(fold_data.y_test.sum()),
            'D0_Train': int(fold_data.n_d0_train),
            'D0_Test': int(fold_data.n_d0_test),
            'HVG_Pool_Train': int(fold_data.hvg_gene_indices.size),
            'Selected_K': int(top_k_val),
            'GOLR_K_Used': int(golr.k_used),
            'GOLR_Fallback_Global': int(golr.fallback_to_global),
            'NSC_d_hat_PCA': int(nsc_model.d_hat_pca),
            'NSC_M_Tokens': int(nsc_model.m_tokens),
            'GOLR_Time_Sec': golr.elapsed_sec,
            'NSC_Time_Sec': nsc_model.elapsed_sec,
            'Total_Fold_Time_Sec': float(elapsed_sec),
            'Mean_Abs_Corr_Top8': np.nan if mean_abs_corr is None else float(mean_abs_corr),
        }

    # --- 评测 A1：GO-LR + NSC-pSP → 冻结 TabPFN-2.5 ---
    if run_tabpfn:
        probs_tp, preds_tp, tp_sec = evaluate_frozen_tabpfn(
            z_train,
            fold_data.y_train,
            z_test,
            device=TABPFN_DEVICE,
            seed=TABPFN_SEED,
        )
        m_tp = _binary_classification_metrics(fold_data.y_test, probs_tp, preds_tp)
        row_tp = _base_row('GOTabPFN_TabPFN', nsc_model.m_tokens, frontend_time + tp_sec)
        row_tp.update(m_tp)
        fold_rows.append(row_tp)

    # --- 评测 A2：GO-LR + NSC-pSP → 固定 L2 逻辑回归（归因剥离） ---
    probs_l2, preds_l2, l2_sec = evaluate_scaled_l2_logistic(
        z_train,
        fold_data.y_train,
        z_test,
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )
    m_l2 = _binary_classification_metrics(fold_data.y_test, probs_l2, preds_l2)
    row_l2 = _base_row('GOTabPFN_L2', nsc_model.m_tokens, frontend_time + l2_sec)
    row_l2.update(m_l2)
    fold_rows.append(row_l2)

    # --- 评测 A3：折内无监督 Top-2000 HVG 直接输入冻结 TabPFN-2.5 ---
    if run_tabpfn and run_direct_hvg2000:
        fold_hvg2k = prepare_fold_matrices(cohort, train_idx, test_idx, hvg_top_n=TABPFN_DIRECT_HVG_N)
        probs_raw, preds_raw, raw_sec = evaluate_frozen_tabpfn(
            fold_hvg2k.x_train,
            fold_hvg2k.y_train,
            fold_hvg2k.x_test,
            device=TABPFN_DEVICE,
            seed=TABPFN_SEED,
        )
        m_raw = _binary_classification_metrics(fold_hvg2k.y_test, probs_raw, preds_raw)
        row_raw = _base_row('TabPFN_Direct_HVG2000', TABPFN_DIRECT_HVG_N, raw_sec)
        row_raw.update(m_raw)
        fold_rows.append(row_raw)

    # --- 评测 B：原始 Top-8 基因反推（Loading / Medoid）+ benchmark_4x50 统一固定 L2 评估 ---
    inv = invert_top_k_genes(
        fold_data.x_train,
        fold_data.y_train,
        z_train,
        nsc_model,
        top_k=TOP_K,
        c_value=EVAL_LOGISTIC_C,
        seed=SEED,
    )

    eval_b_specs = (
        ('GOTabPFN_Top8_Loading', inv.loading_local_indices, inv.loading_mean_abs_corr),
        ('GOTabPFN_Top8_Medoid', inv.medoid_local_indices, inv.medoid_mean_abs_corr),
    )
    for method, top_local, corr_val in eval_b_specs:
        if top_local.size != TOP_K:
            raise RuntimeError(f'{method} 在第 {split_id} 折未严格选出 {TOP_K} 个特征（实际 {top_local.size}）')
        probs_b, preds_b = evaluate_unified_l2_logistic(
            fold_data.x_train[:, top_local],
            fold_data.y_train,
            fold_data.x_test[:, top_local],
            c_value=EVAL_LOGISTIC_C,
            seed=SEED,
        )
        m_b = _binary_classification_metrics(fold_data.y_test, probs_b, preds_b)
        global_idx = fold_data.hvg_gene_indices[top_local]
        selected_by_method[method] = global_idx
        row_b = _base_row(method, TOP_K, frontend_time + inv.elapsed_sec, mean_abs_corr=corr_val)
        row_b.update(m_b)
        fold_rows.append(row_b)

    # 前端稳定性诊断所需信息（仅保存全局基因索引的排列与段编号，不保存基因名）
    global_pi_star = fold_data.hvg_gene_indices[golr.pi_star].astype(np.int32)
    local_seg_ids = _build_segment_id_vector(fold_data.hvg_gene_indices.size, golr.pi_star, nsc_model.segments)

    return {
        'split_id': int(split_id),
        'rows': fold_rows,
        'selected_by_method': selected_by_method,
        'hvg_gene_indices': fold_data.hvg_gene_indices.astype(np.int32),
        'global_pi_star': global_pi_star,
        'local_seg_ids': local_seg_ids,
        'golr_k_used': int(golr.k_used),
        'golr_fallback': bool(golr.fallback_to_global),
        'nsc_d_hat': int(nsc_model.d_hat_pca),
        'nsc_m_tokens': int(nsc_model.m_tokens),
    }


def diagnose_frontend_stability(fold_results: list[dict], *, max_pairs: int = 200, seed: int = SEED) -> dict:
    """量化 GO-LR 特征排序与 NSC-pSP 局部切分在极小样本跨折扰动下的自身稳定性。"""
    n_folds = len(fold_results)
    if n_folds < 2:
        return {}

    rng = np.random.default_rng(seed)
    all_pairs = [(i, j) for i in range(n_folds) for j in range(i + 1, n_folds)]
    if len(all_pairs) > max_pairs:
        chosen = rng.choice(len(all_pairs), size=max_pairs, replace=False)
        pairs = [all_pairs[int(idx)] for idx in chosen]
    else:
        pairs = all_pairs

    abs_spearman_vals = []
    adj_within_5_vals = []
    adj_within_10_vals = []
    nsc_ari_vals = []
    shared_hvg_counts = []

    # 预构建每折 gene -> rank 映射与 gene -> segment 映射
    rank_maps = []
    seg_maps = []
    for res in fold_results:
        pi_g = res['global_pi_star']
        rmap = {int(g): pos for pos, g in enumerate(pi_g)}
        rank_maps.append(rmap)
        hvg_g = res['hvg_gene_indices']
        sids = res['local_seg_ids']
        smap = {int(g): int(s) for g, s in zip(hvg_g, sids)}
        seg_maps.append(smap)

    for i, j in pairs:
        rmap_i, rmap_j = rank_maps[i], rank_maps[j]
        smap_i, smap_j = seg_maps[i], seg_maps[j]
        common_genes = sorted(set(rmap_i.keys()) & set(rmap_j.keys()))
        shared_hvg_counts.append(len(common_genes))
        if len(common_genes) < 10:
            continue

        r_i = np.array([rmap_i[g] for g in common_genes], dtype=np.float64)
        r_j = np.array([rmap_j[g] for g in common_genes], dtype=np.float64)
        rho = float(spearmanr(r_i, r_j).statistic)
        abs_spearman_vals.append(abs(rho))

        # 相邻对保留率：在折 i 中沿 pi* 相邻且均落在共享 HVG 中的基因对，在折 j 中距离 <= 5 / <= 10 的比例
        pi_i = fold_results[i]['global_pi_star']
        d_list = []
        for pos in range(pi_i.size - 1):
            ga, gb = int(pi_i[pos]), int(pi_i[pos + 1])
            if ga in rmap_j and gb in rmap_j:
                d_list.append(abs(rmap_j[ga] - rmap_j[gb]))
        if d_list:
            d_arr = np.asarray(d_list, dtype=np.int64)
            adj_within_5_vals.append(float(np.mean(d_arr <= 5)))
            adj_within_10_vals.append(float(np.mean(d_arr <= 10)))

        # NSC 切块一致性：共享 HVG 上的 Adjusted Rand Index
        seg_i = np.array([smap_i[g] for g in common_genes], dtype=np.int32)
        seg_j = np.array([smap_j[g] for g in common_genes], dtype=np.int32)
        nsc_ari_vals.append(float(adjusted_rand_score(seg_i, seg_j)))

    d_hats = [res['nsc_d_hat'] for res in fold_results]
    m_toks = [res['nsc_m_tokens'] for res in fold_results]
    k_useds = [res['golr_k_used'] for res in fold_results]
    fallbacks = [int(res['golr_fallback']) for res in fold_results]

    return {
        'n_sampled_fold_pairs': len(pairs),
        'shared_hvg_mean': float(np.mean(shared_hvg_counts)),
        'golr_abs_spearman_mean': float(np.mean(abs_spearman_vals)),
        'golr_abs_spearman_sd': float(np.std(abs_spearman_vals, ddof=1)) if len(abs_spearman_vals) > 1 else 0.0,
        'golr_adj_within_5_mean': float(np.mean(adj_within_5_vals)),
        'golr_adj_within_10_mean': float(np.mean(adj_within_10_vals)),
        'nsc_segment_ari_mean': float(np.mean(nsc_ari_vals)),
        'nsc_segment_ari_sd': float(np.std(nsc_ari_vals, ddof=1)) if len(nsc_ari_vals) > 1 else 0.0,
        'golr_k_used_mean': float(np.mean(k_useds)),
        'golr_fallback_to_global_rate': float(np.mean(fallbacks)),
        'nsc_d_hat_min': int(min(d_hats)),
        'nsc_d_hat_max': int(max(d_hats)),
        'nsc_d_hat_mean': float(np.mean(d_hats)),
        'nsc_m_tokens_min': int(min(m_toks)),
        'nsc_m_tokens_max': int(max(m_toks)),
        'nsc_m_tokens_mean': float(np.mean(m_toks)),
    }


def run_gotabpfn_benchmark(
    output_dir: Path,
    *,
    repeats: int,
    jobs: int,
    baseline_dir: Path = BENCHMARK_OUT_DIR,
    mefs_dir: Path = MEFS_OUT_DIR,
    run_tabpfn: bool = True,
    run_direct_hvg2000: bool = True,
) -> dict:
    """运行 ICML 2026 GOTabPFN 4×repeats 基准实验并与 5 基线 + PR 2026 MEFS 同口径合并对比。"""
    t_start = time.perf_counter()
    tables_dir = output_dir / 'tables'
    reports_dir = output_dir / 'reports'
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    cohort = load_raw_discovery_cohort()
    splits = make_cv_splits(cohort, repeats=repeats, seed=SEED)
    n_splits = len(splits)

    # 限制内部 BLAS / PyTorch 线程避免与 joblib 多进程争抢
    if jobs > 1:
        with parallel_config(backend='loky', inner_max_num_threads=1):
            fold_results = Parallel(n_jobs=jobs)(
                delayed(run_single_fold_gotabpfn)(
                    idx + 1,
                    cohort,
                    tr,
                    te,
                    run_tabpfn=run_tabpfn,
                    run_direct_hvg2000=run_direct_hvg2000,
                )
                for idx, (tr, te) in enumerate(splits)
            )
    else:
        fold_results = [
            run_single_fold_gotabpfn(
                idx + 1,
                cohort,
                tr,
                te,
                run_tabpfn=run_tabpfn,
                run_direct_hvg2000=run_direct_hvg2000,
            )
            for idx, (tr, te) in enumerate(splits)
        ]

    fold_results.sort(key=lambda item: item['split_id'])
    fold_rows = [row for res in fold_results for row in res['rows']]
    fold_df = pd.DataFrame(fold_rows)
    fold_df.to_csv(tables_dir / 'cv_4x50_gotabpfn_fold_metrics.tsv', sep='\t', index=False)

    # 1. 前端排序与切块稳定性诊断
    frontend_diag = diagnose_frontend_stability(fold_results, max_pairs=200, seed=SEED)

    # 2. 候选特征全集（200 折 HVG 并集，与 benchmark_4x50 严格同口径）
    universe = np.unique(np.concatenate([res['hvg_gene_indices'] for res in fold_results]))

    # 3. 汇总 GOTabPFN 性能表（评测 A + 评测 B）
    active_methods = [m for m in (EVAL_A_METHODS + EVAL_B_METHODS) if m in set(fold_df['Method'])]
    gotab_perf_rows = []
    for method in active_methods:
        sub = fold_df.loc[fold_df['Method'].eq(method)]
        acc_m, acc_s = float(sub['Accuracy'].mean()), float(sub['Accuracy'].std(ddof=1))
        auc_m, auc_s = float(sub['AUROC'].mean()), float(sub['AUROC'].std(ddof=1))
        ap_m, ap_s = float(sub['AUPRC'].mean()), float(sub['AUPRC'].std(ddof=1))
        f1_m, f1_s = float(sub['Macro_F1'].mean()), float(sub['Macro_F1'].std(ddof=1))
        t_m, t_s = float(sub['Total_Fold_Time_Sec'].mean()), float(sub['Total_Fold_Time_Sec'].std(ddof=1))
        is_eval_b = method in EVAL_B_METHODS
        corr_m = float(sub['Mean_Abs_Corr_Top8'].mean()) if is_eval_b else np.nan
        corr_s = float(sub['Mean_Abs_Corr_Top8'].std(ddof=1)) if is_eval_b else np.nan
        top_k_col = int(round(float(sub['Selected_K'].mean())))
        source_tag = 'ICML2026_GOTabPFN_EvalB' if is_eval_b else 'ICML2026_GOTabPFN_EvalA'
        gotab_perf_rows.append(
            {
                'Method': method,
                'Method_Label': GOTABPFN_LABELS[method],
                'Source': source_tag,
                'N_Folds': int(len(sub)),
                'Top_K': top_k_col,
                'Accuracy_Mean_SD': _fmt_mean_sd(acc_m, acc_s),
                'AUROC_Mean_SD': _fmt_mean_sd(auc_m, auc_s),
                'AUPRC_Mean_SD': _fmt_mean_sd(ap_m, ap_s),
                'Macro_F1_Mean_SD': _fmt_mean_sd(f1_m, f1_s),
                'Fold_Time_Sec_Mean_SD': _fmt_mean_sd(t_m, t_s),
                'Accuracy_Mean': acc_m,
                'Accuracy_SD': acc_s,
                'AUROC_Mean': auc_m,
                'AUROC_SD': auc_s,
                'AUPRC_Mean': ap_m,
                'AUPRC_SD': ap_s,
                'Macro_F1_Mean': f1_m,
                'Macro_F1_SD': f1_s,
                'Fold_Time_Sec_Mean': t_m,
                'Fold_Time_Sec_SD': t_s,
                'Mean_Abs_Corr_Top8_Mean': corr_m,
                'Mean_Abs_Corr_Top8_SD': corr_s,
            }
        )
    gotab_perf_df = pd.DataFrame(gotab_perf_rows)

    # 4. 汇总 GOTabPFN 评测 B 稳定性表与两两 Jaccard
    gotab_stab_rows = []
    jaccard_frames = []
    for method in EVAL_B_METHODS:
        selected_sets = [res['selected_by_method'][method] for res in fold_results]
        stats, jaccards = summarize_method_stability(selected_sets, universe)
        gotab_stab_rows.append(
            {
                'Method': method,
                'Method_Label': GOTABPFN_LABELS[method],
                'Source': 'ICML2026_GOTabPFN_EvalB',
                'M_Folds': stats['M_folds'],
                'Top_K': stats['Top_K'],
                'Candidate_Universe_d': stats['Candidate_Universe_d'],
                'Pairwise_Jaccard_Mean_SD': _fmt_mean_sd(
                    stats['Pairwise_Jaccard_Mean'], stats['Pairwise_Jaccard_SD']
                ),
                'Nogueira_Stability_CI95': _fmt_ci(
                    stats['Nogueira_Stability'], stats['Nogueira_CI95_Low'], stats['Nogueira_CI95_High']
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
        jaccard_frames.append(pd.DataFrame({'Method': method, 'Jaccard': jaccards.astype(np.float32)}))

    gotab_stab_df = pd.DataFrame(gotab_stab_rows)
    pd.concat(jaccard_frames, ignore_index=True).to_csv(
        tables_dir / 'cv_4x50_gotabpfn_pairwise_jaccard.tsv.gz',
        sep='\t',
        index=False,
        compression='gzip',
    )

    # 5. 读取既有 5 基线与 PR 2026 MEFS 汇总表并合并
    mefs_perf_all = pd.read_csv(mefs_dir / 'tables' / 'comparison_performance.tsv', sep='\t')
    mefs_stab_all = pd.read_csv(mefs_dir / 'tables' / 'comparison_stability.tsv', sep='\t')

    comp_perf_df = pd.concat([mefs_perf_all, gotab_perf_df], ignore_index=True)
    comp_perf_df.to_csv(tables_dir / 'comparison_performance.tsv', sep='\t', index=False)

    # 合并稳定性表并计算相对 Graph_EN、LASSO 与 PR2026_EFS_RA 的 Nogueira 显著性检验 P 值
    stab_base_cols = [
        'Method',
        'Method_Label',
        'Source',
        'M_Folds',
        'Top_K',
        'Candidate_Universe_d',
        'Pairwise_Jaccard_Mean_SD',
        'Nogueira_Stability_CI95',
        'Pairwise_Jaccard_Mean',
        'Pairwise_Jaccard_SD',
        'Pairwise_Jaccard_Median',
        'Pairwise_Jaccard_Q25',
        'Pairwise_Jaccard_Q75',
        'Zero_Overlap_Pair_Ratio',
        'Nogueira_Stability',
        'Nogueira_SE',
        'Nogueira_CI95_Low',
        'Nogueira_CI95_High',
        'Distinct_Selected_Features',
        'Features_Freq_GE_50pct',
        'Features_Freq_GE_80pct',
        'Max_Single_Feature_Freq',
    ]
    comp_stab_df = pd.concat([mefs_stab_all[stab_base_cols], gotab_stab_df[stab_base_cols]], ignore_index=True)

    refs = {
        'Graph_EN': comp_stab_df.loc[comp_stab_df['Method'].eq('Graph_EN')].iloc[0],
        'LASSO': comp_stab_df.loc[comp_stab_df['Method'].eq('LASSO')].iloc[0],
        'PR2026_EFS_RA': comp_stab_df.loc[comp_stab_df['Method'].eq('PR2026_EFS_RA')].iloc[0],
    }

    for ref_name, ref_row in refs.items():
        z_list, p_list = [], []
        ref_phi = float(ref_row['Nogueira_Stability'])
        ref_se = float(ref_row['Nogueira_SE'])
        for _, row in comp_stab_df.iterrows():
            if row['Method'] == ref_name:
                z_list.append(0.0)
                p_list.append(1.0)
            else:
                z_val, p_val = nogueira_two_sample_z_test(
                    float(row['Nogueira_Stability']),
                    float(row['Nogueira_SE']),
                    ref_phi,
                    ref_se,
                )
                z_list.append(z_val)
                p_list.append(p_val)
        comp_stab_df[f'Nogueira_Z_vs_{ref_name}'] = z_list
        comp_stab_df[f'Nogueira_P_vs_{ref_name}'] = p_list

    comp_stab_df.to_csv(tables_dir / 'comparison_stability.tsv', sep='\t', index=False)

    total_elapsed = float(time.perf_counter() - t_start)
    summary = {
        'experiment': 'ICML_2026_GOTabPFN_4x50_ZeroLeakage',
        'repeats': int(repeats),
        'folds_per_repeat': int(FOLDS),
        'total_folds': int(n_splits),
        'jobs': int(jobs),
        'seed': int(SEED),
        'top_k': int(TOP_K),
        'candidate_universe_d': int(universe.size),
        'total_wall_time_sec': total_elapsed,
        'hyperparameters': {
            'golr_k': GOLR_K,
            'golr_min_cluster_size': GOLR_MIN_CLUSTER_SIZE,
            'golr_metric': 'correlation',
            'golr_direction_select': GOLR_DIRECTION_SELECT,
            'golr_refine_passes': GOLR_REFINE_PASSES,
            'nsc_tau': NSC_TAU,
            'nsc_m_rule': NSC_M_RULE,
            'nsc_m_min': NSC_M_MIN,
            'nsc_m_max': NSC_M_MAX,
            'nsc_segmentation': NSC_SEGMENTATION,
            'nsc_l_min': NSC_L_MIN,
            'tabpfn_device': TABPFN_DEVICE,
            'tabpfn_seed': TABPFN_SEED,
            'tabpfn_direct_hvg_n': TABPFN_DIRECT_HVG_N,
        },
        'frontend_stability_diagnostics': frontend_diag,
        'versions': {
            'numpy': np.__version__,
            'scipy': scipy.__version__,
            'sklearn': sklearn.__version__,
            'pandas': pd.__version__,
        },
    }
    (reports_dir / 'gotabpfn_run_summary.json').write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding='utf-8',
    )
    return summary
