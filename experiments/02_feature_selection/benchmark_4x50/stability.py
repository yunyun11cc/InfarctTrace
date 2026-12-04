"""跨折特征选择稳定性定量诊断：两两 Jaccard 指数与 Nogueira 稳定性指数（含 95% CI）。

参考文献：
Nogueira, S., Sechidis, K., & Brown, G. (2018). On the Stability of Feature Selection Algorithms.
Journal of Machine Learning Research, 18(174), 1-54.
"""

import numpy as np


Z_95 = 1.959963984540054


def compute_pairwise_jaccard(selection_matrix: np.ndarray) -> np.ndarray:
    """向量化计算 M 个特征子集之间全部 M*(M-1)/2 对两两 Jaccard 指数。"""
    z = np.asarray(selection_matrix, dtype=float)
    m, _ = z.shape
    if m < 2:
        raise ValueError('至少需要 2 个折才能计算跨折两两 Jaccard 指数')

    intersections = z @ z.T
    row_sizes = z.sum(axis=1)
    unions = row_sizes[:, None] + row_sizes[None, :] - intersections

    tri_r, tri_c = np.triu_indices(m, k=1)
    inter_pairs = intersections[tri_r, tri_c]
    union_pairs = unions[tri_r, tri_c]
    jaccards = np.where(union_pairs > 0.0, inter_pairs / union_pairs, 1.0)
    return jaccards


def compute_nogueira_stability(selection_matrix: np.ndarray) -> dict[str, float]:
    """按 Nogueira et al. (2018) 定理 3 与命题 5 计算稳定性估计值、渐近标准误与 95% 置信区间。"""
    z = np.asarray(selection_matrix, dtype=float)
    m, d = z.shape
    if m < 2 or d < 2:
        raise ValueError(f'选择矩阵维度无效：(M={m}, d={d})')

    k_m = z.sum(axis=1)
    k_bar = float(k_m.mean())
    if k_bar <= 0.0 or k_bar >= d:
        raise ValueError(f'平均选中特征数 k_bar={k_bar} 超出有效范围 (0, {d})')

    denom = (k_bar / d) * (1.0 - k_bar / d)
    p_hat = z.mean(axis=0)
    s_f2 = (m / (m - 1.0)) * p_hat * (1.0 - p_hat)
    phi_hat = float(1.0 - (float(s_f2.mean()) / denom))

    phi_rows = (1.0 / denom) * (
        (z @ p_hat) / d
        - (k_m * k_bar) / (d * d)
        + (phi_hat / 2.0) * ((2.0 * k_m * k_bar) / (d * d) - (k_m / d) - (k_bar / d) + 1.0)
    )
    phi_bar = float(phi_rows.mean())
    var_hat = float((4.0 / (m * m)) * np.sum(np.square(phi_rows - phi_bar)))
    se_hat = float(np.sqrt(max(var_hat, 0.0)))

    ci_low = float(phi_hat - Z_95 * se_hat)
    ci_high = float(phi_hat + Z_95 * se_hat)
    return {
        'nogueira_phi': phi_hat,
        'nogueira_var': var_hat,
        'nogueira_se': se_hat,
        'nogueira_ci95_low': ci_low,
        'nogueira_ci95_high': ci_high,
        'M_folds': int(m),
        'd_features': int(d),
        'k_mean': k_bar,
    }


def summarize_method_stability(
    selected_global_sets: list[np.ndarray],
    universe_indices: np.ndarray,
) -> tuple[dict[str, float | int], np.ndarray]:
    """将单种方法在 M 折选出的全局特征编号映射为二值选择矩阵并计算全套稳定性指标（不输出基因名称）。"""
    universe = np.unique(np.asarray(universe_indices, dtype=int))
    m = len(selected_global_sets)
    d = universe.size
    z = np.zeros((m, d), dtype=np.float64)

    for fold_i, g_idx in enumerate(selected_global_sets):
        positions = np.searchsorted(universe, np.asarray(g_idx, dtype=int))
        if not np.array_equal(universe[positions], np.asarray(g_idx, dtype=int)):
            raise ValueError('存在未包含在候选特征全集中的入选下标')
        z[fold_i, positions] = 1.0

    jaccards = compute_pairwise_jaccard(z)
    nog = compute_nogueira_stability(z)

    col_counts = z.sum(axis=0)
    ever_selected = int(np.count_nonzero(col_counts > 0))
    selected_over_50pct = int(np.count_nonzero(col_counts >= 0.5 * m))
    selected_over_80pct = int(np.count_nonzero(col_counts >= 0.8 * m))
    max_freq = float(col_counts.max() / m)
    zero_overlap_ratio = float(np.mean(jaccards == 0.0))

    stats = {
        'M_folds': m,
        'Top_K': int(round(nog['k_mean'])),
        'Candidate_Universe_d': int(d),
        'Pairwise_Pairs': int(jaccards.size),
        'Pairwise_Jaccard_Mean': float(jaccards.mean()),
        'Pairwise_Jaccard_SD': float(jaccards.std(ddof=1)),
        'Pairwise_Jaccard_Median': float(np.median(jaccards)),
        'Pairwise_Jaccard_Q25': float(np.quantile(jaccards, 0.25)),
        'Pairwise_Jaccard_Q75': float(np.quantile(jaccards, 0.75)),
        'Zero_Overlap_Pair_Ratio': zero_overlap_ratio,
        'Nogueira_Stability': nog['nogueira_phi'],
        'Nogueira_SE': nog['nogueira_se'],
        'Nogueira_CI95_Low': nog['nogueira_ci95_low'],
        'Nogueira_CI95_High': nog['nogueira_ci95_high'],
        'Distinct_Selected_Features': ever_selected,
        'Features_Freq_GE_50pct': selected_over_50pct,
        'Features_Freq_GE_80pct': selected_over_80pct,
        'Max_Single_Feature_Freq': max_freq,
    }
    return stats, jaccards
