"""PR 2026 (Xiaojian Ding et al.) 多层次集成特征选择（MEFS）忠实复现。

参考文献：
Ding, X., Wang, X., Chen, S., & Wang, K. (2026).
Multi-level ensemble feature selection for omics data.
Pattern Recognition, 173, 112809.

核心流程（全部严格封装在单折训练矩阵 x_train, y_train 内部，严禁触碰测试折）：
1. 折内无泄露 Top-300 单变量 F-score 预筛 + 折内零均值单位方差标准化（Section 4.1–4.2）；
2. ELM 随机特征映射生成 M 个 Sigmoid 隐层投影空间 H^1..H^M（Section 3.2, Eq. 1–2，
   按 1/sqrt(d) 缩放输入权重防止 300 维 Sigmoid 饱和）；
3. 样本层多样性筛选 CPSC（Algorithm 1, Eq. 3–4）：两级密度峰值聚类（小样本高斯核密度），
   从 M=100 个投影空间中选出 m1=20 个异质投影空间；
4. 核层多样性筛选（Section 3.4, Eq. 5–6）：构造核矩阵 K_z = H^z (H^z)^T，
   按奇异值离散度 U_z = -log_N(sqrt(lambda_1) / sum_j sqrt(lambda_j)) in [0, 1] 选出 m2=5 个核；
5. 基选择器 LSELMR（Ref [8]）：在每个核上求解正则化最小二乘核 ELM (K + I/C)^{-1} y，
   精确计算留一特征后的输出权重平方范数 ||beta^{(-j)}||_2^2 作为特征重要性得分 w_j；
6. 三种共识聚合策略（Section 3.5, Algorithms 2–3）：
   - EFS-RA：每步 RFE 基于 Borda 排名计数求和，逐一淘汰得分最低特征；
   - EFS-SA：每步 RFE 对各基选择器得分向量做 L2 归一化后取均值，逐一淘汰得分最低特征；
   - EFS-IA：m2 个基选择器各自独立完成 RFE 得到 Top-n 排名子集，统计所有两两交集频次并排序。
"""

from dataclasses import dataclass
import time

import numpy as np
from scipy.spatial.distance import cdist

from .config import (
    CPSC_SELECT_M1,
    DPC_DC_PCT_SAMPLE,
    DPC_DC_PCT_SPACE,
    EFS_IA_SUBSET_N,
    ELM_HIDDEN_L,
    ELM_INIT_M,
    KERNEL_SELECT_M2,
    LSKELM_C,
    PRESELECT_TOP_N,
    SEED,
    TOP_K,
)


@dataclass(frozen=True)
class MEFSPreparedEnsemble:
    """单折内部经预筛、随机映射、CPSC 与核层筛选后的共享集成组件。"""

    preselected_local_indices: np.ndarray  # 相对于 3,907 HVG 矩阵的列下标 (d_pre,)
    x_pre_std: np.ndarray                  # 折内零均值单位方差标准化矩阵 (N, d_pre)
    y_pm1: np.ndarray                      # {-1.0, +1.0} 目标向量 (N,)
    selected_A: np.ndarray                 # 核层选出的 m2 组输入权重 (m2, d_pre, L)
    selected_b: np.ndarray                 # 核层选出的 m2 组隐层偏置 (m2, L)
    cpsc_indices: np.ndarray               # 样本层选出的 m1 个投影空间编号
    kernel_indices: np.ndarray             # 核层从 m1 中选出的 m2 个空间编号
    kernel_diversity_all: np.ndarray       # m1 个候选核的多样性得分 U_z in [0, 1]
    kernel_diversity_selected: np.ndarray  # 选出的 m2 个核的多样性得分
    prep_elapsed_sec: float                # 共享前置阶段耗时（秒）


@dataclass(frozen=True)
class MEFSSelectionOutput:
    """单个 MEFS 聚合变体在单折训练集上的筛选结果与诊断信息。"""

    method: str
    local_top_indices: np.ndarray          # 相对于 3,907 HVG 矩阵的 Top-K 列下标（升序）
    ordered_top_indices: np.ndarray        # 按重要性降序排列的 Top-K 列下标
    elapsed_sec: float                     # 该聚合变体独立阶段耗时（秒）
    mean_abs_corr_top_k: float             # 选中 Top-K 特征在训练集上的平均两两 |Pearson r|


def in_fold_f_score_preselect(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    top_n: int = PRESELECT_TOP_N,
) -> tuple[np.ndarray, np.ndarray]:
    """严格基于单折训练集执行单变量 ANOVA F-score 预筛与零均值单位方差标准化。"""
    x = np.asarray(x_train, dtype=np.float64)
    y = np.asarray(y_train, dtype=int).ravel()
    n_samples, n_features = x.shape

    pos_mask = y == 1
    neg_mask = y == 0
    n_pos = int(pos_mask.sum())
    n_neg = int(neg_mask.sum())
    if n_pos < 2 or n_neg < 2:
        raise ValueError(f'训练折每类样本数至少需 >= 2 才能计算 ANOVA F-score（当前 pos={n_pos}, neg={n_neg}）')

    k_select = min(int(top_n), n_features)
    x_pos = x[pos_mask]
    x_neg = x[neg_mask]

    mean_all = x.mean(axis=0)
    mean_pos = x_pos.mean(axis=0)
    mean_neg = x_neg.mean(axis=0)

    ss_between = n_pos * np.square(mean_pos - mean_all) + n_neg * np.square(mean_neg - mean_all)
    ss_within = np.square(x_pos - mean_pos).sum(axis=0) + np.square(x_neg - mean_neg).sum(axis=0)

    ms_between = ss_between  # df_between = 2 - 1 = 1
    ms_within = ss_within / float(n_samples - 2)

    f_scores = np.where(ms_within > 1e-12, ms_between / np.maximum(ms_within, 1e-12), 0.0)
    f_scores = np.where(np.isfinite(f_scores), f_scores, 0.0)

    order = np.lexsort((np.arange(n_features), -f_scores))[:k_select]
    pre_indices = np.sort(order)

    x_sub = x[:, pre_indices]
    col_mean = x_sub.mean(axis=0, keepdims=True)
    col_std = x_sub.std(axis=0, ddof=0, keepdims=True)
    safe_std = np.where(col_std > 1e-12, col_std, 1.0)
    x_std = np.ascontiguousarray((x_sub - col_mean) / safe_std, dtype=np.float64)
    return pre_indices, x_std


def generate_elm_projections(
    x_std: np.ndarray,
    *,
    n_projections: int = ELM_INIT_M,
    n_hidden: int = ELM_HIDDEN_L,
    seed: int = SEED,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """生成 M 个 Sigmoid ELM 随机特征映射及其隐层输出矩阵 H^1..H^M。"""
    rng = np.random.default_rng(int(seed))
    n_samples, d = x_std.shape
    scale = 1.0 / np.sqrt(float(max(d, 1)))

    A_all = rng.uniform(-scale, scale, size=(int(n_projections), d, int(n_hidden)))
    b_all = rng.uniform(0.0, 1.0, size=(int(n_projections), int(n_hidden)))

    # Z[m, n, l] = sum_d x_std[n, d] * A_all[m, d, l] + b_all[m, l]
    Z_all = np.einsum('nd,mdl->mnl', x_std, A_all, optimize=True) + b_all[:, None, :]
    H_all = 1.0 / (1.0 + np.exp(-np.clip(Z_all, -40.0, 40.0)))
    if H_all.shape != (int(n_projections), n_samples, int(n_hidden)):
        raise RuntimeError(f'ELM 隐层矩阵维度异常：{H_all.shape}')
    return H_all, A_all, b_all


def density_peak_clustering_rank(
    points: np.ndarray,
    *,
    dc_percentile: float = 20.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """密度峰值聚类（DPC，Rodriguez & Laio 2014 小样本高斯核密度版）。

    返回按 gamma = rho * delta 降序排列的点下标（并列时优先 rho 较大者，再按索引破并列），
    以及 (rho, delta, gamma)。
    """
    pts = np.asarray(points, dtype=np.float64)
    n_pts = pts.shape[0]
    if n_pts < 2:
        idx = np.arange(n_pts, dtype=int)
        ones = np.ones(n_pts, dtype=np.float64)
        return idx, ones, ones, ones

    dist = cdist(pts, pts, metric='euclidean')
    tri_d = dist[np.triu_indices(n_pts, k=1)]
    dc = float(np.percentile(tri_d, float(dc_percentile)))
    if dc <= 1e-12:
        dc = max(float(tri_d.mean()), 1e-6)

    # 高斯核局部密度（不含自身 j == i）
    rho = np.exp(-np.square(dist / dc)).sum(axis=1) - 1.0
    delta = np.empty(n_pts, dtype=np.float64)
    for i in range(n_pts):
        higher = rho > rho[i]
        if np.any(higher):
            delta[i] = float(dist[i, higher].min())
        else:
            delta[i] = float(dist[i].max())

    gamma = rho * delta
    ranked_idx = np.lexsort((np.arange(n_pts), -rho, -gamma))
    return ranked_idx, rho, delta, gamma


def cpsc_select_spaces(
    H_all: np.ndarray,
    *,
    m1: int = CPSC_SELECT_M1,
    dc_pct_sample: float = DPC_DC_PCT_SAMPLE,
    dc_pct_space: float = DPC_DC_PCT_SPACE,
) -> np.ndarray:
    """Algorithm 1: 级联投影空间聚类（CPSC），从 M 个投影空间中筛选 m1 个样本层异质空间。"""
    n_proj = H_all.shape[0]
    m1_eff = min(int(m1), n_proj)

    centers = np.empty((n_proj, H_all.shape[2]), dtype=np.float64)
    for k in range(n_proj):
        order_k, _, _, _ = density_peak_clustering_rank(H_all[k], dc_percentile=dc_pct_sample)
        centers[k] = H_all[k, order_k[0]]

    space_order, _, _, _ = density_peak_clustering_rank(centers, dc_percentile=dc_pct_space)
    return space_order[:m1_eff]


def compute_kernel_diversity(H: np.ndarray) -> float:
    """计算单个隐层矩阵对应核矩阵 K = H H^T 的谱多样性得分 U in [0, 1]（Eq. 5–6 修正版）。"""
    n_samples = H.shape[0]
    K = H @ H.T
    eigvals = np.linalg.eigvalsh(K)
    max_eig = float(max(eigvals[-1], 0.0))
    if max_eig <= 1e-12:
        return 0.0
    eigvals = np.where(eigvals > 1e-12 * max_eig, eigvals, 0.0)
    sv = np.sqrt(eigvals)
    sv_sum = float(sv.sum())
    if sv_sum <= 1e-12:
        return 0.0
    r = float(sv[-1]) / sv_sum
    r = float(np.clip(r, 1.0 / float(n_samples), 1.0))
    u_val = float(-np.log(r) / np.log(float(n_samples)))
    return float(np.clip(u_val, 0.0, 1.0))


def kernel_diversity_select(
    H_m1: np.ndarray,
    *,
    m2: int = KERNEL_SELECT_M2,
) -> tuple[np.ndarray, np.ndarray]:
    """Section 3.4: 基于核谱多样性得分从 m1 个候选空间中选出 m2 个最优核。"""
    n_cand = H_m1.shape[0]
    m2_eff = min(int(m2), n_cand)
    u_scores = np.array([compute_kernel_diversity(H_m1[z]) for z in range(n_cand)], dtype=np.float64)
    order = np.lexsort((np.arange(n_cand), -u_scores))[:m2_eff]
    return order, u_scores


def prepare_mefs_ensemble(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    preselect_top_n: int = PRESELECT_TOP_N,
    n_hidden: int = ELM_HIDDEN_L,
    n_projections: int = ELM_INIT_M,
    m1: int = CPSC_SELECT_M1,
    m2: int = KERNEL_SELECT_M2,
    dc_pct_sample: float = DPC_DC_PCT_SAMPLE,
    dc_pct_space: float = DPC_DC_PCT_SPACE,
    seed: int = SEED,
) -> MEFSPreparedEnsemble:
    """在单折训练集内部完成预筛、ELM 随机投影、CPSC 样本层筛选与核层谱多样性筛选。"""
    t0 = time.perf_counter()
    pre_indices, x_std = in_fold_f_score_preselect(x_train, y_train, top_n=preselect_top_n)
    H_all, A_all, b_all = generate_elm_projections(
        x_std, n_projections=n_projections, n_hidden=n_hidden, seed=seed
    )
    cpsc_idx = cpsc_select_spaces(
        H_all, m1=m1, dc_pct_sample=dc_pct_sample, dc_pct_space=dc_pct_space
    )
    H_m1 = H_all[cpsc_idx]
    k_sub_idx, u_all = kernel_diversity_select(H_m1, m2=m2)

    final_proj_idx = cpsc_idx[k_sub_idx]
    y_pm1 = np.where(np.asarray(y_train, dtype=int).ravel() == 1, 1.0, -1.0)
    elapsed = float(time.perf_counter() - t0)

    return MEFSPreparedEnsemble(
        preselected_local_indices=pre_indices,
        x_pre_std=x_std,
        y_pm1=y_pm1,
        selected_A=np.ascontiguousarray(A_all[final_proj_idx], dtype=np.float64),
        selected_b=np.ascontiguousarray(b_all[final_proj_idx], dtype=np.float64),
        cpsc_indices=cpsc_idx,
        kernel_indices=final_proj_idx,
        kernel_diversity_all=u_all,
        kernel_diversity_selected=u_all[k_sub_idx],
        prep_elapsed_sec=elapsed,
    )


def lskelm_leave_one_out_scores(
    x_sub: np.ndarray,
    y_pm1: np.ndarray,
    A_sub: np.ndarray,
    b_vec: np.ndarray,
    *,
    c_reg: float = LSKELM_C,
) -> np.ndarray:
    """基选择器 LSELMR 单步精确打分：对每个当前特征 j，计算移除特征 j 后的 LSKELM 输出权重平方范数。

    返回向量 w (p,)，其中 w[j] = ||beta^{(-j)}||_2^2。
    w[j] 越大说明移除特征 j 后模型拟合 y 所需权重范数越大（泛化退化越严重），即特征 j 越重要；
    argmin(w) 对应移除后剩余子集权重范数最小的最不重要特征。
    """
    n_samples, p = x_sub.shape
    Z = x_sub @ A_sub + b_vec[None, :]  # (N, L)
    # 留一特征隐层净输入：Z_minus[j, n, l] = Z[n, l] - x_sub[n, j] * A_sub[j, l]
    Z_minus = Z[None, :, :] - x_sub.T[:, :, None] * A_sub[:, None, :]
    H_minus = 1.0 / (1.0 + np.exp(-np.clip(Z_minus, -40.0, 40.0)))  # (p, N, L)

    K_minus = np.matmul(H_minus, np.swapaxes(H_minus, 1, 2))  # (p, N, N)
    eye_reg = (1.0 / float(c_reg)) * np.eye(n_samples, dtype=np.float64)
    K_reg = K_minus + eye_reg[None, :, :]

    y_batch = np.broadcast_to(y_pm1[None, :, None], (p, n_samples, 1))
    alpha_minus = np.linalg.solve(K_reg, y_batch)[..., 0]  # (p, N)

    # 由 (K_minus + I/C) alpha_minus = y 得 alpha_minus^T K_minus alpha_minus = alpha_minus^T y - ||alpha_minus||^2 / C
    scores = alpha_minus @ y_pm1 - (1.0 / float(c_reg)) * np.sum(alpha_minus * alpha_minus, axis=1)
    return np.maximum(scores, 0.0)


def _mean_abs_pairwise_corr(x_train: np.ndarray, local_indices: np.ndarray) -> float:
    """计算选中 Top-K 特征在单折训练集上的平均两两 |Pearson r|，用于内部冗余度诊断。"""
    sub = x_train[:, local_indices]
    k = sub.shape[1]
    if k < 2:
        return 0.0
    centered = sub - sub.mean(axis=0, keepdims=True)
    norms = np.linalg.norm(centered, axis=0)
    unit = np.zeros_like(centered)
    valid = norms > 1e-12
    unit[:, valid] = centered[:, valid] / norms[valid]
    corr = np.abs(unit.T @ unit)
    tri_vals = corr[np.triu_indices(k, k=1)]
    return float(tri_vals.mean())


def _run_efs_ra(
    prep: MEFSPreparedEnsemble,
    x_train_full: np.ndarray,
    *,
    top_k: int = TOP_K,
    c_reg: float = LSKELM_C,
) -> MEFSSelectionOutput:
    """Algorithm 2: EFS-RA（Borda 排名计数聚合 + 精确 1-by-1 RFE）。"""
    t0 = time.perf_counter()
    d_pre = prep.x_pre_std.shape[1]
    m2 = prep.selected_A.shape[0]
    active = np.arange(d_pre, dtype=int)

    while active.size > 1:
        p = active.size
        x_sub = prep.x_pre_std[:, active]
        borda = np.zeros(p, dtype=np.float64)
        for i in range(m2):
            w_i = lskelm_leave_one_out_scores(
                x_sub, prep.y_pm1, prep.selected_A[i, active, :], prep.selected_b[i], c_reg=c_reg
            )
            # 得分从高到低排序：第 1 名得 p 分，第 2 名得 p-1 分，...，最后一名得 1 分
            order_desc = np.lexsort((active, -w_i))
            ranks = np.empty(p, dtype=np.float64)
            ranks[order_desc] = np.arange(p, 0, -1, dtype=np.float64)
            borda += ranks

        # 淘汰 Borda 总分最低的特征（并列时按原始下标确定性破并列）
        worst_pos = int(np.lexsort((active, borda))[0])
        if active.size <= top_k:
            # 仅剩 top_k 个时记录精确排序，继续逐一淘汰至 1 个以获得完整降序
            break
        active = np.delete(active, worst_pos)

    # 对最后 top_k 个特征继续逐一淘汰以获得精确降序排名
    eliminated_tail = []
    while active.size > 1:
        p = active.size
        x_sub = prep.x_pre_std[:, active]
        borda = np.zeros(p, dtype=np.float64)
        for i in range(m2):
            w_i = lskelm_leave_one_out_scores(
                x_sub, prep.y_pm1, prep.selected_A[i, active, :], prep.selected_b[i], c_reg=c_reg
            )
            order_desc = np.lexsort((active, -w_i))
            ranks = np.empty(p, dtype=np.float64)
            ranks[order_desc] = np.arange(p, 0, -1, dtype=np.float64)
            borda += ranks
        worst_pos = int(np.lexsort((active, borda))[0])
        eliminated_tail.append(int(active[worst_pos]))
        active = np.delete(active, worst_pos)

    eliminated_tail.append(int(active[0]))
    ordered_pre = np.array(eliminated_tail[::-1][:top_k], dtype=int)
    ordered_local = prep.preselected_local_indices[ordered_pre]
    sorted_local = np.sort(ordered_local)
    elapsed = float(time.perf_counter() - t0)

    return MEFSSelectionOutput(
        method='PR2026_EFS_RA',
        local_top_indices=sorted_local,
        ordered_top_indices=ordered_local,
        elapsed_sec=elapsed,
        mean_abs_corr_top_k=_mean_abs_pairwise_corr(x_train_full, sorted_local),
    )


def _run_efs_sa(
    prep: MEFSPreparedEnsemble,
    x_train_full: np.ndarray,
    *,
    top_k: int = TOP_K,
    c_reg: float = LSKELM_C,
) -> MEFSSelectionOutput:
    """Algorithm 3: EFS-SA（L2 归一化得分均值聚合 + 精确 1-by-1 RFE）。"""
    t0 = time.perf_counter()
    d_pre = prep.x_pre_std.shape[1]
    m2 = prep.selected_A.shape[0]
    active = np.arange(d_pre, dtype=int)
    eliminated_tail = []

    while active.size > 1:
        p = active.size
        x_sub = prep.x_pre_std[:, active]
        w_sum = np.zeros(p, dtype=np.float64)
        for i in range(m2):
            w_i = lskelm_leave_one_out_scores(
                x_sub, prep.y_pm1, prep.selected_A[i, active, :], prep.selected_b[i], c_reg=c_reg
            )
            norm_i = float(np.linalg.norm(w_i))
            if norm_i > 1e-12:
                w_sum += w_i / norm_i
        w_consensus = w_sum / float(m2)
        worst_pos = int(np.lexsort((active, w_consensus))[0])
        if active.size <= top_k:
            eliminated_tail.append(int(active[worst_pos]))
        active = np.delete(active, worst_pos)

    eliminated_tail.append(int(active[0]))
    ordered_pre = np.array(eliminated_tail[::-1][:top_k], dtype=int)
    ordered_local = prep.preselected_local_indices[ordered_pre]
    sorted_local = np.sort(ordered_local)
    elapsed = float(time.perf_counter() - t0)

    return MEFSSelectionOutput(
        method='PR2026_EFS_SA',
        local_top_indices=sorted_local,
        ordered_top_indices=ordered_local,
        elapsed_sec=elapsed,
        mean_abs_corr_top_k=_mean_abs_pairwise_corr(x_train_full, sorted_local),
    )


def _run_efs_ia(
    prep: MEFSPreparedEnsemble,
    x_train_full: np.ndarray,
    *,
    top_k: int = TOP_K,
    subset_n: int = EFS_IA_SUBSET_N,
    c_reg: float = LSKELM_C,
) -> MEFSSelectionOutput:
    """Section 3.5.3: EFS-IA（各基选择器独立 RFE 后对 Top-n 排名子集做两两交集频次聚合）。"""
    t0 = time.perf_counter()
    d_pre = prep.x_pre_std.shape[1]
    m2 = prep.selected_A.shape[0]
    n_sub = min(max(int(subset_n), int(top_k)), d_pre)

    member_rankings = []
    for i in range(m2):
        active = np.arange(d_pre, dtype=int)
        eliminated = []
        while active.size > 1:
            x_sub = prep.x_pre_std[:, active]
            w_i = lskelm_leave_one_out_scores(
                x_sub, prep.y_pm1, prep.selected_A[i, active, :], prep.selected_b[i], c_reg=c_reg
            )
            worst_pos = int(np.lexsort((active, w_i))[0])
            eliminated.append(int(active[worst_pos]))
            active = np.delete(active, worst_pos)
        eliminated.append(int(active[0]))
        full_ranking = eliminated[::-1]
        member_rankings.append(full_ranking[:n_sub])

    # 计算所有两两子集 v_a ∩ v_b (a < b) 的出现频次（若某特征出现在 k 个子集中，则在两两交集中出现 C(k,2) 次）
    freq_in_T = np.zeros(d_pre, dtype=int)
    best_pos = np.full(d_pre, d_pre + 1, dtype=int)
    sum_pos = np.zeros(d_pre, dtype=int)
    count_in_v = np.zeros(d_pre, dtype=int)

    for ranking in member_rankings:
        for pos, feat in enumerate(ranking):
            count_in_v[feat] += 1
            if pos < best_pos[feat]:
                best_pos[feat] = pos
            sum_pos[feat] += pos

    for feat in range(d_pre):
        c = count_in_v[feat]
        if c >= 2:
            freq_in_T[feat] = c * (c - 1) // 2

    # 按 T 中频次降序；频次并列时按原始排名子集中的最佳位置升序（再按平均位置与索引破并列）
    mean_pos = np.where(count_in_v > 0, sum_pos / np.maximum(count_in_v, 1), float(d_pre + 1))
    order = np.lexsort((np.arange(d_pre), mean_pos, best_pos, -freq_in_T))
    ordered_pre = order[:top_k]
    ordered_local = prep.preselected_local_indices[ordered_pre]
    sorted_local = np.sort(ordered_local)
    elapsed = float(time.perf_counter() - t0)

    return MEFSSelectionOutput(
        method='PR2026_EFS_IA',
        local_top_indices=sorted_local,
        ordered_top_indices=ordered_local,
        elapsed_sec=elapsed,
        mean_abs_corr_top_k=_mean_abs_pairwise_corr(x_train_full, sorted_local),
    )


def run_all_mefs_variants(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    top_k: int = TOP_K,
    preselect_top_n: int = PRESELECT_TOP_N,
    n_hidden: int = ELM_HIDDEN_L,
    n_projections: int = ELM_INIT_M,
    m1: int = CPSC_SELECT_M1,
    m2: int = KERNEL_SELECT_M2,
    c_reg: float = LSKELM_C,
    seed: int = SEED,
) -> tuple[MEFSPreparedEnsemble, dict[str, MEFSSelectionOutput]]:
    """在单折训练集上执行共享前置层 + 全部 3 个 MEFS 聚合变体（EFS-RA, EFS-SA, EFS-IA）。"""
    prep = prepare_mefs_ensemble(
        x_train,
        y_train,
        preselect_top_n=preselect_top_n,
        n_hidden=n_hidden,
        n_projections=n_projections,
        m1=m1,
        m2=m2,
        seed=seed,
    )
    outputs = {
        'PR2026_EFS_RA': _run_efs_ra(prep, x_train, top_k=top_k, c_reg=c_reg),
        'PR2026_EFS_SA': _run_efs_sa(prep, x_train, top_k=top_k, c_reg=c_reg),
        'PR2026_EFS_IA': _run_efs_ia(prep, x_train, top_k=top_k, c_reg=c_reg),
    }
    return prep, outputs
