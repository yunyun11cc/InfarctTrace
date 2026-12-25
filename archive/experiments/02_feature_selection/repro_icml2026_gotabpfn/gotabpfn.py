"""ICML 2026 GOTabPFN（GO-LR + NSC-pSP + 冻结 TabPFN）与 Top-8 原始基因反推核心实现。

严格对照论文 arXiv:2606.05441v2（Algorithm 1 & Algorithm 2）及官方参考仓库
zadid6pretam/GOTabPFN 实现，并针对 InfarctTrace 极小样本（n_train = 16–17）
做无泄露边界保护：
1. GO-LR（Graph-guided Ordering with Local Refinement）：
   - K-Means 样本聚类（k=2，若任意簇样本数 < min_cluster_size 自动回退 k=1 全局图）；
   - 簇内特征相异度图 G_c = 1 - |corr(X^{(c)})|（对称、对角置 0）；
   - NNPath（TSP-path 贪心初始化）+ 方向选择 + SweepRefine（MinLA 相邻交换精炼）；
   - 质心反距离加权平均秩整合为全局排列 Pi*，并导出相邻相异度向量 deltas。
2. NSC-pSP（Neuro-Inspired Subunit Compression）：
   - 基于中心化 Gram 矩阵估计 PCA 本征维度 d_hat_PCA(tau)；
   - 按 M = clip(ceil(2 * d_hat), M_min, min(M_max, m)) 确定 Token 数；
   - 按 equal_mass / uniform / largest_jump 切分为 M 个连续段 S_t；
   - 段内 CPU SVD 提取第一主成分 PC1（SegPCA），按段内均值相关性固定唯一符号。
3. 冻结 TabPFN-2.5 骨干与评测 B（Top-8 原始基因反推）：
   - 在折内 Z_train 上用标准化 L2 逻辑回归系数绝对值选出 Top-8 Token 段；
   - 每段分别按 Top-1 PCA Loading 与 Segment Medoid/Hub 反推 1 个原始基因。
"""

from dataclasses import dataclass
import math
import time

import numpy as np
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from .config import (
    EVAL_LOGISTIC_C,
    EVAL_MAX_ITER,
    GOLR_DIRECTION_SELECT,
    GOLR_K,
    GOLR_MIN_CLUSTER_SIZE,
    GOLR_REFINE_PASSES,
    NSC_BYPASS_M_LEQ,
    NSC_L_MIN,
    NSC_M_MAX,
    NSC_M_MIN,
    NSC_M_RULE,
    NSC_SEGMENTATION,
    NSC_TAU,
    TABPFN_DEVICE,
    TABPFN_SEED,
)


@dataclass(frozen=True)
class GOLRResult:
    """GO-LR 特征排序输出（100% 折内训练集拟合）。"""

    pi_star: np.ndarray              # shape (m,), int64 全局特征排列
    deltas: np.ndarray               # shape (m-1,), float32 相邻过渡相异度
    k_requested: int
    k_used: int
    fallback_to_global: bool
    cluster_sizes: tuple[int, ...]
    cluster_weights: np.ndarray
    elapsed_sec: float


@dataclass(frozen=True)
class NSCPspModel:
    """NSC-pSP 局部压缩模型（仅依赖折内训练集，支持纯前向 transform）。"""

    pi_star: np.ndarray              # shape (m,), int64
    segments: tuple[tuple[int, int], ...]
    mus: tuple[np.ndarray, ...]      # 每段训练均值，shape (|S_t|,)
    v1s: tuple[np.ndarray, ...]      # 每段 PC1 载荷方向，shape (|S_t|,)
    d_hat_pca: int
    m_tokens: int
    idf: float
    elapsed_sec: float


@dataclass(frozen=True)
class Top8InversionResult:
    """评测 B：基于 GO-LR + NSC-pSP 的原始 Top-8 基因反推结果。"""

    token_scores: np.ndarray         # shape (M,), float64 L2 |coef|
    top_token_indices: np.ndarray    # shape (top_k,), int64
    loading_local_indices: np.ndarray
    medoid_local_indices: np.ndarray
    loading_mean_abs_corr: float
    medoid_mean_abs_corr: float
    elapsed_sec: float


def pairwise_correlation_dissimilarity(x: np.ndarray) -> np.ndarray:
    """计算特征间相关性相异度矩阵 G_ij = 1 - |corr(i, j)|（对称、对角置 0，float32）。"""
    x_arr = np.asarray(x, dtype=np.float64)
    n, m = x_arr.shape
    if n < 2:
        g = np.ones((m, m), dtype=np.float32)
        np.fill_diagonal(g, 0.0)
        return g

    xc = x_arr - x_arr.mean(axis=0, keepdims=True)
    std = np.sqrt(np.mean(xc * xc, axis=0, keepdims=True))
    valid = std > 1e-12
    safe_std = np.where(valid, std, 1.0)
    z = np.where(valid, xc / safe_std, 0.0).astype(np.float32, copy=False)

    corr = (z.T @ z) / np.float32(n)
    np.abs(corr, out=corr)
    np.clip(corr, 0.0, 1.0, out=corr)
    g = (np.float32(1.0) - corr)
    g = np.float32(0.5) * (g + g.T)
    np.fill_diagonal(g, 0.0)
    return g


def compute_mean_abs_corr(x_train: np.ndarray, local_indices: np.ndarray) -> float:
    """计算选中基因子集在折内训练集上的两两平均绝对相关系数 |r|（去对角上三角均值）。"""
    idx = np.asarray(local_indices, dtype=int)
    if idx.size < 2:
        return 0.0
    sub = np.asarray(x_train[:, idx], dtype=np.float64)
    xc = sub - sub.mean(axis=0, keepdims=True)
    std = np.sqrt(np.mean(xc * xc, axis=0, keepdims=True))
    valid = std > 1e-12
    safe_std = np.where(valid, std, 1.0)
    z = np.where(valid, xc / safe_std, 0.0)
    corr = np.clip(np.abs((z.T @ z) / float(sub.shape[0])), 0.0, 1.0)
    tri_r, tri_c = np.triu_indices(idx.size, k=1)
    return float(np.mean(corr[tri_r, tri_c]))


def dispersion_cost(g: np.ndarray, order: np.ndarray) -> float:
    """计算 MinLA 离散度目标 D_G(pi) = sum_{i<j} w_ij * |pos_i - pos_j|。"""
    ord_arr = np.asarray(order, dtype=np.int64)
    m = ord_arr.size
    pos = np.empty(m, dtype=np.float64)
    pos[ord_arr] = np.arange(m, dtype=np.float64)
    total = 0.0
    for i in range(m - 1):
        diff = np.abs(pos[i] - pos[i + 1:])
        total += float(np.dot(g[i, i + 1:].astype(np.float64, copy=False), diff))
    return total


def nn_path(g: np.ndarray) -> np.ndarray:
    """GO-LR 最近邻 TSP-path 初始化（从行和最小的特征出发贪心访问最近未访问邻居）。"""
    m = g.shape[0]
    row_sums = g.sum(axis=1, dtype=np.float64)
    start = int(np.argmin(row_sums))

    visited = np.zeros(m, dtype=bool)
    order = np.empty(m, dtype=np.int64)
    order[0] = start
    visited[start] = True
    cur = start

    inf_val = np.float32(np.inf)
    for step in range(1, m):
        row = g[cur].copy()
        row[visited] = inf_val
        nxt = int(np.argmin(row))
        order[step] = nxt
        visited[nxt] = True
        cur = nxt

    return order


def refine_order(
    g: np.ndarray,
    order: np.ndarray,
    *,
    direction_select: bool = True,
    passes: int = 1,
) -> np.ndarray:
    """GO-LR 局部精炼：方向选择 + P 轮相邻交换扫描（与官方 SweepRefine 数学等价）。"""
    ord_arr = np.asarray(order, dtype=np.int64).copy()
    m = ord_arr.size
    if passes <= 0 or m < 2:
        return ord_arr

    if direction_select:
        rev = ord_arr[::-1].copy()
        if dispersion_cost(g, rev) < dispersion_cost(g, ord_arr):
            ord_arr = rev

    # 对称图 G 恒满足 diff_uv[u] + diff_uv[v] = 0，故 right_term = (row_sum[u] - row_sum[v]) - left_term
    # 从而 delta = left_term - right_term = 2 * left_term - (row_sum[u] - row_sum[v])
    row_sums = g.sum(axis=1, dtype=np.float64)

    for _ in range(int(passes)):
        improved = False
        for t in range(m - 1):
            u = int(ord_arr[t])
            v = int(ord_arr[t + 1])
            if t > 0:
                left = ord_arr[:t]
                left_term = float(np.sum(g[u, left], dtype=np.float64) - np.sum(g[v, left], dtype=np.float64))
            else:
                left_term = 0.0
            delta = 2.0 * left_term - (row_sums[u] - row_sums[v])
            if delta < -1e-12:
                ord_arr[t] = v
                ord_arr[t + 1] = u
                improved = True
        if not improved:
            break

    return ord_arr


def fit_golr(
    x_train: np.ndarray,
    *,
    k: int = GOLR_K,
    min_cluster_size: int = GOLR_MIN_CLUSTER_SIZE,
    direction_select: bool = GOLR_DIRECTION_SELECT,
    refine_passes: int = GOLR_REFINE_PASSES,
    seed: int = TABPFN_SEED,
) -> GOLRResult:
    """在折内训练集上执行 GO-LR 特征排序（Algorithm 1）。"""
    t0 = time.perf_counter()
    x_arr = np.asarray(x_train, dtype=np.float64)
    n, m = x_arr.shape

    fallback_to_global = False
    if k > 1 and n >= k * min_cluster_size:
        km = KMeans(n_clusters=int(k), random_state=int(seed), n_init=10)
        labels = km.fit_predict(x_arr)
        counts = np.bincount(labels, minlength=int(k))
        if int(counts.min()) < int(min_cluster_size):
            labels = np.zeros(n, dtype=np.int64)
            fallback_to_global = True
    else:
        labels = np.zeros(n, dtype=np.int64)
        fallback_to_global = (k > 1)

    unique_labels = np.unique(labels)
    k_used = int(unique_labels.size)

    local_orderings = []
    graphs = []
    centroids = []
    cluster_sizes = []

    for c_lbl in unique_labels:
        xc = x_arr[labels == c_lbl]
        cluster_sizes.append(int(xc.shape[0]))
        centroids.append(xc.mean(axis=0))
        g_c = pairwise_correlation_dissimilarity(xc)
        init_ord = nn_path(g_c)
        ref_ord = refine_order(
            g_c,
            init_ord,
            direction_select=direction_select,
            passes=refine_passes,
        )
        graphs.append(g_c)
        local_orderings.append(ref_ord)

    if k_used == 1:
        weights = np.array([1.0], dtype=np.float64)
        pi_star = local_orderings[0]
        w_bar = graphs[0]
    else:
        c_mat = np.vstack(centroids)
        diff = c_mat[:, None, :] - c_mat[None, :, :]
        dist_mat = np.sqrt(np.sum(diff * diff, axis=2))
        md = dist_mat + np.eye(k_used, dtype=np.float64)
        w_raw = 1.0 / md.mean(axis=1)
        weights = w_raw / (w_raw.sum() + 1e-12)

        avg_rank = np.zeros(m, dtype=np.float64)
        for c_i, ord_c in enumerate(local_orderings):
            pos = np.empty(m, dtype=np.float64)
            pos[ord_c] = np.arange(m, dtype=np.float64)
            avg_rank += weights[c_i] * pos

        pi_star = np.argsort(avg_rank, kind='mergesort').astype(np.int64)
        w_bar = np.zeros((m, m), dtype=np.float32)
        for c_i, g_c in enumerate(graphs):
            w_bar += np.float32(weights[c_i]) * g_c

    deltas = w_bar[pi_star[:-1], pi_star[1:]].astype(np.float32, copy=True)

    return GOLRResult(
        pi_star=pi_star,
        deltas=deltas,
        k_requested=int(k),
        k_used=k_used,
        fallback_to_global=bool(fallback_to_global),
        cluster_sizes=tuple(cluster_sizes),
        cluster_weights=weights,
        elapsed_sec=float(time.perf_counter() - t0),
    )


def estimate_d_hat_pca(x_train: np.ndarray, *, tau: float = NSC_TAU, eps: float = 1e-12) -> int:
    """HDLSS 安全 PCA 本征维度估计：通过 n×n Gram 矩阵特征值累计方差 >= tau（Eq. 18-20）。"""
    x_arr = np.asarray(x_train, dtype=np.float64)
    n, m = x_arr.shape
    if n <= 1 or m <= 0:
        return 1
    xc = x_arr - x_arr.mean(axis=0, keepdims=True)
    gram = (xc @ xc.T) / float(max(1, n - 1))
    evals = np.linalg.eigvalsh(gram)
    evals = np.maximum(evals, 0.0)[::-1]
    total = float(evals.sum())
    if total <= eps:
        return 1
    cum = np.cumsum(evals / (total + eps))
    k = int(np.searchsorted(cum, float(tau))) + 1
    return max(1, min(k, int(cum.size)))


def choose_nsc_m(
    m: int,
    d_hat: int,
    *,
    m_rule: str = NSC_M_RULE,
    m_min: int = NSC_M_MIN,
    m_max: int = NSC_M_MAX,
    bypass_if_m_leq: int = NSC_BYPASS_M_LEQ,
    gamma: float = 2.0,
    beta: float = 0.5,
) -> tuple[int, float]:
    """按论文 Eq. 21 选择 NSC Token 数量 M 与本征维比 IDF = d_hat / m。"""
    idf = float(d_hat) / float(m) if m > 0 else 1.0
    if m <= bypass_if_m_leq:
        return int(m), idf

    rule = m_rule.lower()
    if rule == 'default':
        m_raw = math.ceil(2.0 * float(d_hat))
    elif rule == 'gamma':
        m_raw = math.ceil(float(gamma) * float(d_hat))
    elif rule == 'idf':
        m_raw = math.ceil((1.0 + float(beta) * (1.0 - idf)) * float(d_hat))
    else:
        raise ValueError(f'未知 m_rule: {m_rule}')

    m_clip = max(int(m_min), min(int(m_max), min(int(m), int(m_raw))))
    return int(m_clip), idf


def _segment_uniform(m: int, n_segments: int) -> list[tuple[int, int]]:
    s = int(math.ceil(m / n_segments))
    segs = []
    for t in range(n_segments):
        a = t * s
        b = min((t + 1) * s, m)
        if a < b:
            segs.append((a, b))
    return segs


def _segment_equal_mass(
    deltas: np.ndarray,
    m: int,
    n_segments: int,
    *,
    l_min: int = NSC_L_MIN,
    eps: float = 1e-12,
) -> list[tuple[int, int]]:
    """与官方 gotabpfn.py `_segment_equal_mass` 一致的过渡感知等质量切块（Eq. 15）。"""
    d_pos = np.maximum(np.asarray(deltas, dtype=np.float64), 0.0)
    c = np.zeros(m, dtype=np.float64)
    c[1:] = np.cumsum(d_pos)
    total = float(c[-1])
    if total <= eps:
        return _segment_uniform(m, n_segments)

    targets = [(k / n_segments) * total for k in range(1, n_segments)]
    cuts: list[int] = []
    last = 0
    for tgt in targets:
        t = int(np.searchsorted(c, tgt))
        t = max(1, min(m - 1, t))
        t = max(last + l_min, t)
        if (m - t) < l_min:
            break
        cuts.append(t)
        last = t

    cuts = sorted(set(cuts))
    segs: list[tuple[int, int]] = []
    prev = 0
    for t in cuts:
        segs.append((prev, t))
        prev = t
    segs.append((prev, m))
    return segs


def _segment_largest_jump(
    deltas: np.ndarray,
    m: int,
    n_segments: int,
    *,
    l_min: int = NSC_L_MIN,
) -> list[tuple[int, int]]:
    d_arr = np.asarray(deltas, dtype=np.float64)
    if d_arr.size == 0:
        return [(0, m)]
    idx = np.argsort(-d_arr, kind='mergesort')
    cuts: list[int] = []
    for t0 in idx.tolist():
        t = t0 + 1
        if t < l_min or (m - t) < l_min:
            continue
        if all(abs(t - c) >= l_min for c in cuts):
            cuts.append(t)
        if len(cuts) >= (n_segments - 1):
            break
    cuts.sort()
    segs: list[tuple[int, int]] = []
    prev = 0
    for t in cuts:
        segs.append((prev, t))
        prev = t
    segs.append((prev, m))
    return segs if len(segs) >= 2 else _segment_uniform(m, n_segments)


def _fit_segment_pc1(x_seg: np.ndarray, eps: float = 1e-12) -> tuple[np.ndarray, np.ndarray]:
    """在 CPU 上通过 SVD 拟合单段 PC1 方向，并按段内样本均值相关性确定唯一符号。"""
    x_arr = np.asarray(x_seg, dtype=np.float64)
    mu = x_arr.mean(axis=0)
    xc = x_arr - mu
    d = xc.shape[1]
    if d == 1:
        return mu, np.ones(1, dtype=np.float64)

    _, _, vt = np.linalg.svd(xc, full_matrices=False)
    v1 = vt[0].copy()

    # 确定性符号约定（论文 Section 3.2 & gotabpfn.py `_fit_pc1`）
    scores = xc @ v1
    ref = xc.mean(axis=1)
    if float(np.mean(scores * ref)) < 0.0:
        v1 = -v1

    norm_v = float(np.linalg.norm(v1))
    if norm_v > eps:
        v1 = v1 / norm_v
    return mu, v1


def fit_nsc_psp(
    x_train: np.ndarray,
    pi_star: np.ndarray,
    deltas: np.ndarray,
    *,
    tau: float = NSC_TAU,
    m_rule: str = NSC_M_RULE,
    m_min: int = NSC_M_MIN,
    m_max: int = NSC_M_MAX,
    bypass_if_m_leq: int = NSC_BYPASS_M_LEQ,
    segmentation: str = NSC_SEGMENTATION,
    l_min: int = NSC_L_MIN,
) -> tuple[NSCPspModel, np.ndarray]:
    """拟合 NSC-pSP 压缩器并返回模型与折内训练 Token 矩阵 Z_train (n_train, M)。"""
    t0 = time.perf_counter()
    x_arr = np.asarray(x_train, dtype=np.float64)
    pi = np.asarray(pi_star, dtype=np.int64)
    m = x_arr.shape[1]

    d_hat = estimate_d_hat_pca(x_arr, tau=tau)
    m_target, idf = choose_nsc_m(
        m,
        d_hat,
        m_rule=m_rule,
        m_min=m_min,
        m_max=m_max,
        bypass_if_m_leq=bypass_if_m_leq,
    )

    seg_mode = segmentation.lower()
    if seg_mode == 'uniform':
        segs = _segment_uniform(m, m_target)
    elif seg_mode == 'equal_mass':
        segs = _segment_equal_mass(deltas, m, m_target, l_min=l_min)
    elif seg_mode == 'largest_jump':
        segs = _segment_largest_jump(deltas, m, m_target, l_min=l_min)
    else:
        raise ValueError(f'未知 segmentation: {segmentation}')

    x_ord = x_arr[:, pi]
    mus: list[np.ndarray] = []
    v1s: list[np.ndarray] = []
    tokens: list[np.ndarray] = []

    for a, b in segs:
        x_seg = x_ord[:, a:b]
        mu, v1 = _fit_segment_pc1(x_seg)
        mus.append(mu)
        v1s.append(v1)
        tokens.append((x_seg - mu) @ v1)

    z_train = np.column_stack(tokens).astype(np.float64, copy=False)
    model = NSCPspModel(
        pi_star=pi,
        segments=tuple(segs),
        mus=tuple(mus),
        v1s=tuple(v1s),
        d_hat_pca=int(d_hat),
        m_tokens=len(segs),
        idf=float(idf),
        elapsed_sec=float(time.perf_counter() - t0),
    )
    return model, z_train


def transform_nsc_psp(model: NSCPspModel, x: np.ndarray) -> np.ndarray:
    """使用折内拟合的 NSC-pSP 参数对任意样本（如测试折）做纯前向压缩映射。"""
    x_arr = np.asarray(x, dtype=np.float64)
    x_ord = x_arr[:, model.pi_star]
    tokens = []
    for (a, b), mu, v1 in zip(model.segments, model.mus, model.v1s):
        tokens.append((x_ord[:, a:b] - mu) @ v1)
    return np.column_stack(tokens).astype(np.float64, copy=False)


def evaluate_frozen_tabpfn(
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_test: np.ndarray,
    *,
    device: str = TABPFN_DEVICE,
    seed: int = TABPFN_SEED,
) -> tuple[np.ndarray, np.ndarray, float]:
    """调用冻结的 TabPFN-v2（开源权重，本地离线可复现）做折内上下文拟合与测试折前向推理。

    说明：tabpfn 10.3.0 中 ModelVersion.V2_5 需要交互式 Prior Labs 账号登录授权，
    因此采用完全开源、无需登录且本地离线确定性的 ModelVersion.V2（Prior-Labs/TabPFN-v2-clf）。
    当输入特征维数超过 v2 默认上限（500）时显式开启 ignore_pretraining_limits=True。
    """
    from tabpfn import TabPFNClassifier
    from tabpfn.constants import ModelVersion

    t0 = time.perf_counter()
    x_tr = np.asarray(x_train, dtype=np.float32)
    x_te = np.asarray(x_test, dtype=np.float32)
    extra_kwargs = {'ignore_pretraining_limits': True} if x_tr.shape[1] > 500 else {}
    clf = TabPFNClassifier.create_default_for_version(
        ModelVersion.V2,
        device=device,
        random_state=int(seed),
        **extra_kwargs,
    )
    clf.fit(x_tr, np.asarray(y_train, dtype=np.int64))
    probs = clf.predict_proba(x_te)[:, 1].astype(np.float64)
    preds = (probs >= 0.5).astype(int)
    elapsed = float(time.perf_counter() - t0)
    return probs, preds, elapsed


def evaluate_scaled_l2_logistic(
    z_train: np.ndarray,
    y_train: np.ndarray,
    z_test: np.ndarray,
    *,
    c_value: float = EVAL_LOGISTIC_C,
    seed: int = TABPFN_SEED,
) -> tuple[np.ndarray, np.ndarray, float]:
    """在折内标准化后的 Token 矩阵上运行固定 L2 逻辑回归（评测 A 归因剥离）。"""
    t0 = time.perf_counter()
    scaler = StandardScaler()
    zt_tr = scaler.fit_transform(np.asarray(z_train, dtype=np.float64))
    zt_te = scaler.transform(np.asarray(z_test, dtype=np.float64))
    clf = LogisticRegression(
        C=float(c_value),
        solver='lbfgs',
        max_iter=EVAL_MAX_ITER,
        random_state=int(seed),
    )
    clf.fit(zt_tr, np.asarray(y_train, dtype=int))
    probs = clf.predict_proba(zt_te)[:, 1].astype(np.float64)
    preds = (probs >= 0.5).astype(int)
    elapsed = float(time.perf_counter() - t0)
    return probs, preds, elapsed


def invert_top_k_genes(
    x_train: np.ndarray,
    y_train: np.ndarray,
    z_train: np.ndarray,
    nsc_model: NSCPspModel,
    *,
    top_k: int = 8,
    c_value: float = EVAL_LOGISTIC_C,
    seed: int = TABPFN_SEED,
) -> Top8InversionResult:
    """评测 B：由折内 L2 |coef| 选出 Top-K Token 段，再映射回原始基因（Loading / Medoid）。"""
    t0 = time.perf_counter()
    scaler = StandardScaler()
    zt = scaler.fit_transform(np.asarray(z_train, dtype=np.float64))
    clf = LogisticRegression(
        C=float(c_value),
        solver='lbfgs',
        max_iter=EVAL_MAX_ITER,
        random_state=int(seed),
    )
    clf.fit(zt, np.asarray(y_train, dtype=int))
    token_scores = np.abs(clf.coef_.ravel()).astype(np.float64)

    n_tokens = token_scores.size
    if n_tokens < top_k:
        raise ValueError(f'NSC Token 数量 ({n_tokens}) 小于所需 Top-K ({top_k})')

    top_token_indices = np.argsort(-token_scores, kind='mergesort')[:top_k].astype(np.int64)

    loading_genes = np.empty(top_k, dtype=np.int64)
    medoid_genes = np.empty(top_k, dtype=np.int64)

    for idx_i, seg_id in enumerate(top_token_indices):
        a, b = nsc_model.segments[int(seg_id)]
        orig_indices = nsc_model.pi_star[a:b]
        v1 = nsc_model.v1s[int(seg_id)]

        # 变体 1：段内最大 |PC1 loading|
        best_load_pos = int(np.argmax(np.abs(v1)))
        loading_genes[idx_i] = int(orig_indices[best_load_pos])

        # 变体 2：段内结构中心（最高平均 |r| Hub / Medoid 基因）
        if orig_indices.size == 1:
            medoid_genes[idx_i] = int(orig_indices[0])
        else:
            sub = np.asarray(x_train[:, orig_indices], dtype=np.float64)
            xc = sub - sub.mean(axis=0, keepdims=True)
            std = np.sqrt(np.mean(xc * xc, axis=0, keepdims=True))
            valid = std > 1e-12
            safe_std = np.where(valid, std, 1.0)
            z_sub = np.where(valid, xc / safe_std, 0.0)
            abs_corr = np.clip(np.abs((z_sub.T @ z_sub) / float(sub.shape[0])), 0.0, 1.0)
            np.fill_diagonal(abs_corr, 0.0)
            best_medoid_pos = int(np.argmax(abs_corr.sum(axis=1)))
            medoid_genes[idx_i] = int(orig_indices[best_medoid_pos])

    loading_corr = compute_mean_abs_corr(x_train, loading_genes)
    medoid_corr = compute_mean_abs_corr(x_train, medoid_genes)

    return Top8InversionResult(
        token_scores=token_scores,
        top_token_indices=top_token_indices,
        loading_local_indices=loading_genes,
        medoid_local_indices=medoid_genes,
        loading_mean_abs_corr=loading_corr,
        medoid_mean_abs_corr=medoid_corr,
        elapsed_sec=float(time.perf_counter() - t0),
    )
