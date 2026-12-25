"""折内零泄露 AG-NSGA-II 特征选择器（凝聚聚类初筛 + 双目标 NSGA-II 演化）。

严格保证：
1. 仅接收当前外折的训练矩阵与训练标签 (x_train, y_train)，绝不触碰外层测试折 (x_test, y_test)；
2. 第一阶段（AG）：在折内 Top-3,907 HVG 上按绝对相关距离 1 - |r| 执行 UPGMA 凝聚聚类，
   压缩至 ag_n_clusters（默认 250）个簇，每簇按折内单变量 ANOVA F 统计量选取 1 个代表特征；
3. 第二阶段（NSGA-II）：在压缩后的候选池上执行双目标遗传演化，硬约束 1 <= |S| <= max_genes (8)：
   - 目标 1：最小化折内重复分层交叉验证分类误差 0.5 * ((1 - Acc) + (1 - AUROC))
            （基于折内固定 L2 逻辑回归 C=1.0, class_weight='balanced'）；
   - 目标 2：最小化选中基因数量 |S|；
4. 确定性 Pareto 前沿定选：从最终 Rank-0 Pareto 前沿中选取目标 1 最小（即折内验证准确率/AUROC 最高）者，
   平局取基因数 |S| 更少者，再平局按规范升序基因下标字典序破并列。
"""

from dataclasses import dataclass
import time

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.model_selection import RepeatedStratifiedKFold

from .config import (
    AG_LINKAGE_METHOD,
    AG_N_CLUSTERS,
    NSGA2_CROSSOVER_PROB,
    NSGA2_INNER_CV_FOLDS,
    NSGA2_INNER_CV_REPEATS,
    NSGA2_INNER_L2_C,
    NSGA2_MAX_GENES,
    NSGA2_MUTATION_PROB,
    NSGA2_N_GEN,
    NSGA2_POP_SIZE,
    SEED,
)


@dataclass(frozen=True)
class AGNSGA2Result:
    """单折 AG-NSGA-II 特征选择输出与诊断元数据。"""

    local_selected_indices: np.ndarray
    ag_cluster_rep_indices: np.ndarray
    selected_k: int
    ag_n_clusters_actual: int
    pareto_front_size: int
    best_inner_cv_error: float
    best_inner_cv_acc: float
    best_inner_cv_auroc: float
    n_unique_evals: int
    ag_time_sec: float
    nsga2_time_sec: float
    total_time_sec: float


def _binary_anova_f_scores(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """在训练折上计算每个特征的二分类单变量 ANOVA F 统计量（纯 NumPy 矢量化）。"""
    mask1 = y == 1
    mask0 = ~mask1
    n1 = int(mask1.sum())
    n0 = int(mask0.sum())
    n = n1 + n0
    if n1 < 1 or n0 < 1 or n <= 2:
        return np.zeros(x.shape[1], dtype=np.float64)

    x1 = x[mask1]
    x0 = x[mask0]
    m1 = x1.mean(axis=0)
    m0 = x0.mean(axis=0)
    m_all = (n1 * m1 + n0 * m0) / float(n)

    ss_between = n1 * (m1 - m_all) ** 2 + n0 * (m0 - m_all) ** 2
    ss_within = ((x1 - m1) ** 2).sum(axis=0) + ((x0 - m0) ** 2).sum(axis=0)
    ms_within = ss_within / float(n - 2)
    f_vals = np.where(ms_within > 1e-12, ss_between / np.maximum(ms_within, 1e-12), 0.0)
    return np.nan_to_num(f_vals, nan=0.0, posinf=0.0, neginf=0.0)


def agglomerative_prescreen(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    n_clusters: int = AG_N_CLUSTERS,
    linkage_method: str = AG_LINKAGE_METHOD,
) -> tuple[np.ndarray, np.ndarray]:
    """折内层次凝聚聚类特征初筛（AG）：按 1 - |r| 聚类，每簇保留 ANOVA F 最高代表特征。"""
    n_samples, n_features = x_train.shape
    f_scores = _binary_anova_f_scores(x_train, y_train)

    if n_features <= n_clusters:
        idx = np.arange(n_features, dtype=int)
        return idx, f_scores[idx]

    # 在训练折上标准化特征以计算精确 Pearson 相关矩阵
    x_centered = x_train - x_train.mean(axis=0, keepdims=True)
    norms = np.sqrt(np.sum(x_centered * x_centered, axis=0))
    valid = norms > 1e-12
    x_unit = np.zeros_like(x_centered, dtype=np.float64)
    x_unit[:, valid] = x_centered[:, valid] / norms[valid]

    corr = x_unit.T @ x_unit
    np.clip(corr, -1.0, 1.0, out=corr)
    dist_mat = 1.0 - np.abs(corr)
    np.fill_diagonal(dist_mat, 0.0)
    # 保证数值严格对称与非负
    dist_mat = 0.5 * (dist_mat + dist_mat.T)
    np.clip(dist_mat, 0.0, 1.0, out=dist_mat)

    condensed = squareform(dist_mat, checks=False)
    z_mat = linkage(condensed, method=linkage_method)
    cluster_ids = fcluster(z_mat, t=int(n_clusters), criterion='maxclust')

    # 按簇收集代表特征：每簇取 F 统计量最高者（并列时取较小局部下标）
    unique_clusters = np.unique(cluster_ids)
    reps = np.empty(unique_clusters.size, dtype=int)
    for i, cid in enumerate(unique_clusters):
        members = np.flatnonzero(cluster_ids == cid)
        best_pos = int(np.lexsort((members, -f_scores[members]))[0])
        reps[i] = int(members[best_pos])

    reps.sort()
    return reps, f_scores[reps]


def fit_l2_logistic_newton(
    x_tr: np.ndarray,
    y_tr: np.ndarray,
    *,
    c_reg: float = NSGA2_INNER_L2_C,
    max_iter: int = 25,
    tol: float = 1e-7,
) -> tuple[np.ndarray, float]:
    """与 sklearn LogisticRegression(C=c_reg, class_weight='balanced') 等价的轻量纯 NumPy 牛顿法求解器。"""
    n, d = x_tr.shape
    y_f = y_tr.astype(np.float64)
    n_pos = float(y_f.sum())
    n_neg = float(n) - n_pos

    # sklearn class_weight='balanced' 精确样本权重
    w_pos = float(n) / (2.0 * max(n_pos, 1.0))
    w_neg = float(n) / (2.0 * max(n_neg, 1.0))
    sw = np.where(y_tr == 1, w_pos, w_neg)

    # 居中后求解，再换算回原坐标截距
    col_mean = x_tr.mean(axis=0)
    xc = x_tr - col_mean
    # 增广设计矩阵 [1, xc]，参数 theta = [b, beta_1, ..., beta_d]
    x_aug = np.empty((n, d + 1), dtype=np.float64)
    x_aug[:, 0] = 1.0
    x_aug[:, 1:] = xc

    lam = 1.0 / float(c_reg)
    reg_diag = np.zeros(d + 1, dtype=np.float64)
    reg_diag[1:] = lam

    theta = np.zeros(d + 1, dtype=np.float64)

    for _ in range(max_iter):
        eta = np.clip(x_aug @ theta, -35.0, 35.0)
        probs = 1.0 / (1.0 + np.exp(-eta))
        grad = x_aug.T @ (sw * (probs - y_f)) + reg_diag * theta
        if float(np.max(np.abs(grad))) < tol:
            break

        hess_w = sw * np.maximum(probs * (1.0 - probs), 1e-9)
        hess = (x_aug.T * hess_w) @ x_aug
        hess[np.arange(d + 1), np.arange(d + 1)] += reg_diag
        hess[0, 0] += 1e-9  # 防止极端可分时截距方向奇异

        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(hess, grad, rcond=None)[0]

        # 简单步长截断防止数值溢出
        step_norm = float(np.max(np.abs(step)))
        if step_norm > 10.0:
            step *= 10.0 / step_norm

        theta -= step
        if float(np.max(np.abs(step))) < tol:
            break

    w = theta[1:]
    b = float(theta[0] - np.dot(col_mean, w))
    return w, b


def _fast_auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """精确 Mann-Whitney U 形式 AUROC（纯 NumPy，处理平局为 0.5）。"""
    pos_scores = scores[y_true == 1]
    neg_scores = scores[y_true == 0]
    if pos_scores.size == 0 or neg_scores.size == 0:
        return 0.5
    diff = pos_scores[:, None] - neg_scores[None, :]
    wins = float(np.sum(diff > 0.0) + 0.5 * np.sum(diff == 0.0))
    return wins / float(pos_scores.size * neg_scores.size)


def _make_inner_cv_splits(
    y_train: np.ndarray,
    *,
    n_splits: int = NSGA2_INNER_CV_FOLDS,
    n_repeats: int = NSGA2_INNER_CV_REPEATS,
    seed: int = SEED,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """在当前外折训练标签上构建内部重复分层交叉验证划分。"""
    n_pos = int(y_train.sum())
    n_neg = int(y_train.size) - n_pos
    actual_splits = max(2, min(int(n_splits), n_pos, n_neg))
    rskf = RepeatedStratifiedKFold(
        n_splits=actual_splits,
        n_repeats=int(n_repeats),
        random_state=int(seed),
    )
    dummy = np.zeros(y_train.size, dtype=np.int8)
    return [(np.asarray(tr, dtype=int), np.asarray(va, dtype=int)) for tr, va in rskf.split(dummy, y_train)]


def _evaluate_subset_inner_cv(
    x_ag: np.ndarray,
    y_train: np.ndarray,
    subset: tuple[int, ...],
    inner_splits: list[tuple[np.ndarray, np.ndarray]],
    n_splits_per_repeat: int,
    *,
    c_reg: float = NSGA2_INNER_L2_C,
) -> tuple[float, float, float]:
    """在内部重复分层 CV 上评估候选基因子集，返回 (mean_logloss, mean_acc, mean_auroc)。"""
    cols = list(subset)
    x_sub = x_ag[:, cols]
    n_samples = y_train.size
    n_repeats = len(inner_splits) // n_splits_per_repeat
    y_f = y_train.astype(np.float64)

    repeat_losses = np.empty(n_repeats, dtype=np.float64)
    repeat_accs = np.empty(n_repeats, dtype=np.float64)
    repeat_aurocs = np.empty(n_repeats, dtype=np.float64)

    for rep in range(n_repeats):
        oof_logits = np.empty(n_samples, dtype=np.float64)
        base = rep * n_splits_per_repeat
        for f_i in range(n_splits_per_repeat):
            tr_idx, va_idx = inner_splits[base + f_i]
            w, b = fit_l2_logistic_newton(x_sub[tr_idx], y_train[tr_idx], c_reg=c_reg)
            oof_logits[va_idx] = x_sub[va_idx] @ w + b
        clipped = np.clip(oof_logits, -35.0, 35.0)
        # 精确二元交叉熵损失：log(1 + exp(z)) - y * z（严格光滑、无极小样本饱和退化）
        logloss = float(np.mean(np.logaddexp(0.0, clipped) - y_f * clipped))
        oof_preds = (oof_logits >= 0.0).astype(int)
        repeat_losses[rep] = logloss
        repeat_accs[rep] = float(np.mean(oof_preds == y_train))
        repeat_aurocs[rep] = _fast_auroc(y_train, oof_logits)

    mean_loss = float(repeat_losses.mean())
    mean_acc = float(repeat_accs.mean())
    mean_auroc = float(repeat_aurocs.mean())
    return mean_loss, mean_acc, mean_auroc


def _fast_non_dominated_sort(objs: np.ndarray) -> tuple[list[list[int]], np.ndarray]:
    """Deb et al. (2002) 快速非支配排序（双目标最小化）。"""
    n = objs.shape[0]
    dominates: list[list[int]] = [[] for _ in range(n)]
    dom_count = np.zeros(n, dtype=int)
    ranks = np.empty(n, dtype=int)
    fronts: list[list[int]] = [[]]

    f1 = objs[:, 0]
    f2 = objs[:, 1]
    for p in range(n):
        # 矢量化判定 p 支配哪些个体
        le = (f1[p] <= f1) & (f2[p] <= f2)
        lt = (f1[p] < f1) | (f2[p] < f2)
        dom_p = np.flatnonzero(le & lt)
        dominates[p] = dom_p.tolist()

        # 矢量化判定哪些个体支配 p
        ge = (f1 <= f1[p]) & (f2 <= f2[p])
        gt = (f1 < f1[p]) | (f2 < f2[p])
        dom_count[p] = int(np.sum(ge & gt))
        if dom_count[p] == 0:
            ranks[p] = 0
            fronts[0].append(p)

    i = 0
    while i < len(fronts) and fronts[i]:
        next_front: list[int] = []
        for p in fronts[i]:
            for q in dominates[p]:
                dom_count[q] -= 1
                if dom_count[q] == 0:
                    ranks[q] = i + 1
                    next_front.append(q)
        if next_front:
            fronts.append(next_front)
        i += 1

    return fronts, ranks


def _crowding_distance(objs: np.ndarray, front: list[int]) -> dict[int, float]:
    """计算单个 Pareto 前沿内各个体的拥挤度距离。"""
    m = len(front)
    if m == 0:
        return {}
    if m <= 2:
        return {idx: float('inf') for idx in front}

    dist = {idx: 0.0 for idx in front}
    front_arr = np.asarray(front, dtype=int)
    for obj_i in range(objs.shape[1]):
        vals = objs[front_arr, obj_i]
        order = np.argsort(vals, kind='mergesort')
        sorted_idx = front_arr[order]
        dist[int(sorted_idx[0])] = float('inf')
        dist[int(sorted_idx[-1])] = float('inf')
        span = float(vals[order[-1]] - vals[order[0]])
        if span <= 1e-12:
            continue
        for pos in range(1, m - 1):
            cur = int(sorted_idx[pos])
            if np.isinf(dist[cur]):
                continue
            dist[cur] += float(vals[order[pos + 1]] - vals[order[pos - 1]]) / span
    return dist


def _canonical_subset(genes: list[int] | np.ndarray, max_genes: int, rng: np.random.Generator, n_cand: int) -> tuple[int, ...]:
    """规范化染色体为升序去重元组，严格保证 1 <= |S| <= max_genes。"""
    uniq = sorted(set(int(g) for g in genes))
    if not uniq:
        return (int(rng.integers(0, n_cand)),)
    if len(uniq) > max_genes:
        chosen = rng.choice(uniq, size=max_genes, replace=False)
        uniq = sorted(int(g) for g in chosen)
    return tuple(uniq)


def _crossover_subsets(
    p1: tuple[int, ...],
    p2: tuple[int, ...],
    max_genes: int,
    n_cand: int,
    rng: np.random.Generator,
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """子集交并均匀交叉：保留共同基因，对差异基因独立掷硬币，严格修复至 1 <= |S| <= max_genes。"""
    s1 = set(p1)
    s2 = set(p2)
    inter = sorted(s1 & s2)
    sym_diff = sorted(s1 ^ s2)

    children = []
    for _ in range(2):
        child = list(inter)
        for g in sym_diff:
            if rng.random() < 0.5:
                child.append(g)
        if not child:
            pool = sorted(s1 | s2)
            child = [int(pool[int(rng.integers(0, len(pool)))])]
        children.append(_canonical_subset(child, max_genes, rng, n_cand))
    return children[0], children[1]


def _mutate_subset(
    ind: tuple[int, ...],
    max_genes: int,
    n_cand: int,
    rng: np.random.Generator,
) -> tuple[int, ...]:
    """子集变异（Swap / Add / Drop），严格保持 1 <= |S| <= max_genes。"""
    cur = list(ind)
    k = len(cur)
    ops = ['swap']
    if k < max_genes and k < n_cand:
        ops.append('add')
    if k > 1:
        ops.append('drop')
    op = ops[int(rng.integers(0, len(ops)))]

    cur_set = set(cur)
    if op == 'drop':
        drop_pos = int(rng.integers(0, k))
        cur.pop(drop_pos)
    elif op == 'add':
        # 随机采样不在当前子集中的基因
        while True:
            cand = int(rng.integers(0, n_cand))
            if cand not in cur_set:
                cur.append(cand)
                break
    else:  # swap
        if k < n_cand:
            replace_pos = int(rng.integers(0, k))
            while True:
                cand = int(rng.integers(0, n_cand))
                if cand not in cur_set:
                    cur[replace_pos] = cand
                    break
    return _canonical_subset(cur, max_genes, rng, n_cand)


def select_ag_nsga2(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    ag_n_clusters: int = AG_N_CLUSTERS,
    ag_linkage_method: str = AG_LINKAGE_METHOD,
    max_genes: int = NSGA2_MAX_GENES,
    pop_size: int = NSGA2_POP_SIZE,
    n_gen: int = NSGA2_N_GEN,
    crossover_prob: float = NSGA2_CROSSOVER_PROB,
    mutation_prob: float = NSGA2_MUTATION_PROB,
    inner_cv_folds: int = NSGA2_INNER_CV_FOLDS,
    inner_cv_repeats: int = NSGA2_INNER_CV_REPEATS,
    inner_l2_c: float = NSGA2_INNER_L2_C,
    seed: int = SEED,
) -> AGNSGA2Result:
    """在单折训练数据上执行端到端零泄露 AG-NSGA-II 特征选择。"""
    t_total0 = time.perf_counter()

    # Stage 1: 折内层次凝聚聚类初筛（AG）
    t_ag0 = time.perf_counter()
    ag_indices, ag_f_scores = agglomerative_prescreen(
        x_train,
        y_train,
        n_clusters=ag_n_clusters,
        linkage_method=ag_linkage_method,
    )
    ag_time = float(time.perf_counter() - t_ag0)

    # Stage 2: 折内双目标 NSGA-II 演化
    t_ga0 = time.perf_counter()
    x_ag = np.ascontiguousarray(x_train[:, ag_indices], dtype=np.float64)
    n_cand = x_ag.shape[1]
    eff_max_genes = min(int(max_genes), n_cand)

    rng = np.random.default_rng(int(seed))
    inner_splits = _make_inner_cv_splits(
        y_train,
        n_splits=inner_cv_folds,
        n_repeats=inner_cv_repeats,
        seed=seed,
    )
    n_splits_per_repeat = len(inner_splits) // int(inner_cv_repeats)

    # 记忆化缓存：subset_tuple -> (combined_error, mean_acc, mean_auroc)
    eval_cache: dict[tuple[int, ...], tuple[float, float, float]] = {}

    def eval_ind(sub: tuple[int, ...]) -> tuple[float, float, float]:
        res = eval_cache.get(sub)
        if res is None:
            res = _evaluate_subset_inner_cv(
                x_ag,
                y_train,
                sub,
                inner_splits,
                n_splits_per_repeat,
                c_reg=inner_l2_c,
            )
            eval_cache[sub] = res
        return res

    # F-score 加权抽样分布（与均匀抽样 50/50 混合初始化，兼顾多样性与高信息起点）
    f_pos = np.maximum(ag_f_scores, 0.0) + 1e-3
    f_probs = f_pos / f_pos.sum()

    pop: list[tuple[int, ...]] = []
    seen_init: set[tuple[int, ...]] = set()
    # 先放入前 eff_max_genes 个最高 F-score 嵌套子集作为确定性种子个体
    top_f_order = np.lexsort((np.arange(n_cand), -ag_f_scores))
    for k in range(1, eff_max_genes + 1):
        sub = tuple(sorted(int(i) for i in top_f_order[:k]))
        if sub not in seen_init:
            seen_init.add(sub)
            pop.append(sub)

    attempts = 0
    while len(pop) < pop_size and attempts < pop_size * 20:
        attempts += 1
        k = (len(pop) % eff_max_genes) + 1
        if attempts % 2 == 0:
            chosen = rng.choice(n_cand, size=k, replace=False, p=f_probs)
        else:
            chosen = rng.choice(n_cand, size=k, replace=False)
        sub = tuple(sorted(int(i) for i in chosen))
        if sub not in seen_init:
            seen_init.add(sub)
            pop.append(sub)

    def score_population(individuals: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        n_ind = len(individuals)
        objs = np.empty((n_ind, 2), dtype=np.float64)
        for i, ind in enumerate(individuals):
            err, _, _ = eval_ind(ind)
            objs[i, 0] = err
            objs[i, 1] = float(len(ind))
        fronts, ranks = _fast_non_dominated_sort(objs)
        crowd = np.zeros(n_ind, dtype=np.float64)
        for fr in fronts:
            cd = _crowding_distance(objs, fr)
            for idx, val in cd.items():
                crowd[idx] = val
        return objs, ranks, crowd

    objs, ranks, crowd = score_population(pop)

    def tournament_pick() -> tuple[int, ...]:
        i1 = int(rng.integers(0, len(pop)))
        i2 = int(rng.integers(0, len(pop)))
        if ranks[i1] < ranks[i2]:
            return pop[i1]
        if ranks[i2] < ranks[i1]:
            return pop[i2]
        if crowd[i1] > crowd[i2]:
            return pop[i1]
        if crowd[i2] > crowd[i1]:
            return pop[i2]
        return pop[i1] if i1 <= i2 else pop[i2]

    for _gen in range(int(n_gen)):
        offspring: list[tuple[int, ...]] = []
        while len(offspring) < pop_size:
            p1 = tournament_pick()
            p2 = tournament_pick()
            if rng.random() < crossover_prob:
                c1, c2 = _crossover_subsets(p1, p2, eff_max_genes, n_cand, rng)
            else:
                c1, c2 = p1, p2
            if rng.random() < mutation_prob:
                c1 = _mutate_subset(c1, eff_max_genes, n_cand, rng)
            if rng.random() < mutation_prob:
                c2 = _mutate_subset(c2, eff_max_genes, n_cand, rng)
            offspring.append(c1)
            if len(offspring) < pop_size:
                offspring.append(c2)

        # (mu + lambda) 去重合并，防止种群早熟坍缩
        combined_dict: dict[tuple[int, ...], None] = {}
        for ind in pop:
            combined_dict[ind] = None
        for ind in offspring:
            combined_dict[ind] = None
        combined = list(combined_dict.keys())

        # 若去重后个体数不足 pop_size，通过变异补充多样性
        pad_attempts = 0
        while len(combined) < pop_size and pad_attempts < pop_size * 10:
            pad_attempts += 1
            base_ind = combined[int(rng.integers(0, len(combined)))]
            cand_ind = _mutate_subset(base_ind, eff_max_genes, n_cand, rng)
            if cand_ind not in combined_dict:
                combined_dict[cand_ind] = None
                combined.append(cand_ind)

        c_objs, c_ranks, c_crowd = score_population(combined)

        # 按 (Pareto rank 升序, crowding distance 降序, error 升序, k 升序) 精英保留
        order = sorted(
            range(len(combined)),
            key=lambda i: (int(c_ranks[i]), -float(c_crowd[i]), float(c_objs[i, 0]), int(c_objs[i, 1]), combined[i]),
        )
        keep = order[:pop_size]
        pop = [combined[i] for i in keep]
        objs, ranks, crowd = score_population(pop)

    # 最终 Pareto 前沿（Rank == 0）确定性定选：
    # 优先折内验证误差最小（准确率/AUROC 最高），平局取基因数更少者，再平局按基因下标字典序
    pareto_indices = [i for i in range(len(pop)) if ranks[i] == 0]
    best_i = min(
        pareto_indices,
        key=lambda i: (round(float(objs[i, 0]), 12), len(pop[i]), pop[i]),
    )
    best_sub = pop[best_i]
    best_err, best_acc, best_auroc = eval_ind(best_sub)

    local_selected = np.sort(ag_indices[list(best_sub)].astype(int))
    nsga2_time = float(time.perf_counter() - t_ga0)
    total_time = float(time.perf_counter() - t_total0)

    return AGNSGA2Result(
        local_selected_indices=local_selected,
        ag_cluster_rep_indices=ag_indices,
        selected_k=int(local_selected.size),
        ag_n_clusters_actual=int(ag_indices.size),
        pareto_front_size=int(len(pareto_indices)),
        best_inner_cv_error=float(best_err),
        best_inner_cv_acc=float(best_acc),
        best_inner_cv_auroc=float(best_auroc),
        n_unique_evals=int(len(eval_cache)),
        ag_time_sec=ag_time,
        nsga2_time_sec=nsga2_time,
        total_time_sec=total_time,
    )
