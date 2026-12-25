"""PyTorch CUDA 加速模块：PR2026 EFS-IA 批量留一核打分与 AG-NSGA-II 批量种群适应度评估。

严格遵循工程约定：
- 优先使用 NVIDIA CUDA GPU（如 RTX 3080），不可用时自动回退至 CPU；
- 全部数值计算使用 float64 保持与 CPU NumPy/SciPy 实现的严格数学一致性；
- 严格折内零泄露：所有函数仅接收当前折训练矩阵 (x_train, y_train)。
"""

from importlib import import_module
import time

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
import torch

_mefs_mod = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.mefs')
_mefs_cfg = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.config')

from .ag_nsga2 import (
    AGNSGA2Result,
    _binary_anova_f_scores,
    _crossover_subsets,
    _crowding_distance,
    _fast_non_dominated_sort,
    _make_inner_cv_splits,
    _mutate_subset,
)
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


def resolve_torch_device(preferred: str = 'cuda') -> torch.device:
    """优先返回 cuda 设备，不可用时自动回退至 cpu。"""
    if preferred == 'cuda' and torch.cuda.is_available():
        return torch.device('cuda')
    return torch.device('cpu')


@torch.no_grad()
def lskelm_leave_one_out_scores_torch(
    x_t: torch.Tensor,
    y_t: torch.Tensor,
    a_t: torch.Tensor,
    b_t: torch.Tensor,
    *,
    c_reg: float = _mefs_cfg.LSKELM_C,
) -> np.ndarray:
    """在 CUDA 上批量并行计算全部 p 个特征的精确 LSKELM 留一得分（与 mefs.py CPU 版本严格数学等价）。"""
    n, p = x_t.shape
    z_full = x_t @ a_t + b_t.unsqueeze(0)  # (n, L)
    eye_reg = (1.0 / float(c_reg)) * torch.eye(n, dtype=x_t.dtype, device=x_t.device).unsqueeze(0)

    scores = torch.empty(p, dtype=x_t.dtype, device=x_t.device)
    chunk_size = 64
    for start in range(0, p, chunk_size):
        end = min(start + chunk_size, p)
        c_len = end - start
        x_chunk = x_t[:, start:end].T.unsqueeze(2)
        a_chunk = a_t[start:end, :].unsqueeze(1)
        z_minus = torch.clamp(z_full.unsqueeze(0) - x_chunk * a_chunk, -40.0, 40.0)
        h_minus = torch.sigmoid(z_minus)  # (c_len, n, L)
        k_reg = torch.bmm(h_minus, h_minus.transpose(1, 2)) + eye_reg  # (c_len, n, n)
        y_batch = y_t.view(1, n, 1).expand(c_len, n, 1)
        alpha_minus = torch.linalg.solve(k_reg, y_batch).squeeze(2)  # (c_len, n)
        sc = alpha_minus @ y_t - (1.0 / float(c_reg)) * torch.sum(alpha_minus * alpha_minus, dim=1)
        scores[start:end] = torch.clamp(sc, min=0.0)

    return scores.detach().cpu().numpy()


@torch.no_grad()
def run_efs_ia_cuda(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    top_k: int = _mefs_cfg.TOP_K,
    preselect_top_n: int = _mefs_cfg.PRESELECT_TOP_N,
    n_hidden: int = _mefs_cfg.ELM_HIDDEN_L,
    n_projections: int = _mefs_cfg.ELM_INIT_M,
    m1: int = _mefs_cfg.CPSC_SELECT_M1,
    m2: int = _mefs_cfg.KERNEL_SELECT_M2,
    subset_n: int = _mefs_cfg.EFS_IA_SUBSET_N,
    c_reg: float = _mefs_cfg.LSKELM_C,
    seed: int = SEED,
    device: torch.device | None = None,
) -> tuple[np.ndarray, float]:
    """在 CUDA 上执行 PR2026 EFS-IA（前置层复用原实现 + RFE 留一打分 GPU 矢量化加速）。"""
    t0 = time.perf_counter()
    dev = device or resolve_torch_device('cuda')

    prep = _mefs_mod.prepare_mefs_ensemble(
        x_train,
        y_train,
        preselect_top_n=preselect_top_n,
        n_hidden=n_hidden,
        n_projections=n_projections,
        m1=m1,
        m2=m2,
        seed=seed,
    )

    d_pre = prep.x_pre_std.shape[1]
    n_sub = min(max(int(subset_n), int(top_k)), d_pre)

    x_pre_t = torch.as_tensor(prep.x_pre_std, dtype=torch.float64, device=dev)
    y_pm1_t = torch.as_tensor(prep.y_pm1, dtype=torch.float64, device=dev)
    sel_a_t = torch.as_tensor(prep.selected_A, dtype=torch.float64, device=dev)
    sel_b_t = torch.as_tensor(prep.selected_b, dtype=torch.float64, device=dev)

    member_rankings = []
    for i in range(int(prep.selected_A.shape[0])):
        active = np.arange(d_pre, dtype=int)
        eliminated = []
        a_i = sel_a_t[i]
        b_i = sel_b_t[i]
        while active.size > 1:
            act_t = torch.as_tensor(active, dtype=torch.long, device=dev)
            w_i = lskelm_leave_one_out_scores_torch(
                x_pre_t[:, act_t],
                y_pm1_t,
                a_i[act_t, :],
                b_i,
                c_reg=c_reg,
            )
            worst_pos = int(np.lexsort((active, w_i))[0])
            eliminated.append(int(active[worst_pos]))
            active = np.delete(active, worst_pos)
        eliminated.append(int(active[0]))
        member_rankings.append(eliminated[::-1][:n_sub])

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

    mean_pos = np.where(count_in_v > 0, sum_pos / np.maximum(count_in_v, 1), float(d_pre + 1))
    order = np.lexsort((np.arange(d_pre), mean_pos, best_pos, -freq_in_T))
    ordered_pre = order[:top_k]
    ordered_local = prep.preselected_local_indices[ordered_pre]
    sorted_local = np.sort(ordered_local)
    elapsed = float(time.perf_counter() - t0)
    return sorted_local, elapsed


@torch.no_grad()
def _agglomerative_prescreen_cuda(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    n_clusters: int = AG_N_CLUSTERS,
    linkage_method: str = AG_LINKAGE_METHOD,
    device: torch.device,
) -> tuple[np.ndarray, np.ndarray]:
    """在 CUDA 上计算全特征 Pearson 相关距离矩阵，再执行层次凝聚聚类与簇内 F-score 代表特征筛选。"""
    n_features = x_train.shape[1]
    f_scores = _binary_anova_f_scores(x_train, y_train)
    if n_features <= n_clusters:
        idx = np.arange(n_features, dtype=int)
        return idx, f_scores[idx]

    x_t = torch.as_tensor(x_train, dtype=torch.float64, device=device)
    xc = x_t - x_t.mean(dim=0, keepdim=True)
    norms = torch.sqrt(torch.sum(xc * xc, dim=0))
    valid = norms > 1e-12
    x_unit = torch.zeros_like(xc)
    x_unit[:, valid] = xc[:, valid] / norms[valid]

    corr = torch.clamp(x_unit.T @ x_unit, -1.0, 1.0)
    dist_t = torch.clamp(1.0 - torch.abs(corr), 0.0, 1.0)
    dist_t.fill_diagonal_(0.0)
    dist_t = 0.5 * (dist_t + dist_t.T)
    dist_mat = dist_t.detach().cpu().numpy()

    condensed = squareform(dist_mat, checks=False)
    z_mat = linkage(condensed, method=linkage_method)
    cluster_ids = fcluster(z_mat, t=int(n_clusters), criterion='maxclust')

    unique_clusters = np.unique(cluster_ids)
    reps = np.empty(unique_clusters.size, dtype=int)
    for i, cid in enumerate(unique_clusters):
        members = np.flatnonzero(cluster_ids == cid)
        best_pos = int(np.lexsort((members, -f_scores[members]))[0])
        reps[i] = int(members[best_pos])
    reps.sort()
    return reps, f_scores[reps]


@torch.no_grad()
def _batch_eval_subsets_padded_cuda(
    x_ag_t: torch.Tensor,
    y_t: torch.Tensor,
    subsets: list[tuple[int, ...]],
    max_genes: int,
    inner_splits: list[tuple[np.ndarray, np.ndarray]],
    n_splits_per_repeat: int,
    *,
    c_reg: float = NSGA2_INNER_L2_C,
) -> list[tuple[float, float, float]]:
    """在 CUDA 上将全部新个体零填充至 max_genes 并在单次大批量中求解全部内部 CV L2 逻辑回归。"""
    b_size = len(subsets)
    k_max = int(max_genes)
    n_samples = int(y_t.shape[0])
    n_repeats = len(inner_splits) // n_splits_per_repeat
    dev = x_ag_t.device
    dtype = x_ag_t.dtype

    idx_np = np.zeros((b_size, k_max), dtype=np.int64)
    mask_np = np.zeros((b_size, k_max), dtype=np.float64)
    for i, sub in enumerate(subsets):
        k_i = len(sub)
        idx_np[i, :k_i] = sub
        mask_np[i, :k_i] = 1.0

    idx_t = torch.as_tensor(idx_np, dtype=torch.long, device=dev)
    mask_t = torch.as_tensor(mask_np, dtype=dtype, device=dev)  # (B, k_max)
    # x_batch: (B, n_samples, k_max)，未使用列严格置 0
    x_batch = x_ag_t[:, idx_t].permute(1, 0, 2).contiguous() * mask_t.unsqueeze(1)

    lam = 1.0 / float(c_reg)
    # 有效特征正则为 lam，填充位正则为 1.0（强制对应权重为 0，Hessian 严格可逆）
    reg_vec = torch.ones((b_size, k_max + 1), dtype=dtype, device=dev)
    reg_vec[:, 0] = 0.0
    reg_vec[:, 1:] = torch.where(mask_t > 0.5, lam, 1.0)
    reg_mat = torch.diag_embed(reg_vec)  # (B, k_max+1, k_max+1)
    reg_mat[:, 0, 0] += 1e-9

    oof_logits = torch.empty((n_repeats, b_size, n_samples), dtype=dtype, device=dev)

    for rep in range(n_repeats):
        base = rep * n_splits_per_repeat
        for f_i in range(n_splits_per_repeat):
            tr_idx, va_idx = inner_splits[base + f_i]
            tr_t = torch.as_tensor(tr_idx, dtype=torch.long, device=dev)
            va_t = torch.as_tensor(va_idx, dtype=torch.long, device=dev)

            x_tr = x_batch[:, tr_t, :]
            x_va = x_batch[:, va_t, :]
            y_tr = y_t[tr_t]
            n_tr = float(y_tr.shape[0])
            n_pos = float(y_tr.sum().item())
            n_neg = n_tr - n_pos
            w_pos = n_tr / (2.0 * max(n_pos, 1.0))
            w_neg = n_tr / (2.0 * max(n_neg, 1.0))
            sw = torch.where(y_tr > 0.5, w_pos, w_neg)

            col_mean = x_tr.mean(dim=1, keepdim=True)
            xc_tr = (x_tr - col_mean) * mask_t.unsqueeze(1)
            xc_va = (x_va - col_mean) * mask_t.unsqueeze(1)

            ones = torch.ones((b_size, int(n_tr), 1), dtype=dtype, device=dev)
            x_aug = torch.cat([ones, xc_tr], dim=2)
            theta = torch.zeros((b_size, k_max + 1), dtype=dtype, device=dev)

            for _ in range(9):
                eta = torch.clamp(torch.bmm(x_aug, theta.unsqueeze(2)).squeeze(2), -35.0, 35.0)
                probs = torch.sigmoid(eta)
                diff = (probs - y_tr.unsqueeze(0)) * sw.unsqueeze(0)
                grad = torch.bmm(x_aug.transpose(1, 2), diff.unsqueeze(2)).squeeze(2) + theta * reg_vec
                hw = torch.clamp(probs * (1.0 - probs), min=1e-9) * sw.unsqueeze(0)
                hess = torch.bmm(x_aug.transpose(1, 2), x_aug * hw.unsqueeze(2)) + reg_mat
                step = torch.linalg.solve(hess, grad.unsqueeze(2)).squeeze(2)
                step_max = step.abs().amax(dim=1, keepdim=True)
                scale = torch.where(step_max > 10.0, 10.0 / step_max, torch.ones_like(step_max))
                theta = theta - step * scale

            logits_va = torch.bmm(xc_va, theta[:, 1:].unsqueeze(2)).squeeze(2) + theta[:, 0:1]
            oof_logits[rep, :, va_t] = logits_va

    clipped = torch.clamp(oof_logits, -35.0, 35.0)
    y_exp = y_t.view(1, 1, n_samples)
    losses = (torch.logaddexp(torch.zeros_like(clipped), clipped) - y_exp * clipped).mean(dim=(0, 2))
    accs = ((oof_logits >= 0.0).to(dtype) == y_exp).to(dtype).mean(dim=(0, 2))

    pos_mask = y_t > 0.5
    neg_mask = ~pos_mask
    pos_s = oof_logits[:, :, pos_mask]
    neg_s = oof_logits[:, :, neg_mask]
    diff_s = pos_s.unsqueeze(3) - neg_s.unsqueeze(2)
    aurocs = ((diff_s > 0.0).to(dtype) + 0.5 * (diff_s == 0.0).to(dtype)).mean(dim=(0, 2, 3))

    losses_np = losses.detach().cpu().numpy()
    accs_np = accs.detach().cpu().numpy()
    aurocs_np = aurocs.detach().cpu().numpy()
    return [(float(losses_np[i]), float(accs_np[i]), float(aurocs_np[i])) for i in range(b_size)]


def select_ag_nsga2_cuda(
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
    device: torch.device | None = None,
) -> AGNSGA2Result:
    """在 CUDA 上执行折内零泄露 AG-NSGA-II（凝聚聚类初筛 + 批量 GPU 双目标 NSGA-II）。"""
    t_total0 = time.perf_counter()
    dev = device or resolve_torch_device('cuda')

    t_ag0 = time.perf_counter()
    ag_indices, ag_f_scores = _agglomerative_prescreen_cuda(
        x_train,
        y_train,
        n_clusters=ag_n_clusters,
        linkage_method=ag_linkage_method,
        device=dev,
    )
    ag_time = float(time.perf_counter() - t_ag0)

    t_ga0 = time.perf_counter()
    x_ag = np.ascontiguousarray(x_train[:, ag_indices], dtype=np.float64)
    n_cand = x_ag.shape[1]
    eff_max_genes = min(int(max_genes), n_cand)

    x_ag_t = torch.as_tensor(x_ag, dtype=torch.float64, device=dev)
    y_t = torch.as_tensor(y_train, dtype=torch.float64, device=dev)

    rng = np.random.default_rng(int(seed))
    inner_splits = _make_inner_cv_splits(
        y_train,
        n_splits=inner_cv_folds,
        n_repeats=inner_cv_repeats,
        seed=seed,
    )
    n_splits_per_repeat = len(inner_splits) // int(inner_cv_repeats)

    eval_cache: dict[tuple[int, ...], tuple[float, float, float]] = {}

    def ensure_evaluated(individuals: list[tuple[int, ...]]) -> None:
        missing: list[tuple[int, ...]] = []
        seen_m: set[tuple[int, ...]] = set()
        for ind in individuals:
            if ind not in eval_cache and ind not in seen_m:
                seen_m.add(ind)
                missing.append(ind)
        if not missing:
            return
        res_list = _batch_eval_subsets_padded_cuda(
            x_ag_t,
            y_t,
            missing,
            eff_max_genes,
            inner_splits,
            n_splits_per_repeat,
            c_reg=inner_l2_c,
        )
        for ind, res in zip(missing, res_list):
            eval_cache[ind] = res

    f_pos = np.maximum(ag_f_scores, 0.0) + 1e-3
    f_probs = f_pos / f_pos.sum()

    pop: list[tuple[int, ...]] = []
    seen_init: set[tuple[int, ...]] = set()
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
        ensure_evaluated(individuals)
        n_ind = len(individuals)
        objs = np.empty((n_ind, 2), dtype=np.float64)
        for i, ind in enumerate(individuals):
            err, _, _ = eval_cache[ind]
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

        combined_dict: dict[tuple[int, ...], None] = {}
        for ind in pop:
            combined_dict[ind] = None
        for ind in offspring:
            combined_dict[ind] = None
        combined = list(combined_dict.keys())

        pad_attempts = 0
        while len(combined) < pop_size and pad_attempts < pop_size * 10:
            pad_attempts += 1
            base_ind = combined[int(rng.integers(0, len(combined)))]
            cand_ind = _mutate_subset(base_ind, eff_max_genes, n_cand, rng)
            if cand_ind not in combined_dict:
                combined_dict[cand_ind] = None
                combined.append(cand_ind)

        c_objs, c_ranks, c_crowd = score_population(combined)
        order = sorted(
            range(len(combined)),
            key=lambda i: (int(c_ranks[i]), -float(c_crowd[i]), float(c_objs[i, 0]), int(c_objs[i, 1]), combined[i]),
        )
        keep = order[:pop_size]
        pop = [combined[i] for i in keep]
        objs, ranks, crowd = score_population(pop)

    pareto_indices = [i for i in range(len(pop)) if ranks[i] == 0]
    best_i = min(
        pareto_indices,
        key=lambda i: (round(float(objs[i, 0]), 12), len(pop[i]), pop[i]),
    )
    best_sub = pop[best_i]
    best_err, best_acc, best_auroc = eval_cache[best_sub]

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
