"""核心统计分析：单基因/模块稳定性、1,000 次随机模块对照、替代选择与同模块共选分析及核验。"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from .config import (
    N_RANDOM_PERMS,
    RANDOM_PERM_SEED,
    STRICT_MAX_GENE_FREQ,
    STRICT_MIN_ACTIVE_MEMBERS,
    STRICT_MIN_MODULE_FREQ,
)

Z_95 = 1.959963984540054


def compute_pairwise_jaccard(selection_matrix: np.ndarray) -> np.ndarray:
    """向量化计算全部 M*(M-1)/2 对训练折两两 Jaccard 相似系数（支持每折特征数可变）。"""
    z = np.asarray(selection_matrix, dtype=np.float64)
    m = z.shape[0]
    if m < 2:
        raise ValueError("至少需要 2 个训练折计算 Jaccard")
    inter = z @ z.T
    rs = z.sum(axis=1)
    iu, ju = np.triu_indices(m, k=1)
    union = rs[iu] + rs[ju] - inter[iu, ju]
    return np.where(union > 0.0, inter[iu, ju] / union, 1.0)


def compute_nogueira_stability(selection_matrix: np.ndarray) -> dict[str, float]:
    """按 Nogueira et al. (2018) 计算稳定性指数、渐近 SE 与 95% 区间（支持每折 k_m 可变）。"""
    z = np.asarray(selection_matrix, dtype=np.float64)
    m, d = z.shape
    if m < 2 or d < 2:
        raise ValueError(f"选择矩阵维度无效: (M={m}, d={d})")
    k_m = z.sum(axis=1)
    k_bar = float(k_m.mean())
    if k_bar <= 0.0 or k_bar >= d:
        return {
            "nogueira_phi": float("nan"),
            "nogueira_se": float("nan"),
            "nogueira_ci95_low": float("nan"),
            "nogueira_ci95_high": float("nan"),
            "M_folds": int(m),
            "d_features": int(d),
            "k_mean": k_bar,
        }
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
    return {
        "nogueira_phi": phi_hat,
        "nogueira_se": se_hat,
        "nogueira_ci95_low": float(phi_hat - Z_95 * se_hat),
        "nogueira_ci95_high": float(phi_hat + Z_95 * se_hat),
        "M_folds": int(m),
        "d_features": int(d),
        "k_mean": k_bar,
    }


def build_binary_gene_matrix(selected_indices: np.ndarray, p: int) -> np.ndarray:
    """将 (M, K) 索引数组转换为 (M, p) 二值基因选择矩阵。"""
    m = selected_indices.shape[0]
    Z = np.zeros((m, p), dtype=np.float64)
    rows = np.arange(m)[:, None]
    Z[rows, selected_indices] = 1.0
    return Z


def map_genes_to_module_matrix(
    selected_indices: np.ndarray, gene_to_mod_idx: np.ndarray, n_modules: int
) -> tuple[np.ndarray, np.ndarray]:
    """将每折入选基因映射到参考模块，返回 (二值模块选择矩阵 Z_mod, 成员计数矩阵 C_mod)。"""
    m = selected_indices.shape[0]
    mapped = gene_to_mod_idx[selected_indices]  # (M, K)
    C_mod = np.zeros((m, n_modules), dtype=np.int32)
    rows = np.repeat(np.arange(m), selected_indices.shape[1])
    np.add.at(C_mod, (rows, mapped.ravel()), 1)
    Z_mod = (C_mod >= 1).astype(np.float64)
    return Z_mod, C_mod


def compute_stability_metrics(Z: np.ndarray) -> dict[str, Any]:
    """计算二值选择矩阵的完整稳定性指标（保留真实 k_m，不补齐）。"""
    m, d = Z.shape
    k_m = Z.sum(axis=1)
    jaccards = compute_pairwise_jaccard(Z)
    nog = compute_nogueira_stability(Z)
    freqs = Z.mean(axis=0)
    return {
        "m_folds": int(m),
        "universe_d": int(d),
        "k_mean": float(k_m.mean()),
        "k_sd": float(k_m.std(ddof=1)),
        "k_min": int(k_m.min()),
        "k_max": int(k_m.max()),
        "selection_ratio": float(k_m.mean() / d),
        "jaccard_mean": float(jaccards.mean()),
        "jaccard_sd": float(jaccards.std(ddof=1)),
        "jaccard_median": float(np.median(jaccards)),
        "jaccard_q25": float(np.quantile(jaccards, 0.25)),
        "jaccard_q75": float(np.quantile(jaccards, 0.75)),
        "zero_overlap_ratio": float(np.mean(jaccards == 0.0)),
        "nogueira_phi": float(nog["nogueira_phi"]),
        "nogueira_se": float(nog["nogueira_se"]),
        "nogueira_ci95_low": float(nog["nogueira_ci95_low"]),
        "nogueira_ci95_high": float(nog["nogueira_ci95_high"]),
        "n_ever_selected": int(np.sum(freqs > 0.0)),
        "n_freq_ge_10pct": int(np.sum(freqs >= 0.10)),
        "n_freq_ge_20pct": int(np.sum(freqs >= 0.20)),
        "n_freq_ge_50pct": int(np.sum(freqs >= 0.50)),
        "n_freq_ge_80pct": int(np.sum(freqs >= 0.80)),
        "max_freq": float(freqs.max()),
    }


def _fast_jaccard_nogueira_from_binary(
    Z: np.ndarray, iu: np.ndarray, ju: np.ndarray
) -> tuple[float, float, float]:
    """向量化快速计算单次置换的 (平均 Jaccard, Nogueira phi, 平均覆盖模块数)。"""
    m, d = Z.shape
    inter = Z @ Z.T
    rs = Z.sum(axis=1)
    union = rs[iu] + rs[ju] - inter[iu, ju]
    j_mean = float(np.mean(np.where(union > 0.0, inter[iu, ju] / union, 1.0)))

    k_bar = float(rs.mean())
    denom = (k_bar / d) * (1.0 - k_bar / d)
    if denom <= 0.0:
        return j_mean, float("nan"), k_bar
    p_hat = Z.mean(axis=0)
    s_f2_mean = float(((m / (m - 1.0)) * p_hat * (1.0 - p_hat)).mean())
    phi = float(1.0 - s_f2_mean / denom)
    return j_mean, phi, k_bar


def run_random_module_baseline(
    selected_indices: np.ndarray,
    gene_to_mod_idx: np.ndarray,
    n_modules: int,
    real_jaccard: float,
    real_nogueira: float,
    n_perms: int = N_RANDOM_PERMS,
    seed: int = RANDOM_PERM_SEED,
) -> dict[str, Any]:
    """保持模块数量及各模块大小完全不变，随机打乱基因—模块对应关系并重复 n_perms 次。"""
    rng = np.random.default_rng(seed)
    m = selected_indices.shape[0]
    p = len(gene_to_mod_idx)
    iu, ju = np.triu_indices(m, k=1)
    rows = np.arange(m)[:, None]

    rand_j = np.empty(n_perms, dtype=np.float64)
    rand_n = np.empty(n_perms, dtype=np.float64)
    rand_k = np.empty(n_perms, dtype=np.float64)
    Z_buf = np.zeros((m, n_modules), dtype=np.float32)

    for perm_i in range(n_perms):
        perm_mod_map = gene_to_mod_idx[rng.permutation(p)]
        mapped = perm_mod_map[selected_indices]
        Z_buf.fill(0.0)
        Z_buf[rows, mapped] = 1.0
        jm, nm, km = _fast_jaccard_nogueira_from_binary(Z_buf, iu, ju)
        rand_j[perm_i] = jm
        rand_n[perm_i] = nm
        rand_k[perm_i] = km

    def _summarize(vals: np.ndarray, real_val: float) -> dict[str, float]:
        q2_5, q97_5 = np.quantile(vals, [0.025, 0.975])
        mean_v = float(vals.mean())
        sd_v = float(vals.std(ddof=1))
        pct_rank = float(100.0 * np.mean(vals <= real_val))
        p_one_sided = float((1 + int(np.sum(vals >= real_val))) / (len(vals) + 1))
        return {
            "real": float(real_val),
            "rand_mean": mean_v,
            "rand_sd": sd_v,
            "rand_q2_5": float(q2_5),
            "rand_q97_5": float(q97_5),
            "diff_real_minus_rand": float(real_val - mean_v),
            "real_percentile": pct_rank,
            "perm_p_one_sided": p_one_sided,
        }

    return {
        "n_perms": int(n_perms),
        "seed": int(seed),
        "jaccard": _summarize(rand_j, real_jaccard),
        "nogueira": _summarize(rand_n, real_nogueira),
        "rand_k_mean": float(rand_k.mean()),
        "rand_k_sd": float(rand_k.std(ddof=1)),
        "rand_jaccard_samples": rand_j,
        "rand_nogueira_samples": rand_n,
    }


def compute_gene_selection_frequency(
    method: str,
    Z_gene: np.ndarray,
    selected_indices: np.ndarray,
    gene_df: pd.DataFrame,
    mapping_df: pd.DataFrame,
) -> pd.DataFrame:
    """计算每个基因在全部 200 折中的入选次数、频率及平均入选排名。"""
    m, p = Z_gene.shape
    counts = Z_gene.sum(axis=0).astype(int)
    freqs = counts / m

    # 计算每次入选时的排名（1..8）
    rank_sum = np.zeros(p, dtype=np.float64)
    for rank_pos in range(selected_indices.shape[1]):
        np.add.at(rank_sum, selected_indices[:, rank_pos], rank_pos + 1)
    mean_rank = np.divide(rank_sum, counts, out=np.full(p, np.nan), where=counts > 0)

    df = pd.DataFrame(
        {
            "method": method,
            "gene_idx": np.arange(p, dtype=int),
            "gene_id": gene_df["gene_id"].astype(str).to_numpy(),
            "gene_symbol": gene_df["gene_symbol"].astype("string").fillna("").to_numpy(),
            "display_label": gene_df["display_label"].astype(str).to_numpy(),
            "module_id": mapping_df["module_id"].to_numpy(),
            "module_size": mapping_df["module_size"].to_numpy(dtype=int),
            "selection_count": counts,
            "selection_freq": freqs,
            "mean_rank_when_selected": mean_rank,
        }
    )
    return df.sort_values(["selection_count", "mean_rank_when_selected", "gene_id"], ascending=[False, True, True]).reset_index(drop=True)


def analyze_substitution_and_coselection(
    method: str,
    Z_gene: np.ndarray,
    Z_mod: np.ndarray,
    C_mod: np.ndarray,
    gene_df: pd.DataFrame,
    mod_summary_df: pd.DataFrame,
    gene_to_mod_idx: np.ndarray,
    full_corr_matrix: np.ndarray,
    max_active_genes_per_module_for_pairs: int = 20,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """分析模块入选频率、替代选择特征、基因对交替入选及同模块多成员共同入选。"""
    m, n_mods = Z_mod.shape
    gene_counts = Z_gene.sum(axis=0).astype(int)
    gene_freqs = gene_counts / m
    gids = gene_df["gene_id"].astype(str).to_numpy()
    glabels = gene_df["display_label"].astype(str).to_numpy()

    # 预构建每个模块的基因下标数组
    mod_to_genes: list[np.ndarray] = [[] for _ in range(n_mods)]
    for g_idx, m_idx in enumerate(gene_to_mod_idx):
        mod_to_genes[int(m_idx)].append(g_idx)
    mod_to_genes_arr = [np.array(lst, dtype=int) for lst in mod_to_genes]

    mod_rows: list[dict[str, Any]] = []
    pair_rows: list[dict[str, Any]] = []

    for _, mrow in mod_summary_df.iterrows():
        m_idx = int(mrow["module_idx"])
        members = mod_to_genes_arr[m_idx]
        m_size = int(mrow["module_size"])
        c_col = C_mod[:, m_idx]
        z_col = Z_mod[:, m_idx]

        sel_folds = int(z_col.sum())
        p_mod = float(sel_folds / m)
        mem_counts = gene_counts[members]
        mem_freqs = gene_freqs[members]
        top_local = int(np.argmax(mem_counts))
        top_g = int(members[top_local])
        max_g_count = int(mem_counts[top_local])
        max_g_freq = float(mem_freqs[top_local])
        delta_p = float(p_mod - max_g_freq)
        n_ever = int(np.sum(mem_counts > 0))

        f0 = float(np.mean(c_col == 0))
        f1 = float(np.mean(c_col == 1))
        f2 = float(np.mean(c_col == 2))
        f3p = float(np.mean(c_col >= 3))
        coselect_folds = int(np.sum(c_col >= 2))
        coselect_freq = float(coselect_folds / m)
        cond_single = float(np.sum(c_col == 1) / sel_folds) if sel_folds > 0 else float("nan")
        cond_multi = float(coselect_folds / sel_folds) if sel_folds > 0 else float("nan")

        strict_flag = bool(
            (m_size >= 2)
            and (p_mod >= STRICT_MIN_MODULE_FREQ)
            and (n_ever >= STRICT_MIN_ACTIVE_MEMBERS)
            and (max_g_freq <= STRICT_MAX_GENE_FREQ)
        )

        mod_rows.append(
            {
                "method": method,
                "module_id": mrow["module_id"],
                "module_idx": m_idx,
                "module_size": m_size,
                "is_singleton": bool(mrow["is_singleton"]),
                "mean_abs_corr": float(mrow["mean_abs_corr"]),
                "min_abs_corr": float(mrow["min_abs_corr"]),
                "mod_selection_count": sel_folds,
                "mod_selection_freq": p_mod,
                "top_gene_id": gids[top_g],
                "top_gene_label": glabels[top_g],
                "top_gene_count": max_g_count,
                "max_gene_freq": max_g_freq,
                "delta_P": delta_p,
                "n_ever_selected_members": n_ever,
                "freq_0_members": f0,
                "freq_1_member": f1,
                "freq_2_members": f2,
                "freq_ge3_members": f3p,
                "coselection_count_ge2": coselect_folds,
                "coselection_freq_ge2": coselect_freq,
                "cond_single_member_ratio": cond_single,
                "cond_multi_member_ratio": cond_multi,
                "meets_strict_4_5_filter": strict_flag,
            }
        )

        # 模块内基因对交替入选 / 共同入选分析（仅对多成员且至少 2 个成员各入选 >= 2 折）
        if m_size >= 2:
            active_mem = members[gene_counts[members] >= 2]
            if len(active_mem) >= 2:
                # 若活跃成员过多（如特大模块），仅取频率最高的 top 20 以免组合数爆炸
                if len(active_mem) > max_active_genes_per_module_for_pairs:
                    top_ord = np.argsort(-gene_counts[active_mem])[:max_active_genes_per_module_for_pairs]
                    active_mem = active_mem[top_ord]
                else:
                    active_mem = active_mem[np.argsort(-gene_counts[active_mem])]

                for a_pos in range(len(active_mem)):
                    ga = int(active_mem[a_pos])
                    ia = Z_gene[:, ga] > 0.5
                    for b_pos in range(a_pos + 1, len(active_mem)):
                        gb = int(active_mem[b_pos])
                        ib = Z_gene[:, gb] > 0.5
                        n_both = int(np.sum(ia & ib))
                        n_a_only = int(np.sum(ia & ~ib))
                        n_b_only = int(np.sum(~ia & ib))
                        n_neither = int(m - n_both - n_a_only - n_b_only)
                        n_union = n_a_only + n_b_only + n_both
                        cond_one = float((n_a_only + n_b_only) / n_union) if n_union > 0 else float("nan")

                        # 指示变量 Phi 相关系数
                        fa = float(ia.mean())
                        fb = float(ib.mean())
                        denom_phi = np.sqrt(fa * (1.0 - fa) * fb * (1.0 - fb))
                        phi_corr = (
                            float((np.mean(ia & ib) - fa * fb) / denom_phi)
                            if denom_phi > 0.0
                            else float("nan")
                        )

                        table = [[n_both, n_a_only], [n_b_only, n_neither]]
                        or_val, p_two = fisher_exact(table, alternative="two-sided")
                        _, p_less = fisher_exact(table, alternative="less")

                        expr_r = float(full_corr_matrix[ga, gb])
                        pair_rows.append(
                            {
                                "method": method,
                                "module_id": mrow["module_id"],
                                "module_size": m_size,
                                "mod_selection_freq": p_mod,
                                "meets_strict_4_5_filter": strict_flag,
                                "gene_id_A": gids[ga],
                                "gene_label_A": glabels[ga],
                                "gene_freq_A": fa,
                                "gene_id_B": gids[gb],
                                "gene_label_B": glabels[gb],
                                "gene_freq_B": fb,
                                "n_A_only": n_a_only,
                                "n_B_only": n_b_only,
                                "n_both": n_both,
                                "n_neither": n_neither,
                                "n_union": n_union,
                                "expr_corr_r": expr_r,
                                "expr_abs_r": abs(expr_r),
                                "selection_phi_corr": phi_corr,
                                "cond_exactly_one_ratio": cond_one,
                                "fisher_odds_ratio": float(or_val),
                                "fisher_p_two_sided": float(p_two),
                                "fisher_p_less": float(p_less),
                            }
                        )

    mod_freq_df = pd.DataFrame(mod_rows).sort_values(
        ["mod_selection_freq", "delta_P", "module_id"], ascending=[False, False, True]
    ).reset_index(drop=True)

    pairs_df = pd.DataFrame(pair_rows)
    if len(pairs_df) > 0:
        pairs_df = pairs_df.sort_values(
            ["meets_strict_4_5_filter", "cond_exactly_one_ratio", "n_union"],
            ascending=[False, False, False],
        ).reset_index(drop=True)

    # 同模块多成员共选汇总
    n_distinct_mods_per_fold = Z_mod.sum(axis=1).astype(int)
    max_mem_per_fold = C_mod.max(axis=1).astype(int)
    folds_with_coselect = int(np.sum(max_mem_per_fold >= 2))
    mods_ever_coselected = int(np.sum(mod_freq_df["coselection_count_ge2"] > 0))
    n_repeat_coselect_pairs_ge10 = int(np.sum(pairs_df["n_both"] >= 10)) if len(pairs_df) > 0 else 0
    n_repeat_coselect_pairs_ge20 = int(np.sum(pairs_df["n_both"] >= 20)) if len(pairs_df) > 0 else 0

    top_coselect_pair = ""
    if len(pairs_df) > 0:
        tp = pairs_df.sort_values("n_both", ascending=False).iloc[0]
        top_coselect_pair = f"{tp['module_id']}: {tp['gene_label_A']}-{tp['gene_label_B']} ({int(tp['n_both'])}/{m}折, r={tp['expr_corr_r']:.3f})"

    coselect_summary = {
        "method": method,
        "folds_total": int(m),
        "folds_with_coselection_ge2": folds_with_coselect,
        "pct_folds_with_coselection_ge2": float(100.0 * folds_with_coselect / m),
        "distinct_modules_mean": float(n_distinct_mods_per_fold.mean()),
        "distinct_modules_median": float(np.median(n_distinct_mods_per_fold)),
        "distinct_modules_min": int(n_distinct_mods_per_fold.min()),
        "distinct_modules_max": int(n_distinct_mods_per_fold.max()),
        "max_members_same_module_in_fold_mean": float(max_mem_per_fold.mean()),
        "max_members_same_module_in_fold_max": int(max_mem_per_fold.max()),
        "modules_ever_coselected_ge2": mods_ever_coselected,
        "pairs_coselected_ge10_folds": n_repeat_coselect_pairs_ge10,
        "pairs_coselected_ge20_folds": n_repeat_coselect_pairs_ge20,
        "strict_4_5_modules_count": int(mod_freq_df["meets_strict_4_5_filter"].sum()),
        "top_coselected_pair": top_coselect_pair,
    }
    return mod_freq_df, pairs_df, coselect_summary


def verify_all_calculations(
    p: int,
    mod_bundle: dict[str, Any],
    per_method_data: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """核验模块映射、计数恒等式、P(M) >= max P(g)、稳定性范围与随机对照尺寸保持。"""
    gene_to_mod = mod_bundle["gene_to_mod_idx"]
    mod_summary = mod_bundle["module_summary"]
    n_mods = len(mod_summary)

    mapping_complete = bool(len(gene_to_mod) == p and np.all((gene_to_mod >= 0) & (gene_to_mod < n_mods)))
    size_sum_ok = bool(int(mod_summary["module_size"].sum()) == p)
    unique_ids_ok = bool(mod_summary["module_id"].nunique() == n_mods)

    method_checks: dict[str, Any] = {}
    all_ok = mapping_complete and size_sum_ok and unique_ids_ok

    for method, d in per_method_data.items():
        Z_g = d["Z_gene"]
        Z_m = d["Z_mod"]
        C_m = d["C_mod"]
        mf = d["mod_freq_df"]
        gs = d["gene_stats"]
        ms = d["mod_stats"]

        z_eq_c = bool(np.array_equal(Z_m, (C_m >= 1).astype(np.float64)))
        fold_sum_ok = bool(np.all(C_m.sum(axis=1) == Z_g.sum(axis=1)))
        pm_ge_max_pg = bool(np.all(mf["mod_selection_freq"].to_numpy() + 1e-12 >= mf["max_gene_freq"].to_numpy()))
        j_range_ok = bool(0.0 <= gs["jaccard_mean"] <= 1.0 and 0.0 <= ms["jaccard_mean"] <= 1.0)
        nog_finite = bool(np.isfinite(gs["nogueira_phi"]) and np.isfinite(ms["nogueira_phi"]))
        rand_p_ok = bool(
            0.0 < d["rand_baseline"]["jaccard"]["perm_p_one_sided"] <= 1.0
            and 0.0 < d["rand_baseline"]["nogueira"]["perm_p_one_sided"] <= 1.0
        )
        ok = z_eq_c and fold_sum_ok and pm_ge_max_pg and j_range_ok and nog_finite and rand_p_ok
        all_ok = all_ok and ok
        method_checks[method] = {
            "Z_mod_equals_C_mod_ge1": z_eq_c,
            "fold_member_count_sum_equals_K": fold_sum_ok,
            "P_module_ge_max_P_gene": pm_ge_max_pg,
            "jaccard_bounds_ok": j_range_ok,
            "nogueira_finite": nog_finite,
            "random_perm_p_bounds_ok": rand_p_ok,
            "passed": ok,
        }

    return {
        "mapping_complete": mapping_complete,
        "module_size_sum_equals_p": size_sum_ok,
        "unique_module_ids": unique_ids_ok,
        "methods": method_checks,
        "all_passed": bool(all_ok),
    }
