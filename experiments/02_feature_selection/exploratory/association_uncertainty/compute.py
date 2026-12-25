"""核心计算：分层重采样、双遍流式相关不确定性估计、公式(5-2)边权惩罚、定量统计与校验。"""

from __future__ import annotations

import time
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from .config import (
    ALL_DAYS,
    ALPHAS,
    DETAIL_CORR_BINS,
    FIG3_CORR_BINS,
    MAIN_ALPHA,
    N_RESAMPLES,
    REF_CORR_THRESHOLD,
    REF_SD_THRESHOLD,
    RESAMPLE_FRACTION,
    SEED,
    STRONG_THRESHOLDS,
    TOP_HIGH_UNC_PAIRS,
    TOP_N_HEATMAP,
)


def _format_eta(seconds: float) -> str:
    if not np.isfinite(seconds) or seconds < 0:
        return "估算中"
    if seconds < 60:
        return f"{seconds:.1f}s"
    return f"{int(seconds // 60)}m{seconds % 60:04.1f}s"


def generate_stratified_resamples(
    sample_df: pd.DataFrame,
    n_resamples: int = N_RESAMPLES,
    seed: int = SEED,
    fraction: float = RESAMPLE_FRACTION,
) -> tuple[list[np.ndarray], pd.DataFrame, pd.DataFrame]:
    """按历史时间窗（活跃期 vs 非活跃期）分层无放回抽取约 50% 样本。"""
    rng = np.random.default_rng(seed)
    active_pos = np.flatnonzero(sample_df["window"].to_numpy() == "active")
    inactive_pos = np.flatnonzero(sample_df["window"].to_numpy() == "inactive")
    n_active_draw = max(2, int(round(len(active_pos) * fraction)))
    n_inactive_draw = max(2, int(round(len(inactive_pos) * fraction)))

    days_arr = sample_df["day"].to_numpy(dtype=int)
    gsm_arr = sample_df["GSM编号"].astype(str).to_numpy()

    indices_list: list[np.ndarray] = []
    rows: list[dict[str, Any]] = []
    for b in range(n_resamples):
        pick_a = rng.choice(active_pos, size=n_active_draw, replace=False)
        pick_i = rng.choice(inactive_pos, size=n_inactive_draw, replace=False)
        idx = np.sort(np.concatenate([pick_a, pick_i]))
        indices_list.append(idx)
        sub_days = days_arr[idx]
        rec: dict[str, Any] = {
            "resample_id": b + 1,
            "n_total": int(len(idx)),
            "n_active": int(len(pick_a)),
            "n_inactive": int(len(pick_i)),
        }
        for d in ALL_DAYS:
            rec[f"n_D{d}"] = int(np.sum(sub_days == d))
        rec["sample_indices"] = ",".join(str(i) for i in idx)
        rec["gsm_ids"] = ",".join(gsm_arr[idx])
        rows.append(rec)

    comp_df = pd.DataFrame(rows)

    # 汇总各时间点出现次数与缺失情况
    tp_rows = []
    for d in ALL_DAYS:
        col = f"n_D{d}"
        orig_n = int(np.sum(days_arr == d))
        vals = comp_df[col].to_numpy(dtype=int)
        dist = {int(k): int(np.sum(vals == k)) for k in sorted(np.unique(vals))}
        tp_rows.append(
            {
                "timepoint": f"D{d}",
                "window": "active" if d in (3, 7, 14) else "inactive",
                "full_sample_n": orig_n,
                "mean_n": float(vals.mean()),
                "sd_n": float(vals.std(ddof=1)),
                "min_n": int(vals.min()),
                "max_n": int(vals.max()),
                "zero_count_resamples": int(np.sum(vals == 0)),
                "zero_count_pct": float(100.0 * np.mean(vals == 0)),
                "count_distribution": "; ".join(f"{k}份:{v}次" for k, v in dist.items()),
            }
        )
    tp_summary_df = pd.DataFrame(tp_rows)
    return indices_list, comp_df, tp_summary_df


def residualize_by_window(X: np.ndarray, is_active_mask: np.ndarray) -> np.ndarray:
    """去除时间窗类别均值（活跃期与非活跃期分别中心化），不修改原数组。"""
    out = np.array(X, dtype=np.float64, copy=True)
    act = np.asarray(is_active_mask, dtype=bool)
    inact = ~act
    if not np.any(act) or not np.any(inact):
        raise ValueError("分层均值残差化要求活跃期与非活跃期均至少包含 1 个样本")
    out[:, act] -= out[:, act].mean(axis=1, keepdims=True)
    out[:, inact] -= out[:, inact].mean(axis=1, keepdims=True)
    return out


def pearson_corr_matrix(X: np.ndarray, ss_tol: float = 1e-24) -> tuple[np.ndarray, np.ndarray]:
    """计算基因间有符号 Pearson 相关矩阵；零方差基因返回 NaN，绝不填 0。"""
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or X.shape[1] < 2:
        raise ValueError("计算相关矩阵要求二维数组且样本数 >= 2")
    Xc = X - X.mean(axis=1, keepdims=True)
    ss = np.sum(Xc * Xc, axis=1)
    valid = np.isfinite(ss) & (ss > ss_tol)
    zero_var_idx = np.flatnonzero(~valid)

    Z = np.full_like(Xc, np.nan, dtype=np.float64)
    if np.any(valid):
        inv_norm = 1.0 / np.sqrt(ss[valid])
        Z[valid] = Xc[valid] * inv_norm[:, None]

    # 对零方差行避免 NaN 传播污染矩阵乘法开销，先置 0 计算后再写回 NaN
    Z_safe = Z.copy()
    if len(zero_var_idx) > 0:
        Z_safe[zero_var_idx] = 0.0
    R = Z_safe @ Z_safe.T
    np.clip(R, -1.0, 1.0, out=R)
    R = 0.5 * (R + R.T)
    if len(zero_var_idx) > 0:
        R[zero_var_idx, :] = np.nan
        R[:, zero_var_idx] = np.nan
    diag_idx = np.arange(X.shape[0])
    R[diag_idx, diag_idx] = np.where(valid, 1.0, np.nan)
    return R, zero_var_idx


def _quantiles_and_stats(arr: np.ndarray, prefix: str = "") -> dict[str, float]:
    valid = arr[np.isfinite(arr)]
    if len(valid) == 0:
        return {f"{prefix}{k}": float("nan") for k in ("mean", "sd", "min", "q25", "median", "q75", "p90", "p95", "max")}
    q = np.quantile(valid, [0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 1.0])
    return {
        f"{prefix}mean": float(valid.mean()),
        f"{prefix}sd": float(valid.std(ddof=1)) if len(valid) > 1 else 0.0,
        f"{prefix}min": float(q[0]),
        f"{prefix}q25": float(q[1]),
        f"{prefix}median": float(q[2]),
        f"{prefix}q75": float(q[3]),
        f"{prefix}p90": float(q[4]),
        f"{prefix}p95": float(q[5]),
        f"{prefix}max": float(q[6]),
    }


def _bin_mask(values: np.ndarray, lo: float, hi: float, is_last: bool) -> np.ndarray:
    if is_last:
        return (values >= lo) & (values <= hi)
    return (values >= lo) & (values < hi)


def _symmetric_from_upper_subset(
    upper_vals: np.ndarray, p: int, iu: np.ndarray, ju: np.ndarray, subset_idx: np.ndarray, diag_val: float
) -> np.ndarray:
    """从全矩阵上三角向量高效提取指定基因子集的对称方阵（无需物化全 p×p 矩阵）。"""
    k = len(subset_idx)
    rank_map = np.full(p, -1, dtype=np.int32)
    rank_map[subset_idx] = np.arange(k, dtype=np.int32)
    ri = rank_map[iu]
    rj = rank_map[ju]
    mask = (ri >= 0) & (rj >= 0)
    sub = np.full((k, k), diag_val, dtype=np.float64)
    vals = upper_vals[mask]
    si = ri[mask]
    sj = rj[mask]
    sub[si, sj] = vals
    sub[sj, si] = vals
    return sub


def _build_summary_tables(
    gene_df: pd.DataFrame,
    iu: np.ndarray,
    ju: np.ndarray,
    full_r: np.ndarray,
    full_abs_r: np.ndarray,
    mean_r: np.ndarray,
    mean_abs_r: np.ndarray,
    sd_r: np.ndarray,
    sign_flip_rate: np.ndarray,
    minor_sign_rate: np.ndarray,
    strong_ret_07: np.ndarray,
    strong_ret_07_same_sign: np.ndarray,
    strong_ret_08: np.ndarray,
    mean_W: dict[float, np.ndarray],
    alphas: tuple[float, ...],
    valid_count_p1: np.ndarray,
    zv_per_resample: np.ndarray,
    invalid_pairs_per_resample: np.ndarray,
    full_zv_count: int,
    n_resamples: int,
) -> dict[str, Any]:
    total_pairs = int(len(full_r))
    valid_mask = np.isfinite(full_abs_r) & np.isfinite(mean_abs_r) & np.isfinite(sd_r) & (valid_count_p1 >= 2)
    n_valid = int(valid_mask.sum())
    n_invalid = total_pairs - n_valid
    n_partial_valid = int(np.sum(valid_mask & (valid_count_p1 < n_resamples)))

    fr = full_abs_r[valid_mask]
    mar = mean_abs_r[valid_mask]
    sd = sd_r[valid_mask]
    sfr = sign_flip_rate[valid_mask]
    msr = minor_sign_rate[valid_mask]
    sr07 = strong_ret_07[valid_mask]
    sr07_same = strong_ret_07_same_sign[valid_mask]
    sr08 = strong_ret_08[valid_mask]

    # 1. 全局汇总统计
    overall_rows: list[dict[str, Any]] = [
        {"metric": "total_upper_pairs", "value": total_pairs, "pct_of_valid": "", "note": "C(p,2) 不含对角线"},
        {"metric": "valid_upper_pairs", "value": n_valid, "pct_of_valid": 100.0, "note": "全样本与至少2次重采样有效"},
        {"metric": "invalid_upper_pairs", "value": n_invalid, "pct_of_valid": 100.0 * n_invalid / total_pairs, "note": "因零方差无法计算"},
        {"metric": "partial_valid_pairs_lt_B", "value": n_partial_valid, "pct_of_valid": 100.0 * n_partial_valid / n_valid, "note": "至少1次重采样中零方差"},
        {"metric": "full_sample_zero_var_genes", "value": full_zv_count, "pct_of_valid": "", "note": "全样本零方差基因数"},
        {"metric": "resample_zero_var_total_events", "value": int(zv_per_resample.sum()), "pct_of_valid": "", "note": "跨B次重采样零方差基因总人次"},
        {"metric": "resample_zero_var_max_in_single", "value": int(zv_per_resample.max()), "pct_of_valid": "", "note": "单次重采样最多零方差基因数"},
    ]

    for thr in STRONG_THRESHOLDS:
        cnt_full = int(np.sum(fr >= thr))
        cnt_mean = int(np.sum(mar >= thr))
        overall_rows.append(
            {
                "metric": f"full_abs_r_ge_{thr:.1f}",
                "value": cnt_full,
                "pct_of_valid": 100.0 * cnt_full / n_valid,
                "note": f"原始全样本 |R| >= {thr:.1f}",
            }
        )
        overall_rows.append(
            {
                "metric": f"mean_abs_r_ge_{thr:.1f}",
                "value": cnt_mean,
                "pct_of_valid": 100.0 * cnt_mean / n_valid,
                "note": f"重采样平均 |r| >= {thr:.1f}",
            }
        )

    # 不确定性全局分布
    sd_stats = _quantiles_and_stats(sd)
    for k, v in sd_stats.items():
        overall_rows.append(
            {"metric": f"sd_r_{k}", "value": v, "pct_of_valid": "", "note": "有符号相关系数重采样样本标准差(ddof=1)"}
        )

    # 原始强相关且高波动区域（|R| >= 0.7 且 S_ij >= 0.2）
    mask_full_07 = fr >= REF_CORR_THRESHOLD
    n_full_07 = int(mask_full_07.sum())
    mask_hi_hi = mask_full_07 & (sd >= REF_SD_THRESHOLD)
    n_hi_hi = int(mask_hi_hi.sum())
    pct_of_07 = (100.0 * n_hi_hi / n_full_07) if n_full_07 > 0 else float("nan")
    overall_rows.extend(
        [
            {
                "metric": "high_corr_high_unc_pairs_full07_sd02",
                "value": n_hi_hi,
                "pct_of_valid": 100.0 * n_hi_hi / n_valid,
                "note": f"|R| >= {REF_CORR_THRESHOLD} 且 S_ij >= {REF_SD_THRESHOLD}（占强相关对 {pct_of_07:.2f}%）",
            },
            {
                "metric": "high_corr_high_unc_pct_within_full07",
                "value": pct_of_07,
                "pct_of_valid": "",
                "note": f"|R| >= {REF_CORR_THRESHOLD} 中 S_ij >= {REF_SD_THRESHOLD} 的比例(%)",
            },
        ]
    )

    # 平均绝对相关 >= 0.7 且 S_ij >= 0.2（同一重采样口径补充）
    mask_mar_07 = mar >= REF_CORR_THRESHOLD
    n_mar_07 = int(mask_mar_07.sum())
    n_mar_hi_hi = int((mask_mar_07 & (sd >= REF_SD_THRESHOLD)).sum())
    pct_mar_07 = (100.0 * n_mar_hi_hi / n_mar_07) if n_mar_07 > 0 else float("nan")
    overall_rows.extend(
        [
            {
                "metric": "high_mean_corr_high_unc_pairs_mar07_sd02",
                "value": n_mar_hi_hi,
                "pct_of_valid": 100.0 * n_mar_hi_hi / n_valid,
                "note": f"mean|r| >= {REF_CORR_THRESHOLD} 且 S_ij >= {REF_SD_THRESHOLD}（占该组 {pct_mar_07:.2f}%）",
            },
            {
                "metric": "high_mean_corr_high_unc_pct_within_mar07",
                "value": pct_mar_07,
                "pct_of_valid": "",
                "note": f"mean|r| >= {REF_CORR_THRESHOLD} 中 S_ij >= {REF_SD_THRESHOLD} 的比例(%)",
            },
        ]
    )

    # 原始强相关对的保持频率与方向翻转频率
    for thr in STRONG_THRESHOLDS:
        m = fr >= thr
        if int(m.sum()) == 0:
            continue
        overall_rows.extend(
            [
                {
                    "metric": f"full_ge_{thr:.1f}_mean_strong_retention_07",
                    "value": float(np.nanmean(sr07[m])),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对在重采样中 |r|>={REF_CORR_THRESHOLD} 的平均保持频率",
                },
                {
                    "metric": f"full_ge_{thr:.1f}_mean_strong_retention_07_same_sign",
                    "value": float(np.nanmean(sr07_same[m])),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对保持同向且 |r|>={REF_CORR_THRESHOLD} 的平均频率",
                },
                {
                    "metric": f"full_ge_{thr:.1f}_mean_sign_flip_rate",
                    "value": float(np.nanmean(sfr[m])),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对相对全样本符号翻转的平均频率",
                },
                {
                    "metric": f"full_ge_{thr:.1f}_pct_pairs_any_sign_flip",
                    "value": float(100.0 * np.mean(sfr[m] > 0)),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对中至少发生1次方向翻转的比例(%)",
                },
                {
                    "metric": f"full_ge_{thr:.1f}_mean_minor_sign_rate",
                    "value": float(np.nanmean(msr[m])),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对在重采样间正负少数派比例均值",
                },
                {
                    "metric": f"full_ge_{thr:.1f}_median_sd_r",
                    "value": float(np.nanmedian(sd[m])),
                    "pct_of_valid": "",
                    "note": f"|R|>={thr:.1f} 对的重采样标准差中位数",
                },
            ]
        )

    # 2. 原始相关强度细分区间分布
    full_bin_rows = []
    for idx_b in range(len(DETAIL_CORR_BINS) - 1):
        lo, hi = DETAIL_CORR_BINS[idx_b], DETAIL_CORR_BINS[idx_b + 1]
        is_last = idx_b == len(DETAIL_CORR_BINS) - 2
        m = _bin_mask(fr, lo, hi, is_last)
        cnt = int(m.sum())
        label = f"[{lo:.1f},{hi:.1f}]" if is_last else f"[{lo:.1f},{hi:.1f})"
        full_bin_rows.append(
            {
                "corr_bin": label,
                "pair_count": cnt,
                "pair_pct": 100.0 * cnt / n_valid,
                "sd_r_mean": float(sd[m].mean()) if cnt else float("nan"),
                "sd_r_median": float(np.median(sd[m])) if cnt else float("nan"),
                "sd_r_q25": float(np.quantile(sd[m], 0.25)) if cnt else float("nan"),
                "sd_r_q75": float(np.quantile(sd[m], 0.75)) if cnt else float("nan"),
                "pct_sd_ge_02": float(100.0 * np.mean(sd[m] >= REF_SD_THRESHOLD)) if cnt else float("nan"),
            }
        )

    # 3. 图 3 五区间及累积强相关区间的不确定性分布
    unc_bin_rows = []
    mw1_valid = mean_W[MAIN_ALPHA][valid_mask]
    for idx_b in range(len(FIG3_CORR_BINS) - 1):
        lo, hi = FIG3_CORR_BINS[idx_b], FIG3_CORR_BINS[idx_b + 1]
        is_last = idx_b == len(FIG3_CORR_BINS) - 2
        m = _bin_mask(fr, lo, hi, is_last)
        cnt = int(m.sum())
        label = f"[{lo:.1f},{hi:.1f}]" if is_last else f"[{lo:.1f},{hi:.1f})"
        row = {
            "group_type": "interval",
            "corr_bin": label,
            "pair_count": cnt,
            "pair_pct": 100.0 * cnt / n_valid,
        }
        row.update(_quantiles_and_stats(sd[m], prefix="sd_r_"))
        row["pct_sd_ge_02"] = float(100.0 * np.mean(sd[m] >= REF_SD_THRESHOLD)) if cnt else float("nan")
        row["mean_abs_r_mean"] = float(mar[m].mean()) if cnt else float("nan")
        row["mean_W_alpha1_mean"] = float(mw1_valid[m].mean()) if cnt else float("nan")
        row["sign_flip_rate_mean"] = float(np.nanmean(sfr[m])) if cnt else float("nan")
        row["pct_any_sign_flip"] = float(100.0 * np.mean(sfr[m] > 0)) if cnt else float("nan")
        row["strong_ret_07_mean"] = float(np.nanmean(sr07[m])) if cnt else float("nan")
        row["strong_ret_07_same_sign_mean"] = float(np.nanmean(sr07_same[m])) if cnt else float("nan")
        row["strong_ret_08_mean"] = float(np.nanmean(sr08[m])) if cnt else float("nan")
        unc_bin_rows.append(row)

    for thr in STRONG_THRESHOLDS:
        m = fr >= thr
        cnt = int(m.sum())
        row = {
            "group_type": "cumulative",
            "corr_bin": f">={thr:.1f}",
            "pair_count": cnt,
            "pair_pct": 100.0 * cnt / n_valid,
        }
        row.update(_quantiles_and_stats(sd[m], prefix="sd_r_"))
        row["pct_sd_ge_02"] = float(100.0 * np.mean(sd[m] >= REF_SD_THRESHOLD)) if cnt else float("nan")
        row["mean_abs_r_mean"] = float(mar[m].mean()) if cnt else float("nan")
        row["mean_W_alpha1_mean"] = float(mw1_valid[m].mean()) if cnt else float("nan")
        row["sign_flip_rate_mean"] = float(np.nanmean(sfr[m])) if cnt else float("nan")
        row["pct_any_sign_flip"] = float(100.0 * np.mean(sfr[m] > 0)) if cnt else float("nan")
        row["strong_ret_07_mean"] = float(np.nanmean(sr07[m])) if cnt else float("nan")
        row["strong_ret_07_same_sign_mean"] = float(np.nanmean(sr07_same[m])) if cnt else float("nan")
        row["strong_ret_08_mean"] = float(np.nanmean(sr08[m])) if cnt else float("nan")
        unc_bin_rows.append(row)

    # 4. 不同 α 下的边权敏感性分析（统一对比 α=0 的同一批重采样平均绝对相关矩阵）
    base_w = mean_W[0.0][valid_mask]
    base_mean = float(base_w.mean())
    base_strong07_mask = base_w >= 0.7
    n_base_strong07 = int(base_strong07_mask.sum())
    alpha_rows = []
    for alpha in alphas:
        w = mean_W[alpha][valid_mask]
        q = np.quantile(w, [0.25, 0.5, 0.75, 0.9, 0.95])
        w_mean = float(w.mean())
        mean_drop = float((base_w - w).mean())
        rel_drop_pct = 100.0 * (base_mean - w_mean) / base_mean if base_mean > 0 else float("nan")
        cnt_nz = int(np.sum(w > 0.0))
        cnt_03 = int(np.sum(w >= 0.3))
        cnt_05 = int(np.sum(w >= 0.5))
        cnt_07 = int(np.sum(w >= 0.7))
        cnt_08 = int(np.sum(w >= 0.8))
        cnt_09 = int(np.sum(w >= 0.9))
        ret_07 = float(100.0 * np.sum(w[base_strong07_mask] >= 0.7) / n_base_strong07) if n_base_strong07 > 0 else float("nan")
        alpha_rows.append(
            {
                "alpha": float(alpha),
                "mean_weight": w_mean,
                "sd_weight": float(w.std(ddof=1)),
                "q25_weight": float(q[0]),
                "median_weight": float(q[1]),
                "q75_weight": float(q[2]),
                "p90_weight": float(q[3]),
                "p95_weight": float(q[4]),
                "mean_abs_drop_vs_alpha0": mean_drop,
                "relative_drop_pct_vs_alpha0": rel_drop_pct,
                "nonzero_count": cnt_nz,
                "nonzero_pct": 100.0 * cnt_nz / n_valid,
                "ge_0.3_count": cnt_03,
                "ge_0.3_pct": 100.0 * cnt_03 / n_valid,
                "ge_0.5_count": cnt_05,
                "ge_0.5_pct": 100.0 * cnt_05 / n_valid,
                "ge_0.7_count": cnt_07,
                "ge_0.7_pct": 100.0 * cnt_07 / n_valid,
                "ge_0.8_count": cnt_08,
                "ge_0.8_pct": 100.0 * cnt_08 / n_valid,
                "ge_0.9_count": cnt_09,
                "ge_0.9_pct": 100.0 * cnt_09 / n_valid,
                "base_strong07_retained_pct": ret_07,
            }
        )

    # 5. 代表性“高原始相关但高波动”基因对 Top-100（客观按 sd_r 降序截取）
    hi_hi_full_idx = np.flatnonzero(
        valid_mask & (full_abs_r >= REF_CORR_THRESHOLD) & (sd_r >= REF_SD_THRESHOLD)
    )
    if len(hi_hi_full_idx) > 0:
        order = hi_hi_full_idx[np.argsort(-sd_r[hi_hi_full_idx], kind="mergesort")[:TOP_HIGH_UNC_PAIRS]]
        gids = gene_df["gene_id"].to_numpy()
        glabels = gene_df["display_label"].to_numpy()
        pair_rows = []
        for rank_i, k_idx in enumerate(order, start=1):
            gi, gj = int(iu[k_idx]), int(ju[k_idx])
            pair_rows.append(
                {
                    "rank_by_sd": rank_i,
                    "gene_id_1": gids[gi],
                    "gene_label_1": glabels[gi],
                    "gene_id_2": gids[gj],
                    "gene_label_2": glabels[gj],
                    "full_r": float(full_r[k_idx]),
                    "full_abs_r": float(full_abs_r[k_idx]),
                    "mean_r": float(mean_r[k_idx]),
                    "mean_abs_r": float(mean_abs_r[k_idx]),
                    "sd_r": float(sd_r[k_idx]),
                    "sign_flip_rate": float(sign_flip_rate[k_idx]),
                    "minor_sign_rate": float(minor_sign_rate[k_idx]),
                    "strong_retention_07": float(strong_ret_07[k_idx]),
                    "strong_retention_07_same_sign": float(strong_ret_07_same_sign[k_idx]),
                    "mean_W_alpha0": float(mean_W[0.0][k_idx]),
                    "mean_W_alpha1": float(mean_W[MAIN_ALPHA][k_idx]),
                }
            )
        top_pairs_df = pd.DataFrame(pair_rows)
    else:
        top_pairs_df = pd.DataFrame(
            columns=[
                "rank_by_sd", "gene_id_1", "gene_label_1", "gene_id_2", "gene_label_2",
                "full_r", "full_abs_r", "mean_r", "mean_abs_r", "sd_r", "sign_flip_rate",
                "minor_sign_rate", "strong_retention_07", "strong_retention_07_same_sign",
                "mean_W_alpha0", "mean_W_alpha1",
            ]
        )

    return {
        "overall_summary": pd.DataFrame(overall_rows),
        "full_corr_bins": pd.DataFrame(full_bin_rows),
        "uncertainty_by_corr_bin": pd.DataFrame(unc_bin_rows),
        "alpha_sensitivity": pd.DataFrame(alpha_rows),
        "high_corr_high_uncertainty_pairs": top_pairs_df,
        "zero_var_audit": {
            "full_sample_zero_var_genes": full_zv_count,
            "total_pairs": total_pairs,
            "valid_pairs": n_valid,
            "invalid_pairs": n_invalid,
            "partial_valid_pairs_lt_B": n_partial_valid,
            "resample_zv_counts_per_iter": [int(x) for x in zv_per_resample],
            "resample_invalid_pairs_per_iter": [int(x) for x in invalid_pairs_per_resample],
            "max_zv_in_single_resample": int(zv_per_resample.max()),
            "total_zv_events": int(zv_per_resample.sum()),
        },
    }


def _compute_plot_caches(
    full_abs_r: np.ndarray,
    sd_r: np.ndarray,
    valid_mask: np.ndarray,
    hex_grid: int = 80,
    n_trend_bins: int = 20,
    violin_bins: int = 120,
) -> dict[str, Any]:
    """预计算全量数据的精确趋势曲线、小提琴密度直方图与箱线统计，避免绘图时采样失真。"""
    fr = full_abs_r[valid_mask]
    sd = sd_r[valid_mask]
    sd_max = float(np.max(sd)) if len(sd) > 0 else 0.5
    sd_max_safe = max(sd_max, 1e-6)

    # 图 2 连续中位数/四分位趋势线（20 个等宽 |R| 区间）
    edges = np.linspace(0.0, 1.0, n_trend_bins + 1)
    trend_x, trend_q25, trend_med, trend_q75, trend_n = [], [], [], [], []
    for i in range(n_trend_bins):
        m = _bin_mask(fr, edges[i], edges[i + 1], i == n_trend_bins - 1)
        if np.any(m):
            q = np.quantile(sd[m], [0.25, 0.5, 0.75])
            trend_x.append(float(0.5 * (edges[i] + edges[i + 1])))
            trend_q25.append(float(q[0]))
            trend_med.append(float(q[1]))
            trend_q75.append(float(q[2]))
            trend_n.append(int(m.sum()))

    # 图 3 五区间精确直方图密度 + 精确分位数
    hist_edges = np.linspace(0.0, sd_max_safe, violin_bins + 1)
    hist_centers = 0.5 * (hist_edges[:-1] + hist_edges[1:])
    fig3_cache = []
    for idx_b in range(len(FIG3_CORR_BINS) - 1):
        lo, hi = FIG3_CORR_BINS[idx_b], FIG3_CORR_BINS[idx_b + 1]
        is_last = idx_b == len(FIG3_CORR_BINS) - 2
        m = _bin_mask(fr, lo, hi, is_last)
        vals = sd[m]
        label = f"[{lo:.1f},{hi:.1f}]" if is_last else f"[{lo:.1f},{hi:.1f})"
        if len(vals) == 0:
            fig3_cache.append(
                {
                    "label": label,
                    "count": 0,
                    "pct": 0.0,
                    "mean": float("nan"),
                    "p05": float("nan"),
                    "q25": float("nan"),
                    "median": float("nan"),
                    "q75": float("nan"),
                    "p95": float("nan"),
                    "hist_centers": hist_centers,
                    "density": np.zeros_like(hist_centers),
                }
            )
            continue
        counts, _ = np.histogram(vals, bins=hist_edges, density=True)
        q = np.quantile(vals, [0.05, 0.25, 0.5, 0.75, 0.95])
        fig3_cache.append(
            {
                "label": label,
                "count": int(len(vals)),
                "pct": float(100.0 * len(vals) / len(fr)),
                "mean": float(vals.mean()),
                "p05": float(q[0]),
                "q25": float(q[1]),
                "median": float(q[2]),
                "q75": float(q[3]),
                "p95": float(q[4]),
                "hist_centers": hist_centers,
                "density": counts,
            }
        )

    return {
        "sd_max": sd_max,
        "trend": {
            "x": np.array(trend_x),
            "q25": np.array(trend_q25),
            "median": np.array(trend_med),
            "q75": np.array(trend_q75),
            "n": np.array(trend_n),
        },
        "fig3_bins": fig3_cache,
    }


def run_association_uncertainty(
    X: np.ndarray,
    gene_df: pd.DataFrame,
    is_active_mask: np.ndarray,
    resample_indices: list[np.ndarray],
    alphas: tuple[float, ...] = ALPHAS,
    residualize: bool = False,
    label: str = "raw",
    verbose: bool = True,
) -> dict[str, Any]:
    """执行双遍流式重采样关联不确定性分析，不同时驻留 B 个完整 p×p 矩阵。"""
    p, n = X.shape
    n_resamples = len(resample_indices)
    iu, ju = np.triu_indices(p, k=1)
    n_pairs = len(iu)

    if verbose:
        mode_desc = "去除时间窗均值后的残差相关" if residualize else "原始 Pearson 相关"
        print(f"\n[{label}] 开始分析 ({mode_desc}): p={p}, n={n}, M={n_pairs:,} 基因对, B={n_resamples}", flush=True)

    # 全样本参考相关矩阵
    X_full = residualize_by_window(X, is_active_mask) if residualize else X
    R_full, full_zv_idx = pearson_corr_matrix(X_full)
    full_r = R_full[iu, ju].copy()
    full_abs_r = np.abs(full_r)
    del R_full

    # Pass 1: Welford 在线均值、有符号样本标准差 (ddof=1)、绝对相关均值、符号翻转与强相关保持率
    count = np.zeros(n_pairs, dtype=np.int32)
    mean_r = np.zeros(n_pairs, dtype=np.float64)
    m2_r = np.zeros(n_pairs, dtype=np.float64)
    sum_abs_r = np.zeros(n_pairs, dtype=np.float64)
    pos_count = np.zeros(n_pairs, dtype=np.int32)
    neg_count = np.zeros(n_pairs, dtype=np.int32)
    opp_sign_count = np.zeros(n_pairs, dtype=np.int32)
    strong_07_count = np.zeros(n_pairs, dtype=np.int32)
    strong_07_same_sign_count = np.zeros(n_pairs, dtype=np.int32)
    strong_08_count = np.zeros(n_pairs, dtype=np.int32)

    zv_per_resample = np.zeros(n_resamples, dtype=np.int32)
    invalid_pairs_per_resample = np.zeros(n_resamples, dtype=np.int64)
    full_r_valid_nonzero = np.isfinite(full_r) & (full_r != 0.0)
    full_r_sign = np.sign(full_r)

    t0 = time.perf_counter()
    report_every = max(1, n_resamples // 10)
    for b, idx in enumerate(resample_indices):
        X_b = X[:, idx]
        if residualize:
            X_b = residualize_by_window(X_b, is_active_mask[idx])
        R_b, zv_b = pearson_corr_matrix(X_b)
        r_b = R_b[iu, ju]
        zv_per_resample[b] = len(zv_b)

        finite = np.isfinite(r_b)
        invalid_pairs_per_resample[b] = int(n_pairs - finite.sum())

        if np.all(finite):
            count += 1
            delta = r_b - mean_r
            mean_r += delta / count
            delta2 = r_b - mean_r
            m2_r += delta * delta2
            abs_b = np.abs(r_b)
            sum_abs_r += abs_b
            pos_count += (r_b > 0.0)
            neg_count += (r_b < 0.0)
            opp = full_r_valid_nonzero & (r_b * full_r_sign < 0.0)
            same = full_r_valid_nonzero & (r_b * full_r_sign > 0.0)
            opp_sign_count += opp
            s07 = abs_b >= REF_CORR_THRESHOLD
            strong_07_count += s07
            strong_07_same_sign_count += (s07 & same)
            strong_08_count += (abs_b >= 0.8)
        else:
            fi = np.flatnonzero(finite)
            rf = r_b[fi]
            count[fi] += 1
            delta = rf - mean_r[fi]
            mean_r[fi] += delta / count[fi]
            delta2 = rf - mean_r[fi]
            m2_r[fi] += delta * delta2
            abs_f = np.abs(rf)
            sum_abs_r[fi] += abs_f
            pos_count[fi] += (rf > 0.0)
            neg_count[fi] += (rf < 0.0)
            fr_nz = full_r_valid_nonzero[fi]
            fr_sg = full_r_sign[fi]
            opp = fr_nz & (rf * fr_sg < 0.0)
            same = fr_nz & (rf * fr_sg > 0.0)
            opp_sign_count[fi] += opp
            s07 = abs_f >= REF_CORR_THRESHOLD
            strong_07_count[fi] += s07
            strong_07_same_sign_count[fi] += (s07 & same)
            strong_08_count[fi] += (abs_f >= 0.8)

        if verbose and ((b + 1) % report_every == 0 or b == 0 or b == n_resamples - 1):
            elapsed = time.perf_counter() - t0
            rate = (b + 1) / max(elapsed, 1e-9)
            eta = (n_resamples - (b + 1)) / max(rate, 1e-9)
            print(
                f"  [{label}] Pass 1/2 (统计均值与标准差): {b + 1:3d}/{n_resamples} | "
                f"已用 {elapsed:5.1f}s | 预计剩余 {_format_eta(eta)} | 本次零方差基因={len(zv_b)}",
                flush=True,
            )

    mean_r_out = np.where(count >= 1, mean_r, np.nan)
    mean_abs_r = np.full(n_pairs, np.nan, dtype=np.float64)
    np.divide(sum_abs_r, count, out=mean_abs_r, where=count >= 1)

    sd_r = np.full(n_pairs, np.nan, dtype=np.float64)
    valid_sd = count >= 2
    sd_r[valid_sd] = np.sqrt(np.maximum(0.0, m2_r[valid_sd] / (count[valid_sd] - 1)))

    sign_flip_rate = np.full(n_pairs, np.nan, dtype=np.float64)
    flip_valid = (count >= 1) & full_r_valid_nonzero
    sign_flip_rate[flip_valid] = opp_sign_count[flip_valid] / count[flip_valid]

    minor_sign_rate = np.full(n_pairs, np.nan, dtype=np.float64)
    minor_sign_rate[count >= 1] = np.minimum(pos_count[count >= 1], neg_count[count >= 1]) / count[count >= 1]

    strong_ret_07 = np.full(n_pairs, np.nan, dtype=np.float64)
    strong_ret_07_same_sign = np.full(n_pairs, np.nan, dtype=np.float64)
    strong_ret_08 = np.full(n_pairs, np.nan, dtype=np.float64)
    np.divide(strong_07_count, count, out=strong_ret_07, where=count >= 1)
    strong_ret_07_same_sign[flip_valid] = strong_07_same_sign_count[flip_valid] / count[flip_valid]
    np.divide(strong_08_count, count, out=strong_ret_08, where=count >= 1)

    # Pass 2: 按公式 (5-2) W_ij^(b) = max(0, |r_ij^(b)| - alpha * S_ij) 逐次重放并平均
    sum_W = {a: np.zeros(n_pairs, dtype=np.float64) for a in alphas}
    cnt_W = {a: np.zeros(n_pairs, dtype=np.int32) for a in alphas}
    sd_valid = np.isfinite(sd_r)

    t1 = time.perf_counter()
    for b, idx in enumerate(resample_indices):
        X_b = X[:, idx]
        if residualize:
            X_b = residualize_by_window(X_b, is_active_mask[idx])
        R_b, _ = pearson_corr_matrix(X_b)
        abs_b = np.abs(R_b[iu, ju])
        both_valid = np.isfinite(abs_b) & sd_valid

        if np.all(both_valid):
            for a in alphas:
                w = np.maximum(0.0, abs_b - a * sd_r) if a > 0.0 else abs_b
                sum_W[a] += w
                cnt_W[a] += 1
        else:
            vi = np.flatnonzero(both_valid)
            av = abs_b[vi]
            sv = sd_r[vi]
            for a in alphas:
                w = np.maximum(0.0, av - a * sv) if a > 0.0 else av
                sum_W[a][vi] += w
                cnt_W[a][vi] += 1

        if verbose and ((b + 1) % report_every == 0 or b == 0 or b == n_resamples - 1):
            elapsed = time.perf_counter() - t1
            rate = (b + 1) / max(elapsed, 1e-9)
            eta = (n_resamples - (b + 1)) / max(rate, 1e-9)
            print(
                f"  [{label}] Pass 2/2 (公式5-2边权惩罚): {b + 1:3d}/{n_resamples} | "
                f"已用 {elapsed:5.1f}s | 预计剩余 {_format_eta(eta)}",
                flush=True,
            )

    mean_W: dict[float, np.ndarray] = {}
    for a in alphas:
        arr = np.full(n_pairs, np.nan, dtype=np.float64)
        np.divide(sum_W[a], cnt_W[a], out=arr, where=cnt_W[a] >= 1)
        mean_W[a] = arr

    # 汇总统计表
    tables = _build_summary_tables(
        gene_df=gene_df,
        iu=iu,
        ju=ju,
        full_r=full_r,
        full_abs_r=full_abs_r,
        mean_r=mean_r_out,
        mean_abs_r=mean_abs_r,
        sd_r=sd_r,
        sign_flip_rate=sign_flip_rate,
        minor_sign_rate=minor_sign_rate,
        strong_ret_07=strong_ret_07,
        strong_ret_07_same_sign=strong_ret_07_same_sign,
        strong_ret_08=strong_ret_08,
        mean_W=mean_W,
        alphas=alphas,
        valid_count_p1=count,
        zv_per_resample=zv_per_resample,
        invalid_pairs_per_resample=invalid_pairs_per_resample,
        full_zv_count=len(full_zv_idx),
        n_resamples=n_resamples,
    )

    # 提取 Top-50 高变基因子矩阵并用惩罚前平均绝对相关矩阵执行唯一一次层次聚类
    top_idx = np.flatnonzero(gene_df["is_top50_var"].to_numpy())
    top_sub_df = gene_df.iloc[top_idx].sort_values("var_rank_full22")
    top_idx_sorted = top_sub_df.index.to_numpy(dtype=int)

    mat_full_r_50 = _symmetric_from_upper_subset(full_r, p, iu, ju, top_idx_sorted, diag_val=1.0)
    mat_full_abs_50 = _symmetric_from_upper_subset(full_abs_r, p, iu, ju, top_idx_sorted, diag_val=1.0)
    mat_mean_abs_50 = _symmetric_from_upper_subset(mean_abs_r, p, iu, ju, top_idx_sorted, diag_val=1.0)
    mat_sd_50 = _symmetric_from_upper_subset(sd_r, p, iu, ju, top_idx_sorted, diag_val=0.0)
    mat_W1_50 = _symmetric_from_upper_subset(mean_W[MAIN_ALPHA], p, iu, ju, top_idx_sorted, diag_val=1.0)

    # 对 (a) 惩罚前平均绝对相关矩阵执行一次 average-linkage 聚类排序
    dist_50 = np.clip(1.0 - np.nan_to_num(mat_mean_abs_50, nan=0.0), 0.0, 1.0)
    dist_50 = 0.5 * (dist_50 + dist_50.T)
    np.fill_diagonal(dist_50, 0.0)
    condensed = squareform(dist_50, checks=False)
    Z_link = linkage(condensed, method="average", optimal_ordering=True)
    leaf_order = leaves_list(Z_link)

    top_gene_ids = gene_df.iloc[top_idx_sorted[leaf_order]]["gene_id"].tolist()
    top_gene_labels = gene_df.iloc[top_idx_sorted[leaf_order]]["display_label"].tolist()
    top_gene_vars = gene_df.iloc[top_idx_sorted[leaf_order]]["full22_vst_var"].to_numpy(dtype=float)

    top50_mats = {
        "gene_ids": top_gene_ids,
        "gene_labels": top_gene_labels,
        "gene_vars": top_gene_vars,
        "leaf_order": leaf_order,
        "full_r": mat_full_r_50[np.ix_(leaf_order, leaf_order)],
        "full_abs_r": mat_full_abs_50[np.ix_(leaf_order, leaf_order)],
        "mean_abs_r": mat_mean_abs_50[np.ix_(leaf_order, leaf_order)],
        "sd_r": mat_sd_50[np.ix_(leaf_order, leaf_order)],
        "mean_W_alpha1": mat_W1_50[np.ix_(leaf_order, leaf_order)],
        "mean_W_by_alpha": {
            a: _symmetric_from_upper_subset(mean_W[a], p, iu, ju, top_idx_sorted, diag_val=1.0)[
                np.ix_(leaf_order, leaf_order)
            ]
            for a in alphas
        },
    }

    # 绘图用精确缓存（基于全量有效基因对）
    valid_mask = np.isfinite(full_abs_r) & np.isfinite(mean_abs_r) & np.isfinite(sd_r) & (count >= 2)
    plot_cache = _compute_plot_caches(full_abs_r, sd_r, valid_mask)

    return {
        "label": label,
        "residualize": residualize,
        "p": p,
        "n": n,
        "n_resamples": n_resamples,
        "alphas": alphas,
        "full_r": full_r,
        "full_abs_r": full_abs_r,
        "mean_r": mean_r_out,
        "mean_abs_r": mean_abs_r,
        "sd_r": sd_r,
        "sign_flip_rate": sign_flip_rate,
        "minor_sign_rate": minor_sign_rate,
        "strong_ret_07": strong_ret_07,
        "strong_ret_07_same_sign": strong_ret_07_same_sign,
        "strong_ret_08": strong_ret_08,
        "mean_W": mean_W,
        "valid_count": count,
        "cnt_W": cnt_W,
        "valid_mask": valid_mask,
        "tables": tables,
        "top50": top50_mats,
        "plot_cache": plot_cache,
        "elapsed_total_sec": float(time.perf_counter() - t0),
    }


def verify_results(
    res: dict[str, Any],
    sample_df: pd.DataFrame,
    resample_df: pd.DataFrame,
    fraction: float = RESAMPLE_FRACTION,
) -> dict[str, Any]:
    """严格核验分层采样、矩阵对称性、数值边界、α=0 恒等恢复与惩罚单调性。"""
    n_active_exp = max(2, int(round((sample_df["window"] == "active").sum() * fraction)))
    n_inactive_exp = max(2, int(round((sample_df["window"] == "inactive").sum() * fraction)))

    # 1. 分层采样核验
    strat_ok = bool(
        (resample_df["n_active"] == n_active_exp).all()
        and (resample_df["n_inactive"] == n_inactive_exp).all()
        and (resample_df["n_total"] == n_active_exp + n_inactive_exp).all()
    )
    no_dup_ok = True
    for s in resample_df["sample_indices"]:
        arr = [int(x) for x in s.split(",")]
        if len(arr) != len(set(arr)):
            no_dup_ok = False
            break

    # 2. Top-50 矩阵对称性核验
    sym_diffs = {}
    for name in ("full_r", "full_abs_r", "mean_abs_r", "sd_r", "mean_W_alpha1"):
        m = res["top50"][name]
        diff = float(np.nanmax(np.abs(m - m.T)))
        sym_diffs[name] = diff
    sym_ok = all(d <= 1e-12 for d in sym_diffs.values())

    # 3. 数值边界核验
    vm = res["valid_mask"]
    fr_min = float(np.min(res["full_r"][vm]))
    fr_max = float(np.max(res["full_r"][vm]))
    far_min = float(np.min(res["full_abs_r"][vm]))
    far_max = float(np.max(res["full_abs_r"][vm]))
    mar_min = float(np.min(res["mean_abs_r"][vm]))
    mar_max = float(np.max(res["mean_abs_r"][vm]))
    sd_min = float(np.min(res["sd_r"][vm]))
    sd_max = float(np.max(res["sd_r"][vm]))
    w_bounds = {
        str(a): [float(np.min(res["mean_W"][a][vm])), float(np.max(res["mean_W"][a][vm]))]
        for a in res["alphas"]
    }
    bounds_ok = (
        fr_min >= -1.0 - 1e-12 and fr_max <= 1.0 + 1e-12
        and far_min >= -1e-12 and far_max <= 1.0 + 1e-12
        and mar_min >= -1e-12 and mar_max <= 1.0 + 1e-12
        and sd_min >= -1e-12
        and all(lo >= -1e-12 and hi <= 1.0 + 1e-12 for lo, hi in w_bounds.values())
    )

    # 4. α = 0 恢复检验（应严格等于同一批重采样的平均绝对相关矩阵）
    alpha0_max_diff = float(np.max(np.abs(res["mean_W"][0.0][vm] - res["mean_abs_r"][vm])))
    alpha0_ok = alpha0_max_diff <= 1e-12

    # 5. α 单调性检验：α 越大，平均惩罚后边权不应增加
    sorted_alphas = sorted(res["alphas"])
    mono_max_violation = 0.0
    for a_prev, a_next in zip(sorted_alphas[:-1], sorted_alphas[1:]):
        diff = res["mean_W"][a_next][vm] - res["mean_W"][a_prev][vm]
        mono_max_violation = max(mono_max_violation, float(np.max(diff)))
    mono_ok = mono_max_violation <= 1e-12

    # 6. 有效计数一致性检验
    cnt_ok = all(
        bool(np.array_equal(res["cnt_W"][a][vm], res["valid_count"][vm]))
        for a in res["alphas"]
    )

    checks = {
        "label": res["label"],
        "stratification_exact": strat_ok,
        "no_duplicate_samples_within_resample": no_dup_ok,
        "top50_symmetry_max_abs_diff": sym_diffs,
        "top50_symmetry_ok": sym_ok,
        "full_r_range": [fr_min, fr_max],
        "full_abs_r_range": [far_min, far_max],
        "mean_abs_r_range": [mar_min, mar_max],
        "sd_r_range": [sd_min, sd_max],
        "mean_W_ranges": w_bounds,
        "bounds_ok": bounds_ok,
        "alpha0_recovery_max_abs_diff": alpha0_max_diff,
        "alpha0_recovery_ok": alpha0_ok,
        "monotonicity_max_violation": mono_max_violation,
        "monotonicity_ok": mono_ok,
        "valid_pair_count_consistent": cnt_ok,
    }
    checks["all_passed"] = bool(
        strat_ok and no_dup_ok and sym_ok and bounds_ok and alpha0_ok and mono_ok and cnt_ok
    )
    return checks


def build_residual_comparison_table(raw_res: dict[str, Any], resid_res: dict[str, Any]) -> pd.DataFrame:
    """并排对比原始相关与去除时间窗均值残差相关的核心指标。"""
    def _to_map(df: pd.DataFrame) -> dict[str, float]:
        out = {}
        for _, r in df.iterrows():
            v = r["value"]
            if isinstance(v, (int, float, np.number)):
                out[str(r["metric"])] = float(v)
        return out

    rm = _to_map(raw_res["tables"]["overall_summary"])
    dm = _to_map(resid_res["tables"]["overall_summary"])
    keys = [
        ("valid_upper_pairs", "有效基因对数"),
        ("full_abs_r_ge_0.7", "全样本 |R|>=0.7 基因对数"),
        ("full_abs_r_ge_0.8", "全样本 |R|>=0.8 基因对数"),
        ("full_abs_r_ge_0.9", "全样本 |R|>=0.9 基因对数"),
        ("mean_abs_r_ge_0.7", "重采样平均 |r|>=0.7 基因对数"),
        ("sd_r_mean", "全体基因对 S_ij 均值"),
        ("sd_r_median", "全体基因对 S_ij 中位数"),
        ("sd_r_q25", "全体基因对 S_ij Q25"),
        ("sd_r_q75", "全体基因对 S_ij Q75"),
        ("high_corr_high_unc_pairs_full07_sd02", "|R|>=0.7 且 S_ij>=0.2 基因对数"),
        ("high_corr_high_unc_pct_within_full07", "|R|>=0.7 中 S_ij>=0.2 比例(%)"),
        ("full_ge_0.7_mean_strong_retention_07", "|R|>=0.7 平均强相关保持率"),
        ("full_ge_0.7_mean_sign_flip_rate", "|R|>=0.7 平均方向翻转率"),
        ("full_ge_0.7_pct_pairs_any_sign_flip", "|R|>=0.7 至少翻转1次比例(%)"),
    ]
    rows = []
    for k, desc in keys:
        rows.append(
            {
                "metric": k,
                "description": desc,
                "raw_pearson": rm.get(k, float("nan")),
                "window_residual_pearson": dm.get(k, float("nan")),
                "diff_residual_minus_raw": dm.get(k, float("nan")) - rm.get(k, float("nan")),
            }
        )
    # 补充 α=0 与 α=1.0 的平均边权与强边比例对比
    raw_a = raw_res["tables"]["alpha_sensitivity"].set_index("alpha")
    res_a = resid_res["tables"]["alpha_sensitivity"].set_index("alpha")
    for a, col, desc in [
        (0.0, "mean_weight", "α=0 平均边权"),
        (1.0, "mean_weight", "α=1.0 平均边权"),
        (1.0, "nonzero_pct", "α=1.0 非零边比例(%)"),
        (1.0, "ge_0.7_pct", "α=1.0 边权>=0.7 比例(%)"),
    ]:
        rv, dv = float(raw_a.loc[a, col]), float(res_a.loc[a, col])
        rows.append(
            {
                "metric": f"alpha_{a:.1f}_{col}",
                "description": desc,
                "raw_pearson": rv,
                "window_residual_pearson": dv,
                "diff_residual_minus_raw": dv - rv,
            }
        )
    return pd.DataFrame(rows)
