"""参考关联模块构建（Average Linkage，D = 1 - |r|）及实验一平均绝对相关灵敏度矩阵。"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

REPO_ROOT = Path(__file__).resolve().parents[4]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

_exp1_compute = importlib.import_module(
    "experiments.02_feature_selection.exploratory.association_uncertainty.compute"
)


def compute_abs_pearson_matrix(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """返回有符号与绝对 Pearson 相关矩阵（p × p，float64）。"""
    R, zero_var = _exp1_compute.pearson_corr_matrix(X)
    if len(zero_var) > 0:
        raise ValueError(f"全样本表达矩阵存在零方差基因: {zero_var.tolist()}")
    abs_R = np.abs(R)
    np.fill_diagonal(abs_R, 1.0)
    abs_R = 0.5 * (abs_R + abs_R.T)
    return R, abs_R


def compute_exp1_mean_abs_corr_matrix(
    X: np.ndarray, sample_df: pd.DataFrame, n_resamples: int = 100, seed: int = 42
) -> np.ndarray:
    """复用实验一分层半样本重采样方案计算平均绝对相关矩阵（用于独立分组灵敏度分析）。"""
    res_indices, _, _ = _exp1_compute.generate_stratified_resamples(
        sample_df=sample_df, n_resamples=n_resamples, seed=seed, fraction=0.5
    )
    p = X.shape[0]
    sum_abs = np.zeros((p, p), dtype=np.float64)
    cnt = np.zeros((p, p), dtype=np.int32)
    for idx in res_indices:
        R_b, _ = _exp1_compute.pearson_corr_matrix(X[:, idx])
        valid = np.isfinite(R_b)
        sum_abs[valid] += np.abs(R_b[valid])
        cnt[valid] += 1
    mean_abs = np.divide(sum_abs, cnt, out=np.zeros_like(sum_abs), where=cnt > 0)
    mean_abs = 0.5 * (mean_abs + mean_abs.T)
    np.fill_diagonal(mean_abs, 1.0)
    return mean_abs


def build_reference_modules(
    abs_corr_matrix: np.ndarray,
    gene_df: pd.DataFrame,
    cutoffs: tuple[float, ...] = (0.2, 0.3, 0.4),
    id_prefix: str = "M",
) -> dict[float, dict[str, Any]]:
    """基于距离 D = 1 - |r| 执行 Average Linkage 层次聚类并按多个截断距离构建参考模块。

    保留全部单基因模块，按 (-模块大小, 最小基因ID) 确定性编号。
    """
    p = abs_corr_matrix.shape[0]
    D = np.clip(1.0 - abs_corr_matrix, 0.0, 1.0)
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    condensed = squareform(D, checks=False)
    Z_link = linkage(condensed, method="average")

    gene_ids = gene_df["gene_id"].astype(str).to_numpy()
    gene_symbols = gene_df["gene_symbol"].astype("string").fillna("").to_numpy()
    gene_labels = gene_df["display_label"].astype(str).to_numpy()

    results: dict[float, dict[str, Any]] = {}
    for h in cutoffs:
        raw_labels = fcluster(Z_link, t=float(h), criterion="distance")
        # 收集每个原始簇的基因下标
        raw_clusters: dict[int, list[int]] = {}
        for g_idx, cl in enumerate(raw_labels):
            raw_clusters.setdefault(int(cl), []).append(g_idx)

        # 确定性排序：模块大者靠前，同大小按最小 gene_id 升序
        ordered_clusters = sorted(
            raw_clusters.values(),
            key=lambda idxs: (-len(idxs), min(gene_ids[i] for i in idxs)),
        )

        width = max(4, len(str(len(ordered_clusters))))
        gene_to_mod_idx = np.empty(p, dtype=np.int32)
        mod_rows: list[dict[str, Any]] = []

        for m_idx, member_idxs in enumerate(ordered_clusters):
            member_arr = np.array(sorted(member_idxs), dtype=int)
            mod_id = f"{id_prefix}{m_idx + 1:0{width}d}"
            gene_to_mod_idx[member_arr] = m_idx
            size = int(len(member_arr))
            is_single = size == 1
            if is_single:
                mean_r = float("nan")
                min_r = float("nan")
                max_r = float("nan")
            else:
                sub = abs_corr_matrix[np.ix_(member_arr, member_arr)]
                iu, ju = np.triu_indices(size, k=1)
                vals = sub[iu, ju]
                mean_r = float(vals.mean())
                min_r = float(vals.min())
                max_r = float(vals.max())

            # 成员 ID/标签按基因ID排序保存
            mem_order = member_arr[np.argsort(gene_ids[member_arr])]
            mod_rows.append(
                {
                    "module_id": mod_id,
                    "module_idx": m_idx,
                    "module_size": size,
                    "is_singleton": bool(is_single),
                    "mean_abs_corr": mean_r,
                    "min_abs_corr": min_r,
                    "max_abs_corr": max_r,
                    "gene_ids": ";".join(gene_ids[mem_order]),
                    "gene_labels": ";".join(gene_labels[mem_order]),
                }
            )

        mod_summary_df = pd.DataFrame(mod_rows)
        sizes = mod_summary_df["module_size"].to_numpy(dtype=int)
        mod_ids_arr = mod_summary_df["module_id"].to_numpy(dtype=object)
        mod_sizes_arr = mod_summary_df["module_size"].to_numpy(dtype=int)
        mod_single_arr = mod_summary_df["is_singleton"].to_numpy(dtype=bool)

        mapping_df = pd.DataFrame(
            {
                "gene_idx": np.arange(p, dtype=int),
                "gene_id": gene_ids,
                "gene_symbol": gene_symbols,
                "display_label": gene_labels,
                "module_id": mod_ids_arr[gene_to_mod_idx],
                "module_idx": gene_to_mod_idx,
                "module_size": mod_sizes_arr[gene_to_mod_idx],
                "is_singleton": mod_single_arr[gene_to_mod_idx],
            }
        )

        overview = {
            "cutoff_h": float(h),
            "n_modules": int(len(mod_summary_df)),
            "n_singletons": int(np.sum(sizes == 1)),
            "pct_singletons": float(100.0 * np.mean(sizes == 1)),
            "n_multi_member": int(np.sum(sizes >= 2)),
            "pct_multi_member": float(100.0 * np.mean(sizes >= 2)),
            "genes_in_multi_member": int(np.sum(sizes[sizes >= 2])),
            "pct_genes_in_multi_member": float(100.0 * np.sum(sizes[sizes >= 2]) / p),
            "size_mean": float(sizes.mean()),
            "size_median": float(np.median(sizes)),
            "size_q75": float(np.quantile(sizes, 0.75)),
            "size_max": int(sizes.max()),
            "multi_mean_abs_corr_median": float(
                np.nanmedian(mod_summary_df.loc[~mod_summary_df["is_singleton"], "mean_abs_corr"])
            ),
            "multi_min_abs_corr_min": float(
                np.nanmin(mod_summary_df.loc[~mod_summary_df["is_singleton"], "min_abs_corr"])
            ),
        }

        results[float(h)] = {
            "cutoff_h": float(h),
            "gene_to_mod_idx": gene_to_mod_idx,
            "module_summary": mod_summary_df,
            "gene_module_mapping": mapping_df,
            "overview": overview,
        }
    return results
