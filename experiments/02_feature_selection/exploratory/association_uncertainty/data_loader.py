"""读取并严格核验 GSE252027 VST 表达矩阵、D3/D7 并集候选池与样本分组。"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .config import (
    ACTIVE_DAYS,
    INACTIVE_DAYS,
    INCLUSION_PATH,
    SAMPLES_PATH,
    TOP_N_HEATMAP,
    UNION_PATH,
    VST_PATH,
    sha256_file,
)


def _build_display_labels(gene_ids: pd.Series, symbols: pd.Series) -> pd.Series:
    """构建唯一可辨识基因标签：缺失符号回退至 Ensembl ID，重名符号附加 ID。"""
    sym_clean = symbols.astype("string").str.strip()
    valid_mask = sym_clean.notna() & sym_clean.ne("")
    dup_syms = set(sym_clean[valid_mask][sym_clean[valid_mask].duplicated(keep=False)].tolist())
    labels = []
    for gid, sym, is_valid in zip(gene_ids.astype(str), sym_clean, valid_mask):
        if not is_valid:
            labels.append(gid)
        elif sym in dup_syms:
            labels.append(f"{sym} ({gid})")
        else:
            labels.append(str(sym))
    return pd.Series(labels, index=gene_ids.index, dtype="object")


def load_gse252027_union_data() -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """加载并核对 GSE252027 表达矩阵、样本元数据与 D3/D7 差异并集候选基因表。

    Returns
    -------
    X : np.ndarray
        形状 (p, n) = (3907, 22) 的 float64 VST 表达矩阵，行序与 gene_df 一致，列序与 sample_df 一致。
    gene_df : pd.DataFrame
        候选基因元数据（含表达方差、唯一展示标签及 Top-50 方差标记）。
    sample_df : pd.DataFrame
        保留的 22 份有效样本元数据及历史时间窗标签。
    audit : dict[str, Any]
        输入校验、SHA-256、样本排除与候选基因核实摘要。
    """
    for path in (VST_PATH, UNION_PATH, SAMPLES_PATH, INCLUSION_PATH):
        if not path.exists():
            raise FileNotFoundError(f"缺少必需输入文件: {path}")

    samples_raw = pd.read_csv(SAMPLES_PATH)
    inclusion = pd.read_csv(INCLUSION_PATH)
    union_df = pd.read_csv(UNION_PATH, sep="\t", dtype={"基因ID": str})
    vst_df = pd.read_csv(VST_PATH, sep="\t", index_col=0)

    # 校验 VST 矩阵基础完整性
    if vst_df.isna().any().any():
        raise ValueError(f"VST 矩阵存在缺失值: {int(vst_df.isna().sum().sum())}")
    if vst_df.index.has_duplicates or vst_df.columns.has_duplicates:
        raise ValueError("VST 矩阵存在重复基因或重复样本 ID")

    # 核对样本纳入表与发现队列样本表
    vst_cols = list(vst_df.columns.astype(str))
    incl_kept = inclusion.loc[inclusion["主分析纳入"].eq("是"), "GSM编号"].astype(str).tolist()
    if incl_kept != vst_cols:
        raise ValueError("sample_inclusion.csv 纳入列表或顺序与 VST 矩阵列不一致")

    samples_raw["GSM编号"] = samples_raw["GSM编号"].astype(str)
    sample_df = samples_raw.set_index("GSM编号").loc[vst_cols].reset_index()
    excluded_df = samples_raw.loc[~samples_raw["GSM编号"].isin(vst_cols)].copy()

    # 赋予历史时间窗分组标签
    days = sample_df["时间点（天）"].astype(int)
    valid_days = set(ACTIVE_DAYS) | set(INACTIVE_DAYS)
    unexpected_days = set(days.unique()) - valid_days
    if unexpected_days:
        raise ValueError(f"发现未定义的时间点: {sorted(unexpected_days)}")
    sample_df["day"] = days
    sample_df["window"] = np.where(days.isin(ACTIVE_DAYS), "active", "inactive")
    sample_df["window_zh"] = np.where(days.isin(ACTIVE_DAYS), "活跃期(D3+D7+D14)", "非活跃期(D0+D1+D28)")
    sample_df["sample_idx"] = np.arange(len(sample_df), dtype=int)

    # 核对 D3/D7 并集候选基因表
    if union_df["基因ID"].duplicated().any():
        raise ValueError("d3_d7_union.tsv 存在重复基因ID")
    missing_in_vst = set(union_df["基因ID"]) - set(vst_df.index.astype(str))
    if missing_in_vst:
        raise ValueError(f"d3_d7_union.tsv 中有 {len(missing_in_vst)} 个基因不在 VST 矩阵中")

    gene_df = union_df.copy().reset_index(drop=True)
    gene_df["gene_id"] = gene_df["基因ID"].astype(str)
    gene_df["gene_symbol"] = gene_df["基因符号"].astype("string")
    gene_df["symbol_missing"] = gene_df["gene_symbol"].isna() | gene_df["gene_symbol"].str.strip().eq("")
    gene_df["display_label"] = _build_display_labels(gene_df["gene_id"], gene_df["基因符号"])

    # 按候选表精确顺序提取表达矩阵
    sub_vst = vst_df.loc[gene_df["gene_id"], vst_cols]
    X = sub_vst.to_numpy(dtype=np.float64, copy=True)
    if not np.all(np.isfinite(X)):
        raise ValueError("子集表达矩阵包含非有限值 (NaN/Inf)")

    # 计算全 22 样本 VST 表达方差（ddof=1），确定性选取 Top-50
    gene_var = X.var(axis=1, ddof=1)
    gene_df["full22_vst_var"] = gene_var
    gene_df["full22_vst_mean"] = X.mean(axis=1)
    gene_df["full22_vst_sd"] = np.sqrt(gene_var)

    # 方差降序，若完全并列则按 gene_id 升序破平
    order_df = gene_df[["gene_id", "full22_vst_var"]].copy()
    order_df["_orig_idx"] = np.arange(len(gene_df))
    order_df = order_df.sort_values(
        by=["full22_vst_var", "gene_id"], ascending=[False, True], kind="mergesort"
    )
    rank_arr = np.empty(len(gene_df), dtype=int)
    rank_arr[order_df["_orig_idx"].to_numpy()] = np.arange(1, len(gene_df) + 1)
    gene_df["var_rank_full22"] = rank_arr
    gene_df["is_top50_var"] = gene_df["var_rank_full22"] <= TOP_N_HEATMAP

    # 统计 D3/D7 筛选构成
    d3_pass = gene_df["D3通过差异筛选"].astype(str).str.lower().isin(("true", "1", "是"))
    d7_pass = gene_df["D7通过差异筛选"].astype(str).str.lower().isin(("true", "1", "是"))
    dup_sym_count = int(
        gene_df.loc[~gene_df["symbol_missing"], "gene_symbol"].duplicated(keep=False).sum()
    )
    dup_sym_unique = int(
        gene_df.loc[
            ~gene_df["symbol_missing"] & gene_df["gene_symbol"].duplicated(keep=False),
            "gene_symbol",
        ].nunique()
    )
    top50_df = gene_df.loc[gene_df["is_top50_var"]].sort_values("var_rank_full22")

    audit: dict[str, Any] = {
        "inputs": {
            "vst_path": str(VST_PATH),
            "vst_sha256": sha256_file(VST_PATH),
            "union_path": str(UNION_PATH),
            "union_sha256": sha256_file(UNION_PATH),
            "samples_path": str(SAMPLES_PATH),
            "samples_sha256": sha256_file(SAMPLES_PATH),
            "inclusion_path": str(INCLUSION_PATH),
            "inclusion_sha256": sha256_file(INCLUSION_PATH),
        },
        "vst_full_shape": [int(vst_df.shape[0]), int(vst_df.shape[1])],
        "selected_matrix_shape": [int(X.shape[0]), int(X.shape[1])],
        "samples_raw_total": int(len(samples_raw)),
        "samples_kept_total": int(len(sample_df)),
        "samples_excluded": [
            {
                "gsm": str(row["GSM编号"]),
                "day": int(row["时间点（天）"]),
                "replicate": int(row["组内重复编号"]),
            }
            for _, row in excluded_df.iterrows()
        ],
        "timepoint_counts": {
            f"D{int(k)}": int(v) for k, v in sample_df["day"].value_counts().sort_index().items()
        },
        "window_counts": {
            "active_D3_D7_D14": int((sample_df["window"] == "active").sum()),
            "inactive_D0_D1_D28": int((sample_df["window"] == "inactive").sum()),
        },
        "candidate_pool_rule": "DESeq2 Wald DEGs union of D3 vs D0 and D7 vs D0 (padj < 0.05 and |log2FC| >= 1); step04_window_selection.py",
        "candidate_breakdown": {
            "union_total": int(len(gene_df)),
            "d3_pass": int(d3_pass.sum()),
            "d7_pass": int(d7_pass.sum()),
            "intersection": int((d3_pass & d7_pass).sum()),
            "only_d3": int((d3_pass & ~d7_pass).sum()),
            "only_d7": int((~d3_pass & d7_pass).sum()),
        },
        "gene_symbol_audit": {
            "missing_symbol_count": int(gene_df["symbol_missing"].sum()),
            "duplicate_symbol_unique_names": dup_sym_unique,
            "duplicate_symbol_total_rows": dup_sym_count,
            "top50_missing_symbol_count": int(top50_df["symbol_missing"].sum()),
            "top50_duplicate_display_labels": int(top50_df["display_label"].duplicated().sum()),
        },
        "expression_audit": {
            "full22_zero_var_genes": int((gene_var == 0.0).sum()),
            "full22_var_min": float(gene_var.min()),
            "full22_var_median": float(np.median(gene_var)),
            "full22_var_max": float(gene_var.max()),
            "vst_min": float(X.min()),
            "vst_max": float(X.max()),
        },
    }
    return X, gene_df, sample_df, audit
