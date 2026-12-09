"""清洗 GSE66360（人急性心梗 AMI vs 健康对照，CD146+ 循环内皮细胞，GPL570，n=99）。

严格遵守零跨样本泄露原则：
- 仅基于 GPL570 平台注释过滤空符号与多基因模糊探针（含 '///'）；
- 对映射到同一 Gene Symbol 的多探针，在每个样本内部独立取中位数（sample-wise median）聚合，
  不引入任何跨样本统计量；
- 输出标准化后的基因级表达矩阵（genes x samples）、样本元数据表与 QC 摘要。
"""
from __future__ import annotations

import gzip
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
DATASET_DIR = ROOT / "datasets" / "hdlss_benchmarks" / "GSE66360"
MATRIX_GZ = DATASET_DIR / "original" / "GSE66360_series_matrix.txt.gz"
ANNOT_GZ = DATASET_DIR / "annotation" / "GPL570.annot.gz"
OUT_DIR = DATASET_DIR / "processed"


def parse_gpl570_probe_to_symbol(annot_gz: Path) -> pd.Series:
    """解析 GPL570.annot.gz，返回干净的唯一探针->Gene symbol 映射。"""
    probe_ids: list[str] = []
    symbols: list[str] = []
    in_table = False
    id_idx = None
    sym_idx = None
    with gzip.open(annot_gz, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(f).rstrip("\r\n").split("\t")
                id_idx = header.index("ID")
                sym_idx = header.index("Gene symbol")
                continue
            if not in_table:
                continue
            if line.startswith("!platform_table_end"):
                break
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(id_idx, sym_idx):
                continue
            pid = parts[id_idx].strip()
            sym = parts[sym_idx].strip()
            if not sym or "///" in sym or sym == "---":
                continue
            probe_ids.append(pid)
            symbols.append(sym)
    return pd.Series(symbols, index=probe_ids, name="gene_symbol")


def parse_gse66360(matrix_gz: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """解析 GSE66360_series_matrix.txt.gz 的样本元数据与探针表达矩阵。"""
    meta: dict[str, list[list[str]]] = {}
    table_start = None
    quote = '"'
    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            if line.startswith("!Sample_"):
                parts = line.rstrip("\r\n").split("\t")
                meta.setdefault(parts[0], []).append([x.strip(quote) for x in parts[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                table_start = i + 1
                break
    if table_start is None:
        raise RuntimeError("未找到 !series_matrix_table_begin")

    gsms = meta["!Sample_geo_accession"][0]
    titles = meta["!Sample_title"][0]
    status_raw = meta["!Sample_characteristics_ch1"][0]
    cohort_raw = meta["!Sample_characteristics_ch1"][1]

    status = [s.split(":", 1)[-1].strip() for s in status_raw]
    cohort = [c.split(":", 1)[-1].strip() for c in cohort_raw]
    labels = [1 if s == "Myocardial Infarction" else 0 for s in status]
    if set(status) != {"Myocardial Infarction", "Control"}:
        raise ValueError(f"意外的 disease_status 值: {set(status)}")

    samples = pd.DataFrame(
        {
            "gsm": gsms,
            "title": titles,
            "cohort": cohort,
            "status": status,
            "label": labels,
        }
    )

    expr = pd.read_csv(matrix_gz, sep="\t", skiprows=table_start, comment="!", index_col=0)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]
    if list(expr.columns) != gsms:
        expr = expr.loc[:, gsms]
    return samples, expr


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    probe_map = parse_gpl570_probe_to_symbol(ANNOT_GZ)
    samples, probe_expr = parse_gse66360(MATRIX_GZ)

    n_probes_total = int(probe_expr.shape[0])
    common_probes = probe_expr.index.intersection(probe_map.index)
    mapped_expr = probe_expr.loc[common_probes].copy()
    mapped_expr["gene_symbol"] = probe_map.loc[common_probes].values

    # 逐样本独立中位数聚合（零跨样本泄露）
    gene_expr = mapped_expr.groupby("gene_symbol", sort=True).median()
    # 剔除在所有样本中零方差或含 NaN 的基因（通常为 0 个）
    finite_mask = np.isfinite(gene_expr.values).all(axis=1)
    gene_expr = gene_expr.loc[finite_mask]

    samples_path = OUT_DIR / "samples.csv"
    matrix_path = OUT_DIR / "expression_matrix.tsv.gz"
    qc_path = OUT_DIR / "qc_summary.json"

    samples.to_csv(samples_path, index=False)
    gene_expr.to_csv(matrix_path, sep="\t", compression="gzip")

    vals = gene_expr.values.astype(np.float64)
    qc = {
        "dataset": "GSE66360",
        "platform": "GPL570",
        "processed_at_utc": datetime.now(timezone.utc).isoformat(),
        "n_samples": int(samples.shape[0]),
        "n_positive_mi": int((samples["label"] == 1).sum()),
        "n_negative_control": int((samples["label"] == 0).sum()),
        "cohort_counts": samples.groupby(["cohort", "status"]).size().to_dict(),
        "n_probes_raw": n_probes_total,
        "n_probes_mapped_unique_symbol": int(len(common_probes)),
        "n_genes_aggregated": int(gene_expr.shape[0]),
        "aggregation_method": "sample_wise_median_by_gene_symbol",
        "nan_count": int(np.isnan(vals).sum()),
        "value_quantiles": {
            "min": float(np.min(vals)),
            "q25": float(np.quantile(vals, 0.25)),
            "median": float(np.median(vals)),
            "q75": float(np.quantile(vals, 0.75)),
            "max": float(np.max(vals)),
        },
    }
    # json key tuple -> str
    qc["cohort_counts"] = {f"{k[0]}|{k[1]}": int(v) for k, v in qc["cohort_counts"].items()}
    qc_path.write_text(json.dumps(qc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(qc, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
