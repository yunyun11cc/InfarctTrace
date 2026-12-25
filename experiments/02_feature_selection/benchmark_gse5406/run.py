"""Exploratory GSE5406 replication of the archived five-selector n=99 protocol."""
import argparse
import csv
import gzip
import hashlib
import json
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.model_selection import RepeatedStratifiedKFold

ref = import_module("archive.experiments.02_feature_selection.benchmark_hdlss_n100.run_benchmark")
ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "datasets/hdlss_benchmarks/GSE5406"
OLD = ROOT / "archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/tables"
SOURCES = {
    "original/GSE5406_series_matrix.txt.gz": "a837345905701efc7ff4e4740aa926f9b0e2874ef713636d25e1041acdeeac74",
    "annotation/GPL96.annot.gz": "88e0b22362bac779eb220b3b185c80faa6510a92b9358eaad159a561ab4351c4",
}


def load_data():
    for name, digest in SOURCES.items():
        if hashlib.sha256((DATA / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest mismatch: {name}")
    matrix, platform = (DATA / name for name in SOURCES)
    with gzip.open(matrix, "rt") as stream:
        metadata = {}
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                key, *values = next(csv.reader([line], delimiter="\t"))
                metadata[key] = values
        expr = pd.read_csv(stream, sep="\t", index_col=0, comment="!", keep_default_na=False)
    gsms = metadata["!Sample_geo_accession"]
    labels = pd.Series(metadata["!Sample_characteristics_ch1"])
    y = labels.str.startswith("systolic heart failure due to ").astype(int).to_numpy()
    if (expr.columns.tolist() != gsms or len(set(gsms)) != 210
            or len(set(metadata["!Sample_title"])) != 210 or y.sum() != 194
            or not labels[y == 0].eq("normally functioning myocardium from unused donor heart").all()):
        raise ValueError("Unexpected sample identities, order or phenotype")
    with gzip.open(platform, "rt") as stream:
        for line in stream:
            if line.startswith("!platform_table_begin"):
                break
        ann = pd.read_csv(stream, sep="\t", usecols=["ID", "Gene symbol"], comment="!",
                          keep_default_na=False, quoting=csv.QUOTE_NONE)
    symbols = ann.set_index("ID")["Gene symbol"].str.strip().reindex(expr.index)
    valid = symbols.notna() & ~symbols.isin(["", "---"]) & ~symbols.str.contains("///", na=False)
    genes = expr.loc[valid].groupby(symbols[valid], sort=True).median()
    x = genes.to_numpy(dtype=float).T
    if not np.isfinite(x).all() or len(genes) < 4000 or genes.T.duplicated().any():
        raise ValueError("Invalid matrix or duplicate sample")
    return x, y, genes.index.tolist(), gsms


def splits(y):
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=ref.SEED)
    return list(cv.split(np.zeros(len(y)), y))


def fold(i, train, test, x, y):
    a, b, hvg = ref._in_fold_preprocess(x, train, test, ref.HVG_TOP_N)
    seed = ref.SEED + i * 1009
    rows = []
    for method, select in ref.fs_mod.SELECTOR_DISPATCH.items():
        idx = np.asarray(select(a, y[train], b, seed=seed).local_top_indices)
        if len(idx) != 8 or len(set(idx)) != 8:
            raise ValueError(f"Invalid selection {method} fold {i}")
        scores = ref.evaluate_fixed_l2_on_subset(a, y[train], b, y[test], idx, seed)
        rows.append(dict(Method=method, Fold_ID=i, seed=seed, selected=hvg[idx].tolist(), **scores))
    return rows, hvg


def summarize(out):
    records = [json.loads((out / f"fold_{i:02}.json").read_text()) for i in range(50)]
    universe = np.unique(np.concatenate([r["hvg"] for r in records]))
    df = pd.DataFrame([row for rec in records for row in rec["rows"]])
    stats = []
    for method, group in df.groupby("Method"):
        if len(group) != 50 or group.Fold_ID.nunique() != 50:
            raise ValueError(method)
        result, _ = ref.stab_mod.summarize_method_stability(group.selected.tolist(), universe)
        stats.append(dict(Method=method, **result))
    stab = pd.DataFrame(stats).set_index("Method")
    perf = df.groupby("Method")[["Accuracy", "AUROC", "AUPRC", "Macro_F1"]].mean()
    old = pd.read_csv(OLD / "comparison_stability.tsv", sep="\t", index_col="Method")
    metrics = ["Nogueira_Stability", "Pairwise_Jaccard_Mean"]
    prev = old.loc[stab.index, metrics]
    comparison = pd.concat([prev.add_suffix("_99"), stab[metrics].add_suffix("_210"),
                            (stab[metrics] - prev).add_suffix("_delta")], axis=1)
    for name, frame in (("comparison_stability", stab), ("comparison_performance", perf),
                        ("vs_gse66360", comparison)):
        frame.to_csv(out / f"{name}.tsv", sep="\t")
    print(comparison.to_string(), comparison.mean(), sep="\n", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    x, y, genes, gsms = load_data()
    cv = splits(y)
    out = args.output_dir / "tables"
    out.mkdir(parents=True, exist_ok=False)
    print(f"GSE5406 {x.shape}, cases={sum(y)}, controls={len(y)-sum(y)}", flush=True)
    pd.DataFrame(dict(gsm=gsms, case=y)).to_csv(out / "samples.tsv", sep="\t", index=False)
    pd.Series(genes, name="symbol").to_csv(out / "genes.tsv", index_label="index", sep="\t")
    tasks = (delayed(fold)(i, tr, te, x, y) for i, (tr, te) in enumerate(cv))
    results = Parallel(n_jobs=5, return_as="generator_unordered")(tasks)
    for count, (rows, hvg) in enumerate(results, 1):
        i = rows[0]["Fold_ID"]
        record = dict(rows=rows, hvg=hvg.tolist(), test=cv[i][1].tolist())
        (out / f"fold_{i:02}.json").write_text(json.dumps(record))
        print(f"{count}/50 complete (fold {i})", flush=True)
    summarize(out)


if __name__ == "__main__":
    main()
