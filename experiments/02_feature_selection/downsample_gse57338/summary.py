"""Audit saved draws and report balanced sample-size curves."""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from .run import SIZES, REPEATS, load_data, make_splits, ref, tasks


def jaccard(a, b):
    return len(set(a) & set(b)) / len(set(a) | set(b))


def validate_panel(panel, hvg):
    if len(panel) != 8 or len(set(panel)) != 8 or not set(panel).issubset(hvg):
        raise ValueError("Expected eight distinct features from this draw's HVG pool")


def validate(tables):
    samples, genes = load_data()
    y = samples.case.to_numpy()
    hold, draws = make_splits(y)
    expected = samples.assign(holdout=samples.index.isin(hold))
    pd.testing.assert_frame_equal(expected, pd.read_csv(tables / "samples.tsv", sep="\t"))
    saved = pd.read_csv(tables / "genes.tsv", sep="\t", keep_default_na=False)
    if saved.symbol.tolist() != genes.index.tolist():
        raise ValueError("Gene order changed")
    x = genes.to_numpy().T
    for arm, n, i, train, test in tasks(y, hold, draws):
        name = f"{arm}_{n:03}_{i:02}"
        record = json.loads((tables / "draws" / f"{name}.json").read_text())
        if (record["arm"], record["n"], record["repeat"]) != (arm, n, i):
            raise ValueError(name)
        np.testing.assert_array_equal(train, record["train"])
        np.testing.assert_array_equal(test, record["test"])
        np.testing.assert_array_equal(np.bincount(y[train]), [n//2, n//2])
        if set(train) & set(test) or set(hold) & (set(train) | set(test)):
            raise ValueError("Split leakage")
        if arm == "disjoint" and set(train) & set(draws[i][n]):
            raise ValueError("Disjoint check failed")
        hvg = np.argsort(-x[train].var(axis=0, ddof=1), kind="stable")[:4000]
        np.testing.assert_array_equal(np.sort(hvg), record["hvg"])
        if sorted(row["Method"] for row in record["rows"]) != sorted(ref.fs_mod.SELECTOR_DISPATCH):
            raise ValueError("Unexpected methods")
        for row in record["rows"]:
            if row["seed"] != 66360 + 1009*i or row["Fold_ID"] != i:
                raise ValueError("Seed or repeat mismatch")
            validate_panel(row["selected"], record["hvg"])
        yield record


def summarize(n, records):
    main = [r for r in records if r["arm"] == "main" and r["n"] == n]
    extra = [r for r in records if r["arm"] == "disjoint" and r["n"] == n]
    universe = np.unique(np.concatenate([r["hvg"] for r in main]))
    pairs = list(combinations(range(REPEATS), 2))
    overlap = [len(set(main[i]["train"]) & set(main[j]["train"])) / n for i, j in pairs]
    results = []
    for method in ref.fs_mod.SELECTOR_DISPATCH:
        rows = [row for r in main for row in r["rows"] if row["Method"] == method]
        panels = [r["selected"] for r in rows]
        paired = [row["selected"] for r in extra for row in r["rows"] if row["Method"] == method]
        stats, _ = ref.stab_mod.summarize_method_stability(panels, universe)
        js = [jaccard(panels[i], panels[j]) for i, j in pairs]
        np.testing.assert_allclose(stats["Pairwise_Jaccard_Mean"], np.mean(js))
        direct = [jaccard(a, b) for a, b in zip(panels, paired, strict=True)] if extra else []
        results.append(dict(n=n, method=method, d=len(universe), overlap=np.mean(overlap),
                            Nogueira=stats["Nogueira_Stability"], Jaccard=np.mean(js),
                            disjoint_Jaccard=np.mean(direct) if direct else np.nan,
                            AUROC=np.mean([r["AUROC"] for r in rows]),
                            Macro_F1=np.mean([r["Macro_F1"] for r in rows]),
                            distinct=stats["Distinct_Selected_Features"]))
    return results, [(n, i, j, v) for (i, j), v in zip(pairs, overlap)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    tables = parser.parse_args().output / "tables"
    records = list(validate(tables))
    rows, pairs = zip(*(summarize(n, records) for n in SIZES))
    scores = pd.DataFrame([row for group in rows for row in group])
    overlaps = pd.DataFrame([p for group in pairs for p in group], columns=["n", "i", "j", "shared_fraction"])
    means = scores.groupby("n", sort=False).mean(numeric_only=True).reset_index()
    for name, frame in (("by_method", scores), ("means", means), ("overlap", overlaps)):
        frame.to_csv(tables / f"{name}.tsv", index=False, sep="\t")
    print(means.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
