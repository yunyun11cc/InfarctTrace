"""Audit saved split membership, selections and stability without retraining."""
import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np
import pandas as pd

from .run import OLD, load_data, ref, splits


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit_folds(tables, x, y):
    universe = set()
    panels = {name: [] for name in ref.fs_mod.SELECTOR_DISPATCH}
    for i, (train, test) in enumerate(splits(y)):
        data = json.loads((tables / f"fold_{i:02}.json").read_text())
        require(test.tolist() == data["test"], f"test split mismatch: {i}")
        hvg = set(data["hvg"])
        expected = np.argsort(-x[train].var(axis=0, ddof=1), kind="stable")[:4000]
        require(len(data["hvg"]) == 4000 and hvg == set(expected), f"HVG mismatch: {i}")
        universe.update(hvg)
        require(sorted(r["Method"] for r in data["rows"]) == sorted(panels), f"methods: {i}")
        for row in data["rows"]:
            require(row["Fold_ID"] == i and row["seed"] == 66360 + i * 1009, f"seed: {i}")
            panel = set(row["selected"])
            require(len(panel) == len(row["selected"]) == 8 and panel <= hvg, f"panel: {i}")
            panels[row["Method"]].append(panel)
    return panels, len(universe)


def check_stability(panels, d, tables):
    stats = pd.read_csv(tables / "comparison_stability.tsv", sep="\t", index_col="Method")
    for method, sets in panels.items():
        jaccard = mean(len(a & b) / len(a | b) for a, b in combinations(sets, 2))
        counts = Counter(g for panel in sets for g in panel)
        sum_var = sum(n * (50 - n) for n in counts.values()) / (50 * 49)
        phi = 1 - sum_var / (8 * (1 - 8 / d))
        row = stats.loc[method]
        require(row.Candidate_Universe_d == d and row.Pairwise_Pairs == 1225, method)
        np.testing.assert_allclose([phi, jaccard], [row.Nogueira_Stability,
                                   row.Pairwise_Jaccard_Mean], atol=1e-12, rtol=0)
    old = pd.read_csv(OLD / "comparison_stability.tsv", sep="\t", index_col="Method")
    result = pd.read_csv(tables / "vs_gse66360.tsv", sep="\t", index_col="Method")
    for metric in ("Nogueira_Stability", "Pairwise_Jaccard_Mean"):
        delta = stats[metric] - old.loc[stats.index, metric]
        np.testing.assert_allclose(delta, result.loc[stats.index, metric + "_delta"], atol=1e-12)
        print(metric, "mean delta", delta.mean(), "improved", int((delta > 0).sum()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    tables = parser.parse_args().output / "tables"
    x, y, genes, gsms = load_data()
    require(pd.read_csv(tables / "genes.tsv", sep="\t", keep_default_na=False).symbol.tolist()
            == genes, "gene order")
    samples = pd.read_csv(tables / "samples.tsv", sep="\t")
    require(samples.gsm.tolist() == gsms and samples.case.tolist() == y.tolist(), "samples")
    panels, d = audit_folds(tables, x, y)
    check_stability(panels, d, tables)
    print("Verified 250 panels, union size", d)


if __name__ == "__main__":
    main()
