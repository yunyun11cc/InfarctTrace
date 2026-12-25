"""Paired screening comparisons. Strict threshold failures remain visible."""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from .run import ref, SIZES, REPEATS, load_data
from .screen import screen
from .summary import validate_panel, jaccard


def audit(tables):
    samples, genes = load_data()
    x, y = genes.to_numpy().T, samples.case.to_numpy()
    for file in sorted((tables / "draws").glob("*.json")):
        base = json.loads(file.read_text())
        data = json.loads((tables / "screening" / file.name).read_text())
        for key in ("n", "arm", "repeat", "train", "test"):
            if data[key] != base[key]:
                raise ValueError(f"{file.name}: {key}")
        train = data["train"]
        computed = screen(x[train], y[train])
        for key, candidates in computed.items():
            item = data["methods"][key]
            np.testing.assert_array_equal(item["pool"], candidates)
            if len(candidates) < 8:
                if item["rows"] is not None:
                    raise ValueError("Invalid padding")
                continue
            if sorted(r["Method"] for r in item["rows"]) != sorted(ref.fs_mod.SELECTOR_DISPATCH):
                raise ValueError("Model mismatch")
            for row in item["rows"]:
                if row["seed"] != 66360 + data["repeat"] * 1009:
                    raise ValueError("Seed mismatch")
                validate_panel(row["selected"], item["pool"])
        yield data


def metrics(records, n, key):
    main = {r["repeat"]: r["methods"][key] for r in records if r["arm"] == "main" and r["n"] == n}
    extra = {r["repeat"]: r["methods"][key] for r in records if r["arm"] == "disjoint" and r["n"] == n}
    if len(main) != REPEATS or len(extra) != (REPEATS if n <= 100 else 0):
        raise ValueError("Incomplete experiment")
    sizes = [len(v["pool"]) for v in main.values()]
    valid = [i for i in main if main[i]["rows"] is not None]
    paired = [i for i in valid if i in extra and extra[i]["rows"] is not None]
    universe = np.unique(np.concatenate([main[i]["pool"] for i in valid]))
    pool_j = np.mean([jaccard(main[a]["pool"], main[b]["pool"]) for a, b in combinations(valid, 2)])
    for method in ref.fs_mod.SELECTOR_DISPATCH:
        def row(item):
            return next(r for r in item["rows"] if r["Method"] == method)

        panels = [row(main[i])["selected"] for i in valid]
        stats, _ = ref.stab_mod.summarize_method_stability(panels, universe)
        js = [jaccard(a, b) for a, b in combinations(panels, 2)]
        np.testing.assert_allclose(np.mean(js), stats["Pairwise_Jaccard_Mean"])
        scores = [jaccard(row(main[i])["selected"], row(extra[i])["selected"]) for i in paired]
        yield dict(n=n, screening=key, method=method, repeats=len(valid), pairs=len(paired),
                   pool_min=min(sizes), pool_median=np.median(sizes), pool_max=max(sizes),
                   pool_Jaccard=pool_j, d=len(universe), Nogueira=stats["Nogueira_Stability"], Jaccard=np.mean(js),
                   disjoint_Jaccard=np.mean(scores) if scores else np.nan,
                   AUROC=np.mean([row(main[i])["AUROC"] for i in valid]),
                   Macro_F1=np.mean([row(main[i])["Macro_F1"] for i in valid]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    tables = parser.parse_args().output / "tables"
    records = list(audit(tables))
    screens = pd.DataFrame([row for n in SIZES for key in ("HVG50", "DE50", "strict")
                            for row in metrics(records, n, key)])
    base = pd.read_csv(tables / "by_method.tsv", sep="\t")
    def baseline_pool_j(n):
        files = sorted((tables / "draws").glob(f"main_{n:03}_*.json"))
        pools = [json.loads(f.read_text())["hvg"] for f in files]
        return np.mean([jaccard(a, b) for a, b in combinations(pools, 2)])

    pool_j = {n: baseline_pool_j(n) for n in SIZES}
    base = base.assign(pool_Jaccard=base.n.map(pool_j), screening="HVG4000", repeats=20, pairs=np.where(base.n <= 100, 20, 0),
                       pool_min=4000, pool_median=4000, pool_max=4000)
    results = pd.concat([base[screens.columns], screens], ignore_index=True)
    # Sensitivity analysis with a common universe across screening strategies.
    gene_count = len(pd.read_csv(tables / "genes.tsv", sep="\t"))
    results["Nogueira_all"] = 1 - (1 - results.Nogueira) * (1 - 8 / results.d) / (1 - 8 / gene_count)
    means = results.groupby(["n", "screening"]).mean(numeric_only=True).reset_index()
    results.to_csv(tables / "screen_by_method.tsv", sep="\t", index=False)
    means.to_csv(tables / "screen_means.tsv", sep="\t", index=False)
    print(means.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
