"""Paired exploratory train-only screening alternatives to the HVG-4000 baseline."""
import argparse
import json
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from scipy.stats import false_discovery_control, ttest_ind

from .run import fold, load_data, make_splits, tasks


def top50(score):
    return np.sort(np.lexsort((np.arange(len(score)), -score))[:50])


def screen(x, y):
    cases, controls = x[y == 1], x[y == 0]
    p = ttest_ind(cases, controls, equal_var=False).pvalue
    if not np.isfinite(p).all():
        raise ValueError("Non-finite Welch p value")
    bh = false_discovery_control(p, method="bh")
    effect = np.abs(cases.mean(axis=0) - controls.mean(axis=0))
    return {"HVG50": top50(x.var(axis=0, ddof=1)), "DE50": top50(-p),
            "strict": np.flatnonzero((bh < .05) & (effect >= 1))}


def evaluate(pool, i, train, test, x, y):
    if len(pool) < 8:
        return None
    # The existing fold preprocessor retains all columns when p <= 4000.
    if len(pool) > 4000:
        raise ValueError("Unexpectedly large candidate pool")
    rows, indices = fold(i, train, test, x[:, pool], y)
    np.testing.assert_array_equal(indices, np.arange(len(pool)))
    return [dict(row, selected=pool[row["selected"]].tolist()) for row in rows]


def fit(task, x, y, folder):
    arm, n, i, train, test = task
    name = f"{arm}_{n:03}_{i:02}"
    pools = screen(x[train], y[train])
    methods = {key: dict(pool=pool.tolist(), rows=evaluate(pool, i, train, test, x, y))
               for key, pool in pools.items()}
    record = dict(arm=arm, n=n, repeat=i, train=train.tolist(), test=test.tolist(), methods=methods)
    (folder / f"{name}.json").write_text(json.dumps(record))
    return name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=3)
    args = parser.parse_args()
    samples, genes = load_data()
    y = samples.case.to_numpy()
    x = genes.to_numpy().T
    folder = args.output / "tables/screening"
    folder.mkdir(parents=True, exist_ok=False)
    plan = list(tasks(y, *make_splits(y)))
    jobs = (delayed(fit)(task, x, y, folder) for task in plan)
    for count, name in enumerate(Parallel(n_jobs=args.jobs, return_as="generator_unordered")(jobs), 1):
        print(f"{count}/{len(plan)} {name}", flush=True)


if __name__ == "__main__":
    main()
