"""Within-cohort balanced training sets, with an untouched stratified holdout."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.model_selection import train_test_split

from ..benchmark_gse5406.run import fold, ref

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "datasets/hdlss_benchmarks/GSE57338"
SOURCES = {
    "original/GSE57338_series_matrix.txt.gz": "7bcc3b96442bb8b42fa5ee56537b943b01c0b3ce079d5c2d5c6f3db0f1778a1d",
    "annotation/GPL11532.annot.gz": "37b8fcd75b056d119998c1c05fc5948462ced6324a47bc3680a7b10b948381f1",
}
SIZES = (200, 150, 100, 80, 60, 40, 20)
REPEATS = 20


def read_series(path):
    with gzip.open(path, "rt") as stream:
        meta = {}
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                key, *values = next(csv.reader([line], delimiter="\t"))
                if key == "!Sample_characteristics_ch1":
                    key = values[0].split(": ")[0]
                    meta[key] = [v.removeprefix(key + ": ") for v in values]
                else:
                    meta.setdefault(key, values)
        expr = pd.read_csv(stream, sep="\t", comment="!", index_col=0)
    ids = [v.split()[0] for v in meta["!Sample_title"]]
    samples = pd.DataFrame(dict(subject=ids, gsm=meta["!Sample_geo_accession"],
                                status=meta["disease status"], sex=meta["gender"],
                                case=pd.Series(meta["heart failure"]).map({"yes": 1, "no": 0})))
    expected = {"non-failing": 136, "ischemic": 95, "idiopathic dilated CMP": 82}
    if (ids != meta["!Sample_description"] or len(set(ids)) != 313 or samples.gsm.nunique() != 313
            or samples.status.value_counts().to_dict() != expected
            or not samples.case.eq(samples.status.ne("non-failing").astype(int)).all()
            or expr.columns.tolist() != samples.gsm.tolist() or not expr.index.is_unique
            or set(meta["!Sample_platform_id"]) != {"GPL11532"}):
        raise ValueError("Cohort metadata mismatch")
    return samples, expr


def load_data():
    for path, digest in SOURCES.items():
        if hashlib.sha256((DATA / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Digest mismatch: {path}")
    matrix, platform = (DATA / name for name in SOURCES)
    samples, expr = read_series(matrix)
    with gzip.open(platform, "rt") as stream:
        for line in stream:
            if line.startswith("!platform_table_begin"):
                break
        ann = pd.read_csv(stream, sep="\t", usecols=["ID", "Gene symbol"], comment="!",
                          keep_default_na=False, quoting=csv.QUOTE_NONE, dtype=str)
    symbols = ann.set_index("ID")["Gene symbol"].str.strip().reindex(expr.index.astype(str))
    valid = symbols.notna() & ~symbols.isin(["", "---"]) & ~symbols.str.contains("///", na=False)
    if not np.isfinite(expr.to_numpy()).all() or expr.T.duplicated().any():
        raise ValueError("Missing or duplicate profile")
    genes = expr.loc[valid.to_numpy()].groupby(symbols[valid].to_numpy(), sort=True).median()
    if genes.T.duplicated().any() or len(genes) < 4000:
        raise ValueError("Invalid gene mapping")
    return samples, genes


def make_splits(y):
    dev, hold = train_test_split(np.arange(len(y)), test_size=0.2, stratify=y, random_state=ref.SEED)
    draws = []
    for i in range(REPEATS):
        rng = np.random.default_rng(ref.SEED + 1009 * i)
        ordered = np.column_stack([rng.permutation(dev[y[dev] == c])[:100] for c in (0, 1)])
        draws.append({n: np.sort(ordered[:n // 2].ravel()) for n in SIZES})
    return hold, draws


def tasks(y, hold, draws):
    dev = np.setdiff1d(np.arange(len(y)), hold)
    for n in SIZES:
        for i, draw in enumerate(draws):
            # Common development-only test subjects across the seven sizes in each repeat.
            test = np.setdiff1d(dev, draw[200])
            yield "main", n, i, draw[n], test
    for n in SIZES[2:]:
        for i, draw in enumerate(draws):
            # Complementary nested sets from the same 200, with no shared subjects per pair.
            remainder = np.setdiff1d(draw[200], draw[100])
            rng = np.random.default_rng(20261218 + i)
            paired = np.sort(np.concatenate([rng.permutation(remainder[y[remainder] == c])[:n//2]
                                             for c in (0, 1)]))
            yield "disjoint", n, i, paired, np.setdiff1d(dev, draw[200])


def fit_one(task, x, y, folder):
    arm, n, i, train, test = task
    name = f"{arm}_{n:03}_{i:02}"
    rows, hvg = fold(i, train, test, x, y)
    record = dict(arm=arm, n=n, repeat=i, train=train.tolist(), test=test.tolist(),
                  hvg=hvg.tolist(), rows=rows)
    (folder / f"{name}.json").write_text(json.dumps(record))
    return name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=6, choices=range(1, 9))
    args = parser.parse_args()
    samples, genes = load_data()
    y = samples.case.to_numpy()
    hold, draws = make_splits(y)
    out = args.output_dir / "tables"
    folder = out / "draws"
    folder.mkdir(parents=True, exist_ok=False)
    samples.assign(holdout=samples.index.isin(hold)).to_csv(out / "samples.tsv", sep="\t", index=False)
    genes.index.to_series().to_csv(out / "genes.tsv", index=False, header=["symbol"])
    print(f"GSE57338: {len(genes)} genes, {len(hold)} held out, 20 repeats per size", flush=True)
    all_tasks = list(tasks(y, hold, draws))
    x = genes.to_numpy().T
    jobs = (delayed(fit_one)(t, x, y, folder) for t in all_tasks)
    for count, name in enumerate(Parallel(n_jobs=args.jobs, return_as="generator_unordered")(jobs), 1):
        print(f"{count}/{len(all_tasks)} {name}", flush=True)


if __name__ == "__main__":
    main()
