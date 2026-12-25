"""Plot verified metrics; no training or reading holdout expression."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


STYLES = {
    "LASSO": ("LASSO", "#1561a5", "o"),
    "ElasticNet": ("Elastic Net", "#d66b12", "s"),
    "RandomForest": ("Random Forest", "#258466", "^"),
    "SVM_RFE": ("SVM-RFE", "#a54a84", "D"),
    "Graph_EN": ("Graph-EN", "#7056b8", "v"),
}


def plot(out):
    frame = pd.read_csv(out / "tables/by_method.tsv", sep="\t")
    means = pd.read_csv(out / "tables/means.tsv", sep="\t").sort_values("n")
    sizes = means.n.to_numpy()
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.2))
    fig.subplots_adjust(left=.075, right=.98, top=.93, bottom=.24, wspace=.24)
    for ax, tag, ylabel in [(left, "A", "Nogueira stability"), (right, "B", "Mean Top-8 Jaccard")]:
        ax.text(-.12, 1.025, tag, transform=ax.transAxes, fontweight="bold", fontsize=14)
        ax.set_xlabel("Training samples (1:1)", fontsize=11)
        ax.set_ylabel(ylabel, fontsize=11)
        ax.set_xticks(sizes)
        ax.set_xlim(14, 206)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe5ea", linewidth=.7)
    for key, (name, color, marker) in STYLES.items():
        data = frame[frame.method.eq(key)].sort_values("n")
        left.plot(data.n, data.Nogueira, label=name, color=color, marker=marker,
                  lw=1.6, ms=5, mec="white", mew=.5)
    left.plot(sizes, means.Nogueira, color="#152735", lw=2.4, ls="--", label="Five-model mean")
    left.set_ylim(min(0, frame.Nogueira.min() - .01), max(.77, frame.Nogueira.max() + .04))
    left.axhline(.7, color="#777", lw=.8, ls=":")
    left.text(19, .71, "0.70 reference", color="#666", fontsize=9)
    left.legend(loc="upper center", bbox_to_anchor=(.5,-.18), ncol=3, frameon=False, fontsize=9)
    right.plot(sizes, means.Jaccard, "o-", lw=2, color="#1561a5", label="Random draws")
    right.plot(sizes, means.disjoint_Jaccard, "s--", lw=2, color="#c05c12", label="Disjoint pairs")
    right.set_ylim(0, max(.1, np.ceil(10 * means.Jaccard.max() + .3)/10))
    right.legend(loc="upper center", bbox_to_anchor=(.5,-.18), ncol=2, frameon=False, fontsize=9)
    folder = out / "figures"
    folder.mkdir(exist_ok=True)
    for fmt in ("png", "pdf"):
        fig.savefig(folder / f"stability.{fmt}", dpi=220, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    plot(parser.parse_args().output)
