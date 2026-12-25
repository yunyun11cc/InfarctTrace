"""Matched candidate-screening comparisons for five baseline selectors."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

STYLES = {
    "HVG4000": ("Variance · 4,000", "#57667e", "o"),
    "HVG50": ("Variance · 50", "#086caa", "s"),
    "DE50": ("Welch · 50", "#d66b12", "^"),
    "strict": ("BH + effect threshold", "#178765", "D"),
}


def plot(out):
    data = pd.read_csv(out / "tables/screen_means.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.8))
    fig.subplots_adjust(left=.06, top=.93, right=.985, bottom=.24, wspace=.28)
    dims = [("A", "Nogueira", "Mean Nogueira stability"),
            ("B", "Jaccard", "Mean Top-8 Jaccard"),
            ("C", "disjoint_Jaccard", "Mean Top-8 Jaccard (disjoint pairs)")]
    for ax, (tag, metric, label) in zip(axes, dims):
        for method, (name, color, marker) in STYLES.items():
            df = data.loc[(data.screening == method) & (data.repeats == 20)].dropna(subset=[metric])
            if metric == "disjoint_Jaccard":
                df = df[df.pairs == 20]
            ax.plot(df.n, df[metric], label=name, color=color, marker=marker, ms=6, lw=2,
                    mec="white", mew=.6)
        ax.set_xlabel("Training samples (1:1)", fontsize=11)
        ax.set_ylabel(label, fontsize=11)
        ax.text(-.14, 1.02, tag, transform=ax.transAxes, fontsize=14, weight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe5ea", linewidth=.7)
        ax.set_xticks(sorted(data.dropna(subset=[metric]).n.unique()))
        ax.set_ylim(0, .75 if tag == "A" else .60)
    axes[0].axhline(.70, color="#888", ls=":", lw=1)
    axes[0].text(20, .707, "0.70 reference", color="#666", fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=4, loc="lower center",
               bbox_to_anchor=(.5, .03), frameon=False, fontsize=11)
    for ext in ("png", "pdf"):
        fig.savefig(out / "figures" / f"screening.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    plot(parser.parse_args().output)
