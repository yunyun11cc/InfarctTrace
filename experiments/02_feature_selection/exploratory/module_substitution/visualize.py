"""实验二科研绘图（图 1–5，PNG 300 DPI / SVG / PDF，无顶部总标题，保持实验一配色与字体）。"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from .config import MAIN_CUTOFF, METHOD_LABELS

CHINESE_FONTS = (
    "PingFang SC",
    "Hiragino Sans GB",
    "STHeiti",
    "Noto Sans CJK SC",
    "Source Han Sans SC",
    "Arial Unicode MS",
    "SimHei",
)

INK = "#1E293B"
MUTED = "#475569"
GRID_COLOR = "#E2E8F0"

COLOR_GENE = "#CBD5E1"      # 浅灰：单基因
COLOR_RANDOM = "#7FA6C4"    # 灰蓝：随机模块
COLOR_REAL = "#0B3D91"      # 深蓝：真实关联模块
COLOR_MEMBER = "#93C5FD"    # 浅蓝：模块成员
COLOR_HEAT_ON = "#08306B"   # 深蓝：热图入选


def _select_chinese_font() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in CHINESE_FONTS:
        if name in available:
            return name
    raise RuntimeError("未找到可用中文字体，请确认安装 PingFang SC 或 Noto Sans CJK SC。")


def configure_style() -> str:
    zh = _select_chinese_font()
    matplotlib.rcParams.update(
        {
            "font.family": [zh, "DejaVu Sans"],
            "font.sans-serif": [zh, "DejaVu Sans"],
            "mathtext.fontset": "dejavusans",
            "axes.unicode_minus": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": "#64748B",
            "axes.linewidth": 0.8,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.frameon": False,
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
        }
    )
    return zh


def save_all_formats(fig: plt.Figure, fig_dir: Path, stem: str, dpi: int = 300) -> list[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved = []
    for ext in ("png", "svg", "pdf"):
        p = fig_dir / f"{stem}.{ext}"
        kwargs: dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.12, "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = dpi
        fig.savefig(p, **kwargs)
        saved.append(str(p))
    plt.close(fig)
    return saved


def _draw_fig1_panel(
    ax: plt.Axes,
    stab_df: pd.DataFrame,
    metric: str,
    ylabel: str,
    panel_tag: str,
) -> None:
    df = stab_df.reset_index(drop=True)
    x = np.arange(len(df))
    w = 0.26
    labels = [METHOD_LABELS.get(m, m) for m in df["method"]]

    if metric == "jaccard":
        g_vals = df["gene_jaccard_mean"].to_numpy()
        r_vals = df["rand_jaccard_mean"].to_numpy()
        r_lo = r_vals - df["rand_jaccard_q2_5"].to_numpy()
        r_hi = df["rand_jaccard_q97_5"].to_numpy() - r_vals
        m_vals = df["mod_jaccard_mean"].to_numpy()
    else:
        g_vals = df["gene_nogueira"].to_numpy()
        r_vals = df["rand_nogueira_mean"].to_numpy()
        r_lo = r_vals - df["rand_nogueira_q2_5"].to_numpy()
        r_hi = df["rand_nogueira_q97_5"].to_numpy() - r_vals
        m_vals = df["mod_nogueira"].to_numpy()

    b1 = ax.bar(x - w, g_vals, width=w, color=COLOR_GENE, edgecolor="#64748B", lw=0.5, label="单基因选择")
    b2 = ax.bar(
        x, r_vals, width=w, color=COLOR_RANDOM, edgecolor="#475569", lw=0.5,
        yerr=np.vstack([np.maximum(0.0, r_lo), np.maximum(0.0, r_hi)]),
        error_kw=dict(ecolor="#1E293B", elinewidth=1.0, capsize=3.0, capthick=0.9),
        label="随机模块对照（95%经验分位区间）",
    )
    b3 = ax.bar(x + w, m_vals, width=w, color=COLOR_REAL, edgecolor="#062861", lw=0.5, label=f"真实关联模块 (h={MAIN_CUTOFF})")

    ymax = max(0.75, float(max(g_vals.max(), (r_vals + r_hi).max(), m_vals.max())) * 1.18)
    for bars, vals, offset_extra in [(b1, g_vals, 0.0), (b3, m_vals, 0.0)]:
        for bar, val in zip(bars, vals):
            ax.text(
                bar.get_x() + bar.get_width() / 2, val + ymax * 0.015 + offset_extra,
                f"{val:.3f}", ha="center", va="bottom", fontsize=5.9, color=INK,
            )
    for bar, val, hi in zip(b2, r_vals, np.maximum(0.0, r_hi)):
        ax.text(
            bar.get_x() + bar.get_width() / 2, val + hi + ymax * 0.015,
            f"{val:.3f}", ha="center", va="bottom", fontsize=5.9, color=MUTED,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.0)
    ax.set_ylim(0.0, ymax)
    ax.set_ylabel(ylabel, fontsize=10.2, labelpad=6)
    ax.text(-0.11, 1.03, panel_tag, transform=ax.transAxes, fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID_COLOR, lw=0.6)
    ax.set_axisbelow(True)


def plot_fig1_stability(stab_df: pd.DataFrame, fig_dir: Path) -> list[str]:
    saved: list[str] = []
    # 组合版
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))
    fig.subplots_adjust(wspace=0.22, bottom=0.18)
    _draw_fig1_panel(ax1, stab_df, "jaccard", "平均两两 Jaccard 相似系数", "(a)")
    _draw_fig1_panel(ax2, stab_df, "nogueira", "Nogueira 稳定性指数", "(b)")
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.8, bbox_to_anchor=(0.5, 0.01))
    saved.extend(save_all_formats(fig, fig_dir, "fig1_gene_vs_module_stability_combined"))

    # 独立单图
    for stem, metric, ylabel, tag in [
        ("fig1a_jaccard_comparison", "jaccard", "平均两两 Jaccard 相似系数", "(a)"),
        ("fig1b_nogueira_comparison", "nogueira", "Nogueira 稳定性指数", "(b)"),
    ]:
        fig, ax = plt.subplots(figsize=(6.9, 4.5))
        _draw_fig1_panel(ax, stab_df, metric, ylabel, tag)
        ax.legend(loc="upper right", fontsize=7.6)
        saved.extend(save_all_formats(fig, fig_dir, stem))
    return saved


def select_representative_modules(
    mod_freq_df: pd.DataFrame, max_modules: int = 4
) -> tuple[pd.DataFrame, str]:
    """严格优先选取满足 4.5 节预设条件的模块；若不足 3 个则补充高 P(M) 多成员模块并明确标注规则。"""
    multi = mod_freq_df.loc[~mod_freq_df["is_singleton"]].copy()
    strict = multi.loc[multi["meets_strict_4_5_filter"]].sort_values(
        ["delta_P", "mod_selection_freq", "mean_abs_corr"], ascending=[False, False, False]
    )
    if len(strict) >= 3:
        chosen = strict.head(max_modules)
        rule = f"满足预设4.5节条件（P(M)≥60%, max P(g)≤50%, 入选成员≥2；共{len(strict)}个，展示ΔP前{len(chosen)}个）"
    elif len(strict) > 0:
        # 如实先放全部满足严格条件的，再按多成员模块入选频率补充（若不足 3 个）
        rest = multi.loc[~multi["module_id"].isin(strict["module_id"])].sort_values(
            ["delta_P", "mod_selection_freq"], ascending=[False, False]
        )
        need = max(0, min(max_modules, 4) - len(strict))
        chosen = pd.concat([strict, rest.head(need)], ignore_index=True)
        rule = f"严格满足4.5节条件仅{len(strict)}个，已全部纳入并按ΔP补充至{len(chosen)}个多成员模块"
    else:
        chosen = multi.sort_values(
            ["mod_selection_freq", "delta_P"], ascending=[False, False]
        ).head(max_modules)
        rule = f"无模块满足严格4.5节条件（0个），改为按多成员模块入选频率展示前{len(chosen)}个"
    return chosen.reset_index(drop=True), rule


def _draw_fig2_axis(
    ax: plt.Axes,
    chosen_mods: pd.DataFrame,
    gene_freq_df: pd.DataFrame,
    method_label: str,
    rule_note: str,
    max_members: int = 5,
) -> None:
    y_labels: list[str] = []
    y_styles: list[str] = []
    y_weights: list[str] = []
    y_vals: list[float] = []
    y_colors: list[str] = []
    y_pos: list[float] = []
    dividers: list[float] = []

    curr_y = 0.0
    for m_i, (_, mrow) in enumerate(chosen_mods.iterrows()):
        mid = str(mrow["module_id"])
        msize = int(mrow["module_size"])
        pm = float(mrow["mod_selection_freq"]) * 100.0
        dp = float(mrow["delta_P"]) * 100.0

        y_pos.append(curr_y)
        y_labels.append(f"{mid} 整体 (n={msize}, ΔP={dp:.1f}%)")
        y_styles.append("normal")
        y_weights.append("bold")
        y_vals.append(pm)
        y_colors.append(COLOR_REAL)
        curr_y += 1.0

        sub_g = gene_freq_df.loc[gene_freq_df["module_id"].eq(mid)].head(max_members)
        for _, grow in sub_g.iterrows():
            gf = float(grow["selection_freq"]) * 100.0
            if gf <= 0.0:
                continue
            y_pos.append(curr_y)
            y_labels.append(f"  {grow['display_label']}")
            y_styles.append("italic")
            y_weights.append("normal")
            y_vals.append(gf)
            y_colors.append(COLOR_MEMBER)
            curr_y += 0.85

        if m_i < len(chosen_mods) - 1:
            dividers.append(curr_y - 0.15)
            curr_y += 0.55

    bars = ax.barh(y_pos, y_vals, height=0.68, color=y_colors, edgecolor="#475569", lw=0.4)
    for bar, val, wt in zip(bars, y_vals, y_weights):
        ax.text(
            val + 1.2, bar.get_y() + bar.get_height() / 2,
            f"{val:.1f}%", va="center", ha="left", fontsize=7.6,
            fontweight=wt, color=INK,
        )
    for dy in dividers:
        ax.axhline(dy, color="#CBD5E1", lw=0.8, ls="--")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels, fontsize=8.4)
    for tick, st, wt in zip(ax.get_yticklabels(), y_styles, y_weights):
        tick.set_fontstyle(st)
        tick.set_fontweight(wt)

    ax.invert_yaxis()
    ax.set_xlim(0.0, 114.0)
    ax.set_xlabel(f"入选频率 (%) — {method_label}", fontsize=10.0, labelpad=6)
    ax.text(0.0, 1.02, rule_note, transform=ax.transAxes, fontsize=7.3, color=MUTED, va="bottom")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color=GRID_COLOR, lw=0.6)
    ax.set_axisbelow(True)


def plot_fig2_module_member_freq(
    per_method: dict[str, dict[str, Any]],
    focus_methods: tuple[str, ...],
    fig_dir: Path,
) -> tuple[list[str], dict[str, dict[str, Any]]]:
    saved: list[str] = []
    chosen_cache: dict[str, dict[str, Any]] = {}

    for m in focus_methods:
        chosen, rule = select_representative_modules(per_method[m]["mod_freq_df"], max_modules=4)
        chosen_cache[m] = {"chosen": chosen, "rule": rule}

        # 独立版
        fig, ax = plt.subplots(figsize=(7.4, max(4.2, 0.34 * len(chosen) * 5.2)))
        _draw_fig2_axis(ax, chosen, per_method[m]["gene_freq_df"], METHOD_LABELS[m], rule, max_members=4)
        saved.extend(save_all_formats(fig, fig_dir, f"fig2_{m.lower()}_module_vs_member_freq"))

    # 双面板组合版（LASSO + Elastic Net）
    if len(focus_methods) >= 2:
        m1, m2 = focus_methods[0], focus_methods[1]
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.2))
        fig.subplots_adjust(wspace=0.46)
        _draw_fig2_axis(ax1, chosen_cache[m1]["chosen"], per_method[m1]["gene_freq_df"], METHOD_LABELS[m1], chosen_cache[m1]["rule"], max_members=4)
        _draw_fig2_axis(ax2, chosen_cache[m2]["chosen"], per_method[m2]["gene_freq_df"], METHOD_LABELS[m2], chosen_cache[m2]["rule"], max_members=4)
        saved.extend(save_all_formats(fig, fig_dir, "fig2_module_vs_member_freq_combined"))

    return saved, chosen_cache


def _plot_single_alternating_heatmap(
    method: str,
    chosen_mods: pd.DataFrame,
    per_method_entry: dict[str, Any],
    fig_dir: Path,
    fold_slice: slice,
    suffix: str,
    max_mods: int = 3,
    max_members: int = 6,
) -> list[str]:
    Z_gene = per_method_entry["Z_gene"]
    Z_mod = per_method_entry["Z_mod"]
    gene_freq_df = per_method_entry["gene_freq_df"]

    sub_mods = chosen_mods.head(max_mods)
    mat_rows: list[np.ndarray] = []
    row_labels: list[str] = []
    row_italic: list[bool] = []
    row_bold: list[bool] = []
    sep_after: list[int] = []

    for mi, (_, mrow) in enumerate(sub_mods.iterrows()):
        m_idx = int(mrow["module_idx"])
        mid = str(mrow["module_id"])
        mat_rows.append(Z_mod[fold_slice, m_idx])
        row_labels.append(f"{mid} 整体 ({100*mrow['mod_selection_freq']:.0f}%)")
        row_italic.append(False)
        row_bold.append(True)

        sub_g = gene_freq_df.loc[gene_freq_df["module_id"].eq(mid)].head(max_members)
        for _, grow in sub_g.iterrows():
            if float(grow["selection_freq"]) <= 0.0:
                continue
            g_idx = int(grow["gene_idx"])
            mat_rows.append(Z_gene[fold_slice, g_idx])
            row_labels.append(f"{grow['display_label']} ({100*grow['selection_freq']:.0f}%)")
            row_italic.append(True)
            row_bold.append(False)

        if mi < len(sub_mods) - 1:
            sep_after.append(len(mat_rows))

    M = np.vstack(mat_rows)
    n_rows, n_cols = M.shape
    cmap = ListedColormap(["#FFFFFF", COLOR_HEAT_ON])

    fig_w = 11.4 if n_cols > 80 else 9.6
    fig_h = max(3.6, 0.34 * n_rows + 1.1)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect="auto", interpolation="nearest")

    # 清晰分隔不同模块与模块内“整体行”
    for s in sep_after:
        ax.axhline(s - 0.5, color="#0F172A", lw=1.4)
    for r_i, is_b in enumerate(row_bold):
        if is_b and r_i < n_rows - 1:
            ax.axhline(r_i + 0.5, color="#64748B", lw=0.7, ls="--")

    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(row_labels, fontsize=8.4)
    for tick, is_it, is_b in zip(ax.get_yticklabels(), row_italic, row_bold):
        tick.set_fontstyle("italic" if is_it else "normal")
        tick.set_fontweight("bold" if is_b else "normal")

    if n_cols == 200:
        ticks = [0, 49, 99, 149, 199]
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t + 1) for t in ticks], fontsize=8.8)
    else:
        ticks = list(range(0, n_cols, 5))
        if (n_cols - 1) not in ticks:
            ticks.append(n_cols - 1)
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t + 1) for t in ticks], fontsize=8.6)

    ax.set_xlabel(f"重复训练折编号（保持原始顺序，{METHOD_LABELS[method]}）", fontsize=10.0, labelpad=6)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("#64748B")
        sp.set_linewidth(0.7)

    legend_handles = [
        Patch(facecolor="#FFFFFF", edgecolor="#64748B", lw=0.7, label="未入选 (0)"),
        Patch(facecolor=COLOR_HEAT_ON, edgecolor="#062861", lw=0.7, label="入选 (1)"),
    ]
    ax.legend(handles=legend_handles, loc="upper right", bbox_to_anchor=(1.0, 1.13), ncol=2, fontsize=8.2)
    return save_all_formats(fig, fig_dir, f"fig3_{method.lower()}_alternating_heatmap_{suffix}")


def plot_fig3_heatmaps(
    per_method: dict[str, dict[str, Any]],
    chosen_cache: dict[str, dict[str, Any]],
    focus_methods: tuple[str, ...],
    fig_dir: Path,
) -> list[str]:
    saved: list[str] = []
    for m in focus_methods:
        chosen = chosen_cache[m]["chosen"]
        saved.extend(
            _plot_single_alternating_heatmap(m, chosen, per_method[m], fig_dir, slice(0, 200), "200folds")
        )
        saved.extend(
            _plot_single_alternating_heatmap(m, chosen, per_method[m], fig_dir, slice(0, 50), "first50")
        )
    return saved


def plot_fig4_null_distributions(
    per_method: dict[str, dict[str, Any]],
    methods: tuple[str, ...],
    fig_dir: Path,
) -> list[str]:
    saved: list[str] = []
    n_m = len(methods)

    for metric, label_x, stem_suffix in [
        ("jaccard", "随机模块平均 Jaccard 相似系数", "fig4a_null_jaccard"),
        ("nogueira", "随机模块 Nogueira 稳定性指数", "fig4b_null_nogueira"),
    ]:
        fig, axes = plt.subplots(1, n_m, figsize=(3.25 * n_m, 4.05), sharey=False)
        if n_m == 1:
            axes = [axes]
        fig.subplots_adjust(wspace=0.28, bottom=0.27, top=0.93)
        for ax, m in zip(axes, methods):
            d = per_method[m]
            rb = d["rand_baseline"]
            samples = rb["rand_jaccard_samples"] if metric == "jaccard" else rb["rand_nogueira_samples"]
            info = rb["jaccard"] if metric == "jaccard" else rb["nogueira"]
            g_val = d["gene_stats"]["jaccard_mean"] if metric == "jaccard" else d["gene_stats"]["nogueira_phi"]
            r_mean = info["rand_mean"]
            real_v = info["real"]
            pval = info["perm_p_one_sided"]

            ax.hist(samples, bins=28, color="#BFDBFE", edgecolor="#60A5FA", lw=0.45, alpha=0.85, density=False)
            ax.axvline(g_val, color="#64748B", lw=1.5, ls=":", label="单基因")
            ax.axvline(r_mean, color="#2563EB", lw=1.5, ls="--", label="随机均值")
            ax.axvline(real_v, color="#B91C1C", lw=1.8, ls="-", label="真实模块")

            p_txt = f"p={pval:.4f}" if pval >= 0.001 else "p<0.001"
            ax.text(
                0.96, 0.94, f"Δ={real_v - r_mean:+.3f}\n{p_txt}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", lw=0.6, alpha=0.9),
            )
            ax.set_xlabel(f"{METHOD_LABELS[m]}", fontsize=9.4, fontweight="bold", labelpad=5)
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(axis="y", color=GRID_COLOR, lw=0.5)
            ax.set_axisbelow(True)
            ax.tick_params(labelsize=8.0)

        axes[0].set_ylabel("置换频数 (1,000次)", fontsize=9.6, labelpad=5)
        fig.text(0.5, 0.095, label_x, ha="center", va="center", fontsize=9.6, color=INK)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.5, bbox_to_anchor=(0.5, -0.02))
        saved.extend(save_all_formats(fig, fig_dir, stem_suffix))

    return saved


def plot_fig5_sensitivity(
    sens_df: pd.DataFrame,
    focus_methods: tuple[str, ...],
    fig_dir: Path,
) -> list[str]:
    saved: list[str] = []
    # 只展示 LASSO、Elastic Net（及 Graph-EN 如存在）保持图面清爽不杂乱
    show_methods = [m for m in ("LASSO", "ElasticNet", "Graph_EN") if m in sens_df["method"].unique()]
    if not show_methods:
        show_methods = list(focus_methods)
    palette = {"LASSO": "#475569", "ElasticNet": "#1D4ED8", "Graph_EN": "#0F766E"}
    markers = {"LASSO": "s", "ElasticNet": "o", "Graph_EN": "^"}

    df_cut = sens_df.loc[sens_df["grouping_source"].eq("full_sample_abs_corr")].copy()
    cutoffs = sorted(df_cut["cutoff_h"].unique())
    xlabels = []
    for h in cutoffs:
        sub0 = df_cut.loc[df_cut["cutoff_h"].eq(h)].iloc[0]
        xlabels.append(f"h={h:.1f}\n({int(sub0['n_modules'])}模块)")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.95))
    fig.subplots_adjust(wspace=0.25, bottom=0.31, top=0.92)
    for ax, metric, ylabel, tag in [
        (ax1, "jaccard", "平均两两 Jaccard 相似系数", "(a)"),
        (ax2, "nogueira", "Nogueira 稳定性指数", "(b)"),
    ]:
        for m in show_methods:
            sub = df_cut.loc[df_cut["method"].eq(m)].sort_values("cutoff_h")
            hs = sub["cutoff_h"].to_numpy()
            col = palette.get(m, "#1D4ED8")
            mk = markers.get(m, "o")
            if metric == "jaccard":
                real_v = sub["mod_jaccard_mean"].to_numpy()
                r_mean = sub["rand_jaccard_mean"].to_numpy()
                r_lo = sub["rand_jaccard_q2_5"].to_numpy()
                r_hi = sub["rand_jaccard_q97_5"].to_numpy()
            else:
                real_v = sub["mod_nogueira"].to_numpy()
                r_mean = sub["rand_nogueira_mean"].to_numpy()
                r_lo = sub["rand_nogueira_q2_5"].to_numpy()
                r_hi = sub["rand_nogueira_q97_5"].to_numpy()

            ax.plot(hs, real_v, color=col, lw=2.0, marker=mk, ms=5.5, label=f"{METHOD_LABELS[m]} 真实模块")
            ax.plot(hs, r_mean, color=col, lw=1.2, ls="--", marker=mk, ms=3.8, alpha=0.72, label=f"{METHOD_LABELS[m]} 随机均值")
            ax.fill_between(hs, r_lo, r_hi, color=col, alpha=0.10)

        ax.set_xticks(cutoffs)
        ax.set_xticklabels(xlabels, fontsize=8.6)
        ax.set_ylim(0.0, None)
        ax.set_xlabel("层次聚类截断距离 h", fontsize=10.0, labelpad=6)
        ax.set_ylabel(ylabel, fontsize=10.0, labelpad=6)
        ax.text(-0.12, 1.03, tag, transform=ax.transAxes, fontsize=11, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color=GRID_COLOR, lw=0.6)
        ax.set_axisbelow(True)

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(show_methods), fontsize=8.0, bbox_to_anchor=(0.5, 0.015))
    saved.extend(save_all_formats(fig, fig_dir, "fig5_clustering_sensitivity"))
    return saved


def generate_all_figures(
    stab_df: pd.DataFrame,
    per_method: dict[str, dict[str, Any]],
    sens_df: pd.DataFrame,
    methods: tuple[str, ...],
    fig_dir: Path,
) -> tuple[list[str], dict[str, dict[str, Any]]]:
    configure_style()
    focus = tuple(m for m in ("LASSO", "ElasticNet") if m in methods)
    saved: list[str] = []
    saved.extend(plot_fig1_stability(stab_df, fig_dir))
    s2, chosen_cache = plot_fig2_module_member_freq(per_method, focus, fig_dir)
    saved.extend(s2)
    saved.extend(plot_fig3_heatmaps(per_method, chosen_cache, focus, fig_dir))
    saved.extend(plot_fig4_null_distributions(per_method, methods, fig_dir))
    saved.extend(plot_fig5_sensitivity(sens_df, focus, fig_dir))
    return saved, chosen_cache
