"""科研论文级绘图：全部输出 PNG (300 DPI)、SVG 与 PDF；严禁添加顶部总标题。"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import numpy as np
import pandas as pd

from .config import MAIN_ALPHA, REF_CORR_THRESHOLD, REF_SD_THRESHOLD

CHINESE_FONTS = (
    "PingFang SC",
    "Hiragino Sans GB",
    "STHeiti",
    "Noto Sans CJK SC",
    "Source Han Sans SC",
    "Arial Unicode MS",
    "SimHei",
)

# 独立且色觉友好的顺序色板
CMAP_WEIGHT = LinearSegmentedColormap.from_list(
    "assoc_weight_blue",
    ["#FFFFFF", "#E4EFF8", "#9ECAE1", "#3182BD", "#08306B"],
)
CMAP_SD = LinearSegmentedColormap.from_list(
    "assoc_sd_warm",
    ["#FFFFFF", "#FFF1CC", "#FDBB84", "#E34A33", "#7F0000"],
)
CMAP_HEX = LinearSegmentedColormap.from_list(
    "hex_density_blue_teal_gold",
    ["#F4F7FA", "#BDD7E7", "#4EB3D3", "#0868AC", "#253494", "#D95F0E"],
)
MASK_COLOR = "#E6E9ED"
INK = "#1E293B"
MUTED = "#475569"
GRID_COLOR = "#E2E8F0"


def _select_chinese_font() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in CHINESE_FONTS:
        if name in available:
            return name
    raise RuntimeError("未检测到可用中文字体，请确认系统安装 PingFang SC 或 Noto Sans CJK SC。")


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
        out_path = fig_dir / f"{stem}.{ext}"
        kwargs: dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.12, "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = dpi
        fig.savefig(out_path, **kwargs)
        saved.append(str(out_path))
    plt.close(fig)
    return saved


def _mask_diagonal(mat: np.ndarray) -> np.ma.MaskedArray:
    masked = np.ma.array(mat.copy(), mask=np.eye(mat.shape[0], dtype=bool) | ~np.isfinite(mat))
    return masked


def _draw_heatmap(
    ax: plt.Axes,
    mat: np.ndarray,
    labels: list[str],
    cmap: LinearSegmentedColormap,
    vmin: float,
    vmax: float,
    labeled: bool,
    show_ylabels: bool = True,
    tick_fontsize: float = 5.4,
) -> matplotlib.image.AxesImage:
    cmap_copy = cmap.copy()
    cmap_copy.set_bad(color=MASK_COLOR)
    im = ax.imshow(_mask_diagonal(mat), cmap=cmap_copy, vmin=vmin, vmax=vmax, interpolation="nearest", aspect="equal")
    n = mat.shape[0]
    if labeled:
        ax.set_xticks(range(n))
        ax.set_xticklabels(labels, rotation=90, fontsize=tick_fontsize, ha="center", va="top")
        if show_ylabels:
            ax.set_yticks(range(n))
            ax.set_yticklabels(labels, fontsize=tick_fontsize, ha="right", va="center")
        else:
            ax.set_yticks(range(n))
            ax.set_yticklabels([])
        ax.tick_params(axis="both", which="both", length=1.8, width=0.45, pad=1.5)
    else:
        ax.set_xticks([])
        ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#94A3B8")
        spine.set_linewidth(0.7)
    return im


def _nice_sd_vmax(mat_sd: np.ndarray) -> float:
    vals = mat_sd[~np.eye(mat_sd.shape[0], dtype=bool)]
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return 0.5
    raw_max = float(np.max(vals))
    return max(0.3, float(np.ceil(raw_max * 20.0) / 20.0))


def plot_fig1_suite(top50: dict[str, Any], fig_dir: Path) -> list[str]:
    """图 1：三联不确定性热图（组合版 + 独立面板版，带基因名与无基因名）及全样本补充热图。"""
    saved: list[str] = []
    labels = top50["gene_labels"]
    mat_full = top50["full_abs_r"]
    mat_pre = top50["mean_abs_r"]
    mat_sd = top50["sd_r"]
    mat_post = top50["mean_W_alpha1"]
    sd_vmax = _nice_sd_vmax(mat_sd)

    # 1. 横向三联组合图（带基因名 / 不带基因名）
    for labeled in (True, False):
        suffix = "labeled" if labeled else "unlabeled"
        figsize = (15.6, 5.85) if labeled else (13.6, 4.95)
        fig = plt.figure(figsize=figsize)
        gs = fig.add_gridspec(
            1, 3,
            left=0.055 if labeled else 0.025,
            right=0.985,
            top=0.955,
            bottom=0.27 if labeled else 0.19,
            wspace=0.22 if labeled else 0.16,
        )
        panels = [
            (
                mat_pre,
                CMAP_WEIGHT,
                0.0,
                1.0,
                "(a) 惩罚前特征关联矩阵",
                r"平均绝对相关系数 $\overline{|r|}_{ij}$",
                True,
            ),
            (
                mat_sd,
                CMAP_SD,
                0.0,
                sd_vmax,
                "(b) 特征关联不确定性矩阵",
                r"重采样相关系数标准差 $S_{ij}$",
                False,
            ),
            (
                mat_post,
                CMAP_WEIGHT,
                0.0,
                1.0,
                rf"(c) 惩罚后特征关联矩阵 ($\alpha={MAIN_ALPHA:.1f}$)",
                r"平均惩罚后边权 $\overline{W}_{ij}$",
                False,
            ),
        ]
        for col_idx, (mat, cmap, vmin, vmax, caption, cbar_label, show_y) in enumerate(panels):
            ax = fig.add_subplot(gs[0, col_idx])
            im = _draw_heatmap(
                ax, mat, labels, cmap, vmin, vmax, labeled=labeled, show_ylabels=show_y, tick_fontsize=4.6
            )
            # 子图编号与简洁说明放在图框下方，严禁顶部总标题
            ax.set_xlabel(caption, fontsize=10.5, fontweight="bold", labelpad=8 if not labeled else 6, color=INK)
            pos = ax.get_position()
            cbar_y = pos.y0 - (0.175 if labeled else 0.105)
            cax = fig.add_axes([pos.x0, cbar_y, pos.width, 0.022])
            cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
            cbar.outline.set_linewidth(0.6)
            cbar.outline.set_edgecolor("#64748B")
            cbar.ax.tick_params(labelsize=8.2, length=2.5, width=0.6)
            cbar.set_label(cbar_label, fontsize=8.8, labelpad=3)
            if vmax == 1.0:
                cbar.set_ticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
            else:
                ticks = [0.0, 0.15, 0.30, 0.45] if abs(sd_vmax - 0.45) < 1e-6 else np.round(np.linspace(0.0, sd_vmax, 4), 2)
                cbar.set_ticks(ticks)
        saved.extend(save_all_formats(fig, fig_dir, f"fig1_uncertainty_heatmaps_combined_{suffix}"))

    # 2. 独立单面板版本（带基因名 / 不带基因名）+ 全样本原始绝对相关热图
    standalone_specs = [
        (
            "fig1a_pre_penalty",
            mat_pre,
            CMAP_WEIGHT,
            0.0,
            1.0,
            r"(a) 惩罚前特征关联矩阵（$\overline{|r|}_{ij}$）",
            r"平均绝对相关系数 $\overline{|r|}_{ij}$",
        ),
        (
            "fig1b_uncertainty_sd",
            mat_sd,
            CMAP_SD,
            0.0,
            sd_vmax,
            r"(b) 特征关联不确定性矩阵（$S_{ij}$）",
            r"重采样相关系数标准差 $S_{ij}$",
        ),
        (
            "fig1c_post_penalty_alpha1",
            mat_post,
            CMAP_WEIGHT,
            0.0,
            1.0,
            rf"(c) 惩罚后特征关联矩阵（$\overline{{W}}_{{ij}}$, $\alpha={MAIN_ALPHA:.1f}$）",
            r"平均惩罚后边权 $\overline{W}_{ij}$",
        ),
        (
            "fig1_suppl_full_sample_abs_corr",
            mat_full,
            CMAP_WEIGHT,
            0.0,
            1.0,
            r"全样本原始绝对相关矩阵（$|R_{ij}|$, $n=22$）",
            r"原始绝对相关系数 $|R_{ij}|$",
        ),
    ]
    for stem, mat, cmap, vmin, vmax, caption, cbar_label in standalone_specs:
        for labeled in (True, False):
            suffix = "labeled" if labeled else "unlabeled"
            figsize = (7.2, 6.7) if labeled else (5.8, 5.4)
            fig, ax = plt.subplots(figsize=figsize)
            im = _draw_heatmap(ax, mat, labels, cmap, vmin, vmax, labeled=labeled, show_ylabels=True, tick_fontsize=5.6)
            ax.set_xlabel(caption, fontsize=10.0, fontweight="bold", labelpad=8 if not labeled else 6)
            cbar = fig.colorbar(im, ax=ax, fraction=0.044, pad=0.032)
            cbar.outline.set_linewidth(0.6)
            cbar.outline.set_edgecolor("#64748B")
            cbar.ax.tick_params(labelsize=8.5, length=2.5, width=0.6)
            cbar.set_label(cbar_label, fontsize=9.2, labelpad=6)
            if vmax == 1.0:
                cbar.set_ticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
            else:
                ticks = [0.0, 0.15, 0.30, 0.45] if abs(sd_vmax - 0.45) < 1e-6 else np.round(np.linspace(0.0, sd_vmax, 4), 2)
                cbar.set_ticks(ticks)
            saved.extend(save_all_formats(fig, fig_dir, f"{stem}_{suffix}"))

    return saved


def plot_fig2_hexbin(res: dict[str, Any], fig_dir: Path) -> list[str]:
    """图 2：全量有效基因对 |R_ij| vs S_ij 六边形密度图。"""
    vm = res["valid_mask"]
    x = res["full_abs_r"][vm]
    y = res["sd_r"][vm]
    trend = res["plot_cache"]["trend"]
    sd_max = float(res["plot_cache"]["sd_max"])
    ymax = max(0.55, float(np.ceil(sd_max * 20.0) / 20.0) + 0.02)

    n_valid = len(x)
    n_07 = int(np.sum(x >= REF_CORR_THRESHOLD))
    n_hi_hi = int(np.sum((x >= REF_CORR_THRESHOLD) & (y >= REF_SD_THRESHOLD)))
    pct_all = 100.0 * n_hi_hi / n_valid
    pct_within_07 = 100.0 * n_hi_hi / n_07 if n_07 > 0 else 0.0

    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    hb = ax.hexbin(
        x, y,
        gridsize=80,
        extent=(0.0, 1.0, 0.0, ymax),
        norm=LogNorm(vmin=1),
        mincnt=1,
        cmap=CMAP_HEX,
        linewidths=0.08,
        edgecolors="none",
        rasterized=True,
    )

    # 连续中位数趋势曲线及 IQR
    ax.plot(trend["x"], trend["median"], color="#111827", lw=2.0, label="分箱中位数")
    ax.plot(trend["x"], trend["q75"], color="#111827", lw=1.0, ls=":", alpha=0.8, label="分箱 Q25 / Q75")
    ax.plot(trend["x"], trend["q25"], color="#111827", lw=1.0, ls=":", alpha=0.8)

    # 虚线参考线：|r| = 0.7 与 S_ij = 0.2
    ax.axvline(REF_CORR_THRESHOLD, color="#B91C1C", lw=1.35, ls="--", zorder=4)
    ax.axhline(REF_SD_THRESHOLD, color="#B91C1C", lw=1.35, ls="--", zorder=4)

    # 高相关高波动区域标注（如实反映实际占比）
    ax.text(
        0.715, ymax - 0.03,
        f"高相关·高波动区\n"
        f"|R|≥0.7 且 S≥0.2\n"
        f"{n_hi_hi:,} 对\n"
        f"占全体 {pct_all:.2f}%\n"
        f"占强相关 {pct_within_07:.2f}%",
        fontsize=8.3,
        color="#7F1D1D",
        va="top",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF5F5", edgecolor="#DC2626", lw=0.7, alpha=0.92),
    )

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, ymax)
    ax.set_xlabel(r"原始全样本绝对相关系数 $|R_{ij}|$", fontsize=10.5, labelpad=6)
    ax.set_ylabel(r"重采样相关系数标准差 $S_{ij}$", fontsize=10.5, labelpad=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color=GRID_COLOR, lw=0.55, alpha=0.65)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9.2)
    ax.legend(loc="upper left", fontsize=8.6, frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.9)

    cbar = fig.colorbar(hb, ax=ax, pad=0.025, fraction=0.042)
    cbar.outline.set_linewidth(0.6)
    cbar.outline.set_edgecolor("#64748B")
    cbar.set_label("基因对数量（对数刻度）", fontsize=9.5, labelpad=6)
    cbar.ax.tick_params(labelsize=8.6)

    return save_all_formats(fig, fig_dir, "fig2_corr_vs_uncertainty_hexbin")


def plot_fig3_uncertainty_by_bin(res: dict[str, Any], fig_dir: Path) -> list[str]:
    """图 3：五个相关强度区间内的全量精确小提琴图与内嵌箱线图。"""
    bins_cache = res["plot_cache"]["fig3_bins"]
    sd_max = float(res["plot_cache"]["sd_max"])
    ymax = max(0.55, float(np.ceil(sd_max * 20.0) / 20.0) + 0.03)

    fig, ax = plt.subplots(figsize=(8.2, 5.1))
    positions = np.arange(len(bins_cache))
    colors = ["#CBD5E1", "#93C5FD", "#60A5FA", "#3B82F6", "#1D4ED8"]

    # 先找出全局最大密度用于归一化，使小提琴保持视觉可比且不过分拥挤
    max_dens = max(float(np.max(b["density"])) for b in bins_cache if len(b["density"]) > 0)
    half_width = 0.36

    for pos, info, col in zip(positions, bins_cache, colors):
        ys = info["hist_centers"]
        dens = info["density"]
        if max_dens > 0:
            w = (dens / max_dens) * half_width
            # 平滑轻微锯齿以保持真实形态又不显得像素化
            kernel = np.array([0.15, 0.7, 0.15])
            w_smooth = np.convolve(w, kernel, mode="same")
            ax.fill_betweenx(ys, pos - w_smooth, pos + w_smooth, color=col, alpha=0.58, edgecolor="#1E3A5F", lw=0.75)

        # 内嵌 P05–P95 须线 + Q25–Q75 箱体 + 中位数线 + 均值点
        ax.plot([pos, pos], [info["p05"], info["p95"]], color="#0F172A", lw=1.0, zorder=3)
        rect_w = 0.11
        ax.add_patch(
            plt.Rectangle(
                (pos - rect_w / 2, info["q25"]),
                rect_w,
                info["q75"] - info["q25"],
                facecolor="white",
                edgecolor="#0F172A",
                lw=1.0,
                zorder=4,
            )
        )
        ax.plot([pos - rect_w / 2, pos + rect_w / 2], [info["median"], info["median"]], color="#DC2626", lw=1.8, zorder=5)
        ax.scatter([pos], [info["mean"]], s=18, color="#0F172A", zorder=6)

        # 简洁标注各区间中位数（白底防竖线穿字）
        ax.text(
            pos, min(info["p95"] + 0.022, ymax - 0.02),
            f"中位 {info['median']:.3f}",
            ha="center", va="bottom", fontsize=7.8, color=INK, zorder=7,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.9),
        )

    ax.axhline(REF_SD_THRESHOLD, color="#B91C1C", lw=1.1, ls="--", alpha=0.85, zorder=2)
    ax.text(len(bins_cache) - 0.52, REF_SD_THRESHOLD + 0.008, r"$S_{ij}=0.20$", fontsize=8.0, color="#B91C1C", ha="right", va="bottom")

    xlabels = [
        f"{b['label']}\n({b['pct']:.1f}%, {b['count'] / 1e4:.1f}万对)" if b["count"] >= 1e4 else f"{b['label']}\n({b['pct']:.2f}%, {b['count']:,}对)"
        for b in bins_cache
    ]
    ax.set_xticks(positions)
    ax.set_xticklabels(xlabels, fontsize=8.6)
    ax.set_xlim(-0.55, len(bins_cache) - 0.45)
    ax.set_ylim(0.0, ymax)
    ax.set_xlabel(r"原始全样本绝对相关系数区间 $|R_{ij}|$", fontsize=10.5, labelpad=7)
    ax.set_ylabel(r"重采样相关系数标准差 $S_{ij}$", fontsize=10.5, labelpad=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID_COLOR, lw=0.6)
    ax.set_axisbelow(True)

    # 简洁图例说明内嵌元素
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], color="#DC2626", lw=1.8, label="中位数"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#0F172A", markersize=5, label="均值"),
        Line2D([0], [0], color="#0F172A", lw=1.0, label="须线: P05–P95；箱体: IQR"),
    ]
    ax.legend(handles=handles, loc="upper right", fontsize=8.1, frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.92)

    return save_all_formats(fig, fig_dir, "fig3_uncertainty_by_corr_bin")


def plot_fig4_alpha_sensitivity(alpha_df: pd.DataFrame, fig_dir: Path) -> list[str]:
    """图 4：不同惩罚系数 α 下平均边权、非零边比例及强关联边比例的变化。"""
    df = alpha_df.sort_values("alpha")
    alphas = df["alpha"].to_numpy(dtype=float)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4))
    fig.subplots_adjust(wspace=0.28)

    # (a) 平均与中位边权 + IQR
    ax1.fill_between(alphas, df["q25_weight"], df["q75_weight"], color="#93C5FD", alpha=0.35, label="IQR (Q25–Q75)")
    ax1.plot(alphas, df["mean_weight"], color="#1D4ED8", lw=2.1, marker="o", ms=5.5, label="平均边权")
    ax1.plot(alphas, df["median_weight"], color="#0F766E", lw=1.8, ls="--", marker="s", ms=4.8, label="中位边权")
    ax1.axvline(MAIN_ALPHA, color="#94A3B8", lw=1.0, ls=":")
    for a, mw in zip(alphas, df["mean_weight"]):
        ax1.annotate(
            f"{mw:.3f}", (a, mw), xytext=(0, 8), textcoords="offset points",
            ha="center", fontsize=7.6, color="#1E3A8A", zorder=7,
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.9),
        )
    ax1.set_xticks(alphas)
    ax1.set_xlim(-0.12, max(alphas) + 0.14)
    ax1.set_ylim(0.0, max(0.6, float(df["q75_weight"].max()) * 1.18))
    ax1.set_xlabel(r"惩罚系数 $\alpha$", fontsize=10.2, labelpad=6)
    ax1.set_ylabel(r"平均惩罚后边权 $\overline{W}_{ij}$", fontsize=10.2, labelpad=6)
    ax1.text(-0.12, 1.03, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold")
    ax1.spines[["top", "right"]].set_visible(False)
    ax1.grid(axis="y", color=GRID_COLOR, lw=0.6)
    ax1.set_axisbelow(True)
    ax1.legend(loc="upper right", fontsize=8.3)

    # (b) 非零边比例与强关联边比例
    series = [
        ("nonzero_pct", r"非零边 ($\overline{W}>0$)", "#1D4ED8", "o", "-"),
        ("ge_0.5_pct", r"强关联边 ($\overline{W}\geq 0.5$)", "#0F766E", "s", "-"),
        ("ge_0.7_pct", r"高强度边 ($\overline{W}\geq 0.7$)", "#D97706", "^", "--"),
        ("ge_0.8_pct", r"极强边 ($\overline{W}\geq 0.8$)", "#B91C1C", "D", ":"),
    ]
    for col, lbl, color, marker, ls in series:
        ax2.plot(alphas, df[col], color=color, lw=1.9, ls=ls, marker=marker, ms=5.0, label=lbl)
    ax2.axvline(MAIN_ALPHA, color="#94A3B8", lw=1.0, ls=":")
    for a, nz in zip(alphas, df["nonzero_pct"]):
        txt = f"{nz:.2f}%" if 99.9 < nz < 100.0 else f"{nz:.1f}%"
        ax2.annotate(
            txt, (a, nz), xytext=(0, 6), textcoords="offset points",
            ha="center", fontsize=7.4, color="#1E3A8A", zorder=7,
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.92),
        )
    ax2.set_xticks(alphas)
    ax2.set_xlim(-0.12, max(alphas) + 0.14)
    ax2.set_ylim(0.0, 108.0)
    ax2.set_xlabel(r"惩罚系数 $\alpha$", fontsize=10.2, labelpad=6)
    ax2.set_ylabel("占有效基因对比例 (%)", fontsize=10.2, labelpad=6)
    ax2.text(-0.12, 1.03, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold")
    ax2.spines[["top", "right"]].set_visible(False)
    ax2.grid(axis="y", color=GRID_COLOR, lw=0.6)
    ax2.set_axisbelow(True)
    ax2.legend(loc="center right", fontsize=8.0, bbox_to_anchor=(1.0, 0.56))

    return save_all_formats(fig, fig_dir, "fig4_alpha_sensitivity")


def generate_all_figures(raw_res: dict[str, Any], fig_dir: Path) -> list[str]:
    """生成实验一全部科研图件（PNG 300 DPI + SVG + PDF）。"""
    configure_style()
    saved: list[str] = []
    saved.extend(plot_fig1_suite(raw_res["top50"], fig_dir))
    saved.extend(plot_fig2_hexbin(raw_res, fig_dir))
    saved.extend(plot_fig3_uncertainty_by_bin(raw_res, fig_dir))
    saved.extend(plot_fig4_alpha_sensitivity(raw_res["tables"]["alpha_sensitivity"], fig_dir))
    return saved
