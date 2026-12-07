"""从合并后的统计表绘制 PR 2026 MEFS 与 5 大基线的性能–稳定性权衡图及 Nogueira 稳定性 CI 对比图。"""

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import ALL_METHOD_COLORS, ALL_METHOD_LABELS, TOP_K


INK = '#192D3B'
GRAY = '#62717D'
LIGHT = '#DFE5EA'
CHINESE_FONTS = ('Noto Sans CJK SC', 'PingFang SC', 'Microsoft YaHei', 'Source Han Sans SC', 'SimHei')


def _configure_plot_style():
    available = {f.name for f in font_manager.fontManager.ttflist}
    cn_font = next((name for name in CHINESE_FONTS if name in available), 'DejaVu Sans')
    matplotlib.rcParams.update(
        {
            'font.family': ['Arial', cn_font, 'DejaVu Sans'],
            'font.size': 9.5,
            'axes.unicode_minus': False,
            'text.color': INK,
            'axes.labelcolor': INK,
            'axes.edgecolor': '#8C9BA5',
            'axes.linewidth': 0.85,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'xtick.color': INK,
            'ytick.color': INK,
            'figure.facecolor': 'white',
            'savefig.facecolor': 'white',
        }
    )


def _draw_tradeoff_figure(perf_df: pd.DataFrame, stab_df: pd.DataFrame, figures_dir: Path):
    """图 1：PR 2026 MEFS（3 变体）vs 5 大基线的性能–稳定性权衡散点图（双面板：Accuracy 与 AUROC）。"""
    merged = perf_df.merge(stab_df, on=['Method', 'Method_Label', 'Source'], suffixes=('', '_stab'))
    n_folds_mefs = int(merged.loc[merged['Source'].eq('PR2026_MEFS'), 'N_Folds'].iloc[0])

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6))
    fig.subplots_adjust(left=0.075, right=0.97, top=0.80, bottom=0.14, wspace=0.25)
    fig.suptitle(
        f'PR 2026 MEFS 与 5 种基线特征选择器：性能–稳定性权衡对比（Top-{TOP_K}，4×50 零泄露考场）',
        fontsize=13.5,
        fontweight='bold',
        color=INK,
        y=0.94,
    )
    fig.text(
        0.5,
        0.875,
        f'基线结果来自 benchmark_4x50（200 折），PR 2026 MEFS（{n_folds_mefs} 折）采用完全一致的折内预处理与下游 L2 逻辑回归',
        ha='center',
        fontsize=9.5,
        color=GRAY,
    )

    panels = [
        (axes[0], 'Accuracy_Mean', 'Accuracy_SD', 'A   Nogueira 稳定性 vs 测试折准确率', '测试折准确率（Accuracy，均值 ± SD）'),
        (axes[1], 'AUROC_Mean', 'AUROC_SD', 'B   Nogueira 稳定性 vs 测试折 AUROC', '测试折 AUROC（均值 ± SD）'),
    ]

    # 为两个面板分别设置无遮挡标签坐标（带引线）
    label_offsets = {
        'Accuracy_Mean': {
            'RandomForest': (0.045, 0.018),
            'PR2026_EFS_IA': (0.055, 0.004),
            'PR2026_EFS_RA': (0.055, -0.011),
            'PR2026_EFS_SA': (0.055, -0.025),
            'SVM_RFE': (-0.015, 0.018),
            'LASSO': (-0.055, 0.022),
            'Graph_EN': (0.045, 0.010),
            'ElasticNet': (0.045, -0.018),
        },
        'AUROC_Mean': {
            'RandomForest': (0.050, 0.012),
            'PR2026_EFS_IA': (0.055, 0.002),
            'PR2026_EFS_RA': (0.055, -0.010),
            'PR2026_EFS_SA': (0.055, -0.022),
            'SVM_RFE': (-0.045, 0.012),
            'LASSO': (-0.065, -0.016),
            'Graph_EN': (0.048, 0.010),
            'ElasticNet': (0.048, -0.012),
        },
    }

    for ax, y_col, y_sd_col, title_str, ylabel_str in panels:
        ax.set_axisbelow(True)
        ax.grid(True, color=LIGHT, linewidth=0.75, alpha=0.85)

        # Nogueira 经验参考线（0.40 中等门槛，0.75 强稳定门槛）
        ax.axvline(0.40, color='#B07D2B', linestyle='--', linewidth=1.1, alpha=0.85, zorder=1)
        ax.axvline(0.75, color='#1B7A43', linestyle=':', linewidth=1.1, alpha=0.85, zorder=1)

        offsets = label_offsets[y_col]
        for _, row in merged.iterrows():
            m = row['Method']
            label = ALL_METHOD_LABELS.get(m, row['Method_Label'])
            color = ALL_METHOD_COLORS.get(m, '#333333')
            is_mefs = row['Source'] == 'PR2026_MEFS'
            x = float(row['Nogueira_Stability'])
            x_lo = float(row['Nogueira_CI95_Low'])
            x_hi = float(row['Nogueira_CI95_High'])
            y = float(row[y_col])
            y_sd = float(row[y_sd_col])

            ax.errorbar(
                x,
                y,
                xerr=[[max(0.0, x - x_lo)], [max(0.0, x_hi - x)]],
                yerr=y_sd,
                fmt='none',
                ecolor=color,
                elinewidth=1.1,
                capsize=2.5,
                alpha=0.45,
                zorder=2,
            )
            marker = 'D' if is_mefs else 'o'
            size = 90 if is_mefs else 70
            ax.scatter(
                [x],
                [y],
                s=size,
                marker=marker,
                color=color,
                edgecolors=INK,
                linewidths=1.0 if is_mefs else 0.7,
                zorder=4,
            )

            dx, dy = offsets.get(m, (0.02, 0.005))
            ax.annotate(
                label,
                xy=(x, y),
                xytext=(x + dx, y + dy),
                fontsize=8.3,
                fontweight='bold' if is_mefs else 'normal',
                color=color if is_mefs else INK,
                arrowprops={'arrowstyle': '-', 'color': '#8C9BA5', 'lw': 0.7, 'shrinkA': 2, 'shrinkB': 4},
                zorder=5,
            )

        y_min = max(0.50, float((merged[y_col] - merged[y_sd_col]).min()) - 0.04)
        y_max = min(1.03, float((merged[y_col] + merged[y_sd_col]).max()) + 0.03)
        ax.set_xlim(-0.02, 0.85)
        ax.set_ylim(y_min, y_max)
        ax.text(0.405, y_min + 0.012, 'Φ = 0.40\n(中等)', fontsize=8, color='#B07D2B')
        ax.text(0.755, y_min + 0.012, 'Φ = 0.75\n(强稳定)', fontsize=8, color='#1B7A43')
        ax.set_title(title_str, loc='left', fontsize=11, fontweight='bold', pad=10)
        ax.set_xlabel('Nogueira 稳定性指数 Φ（误差棒为 95% CI）')
        ax.set_ylabel(ylabel_str)

    for ext in ('png', 'pdf'):
        fig.savefig(figures_dir / f'fig01_performance_stability_tradeoff.{ext}', dpi=300)
    plt.close(fig)


def _fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return 'N/A'
    if p < 1e-4:
        return f'p={p:.1e}'
    return f'p={p:.4f}'


def _draw_nogueira_ci_figure(stab_df: pd.DataFrame, figures_dir: Path):
    """图 2：Nogueira 稳定性置信区间（森林图）与两两 Jaccard / 零重合折对占比对比图。"""
    df = stab_df.sort_values('Nogueira_Stability', ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(df))
    labels = [ALL_METHOD_LABELS.get(m, l) for m, l in zip(df['Method'], df['Method_Label'])]
    colors = [ALL_METHOD_COLORS.get(m, '#333333') for m in df['Method']]

    fig, (ax_nog, ax_jac) = plt.subplots(1, 2, figsize=(13.8, 5.4), sharey=True)
    fig.subplots_adjust(left=0.13, right=0.96, top=0.80, bottom=0.14, wspace=0.22)
    fig.suptitle(
        f'跨折特征选择稳定性定量对比：Nogueira 指数（95% CI）与两两 Jaccard 重合度（Top-{TOP_K}）',
        fontsize=13.5,
        fontweight='bold',
        color=INK,
        y=0.94,
    )
    fig.text(
        0.5,
        0.875,
        '按 Nogueira 稳定性降序排列；右侧标注相对于 Graph-EN 的双侧渐近 Z 检验 P 值（菱形为 PR 2026 MEFS 变体）',
        ha='center',
        fontsize=9.3,
        color=GRAY,
    )

    # 面板 A：Nogueira 稳定性与 95% CI
    ax_nog.set_axisbelow(True)
    ax_nog.grid(axis='x', color=LIGHT, linewidth=0.75, alpha=0.85)
    ax_nog.axvline(0.40, color='#B07D2B', linestyle='--', linewidth=1.1, alpha=0.85)
    ax_nog.axvline(0.75, color='#1B7A43', linestyle=':', linewidth=1.1, alpha=0.85)

    for idx, row in df.iterrows():
        phi = float(row['Nogueira_Stability'])
        lo = float(row['Nogueira_CI95_Low'])
        hi = float(row['Nogueira_CI95_High'])
        is_mefs = row['Source'] == 'PR2026_MEFS'
        color = colors[idx]
        ax_nog.plot([lo, hi], [idx, idx], color=color, linewidth=2.4, zorder=2)
        ax_nog.scatter(
            [phi],
            [idx],
            s=85 if is_mefs else 65,
            marker='D' if is_mefs else 'o',
            color=color,
            edgecolors=INK,
            linewidths=0.9,
            zorder=4,
        )
        p_txt = ' (ref)' if row['Method'] == 'Graph_EN' else f" ({_fmt_p(float(row['Nogueira_P_vs_Graph_EN']))})"
        ax_nog.text(
            hi + 0.015,
            idx,
            f'{phi:.3f} [{lo:.3f}, {hi:.3f}]{p_txt}',
            va='center',
            fontsize=8.2,
            fontweight='bold' if is_mefs else 'normal',
            color=color if is_mefs else INK,
        )

    ax_nog.set_yticks(y_pos)
    ax_nog.set_yticklabels(labels, fontsize=9.5)
    ax_nog.set_xlim(-0.02, 0.92)
    ax_nog.set_xlabel('Nogueira 稳定性指数 Φ（95% CI）')
    ax_nog.set_title('A   Nogueira 稳定性及 vs Graph-EN 显著性', loc='left', fontsize=11, fontweight='bold', pad=10)

    # 面板 B：两两 Jaccard 均值 ± SD + 累计不重复特征数标注
    ax_jac.set_axisbelow(True)
    ax_jac.grid(axis='x', color=LIGHT, linewidth=0.75, alpha=0.85)
    jac_means = df['Pairwise_Jaccard_Mean'].to_numpy(dtype=float)
    jac_sds = df['Pairwise_Jaccard_SD'].to_numpy(dtype=float)
    bars = ax_jac.barh(y_pos, jac_means, height=0.56, color=colors, alpha=0.78, edgecolor=INK, linewidth=0.7)
    ax_jac.errorbar(
        jac_means,
        y_pos,
        xerr=jac_sds,
        fmt='none',
        ecolor=INK,
        elinewidth=1.0,
        capsize=2.5,
        zorder=3,
    )
    for idx, (bar, row) in enumerate(zip(bars, df.itertuples(index=False))):
        x_end = float(row.Pairwise_Jaccard_Mean) + float(row.Pairwise_Jaccard_SD)
        ax_jac.text(
            x_end + 0.012,
            idx,
            f'{row.Pairwise_Jaccard_Mean:.3f} | 零重合 {row.Zero_Overlap_Pair_Ratio*100:.1f}% | 累计 {int(row.Distinct_Selected_Features)} 基因',
            va='center',
            fontsize=8.0,
            color=INK,
        )

    ax_jac.set_xlim(0.0, max(0.65, float((jac_means + jac_sds).max()) + 0.32))
    ax_jac.set_xlabel('两两 Jaccard 重合度（均值 ± SD）')
    ax_jac.set_title('B   两两 Jaccard 重合度与零重合折对占比', loc='left', fontsize=11, fontweight='bold', pad=10)

    for ext in ('png', 'pdf'):
        fig.savefig(figures_dir / f'fig02_nogueira_stability_comparison.{ext}', dpi=300)
    plt.close(fig)


def render_all_figures(output_dir: Path):
    """从已保存的 comparison_performance.tsv 与 comparison_stability.tsv 绘制全部对比图件。"""
    _configure_plot_style()
    tables_dir = output_dir / 'tables'
    figures_dir = output_dir / 'figures'
    figures_dir.mkdir(parents=True, exist_ok=True)

    perf_df = pd.read_csv(tables_dir / 'comparison_performance.tsv', sep='\t')
    stab_df = pd.read_csv(tables_dir / 'comparison_stability.tsv', sep='\t')

    _draw_tradeoff_figure(perf_df, stab_df, figures_dir)
    _draw_nogueira_ci_figure(stab_df, figures_dir)
    print(f'Figures rendered -> {figures_dir}', flush=True)
