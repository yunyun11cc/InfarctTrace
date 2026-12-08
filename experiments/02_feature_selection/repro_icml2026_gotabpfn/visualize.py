"""从合并后的统计表绘制全方法（5 基线 + PR 2026 MEFS + ICML 2026 GOTabPFN）性能–稳定性权衡图与 Nogueira 稳定性对比图。"""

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
    """图 1：全方法性能–稳定性权衡散点图（双面板：Accuracy 与 AUROC，含评测 A 压缩分类参考线）。"""
    merged = perf_df.merge(stab_df, on=['Method', 'Method_Label', 'Source'], suffixes=('', '_stab'))
    eval_a = perf_df.loc[perf_df['Source'].eq('ICML2026_GOTabPFN_EvalA')].copy()
    n_folds_gotab = int(merged.loc[merged['Source'].eq('ICML2026_GOTabPFN_EvalB'), 'N_Folds'].iloc[0])

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 6.0))
    fig.subplots_adjust(left=0.07, right=0.97, top=0.80, bottom=0.14, wspace=0.26)
    fig.suptitle(
        f'全方法性能–稳定性权衡对比：5 基线 vs PR 2026 MEFS vs ICML 2026 GOTabPFN（Top-{TOP_K}，4×50 零泄露考场）',
        fontsize=13.0,
        fontweight='bold',
        color=INK,
        y=0.94,
    )
    fig.text(
        0.5,
        0.875,
        f'散点为 Top-{TOP_K} 原始基因筛选方法（GOTabPFN 反推 {n_folds_gotab} 折）；水平虚线为评测 A（GOTabPFN 压缩 Token 分类）性能参考',
        ha='center',
        fontsize=9.3,
        color=GRAY,
    )

    panels = [
        (axes[0], 'Accuracy_Mean', 'Accuracy_SD', 'A   Nogueira 稳定性 vs 测试折准确率', '测试折准确率（Accuracy，均值 ± SD）'),
        (axes[1], 'AUROC_Mean', 'AUROC_SD', 'B   Nogueira 稳定性 vs 测试折 AUROC', '测试折 AUROC（均值 ± SD）'),
    ]

    # 为两个面板分别设置无遮挡标签偏移（dx, dy, ha）
    label_layout = {
        'Accuracy_Mean': {
            'SVM_RFE': (-0.015, 0.018, 'center'),
            'LASSO': (-0.055, 0.014, 'right'),
            'Graph_EN': (0.048, 0.010, 'left'),
            'ElasticNet': (0.048, -0.014, 'left'),
            'PR2026_EFS_IA': (0.052, 0.014, 'left'),
            'RandomForest': (0.052, 0.002, 'left'),
            'PR2026_EFS_RA': (0.052, -0.009, 'left'),
            'PR2026_EFS_SA': (0.052, -0.020, 'left'),
            'GOTabPFN_Top8_Loading': (0.052, -0.032, 'left'),
            'GOTabPFN_Top8_Medoid': (0.052, -0.044, 'left'),
        },
        'AUROC_Mean': {
            'SVM_RFE': (-0.005, 0.022, 'center'),
            'Graph_EN': (0.048, 0.014, 'left'),
            'ElasticNet': (0.052, -0.004, 'left'),
            'LASSO': (0.048, -0.018, 'left'),
            'RandomForest': (0.052, 0.012, 'left'),
            'PR2026_EFS_IA': (0.052, 0.002, 'left'),
            'PR2026_EFS_RA': (0.052, -0.008, 'left'),
            'PR2026_EFS_SA': (0.052, -0.018, 'left'),
            'GOTabPFN_Top8_Loading': (0.052, -0.028, 'left'),
            'GOTabPFN_Top8_Medoid': (0.052, -0.038, 'left'),
        },
    }

    for ax, y_col, y_sd_col, title_str, ylabel_str in panels:
        ax.set_axisbelow(True)
        ax.grid(True, color=LIGHT, linewidth=0.75, alpha=0.85)

        ax.axvline(0.40, color='#B07D2B', linestyle='--', linewidth=1.0, alpha=0.8, zorder=1)
        ax.axvline(0.75, color='#1B7A43', linestyle=':', linewidth=1.0, alpha=0.8, zorder=1)

        # 绘制评测 A（GOTabPFN Token→TabPFN）的水平性能参考线
        tp_row = eval_a.loc[eval_a['Method'].eq('GOTabPFN_TabPFN')]
        if not tp_row.empty:
            y_ref = float(tp_row[y_col].iloc[0])
            ax.axhline(y_ref, color='#7B2CBF', linestyle='-.', linewidth=1.15, alpha=0.75, zorder=1)
            ax.text(
                0.76,
                y_ref + 0.0025,
                f'GOTabPFN Token→TabPFN ({y_ref:.3f})',
                fontsize=7.8,
                color='#7B2CBF',
                ha='right',
                va='bottom',
            )

        offsets = label_layout[y_col]
        for _, row in merged.iterrows():
            m = row['Method']
            label = ALL_METHOD_LABELS.get(m, row['Method_Label'])
            color = ALL_METHOD_COLORS.get(m, '#333333')
            src = row['Source']
            x = float(row['Nogueira_Stability'])
            x_lo = float(row['Nogueira_CI95_Low'])
            x_hi = float(row['Nogueira_CI95_High'])
            y = float(row[y_col])
            y_sd = float(row[y_sd_col])

            if src == 'ICML2026_GOTabPFN_EvalB':
                marker, ms = 'D', 90
            elif src == 'PR2026_MEFS':
                marker, ms = 's', 78
            else:
                marker, ms = 'o', 74

            ax.errorbar(
                x,
                y,
                xerr=[[max(0.0, x - x_lo)], [max(0.0, x_hi - x)]],
                yerr=y_sd,
                fmt='none',
                ecolor=color,
                elinewidth=1.05,
                capsize=2.4,
                alpha=0.50,
                zorder=2,
            )
            ax.scatter(
                x,
                y,
                s=ms,
                c=color,
                marker=marker,
                edgecolors='white',
                linewidths=1.1,
                zorder=4,
            )

            dx, dy, ha = offsets.get(m, (0.045, 0.0, 'left'))
            fw = 'bold' if src == 'ICML2026_GOTabPFN_EvalB' else 'normal'
            ax.annotate(
                label,
                xy=(x, y),
                xytext=(x + dx, y + dy),
                fontsize=7.8,
                fontweight=fw,
                color=color,
                ha=ha,
                va='center',
                arrowprops={'arrowstyle': '-', 'color': color, 'lw': 0.7, 'alpha': 0.65},
                zorder=5,
            )

        ax.set_xlim(-0.02, 0.78)
        ax.set_xlabel('Nogueira 稳定性指数 Φ（含 95% 置信区间）', fontsize=10.0)
        ax.set_ylabel(ylabel_str, fontsize=10.0)
        ax.set_title(title_str, fontsize=11.0, fontweight='bold', loc='left', pad=10)

    out_png = figures_dir / 'fig1_gotabpfn_tradeoff_comparison.png'
    out_pdf = figures_dir / 'fig1_gotabpfn_tradeoff_comparison.pdf'
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def _draw_stability_bar_figure(stab_df: pd.DataFrame, figures_dir: Path):
    """图 2：全方法 Nogueira 稳定性指数（95% CI）与跨折两两 Jaccard 对比横向柱状图。"""
    df = stab_df.sort_values('Nogueira_Stability', ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(df))

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.8), sharey=True)
    fig.subplots_adjust(left=0.22, right=0.96, top=0.80, bottom=0.14, wspace=0.16)
    fig.suptitle(
        f'全方法跨折特征选择稳定性对比：Nogueira 指数与两两 Jaccard（Top-{TOP_K}，4×50 零泄露考场）',
        fontsize=13.0,
        fontweight='bold',
        color=INK,
        y=0.94,
    )
    fig.text(
        0.5,
        0.875,
        '按 Nogueira 稳定性由高到低排序；虚线标示经验中等稳定门槛（0.40）',
        ha='center',
        fontsize=9.3,
        color=GRAY,
    )

    colors = [ALL_METHOD_COLORS.get(m, '#333333') for m in df['Method']]
    labels = [ALL_METHOD_LABELS.get(m, lbl) for m, lbl in zip(df['Method'], df['Method_Label'])]

    # 左图：Nogueira 稳定性 + 95% CI
    ax0 = axes[0]
    ax0.set_axisbelow(True)
    ax0.grid(True, axis='x', color=LIGHT, linewidth=0.75, alpha=0.85)
    ax0.axvline(0.40, color='#B07D2B', linestyle='--', linewidth=1.0, alpha=0.85)
    vals = df['Nogueira_Stability'].to_numpy(dtype=float)
    err_lo = np.maximum(0.0, vals - df['Nogueira_CI95_Low'].to_numpy(dtype=float))
    err_hi = np.maximum(0.0, df['Nogueira_CI95_High'].to_numpy(dtype=float) - vals)
    ax0.barh(y_pos, vals, color=colors, alpha=0.88, height=0.62, edgecolor='white', linewidth=0.8)
    ax0.errorbar(vals, y_pos, xerr=[err_lo, err_hi], fmt='none', ecolor=INK, elinewidth=1.1, capsize=2.8)
    for i, (v, hi) in enumerate(zip(vals, err_hi)):
        ax0.text(v + hi + 0.008, i, f'{v:.3f}', va='center', ha='left', fontsize=8.5, color=INK)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(labels, fontsize=9.2)
    ax0.set_xlim(0.0, max(0.46, float(np.max(vals + err_hi)) + 0.08))
    ax0.set_xlabel('Nogueira 稳定性指数 Φ（95% CI）', fontsize=10.0)
    ax0.set_title('A   Nogueira 稳定性指数（越高越稳）', fontsize=11.0, fontweight='bold', loc='left', pad=10)

    # 右图：Pairwise Jaccard + SD
    ax1 = axes[1]
    ax1.set_axisbelow(True)
    ax1.grid(True, axis='x', color=LIGHT, linewidth=0.75, alpha=0.85)
    j_vals = df['Pairwise_Jaccard_Mean'].to_numpy(dtype=float)
    j_sd = df['Pairwise_Jaccard_SD'].to_numpy(dtype=float)
    ax1.barh(y_pos, j_vals, color=colors, alpha=0.78, height=0.62, edgecolor='white', linewidth=0.8)
    ax1.errorbar(
        j_vals,
        y_pos,
        xerr=[np.minimum(j_vals, j_sd), j_sd],
        fmt='none',
        ecolor=INK,
        elinewidth=1.0,
        capsize=2.5,
        alpha=0.75,
    )
    for i, (v, s) in enumerate(zip(j_vals, j_sd)):
        ax1.text(v + s + 0.008, i, f'{v:.3f}', va='center', ha='left', fontsize=8.5, color=INK)
    ax1.set_xlim(0.0, max(0.45, float(np.max(j_vals + j_sd)) + 0.08))
    ax1.set_xlabel('跨折两两 Jaccard 指数（均值 ± SD）', fontsize=10.0)
    ax1.set_title('B   跨折两两 Jaccard 重合度', fontsize=11.0, fontweight='bold', loc='left', pad=10)

    out_png = figures_dir / 'fig2_gotabpfn_stability_comparison.png'
    out_pdf = figures_dir / 'fig2_gotabpfn_stability_comparison.pdf'
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def render_all_figures(output_dir: Path):
    """读取合并后的对比统计表并渲染全套科研对比图（PNG + PDF）。"""
    _configure_plot_style()
    tables_dir = output_dir / 'tables'
    figures_dir = output_dir / 'figures'
    figures_dir.mkdir(parents=True, exist_ok=True)

    perf_df = pd.read_csv(tables_dir / 'comparison_performance.tsv', sep='\t')
    stab_df = pd.read_csv(tables_dir / 'comparison_stability.tsv', sep='\t')

    _draw_tradeoff_figure(perf_df, stab_df, figures_dir)
    _draw_stability_bar_figure(stab_df, figures_dir)
