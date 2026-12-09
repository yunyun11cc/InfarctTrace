"""8 模型分类性能对比图与跨模型 Top 基因入选概率热图（科研论文规范，无顶部总标题）。"""

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from .config import ALL_8_METHODS, METHOD_COLORS, METHOD_LABELS, METHOD_SHORT_LABELS


def _configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            'font.family': 'sans-serif',
            'font.sans-serif': ['Arial', 'DejaVu Sans', 'Helvetica'],
            'axes.edgecolor': '#2B2D42',
            'axes.linewidth': 0.9,
            'xtick.color': '#2B2D42',
            'ytick.color': '#2B2D42',
            'text.color': '#1D1E2C',
            'pdf.fonttype': 42,
            'ps.fonttype': 42,
        }
    )


def plot_performance_comparison(perf_df: pd.DataFrame, out_dir: Path, *, cv_label: str = '4×50 CV') -> None:
    """绘制 8 种模型在统一外层 L2 逻辑回归下的 4 项分类指标对比图（2×2 面板，无 suptitle）。"""
    _configure_matplotlib()
    df = perf_df.set_index('Method').loc[list(ALL_8_METHODS)].reset_index()

    metric_specs = [
        ('Accuracy', 'Accuracy_Mean', 'Accuracy_SD', 'A'),
        ('AUROC', 'AUROC_Mean', 'AUROC_SD', 'B'),
        ('AUPRC', 'AUPRC_Mean', 'AUPRC_SD', 'C'),
        ('Macro-F1', 'Macro_F1_Mean', 'Macro_F1_SD', 'D'),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.0), sharey=True)
    y_pos = np.arange(len(df))
    labels = [METHOD_LABELS[m] for m in df['Method']]
    colors = [METHOD_COLORS[m] for m in df['Method']]

    for ax, (xlabel, mean_col, sd_col, panel_tag) in zip(axes.flat, metric_specs):
        means = df[mean_col].to_numpy(dtype=float)
        sds = df[sd_col].to_numpy(dtype=float)
        # 自适应左边界，避免低分模型被截断
        raw_min = float(np.min(means - sds))
        xmin = max(0.0, np.floor((raw_min - 0.03) * 20.0) / 20.0)
        xmax = 1.0 + (1.0 - xmin) * 0.34
        err_low = sds
        err_high = np.minimum(sds, np.maximum(1.0 - means, 0.0))

        bars = ax.barh(
            y_pos,
            means,
            height=0.62,
            color=colors,
            alpha=0.90,
            edgecolor='#1D1E2C',
            linewidth=0.65,
            zorder=3,
        )
        ax.errorbar(
            means,
            y_pos,
            xerr=[err_low, err_high],
            fmt='none',
            ecolor='#1D1E2C',
            elinewidth=1.05,
            capsize=3.0,
            capthick=0.95,
            zorder=4,
        )

        ag_idx = len(df) - 1
        bars[ag_idx].set_linewidth(1.35)

        for i, (m_val, s_val) in enumerate(zip(means, sds)):
            text_x = m_val + err_high[i] + (xmax - xmin) * 0.016
            ax.text(
                text_x,
                y_pos[i],
                f'{m_val:.3f} ± {s_val:.3f}',
                va='center',
                ha='left',
                fontsize=8.2,
                color='#1D1E2C',
                fontweight='bold' if i == ag_idx else 'normal',
            )

        ax.set_xlim(xmin, xmax)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=9.5)
        ax.set_xlabel(f'{xlabel} (Mean ± SD, {cv_label})', fontsize=10.0, fontweight='bold')
        ax.grid(axis='x', linestyle='--', alpha=0.35, color='#8D99AE', zorder=0)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.text(
            -0.02 if panel_tag in ('B', 'D') else -0.26,
            1.04,
            panel_tag,
            transform=ax.transAxes,
            fontsize=12.5,
            fontweight='bold',
            va='bottom',
            ha='left',
        )

    axes[0, 0].invert_yaxis()
    fig.tight_layout(pad=1.35, w_pad=1.6, h_pad=1.4)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / 'fig01_8models_performance_comparison.png', dpi=300, bbox_inches='tight')
    fig.savefig(out_dir / 'fig01_8models_performance_comparison.pdf', bbox_inches='tight')
    plt.close(fig)


def plot_consensus_gene_heatmap(
    consensus_df: pd.DataFrame,
    top8_df: pd.DataFrame,
    out_dir: Path,
    *,
    top_n_genes: int = 15,
) -> None:
    """绘制跨模型 Top 基因跨折入选概率热图（无顶部总标题，标注 Top-8 入选框与共识模型数）。"""
    _configure_matplotlib()
    sub = consensus_df.head(top_n_genes).copy().reset_index(drop=True)
    prob_cols = [f'Prob_{m}' for m in ALL_8_METHODS]
    mat = sub[prob_cols].to_numpy(dtype=float)

    # 构建 (method, gene_id) 是否进入单模型 Top-8 的查询集合
    top8_pairs = set(zip(top8_df['Method'], top8_df['Gene_ID']))

    n_rows, n_cols = mat.shape
    fig, (ax_hm, ax_bar) = plt.subplots(
        1,
        2,
        figsize=(11.8, max(5.6, 0.42 * n_rows + 1.4)),
        gridspec_kw={'width_ratios': [4.3, 1.35], 'wspace': 0.08},
    )

    im = ax_hm.imshow(mat, cmap='YlGnBu', aspect='auto', vmin=0.0, vmax=1.0)

    # 单元格数值与 Top-8 边框标注
    for r in range(n_rows):
        gid = sub.loc[r, 'Gene_ID']
        for c, method in enumerate(ALL_8_METHODS):
            val = mat[r, c]
            in_top8 = (method, gid) in top8_pairs
            txt_color = '#FFFFFF' if val >= 0.52 else '#1D1E2C'
            label_str = f'{val:.2f}' if val > 0 else '0'
            ax_hm.text(
                c,
                r,
                label_str,
                ha='center',
                va='center',
                fontsize=8.3,
                color=txt_color,
                fontweight='bold' if in_top8 else 'normal',
            )
            if in_top8:
                rect = Rectangle(
                    (c - 0.47, r - 0.47),
                    0.94,
                    0.94,
                    fill=False,
                    edgecolor='#C0392B',
                    linewidth=1.35,
                    zorder=5,
                )
                ax_hm.add_patch(rect)

    ax_hm.set_xticks(np.arange(n_cols))
    ax_hm.set_xticklabels(
        [METHOD_SHORT_LABELS[m] for m in ALL_8_METHODS],
        fontsize=9.5,
        rotation=24,
        ha='right',
    )
    ax_hm.set_yticks(np.arange(n_rows))
    ax_hm.set_yticklabels(sub['Gene_Symbol'].tolist(), fontsize=9.8, fontweight='bold')
    ax_hm.set_xlabel('Feature Selection Method (Red box = Model Top-8)', fontsize=9.8, fontweight='bold')
    ax_hm.set_ylabel('Consensus Candidate Genes', fontsize=10.0, fontweight='bold')
    ax_hm.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax_hm.grid(which='minor', color='#FFFFFF', linestyle='-', linewidth=0.9)
    ax_hm.tick_params(which='minor', bottom=False, left=False)

    # 颜色条放在热图左侧或底部更紧凑；此处放在热图下方避免与右侧共识条冲突
    cbar = fig.colorbar(im, ax=ax_hm, orientation='horizontal', fraction=0.055, pad=0.18, aspect=35)
    cbar.set_label(r'Cross-Fold Selection Probability ($\hat{\pi}_j = \mathrm{count}_j / M$)', fontsize=9.2)
    cbar.ax.tick_params(labelsize=8.5)

    # 右侧子图：进入单模型 Top-8 的共识模型数 (0-8) 与 8 模型平均入选概率
    y_pos = np.arange(n_rows)
    n_models = sub['N_Models_In_Top8'].to_numpy(dtype=float)
    mean_probs = sub['Mean_Selection_Prob'].to_numpy(dtype=float)

    ax_bar.barh(
        y_pos,
        n_models,
        height=0.62,
        color='#2A6F97',
        alpha=0.88,
        edgecolor='#1D1E2C',
        linewidth=0.6,
        zorder=3,
    )
    for r in range(n_rows):
        ax_bar.text(
            n_models[r] + 0.18,
            y_pos[r],
            f'{int(n_models[r])}/8 ({mean_probs[r]:.2f})',
            va='center',
            ha='left',
            fontsize=8.2,
            color='#1D1E2C',
        )

    ax_bar.set_ylim(n_rows - 0.5, -0.5)
    ax_bar.set_xlim(0, 11.2)
    ax_bar.set_xticks([0, 2, 4, 6, 8])
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels([])
    ax_bar.tick_params(axis='y', length=0)
    ax_bar.set_xlabel('Top-8 Count (Mean $\\hat{\\pi}_j$)', fontsize=9.4, fontweight='bold')
    ax_bar.grid(axis='x', linestyle='--', alpha=0.35, color='#8D99AE', zorder=0)
    ax_bar.spines['top'].set_visible(False)
    ax_bar.spines['right'].set_visible(False)

    # 面板标识 A / B
    ax_hm.text(-0.14, 1.02, 'A', transform=ax_hm.transAxes, fontsize=12.5, fontweight='bold', va='bottom', ha='left')
    ax_bar.text(-0.04, 1.02, 'B', transform=ax_bar.transAxes, fontsize=12.5, fontweight='bold', va='bottom', ha='left')

    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / 'fig02_8models_consensus_gene_heatmap.png', dpi=300, bbox_inches='tight')
    fig.savefig(out_dir / 'fig02_8models_consensus_gene_heatmap.pdf', bbox_inches='tight')
    plt.close(fig)


def generate_all_figures(output_dir: Path, *, cv_label: str = '4×50 CV') -> None:
    """从已保存的统计表独立生成全部科研图表（PNG + PDF）。"""
    tables_dir = output_dir / 'tables'
    figures_dir = output_dir / 'figures'
    perf_df = pd.read_csv(tables_dir / 'comparison_8models_performance.tsv', sep='\t')
    top8_df = pd.read_csv(tables_dir / 'final_genes_per_model_top8.tsv', sep='\t')
    consensus_df = pd.read_csv(tables_dir / 'final_genes_8models_consensus.tsv', sep='\t')

    plot_performance_comparison(perf_df, figures_dir, cv_label=cv_label)
    plot_consensus_gene_heatmap(consensus_df, top8_df, figures_dir, top_n_genes=15)
    print(f'Figures saved to {figures_dir}', flush=True)
