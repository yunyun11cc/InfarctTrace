"""从已保存的统计表绘制 5 种特征选择器的 4×50 CV 分类性能与跨折稳定性对比图。"""

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import METHOD_COLORS, METHOD_LABELS, METHODS, TOP_K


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
            'font.size': 9,
            'axes.unicode_minus': False,
            'text.color': INK,
            'axes.labelcolor': INK,
            'axes.edgecolor': '#8C9BA5',
            'axes.linewidth': 0.8,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'xtick.color': INK,
            'ytick.color': INK,
            'figure.facecolor': 'white',
            'savefig.facecolor': 'white',
        }
    )


def _style_axis(ax, grid_axis='x'):
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, color=LIGHT, linewidth=0.7, alpha=0.85)


def _draw_performance_figure(fold_df: pd.DataFrame, perf_df: pd.DataFrame, figures_dir: Path):
    """图 1：5 种特征选择器在 4×50 重复分层 CV 下的分类性能对比（AUROC/准确率分布 + 四指标汇总）。"""
    n_splits = int(perf_df['N_Folds'].iloc[0])
    labels = [METHOD_LABELS[m] for m in METHODS]
    colors = [METHOD_COLORS[m] for m in METHODS]
    y_pos = np.arange(len(METHODS))

    fig = plt.figure(figsize=(14.2, 5.9))
    fig.text(
        0.045,
        0.94,
        f'5 种主流特征选择器无泄露基准对比：分类性能评估（{n_splits} 折，严格 Top-{TOP_K} + 统一下游 L2 逻辑回归）',
        fontsize=14.2,
        fontweight='bold',
        color=INK,
    )
    grid = fig.add_gridspec(1, 3, left=0.085, right=0.975, top=0.77, bottom=0.15, wspace=0.36)
    ax_auc = fig.add_subplot(grid[0, 0])
    ax_acc = fig.add_subplot(grid[0, 1])
    ax_bar = fig.add_subplot(grid[0, 2])

    rng = np.random.default_rng(252027)

    for ax, col, title_str, xlabel_str in [
        (ax_auc, 'AUROC', f'A   测试折 AUROC 分布（{n_splits} 折）', '单折测试集 AUROC'),
        (ax_acc, 'Accuracy', f'B   测试折准确率分布（{n_splits} 折）', '单折测试集准确率（Accuracy）'),
    ]:
        groups = [fold_df.loc[fold_df['Method'].eq(m), col].to_numpy() for m in METHODS]
        violins = ax.violinplot(
            groups,
            positions=y_pos,
            orientation='horizontal',
            widths=0.60,
            showextrema=False,
        )
        for body, color in zip(violins['bodies'], colors):
            body.set_facecolor(color)
            body.set_edgecolor(color)
            body.set_alpha(0.25)
            body.set_linewidth(0.8)

        boxes = ax.boxplot(
            groups,
            positions=y_pos,
            orientation='horizontal',
            widths=0.22,
            patch_artist=True,
            showfliers=False,
            manage_ticks=False,
            medianprops={'color': INK, 'linewidth': 1.4},
            whiskerprops={'color': INK, 'linewidth': 0.9},
            capprops={'color': INK, 'linewidth': 0.9},
            zorder=3,
        )
        for pos, vals, box, color in zip(y_pos, groups, boxes['boxes'], colors):
            box.set(facecolor=color, edgecolor=INK, alpha=0.68, linewidth=0.8)
            jitter = rng.uniform(-0.14, 0.14, size=vals.size)
            ax.scatter(
                vals,
                np.full_like(vals, pos, dtype=float) + jitter,
                s=8,
                color=color,
                alpha=0.20,
                edgecolors='none',
                zorder=2,
            )
            mean_v = float(np.mean(vals))
            sd_v = float(np.std(vals, ddof=1))
            ax.scatter([mean_v], [pos], marker='D', s=24, color='white', edgecolors=INK, linewidths=1.0, zorder=5)
            ax.text(
                1.02,
                pos,
                f'{mean_v:.3f}±{sd_v:.3f}',
                transform=ax.get_yaxis_transform(),
                va='center',
                ha='left',
                fontsize=8.0,
                fontweight='medium',
                color=color,
            )

        ax.set_yticks(y_pos, labels if ax is ax_auc else [''] * len(labels))
        ax.set_ylim(len(METHODS) - 0.45, -0.55)
        min_val = min(0.35, float(fold_df[col].min()) - 0.05)
        ax.set_xlim(max(0.0, min_val), 1.05)
        ax.set_xlabel(xlabel_str)
        ax.set_title(title_str, loc='left', fontsize=10.8, fontweight='bold', pad=22)
        _style_axis(ax, 'x')

    # Panel C: 四项指标均值 ± SE 分组条形对比（与左侧两图严格同行对齐，不重复显示纵轴文字以避免重叠）
    perf_indexed = perf_df.set_index('Method').loc[list(METHODS)]
    metric_specs = [
        ('AUROC', 'AUROC', '#1F5C7E'),
        ('AUPRC', 'AUPRC', '#3A86A8'),
        ('Accuracy', 'Accuracy', '#6C8EAD'),
        ('Macro_F1', 'Macro-F1', '#95A8B8'),
    ]
    bar_h = 0.18
    for idx, (m_prefix, m_label, m_color) in enumerate(metric_specs):
        offset = (idx - 1.5) * bar_h
        means = perf_indexed[f'{m_prefix}_Mean'].to_numpy()
        ses = perf_indexed[f'{m_prefix}_SD'].to_numpy() / np.sqrt(n_splits)
        ax_bar.barh(
            y_pos + offset,
            means,
            xerr=ses,
            height=bar_h * 0.88,
            color=m_color,
            edgecolor='none',
            error_kw={'ecolor': INK, 'elinewidth': 0.8, 'capsize': 1.8},
            label=m_label,
        )

    ax_bar.set_yticks(y_pos, [''] * len(labels))
    ax_bar.set_ylim(len(METHODS) - 0.45, -0.55)
    ax_bar.set_xlim(0.50, 1.05)
    ax_bar.set_xlabel('跨折均值 ± 标准误（Mean ± SE）')
    ax_bar.set_title('C   四项核心分类指标综合对比', loc='left', fontsize=10.8, fontweight='bold', pad=22)
    ax_bar.legend(
        bbox_to_anchor=(0.0, 1.01),
        loc='lower left',
        ncol=4,
        frameon=False,
        fontsize=7.8,
        handlelength=1.2,
        columnspacing=0.9,
    )
    _style_axis(ax_bar, 'x')

    fig.text(
        0.045,
        0.04,
        '注：每折严格仅在训练集内执行 log2(CPM+1) 过滤、Top-3,907 高变初筛、相对 D0_train 均值中心化与缩放及 Top-8 筛选；白色菱形标示均值。',
        fontsize=8.2,
        color=GRAY,
    )
    fig.savefig(figures_dir / '01_cv_4x50_performance.png', dpi=260)
    plt.close(fig)


def _draw_stability_figure(stab_df: pd.DataFrame, jaccard_df: pd.DataFrame, figures_dir: Path):
    """图 2：跨折 Top-8 特征子集稳定性诊断（Nogueira 指数 + 两两 Jaccard 分布 + 名单换血膨胀度）。"""
    stab_indexed = stab_df.set_index('Method').loc[list(METHODS)]
    n_splits = int(stab_indexed['M_Folds'].iloc[0])
    n_pairs = len(jaccard_df)
    labels = [METHOD_LABELS[m] for m in METHODS]
    colors = [METHOD_COLORS[m] for m in METHODS]
    y_pos = np.arange(len(METHODS))

    fig = plt.figure(figsize=(14.4, 6.0))
    fig.text(
        0.045,
        0.94,
        f'原始高维小样本矩阵下特征选择器的跨折稳定性痛点诊断（{n_splits} 折，Top-{TOP_K} 子集）',
        fontsize=14.2,
        fontweight='bold',
        color=INK,
    )
    grid = fig.add_gridspec(1, 3, left=0.085, right=0.975, top=0.76, bottom=0.15, wspace=0.38)
    ax_nog = fig.add_subplot(grid[0, 0])
    ax_jac = fig.add_subplot(grid[0, 1])
    ax_div = fig.add_subplot(grid[0, 2])

    # Panel A: Nogueira 稳定性指数 + 95% CI
    ax_nog.axvspan(0.0, 0.40, color='#F9E6E4', alpha=0.45, zorder=0, label='低稳定 (<0.40)')
    ax_nog.axvspan(0.40, 0.75, color='#FDF3DF', alpha=0.45, zorder=0, label='中稳定 (0.40–0.75)')
    ax_nog.axvspan(0.75, 1.00, color='#E3F3EE', alpha=0.45, zorder=0, label='高稳定 (>0.75)')

    phi = stab_indexed['Nogueira_Stability'].to_numpy()
    ci_lo = stab_indexed['Nogueira_CI95_Low'].to_numpy()
    ci_hi = stab_indexed['Nogueira_CI95_High'].to_numpy()
    xerr = np.vstack([np.maximum(phi - ci_lo, 0.0), np.maximum(ci_hi - phi, 0.0)])

    bars = ax_nog.barh(y_pos, phi, height=0.46, color=colors, alpha=0.82, edgecolor=INK, linewidth=0.7, zorder=3)
    ax_nog.errorbar(
        phi,
        y_pos,
        xerr=xerr,
        fmt='none',
        ecolor=INK,
        elinewidth=1.2,
        capsize=3.5,
        zorder=4,
    )
    for bar, p_val, lo_v, hi_v in zip(bars, phi, ci_lo, ci_hi):
        ax_nog.text(
            max(hi_v, p_val) + 0.02,
            bar.get_y() + bar.get_height() / 2,
            f'{p_val:.3f} [{lo_v:.3f}, {hi_v:.3f}]',
            va='center',
            ha='left',
            fontsize=7.8,
            color=INK,
        )

    ax_nog.set_yticks(y_pos, labels)
    ax_nog.set_ylim(len(METHODS) - 0.45, -0.55)
    ax_nog.set_xlim(0.0, max(0.92, float(np.max(ci_hi)) + 0.30))
    ax_nog.set_xlabel('Nogueira 稳定性指数（含 95% CI）')
    ax_nog.set_title('A   Nogueira 稳定性指数诊断', loc='left', fontsize=10.8, fontweight='bold', pad=22)
    ax_nog.legend(
        bbox_to_anchor=(0.0, 1.01),
        loc='lower left',
        ncol=3,
        frameon=False,
        fontsize=7.3,
        handlelength=1.1,
        columnspacing=0.7,
    )
    _style_axis(ax_nog, 'x')

    # Panel B: 全部两两折对 Jaccard 指数分布（右侧外列统一对齐标注均值与零重合率）
    jac_groups = [jaccard_df[m].to_numpy() for m in METHODS]
    violins = ax_jac.violinplot(
        jac_groups, positions=y_pos, orientation='horizontal', widths=0.60, showextrema=False
    )
    for body, color in zip(violins['bodies'], colors):
        body.set_facecolor(color)
        body.set_edgecolor(color)
        body.set_alpha(0.28)
        body.set_linewidth(0.8)

    boxes = ax_jac.boxplot(
        jac_groups,
        positions=y_pos,
        orientation='horizontal',
        widths=0.22,
        patch_artist=True,
        showfliers=False,
        manage_ticks=False,
        medianprops={'color': INK, 'linewidth': 1.4},
        zorder=3,
    )
    for pos, vals, box, color in zip(y_pos, jac_groups, boxes['boxes'], colors):
        box.set(facecolor=color, edgecolor=INK, alpha=0.68, linewidth=0.8)
        mean_j = float(np.mean(vals))
        zero_pct = float(np.mean(vals == 0.0) * 100.0)
        ax_jac.scatter([mean_j], [pos], marker='D', s=24, color='white', edgecolors=INK, linewidths=1.0, zorder=4)
        ax_jac.text(
            1.02,
            pos,
            f'均值 {mean_j:.3f}\n零重合 {zero_pct:.1f}%',
            transform=ax_jac.get_yaxis_transform(),
            va='center',
            ha='left',
            fontsize=7.6,
            color=color,
        )

    ax_jac.set_yticks(y_pos, [''] * len(labels))
    ax_jac.set_ylim(len(METHODS) - 0.45, -0.55)
    x_right_jac = min(1.02, max(float(np.quantile(jaccard_df.to_numpy(), 0.995)) + 0.08, 0.55))
    ax_jac.set_xlim(-0.02, x_right_jac)
    ax_jac.set_xlabel(f'两两 Jaccard 重合度（共 {n_pairs:,} 个折对）')
    ax_jac.set_title('B   跨折两两 Jaccard 重合度分布', loc='left', fontsize=10.8, fontweight='bold', pad=22)
    _style_axis(ax_jac, 'x')

    # Panel C: “名单大换血”直观诊断
    distinct_counts = stab_indexed['Distinct_Selected_Features'].to_numpy()
    high_freq_counts = stab_indexed['Features_Freq_GE_50pct'].to_numpy()

    bars_div = ax_div.barh(
        y_pos,
        distinct_counts,
        height=0.46,
        color=colors,
        alpha=0.78,
        edgecolor=INK,
        linewidth=0.7,
        label='累计进入 Top-8 的不重复特征数',
    )
    ax_div.axvline(TOP_K, color='#A63A2A', linestyle='--', linewidth=1.3, label=f'完全稳定理想值（K={TOP_K}）')
    for bar, d_cnt, hf_cnt in zip(bars_div, distinct_counts, high_freq_counts):
        ax_div.text(
            d_cnt + max(distinct_counts) * 0.025,
            bar.get_y() + bar.get_height() / 2,
            f'{int(d_cnt)} 个（≥50%折: {int(hf_cnt)}）',
            va='center',
            ha='left',
            fontsize=7.8,
            color=INK,
        )

    ax_div.set_yticks(y_pos, [''] * len(labels))
    ax_div.set_ylim(len(METHODS) - 0.45, -0.55)
    ax_div.set_xlim(0, float(max(distinct_counts)) * 1.48)
    ax_div.set_xlabel(f'{n_splits} 折累计进入 Top-{TOP_K} 的不重复特征总数')
    ax_div.set_title('C   扰动后“名单大换血”特征膨胀度', loc='left', fontsize=10.8, fontweight='bold', pad=22)
    ax_div.legend(
        bbox_to_anchor=(0.0, 1.01),
        loc='lower left',
        ncol=2,
        frameon=False,
        fontsize=7.4,
        handlelength=1.2,
        columnspacing=0.8,
    )
    _style_axis(ax_div, 'x')

    fig.text(
        0.045,
        0.04,
        '注：Nogueira 稳定性指数校正了随机重叠期望（1.0 代表跨折完全一致，0.0 代表等同随机抽样，<0.40 提示存在显著样本扰动不稳定性）。本阶段严格不导出具体基因名。',
        fontsize=8.2,
        color=GRAY,
    )
    fig.savefig(figures_dir / '02_cv_4x50_stability.png', dpi=260)
    plt.close(fig)


def _draw_tradeoff_figure(perf_df: pd.DataFrame, stab_df: pd.DataFrame, figures_dir: Path):
    """图 3：分类判别性能（AUROC）vs 跨折稳定性（Nogueira 指数）二维权衡象限图（含无重叠引线标注）。"""
    merged = perf_df.merge(stab_df, on=['Method', 'Method_Label'])
    n_splits = int(merged['N_Folds'].iloc[0])

    fig, ax = plt.subplots(figsize=(8.2, 5.7))
    fig.subplots_adjust(left=0.11, right=0.95, top=0.82, bottom=0.14)
    fig.text(
        0.11,
        0.92,
        '特征选择器“判别性能—跨折稳定性”权衡诊断图',
        fontsize=14,
        fontweight='bold',
        color=INK,
    )
    fig.text(
        0.11,
        0.875,
        f'横轴为 Nogueira 稳定性指数（95% CI），纵轴为 {n_splits} 折测试集 AUROC（均值 ± SE）',
        fontsize=9.0,
        color=GRAY,
    )

    ax.axvspan(0.0, 0.40, color='#F9E6E4', alpha=0.28, zorder=0)
    ax.axvspan(0.40, 0.75, color='#FDF3DF', alpha=0.22, zorder=0)
    ax.axvspan(0.75, 1.00, color='#E3F3EE', alpha=0.22, zorder=0)
    ax.axvline(0.40, color='#C97A74', linestyle=':', linewidth=1.0, zorder=1)
    ax.axvline(0.75, color='#4E9A84', linestyle=':', linewidth=1.0, zorder=1)

    x_max = max(0.85, float(merged['Nogueira_CI95_High'].max()) + 0.16)
    se_vec = merged['AUROC_SD'].to_numpy() / np.sqrt(n_splits)
    y_min = max(0.50, float((merged['AUROC_Mean'] - se_vec).min()) - 0.06)
    y_max = min(1.03, float((merged['AUROC_Mean'] + se_vec).max()) + 0.045)
    if y_max - y_min < 0.12:
        y_min = max(0.50, y_max - 0.14)

    ax.set_xlim(0.0, x_max)
    ax.set_ylim(y_min, y_max)

    # 按横坐标排序分配分散象限偏移标注，彻底消除密集点外框贴靠
    ordered = merged.sort_values(['Nogueira_Stability', 'AUROC_Mean']).reset_index(drop=True)
    preset_offsets = [
        (12, -38),
        (-18, 32),
        (8, -44),
        (8, 38),
        (38, 0),
    ]

    for rank_i, (_, row) in enumerate(ordered.iterrows()):
        m = row['Method']
        color = METHOD_COLORS[m]
        x = float(row['Nogueira_Stability'])
        x_lo = float(row['Nogueira_CI95_Low'])
        x_hi = float(row['Nogueira_CI95_High'])
        y = float(row['AUROC_Mean'])
        y_se = float(row['AUROC_SD']) / np.sqrt(n_splits)

        ax.errorbar(
            [x],
            [y],
            xerr=[[max(x - x_lo, 0.0)], [max(x_hi - x, 0.0)]],
            yerr=[[y_se], [y_se]],
            fmt='o',
            ms=9.0,
            color=color,
            ecolor=color,
            elinewidth=1.35,
            capsize=3.2,
            markeredgecolor=INK,
            markeredgewidth=0.9,
            zorder=4,
        )
        dx, dy = preset_offsets[rank_i % len(preset_offsets)]
        ha_align = 'right' if dx < 0 else 'left'
        ax.annotate(
            f"{row['Method_Label']}\nAUROC={y:.3f}, Φ={x:.3f}",
            (x, y),
            xytext=(dx, dy),
            textcoords='offset points',
            ha=ha_align,
            va='center',
            fontsize=8.2,
            color=color,
            bbox={'boxstyle': 'round,pad=0.22', 'facecolor': 'white', 'edgecolor': color, 'alpha': 0.88, 'lw': 0.6},
            arrowprops={'arrowstyle': '-', 'color': color, 'lw': 0.85, 'alpha': 0.75},
            zorder=5,
        )

    ax.set_xlabel('跨折特征选择稳定性（Nogueira Stability Φ）')
    ax.set_ylabel('统一下游分类器测试集 AUROC')
    ax.grid(True, color=LIGHT, linewidth=0.7, alpha=0.85)
    ax.set_axisbelow(True)

    ax.text(
        0.98,
        0.04,
        '理想目标区域：右上象限（高判别 + 高稳定 Φ > 0.75）\n当前痛点：原始高维小样本下普遍受限于中低稳定性区',
        transform=ax.transAxes,
        ha='right',
        va='bottom',
        fontsize=8.1,
        color=INK,
        bbox={'boxstyle': 'round,pad=0.4', 'facecolor': '#F5F8FA', 'edgecolor': LIGHT},
    )

    fig.savefig(figures_dir / '03_performance_vs_stability_tradeoff.png', dpi=260)
    plt.close(fig)


def render_all_figures(output_dir: Path):
    """直接读取已保存的统计表生成全部基准对比可视化图。"""
    _configure_plot_style()
    tables_dir = output_dir / 'tables'
    figures_dir = output_dir / 'figures'
    figures_dir.mkdir(parents=True, exist_ok=True)

    fold_df = pd.read_csv(tables_dir / 'cv_4x50_fold_metrics.tsv', sep='\t')
    perf_df = pd.read_csv(tables_dir / 'cv_4x50_performance.tsv', sep='\t')
    stab_df = pd.read_csv(tables_dir / 'cv_4x50_stability.tsv', sep='\t')
    jaccard_df = pd.read_csv(tables_dir / 'cv_4x50_pairwise_jaccard.tsv.gz', sep='\t')

    _draw_performance_figure(fold_df, perf_df, figures_dir)
    _draw_stability_figure(stab_df, jaccard_df, figures_dir)
    _draw_tradeoff_figure(perf_df, stab_df, figures_dir)
    print(f'Rendered benchmark figures -> {figures_dir}', flush=True)
