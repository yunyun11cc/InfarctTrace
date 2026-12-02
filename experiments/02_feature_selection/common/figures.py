"""组合阶段二的筛选、重采样和生物学互证图。

读取已导出的统计表和表达矩阵，写入相应目录下的 PNG。
"""

import json

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patheffects import withStroke
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter
import numpy as np
import pandas as pd

from .data_loader import SETS, read_ranking, read_vst, read_wald, window
from .plot_style import (
    BLUE,
    GRAY,
    INK,
    LIGHT,
    ORANGE,
    UNION_BLUE,
    UNION_GRAY,
    UNION_METHODS,
    UNION_RED,
    configure_chinese_font,
    configure_intersection_style,
    configure_panel_style,
    configure_style,
    draw_correlation_key,
    save_panel_figure,
    union_axes,
    union_figure,
)
from ..bio_validation.marker_coexpression import draw_markers
from ..bio_validation.ssgsea_pathway import draw_pathways
from ..config import CORE_GENES, METHODS


def plot_union(ranking, overlap):
    """用 Wald 重叠统计和候选表生成并集效应图。"""
    d3, d7 = (ranking[f'D{day}通过差异筛选'] for day in (3, 7))
    shared = d3 & d7
    fig = union_figure(6.0, '差异基因的集合交叠与表达变化')
    grid = fig.add_gridspec(
        2,
        2,
        left=0.135,
        right=0.963,
        top=0.84,
        bottom=0.22,
        height_ratios=(3.8, 1),
        width_ratios=(0.92, 1.17),
        hspace=0.05,
        wspace=0.23,
    )
    bars = fig.add_subplot(grid[0, 0])
    matrix = fig.add_subplot(grid[1, 0], sharex=bars)
    scatter = fig.add_subplot(grid[:, 1])
    bars.set_title('A   Wald 检验与时序 LRT 的基因交集', loc='left', fontweight='bold', pad=16)
    scatter.set_title('B   D3 和 D7 的表达变化幅度', loc='left', fontweight='bold', pad=16)

    exact = overlap.loc[overlap[SETS].any(axis=1)]
    colors = np.where(exact[SETS[:2]].all(axis=1), UNION_RED, UNION_GRAY)
    x = np.arange(len(exact))
    bars.bar(x, exact['Genes'], width=0.60, color=colors)
    for column, count, color in zip(x, exact['Genes'], colors, strict=True):
        bars.annotate(
            f'{count:,}',
            (column, count),
            xytext=(0, 4),
            textcoords='offset points',
            ha='center',
            va='bottom',
            fontsize=9,
            color=UNION_RED if color == UNION_RED else INK,
        )
    bars.text(
        0.04,
        0.92,
        f'D3 ∩ D7 共 {shared.sum():,} 个基因，占并集 {shared.mean():.1%}',
        transform=bars.transAxes,
        va='top',
        color=UNION_RED,
        fontsize=10,
        fontweight='bold',
    )
    bars.set(
        xlim=(-0.55, len(x) - 0.45),
        ylim=(0, exact['Genes'].max() * 1.18),
        ylabel='各组合的基因数',
        yticks=[0, 2000, 4000, 6000, 8000],
    )
    bars.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    bars.tick_params(axis='x', bottom=False, labelbottom=False)
    union_axes(bars, 'y')
    for row in range(len(SETS)):
        if row % 2 == 0:
            matrix.axhspan(row - 0.47, row + 0.47, color='#f2f5f7', zorder=0)
        matrix.scatter(x, np.full(len(x), row), s=22, color='#d5dfe4', linewidths=0, zorder=1)
    for column, membership, color in zip(x, exact[SETS].to_numpy(), colors, strict=True):
        rows = np.flatnonzero(membership)
        matrix.vlines(column, rows.min(), rows.max(), color=color, lw=1.7, zorder=2)
        matrix.scatter(np.full(len(rows), column), rows, s=34, color=color, linewidths=0, zorder=3)
    matrix.set(
        ylim=(2.5, -0.5), yticks=range(len(SETS)),
        yticklabels=['D3 对 D0', 'D7 对 D0', '时序 LRT'], xticks=[]
    )
    matrix.tick_params(axis='both', length=0, labelsize=9)
    matrix.spines[:].set_visible(False)

    x_field, y_field = 'D3对D0_log2FC', 'D7对D0_log2FC'
    x_min, x_max = np.floor(ranking[x_field].min()) - 0.5, np.ceil(ranking[x_field].max()) + 0.5
    y_min, y_max = np.floor(ranking[y_field].min()), np.ceil(ranking[y_field].max()) + 0.6
    shade = np.array([x_min, y_min, y_max, x_max])
    scatter.fill_between(shade, np.clip(shade, y_min, y_max), y_max, color='#f0f5f8', zorder=0)
    scatter.axline((0, 0), slope=1, color=UNION_BLUE, ls='--', lw=0.9, alpha=0.7, zorder=1)
    scatter.axhline(0, color=UNION_GRAY, lw=0.7, zorder=1)
    scatter.axvline(0, color=UNION_GRAY, lw=0.7, zorder=1)
    scatter.text(
        0.035,
        0.95,
        'D7 的效应大于 D3',
        transform=scatter.transAxes,
        va='top',
        color=UNION_BLUE,
        fontsize=9,
    )
    direction = ranking['相对D0方向']
    same = shared & direction.isin(['均上调', '均下调'])
    for mask, label, color, marker, size, alpha in [
        (~shared, '仅一个时点达标', UNION_GRAY, 'o', 7, 0.28),
        (same, '两时点达标且同向', UNION_BLUE, 'o', 10, 0.48),
        (shared & ~same, '两时点达标且反向', UNION_RED, 'D', 29, 1),
    ]:
        points = ranking.loc[mask]
        scatter.scatter(
            points[x_field],
            points[y_field],
            color=color,
            marker=marker,
            s=size,
            alpha=alpha,
            linewidths=0,
            label=label,
            zorder=3,
        )
    spotlight = ranking.set_index('基因符号')
    for gene, offset in [('C1qtnf3', (12, 20)), ('Postn', (17, 9)), ('Cthrc1', (9, 21))]:
        point = tuple(spotlight.loc[gene, [x_field, y_field]])
        scatter.plot(*point, marker='o', ms=5.5, mfc=UNION_BLUE, mec='white', mew=0.8, zorder=4)
        scatter.annotate(
            gene,
            point,
            xytext=offset,
            textcoords='offset points',
            color=UNION_BLUE,
            fontsize=10,
            fontweight='bold',
            fontstyle='italic',
            va='center',
            zorder=5,
            path_effects=[withStroke(linewidth=2, foreground='white')],
            arrowprops={'arrowstyle': '-', 'color': UNION_BLUE, 'lw': 0.8},
        )
    scatter.set(
        xlim=(x_min, x_max),
        ylim=(y_min, y_max),
        xlabel='D3 对 D0 的 log₂ 表达倍数变化',
        ylabel='D7 对 D0 的 log₂ 表达倍数变化',
    )
    scatter.spines[['left', 'bottom']].set_color(UNION_GRAY)
    scatter.tick_params(labelsize=9)
    scatter.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.13),
        ncols=3,
        fontsize=8.5,
        handletextpad=0.25,
        columnspacing=1.0,
        scatterpoints=1,
        markerscale=1.4,
    )
    fig.text(
        0.135,
        0.073,
        'Wald 筛选条件为 BH q < 0.05 且 |log₂FC| ≥ 1。时序 LRT 筛选条件为 BH q < 0.05。虚线为 y = x。',
        fontsize=9,
        color=GRAY,
    )
    return fig


def plot_expression_trajectories(genes, vst, days):
    """共享 VST 纵轴，显示逐文库表达、各采样日均值和 D7 窗口。"""
    time_points = sorted(days.unique())
    groups = [days.index[days.eq(day)] for day in time_points]
    positions = np.arange(len(time_points))
    d7 = time_points.index(7)
    expression = vst.loc[genes.index, days.index]
    low = np.floor(expression.min().min() - 0.15)
    high = np.ceil(expression.max().max() + 0.15)

    fig, panels = plt.subplots(3, 3, figsize=(11, 8.8), sharex=True, sharey=True, facecolor='white')
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.13, top=0.865, wspace=0.21, hspace=0.49)
    fig.suptitle(
        '候选基因的表达轨迹',
        x=0.10,
        y=0.955,
        ha='left',
        fontsize=19,
        fontweight='bold',
        color=INK,
    )
    for index, (gene_id, gene) in enumerate(genes['基因符号'].items()):
        row, column = divmod(index, 3)
        ax = panels[row, column]
        gene_name = gene if pd.notna(gene) else gene_id
        accent = gene_name == 'Mrc1'
        color = UNION_RED if accent else UNION_BLUE

        # 横轴按采样顺序等距排列。同一组内轻微错开散点，避免样本相互遮挡。
        values_by_day = [expression.loc[gene_id, libraries].to_numpy() for libraries in groups]
        ax.axvspan(d7 - 0.27, d7 + 0.27, color='#efe9e2', lw=0, zorder=0)
        ax.plot(positions, [values.mean() for values in values_by_day], color=color, lw=2.1)
        for position, values in zip(positions, values_by_day, strict=True):
            offsets = np.linspace(-0.16, 0.16, len(values)) if len(values) > 1 else 0.0
            ax.scatter(
                position + offsets,
                values,
                s=48,
                color=color,
                edgecolors='white',
                linewidths=0.7,
                zorder=3,
            )

        ax.set_title(
            gene_name,
            fontstyle='italic',
            fontweight='bold' if accent else 'normal',
            color=INK,
            fontsize=17,
            pad=9,
        )
        ax.grid(False)
        ax.spines[['top', 'right']].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set(color=INK, linewidth=1.45)
        ax.tick_params(
            axis='both',
            direction='out',
            length=5,
            width=1.45,
            colors=INK,
            labelsize=12,
            labelbottom=row == 2,
            labelleft=column == 0,
        )

    for ax in panels.flat[len(genes):]:
        ax.set_visible(False)
    panels[0, 0].set(
        xlim=(-0.35, len(time_points) - 0.65),
        ylim=(low, high),
        xticks=positions,
        xticklabels=[str(day) for day in time_points],
    )
    panels[0, 0].yaxis.set_major_locator(MultipleLocator(2))
    fig.supxlabel('损伤后天数', x=0.54, y=0.04, fontsize=16, color=INK)
    fig.supylabel('VST 表达量', x=0.03, y=0.50, fontsize=16, color=INK)
    return fig


def plot_union_stability(detail, evidence, pool_size):
    """绘制四种方法的 Bootstrap 名单重合度与候选基因入选频率。"""
    groups = [detail.loc[detail['Method'].eq(method), 'Jaccard'].to_numpy() for method in UNION_METHODS]
    draws = detail['Draw'].nunique()
    if any(len(group) != draws or not np.isfinite(group).all() for group in groups):
        raise ValueError('Expected one defined Jaccard value per bootstrap draw and method')
    fig = union_figure(6.15, '特征筛选稳定性与候选基因入选频率')
    distribution = fig.add_subplot(
        fig.add_gridspec(1, 1, left=0.135, right=0.424, bottom=0.199, top=0.815)[0]
    )
    frequency = fig.add_subplot(
        fig.add_gridspec(1, 1, left=0.588, right=0.963, bottom=0.199, top=0.815)[0]
    )
    distribution.set_title(
        'A   与全队列筛选结果的重合度', loc='left', fontweight='bold', pad=39
    )
    frequency.set_title('B   候选基因入选频率', loc='left', fontweight='bold', pad=39)

    positions = np.arange(len(groups))
    violins = distribution.violinplot(
        groups, positions=positions, orientation='horizontal', side='low', widths=0.68, showextrema=False
    )
    for density, (_, color, _) in zip(violins['bodies'], UNION_METHODS.values(), strict=True):
        density.set_facecolor(color)
        density.set_edgecolor(color)
        density.set_alpha(0.30)
        density.set_linewidth(0.7)
    boxes = distribution.boxplot(
        groups,
        positions=positions + 0.11,
        orientation='horizontal',
        widths=0.19,
        patch_artist=True,
        manage_ticks=False,
        zorder=3,
        medianprops={'color': INK, 'linewidth': 1.4},
        flierprops={'marker': '.', 'markersize': 2.3, 'alpha': 0.35, 'markeredgecolor': UNION_GRAY},
    )
    for position, values, box, (_, color, _) in zip(
        positions, groups, boxes['boxes'], UNION_METHODS.values(), strict=True
    ):
        box.set(facecolor=color, edgecolor=INK, alpha=0.62, linewidth=0.8)
        distribution.text(
            1.05,
            position,
            f'中位数 {np.median(values):.2f}',
            transform=distribution.get_yaxis_transform(),
            color=color,
            fontsize=9,
            va='center',
            fontweight='bold',
        )
    distribution.set(
        xlim=(0, 1),
        ylim=(len(groups) - 0.52, -0.52),
        yticks=positions,
        yticklabels=[label for label, _, _ in UNION_METHODS.values()],
        xticks=np.linspace(0, 1, 6),
        xlabel='Jaccard 重合度',
    )
    union_axes(distribution, 'x')
    distribution.tick_params(axis='y', length=0, pad=6)

    evidence = evidence.sort_index().sort_values('Mean', ascending=False, kind='stable')
    rows = np.arange(len(evidence))
    mrc1 = evidence.index.get_loc('Mrc1')
    frequency.axhspan(mrc1 - 0.45, mrc1 + 0.45, color='#f8eeea', lw=0, zorder=0)
    frequency.hlines(rows, 0, evidence['Mean'], color=UNION_GRAY, lw=0.9, zorder=2)
    frequency.scatter(evidence['Mean'], rows, s=19, c=INK, linewidths=0.4, edgecolors='white', zorder=3)
    handles = []
    for offset, (key, (label, color, marker)) in zip(
        (-0.29, -0.10, 0.10, 0.29), UNION_METHODS.items(), strict=True
    ):
        frequency.scatter(
            evidence[key],
            rows + offset,
            color=color,
            marker=marker,
            s=24,
            linewidths=0.45,
            edgecolors='white',
            clip_on=False,
            zorder=4,
        )
        handles.append(
            Line2D([], [], marker=marker, color=color, linestyle='none', markersize=5.1, label=label)
        )
    handles.append(
        Line2D(
            [],
            [],
            marker='o',
            color=UNION_GRAY,
            markerfacecolor=INK,
            markeredgecolor=INK,
            markersize=3.6,
            lw=0.8,
            label='四种方法均值',
        )
    )
    frequency.set(
        xlim=(0, 1),
        ylim=(len(rows) - 0.5, -0.5),
        xticks=np.linspace(0, 1, 5),
        xlabel='自助重采样入选频率',
        yticks=rows,
        yticklabels=evidence.index,
    )
    frequency.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    union_axes(frequency, 'x')
    frequency.spines['left'].set_visible(False)
    frequency.tick_params(axis='y', length=0, pad=8)
    for row, label in enumerate(frequency.get_yticklabels()):
        label.set_fontstyle('italic')
        if row == mrc1:
            label.set(color=UNION_RED, fontweight='bold')
    frequency.legend(
        handles=handles,
        loc='lower left',
        bbox_to_anchor=(-0.03, 1.008),
        ncols=3,
        fontsize=8,
        handlelength=1.2,
        columnspacing=1.05,
        handletextpad=0.36,
        borderpad=0.15,
    )

    fig.text(
        0.135,
        0.083,
        '每次从 D7 组和非 D7 组分别有放回地抽取 4 份和 18 份文库。保留前 20 名边界处的并列基因。',
        color=GRAY,
        fontsize=9,
    )
    fig.text(
        0.135,
        0.052,
        f'重采样基于 {pool_size:,} 个 Wald 并集候选基因。右图按四种方法的平均入选频率排序。',
        color=GRAY,
        fontsize=9,
    )
    return fig


def build_union_figures(output, ranking, vst, days):
    """核对并集、VST 和重采样表，返回三张待保存的并集图。"""
    resampling = output / 'resampling/tables'
    detail = pd.read_csv(resampling / 'bootstrap_jaccard.tsv', sep='\t')
    frequency = pd.read_csv(
        resampling / 'bootstrap_selection_probability.tsv', sep='\t', index_col='基因ID'
    )
    if len(frequency) != len(ranking) or not frequency.index.difference(ranking.index).empty:
        raise ValueError('Bootstrap probabilities and Wald candidate IDs differ')

    gene_order = {gene: index for index, gene in enumerate(CORE_GENES)}
    core = ranking.loc[ranking['基因符号'].isin(CORE_GENES)].sort_values(
        '基因符号', key=lambda symbols: symbols.map(gene_order)
    )
    if len(core) != len(CORE_GENES) or set(core['基因符号']) != set(CORE_GENES):
        raise ValueError('Expected one Ensembl ID per core gene')
    membership, overlap = window.screen_membership(vst.index)
    for screen, day in zip(SETS[:2], (3, 7), strict=True):
        passed = ranking.index[ranking[f'D{day}通过差异筛选']]
        if set(passed) != set(membership.index[membership[screen]]):
            raise ValueError(f'D{day} Wald results differ from the recorded candidate screen')

    evidence = core[['基因符号']].join(frequency[[*UNION_METHODS, 'Mean']]).set_index('基因符号')
    if evidence.isna().any().any():
        raise ValueError('Missing bootstrap frequency for a core gene')
    return {
        '01_candidate_union': plot_union(ranking, overlap),
        '02_candidate_expression': plot_expression_trajectories(core, vst, days),
        '03_selection_stability': plot_union_stability(detail, evidence, len(ranking)),
    }


def plot_candidate_pool(ranking, wald, use_union=False):
    """绘制 D3/D7 交集规模和两时点效应方向。"""
    passed = wald[wald['通过差异筛选'].eq('是')]['比较'].value_counts()
    shared = ranking.loc[ranking['D3通过差异筛选'] & ranking['D7通过差异筛选']] if use_union else ranking
    overlap = len(shared)
    counts = [passed['D3_vs_D0'] - overlap, overlap, passed['D7_vs_D0'] - overlap]
    fig, (bars, scatter) = plt.subplots(
        1, 2, figsize=(10.4, 5.1), layout='constrained', gridspec_kw={'width_ratios': [1, 1.65]}
    )
    bars.barh(
        ['仅 D3 对 D0', '两组交集', '仅 D7 对 D0'], counts, color=[LIGHT, BLUE, LIGHT], height=0.58
    )
    for i, count in enumerate(counts):
        bars.text(count + 55, i, f'{count:,}', va='center')
    bars.set(xlim=(0, max(counts) * 1.25), xlabel='基因数', title='A  通过差异筛选的基因')
    bars.invert_yaxis()
    bars.tick_params(axis='y', length=0)

    directions = [
        ('均上调', '均上调', BLUE),
        ('均下调', '均下调', GRAY),
        ('D3下调_D7上调', 'D3 下调、D7 上调', ORANGE),
        ('D3上调_D7下调', 'D3 上调、D7 下调', ORANGE),
    ]
    if use_union:
        single = ranking.loc[~ranking.index.isin(shared.index)]
        scatter.scatter(
            single['D3对D0_log2FC'],
            single['D7对D0_log2FC'],
            color=GRAY,
            s=8,
            alpha=0.18,
            edgecolor='none',
            label=f'仅一个时点达标（{len(single):,}）',
        )
    for key, label, color in directions:
        genes = shared[shared['相对D0方向'].eq(key)]
        reverse = key.startswith('D3')
        scatter.scatter(
            genes['D3对D0_log2FC'],
            genes['D7对D0_log2FC'],
            color=color,
            s=32 if reverse else 10,
            marker='D' if reverse else 'o',
            alpha=0.95 if reverse else 0.48,
            edgecolor='none',
            label=f'{label}（{len(genes):,}）',
        )
    scatter.axhline(0, color=LIGHT, zorder=0)
    scatter.axvline(0, color=LIGHT, zorder=0)
    pool = '并集' if use_union else '交集'
    scatter.set(xlabel='D3 对 D0 的 log₂FC', ylabel='D7 对 D0 的 log₂FC', title=f'B  {pool}内的效应方向')
    scatter.legend(loc='lower right', fontsize=8, frameon=True, facecolor='white', framealpha=0.93)
    fig.suptitle(f'D3 与 D7 相对 D0 的差异基因{pool}共有 {len(ranking):,} 个基因', fontweight='bold')
    return fig


def plot_stability(summary):
    """绘制八次文库排除下的名单 Jaccard 和入选数量。"""
    methods = list(summary['全样本入选基因数'])
    repeats = summary['重抽样详情']
    offsets = np.linspace(-0.20, 0.20, len(repeats))
    fig, (overlap, sizes) = plt.subplots(
        1,
        2,
        figsize=(10.4, 4.6),
        layout='constrained',
        sharey=True,
        gridspec_kw={'width_ratios': [1.3, 1]},
    )
    for i, method in enumerate(methods):
        color = ORANGE if method == '随机森林' else BLUE if method == '均值差' else GRAY
        metrics = [row['方法'][method] for row in repeats]
        for ax, field in [(overlap, '与全样本名单Jaccard'), (sizes, '入选基因数')]:
            values = [metric[field] for metric in metrics]
            ax.scatter(values, i + offsets, color=color, s=27, zorder=3)
    labels = {'均值差': 'VST 均值差', 'ElasticNet': 'Elastic Net'}
    overlap.set(
        yticks=range(len(methods)),
        yticklabels=[labels.get(method, method) for method in methods],
        xlim=(-0.02, 1.02),
        xlabel='与全样本入选名单的 Jaccard',
        title='A  名单重合度',
    )
    overlap.invert_yaxis()
    target = summary['每次目标入选数']
    sizes.axvline(target, color=GRAY, linestyle='--', linewidth=1)
    sizes.set(xlim=(0, None), xlabel='实际入选基因数', title='B  名单大小')
    for ax in (overlap, sizes):
        ax.grid(axis='x', color=LIGHT, linewidth=0.7)
        ax.tick_params(axis='y', length=0)
    fig.suptitle('八种文库扰动下的特征筛选稳定性', fontweight='bold')
    fig.supxlabel(f'每点对应一组文库扰动。虚线为目标 {target} 个，边界同分的基因一并入选。', fontsize=10)
    return fig


def plot_selection(output):
    """根据现有筛选结果生成对应交集或并集版本的图。"""
    ranking = read_ranking(output)
    summary = json.loads((output / 'reports/selection_summary.json').read_text(encoding='utf-8'))
    vst = read_vst()
    days = pd.Series(
        {library: int(day) for day, group in summary['文库'].items() for library in group}
    ).sort_index()
    figures = output / 'figures'
    figures.mkdir(parents=True, exist_ok=True)
    if '并集基因数' in summary:
        configure_style()
        plt.rcParams.update({'axes.titlesize': 12, 'axes.labelsize': 10})
        for name, fig in build_union_figures(output, ranking, vst, days).items():
            fig.savefig(figures / f'{name}.png', dpi=300)
            plt.close(fig)
        return

    configure_intersection_style()
    wald = read_wald()
    for name, fig in [
        ('01_candidate_intersection', plot_candidate_pool(ranking, wald)),
        (
            '02_candidate_expression',
            plot_expression_trajectories(ranking.nsmallest(8, '排名'), vst, days),
        ),
        ('03_selection_stability', plot_stability(summary)),
    ]:
        fig.savefig(figures / f'{name}.png', dpi=180)
        plt.close(fig)


def plot_resampling(output):
    """读取 Bootstrap 结果并绘制分布及平均入选概率最高的候选。"""
    configure_chinese_font()
    detail = pd.read_csv(output / 'tables/bootstrap_jaccard.tsv', sep='\t')
    probabilities = pd.read_csv(
        output / 'tables/bootstrap_selection_probability.tsv', sep='\t', skipinitialspace=True
    )
    summary = json.loads((output / 'reports/resampling_summary.json').read_text())
    top = probabilities.head(20)
    labels = top['基因符号'].fillna(top['基因ID'])
    values = top['Mean'].to_numpy()
    groups = [detail.loc[detail['Method'].eq(method), 'Jaccard'].dropna() for method in METHODS]
    colors = ['#286485', '#8B6456', '#786894', '#547B71']
    fig, (box, lollipop) = plt.subplots(
        1, 2, figsize=(12, 7.3), layout='constrained', gridspec_kw={'width_ratios': [0.95, 1]}
    )
    boxes = box.boxplot(
        groups,
        tick_labels=[UNION_METHODS[method][0] for method in METHODS],
        patch_artist=True,
        medianprops={'color': '#243744', 'linewidth': 1.6},
        flierprops={'markersize': 2, 'alpha': 0.48},
    )
    for patch, color in zip(boxes['boxes'], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.55)
    box.set(ylim=(-0.025, 1.025), ylabel='与全队列筛选结果的 Jaccard 重合度')
    box.set_title(
        'a   重采样筛选结果的重合度', loc='left', fontsize=12, fontweight='bold'
    )
    box.grid(axis='y', color='#E1E8ED', linewidth=0.75)

    rows = np.arange(len(top))
    lollipop.hlines(rows, 0, values, color='#A7C0CE', linewidth=1.5)
    lollipop.scatter(values, rows, color='#286485', s=33, zorder=3)
    for row, value in zip(rows, values):
        lollipop.annotate(
            f'{value:.1%}',
            (value, row),
            xytext=(5, 0),
            textcoords='offset points',
            va='center',
            fontsize=8,
            color='#243744',
        )
    lollipop.set(
        yticks=rows, yticklabels=labels, xlim=(0, 1.12), xlabel='进入前 20 名的平均入选概率'
    )
    lollipop.set_xticks(np.linspace(0, 1, 6))
    lollipop.xaxis.set_major_formatter(PercentFormatter(1))
    lollipop.invert_yaxis()
    lollipop.set_title(
        'b   平均入选概率最高的基因', loc='left', fontsize=12, fontweight='bold'
    )
    lollipop.grid(axis='x', color='#E1E8ED', linewidth=0.75)
    for ax in (box, lollipop):
        ax.set_axisbelow(True)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=9)
    count = summary['bootstrap_repeats']
    fig.suptitle(
        f'{count:,} 次分层自助重采样的筛选稳定性',
        fontsize=16,
        fontweight='bold',
    )
    fig.supxlabel(
        '每次分别有放回地抽取 4 份 D7 文库和 18 份非 D7 文库。\n'
        '保留边界处的并列基因，入选概率取四种方法的均值。',
        fontsize=9,
    )
    figures = output / 'figures'
    figures.mkdir(parents=True, exist_ok=True)
    fig.savefig(figures / '03_selection_stability.png', dpi=220)
    plt.close(fig)


def plot_biology(output):
    """读入通路和标志物结果，绘制两类相关系数的对照点阵。"""
    tables = output / 'tables'
    pathways = pd.read_csv(tables / 'candidate_pathway_correlations.tsv', sep='\t')
    markers = pd.read_csv(tables / 'candidate_marker_correlations.tsv', sep='\t')
    n_libraries = len(pd.read_csv(tables / 'candidate_marker_expression.tsv', sep='\t'))
    configure_panel_style()
    fig = plt.figure(figsize=(12.6, 7.2))
    left = fig.add_axes((0.105, 0.225, 0.425, 0.59))
    right = fig.add_axes((0.555, 0.225, 0.425, 0.59))
    dots = draw_pathways(left, pathways)
    draw_markers(right, markers)
    fig.text(0.105, 0.944, 'A  候选基因与 ssGSEA 通路得分', fontsize=15, fontweight='bold')
    fig.text(0.555, 0.944, 'B  候选基因与经典标志物共表达', fontsize=15, fontweight='bold')
    draw_correlation_key(fig, dots, 0.105)
    fig.text(
        0.105,
        0.045,
        f'合并六个时间点的 {n_libraries} 份文库。BH 校正后 * q < 0.05，** q < 0.01',
        fontsize=9,
        color='#465865',
    )
    save_panel_figure(fig, output / 'figures', 'candidate_biology_correlations')
    plt.close(fig)
