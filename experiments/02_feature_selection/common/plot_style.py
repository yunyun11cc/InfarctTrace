"""阶段二的绘图配置与相关性点阵。

函数设置 Matplotlib 字体、颜色和 DPI，绘图会写入调用方指定的目录。
"""

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np

from ..config import CORE_GENES


BLUE = '#235F84'
ORANGE = '#B4552A'
GRAY = '#62717D'
LIGHT = '#DFE5EA'
INK = '#192D3B'
CHINESE_FONTS = ('Noto Sans CJK SC', 'PingFang SC', 'Microsoft YaHei', 'Source Han Sans SC', 'SimHei')
UNION_BLUE, UNION_RED, UNION_GRAY = '#1f5c7e', '#a63a2a', '#8c9ba5'
UNION_METHODS = {
    '均值差': ('VST 均值差', UNION_BLUE, 'o'),
    'LASSO': ('LASSO', '#596f80', 's'),
    'ElasticNet': ('弹性网络', UNION_GRAY, '^'),
    '随机森林': ('随机森林', UNION_RED, 'D'),
}

PANEL_BLUE = '#2A6385'
PANEL_WARM = '#A64B32'
PATHWAY_LABELS = {
    'mmu04064': 'NF-κB\n信号',
    'R-MMU-844456': 'NLRP3\n炎症小体',
    'mmu04668': 'TNF\n信号',
    'mmu04060': '细胞因子与\n受体互作',
    'mmu04350': 'TGF-β\n信号',
    'R-MMU-1474244': '细胞外\n基质组织',
    'R-MMU-1474290': '胶原\n形成',
}
NORM = TwoSlopeNorm(0, vmin=-1, vmax=1)
CORRELATION_CMAP = LinearSegmentedColormap.from_list(
    'blue_white_rust', [PANEL_BLUE, '#FAF9F5', PANEL_WARM]
)


def chinese_font():
    """返回可用的简体中文字体。"""
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    family = next((name for name in CHINESE_FONTS if name in fonts), None)
    if family is None:
        raise RuntimeError('未找到中文字体。请安装 Noto Sans CJK SC 后重新运行。')
    return family


def configure_chinese_font():
    """为同一张图中的中文、基因名和统计符号设置字体。"""
    plt.rcParams['font.family'] = ['Arial', chinese_font(), 'DejaVu Sans']


def configure_style():
    """应用并集图的字体、边框和配色。"""
    matplotlib.rcParams.update(
        {
            'font.size': 7,
            'text.color': INK,
            'axes.labelcolor': INK,
            'axes.edgecolor': INK,
            'axes.linewidth': 0.65,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'xtick.color': INK,
            'ytick.color': INK,
            'xtick.labelsize': 6,
            'ytick.labelsize': 6,
            'xtick.major.size': 2.5,
            'ytick.major.size': 2.5,
            'legend.frameon': False,
            'legend.fontsize': 6,
            'figure.facecolor': 'white',
            'savefig.facecolor': 'white',
        }
    )
    configure_chinese_font()


def configure_intersection_style():
    """选取已安装中文字体并设置交集图的轴样式。"""
    plt.rcParams.update(
        {
            'font.family': [chinese_font(), 'DejaVu Sans'],
            'font.size': 10,
            'axes.unicode_minus': False,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'axes.linewidth': 0.8,
        }
    )


def union_figure(height, title):
    """建立带主标题的并集图画布。"""
    fig = plt.figure(figsize=(10.6, height))
    fig.text(0.135, 0.95, title, fontsize=19, fontweight='bold', color=INK)
    return fig


def union_axes(ax, grid_axis):
    """为并集图坐标轴设置网格方向、边框和刻度。"""
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, color=LIGHT, linewidth=0.7)
    ax.spines[['left', 'bottom']].set_color(UNION_GRAY)
    ax.tick_params(labelsize=9)


def configure_panel_style():
    """应用分析面板的排版和字体设置。"""
    matplotlib.rcParams.update(
        {
            'font.size': 7,
            'text.color': INK,
            'axes.labelcolor': INK,
            'axes.edgecolor': INK,
            'axes.linewidth': 0.65,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'xtick.color': INK,
            'ytick.color': INK,
            'xtick.labelsize': 6,
            'ytick.labelsize': 6,
            'xtick.major.size': 2.5,
            'ytick.major.size': 2.5,
            'legend.frameon': False,
            'legend.fontsize': 6,
            'figure.facecolor': 'white',
            'savefig.facecolor': 'white',
        }
    )
    configure_chinese_font()


def save_panel_figure(fig, output, stem):
    """将分析图保存为 240 DPI 的 PNG。"""
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / f'{stem}.png', dpi=240)


def draw_frozen_correlations(
    ax, results, feature, labels, inflammation_columns, *, italic_columns=False, show_genes=True
):
    """按固定基因与特征顺序绘制九个候选基因，并以 BH q 值标注星号。"""
    rho = results.pivot(index='gene', columns=feature, values='rho')
    q = results.pivot(index='gene', columns=feature, values='q')
    return draw_correlation_dots(
        ax, CORE_GENES, list(labels.values()),
        rho.loc[list(CORE_GENES), list(labels)].to_numpy(),
        q.loc[list(CORE_GENES), list(labels)].to_numpy(),
        inflammation_columns, italic_columns=italic_columns, show_genes=show_genes,
    )


def draw_correlation_dots(
    ax, genes, labels, rho, significance, inflammation_columns, *,
    italic_columns=False, show_genes=True,
):
    """用圆点面积表示 |ρ|，颜色表示带符号的 ρ，并标注对应显著性。"""
    rows, columns = np.where(np.isfinite(rho))
    values = rho[rows, columns]
    dots = ax.scatter(columns, rows, s=16 + 132 * np.abs(values), c=values,
                      cmap=CORRELATION_CMAP, norm=NORM, edgecolors='#7b8790', linewidths=0.45)
    for (row, col), value in np.ndenumerate(rho):
        if not np.isfinite(value):
            ax.text(col, row, '不可估计', ha='center', va='center', color=GRAY, fontsize=8)
            continue
        level = significance[row, col]
        stars = '**' if level < 0.01 else '*' if level < 0.05 else ''
        ax.annotate(f'{value:.2f}{stars}'.replace('-', '−'), (col, row), xytext=(0, -7),
                    textcoords='offset points', ha='center', va='top', fontsize=9)

    ax.set(xlim=(-0.5, len(labels) - 0.5), ylim=(len(genes) - 0.32, -0.54))
    ax.set_xticks(range(len(labels)), labels, fontstyle='italic' if italic_columns else 'normal')
    ax.set_yticks(range(len(genes)), genes if show_genes else [''] * len(genes), fontstyle='italic')
    ax.tick_params(axis='both', length=0, pad=8, labelsize=10)
    ax.xaxis.tick_top()
    for tick in ax.get_yticklabels():
        if tick.get_text() == 'Mrc1':
            tick.set_color(PANEL_WARM)
            tick.set_fontweight('bold')
    ax.spines[:].set_visible(False)
    ax.spines['top'].set_visible(True)
    ax.spines['top'].set_color('#909da6')
    draw_correlation_groups(ax, len(labels), inflammation_columns)
    return dots


def draw_correlation_groups(ax, columns, inflammation_columns):
    """标出炎症和纤维化特征所在的列。"""
    transform = ax.get_xaxis_transform()
    for left, right, label, color in [
        (-0.45, inflammation_columns - 0.55, '炎症', BLUE),
        (inflammation_columns - 0.45, columns - 0.55, '纤维化', PANEL_WARM),
    ]:
        ax.plot([left, right], [1.12, 1.12], transform=transform, color=color, lw=1, clip_on=False)
        ax.text(
            (left + right) / 2,
            1.14,
            label,
            transform=transform,
            ha='center',
            va='bottom',
            color=color,
            fontsize=9,
            fontweight='bold',
        )


def draw_correlation_key(fig, dots, left):
    """为整张图添加统一的相关系数色标。"""
    cax = fig.add_axes((left, 0.125, 0.36, 0.025))
    bar = fig.colorbar(dots, cax=cax, orientation='horizontal', ticks=[-1, -0.5, 0, 0.5, 1])
    bar.ax.tick_params(labelsize=9)
    fig.text(left + 0.385, 0.1375, 'Spearman 相关系数 ρ，圆点越大，相关越强',
             fontsize=10, va='center')
