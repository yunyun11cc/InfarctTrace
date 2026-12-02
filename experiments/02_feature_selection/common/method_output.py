"""将四个选择器在联合排序和文库扰动中的结果单独导出。

读取内存中的 feature_ranking 表，写入各方法的 TSV 和频率图。
"""

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd

from .plot_style import UNION_METHODS, configure_style
from ..config import TOP_K


METHOD_STEMS = {
    '均值差': 'm01_vst_mean_diff',
    'LASSO': 'm02_lasso',
    'ElasticNet': 'm03_elastic_net',
    '随机森林': 'm04_random_forest',
}


def write_method_outputs(ranking, output, method):
    """导出一个方法的全队列得分、入选标记和配对排除入选频率。"""
    stem = METHOD_STEMS[method]
    columns = ['基因符号', f'{method}全样本分数', f'{method}全样本入选', f'{method}入选频率']
    tables = output / 'tables'
    tables.mkdir(parents=True, exist_ok=True)
    table = ranking[columns].copy()
    table.to_csv(tables / f'{stem}.tsv', sep='\t', encoding='utf-8-sig', float_format='%.10g')
    plot_method_frequency(table, output, method)


def plot_method_figures(output):
    """直接读取已保存的逐方法得分和入选频率，重绘四张方法图。"""
    for method, stem in METHOD_STEMS.items():
        table = pd.read_csv(output / 'tables' / f'{stem}.tsv', sep='\t', index_col='基因ID')
        plot_method_frequency(table, output, method)


def plot_method_frequency(table, output, method):
    """绘制单个方法入选频率最高的基因。"""
    label, color, _ = UNION_METHODS[method]
    score = f'{method}全样本分数'
    frequency = f'{method}入选频率'
    # 同频率时按绝对分数和基因 ID 决定展示顺序，不修改原联合排序。
    ranked = table.assign(绝对分数=table[score].abs()).sort_values(
        [frequency, '绝对分数', '基因ID'], ascending=[False, False, True]
    )
    top = ranked.head(TOP_K).iloc[::-1]
    symbols = top['基因符号'].fillna(top.index.to_series())
    figures = output / 'figures'
    figures.mkdir(parents=True, exist_ok=True)
    with plt.rc_context():
        configure_style()
        fig, ax = plt.subplots(figsize=(6.6, 5.6), layout='constrained')
        order = range(len(top))
        ax.barh(order, top[frequency], color=color)
        ax.set(
            yticks=order,
            yticklabels=symbols,
            xlim=(0, 1),
            xlabel='配对删减文库的入选频率',
            title=label,
        )
        ax.xaxis.set_major_formatter(PercentFormatter(1))
        fig.savefig(figures / f'{METHOD_STEMS[method]}.png', dpi=200)
        plt.close(fig)
