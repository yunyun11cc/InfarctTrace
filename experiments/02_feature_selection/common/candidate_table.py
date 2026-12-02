"""用冻结候选、Bootstrap 入选频率和通路统计生成阶段三输入。"""

import pandas as pd

from .data_loader import read_ranking
from ..config import CORE_GENES, FROZEN_CANDIDATES_FILE, METHODS, STAGE_ONE


def read_candidate_frequencies(selection_dir):
    """按冻结顺序和 Ensembl ID 提取九个候选的入选频率。"""
    ranking = read_ranking(selection_dir)
    core = ranking.loc[ranking['基因符号'].isin(CORE_GENES), ['基因符号']].reset_index()
    core = core.set_index('基因符号').rename(
        columns={'基因ID': 'gene_id'}
    ).rename_axis('gene')
    if not core.index.is_unique:
        raise ValueError('冻结候选的基因符号必须唯一')
    core = core.loc[list(CORE_GENES)]
    bootstrap = pd.read_csv(
        selection_dir / 'resampling/tables/bootstrap_selection_probability.tsv',
        sep='\t',
        index_col='基因ID',
    )
    frequency_columns = [*METHODS, 'Mean']
    frequencies = core.join(bootstrap[frequency_columns], on='gene_id', validate='one_to_one')
    if not frequencies[frequency_columns].apply(lambda values: values.between(0, 1).all()).all():
        raise ValueError('冻结候选的入选频率缺失或超出 0–1')
    return frequencies


def build_frozen_table(selection_dir, biology_tables, frequencies):
    """保留冻结清单顺序并附上发现队列效应、LRT 和关联通路。"""
    ranking = read_ranking(selection_dir)
    lrt = pd.read_csv(STAGE_ONE / 'tables/timecourse_lrt.tsv.gz', sep='\t', index_col='基因ID')
    pathways = pd.read_csv(biology_tables / 'candidate_pathway_correlations.tsv', sep='\t')
    ids = frequencies['gene_id']
    if (set(ids) != set(pathways['gene_id']) or len(pathways) != 7 * len(CORE_GENES)
            or pathways.groupby('gene_id')['pathway'].nunique().ne(7).any()):
        raise ValueError('冻结候选各需对应七条不同通路')
    associations = pathways.loc[pathways['rho'].gt(0) & pathways['q'].lt(0.05)]
    groups = associations.groupby('gene_id')['group'].agg(frozenset)
    pathway_labels = {
        frozenset(): '未达阈值',
        frozenset(['Inflammation']): '炎症',
        frozenset(['Fibrosis']): '纤维化',
        frozenset(['Inflammation', 'Fibrosis']): '双通路',
    }
    result = pd.DataFrame(
        {
            '基因符号': frequencies.index,
            '基因ID': ids.to_numpy(),
            'D7 - 非D7 均值差': ranking.loc[ids, 'D7减非D7_VST均值差'].to_numpy(),
            'LRT 校正后 P 值': lrt.loc[ids, '校正后P值'].to_numpy(),
            'VST 均值差 Bootstrap 选中率': frequencies['均值差'].to_numpy(),
            'LASSO Bootstrap 选中率': frequencies['LASSO'].to_numpy(),
            'EN Bootstrap 选中率': frequencies['ElasticNet'].to_numpy(),
            'RF Bootstrap 选中率': frequencies['随机森林'].to_numpy(),
            '主要关联通路': [pathway_labels[groups.get(gene_id, frozenset())] for gene_id in ids],
        }
    )
    if result.isna().any().any():
        raise ValueError('冻结候选表存在缺失值')
    return result


def write_candidate_tables(selection_dir, biology_tables):
    """生成候选频率表及供阶段三使用的冻结候选表。"""
    frequencies = read_candidate_frequencies(selection_dir)
    result = build_frozen_table(selection_dir, biology_tables, frequencies)
    frequencies.to_csv(selection_dir / 'resampling/tables/candidate_frequencies.tsv', sep='\t')
    result.to_csv(
        selection_dir / 'tables' / FROZEN_CANDIDATES_FILE, sep='\t', index=False, float_format='%.10g'
    )
