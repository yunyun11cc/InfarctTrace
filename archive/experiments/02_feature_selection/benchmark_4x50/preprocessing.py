"""100% 端到端折内无泄露预处理与分层交叉验证划分。

严格保证以下所有步骤仅依赖每一折训练集（train_idx），测试折（test_idx）仅做前向变换：
1. 训练折基因平均有效长度估计与逐文库长度缩放 log2(CPM + 1) 计算；
2. 训练折低表达过滤（至少 2 个训练文库计数 >= 10）；
3. 训练折无监督高变基因初筛（Top-3,907 HVG，不使用任何标签或测试集信息）；
4. 训练折 D0 基线均值中心化（x - mean(D0_train)）与无均值重中心化的训练标准差缩放（with_mean=False）。
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.preprocessing import StandardScaler

from .config import (
    BASELINE_DAY,
    EXPECTED_DAY_COUNTS,
    FOLDS,
    HVG_TOP_N,
    MIN_COUNT,
    MIN_TRAIN_LIBRARIES,
    NEGATIVE_DAYS,
    POSITIVE_DAYS,
    SEED,
    STAGE1_OUT,
)


@dataclass(frozen=True)
class RawDiscoveryCohort:
    """GSE252027 主分析纳入的 22 份成纤维细胞文库原始定量数据。"""

    sample_ids: tuple[str, ...]
    gene_ids: np.ndarray
    days: np.ndarray
    labels: np.ndarray
    strata: np.ndarray
    tpm: np.ndarray
    effective_length: np.ndarray
    num_reads: np.ndarray


@dataclass(frozen=True)
class FoldPreparedData:
    """单折严格无泄露预处理后的训练与测试矩阵及元数据。"""

    x_train: np.ndarray
    x_test: np.ndarray
    y_train: np.ndarray
    y_test: np.ndarray
    hvg_gene_indices: np.ndarray
    expressed_gene_indices: np.ndarray
    n_expressed_train: int
    n_d0_train: int
    n_d0_test: int


def load_raw_discovery_cohort(stage1_dir=STAGE1_OUT) -> RawDiscoveryCohort:
    """读取阶段 01 样本纳入表与逐文库原始定量矩阵（51,029 基因 × 22 文库）。"""
    inclusion_path = stage1_dir / 'tables' / 'sample_inclusion.csv'
    matrices_dir = stage1_dir / 'matrices'

    meta = pd.read_csv(inclusion_path)
    included = meta.loc[meta['主分析纳入'].eq('是')].copy()
    included = included.reset_index(drop=True)

    sample_ids = tuple(included['GSM编号'].tolist())
    days = included['时间点（天）'].to_numpy(dtype=int)

    day_counts = {int(k): int(v) for k, v in pd.Series(days).value_counts().sort_index().items()}
    if day_counts != EXPECTED_DAY_COUNTS:
        raise ValueError(f'纳入样本时间点分布异常：{day_counts} != {EXPECTED_DAY_COUNTS}')

    all_valid_days = set(POSITIVE_DAYS) | set(NEGATIVE_DAYS)
    if set(day_counts.keys()) != all_valid_days:
        raise ValueError('存在未定义标签归属的时间点')

    labels = np.isin(days, POSITIVE_DAYS).astype(int)
    if int(labels.sum()) != 10 or int((1 - labels).sum()) != 12:
        raise ValueError('二分类正负样本数应为 10 (D3+D7+D14) vs 12 (D0+D1+D28)')

    # 分层键兼顾二分类标签平衡与 D0 参照样本均匀分布：
    # 0 -> D0 基线负类 (n=4)，1 -> D1+D28 非活跃负类 (n=8)，2 -> D3+D7+D14 活跃正类 (n=10)
    # 每类样本数均 >= 4，确保 4 折划分无警告，且每折恒含 3 个训练 D0 与 1 个测试 D0。
    strata = np.where(days == BASELINE_DAY, 0, np.where(labels == 0, 1, 2))

    tpm_df = pd.read_csv(matrices_dir / 'FB_TPM.tsv.gz', sep='\t', index_col=0)[list(sample_ids)]
    eff_df = pd.read_csv(matrices_dir / 'FB_EffectiveLength.tsv.gz', sep='\t', index_col=0)[list(sample_ids)]
    num_df = pd.read_csv(matrices_dir / 'FB_NumReads.tsv.gz', sep='\t', index_col=0)[list(sample_ids)]

    if not (tpm_df.index.equals(eff_df.index) and tpm_df.index.equals(num_df.index)):
        raise ValueError('原始定量矩阵基因索引不一致')

    return RawDiscoveryCohort(
        sample_ids=sample_ids,
        gene_ids=tpm_df.index.to_numpy(dtype=str),
        days=days,
        labels=labels,
        strata=strata,
        tpm=np.ascontiguousarray(tpm_df.to_numpy(dtype=float)),
        effective_length=np.ascontiguousarray(eff_df.to_numpy(dtype=float)),
        num_reads=np.ascontiguousarray(num_df.to_numpy(dtype=float)),
    )


def make_cv_splits(cohort: RawDiscoveryCohort, repeats: int, seed: int = SEED):
    """生成固定随机种子的 4×repeats 重复分层交叉验证下标列表。"""
    splitter = RepeatedStratifiedKFold(n_splits=FOLDS, n_repeats=int(repeats), random_state=int(seed))
    dummy = np.zeros(len(cohort.labels), dtype=np.int8)
    return [(np.asarray(tr, dtype=int), np.asarray(te, dtype=int)) for tr, te in splitter.split(dummy, cohort.strata)]


def prepare_fold_matrices(
    cohort: RawDiscoveryCohort,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    *,
    min_count: int = MIN_COUNT,
    min_train_libs: int = MIN_TRAIN_LIBRARIES,
    hvg_top_n: int = HVG_TOP_N,
) -> FoldPreparedData:
    """在单折内部严格基于 train_idx 完成长度缩放、log2(CPM+1)、低表达过滤、HVG 初筛与 D0 锚定标准化。"""
    train_idx = np.asarray(train_idx, dtype=int)
    test_idx = np.asarray(test_idx, dtype=int)
    if np.intersect1d(train_idx, test_idx).size > 0:
        raise ValueError('训练集与测试集存在重叠样本，违反防泄露约束！')

    # 1. 仅用训练折估计各基因平均有效长度，再对训练折和测试折逐文库独立换算计数与 log2(CPM+1)
    mean_eff_len_train = cohort.effective_length[:, train_idx].mean(axis=1, keepdims=True)

    u_train = cohort.tpm[:, train_idx] * mean_eff_len_train
    u_train_sum = u_train.sum(axis=0, keepdims=True)
    reads_train_sum = cohort.num_reads[:, train_idx].sum(axis=0, keepdims=True)
    counts_train = np.rint(u_train * (reads_train_sum / u_train_sum))
    log_cpm_train = np.log2((u_train / u_train_sum) * 1e6 + 1.0)

    u_test = cohort.tpm[:, test_idx] * mean_eff_len_train
    u_test_sum = u_test.sum(axis=0, keepdims=True)
    log_cpm_test = np.log2((u_test / u_test_sum) * 1e6 + 1.0)

    # 2. 仅基于训练折执行无监督低表达过滤
    expressed_mask = (counts_train >= min_count).sum(axis=1) >= min_train_libs
    expressed_indices = np.flatnonzero(expressed_mask)
    if expressed_indices.size < hvg_top_n:
        raise ValueError(
            f'训练折通过低表达过滤基因数 ({expressed_indices.size}) 小于目标 HVG 数 ({hvg_top_n})'
        )

    # 3. 仅基于训练折 log2(CPM+1) 方差无监督选取 Top-3,907 高变基因（稳定排序按原始基因顺序破并列）
    expr_train = log_cpm_train[expressed_indices, :]
    gene_variances = expr_train.var(axis=1, ddof=1)
    order = np.lexsort((expressed_indices, -gene_variances))[:hvg_top_n]
    # 恢复升序全局下标，保持矩阵列序一致可追溯
    order = np.sort(order)
    hvg_global_indices = expressed_indices[order]

    raw_x_train = log_cpm_train[hvg_global_indices, :].T  # (n_train, hvg_top_n)
    raw_x_test = log_cpm_test[hvg_global_indices, :].T    # (n_test, hvg_top_n)

    # 4. 仅用训练折内的 D0 文库计算基线均值向量，做 (x - mean(D0_train)) 差分后再仅按训练集标准差缩放
    d0_train_mask = cohort.days[train_idx] == BASELINE_DAY
    n_d0_train = int(d0_train_mask.sum())
    n_d0_test = int((cohort.days[test_idx] == BASELINE_DAY).sum())
    if n_d0_train < 1:
        raise ValueError('训练折中不含 D0 基线样本，无法执行折内 D0 基准中心化')

    d0_mean_train = raw_x_train[d0_train_mask].mean(axis=0, keepdims=True)
    delta_train = raw_x_train - d0_mean_train
    delta_test = raw_x_test - d0_mean_train

    scaler = StandardScaler(with_mean=False, with_std=True).fit(delta_train)
    x_train = np.ascontiguousarray(scaler.transform(delta_train), dtype=float)
    x_test = np.ascontiguousarray(scaler.transform(delta_test), dtype=float)

    return FoldPreparedData(
        x_train=x_train,
        x_test=x_test,
        y_train=cohort.labels[train_idx].copy(),
        y_test=cohort.labels[test_idx].copy(),
        hvg_gene_indices=hvg_global_indices,
        expressed_gene_indices=expressed_indices,
        n_expressed_train=int(expressed_indices.size),
        n_d0_train=n_d0_train,
        n_d0_test=n_d0_test,
    )
