"""PR 2026 (Ding et al.) 多层次集成特征选择（MEFS）复现配置。

严格隔离于既有 benchmark_4x50 产物目录，所有输出写入
archive/outputs/02_feature_selection/repro_pr2026_mefs/。
"""

from importlib import import_module
from pathlib import Path

bench_config = import_module('archive.experiments.02_feature_selection.benchmark_4x50.config')


ROOT = bench_config.ROOT
BENCHMARK_OUT_DIR = bench_config.DEFAULT_OUTPUT_DIR
DEFAULT_OUTPUT_DIR = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'repro_pr2026_mefs'

# 与 benchmark_4x50 完全一致的 CV 与下游评估口径
FOLDS = bench_config.FOLDS
DEFAULT_REPEATS = bench_config.DEFAULT_REPEATS
SEED = bench_config.SEED
TOP_K = bench_config.TOP_K
DEFAULT_JOBS = bench_config.DEFAULT_JOBS
EVAL_LOGISTIC_C = bench_config.EVAL_LOGISTIC_C

# PR 2026 MEFS 核心超参数（经确认的方案 A 口径）
PRESELECT_TOP_N = 300         # Section 4.2 折内无泄露单变量 F-score 预筛至 300 维
ELM_HIDDEN_L = 200            # Table 7 推荐隐层节点数 L = 200
ELM_INIT_M = 100              # 初始随机投影空间数 M = 100
CPSC_SELECT_M1 = 20           # 样本层 CPSC 筛选数 m1 = 20
KERNEL_SELECT_M2 = 5          # 核层谱多样性筛选数 m2 = 5（Table 6 推荐）
LSKELM_C = 1.0                # 最小二乘核 ELM 正则化系数 C = 1.0（防止奇异矩阵）
DPC_DC_PCT_SAMPLE = 20.0      # 第一级 DPC（N=16-17）高斯核截断距离分位数（%）
DPC_DC_PCT_SPACE = 5.0        # 第二级 DPC（M=100）高斯核截断距离分位数（%）
EFS_IA_SUBSET_N = 30          # EFS-IA 交集聚合每个基选择器截取的排名长度（对齐 Fig. 3）

# 本次复现的全部 3 个聚合变体（EFS-RA 为论文最优主代表）
MEFS_METHODS = (
    'PR2026_EFS_RA',
    'PR2026_EFS_SA',
    'PR2026_EFS_IA',
)

MEFS_PRIMARY_METHOD = 'PR2026_EFS_RA'

MEFS_LABELS = {
    'PR2026_EFS_RA': 'PR2026 EFS-RA',
    'PR2026_EFS_SA': 'PR2026 EFS-SA',
    'PR2026_EFS_IA': 'PR2026 EFS-IA',
}

MEFS_COLORS = {
    'PR2026_EFS_RA': '#D95F02',
    'PR2026_EFS_SA': '#E6AB02',
    'PR2026_EFS_IA': '#E7298A',
}

# 6 方法主对比（5 基线 + PR2026 主代表 EFS-RA）与 8 方法全量对比
ALL_BASELINE_METHODS = bench_config.METHODS
ALL_METHOD_LABELS = {**bench_config.METHOD_LABELS, **MEFS_LABELS}
ALL_METHOD_COLORS = {**bench_config.METHOD_COLORS, **MEFS_COLORS}
