"""ICML 2026 (Habib et al.) GOTabPFN 复现实验配置。

严格隔离于既有 benchmark_4x50、union_22 与 repro_pr2026_mefs 产物目录，
所有输出写入 archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/。
"""

from importlib import import_module

bench_config = import_module('archive.experiments.02_feature_selection.benchmark_4x50.config')
mefs_config = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.config')


ROOT = bench_config.ROOT
BENCHMARK_OUT_DIR = bench_config.DEFAULT_OUTPUT_DIR
MEFS_OUT_DIR = mefs_config.DEFAULT_OUTPUT_DIR
DEFAULT_OUTPUT_DIR = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'repro_icml2026_gotabpfn'

# 与 benchmark_4x50 完全一致的 CV 与下游评估口径
FOLDS = bench_config.FOLDS
DEFAULT_REPEATS = bench_config.DEFAULT_REPEATS
SEED = bench_config.SEED
TOP_K = bench_config.TOP_K
DEFAULT_JOBS = bench_config.DEFAULT_JOBS
EVAL_LOGISTIC_C = bench_config.EVAL_LOGISTIC_C
EVAL_MAX_ITER = bench_config.EVAL_MAX_ITER

# GO-LR 超参数（经确认的极小样本固定无泄露配置）
GOLR_K = 2
GOLR_MIN_CLUSTER_SIZE = 4        # 若任意簇样本数 < 4，自动回退为 k=1 全局相关性图
GOLR_METRIC = 'correlation'      # w_ij = 1 - |corr(i, j)|
GOLR_DIRECTION_SELECT = True
GOLR_REFINE_PASSES = 1

# NSC-pSP 超参数（严格保留原论文 Algorithm 2 & Eq. 20-21 公式）
NSC_TAU = 0.99
NSC_M_RULE = 'default'           # M = clip(ceil(2 * d_hat), M_min, min(M_max, m))
NSC_M_MIN = 32
NSC_M_MAX = 512
NSC_BYPASS_M_LEQ = 400
NSC_SEGMENTATION = 'equal_mass'  # 论文 Table 3 最优过渡感知切块
NSC_L_MIN = 8
NSC_ASSUME_STANDARDIZED = True   # benchmark_4x50 已完成折内 D0 锚定与训练 SD 缩放

# 冻结 TabPFN 推理配置
TABPFN_SEED = 42
TABPFN_DEVICE = 'cpu'
TABPFN_DIRECT_HVG_N = 2000       # TabPFN-2.5 推荐上限（折内无监督 HVG 截断直输对照）

# 评测 A：压缩 Token 分类与归因剥离（不输出原始 Top-8 基因名单）
EVAL_A_METHODS = (
    'GOTabPFN_TabPFN',
    'GOTabPFN_L2',
    'TabPFN_Direct_HVG2000',
)

# 评测 B：原始 Top-8 基因反推与稳定性诊断
EVAL_B_METHODS = (
    'GOTabPFN_Top8_Loading',
    'GOTabPFN_Top8_Medoid',
)

GOTABPFN_METHODS = EVAL_A_METHODS + EVAL_B_METHODS

GOTABPFN_LABELS = {
    'GOTabPFN_TabPFN': 'GOTabPFN (Token→TabPFN)',
    'GOTabPFN_L2': 'GOTabPFN (Token→L2)',
    'TabPFN_Direct_HVG2000': 'TabPFN (Raw HVG-2000)',
    'GOTabPFN_Top8_Loading': 'GOTabPFN Top-8 (Loading)',
    'GOTabPFN_Top8_Medoid': 'GOTabPFN Top-8 (Medoid)',
}

GOTABPFN_COLORS = {
    'GOTabPFN_TabPFN': '#7B2CBF',
    'GOTabPFN_L2': '#9D4EDD',
    'TabPFN_Direct_HVG2000': '#5A189A',
    'GOTabPFN_Top8_Loading': '#C77DFF',
    'GOTabPFN_Top8_Medoid': '#3A86FF',
}

ALL_METHOD_LABELS = {
    **bench_config.METHOD_LABELS,
    **mefs_config.MEFS_LABELS,
    **GOTABPFN_LABELS,
}

ALL_METHOD_COLORS = {
    **bench_config.METHOD_COLORS,
    **mefs_config.MEFS_COLORS,
    **GOTABPFN_COLORS,
}
