"""8 模型统一基因筛选与 AG-NSGA-II 基准实验配置。"""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
STAGE1_OUT = ROOT / 'archive' / 'outputs' / '01_preprocessing_differential'

# 既有 7 模型只读产物目录（严禁修改）
BASELINE_4X50_OUT = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'benchmark_4x50'
MEFS_OUT = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'repro_pr2026_mefs'
GOTABPFN_OUT = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'repro_icml2026_gotabpfn'

# 本实验独立输出目录
DEFAULT_OUTPUT_DIR = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'benchmark_8models_nsga2'

# 100% 复用 benchmark_4x50 考场协议
FOLDS = 4
DEFAULT_REPEATS = 50
SEED = 252027
TOP_K = 8
EVAL_LOGISTIC_C = 1.0
DEFAULT_JOBS = 12

# 8 种参与最终筛选的模型顺序、显示名与科研配色
ALL_8_METHODS = (
    'LASSO',
    'ElasticNet',
    'RandomForest',
    'SVM_RFE',
    'Graph_EN',
    'PR2026_EFS_IA',
    'GOTabPFN_Top8_Loading',
    'AG_NSGA_II',
)

BASELINE_5_METHODS = (
    'LASSO',
    'ElasticNet',
    'RandomForest',
    'SVM_RFE',
    'Graph_EN',
)

METHOD_LABELS = {
    'LASSO': 'LASSO',
    'ElasticNet': 'Elastic Net',
    'RandomForest': 'Random Forest',
    'SVM_RFE': 'SVM-RFE',
    'Graph_EN': 'Graph-EN',
    'PR2026_EFS_IA': 'PR2026 EFS-IA',
    'GOTabPFN_Top8_Loading': 'GOTabPFN Top-8 (Loading)',
    'AG_NSGA_II': 'AG-NSGA-II',
}

METHOD_SHORT_LABELS = {
    'LASSO': 'LASSO',
    'ElasticNet': 'Elastic Net',
    'RandomForest': 'RF',
    'SVM_RFE': 'SVM-RFE',
    'Graph_EN': 'Graph-EN',
    'PR2026_EFS_IA': 'EFS-IA',
    'GOTabPFN_Top8_Loading': 'GOTabPFN',
    'AG_NSGA_II': 'AG-NSGA-II',
}

METHOD_SOURCES = {
    'LASSO': 'benchmark_4x50',
    'ElasticNet': 'benchmark_4x50',
    'RandomForest': 'benchmark_4x50',
    'SVM_RFE': 'benchmark_4x50',
    'Graph_EN': 'benchmark_4x50',
    'PR2026_EFS_IA': 'repro_pr2026_mefs',
    'GOTabPFN_Top8_Loading': 'repro_icml2026_gotabpfn',
    'AG_NSGA_II': 'benchmark_8models_nsga2',
}

METHOD_COLORS = {
    'LASSO': '#4F6D7A',
    'ElasticNet': '#2A6F97',
    'RandomForest': '#B55239',
    'SVM_RFE': '#6C5B7B',
    'Graph_EN': '#0E7C7B',
    'PR2026_EFS_IA': '#D97706',
    'GOTabPFN_Top8_Loading': '#7C3AED',
    'AG_NSGA_II': '#C0392B',
}

# AG-NSGA-II 固定超参数（全部折内零泄露执行）
AG_N_CLUSTERS = 250           # 折内凝聚聚类压缩后的候选维度（200-300 维）
AG_LINKAGE_METHOD = 'average' # 相关距离 1 - |r| 上的 UPGMA 平均连接凝聚聚类
NSGA2_MAX_GENES = 8           # 染色体硬约束：1 <= |S| <= 8
NSGA2_POP_SIZE = 72           # 种群规模
NSGA2_N_GEN = 40              # 演化代数
NSGA2_CROSSOVER_PROB = 0.90   # 交叉概率
NSGA2_MUTATION_PROB = 0.35    # 变异概率
NSGA2_INNER_CV_FOLDS = 4      # 折内内部适应度分层交叉验证折数
NSGA2_INNER_CV_REPEATS = 3    # 折内内部适应度分层交叉验证重复次数（共 12 次内折评估）
NSGA2_INNER_L2_C = 1.0        # 折内适应度固定轻量线性分类器（L2 LogisticRegression, C=1.0）
