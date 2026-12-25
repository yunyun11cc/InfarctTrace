"""4×50 无泄露特征选择器基准对比实验配置。"""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
STAGE1_OUT = ROOT / 'archive' / 'outputs' / '01_preprocessing_differential'
DEFAULT_OUTPUT_DIR = ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'benchmark_4x50'

# 样本时间窗口与标签口径（经确认：活跃转换期 D3+D7+D14 vs 基线/非活跃期 D0+D1+D28）
EXPECTED_DAY_COUNTS = {0: 4, 1: 4, 3: 2, 7: 4, 14: 4, 28: 4}
POSITIVE_DAYS = (3, 7, 14)
NEGATIVE_DAYS = (0, 1, 28)
BASELINE_DAY = 0

# 100% 端到端折内预处理参数
MIN_COUNT = 10
MIN_TRAIN_LIBRARIES = 2
HVG_TOP_N = 3907

# 交叉验证与特征选择固定规模
FOLDS = 4
DEFAULT_REPEATS = 50
SEED = 252027
TOP_K = 8
DEFAULT_JOBS = 8

# 5 种主流特征选择器（去除原 VST 均值差）
METHODS = (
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
}

METHOD_COLORS = {
    'LASSO': '#4F6D7A',
    'ElasticNet': '#2A6F97',
    'RandomForest': '#B55239',
    'SVM_RFE': '#6C5B7B',
    'Graph_EN': '#0E7C7B',
}

# 模型超参数（固定标准参数以确保跨折纯粹评估数据扰动稳定性，无测试集参与）
LOGISTIC_C = 1.0
LASSO_L1_RATIO = 1.0
ELASTIC_NET_L1_RATIO = 0.5
SAGA_MAX_ITER = 25_000
SAGA_TOL = 1e-4

RF_N_ESTIMATORS = 512
RF_MAX_FEATURES = 'sqrt'

SVM_C = 1.0
SVM_MAX_ITER = 10_000
SVM_RFE_COARSE_STOP = 64
SVM_RFE_COARSE_FRAC = 0.20
SVM_RFE_MID_STOP = 24
SVM_RFE_MID_STEP = 4

GRAPH_C = 1.0
GRAPH_L1_RATIO = 0.5
GRAPH_LAMBDA = 1.0
GRAPH_KNN = 15
GRAPH_MIN_CORR = 0.5
GRAPH_MAX_ITER = 4_000
GRAPH_TOL = 1e-6

EVAL_LOGISTIC_C = 1.0
EVAL_MAX_ITER = 5_000
