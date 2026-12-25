"""实验二配置：数据来源、聚类截断距离、5 种特征选择器与随机模块对照参数。"""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]

# 默认独立输出目录
DEFAULT_OUTPUT_DIR = (
    REPO_ROOT
    / "outputs"
    / "02_feature_selection"
    / "exploratory"
    / "GSE252027"
    / "module_substitution_v1"
)

# 实验一元数据（用于交叉核对样本量、基因数及 SHA-256 一致性）
EXP1_METADATA_PATH = (
    REPO_ROOT
    / "outputs"
    / "02_feature_selection"
    / "exploratory"
    / "GSE252027"
    / "association_uncertainty_v1"
    / "reports"
    / "run_metadata.json"
)

# 重复分层交叉验证与选择预算
SEED = 42
N_SPLITS = 4
N_REPEATS = 50
TOTAL_FOLDS = N_SPLITS * N_REPEATS
TOP_K = 8
DEFAULT_JOBS = 8

# 参考模块层次聚类参数（Average Linkage，D = 1 - |r|）
MAIN_CUTOFF = 0.3
SENSITIVITY_CUTOFFS = (0.2, 0.3, 0.4)

# 随机模块对照参数
N_RANDOM_PERMS = 1000
RANDOM_PERM_SEED = 1042

# 特征选择方法（按优先级排列：LASSO 与 Elastic Net 为第一优先级，后三者一并完成）
METHODS = ("LASSO", "ElasticNet", "RandomForest", "SVM_RFE", "Graph_EN")
METHOD_LABELS = {
    "LASSO": "LASSO",
    "ElasticNet": "Elastic Net",
    "RandomForest": "Random Forest",
    "SVM_RFE": "SVM-RFE",
    "Graph_EN": "Graph-EN",
}
METHOD_COLORS = {
    "LASSO": "#4F6D7A",
    "ElasticNet": "#1D4ED8",
    "RandomForest": "#B55239",
    "SVM_RFE": "#6C5B7B",
    "Graph_EN": "#0F766E",
}

# 与 archive/experiments/02_feature_selection/benchmark_4x50/config.py 严格一致的模型超参数
LOGISTIC_C = 1.0
LASSO_L1_RATIO = 1.0
ELASTIC_NET_L1_RATIO = 0.5
SAGA_MAX_ITER = 25_000
SAGA_TOL = 1e-4

RF_N_ESTIMATORS = 512
RF_MAX_FEATURES = "sqrt"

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

# 第 4.5 节预设替代选择模块筛选条件（仅用于标识，不事后放宽）
STRICT_MIN_MODULE_FREQ = 0.60
STRICT_MAX_GENE_FREQ = 0.50
STRICT_MIN_ACTIVE_MEMBERS = 2
