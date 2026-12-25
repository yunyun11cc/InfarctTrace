"""实验一配置与输入路径定义（只读归档输入，独立输出目录）。"""

from __future__ import annotations

import hashlib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]

# 只读历史归档输入（严禁修改）
STAGE01_OUTPUT = REPO_ROOT / "archive" / "outputs" / "01_preprocessing_differential"
VST_PATH = STAGE01_OUTPUT / "matrices" / "timecourse_vst.tsv.gz"
UNION_PATH = STAGE01_OUTPUT / "tables" / "d3_d7_union.tsv"
SAMPLES_PATH = STAGE01_OUTPUT / "tables" / "discovery_samples.csv"
INCLUSION_PATH = STAGE01_OUTPUT / "tables" / "sample_inclusion.csv"

# 默认独立输出目录
DEFAULT_OUTPUT_DIR = (
    REPO_ROOT
    / "outputs"
    / "02_feature_selection"
    / "exploratory"
    / "GSE252027"
    / "association_uncertainty_v1"
)

# 实验参数（严格对应开题报告探索性预实验设计）
SEED = 42
N_RESAMPLES = 100
RESAMPLE_FRACTION = 0.5
ACTIVE_DAYS = (3, 7, 14)
INACTIVE_DAYS = (0, 1, 28)
ALL_DAYS = (0, 1, 3, 7, 14, 28)

ALPHAS = (0.0, 0.5, 1.0, 1.5, 2.0)
MAIN_ALPHA = 1.0
TOP_N_HEATMAP = 50
TOP_HIGH_UNC_PAIRS = 100

# 描述性区间与参考阈值（不作为正式算法阈值）
STRONG_THRESHOLDS = (0.7, 0.8, 0.9)
REF_CORR_THRESHOLD = 0.7
REF_SD_THRESHOLD = 0.2
DETAIL_CORR_BINS = (0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0)
FIG3_CORR_BINS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    """计算文件 SHA-256 校验值用于可复现来源追踪。"""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()
