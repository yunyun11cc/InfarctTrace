# InfarctTrace

InfarctTrace 以小鼠心肌梗死后心脏成纤维细胞时序转录组 **GSE252027**（$n = 22$）为发现队列，围绕**高维小样本（HDLSS）特征选择稳定性优化**与**心梗后炎症向纤维化转变关键基因筛选**开展研究。独立成纤维细胞芯片 **GSE111059**、全心组织 RNA-seq **GSE236374** 与单细胞数据 **GSE163465** 用于跨队列表达复核和细胞定位，计算分析交付稳健筛选方法、候选排序及多维表达证据，后续湿实验验证由医学合作方完成。

## 从数据到结果

1. [下载数据](scripts/README.md) — 配置环境，运行下载脚本并校验源文件。
2. [数据说明](datasets/README.md) — 了解数据来源、采样分组、文件格式和分析注释。
3. [实验总览](experiments/README.md) — 查看各阶段的输入、交付物、执行状态和后续计划。
4. [输出索引](docs/outputs.md) — 按实验查找矩阵、统计表、图片与报告。
5. [课题规划与痛点剖析](docs/idea.md) · [HDLSS 精读清单](docs/hdlss-reading-list.md) — 查看高维小样本理论分析、前沿文献与后续算法优化路线。

## 项目结构

```text
InfarctTrace/
├── scripts/                                # 下载及源文件校验
│   └── download_data.py
├── datasets/                               # 分析输入
│   ├── GSE252027/                          # 发现队列（成纤维细胞时序 RNA-seq）
│   │   ├── metadata/                       # 样本表、分组与归档检查
│   │   └── original/                       # 下载后在本地生成的定量归档
│   ├── GSE111059/                          # 外部验证集 1：成纤维细胞芯片
│   ├── GSE236374/                          # 外部验证集 2：全心组织 RNA-seq
│   ├── GSE163465/                          # 补充单细胞队列（心脏 CD45⁺ 富集）
│   └── annotation/                         # 本地基因与通路注释
├── experiments/                            # 分阶段组织分析代码和说明
│   ├── 01_preprocessing_differential/      # 质控、标准化、差异、候选窗口与富集
│   │   ├── main.py
│   │   └── docs/
│   ├── 02_feature_selection/               # 特征筛选、重采样、生物学互证与无泄露基准
│   │   ├── main.py
│   │   ├── methods/
│   │   ├── bio_validation/
│   │   ├── benchmark_4x50/                 # 5 种主流选择器的 4×50 端到端零泄露基准
│   │   └── docs/
│   ├── 03_external_validation/             # 外部队列清洗、评估及单细胞定位
│   │   ├── main.py
│   │   └── docs/
│   └── 04_prioritization/                  # 候选优选（待定，接入优化算法后交付）
├── outputs/                                # 各阶段的工程产物
│   ├── 01_preprocessing_differential/      # 矩阵、差异统计、富集与质控图
│   ├── 02_feature_selection/
│   │   ├── intersection_6/                 # 6 文库 D3/D7 交集基线
│   │   ├── intersection_22/                # 22 文库 D3/D7 交集基线
│   │   ├── union_22/                       # 22 文库并集筛选、重采样与生物学互证
│   │   └── benchmark_4x50/                 # 5 种主流选择器 4×50 零泄露基准性能与稳定性
│   └── 03_external_validation/
│       ├── preprocessing/                  # 外部队列清洗
│       ├── evaluation/                     # 表达与 ROC 评估
│       ├── single_cell/                    # 单细胞定位
│       └── summary/                        # 跨队列汇总
├── provenance/                             # 数据来源、下载清单与 SHA-256
├── papers/                                 # 论文元数据和参考文献
├── docs/                                   # 课题规划、文献清单、数据指南与数学原理
│   ├── idea.md                             # HDLSS 理论剖析、算法路线与论文规划
│   ├── hdlss-reading-list.md               # 2024–2026 HDLSS 痛点与精读文献清单
│   ├── guides/
│   ├── math/
│   └── outputs.md                          # 产物索引
├── pyproject.toml                          # Python 版本要求与依赖声明
└── uv.lock                                 # 锁定的 Python 依赖版本
```

## 实验框架与当前进度

**01 发现队列预处理与差异分析 → 02 特征筛选与零泄露基准诊断 → 03 外部队列与单细胞验收 → 算法优化（前端大矩阵重构与可解释反推）→ 04 候选优选**。

| 阶段 | 模块入口 | 核心交付物 | 状态 |
|---|---|---|---|
| 01 | [预处理与差异分析](experiments/01_preprocessing_differential/docs/README.md) | 22 文库质控、VST/归一化矩阵、全时段差异（LRT/Wald）与 GO/KEGG/GSEA 富集 | Completed |
| 02 | [特征筛选](experiments/02_feature_selection/docs/README.md) · [4×50 零泄露基准](experiments/02_feature_selection/benchmark_4x50/docs/README.md) | D3/D7 交并集排序、ssGSEA 相关性、Bootstrap 稳定性；5 大主流模型 100% 零泄露 4×50 基准诊断 | Completed |
| 03 | [外部队列验证](experiments/03_external_validation/docs/README.md) | `GSE111059` 与 `GSE236374` 清洗/表达/ROC/共表达、`GSE163465` 单细胞定位与跨队列汇总 | Completed |
| 04 | [候选优选](experiments/04_prioritization/README.md) | 接入后续高维小样本算法优化后的最终候选排序、入选依据与证据摘要 | Pending |

## 最新核心结果摘要

### 1. 阶段 02 零泄露基准诊断（`benchmark_4x50`）

针对 `GSE252027` 主分析 22 份文库，按活跃重塑期（`D3 + D7 + D14`, $n=10$）对基线/非活跃期（`D0 + D1 + D28`, $n=12$），从原始定量出发执行 **100% 端到端折内预处理**（折内计数换算、低表达过滤、Top-3,907 无监督 HVG、折内 D0 基线锚定标准化与折内构图），在 **50 次重复 × 4 折分层交叉验证（200 折）** 下评估 5 种主流特征选择器（每折选 Top-8，统一固定 L2 逻辑回归评估）。 [详细说明](experiments/02_feature_selection/benchmark_4x50/docs/README.md) · [性能表](outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_performance.tsv) · [稳定性表](outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_stability.tsv)

| 特征选择器 | 200 折 Accuracy ± SD | 200 折 AUROC ± SD | 两两 Jaccard | Nogueira 稳定性 [95% CI] | 累计不同基因数 | 入选率 ≥ 80% 基因数 |
|---|---:|---:|---:|---:|---:|---:|
| LASSO | 0.960 ± 0.092 | 0.992 ± 0.039 | 0.225 ± 0.145 | 0.344 [0.322, 0.367] | 106 | 0 |
| Elastic Net | 0.949 ± 0.098 | 0.993 ± 0.041 | 0.222 ± 0.136 | 0.343 [0.324, 0.363] | 102 | 0 |
| Random Forest | 0.946 ± 0.089 | 0.993 ± 0.033 | 0.026 ± 0.043 | 0.046 [0.041, 0.050] | 341 | 0 |
| SVM-RFE | **0.968 ± 0.077** | **0.994 ± 0.038** | 0.169 ± 0.109 | 0.274 [0.253, 0.295] | 193 | 1 |
| Graph-EN | 0.958 ± 0.090 | **0.994 ± 0.032** | **0.240 ± 0.163** | **0.361 [0.335, 0.387]** | **97** | 0 |

结果定量揭示了高维小样本转录组中的**“高分类精度、低特征稳定性”解耦痛点**：所有方法 AUROC 均达 `0.992–0.994`，但跨折 Nogueira 稳定性全部落入低稳定区（`< 0.40`），构成了后续**前端大矩阵结构化重构与可解释特征反推算法**的公平基准线（详见 [docs/idea.md](docs/idea.md)）。

### 2. 早期基线筛选（`union_22`）与阶段 03 跨队列验收平台

- **阶段 02 `union_22` 基线**：基于 3,907 个 D3/D7 并集差异基因（D7 vs 非 D7）形成 9 基因冻结候选表 [frozen_candidates.tsv](outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)，完整记录了 ssGSEA 相关性、200 折 CV 与 1,000 次 Bootstrap 稳定性。[阶段 02 结果解读](experiments/02_feature_selection/docs/results.md)
- **阶段 03 跨队列与单细胞验收**：9 个冻结候选中，6 个（`Cthrc1`、`Postn`、`Wisp1`、`Cemip`、`Kif26b`、`C1qtnf3`）在 `GSE111059` 和 `GSE236374` 双队列均达 `BH q < 0.05` 且单细胞定位于成纤维样群；`Col24a1` 通过双队列原始 `P < 0.05`；`Cxadr` 在全心队列方向相反；`Mrc1` 在单细胞中确认为巨噬/髓系来源。这套验证流程已作为后续优化算法的**下游多维验收考场**。[阶段 03 结果解读](experiments/03_external_validation/docs/results.md) · [跨队列汇总表](outputs/03_external_validation/summary/tables/cross_cohort_validation.tsv)

## 快速复现

所有命令在仓库根目录通过 `uv` 运行（依赖锁定在 [pyproject.toml](pyproject.toml) 与 [uv.lock](uv.lock)）：

```sh
# 同步锁定环境
uv sync --locked

# 复现 5 种主流特征选择器的 4×50 零泄露基准实验
uv run --locked python experiments/02_feature_selection/benchmark_4x50/main.py --repeats 50 --jobs 8

# 复现阶段 02 22 文库并集基线
uv run --locked python experiments/02_feature_selection/main.py --steps selection resampling ssgsea figures

# 复现阶段 03 外部队列验证
uv run --locked python experiments/03_external_validation/main.py --steps evaluate visualize single-cell summary
```

## 参考与文档

- [课题顶层规划与理论剖析](docs/idea.md) — HDLSS 研究现状、极小样本失效机理、前端大矩阵重构路线与双轨论文框架。
- [HDLSS 痛点与精读文献清单](docs/hdlss-reading-list.md) — 2024–2026 顶会/顶刊痛点整理与 8 篇代表文献清单。
- [项目文档总览](docs/README.md) — 原始实验方案、数据下载指南、阶段 01 数学原理与输出索引。
- [阶段 01 导读](experiments/01_preprocessing_differential/docs/introduction.md) — 阅读样本表、表达矩阵和实验图表。
