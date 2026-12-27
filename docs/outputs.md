# 实验产物索引

[GSE57338 固定比例降采样](../experiments/02_feature_selection/downsample_gse57338/README.md)已完成。训练样本从 200 降到 20 时，高方差 4,000 基准的平均 Nogueira 从 0.333 降至 0.043。追加严格差异预筛后，n=200 时为 0.599。

[GSE5406 探索性复现](../experiments/02_feature_selection/benchmark_gse5406/README.md)已完成。相较 GSE66360（n=99），五模型平均 Nogueira 从 0.4392 降至 0.3548。两队列类别比例与任务不同，结果仅作描述。

正式实验结果见[正式产物目录](../outputs/README.md)，当前尚无正式运行。

## GSE57338 过程实验

每份说明含实验思路、统计口径、主要结果和图。仅作开发回顾，不含逐折数据或复跑程序。

- [V3 · 预筛、共识分组与代表选择](../outputs/02_feature_selection/exploratory/GSE57338/screen_two_stage_v3_20261225_180741/reports/analysis.md)
- [V5 · 固定排名后逐级缩小候选池](../outputs/02_feature_selection/exploratory/GSE57338/dimension_v5_20261226_004633/reports/analysis.md)
- [V6 · 不同名单的表达子空间](../outputs/02_feature_selection/exploratory/GSE57338/subspace_v6_20261226_192902/reports/analysis.md)
- [V7 · 随机名单与判别得分](../outputs/02_feature_selection/exploratory/GSE57338/prediction_v7_20261226_202311/reports/analysis.md)

## 预实验产物

`archive/outputs/` 按 `archive/experiments/` 的阶段编号和名称组织。产物保存在相应工作流的 `matrices/`、`tables/`、`figures/` 和 `reports/` 中。统计方法和结果解读见各阶段文档；现行课题口径与各归档的适用边界见 [课题统一事实源（SSOT）](research-ssot.md)。

| 阶段 | 输出组织 | 主要产物 |
|---|---|---|
| [01 预处理与差异分析](../archive/experiments/01_preprocessing_differential/docs/README.md) | [`01_preprocessing_differential/`](../archive/outputs/01_preprocessing_differential/)（历史 DESeq2 LRT + 各日对 D0 Wald） | [样本纳入表](../archive/outputs/01_preprocessing_differential/tables/sample_inclusion.csv)、[VST 矩阵](../archive/outputs/01_preprocessing_differential/matrices/timecourse_vst.tsv.gz)、[Wald 表](../archive/outputs/01_preprocessing_differential/tables/timecourse_wald.tsv.gz)、[D3/D7 交集](../archive/outputs/01_preprocessing_differential/tables/d3_d7_intersection.tsv)、[D3/D7 并集](../archive/outputs/01_preprocessing_differential/tables/d3_d7_union.tsv)、[富集汇总](../archive/outputs/01_preprocessing_differential/tables/enrichment_summary.tsv) |
| [02 特征筛选](../archive/experiments/02_feature_selection/docs/README.md) | [`02_feature_selection/`](../archive/outputs/02_feature_selection/) 含历史固定池（`intersection_6`、`intersection_22`、`union_22`）、窗口诊断（`benchmark_4x50`、`repro_pr2026_mefs`、`repro_icml2026_gotabpfn`）、探索对比（`benchmark_8models_nsga2`、`benchmark_8models_nsga2_gse66360`）与历史扩样对照（`benchmark_hdlss_n100/GSE66360`） | **历史固定池**：[并集排序](../archive/outputs/02_feature_selection/union_22/tables/feature_ranking.tsv)、[重采样](../archive/outputs/02_feature_selection/union_22/resampling/)、[冻结候选表](../archive/outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)、[生物学互证](../archive/outputs/02_feature_selection/union_22/bio_validation/)、[图正则实验](../archive/outputs/02_feature_selection/union_22/graph_regularization/)<br>**窗口诊断**：[4×50 性能](../archive/outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_performance.tsv) / [稳定性](../archive/outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_stability.tsv)、[PR 2026 MEFS](../archive/outputs/02_feature_selection/repro_pr2026_mefs/tables/comparison_stability.tsv)、[GOTabPFN 性能汇总](../archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/tables/comparison_performance.tsv) / [稳定性汇总](../archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/tables/comparison_stability.tsv)<br>**8 模型探索与回放**：小鼠 [性能](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/tables/comparison_8models_performance.tsv) / [共识名单](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/tables/final_genes_8models_consensus.tsv) / [回放元数据](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/reports/run_metadata.json)；人类 GSE66360 [性能](../archive/outputs/02_feature_selection/benchmark_8models_nsga2_gse66360/tables/comparison_8models_performance.tsv) / [共识名单](../archive/outputs/02_feature_selection/benchmark_8models_nsga2_gse66360/tables/final_genes_8models_consensus.tsv) / [回放元数据](../archive/outputs/02_feature_selection/benchmark_8models_nsga2_gse66360/reports/run_metadata.json)<br>**历史 n100（开题表 5 来源）**：[GSE66360 性能](../archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/tables/comparison_performance.tsv) / [稳定性](../archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/tables/comparison_stability.tsv) / [摘要](../archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/reports/benchmark_summary.json) |
| [03 外部队列验证](../archive/experiments/03_external_validation/docs/README.md) | [`03_external_validation/`](../archive/outputs/03_external_validation/) 按清洗、评估、单细胞参照和汇总分组（对应旧 9 基因回顾性复核） | [队列清洗](../archive/outputs/03_external_validation/preprocessing/)、[外部评估](../archive/outputs/03_external_validation/evaluation/)、[单细胞参照](../archive/outputs/03_external_validation/single_cell/)、[跨队列汇总](../archive/outputs/03_external_validation/summary/tables/cross_cohort_validation.tsv) |

## 跨阶段与各入口上游输入（注意区分口径）

- **阶段 02 历史固定池（`intersection_6`、`intersection_22`、`union_22`）**：读取阶段 01 的全样本纳入表、VST、Wald 和 LRT（旧并集 3,907 来自全样本两次对 D0 差异）；通路分析另读取基因注释与 Ensembl–Entrez 映射。
- **阶段 02 窗口诊断与复现（`benchmark_4x50`、`repro_pr2026_mefs`、`repro_icml2026_gotabpfn`、`benchmark_8models_nsga2`）**：读取阶段 01 样本纳入表与 `datasets/GSE252027/original/` 原始定量矩阵，在每折训练内独立完成 `log2(CPM+1)` 与无监督方差前 3,907 HVG 预筛（200 折并集 $d=6,030$，**与旧 `union_22` 差异并集 3,907 不同**）。
- **阶段 02 人类历史对照（`benchmark_hdlss_n100/GSE66360`、`benchmark_8models_nsga2_gse66360`）**：读取 `datasets/hdlss_benchmarks/GSE66360/processed/` 矩阵与样本表（本机当前缺失表达矩阵，仅存归档输出；两入口种子与评估器权重有别，不可混用）。
- **阶段 03 外部队列复核**：清洗与评估读取阶段 02 `union_22` 冻结九基因表 [frozen_candidates.tsv](../archive/outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)（SHA-256 `92208496...69cd38f`），配合阶段 01 映射与注释；跨队列汇总结合阶段 01 D7 对 D0 结果、阶段 03 外部评估与 `GSE163465` CD45⁺ 单细胞参照。

## 复跑

运行各阶段 `main.py`，通过 `--steps` 复用已有的上游结果。阶段 01 用 `INFARCTTRACE_STAGE1_OUTPUT` 覆盖默认输出目录，阶段 02 和阶段 03 用 `--output-dir` 隔离临时复跑。使用 `--steps figures analysis-figures` 重绘阶段 02 并集图，用 `--steps visualize single-cell-figures` 重绘阶段 03 图件；从源复跑缺失输入提示见根 [README.md](../README.md#快速复现与本机前置说明)。
