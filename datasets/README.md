# 数据清单与复跑条件

本页记录 2026-12-18 在本工作树核查的文件。规划中的数据见[候选队列与抽样计划](../docs/dataset-expansion-plan.md)，各队列的研究用途以[研究协议第 4 节](../docs/research-ssot.md#4-数据集候选总表与本机可用性)为准。

## 现有数据能做什么

| 数据 | 已核查的文件 | 现在可以做什么 | 缺口与恢复入口 |
|---|---|---|---|
| [GSE252027](GSE252027/README.md) | [样本表](GSE252027/metadata/samples_FB.csv)、[阶段 01 矩阵](../archive/outputs/01_preprocessing_differential/matrices/)在位，来源清单中现存的 3 个元数据文件 SHA-256 一致 | 查看 22 份纳入文库的表达和历史差异结果 | 缺少原始定量目录，按[下载说明](../scripts/README.md)恢复后再从源处理 |
| GSE111059 | 分选成纤维细胞芯片，14 份 | 读取清洗结果，后续主复核 D7 − D3 | 与下一队列合计 4 个源文件 SHA-256 一致，见[清洗记录](../archive/experiments/03_external_validation/docs/cohort_preprocessing.md) |
| GSE236374 | 全心 RNA-seq，9 份 | 读取清洗结果，后续补充 D7 − Sham | 重新做注释映射前检查下方缓存 |
| GSE163465 | [单细胞汇总表](../archive/outputs/03_external_validation/single_cell/tables/sc_expression_by_group.tsv)在位，源归档只有 `.tar.part` | 回看免疫来源和混杂，每时点仅 1 份文库 | [从源复跑](../archive/experiments/03_external_validation/docs/README.md)需完整的 `GSE163465_RAW.tar`，不能用分片改名替代 |
| [GSE57338](../experiments/02_feature_selection/downsample_gse57338/protocol.md) | 左心室芯片、GPL11532 注释及 SHA-256 已核验，313 个不同编号、18,615 个基因 | 177 份心衰、136 份非心衰，开发池内 1∶1 降采样 | 源文件由 Git 忽略。提交者已做批次校正，逐样本原始批次不可核实 |
| [GSE5406](../experiments/02_feature_selection/benchmark_gse5406/prompt.md) | 左心室芯片与 GPL96 注释已下载，210 份表达谱、12,502 个聚合基因 | 五模型探索性复现，194 份心衰与 16 份非心衰供心 | 源文件由 Git 忽略，按 Prompt 恢复并校验。未核实独立受试者 ID 与批次 |
| Prostate、SMK_CAN_187 | 两个 OpenML 文件均与[下载记录](hdlss_benchmarks/download_records.json)的 SHA-256 一致 | 通用基准候选，分别为 102 × 12,600 和 187 × 19,993 | 正式比较前仍需核查标签和划分 |
| GSE59867 | 仅有历史下载记录，本机无数据目录 | 保留为人类心梗候选 | 启用后需区分首入院与随访，按受试者去重 |
| GSE66360 | 仅有样本表和质控摘要 | 追溯[历史预实验](../archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/reports/benchmark_summary.json) | 已退出正式基准，无需为新计划补齐 |

## 复跑前检查

- 查阅[已有产物](../docs/outputs.md)无需重新下载。表格、矩阵和图件保存在对应阶段的 `archive/outputs/` 下。
- 本机缺少 `.tools/org.Mm.eg.sqlite`。涉及该注释缓存的阶段 01、03 步骤须先按[恢复指南](../docs/guides/data-download.md)准备。另见 [GRCm38.87 注释记录](../provenance/annotation_download_2026-11-08.json)。
- [源文件清单](../provenance/download_manifest.csv)记录预期来源和校验值，下载历史不保证文件仍在本机。补齐后重新校验，并更新本页核查日期与[研究协议](../docs/research-ssot.md)中的状态。

[研究首页](../README.md) · [数据和原始论文](../docs/guides/dataset-reference.md) · [实验总览](../experiments/README.md)
