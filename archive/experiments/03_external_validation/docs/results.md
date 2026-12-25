# 阶段 03 外部验证结果

> **归档口径说明**：本页记录阶段 02 `union_22` 旧 9 基因在 `D7` 对各自对照下的**回顾性表达复核**与 `GSE163465` CD45⁺ 免疫/混杂参照结果（不自动赋予正式 A/B/C 分级）。未来正式候选将由 `GSE111059` 主查 `D7 − D3`、`GSE236374` 补 `D7 − Sham`，并结合独立全细胞心梗单细胞图谱完成定位，详见 [课题统一事实源（SSOT）](../../../../docs/research-ssot.md)。

阶段 02 的九个候选均在两个外部矩阵中检出。D7 对各自对照的双侧 Welch 检验按原始 P < 0.05、log₂ 尺度均值差 > 0 判定双队列晋级。 [方法与复现](README.md)

本页对应仓库归档的同一批单细胞表、图和跨队列汇总。当前 uv 环境从原始数据复跑时，部分细胞定位与检出率和归档结果有差异。同环境下，旧代码和迁移版生成的单细胞表一致。

| 基因 | GSE111059 均值差 | P | GSE236374 均值差 | P | 晋级 |
| ---     | --- | --- | ---:| ---:| ---|
| C1qtnf3 | +5.86 | 0.00153 | +5.90 | 0.000791 | 是 |
| Cthrc1 | +9.05 | 0.00000589 | +6.54 | 0.0000102 | 是 |
| Postn | +2.61 | 0.00261 | +5.64 | 0.000432 | 是 |
| Wisp1 | +3.29 | 0.00674 | +5.51 | 0.000642 | 是 |
| Cemip | +7.57 | 0.000146 | +6.37 | 0.00138 | 是 |
| Cxadr | +0.14 | 0.259 | −0.74 | 0.0381 | 否 |
| Kif26b | +6.22 | 0.0000469 | +3.52 | 0.00220 | 是 |
| Col24a1 | +1.00 | 0.0495 | +3.36 | 0.0112 | 是 |
| Mrc1 | +2.55 | 0.0848 | +1.39 | 0.0235 | 否 |

双队列原始 P 门槛共晋级 **7 个**。同时要求两队列 BH q < 0.05 时保留 **6 个**，Col24a1 的芯片 q 为 0.0637。芯片对照为未损伤组，全心 RNA-seq 对照为 Sham。

每个外部队列 D7 对对照为 3 对 3。八个基因的表达分数在两个队列观察到 AUROC = 1.00，Cxadr 分别为 0.667 和 0.000。冻结九基因 L2 逻辑回归在各自队列留一验证的 AUROC 与 AUPRC（AP）均为 1.00。完全分离时单基因 Bootstrap 产生的 [1, 1] 区间来自观测分布的边界。晋级七基因的留一结果使用了同批外部数据确定的子集，作为筛后描述。

六个标志物共表达的 54 对比较中，芯片 25 对、全心 RNA-seq 44 对达到 BH q < 0.05。三个 ssGSEA 通路的 27 对比较中，芯片 11 对、全心 RNA-seq 27 对达标。相关系数合并各采样日计算，组别和时间变化可能贡献相关性。

单细胞质控后共保留 **15,186 个细胞**。巨噬细胞标注群中 Mrc1 的检出率为 Sham **43.2%**、D3 **77.9%**、D7 **21.0%**。CD45⁺ 富集样本中观察到一个带 Dcn、Lum、Col1a1、Dpt 和 Pdgfra 表达的 **fibroblast-like** 群。该群检测到 Cthrc1 和 Postn；`C1qtnf3` 在 Sham 成纤维样群检出 **4/161（2.4845%）**，在 Sham 巨噬群亦有 **1/985（0.1015%）** 微量检出，在 D3 与 D7 所有细胞群中均为 0（因此“仅在 Sham 少量细胞检出”成立，但不能表述为“只在成纤维样群检出”）。这一群的标注限于表达相似性，样本的 CD45⁺ 富集设计和每时点单文库限制了成纤维细胞定位、肌成纤维细胞状态及巨噬细胞–成纤维细胞互作推断，成纤维细胞定位仍需独立心梗单细胞图谱支持。每个时点仅一份公开文库，表中单细胞时间动态使用表达均值和检出率变化。

| 交付项 | 文件 |
|---|---|
| 九基因跨队列汇总、晋级状态和细胞定位 | [交接汇总表](../../../outputs/03_external_validation/summary/tables/cross_cohort_validation.tsv) |
| 九基因切片与映射 | [GSE111059 切片](../../../outputs/03_external_validation/evaluation/tables/GSE111059_frozen_expression.tsv) · [GSE236374 切片](../../../outputs/03_external_validation/evaluation/tables/GSE236374_frozen_expression.tsv) · [ID 核对](../../../outputs/03_external_validation/evaluation/tables/bulk_gene_mapping.tsv) |
| 外部表达箱线图与全部对比 | [芯片图](../../../outputs/03_external_validation/evaluation/figures/GSE111059_expression.png) · [全心 RNA-seq 图](../../../outputs/03_external_validation/evaluation/figures/GSE236374_expression.png) · [Welch 与 BH 结果](../../../outputs/03_external_validation/evaluation/tables/bulk_expression_tests.tsv) |
| D7 外部表达分布与判别指标 | [九基因箱线图、散点及单基因 AUC](../../../outputs/03_external_validation/evaluation/figures/bulk_roc.png) · [单基因和联合模型的 AUROC、区间与 AUPRC](../../../outputs/03_external_validation/evaluation/tables/bulk_roc_metrics.tsv) |
| 经典标志物共表达及 ssGSEA | [标志物相关点图](../../../outputs/03_external_validation/evaluation/figures/marker_correlations.png) · [通路相关点图](../../../outputs/03_external_validation/evaluation/figures/pathway_correlations.png) · [标志物统计](../../../outputs/03_external_validation/evaluation/tables/marker_correlations.tsv) · [通路统计](../../../outputs/03_external_validation/evaluation/tables/pathway_correlations.tsv) |
| 单细胞定位与时间变化 | [UMAP 特征图](../../../outputs/03_external_validation/single_cell/figures/single_cell_umap_features.png) · [气泡图](../../../outputs/03_external_validation/single_cell/figures/single_cell_dotplot.png) · [逐文库表达](../../../outputs/03_external_validation/single_cell/tables/sc_expression_by_group.tsv) · [对 Sham 的描述性变化](../../../outputs/03_external_validation/single_cell/tables/sc_time_deltas.tsv) |
| 单细胞质控与标注 | [文库质控](../../../outputs/03_external_validation/single_cell/tables/sc_library_qc.tsv) · [簇注释](../../../outputs/03_external_validation/single_cell/tables/sc_cluster_labels.tsv) · [独立标志物表达](../../../outputs/03_external_validation/single_cell/tables/sc_cluster_marker_expression.tsv) |

这套结果用于交接表达证据和候选晋级依据。成分与靶点关系需要结合药物成分数据与后续实验判断。
