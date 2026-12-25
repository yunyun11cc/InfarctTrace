# InfarctTrace 课题架构与方向复审

审查基线为 `10c6fbe`。本文是研究决策建议，保留[原始合作方案](基于转录组与机器学习的心肌梗死后炎症.docx)、[算法规划](idea.md)和所有冻结结果。下文以计算机硕士论文为主、医学合作可独立交付为前提。

**建议题目　高维小样本转录组中相关特征的稳定选择及其在心梗后心脏成纤维细胞重塑中的应用**

核心问题是，在许多基因随病程同步变化时，换一批样本还能否找到同一组信号？组内能否可靠地指定一个基因？当证据只支持一组可替代基因时，应允许算法报告多个候选和不确定性。分类表现用于检验筛选后保留了多少预测信息。

## 一、需要马上分开的四个问题

| 问题 | 当前证据及边界 | 建议决策 |
|---|---|---|
| 哪些基因随心梗后重塑改变？ | GSE252027 主分析含 22 份混池文库，D3 仅 2 份。各时间点取材来自不同样本 | 保留六时点总体检验和相对 D0 的轨迹。补 D7 对 D3、D28 对 D7 的直接对比，分别观察阶段变化和持续性 |
| 哪些基因能区分给定时间窗？ | 八模型任务把 D3、D7、D14 与 D0、D1、D28 分开。它把 D3 和 D7 合在同一类，也把 D1 和 D28 合在同一类 | 保留为算法压力测试。不能据此推断炎症向纤维化转变的方向、起点或驱动因子 |
| 哪些信号在新数据中复现？ | 两套小鼠外部数据都可复核 D7。只有分选芯片覆盖 D3 与 D14。外部数据已被查看 | 成纤维细胞芯片主查时序，全心组织辅助查方向。后续算法若受这些结果影响，应另留未参与设计的队列作确认 |
| 哪些候选与芪参还五胶囊有关？ | 原方案需要入血成分、心肌分布及成分与靶点关系。当前仓库未见可核对的对应数据表 | 先交付疾病相关候选。药物证据独立登记，区分预测关联、干预响应和直接作用证据。保留大鼠缺血再灌注与小鼠心梗模型的差异 |

原研究支持按阶段拆分。分选成纤维细胞的增殖和肌成纤维细胞表型在伤后第一周与两周后有明显差异。D14 的归属应做敏感性分析。D1、D28 也应分别解释，不能把它们等同于未损伤对照。见[发现队列原文](https://doi.org/10.1038/s41597-025-05061-1)和[分选芯片原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5957472/)。

## 二、三项改变判断的复核

### 1. 两份名单没有交集，但各自捕捉到了可复现信号

[冻结九基因](../archive/outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)来自全队列 D3/D7 差异并集上的 D7 对非 D7 探索。[八模型共识前八](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/tables/final_genes_8models_consensus.tsv)来自训练折内按方差选取的 3,907 个基因和多日合并标签。两者的标签、可选基因、表达变换和入选规则都变了。九基因中没有一个进入任一模型的跨折前八。不能单独归因于算法优劣或标签调整。

本次按[阶段 03 的表达检验](../archive/experiments/03_external_validation/step02_blind_evaluation.py)回算两份名单。两队列均为 D7 对各自对照，每组 3 份，双侧 Welch 检验，每个队列、每份名单分别做 BH 校正。旧九基因的均值差、P 和 q 均与归档表吻合。对新八基因的检查属于事后探索。

| 名单 | 两队列均上调且各自 q < 0.05 | 可以支持的解释 |
|---|---|---|
| 旧九基因 | 6 个，C1qtnf3、Cthrc1、Postn、Wisp1、Cemip、Kif26b | 这些基因在 D7 有跨队列表达支持 |
| 新八基因 | 3 个，Col1a1、Fbn2、Rhod | 新名单也有重塑相关信号。这个比较没有覆盖完整分类窗口 |

**阈值敏感性。** Wfdc18 在芯片中的 q 为 0.0531，在全心组织中为 0.0110。若把 17 个基因合为一个检验族，芯片 q 变为 0.0468。应提前声明检验族并保留连续效应量。两份名单的通过比例不能用作算法胜负判据。

**时序比单日更有区分力。** 下表取发现队列两个相对 D0 的 Wald log₂FC 之差，以及芯片两日的 SST-RMA 均值差。只比较变化形态，未对相邻时点进行直接显著性检验。

| 基因 | 发现 D7−D3 | 芯片 D7−D3 | 发现 D7−D28 | 芯片 D7−D28 | 适合回答的问题 |
|---|---:|---:|---:|---:|---|
| C1qtnf3 | +5.07 | +6.33 | +3.34 | +5.59 | D3 后明显升高，随后回落 |
| Cemip | +1.13 | +1.52 | +4.43 | +6.31 | D3 已升高，D7 进一步升高 |
| Kif26b | +0.79 | +1.01 | +2.72 | +4.47 | 在两套分选数据中复核中期增强 |
| Fbn2 | +0.67 | +0.80 | +1.54 | +2.45 | 新名单里值得对照的中期增强信号 |
| Cthrc1 | −0.44 | +0.80 | +3.95 | +3.88 | 两套数据都支持早期高表达，峰值日不一致 |
| Rhod | −0.58 | +1.10 | +1.10 | +1.77 | D7 对对照复现，D3 到 D7 变化方向不同 |

建议把 Cthrc1、Postn 作为参考，把 C1qtnf3、Cemip、Kif26b 和 Fbn2 作为不同时序假设的复核对象，暂不冻结优先级。已有[大鼠心梗和细胞研究](https://pubmed.ncbi.nlm.nih.gov/26138247/)报告 CTRP3 的抗纤维化作用。C1qtnf3 转录升高可能有多种解释，不能直接推出促纤维化、应当抑制或属于新药物靶点。

### 2. 共同时间趋势贡献了相当一部分强相关

在[22 文库 VST 矩阵](../archive/outputs/01_preprocessing_differential/matrices/timecourse_vst.tsv.gz)中限定[旧并集](../archive/outputs/01_preprocessing_differential/tables/d3_d7_union.tsv)，重现 Cthrc1 与 Wisp1 的 Pearson 相关系数 0.975。按每个采样日分别减去各基因当天的文库均值，再合并残差计算，相关系数为 0.689。

| 绝对相关系数至少 0.90 的其他基因数 | Cthrc1 | Wisp1 | Cemip | Kif26b | Postn | C1qtnf3 |
|---|---:|---:|---:|---:|---:|---:|
| 合并六时点 | 99 | 92 | 120 | 116 | 40 | 26 |
| 去除各时间组均值后 | 2 | 3 | 2 | 3 | 3 | 4 |

时间趋势本身有生物学价值。这个诊断说明共同响应与组内共变需要分开评价。去均值后只剩 16 个残差自由度，既不能据此排除调控关系，也不宜把全队列按日去均值的结果直接送入分类器。建议在模拟中分别生成共同时间响应和组内相关，检查算法会不会把前者误当成可互换的基因。

原规划中的理论论证也需收紧。中心化后的样本协方差矩阵秩至多为 $n-1$，即使 $n=1000$，在 $p=3907$ 时仍然奇异。经典满秩线性回归的方差膨胀公式只能作直觉说明，不能据此算出当前正则化分类器的有效样本量。先验与重复抽样也不能增加独立文库数。

### 3. 现阶段没有证据把 AG-NSGA-II 或压缩模型定作主方法

按[小鼠](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/tables/final_genes_8models_consensus.tsv)和[人类](../archive/outputs/02_feature_selection/benchmark_8models_nsga2_gse66360/tables/final_genes_8models_consensus.tsv)八模型表的入选次数重算 Nogueira 点估计。两套 AG-NSGA-II 的逐折基因计数均与汇总相符。AUROC 是每折选出的子集经固定 L2 逻辑回归评估的折均值，不能赋给汇总后的固定共识面板。

| 选择器 | 小鼠 AUROC | 小鼠稳定性 | 人类 AUROC | 人类稳定性 |
|---|---:|---:|---:|---:|
| LASSO | 0.992 | 0.344 | 0.977 | 0.575 |
| Elastic Net | 0.993 | 0.343 | 0.960 | 0.586 |
| Graph-EN | 0.994 | 0.361 | 0.968 | 0.540 |
| AG-NSGA-II | 0.986 | 0.125 | 0.977 | 0.392 |

复核使用每基因入选比例 $p_j$、平均子集大小 $k=\sum_j p_j$、折数 $M$ 和既有候选全集大小 $d$，计算 $1-\frac{M}{M-1}\frac{\sum_j p_j(1-p_j)}{k(1-k/d)}$。小鼠取 200 折、6,030 个基因，人类取 50 折、5,521 个基因。人类的全集大小沿用[同协议基准报告](../archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/reports/benchmark_summary.json)，本地缺表达矩阵，未独立重建。重复折共享样本，[原方法](https://jmlr.org/papers/v18/17-514.html)的独立行假设不能直接套用到折间推断。

## 三、建议保留四阶段目录，拆开研究任务

| 阶段 | 保留 | 优先改动 |
|---|---|---|
| 01 时序发现 | 已完成的质控、总体时间效应、差异和富集 | 在同一计数模型补直接时点对比，报告效应与区间。逐一去掉 D3 文库检查方向，保留 D28r4 敏感性分析 |
| 02 方法开发 | 已有训练折内预处理和统一评估器 | 保持任务、候选池、划分和特征预算一致，一次只改变一个因素。分开记录进入高变池的频率、入池后的条件入选率和全流程入选率 |
| 03 表达与细胞复核 | GSE111059 为主要外部时序证据，GSE236374 为组织方向证据 | GSE163465 为 CD45⁺ 富集，主查免疫来源和混杂。另审查 E-MTAB-7376 的成纤维细胞、取材和生物学重复。外部队列内重训留一与冻结模型迁移分开报告 |
| 04 合作交付 | 每个候选一行，先交付可追溯的疾病证据 | 另列成分、入血与组织暴露、靶点依据、模型和物种、干预结果、证据缺口。满足条件后再优选 2–5 个候选，避免把缺失证据记作阴性 |

### 让算法贡献可以被检验

1. **先做最小对照。** 固定外层划分及相同的特征预算，比较单变量排序、Elastic Net、Graph-EN、已有的 [Cluster Stability Selection](https://arxiv.org/abs/2201.00494) 和拟议方法。先测简单聚类加代表基因。已有研究处理了相关代理特征，创新点需要超出聚类加投票。
2. **核心假设。** 在每个外层训练集的多次子抽样中重新构图，估计基因共同归组的频率。分别报告组被选中的频率、组内成员的替代程度，以及指定单基因后在留出数据上的预测损失。无法区分组内成员时报告候选组。若需要固定大小的面板，另按预定规则选代表并独立评估。
3. **避免稳定性自证。** 模拟数据设已知信号组、唯一有效基因、等价代理和无关特征。用独立真值检验组召回、错误选择及单基因识别。真实数据用预先定义且独立于构图的分组或集合匹配评估，校正大组更容易被击中的偏差。增加随机等规模分组和标签置换对照。
4. **停止条件。** 先做模拟和少量异质数据的试验，再扩展到原计划的多组学基准。若只有组级复现提高，论文就限定在组级发现。若简单方法同样有效，保留简单方案。只有在相同预算下原始基因复现也改善、预测性能满足预先定义的容许损失时，才主张单基因选择改进。TabPFN 留作可选下游对照。

### 论文定稿前应处理的复现问题

- [AG-NSGA-II](../archive/experiments/02_feature_selection/benchmark_8models_nsga2/ag_nsga2.py) 在内层划分前用整个外层训练集标签挑选簇内代表。外层测试折仍隔离，内层分数存在选择偏差。应在内层训练部分重做监督预筛，或明确内层仅为搜索评分。现有目标为损失和基因数，小鼠 200 折全部选满 8 个，不能据此声称改善了稳定性或稀疏性。
- [回放核验](../archive/outputs/02_feature_selection/benchmark_8models_nsga2/reports/run_metadata.json)中 GOTabPFN Loading 单折 AUROC 最大绝对差为 0.333。[汇总代码](../archive/experiments/02_feature_selection/benchmark_8models_nsga2/evaluate.py)仍使用旧性能和回放名单。剔除该方法后按原规则重排，小鼠共识前八及顺序不变。后续应保存同一次运行的划分、逐折名单、预测和指标，核验失败时停止合并。Loading 使用 L2 选段和 PCA 载荷选基因，不能表述为冻结 TabPFN 的直接基因归因。
- [GSE66360 样本表](../datasets/hdlss_benchmarks/GSE66360/processed/samples.csv)保留了 43 份 DISCOVERY 和 56 份 VALIDATION。现有随机分折混合了两组。可补 43 份开发、56 份固定测试的迁移检查，并披露全体样本已参与早期比较。此人类循环内皮细胞任务只支持算法评估。
- [阶段 03](../archive/experiments/03_external_validation/docs/results.md)已记录单细胞复跑差异。先核对细胞条形码、质控、注释和依赖版本。当前 [pyproject.toml](../pyproject.toml) 将 torch 统一指向 CUDA 13.0 源，macOS 锁定同步失败。本次使用已有项目环境读取归档表和矩阵，未重新训练模型或重跑单细胞。

**建议先交付时序证据表，再决定算法复杂度。** 医学合作可以先讨论哪类轨迹最值得验证。计算机论文同期检验组级复现和单基因可辨识性，两者都无需等待药物数据回流。

复核输入包括[时序 Wald 表](../archive/outputs/01_preprocessing_differential/tables/timecourse_wald.tsv.gz)、[一对一基因映射](../archive/outputs/01_preprocessing_differential/tables/enrichment_gene_mapping.tsv)、[芯片基因矩阵](../archive/outputs/03_external_validation/preprocessing/GSE111059/matrices/gene_sst_rma.tsv.gz)、[全心原始计数](../archive/outputs/03_external_validation/preprocessing/GSE236374/matrices/raw_counts.tsv.gz)和[旧名单检验表](../archive/outputs/03_external_validation/evaluation/tables/bulk_expression_tests.tsv)。芯片按 Entrez ID 对齐，全心矩阵按基因符号对齐，按整列原始计数换算 log₂(CPM + 1) 后再提取候选。

数据范围可对照 [GSE111059](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111059)、[GSE236374](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236374)、[GSE163465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163465) 和[成纤维细胞单细胞队列汇编](https://pmc.ncbi.nlm.nih.gov/articles/PMC11192082/)。

---

## 2026-12-16 后续采纳与口径注记

本复审的核心论证（拆分四个问题、区分模块发现与单基因辨识、CSS 主对照、外部队列回顾性复核、药物证据独立分账、单细胞 CD45⁺ 边界及理论勘误）已由用户拍板并纳入现行权威文档 [课题统一事实源（SSOT）](research-ssot.md) 与仓库根 [README.md](../README.md)。补充三项跨运行核对注记：

1. **人类 `GSE66360` 两套归档协议有别**：本复审上表第 2.3 节引用的是 `benchmark_8models_nsga2_gse66360`（折种子从 `1` 起算步长 `1009`，调用 `balanced` L2 评估），而开题报告表 5 的确切来源为 `benchmark_hdlss_n100/GSE66360`（折种子从 `0` 起算步长 `1009`，固定 L2 未设类别权重）。两套归档均仅作历史预实验记录，`GSE66360` 退出未来正式基准，且不得跨版本移植 Jaccard 或指标。
2. **`GOTabPFN Loading` 回放非零计数与性能差异**：在 `benchmark_8models_nsga2` 回放核验中，`GOTabPFN Loading` 单折 AUROC 最大差为 `0.333333`、Accuracy 最大差为 `0.200`，其共识表中非零基因数为 `619`，与原 `repro_icml2026_gotabpfn` 归档 `comparison_stability.tsv` 中的 `618` 存在差异；现行 SSOT 已明确禁止跨运行拼接性能与名单。
3. **本机工作树复跑输入缺口**：本机当前缺失 `datasets/GSE252027/original/`、`datasets/hdlss_benchmarks/GSE59867/`、`datasets/hdlss_benchmarks/GSE66360/processed/expression_matrix.tsv.gz`、`.tools/org.Mm.eg.sqlite` 以及完整 `datasets/GSE163465/original/GSE163465_RAW.tar`（仅有 SHA-256 前缀 `3823f121` 的 `.tar.part` 碎片，不可改名替代）。查阅历史归档不受影响，从源重跑前须按 [scripts/README.md](../scripts/README.md) 与 [docs/research-ssot.md](research-ssot.md) 补齐对应输入。
