# GSE252027 阶段 02 结果

> **适用边界说明**：本页全部数值均忠实保留历史归档（全样本固定差异池、`Top-20` 截断、8 种文库扰动及 `D7 vs 非 D7` 探索任务），不与现行折内 HVG 窗口诊断或拟议正式 `limma-voom` `D7 − D3` 时序筛选混同；现行协议见 [课题统一事实源（SSOT）](../../../../docs/research-ssot.md)。

阶段 01 的 D3 对 D0 与 D7 对 D0 分别筛出 **3,385** 和 **1,663** 个基因，交集为 **1,141** 个。同向上调 960 个，同向下调 178 个。`Comp` 和 `Cilp2` 在 D3 下调、D7 上调，`Rgs7` 在 D3 上调、D7 下调。

| 图 | 怎么读 |
|---|---|
| [图 1 差异基因交集](../../../outputs/02_feature_selection/intersection_6/figures/01_candidate_intersection.png) | 左图为各集合的基因数，右图为交集内每个基因在两个相对 D0 对比中的 log₂FC。橙色菱形标记 3 个方向相反的基因。 |
| [图 2 前八基因逐文库表达](../../../outputs/02_feature_selection/intersection_6/figures/02_candidate_expression.png) | 每点是一份文库，折线连接各采样日的 VST 均值，浅色带标出 D7。各面板使用相同纵轴。 |
| [图 3 筛选稳定性](../../../outputs/02_feature_selection/intersection_6/figures/03_selection_stability.png) | 每点是一种各移除一份 D3、D7 文库的组合。左图为与全样本名单的 Jaccard 重合度，右图为实际入选基因数。 |

## 各方法在文库扰动下的表现

| 方法 | 全样本入选数 | 每次扰动入选数 | 8 次都入选的基因数 | 与全样本名单的平均 Jaccard |
|---|---:|---:|---:|---:|
| VST 均值差 | 20 | 20 | 8 | 0.556 |
| LASSO 逻辑回归 | 20 | 17–20 | 3 | 0.250 |
| Elastic Net 逻辑回归 | 20 | 20 | 2 | 0.253 |
| 随机森林 | 22 | 77–89 | 46 | 0.199 |

随机森林在只有四份文库的扰动拟合中出现大量并列重要性，导致入选数明显增加。读随机森林频率时应同时看每次入选数和 Jaccard。LASSO 和 Elastic Net 各自 8 次都入选的基因中，共有 `Cdc6` 和 `Gm13212`。

## VST 均值差排序前八

下列基因均在 8 次扰动中进入均值差绝对值前 20，且表达变化方向一致。正值表示 D7 组的 VST 均值较高，负值表示 D3 较高。

| 排名 | 基因 | D7−D3 VST 均值差 |
|---:|---|---:|
| 1 | C1qtnf3 | +3.739 |
| 2 | Exo1 | −2.982 |
| 3 | Comp | +2.868 |
| 4 | Spp1 | −2.833 |
| 5 | Birc5 | −2.819 |
| 6 | Hist1h2ae | −2.812 |
| 7 | 2810417H13Rik | −2.584 |
| 8 | Hist1h1b | −2.556 |

`Comp` 在 D3 相对 D0 下调、D7 相对 D0 上调。`Spp1` 在 D3 和 D7 均高于 D0，但 D7 的 VST 均值较 D3 低。`Timp1` 位列第 24，8 次扰动方向一致，其中 3 次进入均值差绝对值前 20。这些结果描述表达时序与固定候选池内的排序稳定性。窗口内的统计检验与候选验证仍属于后续分析。

## 三种候选池产物

| 版本 | 输入文库 × 基因 | 结果 |
|---|---:|---|
| 六文库交集 | 6 × 1,141 | [排序](../../../outputs/02_feature_selection/intersection_6/tables/feature_ranking.tsv) · [扰动明细](../../../outputs/02_feature_selection/intersection_6/tables/perturbation_selections.tsv) |
| 22 文库交集 | 22 × 1,141 | [排序](../../../outputs/02_feature_selection/intersection_22/tables/feature_ranking.tsv) · [扰动明细](../../../outputs/02_feature_selection/intersection_22/tables/perturbation_selections.tsv) · [筛选稳定性图](../../../outputs/02_feature_selection/intersection_22/figures/03_selection_stability.png) |
| 22 文库并集 | 22 × 3,907 | [排序](../../../outputs/02_feature_selection/union_22/tables/feature_ranking.tsv) · [八次扰动明细](../../../outputs/02_feature_selection/union_22/tables/perturbation_selections.tsv) · [Bootstrap 筛选稳定性](../../../outputs/02_feature_selection/union_22/figures/03_selection_stability.png) |

## 22 文库并集的 ssGSEA

点阵图展示并集排序前八基因与七条炎症或纤维化通路的相关性。圆点大小表示相关强度，蓝色表示负相关，红色表示正相关。八个基因均与细胞外基质组织和胶原形成的得分呈正相关。`C1qtnf3` 与这两条通路的相关系数分别为 **0.970、0.962**。56 个基因–通路配对中，33 个在 BH 校正后 `q < 0.05`。各时间点共同进入相关性分析。

![八个核心基因与七条通路的 Spearman 相关性](../../../outputs/02_feature_selection/union_22/bio_validation/figures/ssgsea_top_candidates.png)

- [逐文库 ssGSEA 得分](../../../outputs/02_feature_selection/union_22/bio_validation/tables/ssgsea_scores.tsv) · [Spearman ρ 矩阵](../../../outputs/02_feature_selection/union_22/bio_validation/tables/ssgsea_spearman_rho.tsv)
- [原始 P、BH 校正值和敏感性分析](../../../outputs/02_feature_selection/union_22/bio_validation/tables/ssgsea_correlations.tsv) · [通路基因匹配情况](../../../outputs/02_feature_selection/union_22/bio_validation/tables/ssgsea_pathway_coverage.tsv) · [运行摘要](../../../outputs/02_feature_selection/union_22/bio_validation/reports/ssgsea_summary.json)
- [分析方法和复现命令](README.md#核心基因与通路-ssgsea-相关性)

## 22 文库并集的重复交叉验证与 Bootstrap

以 4 折 × 50 次分层交叉验证的 200 个验证折汇总，LASSO 和 Elastic Net 每折入选 20 个基因。随机森林在阈值处保留并列基因，每折实际入选 20–95 个。AUPRC 用 Average Precision 计算。

| 方法 | AUROC 均值 ± SD | AUPRC 均值 ± SD | 准确率 均值 ± SD |
|---|---:|---:|---:|
| LASSO | 0.900 ± 0.171 | 0.818 ± 0.266 | 0.829 ± 0.156 |
| Elastic Net | 0.957 ± 0.108 | 0.915 ± 0.198 | 0.899 ± 0.134 |
| 随机森林 | 0.953 ± 0.132 | 0.918 ± 0.203 | 0.905 ± 0.118 |

这些指标基于固定的全队列候选池和 VST。Bootstrap 每次在 D7 与非 D7 两类中分别有放回抽 4 和 18 份文库。

1,000 次 Bootstrap 的 Jaccard 中位数依次为 VST 均值差 **0.600**、LASSO **0.212**、Elastic Net **0.212** 和随机森林 **0.175**。随机森林保留边界并列，每次实际入选 20–104 个。四种方法平均入选概率最高的三个基因为 `Mrc1`（44.15%）、`Asic3`（44.03%）和 `Mrpl52`（36.08%）。

- [逐折性能](../../../outputs/02_feature_selection/union_22/resampling/tables/cv_fold_metrics.tsv) · [性能汇总](../../../outputs/02_feature_selection/union_22/resampling/tables/cv_summary.tsv) · [CV 基因入选频率](../../../outputs/02_feature_selection/union_22/resampling/tables/cv_selection_frequency.tsv)
- [Bootstrap 基因入选概率](../../../outputs/02_feature_selection/union_22/resampling/tables/bootstrap_selection_probability.tsv) · [逐次 Jaccard](../../../outputs/02_feature_selection/union_22/resampling/tables/bootstrap_jaccard.tsv) · [Jaccard 箱线图与棒棒糖图](../../../outputs/02_feature_selection/union_22/resampling/figures/03_selection_stability.png)
- [运行摘要与随机种子](../../../outputs/02_feature_selection/union_22/resampling/reports/resampling_summary.json) · [分析方法和复现命令](README.md#重复分层交叉验证与-bootstrap)

## 冻结候选的 Bootstrap 入选率

筛选稳定性图的右侧展示 VST 均值差、LASSO、Elastic Net 和随机森林的 Bootstrap 入选频率。深色棒棒糖显示四项频率的算术平均。`Mrc1` 的平均入选率为 44.15%，在 3,907 个候选中居首。[九候选入选率图](../../../outputs/02_feature_selection/union_22/figures/03_selection_stability.png) · [逐方法入选率表](../../../outputs/02_feature_selection/union_22/resampling/tables/candidate_frequencies.tsv)

## 冻结九候选的通路与共表达

[通路与标志物相关图](../../../outputs/02_feature_selection/union_22/bio_validation/figures/candidate_biology_correlations.png)

计算九个候选基因的 VST 表达与七条通路的逐文库 ssGSEA NES 之间的 Spearman ρ。使用固定的 KEGG 和 Reactome 小鼠基因集。计算九基因与 `Nlrp3`、`Casp1`、`Il1b`、`Tgfb1`、`Smad3`、`Col1a1`、`Acta2` 的 VST 表达之间的 Spearman ρ。两图均使用 22 份文库，做 19,999 次双侧文库配对置换，每图分别对 63 个配对做 BH 校正。星号表示 q < 0.05，双星表示 q < 0.01。 [通路相关](../../../outputs/02_feature_selection/union_22/bio_validation/tables/candidate_pathway_correlations.tsv) · [逐文库 NES](../../../outputs/02_feature_selection/union_22/bio_validation/tables/candidate_pathway_scores.tsv) · [标志物相关](../../../outputs/02_feature_selection/union_22/bio_validation/tables/candidate_marker_correlations.tsv) · [逐文库表达](../../../outputs/02_feature_selection/union_22/bio_validation/tables/candidate_marker_expression.tsv)

通路面板有 35 个配对达到 q < 0.05，标志物面板有 19 个。`Mrc1` 与 ECM 组织和胶原形成分别呈正相关（ρ = 0.636 和 0.637，均为 q = 0.00589）。它与 NLRP3 炎症小体得分的相关系数为 0.470（q = 0.0516）。从评分背景移除九个候选基因后重新计算 NES，九基因的通路分类保持一致。这里合并了六个时间点，共同的时序变化可能贡献相关性。 [通路来源与原分析说明](README.md#核心基因与通路-ssgsea-相关性)

## 候选表冻结规则

[冻结候选表](../../../outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)

清单沿用 22 文库并集的均值差排序前八基因，并加入四方法平均 Bootstrap 入选率第一的 `Mrc1`。四列入选率采用 0–1 比例。正相关且 BH q < 0.05 的 ssGSEA 配对决定通路分类。炎症和纤维化两组均有符合条件的配对标为“双通路”。按此规则，八个原候选为“双通路”，`Mrc1` 为“纤维化”。外部验证读取 `基因符号` 和 `基因ID` 两列。

```text
SHA-256  922084963ee9c35b879ed39293aec891ad3097ab54e05244f450107a869cd38f
```

## 22 文库并集的图拉普拉斯正则化约束实验

在 `union_22` 固定候选池上引入基于训练集正共表达 $k$-NN 图（`k=15`，`r ≥ 0.5`）的对称归一化图拉普拉斯约束（$\lambda_G \in \{0, 0.25, 0.5, 1, 2, 5, 10\}$），沿用同一套 4 折 × 50 次分层交叉验证与 1,000 次分层 Bootstrap 划分进行评估。

| 方法 | AUROC 均值 ± SD | AUPRC 均值 ± SD | 准确率 均值 ± SD | Bootstrap Jaccard 均值（中位数） |
|---|---:|---:|---:|---:|
| LASSO | 0.900 ± 0.171 | 0.818 ± 0.266 | 0.829 ± 0.156 | 0.224 (0.212) |
| Elastic Net | 0.957 ± 0.108 | 0.915 ± 0.198 | 0.899 ± 0.134 | 0.227 (0.212) |
| 随机森林 | 0.953 ± 0.132 | 0.918 ± 0.203 | 0.905 ± 0.118 | 0.187 (0.175) |
| 图正则弹性网络（$\lambda_G = 1$） | **0.972 ± 0.093** | **0.945 ± 0.166** | **0.906 ± 0.133** | **0.229 (0.212)** |

- **判别与稳定性增益**：在默认 $\lambda_G = 1$ 下，200 折交叉验证的 AUROC（0.972）和 AUPRC（0.945）均显著高于原 Elastic Net（配对 Wilcoxon 检验 $P = 0.0012$、$P = 0.0012$）及无图约束 FISTA 基线 $\lambda_G = 0$（$P = 0.023$、$P = 0.0033$）。1,000 次分层 Bootstrap 的 Jaccard 均值在 $\lambda_G = 1$ 处达到峰值 0.229（较 $\lambda_G = 0$ 的 0.218 显著提升，配对 Wilcoxon $P = 2.3 \times 10^{-9}$）；当 $\lambda_G = 10$ 过强时性能与稳定性回落。（**注**：200 个重复交叉验证折与 1,000 次 Bootstrap 均在固定全样本候选池上共享同一批 22 份文库，此处配对 Wilcoxon $P$ 值仅作历史探索描述，不替代独立样本推断；正式统计比较边界见 [docs/research-ssot.md](../../../../docs/research-ssot.md)。）
- **图平滑与共表达模块效应**：随 $\lambda_G$ 从 0 增至 10，1,000 次重采样的平均归一化 Dirichlet 能量 $w^\top \mathcal{L} w / \|w\|_2^2$ 由 0.762 单调降至 0.436，前 20 选中基因的共表达子图边密度由 17.4% 增至 25.6%。在 $\lambda_G = 1$ 下，冻结核心基因 `Mrc1` 位居全部 3,907 个候选基因首位（Bootstrap 入选率 64.3%，较原弹性网络提升 +7.9%，200 折 CV 入选率 92.5%），与 `Asic3`（+16.8%）、`Grem1`（+14.6%）、`Ndnf`（+11.3%）、`Htr2a`（+10.4%）、`Adamts3`（+18.5%）和 `Miat`（+9.0%）等共同形成高密度正共表达模块（前 20 基因间共有 113 条 $r \ge 0.5$ 共表达边），而孤立负权重基因 `Mrpl52` 的入选率下降 29.9%。

- [$\lambda_G$ 消融与平滑验证图](../../../outputs/02_feature_selection/union_22/graph_regularization/figures/01_graph_lambda_ablation.png) · [与阶段二基线方法综合对比图](../../../outputs/02_feature_selection/union_22/graph_regularization/figures/02_graph_vs_baselines.png) · [高频基因共表达子网与权重平滑图](../../../outputs/02_feature_selection/union_22/graph_regularization/figures/03_graph_coexpression_module.png)
- [方法对比汇总](../../../outputs/02_feature_selection/union_22/graph_regularization/tables/method_comparison_summary.tsv) · [CV 消融汇总](../../../outputs/02_feature_selection/union_22/graph_regularization/tables/lambda_sweep_cv_summary.tsv) · [Bootstrap 消融汇总](../../../outputs/02_feature_selection/union_22/graph_regularization/tables/lambda_sweep_bootstrap_summary.tsv) · [图正则基因排序表](../../../outputs/02_feature_selection/union_22/graph_regularization/tables/graph_en_feature_ranking.tsv) · [运行摘要与配对检验](../../../outputs/02_feature_selection/union_22/graph_regularization/reports/graph_regularization_summary.json)

