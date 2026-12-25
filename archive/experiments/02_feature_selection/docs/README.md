# 阶段 02 特征筛选

> 预实验复跑使用独立输出目录。仅执行下游步骤时，先将对应归档的上游产物复制到示例的 `runs/` 子目录。

**状态：Completed（历史固定候选池的探索性筛选）**

> **适用边界与现行协议**：本目录记录的是基于阶段 01 全样本固定差异池（`D3/D7` 交集 1,141 / 并集 3,907）、`Top-20` 截断、8 种文库扰动及重复分层 CV 的历史探索基线；全样本差异并集 3,907 与 `benchmark_4x50` 折内无监督 HVG 3,907 并非同一名单，且重复交叉验证共享样本、其折间统计检验不可直接等同于独立样本推断。现行正式特征选择协议（折内重采样共识分组 + 固定预算 $K=8$ 两级选择、CSS 主对照、A0–A6 消融与 `limma-voom` 正式时序筛选）见 [课题统一事实源（SSOT）](../../../../docs/research-ssot.md)。

用阶段 01 的 D3 对 D0 与 D7 对 D0 的差异筛选结果，以 Ensembl ID 建立候选池。项目差异门槛为 `padj < 0.05` 且 `|log2FC| ≥ 1`。交集要求两次对比均达标，共 1,141 个基因。并集收纳至少一次对比达标的基因，共 3,907 个。三版均读取阶段 01 的 Wald 表、主分析文库纳入表和 VST 矩阵。 [阶段 01 入口](../../01_preprocessing_differential/docs/README.md)

## 运行

在项目根目录运行。默认使用 22 份文库和 3,907 个并集基因，依次生成排序、逐方法结果、
重采样、通路与标志物结果、图及冻结九基因表。

```sh
uv run --locked python archive/experiments/02_feature_selection/main.py --output-dir runs/union22
```

| 模式 | 文库与基因 | 默认输出 |
|---|---|---|
| `union_22` | 22 × 3,907，并集 | `archive/outputs/02_feature_selection/union_22/` |
| `intersection_22` | 22 × 1,141，交集 | `archive/outputs/02_feature_selection/intersection_22/` |
| `intersection_6` | 6 × 1,141，交集 | `archive/outputs/02_feature_selection/intersection_6/` |

用 `--mode` 选择模式。交集模式运行 `selection methods figures`。
并集模式还可运行 `resampling ssgsea markers table analysis-figures graph-reg graph-reg-figures`。
通过 `--steps` 只执行指定步骤，上游产物应已存在。
`table` 使用已保存的筛选结果、Bootstrap 入选率与九候选通路相关表生成冻结表。`analysis-figures` 从已有的逐方法、重采样和生物学互证统计表重绘分析图。`graph-reg` 与 `graph-reg-figures` 在不改动既有基线表与冻结候选表的前提下，独立运行图拉普拉斯正则化约束实验并绘制结果图。

```sh
uv run --locked python archive/experiments/02_feature_selection/main.py --steps selection resampling figures --output-dir runs/union22
uv run --locked python archive/experiments/02_feature_selection/main.py --mode intersection_6 --output-dir runs/intersection_6
```

已有分析结果时，用以下命令重绘并集版的全部中文图。

```sh
uv run --locked python archive/experiments/02_feature_selection/main.py --mode union_22 --steps figures analysis-figures --output-dir runs/union22
```

`--output-dir` 可指定单个筛选模式的输出根目录。逐方法结果写入 `methods/`，并集模式另有 `resampling/` 和 `bio_validation/`。绘图需要中文字体，例如 Noto Sans CJK SC 或 PingFang SC。 [结果解读](results.md)

## 筛选与稳定性

1. `fit_rankers()` 以 D7 为正类，以其余输入文库为参照。22 文库版比较 **D7 的 4 份 vs 非 D7 的 18 份**，六文库版比较 **D7 的 4 份 vs D3 的 2 份**。组内按文库求 VST 均值，绝对差用于排序。
2. 在同一基因池内拟合三种探索性模型。LASSO 和 Elastic Net 均使用带类别平衡权重的逻辑回归，每次拟合独立标准化特征，取系数绝对值作为分数。固定 `C=1`，`l1_ratio` 分别为 `1` 和 `0.5`。随机森林使用 512 棵树及 Gini 不纯度下降的重要性。随机种子固定为 `252027`。
3. 遍历 8 种各移除一份 D3 和 D7 文库的组合。22 文库版每次在剩余 20 份文库上拟合，六文库版每次使用剩余 4 份文库。每次按分数绝对值选前 20，保留边界并列，排除零分数。入选频率为入选次数除以 8。方向一致率记录扰动后的均值差与全样本均值差同向的比例。主表按均值差入选频率降序，再按全样本均值差绝对值降序，以基因 ID 打破并列。

候选池与 VST 均来自阶段 01 的全队列。八种扰动组合重用同一批文库，因此频率只描述**固定候选池内的队列内稳定性**。表中的 VST 均值差是描述性效应量。 [特征筛选与评估偏差](https://pmc.ncbi.nlm.nih.gov/articles/PMC124442/)

## 22 文库并集输出

并集包含仅 D3 达标的 2,244 个、两个时点均达标的 1,141 个，以及仅 D7 达标的 522 个基因。表中 `D3通过差异筛选` 和 `D7通过差异筛选` 记录各自的门槛判定。例如 `仅D3上调` 表示 D3 通过门槛且方向为上调。两个时点的 Wald 效应估计均可在表中查看。

按均值差排序，14 个基因在全部 8 次扰动中进入前 20，均属于原交集。稳定入选的前四是 `C1qtnf3`、`Cthrc1`、`Kif26b` 和 `Col24a1`。

- [完整基因排序](../../../outputs/02_feature_selection/union_22/tables/feature_ranking.tsv) · [八次扰动明细](../../../outputs/02_feature_selection/union_22/tables/perturbation_selections.tsv) · [运行摘要](../../../outputs/02_feature_selection/union_22/reports/selection_summary.json)
- [差异基因并集](../../../outputs/02_feature_selection/union_22/figures/01_candidate_union.png) · [六时点表达轨迹](../../../outputs/02_feature_selection/union_22/figures/02_candidate_expression.png) · [Bootstrap 筛选稳定性](../../../outputs/02_feature_selection/union_22/figures/03_selection_stability.png) · [冻结候选表](../../../outputs/02_feature_selection/union_22/tables/frozen_candidates.tsv)

表达轨迹图的散点代表单份文库，折线连接各采样日的 VST 均值，浅色带标出 D7。横轴按采样顺序等距排列，各基因面板使用同一纵轴。

## 核心基因与通路 ssGSEA 相关性

从 `union_22` 主排序取前八基因。对阶段 01 的 **19,312 个 VST 基因 × 22 份文库**逐文库打分，使用 GSEApy `ssgsea` 的 NES。基因集为 KEGG 小鼠 NF-κB、TNF、细胞因子–受体相互作用和 TGF-β，以及 Reactome 小鼠 NLRP3 炎症小体、细胞外基质组织和胶原形成。使用阶段 01 的一对一 Entrez→Ensembl 映射。每条通路匹配到 9–213 个基因，完整成员和下载来源随代码保存。 [GSEApy](https://doi.org/10.1093/bioinformatics/btac757) · [KEGG 小鼠通路](https://www.kegg.jp/kegg-bin/show_organism?org=mmu) · [Reactome 下载与映射](https://reactome.org/download-data/)

每格为基因表达与通路得分在 22 份文库上的 Spearman ρ。星号用 19,999 次双侧文库配对置换的原始 P 值，`*` 为 P < 0.05，`**` 为 P < 0.01。对全部 56 对检验计算 BH 校正值。`Rho_without_core` 列来自移除全部八个核心基因后重新打分的敏感性分析。候选筛选和相关分析使用同一批文库，P 和 q 用于探索性解读。这里汇总了六个时间点，相关性可能反映共同的时序变化。 [Spearman 置换检验说明](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.spearmanr.html)

```sh
uv run --locked python archive/experiments/02_feature_selection/main.py --steps ssgsea --output-dir runs/union22
```

[相关性点阵图、打分矩阵及统计表](results.md#22-文库并集的-ssgsea)

## 重复分层交叉验证与 Bootstrap

本节读取 `union_22/tables/feature_ranking.tsv`，输出写入 `union_22/resampling/`。八次文库扰动的明细仍保存在 `union_22/tables/`。

22 文库并集版使用固定的 3,907 个基因，D7 为正类。采用 4 折分层交叉验证，重复 50 次。每折验证集有 1 个 D7 文库，训练集有 3 个 D7 和 13–14 个非 D7 文库。每折只用训练文库拟合标准化和模型，从训练模型取前 20 个特征，再用这些特征重新拟合后为验证文库打分。LASSO 和 Elastic Net 按绝对系数排序，随机森林按特征重要性排序。保留边界并列并排除零分数。汇报 200 折 AUROC、AUPRC（Average Precision）和准确率的均值及样本标准差。CV 入选频率为该基因在相应方法的 200 个训练折中入选的比例。

Bootstrap 对 D7 和非 D7 分层，每次分别有放回抽 4 和 18 份文库，重复 1,000 次。每次重新运行 VST 均值差、LASSO、Elastic Net 和随机森林。按每种方法统计入选频率，综合选中概率取四种方法频率的算术平均。箱线图展示每次抽样的名单与对应全样本名单的 Jaccard，相邻的棒棒糖图展示综合平均概率最高的 20 个基因。

候选池和阶段 01 的 VST 都由全队列生成。交叉验证表反映固定候选池和输入矩阵下的队列内表现。不同折重复使用同一批文库，因此折间标准差用于描述波动。 [预筛选对交叉验证的影响](https://pmc.ncbi.nlm.nih.gov/articles/PMC124442/)

```sh
uv run --locked python -u archive/experiments/02_feature_selection/main.py --steps resampling figures --output-dir runs/union22
```

[性能表、概率表和稳定性图](results.md#22-文库并集的重复交叉验证与-bootstrap)

## 图拉普拉斯正则化约束实验

在 `union_22`（22 × 3,907）的类别平衡弹性网络逻辑回归（`C=1`，`l1_ratio=0.5`）目标函数中加入基于训练集正共表达 $k$-NN 图（`k=15`，`r ≥ 0.5`）的对称归一化拉普拉斯惩罚项 $\frac{\lambda_G}{2} w^\top \mathcal{L} w$，使用带自适应重启的 FISTA 求解凸最优解。当 $\lambda_G = 0$ 时退化为原弹性网络基线。所有构图与标准化均严格在每个训练折（4 折 × 50 次共 200 折）或每次分层 Bootstrap 样本（1,000 次）内独立完成，扫描 $\lambda_G \in \{0, 0.25, 0.5, 1, 2, 5, 10\}$ 并以 $\lambda_G = 1$ 与既有阶段 02 基线对照。产物写入 `archive/outputs/02_feature_selection/union_22/graph_regularization/`，不改动原有基线表和冻结候选表。

```sh
uv run --locked python -u archive/experiments/02_feature_selection/main.py --steps graph-reg graph-reg-figures --output-dir runs/union22
```

[图正则化消融、基线对照与共表达模块结果](results.md#22-文库并集的图拉普拉斯正则化约束实验)

## 22 文库交集输出

均值差排序中有 15 个基因在每次扰动中都进入前 20。排名前四为 `C1qtnf3`、`Cthrc1`、`Kif26b` 和 `Col24a1`。

- [完整基因排序](../../../outputs/02_feature_selection/intersection_22/tables/feature_ranking.tsv) · [八次扰动明细](../../../outputs/02_feature_selection/intersection_22/tables/perturbation_selections.tsv) · [运行摘要](../../../outputs/02_feature_selection/intersection_22/reports/selection_summary.json)
- [差异基因交集](../../../outputs/02_feature_selection/intersection_22/figures/01_candidate_intersection.png) · [六时点逐文库表达](../../../outputs/02_feature_selection/intersection_22/figures/02_candidate_expression.png) · [筛选稳定性](../../../outputs/02_feature_selection/intersection_22/figures/03_selection_stability.png)

## 六文库输出

| 文件 | 内容 |
|---|---|
| [完整基因排序](../../../outputs/02_feature_selection/intersection_6/tables/feature_ranking.tsv) | 1,141 个基因的排名、两个相对 D0 的 Wald 结果、D7−D3 的 VST 均值差、方向一致率和四种方法的分数与频率 |
| [八次扰动明细](../../../outputs/02_feature_selection/intersection_6/tables/perturbation_selections.tsv) | 每个文库扰动组合下各方法入选的基因及分数 |
| [运行摘要](../../../outputs/02_feature_selection/intersection_6/reports/selection_summary.json) | 实际文库编号、各模型参数、每次入选数量以及与全样本名单的 Jaccard 指数 |
| [差异基因交集](../../../outputs/02_feature_selection/intersection_6/figures/01_candidate_intersection.png) | 显示交集规模和两个相对 D0 的表达变化方向 |
| [前八基因逐文库表达](../../../outputs/02_feature_selection/intersection_6/figures/02_candidate_expression.png) | 显示 D3、D7 的文库表达值与组均值 |
| [筛选稳定性](../../../outputs/02_feature_selection/intersection_6/figures/03_selection_stability.png) | 比较四种方法在八次扰动中的名单重合度和实际入选数 |

[阶段 02 结果解读](results.md)
