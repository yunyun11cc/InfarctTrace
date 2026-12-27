# InfarctTrace

**《面向高维小样本组学数据的稳定特征选择方法研究》**

开题报告已完成。研究目标是提出并验证更稳定的特征选择方法。心肌梗死是应用场景，课题组向院方提供候选关键基因、排序和证据，院方负责后续湿实验。稳定入选本身不能证明干预作用。

[研究协议与决策](docs/research-ssot.md) · [本机数据清单](datasets/README.md) · [候选队列与评测计划](docs/dataset-expansion-plan.md) · [正式实验](experiments/README.md) · [产物索引](docs/outputs.md) · [全部文档](docs/README.md)

## 工作区与归档

| 目录 | 用途 |
|---|---|
| [experiments/](experiments/README.md) · [outputs/](outputs/README.md) | 正式研究的阶段计划、后续代码和产物，当前尚无正式结果 |
| [archive/](archive/README.md) | 预实验代码、测试、运行报告和结果快照，含 01–03 及方法复现 |
| [datasets/](datasets/README.md) · [scripts/](scripts/README.md) · [provenance/](provenance/) | 共用数据、下载工具和来源记录 |

## 当前进度

短期目标是高维小样本稳定特征选择方法论文。GSE57338 的四轮诊断已结束，后续关注样本扰动下原始特征的可重复选择。

- **开题拟议方案**。各公开队列按质控后实际可用规模独立评价，依据各自疾病分组在训练折内预筛。拟研究关联结构不确定性、共识分组及模块与成员两级选择。历史降采样用于理解预实验，不再以寻找临界样本量为主线。
- **稳定性怎么衡量**。Jaccard 和 Nogueira 衡量原始名单一致性，保留作对照。还可研究排序、模块及关联结构的可重复性。另行评价预测性能波动和跨亚群预测效用，避免把准确率稳定直接解读成基因稳定。最终指标待探索，正式比较前确定。
- **开题后可探索**。CSS 解释相关基因的入选频率分散，DFG 启发动态图学习，DRFS 关注跨亚群预测效用。高相关不等于信息冗余，关键在于已知其他特征后能否提供额外信息。见[文献随记](docs/idea.md#literature-notes)。具体算法尚未定型。

### 已完成的探索性工作

| GSE57338 过程实验 | 主要观察 |
|---|---|
| [V3 · 预筛、共识分组与代表选择](outputs/02_feature_selection/exploratory/GSE57338/screen_two_stage_v3_20261225_180741/reports/analysis.md) | 基因级频率投票 E1 在五档 K 的名单稳定性均最高。 惩罚共识略微改善模块复现，但没有转化为最终名单的优势。 |
| [V5 · 固定排名后逐级缩小候选池](outputs/02_feature_selection/exploratory/GSE57338/dimension_v5_20261226_004633/reports/analysis.md) | 固定排名后，五档 K 的半样本名单稳定性都随维度降低而下降。 在本次测试的五个维度中，10,000 维的平均 Φ 最高。 |
| [V6 · 不同名单的表达子空间](outputs/02_feature_selection/exploratory/GSE57338/subspace_v6_20261226_192902/reports/analysis.md) | 不同名单的表达方向有重合，但没有超过按差异表达排名分层的随机基线。 剔除共同基因和类别均值后，25 个参数配置的平均差值均为负。 |
| [V7 · 随机名单与判别得分](outputs/02_feature_selection/exploratory/GSE57338/prediction_v7_20261226_202311/reports/analysis.md) | Elastic Net 名单有小幅分类优势。 与差异排名相近的随机名单相比，这种优势没有稳定地延伸到同一类别内部的打分一致性。 |

四轮仅保留结果说明与图。V6、V7 沿用 V5 名单，三个版本共享开发样本。

[GSE57338 固定比例降采样](experiments/02_feature_selection/downsample_gse57338/README.md)已完成。训练样本从 200 降到 20 时，高方差 4,000 基准的平均 Nogueira 从 0.333 降至 0.043。追加严格差异预筛后，n=200 时为 0.599。

[GSE5406 探索性复现](experiments/02_feature_selection/benchmark_gse5406/README.md)已完成。相较 GSE66360（n=99），五模型平均 Nogueira 从 0.4392 降至 0.3548。两队列类别比例与任务不同，结果仅作描述。

阶段 01–03 已归档预处理、早期基线、时间窗分类诊断和旧九基因复核。[历史对比表](archive/experiments/README.md#历史结果摘要)显示，十种方法的时间窗分类 AUROC 均在 0.975–0.994 之间，单基因名单的 Nogueira 稳定性均低于 0.40。正式方法评测、时序筛选和阶段 04 分级尚未完成。

## 哪些数据用于哪一步

| 研究任务 | 数据集 | 使用边界 |
|---|---|---|
| 衡量模块和单基因恢复能力 | 可控分类模拟、六时点半合成 | 待生成，使用已知信号评估 |
| 比较不同疾病任务中的筛选表现 | METABRIC（备选 TCGA-BRCA）、GSE57338、GSE141910、GSE47460 等 | 候选池，逐队列核查和独立评估 |
| 检查方法能否推广 | Prostate、SMK_CAN_187 及[其他候选](docs/dataset-expansion-plan.md) | 前两套已有本地文件，GSE66360 仅留作历史对照 |
| 正式心梗筛选 | GSE252027，6 时点、22 份混池文库 | 全时点建模，主对比 D7 − D3，历史时间窗分类不提供变化方向 |
| 名单冻结后复核 | GSE111059 分选成纤维细胞、GSE236374 全心组织 | 分别复核 D7 − D3、D7 − Sham，均已用于前期探索，不参与调参或方法评测 |
| 核查细胞来源 | GSE163465 与待选的独立心梗全细胞图谱 | 前者仅作 CD45⁺ 免疫混杂参照，成纤维细胞定位仍缺独立证据 |

## 后续计划与交付物

| 时间 | 工作 | 预期交付 |
|---|---|---|
| 2026.12–2027.02 | 开题论证与数据准备 | 文献整理、队列清单、方案及模拟程序 |
| 2027.03–04 | A 疾病相关预筛与基线比较 | 各队列预筛规则、稳定性及波动来源分析 |
| 2027.05–08 | B 稳定特征选择方法设计 | 算法原型、配置比较与调参记录 |
| 2027.09–11 | C 多数据集验证与中期考核 | 对比、消融、敏感性分析及论文初稿 |
| 2027.12–2028.02 | D 心梗时序应用与候选优选 | 候选排序、证据摘要及论文投稿 |
| 2028.03–05 | 学位论文与答辩 | 论文定稿、复现材料与答辩归档 |

各方法共用同一训练折的候选池和选择预算。样本量允许时按受试者分层预留约 20% 作独立测试，开发期间仅在训练折内预筛、构图和调参。不同队列不拼接。详见[研究协议](docs/research-ssot.md)。

## 协作与归档

- 用户确认整体方案后，Antigravity 与 Codex 须立即同步本页进度、方案和计划，并在[决策日志](docs/research-ssot.md#7-决策日志与双边同步规范)追加记录。最近的实验记录见决策日志第 6–9 条。
- 开题 Word 由用户本地维护。[构想与文献随记](docs/idea.md)供追溯和探索。历史指标、名单和预测按同一次运行核对，新分析单独归档。

## 快速复现与本机前置说明

以下命令仅复现预实验。区分**直接读取已归档产物**（无需重跑，直接查阅 `archive/outputs/` 下 TSV/JSON/PNG）与**从源脚本复跑**。所有命令在仓库根目录通过 `uv` 运行（依赖锁定在 [pyproject.toml](pyproject.toml) 与 [uv.lock](uv.lock)）：

- **本机复跑前置缺口与环境提示**：
  1. `pyproject.toml` 当前将 PyTorch 索引源锁定为 CUDA 13.0（`cu130`），在 macOS 环境下直接执行 `uv sync --locked` 可能遇到兼容报错，需按系统环境核查或复用既有可用 `.venv`；
  2. 从源复跑阶段 01 或 `benchmark_4x50` 需先按 [scripts/README.md](scripts/README.md) 恢复 `datasets/GSE252027/original/` 原始定量归档（本机当前缺失该目录）；
  3. 从源复跑阶段 03 评估与单细胞需具备阶段 01 注释缓存 `.tools/org.Mm.eg.sqlite` 及完整的 `datasets/GSE163465/original/GSE163465_RAW.tar`（本机当前缺失 `.tools/org.Mm.eg.sqlite`，且 `GSE163465` 仅有未下完的 `.tar.part` 碎片，**严禁改名替代完整 tar**）；
  4. 下方阶段 02 命令不含 `table` 步骤，不会重建或覆盖 `frozen_candidates.tsv`；临时复跑请传入 `--output-dir <临时目录>` 隔离归档产物。

```sh
# 同步锁定环境（Windows/CUDA 环境；macOS 请注意 cu130 索引差异）
uv sync --locked

# 复现 5 种主流特征选择器的 4×50 窗口诊断基准（需先恢复 datasets/GSE252027/original/，建议加 --output-dir 隔离）
uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --repeats 50 --jobs 8 --output-dir runs/bench4x50

# 复现阶段 02 22 文库并集基线（不含 table，不覆盖冻结表；建议加 --output-dir 隔离）
uv run --locked python archive/experiments/02_feature_selection/main.py --steps selection resampling ssgsea figures --output-dir runs/union22

# 复现阶段 03 外部队列评估与汇总（仅在已备齐 .tools/org.Mm.eg.sqlite 与完整 GSE163465_RAW.tar 时执行）
uv run --locked python archive/experiments/03_external_validation/main.py --steps evaluate visualize single-cell summary --preprocessing-dir archive/outputs/03_external_validation/preprocessing --output-dir runs/stage03
```
