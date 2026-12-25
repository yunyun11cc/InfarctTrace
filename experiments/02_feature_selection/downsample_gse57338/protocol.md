# GSE57338 固定比例降采样复现说明

[候选计划](../../../docs/dataset-expansion-plan.md) · [研究协议 §2.5](../../../docs/research-ssot.md) · [原五模型入口](../benchmark_gse5406/run.py)

## 输入与质控

使用 [GEO GSE57338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57338) 左心室表达谱，GPL11532 注释。原始下载由 Git 忽略，以下在仓库根目录运行，程序按 [run.py](run.py) 中的 SHA-256 核验。已有相同文件可直接复用。

```sh
set -e
base=datasets/hdlss_benchmarks/GSE57338
mkdir -p "$base/original" "$base/annotation"
m="$base/original/GSE57338_series_matrix.txt.gz"
a="$base/annotation/GPL11532.annot.gz"
test -f "$m" || curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE57nnn/GSE57338/matrix/GSE57338_series_matrix.txt.gz -o "$m"
test -f "$a" || curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL11nnn/GPL11532/annot/GPL11532.annot.gz -o "$a"
gzip -t "$m" "$a"
```

标题首字段和样本描述编号逐一匹配，313 个编号及 GSM 各自唯一，表达列按 GSM 核对。心衰标签与疾病类型交叉核验，缺血性 95 份、特发性扩张型心肌病 82 份合并为心衰，非心衰 136 份。原始 33,297 行探针中排除空注释及多基因映射，按基因符号逐样本取中位数，得 18,615 个基因。未见缺失值或重复表达谱。

提交者记录了 RMA 背景校正、invariant set 归一化和 ComBat 批次校正。矩阵未给出逐例批次，无法核查原始批次与类别的关联。公开矩阵在下载前已经整体处理。留出隔离从本实验抽样开始。男性 217 份中 144 份心衰，女性 96 份中 33 份心衰。仅固定二分类比例，未固定性别、年龄、心衰亚型。

## 抽样与估计

- 种子 66360，按心衰标签留出 63 份（36 阳性、27 阴性），不用于特征筛选、建模和评分。开发池 141 阳性、109 阴性。
- 20 次重复，第 i 次用 66360 + 1009 × i（i 从 0 起）独立打乱两类，各取前 100 份，随后按相同次序缩减到每类 75、50、40、30、20、10 份。每轮七档嵌套、五种方法用同一份训练集。每轮未进入最大训练集的开发样本 41 阳性、9 阴性作为该轮共享的内部评估集。AUROC 和 Macro-F1 只用于辅助描述。
- 保持原五模型和超参数，每次仅按训练数据方差选 4,000 个基因，训练参数标准化，固定 Top-8，无类别权重 L2 统一评分。本实验直接重抽训练集，不再对每个 n 做 5 折 × 10 次。不能把这些训练规模与旧实验的队列总数直接等同。
- 各档用 20 次训练集 HVG 并集为候选全集，按方法计算 Nogueira 和 190 对 Top-8 的平均 Jaccard；五模型等权汇总。样本重叠率定义为两训练集交集大小除以 n。报告值为描述性点估计，不把 190 对当独立观测。
- 对 n≤100，另从每轮 200 人中未进入该轮主抽样 100 人的另一半按 1∶1 取同规模训练集，和主抽样逐轮配对，共用模型种子，计算 20 对零样本重叠的平均 Jaccard。该对照仅与主曲线的 Jaccard 比较。更大两档受开发池规模限制无法形成互斥对。不同轮次之间仍可共享样本。

## 执行与验证

使用已经同步的仓库环境，在 Ghostty 中从根目录运行。模型为 CPU 实现，限制底层线程数。选择新的输出目录，已有运行不会覆盖。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mod=experiments.02_feature_selection.downsample_gse57338
out=outputs/02_feature_selection/exploratory/GSE57338/balanced_$(date +%Y%m%d_%H%M%S)
uv run --locked --no-sync python -m unittest "$mod.test_run"
uv run --locked --no-sync python -u -m "$mod.run" --output-dir "$out" --jobs 6
uv run --locked --no-sync python -m "$mod.summary" "$out"
uv run --locked --no-sync python -m "$mod.plot" "$out"
```

逐轮 JSON 中 train、test 和 hvg、selected 分别是样本表和基因表的零基行号。汇总脚本重新检查划分、留出隔离、HVG、每份名单和 Jaccard。复查已有运行时将 out 指向对应目录，只执行 summary 和 plot。

## 追加实验：在训练样本中按心衰表型预筛

首轮主曲线完成后追加，属于探索性分析。重用上述划分、模型配置、种子、评估集和 Top-8。每轮直接从 18,615 个聚合基因开始，在当轮训练集上筛选，再用训练集参数标准化。评估集与独立留出集不参与筛选。

| 代码 | 每轮候选基因 | 比较目的 |
|---|---|---|
| HVG4000 | 训练样本方差前 4,000 | 原五模型基准 |
| HVG50 | 训练样本方差前 50 | 与 HVG4000 比较缩小候选池的影响 |
| DE50 | 心衰与非心衰双侧 Welch 检验 P 值最小的 50 个 | 与 HVG50 比较固定维度下引入疾病标签的影响，不保证个个显著 |
| strict | 全部基因的 Welch P 值做 BH 校正，q < 0.05 且两组表达均值绝对差 ≥ 1（原矩阵尺度） | 参照旧差异分析的双门槛，观察实际候选数。少于 8 个则该轮标缺，不补基因 |

芯片使用提交者处理后的连续表达值，不能套用 RNA-seq 原始计数的 DESeq2。表型相关基因可能反映年龄、性别、细胞组成或病因等因素，不能据此认定有因果作用。固定 50 为参照 n=200 严格筛选的候选数中位数 45 而选的探索性档位，未按最终稳定性调优。

各策略主指标用各自候选并集 d，另将同一批名单映射到全基因全集，固定 d=18,615 计算 Nogueira_all。两者都应与不依赖 d 的 Jaccard 对照。严格阈值出现不完整重复时，表中为有效重复的条件结果，曲线仅展示 20 次完整的档位。较小候选池会提高随机重合机会，预筛本身的重复性也影响最终结果。

```sh
# 沿用上一节的 mod 和 out，在同次基准运行目录中新增 screening 子目录
uv run --locked --no-sync python -m unittest "$mod.test_screen"
uv run --locked --no-sync python -u -m "$mod.screen" "$out" --jobs 3
uv run --locked --no-sync python -m "$mod.compare" "$out"
uv run --locked --no-sync python -m "$mod.plot_screen" "$out"
```
