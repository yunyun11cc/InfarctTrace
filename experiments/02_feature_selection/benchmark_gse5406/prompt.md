# 实验 Prompt · GSE5406（n=210）与 GSE66360（n=99）的五模型稳定性比较

请在 InfarctTrace 仓库执行一次探索性跨队列复现。回答“五种选择器在 GSE5406 上选出的 Top-8 基因，跨折稳定性比历史 GSE66360 高还是低？哪些方法改善，哪些退化？”禁止根据结果更换队列、调整超参或筛选随机种子。

## 1. 核对数据和协议

先读根 README、docs/research-ssot.md、docs/dataset-expansion-plan.md 和 AGENTS.md，保留工作树已有改动。历史对照只用 archive/outputs/02_feature_selection/benchmark_hdlss_n100/GSE66360/ 下同一次运行的 reports/benchmark_summary.json、tables/comparison_stability.tsv、tables/comparison_performance.tsv。不要混入八模型版本。

使用候选池中的 GSE5406。下列命令在仓库根目录执行。缺文件时从 GEO 下载，已有文件只校验，不覆盖。SHA-256 以同目录 run.py 的 SOURCES 为准，文件变化时停止并核对。

```sh
set -e
base=datasets/hdlss_benchmarks/GSE5406
mkdir -p "$base/original" "$base/annotation"
m="$base/original/GSE5406_series_matrix.txt.gz"
a="$base/annotation/GPL96.annot.gz"
test -f "$m" || curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5406/matrix/GSE5406_series_matrix.txt.gz -o "$m"
test -f "$a" || curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz -o "$a"
gzip -t "$m" "$a"
shasum -a 256 "$m" "$a"
```

按样本特征字段核对缺血性心肌病 108 份和特发性扩张型心肌病 86 份为阳性，非心衰供心 16 份为阴性。核对 GSM、标题、表达列顺序、缺失和重复谱，报告受试者去重与批次信息的可核实范围。保留提交者 RMA 表达尺度，不再次取对数。排除未映射和多基因探针，同一基因按样本内探针中位数聚合，核对矩阵为 210 × 12,502。

## 2. 按 n=99 配置复跑

只跑 LASSO、Elastic Net、Random Forest、SVM-RFE、Graph-EN。复用 archive/experiments/02_feature_selection/benchmark_hdlss_n100/run_benchmark.py 引用的选择器、预处理、下游评估器和稳定性实现。

- 全队列分层 5 折 × 10 次，共享划分，基础种子 66360，折种子 66360 + 1009 × fold_id，从 0 开始。每折 168 份训练、42 份测试。为复现旧配置，本次没有额外独立留出，不得将其标作正式标定或独立验证。
- 仅用训练折按样本方差选 4,000 个高变基因，并以训练折参数标准化。各方法严格选 8 个不同基因，用无类别权重的 L2 逻辑回归评估，C=1，lbfgs，max_iter=2000，阈值 0.5。
- 在可见终端用仓库锁定环境执行，限制并发和 BLAS 线程。以下命令适用于已有同步环境的 macOS，在 Ghostty 中运行。每次新建输出目录，禁止覆盖旧结果。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
module=experiments.02_feature_selection.benchmark_gse5406
out=outputs/02_feature_selection/exploratory/GSE5406/n210_$(date +%Y%m%d_%H%M%S)
uv run --locked --no-sync python -m unittest "$module.test_run"
uv run --locked --no-sync python -u -m "$module.run" --output-dir "$out"
uv run --locked --no-sync python -m "$module.verify" "$out"
```

## 3. 验证和报告

每个方法须有 50 份有效 Top-8 名单，且均在各自折内候选池中。以各队列自身 50 折 HVG 并集为候选全集，逐方法计算 Nogueira 稳定性和全部 1,225 对名单的平均 Jaccard。保留逐折测试集、HVG、名单、种子、性能及数据哈希。任何折失败须说明原因，不得用部分折代替完整结果。

按方法名连接两次汇总表，输出 n=99、n=210 与差值（新减旧），同时报告五模型等权均值、改善模型数及 AUROC、Macro-F1。以 Nogueira 均值变化为主要描述，Jaccard 为辅助，不合并五种方法的基因名单。先用一句话回答整体是否改善，再列数据表和可复现文件路径。

说明每测试折仅 3–4 份对照，组织、任务、平台和类别比例均改变。不要将跨队列差值归因于样本量，不把重叠折当独立重复做显著性检验，不用本次结果估计临界样本量。若要单独验证样本量效应，应另行设计同一队列内保持类别比例的重复降采样。
