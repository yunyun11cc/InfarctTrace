# 正式实验

[GSE57338 固定比例降采样](../experiments/02_feature_selection/downsample_gse57338/README.md)属于已完成的探索实验。训练样本从 200 降到 20 时，高方差 4,000 基准的平均 Nogueira 从 0.333 降至 0.043。追加严格差异预筛后，n=200 时为 0.599。

[GSE5406 五模型复现](02_feature_selection/benchmark_gse5406/prompt.md)沿用 n=99 的历史配置，单列为探索性比较。

当前处于开题阶段。下列目录记录计划、输入条件和交付物，尚无正式运行。预实验的实现与结果见[归档](../archive/README.md)。

| 阶段 | 启动条件 | 交付物 |
|---|---|---|
| [01 数据准备与质控](01_preprocessing_differential/docs/README.md) | 开题后逐队列核查 | 样本清单、标签、批次与独立留出划分 |
| [02 方法评测与心梗应用](02_feature_selection/docs/README.md) | 模拟设计就绪，真实数据按队列完成质控 | 分队列稳定性评价、消融结果、锁定方法及正式时序名单 |
| [03 外部回顾性复核](03_external_validation/docs/README.md) | 正式名单与判定规则冻结 | 跨队列效应、方向与细胞来源证据 |
| [04 候选优选](04_prioritization/README.md) | 复核结果与缺失证据可追溯 | A/B/C 分级证据表 |

[研究协议与时间线](../docs/research-ssot.md) · [数据准备状态](../datasets/README.md) · [正式产物约定](../outputs/README.md)
