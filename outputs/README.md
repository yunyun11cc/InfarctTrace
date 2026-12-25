# 实验产物

[GSE57338 固定比例降采样](../experiments/02_feature_selection/downsample_gse57338/README.md)已完成。训练样本从 200 降到 20 时，高方差 4,000 基准的平均 Nogueira 从 0.333 降至 0.043。追加严格差异预筛后，n=200 时为 0.599。

[GSE5406 探索性复现](../experiments/02_feature_selection/benchmark_gse5406/README.md)已完成。相较 GSE66360（n=99），五模型平均 Nogueira 从 0.4392 降至 0.3548。两队列类别比例与任务不同，结果仅作描述。

当前尚无正式运行。产物按[正式实验](../experiments/README.md)同名阶段、工作流和运行版本分开保存，按需使用 `matrices/`、`tables/`、`figures/`、`reports/`。每次运行保留输入校验值、代码版本、配置与种子，确保名单与指标来自同一次运行。

[预实验产物索引](../docs/outputs.md) · [归档校验](../archive/README.md)
