# 实验一：GSE252027 特征关联结构不确定性分析

本目录为开题阶段的**探索性预实验**，用于诊断高维小样本条件下（$p = 3{,}907,\; n = 22$）基因间 Pearson 相关性估计在重复分层重采样下的波动特征，并评估开题报告公式（5-2）边权惩罚对边权分布的影响。

> **口径边界**：本次分析固定使用历史全数据 D3/D7 差异并集候选基因池（`d3_d7_union.tsv`），仅作描述性关联结构诊断，不用于估计模型泛化性能，也不替代正式实验中的训练折内预筛。

## 输入（只读）

- `archive/outputs/01_preprocessing_differential/matrices/timecourse_vst.tsv.gz`
- `archive/outputs/01_preprocessing_differential/tables/d3_d7_union.tsv`
- `archive/outputs/01_preprocessing_differential/tables/discovery_samples.csv`
- `archive/outputs/01_preprocessing_differential/tables/sample_inclusion.csv`

## 复现命令

本机 macOS（arm64）因 `pyproject.toml` 锁定 CUDA PyTorch 索引源，直接复用既有 `.venv` 运行：

```sh
# 单元测试
.venv/bin/python -m unittest discover -s experiments/02_feature_selection/exploratory/association_uncertainty -v

# 全量运行
.venv/bin/python experiments/02_feature_selection/exploratory/association_uncertainty/main.py
```

## 默认输出

`outputs/02_feature_selection/exploratory/GSE252027/association_uncertainty_v1/`

- `matrices/`：Top-50 高变基因聚类对齐后的惩罚前关联、标准差、惩罚后边权及全样本相关矩阵
- `tables/`：全局汇总、相关区间分布、不确定性分层统计、$\alpha$ 敏感性、重采样时间点构成、Top-100 高相关高波动基因对、残差相关对比
- `figures/`：图 1（三联组合与独立面板，带/无基因名 + 全样本补充热图）、图 2（密度散点 Hexbin）、图 3（五区间小提琴与箱线图）、图 4（$\alpha$ 敏感性），全部同步输出 PNG (300 DPI) / SVG / PDF
- `reports/`：`run_metadata.json` 与 `verification_report.json`
