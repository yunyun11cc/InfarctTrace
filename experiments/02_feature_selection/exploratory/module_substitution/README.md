# 实验二：强相关特征的替代选择现象与模块稳定性分析

本目录为开题阶段的**探索性预实验**，在与实验一完全一致的 GSE252027 候选集合（`p = 3,907, n = 22`）上，通过 `50 × 4 = 200` 折分层交叉验证诊断 LASSO、Elastic Net、Random Forest、SVM-RFE 与 Graph-EN 的单基因/模块稳定性、1,000 次等规模随机模块对照、强相关基因交替入选与同模块多成员共同入选现象。

> **口径边界**：本次分析固定使用历史全数据 D3/D7 差异并集候选基因池与固定参考模块，仅作描述性选择行为诊断；模块稳定性提升不直接证明新算法有效，交替入选不证明生物学功能等价。

## 复现命令

```sh
# 单元测试
.venv/bin/python -m unittest discover -s experiments/02_feature_selection/exploratory/module_substitution -v

# 全量运行（含 5 种方法、1,000 次随机模块对照、h=0.2/0.3/0.4 及实验一平均|r|分组敏感性）
.venv/bin/python experiments/02_feature_selection/exploratory/module_substitution/main.py
```

## 默认输出

`outputs/02_feature_selection/exploratory/GSE252027/module_substitution_v1/`（包含 `matrices/`、`tables/`、`figures/`、`reports/`）。
