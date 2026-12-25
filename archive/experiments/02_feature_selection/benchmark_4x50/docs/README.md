# 多主流特征选择器 4×50 无泄露基准对比实验

> 预实验复跑使用独立输出目录。仅执行下游步骤时，先将对应归档的上游产物复制到示例的 `runs/` 子目录。

**状态：Completed（`GSE252027` 时间窗稳定性诊断用途；仅评估选择器判别性能与跨折名单波动，不导出候选基因名单，不可据此推断 `D7` 相对 `D3` 的变化方向或驱动因子，现行口径见 [docs/research-ssot.md](../../../../../docs/research-ssot.md)）**

本实验在 `GSE252027` 主分析纳入的 22 份心脏成纤维细胞文库上，对 5 种主流特征选择器执行 **100% 端到端零数据泄露** 的 50 次重复 × 4 折分层交叉验证（共 200 折），定量评估高维小样本原始矩阵下各选择器的分类性能与跨折稳定性痛点，为后续引入“前端大矩阵结构化处理”算法确立严格公平的基准线。

## 1. 实验口径与严格防泄露边界

1. **样本范围与时间窗口标签**：
   - 读取阶段 01 [`sample_inclusion.csv`](../../../../outputs/01_preprocessing_differential/tables/sample_inclusion.csv) 中 `主分析纳入 == 是` 的 22 份文库（`D0=4, D1=4, D3=2, D7=4, D14=4, D28=4`）。
   - **正类（活跃重塑转换期，n=10）**：`D3 + D7 + D14`；**负类（基线与非活跃期，n=12）**：`D0 + D1 + D28`。
   - 4 折分层划分同时约束二分类比例与 `D0` 参照样本均匀分布，确保 200 个折中每一折训练集恒含 **3 份 D0 文库**、测试集恒含 **1 份 D0 文库**（每折训练集 16–17 份、测试集 5–6 份）。
2. **100% 端到端折内预处理（零跨样本/跨折泄露）**：
   - 从逐文库原始定量矩阵（`FB_TPM.tsv.gz`、`FB_EffectiveLength.tsv.gz`、`FB_NumReads.tsv.gz`，51,029 基因）出发；
   - **每折仅利用训练集**计算基因平均有效长度，逐文库换算长度缩放计数与 `log2(CPM + 1)`；
   - **每折仅在训练集内**执行无监督低表达过滤（至少 2 份训练文库计数 $\ge 10$）与无监督高变初筛（保留训练折方差前 `3,907` 个基因，与阶段 02 `union_22` 同维度，不使用任何标签或测试集信息）；
   - **折内 D0 基线锚定标准化**：每折仅使用该折训练集内的 3 份 `D0` 文库计算基线均值向量 $\mu_{\text{D0, train}}$，做相对基线差分 $\Delta x = x - \mu_{\text{D0, train}}$ 后，仅按训练集标准差缩放（`StandardScaler(with_mean=False, with_std=True)`），测试折仅执行前向变换。
3. **5 种特征选择器与公平评估协议**：
   - 每折训练集内各选择器严格选出 **Top-8** 特征：
     1. **LASSO**：$\ell_1$ 类别平衡逻辑回归（`C=1.0`），按 $|w|$ 取 Top-8；
     2. **Elastic Net**：$\ell_1 + \ell_2$ 类别平衡逻辑回归（`C=1.0, l1_ratio=0.5`），按 $|w|$ 取 Top-8；
     3. **Random Forest**：512 棵树（`max_features='sqrt'`, `class_weight='balanced'`），按 Gini 重要性取 Top-8；
     4. **SVM-RFE**：线性 SVM（`C=1.0`）三阶段递归特征消除（`>64` 按 20% 淘汰 $\to$ `64..24` 步长 4 $\to$ `24..8` 逐一淘汰至 8 个特征）；
     5. **Graph-EN**：每折仅用训练集构建正共表达 $k$-NN 加权邻接矩阵 $W$（`k=15, r≥0.5`）与对称归一化图拉普拉斯矩阵 $L$，采用带自适应梯度重启的向量化 FISTA 求解逻辑损失 + $\ell_1$ 稀疏项 + 图平滑项 $\frac{\lambda_G}{2} w^\top L w$（运行前先通过中心有限差分梯度检验 `rel_err = 2.89e-10` 与 KKT 次梯度检验 `3.43e-9`），按 $|w|$ 取 Top-8。
   - **统一下游评估器**：各选择器选出 Top-8 特征后，统一在训练集上拟合相同的固定 L2 逻辑回归（`C=1.0, class_weight='balanced'`）并在测试折上评估（同时在表中并行记录各模型原生重拟合指标）。

## 2. 复现命令

```sh
# 1. 运行零数据泄露不变性与求解器梯度单元测试
uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/tests/test_zero_leakage_and_solver.py -v

# 2. 快速冒烟测试（2 次重复 = 8 折，输出至临时目录）
uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --repeats 2 --output-dir runs/benchmark_smoke

# 3. 完整 4×50（200 折）基准实验与图表生成
uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --repeats 50 --jobs 8 --output-dir runs/benchmark_4x50

# 4. 仅从已保存的统计表复绘对比图
uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --steps figures --output-dir runs/benchmark_4x50
```

## 3. 核心实验结果汇总

### 3.1 4×50 CV 分类性能（统一下游 L2 逻辑回归，200 折均值 ± SD）

| 特征选择器 | Accuracy ± SD | AUROC ± SD | AUPRC ± SD | Macro-F1 ± SD |
|---|---:|---:|---:|---:|
| LASSO | 0.960 ± 0.092 | 0.992 ± 0.039 | 0.992 ± 0.041 | 0.957 ± 0.100 |
| Elastic Net | 0.949 ± 0.098 | 0.993 ± 0.041 | 0.992 ± 0.047 | 0.945 ± 0.108 |
| Random Forest | 0.946 ± 0.089 | 0.993 ± 0.033 | 0.994 ± 0.028 | 0.942 ± 0.096 |
| SVM-RFE | **0.968 ± 0.077** | **0.994 ± 0.038** | 0.994 ± 0.045 | **0.966 ± 0.087** |
| Graph-EN | 0.958 ± 0.090 | **0.994 ± 0.032** | **0.995 ± 0.036** | 0.955 ± 0.098 |

### 3.2 跨折 Top-8 特征子集稳定性诊断（共 200 折 / 19,900 个折对）

| 特征选择器 | 两两 Jaccard（均值 ± SD） | Nogueira 稳定性指数 $\hat{\Phi}$ [95% CI] | 零重合折对占比 | 200 折累计入选不重复特征数（理想=8） | $\ge 50\%$ 折入选特征数 | $\ge 80\%$ 折入选特征数 |
|---|---:|---:|---:|---:|---:|---:|
| LASSO | 0.225 ± 0.145 | 0.344 [0.322, 0.367] | 5.2% | 106 | 6 | 0 |
| Elastic Net | 0.222 ± 0.136 | 0.343 [0.324, 0.363] | 3.6% | 102 | 5 | 0 |
| Random Forest | 0.026 ± 0.043 | 0.046 [0.041, 0.050] | 68.0% | 341 | 0 | 0 |
| SVM-RFE | 0.169 ± 0.109 | 0.274 [0.253, 0.295] | 6.2% | 193 | 3 | 1 |
| Graph-EN | **0.240 ± 0.163** | **0.361 [0.335, 0.387]** | 4.9% | **97** | 4 | 0 |

## 4. 关键诊断结论

1. **“高判别性能、低特征稳定性”解耦现象显著**：5 种选择器选出的 Top-8 子集在测试折上均能取得较高的分类精度（AUROC 均在 `0.992–0.994` 之间），说明在 $p = 3,907 \gg n_{\text{train}} = 16\text{–}17$ 的高维共线性转录组空间中，存在大量在预测层面可相互替代的等价判别子集。
2. **主流模型普遍面临“样本扰动后名单大换血”痛点**：按 Nogueira et al. (2018) 稳定性准则（$\hat{\Phi} < 0.40$ 为低稳定区，$0.40\text{–}0.75$ 为中等稳定区，$ > 0.75$ 为高稳定区），**全部 5 种主流选择器在原始矩阵上均落入低稳定区（$\hat{\Phi} \in [0.046, 0.361]$）**：
   - 随机森林受限于高维随机特征子采样与浅树分裂竞争，68.0% 的折对完全零重合，200 折共轮换了 **341 个**不同特征；
   - SVM-RFE 虽具最高单折平均准确率（0.968），但递归消去路径对样本微扰高度敏感（$\hat{\Phi} = 0.274$，累计出现 193 个不同特征）；
   - LASSO 与 Elastic Net 稳定性接近（$\hat{\Phi} \approx 0.344$），但 200 折仍轮换超过 100 个特征，且无任何单个特征达到 80% 入选率；
   - 引入训练折共表达图拉普拉斯约束的 **Graph-EN** 在 5 种方法中取得了最优的跨折稳定性（$\hat{\Phi} = 0.361$，Jaccard 均值 `0.240`，不重复特征数压降至最低的 `97` 个）和并列最高的 AUROC（`0.994`）/ 最高 AUPRC（`0.995`），印证了图结构先验对共表达特征权重的平滑作用；但由于单折训练样本仅 16–17 例，直接由原始高噪矩阵估计经验相关网络本身仍受小样本方差制约，稳定性上限仍未突破 `0.40`。
3. **对后续算法设计的启示**：仅靠末端选择器正则化难以彻底克服 $n \ll p$ 原始表达矩阵的共线性分裂与经验协方差噪声；在特征选择器前端引入**大矩阵结构化降噪/模块表征处理**具备明确的必要性与改进空间。

## 5. 产物清单

- 性能汇总表：[`cv_4x50_performance.tsv`](../../../../outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_performance.tsv)
- 200 折逐折明细表：[`cv_4x50_fold_metrics.tsv`](../../../../outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_fold_metrics.tsv)
- 跨折稳定性诊断表：[`cv_4x50_stability.tsv`](../../../../outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_stability.tsv)
- 两两折对 Jaccard 分布数据：[`cv_4x50_pairwise_jaccard.tsv.gz`](../../../../outputs/02_feature_selection/benchmark_4x50/tables/cv_4x50_pairwise_jaccard.tsv.gz)
- 运行与梯度校验报告：[`benchmark_summary.json`](../../../../outputs/02_feature_selection/benchmark_4x50/reports/benchmark_summary.json)
- 对比图件：
  - [`01_cv_4x50_performance.png`](../../../../outputs/02_feature_selection/benchmark_4x50/figures/01_cv_4x50_performance.png)
  - [`02_cv_4x50_stability.png`](../../../../outputs/02_feature_selection/benchmark_4x50/figures/02_cv_4x50_stability.png)
  - [`03_performance_vs_stability_tradeoff.png`](../../../../outputs/02_feature_selection/benchmark_4x50/figures/03_performance_vs_stability_tradeoff.png)
