# ICML 2026 GOTabPFN 复现与极小样本痛点诊断报告

> 预实验复跑使用独立输出目录。仅执行下游步骤时，先将对应归档的上游产物复制到示例的 `runs/` 子目录。

- **目标论文**：Al Zadid Sultan Bin Habib et al., *"GOTabPFN: From Feature Ordering to Compact Tokenization for Tabular Foundation Models on High-Dimensional Data"*, ICML 2026 (`arXiv:2606.05441v2`, 参考仓库 `zadid6pretam/GOTabPFN`)。
- **用途边界与回放注记**：本实验为 `GSE252027` 时间窗稳定性诊断用途（不导出心梗生物候选，不推断 `D7 − D3` 方向），且 **评测 A（32 Token / 2,000 维元特征预测）与评测 B（Top-8 原始基因映射）必须分开报告**。另注：后续 `benchmark_8models_nsga2` 扩展实验对 `GOTabPFN Top-8 (Loading)` 的回放存在单折 AUROC 最大差 `0.333` 与累计非零基因计数 `619 vs 618`（本归档为 `618`）的差异，**严禁跨运行拼接性能与基因名单**（详见 [docs/research-ssot.md](../../../../../docs/research-ssot.md)）。
- **评测考场**：严格复用 InfarctTrace `benchmark_4x50` 的 **100% 端到端零泄露 4×50 分层交叉验证协议**（`GSE252027` 22 份成纤维细胞文库，活跃期 `[D3, D7, D14]` n=10 vs 非活跃期 `[D0, D1, D28]` n=12，`SEED = 252027`，共 200 折，每折训练集 `n_train = 16–17` 且恒含 3 份 D0，折内独立筛选 Top-3,907 无监督 HVG 并做 D0 锚定与训练 SD 缩放；候选基因全集 `d = 6,030`）。
- **代码与产物隔离**：所有实现位于 `archive/experiments/02_feature_selection/repro_icml2026_gotabpfn/`，产物归档于 `archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/`，未改动任何既有 `union_22/`、`benchmark_4x50/` 或 `repro_pr2026_mefs/` 目录。

---

## 1. 复现配置与极小样本适配记录

| 组件 / 参数 | 复现固定口径（全 200 折一致，零测试集调参） | 说明与边界记录 |
| :--- | :--- | :--- |
| **GO-LR 样本聚类** | `k = 2`，`min_cluster_size = 4`（不足自动回退 `k = 1` 全局相关性图） | 200 折中 98.0%（196/200）成功按 `k=2` 构图，2.0%（4/200）触发回退保护，彻底避免了原默认 `k=7` 导致 $n_c \le 2$ 相关矩阵退化的崩溃 |
| **GO-LR 构图与精炼** | `metric = 'correlation'`（$w_{ij}=1-\|r_{ij}\|$），`NNPath` + `direction_select=True` + `refine_passes=1` | 严格对齐论文 Algorithm 1 与官方 `gotabpfn.py` 逻辑 |
| **NSC-pSP 压缩** | $\tau=0.99$，`M = clip(ceil(2*d_hat), 32, min(512, m))`，`equal_mass` 切块（$\ell_{\min}=8$），段内 CPU SVD 提取 PC1 | 200 折中 $\hat{d}_{\text{PCA}}(0.99) \in [14, 16]$（均值 `15.245`），因此 **100%（200/200 折）的 Token 数被下界截断至 `M = 32`**（每块平均 ~122 个基因） |
| **冻结 TabPFN 骨干** | `tabpfn==10.3.0` + `torch==2.15.0`，`ModelVersion.V2`（`Prior-Labs/TabPFN-v2-clf` 开源权重），`device='cpu'`，`seed=42` | `tabpfn==10.3.0` 中 `V2_5` 需要交互式 Prior Labs 浏览器登录授权，故采用完全开源且本地离线确定性的 `ModelVersion.V2`；直输 2,000 维对照显式开启 `ignore_pretraining_limits=True` |
| **评测 B（Top-8 反推）** | 折内 $Z_{\text{train}}$ 标准化后以固定 L2 逻辑回归 `|coef|` 选出 Top-8 Token 段，再分别按段内 **Top-1 PCA Loading** 与 **Segment Medoid/Hub** 各反推 1 个原始基因 | 反推得到的 Top-8 原始基因统一送入 `benchmark_4x50` 同口径固定 L2 逻辑回归（`C=1.0`）评估 |

---

## 2. 全方法同口径性能对比（200 折）

数据来源：`archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/tables/comparison_performance.tsv`

| 方法 | 类别 / 输入维度 | Accuracy | AUROC | AUPRC | Macro-F1 | 单折耗时 (s) | Top-8 内部平均 `|r|` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **TabPFN (Raw HVG-2000)** | 评测 A（2,000 维直输） | **0.970 ± 0.067** | **1.000 ± 0.000** | **1.000 ± 0.000** | **0.968 ± 0.074** | 53.63 ± 7.95 | — |
| **SVM-RFE** | 既有基线（Top-8） | 0.968 ± 0.077 | 0.994 ± 0.038 | 0.994 ± 0.045 | 0.966 ± 0.087 | N/A | — |
| **LASSO** | 既有基线（Top-8） | 0.960 ± 0.092 | 0.992 ± 0.039 | 0.992 ± 0.041 | 0.957 ± 0.100 | N/A | — |
| **Graph-EN** | 既有基线（Top-8） | 0.958 ± 0.090 | 0.994 ± 0.032 | 0.995 ± 0.036 | 0.955 ± 0.098 | N/A | — |
| **Elastic Net** | 既有基线（Top-8） | 0.949 ± 0.098 | 0.993 ± 0.041 | 0.992 ± 0.047 | 0.945 ± 0.108 | N/A | — |
| **PR2026 EFS-IA** | PR 2026（Top-8） | 0.949 ± 0.091 | 0.991 ± 0.041 | 0.992 ± 0.039 | 0.945 ± 0.099 | 34.66 ± 3.98 | 0.845 ± 0.034 |
| **Random Forest** | 既有基线（Top-8） | 0.946 ± 0.089 | 0.993 ± 0.033 | 0.994 ± 0.028 | 0.942 ± 0.096 | N/A | — |
| **PR2026 EFS-RA** | PR 2026（Top-8） | 0.944 ± 0.100 | 0.988 ± 0.045 | 0.990 ± 0.040 | 0.939 ± 0.111 | 35.34 ± 1.98 | 0.890 ± 0.025 |
| **GOTabPFN (Token→TabPFN)** | 评测 A（32 Token） | 0.931 ± 0.104 | 0.992 ± 0.039 | 0.993 ± 0.038 | 0.925 ± 0.119 | **2.08 ± 0.58** | — |
| **GOTabPFN (Token→L2)** | 评测 A（32 Token） | 0.929 ± 0.100 | 0.993 ± 0.030 | 0.994 ± 0.027 | 0.924 ± 0.112 | **1.06 ± 0.30** | — |
| **GOTabPFN Top-8 (Loading)** | 评测 B（Top-8 反推） | 0.929 ± 0.109 | 0.978 ± 0.070 | 0.981 ± 0.062 | 0.925 ± 0.115 | **1.06 ± 0.30** | **0.674 ± 0.113** |
| **PR2026 EFS-SA** | PR 2026（Top-8） | 0.929 ± 0.106 | 0.984 ± 0.054 | 0.985 ± 0.054 | 0.925 ± 0.112 | 35.01 ± 2.95 | 0.892 ± 0.024 |
| **GOTabPFN Top-8 (Medoid)** | 评测 B（Top-8 反推） | 0.919 ± 0.111 | 0.975 ± 0.073 | 0.980 ± 0.060 | 0.914 ± 0.117 | **1.06 ± 0.30** | **0.669 ± 0.108** |

**评测 A 归因剥离核心发现**：
1. **TabPFN 骨干本身在极小样本上极强，但直接输入算力开销极大**：折内 Top-2,000 HVG 直输冻结 TabPFN-v2 拿下全场最高分类性能（Accuracy `0.970`、AUROC/AUPRC 均达 `1.000`），但单折 CPU 耗时高达 `53.63s`。
2. **`GO-LR + NSC-pSP` 实现了 25.8× 加速，但带来了明显的压缩信息损毁**：压缩至 32 个 Token 后，单折耗时降至 `2.08s`，但准确率骤降 `3.9 pp`（`0.970 → 0.931`）；而且在同一 32 维 Token 空间上，TabPFN (`0.931`) 与固定 L2 逻辑回归 (`0.929`) 几乎无差异（AUROC 甚至 L2 略高 `0.993 vs 0.992`），表明**瓶颈完全位于 `GO-LR + NSC-pSP` 无监督前端的信息丢失，而非下游分类器**。

---

## 3. 全方法跨折稳定性对比（200 折，Top-8）

数据来源：`archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/tables/comparison_stability.tsv`

| 方法 | 两两 Jaccard | Nogueira $\hat{\Phi}$ [95% CI] | 零重合折对占比 | 累计不同基因数 | 入选率 ≥50% / ≥80% | 相对 Graph-EN $P$ 值 | 相对 PR2026 EFS-RA $P$ 值 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Graph-EN** | 0.240 ± 0.163 | **0.361 [0.335, 0.387]** | 4.88% | 97 | 4 / 0 | — | $1.33\times 10^{-123}$ |
| **LASSO** | 0.225 ± 0.145 | 0.344 [0.322, 0.367] | 5.19% | 106 | 6 / 0 | $0.350$ | $1.32\times 10^{-152}$ |
| **Elastic Net** | 0.222 ± 0.136 | 0.343 [0.324, 0.363] | 3.56% | 102 | 5 / 0 | $0.291$ | $8.06\times 10^{-201}$ |
| **SVM-RFE** | 0.169 ± 0.109 | 0.274 [0.253, 0.295] | 6.23% | 193 | 3 / 1 | $4.68\times 10^{-7}$ | $3.07\times 10^{-98}$ |
| **Random Forest** | 0.026 ± 0.043 | 0.046 [0.041, 0.050] | 67.96% | 341 | 0 / 0 | $1.52\times 10^{-119}$ | $0.185$ |
| **PR2026 EFS-RA** | 0.024 ± 0.042 | 0.042 [0.038, 0.045] | 70.74% | 327 | 0 / 0 | $1.33\times 10^{-123}$ | — |
| **PR2026 EFS-SA** | 0.024 ± 0.043 | 0.042 [0.038, 0.046] | 71.21% | 334 | 0 / 0 | $3.68\times 10^{-123}$ | $0.952$ |
| **PR2026 EFS-IA** | 0.019 ± 0.036 | 0.034 [0.031, 0.036] | 74.82% | 369 | 0 / 0 | $6.22\times 10^{-131}$ | $2.61\times 10^{-4}$ |
| **GOTabPFN Top-8 (Medoid)** | 0.017 ± 0.037 | **0.031 [0.026, 0.036]** | 77.61% | 625 | 0 / 0 | $2.93\times 10^{-130}$ | $2.59\times 10^{-4}$ |
| **GOTabPFN Top-8 (Loading)** | 0.016 ± 0.036 | **0.029 [0.024, 0.033]** | 78.87% | 618 | 0 / 0 | $3.22\times 10^{-132}$ | $8.69\times 10^{-6}$ |

---

## 4. 核心痛点诊断（面向后续改进算法设计）

### 问题 1：`GO-LR + NSC` 在 `n_train = 16–17` 极小样本下，特征排序和局部切分本身稳不稳定？
**结论：极不稳定，局部邻域与切块结构在跨折扰动下几乎完全解体。**
基于 200 对随机抽样跨折对（共享 HVG 均值 `3,361.2` 个基因）的前端稳定性定量诊断（`reports/gotabpfn_run_summary.json`）：
- **GO-LR 全局排序抖动剧烈**：共享 HVG 秩的绝对 Spearman 相关仅为 **`0.482 ± 0.086`**；
- **GO-LR 局部邻域几乎零保留**：在某一折中沿 $\Pi^*$ 紧邻的基因对，在另一折中仍保持在距离 $\le 5$ 以内的比例仅为 **`0.52%`**，距离 $\le 10$ 以内仅 **`0.95%`**；
- **NSC 切块边界近乎随机漂移**：32 个 `equal_mass` 切块在跨折共享 HVG 上的 **Adjusted Rand Index (ARI) 仅为 `0.021 ± 0.013`**（接近随机划分的 `0.0`）。

### 问题 2：反推回原始 Top-8 后，稳定性与内部冗余度相比 Graph-EN 与 PR 2026 如何变化？
- **内部冗余度显著下降（正面价值）**：强制从 8 个互不相交的 NSC 段各取 1 个代表基因后，Top-8 内部平均 `|r|` 从 PR 2026 EFS-RA 的 **`0.890`** 降至 **`0.674`**（Loading，**-24.3%**）与 **`0.669`**（Medoid，**-24.9%**），验证了“按模块去冗余”在抑制共表达团块扎堆上的直接收益。
- **Nogueira 稳定性不升反降（致命短板）**：反推变体 $\hat{\Phi}$ 仅为 **`0.029`**（Loading）与 **`0.031`**（Medoid），不仅比 **Graph-EN (`0.361`) 低了一个数量级**（$-91.4\% \sim -92.0\%, P < 10^{-129}$），甚至显著低于 **PR 2026 EFS-RA (`0.042`)**（$P < 3\times 10^{-4}$）；200 折累计吐出超过 **618–625 个不同基因**（是 Graph-EN `97` 个的 **6.4 倍**），近 **80%** 的折对完全零重合。

### 问题 3：暴露出的 5 大结构性短板（为最终改进算法提供直接设计依据）
1. **极小样本相关性构图 + 贪心路径的雪崩式敏感性**：在 $n_c \approx 6\text{–}10$ 上估计 $3,907 \times 3,907$ 相关性矩阵存在极高抽样噪声，`NNPath` 贪心链式构图只要某一步选错最近邻，整条后续排列便发生连锁错位，导致局部邻域保留率跌至 `< 1%`。
2. **官方 `SweepRefine` 的目标方向悖论**：原论文 `gotabpfn.py` 在 `NNPath` 用相异度 $G_{ij}=1-|r_{ij}|$ 找近邻，但在 `SweepRefine` 中直接最小化 $\sum G_{ij}|\pi(i)-\pi(j)|$，实际上是在惩罚“不相关特征相距太远”，与“将强相关特征拉近”的初衷相悖，进一步破坏了本已脆弱的局部共表达块。
3. **1D 硬切块边界对极小扰动高度敏感**：将高维复杂基因共表达网络强行压扁到 1D 轴再做 `equal_mass` 硬切分，跨折 ARI 仅 `0.021`；同一对强相关基因在折 A 同属一段、在折 B 被切分到不同段，导致 Token 语义无法跨折对齐。
4. **无监督 SegPCA 压缩造成判别信息丢失与高方差**：$n_{\text{train}}=16\text{–}17$ 时本征维度 $\hat{d} \le 16$ 使 $M$ 被锁死在 `32`，每块 ~122 个基因仅靠 16 个样本估计无监督 PC1，既丢掉了大量非主方差方向的单基因判别信号（导致准确率比直输 TabPFN 低 3.9 pp），又因 HDLSS 特征向量估计高方差使 `argmax |v1|`（Loading）在块内频繁跳变。
5. **纯无监督前端与有监督标志物发现目标脱节**：`GO-LR + NSC` 完全不使用标签 $y_{\text{train}}$，高表达方差但与表型无关的噪声模块同样占据 Token 预算；相比之下，面向极小样本生物标志物筛选的理想框架应结合**稳定的图/社群结构先验（或跨重采样共识共表达模块，而非脆弱的 1D 链式排序）+ 监督稀疏正则/模块级稳定打分 + 块内低方差代表基因锚定**。

---

## 5. 可复现验证与交付清单

- **单元测试（5/5 通过）**：`uv run --locked python -m unittest discover -s archive/experiments/02_feature_selection/repro_icml2026_gotabpfn/tests -v`（覆盖 MinLA 精炼单调性、极小簇回退保护、NSC 边界与符号确定性、Top-8 去重合法性及真实队列测试折篡改零泄露不变性）。
- **主入口命令**：`uv run --locked python archive/experiments/02_feature_selection/repro_icml2026_gotabpfn/main.py --repeats 50 --jobs 8 --output-dir runs/repro_icml2026_gotabpfn`
- **归档产物**（位于 `archive/outputs/02_feature_selection/repro_icml2026_gotabpfn/`）：
  - `tables/comparison_performance.tsv`
  - `tables/comparison_stability.tsv`
  - `tables/cv_4x50_gotabpfn_fold_metrics.tsv`
  - `tables/cv_4x50_gotabpfn_pairwise_jaccard.tsv.gz`
  - `figures/fig1_gotabpfn_tradeoff_comparison.{png,pdf}`
  - `figures/fig2_gotabpfn_stability_comparison.{png,pdf}`
  - `reports/gotabpfn_run_summary.json`
