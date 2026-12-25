# 高维小样本（HDLSS）特征选择：核心痛点与文献精读清单

> **定位说明（2026-12-04 历史拓展阅读）**：本清单用于 2024–2026 前沿文献背景速览与拓展阅读，**不作为课题现行实施协议**；现行拟议方法（折内重采样共识分组 + 两级选择、CSS 主对照、A0–A6 消融）与最新决策请见 [课题统一事实源（SSOT）](research-ssot.md)。
> 所有文献均已核对英文全称、作者、发表出处与检索编号，可直接按编号或标题检索全文。

---

## 一、 当前领域公认的 5 大核心痛点

结合 2024–2026 年顶会/顶刊综述与方法学论文，再对照我们在 `GSE252027`（$n = 22, p = 3,907$）上的实测现象，高维小样本特征选择真正尚未解决好的问题集中在以下 5 个方面：

### 1. “虚假自信”与预测–稳定性解耦（The Null Challenge）
- **痛点本质**：在超高维极小样本（$p \gg n$）中，哪怕随机抽取一小撮无关特征，有时也能凑出和复杂算法相近的交叉验证准确率；小样本下估计出的 CV 误差与真实泛化误差相关性很低。
- **本课题印证**：阶段 02 `union_22`（历史全样本固定差异池、`D7 vs 非 D7`）中 Elastic Net 的 200 折 CV AUROC 高达 `0.957`，但 1,000 次 Bootstrap 的 Jaccard 中位数仅 `0.212`，不仅漏掉了外部双队列极显著的 `Cthrc1`、`Postn`，且巨噬细胞相关基因 `Mrc1` 在四法 Bootstrap 综合均值中居首（`44.15%`；按单方法拆分，`Mrc1` 在 LASSO 中为第二 `62.3%`、在 Elastic Net 中为第四 `56.4%`，该两法第一均为 `Mrpl52`）。
- **可切入方向**：打破“只优化分类损失”的范式，将**稳定性指标**或**假发现率控制（FDR）**与预测性能联合优化，把跨队列复现能力作为核心检验目标。

### 2. 强共线性下的“多等价解”与“保留冗余 vs 误杀核心”两难
- **痛点本质**：转录组基因往往以通路/共表达模块成群波动，存在多个预测能力几乎等价的特征子集。
  - LASSO 类 $\ell_1$ 稀疏方法会在强相关模块中随机保留其一、丢弃其余，导致稳定性崩塌（如 `Cthrc1` 周围有 99 个 $|r| \ge 0.90$ 的邻居，LASSO 入选率被稀释至 `0%`）；
  - 单纯使用 Elastic Net 或常规图正则化把强相关模块全部拉平保留，又会导致选出的基因高度冗余，依然无法直接回答“每个模块里哪 1–2 个最适合做湿实验验证”。
- **可切入方向**：设计**两层结构化筛选机制**——先在模块/图结构层面稳住核心功能群（不因共线性误杀），再在模块内部结合中心度、效应量或稳定性去冗余精选代表基因。

### 3. 极小样本（$n \approx 20\sim 50$）下的超参选择与模型校准失效
- **痛点本质**：许多宣称适用于 HDLSS 的算法在 $n = 100\sim 300$ 时表现尚可，但落到 $n = 20\sim 50$ 的极端场景时，内部嵌套交叉验证每折只剩寥寥几个样本，导致验证误差方差极大——**选择正则化系数 $\lambda$ 或图权重超参的过程本身就在严重过拟合**。
- **可切入方向**：无参/自适应正则化、稳定性驱动的超参选择，或借力**免调参的表格基础模型（如 TabPFN）**的上下文学习（In-Context Learning）能力来辅助极小样本评估。

### 4. 局限于“单队列静态二分类”，忽视混杂因子、跨平台偏移与时序结构
- **痛点本质**：现有绝大多数 HDLSS 特征选择论文默认样本独立同分布（i.i.d.）且只做静态二分类，忽视了真实组学数据中的三大现实问题：
  1. **细胞组成混杂**（如 Bulk 分选混入少量免疫细胞导致 `Mrc1` 被误选）；
  2. **跨平台/跨组织分布偏移**（如 `Cxadr` 在芯片不显著、在全心 RNA-seq 反向）；
  3. **多时间点动态演化**（强行将 D0–D28 压成“D7 vs 非 D7”会丢失时序轨迹信息）。
- **可切入方向**：将**时序平滑/拐点约束**或**跨环境/去混杂不变性**融入 HDLSS 特征选择目标，直接避开传统静态二分类红海。

### 5. 宽表基础模型的“大矩阵压缩黑盒” vs “原始特征级可解释性”矛盾
- **痛点本质**：2025–2026 年爆发的表格基础模型（如 TabPFN）天生擅长极小样本，但原生输入受限于特征维度上限（难以直接吃下几千到几万维的转录组大矩阵）。最新顶会工作（如 ICML 2026 的 *GOTabPFN*）通过“图引导特征排序 + PCA 局部压缩成元特征 Token”突破了大矩阵瓶颈并大幅提升分类精度，但压缩成元特征后**无法直接稳定地反推出原始的 Top-K 关键差异基因**。
- **可切入方向**：在“图结构大矩阵前端压缩 + 冻结表格基础模型极小样本推理”之后，补齐**模块级归因 → 原始基因级稳定反推**的可解释筛选机制，兼顾基础模型的前沿性与转录组差异基因筛选的实际需求。

---

## 二、 建议精读的文献清单

> **建议阅读顺序**：先读 **轨道 1**（定评估标准与基准写法）→ 再读 **轨道 3 中的 GOTabPFN**（看 2026 顶会怎么改良宽大矩阵适配基础模型）→ 最后按需补读 **轨道 2**（图结构与强共线性处理）和 **DiffKnock**（统计 FDR 控制）。

### 轨道 1：多层次集成与稳定性评测（奠基 + 基准对标）

- [x] **1. Multi-level ensemble feature selection for omics data**
  - **作者**：Xiaojian Ding, Xin Wang, Shilin Chen, Kaixiang Wang
  - **出处**：*Pattern Recognition*, Vol. 173, 112809 (**2026**)
  - **精读关注点**：
    - 重点对照其多层次过滤、扰动集成与共识聚合的设计；
    - 记录其实验用到的**公开高维小样本组学基准数据集清单**（后续我们写小论文可直接复用同款基准）；
    - 思考它的局限：当底层基模型遇到极强共线性（如我们的 `Cthrc1` 模块）同时失灵时，纯外层集成能否挽救？

- [ ] **2. On the Stability of Feature Selection Algorithms**
  - **作者**：Sarah Nogueira, Konstantinos Sechidis, Gavin Brown
  - **出处**：*Journal of Machine Learning Research (JMLR)*, 2018（稳定性评测领域奠基必引文献）
  - **精读关注点**：
    - 理解为什么传统 Jaccard 指数在不同筛选数量 $k$ 下存在偏差，以及 **Nogueira 稳定性指数**满足的 5 条统计性质；
    - 了解如何计算稳定性的**置信区间与显著性假设检验**（未来论文中证明“我们的算法显著比基线更稳定”的必备工具）。

---

### 轨道 2：图结构先验、强共线性代理选择与排名不确定性（直击现行主线）

- [ ] **2b. Cluster Stability Selection (CSS)** ⭐ *现行核心主对照必读*
  - **作者**：Gregory Faletto, Jacob Bien
  - **出处**：`arXiv:2201.00494`（2022/2024，[arXiv 链接](https://arxiv.org/abs/2201.00494)）
  - **精读关注点**：
    - 理解强相关代理特征（correlated proxies）如何导致标准 Stability Selection 选票分散、遗漏真实相关群；
    - 对比 CSS 的先聚类后簇级稳定性选择、簇内最高频代表选择与本课题“折内重采样共识分组（$\alpha$ 不确定性惩罚 + 孤立阈值保护）+ 袋外损失边际降幅代表与统计备选”方案的机制差异。

- [ ] **2c. 相关代理特征选择与特征排名不确定性（补充检索入口）**
  - **检索主题**：Stability Selection（Meinshausen & Bühlmann, *JRSS-B* 2010）、Complementary Pairs Stability Selection（Shah & Samworth, *JRSS-B* 2013）、相似性校正稳定性度量（Zucknick 等 / Yu 等对强相关替代特征的稳定性修正）以及小样本特征排名分位区间与替换代价评估方法。
  - **精读关注点**：区分“可重复发现的功能模块（组级复现）”与“组内单基因可辨识性”，防止在强共线性下过度主张单基因唯一性。

- [ ] **3. Graph convolutional network-based feature selection for high-dimensional and low-sample size data (GRACES)**
  - **作者**：Can Chen, Scott T. Weiss, Yang-Yu Liu
  - **出处**：*Bioinformatics*, Vol. 39, Issue 4, btad135 (2023) · DOI: `10.1093/bioinformatics/btad135`
  - **精读关注点**：
    - 看作者在极小样本上如何构造**样本图**，并用迭代 GCN + Dropout / 噪声注入避免深度模型过拟合；
    - 对比其代码复杂度与计算开销，看是否适合作为我们后续实验的深度学习基线之一。

- [ ] **4. engGNN: a dual-graph neural network for omics-based disease classification and feature selection**
  - **作者**：Tiantian Yang, Yuxuan Wang, Zhenwei Zhou, Ching-Ti Liu
  - **出处**：*Briefings in Bioinformatics*, Vol. 27, Issue 5 (**2026**)
  - **精读关注点**：
    - 重点看“双图”设计：如何同时结合**数据驱动的特征相关图**与**外部生物先验相互作用图**来保留拓扑重要性；
    - 看它如何从图神经网络中导出最终的基因排序，以及在极小样本下的表现。

---

### 轨道 3：2025–2026 最新前沿（宽表基础模型大矩阵改良 + 统计 FDR 控制）

- [x] **5. GOTabPFN: From Feature Ordering to Compact Tokenization for Tabular Foundation Models on High-Dimensional Data** ⭐ *强烈优先精读*
  - **作者**：Al Zadid Sultan Bin Habib, Md Younus Ahamed, Prashnna Kumar Gyawali, Gianfranco Doretto, Donald A. Adjeroh
  - **出处**：*ICML 2026* · `arXiv:2606.05441`
  - **精读关注点**：
    - 重点读它的两大核心模块：**GO-LR**（基于相关图把高度相关的特征排到相邻位置）和 **NSC**（按局部邻域用 PCA 压缩成紧凑元特征 Token，喂给冻结的 TabPFN）；
    - **带着痛点读**：它把强相关基因压成元特征后，虽然分类很强，但**怎么反向定位到具体的原始差异基因**？这就是我们最容易切入的改良点！

- [ ] **6. DiffKnock: diffusion-based knockoff inference for neural networks with applications to single-cell RNA-sequencing data**
  - **作者**：Heng Ge, Wei Xue, Michael Wu, Qing Lu
  - **出处**：*Briefings in Bioinformatics*, Vol. 27, Issue 6 (**2026**)
  - **精读关注点**：
    - 了解什么是 **Knockoff（仿冒变量）统计推断**：在不依赖大样本渐近假设的前提下，如何给出严格的**有限样本假发现率（FDR）控制**；
    - 关注其在高度相关基因数据上构造仿冒变量时的难点与开销（评估是否过重、能否借鉴其思想做轻量化替代）。

#### 拓展速览（宽表基础模型同赛道参考，看摘要和实验表即可）

- [ ] **7. TabPFN-Wide: Continued Pre-Training for Extreme Feature Counts**
  - **作者**：Christopher Kolberg, Jules Kreuer, Jonas Huurdeman, Sofiane Ouaari, Katharina Eggensperger, Nico Pfeifer
  - **出处**：`arXiv:2510.06162` (2025/2026)
  - **关注点**：对比“继续预训练扩宽维度（重算力）”与 *GOTabPFN*“前端图压缩适配冻结模型（轻算力）”两条技术路线的优劣。

- [ ] **8. TabOmics: A Small, Open Tabular Foundation Model for Wide Omics Data**
  - **作者**：Andrea López-García, Luis Bote-Curiel, Francisco Javier Gimeno-Blanes, Sergio Muñoz-Romero
  - **出处**：`arXiv:2611.15329` (**2026**)
  - **关注点**：了解专为宽组学设计的轻量级开源表格基础模型（约 7.3M 参数）及其在多组学基准上的原生特征重要性评估方式。

---

## 三、 读文献时随手记录的 3 个统一问题

每读完一篇论文，建议在下面或本地笔记里只回答这 3 个问题，读完 4–5 篇后你的创新点就会非常清晰：

1. **它怎么处理 $p \gg n$ 和强共线性？**（靠惩罚项、靠图/聚类、靠重采样集成，还是靠压缩喂给基础模型？）
2. **它用了哪些公开基准数据集、哪些评价指标？**（尤其关注有没有评测**稳定性**、有没有做**外部独立队列泛化**、最小的样本量 $n$ 是多少？）
3. **放到我们的 `GSE252027`（$n = 22$、强共线、需要输出具体原始差异基因）上，它会卡在哪一步？**
