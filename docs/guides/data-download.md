# 数据下载、恢复与本机校验指南

本指南区分发现队列数据、扩充 HDLSS 基准、外部回顾性队列、单细胞原件与注释缓存的获取边界；各数据集最新本机在位状态与校验值汇总见 [课题统一事实源（SSOT）](../research-ssot.md)。

## 1. 发现队列 `GSE252027` 恢复

仓库记录了源地址与 SHA-256，大体积定量归档、基因注释和本地论文全文由下载脚本恢复。安装依赖和运行脚本的命令见 [脚本与数据获取入口](../../scripts/README.md)。

- 脚本 `scripts/download_data.py` 按 [下载清单](../../provenance/download_manifest.csv) 和 [注释来源记录](../../provenance/annotation_download_2026-11-08.json) 恢复定量归档、family SOFT、作者代码、可获得的论文 XML 与 GRCm38.87 注释。已有文件按 SHA-256 校验，运行记录写到 `provenance/download_verification.json`。
- 每个源文件及其用途见 [GSE252027 数据手册](../../datasets/GSE252027/README.md)。源清单同时保留论文 PDF 等参考来源，实际分析所需文件由脚本筛选。

## 2. 扩充 HDLSS 基准、外部队列与单细胞/注释缓存

- **扩充 HDLSS 基准（`datasets/hdlss_benchmarks/`）**：由 [download_hdlss_benchmarks.py](../../scripts/download_hdlss_benchmarks.py) 下载与校验并记录于 `download_records.json`。需严格区分**历史下载记录**与**本机在位状态**（例如本机当前仅 `Prostate` 102×12,600 维与 `SMK_CAN_187` 187×19,993 维 ARFF 在位并通过 SHA-256 校验，`GSE59867/` 目录缺失，`GSE66360` 缺表达矩阵且已退出正式基准）；开题阶段拟定的其余候选队列暂不批量下载，详见 [扩充数据集计划](../dataset-expansion-plan.md)。
- **外部回顾性队列（`GSE111059`、`GSE236374`）**：由阶段 03 清洗入口（`archive/experiments/03_external_validation/main.py --steps preprocess --output-dir runs/stage03`）按 `assets/sources.json` 自动下载并做 SHA-256 校验，详见 [外部队列清洗说明](../../archive/experiments/03_external_validation/docs/cohort_preprocessing.md)。
- **单细胞原件与小鼠注释缓存**：复跑阶段 03 单细胞需完整 `datasets/GSE163465/original/GSE163465_RAW.tar`（本机当前仅有 SHA-256 前缀 `3823f121` 的 `.tar.part` 碎片，与期望 `4ce64a86` 不符，**严禁改名替代**）；复跑阶段 01 富集与阶段 03 评估另需本地注释缓存 `.tools/org.Mm.eg.sqlite`。

## 3. 跨平台依赖环境注意事项

当前 [pyproject.toml](../../pyproject.toml) 将 PyTorch 索引源锁定为 CUDA 13.0（`cu130`），适配 Windows CUDA 环境；在 **macOS** 环境下直接执行 `uv sync --locked` 可能遇到 CUDA 依赖不兼容问题，查阅已有归档无需重新同步依赖，需本地复跑时请先确认兼容环境。
