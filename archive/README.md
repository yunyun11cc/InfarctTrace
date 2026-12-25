# 预实验归档

2026-12-18 将原 `experiments/01…03` 和 `outputs/01…03` 整体迁入本目录。阶段编号沿用旧实验。后续研究从[正式实验](../experiments/README.md)进入。

| 预实验 | 实现与文档 | 历史结果 |
|---|---|---|
| 01 小鼠时序数据质控和差异分析 | [阶段 01](experiments/01_preprocessing_differential/docs/README.md) | [矩阵、差异与富集](outputs/01_preprocessing_differential/) |
| 02 固定池基线、时间窗诊断、方法复现与人类对照 | [阶段 02](experiments/02_feature_selection/docs/README.md) | [按方法和任务归档](outputs/02_feature_selection/) |
| 03 旧九基因回顾性复核 | [阶段 03](experiments/03_external_validation/docs/README.md) | [清洗、评估、单细胞和汇总](outputs/03_external_validation/) |

[历史结果摘要](experiments/README.md#历史结果摘要) · [逐文件索引](../docs/outputs.md) · [复跑前置条件](../README.md#快速复现与本机前置说明)

## 路径与完整性

- 从仓库根目录运行，原命令的 `experiments/0…` 改为 `archive/experiments/0…`。Python 模块前缀改为 `archive.experiments`。数据、注释缓存和环境仍位于仓库根目录。
- 历史报告和清洗元数据保留当时记录的路径。解析其中的 `outputs/0…` 或 `experiments/0…` 时以本目录为基准。下载脚本的新校验记录写入根目录 `provenance/download_verification.json`。
- **默认配置仍指向归档。** 复跑阶段 01 时单独设置 `INFARCTTRACE_STAGE1_OUTPUT`，结束后取消该变量。阶段 02、03 及各基准显式传入 `--output-dir`。仅重绘或汇总时先复制所需上游文件到独立工作目录。根目录 `runs/` 已由 Git 忽略。
- [SHA256SUMS](SHA256SUMS) 记录迁移前全部 200 个受版本控制的产物。从仓库根目录执行以下只读校验。

```sh
uv run --locked python -m unittest archive.test_archive
# 仅核查文件时也可使用
(cd archive && shasum -a 256 -c SHA256SUMS)
```
