# 脚本与数据获取入口

从仓库根目录运行。项目依赖由 [pyproject.toml](../pyproject.toml) 和 [uv.lock](../uv.lock) 管理，Python 版本入口见 `.python-version`。现行数据可用性核查表与开题拟定候选池见 [课题统一事实源（SSOT）](../docs/research-ssot.md)。

> **跨平台环境提示**：当前 `pyproject.toml` 将 PyTorch 索引源锁定为 CUDA 13.0（`cu130`，适配 Windows RTX 3080）；在 **macOS** 环境下直接执行 `uv sync --locked` 可能因 CUDA 轮子源不匹配而失败，请先核查本地兼容 `.venv` 或按平台调整后再执行同步。

## 脚本清单与数据边界

| 脚本 / 入口 | 职责范围 | 产出位置与注意事项 |
|---|---|---|
| [download_data.py](download_data.py) | 按 [源文件清单](../provenance/download_manifest.csv) 恢复 **GSE252027 发现队列**定量归档、GEO 记录、作者代码、论文 XML 与 GRCm38.87 注释，并按 SHA-256 校验 | `datasets/GSE252027/original/` 及校验报告 `provenance/download_verification.json` |
| [download_hdlss_benchmarks.py](download_hdlss_benchmarks.py) | 下载与校验 **OpenML / GEO HDLSS 扩充基准**（如 `Prostate` 102×12,600 维、`SMK_CAN_187` 187×19,993 维等）并登记记录 | `datasets/hdlss_benchmarks/` 与 `download_records.json`（注意历史下载记录不等同于本机当前在位状态，且开题拟补候选队列暂不批量下载） |
| [build_matrix.py](build_matrix.py) / [integrate_metadata.py](integrate_metadata.py) | 发现队列原始定量矩阵整理与样本元数据整合工具 | 辅助构建与核查 `datasets/GSE252027/` 输入资产 |
| 阶段 03 清洗入口（`archive/experiments/03_external_validation/main.py --steps preprocess --output-dir runs/stage03`） | 下载、校验并清洗外部回顾性队列 **`GSE111059` 与 `GSE236374`** | 写入 `datasets/<GSE>/original/` 与 `runs/stage03/preprocessing/` |
| 单细胞原件与注释缓存（非本目录自动恢复） | 复跑阶段 03 单细胞需完整 `datasets/GSE163465/original/GSE163465_RAW.tar`（不可将 `.tar.part` 改名替代）；复跑阶段 01 富集与阶段 03 评估另需本地注释缓存 `.tools/org.Mm.eg.sqlite` | 详见 [阶段 01 文档](../archive/experiments/01_preprocessing_differential/docs/README.md) 与 [阶段 03 文档](../archive/experiments/03_external_validation/docs/README.md) |

## 运行示例

以下命令在仓库根目录执行（Windows PowerShell 示例；macOS 请使用 `/` 路径分隔符并注意上述 `cu130` 环境差异）：

```powershell
uv sync --locked
uv run --locked python -X utf8 scripts\download_data.py
```

源文件大小、恢复范围和具体来源见 [数据下载指南](../docs/guides/data-download.md)。下载成功后，先看 [数据说明](../datasets/README.md)，再按 [阶段 01 README](../archive/experiments/01_preprocessing_differential/docs/README.md) 或 [实验总览](../experiments/README.md) 开展相应分析。
