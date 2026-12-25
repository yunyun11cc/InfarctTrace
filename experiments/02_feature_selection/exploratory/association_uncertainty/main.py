"""实验一主入口：GSE252027 特征关联结构不确定性分析。"""

from __future__ import annotations

import argparse
import importlib
import json
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# 目录名含数字前缀，使用 importlib 安全导入包内模块
REPO_ROOT = Path(__file__).resolve().parents[4]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

_PKG = "experiments.02_feature_selection.exploratory.association_uncertainty"
_cfg = importlib.import_module(f"{_PKG}.config")
_loader = importlib.import_module(f"{_PKG}.data_loader")
_compute = importlib.import_module(f"{_PKG}.compute")
_viz = importlib.import_module(f"{_PKG}.visualize")

ACTIVE_DAYS = _cfg.ACTIVE_DAYS
ALPHAS = _cfg.ALPHAS
DEFAULT_OUTPUT_DIR = _cfg.DEFAULT_OUTPUT_DIR
INACTIVE_DAYS = _cfg.INACTIVE_DAYS
MAIN_ALPHA = _cfg.MAIN_ALPHA
N_RESAMPLES = _cfg.N_RESAMPLES
RESAMPLE_FRACTION = _cfg.RESAMPLE_FRACTION
SEED = _cfg.SEED
TOP_N_HEATMAP = _cfg.TOP_N_HEATMAP

load_gse252027_union_data = _loader.load_gse252027_union_data
build_residual_comparison_table = _compute.build_residual_comparison_table
generate_stratified_resamples = _compute.generate_stratified_resamples
run_association_uncertainty = _compute.run_association_uncertainty
verify_results = _compute.verify_results
generate_all_figures = _viz.generate_all_figures


def _save_top50_matrices(top50: dict[str, Any], mat_dir: Path, prefix: str = "top50") -> None:
    mat_dir.mkdir(parents=True, exist_ok=True)
    labels = top50["gene_labels"]
    ids = top50["gene_ids"]
    gene_meta = pd.DataFrame(
        {
            "cluster_order": np.arange(1, len(ids) + 1),
            "gene_id": ids,
            "display_label": labels,
            "full22_vst_var": top50["gene_vars"],
        }
    )
    gene_meta.to_csv(mat_dir / f"{prefix}_gene_order.tsv", sep="\t", index=False)

    items = [
        (f"{prefix}_full_signed_corr.tsv", top50["full_r"]),
        (f"{prefix}_full_abs_corr.tsv", top50["full_abs_r"]),
        (f"{prefix}_pre_penalty_mean_abs_corr.tsv", top50["mean_abs_r"]),
        (f"{prefix}_uncertainty_sd.tsv", top50["sd_r"]),
        (f"{prefix}_post_penalty_alpha{MAIN_ALPHA:.1f}_mean_W.tsv", top50["mean_W_alpha1"]),
    ]
    for fname, arr in items:
        pd.DataFrame(arr, index=labels, columns=labels).to_csv(mat_dir / fname, sep="\t")


def _write_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=2)


def run_experiment(
    output_dir: Path,
    n_resamples: int = N_RESAMPLES,
    seed: int = SEED,
    skip_residual: bool = False,
) -> None:
    t_start = time.perf_counter()
    mat_dir = output_dir / "matrices"
    tab_dir = output_dir / "tables"
    fig_dir = output_dir / "figures"
    rep_dir = output_dir / "reports"
    for d in (mat_dir, tab_dir, fig_dir, rep_dir):
        d.mkdir(parents=True, exist_ok=True)

    print("=== 实验一：GSE252027 特征关联结构不确定性分析 ===", flush=True)
    X, gene_df, sample_df, data_audit = load_gse252027_union_data()
    print(
        f"数据加载并核验完成: p={X.shape[0]} 基因, n={X.shape[1]} 样本 | "
        f"活跃期={data_audit['window_counts']['active_D3_D7_D14']}, "
        f"非活跃期={data_audit['window_counts']['inactive_D0_D1_D28']}",
        flush=True,
    )

    is_active = (sample_df["window"].to_numpy() == "active")
    resample_indices, resample_comp_df, tp_summary_df = generate_stratified_resamples(
        sample_df=sample_df, n_resamples=n_resamples, seed=seed, fraction=RESAMPLE_FRACTION
    )

    # 保存样本与重采样组成表
    sample_df.to_csv(tab_dir / "analysis_samples.tsv", sep="\t", index=False)
    gene_df.to_csv(tab_dir / "candidate_genes_audit.tsv", sep="\t", index=False)
    resample_comp_df.to_csv(tab_dir / "resample_composition.tsv", sep="\t", index=False)
    tp_summary_df.to_csv(tab_dir / "resample_timepoint_summary.tsv", sep="\t", index=False)

    # 1. 主分析：原始 Pearson 相关
    raw_res = run_association_uncertainty(
        X=X,
        gene_df=gene_df,
        is_active_mask=is_active,
        resample_indices=resample_indices,
        alphas=ALPHAS,
        residualize=False,
        label="raw",
        verbose=True,
    )
    raw_checks = verify_results(raw_res, sample_df, resample_comp_df, fraction=RESAMPLE_FRACTION)
    if not raw_checks["all_passed"]:
        raise RuntimeError(f"原始相关核验失败: {raw_checks}")

    # 保存主分析矩阵与统计表
    _save_top50_matrices(raw_res["top50"], mat_dir, prefix="top50")
    for name, df in raw_res["tables"].items():
        if isinstance(df, pd.DataFrame):
            df.to_csv(tab_dir / f"{name}.tsv", sep="\t", index=False)

    # 2. 补充分析：去除时间窗均值后的残差相关（与原始结果严格分开保存）
    resid_checks: dict[str, Any] | None = None
    resid_elapsed = 0.0
    if not skip_residual:
        resid_res = run_association_uncertainty(
            X=X,
            gene_df=gene_df,
            is_active_mask=is_active,
            resample_indices=resample_indices,
            alphas=ALPHAS,
            residualize=True,
            label="window_residual",
            verbose=True,
        )
        resid_checks = verify_results(resid_res, sample_df, resample_comp_df, fraction=RESAMPLE_FRACTION)
        if not resid_checks["all_passed"]:
            raise RuntimeError(f"残差相关核验失败: {resid_checks}")
        resid_elapsed = resid_res["elapsed_total_sec"]

        _save_top50_matrices(resid_res["top50"], mat_dir, prefix="residual_top50")
        for name, df in resid_res["tables"].items():
            if isinstance(df, pd.DataFrame):
                df.to_csv(tab_dir / f"residual_{name}.tsv", sep="\t", index=False)

        cmp_df = build_residual_comparison_table(raw_res, resid_res)
        cmp_df.to_csv(tab_dir / "residual_comparison_summary.tsv", sep="\t", index=False)

    # 3. 科研绘图（PNG 300 DPI + SVG + PDF）
    print("\n开始绘制科研图件（PNG 300 DPI / SVG / PDF）...", flush=True)
    saved_figures = generate_all_figures(raw_res, fig_dir)
    print(f"共生成 {len(saved_figures)} 个图件文件 -> {fig_dir}", flush=True)

    # 4. 保存校验报告与完整运行元数据
    verification_report = {
        "raw": raw_checks,
        "window_residual": resid_checks,
        "all_passed": bool(raw_checks["all_passed"] and (resid_checks is None or resid_checks["all_passed"])),
    }
    _write_json(verification_report, rep_dir / "verification_report.json")

    run_metadata = {
        "experiment": "GSE252027_association_uncertainty_v1",
        "scope_note": "固定历史全数据 D3/D7 差异并集候选池（3,907 基因）下的探索性描述诊断，不用于泛化性能估计，也不替代正式实验的训练折内预筛。",
        "parameters": {
            "seed": seed,
            "n_resamples": n_resamples,
            "resample_fraction": RESAMPLE_FRACTION,
            "active_days": list(ACTIVE_DAYS),
            "inactive_days": list(INACTIVE_DAYS),
            "alphas": list(ALPHAS),
            "main_alpha": MAIN_ALPHA,
            "top_n_heatmap": TOP_N_HEATMAP,
            "sd_ddof": 1,
            "sd_computed_on": "signed Pearson r_ij^(b)",
            "penalty_formula": "W_ij^(b) = max(0, |r_ij^(b)| - alpha * S_ij)",
            "zero_var_handling": "Set pairwise correlation to NaN; never impute to 0",
        },
        "data_audit": data_audit,
        "zero_var_audit_raw": raw_res["tables"]["zero_var_audit"],
        "zero_var_audit_residual": (
            resid_res["tables"]["zero_var_audit"] if not skip_residual else None
        ),
        "runtime": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "raw_compute_sec": raw_res["elapsed_total_sec"],
            "residual_compute_sec": resid_elapsed,
            "total_sec": float(time.perf_counter() - t_start),
        },
        "output_dir": str(output_dir),
        "figures_count": len(saved_figures),
    }
    _write_json(run_metadata, rep_dir / "run_metadata.json")

    print("\n=== 运行与核验全部完成 ===", flush=True)
    print(f"核验结果 all_passed = {verification_report['all_passed']}", flush=True)
    print(f"总耗时: {run_metadata['runtime']['total_sec']:.2f}s | 输出目录: {output_dir}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="输出目录")
    parser.add_argument("--n-resamples", type=int, default=N_RESAMPLES, help="重采样次数 B")
    parser.add_argument("--seed", type=int, default=SEED, help="随机种子")
    parser.add_argument("--skip-residual", action="store_true", help="跳过残差相关补充分析")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run_experiment(
        output_dir=args.output_dir,
        n_resamples=args.n_resamples,
        seed=args.seed,
        skip_residual=args.skip_residual,
    )
