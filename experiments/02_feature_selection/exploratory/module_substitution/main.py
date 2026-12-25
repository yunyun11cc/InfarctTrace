"""实验二主入口：强相关特征的替代选择现象与模块稳定性分析（GSE252027）。"""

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

REPO_ROOT = Path(__file__).resolve().parents[4]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

_PKG = "experiments.02_feature_selection.exploratory.module_substitution"
_cfg = importlib.import_module(f"{_PKG}.config")
_mod = importlib.import_module(f"{_PKG}.modules")
_sel = importlib.import_module(f"{_PKG}.feature_selectors")
_ana = importlib.import_module(f"{_PKG}.analysis")
_viz = importlib.import_module(f"{_PKG}.visualize")
_exp1_loader = importlib.import_module(
    "experiments.02_feature_selection.exploratory.association_uncertainty.data_loader"
)


def _write_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=2)


def _cross_check_exp1_alignment(data_audit: dict[str, Any]) -> dict[str, Any]:
    """核对实验二输入与实验一 run_metadata.json 的样本、基因维度与 SHA-256 是否完全一致。"""
    if not _cfg.EXP1_METADATA_PATH.exists():
        return {"checked": False, "reason": "未找到实验一 metadata 文件"}
    with _cfg.EXP1_METADATA_PATH.open("r", encoding="utf-8") as fh:
        m1 = json.load(fh)
    a1 = m1["data_audit"]
    matches = {
        "vst_sha256_match": a1["inputs"]["vst_sha256"] == data_audit["inputs"]["vst_sha256"],
        "union_sha256_match": a1["inputs"]["union_sha256"] == data_audit["inputs"]["union_sha256"],
        "samples_sha256_match": a1["inputs"]["samples_sha256"] == data_audit["inputs"]["samples_sha256"],
        "shape_match": a1["selected_matrix_shape"] == data_audit["selected_matrix_shape"],
        "timepoint_counts_match": a1["timepoint_counts"] == data_audit["timepoint_counts"],
    }
    if not all(matches.values()):
        raise RuntimeError(f"与实验一输入核对不一致: {matches}")
    return {"checked": True, "all_match": True, **matches}


def run_experiment(
    output_dir: Path,
    methods: tuple[str, ...] = _cfg.METHODS,
    jobs: int = _cfg.DEFAULT_JOBS,
    n_perms: int = _cfg.N_RANDOM_PERMS,
    skip_exp1_corr_sens: bool = False,
) -> None:
    t0 = time.perf_counter()
    mat_dir = output_dir / "matrices"
    tab_dir = output_dir / "tables"
    fig_dir = output_dir / "figures"
    rep_dir = output_dir / "reports"
    for d in (mat_dir, tab_dir, fig_dir, rep_dir):
        d.mkdir(parents=True, exist_ok=True)

    print("=== 实验二：强相关特征替代选择与模块稳定性分析（GSE252027） ===", flush=True)
    X, gene_df, sample_df, data_audit = _exp1_loader.load_gse252027_union_data()
    exp1_align = _cross_check_exp1_alignment(data_audit)
    y = (sample_df["window"].to_numpy() == "active").astype(int)
    p, n = X.shape
    print(f"数据核验完成（与实验一完全一致={exp1_align.get('all_match')}）: p={p}, n={n}, 活跃={int(y.sum())}, 非活跃={int((1-y).sum())}", flush=True)

    # 1. 构建固定参考模块（h = 0.2, 0.3, 0.4）
    full_R, full_abs_R = _mod.compute_abs_pearson_matrix(X)
    ref_bundles = _mod.build_reference_modules(
        full_abs_R, gene_df, cutoffs=_cfg.SENSITIVITY_CUTOFFS, id_prefix="M"
    )
    main_bundle = ref_bundles[_cfg.MAIN_CUTOFF]
    main_bundle["gene_module_mapping"].to_csv(tab_dir / "gene_module_mapping.tsv", sep="\t", index=False)
    main_bundle["module_summary"].to_csv(tab_dir / "module_summary.tsv", sep="\t", index=False)
    for h, b in ref_bundles.items():
        ov = b["overview"]
        print(
            f"  参考分组 h={h:.1f}: 模块={ov['n_modules']} (单基因={ov['n_singletons']} [{ov['pct_singletons']:.1f}%], "
            f"多成员={ov['n_multi_member']}, 最大={ov['size_max']}, 中位={ov['size_median']:.1f})",
            flush=True,
        )

    # 2. 可选独立分组灵敏度：基于实验一 100 次重采样平均绝对相关矩阵 (h=0.3)
    exp1_bundle = None
    if not skip_exp1_corr_sens:
        print("\n计算实验一 100 次重采样平均绝对相关矩阵（独立分组灵敏度）...", flush=True)
        exp1_abs_R = _mod.compute_exp1_mean_abs_corr_matrix(X, sample_df, n_resamples=100, seed=42)
        exp1_bundle = _mod.build_reference_modules(
            exp1_abs_R, gene_df, cutoffs=(_cfg.MAIN_CUTOFF,), id_prefix="EM"
        )[_cfg.MAIN_CUTOFF]
        ov = exp1_bundle["overview"]
        print(
            f"  实验一平均|r|分组 h={_cfg.MAIN_CUTOFF:.1f}: 模块={ov['n_modules']} "
            f"(单基因={ov['n_singletons']}, 多成员={ov['n_multi_member']}, 最大={ov['size_max']})",
            flush=True,
        )

    # 3. 重复分层 4×50 CV 特征选择（所有方法共享完全相同的 200 折划分）
    splits = _sel.make_repeated_cv_splits(y, n_splits=_cfg.N_SPLITS, n_repeats=_cfg.N_REPEATS, seed=_cfg.SEED)
    # 保存划分表
    split_rows = [
        {
            "split_id": sp["split_id"],
            "repeat_id": sp["repeat_id"],
            "fold_id": sp["fold_id"],
            "train_indices": ",".join(str(i) for i in sp["train_idx"]),
            "test_indices": ",".join(str(i) for i in sp["test_idx"]),
            "n_train": int(len(sp["train_idx"])),
            "n_test": int(len(sp["test_idx"])),
            "n_train_active": int(y[sp["train_idx"]].sum()),
        }
        for sp in splits
    ]
    pd.DataFrame(split_rows).to_csv(tab_dir / "cv_splits_4x50.tsv", sep="\t", index=False)

    sel_results = _sel.run_repeated_selection(
        X=X, y=y, splits=splits, methods=methods, jobs=jobs, seed=_cfg.SEED, top_k=_cfg.TOP_K
    )

    # 4. 逐方法计算单基因、真实模块、随机模块对照、替代选择与共选分析
    gene_to_mod = main_bundle["gene_to_mod_idx"]
    n_mods = len(main_bundle["module_summary"])
    gids = gene_df["gene_id"].astype(str).to_numpy()
    glabels = gene_df["display_label"].astype(str).to_numpy()
    mod_ids_arr = main_bundle["module_summary"]["module_id"].to_numpy(dtype=object)
    mod_sizes_arr = main_bundle["module_summary"]["module_size"].to_numpy(dtype=int)

    per_method_data: dict[str, dict[str, Any]] = {}
    fold_gene_rows: list[dict[str, Any]] = []
    fold_mod_rows: list[dict[str, Any]] = []
    gene_freq_frames: list[pd.DataFrame] = []
    mod_freq_frames: list[pd.DataFrame] = []
    pair_frames: list[pd.DataFrame] = []
    coselect_rows: list[dict[str, Any]] = []
    stab_rows: list[dict[str, Any]] = []
    rand_rows: list[dict[str, Any]] = []
    padding_audit: dict[str, Any] = {}

    print(f"\n执行单基因/模块稳定性统计与 {n_perms} 次随机模块置换对照...", flush=True)
    for m_i, method in enumerate(methods):
        sr = sel_results[method]
        sel_idx = sr["selected_indices"]
        sel_scores = sr["selected_scores"]
        n_nz = sr["n_nonzero"]
        n_pad = sr["n_padded"]
        padding_audit[method] = {
            "padded_folds": int(sr["padded_folds"]),
            "total_folds": len(splits),
            "min_nonzero": int(n_nz.min()),
            "median_nonzero": float(np.median(n_nz)),
            "max_nonzero": int(n_nz.max()),
        }

        Z_gene = _ana.build_binary_gene_matrix(sel_idx, p)
        Z_mod, C_mod = _ana.map_genes_to_module_matrix(sel_idx, gene_to_mod, n_mods)

        # 保存完整二值选择矩阵（gzip 压缩节省空间）
        pd.DataFrame(Z_gene.astype(np.int8), columns=gids).to_csv(
            mat_dir / f"{method.lower()}_fold_x_gene_binary.tsv.gz", sep="\t", index=False
        )
        pd.DataFrame(Z_mod.astype(np.int8), columns=mod_ids_arr).to_csv(
            mat_dir / f"{method.lower()}_fold_x_module_binary.tsv.gz", sep="\t", index=False
        )
        pd.DataFrame(C_mod.astype(np.int8), columns=mod_ids_arr).to_csv(
            mat_dir / f"{method.lower()}_fold_x_module_count.tsv.gz", sep="\t", index=False
        )

        # 逐折记录表
        for f_i, sp in enumerate(splits):
            tr_gsm = ",".join(sample_df.iloc[sp["train_idx"]]["GSM编号"].astype(str).tolist())
            for r_pos in range(_cfg.TOP_K):
                gi = int(sel_idx[f_i, r_pos])
                mi = int(gene_to_mod[gi])
                fold_gene_rows.append(
                    {
                        "method": method,
                        "split_id": sp["split_id"],
                        "repeat_id": sp["repeat_id"],
                        "fold_id": sp["fold_id"],
                        "train_gsm_ids": tr_gsm,
                        "rank": r_pos + 1,
                        "gene_id": gids[gi],
                        "gene_label": glabels[gi],
                        "score_or_coef": float(sel_scores[f_i, r_pos]),
                        "n_nonzero_train": int(n_nz[f_i]),
                        "n_padded_fold": int(n_pad[f_i]),
                        "pad_rule": sr["pad_rules"][f_i],
                        "module_id": mod_ids_arr[mi],
                        "module_size": int(mod_sizes_arr[mi]),
                        "module_selected_member_count": int(C_mod[f_i, mi]),
                    }
                )
            sel_mods_fold = np.flatnonzero(Z_mod[f_i] > 0.5)
            for mi in sel_mods_fold:
                fold_mod_rows.append(
                    {
                        "method": method,
                        "split_id": sp["split_id"],
                        "repeat_id": sp["repeat_id"],
                        "fold_id": sp["fold_id"],
                        "module_id": mod_ids_arr[mi],
                        "module_size": int(mod_sizes_arr[mi]),
                        "selected_member_count": int(C_mod[f_i, mi]),
                        "n_distinct_modules_in_fold": int(len(sel_mods_fold)),
                    }
                )

        # 稳定性与随机对照
        g_stats = _ana.compute_stability_metrics(Z_gene)
        m_stats = _ana.compute_stability_metrics(Z_mod)
        rand_base = _ana.run_random_module_baseline(
            sel_idx, gene_to_mod, n_mods,
            real_jaccard=m_stats["jaccard_mean"],
            real_nogueira=m_stats["nogueira_phi"],
            n_perms=n_perms,
            seed=_cfg.RANDOM_PERM_SEED + m_i,
        )

        # 频率、替代选择与共选
        gene_freq_df = _ana.compute_gene_selection_frequency(method, Z_gene, sel_idx, gene_df, main_bundle["gene_module_mapping"])
        mod_freq_df, pairs_df, cosel = _ana.analyze_substitution_and_coselection(
            method, Z_gene, Z_mod, C_mod, gene_df, main_bundle["module_summary"], gene_to_mod, full_R
        )

        gene_freq_frames.append(gene_freq_df)
        mod_freq_frames.append(mod_freq_df)
        if len(pairs_df) > 0:
            pair_frames.append(pairs_df)
        coselect_rows.append(cosel)

        rj, rn = rand_base["jaccard"], rand_base["nogueira"]
        stab_rows.append(
            {
                "method": method,
                "method_label": _cfg.METHOD_LABELS[method],
                "gene_universe_d": g_stats["universe_d"],
                "gene_k_mean": g_stats["k_mean"],
                "gene_selection_ratio": g_stats["selection_ratio"],
                "gene_jaccard_mean": g_stats["jaccard_mean"],
                "gene_jaccard_sd": g_stats["jaccard_sd"],
                "gene_nogueira": g_stats["nogueira_phi"],
                "gene_nogueira_ci95_low": g_stats["nogueira_ci95_low"],
                "gene_nogueira_ci95_high": g_stats["nogueira_ci95_high"],
                "gene_distinct_selected": g_stats["n_ever_selected"],
                "gene_freq_ge_10pct": g_stats["n_freq_ge_10pct"],
                "gene_freq_ge_20pct": g_stats["n_freq_ge_20pct"],
                "gene_freq_ge_50pct": g_stats["n_freq_ge_50pct"],
                "gene_freq_ge_80pct": g_stats["n_freq_ge_80pct"],
                "gene_max_freq": g_stats["max_freq"],
                "mod_universe_d": m_stats["universe_d"],
                "mod_k_mean": m_stats["k_mean"],
                "mod_k_min": m_stats["k_min"],
                "mod_k_max": m_stats["k_max"],
                "mod_selection_ratio": m_stats["selection_ratio"],
                "mod_jaccard_mean": m_stats["jaccard_mean"],
                "mod_jaccard_sd": m_stats["jaccard_sd"],
                "mod_nogueira": m_stats["nogueira_phi"],
                "mod_nogueira_ci95_low": m_stats["nogueira_ci95_low"],
                "mod_nogueira_ci95_high": m_stats["nogueira_ci95_high"],
                "mod_distinct_selected": m_stats["n_ever_selected"],
                "mod_freq_ge_50pct": m_stats["n_freq_ge_50pct"],
                "mod_freq_ge_80pct": m_stats["n_freq_ge_80pct"],
                "mod_max_freq": m_stats["max_freq"],
                "rand_jaccard_mean": rj["rand_mean"],
                "rand_jaccard_sd": rj["rand_sd"],
                "rand_jaccard_q2_5": rj["rand_q2_5"],
                "rand_jaccard_q97_5": rj["rand_q97_5"],
                "diff_jaccard_real_minus_rand": rj["diff_real_minus_rand"],
                "jaccard_perm_p": rj["perm_p_one_sided"],
                "rand_nogueira_mean": rn["rand_mean"],
                "rand_nogueira_sd": rn["rand_sd"],
                "rand_nogueira_q2_5": rn["rand_q2_5"],
                "rand_nogueira_q97_5": rn["rand_q97_5"],
                "diff_nogueira_real_minus_rand": rn["diff_real_minus_rand"],
                "nogueira_perm_p": rn["perm_p_one_sided"],
            }
        )

        rand_rows.append(
            {
                "method": method,
                "cutoff_h": _cfg.MAIN_CUTOFF,
                "n_perms": n_perms,
                "real_jaccard": rj["real"],
                "rand_jaccard_mean": rj["rand_mean"],
                "rand_jaccard_sd": rj["rand_sd"],
                "rand_jaccard_q2_5": rj["rand_q2_5"],
                "rand_jaccard_q97_5": rj["rand_q97_5"],
                "jaccard_diff_real_minus_rand": rj["diff_real_minus_rand"],
                "jaccard_real_percentile": rj["real_percentile"],
                "jaccard_perm_p_one_sided": rj["perm_p_one_sided"],
                "real_nogueira": rn["real"],
                "rand_nogueira_mean": rn["rand_mean"],
                "rand_nogueira_sd": rn["rand_sd"],
                "rand_nogueira_q2_5": rn["rand_q2_5"],
                "rand_nogueira_q97_5": rn["rand_q97_5"],
                "nogueira_diff_real_minus_rand": rn["diff_real_minus_rand"],
                "nogueira_real_percentile": rn["real_percentile"],
                "nogueira_perm_p_one_sided": rn["perm_p_one_sided"],
                "rand_k_mean": rand_base["rand_k_mean"],
            }
        )

        per_method_data[method] = {
            "Z_gene": Z_gene,
            "Z_mod": Z_mod,
            "C_mod": C_mod,
            "gene_stats": g_stats,
            "mod_stats": m_stats,
            "rand_baseline": rand_base,
            "gene_freq_df": gene_freq_df,
            "mod_freq_df": mod_freq_df,
            "pairs_df": pairs_df,
        }
        print(
            f"  [{_cfg.METHOD_LABELS[method]}] Gene J={g_stats['jaccard_mean']:.3f}/N={g_stats['nogueira_phi']:.3f} | "
            f"Mod J={m_stats['jaccard_mean']:.3f}/N={m_stats['nogueira_phi']:.3f} | "
            f"Rand J={rj['rand_mean']:.3f}/N={rn['rand_mean']:.3f} (p_J={rj['perm_p_one_sided']:.4f}, p_N={rn['perm_p_one_sided']:.4f}) | "
            f"严格4.5模块={cosel['strict_4_5_modules_count']}",
            flush=True,
        )

    # 5. 分组截断距离敏感性分析（h = 0.2, 0.3, 0.4 + 实验一重采样平均 |r| 分组）
    print("\n执行分组截断距离与参考相关矩阵敏感性分析...", flush=True)
    sens_rows: list[dict[str, Any]] = []
    sens_sources: list[tuple[str, dict[str, Any]]] = [
        ("full_sample_abs_corr", ref_bundles[h]) for h in _cfg.SENSITIVITY_CUTOFFS
    ]
    if exp1_bundle is not None:
        sens_sources.append(("exp1_resample_mean_abs_corr", exp1_bundle))

    for src_name, bundle in sens_sources:
        g2m = bundle["gene_to_mod_idx"]
        nm = len(bundle["module_summary"])
        ov = bundle["overview"]
        for m_i, method in enumerate(methods):
            sel_idx = sel_results[method]["selected_indices"]
            Zm, _ = _ana.map_genes_to_module_matrix(sel_idx, g2m, nm)
            ms = _ana.compute_stability_metrics(Zm)
            rb = _ana.run_random_module_baseline(
                sel_idx, g2m, nm,
                real_jaccard=ms["jaccard_mean"],
                real_nogueira=ms["nogueira_phi"],
                n_perms=n_perms,
                seed=_cfg.RANDOM_PERM_SEED + 100 + m_i,
            )
            sens_rows.append(
                {
                    "grouping_source": src_name,
                    "cutoff_h": ov["cutoff_h"],
                    "n_modules": ov["n_modules"],
                    "n_singletons": ov["n_singletons"],
                    "max_module_size": ov["size_max"],
                    "method": method,
                    "mod_k_mean": ms["k_mean"],
                    "mod_jaccard_mean": ms["jaccard_mean"],
                    "rand_jaccard_mean": rb["jaccard"]["rand_mean"],
                    "rand_jaccard_q2_5": rb["jaccard"]["rand_q2_5"],
                    "rand_jaccard_q97_5": rb["jaccard"]["rand_q97_5"],
                    "diff_jaccard": rb["jaccard"]["diff_real_minus_rand"],
                    "jaccard_perm_p": rb["jaccard"]["perm_p_one_sided"],
                    "mod_nogueira": ms["nogueira_phi"],
                    "rand_nogueira_mean": rb["nogueira"]["rand_mean"],
                    "rand_nogueira_q2_5": rb["nogueira"]["rand_q2_5"],
                    "rand_nogueira_q97_5": rb["nogueira"]["rand_q97_5"],
                    "diff_nogueira": rb["nogueira"]["diff_real_minus_rand"],
                    "nogueira_perm_p": rb["nogueira"]["perm_p_one_sided"],
                }
            )

    # 6. 写出所有要求的统计表
    stab_df = pd.DataFrame(stab_rows)
    sens_df = pd.DataFrame(sens_rows)
    pd.DataFrame(fold_gene_rows).to_csv(tab_dir / "fold_selected_genes.tsv", sep="\t", index=False)
    pd.DataFrame(fold_mod_rows).to_csv(tab_dir / "fold_selected_modules.tsv", sep="\t", index=False)
    pd.concat(gene_freq_frames, ignore_index=True).to_csv(tab_dir / "gene_selection_frequency.tsv", sep="\t", index=False)
    pd.concat(mod_freq_frames, ignore_index=True).to_csv(tab_dir / "module_selection_frequency.tsv", sep="\t", index=False)
    stab_df.to_csv(tab_dir / "gene_vs_module_stability.tsv", sep="\t", index=False)
    pd.DataFrame(rand_rows).to_csv(tab_dir / "random_module_baseline.tsv", sep="\t", index=False)
    if pair_frames:
        pd.concat(pair_frames, ignore_index=True).to_csv(tab_dir / "substitution_pairs.tsv", sep="\t", index=False)
    else:
        pd.DataFrame().to_csv(tab_dir / "substitution_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(coselect_rows).to_csv(tab_dir / "within_module_coselection.tsv", sep="\t", index=False)
    sens_df.to_csv(tab_dir / "clustering_sensitivity.tsv", sep="\t", index=False)

    # 7. 若任意折出现非零补齐，补充“仅非零特征”敏感性核查
    nonzero_sensitivity: dict[str, Any] = {}
    for method in methods:
        sr = sel_results[method]
        if sr["padded_folds"] > 0:
            Z_nz = np.zeros((len(splits), p), dtype=np.float64)
            for fi, arr in enumerate(sr["nonzero_sets"]):
                if len(arr) > 0:
                    Z_nz[fi, arr] = 1.0
            nonzero_sensitivity[method] = _ana.compute_stability_metrics(Z_nz)

    # 8. 核验
    verification = _ana.verify_all_calculations(p, main_bundle, per_method_data)
    if not verification["all_passed"]:
        raise RuntimeError(f"计算核验失败: {verification}")
    _write_json(verification, rep_dir / "verification_report.json")

    # 9. 科研绘图（图 1–5，PNG 300 DPI / SVG / PDF）
    print("\n开始绘制图 1–5（PNG 300 DPI / SVG / PDF）...", flush=True)
    saved_figs, chosen_cache = _viz.generate_all_figures(stab_df, per_method_data, sens_df, methods, fig_dir)
    print(f"共生成 {len(saved_figs)} 个图件文件 -> {fig_dir}", flush=True)

    run_metadata = {
        "experiment": "GSE252027_module_substitution_v1",
        "scope_note": "固定历史全数据 D3/D7 差异并集候选池（3,907 基因）与固定参考模块下的探索性选择行为诊断；不用于估计泛化性能，也不作为新算法有效性证明。",
        "exp1_alignment": exp1_align,
        "parameters": {
            "seed": _cfg.SEED,
            "n_splits": _cfg.N_SPLITS,
            "n_repeats": _cfg.N_REPEATS,
            "total_folds": len(splits),
            "top_k": _cfg.TOP_K,
            "methods": list(methods),
            "main_cutoff_h": _cfg.MAIN_CUTOFF,
            "sensitivity_cutoffs_h": list(_cfg.SENSITIVITY_CUTOFFS),
            "n_random_perms": n_perms,
            "random_perm_seed": _cfg.RANDOM_PERM_SEED,
        },
        "data_audit": data_audit,
        "clustering_overviews": {str(h): b["overview"] for h, b in ref_bundles.items()},
        "exp1_mean_abs_corr_overview": exp1_bundle["overview"] if exp1_bundle else None,
        "padding_audit": padding_audit,
        "nonzero_only_sensitivity": nonzero_sensitivity,
        "figure2_selection_rules": {m: info["rule"] for m, info in chosen_cache.items()},
        "runtime": {
            "python": sys.version,
            "platform": platform.platform(),
            "total_sec": float(time.perf_counter() - t0),
        },
        "output_dir": str(output_dir),
        "figures_count": len(saved_figs),
    }
    _write_json(run_metadata, rep_dir / "run_metadata.json")
    print(f"\n=== 实验二全部完成! all_passed={verification['all_passed']} | 总耗时={run_metadata['runtime']['total_sec']:.2f}s ===", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=_cfg.DEFAULT_OUTPUT_DIR)
    parser.add_argument("--jobs", type=int, default=_cfg.DEFAULT_JOBS)
    parser.add_argument("--n-perms", type=int, default=_cfg.N_RANDOM_PERMS)
    parser.add_argument("--skip-exp1-corr-sens", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run_experiment(
        output_dir=args.output_dir,
        jobs=args.jobs,
        n_perms=args.n_perms,
        skip_exp1_corr_sens=args.skip_exp1_corr_sens,
    )
