"""公开大样本 HDLSS（n ≈ 100–200）端到端零泄露全方法基准评测。

在同口径折内零泄露预处理（Top-4,000 无监督 HVG + 折内 Z-score 标准化）下，
同时评测：
1. 5 大传统基线：LASSO, Elastic Net, Random Forest, SVM-RFE, Graph-EN (Top-8)
2. PR 2026 MEFS：EFS-RA, EFS-SA, EFS-IA (折内 Top-300 ANOVA -> Top-8)
3. ICML 2026 GOTabPFN：
   - 评测 A：GOTabPFN (Token->TabPFN), GOTabPFN (Token->L2), TabPFN (Raw HVG-2000)
   - 评测 B：GOTabPFN Top-8 (Loading), GOTabPFN Top-8 (Medoid)
   - 前端稳定性诊断：GO-LR 跨折 Spearman 秩相关、邻域保留率、NSC 切块 ARI
"""
from __future__ import annotations

import argparse
import concurrent.futures
import importlib
import json
import math
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    adjusted_rand_score,
    average_precision_score,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# 复用仓库既有核心算法实现，保证与 GSE252027 100% 同口径
fs_mod = importlib.import_module("archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors")
stab_mod = importlib.import_module("archive.experiments.02_feature_selection.benchmark_4x50.stability")
mefs_mod = importlib.import_module("archive.experiments.02_feature_selection.repro_pr2026_mefs.mefs")
go_mod = importlib.import_module("archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.gotabpfn")

TOP_K = 8
HVG_TOP_N = 4000
RAW_TABPFN_HVG = 2000
SEED = 66360

ALL_METHOD_META = [
    ("LASSO", "LASSO", "Baseline_Traditional", TOP_K),
    ("ElasticNet", "Elastic Net", "Baseline_Traditional", TOP_K),
    ("RandomForest", "Random Forest", "Baseline_Traditional", TOP_K),
    ("SVM_RFE", "SVM-RFE", "Baseline_Traditional", TOP_K),
    ("Graph_EN", "Graph-EN", "Baseline_Traditional", TOP_K),
    ("PR2026_EFS_RA", "PR2026 EFS-RA", "PR2026_MEFS", TOP_K),
    ("PR2026_EFS_SA", "PR2026 EFS-SA", "PR2026_MEFS", TOP_K),
    ("PR2026_EFS_IA", "PR2026 EFS-IA", "PR2026_MEFS", TOP_K),
    ("GOTabPFN_TabPFN", "GOTabPFN (Token->TabPFN)", "ICML2026_GOTabPFN_EvalA", -1),
    ("GOTabPFN_L2", "GOTabPFN (Token->L2)", "ICML2026_GOTabPFN_EvalA", -1),
    ("TabPFN_Direct_HVG2000", "TabPFN (Raw HVG-2000)", "ICML2026_GOTabPFN_EvalA", RAW_TABPFN_HVG),
    ("GOTabPFN_Top8_Loading", "GOTabPFN Top-8 (Loading)", "ICML2026_GOTabPFN_EvalB", TOP_K),
    ("GOTabPFN_Top8_Medoid", "GOTabPFN Top-8 (Medoid)", "ICML2026_GOTabPFN_EvalB", TOP_K),
]

STABILITY_METHODS = [
    "LASSO",
    "ElasticNet",
    "RandomForest",
    "SVM_RFE",
    "Graph_EN",
    "PR2026_EFS_RA",
    "PR2026_EFS_SA",
    "PR2026_EFS_IA",
    "GOTabPFN_Top8_Loading",
    "GOTabPFN_Top8_Medoid",
]


def load_gse66360() -> tuple[np.ndarray, np.ndarray, list[str], list[str]]:
    base = ROOT / "datasets" / "hdlss_benchmarks" / "GSE66360" / "processed"
    samples = pd.read_csv(base / "samples.csv")
    expr = pd.read_csv(base / "expression_matrix.tsv.gz", sep="\t", index_col=0)
    expr = expr.loc[:, samples["gsm"].tolist()]
    X = expr.values.T.astype(np.float64)  # (n_samples, n_genes)
    y = samples["label"].values.astype(int)
    return X, y, expr.index.astype(str).tolist(), samples["gsm"].astype(str).tolist()


def evaluate_fixed_l2_on_subset(
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_test: np.ndarray,
    y_test: np.ndarray,
    local_indices: np.ndarray,
    seed: int,
) -> dict[str, float]:
    clf = LogisticRegression(C=1.0, solver="lbfgs", max_iter=2000, random_state=int(seed))
    clf.fit(x_train[:, local_indices], y_train)
    probs = clf.predict_proba(x_test[:, local_indices])[:, 1]
    preds = (probs >= 0.5).astype(int)
    return _score_predictions(y_test, probs, preds)


def _score_predictions(y_true: np.ndarray, probs: np.ndarray, preds: np.ndarray) -> dict[str, float]:
    return {
        "Accuracy": float(accuracy_score(y_true, preds)),
        "AUROC": float(roc_auc_score(y_true, probs)),
        "AUPRC": float(average_precision_score(y_true, probs)),
        "Macro_F1": float(f1_score(y_true, preds, average="macro", zero_division=0)),
    }


def _in_fold_preprocess(
    X_full: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    hvg_top_n: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """严格折内无监督 HVG 筛选 + 折内 Z-score 标准化。"""
    x_tr_raw = X_full[train_idx]
    x_te_raw = X_full[test_idx]

    variances = np.var(x_tr_raw, axis=0, ddof=1)
    n_keep = min(int(hvg_top_n), x_tr_raw.shape[1])
    # 稳定排序取方差最高的 Top-HVG
    order = np.lexsort((np.arange(variances.size), -variances))[:n_keep]
    hvg_global_indices = np.sort(order).astype(np.int64)

    x_tr_sub = x_tr_raw[:, hvg_global_indices]
    x_te_sub = x_te_raw[:, hvg_global_indices]

    mean = x_tr_sub.mean(axis=0, keepdims=True)
    std = x_tr_sub.std(axis=0, ddof=0, keepdims=True)
    safe_std = np.where(std > 1e-8, std, 1.0)

    x_tr_std = (x_tr_sub - mean) / safe_std
    x_te_std = (x_te_sub - mean) / safe_std
    return x_tr_std, x_te_std, hvg_global_indices


def _run_single_fold(task: dict) -> dict:
    # 防止多进程下 BLAS / PyTorch 过度开线程
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    try:
        import torch
        torch.set_num_threads(1)
    except Exception:
        pass

    fold_id: int = task["fold_id"]
    repeat_idx: int = task["repeat_idx"]
    fold_idx: int = task["fold_idx"]
    train_idx: np.ndarray = task["train_idx"]
    test_idx: np.ndarray = task["test_idx"]
    X_full: np.ndarray = task["X_full"]
    y_full: np.ndarray = task["y_full"]
    skip_raw_tabpfn: bool = task["skip_raw_tabpfn"]
    skip_mefs: bool = task["skip_mefs"]
    golr_k: int = task["golr_k"]
    golr_min_cluster: int = task["golr_min_cluster"]
    device: str = task["device"]

    fold_seed = SEED + fold_id * 1009
    y_train = y_full[train_idx]
    y_test = y_full[test_idx]

    x_train, x_test, hvg_global = _in_fold_preprocess(X_full, train_idx, test_idx, HVG_TOP_N)

    fold_metrics: list[dict] = []
    selected_global: dict[str, np.ndarray] = {}

    # ---------------- 1. 5 大传统基线 ----------------
    baseline_runners = [
        ("LASSO", lambda: fs_mod.select_lasso(x_train, y_train, x_test, seed=fold_seed)),
        ("ElasticNet", lambda: fs_mod.select_elastic_net(x_train, y_train, x_test, seed=fold_seed)),
        ("RandomForest", lambda: fs_mod.select_random_forest(x_train, y_train, x_test, seed=fold_seed)),
        ("SVM_RFE", lambda: fs_mod.select_svm_rfe(x_train, y_train, x_test, seed=fold_seed)),
        ("Graph_EN", lambda: fs_mod.select_graph_en(x_train, y_train, x_test, seed=fold_seed)),
    ]
    for m_name, runner in baseline_runners:
        t0 = time.perf_counter()
        res = runner()
        elapsed = float(time.perf_counter() - t0)
        local_idx = np.asarray(res.local_top_indices, dtype=np.int64)
        g_idx = np.sort(hvg_global[local_idx])
        selected_global[m_name] = g_idx
        scores = evaluate_fixed_l2_on_subset(x_train, y_train, x_test, y_test, local_idx, fold_seed)
        mean_corr = go_mod.compute_mean_abs_corr(x_train, local_idx)
        fold_metrics.append(
            {
                "Fold_ID": fold_id,
                "Repeat": repeat_idx,
                "Fold": fold_idx,
                "Method": m_name,
                "Top_K": TOP_K,
                **scores,
                "Fold_Time_Sec": elapsed,
                "Mean_Abs_Corr_Top8": mean_corr,
            }
        )

    # ---------------- 2. PR 2026 MEFS ----------------
    anova_pre_global = None
    if not skip_mefs:
        prep, mefs_outs = mefs_mod.run_all_mefs_variants(
            x_train,
            y_train,
            top_k=TOP_K,
            seed=fold_seed,
        )
        anova_pre_global = np.sort(hvg_global[prep.preselected_local_indices])
        for m_name, out in mefs_outs.items():
            local_idx = np.asarray(out.local_top_indices, dtype=np.int64)
            selected_global[m_name] = np.sort(hvg_global[local_idx])
            scores = evaluate_fixed_l2_on_subset(x_train, y_train, x_test, y_test, local_idx, fold_seed)
            fold_metrics.append(
                {
                    "Fold_ID": fold_id,
                    "Repeat": repeat_idx,
                    "Fold": fold_idx,
                    "Method": m_name,
                    "Top_K": TOP_K,
                    **scores,
                    "Fold_Time_Sec": float(prep.prep_elapsed_sec + out.elapsed_sec),
                    "Mean_Abs_Corr_Top8": float(out.mean_abs_corr_top_k),
                }
            )

    # ---------------- 3. ICML 2026 GOTabPFN ----------------
    golr_res = go_mod.fit_golr(
        x_train,
        k=golr_k,
        min_cluster_size=golr_min_cluster,
        seed=fold_seed,
    )
    nsc_model, z_train = go_mod.fit_nsc_psp(x_train, golr_res.pi_star, golr_res.deltas)
    z_test = go_mod.transform_nsc_psp(nsc_model, x_test)
    frontend_sec = float(golr_res.elapsed_sec + nsc_model.elapsed_sec)

    # 评测 A-1: Token -> TabPFN
    probs_tp, preds_tp, tp_sec = go_mod.evaluate_frozen_tabpfn(
        z_train, y_train, z_test, device=device, seed=42
    )
    fold_metrics.append(
        {
            "Fold_ID": fold_id,
            "Repeat": repeat_idx,
            "Fold": fold_idx,
            "Method": "GOTabPFN_TabPFN",
            "Top_K": int(nsc_model.m_tokens),
            **_score_predictions(y_test, probs_tp, preds_tp),
            "Fold_Time_Sec": frontend_sec + tp_sec,
            "Mean_Abs_Corr_Top8": np.nan,
        }
    )

    # 评测 A-2: Token -> L2
    probs_l2, preds_l2, l2_sec = go_mod.evaluate_scaled_l2_logistic(z_train, y_train, z_test, seed=fold_seed)
    fold_metrics.append(
        {
            "Fold_ID": fold_id,
            "Repeat": repeat_idx,
            "Fold": fold_idx,
            "Method": "GOTabPFN_L2",
            "Top_K": int(nsc_model.m_tokens),
            **_score_predictions(y_test, probs_l2, preds_l2),
            "Fold_Time_Sec": frontend_sec + l2_sec,
            "Mean_Abs_Corr_Top8": np.nan,
        }
    )

    # 评测 A-3: Raw HVG-2000 -> TabPFN
    if not skip_raw_tabpfn:
        raw_vars = np.var(X_full[train_idx][:, hvg_global], axis=0, ddof=1)
        top2k_local = np.sort(np.lexsort((np.arange(raw_vars.size), -raw_vars))[:RAW_TABPFN_HVG])
        probs_raw, preds_raw, raw_sec = go_mod.evaluate_frozen_tabpfn(
            x_train[:, top2k_local], y_train, x_test[:, top2k_local], device=device, seed=42
        )
        fold_metrics.append(
            {
                "Fold_ID": fold_id,
                "Repeat": repeat_idx,
                "Fold": fold_idx,
                "Method": "TabPFN_Direct_HVG2000",
                "Top_K": RAW_TABPFN_HVG,
                **_score_predictions(y_test, probs_raw, preds_raw),
                "Fold_Time_Sec": raw_sec,
                "Mean_Abs_Corr_Top8": np.nan,
            }
        )

    # 评测 B: Top-8 反推 (Loading & Medoid)
    inv = go_mod.invert_top_k_genes(x_train, y_train, z_train, nsc_model, top_k=TOP_K, seed=fold_seed)
    for m_name, local_idx, m_corr in [
        ("GOTabPFN_Top8_Loading", inv.loading_local_indices, inv.loading_mean_abs_corr),
        ("GOTabPFN_Top8_Medoid", inv.medoid_local_indices, inv.medoid_mean_abs_corr),
    ]:
        local_idx = np.asarray(local_idx, dtype=np.int64)
        selected_global[m_name] = np.sort(hvg_global[local_idx])
        scores = evaluate_fixed_l2_on_subset(x_train, y_train, x_test, y_test, local_idx, fold_seed)
        fold_metrics.append(
            {
                "Fold_ID": fold_id,
                "Repeat": repeat_idx,
                "Fold": fold_idx,
                "Method": m_name,
                "Top_K": TOP_K,
                **scores,
                "Fold_Time_Sec": frontend_sec + float(inv.elapsed_sec),
                "Mean_Abs_Corr_Top8": float(m_corr),
            }
        )

    # 保存前端结构用于跨折 GO-LR / NSC 稳定性诊断
    seg_labels = np.empty(hvg_global.size, dtype=np.int32)
    for seg_id, (a, b) in enumerate(nsc_model.segments):
        seg_labels[nsc_model.pi_star[a:b]] = seg_id
    rank_in_pi = np.empty(hvg_global.size, dtype=np.int32)
    rank_in_pi[nsc_model.pi_star] = np.arange(hvg_global.size, dtype=np.int32)

    return {
        "fold_id": fold_id,
        "hvg_global": hvg_global,
        "fold_metrics": fold_metrics,
        "selected_global": selected_global,
        "anova_pre_global": anova_pre_global,
        "golr_diag": {
            "k_used": int(golr_res.k_used),
            "fallback": bool(golr_res.fallback_to_global),
            "d_hat_pca": int(nsc_model.d_hat_pca),
            "m_tokens": int(nsc_model.m_tokens),
            "rank_in_pi": rank_in_pi,
            "seg_labels": seg_labels,
        },
    }


def compute_frontend_stability(fold_results: list[dict], max_pairs: int = 200) -> dict:
    """计算 GO-LR 全局秩 Spearman 相关、局部邻域保留率与 NSC 切块 ARI。"""
    n = len(fold_results)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng = np.random.default_rng(SEED)
    if len(pairs) > max_pairs:
        idx = rng.choice(len(pairs), size=max_pairs, replace=False)
        pairs = [pairs[int(k)] for k in idx]

    spearmans, nb5_list, nb10_list, aris, shared_counts = [], [], [], [], []
    for i, j in pairs:
        ri, rj = fold_results[i], fold_results[j]
        gi, gj = ri["hvg_global"], rj["hvg_global"]
        common, pos_i, pos_j = np.intersect1d(gi, gj, return_indices=True)
        shared_counts.append(int(common.size))

        rank_i = ri["golr_diag"]["rank_in_pi"][pos_i]
        rank_j = rj["golr_diag"]["rank_in_pi"][pos_j]
        rho = float(abs(spearmanr(rank_i, rank_j).statistic))
        spearmans.append(rho)

        seg_i = ri["golr_diag"]["seg_labels"][pos_i]
        seg_j = rj["golr_diag"]["seg_labels"][pos_j]
        aris.append(float(adjusted_rand_score(seg_i, seg_j)))

        # 局部邻域保留率：在折 i 沿 pi* 紧邻的共享基因对，在折 j 中距离 <= 5 / <= 10 的比例
        ord_i = np.argsort(rank_i)
        rj_along_i = rank_j[ord_i]
        diffs = np.abs(np.diff(rj_along_i))
        nb5_list.append(float(np.mean(diffs <= 5)))
        nb10_list.append(float(np.mean(diffs <= 10)))

    return {
        "n_pairs_evaluated": len(pairs),
        "shared_hvg_mean": float(np.mean(shared_counts)),
        "golr_abs_spearman_mean": float(np.mean(spearmans)),
        "golr_abs_spearman_sd": float(np.std(spearmans, ddof=1)) if len(spearmans) > 1 else 0.0,
        "golr_neighbor_le5_rate": float(np.mean(nb5_list)),
        "golr_neighbor_le10_rate": float(np.mean(nb10_list)),
        "nsc_ari_mean": float(np.mean(aris)),
        "nsc_ari_sd": float(np.std(aris, ddof=1)) if len(aris) > 1 else 0.0,
        "d_hat_pca_min": int(min(r["golr_diag"]["d_hat_pca"] for r in fold_results)),
        "d_hat_pca_max": int(max(r["golr_diag"]["d_hat_pca"] for r in fold_results)),
        "d_hat_pca_mean": float(np.mean([r["golr_diag"]["d_hat_pca"] for r in fold_results])),
        "m_tokens_min": int(min(r["golr_diag"]["m_tokens"] for r in fold_results)),
        "m_tokens_max": int(max(r["golr_diag"]["m_tokens"] for r in fold_results)),
        "m_tokens_mean": float(np.mean([r["golr_diag"]["m_tokens"] for r in fold_results])),
        "golr_fallback_rate": float(np.mean([r["golr_diag"]["fallback"] for r in fold_results])),
    }


def _z_test_nogueira(phi_a: float, se_a: float, phi_b: float, se_b: float) -> tuple[float, float]:
    denom = math.sqrt(max(se_a * se_a + se_b * se_b, 1e-18))
    z = (phi_a - phi_b) / denom
    p = float(2.0 * norm.sf(abs(z)))
    return float(z), p


def main() -> None:
    parser = argparse.ArgumentParser(description="GSE66360 (n=99) 零泄露全方法基准评测")
    parser.add_argument("--splits", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=10)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--golr-k", type=int, default=4)
    parser.add_argument("--golr-min-cluster", type=int, default=8)
    parser.add_argument("--device", type=str, default="auto", choices=["auto", "cuda", "cpu"])
    parser.add_argument("--skip-raw-tabpfn", action="store_true")
    parser.add_argument("--skip-mefs", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args()

    if args.device == "auto":
        try:
            import torch
            resolved_device = "cuda" if torch.cuda.is_available() else "cpu"
        except Exception:
            resolved_device = "cpu"
    else:
        resolved_device = args.device

    out_dir = args.output_dir or (ROOT / "archive" / "outputs" / "02_feature_selection" / "benchmark_hdlss_n100" / "GSE66360")
    tables_dir = out_dir / "tables"
    reports_dir = out_dir / "reports"
    tables_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    X_full, y_full, gene_names, gsms = load_gse66360()
    rskf = RepeatedStratifiedKFold(n_splits=args.splits, n_repeats=args.repeats, random_state=SEED)

    tasks = []
    for fold_id, (train_idx, test_idx) in enumerate(rskf.split(X_full, y_full)):
        tasks.append(
            {
                "fold_id": fold_id,
                "repeat_idx": fold_id // args.splits,
                "fold_idx": fold_id % args.splits,
                "train_idx": train_idx,
                "test_idx": test_idx,
                "X_full": X_full,
                "y_full": y_full,
                "skip_raw_tabpfn": args.skip_raw_tabpfn,
                "skip_mefs": args.skip_mefs,
                "golr_k": args.golr_k,
                "golr_min_cluster": args.golr_min_cluster,
                "device": resolved_device,
            }
        )

    n_folds = len(tasks)
    print(
        f"[GSE66360] n={X_full.shape[0]}, p={X_full.shape[1]}, folds={n_folds} "
        f"({args.splits}x{args.repeats}), jobs={args.jobs}, golr_k={args.golr_k}, device={resolved_device}",
        flush=True,
    )

    t_start = time.perf_counter()
    fold_results: list[dict] = []
    if args.jobs <= 1:
        for t in tasks:
            res = _run_single_fold(t)
            fold_results.append(res)
            print(f"  done fold {res['fold_id'] + 1}/{n_folds}", flush=True)
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futs = [pool.submit(_run_single_fold, t) for t in tasks]
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                fold_results.append(res)
                if len(fold_results) % max(1, min(5, n_folds)) == 0 or len(fold_results) == n_folds:
                    print(f"  completed {len(fold_results)}/{n_folds} folds ({time.perf_counter() - t_start:.1f}s)", flush=True)

    fold_results.sort(key=lambda r: r["fold_id"])
    total_wall_sec = float(time.perf_counter() - t_start)

    # 1. 逐折指标表
    all_rows = [row for r in fold_results for row in r["fold_metrics"]]
    fold_df = pd.DataFrame(all_rows)
    fold_df.to_csv(tables_dir / "cv_fold_metrics.tsv", sep="\t", index=False)

    # 2. 性能汇总表
    meta_map = {m[0]: (m[1], m[2]) for m in ALL_METHOD_META}
    perf_rows = []
    for m_name, m_label, m_src, _ in ALL_METHOD_META:
        sub = fold_df[fold_df["Method"] == m_name]
        if sub.empty:
            continue
        corr_valid = sub["Mean_Abs_Corr_Top8"].dropna()
        perf_rows.append(
            {
                "Method": m_name,
                "Method_Label": m_label,
                "Source": m_src,
                "N_Folds": int(len(sub)),
                "Top_K_Mean": float(sub["Top_K"].mean()),
                "Accuracy_Mean_SD": f"{sub['Accuracy'].mean():.3f} ± {sub['Accuracy'].std(ddof=1):.3f}",
                "AUROC_Mean_SD": f"{sub['AUROC'].mean():.3f} ± {sub['AUROC'].std(ddof=1):.3f}",
                "AUPRC_Mean_SD": f"{sub['AUPRC'].mean():.3f} ± {sub['AUPRC'].std(ddof=1):.3f}",
                "Macro_F1_Mean_SD": f"{sub['Macro_F1'].mean():.3f} ± {sub['Macro_F1'].std(ddof=1):.3f}",
                "Fold_Time_Sec_Mean_SD": f"{sub['Fold_Time_Sec'].mean():.2f} ± {sub['Fold_Time_Sec'].std(ddof=1):.2f}",
                "Mean_Abs_Corr_Top8": f"{corr_valid.mean():.3f} ± {corr_valid.std(ddof=1):.3f}" if len(corr_valid) > 1 else "",
                "Accuracy_Mean": float(sub["Accuracy"].mean()),
                "AUROC_Mean": float(sub["AUROC"].mean()),
                "AUPRC_Mean": float(sub["AUPRC"].mean()),
                "Macro_F1_Mean": float(sub["Macro_F1"].mean()),
                "Fold_Time_Sec_Mean": float(sub["Fold_Time_Sec"].mean()),
                "Mean_Abs_Corr_Top8_Mean": float(corr_valid.mean()) if len(corr_valid) else np.nan,
            }
        )
    perf_df = pd.DataFrame(perf_rows)
    perf_df.to_csv(tables_dir / "comparison_performance.tsv", sep="\t", index=False)

    # 3. 跨折稳定性汇总表（候选基因全集 = 所有折 HVG 并集）
    universe = np.unique(np.concatenate([r["hvg_global"] for r in fold_results]))
    stab_rows = []
    stab_cache = {}
    for m_name in STABILITY_METHODS:
        if m_name not in fold_results[0]["selected_global"]:
            continue
        sets = [r["selected_global"][m_name] for r in fold_results]
        stats, _ = stab_mod.summarize_method_stability(sets, universe)
        stab_cache[m_name] = stats
        m_label, m_src = meta_map[m_name]
        stab_rows.append(
            {
                "Method": m_name,
                "Method_Label": m_label,
                "Source": m_src,
                "Pairwise_Jaccard_Mean_SD": f"{stats['Pairwise_Jaccard_Mean']:.3f} ± {stats['Pairwise_Jaccard_SD']:.3f}",
                "Nogueira_Stability_CI95": (
                    f"{stats['Nogueira_Stability']:.3f} "
                    f"[{stats['Nogueira_CI95_Low']:.3f}, {stats['Nogueira_CI95_High']:.3f}]"
                ),
                **stats,
            }
        )

    # 补充相对 Graph_EN 与 LASSO 的显著性检验
    for row in stab_rows:
        for ref in ("Graph_EN", "LASSO"):
            if ref in stab_cache:
                z, p = _z_test_nogueira(
                    row["Nogueira_Stability"],
                    row["Nogueira_SE"],
                    stab_cache[ref]["Nogueira_Stability"],
                    stab_cache[ref]["Nogueira_SE"],
                )
                row[f"Nogueira_Z_vs_{ref}"] = z
                row[f"Nogueira_P_vs_{ref}"] = p

    stab_df = pd.DataFrame(stab_rows).sort_values("Nogueira_Stability", ascending=False)
    stab_df.to_csv(tables_dir / "comparison_stability.tsv", sep="\t", index=False)

    # 4. ANOVA Top-300 预筛层稳定性对照 + GOTabPFN 前端诊断
    anova_diag = None
    if not args.skip_mefs and fold_results[0]["anova_pre_global"] is not None:
        anova_sets = [r["anova_pre_global"] for r in fold_results]
        anova_stats, _ = stab_mod.summarize_method_stability(anova_sets, universe)
        anova_diag = anova_stats

    frontend_diag = compute_frontend_stability(fold_results)

    summary = {
        "dataset": "GSE66360",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "n_samples": int(X_full.shape[0]),
        "n_genes_total": int(X_full.shape[1]),
        "hvg_top_n_per_fold": HVG_TOP_N,
        "candidate_universe_d": int(universe.size),
        "cv_protocol": f"{args.splits}-fold x {args.repeats} repeats ({n_folds} folds)",
        "train_size_per_fold": f"{int(len(tasks[0]['train_idx']))}-{int(max(len(t['train_idx']) for t in tasks))}",
        "total_wall_time_sec": total_wall_sec,
        "golr_k_requested": args.golr_k,
        "golr_min_cluster_size": args.golr_min_cluster,
        "anova_top300_preselect_stability": anova_diag,
        "gotabpfn_frontend_stability": frontend_diag,
    }
    (reports_dir / "benchmark_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    print("\n=== PERFORMANCE SUMMARY ===")
    print(
        perf_df[
            ["Method_Label", "Accuracy_Mean_SD", "AUROC_Mean_SD", "Fold_Time_Sec_Mean_SD", "Mean_Abs_Corr_Top8"]
        ].to_string(index=False)
    )
    print("\n=== STABILITY SUMMARY ===")
    print(
        stab_df[
            [
                "Method_Label",
                "Pairwise_Jaccard_Mean_SD",
                "Nogueira_Stability_CI95",
                "Zero_Overlap_Pair_Ratio",
                "Distinct_Selected_Features",
                "Features_Freq_GE_50pct",
                "Features_Freq_GE_80pct",
                "Max_Single_Feature_Freq",
            ]
        ].to_string(index=False)
    )
    print("\n=== FRONTEND & PRESELECT DIAGNOSTICS ===")
    if anova_diag:
        print(
            f"ANOVA Top-300 preselect: Nogueira={anova_diag['Nogueira_Stability']:.3f} "
            f"[{anova_diag['Nogueira_CI95_Low']:.3f}, {anova_diag['Nogueira_CI95_High']:.3f}], "
            f"Jaccard={anova_diag['Pairwise_Jaccard_Mean']:.3f}"
        )
    print(json.dumps(frontend_diag, indent=2))


if __name__ == "__main__":
    main()
