"""折内标准化与 5 种基线特征选择器的 4×50 重复分层交叉验证执行器（复用历史实现）。"""

from __future__ import annotations

import importlib
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

REPO_ROOT = Path(__file__).resolve().parents[4]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# 复用已归档的 Graph-EN 求解器与构图函数
_bench_fs = importlib.import_module(
    "archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors"
)
GraphLaplacianSparseLogistic = _bench_fs.GraphLaplacianSparseLogistic
build_training_coexpression_graph = _bench_fs.build_training_coexpression_graph

from .config import (  # noqa: E402
    DEFAULT_JOBS,
    ELASTIC_NET_L1_RATIO,
    GRAPH_C,
    GRAPH_KNN,
    GRAPH_L1_RATIO,
    GRAPH_LAMBDA,
    GRAPH_MAX_ITER,
    GRAPH_MIN_CORR,
    GRAPH_TOL,
    LASSO_L1_RATIO,
    LOGISTIC_C,
    METHOD_LABELS,
    N_REPEATS,
    N_SPLITS,
    RF_MAX_FEATURES,
    RF_N_ESTIMATORS,
    SAGA_MAX_ITER,
    SAGA_TOL,
    SEED,
    SVM_C,
    SVM_MAX_ITER,
    SVM_RFE_COARSE_FRAC,
    SVM_RFE_COARSE_STOP,
    SVM_RFE_MID_STEP,
    SVM_RFE_MID_STOP,
    TOP_K,
)


def make_repeated_cv_splits(
    y: np.ndarray,
    n_splits: int = N_SPLITS,
    n_repeats: int = N_REPEATS,
    seed: int = SEED,
) -> list[dict[str, Any]]:
    """生成固定种子的 50×4 分层交叉验证划分（共 200 折）。"""
    rskf = RepeatedStratifiedKFold(
        n_splits=int(n_splits), n_repeats=int(n_repeats), random_state=int(seed)
    )
    dummy = np.zeros(len(y), dtype=np.int8)
    splits: list[dict[str, Any]] = []
    for split_idx, (tr, te) in enumerate(rskf.split(dummy, y)):
        splits.append(
            {
                "split_id": int(split_idx + 1),
                "repeat_id": int(split_idx // n_splits + 1),
                "fold_id": int(split_idx % n_splits + 1),
                "train_idx": np.asarray(tr, dtype=int),
                "test_idx": np.asarray(te, dtype=int),
            }
        )
    return splits


def _rank_top_k(abs_scores: np.ndarray, k: int = TOP_K) -> np.ndarray:
    """按绝对重要性降序返回 Top-k 下标（保留排名顺序 1..k，并列按基因索引升序破平）。"""
    abs_scores = np.asarray(abs_scores, dtype=np.float64).ravel()
    order = np.lexsort((np.arange(abs_scores.size), -abs_scores))[:k]
    return order.astype(np.int32)


def _fit_saga_logistic(
    X_tr: np.ndarray, y_tr: np.ndarray, *, l1_ratio: float, seed: int
) -> tuple[np.ndarray, int]:
    col_mean = X_tr.mean(axis=0)
    clf = LogisticRegression(
        C=float(LOGISTIC_C),
        l1_ratio=float(l1_ratio),
        solver="saga",
        class_weight="balanced",
        max_iter=SAGA_MAX_ITER,
        tol=SAGA_TOL,
        random_state=int(seed),
    ).fit(X_tr - col_mean, y_tr)
    n_iter = int(np.max(clf.n_iter_))
    if n_iter >= SAGA_MAX_ITER:
        raise RuntimeError(
            f"LogisticRegression(l1_ratio={l1_ratio}) 未在 {SAGA_MAX_ITER} 次迭代内收敛"
        )
    return clf.coef_[0].copy(), n_iter


def _select_one_fold(
    method: str,
    X_all: np.ndarray,
    y_all: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    seed: int,
    top_k: int = TOP_K,
) -> dict[str, Any]:
    """仅使用 train_idx 完成折内标准化与特征选择，绝不触碰 test_idx。"""
    del test_idx
    X_tr_raw = X_all[:, train_idx].T  # (n_train, p)
    y_tr = y_all[train_idx]
    p = X_tr_raw.shape[1]

    scaler = StandardScaler(with_mean=True, with_std=True)
    X_tr = np.ascontiguousarray(scaler.fit_transform(X_tr_raw), dtype=np.float64)

    n_iter = 0
    if method == "LASSO":
        coef, n_iter = _fit_saga_logistic(X_tr, y_tr, l1_ratio=LASSO_L1_RATIO, seed=seed)
        scores = coef
        abs_scores = np.abs(coef)
        nz_mask = abs_scores > 1e-6
    elif method == "ElasticNet":
        coef, n_iter = _fit_saga_logistic(X_tr, y_tr, l1_ratio=ELASTIC_NET_L1_RATIO, seed=seed)
        scores = coef
        abs_scores = np.abs(coef)
        nz_mask = abs_scores > 1e-6
    elif method == "RandomForest":
        rf = RandomForestClassifier(
            n_estimators=RF_N_ESTIMATORS,
            max_features=RF_MAX_FEATURES,
            class_weight="balanced",
            random_state=int(seed),
        ).fit(X_tr, y_tr)
        scores = rf.feature_importances_.astype(np.float64)
        abs_scores = scores
        nz_mask = abs_scores > 0.0
    elif method == "SVM_RFE":
        remaining = np.arange(p, dtype=np.int32)
        steps = 0
        while remaining.size > top_k:
            n_curr = remaining.size
            if n_curr > SVM_RFE_COARSE_STOP:
                drop = max(1, int(n_curr * SVM_RFE_COARSE_FRAC))
                next_size = max(SVM_RFE_COARSE_STOP, n_curr - drop)
            elif n_curr > SVM_RFE_MID_STOP:
                next_size = max(SVM_RFE_MID_STOP, n_curr - SVM_RFE_MID_STEP)
            else:
                next_size = n_curr - 1
            svm = LinearSVC(
                C=SVM_C,
                penalty="l2",
                loss="squared_hinge",
                dual=True,
                class_weight="balanced",
                max_iter=SVM_MAX_ITER,
                random_state=int(seed),
            ).fit(X_tr[:, remaining], y_tr)
            w_sq = np.square(svm.coef_[0])
            keep = np.lexsort((remaining, -w_sq))[:next_size]
            remaining = np.sort(remaining[keep])
            steps += 1
        # 末段 8 个特征再拟合一次以获得可比的权重与排名
        svm_final = LinearSVC(
            C=SVM_C,
            penalty="l2",
            loss="squared_hinge",
            dual=True,
            class_weight="balanced",
            max_iter=SVM_MAX_ITER,
            random_state=int(seed),
        ).fit(X_tr[:, remaining], y_tr)
        w_final = svm_final.coef_[0].astype(np.float64)
        order_sub = np.lexsort((remaining, -np.abs(w_final)))
        top_idx = remaining[order_sub]
        top_scores = w_final[order_sub]
        top_abs = np.abs(top_scores)
        return {
            "top_idx": top_idx,
            "top_scores": top_scores,
            "top_abs_scores": top_abs,
            "n_nonzero": int(p),
            "n_padded": 0,
            "pad_rule": "none",
            "nonzero_idx": top_idx,
            "n_iter": steps,
        }
    elif method == "Graph_EN":
        lap, adj = build_training_coexpression_graph(
            X_tr, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
        )
        model = GraphLaplacianSparseLogistic(
            C=GRAPH_C,
            l1_ratio=GRAPH_L1_RATIO,
            lambda_graph=GRAPH_LAMBDA,
            k_neighbors=GRAPH_KNN,
            min_corr=GRAPH_MIN_CORR,
            max_iter=GRAPH_MAX_ITER,
            tol=GRAPH_TOL,
        ).fit(X_tr, y_tr, laplacian=lap, adjacency=adj)
        scores = model.coef_[0].astype(np.float64)
        abs_scores = np.abs(scores)
        nz_mask = abs_scores > 1e-6
        n_iter = int(model.n_iter_)
    else:
        raise ValueError(f"未知特征选择方法: {method}")

    top_idx = _rank_top_k(abs_scores, top_k)
    n_nonzero = int(np.count_nonzero(nz_mask))
    n_padded = max(0, int(top_k - n_nonzero))
    nz_idx = np.flatnonzero(nz_mask).astype(np.int32)
    return {
        "top_idx": top_idx,
        "top_scores": scores[top_idx],
        "top_abs_scores": abs_scores[top_idx],
        "n_nonzero": n_nonzero,
        "n_padded": n_padded,
        "pad_rule": "zero_coef_lowest_gene_idx_tiebreak" if n_padded > 0 else "none",
        "nonzero_idx": nz_idx[np.argsort(-abs_scores[nz_idx])[:top_k]] if n_nonzero > 0 else np.array([], dtype=np.int32),
        "n_iter": n_iter,
    }


def _format_eta(sec: float) -> str:
    if not np.isfinite(sec) or sec < 0:
        return "估算中"
    if sec < 60:
        return f"{sec:.1f}s"
    return f"{int(sec // 60)}m{sec % 60:04.1f}s"


def run_repeated_selection(
    X: np.ndarray,
    y: np.ndarray,
    splits: list[dict[str, Any]],
    methods: tuple[str, ...],
    jobs: int = DEFAULT_JOBS,
    seed: int = SEED,
    top_k: int = TOP_K,
) -> dict[str, dict[str, Any]]:
    """对全部指定方法在相同的 200 个训练折上并行执行特征选择并实时打印进度。"""
    n_folds = len(splits)
    results: dict[str, dict[str, Any]] = {}

    for method in methods:
        label = METHOD_LABELS.get(method, method)
        t0 = time.perf_counter()
        print(f"\n[{label}] 开始 4×{n_folds // N_SPLITS} 重复分层筛选（共 {n_folds} 折, jobs={jobs}）...", flush=True)

        selected_indices = np.empty((n_folds, top_k), dtype=np.int32)
        selected_scores = np.empty((n_folds, top_k), dtype=np.float64)
        selected_abs_scores = np.empty((n_folds, top_k), dtype=np.float64)
        n_nonzero = np.empty(n_folds, dtype=np.int32)
        n_padded = np.empty(n_folds, dtype=np.int32)
        n_iters = np.empty(n_folds, dtype=np.int32)
        pad_rules: list[str] = [""] * n_folds
        nonzero_sets: list[np.ndarray] = [np.array([], dtype=np.int32)] * n_folds

        def _worker(i_split: int, sp: dict[str, Any]) -> tuple[int, dict[str, Any]]:
            out = _select_one_fold(
                method=method,
                X_all=X,
                y_all=y,
                train_idx=sp["train_idx"],
                test_idx=sp["test_idx"],
                seed=seed,
                top_k=top_k,
            )
            return i_split, out

        report_every = max(1, n_folds // 8)
        with parallel_config(backend="loky", inner_max_num_threads=1):
            with Parallel(n_jobs=int(jobs), return_as="generator_unordered") as parallel:
                tasks = (delayed(_worker)(i, sp) for i, sp in enumerate(splits))
                for done, (i_split, out) in enumerate(parallel(tasks), start=1):
                    selected_indices[i_split] = out["top_idx"]
                    selected_scores[i_split] = out["top_scores"]
                    selected_abs_scores[i_split] = out["top_abs_scores"]
                    n_nonzero[i_split] = out["n_nonzero"]
                    n_padded[i_split] = out["n_padded"]
                    n_iters[i_split] = out["n_iter"]
                    pad_rules[i_split] = out["pad_rule"]
                    nonzero_sets[i_split] = out["nonzero_idx"]
                    if done == 1 or done % report_every == 0 or done == n_folds:
                        elapsed = time.perf_counter() - t0
                        eta = (n_folds - done) * elapsed / max(done, 1)
                        print(
                            f"  [{label}] {done:3d}/{n_folds} ({100.0 * done / n_folds:5.1f}%) | "
                            f"已用 {elapsed:5.1f}s | 预计剩余 {_format_eta(eta)}",
                            flush=True,
                        )

        elapsed_total = float(time.perf_counter() - t0)
        padded_folds = int(np.sum(n_padded > 0))
        print(
            f"  [{label}] 完成! 耗时 {elapsed_total:.2f}s | 非零特征数范围 "
            f"[{int(n_nonzero.min())}, {int(n_nonzero.max())}] (中位 {float(np.median(n_nonzero)):.1f}) | "
            f"发生补齐折数 = {padded_folds}/{n_folds}",
            flush=True,
        )

        results[method] = {
            "method": method,
            "method_label": label,
            "selected_indices": selected_indices,
            "selected_scores": selected_scores,
            "selected_abs_scores": selected_abs_scores,
            "n_nonzero": n_nonzero,
            "n_padded": n_padded,
            "n_iters": n_iters,
            "pad_rules": pad_rules,
            "nonzero_sets": nonzero_sets,
            "padded_folds": padded_folds,
            "elapsed_sec": elapsed_total,
        }
    return results
