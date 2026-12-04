"""5 种主流特征选择器的折内无泄露实现与图拉普拉斯 FISTA 数值梯度校验。

包含选择器：
1. LASSO（L1 正则化逻辑回归，按 |w| 严格取 Top-8）
2. Elastic Net（L1 + L2 正则化逻辑回归，按 |w| 严格取 Top-8）
3. Random Forest（随机森林 Gini 重要性，严格取 Top-8）
4. SVM-RFE（基于线性 SVM 的多阶段递归特征消除，末段逐一淘汰至严格 Top-8）
5. Graph-EN（图拉普拉斯正则化稀疏逻辑回归，训练集正共表达 k-NN 图 + 自适应重启 FISTA，按 |w| 严格取 Top-8）
"""

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC

from .config import (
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


@dataclass(frozen=True)
class SelectionResult:
    """单个特征选择器在单折训练集上的筛选结果与原生模型预测。"""

    method: str
    local_top_indices: np.ndarray
    n_nonzero_candidates: int
    native_test_scores: np.ndarray
    native_test_preds: np.ndarray
    extra_diagnostics: dict


def strict_top_k_indices(scores_abs: np.ndarray, k: int = TOP_K) -> np.ndarray:
    """按非负重要性分数严格返回前 k 个列下标（并列时按列号确定性打破）。"""
    scores_abs = np.asarray(scores_abs, dtype=float).ravel()
    if scores_abs.size < k:
        raise ValueError(f'候选特征数 ({scores_abs.size}) 少于 Top-{k}')
    order = np.lexsort((np.arange(scores_abs.size), -scores_abs))[:k]
    return np.sort(order)


def build_training_coexpression_graph(
    x_train: np.ndarray,
    *,
    k: int = GRAPH_KNN,
    min_corr: float = GRAPH_MIN_CORR,
) -> tuple[sp.csr_matrix, sp.csr_matrix]:
    """仅利用该折训练矩阵构建基因间正 Pearson 相关加权 k-NN 邻接矩阵 W 与对称归一化拉普拉斯矩阵 L。"""
    n_samples, n_features = x_train.shape
    if n_features <= 1 or k < 1:
        empty = sp.csr_matrix((n_features, n_features), dtype=float)
        return empty, empty

    k_eff = min(int(k), n_features - 1)
    centered = x_train - x_train.mean(axis=0, keepdims=True)
    norms = np.linalg.norm(centered, axis=0)
    unit = np.zeros_like(centered, dtype=float)
    valid = norms > 1e-12
    unit[:, valid] = centered[:, valid] / norms[valid]

    corr = unit.T @ unit
    np.fill_diagonal(corr, 0.0)
    pos_corr = np.maximum(corr, 0.0)

    top_cols = np.argpartition(pos_corr, -k_eff, axis=1)[:, -k_eff:]
    rows = np.repeat(np.arange(n_features), k_eff)
    cols = top_cols.ravel()
    weights = pos_corr[rows, cols]
    keep = weights >= float(min_corr)
    rows, cols, weights = rows[keep], cols[keep], weights[keep]

    directed = sp.csr_matrix((weights, (rows, cols)), shape=(n_features, n_features), dtype=float)
    adjacency = (0.5 * (directed + directed.T)).tocsr()
    adjacency.eliminate_zeros()

    degrees = np.asarray(adjacency.sum(axis=1)).ravel()
    nonzero = degrees > 0
    inv_sqrt = np.zeros(n_features, dtype=float)
    inv_sqrt[nonzero] = 1.0 / np.sqrt(degrees[nonzero])
    d_inv_sqrt = sp.diags(inv_sqrt)
    laplacian = (sp.diags(nonzero.astype(float)) - d_inv_sqrt @ adjacency @ d_inv_sqrt).tocsr()
    return laplacian, adjacency


def _balanced_sample_weights(y: np.ndarray) -> np.ndarray:
    """与 scikit-learn class_weight='balanced' 完全一致的样本权重（总和等于 n_samples）。"""
    y = np.asarray(y, dtype=float).ravel()
    n_samples = y.size
    n_pos = float(y.sum())
    n_neg = float(n_samples - n_pos)
    if n_pos <= 0 or n_neg <= 0:
        raise ValueError('训练折必须同时包含正类与负类样本')
    return np.where(y == 1.0, n_samples / (2.0 * n_pos), n_samples / (2.0 * n_neg))


def smooth_graph_logistic_objective_and_grad(
    w: np.ndarray,
    b: float,
    x: np.ndarray,
    y: np.ndarray,
    sample_weight: np.ndarray,
    lam_ridge: float,
    lam_graph: float,
    laplacian: sp.csr_matrix | None,
) -> tuple[float, np.ndarray, float]:
    """计算图拉普拉斯稀疏逻辑回归的光滑部分目标值 f(w, b) 与解析梯度 (grad_w, grad_b)。

    光滑项：
        f(w, b) = sum_i s_i log(1 + exp(-z_i (x_i^T w + b)))
                  + (lam_ridge / 2) ||w||_2^2
                  + (lam_graph / 2) w^T L w
    其中 z_i = 2*y_i - 1 in {-1, +1}。
    """
    logits = x @ w + float(b)
    # 数值稳定的 softplus 形式：log(1 + exp(logits)) - y * logits
    loss_vec = np.logaddexp(0.0, logits) - y * logits
    data_loss = float(np.dot(sample_weight, loss_vec))

    reg_ridge = 0.5 * float(lam_ridge) * float(np.dot(w, w))
    lw = laplacian @ w if (laplacian is not None and lam_graph > 0.0) else np.zeros_like(w)
    reg_graph = 0.5 * float(lam_graph) * float(np.dot(w, lw))
    obj = data_loss + reg_ridge + reg_graph

    probs = 1.0 / (1.0 + np.exp(-np.clip(logits, -40.0, 40.0)))
    residual = sample_weight * (probs - y)
    grad_w = x.T @ residual + float(lam_ridge) * w + float(lam_graph) * lw
    grad_b = float(residual.sum())
    return obj, grad_w, grad_b


class GraphLaplacianSparseLogistic:
    """基于向量化自适应重启 FISTA 的图拉普拉斯正则化稀疏逻辑回归求解器。"""

    def __init__(
        self,
        *,
        C: float = GRAPH_C,
        l1_ratio: float = GRAPH_L1_RATIO,
        lambda_graph: float = GRAPH_LAMBDA,
        k_neighbors: int = GRAPH_KNN,
        min_corr: float = GRAPH_MIN_CORR,
        max_iter: int = GRAPH_MAX_ITER,
        tol: float = GRAPH_TOL,
    ):
        self.C = float(C)
        self.l1_ratio = float(l1_ratio)
        self.lambda_graph = float(lambda_graph)
        self.k_neighbors = int(k_neighbors)
        self.min_corr = float(min_corr)
        self.max_iter = int(max_iter)
        self.tol = float(tol)

    def fit(
        self,
        x_train: np.ndarray,
        y_train: np.ndarray,
        *,
        laplacian: sp.csr_matrix | None = None,
        adjacency: sp.csr_matrix | None = None,
    ):
        """在单折训练集上拟合凸优化问题，并通过无损截距重参数化加速非零均值矩阵收敛。"""
        X_raw = np.ascontiguousarray(x_train, dtype=float)
        y = np.asarray(y_train, dtype=float).ravel()
        n_samples, n_features = X_raw.shape
        sample_weight = _balanced_sample_weights(y)

        if laplacian is None and self.lambda_graph > 0.0:
            laplacian, adjacency = build_training_coexpression_graph(
                X_raw, k=self.k_neighbors, min_corr=self.min_corr
            )
        self.laplacian_ = laplacian
        self.adjacency_ = adjacency

        # 由于截距 b 不受正则化约束，令 X_c = X_raw - mu_train，优化完 (w*, b_c*) 后精确还原
        # b_raw* = b_c* - mu_train^T w*，与直接在 X_raw 上最小化原凸目标的全局最优解严格恒等，
        # 同时消除非零均值特征与截距耦合导致的条件数恶化。
        col_mean = X_raw.mean(axis=0)
        X = X_raw - col_mean

        lam1 = self.l1_ratio / self.C
        lam_ridge = (1.0 - self.l1_ratio) / self.C
        lam_graph = self.lambda_graph

        weighted_x = X * np.sqrt(sample_weight)[:, None]
        gram = weighted_x @ weighted_x.T
        max_eig_data = float(np.linalg.eigvalsh(gram)[-1])
        lip_smooth = 0.25 * (max_eig_data + float(sample_weight.sum())) + lam_ridge
        if lam_graph > 0.0 and laplacian is not None:
            # 对称归一化拉普拉斯矩阵特征值位于 [0, 2]
            lip_smooth += 2.0 * lam_graph

        step = 1.0 / lip_smooth
        threshold = lam1 * step

        w = np.zeros(n_features, dtype=float)
        b_c = 0.0
        w_y = w.copy()
        b_y = b_c
        t = 1.0
        converged = False

        for iteration in range(1, self.max_iter + 1):
            logits = X @ w_y + b_y
            probs = 1.0 / (1.0 + np.exp(-np.clip(logits, -40.0, 40.0)))
            residual = sample_weight * (probs - y)

            grad_w = X.T @ residual + lam_ridge * w_y
            if lam_graph > 0.0 and laplacian is not None:
                grad_w = grad_w + lam_graph * (laplacian @ w_y)
            grad_b = float(residual.sum())

            w_cand = w_y - step * grad_w
            w_next = np.sign(w_cand) * np.maximum(np.abs(w_cand) - threshold, 0.0)
            b_next = b_y - step * grad_b

            dw = w_next - w
            db = b_next - b_c

            # O'Donoghue & Candès (2015) 梯度自适应重启
            if float(np.dot(w_y - w_next, dw)) + (b_y - b_next) * db > 0.0:
                t_next = 1.0
                w_y = w_next.copy()
                b_y = b_next
            else:
                t_next = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
                momentum = (t - 1.0) / t_next
                w_y = w_next + momentum * dw
                b_y = b_next + momentum * db

            w = w_next
            b_c = b_next
            t = t_next

            step_norm = float(np.linalg.norm(dw)) + abs(db)
            scale = max(1.0, float(np.linalg.norm(w)) + abs(b_c))
            if iteration > 10 and step_norm <= self.tol * scale:
                converged = True
                break

        if not converged:
            raise RuntimeError(
                f'Graph-EN FISTA 求解器未在 {self.max_iter} 步内收敛（lambda_graph={lam_graph}）'
            )

        b_raw = float(b_c - np.dot(col_mean, w))
        self.coef_ = w.reshape(1, -1)
        self.intercept_ = np.array([b_raw], dtype=float)
        self.n_iter_ = int(iteration)
        return self

    def decision_function(self, x: np.ndarray) -> np.ndarray:
        return np.asarray(x, dtype=float) @ self.coef_[0] + self.intercept_[0]

    def predict_proba(self, x: np.ndarray) -> np.ndarray:
        logits = np.clip(self.decision_function(x), -40.0, 40.0)
        p1 = 1.0 / (1.0 + np.exp(-logits))
        return np.column_stack([1.0 - p1, p1])

    def predict(self, x: np.ndarray) -> np.ndarray:
        return (self.decision_function(x) >= 0.0).astype(int)


def verify_graph_solver_numerically(seed: int = SEED) -> dict:
    """通过中心差分数值梯度与近端一阶最优性（KKT 次梯度残差）验证图拉普拉斯 FISTA 求解器正确性。"""
    rng = np.random.default_rng(seed)
    n_samples, n_features = 18, 36
    # 模拟带非零基线偏移的训练特征矩阵
    x = rng.normal(loc=1.2, scale=1.0, size=(n_samples, n_features))
    y = np.array([0] * 9 + [1] * 9, dtype=float)
    rng.shuffle(y)

    laplacian, adjacency = build_training_coexpression_graph(x, k=6, min_corr=0.25)
    sample_weight = _balanced_sample_weights(y)
    lam_ridge = 0.5
    lam_graph = 1.0
    lam1 = 0.5

    # 1. 随机点处的解析梯度 vs 中心有限差分数值梯度检验
    w_probe = rng.normal(scale=0.35, size=n_features)
    b_probe = -0.42
    _, grad_w_analytic, grad_b_analytic = smooth_graph_logistic_objective_and_grad(
        w_probe, b_probe, x, y, sample_weight, lam_ridge, lam_graph, laplacian
    )

    eps = 1e-6
    grad_w_num = np.zeros_like(w_probe)
    for j in range(n_features):
        w_plus = w_probe.copy()
        w_minus = w_probe.copy()
        w_plus[j] += eps
        w_minus[j] -= eps
        f_plus, _, _ = smooth_graph_logistic_objective_and_grad(
            w_plus, b_probe, x, y, sample_weight, lam_ridge, lam_graph, laplacian
        )
        f_minus, _, _ = smooth_graph_logistic_objective_and_grad(
            w_minus, b_probe, x, y, sample_weight, lam_ridge, lam_graph, laplacian
        )
        grad_w_num[j] = (f_plus - f_minus) / (2.0 * eps)

    fb_plus, _, _ = smooth_graph_logistic_objective_and_grad(
        w_probe, b_probe + eps, x, y, sample_weight, lam_ridge, lam_graph, laplacian
    )
    fb_minus, _, _ = smooth_graph_logistic_objective_and_grad(
        w_probe, b_probe - eps, x, y, sample_weight, lam_ridge, lam_graph, laplacian
    )
    grad_b_num = (fb_plus - fb_minus) / (2.0 * eps)

    rel_err_w = float(
        np.linalg.norm(grad_w_analytic - grad_w_num)
        / max(1.0, np.linalg.norm(grad_w_analytic), np.linalg.norm(grad_w_num))
    )
    rel_err_b = float(abs(grad_b_analytic - grad_b_num) / max(1.0, abs(grad_b_analytic), abs(grad_b_num)))

    # 2. 在原始非零均值矩阵 X 上直接检验收敛解 (w*, b*) 的 KKT 次梯度最优性条件
    solver = GraphLaplacianSparseLogistic(
        C=1.0, l1_ratio=0.5, lambda_graph=lam_graph, k_neighbors=6, min_corr=0.25, max_iter=5000, tol=1e-9
    ).fit(x, y, laplacian=laplacian, adjacency=adjacency)
    w_opt = solver.coef_[0]
    b_opt = float(solver.intercept_[0])

    _, grad_w_opt, grad_b_opt = smooth_graph_logistic_objective_and_grad(
        w_opt, b_opt, x, y, sample_weight, lam_ridge, lam_graph, laplacian
    )
    active = np.abs(w_opt) > 1e-8
    kkt_active = (
        float(np.max(np.abs(grad_w_opt[active] + lam1 * np.sign(w_opt[active]))))
        if np.any(active)
        else 0.0
    )
    kkt_inactive = (
        float(np.max(np.maximum(np.abs(grad_w_opt[~active]) - lam1, 0.0)))
        if np.any(~active)
        else 0.0
    )
    kkt_intercept = float(abs(grad_b_opt))
    kkt_max_violation = max(kkt_active, kkt_inactive, kkt_intercept)

    if rel_err_w > 1e-7 or rel_err_b > 1e-7:
        raise AssertionError(f'图拉普拉斯数值梯度检验未通过：rel_err_w={rel_err_w}, rel_err_b={rel_err_b}')
    if kkt_max_violation > 1e-5:
        raise AssertionError(f'图拉普拉斯 FISTA KKT 最优性残差过大：{kkt_max_violation}')

    return {
        'passed': True,
        'n_samples': n_samples,
        'n_features': n_features,
        'graph_edges': int(adjacency.nnz // 2),
        'finite_diff_step': eps,
        'grad_w_rel_error': rel_err_w,
        'grad_b_rel_error': rel_err_b,
        'fista_iterations': int(solver.n_iter_),
        'kkt_active_violation': kkt_active,
        'kkt_inactive_violation': kkt_inactive,
        'kkt_intercept_violation': kkt_intercept,
        'kkt_max_violation': kkt_max_violation,
    }


def _fit_unpenalized_intercept_saga(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    l1_ratio: float,
    c_value: float = LOGISTIC_C,
    seed: int = SEED,
) -> tuple[np.ndarray, float]:
    """在 D0 锚定矩阵上精确拟合带无惩罚截距的 SAGA 逻辑回归，返回 (w, b_d0)。"""
    col_mean = x_train.mean(axis=0)
    x_centered = x_train - col_mean
    clf = LogisticRegression(
        C=float(c_value),
        l1_ratio=float(l1_ratio),
        solver='saga',
        class_weight='balanced',
        max_iter=SAGA_MAX_ITER,
        tol=SAGA_TOL,
        random_state=int(seed),
    ).fit(x_centered, y_train)
    if int(np.max(clf.n_iter_)) >= SAGA_MAX_ITER:
        raise RuntimeError(f'LogisticRegression(l1_ratio={l1_ratio}) 未在 {SAGA_MAX_ITER} 次迭代内收敛')
    w = clf.coef_[0].copy()
    b_d0 = float(clf.intercept_[0] - np.dot(col_mean, w))
    return w, b_d0


def _native_logistic_predict(
    x_train_sub: np.ndarray,
    y_train: np.ndarray,
    x_test_sub: np.ndarray,
    *,
    l1_ratio: float,
    c_value: float = LOGISTIC_C,
    seed: int = SEED,
) -> tuple[np.ndarray, np.ndarray]:
    w, b_d0 = _fit_unpenalized_intercept_saga(
        x_train_sub, y_train, l1_ratio=l1_ratio, c_value=c_value, seed=seed
    )
    logits = np.clip(x_test_sub @ w + b_d0, -40.0, 40.0)
    probs = 1.0 / (1.0 + np.exp(-logits))
    preds = (logits >= 0.0).astype(int)
    return probs, preds


def select_lasso(x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int = SEED) -> SelectionResult:
    """选择器 1：LASSO（L1 正则化逻辑回归），按系数绝对值严格取 Top-8。"""
    w, _ = _fit_unpenalized_intercept_saga(
        x_train, y_train, l1_ratio=LASSO_L1_RATIO, c_value=LOGISTIC_C, seed=seed
    )
    abs_w = np.abs(w)
    n_nonzero = int(np.count_nonzero(abs_w > 1e-6))
    top_idx = strict_top_k_indices(abs_w, TOP_K)
    scores, preds = _native_logistic_predict(
        x_train[:, top_idx], y_train, x_test[:, top_idx], l1_ratio=LASSO_L1_RATIO, c_value=LOGISTIC_C, seed=seed
    )
    return SelectionResult(
        method='LASSO',
        local_top_indices=top_idx,
        n_nonzero_candidates=n_nonzero,
        native_test_scores=scores,
        native_test_preds=preds,
        extra_diagnostics={},
    )


def select_elastic_net(
    x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int = SEED
) -> SelectionResult:
    """选择器 2：Elastic Net（L1 + L2 正则化逻辑回归），按系数绝对值严格取 Top-8。"""
    w, _ = _fit_unpenalized_intercept_saga(
        x_train, y_train, l1_ratio=ELASTIC_NET_L1_RATIO, c_value=LOGISTIC_C, seed=seed
    )
    abs_w = np.abs(w)
    n_nonzero = int(np.count_nonzero(abs_w > 1e-6))
    top_idx = strict_top_k_indices(abs_w, TOP_K)
    scores, preds = _native_logistic_predict(
        x_train[:, top_idx],
        y_train,
        x_test[:, top_idx],
        l1_ratio=ELASTIC_NET_L1_RATIO,
        c_value=LOGISTIC_C,
        seed=seed,
    )
    return SelectionResult(
        method='ElasticNet',
        local_top_indices=top_idx,
        n_nonzero_candidates=n_nonzero,
        native_test_scores=scores,
        native_test_preds=preds,
        extra_diagnostics={},
    )


def select_random_forest(
    x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int = SEED
) -> SelectionResult:
    """选择器 3：Random Forest，按 Gini 重要性严格取 Top-8。"""
    rf = RandomForestClassifier(
        n_estimators=RF_N_ESTIMATORS,
        max_features=RF_MAX_FEATURES,
        class_weight='balanced',
        random_state=int(seed),
    ).fit(x_train, y_train)
    importances = rf.feature_importances_
    n_nonzero = int(np.count_nonzero(importances > 0.0))
    top_idx = strict_top_k_indices(importances, TOP_K)

    rf_refit = RandomForestClassifier(
        n_estimators=RF_N_ESTIMATORS,
        max_features=RF_MAX_FEATURES,
        class_weight='balanced',
        random_state=int(seed),
    ).fit(x_train[:, top_idx], y_train)
    scores = rf_refit.predict_proba(x_test[:, top_idx])[:, 1]
    preds = rf_refit.predict(x_test[:, top_idx]).astype(int)
    return SelectionResult(
        method='RandomForest',
        local_top_indices=top_idx,
        n_nonzero_candidates=n_nonzero,
        native_test_scores=scores,
        native_test_preds=preds,
        extra_diagnostics={},
    )


def select_svm_rfe(
    x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int = SEED
) -> SelectionResult:
    """选择器 4：线性 SVM-RFE，按三阶段步长淘汰并在末段（<=24）逐一淘汰至严格 Top-8。"""
    remaining = np.arange(x_train.shape[1], dtype=int)
    n_steps = 0

    while remaining.size > TOP_K:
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
            penalty='l2',
            loss='squared_hinge',
            dual=True,
            class_weight='balanced',
            max_iter=SVM_MAX_ITER,
            random_state=int(seed),
        ).fit(x_train[:, remaining], y_train)
        weights_sq = np.square(svm.coef_[0])
        keep_order = np.lexsort((remaining, -weights_sq))[:next_size]
        remaining = np.sort(remaining[keep_order])
        n_steps += 1

    svm_refit = LinearSVC(
        C=SVM_C,
        penalty='l2',
        loss='squared_hinge',
        dual=True,
        class_weight='balanced',
        max_iter=SVM_MAX_ITER,
        random_state=int(seed),
    ).fit(x_train[:, remaining], y_train)
    scores = svm_refit.decision_function(x_test[:, remaining])
    preds = svm_refit.predict(x_test[:, remaining]).astype(int)
    return SelectionResult(
        method='SVM_RFE',
        local_top_indices=remaining,
        n_nonzero_candidates=int(x_train.shape[1]),
        native_test_scores=scores,
        native_test_preds=preds,
        extra_diagnostics={'rfe_steps': n_steps},
    )


def select_graph_en(
    x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int = SEED
) -> SelectionResult:
    """选择器 5：图拉普拉斯正则化稀疏逻辑回归（Graph-EN），折内构图 + FISTA 求解，严格取 Top-8。"""
    del seed  # 凸优化全局唯一目标，无随机性依赖
    laplacian, adjacency = build_training_coexpression_graph(
        x_train, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
    )
    model = GraphLaplacianSparseLogistic(
        C=GRAPH_C,
        l1_ratio=GRAPH_L1_RATIO,
        lambda_graph=GRAPH_LAMBDA,
        k_neighbors=GRAPH_KNN,
        min_corr=GRAPH_MIN_CORR,
        max_iter=GRAPH_MAX_ITER,
        tol=GRAPH_TOL,
    ).fit(x_train, y_train, laplacian=laplacian, adjacency=adjacency)

    abs_w = np.abs(model.coef_[0])
    n_nonzero = int(np.count_nonzero(abs_w > 1e-6))
    top_idx = strict_top_k_indices(abs_w, TOP_K)

    sub_lap, sub_adj = build_training_coexpression_graph(
        x_train[:, top_idx], k=min(GRAPH_KNN, TOP_K - 1), min_corr=GRAPH_MIN_CORR
    )
    refit = GraphLaplacianSparseLogistic(
        C=GRAPH_C,
        l1_ratio=GRAPH_L1_RATIO,
        lambda_graph=GRAPH_LAMBDA,
        k_neighbors=min(GRAPH_KNN, TOP_K - 1),
        min_corr=GRAPH_MIN_CORR,
        max_iter=GRAPH_MAX_ITER,
        tol=GRAPH_TOL,
    ).fit(x_train[:, top_idx], y_train, laplacian=sub_lap, adjacency=sub_adj)

    scores = refit.predict_proba(x_test[:, top_idx])[:, 1]
    preds = refit.predict(x_test[:, top_idx]).astype(int)
    return SelectionResult(
        method='Graph_EN',
        local_top_indices=top_idx,
        n_nonzero_candidates=n_nonzero,
        native_test_scores=scores,
        native_test_preds=preds,
        extra_diagnostics={
            'graph_edges': int(adjacency.nnz // 2),
            'fista_iter': int(model.n_iter_),
        },
    )


SELECTOR_DISPATCH = {
    'LASSO': select_lasso,
    'ElasticNet': select_elastic_net,
    'RandomForest': select_random_forest,
    'SVM_RFE': select_svm_rfe,
    'Graph_EN': select_graph_en,
}
