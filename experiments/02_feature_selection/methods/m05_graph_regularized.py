"""图拉普拉斯正则化弹性网络逻辑回归选择器（Graph-Regularized Elastic Net）。

目标函数在类别平衡逻辑损失和弹性网络（L1 + L2）基础上，引入基于训练集基因共表达网络的
归一化图拉普拉斯惩罚项：

    min_{w, b}  sum_i s_i log(1 + exp(-y_tilde_i (x_i^T w + b)))
                + lam1 * ||w||_1 + (lam2 / 2) * ||w||_2^2 + (lam_g / 2) * w^T L w

其中 L = I_nz - D^{-1/2} W D^{-1/2} 为由训练集正共表达 k-NN 图构造的对称归一化拉普拉斯矩阵。
当 lam_g = 0 时，目标函数与阶段二基线 Elastic Net（C=1, l1_ratio=0.5, class_weight='balanced'）
完全等价；采用带自适应重启的 FISTA 求解全局凸最优解。
"""

import numpy as np
import scipy.sparse as sp

from ..config import (
    ELASTIC_NET_L1_RATIO,
    GRAPH_KNN,
    GRAPH_LAMBDA_DEFAULT,
    GRAPH_MAX_ITER,
    GRAPH_MIN_CORR,
    GRAPH_REG_METHOD,
    GRAPH_TOL,
    LOGISTIC_C,
)

METHOD = GRAPH_REG_METHOD
USES_SCALING = True


def build_coexpression_graph(values, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR):
    """仅用给定的标准化训练矩阵构建对称正共表达 k-NN 邻接矩阵与归一化拉普拉斯矩阵。

    Parameters
    ----------
    values : ndarray of shape (n_samples, n_features)
        已完成列标准化的训练表达矩阵。
    k : int
        每个基因保留的正相关近邻上限。
    min_corr : float
        构图所需的最小正 Pearson 相关系数。

    Returns
    -------
    laplacian : scipy.sparse.csr_matrix of shape (n_features, n_features)
        对称归一化图拉普拉斯矩阵 L = I_nz - D^{-1/2} W D^{-1/2}。
    adjacency : scipy.sparse.csr_matrix of shape (n_features, n_features)
        对称非负共表达加权邻接矩阵 W。
    """
    n_samples, n_features = values.shape
    if n_features <= 1 or k < 1:
        empty = sp.csr_matrix((n_features, n_features), dtype=float)
        return empty, empty

    k_eff = min(int(k), n_features - 1)
    # 按列重新归一化以容忍常数列（标准差为 0 时置零，避免 NaN）。
    centered = values - values.mean(axis=0, keepdims=True)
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
    keep = weights >= min_corr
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


def dirichlet_energy(weights, laplacian):
    """计算归一化图平滑度（Rayleigh 商）w^T L w / ||w||_2^2，越小表示权重在图上越平滑。"""
    norm_sq = float(np.dot(weights, weights))
    if norm_sq <= 1e-24 or laplacian is None:
        return 0.0
    return float(np.dot(weights, laplacian @ weights) / norm_sq)


def subgraph_edge_stats(adjacency, mask):
    """统计入选基因子集在共表达图中的无向边数与边密度。"""
    indices = np.flatnonzero(mask)
    m = len(indices)
    if m < 2 or adjacency is None:
        return 0, 0.0
    sub = adjacency[indices][:, indices]
    edges = int(sub.nnz // 2)
    density = float(edges / (m * (m - 1) / 2))
    return edges, density


class GraphRegularizedLogistic:
    """带图拉普拉斯平滑约束的类别平衡弹性网络逻辑回归（FISTA + 自适应重启）。"""

    def __init__(
        self,
        *,
        C=LOGISTIC_C,
        l1_ratio=ELASTIC_NET_L1_RATIO,
        lambda_g=GRAPH_LAMBDA_DEFAULT,
        k_neighbors=GRAPH_KNN,
        min_corr=GRAPH_MIN_CORR,
        max_iter=GRAPH_MAX_ITER,
        tol=GRAPH_TOL,
    ):
        self.C = float(C)
        self.l1_ratio = float(l1_ratio)
        self.lambda_g = float(lambda_g)
        self.k_neighbors = int(k_neighbors)
        self.min_corr = float(min_corr)
        self.max_iter = int(max_iter)
        self.tol = float(tol)

    def fit(self, values, labels, *, laplacian=None, adjacency=None):
        """在已标准化的训练矩阵上拟合凸优化问题；未传入拉普拉斯矩阵时在训练集内即时构图。"""
        X = np.ascontiguousarray(values, dtype=float)
        y = np.asarray(labels, dtype=float).ravel()
        n_samples, n_features = X.shape
        n_pos = float(y.sum())
        n_neg = float(n_samples - n_pos)
        if n_pos <= 0 or n_neg <= 0:
            raise ValueError('训练折必须同时包含正类和负类样本')

        if laplacian is None and self.lambda_g > 0:
            laplacian, adjacency = build_coexpression_graph(
                X, k=self.k_neighbors, min_corr=self.min_corr
            )
        self.laplacian_ = laplacian
        self.adjacency_ = adjacency

        # 与 scikit-learn LogisticRegression(class_weight='balanced', C, l1_ratio) 同尺度。
        sample_weight = np.where(y == 1.0, n_samples / (2.0 * n_pos), n_samples / (2.0 * n_neg))
        lam1 = self.l1_ratio / self.C
        lam2 = (1.0 - self.l1_ratio) / self.C
        lam_g = self.lambda_g

        weighted_x = X * np.sqrt(sample_weight)[:, None]
        gram = weighted_x @ weighted_x.T
        max_eig_data = float(np.linalg.eigvalsh(gram)[-1])
        # 包含截距项的增广设计矩阵 [X, 1] 的最大特征值上界：eig_max(X_s X_s^T) + sum(s_i)。
        lip_smooth = 0.25 * (max_eig_data + float(sample_weight.sum())) + lam2
        if lam_g > 0 and laplacian is not None:
            lip_smooth += 2.0 * lam_g
        step = 1.0 / lip_smooth
        threshold = lam1 * step

        w = np.zeros(n_features, dtype=float)
        b = 0.0
        w_y = w.copy()
        b_y = b
        t = 1.0
        converged = False

        for iteration in range(1, self.max_iter + 1):
            logits = X @ w_y + b_y
            probs = 1.0 / (1.0 + np.exp(-np.clip(logits, -35.0, 35.0)))
            residual = sample_weight * (probs - y)

            grad_w = X.T @ residual + lam2 * w_y
            if lam_g > 0 and laplacian is not None:
                grad_w = grad_w + lam_g * (laplacian @ w_y)
            grad_b = float(residual.sum())

            w_cand = w_y - step * grad_w
            w_next = np.sign(w_cand) * np.maximum(np.abs(w_cand) - threshold, 0.0)
            b_next = b_y - step * grad_b

            dw = w_next - w
            db = b_next - b

            # O'Donoghue & Candès (2015) 梯度方案自适应重启，保证单调快速收敛。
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
            b = b_next
            t = t_next

            step_norm = float(np.linalg.norm(dw)) + abs(db)
            scale = max(1.0, float(np.linalg.norm(w)) + abs(b))
            if iteration > 10 and step_norm <= self.tol * scale:
                converged = True
                break

        if not converged:
            raise RuntimeError(
                f'图正则弹性网络未在 {self.max_iter} 次迭代内收敛（lambda_g={lam_g}）'
            )

        self.coef_ = w.reshape(1, -1)
        self.intercept_ = np.array([b], dtype=float)
        self.n_iter_ = iteration
        self.dirichlet_energy_ = dirichlet_energy(w, laplacian)
        return self

    def decision_function(self, values):
        """计算样本对数几率得分。"""
        return np.asarray(values, dtype=float) @ self.coef_[0] + self.intercept_[0]

    def predict_proba(self, values):
        """返回二分类概率矩阵 [P(y=0), P(y=1)]。"""
        logits = np.clip(self.decision_function(values), -35.0, 35.0)
        prob_pos = 1.0 / (1.0 + np.exp(-logits))
        return np.column_stack([1.0 - prob_pos, prob_pos])

    def predict(self, values):
        """以 0.5 为阈值输出类别预测。"""
        return self.decision_function(values) >= 0.0


def fit(values, labels, *, lambda_g=GRAPH_LAMBDA_DEFAULT, laplacian=None, adjacency=None):
    """使用标准化训练矩阵拟合图正则化弹性网络模型。"""
    return GraphRegularizedLogistic(lambda_g=lambda_g).fit(
        values, labels, laplacian=laplacian, adjacency=adjacency
    )


def scores(model):
    """返回与输入基因列同序的带符号系数。"""
    return model.coef_[0]
