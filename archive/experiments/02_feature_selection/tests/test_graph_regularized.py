"""验证图拉普拉斯正则化弹性网络的数学性质、凸最优性与基线等价性。"""

from importlib import import_module
import unittest

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

graph_mod = import_module('archive.experiments.02_feature_selection.methods.m05_graph_regularized')


class GraphRegularizedTest(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        n, p = 24, 60
        # 构造带清晰共表达模块的小样本高维数据。
        z1 = rng.normal(size=(n, 1))
        z2 = rng.normal(size=(n, 1))
        block1 = z1 + rng.normal(scale=0.18, size=(n, 12))
        block2 = z2 + rng.normal(scale=0.18, size=(n, 12))
        noise = rng.normal(size=(n, p - 24))
        X = np.hstack([block1, block2, noise])
        self.X = StandardScaler().fit_transform(X)
        self.y = (z1.ravel() > 0.4).astype(int)
        if self.y.sum() < 4:
            self.y[:5] = 1

    def test_normalized_laplacian_is_symmetric_psd_and_bounded(self):
        lap, adj = graph_mod.build_coexpression_graph(self.X, k=8, min_corr=0.4)
        dense_lap = lap.toarray()
        dense_adj = adj.toarray()
        np.testing.assert_allclose(dense_adj, dense_adj.T, atol=1e-12)
        np.testing.assert_allclose(dense_lap, dense_lap.T, atol=1e-12)
        self.assertTrue((dense_adj >= 0).all())
        eigvals = np.linalg.eigvalsh(dense_lap)
        self.assertGreaterEqual(eigvals.min(), -1e-10)
        self.assertLessEqual(eigvals.max(), 2.0 + 1e-10)

    def test_zero_lambda_g_matches_sklearn_elastic_net(self):
        sk = LogisticRegression(
            solver='saga',
            l1_ratio=0.5,
            C=1.0,
            class_weight='balanced',
            random_state=42,
            tol=1e-8,
            max_iter=50_000,
        ).fit(self.X, self.y)
        ours = graph_mod.GraphRegularizedLogistic(
            C=1.0, l1_ratio=0.5, lambda_g=0.0, tol=1e-9, max_iter=10_000
        ).fit(self.X, self.y)
        np.testing.assert_allclose(ours.coef_[0], sk.coef_[0], atol=2e-3, rtol=1e-2)
        np.testing.assert_allclose(ours.intercept_[0], sk.intercept_[0], atol=2e-3)

    def test_dirichlet_energy_decreases_with_lambda_g(self):
        lap, adj = graph_mod.build_coexpression_graph(self.X, k=8, min_corr=0.4)
        energies = []
        for lam_g in (0.0, 1.0, 5.0, 20.0):
            model = graph_mod.GraphRegularizedLogistic(lambda_g=lam_g, tol=1e-7).fit(
                self.X, self.y, laplacian=lap, adjacency=adj
            )
            energies.append(graph_mod.dirichlet_energy(model.coef_[0], lap))
        self.assertGreater(energies[0], energies[1])
        self.assertGreater(energies[1], energies[2])
        self.assertGreater(energies[2], energies[3])

    def test_handles_constant_columns_gracefully(self):
        X_const = self.X.copy()
        X_const[:, 0] = 0.0
        lap, adj = graph_mod.build_coexpression_graph(X_const, k=8, min_corr=0.4)
        self.assertTrue(np.isfinite(lap.data).all())
        model = graph_mod.GraphRegularizedLogistic(lambda_g=1.0).fit(
            X_const, self.y, laplacian=lap, adjacency=adj
        )
        self.assertEqual(model.coef_[0, 0], 0.0)
        self.assertTrue(np.isfinite(model.predict_proba(X_const)).all())


if __name__ == '__main__':
    unittest.main()
