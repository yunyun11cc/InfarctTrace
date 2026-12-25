"""AG-NSGA-II 单元测试：测试折篡改零泄露不变性、基因数约束 (1<=|S|<=8)、种子可复现性与牛顿 L2 求解精度。"""

from dataclasses import replace
from importlib import import_module
from pathlib import Path
import sys
import unittest

import numpy as np
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
_ag = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.ag_nsga2')
_cfg = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.config')


class TestAGNSGA2(unittest.TestCase):
    def test_newton_l2_logistic_matches_sklearn(self):
        """验证纯 NumPy 牛顿法 L2 逻辑回归与 sklearn LogisticRegression(C=1.0, class_weight='balanced') 数值一致。"""
        rng = np.random.default_rng(42)
        x = rng.normal(size=(16, 5))
        y = np.array([0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1], dtype=int)
        x[y == 1, 0] += 1.5
        x[y == 1, 2] -= 1.0

        w_nt, b_nt = _ag.fit_l2_logistic_newton(x, y, c_reg=1.0)

        col_mean = x.mean(axis=0)
        clf = LogisticRegression(
            C=1.0,
            l1_ratio=0.0,
            solver='lbfgs',
            class_weight='balanced',
            tol=1e-8,
            max_iter=5000,
            random_state=42,
        ).fit(x - col_mean, y)
        w_sk = clf.coef_[0]
        b_sk = float(clf.intercept_[0] - np.dot(col_mean, w_sk))

        self.assertTrue(np.allclose(w_nt, w_sk, atol=1e-5), f'coef mismatch: {w_nt} vs {w_sk}')
        self.assertLess(abs(b_nt - b_sk), 1e-5, f'intercept mismatch: {b_nt} vs {b_sk}')

    def test_ag_nsga2_zero_leakage_under_test_fold_tampering(self):
        """篡改外层测试折的原始表达量、有效长度与标签后，AG-NSGA-II 的折内预筛与选中基因必须完全不变。"""
        cohort = _prep.load_raw_discovery_cohort()
        splits = _prep.make_cv_splits(cohort, repeats=1, seed=_cfg.SEED)
        train_idx, test_idx = splits[0]

        fold_clean = _prep.prepare_fold_matrices(cohort, train_idx, test_idx)

        # 极端篡改测试折全部定量矩阵与标签
        tampered_tpm = cohort.tpm.copy()
        tampered_eff = cohort.effective_length.copy()
        tampered_reads = cohort.num_reads.copy()
        tampered_labels = cohort.labels.copy()

        tampered_tpm[:, test_idx] = tampered_tpm[:, test_idx] * 999.0 + 12345.0
        tampered_eff[:, test_idx] = tampered_eff[:, test_idx] * 0.01 + 777.0
        tampered_reads[:, test_idx] = tampered_reads[:, test_idx] * 50.0 + 888.0
        tampered_labels[test_idx] = 1 - tampered_labels[test_idx]

        cohort_tampered = replace(
            cohort,
            tpm=tampered_tpm,
            effective_length=tampered_eff,
            num_reads=tampered_reads,
            labels=tampered_labels,
        )
        fold_tampered = _prep.prepare_fold_matrices(cohort_tampered, train_idx, test_idx)

        self.assertTrue(np.array_equal(fold_clean.hvg_gene_indices, fold_tampered.hvg_gene_indices))
        self.assertTrue(np.allclose(fold_clean.x_train, fold_tampered.x_train, atol=0.0))

        res_clean = _ag.select_ag_nsga2(
            fold_clean.x_train,
            fold_clean.y_train,
            ag_n_clusters=120,
            pop_size=24,
            n_gen=10,
            seed=_cfg.SEED,
        )
        res_tampered = _ag.select_ag_nsga2(
            fold_tampered.x_train,
            fold_tampered.y_train,
            ag_n_clusters=120,
            pop_size=24,
            n_gen=10,
            seed=_cfg.SEED,
        )

        self.assertTrue(np.array_equal(res_clean.ag_cluster_rep_indices, res_tampered.ag_cluster_rep_indices))
        self.assertTrue(np.array_equal(res_clean.local_selected_indices, res_tampered.local_selected_indices))
        self.assertEqual(res_clean.best_inner_cv_error, res_tampered.best_inner_cv_error)
        self.assertEqual(res_clean.pareto_front_size, res_tampered.pareto_front_size)

    def test_ag_nsga2_gene_count_constraint_and_reproducibility(self):
        """验证 AG-NSGA-II 严格满足 1 <= |S| <= 8 约束且同种子完全可复现。"""
        cohort = _prep.load_raw_discovery_cohort()
        splits = _prep.make_cv_splits(cohort, repeats=1, seed=_cfg.SEED)

        for fold_i in range(2):
            tr, te = splits[fold_i]
            fold_data = _prep.prepare_fold_matrices(cohort, tr, te)

            r1 = _ag.select_ag_nsga2(
                fold_data.x_train,
                fold_data.y_train,
                ag_n_clusters=150,
                max_genes=8,
                pop_size=32,
                n_gen=12,
                seed=_cfg.SEED,
            )
            r2 = _ag.select_ag_nsga2(
                fold_data.x_train,
                fold_data.y_train,
                ag_n_clusters=150,
                max_genes=8,
                pop_size=32,
                n_gen=12,
                seed=_cfg.SEED,
            )

            self.assertGreaterEqual(r1.selected_k, 1)
            self.assertLessEqual(r1.selected_k, 8)
            self.assertEqual(r1.local_selected_indices.size, r1.selected_k)
            self.assertEqual(np.unique(r1.local_selected_indices).size, r1.selected_k)
            self.assertTrue(
                np.all((r1.local_selected_indices >= 0) & (r1.local_selected_indices < fold_data.x_train.shape[1]))
            )

            self.assertTrue(np.array_equal(r1.ag_cluster_rep_indices, r2.ag_cluster_rep_indices))
            self.assertTrue(np.array_equal(r1.local_selected_indices, r2.local_selected_indices))
            self.assertEqual(r1.best_inner_cv_error, r2.best_inner_cv_error)
            self.assertEqual(r1.n_unique_evals, r2.n_unique_evals)


if __name__ == '__main__':
    unittest.main(verbosity=2)
