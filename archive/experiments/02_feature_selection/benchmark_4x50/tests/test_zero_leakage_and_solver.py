"""针对 4×50 基准对比实验的无泄露不变性检验、FISTA 梯度校验与稳定性公式测试。"""

from importlib import import_module
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

config = import_module('archive.experiments.02_feature_selection.benchmark_4x50.config')
preprocessing = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
selectors = import_module('archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors')
stability = import_module('archive.experiments.02_feature_selection.benchmark_4x50.stability')


class TestBenchmarkZeroLeakageAndMath(unittest.TestCase):
    def test_graph_solver_gradient_and_kkt(self):
        res = selectors.verify_graph_solver_numerically(seed=config.SEED)
        self.assertTrue(res['passed'])
        self.assertLess(res['grad_w_rel_error'], 1e-7)
        self.assertLess(res['grad_b_rel_error'], 1e-7)
        self.assertLess(res['kkt_max_violation'], 1e-5)

    def test_nogueira_and_jaccard_boundary_cases(self):
        # 1. 完全一致的特征选择矩阵：Phi == 1.0, Jaccard == 1.0
        z_identical = np.zeros((20, 100), dtype=float)
        z_identical[:, :8] = 1.0
        nog = stability.compute_nogueira_stability(z_identical)
        jac = stability.compute_pairwise_jaccard(z_identical)
        self.assertAlmostEqual(nog['nogueira_phi'], 1.0, places=10)
        self.assertAlmostEqual(float(jac.mean()), 1.0, places=10)

        # 2. 均匀随机特征选择：期望 Phi 接近 0
        rng = np.random.default_rng(12345)
        z_random = np.zeros((200, 400), dtype=float)
        for m in range(200):
            z_random[m, rng.choice(400, size=8, replace=False)] = 1.0
        nog_rand = stability.compute_nogueira_stability(z_random)
        self.assertLess(abs(nog_rand['nogueira_phi']), 0.03)

    def test_strict_end_to_end_zero_test_leakage(self):
        """对测试折原始定量矩阵与标签施加极端污染，验证训练折矩阵、HVG 初筛与 5 种选择器入选基因逐位恒等。"""
        cohort = preprocessing.load_raw_discovery_cohort()
        splits = preprocessing.make_cv_splits(cohort, repeats=1, seed=config.SEED)
        train_idx, test_idx = splits[0]

        base_fold = preprocessing.prepare_fold_matrices(cohort, train_idx, test_idx)

        # 篡改测试折全部定量值与标签
        rng = np.random.default_rng(999)
        corrupted_tpm = cohort.tpm.copy()
        corrupted_eff = cohort.effective_length.copy()
        corrupted_reads = cohort.num_reads.copy()
        corrupted_labels = cohort.labels.copy()

        corrupted_tpm[:, test_idx] = rng.uniform(0.0, 50_000.0, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_eff[:, test_idx] = rng.uniform(50.0, 8_000.0, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_reads[:, test_idx] = rng.uniform(1e5, 9e7, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_labels[test_idx] = 1 - corrupted_labels[test_idx]

        corrupted_cohort = preprocessing.RawDiscoveryCohort(
            sample_ids=cohort.sample_ids,
            gene_ids=cohort.gene_ids,
            days=cohort.days,
            labels=corrupted_labels,
            strata=cohort.strata,
            tpm=corrupted_tpm,
            effective_length=corrupted_eff,
            num_reads=corrupted_reads,
        )
        perturbed_fold = preprocessing.prepare_fold_matrices(corrupted_cohort, train_idx, test_idx)

        np.testing.assert_array_equal(base_fold.expressed_gene_indices, perturbed_fold.expressed_gene_indices)
        np.testing.assert_array_equal(base_fold.hvg_gene_indices, perturbed_fold.hvg_gene_indices)
        np.testing.assert_allclose(base_fold.x_train, perturbed_fold.x_train, rtol=0.0, atol=0.0)

        for method, fn in selectors.SELECTOR_DISPATCH.items():
            res_base = fn(base_fold.x_train, base_fold.y_train, base_fold.x_test, seed=config.SEED)
            res_pert = fn(
                perturbed_fold.x_train, perturbed_fold.y_train, perturbed_fold.x_test, seed=config.SEED
            )
            self.assertEqual(res_base.local_top_indices.size, config.TOP_K)
            np.testing.assert_array_equal(
                res_base.local_top_indices,
                res_pert.local_top_indices,
                err_msg=f'{method} 发生测试折信息泄露！',
            )


if __name__ == '__main__':
    unittest.main()
