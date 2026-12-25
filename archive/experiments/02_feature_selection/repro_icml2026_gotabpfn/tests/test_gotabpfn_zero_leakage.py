"""ICML 2026 GOTabPFN 复现模块单元测试：验证数学正确性、极小样本边界保护与严格折内零泄露不变性。"""

from dataclasses import replace
from importlib import import_module
import unittest

import numpy as np

_bench_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
_gotab = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.gotabpfn')
_eval = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.evaluate')


class TestGOTabPFNMathAndZeroLeakage(unittest.TestCase):
    """验证 GO-LR、NSC-pSP、Top-8 反推的数学性质与测试集零泄露不变性。"""

    def test_golr_minla_refinement_monotone_and_exact(self):
        """验证 SweepRefine 严格不增加 MinLA 离散度，且输出为合法全排列。"""
        rng = np.random.default_rng(123)
        n, m = 16, 48
        # 构造 4 个强共线特征块并随机打乱
        latents = rng.standard_normal((n, 4))
        cols = [latents[:, i // 12] + 0.1 * rng.standard_normal(n) for i in range(m)]
        x = np.column_stack(cols)
        perm = rng.permutation(m)
        x = x[:, perm]

        g = _gotab.pairwise_correlation_dissimilarity(x)
        self.assertTrue(np.allclose(g, g.T, atol=1e-6))
        self.assertTrue(np.allclose(np.diag(g), 0.0, atol=1e-6))

        init_ord = _gotab.nn_path(g)
        self.assertEqual(set(init_ord.tolist()), set(range(m)))

        cost_before = _gotab.dispersion_cost(g, init_ord)
        ref_ord = _gotab.refine_order(g, init_ord, direction_select=True, passes=2)
        cost_after = _gotab.dispersion_cost(g, ref_ord)

        self.assertEqual(set(ref_ord.tolist()), set(range(m)))
        self.assertLessEqual(cost_after, cost_before + 1e-6)

    def test_golr_small_cluster_fallback(self):
        """验证极小样本触发簇样本数不足时自动安全回退至全局图 k=1。"""
        rng = np.random.default_rng(7)
        x = rng.standard_normal((6, 20))
        res = _gotab.fit_golr(x, k=2, min_cluster_size=4, refine_passes=1, seed=42)
        self.assertTrue(res.fallback_to_global)
        self.assertEqual(res.k_used, 1)
        self.assertEqual(res.pi_star.size, 20)
        self.assertEqual(res.deltas.size, 19)

    def test_nsc_psp_small_sample_bounds_and_deterministic_sign(self):
        """验证 n_train=16 下 PCA-ID 上界、Token 数截断与 SegPCA 符号确定性。"""
        rng = np.random.default_rng(99)
        n, m = 16, 500
        x_train = rng.standard_normal((n, m))
        x_test = rng.standard_normal((6, m))

        golr = _gotab.fit_golr(x_train, k=2, min_cluster_size=4, refine_passes=1, seed=42)
        model1, z_tr1 = _gotab.fit_nsc_psp(
            x_train, golr.pi_star, golr.deltas, tau=0.99, m_min=32, m_max=512, segmentation='equal_mass', l_min=8
        )
        model2, z_tr2 = _gotab.fit_nsc_psp(
            x_train, golr.pi_star, golr.deltas, tau=0.99, m_min=32, m_max=512, segmentation='equal_mass', l_min=8
        )

        # 中心化后 Gram 秩 <= n - 1 = 15
        self.assertLessEqual(model1.d_hat_pca, n - 1)
        self.assertGreaterEqual(model1.m_tokens, 8)
        self.assertEqual(z_tr1.shape, (n, model1.m_tokens))
        self.assertTrue(np.allclose(z_tr1, z_tr2, atol=1e-12))

        z_te1 = _gotab.transform_nsc_psp(model1, x_test)
        z_te2 = _gotab.transform_nsc_psp(model2, x_test)
        self.assertEqual(z_te1.shape, (6, model1.m_tokens))
        self.assertTrue(np.allclose(z_te1, z_te2, atol=1e-12))

        # 每个段长度 >= 8 且无缝覆盖全部 m 个特征
        covered = sum(b - a for a, b in model1.segments)
        self.assertEqual(covered, m)
        self.assertTrue(all((b - a) >= 8 for a, b in model1.segments))

    def test_top8_inversion_distinct_and_valid(self):
        """验证评测 B 反推严格返回 8 个不重复有效基因下标且冗余度在 [0, 1]。"""
        rng = np.random.default_rng(2026)
        n, m = 16, 450
        x_train = rng.standard_normal((n, m))
        y_train = np.array([0] * 9 + [1] * 7)
        golr = _gotab.fit_golr(x_train, k=2, min_cluster_size=4, refine_passes=1, seed=42)
        model, z_train = _gotab.fit_nsc_psp(x_train, golr.pi_star, golr.deltas, m_min=32, l_min=8)

        inv = _gotab.invert_top_k_genes(x_train, y_train, z_train, model, top_k=8, seed=42)
        self.assertEqual(inv.loading_local_indices.size, 8)
        self.assertEqual(inv.medoid_local_indices.size, 8)
        self.assertEqual(len(set(inv.loading_local_indices.tolist())), 8)
        self.assertEqual(len(set(inv.medoid_local_indices.tolist())), 8)
        self.assertGreaterEqual(inv.loading_mean_abs_corr, 0.0)
        self.assertLessEqual(inv.loading_mean_abs_corr, 1.0 + 1e-9)
        self.assertGreaterEqual(inv.medoid_mean_abs_corr, 0.0)
        self.assertLessEqual(inv.medoid_mean_abs_corr, 1.0 + 1e-9)

    def test_strict_fold_zero_leakage_invariance(self):
        """核心防泄露测试：剧烈篡改测试折表达矩阵与标签，GO-LR 排列、NSC 切块、训练 Token 与 Top-8 基因必须 100% 恒等。"""
        cohort = _bench_prep.load_raw_discovery_cohort()
        splits = _bench_prep.make_cv_splits(cohort, repeats=1, seed=252027)
        train_idx, test_idx = splits[0]

        # 构造测试折被剧烈扰动（×1000 + 随机噪声 + 标签翻转）的对照队列
        rng = np.random.default_rng(999)
        tpm_pert = cohort.tpm.copy()
        tpm_pert[:, test_idx] = tpm_pert[:, test_idx] * 1000.0 + rng.uniform(10.0, 500.0, size=(cohort.tpm.shape[0], test_idx.size))
        eff_pert = cohort.effective_length.copy()
        eff_pert[:, test_idx] = eff_pert[:, test_idx] * 3.5 + 100.0
        labels_pert = cohort.labels.copy()
        labels_pert[test_idx] = 1 - labels_pert[test_idx]

        cohort_pert = replace(cohort, tpm=tpm_pert, effective_length=eff_pert, labels=labels_pert)

        res_orig = _eval.run_single_fold_gotabpfn(
            1, cohort, train_idx, test_idx, run_tabpfn=False, run_direct_hvg2000=False
        )
        res_pert = _eval.run_single_fold_gotabpfn(
            1, cohort_pert, train_idx, test_idx, run_tabpfn=False, run_direct_hvg2000=False
        )

        self.assertTrue(np.array_equal(res_orig['hvg_gene_indices'], res_pert['hvg_gene_indices']))
        self.assertTrue(np.array_equal(res_orig['global_pi_star'], res_pert['global_pi_star']))
        self.assertTrue(np.array_equal(res_orig['local_seg_ids'], res_pert['local_seg_ids']))
        for method in ('GOTabPFN_Top8_Loading', 'GOTabPFN_Top8_Medoid'):
            self.assertTrue(
                np.array_equal(res_orig['selected_by_method'][method], res_pert['selected_by_method'][method]),
                msg=f'{method} 受到测试折扰动影响，存在泄露风险！',
            )


if __name__ == '__main__':
    unittest.main()
