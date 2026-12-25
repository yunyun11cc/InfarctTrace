"""PR 2026 MEFS 复现的折内零泄露不变性与核心数学正确性单元测试。"""

from importlib import import_module
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

bench_config = import_module('archive.experiments.02_feature_selection.benchmark_4x50.config')
bench_prep = import_module('archive.experiments.02_feature_selection.benchmark_4x50.preprocessing')
mefs_mod = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.mefs')
eval_mod = import_module('archive.experiments.02_feature_selection.repro_pr2026_mefs.evaluate')


class TestPR2026MEFSZeroLeakageAndMath(unittest.TestCase):
    def test_kernel_diversity_bounds_and_extremes(self):
        # 1. 秩 1 矩阵：所有样本隐层向量相同 -> 最大奇异值占比 r=1 -> U = 0
        h_rank1 = np.ones((16, 20), dtype=np.float64)
        u_rank1 = mefs_mod.compute_kernel_diversity(h_rank1)
        self.assertAlmostEqual(u_rank1, 0.0, places=10)

        # 2. 正交单位矩阵：所有特征值均为 1 -> r = 1/N -> U = 1
        h_orth = np.eye(16, dtype=np.float64)
        u_orth = mefs_mod.compute_kernel_diversity(h_orth)
        self.assertAlmostEqual(u_orth, 1.0, places=10)

        # 3. 随机矩阵严格落在 [0, 1]
        rng = np.random.default_rng(42)
        h_rand = 1.0 / (1.0 + np.exp(-rng.normal(size=(16, 200))))
        u_rand = mefs_mod.compute_kernel_diversity(h_rand)
        self.assertGreaterEqual(u_rand, 0.0)
        self.assertLessEqual(u_rand, 1.0)

    def test_dpc_small_sample_no_zero_density_degeneracy(self):
        rng = np.random.default_rng(7)
        # 1. 常规小样本（N=16, L=200，模拟 Sigmoid 隐层空间）所有点密度均严格 > 0
        h_sim = 1.0 / (1.0 + np.exp(-rng.normal(size=(16, 200))))
        _, rho_sim, _, gamma_sim = mefs_mod.density_peak_clustering_rank(h_sim, dc_percentile=20.0)
        self.assertTrue(np.all(rho_sim > 0.0), '小样本高斯核 DPC 在 ELM 投影空间不应出现零密度退化')
        self.assertTrue(np.all(np.isfinite(gamma_sim)))

        # 2. 紧密簇（前 10 点）+ 分散点（后 6 点）：聚类中心必须落在紧密簇内
        cluster = rng.normal(loc=0.0, scale=0.1, size=(10, 20))
        scattered = rng.normal(loc=2.0, scale=1.0, size=(6, 20))
        pts = np.vstack([cluster, scattered])
        ranked_idx, rho, _, gamma = mefs_mod.density_peak_clustering_rank(pts, dc_percentile=20.0)
        self.assertGreaterEqual(int(np.count_nonzero(rho > 0.0)), 10)
        self.assertTrue(np.all(np.isfinite(gamma)))
        self.assertLess(int(ranked_idx[0]), 10)

    def test_lskelm_batched_loo_matches_explicit_loop(self):
        rng = np.random.default_rng(123)
        n_samples, p, n_hidden = 16, 12, 30
        x_sub = rng.normal(size=(n_samples, p))
        y_pm1 = np.array([1.0] * 8 + [-1.0] * 8)
        A_sub = rng.uniform(-0.3, 0.3, size=(p, n_hidden))
        b_vec = rng.uniform(0.0, 1.0, size=(n_hidden,))
        c_reg = 1.0

        batched = mefs_mod.lskelm_leave_one_out_scores(x_sub, y_pm1, A_sub, b_vec, c_reg=c_reg)

        explicit = np.zeros(p, dtype=np.float64)
        for j in range(p):
            keep = [k for k in range(p) if k != j]
            Z_j = x_sub[:, keep] @ A_sub[keep, :] + b_vec[None, :]
            H_j = 1.0 / (1.0 + np.exp(-np.clip(Z_j, -40.0, 40.0)))
            K_j = H_j @ H_j.T
            alpha_j = np.linalg.solve(K_j + (1.0 / c_reg) * np.eye(n_samples), y_pm1)
            explicit[j] = float(alpha_j @ K_j @ alpha_j)

        np.testing.assert_allclose(batched, explicit, rtol=1e-10, atol=1e-10)

    def test_synthetic_signal_recovery(self):
        rng = np.random.default_rng(2026)
        n_samples, n_features = 20, 40
        y = np.array([0] * 10 + [1] * 10, dtype=int)
        x = rng.normal(scale=1.0, size=(n_samples, n_features))
        # 前 4 个特征植入强分离信号
        signal_cols = [0, 1, 2, 3]
        for col in signal_cols:
            x[y == 1, col] += 3.5
            x[y == 0, col] -= 3.5

        _, outputs = mefs_mod.run_all_mefs_variants(
            x,
            y,
            top_k=8,
            preselect_top_n=20,
            n_hidden=50,
            n_projections=30,
            m1=10,
            m2=5,
            c_reg=1.0,
            seed=2026,
        )
        for method, out in outputs.items():
            self.assertEqual(out.local_top_indices.size, 8)
            recovered = set(signal_cols).issubset(set(out.local_top_indices.tolist()))
            self.assertTrue(recovered, f'{method} 未能在合成强信号数据上完整召回前 4 个真实信号特征')

    def test_strict_end_to_end_zero_test_leakage(self):
        """对测试折原始定量矩阵与标签施加极端污染，验证 MEFS 全部 3 变体入选基因逐位恒等。"""
        cohort = bench_prep.load_raw_discovery_cohort()
        splits = bench_prep.make_cv_splits(cohort, repeats=1, seed=bench_config.SEED)
        train_idx, test_idx = splits[0]

        base_fold = bench_prep.prepare_fold_matrices(cohort, train_idx, test_idx)

        rng = np.random.default_rng(999)
        corrupted_tpm = cohort.tpm.copy()
        corrupted_eff = cohort.effective_length.copy()
        corrupted_reads = cohort.num_reads.copy()
        corrupted_labels = cohort.labels.copy()

        corrupted_tpm[:, test_idx] = rng.uniform(0.0, 50_000.0, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_eff[:, test_idx] = rng.uniform(50.0, 8_000.0, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_reads[:, test_idx] = rng.uniform(1e5, 9e7, size=(cohort.tpm.shape[0], test_idx.size))
        corrupted_labels[test_idx] = 1 - corrupted_labels[test_idx]

        corrupted_cohort = bench_prep.RawDiscoveryCohort(
            sample_ids=cohort.sample_ids,
            gene_ids=cohort.gene_ids,
            days=cohort.days,
            labels=corrupted_labels,
            strata=cohort.strata,
            tpm=corrupted_tpm,
            effective_length=corrupted_eff,
            num_reads=corrupted_reads,
        )
        perturbed_fold = bench_prep.prepare_fold_matrices(corrupted_cohort, train_idx, test_idx)

        prep_base, out_base = mefs_mod.run_all_mefs_variants(
            base_fold.x_train,
            base_fold.y_train,
            top_k=bench_config.TOP_K,
            preselect_top_n=60,
            n_hidden=60,
            n_projections=25,
            m1=8,
            m2=3,
            seed=bench_config.SEED,
        )
        prep_pert, out_pert = mefs_mod.run_all_mefs_variants(
            perturbed_fold.x_train,
            perturbed_fold.y_train,
            top_k=bench_config.TOP_K,
            preselect_top_n=60,
            n_hidden=60,
            n_projections=25,
            m1=8,
            m2=3,
            seed=bench_config.SEED,
        )

        np.testing.assert_array_equal(prep_base.preselected_local_indices, prep_pert.preselected_local_indices)
        for method in out_base:
            np.testing.assert_array_equal(
                out_base[method].local_top_indices,
                out_pert[method].local_top_indices,
                err_msg=f'{method} 发生测试折信息泄露！',
            )

    def test_nogueira_z_test(self):
        z, p = eval_mod.nogueira_two_sample_z_test(0.36, 0.01, 0.36, 0.01)
        self.assertAlmostEqual(z, 0.0, places=10)
        self.assertAlmostEqual(p, 1.0, places=10)
        z2, p2 = eval_mod.nogueira_two_sample_z_test(0.50, 0.01, 0.30, 0.01)
        self.assertGreater(z2, 10.0)
        self.assertLess(p2, 1e-10)


if __name__ == '__main__':
    unittest.main()
