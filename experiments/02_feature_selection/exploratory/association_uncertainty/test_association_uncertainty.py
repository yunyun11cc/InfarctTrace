"""单元测试：核验双遍流式统计、零方差处理、公式(5-2)与分层重采样一致性。"""

from __future__ import annotations

import importlib
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# 包路径含数字目录名，使用 importlib 导入
_compute = importlib.import_module(
    "experiments.02_feature_selection.exploratory.association_uncertainty.compute"
)


class TestAssociationUncertainty(unittest.TestCase):
    def setUp(self) -> None:
        rng = np.random.default_rng(123)
        self.p = 12
        self.n = 22
        self.X = rng.normal(size=(self.p, self.n))
        # 构造强正相关与强负相关基因对
        self.X[1] = 0.9 * self.X[0] + 0.1 * rng.normal(size=self.n)
        self.X[2] = -0.85 * self.X[0] + 0.15 * rng.normal(size=self.n)
        self.days = np.array([0] * 4 + [1] * 4 + [3] * 2 + [7] * 4 + [14] * 4 + [28] * 4)
        self.sample_df = pd.DataFrame(
            {
                "GSM编号": [f"GSM{i}" for i in range(self.n)],
                "day": self.days,
                "window": ["active" if d in (3, 7, 14) else "inactive" for d in self.days],
            }
        )
        self.gene_df = pd.DataFrame(
            {
                "gene_id": [f"ENSMUSG{i:04d}" for i in range(self.p)],
                "display_label": [f"Gene{i}" for i in range(self.p)],
                "full22_vst_var": self.X.var(axis=1, ddof=1),
                "var_rank_full22": np.arange(1, self.p + 1),
                "is_top50_var": np.ones(self.p, dtype=bool),
            }
        )

    def test_stratified_resamples_deterministic_and_valid(self) -> None:
        idx1, comp1, _ = _compute.generate_stratified_resamples(self.sample_df, n_resamples=20, seed=42)
        idx2, comp2, _ = _compute.generate_stratified_resamples(self.sample_df, n_resamples=20, seed=42)
        for a, b in zip(idx1, idx2):
            np.testing.assert_array_equal(a, b)
            self.assertEqual(len(a), 11)
            self.assertEqual(len(set(a)), 11)
        self.assertTrue((comp1["n_active"] == 5).all())
        self.assertTrue((comp1["n_inactive"] == 6).all())
        pd.testing.assert_frame_equal(comp1, comp2)

    def test_streaming_matches_bruteforce_reference(self) -> None:
        idx_list, comp_df, _ = _compute.generate_stratified_resamples(self.sample_df, n_resamples=25, seed=7)
        alphas = (0.0, 0.5, 1.0, 1.5, 2.0)
        is_act = self.sample_df["window"].to_numpy() == "active"

        res = _compute.run_association_uncertainty(
            X=self.X,
            gene_df=self.gene_df,
            is_active_mask=is_act,
            resample_indices=idx_list,
            alphas=alphas,
            residualize=False,
            label="test_raw",
            verbose=False,
        )

        # 暴力三维矩阵参考实现
        iu, ju = np.triu_indices(self.p, k=1)
        full_r_ref = np.corrcoef(self.X)[iu, ju]
        stack = np.array([np.corrcoef(self.X[:, idx])[iu, ju] for idx in idx_list])
        mean_r_ref = np.mean(stack, axis=0)
        mean_abs_r_ref = np.mean(np.abs(stack), axis=0)
        sd_r_ref = np.std(stack, axis=0, ddof=1)
        flip_ref = np.mean((stack * np.sign(full_r_ref)[None, :]) < 0.0, axis=0)
        ret07_ref = np.mean(np.abs(stack) >= 0.7, axis=0)

        np.testing.assert_allclose(res["full_r"], full_r_ref, atol=1e-12)
        np.testing.assert_allclose(res["mean_r"], mean_r_ref, atol=1e-12)
        np.testing.assert_allclose(res["mean_abs_r"], mean_abs_r_ref, atol=1e-12)
        np.testing.assert_allclose(res["sd_r"], sd_r_ref, atol=1e-12)
        np.testing.assert_allclose(res["sign_flip_rate"], flip_ref, atol=1e-12)
        np.testing.assert_allclose(res["strong_ret_07"], ret07_ref, atol=1e-12)

        for a in alphas:
            w_ref = np.mean(np.maximum(0.0, np.abs(stack) - a * sd_r_ref[None, :]), axis=0)
            np.testing.assert_allclose(res["mean_W"][a], w_ref, atol=1e-12)

        checks = _compute.verify_results(res, self.sample_df, comp_df)
        self.assertTrue(checks["all_passed"], msg=f"Verification failed: {checks}")
        self.assertLess(checks["alpha0_recovery_max_abs_diff"], 1e-12)

    def test_zero_variance_gene_not_imputed_to_zero(self) -> None:
        X = self.X.copy()
        idx_list, _, _ = _compute.generate_stratified_resamples(self.sample_df, n_resamples=10, seed=9)
        # 强制第 0 个基因在第 0 次重采样中为常数
        X[0, idx_list[0]] = 5.0
        # 其余样本赋予非零变异
        R0, zv0 = _compute.pearson_corr_matrix(X[:, idx_list[0]])
        self.assertIn(0, zv0)
        self.assertTrue(np.all(np.isnan(R0[0, :])))
        self.assertTrue(np.all(np.isnan(R0[:, 0])))

        is_act = self.sample_df["window"].to_numpy() == "active"
        res = _compute.run_association_uncertainty(
            X=X,
            gene_df=self.gene_df,
            is_active_mask=is_act,
            resample_indices=idx_list,
            alphas=(0.0, 1.0),
            residualize=False,
            label="test_zv",
            verbose=False,
        )
        iu, ju = np.triu_indices(self.p, k=1)
        touches_g0 = (iu == 0) | (ju == 0)
        self.assertTrue(np.all(res["valid_count"][touches_g0] == 9))
        self.assertTrue(np.all(res["valid_count"][~touches_g0] == 10))
        self.assertTrue(np.all(res["cnt_W"][1.0][touches_g0] == 9))

    def test_residualize_by_window_zeroes_stratum_means(self) -> None:
        is_act = self.sample_df["window"].to_numpy() == "active"
        X_copy = self.X.copy()
        X_res = _compute.residualize_by_window(self.X, is_act)
        # 不修改原数组
        np.testing.assert_array_equal(self.X, X_copy)
        # 活跃与非活跃两组行均值严格为 0
        np.testing.assert_allclose(X_res[:, is_act].mean(axis=1), 0.0, atol=1e-12)
        np.testing.assert_allclose(X_res[:, ~is_act].mean(axis=1), 0.0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
