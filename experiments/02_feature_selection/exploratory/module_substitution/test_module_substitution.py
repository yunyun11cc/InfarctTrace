"""实验二单元测试：验证模块映射、稳定性指标与参考实现一致、随机模块对照与替代选择统计。"""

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

_ana = importlib.import_module(
    "experiments.02_feature_selection.exploratory.module_substitution.analysis"
)
_ref_stab = importlib.import_module(
    "archive.experiments.02_feature_selection.benchmark_4x50.stability"
)


class TestModuleSubstitution(unittest.TestCase):
    def test_stability_matches_archive_reference(self) -> None:
        rng = np.random.default_rng(123)
        Z = np.zeros((40, 25), dtype=np.float64)
        for i in range(40):
            Z[i, rng.choice(25, size=5, replace=False)] = 1.0

        j_ours = _ana.compute_pairwise_jaccard(Z)
        j_ref = _ref_stab.compute_pairwise_jaccard(Z)
        np.testing.assert_allclose(j_ours, j_ref, atol=1e-12)

        n_ours = _ana.compute_nogueira_stability(Z)
        n_ref = _ref_stab.compute_nogueira_stability(Z)
        self.assertAlmostEqual(n_ours["nogueira_phi"], n_ref["nogueira_phi"], places=12)
        self.assertAlmostEqual(n_ours["nogueira_se"], n_ref["nogueira_se"], places=12)

        # 验证可变 k_m 下也可正常计算
        Z_var = Z.copy()
        Z_var[0, np.flatnonzero(Z_var[0])[0]] = 0.0
        n_var = _ana.compute_nogueira_stability(Z_var)
        n_var_ref = _ref_stab.compute_nogueira_stability(Z_var)
        self.assertAlmostEqual(n_var["nogueira_phi"], n_var_ref["nogueira_phi"], places=12)

    def test_mapping_preserves_variable_module_count(self) -> None:
        # 4 个基因属于模块 0, 0, 1, 2
        g2m = np.array([0, 0, 1, 2], dtype=np.int32)
        sel = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
        Zm, Cm = _ana.map_genes_to_module_matrix(sel, g2m, n_modules=3)
        np.testing.assert_array_equal(Cm, np.array([[2, 1, 0], [1, 1, 1]]))
        np.testing.assert_array_equal(Zm, np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 1.0]]))
        # 不补齐到 K=3：第 0 折真实仅覆盖 2 个模块
        self.assertEqual(int(Zm[0].sum()), 2)
        self.assertEqual(int(Zm[1].sum()), 3)
        np.testing.assert_array_equal(Cm.sum(axis=1), np.array([3, 3]))

    def test_planted_substitution_detected_and_beats_random(self) -> None:
        # 20 个基因，10 个等规模模块（每模块 2 个基因）
        p = 20
        n_mods = 10
        g2m = np.repeat(np.arange(n_mods, dtype=np.int32), 2)
        m_folds = 100
        # 模块 0 (基因 0, 1) 每折恰好交替选中其一，其余 1 个名额随机选自基因 2..19
        sel = np.empty((m_folds, 2), dtype=np.int32)
        rng = np.random.default_rng(7)
        for i in range(m_folds):
            sel[i, 0] = 0 if i % 2 == 0 else 1
            sel[i, 1] = rng.integers(2, p)

        Zg = _ana.build_binary_gene_matrix(sel, p)
        Zm, Cm = _ana.map_genes_to_module_matrix(sel, g2m, n_mods)
        gene_df = pd.DataFrame(
            {
                "gene_id": [f"G{i:02d}" for i in range(p)],
                "gene_symbol": [f"S{i:02d}" for i in range(p)],
                "display_label": [f"S{i:02d}" for i in range(p)],
            }
        )
        mod_summary = pd.DataFrame(
            {
                "module_id": [f"M{i+1:04d}" for i in range(n_mods)],
                "module_idx": np.arange(n_mods, dtype=int),
                "module_size": np.full(n_mods, 2, dtype=int),
                "is_singleton": np.zeros(n_mods, dtype=bool),
                "mean_abs_corr": np.full(n_mods, 0.9),
                "min_abs_corr": np.full(n_mods, 0.9),
            }
        )
        corr = np.eye(p)
        corr[0, 1] = corr[1, 0] = 0.92

        mod_freq, pairs, cosel = _ana.analyze_substitution_and_coselection(
            "SYNTH", Zg, Zm, Cm, gene_df, mod_summary, g2m, corr
        )
        m0 = mod_freq.loc[mod_freq["module_id"].eq("M0001")].iloc[0]
        self.assertAlmostEqual(m0["mod_selection_freq"], 1.0)
        self.assertAlmostEqual(m0["max_gene_freq"], 0.5)
        self.assertAlmostEqual(m0["delta_P"], 0.5)
        self.assertTrue(bool(m0["meets_strict_4_5_filter"]))

        p0 = pairs.loc[pairs["module_id"].eq("M0001")].iloc[0]
        self.assertEqual(int(p0["n_A_only"]), 50)
        self.assertEqual(int(p0["n_B_only"]), 50)
        self.assertEqual(int(p0["n_both"]), 0)
        self.assertAlmostEqual(p0["cond_exactly_one_ratio"], 1.0)
        self.assertAlmostEqual(p0["selection_phi_corr"], -1.0, places=6)

        ms = _ana.compute_stability_metrics(Zm)
        rb = _ana.run_random_module_baseline(
            sel, g2m, n_mods,
            real_jaccard=ms["jaccard_mean"],
            real_nogueira=ms["nogueira_phi"],
            n_perms=200,
            seed=42,
        )
        self.assertGreater(rb["jaccard"]["diff_real_minus_rand"], 0.1)
        self.assertLess(rb["jaccard"]["perm_p_one_sided"], 0.05)

        # 纯随机选择下真实模块不应显著超过随机模块
        rand_sel = np.array([rng.choice(p, size=2, replace=False) for _ in range(m_folds)], dtype=np.int32)
        Zm_r, _ = _ana.map_genes_to_module_matrix(rand_sel, g2m, n_mods)
        ms_r = _ana.compute_stability_metrics(Zm_r)
        rb_r = _ana.run_random_module_baseline(
            rand_sel, g2m, n_mods,
            real_jaccard=ms_r["jaccard_mean"],
            real_nogueira=ms_r["nogueira_phi"],
            n_perms=200,
            seed=42,
        )
        self.assertAlmostEqual(rb_r["jaccard"]["diff_real_minus_rand"], 0.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
