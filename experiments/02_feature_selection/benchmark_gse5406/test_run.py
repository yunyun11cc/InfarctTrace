"""GSE5406 input and historical split protocol checks."""
from importlib import import_module
import unittest

import numpy as np
from sklearn.model_selection import RepeatedStratifiedKFold


class BenchmarkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.run_module = import_module("experiments.02_feature_selection.benchmark_gse5406.run")
        cls.x, cls.y, cls.genes, cls.gsms = cls.run_module.load_data()

    def test_matrix_and_labels(self):
        self.assertEqual(self.x.shape, (210, len(self.genes)))
        self.assertGreaterEqual(len(self.genes), 4000)
        self.assertEqual(len(set(self.genes)), len(self.genes))
        self.assertEqual(len(self.gsms), 210)
        self.assertEqual(len(set(self.gsms)), 210)
        self.assertTrue(np.isfinite(self.x).all())
        self.assertEqual(self.y.shape, (210,))
        np.testing.assert_array_equal(np.unique(self.y, return_counts=True), [[0, 1], [16, 194]])

    def test_sample_alignment_and_probe_aggregation(self):
        # GPL96 maps both 201746_at and 211300_s_at to TP53.
        gene = list(self.genes).index("TP53")
        case = list(self.gsms).index("GSM123518")
        donor = list(self.gsms).index("GSM123727")
        np.testing.assert_array_equal(self.y[[case, donor]], [1, 0])
        np.testing.assert_allclose(
            self.x[[case, donor], gene],
            [(5.343514084 + 4.598848371) / 2, (5.352937277 + 4.614166878) / 2],
            atol=1e-6,
        )

    def test_repeated_stratified_splits(self):
        folds = list(self.run_module.splits(self.y))
        self.assertEqual(len(folds), 50)
        reference = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=66360)
        for i, ((tr, te), (expected_tr, expected_te)) in enumerate(
            zip(folds, reference.split(self.x, self.y), strict=True)
        ):
            with self.subTest(fold=i):
                np.testing.assert_array_equal(tr, expected_tr)
                np.testing.assert_array_equal(te, expected_te)
                self.assertEqual(np.intersect1d(tr, te).size, 0)
                self.assertIn(np.count_nonzero(self.y[te] == 0), (3, 4))

    def test_export_and_independent_audit(self):
        """Exercise all 50 folds with a cheap stand-in for expensive selectors."""
        from contextlib import redirect_stdout
        from io import StringIO
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        from unittest.mock import patch
        import sys

        mod = self.run_module
        audit = import_module("experiments.02_feature_selection.benchmark_gse5406.verify")

        def select(a, labels, b, seed):
            self.assertEqual(a.shape, (168, 4000))
            self.assertEqual(b.shape, (42, 4000))
            self.assertEqual(len(labels), 168)
            np.testing.assert_allclose(a.mean(axis=0), 0, atol=1e-10)
            return SimpleNamespace(local_top_indices=np.arange(8))

        selectors = dict.fromkeys(mod.ref.fs_mod.SELECTOR_DISPATCH, select)
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()), (
            patch.object(mod.ref.fs_mod, "SELECTOR_DISPATCH", selectors)
        ), patch.object(mod, "Parallel", return_value=mod.Parallel(n_jobs=1)):
            with patch.object(sys, "argv", ["run", "--output-dir", tmp]):
                mod.main()
                with self.assertRaises(FileExistsError):
                    mod.main()
            with patch.object(sys, "argv", ["verify", tmp]):
                audit.main()
                file = Path(tmp) / "tables/fold_00.json"
                file.write_text(file.read_text().replace('"seed": 66360', '"seed": 0'))
                with self.assertRaisesRegex(ValueError, "seed"):
                    audit.main()
