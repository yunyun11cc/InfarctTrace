"""Validate the GSE57338 balanced training-size experiment."""
from importlib import import_module
import unittest

import numpy as np


SIZES = (200, 150, 100, 80, 60, 40, 20)


class SamplingTests(unittest.TestCase):
    def setUp(self):
        self.run = import_module("experiments.02_feature_selection.downsample_gse57338.run")
        self.y = np.random.default_rng(17).permutation([1] * 177 + [0] * 136)
        self.holdout, self.draws = self.run.make_splits(self.y)

    def test_holdout_and_training_samples(self):
        population = set(range(len(self.y)))
        self.assertEqual(len(self.holdout), 63)
        self.assertEqual(len(set(self.holdout)), 63)
        self.assertLess(set(self.holdout), population)
        np.testing.assert_array_equal(np.bincount(self.y[self.holdout]), [27, 36])
        self.assertEqual(len(self.draws), 20)
        for repeat, draw in enumerate(self.draws):
            self.assertEqual(set(draw), set(SIZES))
            parent = population.difference(self.holdout)
            for size in SIZES:
                with self.subTest(repeat=repeat, size=size):
                    train = draw[size]
                    self.assertEqual(len(train), size)
                    self.assertEqual(len(set(train)), size)
                    self.assertLess(set(train), parent)
                    np.testing.assert_array_equal(np.bincount(self.y[train]), [size // 2] * 2)
                    parent = set(train)

    def test_distinct_draws_and_reproducible_order(self):
        holdout, draws = self.run.make_splits(self.y.copy())
        np.testing.assert_array_equal(holdout, self.holdout)
        for size in SIZES:
            self.assertEqual(len({frozenset(draw[size]) for draw in draws}), 20)
            for first, second in zip(self.draws, draws, strict=True):
                np.testing.assert_array_equal(first[size], second[size])

    def test_matched_disjoint_pairs(self):
        tasks = list(self.run.tasks(self.y, self.holdout, self.draws))
        self.assertEqual(len(tasks), 240)
        for arm, n, i, train, test in tasks:
            self.assertEqual(len(set(train)), n)
            self.assertEqual(len(set(test)), 50)
            self.assertTrue(set(train).isdisjoint(test))
            self.assertTrue(set(self.holdout).isdisjoint(set(train) | set(test)))
            self.assertTrue(set(test).isdisjoint(self.draws[i][200]))
            np.testing.assert_array_equal(np.bincount(self.y[train]), [n // 2] * 2)
            if arm == 'disjoint':
                self.assertTrue(set(train).isdisjoint(self.draws[i][n]))
                self.assertLessEqual(n, 100)

    def test_panel_metrics(self):
        summary = import_module("experiments.02_feature_selection.downsample_gse57338.summary")
        first = list(range(8))
        other = list(range(4, 12))
        self.assertAlmostEqual(summary.jaccard(first, other), 1 / 3)
        self.assertEqual(summary.jaccard(first, first), 1)
        self.assertEqual(summary.jaccard(first, list(range(8, 16))), 0)
        with self.assertRaises(ValueError):
            summary.validate_panel([2] * 8, range(4000))
        with self.assertRaises(ValueError):
            summary.validate_panel(first, range(1, 4001))

    def test_mocked_pipeline_and_tamper_detection(self):
        import sys
        from contextlib import redirect_stdout
        from io import StringIO
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        import pandas as pd

        summary = import_module("experiments.02_feature_selection.downsample_gse57338.summary")
        run = self.run
        samples = pd.DataFrame({"case": self.y})
        genes = pd.DataFrame(np.random.default_rng(12).normal(size=(4001, 313)))

        def fake_fold(i, train, test, x, y):
            hvg = np.sort(np.argsort(-x[train].var(axis=0, ddof=1))[:4000])
            rows = [dict(Method=m, seed=66360+1009*i, Fold_ID=i, selected=hvg[i:i+8].tolist(),
                         AUROC=.6, Macro_F1=.5) for m in run.ref.fs_mod.SELECTOR_DISPATCH]
            return rows, hvg

        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()), (
            patch.object(run, "load_data", return_value=(samples, genes))
        ), patch.object(summary, "load_data", return_value=(samples, genes)), (
            patch.object(run, "fold", fake_fold)
        ):
            with patch.object(sys, "argv", ["run", "--output-dir", tmp, "--jobs", "1"]):
                run.main()
            with patch.object(sys, "argv", ["summary", tmp]):
                summary.main()
            tables = Path(tmp) / "tables"
            self.assertEqual(len(pd.read_csv(tables / "by_method.tsv", sep="\t")), 35)
            file = tables / "draws/main_200_00.json"
            file.write_text(file.read_text().replace('"seed": 66360', '"seed": 1'))
            with self.assertRaisesRegex(ValueError, "Seed"):
                next(summary.validate(tables))
