from importlib import import_module
import unittest
import numpy as np


class ScreenTest(unittest.TestCase):
    def test_fold_only(self):
        m = import_module("experiments.02_feature_selection.downsample_gse57338.screen")
        x = np.random.default_rng(0).normal(size=(44, 180))
        y = np.arange(44) % 2
        x[y == 1, :5] += 4
        x[:, -1] *= 100
        pools = m.screen(x[:40], y[:40])
        self.assertEqual(len(pools['HVG50']), 50)
        self.assertIn(179, pools['HVG50'])
        self.assertEqual(len(pools['DE50']), 50)
        self.assertTrue(set(range(5)).issubset(pools['DE50']))
        self.assertTrue(set(range(5)).issubset(pools['strict']))
        self.assertIsNone(m.evaluate(pools['strict'][:5], 0, np.arange(40), np.arange(40,44), x, y))
