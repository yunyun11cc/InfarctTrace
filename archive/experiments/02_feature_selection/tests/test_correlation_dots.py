"""核对相关性点阵的数值、显著性与缺失值。"""

from importlib import import_module
import unittest

import matplotlib.pyplot as plt
import numpy as np

style = import_module('archive.experiments.02_feature_selection.common.plot_style')


class CorrelationDotsTest(unittest.TestCase):
    def test_draws_signed_values_and_stars_below_points(self):
        rho = np.array([[-0.84, 0.31], [0.0, np.nan]])
        levels = np.array([[0.009, 0.01], [0.05, np.nan]])
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        dots = style.draw_correlation_dots(ax, ['A', 'B'], ['X', 'Y'], rho, levels, 1)
        np.testing.assert_array_equal(dots.get_offsets(), [[0, 0], [1, 0], [0, 1]])
        np.testing.assert_array_equal(dots.get_array(), [-0.84, 0.31, 0.0])
        self.assertTrue(np.all(np.diff(dots.get_sizes()) < 0))
        self.assertEqual(
            [text.get_text() for text in ax.texts[:4]], ['−0.84**', '0.31*', '0.00', '不可估计']
        )
        self.assertTrue(all(text.get_position()[1] < 0 for text in ax.texts[:3]))
