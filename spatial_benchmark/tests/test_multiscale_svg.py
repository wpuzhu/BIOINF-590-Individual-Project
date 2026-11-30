import unittest

import numpy as np

from stbench.multiscale_svg import calibrated_moran, depth_residuals, multiscale_svg


class TestOverallSVG(unittest.TestCase):
    def setUp(self):
        self.coords = np.indices((10, 10)).reshape(2, -1).T
        self.exposure = np.repeat([1., 3.], 50)
        signal = self.exposure * np.repeat([4, 24], 50)
        self.counts = np.column_stack([2 * self.exposure, signal, np.zeros(100)])

    def test_depth_residuals_remove_constant_relative_abundance(self):
        residuals = depth_residuals(self.counts, self.exposure)
        np.testing.assert_array_equal(residuals[:, [0, 2]], 0)
        np.testing.assert_allclose(residuals, depth_residuals(self.counts, 10 * self.exposure))
        self.assertGreater(residuals[50:, 1].mean(), residuals[:50, 1].mean())

    def test_multiscale_constant_gene_has_neutral_tail(self):
        routes, score, p = multiscale_svg(depth_residuals(self.counts, self.exposure),
                                         self.coords, np.random.default_rng(1),
                                         pilot_draws=8, null_draws=19)
        self.assertEqual(routes.shape, (4, 3))
        self.assertTrue(np.isfinite(score).all())
        self.assertEqual(p[2], 1.)

    def test_parametric_moran_ranks_a_layer_and_keeps_zero_gene_neutral(self):
        score, p = calibrated_moran(self.counts, self.exposure, self.coords,
                                    np.random.default_rng(2), null_draws=19)
        self.assertGreater(score[1], score[0])
        self.assertEqual(p[1], .05)
        self.assertEqual(p[2], 1.)

    def test_focal_scan_uses_the_same_broad_score(self):
        score, _ = calibrated_moran(self.counts, self.exposure, self.coords,
                                   np.random.default_rng(2), null_draws=19)
        broad, joint = calibrated_moran(self.counts, self.exposure, self.coords,
                                       np.random.default_rng(2), null_draws=19, focal=True)
        np.testing.assert_array_equal(score, broad[0])
        self.assertTrue(np.isfinite(joint[0]).all())
        self.assertEqual(joint[1][2], 1.)
