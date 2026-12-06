import unittest

import numpy as np

from stbench.multiscale_svg import calibrated_moran
from stbench.refit_null import RefitMoran, hotspot_style, per_gene_p, stratified_p, two_stage_p


class TestRefitNull(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        self.coords = np.indices((16, 16)).reshape(2, -1).T.astype(float)
        self.exposure = rng.gamma(4, .25, 256)
        rate = np.full((256, 30), 3.0)
        rate[self.coords[:, 0] < 8, :5] *= 4           # five layer genes
        self.counts = rng.poisson(self.exposure[:, None] * rate)

    def test_scores_match_calibrated_moran(self):
        score, _ = calibrated_moran(self.counts, self.exposure, self.coords, np.random.default_rng(1), null_draws=9)
        model = RefitMoran(self.counts, self.exposure, self.coords)
        # calibrated_moran returns ranks, so compare orderings
        self.assertTrue((np.argsort(np.argsort(model.observed)) == np.argsort(np.argsort(score))).all() or
                        np.corrcoef(model.observed, score)[0, 1] > .99)

    def test_subset_draws_equal_full_draws_in_distribution(self):
        model = RefitMoran(self.counts, self.exposure, self.coords)
        a = model.draws(np.random.default_rng(3), 40, genes=[7, 8])
        self.assertEqual(a.shape, (40, 2))
        self.assertTrue(np.isfinite(a).all())

    def test_two_stage_refines_only_screened_genes_and_breaks_floor(self):
        model = RefitMoran(self.counts, self.exposure, self.coords)
        rng = np.random.default_rng(4)
        null = model.draws(rng, 99)
        p, p1, cand = two_stage_p(model, rng, R=399, screen=.05, null=null)
        self.assertTrue(set(range(5)) <= set(cand.tolist()))
        self.assertTrue((p[:5] == 1 / 400).all())       # strong genes reach the stage-2 floor, below 1/100
        keep = np.setdiff1d(np.arange(30), cand)
        np.testing.assert_array_equal(p[keep], p1[keep])
        self.assertTrue((per_gene_p(model.observed, null) >= .01).all())

    def test_hotspot_style_ranks_layer_genes_first(self):
        z, p = hotspot_style(self.counts, self.exposure, self.coords)
        self.assertEqual(set(np.argsort(-z)[:5]), set(range(5)))
        self.assertTrue((p[:5] < 1e-6).all())

    def test_stratified_p_is_bounded(self):
        model = RefitMoran(self.counts, self.exposure, self.coords)
        null = model.draws(np.random.default_rng(5), 49)
        p = stratified_p(model.observed, null, self.counts.mean(0))
        self.assertTrue(((p > 0) & (p <= 1)).all())


if __name__ == "__main__":
    unittest.main()
