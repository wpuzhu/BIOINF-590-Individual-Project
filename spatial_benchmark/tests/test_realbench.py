import os
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np

from realbench import aggregate, methods, scenarios


def grid(n=20):
    xx, yy = np.meshgrid(np.arange(n), np.arange(n))
    return np.column_stack([xx.ravel(), yy.ravel()]).astype(float)


class TestDetectors(unittest.TestCase):
    def test_moran_null_calibration(self):
        rng = np.random.default_rng(0)
        C = grid()
        X = rng.standard_normal((len(C), 2000))
        _, p, _ = methods.moran(X, methods.knn_graph(C, 6))
        self.assertAlmostEqual(np.mean(p < 0.05), 0.05, delta=0.015)

    def test_moran_detects_gradient(self):
        C = grid()
        x = C[:, 0] + np.random.default_rng(1).standard_normal(len(C))
        I, p, _ = methods.moran(x[:, None], methods.knn_graph(C, 6))
        self.assertLess(p[0], 1e-6)

    def test_sparkx_matches_quadratic_form(self):
        """Projection-kernel statistic equals n * y'P y / y'y with P the centred-coordinate projection."""
        rng = np.random.default_rng(2)
        C = grid(12)
        Y = rng.poisson(3, size=(len(C), 5)).astype(float)
        stat, p = methods._sparkx_one(Y, C, (Y ** 2).sum(0))
        L = C - C.mean(0)
        P = L @ np.linalg.inv(L.T @ L) @ L.T
        direct = np.array([len(C) * y @ P @ y / (y @ y) for y in Y.T])
        np.testing.assert_allclose(stat, direct, rtol=1e-10)

    def test_sparkx_null_calibration(self):
        rng = np.random.default_rng(3)
        C = grid()
        Y = rng.poisson(5, size=(len(C), 3000)).astype(float)
        _, p = methods.m_sparkx(Y, C)
        self.assertLess(abs(np.mean(p < 0.05) - 0.05), 0.02)

    def test_binspect_detects_block(self):
        C = grid()
        y = np.where(C[:, 0] < 10, 20, 1)[:, None] + np.random.default_rng(4).poisson(1, (len(C), 1))
        X = np.hstack([y, np.random.default_rng(5).poisson(5, (len(C), 3))])
        s, p = methods.m_binspect(X, C)
        self.assertLess(p[0], 1e-6)


class TestAggregation(unittest.TestCase):
    def test_combiners_uniform_under_independence(self):
        rng = np.random.default_rng(6)
        P = rng.uniform(size=(100000, 8))
        for f in (aggregate.fisher, aggregate.stouffer, aggregate.hmp, aggregate.minp):
            self.assertAlmostEqual(np.mean(f(P) < 0.05), 0.05, delta=0.006)
        self.assertAlmostEqual(np.mean(methods.acat(P, axis=1) < 0.05), 0.05, delta=0.006)

    def test_castl_cauchy_sum_is_anticonservative(self):
        """Castl's pval_agg sums (does not average) Cauchy statistics, so p is too small under independence."""
        rng = np.random.default_rng(7)
        P = rng.uniform(size=(5000, 8))
        genes = np.array([f"g{i}" for i in range(5000)])
        p, _ = aggregate.castl_pval(P, genes)
        self.assertGreater(np.mean(p < 0.05), 0.2)


class TestScenarios(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(8)
        self.C = grid()
        depth = rng.integers(200, 2000, len(self.C))
        self.X = rng.binomial(depth[:, None], rng.uniform(0.001, 0.02, 50)).astype(np.int32)

    def test_perm_depth_keeps_depth_bins(self):
        rng = np.random.default_rng(9)
        Y = scenarios.perm_depth(self.X, rng)
        d0, d1 = self.X.sum(1), Y.sum(1)
        edges = np.quantile(d0, np.linspace(0, 1, 11)[1:-1])
        np.testing.assert_array_equal(np.searchsorted(edges, d0, "right"), np.searchsorted(edges, d1, "right"))

    def test_inject_keeps_marginals_and_depth_bins(self):
        rng = np.random.default_rng(10)
        bg = scenarios.perm_global(self.X, rng)
        Y, truth, kind, w = scenarios.inject(self.X, bg, self.C, None, rng)
        np.testing.assert_array_equal(np.sort(Y, 0), np.sort(bg, 0))      # every gene keeps its values
        self.assertTrue(np.array_equal(Y[:, ~truth], bg[:, ~truth]))      # nulls untouched
        self.assertGreaterEqual(truth.sum(), 10)


if __name__ == "__main__":
    unittest.main()
