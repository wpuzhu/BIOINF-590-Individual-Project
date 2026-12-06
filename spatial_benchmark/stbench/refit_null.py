"""P-values for Refit Moran that are fine enough for BH and still calibrated,
plus a Hotspot-style analytic baseline.

Refit Moran (multiscale_svg.calibrated_moran) fits E[X_ig] = e_i p_g with
negative-binomial dispersions estimated separately in shallow and deep spots,
scores Moran's I on Pearson residuals, and compares each gene with B draws from
its own fitted model, refitted and rescored. With B = 199 the smallest p-value
is 0.005, which blocks Benjamini-Hochberg in panels of hundreds of genes.

Pooling standardised draws across genes removes the floor but was slightly
liberal in December's experiment (8-23 % of all-null tissues had a BH call at
nominal 10 %). The two-stage null keeps the pooled p-values only as a screen:

  stage 1  pooled stratified-z p-values from the B draws (cheap, fine-grained)
  stage 2  every gene whose stage-1 p is below `screen` gets R fresh draws from
           its own fitted model; its final p-value is the exact parametric-
           bootstrap value (1 + #draws >= observed) / (1 + R). Genes above the
           screen keep their stage-1 value (they are not BH candidates anyway).

Each gene's model is fitted to that gene alone, so stage 2 refits only the
screened genes and its cost grows with the number of candidates, not the panel.

hotspot_style follows the depth-adjusted negative-binomial ("danb") null of
Hotspot (DeTomaso & Yosef 2021): standardise counts under the null model and
compare H = sum_ij w_ij x_i x_j with its analytic null variance. It is our
re-implementation for benchmarking, not the hotspotsc package.
"""
import numpy as np
from scipy import stats

from .methods import knn_weights


def _graph(coords, k=6):
    return knn_weights(coords, k).tocsr()


class RefitMoran:
    """Fitted Refit Moran model for one tissue; draws null scores for any gene subset."""

    def __init__(self, counts, exposure, coords, k=6):
        self.X = np.asarray(counts, float)
        self.e = np.asarray(exposure, float)
        self.W = _graph(coords, k)
        self.shallow = self.e <= np.median(self.e)
        self.mean, self.disp, res = self._fit(self.X)
        self.observed = self._score(res)

    def _fit(self, values):
        tot = self.e.sum()
        mean = self.e[:, None] * (values.sum(0) / tot)
        err = values - mean
        disp = np.empty_like(mean)
        for g in (self.shallow, ~self.shallow):
            if not g.any():
                continue
            disp[g] = np.maximum(1e-6, (err[g] ** 2 - mean[g]).sum(0) / np.maximum((mean[g] ** 2).sum(0), 1e-12))
        return mean, disp, err / np.sqrt(np.maximum(mean + disp * mean ** 2, 1e-12))

    def _score(self, r):
        return (r * (self.W @ r)).sum(0) / np.maximum((r ** 2).sum(0), 1e-12)

    def draws(self, rng, B, genes=None):
        """B x len(genes) null scores: simulate from the fitted NB, refit, rescore."""
        genes = np.arange(self.X.shape[1]) if genes is None else np.asarray(genes)
        mean, disp = self.mean[:, genes], self.disp[:, genes]
        size = 1 / disp
        prob = size / (size + mean)
        out = np.empty((B, len(genes)))
        for b in range(B):
            out[b] = self._score(self._fit(rng.negative_binomial(size, prob))[2])
        return out


def per_gene_p(obs, null):
    return (1 + (null >= obs).sum(0)) / (1 + len(null))


def stratified_p(obs, null, expr, bins=5):
    mu, sd = null.mean(0), np.maximum(null.std(0, ddof=1), 1e-12)
    z, zn = (obs - mu) / sd, (null - mu) / sd
    q = np.searchsorted(np.quantile(expr, np.linspace(0, 1, bins + 1)[1:-1]), expr)
    p = np.empty_like(z)
    for k in np.unique(q):
        s = q == k
        pool = np.sort(zn[:, s].ravel())
        p[s] = (1 + len(pool) - np.searchsorted(pool, z[s], side="left")) / (1 + len(pool))
    return p


def two_stage_p(model, rng, B=199, R=1999, screen=0.01, null=None):
    """Stage-1 stratified pooled p-values; exact refit-bootstrap p for screened genes."""
    null = model.draws(rng, B) if null is None else null
    p1 = stratified_p(model.observed, null, model.X.mean(0))
    cand = np.flatnonzero(p1 <= screen)
    p = p1.copy()
    if len(cand):
        extra = model.draws(rng, R, cand)
        p[cand] = per_gene_p(model.observed[cand], extra)
    return p, p1, cand


def hotspot_style(counts, exposure, coords, k=6):
    """Z and one-sided p for H = sum_ij w_ij x_i x_j with x standardised under a
    depth-adjusted NB null (gene-wise dispersion by moments)."""
    X = np.asarray(counts, float); e = np.asarray(exposure, float)
    W = _graph(coords, k)
    W = ((W + W.T) / 2).tocsr(); W.setdiag(0); W.eliminate_zeros()
    mu = e[:, None] * (X.sum(0) / e.sum())
    phi = np.maximum(1e-6, ((X - mu) ** 2 - mu).sum(0) / np.maximum((mu ** 2).sum(0), 1e-12))
    x = (X - mu) / np.sqrt(mu + phi * mu ** 2)
    H = (x * (W @ x)).sum(0)
    var = 2 * W.multiply(W).sum()          # independent unit-variance x under the null
    z = H / np.sqrt(var)
    return z, stats.norm.sf(z)
