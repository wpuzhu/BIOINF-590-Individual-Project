"""SVG detectors run on one section.

Every detector takes raw counts (spots x genes), coordinates and returns a
DataFrame with columns gene, score (higher = more spatially variable) and
pvalue (NaN when the method gives none). Official packages are used where they
install from PyPI (Hotspot, SpatialDE, Spanve, SpaGFT). SPARK-X and BinSpect
are ports of the authors' R code; see docs/real-benchmark.md for differences.
"""
from __future__ import annotations

import time
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from sklearn.neighbors import NearestNeighbors


# Compatibility shims for packages written against older NumPy/pandas/SciPy.
# They restore removed aliases only; no method logic is changed.
if not hasattr(np, "int0"):
    np.int0 = np.intp                      # used by Spanve 0.1.x
if not hasattr(pd.Series, "ravel"):
    pd.Series.ravel = lambda self, *a, **k: np.asarray(self).ravel(*a, **k)   # used by SpatialDE 1.1.3
import os as _os
_os.environ.setdefault("TQDM_DISABLE", "1")


# ----------------------------------------------------------------- helpers
def knn_graph(coords, k=6, row_normalise=True):
    """Symmetrised k-nearest-neighbour adjacency, optionally row-normalised."""
    nn = NearestNeighbors(n_neighbors=min(k + 1, len(coords))).fit(coords)
    idx = nn.kneighbors(coords, return_distance=False)[:, 1:]
    n = len(coords)
    A = sp.csr_matrix((np.ones(idx.size), (np.repeat(np.arange(n), idx.shape[1]), idx.ravel())), shape=(n, n))
    A = ((A + A.T) > 0).astype(float)
    if row_normalise:
        A = sp.diags(1 / np.asarray(A.sum(1)).ravel()) @ A
    return A.tocsr()


def lognorm(counts, target=1e4):
    tot = counts.sum(1, keepdims=True).astype(float)
    return np.log1p(counts / np.maximum(tot, 1) * target)


def pearson_residuals(counts, dispersion="moment"):
    """Exposure-offset NB residuals: mu = total_i * p_g, one dispersion per gene."""
    y = counts.astype(float)
    tot = y.sum(1)
    mu = tot[:, None] * (y.sum(0) / tot.sum())
    err = y - mu
    phi = np.maximum(1e-6, ((err ** 2 - mu).sum(0)) / np.maximum((mu ** 2).sum(0), 1e-12))
    return err / np.sqrt(np.maximum(mu + phi * mu ** 2, 1e-12)), mu, phi


def _weights_stats(W):
    W = W.tocsr()
    n = W.shape[0]
    S0 = W.sum()
    Ws = W + W.T
    S1 = 0.5 * Ws.multiply(Ws).sum()
    S2 = float(((np.asarray(W.sum(1)).ravel() + np.asarray(W.sum(0)).ravel()) ** 2).sum())
    return n, S0, S1, S2


def moran(X, W, one_sided=True):
    """Moran's I per column with the randomisation-assumption normal p-value."""
    n, S0, S1, S2 = _weights_stats(W)
    z = X - X.mean(0)
    m2 = (z ** 2).sum(0)
    good = m2 > 0
    I = np.zeros(X.shape[1])
    I[good] = (n / S0) * (z[:, good] * (W @ z[:, good])).sum(0) / m2[good]
    b2 = np.where(good, n * (z ** 4).sum(0) / np.maximum(m2, 1e-300) ** 2, 3.0)
    EI = -1 / (n - 1)
    num = n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 ** 2) - b2 * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 ** 2)
    var = np.maximum(num / ((n - 1) * (n - 2) * (n - 3) * S0 ** 2) - EI ** 2, 1e-30)
    zs = (I - EI) / np.sqrt(var)
    p = stats.norm.sf(zs) if one_sided else 2 * stats.norm.sf(np.abs(zs))
    p[~good] = 1.0
    return I, p, zs


def geary(X, W):
    n, S0, S1, S2 = _weights_stats(W)
    z = X - X.mean(0)
    m2 = (z ** 2).sum(0)
    good = m2 > 0
    Wc = W.tocoo()
    C = np.ones(X.shape[1])
    d = X[Wc.row][:, good] - X[Wc.col][:, good]
    C[good] = (n - 1) * (Wc.data[:, None] * d ** 2).sum(0) / (2 * S0 * m2[good])
    b2 = np.where(good, n * (z ** 4).sum(0) / np.maximum(m2, 1e-300) ** 2, 3.0)
    var = ((n - 1) * S1 * (n * n - 3 * n + 3 - (n - 1) * b2)
           - 0.25 * (n - 1) * S2 * (n * n + 3 * n - 6 - (n * n - n + 2) * b2)
           + S0 ** 2 * (n * n - 3 - (n - 1) ** 2 * b2)) / (n * (n - 2) * (n - 3) * S0 ** 2)
    zs = (1 - C) / np.sqrt(np.maximum(var, 1e-30))
    p = stats.norm.sf(zs)
    p[~good] = 1.0
    return 1 - C, p


# ----------------------------------------------------------------- detectors
def m_hvg(counts, coords, **kw):
    """Non-spatial control: variance of log-normalised expression relative to its mean trend."""
    x = lognorm(counts)
    m, v = x.mean(0), x.var(0)
    from statsmodels.nonparametric.smoothers_lowess import lowess
    fit = lowess(v, m, frac=0.3, return_sorted=False)
    return np.asarray(v - fit), np.full(counts.shape[1], np.nan)


def m_moran_log(counts, coords, k=6, **kw):
    I, p, _ = moran(lognorm(counts), knn_graph(coords, k))
    return I, p


def m_moran_raw(counts, coords, k=6, **kw):
    """Moran's I on raw counts: no depth adjustment (sensitivity arm)."""
    I, p, _ = moran(counts.astype(float), knn_graph(coords, k))
    return I, p


def m_geary_log(counts, coords, k=6, **kw):
    return geary(lognorm(counts), knn_graph(coords, k))


def m_resid_moran(counts, coords, k=6, **kw):
    """Moran's I on exposure-offset NB Pearson residuals (one dispersion, fixed fit), randomisation p."""
    r, _, _ = pearson_residuals(counts)
    I, p, _ = moran(r, knn_graph(coords, k))
    return I, p


def m_refit_moran(counts, coords, k=6, B=199, seed=0, **kw):
    """Residual Moran with a parametric-bootstrap null that refits mean and dispersion each draw."""
    rng = np.random.default_rng(seed)
    W = knn_graph(coords, k)
    y = counts.astype(float)
    r, mu, phi = pearson_residuals(y)

    def score(res):
        return (res * (W @ res)).sum(0) / np.maximum((res ** 2).sum(0), 1e-12)

    obs = score(r)
    size = 1 / phi
    prob = size / (size + mu)
    exceed = np.zeros(y.shape[1])
    for _ in range(B):
        draw = rng.negative_binomial(np.broadcast_to(size, mu.shape), prob)
        exceed += score(pearson_residuals(draw)[0]) >= obs
    return obs, (1 + exceed) / (1 + B)


def _sparkx_one(Y, loc, ysum2, Xcov=None):
    """One SPARK-X kernel. With two coordinate columns the mixture weights are
    lambda_G * eig(I_2), so the Davies p-value is exactly chi2(2) of stat/lambda_G."""
    n = Y.shape[0]
    if Xcov is None:
        L = loc - loc.mean(0)
        lam = 1 - n * Y.mean(0) ** 2 / ysum2
    else:
        P = Xcov @ np.linalg.solve(Xcov.T @ Xcov, Xcov.T @ loc)
        L = loc - P
        GtX = Y.T @ Xcov
        adj = np.einsum("gi,ij,gj->g", GtX, np.linalg.inv(Xcov.T @ Xcov), GtX)
        lam = (ysum2 - adj) / ysum2
    inv = np.linalg.inv(L.T @ L)
    EHL = Y.T @ L
    stat = np.einsum("gi,ij,gj->g", EHL, inv, EHL) * n / ysum2
    p = stats.chi2.sf(stat / np.maximum(lam, 1e-12), df=L.shape[1])
    return stat, p


def _transloc(loc, lker, kind):
    c = loc - loc.mean(0)
    out = np.empty_like(c)
    for j in range(c.shape[1]):
        l = np.quantile(np.abs(c[:, j]), np.arange(0.2, 1.01, 0.2))[lker - 1]
        out[:, j] = np.exp(-c[:, j] ** 2 / (2 * l ** 2)) if kind == "gaussian" else np.cos(2 * np.pi * c[:, j] / l)
    return out


def acat(P, axis=1, weights=None):
    """Aggregated Cauchy association test (Liu & Xie 2020), as in SPARK-X's ACAT."""
    P = np.clip(np.asarray(P, float), 1e-300, 1 - 1e-16)
    w = np.full(P.shape[axis], 1 / P.shape[axis]) if weights is None else np.asarray(weights) / np.sum(weights)
    small = P < 1e-16
    t = np.where(small, 1 / (P * np.pi), np.tan((0.5 - P) * np.pi))
    T = np.tensordot(t, w, axes=([axis], [0]))
    return np.where(T > 1e15, 1 / (T * np.pi), stats.cauchy.sf(T))


def m_sparkx(counts, coords, covariate=None, **kw):
    """SPARK-X 'mixture' option: projection + 5 Gaussian + 5 cosine kernels, ACAT-combined."""
    Y = counts.astype(float)
    keep = Y.sum(1) > 0
    Y, loc = Y[keep], coords[keep].astype(float)
    ysum2 = np.maximum((Y ** 2).sum(0), 1e-12)
    Xcov = None
    if covariate == "log_total":
        Xcov = np.column_stack([np.ones(len(Y)), np.log(Y.sum(1))])
    locs = [loc] + [_transloc(loc, i, "gaussian") for i in range(1, 6)] + [_transloc(loc, i, "cosine") for i in range(1, 6)]
    stats_, ps = zip(*[_sparkx_one(Y, L, ysum2, Xcov) for L in locs])
    P = np.column_stack(ps)
    P = np.where(np.isfinite(P), P, 1.0)
    comb = acat(P, axis=1)
    return -np.log10(np.maximum(comb, 1e-300)), comb


def m_sparkx_cov(counts, coords, **kw):
    return m_sparkx(counts, coords, covariate="log_total")


def m_sparkx_lognorm(counts, coords, **kw):
    """SPARK-X applied to log-normalised expression instead of raw counts (depth arm)."""
    return m_sparkx(lognorm(counts), coords)


def m_hotspot(counts, coords, n_neighbors=30, model="danb", **kw):
    import anndata as ad
    import hotspot
    a = ad.AnnData(X=sp.csc_matrix(counts.astype(float)))
    a.var_names = [f"g{i}" for i in range(counts.shape[1])]
    a.obsm["spatial"] = coords.astype(float)
    a.obs["total"] = counts.sum(1).astype(float)
    a.layers["counts"] = a.X.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        hs = hotspot.Hotspot(a, layer_key="counts", model=model, latent_obsm_key="spatial", umi_counts_obs_key="total")
        hs.create_knn_graph(weighted_graph=False, n_neighbors=min(n_neighbors, len(coords) - 1))
        res = hs.compute_autocorrelations(jobs=1).reindex(a.var_names)
    return res["Z"].to_numpy(), res["Pval"].to_numpy()


def m_spatialde(counts, coords, max_spots=3000, **kw):
    if counts.shape[0] > max_spots:
        raise RuntimeError(f"SpatialDE skipped: {counts.shape[0]} spots > {max_spots}")
    import scipy.misc
    if not hasattr(scipy.misc, "derivative"):  # removed in SciPy 1.12, still imported by SpatialDE 1.1.3
        def derivative(f, x0, dx=1.0, n=1, args=(), order=3):
            if n == 1:
                return (f(x0 + dx, *args) - f(x0 - dx, *args)) / (2 * dx)
            return (f(x0 + dx, *args) - 2 * f(x0, *args) + f(x0 - dx, *args)) / dx ** 2
        scipy.misc.derivative = derivative
    import scipy
    for alias in ("arange", "log", "exp", "pi", "sqrt", "zeros", "ones", "array", "sum", "argmax", "argmin", "isnan",
                  "inf", "logspace", "linspace", "float64", "unique", "mean", "diag", "dot", "eye", "sign", "abs",
                  "where", "nan", "all", "any", "newaxis", "log10", "square", "isfinite", "median", "argsort", "zeros_like"):
        if not hasattr(scipy, alias):      # SpatialDE uses NumPy functions through the scipy namespace
            setattr(scipy, alias, getattr(np, alias))
    import NaiveDE
    import SpatialDE
    genes = [f"g{i}" for i in range(counts.shape[1])]
    df = pd.DataFrame(counts, columns=genes)
    # floor at 1 so thinned sections with an empty spot do not give log(0)
    info = pd.DataFrame({"x": coords[:, 0], "y": coords[:, 1], "total_counts": np.maximum(counts.sum(1), 1)})
    norm = NaiveDE.stabilize(df.T).T
    resid = NaiveDE.regress_out(info, norm.T, "np.log(total_counts)").T
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = SpatialDE.run(info[["x", "y"]].to_numpy(), resid)
    res = res.sort_values("LLR").drop_duplicates("g", keep="last").set_index("g").reindex(genes)
    return res["LLR"].to_numpy(), res["pval"].to_numpy()


def m_spanve(counts, coords, **kw):
    import anndata as ad
    from Spanve import Spanve
    a = ad.AnnData(X=counts.astype(np.int64))
    a.var_names = [f"g{i}" for i in range(counts.shape[1])]
    a.obsm["spatial"] = coords.astype(float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = Spanve(a, n_jobs=1, verbose=False)
        m.fit(verbose=False)
    ent = np.asarray(m.ent, float)
    ent[~np.isfinite(ent)] = np.nanmax(ent[np.isfinite(ent)]) if np.isfinite(ent).any() else 0
    return ent, np.asarray(m.pvals, float)


def m_spagft(counts, coords, **kw):
    import anndata as ad
    import SpaGFT
    a = ad.AnnData(X=lognorm(counts))
    a.var_names = [f"g{i}" for i in range(counts.shape[1])]
    a.obs["x"], a.obs["y"] = coords[:, 0], coords[:, 1]
    import contextlib, io
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("ignore")
        df = SpaGFT.detect_svg(a, spatial_info=["x", "y"], ratio_low_freq=0.5, ratio_high_freq=1, ratio_neighbors=1, filter_peaks=True, S=6)
    df = df.reindex(a.var_names)
    p = df["pvalue"].to_numpy(float) if "pvalue" in df else np.full(len(df), np.nan)
    return df["gft_score"].to_numpy(float), p


def m_binspect(counts, coords, k=6, **kw):
    """Giotto BinSpect-kmeans: 2-means binarisation per gene, then a 2x2 Fisher test on graph edges."""
    x = lognorm(counts)
    A = knn_graph(coords, k, row_normalise=False)
    A = sp.triu(A, 1).tocoo()
    n, G = x.shape
    score, p = np.zeros(G), np.ones(G)
    for g in range(G):
        v = np.sort(x[:, g])
        if v[0] == v[-1]:
            continue
        c = np.cumsum(v)
        c2 = np.cumsum(v ** 2)
        j = np.arange(1, n)
        sse = (c2[j - 1] - c[j - 1] ** 2 / j) + ((c2[-1] - c2[j - 1]) - (c[-1] - c[j - 1]) ** 2 / (n - j))
        thr = v[np.argmin(sse) + 1]
        b = x[:, g] >= thr
        hi_hi = np.sum(b[A.row] & b[A.col])
        lo_lo = np.sum(~b[A.row] & ~b[A.col])
        mixed = A.nnz - hi_hi - lo_lo
        table = np.array([[hi_hi, mixed / 2], [mixed / 2, lo_lo]]) + 0.5
        score[g] = np.log(table[0, 0] * table[1, 1] / (table[0, 1] * table[1, 0]))
        p[g] = stats.fisher_exact(np.round(table - 0.5).astype(int), alternative="greater")[1]
    return score, p


METHODS = {
    "HVG (non-spatial)": m_hvg,
    "Moran log": m_moran_log,
    "Geary log": m_geary_log,
    "Moran raw counts": m_moran_raw,
    "Residual Moran": m_resid_moran,
    "Refit Moran": m_refit_moran,
    "SPARK-X": m_sparkx,
    "SPARK-X + depth covariate": m_sparkx_cov,
    "SPARK-X lognorm": m_sparkx_lognorm,
    "Hotspot": m_hotspot,
    "SpatialDE": m_spatialde,
    "Spanve": m_spanve,
    "SpaGFT": m_spagft,
    "BinSpect": m_binspect,
}
# Members used by every aggregation (available on all sections, own p-values, distinct families)
MEMBERS = ["Moran log", "Geary log", "SPARK-X", "Hotspot", "Spanve", "SpaGFT", "BinSpect", "Residual Moran"]
# Second ensemble, chosen after the permutation controls (seeds 1-2) and evaluated on the injection runs:
# members whose p-values held up under both permutation nulls (SpaGFT and raw-count SPARK-X dropped,
# depth-covariate SPARK-X added; Spanve and BinSpect dropped for p-values equal to 1 or depth leakage).
MEMBERS_SCREENED = ["Moran log", "Geary log", "SPARK-X + depth covariate", "Hotspot", "Residual Moran"]


def run_method(name, counts, coords, **kw):
    t = time.time()
    try:
        score, p = METHODS[name](counts, coords, **kw)
        status = "ok"
    except Exception as e:  # recorded, never silently dropped
        score = p = np.full(counts.shape[1], np.nan)
        status = f"error: {type(e).__name__}: {str(e)[:200]}"
    return np.asarray(score, float), np.asarray(p, float), time.time() - t, status
