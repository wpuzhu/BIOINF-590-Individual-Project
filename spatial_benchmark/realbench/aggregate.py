"""Published ways to combine several SVG detectors.

Castl (Yu et al. 2026) functions are imported from the authors' repository
(TheY11/Castl, Castl/castl.py) so their exact behaviour is reproduced, including
the unweighted Cauchy sum in pval_agg. The others follow their original papers:
ACAT (Liu & Xie 2020), harmonic mean p (Wilson 2019), robust rank aggregation
(Kolde et al. 2012), Fisher, Stouffer, Bonferroni minimum p and mean rank.
"""
from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .methods import acat

CASTL_FILE = Path(os.environ.get("REALBENCH_DATA", Path.home() / "ext")) / "TheY11_Castl" / "Castl" / "castl.py"
_castl = None


def castl():
    global _castl
    if _castl is None:
        spec = importlib.util.spec_from_file_location("castl_official", CASTL_FILE)
        _castl = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_castl)
    return _castl


def _clean(P):
    P = np.asarray(P, float)
    return np.where(np.isfinite(P), np.clip(P, 1e-300, 1.0), 1.0)


def _ranks(S):
    """Rank 1 = most spatial, per column (NaN scores ranked last)."""
    S = np.where(np.isfinite(S), S, -np.inf)
    return stats.rankdata(-S, axis=0, method="average")


def fisher(P):
    P = _clean(P)
    x = -2 * np.log(P).sum(1)
    return stats.chi2.sf(x, 2 * P.shape[1])


def stouffer(P):
    z = stats.norm.isf(np.clip(_clean(P), 1e-300, 1 - 1e-16))
    return stats.norm.sf(z.sum(1) / np.sqrt(P.shape[1]))


def hmp(P):
    """Harmonic mean p with Wilson's Landau calibration (asymptotically exact)."""
    P = _clean(P)
    L = P.shape[1]
    h = L / (1 / P).sum(1)
    loc = np.log(L) + 0.874367040387922
    scale = np.pi / 2
    return np.clip(stats.landau.sf(1 / h, loc=loc, scale=scale), 0, 1)


def minp(P):
    P = _clean(P)
    return np.minimum(1, P.min(1) * P.shape[1])


def rra(S):
    """Robust rank aggregation rho score, Bonferroni-corrected over list positions."""
    R = _ranks(S) / S.shape[0]
    R = np.sort(R, axis=1)
    L = R.shape[1]
    k = np.arange(1, L + 1)
    beta = stats.beta.cdf(R, k, L - k + 1)
    return np.minimum(1, beta.min(1) * L)


def mean_rank(S):
    return -_ranks(S).mean(1)


def castl_rank(S, P, genes):
    lists = [pd.DataFrame({"gene": genes, "p": _clean(P[:, j]), "s": -np.where(np.isfinite(S[:, j]), S[:, j], -np.inf)})
             .sort_values(["p", "s"]) for j in range(P.shape[1])]
    res = castl().rank_agg(lists, gene_col="gene", rank_col=None, top_percent=0.1).set_index("gene").reindex(genes)
    return res["score"].to_numpy(float), res["pred"].to_numpy(bool)


def castl_pval(P, genes):
    lists = [pd.DataFrame({"gene": genes, "pvalue": _clean(P[:, j])}) for j in range(P.shape[1])]
    res = castl().pval_agg(lists, gene_col="gene", pvalue_col="pvalue", alpha=0.05, correction="fdr_by").set_index("gene").reindex(genes)
    return res["combined_p_value"].to_numpy(float), res["pred"].to_numpy(bool)


def combine(S, P, genes):
    """All aggregations for one run. Returns dict name -> (score, pvalue or NaN, castl_pred or None)."""
    nan = np.full(len(genes), np.nan)
    out = {}
    for name, f in [("Cauchy/ACAT", lambda: acat(_clean(P), axis=1)), ("Fisher", lambda: fisher(P)),
                    ("Stouffer", lambda: stouffer(P)), ("Harmonic mean p", lambda: hmp(P)),
                    ("Bonferroni min-p", lambda: minp(P)), ("RRA (Kolde)", lambda: rra(S))]:
        p = f()
        out[name] = (-np.log10(np.maximum(p, 1e-300)), p, None)
    out["Mean rank"] = (mean_rank(S), nan, None)
    sc, pred = castl_rank(S, P, genes)
    out["Castl rank (official)"] = (sc, nan, pred)
    p, pred = castl_pval(P, genes)
    out["Castl p-value (official)"] = (-np.log10(np.maximum(p, 1e-300)), p, pred)
    return out
