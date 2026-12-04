"""Finer p-values for Refit Moran by pooling standardized null draws.

Refit Moran compares each gene's observed score with that gene's own 199
parametric null draws, so no p-value can fall below 1/200 = 0.005. With many
genes and few true SVGs, Benjamini-Hochberg then cannot reject anything:
the smallest attainable p-value is larger than the BH cutoff for the first
rejection (0.10 / G). This script tests three ways to obtain finer p-values
from the SAME draws:

  per-gene    original: (1 + #draws >= observed) / (1 + B)
  normal-z    standardize by the gene's null mean/sd, use the normal tail
  pooled-z    standardize, then compare with all genes' standardized draws
  strat-z     as pooled-z, but pooling only within expression quintiles

It reuses the repository simulator (run_svg_optimization.simulate) on fresh
seeds and adds a large-panel design (extra null genes) where the floor binds.
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import anndata  # noqa: F401  (only needed by predict_svg's real-data path)
except ImportError:
    import types; sys.modules["anndata"] = types.ModuleType("anndata")
from run_svg_optimization import simulate, PATTERNS
from stbench.methods import knn_weights, bh


def refit_moran_draws(counts, exposure, coords, rng, B=199):
    """Same model as stbench.multiscale_svg.calibrated_moran, but returns all null draws."""
    graph = knn_weights(coords, 6).tocsr()
    tot = exposure.sum(); shallow = exposure <= np.median(exposure)
    def fit(v):
        mean = exposure[:, None] * (v.sum(0) / tot); err = v - mean
        disp = np.empty_like(mean)
        for g in (shallow, ~shallow):
            disp[g] = np.maximum(1e-6, (err[g]**2 - mean[g]).sum(0) / np.maximum((mean[g]**2).sum(0), 1e-12))
        return mean, disp, err / np.sqrt(np.maximum(mean + disp * mean**2, 1e-12))
    def score(r):
        return (r * (graph @ r)).sum(0) / np.maximum((r**2).sum(0), 1e-12)
    mean, disp, res = fit(counts)
    obs = score(res); size = 1 / disp; prob = size / (size + mean)
    null = np.stack([score(fit(rng.negative_binomial(size, prob))[2]) for _ in range(B)])
    return obs, null


def pvalues(obs, null, expr):
    B = len(null)
    out = {"per-gene (current)": (1 + (null >= obs).sum(0)) / (1 + B)}
    mu, sd = null.mean(0), np.maximum(null.std(0, ddof=1), 1e-12)
    z, zn = (obs - mu) / sd, (null - mu) / sd
    out["normal-z"] = stats.norm.sf(z)
    pool = np.sort(zn.ravel())
    out["pooled-z"] = (1 + len(pool) - np.searchsorted(pool, z, side="left")) / (1 + len(pool))
    q = np.searchsorted(np.quantile(expr, [.2, .4, .6, .8]), expr)
    p = np.empty_like(z)
    for k in np.unique(q):
        s = q == k; pk = np.sort(zn[:, s].ravel())
        p[s] = (1 + len(pk) - np.searchsorted(pk, z[s], side="left")) / (1 + len(pk))
    out["strat-z"] = p
    return out


def big_panel(seed, depth, stress, all_null, extra=720):
    """Repository tissue plus `extra` null genes drawn with the same exposure model."""
    xy, counts, exposure, labels = simulate(seed, depth, stress, all_null)
    rng = np.random.default_rng(seed + 900000)
    x = xy[:, 0]
    mean = exposure[:, None] * np.exp(rng.uniform(-1.5, 2, extra))
    size = np.exp(rng.uniform(np.log(2), np.log(30), extra))
    if stress:
        size = size * np.where(x[:, None] > .5, .3, 1.5)
    extra_counts = rng.negative_binomial(size, size / (size + mean))
    return xy, np.hstack([counts, extra_counts]), exposure, np.concatenate([labels, np.full(extra, "null")])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed-start", type=int, default=8100); ap.add_argument("--replicates", type=int, default=10)
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=False)
    rows = []; t0 = time.time()
    for seed in range(a.seed_start, a.seed_start + a.replicates):
        for panel in ("240 genes", "960 genes"):
            for stress in (False, True):
                for depth in (1., .25):
                    for all_null in (False, True):
                        gen = simulate if panel == "240 genes" else big_panel
                        xy, counts, exposure, labels = gen(seed, depth, stress, all_null)
                        if stress:   # noisy exposure proxy, as in rounds 2-3
                            prng = np.random.default_rng(seed + 200000)
                            exposure = np.maximum(.0125, prng.poisson(80 * exposure) / 80)
                        obs, null = refit_moran_draws(counts, exposure, xy, np.random.default_rng(seed + 100001))
                        truth = labels != "null"
                        expr = counts.mean(0)
                        for name, p in pvalues(obs, null, expr).items():
                            sel = bh(p) <= .10
                            r = dict(seed=seed, panel=panel, stress=stress, depth=depth, all_null=all_null,
                                     method=name, n_genes=len(p), min_p=float(p.min()),
                                     null_frac_005=float((p[~truth] <= .05).mean()),
                                     null_frac_001=float((p[~truth] <= .01).mean()),
                                     bh_calls=int(sel.sum()), bh_false=int((sel & ~truth).sum()),
                                     bh_fdp=float((sel & ~truth).sum() / max(sel.sum(), 1)),
                                     bh_recall=float((sel & truth).sum() / truth.sum()) if truth.any() else np.nan,
                                     ap=float(average_precision_score(truth, -np.log(p) + 1e-9 * obs)) if truth.any() else np.nan)
                            for pat in PATTERNS:
                                m = labels == pat
                                r[f"recall_{pat}"] = float((sel & m).sum() / m.sum()) if m.any() else np.nan
                            rows.append(r)
        pd.DataFrame(rows).to_csv(a.out / "pooled_null.csv", index=False)
        print(f"seed {seed} done, {time.time()-t0:.0f}s", flush=True)
    (a.out / "design.json").write_text(json.dumps(dict(seed_start=a.seed_start, replicates=a.replicates, null_draws=199,
        panels=["240 genes (repository simulator)", "960 genes (+720 null genes)"], bh_level=0.10), indent=2))


if __name__ == "__main__":
    main()
