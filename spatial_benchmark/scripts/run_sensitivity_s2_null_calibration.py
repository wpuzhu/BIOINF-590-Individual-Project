"""Targeted test of sensitivity analysis 2: fixed-fit versus refitted null.

Fixed fit and refit share the observed residual Moran score, so they rank
genes identically; recall/FDP differences between them only move a threshold.
The question S2 answers is calibration: are p-values uniform under the null
when the mean and dispersion had to be estimated? This script answers it
against an oracle.

For null genes simulated from known parameters we compute three p-values
from the same number of draws:
  oracle  - observed and null scores standardised with the TRUE mean and
            dispersion, null drawn from the true model (the reference);
  fixed   - primary analysis: parameters estimated once, null drawn from
            the estimates and standardised with them;
  refit   - S2: null drawn from the estimates, parameters re-estimated in
            every draw (parametric bootstrap), mirroring the observed score.
Regimes vary the number of spots, the true dispersion and the mean count,
the factors that control estimation error.
"""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stbench.methods import knn_weights

SIDES = (10, 20)          # 100 or 400 spots
SIZES = (1., 5., 50.)     # NB size = 1/dispersion (high, moderate, low dispersion)
MEAN_BINS = (0, .1, .3, 1, 3, 30)  # mean count per spot


def regime(side, size, genes, rng):
    xy = np.indices((side, side)).reshape(2, -1).T / (side - 1)
    x = xy[:, 0]
    exposure = np.exp(2.8 * (x - .5) + rng.normal(0, .25, len(x)))
    exposure /= exposure.mean()
    level = np.exp(rng.uniform(np.log(.03), np.log(20), genes))  # mean count per spot
    mean = exposure[:, None] * level[None, :]
    dispersion = np.full(genes, 1 / size)
    return xy, exposure, mean, dispersion, level


def fit(values, exposure):
    mean = exposure[:, None] * (values.sum(0) / exposure.sum())
    error = values - mean
    dispersion = np.maximum(1e-6, (error**2 - mean).sum(0) / np.maximum((mean**2).sum(0), 1e-12))
    return mean, dispersion


def moran(values, mean, dispersion, graph):
    residual = (values - mean) / np.sqrt(np.maximum(mean + dispersion * mean**2, 1e-12))
    return (residual * (graph @ residual)).sum(0) / np.maximum((residual**2).sum(0), 1e-12)


def draw(rng, mean, dispersion):
    size = 1 / dispersion
    return rng.negative_binomial(size, size / (size + mean))


def run_regime(side, size, genes, draws, seed):
    rng = np.random.default_rng(seed)
    coords, exposure, true_mean, true_disp, level = regime(side, size, genes, rng)
    graph = knn_weights(coords, 6).tocsr()
    counts = draw(rng, true_mean, true_disp)
    keep = counts.sum(0) > 0
    counts, true_mean, true_disp, level = counts[:, keep], true_mean[:, keep], true_disp[keep], level[keep]
    est_mean, est_disp = fit(counts, exposure)
    obs_oracle = moran(counts, true_mean, true_disp, graph)
    obs_est = moran(counts, est_mean, est_disp, graph)
    e_oracle = np.zeros(len(level), int); e_fixed = e_oracle.copy(); e_refit = e_oracle.copy()
    for _ in range(draws):
        e_oracle += moran(draw(rng, true_mean, true_disp), true_mean, true_disp, graph) >= obs_oracle
        null = draw(rng, est_mean, est_disp)
        e_fixed += moran(null, est_mean, est_disp, graph) >= obs_est
        e_refit += moran(null, *fit(null, exposure), graph) >= obs_est
    p = {name: (1 + e) / (1 + draws) for name, e in
         (("oracle", e_oracle), ("fixed", e_fixed), ("refit", e_refit))}
    return pd.DataFrame(dict(spots=side * side, true_size=size, mean_count=level,
                             true_dispersion=true_disp, estimated_dispersion=est_disp,
                             observed_score=obs_est, p_oracle=p["oracle"], p_fixed=p["fixed"],
                             p_refit=p["refit"]))


def cp(k, n, level=.95):
    a = (1 - level) / 2
    lo = stats.beta.ppf(a, k, n - k + 1) if k > 0 else 0.
    hi = stats.beta.ppf(1 - a, k + 1, n - k) if k < n else 1.
    return lo, hi


def summarise(genes):
    rows = []
    genes = genes.assign(mean_bin=pd.cut(genes.mean_count, MEAN_BINS, right=False).astype(str))
    for keys, g in genes.groupby(["spots", "true_size", "mean_bin"], observed=True):
        for method in ("oracle", "fixed", "refit"):
            p = g[f"p_{method}"].to_numpy()
            row = dict(zip(["spots", "true_size", "mean_bin"], keys), method=method, genes=len(p))
            for alpha in (.01, .05, .10):
                k = int((p <= alpha).sum())
                lo, hi = cp(k, len(p))
                row[f"fpr_{alpha:g}"] = k / len(p)
                row[f"fpr_{alpha:g}_lo"], row[f"fpr_{alpha:g}_hi"] = lo, hi
            row["ks_vs_uniform"] = stats.kstest(p, "uniform").statistic
            row["median_abs_diff_from_oracle"] = np.median(np.abs(p - g.p_oracle))
            rows.append(row)
        a = g.p_fixed <= .05; b = g.p_refit <= .05
        n01, n10 = int((~a & b).sum()), int((a & ~b).sum())
        rows.append(dict(zip(["spots", "true_size", "mean_bin"], keys), method="refit vs fixed (McNemar, alpha .05)",
                         genes=len(g), only_refit=n01, only_fixed=n10,
                         mcnemar_p=stats.binomtest(min(n01, n10), n01 + n10, .5).pvalue if n01 + n10 else 1.))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--genes", type=int, default=600)
    parser.add_argument("--draws", type=int, default=999)
    parser.add_argument("--sides", type=int, nargs="+", default=list(SIDES))
    parser.add_argument("--sizes", type=float, nargs="+", default=list(SIZES))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    for side in args.sides:
        for size in args.sizes:
            path = args.out / f"genes_{side*side}spots_size{size:g}.csv.gz"
            if path.exists():
                continue
            run_regime(side, size, args.genes, args.draws, seed=9500 + side * 100 + int(size)).to_csv(path, index=False)
            print(f"{side*side} spots, size {size:g} done ({time.time() - start:.0f}s)", flush=True)
    genes = pd.concat([pd.read_csv(p) for p in sorted(args.out.glob("genes_*.csv.gz"))])
    summary = summarise(genes)
    summary.to_csv(args.out / "summary.csv", index=False)
    (args.out / "design.json").write_text(json.dumps(dict(
        question="Are fixed-fit (primary) and refit (S2) null p-values calibrated when parameters are estimated?",
        reference="oracle null using the true mean and dispersion", genes_per_regime=args.genes,
        draws=args.draws, spots=[s * s for s in args.sides], nb_size=args.sizes,
        mean_count_per_spot="log-uniform 0.03 to 20", exposure="left-to-right gradient as in the project simulator",
        all_genes_null=True, graph="6-NN, row-normalised", dispersion_model="one per gene (primary)",
        device="CPU"), indent=2) + "\n")
    print(summary[summary.method.isin(["oracle", "fixed", "refit"])][
        ["spots", "true_size", "mean_bin", "method", "genes", "fpr_0.05", "fpr_0.05_lo", "fpr_0.05_hi", "ks_vs_uniform"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
