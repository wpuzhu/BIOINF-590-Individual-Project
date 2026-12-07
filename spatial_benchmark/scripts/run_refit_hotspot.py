"""CPU comparison with official Hotspot and paired Refit Moran ablations."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from run_svg_optimization import evaluate, simulate
from stbench.methods import knn_weights


def matched_scores(counts, exposure, coords, seed, draws):
    graph = knn_weights(coords, 6).tocsr()
    shallow = exposure <= np.median(exposure)
    ranks, probabilities = {}, {}
    for strata in (1, 2):
        groups = (np.ones(len(exposure), bool),) if strata == 1 else (shallow, ~shallow)

        def fit(values):
            mean = exposure[:, None] * (values.sum(0) / exposure.sum())
            error = values - mean
            dispersion = np.empty_like(mean)
            for group in groups:
                if group.any():
                    dispersion[group] = np.maximum(1e-6, (error[group]**2 - mean[group]).sum(0)
                                                   / np.maximum((mean[group]**2).sum(0), 1e-12))
            return mean, dispersion

        def score(values, mean, dispersion):
            residual = (values - mean) / np.sqrt(np.maximum(mean + dispersion * mean**2, 1e-12))
            return (residual * (graph @ residual)).sum(0) / np.maximum((residual**2).sum(0), 1e-12)

        mean, dispersion = fit(counts)
        observed = score(counts, mean, dispersion)
        size = 1 / dispersion
        rng = np.random.default_rng(seed)
        fixed = np.zeros(counts.shape[1], int)
        refit = fixed.copy()
        for _ in range(draws):
            null = rng.negative_binomial(size, size / (size + mean))
            fixed += score(null, mean, dispersion) >= observed
            refit += score(null, *fit(null)) >= observed
        ranks[f"Moran {strata} strata"] = observed
        probabilities[f"Moran {strata} strata fixed"] = (1 + fixed) / (1 + draws)
        probabilities[f"Moran {strata} strata refit"] = (1 + refit) / (1 + draws)
    return ranks, probabilities


def official_scores(counts, exposure, coords):
    import hotspot

    keep = counts.sum(0) > 0
    data = ad.AnnData(counts[:, keep], obs=pd.DataFrame({"depth": exposure}))
    data.obsm["spatial"] = coords
    model = hotspot.Hotspot(data, model="danb", latent_obsm_key="spatial", umi_counts_obs_key="depth")
    model.create_knn_graph(weighted_graph=False, n_neighbors=6)
    result = model.compute_autocorrelations(jobs=1).reindex(data.var_names)
    z, p = np.full(len(keep), -np.inf), np.ones(len(keep))
    z[keep], p[keep] = result["Z"], result["Pval"]
    return z, p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seeds", type=int, default=8)
    parser.add_argument("--draws", type=int, default=199)
    args = parser.parse_args()
    if min(args.seeds, args.draws) < 1:
        parser.error("seeds and draws must be positive")
    args.out.mkdir(parents=True, exist_ok=False)
    ranking, calibration = [], []
    for seed in range(9100, 9100 + args.seeds):
        for depth in (1., .25):
            for stress in (False, True):
                for all_null in (False, True):
                    coords, counts, exposure, labels = simulate(seed, depth, stress, all_null)
                    ranks, p = matched_scores(counts, exposure, coords, seed + 100000, args.draws)
                    z, p["Official Hotspot"] = official_scores(counts, exposure, coords)
                    ranks["Official Hotspot"] = np.where(np.isfinite(z), z, -1e12)
                    a, b = evaluate(labels, ranks, p, dict(seed=seed, depth=depth,
                                                           stress=stress, all_null=all_null))
                    ranking.extend(a)
                    calibration.extend(b)
        print(f"Finished seed {seed}", flush=True)
    pd.DataFrame(ranking).to_csv(args.out / "ranking.csv", index=False)
    pd.DataFrame(calibration).to_csv(args.out / "calibration.csv", index=False)
    (args.out / "design.json").write_text(json.dumps(dict(
        seed_start=9100, seeds=args.seeds, draws=args.draws, neighbors=6,
        software={name: version(name) for name in ("hotspotsc", "numpy", "scipy", "anndata")},
        exposure="simulator exposure supplied to all methods", device="CPU"), indent=2) + "\n")


if __name__ == "__main__":
    main()
