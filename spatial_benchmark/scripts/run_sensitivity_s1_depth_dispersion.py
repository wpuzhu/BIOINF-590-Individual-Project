"""Targeted test of sensitivity analysis 1: dispersion estimated by depth stratum.

S1 can only matter when count dispersion differs between shallow and deep
spots and those spots cluster in space. The main simulator does not vary that
ratio on purpose, so here it is the experimental factor. For each dispersion
ratio r = phi_shallow / phi_deep (geometric mean held fixed) we simulate
mixed and all-null panels on the project grid, then score residual Moran with
one dispersion per gene (primary analysis) and with one dispersion per depth
stratum (S1). Both use the same fixed-fit parametric null and the same draws.

Prediction: as r moves away from 1, the one-dispersion primary analysis
calls null genes too often; S1 stays near nominal.
"""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stbench.methods import bh, knn_weights

RATIOS = (1/8, 1/4, 1/2, 1, 2, 4, 8)
PATTERNS = ("gradient", "layer", "focal")


def simulate(seed, depth, ratio, all_null, n_null=400, per_pattern=20):
    """Project 20x20 grid with exposure rising left to right (shallow spots on the left)."""
    rng = np.random.default_rng(seed)
    xy = np.indices((20, 20)).reshape(2, -1).T / 19
    x, y = xy.T
    exposure = depth * np.exp(2.8 * (x - .5) + rng.normal(0, .25, len(x)))
    shallow = exposure <= np.median(exposure)
    genes = n_null + (0 if all_null else per_pattern * len(PATTERNS))
    mean = exposure[:, None] * np.exp(rng.uniform(-1.5, 2, genes))
    labels = np.full(genes, "null", dtype="<U10")
    if not all_null:
        for i, pattern in enumerate(PATTERNS):
            for g in range(n_null + per_pattern * i, n_null + per_pattern * (i + 1)):
                strength = rng.uniform(.55, 1.3)
                if pattern == "gradient":
                    position = x * np.cos(g) + y * np.sin(g)
                    shape = 2 * (position - position.mean())
                elif pattern == "layer":
                    shape = (y + .14 * np.sin(6 * x) > rng.uniform(.25, .75)).astype(float)
                else:
                    cx, cy = xy[rng.integers(len(xy))]
                    shape = 1.7 * np.exp(-((x - cx)**2 + (y - cy)**2) / (2 * .17**2))
                mean[:, g] *= np.exp(strength * shape)
                labels[g] = pattern
    base_dispersion = 1 / np.exp(rng.uniform(np.log(2), np.log(30), genes))
    # phi_shallow / phi_deep = ratio, geometric mean of the two equal to the base value.
    dispersion = base_dispersion[None, :] * np.where(shallow[:, None], ratio**.5, ratio**-.5)
    size = 1 / dispersion
    counts = rng.negative_binomial(size, size / (size + mean))
    return xy, counts, exposure, labels


def fit(values, exposure, groups):
    mean = exposure[:, None] * (values.sum(0) / exposure.sum())
    error = values - mean
    dispersion = np.empty_like(mean)
    for group in groups:
        dispersion[group] = np.maximum(1e-6, (error[group]**2 - mean[group]).sum(0)
                                       / np.maximum((mean[group]**2).sum(0), 1e-12))
    return mean, dispersion


def moran(values, mean, dispersion, graph):
    residual = (values - mean) / np.sqrt(np.maximum(mean + dispersion * mean**2, 1e-12))
    return (residual * (graph @ residual)).sum(0) / np.maximum((residual**2).sum(0), 1e-12)


def score(counts, exposure, coords, seed, draws):
    graph = knn_weights(coords, 6).tocsr()
    shallow = exposure <= np.median(exposure)
    variants = {"Primary (1 dispersion)": (np.ones(len(exposure), bool),),
                "S1 (2 depth strata)": (shallow, ~shallow)}
    out = {}
    for name, groups in variants.items():
        mean, dispersion = fit(counts, exposure, groups)
        observed = moran(counts, mean, dispersion, graph)
        size = 1 / dispersion
        rng = np.random.default_rng(seed)  # same seed: paired draws across variants
        exceed = np.zeros(counts.shape[1], int)
        for _ in range(draws):
            null = rng.negative_binomial(size, size / (size + mean))
            exceed += moran(null, mean, dispersion, graph) >= observed
        out[name] = (observed, (1 + exceed) / (1 + draws), dispersion)
    return out, shallow


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seeds", type=int, default=6)
    parser.add_argument("--draws", type=int, default=199)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows, start = [], time.time()
    for ratio in RATIOS:
        for seed in range(9300, 9300 + args.seeds):
            for depth in (1., .25):
                for all_null in (False, True):
                    coords, counts, exposure, labels = simulate(seed, depth, ratio, all_null)
                    keep = counts.sum(0) > 0
                    counts, labels = counts[:, keep], labels[keep]
                    truth = labels != "null"
                    results, shallow = score(counts, exposure, coords, seed + 50000, args.draws)
                    for name, (observed, p, dispersion) in results.items():
                        called = bh(p) <= .10
                        est_ratio = (np.median(dispersion[shallow], 0) / np.median(dispersion[~shallow], 0))
                        rows.append(dict(
                            ratio=ratio, seed=seed, depth=depth, all_null=all_null, method=name,
                            null_genes=int((~truth).sum()),
                            null_fraction_at_005=(p[~truth] <= .05).mean(),
                            null_fraction_at_001=(p[~truth] <= .01).mean(),
                            bh_calls=int(called.sum()),
                            any_call=bool(called.any()),
                            bh_fdp=(called & ~truth).sum() / max(called.sum(), 1),
                            bh_recall=(called & truth).sum() / truth.sum() if truth.any() else np.nan,
                            ap=average_precision_score(truth, observed) if truth.any() else np.nan,
                            estimated_ratio_median=float(np.median(est_ratio)),
                        ))
        print(f"ratio {ratio:g} done ({time.time() - start:.0f}s)", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(args.out / "scenarios.csv", index=False)
    mixed = df[~df.all_null].groupby(["ratio", "method"]).agg(
        null_fraction_at_005=("null_fraction_at_005", "mean"), null_fraction_at_001=("null_fraction_at_001", "mean"),
        bh_fdp=("bh_fdp", "mean"), bh_recall=("bh_recall", "mean"), ap=("ap", "mean"),
        estimated_ratio=("estimated_ratio_median", "median"))
    null = df[df.all_null].groupby(["ratio", "method"]).agg(
        all_null_null_fraction_at_005=("null_fraction_at_005", "mean"),
        all_null_scenarios_with_calls=("any_call", "sum"), all_null_scenarios=("any_call", "size"))
    summary = mixed.join(null).reset_index()
    summary.to_csv(args.out / "summary.csv", index=False)
    (args.out / "design.json").write_text(json.dumps(dict(
        question="Does estimating dispersion by depth stratum (S1) fix calibration when dispersion differs by depth?",
        ratios=list(RATIOS), seeds=args.seeds, seed_start=9300, depths=[1., .25], draws=args.draws,
        grid="20x20", null_genes=400, svg_genes="20 gradient + 20 layer + 20 focal (mixed panels only)",
        dispersion="phi_shallow/phi_deep = ratio; geometric mean = base phi ~ 1/logU(2, 30)",
        null="fixed-fit parametric bootstrap, same draws for both variants", graph="6-NN, row-normalised",
        calls="BH at 10% within each scenario", device="CPU"), indent=2) + "\n")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
