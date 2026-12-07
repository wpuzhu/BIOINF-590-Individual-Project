"""Paired spatial deletion intervals and Monte Carlo precision on measured tissue."""
import argparse
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import beta

from run_refit_hotspot import matched_scores
from stbench.methods import bh
from stbench.real.io import get_counts

STRATA = ("Moran 1 strata", "Moran 2 strata")


def binomial_bounds(hits, draws, alpha):
    """Clopper–Pearson interval for the conditional null tail probability."""
    low = np.zeros_like(hits, dtype=float)
    high = np.ones_like(low)
    mask = hits > 0
    low[mask] = beta.ppf(alpha / 2, hits[mask], draws - hits[mask] + 1)
    mask = hits < draws
    high[mask] = beta.ppf(1 - alpha / 2, hits[mask] + 1, draws - hits[mask])
    return low, high


def calibration_intervals(table, draws):
    result = {"gene": table.gene}
    for score in STRATA:
        bounds = {}
        for mode in ("fixed", "refit"):
            name = f"{score} {mode}"
            p = table[name].to_numpy()
            hits = np.rint(p * (draws + 1) - 1).astype(int)
            if np.any((hits < 0) | (hits > draws)) or not np.allclose(p, (1 + hits)/(1 + draws)):
                raise ValueError(f"Invalid Monte Carlo p-values for {name}")
            lo, hi = binomial_bounds(hits, draws, .05)
            bounds[mode] = binomial_bounds(hits, draws, .025)
            result.update({name: p, f"{name} tail_low": lo, f"{name} tail_high": hi,
                           f"{name} BH q": bh(p), f"{name} BH q_low_envelope": bh(lo),
                           f"{name} BH q_high_envelope": bh(hi)})
        fixed, refit = bounds["fixed"], bounds["refit"]
        result[f"{score} refit_minus_fixed_tail_low"] = refit[0] - fixed[1]
        result[f"{score} refit_minus_fixed_tail_high"] = refit[1] - fixed[0]
    return pd.DataFrame(result)


def spatial_masks(coords, rng, repeats):
    """Randomly shift a grid, then remove a set of whole occupied blocks."""
    lower, upper = coords.min(0), coords.max(0)
    width = (upper - lower) / 6
    if np.any(width <= 0):
        raise ValueError("Both spatial axes must vary")
    for _ in range(repeats):
        tile = np.floor((coords - lower) / width + rng.uniform(size=2)).astype(int)
        _, assignment = np.unique(tile, axis=0, return_inverse=True)
        sizes = np.bincount(assignment)
        order = rng.permutation(len(sizes))
        # Choose the deletion prefix closest to 20% while retaining >= 60%.
        sizes_removed = np.cumsum(sizes[order])
        valid = np.flatnonzero((sizes_removed <= .4 * len(coords))
                               & (len(coords) - sizes_removed >= 7))
        if not valid.size:
            raise ValueError("No usable spatial blocks")
        index = valid[np.argmin(abs(sizes_removed[valid] - .2 * len(coords)))]
        yield ~np.isin(assignment, order[:index + 1])


def rank_values(scores, tie_break=None):
    order = (np.argsort(-scores, kind="stable") if tie_break is None
             else np.lexsort((tie_break, -scores)))
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(order) + 1)
    return ranks


def load_section(path, panel, embryo):
    data = anndata.read_h5ad(path)
    if embryo:
        annotation = data.obs.celltype_mapped_refined.astype(str)
        keep = (data.obs_names.str.startswith("embryo1_") & data.obs_names.str.endswith("_z2")
                & ~annotation.str.fullmatch("Low quality", case=False))
        data = data[keep].copy()
    counts, names, source = get_counts(data)
    if source.endswith("(non-integer, rounded)"):
        raise ValueError("Raw integer counts are required")
    exposure = np.asarray(counts.sum(1)).ravel()
    keep = exposure > 0
    index = pd.Index(names).get_indexer(panel)
    if (index < 0).any():
        raise ValueError("Missing genes from saved panel")
    return counts[keep][:, index], exposure[keep], np.asarray(data.obsm["spatial"])[keep]


def summarize_section(counts, exposure, coords, table, repeats, seed):
    samples = np.empty((2, repeats, len(table)))
    ranks = np.empty(samples.shape, dtype=np.int32)
    fractions = []
    for b, keep in enumerate(spatial_masks(coords, np.random.default_rng(seed), repeats)):
        fractions.append(keep.mean())
        panel = counts[keep]
        for start in range(0, len(table), 400):
            stop = min(start + 400, len(table))
            block = panel[:, start:stop]
            if sparse.issparse(block):
                block = block.toarray()
            observed, _ = matched_scores(block, exposure[keep], coords[keep], seed, 0)
            for m, name in enumerate(STRATA):
                samples[m, b, start:stop] = observed[name]
        for m in range(2):
            ranks[m, b] = rank_values(samples[m, b])
        if (b + 1) % 8 == 0:
            print(f"  blocks {b + 1}/{repeats}", flush=True)
    result = {"gene": table.gene}
    for m, name in enumerate(STRATA):
        result[f"{name} score"] = table[name]
        result[f"{name} rank"] = rank_values(table[name].to_numpy())
        for key, values in (("score", samples[m]), ("rank", ranks[m])):
            for label, values_at_q in zip(("low", "median", "high"),
                                           np.quantile(values, [.025, .5, .975], axis=0)):
                result[f"{name} {key}_{label}"] = values_at_q
        for k in (50, 100):
            result[f"{name} top{k}_frequency"] = (ranks[m] <= k).mean(0)
    for key, values in (("score", samples[1] - samples[0]), ("rank", ranks[1] - ranks[0])):
        for label, values_at_q in zip(("low", "median", "high"),
                                       np.quantile(values, [.025, .5, .975], axis=0)):
            result[f"two_minus_one {key}_{label}"] = values_at_q
    return pd.DataFrame(result), fractions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=40)
    parser.add_argument("--prior", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.repeats < 2:
        parser.error("Use at least two replicates")
    dlpfc = args.prior / "dlpfc_moran_ablation"
    fish = args.prior / "seqfish_moran_ablation"
    args.out.mkdir(parents=True, exist_ok=False)
    sections = {}
    for saved in [*sorted(dlpfc.glob("genes_*.csv")), fish / "genes.csv"]:
        embryo = saved.parent == fish
        sample = "seqfish_embryo1_z2" if embryo else saved.stem.split("_")[1]
        path = args.data / ("seqfish.h5ad" if embryo else f"DLPFC_{sample}.h5ad")
        table = pd.read_csv(saved).sort_values("gene", kind="stable").reset_index(drop=True)
        counts, exposure, coords = load_section(path, table.gene, embryo)
        draws = json.loads((saved.parent / "design.json").read_text())["draws"]
        seed = 2026 if embryo else int(sample)
        print(f"{sample}: {counts.shape[0]} locations, {len(table)} genes", flush=True)
        scores, retained = summarize_section(counts, exposure, coords, table, args.repeats, seed)
        scores.to_csv(args.out / f"{sample}_spatial.csv.gz", index=False)
        calibration_intervals(table, draws).to_csv(args.out / f"{sample}_mc.csv.gz", index=False)
        sections[sample] = dict(locations=len(coords), genes=len(table), draws=draws, seed=seed,
                                min_retained=min(retained), max_retained=max(retained))
        print(f"Finished {sample}", flush=True)
    (args.out / "design.json").write_text(json.dumps(dict(
        repeats=args.repeats, grid_width_fraction=1/6, target_deleted_fraction=.2,
        sections=sections, score_interval="2.5th and 97.5th spatial deletion percentiles",
        tail_interval="95% pointwise Clopper-Pearson conditional on fitted count null",
        contrast_interval="Bonferroni difference of two 97.5% pointwise tail intervals",
        bh_envelopes="Sensitivity bounds formed from marginal intervals, not simultaneous CIs"
    ), indent=2) + "\n")


if __name__ == "__main__":
    main()
