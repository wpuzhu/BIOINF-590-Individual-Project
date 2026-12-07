"""Rank overall SVG candidates in one local, raw-count H5AD on CPU."""
import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import sys

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

from run_spatial_resampling import binomial_bounds, rank_values, spatial_masks

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stbench.multiscale_svg import calibrated_moran
from stbench.real.io import get_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-genes", type=int, default=2000)
    parser.add_argument("--min-detection", type=float, default=.05)
    parser.add_argument("--null-draws", type=int, default=199)
    parser.add_argument("--spatial-repeats", type=int, default=40,
                        help="Number of paired spatial block deletions for rank stability")
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    if args.max_genes < 1 or args.null_draws < 1 or not 0 < args.min_detection <= 1:
        parser.error("Use positive gene/draw limits and a detection threshold in (0, 1].")
    if args.spatial_repeats < 2:
        parser.error("--spatial-repeats must be at least two.")
    if args.out.exists():
        parser.error("Choose a new output directory.")

    data = anndata.read_h5ad(args.input)
    counts, genes, source = get_counts(data)
    stored = counts.data if sparse.issparse(counts) else np.asarray(counts)
    if (source.endswith("(non-integer, rounded)") or not np.isfinite(stored).all()
            or np.any(stored < 0) or np.any(stored != np.rint(stored))):
        parser.error("A nonnegative raw integer count matrix is required.")
    coordinates = np.asarray(data.obsm.get("spatial"), dtype=float)
    if coordinates.shape != (data.n_obs, 2) or not np.isfinite(coordinates).all():
        parser.error("Provide finite x/y coordinates in obsm['spatial'].")
    exposure = np.asarray(counts.sum(1)).ravel()
    keep = exposure > 0
    if keep.sum() <= 6:
        parser.error("At least seven locations with positive library sizes are required.")
    counts = counts[keep]
    detections = np.asarray((counts > 0).sum(0)).ravel() / keep.sum()
    totals = np.asarray(counts.sum(0)).ravel()
    eligible = np.flatnonzero(detections >= args.min_detection)
    if not eligible.size:
        parser.error("No genes met the minimum detection threshold.")
    cols = eligible[np.argsort(-totals[eligible], kind="stable")[:args.max_genes]]
    panel = counts[:, cols]
    panel = panel.toarray() if sparse.issparse(panel) else panel
    exposure, coordinates = exposure[keep], coordinates[keep]
    spatial_rng = np.random.default_rng(np.random.SeedSequence([args.seed, 1]))
    try:
        masks = list(spatial_masks(coordinates, spatial_rng, args.spatial_repeats))
    except ValueError as error:
        parser.error(f"Cannot compute spatial rank ranges: {error}")
    score, p = calibrated_moran(panel, exposure, coordinates,
                               np.random.default_rng(args.seed), null_draws=args.null_draws)
    exceedances = np.rint(p * (args.null_draws + 1) - 1).astype(int)
    tail_low, tail_high = binomial_bounds(exceedances, args.null_draws, .05)
    block_ranks = []
    for mask in masks:
        # Rank stability uses the observed statistic and needs no null draws.
        block_score, _ = calibrated_moran(panel[mask], exposure[mask], coordinates[mask],
                                          spatial_rng, null_draws=0)
        block_ranks.append(rank_values(block_score, tie_break=cols))
    block_ranks = np.asarray(block_ranks)
    rank_low, rank_med, rank_high = np.quantile(block_ranks, [.025, .5, .975], axis=0)
    table = pd.DataFrame({"gene": np.asarray(genes)[cols], "feature_index": cols,
                          "detection_fraction": detections[cols], "moran_score": score,
                          "nominal_p": p, "null_exceedances": exceedances,
                          "mc_tail_low": tail_low, "mc_tail_high": tail_high,
                          "spatial_rank_low": rank_low, "spatial_rank_median": rank_med,
                          "spatial_rank_high": rank_high,
                          "top50_frequency": (block_ranks <= 50).mean(0),
                          "top100_frequency": (block_ranks <= 100).mean(0)})
    table = table.sort_values(["moran_score", "feature_index"], ascending=[False, True])
    table.insert(0, "rank", np.arange(1, len(table) + 1))
    with args.input.open("rb") as handle:
        checksum = hashlib.file_digest(handle, "sha256").hexdigest()
    args.out.mkdir(parents=True, exist_ok=False)
    table.to_csv(args.out / "svg_candidates.csv", index=False)
    (args.out / "manifest.json").write_text(json.dumps(dict(
        input=str(args.input), sha256=checksum, count_source=source, locations=int(keep.sum()),
        genes=len(table), seed=args.seed, min_detection=args.min_detection, max_genes=args.max_genes,
        null_draws=args.null_draws, minimum_nominal_p=1 / (args.null_draws + 1),
        spatial_repeats=args.spatial_repeats, target_deleted_fraction=.20,
        grid_width_fraction=1/6, spatial_seed_sequence=[args.seed, 1],
        spatial_retained_fraction_range=[min(mask.mean() for mask in masks),
                                         max(mask.mean() for mask in masks)],
        spatial_rank_quantiles=[.025, .5, .975], mc_tail_confidence=.95,
        device="CPU", numpy=np.__version__, anndata=version("anndata")), indent=2) + "\n")


if __name__ == "__main__":
    main()
