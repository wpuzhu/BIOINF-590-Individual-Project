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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stbench.methods import bh
from stbench.refit_null import RefitMoran, per_gene_p, two_stage_p
from stbench.real.io import get_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-genes", type=int, default=2000)
    parser.add_argument("--min-detection", type=float, default=.05)
    parser.add_argument("--null-draws", type=int, default=199)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--refine-draws", type=int, default=1999,
                        help="second-stage draws for genes whose pooled p-value passes --screen (0 = skip)")
    parser.add_argument("--screen", type=float, default=0.01)
    args = parser.parse_args()
    if args.max_genes < 1 or args.null_draws < 1 or not 0 < args.min_detection <= 1:
        parser.error("Use positive gene/draw limits and a detection threshold in (0, 1].")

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
    rng = np.random.default_rng(args.seed)
    model = RefitMoran(panel, exposure[keep], coordinates[keep])
    null = model.draws(rng, args.null_draws)
    score, p = model.observed, per_gene_p(model.observed, null)
    columns = {"gene": np.asarray(genes)[cols], "feature_index": cols,
               "detection_fraction": detections[cols], "moran_score": score, "nominal_p": p}
    if args.refine_draws > 0:
        # Two-stage null: pooled screen, then an exact refit bootstrap for screened genes.
        p2, _, screened = two_stage_p(model, rng, R=args.refine_draws, screen=args.screen, null=null)
        columns.update(p_two_stage=p2, bh_q_two_stage=bh(p2), refined=np.isin(np.arange(len(cols)), screened))
    table = pd.DataFrame(columns)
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
        refine_draws=args.refine_draws, screen=args.screen,
        minimum_two_stage_p=(1 / (args.refine_draws + 1)) if args.refine_draws > 0 else None,
        device="CPU", numpy=np.__version__, anndata=version("anndata")), indent=2) + "\n")


if __name__ == "__main__":
    main()
