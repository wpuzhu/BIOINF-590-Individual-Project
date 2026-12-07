"""Independent-platform check on one measured mouse embryo seqFISH plane."""
import argparse
import hashlib
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

from run_refit_hotspot import matched_scores
from stbench.methods import bh
from stbench.real.io import get_counts

MARKERS = {"Otx2": "midbrain/forebrain", "Gbx2": "hindbrain",
           "Foxa1": "gut endoderm", "Cldn4": "gut endoderm"}
SOURCE = "https://www.nature.com/articles/s41587-021-01006-2"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=199)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    data = anndata.read_h5ad(args.data)
    label = data.obs.celltype_mapped_refined.astype(str)
    keep = (data.obs_names.str.startswith("embryo1_") & data.obs_names.str.endswith("_z2")
            & ~label.str.fullmatch("Low quality", case=False))
    data = data[keep].copy()
    counts, genes, _ = get_counts(data)
    counts = counts.toarray() if sparse.issparse(counts) else np.asarray(counts)
    if not np.isfinite(counts).all() or np.any(counts < 0) or np.any(counts != np.rint(counts)):
        raise ValueError("The analysis requires measured integer counts.")
    exposure = counts.sum(1)
    keep = exposure > 0
    counts = counts[keep]
    detected = (counts > 0).mean(0) >= .05
    genes = np.asarray(genes)[detected]
    ranks, probabilities = matched_scores(
        counts[:, detected], exposure[keep], np.asarray(data.obsm["spatial"])[keep], 2026, args.draws
    )
    table = pd.DataFrame(dict(gene=genes, **ranks, **probabilities))
    eligible = set(genes) & MARKERS.keys()
    rows = []
    for variant, p in probabilities.items():
        score = variant.rsplit(" ", 1)[0]
        ordered = table.sort_values([score, "gene"], ascending=[False, True]).gene.tolist()
        q = bh(p)
        table[f"{variant} BH q"] = q
        calls = set(genes[q <= .10])
        rows.append(dict(variant=variant, eligible=len(eligible),
                         top50=len(set(ordered[:50]) & eligible), top100=len(set(ordered[:100]) & eligible),
                         bh_calls=len(calls), bh_markers=len(calls & eligible)))
    args.out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(args.out / "summary.csv", index=False)
    table.to_csv(args.out / "genes.csv", index=False)
    with args.data.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    (args.out / "design.json").write_text(json.dumps(dict(
        section="embryo1_z2", cells=int(keep.sum()), genes=len(genes), draws=args.draws,
        seed=2026, bh=.10, marker_reference=SOURCE, markers=MARKERS, eligible=sorted(eligible),
        min_detection=.05, sha256=digest, input_url="https://ndownloader.figshare.com/files/26098403"
    ), indent=2) + "\n")


if __name__ == "__main__":
    main()
