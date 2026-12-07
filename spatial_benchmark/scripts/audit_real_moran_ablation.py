"""Apply the matched dispersion/refitting ablation to measured DLPFC."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

from audit_refit_donors import PAIRS
from run_refit_hotspot import matched_scores
from stbench.methods import bh
from stbench.real.io import get_counts


def assess_section(data_dir, ranks_dir, out, sample, donor, reference, draws):
    data = anndata.read_h5ad(data_dir / f"DLPFC_{sample}.h5ad")
    counts, genes, _ = get_counts(data)
    reference_ranks = pd.read_csv(ranks_dir / f"ranks_{sample}.csv")
    panel = reference_ranks.gene.tolist()
    cols = pd.Index(genes).get_indexer(panel)
    if (cols < 0).any():
        raise ValueError(f"Missing panel features in {sample}")
    exposure = np.asarray(counts.sum(1)).ravel()
    keep = exposure > 0
    counts = counts[keep][:, cols]
    coords = np.asarray(data.obsm["spatial"])[keep]
    tables = []
    for start in range(0, len(panel), 400):
        batch = counts[:, start:start + 400]
        if sparse.issparse(batch):
            batch = batch.toarray()
        scores, p_values = matched_scores(batch, exposure[keep], coords, int(sample) + start, draws)
        tables.append(pd.DataFrame({"gene": panel[start:start + 400], **scores, **p_values}))
    table = pd.concat(tables, ignore_index=True)
    selected = {}
    rows = []
    for variant in [name for name in p_values]:
        q = bh(table[variant].to_numpy())
        table[f"{variant} BH q"] = q
        selected[variant] = set(table.loc[q <= .10, "gene"])
        score = variant.rsplit(" ", 1)[0]
        ordered = table.sort_values([score, "gene"], ascending=[False, True]).gene.tolist()
        for name, entry in reference.items():
            eligible = set(entry["genes"]) & set(panel)
            rows.append(dict(sample=sample, donor=donor, variant=variant, reference=name,
                             eligible=len(eligible), top50=len(eligible & set(ordered[:50])),
                             top100=len(eligible & set(ordered[:100])),
                             bh_calls=len(selected[variant]),
                             bh_markers=len(eligible & selected[variant])))
    overlaps = []
    for fixed, other in (("Moran 1 strata fixed", "Moran 1 strata refit"),
                         ("Moran 2 strata fixed", "Moran 2 strata refit"),
                         ("Moran 1 strata fixed", "Moran 2 strata fixed"),
                         ("Moran 1 strata refit", "Moran 2 strata refit")):
        a, b = selected[fixed], selected[other]
        overlaps.append(dict(sample=sample, a=fixed, b=other, shared=len(a & b),
                             only_a=len(a - b), only_b=len(b - a)))
    table.to_csv(out / f"genes_{sample}.csv", index=False)
    print(f"Finished {sample}", flush=True)
    return rows, overlaps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ranks", type=Path, default=Path("results/refit_donor_audit"))
    parser.add_argument("--reference", type=Path, default=Path("configs/dlpfc_marker_reference_expanded.json"))
    parser.add_argument("--draws", type=int, default=199)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if min(args.draws, args.workers) < 1:
        parser.error("draws and workers must be positive")
    reference = json.loads(args.reference.read_text())
    args.out.mkdir(parents=True, exist_ok=False)
    rows, overlaps = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(assess_section, args.data, args.ranks, args.out,
                            sample, donor, reference, args.draws)
                for donor, pair in enumerate(PAIRS, 1) for sample in pair]
        for job in jobs:
            a, b = job.result()
            rows.extend(a)
            overlaps.extend(b)
    pd.DataFrame(rows).to_csv(args.out / "by_section.csv", index=False)
    pd.DataFrame(overlaps).to_csv(args.out / "call_overlap.csv", index=False)
    design = dict(draws=args.draws, bh_level=.10, reference=reference,
                  input_manifest=json.loads((args.ranks / "manifest.json").read_text()),
                  p_floor=1 / (1 + args.draws), batch_size=400, seed="sample + batch_start")
    (args.out / "design.json").write_text(json.dumps(design, indent=2) + "\n")


if __name__ == "__main__":
    main()
