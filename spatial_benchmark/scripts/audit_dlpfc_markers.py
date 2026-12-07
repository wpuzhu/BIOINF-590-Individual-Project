"""Evaluate predeclared positive references at matched real-tissue list sizes."""
import argparse
import json
from pathlib import Path
import re

import anndata
import pandas as pd

METHODS = ("log_moran", "prior_ensemble", "refit_moran")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--reference", type=Path, default=Path("configs/dlpfc_marker_reference.json"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    reference = json.loads(args.reference.read_text())
    donor_pairs = json.loads((args.ranks / "manifest.json").read_text())["pairs"]
    rows, detail, controls = [], [], []
    for donor, samples in enumerate(donor_pairs, 1):
        for sample in samples:
            frame = pd.read_csv(args.ranks / f"ranks_{sample}.csv")
            if not frame.gene.is_unique or len(frame) < 100:
                raise ValueError(f"Invalid common gene panel for {sample}")
            data = anndata.read_h5ad(args.data / f"DLPFC_{sample}.h5ad", backed="r")
            metadata = data.var.astype(str).apply(lambda col: col.str.fullmatch(
                r"(?i)negative[ _-]*(?:control|probe)|blank[ _-]*(?:control|probe)|antisense|unassigned"))
            name_hits = [name for name in data.var_names if re.match(
                r"(?i)^(?:blank|negative[ _-]*control|neg[ _-]*probe|negcontrol)(?:[ _-]|\d|$)", name)]
            controls.append(dict(sample=sample, features=data.n_vars, feature_columns=list(data.var.columns),
                                 candidate_control_names=name_hits,
                                 candidate_control_metadata=int(metadata.any(axis=1).sum())))
            data.file.close()
            for method in METHODS:
                ordered = frame.sort_values([method, "gene"], ascending=[False, True])
                positions = dict(zip(ordered.gene, range(1, len(ordered) + 1)))
                for panel, entry in reference.items():
                    hits = {gene: positions.get(gene) for gene in entry["genes"]}
                    eligible = sum(rank is not None for rank in hits.values())
                    for gene, rank in hits.items():
                        detail.append(dict(donor=donor, sample=sample, method=method, panel=panel,
                                           gene=gene, region=entry["genes"][gene], rank=rank))
                    for k in (50, 100):
                        recovered = sum(rank is not None and rank <= k for rank in hits.values())
                        rows.append(dict(donor=donor, sample=sample, method=method, panel=panel,
                                         k=k, panel_size=len(hits), eligible=eligible, recovered=recovered))
    args.out.mkdir(parents=True, exist_ok=False)
    results = pd.DataFrame(rows)
    results.to_csv(args.out / "by_section.csv", index=False)
    results.groupby(["panel", "method", "k"], as_index=False)[["eligible", "recovered"]].sum().to_csv(
        args.out / "summary.csv", index=False)
    results.groupby(["donor", "panel", "k", "method"], as_index=False)[["recovered", "eligible"]].sum().to_csv(
        args.out / "by_donor.csv", index=False)
    pd.DataFrame(detail).to_csv(args.out / "marker_ranks.csv", index=False)
    (args.out / "control_inventory.json").write_text(json.dumps(controls, indent=2) + "\n")


if __name__ == "__main__":
    main()
