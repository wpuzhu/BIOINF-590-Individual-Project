"""Run the Experiment B factorial on Li et al.'s published scDesign3 inputs."""
import argparse
import sys
import hashlib
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import average_precision_score

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from run_refit_hotspot import matched_scores
from stbench.methods import bh, knn_weights, morans_i

FILES = (
    "19_10x_Visium_Human_Breast_Cancer.h5ad",
    "24_slide_seqv2_Mouse_Hippocampus.h5ad",
    "32_10x_Xenium_Human_Colon_Cancer.h5ad",
    "34_MERFISH_Human_cortex.h5ad",
)
LEVELS = (.05, .20, .50, 1.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--exposure", choices=("library", "constant"), default="library")
    parser.add_argument("--log-moran-only", action="store_true",
                        help="Compute only the classical log-Moran baseline")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows, ranks, provenance = [], [], {}
    for seed, name in enumerate(FILES, 20261208):
        rng = np.random.default_rng(seed)
        path = args.data / name
        data = anndata.read_h5ad(path)
        matrix = data.layers["counts"]
        exposure = np.asarray(matrix.sum(1)).ravel()
        spots = np.flatnonzero(exposure > 0)
        spots = np.sort(rng.choice(spots, min(1000, len(spots)), replace=False))
        xy = np.asarray(data.obsm["spatial"])[spots]
        labels = data.var.spatial_var.astype(float).to_numpy()
        groups = data.var.groupby("gene", sort=True).indices
        null_cols, positive_cols = [], []
        for i, group in enumerate(rng.permutation(sorted(groups))):
            ids = groups[group]
            null_cols.append(int(ids[labels[ids] == 0].item()))
            positive_cols.append(int(ids[np.isclose(labels[ids], LEVELS[i % len(LEVELS)])].item()))
        with path.open("rb") as handle:
            checksum = hashlib.file_digest(handle, "sha256").hexdigest()
        provenance[name] = dict(seed=seed, sha256=checksum, locations=len(spots),
                                available_locations=data.n_obs, null_features=len(null_cols))
        for all_null in (False, True):
            cols = np.array(null_cols if all_null else null_cols + positive_cols)
            panel = matrix[spots][:, cols]
            counts = panel.toarray() if sparse.issparse(panel) else panel
            if (not np.isfinite(counts).all() or (counts < 0).any()
                    or (counts != np.rint(counts)).any()):
                raise ValueError(f"Invalid integer count layer in {name}")
            for depth in (1., .25):
                sample = counts if depth == 1 else rng.binomial(counts.astype(np.int64), depth)
                e = exposure[spots] * depth
                if args.exposure == "constant":
                    e = np.full(len(spots), e.mean())
                observed, probs = ({}, {}) if args.log_moran_only else matched_scores(sample, e, xy, seed, 199)
                log = np.log1p(1e4 * sample / e[:, None])
                observed["Log Moran"], probs["Log Moran"] = morans_i(log, knn_weights(xy))
                truth = labels[cols] > 0
                info = dict(dataset=name.removesuffix(".h5ad"), depth=depth, all_null=all_null,
                            genes=len(cols), positives=int(truth.sum()))
                for method, score in observed.items():
                    if truth.any():
                        ranks.append(dict(info, method=method, ap=average_precision_score(truth, score)))
                for method, p in probs.items():
                    selected = bh(p) <= .10
                    calls = int(selected.sum())
                    false = int((selected & ~truth).sum())
                    rows.append(dict(info, method=method, calls=calls, false_calls=false,
                                     realized_fdp=false/max(calls, 1),
                                     recall=(calls-false)/truth.sum() if truth.any() else np.nan,
                                     marginal_null_rate=float((p[~truth] <= .05).mean())))
        print(f"Finished {name}", flush=True)
    pd.DataFrame(rows).to_csv(args.out / "calling.csv", index=False)
    pd.DataFrame(ranks).to_csv(args.out / "ranking.csv", index=False)
    (args.out / "design.json").write_text(json.dumps(dict(
        source="https://zenodo.org/records/18193366",
        log_offset="same as residual", input_files=provenance, draws=199, bh_level=.10, positive_strengths=LEVELS,
        exposure=("full synthetic count-layer totals scaled with depth"
                  if args.exposure == "library" else "constant mean synthetic library size"),
        panel="zero spatial variance copy and one positive copy per template; zero copies only for all-null",
        depths=[1, .25]), indent=2) + "\n")


if __name__ == "__main__":
    main()
