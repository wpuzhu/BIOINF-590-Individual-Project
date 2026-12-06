"""Matched, truth-free ranking comparisons across three DLPFC donor pairs."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from predict_svg import score_section
from stbench.multiscale_svg import calibrated_moran
from stbench.real.io import get_counts

PAIRS = (("151507", "151508"), ("151669", "151670"), ("151673", "151674"))
NOVAE = "https://huggingface.co/datasets/prism-oncology/novae/resolve/main/human/brain"
ST_DATASETS = ("https://huggingface.co/datasets/han-shu/st_datasets/resolve/"
               "1027c607bd43acd75cefc1b6911286b132483eb0/DLPFC")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sections = {}
    shared = None
    provenance = {}
    for sample in itertools.chain.from_iterable(PAIRS):
        path = args.data / f"DLPFC_{sample}.h5ad"
        data = anndata.read_h5ad(path)
        counts, genes, source = get_counts(data)
        stored = counts.data if sparse.issparse(counts) else np.asarray(counts)
        if not np.isfinite(stored).all() or (stored < 0).any() or (stored != np.rint(stored)).any():
            raise ValueError(f"{sample} requires raw integer counts")
        exposure = np.asarray(counts.sum(1)).ravel()
        keep = exposure > 0
        counts = counts[keep]
        genes = pd.Index(genes)
        if not genes.is_unique:
            raise ValueError(f"{sample} has duplicate feature identifiers")
        detect = np.asarray((counts > 0).mean(0)).ravel()
        eligible = set(genes[detect >= .05])
        shared = eligible if shared is None else shared & eligible
        sections[sample] = (counts, genes, exposure[keep], np.asarray(data.obsm["spatial"])[keep])
        with path.open("rb") as handle:
            checksum = hashlib.file_digest(handle, "sha256").hexdigest()
        archive = NOVAE if sample in PAIRS[-1] else ST_DATASETS
        provenance[sample] = dict(
            sha256=checksum, source=source, locations=int(keep.sum()), url=f"{archive}/{path.name}"
        )
    genes = sorted(shared)
    if len(genes) < 200:
        raise ValueError("At least 200 shared genes are required for the declared list sizes")
    args.out.mkdir(parents=True, exist_ok=False)
    rankings = {}
    for sample, (counts, index, exposure, coords) in sections.items():
        panel = counts[:, index.get_indexer(genes)]
        if sparse.issparse(panel):
            panel = panel.toarray()
        x = np.log1p(1e4 * panel / exposure[:, None])
        individual, old = score_section(x, coords)
        # Ranking uses only the observed score. One draw avoids an unnecessary
        # full null run and the p-value is deliberately discarded.
        refit, _ = calibrated_moran(panel, exposure, coords, np.random.default_rng(0), null_draws=1)
        frame = pd.DataFrame({"gene": genes, "log_moran": individual[:, 0],
                              "prior_ensemble": old, "refit_moran": refit})
        # Use a finite sentinel below the normalized-rank range for constant genes.
        frame.replace(-np.inf, -1., inplace=True)
        frame.to_csv(args.out / f"ranks_{sample}.csv", index=False)
        rankings[sample] = {
            name: frame.sort_values([name, "gene"], ascending=[False, True]).gene.tolist()
            for name in frame.columns[1:]
        }
        print(f"{sample}: {len(frame)} matched genes", flush=True)
    rows = []
    for a, b in itertools.combinations(sections, 2):
        for method in rankings[a]:
            for k in (25, 50, 100, 200):
                overlap = len(set(rankings[a][method][:k]) & set(rankings[b][method][:k]))
                rows.append(dict(section_a=a, section_b=b, same_donor=(a, b) in PAIRS,
                                 method=method, k=k, overlap=overlap, jaccard=overlap/(2*k-overlap)))
    pd.DataFrame(rows).to_csv(args.out / "overlap.csv", index=False)
    (args.out / "manifest.json").write_text(json.dumps(dict(
        pairs=PAIRS, genes=len(genes), section_inputs=provenance,
        normalization="full-library exposure for all methods", numpy=np.__version__,
        note="Ranking-only evaluation. No FDR or accuracy estimates on measured tissue."
    ), indent=2) + "\n")


if __name__ == "__main__":
    main()
