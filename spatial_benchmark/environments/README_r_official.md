# Official R benchmark environment

Linux x86-64 CPU, R 4.4.3, nnSVG 1.17.1 from pinned official source, BRISC 1.0.6,
SPARK 1.1.1 compiled from commit `a8b4bf27b804604dfda53da42992f100b8e4e727`.
The conda lock supplies a base Bioconductor 3.20 environment (including nnSVG 1.10.0); the final nnSVG source installation below overrides that older package.
These are recorded versions, not claims to use the newest Bioconductor release.

```bash
micromamba create -p ./r-env --file spatial_benchmark/environments/r_official_linux64.explicit.txt
# SPARK source is not included in the conda lock:
git clone https://github.com/xzhoulab/SPARK.git /tmp/SPARK-official
git -C /tmp/SPARK-official checkout a8b4bf27b804604dfda53da42992f100b8e4e727
PATH="$PWD/r-env/bin:$PATH" R CMD INSTALL /tmp/SPARK-official
git clone https://github.com/lmweber/nnSVG.git /tmp/nnSVG-official
git -C /tmp/nnSVG-official checkout b32f6cffa1eb177a43c7f41c8cf812031317435d
mkdir -p ./nnsvg-library
./r-env/bin/R CMD INSTALL -l "$PWD/nnsvg-library" /tmp/nnSVG-official
export R_LIBS_USER="$PWD/nnsvg-library"
```

Python uses the project's requirements plus `anndata`, `hotspotsc`, `statsmodels`.
Exact observed Python/R versions are saved with the results.
Run Python from its existing environment: prepending R's conda environment to PATH
can select a different Python without numpy. Pass the absolute `Rscript` path instead.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python spatial_benchmark/scripts/run_r_official_benchmark.py \
 --out spatial_benchmark/results/r_official_benchmark/simulation_final \
 --rscript "$PWD/r-env/bin/Rscript" --threads 1 --seeds 4 --draws 999
python spatial_benchmark/scripts/summarize_r_official.py spatial_benchmark/results/r_official_benchmark/simulation_final
```

Resuming verifies the input hash and statistical design before loading completed method outputs. Thread-count changes are retained in the case thread history and per-method timing metadata. Use serial R execution; concurrent jobs need roughly 0.8–1 GB RAM each. Reduce concurrent processes on memory-limited machines.
An R failure is saved explicitly and is never replaced by p=1. `work/` holds intermediate
CSV matrices and R logs and is ignored by Git. Counts remain in the ignored `data_cache/`.
The recovered six H5AD files must match `results/refit_donor_audit/manifest.json`.

Castl core aggregation uses pinned upstream `Castl/castl.py` at
`32310aea350be40da4752cd6aeca3365228c70be` and verifies its SHA256 against software.json.
Only the official `rank_agg` and `pval_agg` functions are evaluated. QS enrichment and
Stabl/artificial-negative refitting are distinct modes and are not implied by these results.
