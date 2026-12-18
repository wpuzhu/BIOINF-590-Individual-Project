# Reproducing the SVG benchmark

[Home](../README.md) · [Results and definitions](overview/README.md)

## 1. Rebuild the comparison tables

From the repository root with Python and pandas, run:

```bash
python spatial_benchmark/overview/build.py
```

This reads the committed summary CSVs. No tissue downloads, model fitting or R installation are required.

## 2. Recalculate summaries from individual runs

Work in `spatial_benchmark/extension/` on a clean copy. Extract [runs.zip](extension/external/runs.zip) and [reserve_grid.zip](extension/external/reserve_grid.zip) into its external/ subdirectory. Keep the committed sections.csv alongside the extension scripts.

```bash
python external/summarize.py
python external/free_summary.py panels cortex scDesign3
python ../overview/build.py
```

These commands rewrite summaries and the reserve archive. They check individual run counts and the original restricted results.

## 3. Rerun models from inputs

1. [Core benchmark](extension/README.md): prepare the data, Python and R environments, run the detectors and save scores. Keep the external/ subdirectory with the scripts in the same working directory.
2. [External simulation](extension/external/README.md): prepare the four scDesign3 inputs and generate cortex resamples. Use the SRTsim R source directory for cortex_srt.R.
3. [Reserve comparison](extension/external/unrestricted.md): run the three panel groups and regenerate the fraction grid. Use the same input and score files as steps 1 and 2.
4. Rebuild the overview from the updated extension directory. If working outside this checkout, pass that directory as the first argument to overview/build.py.

## Earlier depth and robustness experiments

[Five checks](../docs/study.md) · [Initial audit and setup](audit/README.md)

Run the commands in audit/README.md from audit/ first (including tissue_check.py, which generates the local marker and region files). Then run:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python robustness.py
```

Outputs: paired.csv, independent.csv, independent_trials.csv, rotation.csv, rotation_trials.csv, budgets.csv and regional_contrasts.csv. The new checks require only NumPy, pandas, SciPy, scikit-learn and the parent stbench module once audit inputs exist. Use fresh output directories for older runners. Do not commit downloaded count matrices.

## Supporting analyses

- [External pilot](../docs/external-moran-ablation.md) and [17-section semi-synthetic controls](../docs/real-benchmark.md)
- [R setup](environments/README_r_official.md) and [recovered outputs](results/r_official_benchmark/recovery/README.md)
- [Historical methods and reproduction index](../docs/history.md)
