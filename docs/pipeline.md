# CPU pipeline for overall SVGs

**Raw counts and spot coordinates → exposure and gene filtering → depth-adjusted residuals → spatial scores and simulated null → ranked candidates.** Refit Moran is the current lead. Use the [optimization report](svg-optimization.md) for the evidence and the [literature review](literature.md) for external comparators.

## Run a local section

From `spatial_benchmark/`, use Python 3.11 or newer with NumPy, SciPy, pandas, scikit-learn and AnnData installed. The script reads a local H5AD, runs on CPU, and needs no network access once the dependencies and file are present.

```bash
python scripts/predict_refit_moran.py data/DLPFC_151673.h5ad \
  --max-genes 1000 --null-draws 199 --out results/new_section
```

1. Read raw nonnegative integer counts and two-dimensional `obsm["spatial"]` coordinates. Prefer the counts layer or raw matrix when present. Drop zero-library locations. The script requires no region labels.
2. Compute spot totals from the full count matrix. Keep genes detected in at least 5% of remaining spots by default, and cap the panel by total count. The gene screen and spot totals are held fixed for calibration. The output describes the tested panel.
3. Fit the expected count under constant relative abundance, using the spot total as exposure. Fit separate dispersions above and below median exposure, then standardize deviations by the fitted count variance.
4. Compute positive spatial autocorrelation on the six-neighbor graph. Draw synthetic counts from the fitted negative-binomial null and refit the mean and dispersion on each draw. Report the fraction of simulated scores exceeding or equaling the observed score, with a plus-one correction.
5. Refine p-values in two stages: genes whose pooled stratified p-value is at most 0.01 get 1,999 more refitted draws and an exact parametric-bootstrap p-value (`--refine-draws 0` turns this off). See [calibrated BH calls](null-refinement.md).
6. Export `svg_candidates.csv` with score, rank, per-gene `nominal_p`, `p_two_stage`, `bh_q_two_stage`, `refined` and detection fraction, and `manifest.json` with the input checksum, settings and p-value floors. Rankings are the primary deliverable on real tissue. A nominal p-value is model-dependent; 199 draws alone give a minimum of 0.005, the second stage 0.0005. Gene filtering and the use of total counts as exposure are additional assumptions.

## Verify an improvement

```bash
python -m unittest discover -s tests
python scripts/run_null_refinement.py --out results/reproduce_null_refinement
```

The null-refinement run pairs all p-value methods on identical simulated spots and genes. Use average precision and pattern-specific recall at a known-truth cutoff to study ranking. Use the fixed 10% Benjamini–Hochberg procedure and all-null tissues to study decisions. Treat repeated conditions from one seed as paired observations. Use adjacent-section overlap for technical agreement, and independent donors for biological reproducibility.

The [domain-marker workflow](../spatial_benchmark/FRAMEWORK.md) addresses a different question and has its own tests and saved results.
