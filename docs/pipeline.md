# CPU pipeline for overall SVGs

**Raw counts and spot coordinates → exposure and gene filtering → depth-adjusted residuals → spatial scores and simulated null → ranked candidates.** This command uses two depth strata and refitted calibration. Benchmark comparisons also include simpler fixed-fit variants and classical log-Moran. Use the [optimization report](svg-optimization.md) for the evidence and the [literature review](literature.md) for external comparators.

## Run a local section

From `spatial_benchmark/`, use Python 3.11 or newer with NumPy, SciPy, pandas, scikit-learn and AnnData installed. The script reads a local H5AD, runs on CPU, and needs no network access once the dependencies and file are present.

```bash
python scripts/predict_refit_moran.py data/DLPFC_151673.h5ad \
  --max-genes 1000 --null-draws 199 --spatial-repeats 40 --out results/new_section
```

1. Read raw nonnegative integer counts and two-dimensional `obsm["spatial"]` coordinates. Prefer the counts layer or raw matrix when present. Drop zero-library locations. The script requires no region labels.
2. Compute spot totals from the full count matrix. Keep genes detected in at least 5% of remaining spots by default, and cap the panel by total count. The gene screen and spot totals are held fixed for calibration. The output describes the tested panel.
3. Fit the expected count under constant relative abundance, using the spot total as exposure. Fit separate dispersions above and below median exposure, then standardize deviations by the fitted count variance.
4. Compute positive spatial autocorrelation on the six-neighbor graph. Draw synthetic counts from the fitted negative-binomial null and refit the mean and dispersion on each draw. Report the fraction of simulated scores exceeding or equaling the observed score, with a plus-one correction.
5. Recompute observed rankings after 40 spatial block deletions. Keep the gene panel fixed, target 20% spot removal each time, and rebuild the neighborhood graph using the retained spots.
6. Export a single `svg_candidates.csv` and the input checksum and settings in `manifest.json`. The CSV includes the original score, rank, nominal p-value and detection fraction, plus these fields.

| Fields | Interpretation |
|---|---|
| `spatial_rank_low`, `spatial_rank_median`, `spatial_rank_high` | The 2.5th, 50th and 97.5th percentiles of each gene's ranks across the block deletions. Smaller ranks mean stronger spatial scores. |
| `top50_frequency`, `top100_frequency` | The fraction of block deletions in which the gene ranks in the top 50 or 100 of the fixed panel. |
| `null_exceedances`, `mc_tail_low`, `mc_tail_high` | Null scores at least as large as the observed score and a pointwise 95% Clopper–Pearson interval for the conditional null tail probability. The interval quantifies Monte Carlo precision using the counts before the plus-one p-value correction. |

The spatial ranges summarize within-section stability. The Monte Carlo interval describes simulation uncertainty under the fitted null. Neither estimates the probability that a gene is spatial or provides a donor-level confidence interval. The nominal p-value remains model-dependent, and 199 draws give a minimum of 0.005. [Spatial resampling study](spatial-resampling.md)

## Verify an improvement

```bash
python -m unittest discover -s tests
python scripts/run_focal_audit.py --out results/reproduce_focal_audit
```

The focal audit pairs two methods on identical simulated spots and genes. Use average precision and pattern-specific recall at a known-truth cutoff to study ranking. Use the fixed 10% Benjamini–Hochberg procedure and all-null tissues to study decisions. Treat repeated conditions from one seed as paired observations. Use adjacent-section overlap for technical agreement, and independent donors for biological reproducibility.

The [domain-marker workflow](https://github.com/wpuzhu/BIOINF-590-Individual-Project/blob/domain-svg-extension/spatial_benchmark/FRAMEWORK.md) addresses a different question and has its own tests and saved results.
