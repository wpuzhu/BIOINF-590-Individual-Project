# External simulations: labeled panels and cortex resampling

[Current results](../../overview/README.md) · [Reproduction guide](../../README.md)

[Follow-up: unrestricted versus restricted reserve](unrestricted.md)

[All totals](totals.csv) · [Per-section results, including all draws](runs.zip)

The earlier SRTsim analysis used synthetic patterns. Here we start from measured cortex. The second experiment reanalyzes four published scDesign3 simulations with known labels. We compare the same nine individual scores and 18 generalist–specialist combinations under two ranking rules, without tuning on either dataset.

## Cortex: resampling measured patterns

Each of six DLPFC sections contributes 500 locations, 256 genes and 11 reference markers. At 20 genes per section with the original full-library exposure, the following counts are out of 66 marker-section occurrences. The last column measures the change from residual Moran across ten draws, each summed over six sections.

| Ranking | Measured | SRTsim mean | Range of changes |
|---|---:|---:|---:|
| Moran |48|47.0|0|
| Full + Quadratic |49|47.9|−1 to +4|
| Full + Fourier |41|41.9|−8 to −4|
| Full + Scan |44|44.3|−4 to −2|

Full Fourier fusion added 3.3 reference markers but displaced 8.4 on average. Reserving slots instead changed recovery by only +0.2. Quadratic's small gain was less consistent. An unlisted gene may be spatial, so displacement measures the cost to reference recovery, not false discoveries.

We ran fit_nb_optim and srtsim_count_single from [SRTsim](https://doi.org/10.1186/s13059-023-02879-z), using NB marginals without extra zeros and random tie breaking. All 1,536 fits converged. The generator sorts fresh counts into each gene's measured location ranks. This preserves much of the original signal and potentially technical artifacts. Draws share templates; they are neither independent tissues nor a test of specificity. Original depth is a fixed proxy, not a known simulation offset. We also evaluated equal exposure.

## Published scDesign3 panels: known labels

At full depth the top fifth of each panel gives 54 slots across Visium breast (20), Slide-seqV2 hippocampus (4), Xenium colon (20) and MERFISH cortex (10). With library exposure, Hotspot recovered 38 positives and full fusion with Scan recovered 45 (12 gained, 5 lost), tying Moran alone. Under constant exposure Hotspot already recovered 53 and fusion recovered 52. At quarter depth the changes were +4 and −1. This contrast depends on baseline performance and ceiling effects. Library totals include tested features; neither proxy is guaranteed to recover the generating exposure.

Each panel contains a null and one positive copy per template, cycling through four strengths. Labels describe generated variation, not validated tissue markers. Small panels, shared templates and one thinning limit generalization. Totals weight larger lists more heavily. Inspect individual sections before interpreting gains.

## Calculation and reproduction

We rank genes by percentile within each panel. Full fusion uses 70% of the higher percentile and 30% of the average. Reserve takes round(K/8) specialist favorites from the generalist's top half and fills from the generalist without duplicates. Rounding ties to even gives zero slots at K=4. Ties use a fixed shuffled order. Wave is directional Fourier. The CSV net column is gained minus lost; replaced counts all entrants. Draw 0 in cortex.csv is measured. Totals sum sections before averaging draws. K is per section; percentages apply only to scDesign3. The baseline_AP field is for the individual baseline only.

From the parent extension working directory, prepare inputs as in the [parent instructions](../README.md) through comparison.py. Extract the four files in design.json from [simulation_data.zip](https://zenodo.org/records/18193366) into one directory. The script checks SHA-256. Use [SRTsim 0.99.7](https://github.com/cran/SRTsim) R sources.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
Rscript external/cortex_srt.R /path/to/SRTsim/R
python external/bench.py cortex
python external/bench.py scDesign3 /path/to/extracted/files
python external/summarize.py
```

To reproduce only totals, unpack runs.zip into external/ and run the last command.
