# Archived research directions

[Current results](../spatial_benchmark/overview/README.md) · [Reproduction guide](../spatial_benchmark/README.md)

Superseded by [the five-round analysis](study.md). Retained for reproducibility only.

# From depth confounding to selective SVG discovery

[Home](../README.md) · [Reproduction index](../spatial_benchmark/README.md)

These six steps describe the earlier presentation order. Experiment letters in older documents are local to those studies. AP is average precision; FDP is the fraction of selected genes that are false, set to zero for no calls. FDR is expected FDP. Top-k lists spend a fixed budget and carry no FDR guarantee.

### 1. Begin with an ambiguity in measured tissue

On the same 256 genes and 500 sampled spots per section, raw SPARK-X made 766 calls across six DLPFC sections versus 140 with a depth covariate. [Case metrics](../spatial_benchmark/results/r_official_benchmark/recovery/case_metrics.csv)

If expected counts equal exposure times expression rate, constant rate can coexist with spatial counts. Neither count tells us which list is correct. Full-library totals can reflect cell density and composition. Show the depth map alongside a raw and adjusted expression map; repeat with independent exposure controls where available.

### 2. Isolate the mechanism

In the [A–D study](../spatial_benchmark/abcd/README.md), rearranging the same depth values from a shuffled map to a gradient at strength 1 changed panels with any raw local call from 1/12 to 12/12. Known exposure reduced that to 0/12. Under smooth exposure error, local mean FDP reached .817 vs .057 for known exposure.

This is a conditional Poisson experiment. The oracle matches the generator. Compare identical error magnitudes permuted across space, then repeat with correlated negative-binomial noise. A and B do not establish that spatial depth in real tissue is technical.

### 3. Separate score, calibration and decision

In a [matched log-statistic ablation](r-benchmark-local-checkpoint.md), changing only calibration left AP at .729 but reduced mean FDP from .667 to .075. In [small-sample null tests](sensitivity-analyses.md) at 100 spots, fixed-fit tails rejected 2.7–3.1% at 5%, refit 4.6–5.5%. Refitting changes simulated tails, not the observed ordering. The earlier R grid survives as summary evidence; see [recovered controls](../spatial_benchmark/results/r_official_benchmark/recovery/README.md) for available reruns.

Under A–D's mixed alternative, adding a raw test to the adjusted combination barely changed AP (.958 to .942) but raised mean FDP (.096 to .798). This illustrates a target mismatch, not a universal failure of Cauchy aggregation. Evaluate tail resolution and dependence before claiming control.

### 4. Try to break the conclusion

[Public synthetic inputs](external-moran-ablation.md) reversed the internal ranking: log Moran AP .729 vs one-dispersion residual .710. Mean FDP was .201 vs .332 fixed, both above .10. Library totals may track the simulated biology. Compare known and estimated offsets on the same generated counts.

The [17-section benchmark](real-benchmark.md) combines measured profiles with permutations and injected labels. Depth-decile shuffling yielded reported call fractions of 67% for raw SPARK-X and 12% with a covariate. Deciles preserve some composition as well as depth. This is a stress test, not FDR on unmodified tissue. SpatialDE and Hotspot normal were competitive on injections; coverage and seeds differ. Screen members on separate sections before evaluating them. Do not equate Hotspot normal with the DANB model below.

### 5. Identify the cost of a missed pattern

[Matched negative-binomial panels](../spatial_benchmark/specialists/README.md) use tissue geometry. At top 40, trend recovered 84.2% of gradients but 8.3% of waves; scan recovered 95% of patches. The best pair gained .0073 utility on development, below the .01 threshold, so the baseline stayed Hotspot. Six-way mean ranks gave AP .734 vs .769 for Hotspot on held-out seeds.

[Directional follow-up](../spatial_benchmark/specialists/reserve.csv): across 30 new panels the specialist gained 15 waves and displaced three layers and one patch. With no waves it displaced three gradients. The latter panels had fewer positives. Replace waves with equally strong nonperiodic signals in a paired design; test activation on unseen geometries. A small net gain does not justify an automatic quota.

### 6. Return to tissue

[Full DLPFC](real-data-results.md) compares 5,913 genes; the reduced enriched panel uses 256 genes. On the latter, [adjusted SPARK-X plus log Moran](../spatial_benchmark/abcd/tissue.csv) recovered 61/66 top-50 marker appearances vs 58 each. At top 20 the three-method ranking led. The directional reserve gave no marker gain over Hotspot.

The 66 appearances share 11 markers and three donors. Neither incomplete markers nor [deletion stability](spatial-resampling.md) supply true negatives. Lock the budget and detector before testing a new cohort. Use separate annotations for localization.

## Repository history

The R benchmark and real-data benchmark are joined here. Sensitivity, resampling and the original SVG benchmark are already ancestors. No old branch is needed for the main narrative.

- [Historical two-stage null study](https://github.com/wpuzhu/BIOINF-590-Individual-Project/blob/d1f516e322445a6b0f28fb2cd44020656b3a42dd/docs/null-refinement.md): use that revision for its prediction fields; the current runner differs.
- [Earlier PDF and source](https://github.com/wpuzhu/BIOINF-590-Individual-Project/tree/6f7f2038733ed32e930e4a47e362259fbe985951/report): historical figures, not the current synthesis.
- [Domain pilot history](https://github.com/wpuzhu/BIOINF-590-Individual-Project/tree/domain-svg-extension): region-specific claims require separate validation.


# Reproduce the overall-SVG experiments
 
[Project home](../spatial_benchmark/../README.md) · [Study walkthrough](../spatial_benchmark/../docs/study.md)

## Choose a study

| Study | Run from | Inputs and outputs |
|---|---|---|
| Exposure, calibration, combinations | [abcd](../spatial_benchmark/abcd/README.md) | Synthetic panels first; tissue and plots need matched R outputs. |
| Official package comparison | [Environment guide](../spatial_benchmark/environments/README_r_official.md) | [Protocol](../spatial_benchmark/../docs/r-official-benchmark.md) · [Recovered subset](../spatial_benchmark/results/r_official_benchmark/recovery/README.md) |
| Specialist selection | [specialists](../spatial_benchmark/specialists/README.md) | Needs the brain and waves work directories, not just summary CSVs. |
| Multi-platform controls | [17-section instructions](../spatial_benchmark/../docs/real-benchmark.md) | [Implementation](../spatial_benchmark/realbench/) · [Results](../spatial_benchmark/results/realbench/) |

## Shared scripts

Run the commands from this directory with NumPy, SciPy, pandas, scikit-learn and AnnData. Install `hotspotsc` for official Hotspot runs. Use local H5AD inputs and new output directories. The [pipeline guide](../spatial_benchmark/../docs/pipeline.md) explains the exported fields.

| Question | Entry points | Saved outputs |
|---|---|---|
| Score a local count section with per-gene uncertainty | `scripts/predict_refit_moran.py` | [Prediction instructions](../spatial_benchmark/../docs/pipeline.md) |
| Compare ranking and calibration on the project simulations | `scripts/run_svg_optimization.py`, `scripts/run_refit_hotspot.py`, `scripts/run_log_moran_baseline.py` | [Optimization](../spatial_benchmark/../docs/svg-optimization.md) · [Hotspot and matched ablation](../spatial_benchmark/results/refit_hotspot_cpu) |
| Test the two sensitivity analyses directly (S1 depth-stratified dispersion, S2 refit vs fixed against an oracle null) | `scripts/run_sensitivity_s1_depth_dispersion.py`, `scripts/run_sensitivity_s2_null_calibration.py`, `scripts/summarize_sensitivity.py` | [Sensitivity analyses](../spatial_benchmark/../docs/sensitivity-analyses.md) · [S1](../spatial_benchmark/results/sensitivity_s1_depth_dispersion) · [S2](../spatial_benchmark/results/sensitivity_s2_null_calibration) |
| Compare fixed fit, refitting and log-Moran on public synthetic data | `scripts/run_external_moran_ablation.py` | [External experiment](../spatial_benchmark/../docs/external-moran-ablation.md) |
| Compare measured-section rankings and published-marker recovery | `scripts/audit_refit_donors.py`, `scripts/audit_dlpfc_markers.py` | [Real-tissue report](../spatial_benchmark/../docs/real-data-results.md) |
| Compare nominal calls on measured counts | `scripts/audit_real_moran_ablation.py`, `scripts/audit_seqfish_moran_ablation.py` | [Real-tissue ablation](../spatial_benchmark/../docs/real-moran-ablation.md) |
| Compare per-gene stability and calibration uncertainty | `scripts/run_spatial_resampling.py`, `scripts/summarize_spatial_resampling.py` | [Resampling report](../spatial_benchmark/../docs/spatial-resampling.md) |
| Reproduce earlier fixed rank ensemble and focal comparison | `scripts/predict_svg.py`, `scripts/audit_svg_rankings.py`, `scripts/run_focal_audit.py` | [Earlier overall-SVG work](../spatial_benchmark/../docs/earlier-work.md) |

For the combined test suite run from spatial_benchmark with statsmodels and AnnData installed. Set REALBENCH_DATA to the parent of TheY11_Castl/Castl/castl.py (Castl commit 32310ae; see scripts/fetch_public_data.sh).

```bash
python -m unittest discover -s tests
python scripts/predict_refit_moran.py data/DLPFC_151673.h5ad --out results/new_section
```
