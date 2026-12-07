# Spatial stability and uncertainty in overall SVG calls

We compare one gene-wise dispersion with separate shallow and deep dispersions, and fixed-fit null scoring with refitting on each null draw. In each dispersion model, fixed and refitted calibration share the same observed statistic. The same spatial deletion therefore gives them identical score and rank intervals. The difference between these calibration variants is assessed through their conditional null tail probabilities.

## Procedure

- **Spatial stability.** Independently shift a grid with tiles one sixth of the coordinate range on each axis. Randomly delete occupied tiles until their combined size is closest to 20% of locations, with at least 60% retained. Use identical deletions for both dispersion models, rebuild the six-neighbor graph on retained locations, and recompute scores and ranks on the fixed common gene panel. Report the 2.5th, 50th, and 97.5th percentiles across 40 deletions and the fraction of runs in the top 50 and top 100. Compare the two dispersion models using differences computed within each deletion. These intervals describe sensitivity within a measured section. They are not population confidence intervals.
- **Monte Carlo precision.** Recover each method's number of null exceedances from the 199-draw full-section results. Compute exact 95% pointwise binomial intervals for the conditional tail probability. For refit minus fixed fit, subtract 97.5% marginal interval endpoints in opposite directions to obtain a conservative 95% pointwise contrast. This construction accommodates sharing the underlying draws without needing the unrecorded paired exceedance indicators. It covers simulation error under the fitted null. It does not account for biological variation or null misspecification.
- **Threshold sensitivity.** Report the actual nominal BH q-values, genes called by only one rule, and optional BH envelopes formed from the lower and upper marginal Monte Carlo limits. The envelopes are a sensitivity display, not simultaneous confidence bands or a new calling rule. A smaller p-value or an interval extending below a cutoff does not give a probability that a gene is truly spatial.

## Results

The CPU run analyzed six DLPFC Visium sections and one mouse seqFISH plane. We saved per-gene outputs for 35,829 gene–section pairs. In Visium, an average of 90.0 of the original top 100 genes under one dispersion and 90.3 under two strata stayed in the top 100 in at least 80% of deletions. The average of section-level median rank-interval widths for these genes was 21.1 and 20.9 ranks, respectively. In seqFISH, the corresponding stable counts were 94 and 93. Among the union of the two full-data top-100 lists in each Visium section, the paired deletion rank interval favored two strata for 66 gene–section pairs and one dispersion for 54. Smaller numeric ranks are better. These descriptive shifts are not formal discoveries or evidence of better accuracy. [Stability summary](../spatial_benchmark/results/spatial_resampling/stability_summary.csv)

Refitting changed nominal BH decisions for 127 Visium gene–section pairs with one dispersion (123 refit-only, 4 fixed-only) and 164 with two strata (155 refit-only, 9 fixed-only). Every conservative pointwise tail-difference interval included zero, including all threshold disagreements. This means the current draw budget and conservative contrast did not resolve a difference in tail probabilities. It does not establish equivalence. All seqFISH genes reached the 0.005 p-value floor in both variants. [Calibration summary](../spatial_benchmark/results/spatial_resampling/calibration_summary.csv)

For example, NPY in 151669 with two strata crossed nominal BH 0.10 under fixed fit (q = 0.092) and missed under refit (q = 0.118). The 95% conditional tail intervals overlapped (fixed, approximately 0.00013–0.02768; refit, 0.00122–0.03583), and its spatial deletion ranks ranged from about 119 to 393 over the central 95% of deletions. This is a threshold-sensitive call with weak support for prioritization at top 100. These quantities estimate stability or the conditional null tail. They do not estimate the probability that NPY is an SVG. [Gene-level threshold disagreements](../spatial_benchmark/results/spatial_resampling/threshold_disagreements.csv)

Continue reporting the observed rank, spatial interval and top-list frequency, plus the nominal call and its simulation precision. More null draws could help resolve calibration differences for borderline genes. Formal donor-level inference would require a separate design.

## Reproduction

Run from `spatial_benchmark/` after generating the [full-section ablation](real-moran-ablation.md). The two CPU commands write per-gene intervals and compact summaries.

```bash
python scripts/run_spatial_resampling.py --data /path/to/local/h5ad --out results/new_spatial_resampling
python scripts/summarize_spatial_resampling.py results/new_spatial_resampling
```
