# Calibrated BH calls for Refit Moran

**A two-stage null gives Refit Moran usable p-values in large panels without the extra false calls of pooled p-values: in a 960-gene panel it recovered 52% of true SVGs at 8.3% realised FDP and made no call on any of 48 all-null tissues.** The previous per-gene p-values recovered 0%, because 199 draws cannot give a p-value below 0.005. A Hotspot-style analytic null ranked genes almost as well but was badly miscalibrated.

## Method

Refit Moran is unchanged: Moran's I on Pearson residuals of an exposure-offset negative-binomial fit, with dispersion estimated separately in shallow and deep spots. Only the step from null draws to p-values changes ([code](../spatial_benchmark/stbench/refit_null.py)).

1. **Stage 1 (screen).** Draw 199 refitted null scores per gene, as before. Standardise each gene's observed score and draws by the draws' mean and SD, and compare with the pooled standardised draws of genes in the same expression quintile. This gives fine-grained but approximate p-values.
2. **Stage 2 (exact).** For each gene with stage-1 p ≤ 0.01, draw 1,999 more null scores from that gene's own fitted model, refitting each draw. Its final p-value is the exact parametric-bootstrap value (1 + exceedances) / 2,000. Other genes keep their stage-1 value.
3. Apply Benjamini–Hochberg at 10% to the final p-values.

Each gene's model depends only on that gene and the spot totals, so stage 2 refits only the screened genes (on average 15 of 240 and 23 of 960 genes here).

## Design

Same simulator and conditions as the December pooled-null experiment, on 12 fresh seeds (8200–8211): 240-gene repository panel or 960 genes (720 extra null genes), full or 25% depth, with or without stress, mixed or all-null; 192 tissues. All Refit Moran variants share one fitted model and the same first 199 draws. Hotspot-style is our re-implementation of Hotspot's depth-adjusted negative-binomial null with analytic variance (DeTomaso & Yosef 2021), not the `hotspotsc` package. [Results](../spatial_benchmark/results/svg_null_refinement/null_refinement.csv) · [Design](../spatial_benchmark/results/svg_null_refinement/design.json)

## Results

![BH recall, realised FDP and all-null calls by p-value method](null_refinement.png)

| Panel | Method | BH recall | Realised FDP | All-null tissues with a call | Null genes p ≤ 0.05 | AP | Seconds per tissue |
|---|---|---:|---:|---:|---:|---:|---:|
| 240 genes | Refit Moran, per-gene p (199 draws) | 57.1% | 7.5% | 0% | 5.1% | 0.798 | 1.3 |
| 240 genes | Refit Moran, stratified pooled p | 61.4% | 10.0% | 17% | 5.4% | 0.798 | 1.3 |
| 240 genes | **Refit Moran, two-stage p (new default)** | 60.2% | 8.2% | 0% | 5.4% | 0.798 | 2.3 |
| 240 genes | Hotspot-style, analytic p | 61.2% | 12.2% | 46% | 4.8% | 0.791 | 0.0 |
| 240 genes | log Moran, normal-approximation p | 91.8% | 82.0% | 100% | 81.2% | 0.517 | 0.0 |
| 960 genes | Refit Moran, per-gene p (199 draws) | 0.0% | 0.0% | 0% | 5.1% | 0.678 | 6.2 |
| 960 genes | Refit Moran, stratified pooled p | 53.5% | 11.9% | 12% | 5.3% | 0.678 | 6.2 |
| 960 genes | **Refit Moran, two-stage p (new default)** | 51.7% | 8.3% | 0% | 5.3% | 0.678 | 7.7 |
| 960 genes | Hotspot-style, analytic p | 56.2% | 22.7% | 62% | 4.9% | 0.662 | 0.0 |
| 960 genes | log Moran, normal-approximation p | 86.8% | 94.5% | 100% | 64.1% | 0.403 | 0.0 |

Recall and realised FDP are means over 48 mixed tissues per panel; the all-null column counts 48 all-null tissues per panel. With BH at 10%, an all-null tissue should get any call at most about 10% of the time.

- **Two-stage vs pooled.** Two-stage recall was 1.8 points lower in the 960-gene panel (95% seed-bootstrap interval 0.9–2.7), and it removed the excess all-null calls (12.5% → 0%) and lowered realised FDP from 11.9% to 8.3%.
- **Refit Moran vs Hotspot-style.** Refit Moran ranked slightly better (AP +0.011, interval 0.006–0.017). Hotspot-style recall was 4.5 points higher in the 960-gene panel, but at 22.7% realised FDP and with calls on 62.5% of all-null tissues. Its analytic variance assumes the fitted model is exact; refitting every null draw is what keeps Refit Moran calibrated.
- **log Moran** with its normal approximation flagged most null genes (64–81% at p ≤ 0.05). It is a ranking baseline, not a test.

## Use and limits

`scripts/predict_refit_moran.py` now writes `p_two_stage`, `bh_q_two_stage` and `refined` beside the per-gene `nominal_p`. Two-stage error control is shown here only on the repository simulator; it is exact for the fitted model, so real-tissue nuisance structure that the model omits (spatially correlated technical noise, composition effects) can still break it. On real tissue, keep the follow-up-budget rules in [real-data decisions](real-data-decisions.md). The 0.01 screen and 1,999 draws were set before this experiment and not tuned.
