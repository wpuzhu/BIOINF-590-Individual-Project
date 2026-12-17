# Experiment B on external public simulations

> [Steps 5–6 audit and six new tissue sections](../spatial_benchmark/audit/README.md). Archived constant-exposure results kept log Moran library-adjusted. The updated runner applies the selected exposure to both methods; corrected external results are pending.

## Original Experiment B

The original experiment used the repository's synthetic count generator. Eight seeds (9100–9107) crossed full or quarter depth, standard or stressed geometry, and mixed or all-null truth, giving 64 scenarios. Each used a 20 × 20 grid before masking and 240 genes. The mixed panels contained 200 null genes and ten genes for each of four spatial patterns: gradients, curved layers, focal patterns and small focal patterns. The stressed arm included an irregular mask, a depth step, and a dispersion shift by location. All methods received the simulator's exposure. The same seed was reused for its associated conditions, so 64 scenarios does not imply 64 independent replicates. [Original design and results](confirmatory-benchmark.md)

The factorial compared one dispersion per gene versus two depth strata and holding the fit fixed versus refitting each simulated draw. Both modes shared the observed score and the same null count matrices within each dispersion model. Official Hotspot was a separate comparator. Nominal BH 10% calls, realised false discoveries, all-null any-call rates and ranking metrics addressed different aspects of performance.

## External CPU pilot

We use four count matrices from Li et al.'s published scDesign3 simulation archive. Their geometry and expression templates are derived from human breast cancer Visium, mouse hippocampus Slide-seqV2, human colon cancer Xenium and human cortex MERFISH. The analyzed inputs are synthetic, with known truth from the archive's spatial-variance labels. [Benchmark paper](https://doi.org/10.1186/s13059-025-03731-2) · [Published inputs](https://zenodo.org/records/18193366)

For each input, we draw 1,000 positive-library locations with a fixed seed. The mixed panel contains one null copy and one positive copy per template gene. Positive copies are assigned across four available spatial-variance strengths in a seeded rotation. The all-null panel uses the same null copies alone. We run full counts and a 25% binomial thinning, scaling the fixed full synthetic library exposure with depth. The exposure includes synthetic copies outside the scored panel, which may track the simulated tissue. This is a matched, controlled pilot using subsets of the published inputs. The four templates and paired depths should not be treated as 16 independent datasets.

All four Moran variants use 199 Monte Carlo draws. We include classical Moran on log expression as a ranking and calling baseline, using the original full synthetic library totals scaled with depth and a one-sided normal approximation for p-values. The mixed panels are 50% positive by design, which makes their average precision and BH behavior differ from the original 40-of-240 simulations. Small all-null panels and a 0.005 p-value floor limit the interpretation of zero calls.

## Findings

| Dispersion and calibration | Recall, synthetic library offset | Mean realised FDP | All-null scenarios with calls |
|---|---:|---:|---:|
| One dispersion, fixed | 56.3% | 33.2% | 6/8 |
| One dispersion, refit | 56.8% | 33.1% | 6/8 |
| Two strata, fixed | 55.0% | 31.3% | 6/8 |
| Two strata, refit | 55.0% | 34.0% | 6/8 |
| Log Moran, normal-approximation p-values | 49.3% | 20.1% | 5/8 |

The original calibration result did not carry over when we treated the synthetic library totals as exposure. The breast Visium, Xenium and Slide-seqV2 templates produced all-null calls at both depths. The MERFISH template made none. Mean AP across mixed scenarios was 0.729 for log Moran versus 0.710 and 0.706 for one- and two-strata residual Moran. Neither refitting nor stratification addressed the inflation in this pilot. Log Moran had a lower mean FDP than the residual variants with library exposure and also exceeded the nominal target. [Calling results](../spatial_benchmark/results/external_moran_ablation/calling.csv) · [Ranking results](../spatial_benchmark/results/external_moran_ablation/ranking.csv)

As a sensitivity analysis we held the exposure constant across locations, using the same spots, panels, and thinned counts. One-dispersion fixed fit recovered 37.0% of positives at 2.7% mean realised FDP. Refit recovered 38.0% at 2.5% mean FDP. Neither called any genes in the eight all-null scenarios. Constant exposure makes the shallow/deep strata degenerate, so there is only one nonempty stratum and both variants coincide. Residual Moran AP under constant exposure was 0.854. This does not isolate the effect of residual modeling versus log Moran because log Moran still uses synthetic library normalization. [Constant-exposure sensitivity](../spatial_benchmark/results/external_moran_ablation_constant/calling.csv)

The separate log-Moran baseline retains library normalization in both tables, so its result is identical across the residual-model sensitivity arms.

The contrast points to a mismatch between the definition of null genes in the external data and a null conditional on synthetic library size. These totals include multiple synthetic copies and can carry real spatial variation by construction. Constant exposure changes the null hypothesis and is useful here as a diagnostic. The results do not establish that dropping library-size adjustment improves real-tissue inference.

## Reproduce

Place the four named H5AD files from the archive in a local folder. From `spatial_benchmark/`, run:

```bash
python scripts/run_external_moran_ablation.py --data /path/to/extracted/h5ad --out results/new_external_ablation
python scripts/run_external_moran_ablation.py --data /path/to/extracted/h5ad --exposure constant --out results/new_constant_ablation
# To backfill just the Log Moran rows:
python scripts/run_external_moran_ablation.py --data /path/to/extracted/h5ad --log-moran-only --out results/new_log_moran
```
