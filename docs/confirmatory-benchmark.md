# Confirmatory benchmark for Refit Moran

**When does refitting a count-model null improve spatial gene detection, and does the resulting ranking improve follow-up on measured tissue?** We evaluate a particular combination of a depth-adjusted graph statistic, a refitted negative-binomial null, and selective allocation of null draws. Hotspot already uses a depth-adjusted count model with graph autocorrelation. SpaNorm and spoon address depth or count variance, and sequential Monte Carlo testing establishes precedents for allocating draws selectively. Priority for the exact combination remains open. [Hotspot](https://pubmed.ncbi.nlm.nih.gov/33951459/) · [SpaNorm](https://doi.org/10.1186/s13059-025-03565-y) · [spoon](https://doi.org/10.1093/biostatistics/kxaf012) · [MMCTest](https://doi.org/10.1111/sjos.12085)

## 1. Official Hotspot and matched calibration

Use official Hotspot with its depth-adjusted negative-binomial model and six unweighted nearest neighbors. Use identical counts, exposure and neighborhood size across workflows. The packages retain their own graph construction and ranking statistic. Within the Refit Moran ablation, hold the exact graph, fitted model, observed statistic, and simulated count matrices fixed for each dispersion configuration. Score every null draw once with the observed fit held fixed and once with the fit re-estimated. Compare one dispersion per gene with separate estimates in shallow and deep spots. This separates the effect of refitting from the choice of dispersion model. [Official Hotspot](https://github.com/YosefLab/Hotspot)

Use fresh project-simulator seeds, with full and quarter depth, standard and stressed geometry, and mixed and all-null sections. All methods receive the simulator exposure. Measure AP and truth-informed recall at up to 10% realized FDP, plus recall, realized FDP and all-null any-call rate under fixed nominal 10% BH. This isolates calibration using a common 199-draw budget for the Refit Moran variants. The separate December branch evaluates selective allocation with a two-stage procedure. [Two-stage experiment](https://github.com/wpuzhu/BIOINF-590-Individual-Project/blob/optimize-dec2026/docs/null-refinement.md)

### Local CPU results

Official Hotspot 1.1.3 and four matched Moran calibration variants completed 64 scenarios across eight fresh seeds. The 32 mixed and 32 all-null scenarios each include repeated conditions within seed.

| Calibration and statistic | Recall at nominal 10% BH | Mean realised FDP | All-null scenarios with calls |
|---|---:|---:|---:|
| One dispersion, fixed fit | 62.7% | 6.4% | 0/32 |
| One dispersion, refitted | 63.6% | 7.3% | 0/32 |
| Two strata, fixed fit | 62.2% | 7.1% | 0/32 |
| Two strata, refitted | 63.5% | 8.2% | 0/32 |
| Official Hotspot | 64.5% | 10.0% | 11/32 |
| Log Moran, normal-approximation p-values | 91.5% | 81.9% | 32/32 |

Ranking was close among depth-aware methods. AP was 0.822 for both residual Moran variants and 0.818 for Hotspot. Log Moran used classical Moran’s I on log-normalized counts with each simulated spot’s observed library total. Its AP was 0.549, and its high nominal-threshold recall came with substantial false discovery. At fixed dispersion stratification, refitting modestly increased both recall and realised FDP. Two dispersion strata conferred no clear advantage on this batch. The 199-draw floor can make the Moran procedures conservative, especially on all-null tissues. The contrast with Hotspot cannot isolate calibration because the official workflows also differ in graph weighting, statistic, and count model. These are results on the project generator. [Raw rankings](../spatial_benchmark/results/refit_hotspot_cpu/ranking.csv) · [Calibration](../spatial_benchmark/results/refit_hotspot_cpu/calibration.csv) · [Versions and design](../spatial_benchmark/results/refit_hotspot_cpu/design.json)

## 2. External benchmark and official comparators

**Pending.** Use the published SVG Benchmarking release as an external source of known-truth inputs. Freeze a set of reference datasets and truth labels before evaluating the methods. Run official SPARK-X, nnSVG, and Castl on the same eligible gene identifiers, spot coordinates and section splits. Record each method's count or normalized input, software version, filtering, and failures. For Castl, record the constituent callers and evaluate its rank, p-value, and negative-control modes separately. Compare ranking recall at matched realized FDP with paired summaries by dataset or simulation seed. Report fixed nominal 5% and 10% BH separately for workflows that produce gene-level p-values. [Benchmark release](https://github.com/pinellolab/SVG_Benchmarking) · [SPARK-X](https://doi.org/10.1186/s13059-021-02404-0) · [nnSVG](https://doi.org/10.1038/s41467-023-39748-z) · [Castl](https://doi.org/10.1093/bib/bbag074)

## 3. Expanded real-tissue marker benchmark

**Expanded DLPFC panel complete, independent cohort pending.** The six-section audit now includes twelve published reference genes, eleven of which were eligible. The Refit Moran and log Moran results are nearly tied on this broader panel. Add an independent count-based imaging cohort with documented negative probes. Freeze marker identifiers and eligibility before examining method ranks. Report counts of eligible and recovered reference markers for each donor, plus matched-budget overlap and spatial-map consistency. Count calls among documented assay controls separately. Unverified genes remain outside the reference denominators. [DLPFC results and code](real-data-results.md) · [Decision guide](real-data-decisions.md)

## Reproduce the CPU ablation

From `spatial_benchmark/`, install the usual scientific Python dependencies and official `hotspotsc`, then run:

```bash
python scripts/run_refit_hotspot.py --out results/new_refit_hotspot
python scripts/run_log_moran_baseline.py --existing results/new_refit_hotspot --out results/new_log_moran
```

The [external Experiment B pilot](external-moran-ablation.md) applies the four Moran variants to four public scDesign3 datasets and checks exposure sensitivity.
