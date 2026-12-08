# Overall-SVG benchmark protocol

The unit of discovery is a gene in one section. The overall-SVG target is expression variation with spatial location. Our count-model null additionally specifies constant expected relative abundance conditional on exposure, which need not match every published benchmark label.

## Comparisons and interpretation

| Comparison | Fixed inputs | Endpoints |
|---|---|---|
| Classical log-Moran versus count residuals | Shared genes, coordinates and, in matched preprocessing ablations, exposure | Average precision and oracle recall on known truth. Published-marker recovery and donor agreement at equal list sizes on measured tissue. |
| One versus two dispersion strata | Count offset, neighborhood graph and calibration method | Ranking, marker recovery and realized false discoveries. |
| Fixed fit versus refit | Observed score, fitted model and synthetic null count draws within each dispersion model | Nominal BH decisions and false discoveries on known-truth data. The two variants share ranks. |
| Alternative exposures | Same counts, location subsets, panel and thinning | Check sensitivity to the null hypothesis and depth assumptions. |
| Spatial resampling | Paired block deletions and a fixed gene panel | Rank quantiles and top-list selection frequency. Report Monte Carlo tail precision as a separate quantity. |

Use mixed truth to estimate recall and mean realized false-discovery proportion. Use all-null tissues to measure how often a method makes any calls. On measured tissue, evaluate published-marker hits at matched budgets, and keep within-donor agreement separate from cross-donor agreement. Real-tissue call counts and partial marker references cannot estimate realized FDR.

## Completed and next experiments

The [matched CPU benchmark](confirmatory-benchmark.md) includes official Hotspot, four residual calibrations and classical log-Moran. The [public simulation pilot](external-moran-ablation.md) supplies evidence from four templates and compares synthetic-library and constant-exposure analyses. The [real-tissue audit](real-data-results.md) and [resampling study](spatial-resampling.md) cover reproducibility, marker recovery and uncertainty.

Next, freeze a wider external panel and run official SPARK-X, nnSVG and Castl on matched inputs. Seek an independent imaging cohort with published positives and assay-designated negative probes. Compare methods at fixed budgets and evaluate formal call calibration under explicit null definitions.
