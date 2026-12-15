# BIOINF 590 · Overall spatially variable genes

**Does modeling RNA count variation improve which spatial genes we follow up, and are the resulting lists reliable?** We compare classical log-normalized Moran’s I with depth-adjusted residual Moran. The primary target is section-wide spatial variation in expression.

## Official R benchmark extension (December 2026)

The [R benchmark report](docs/r-official-benchmark.md) compares official SPARK-X,
nnSVG, Hotspot, residual Moran, and pinned Castl aggregation, with explicit
raw-count versus exposure-conditional targets. It adds held-out factorial
simulations, periodic-pattern and flat-depth controls, an exposure-error stress
test, six-section DLPFC validation, and a recovered full-data dispersion audit.
See [R environment and reproduction commands](spatial_benchmark/environments/README_r_official.md)
and [results](spatial_benchmark/results/r_official_benchmark/).

## Main findings

| Question | Current evidence |
|---|---|
| Does count adjustment help? | Residual Moran improved ranking in our simulations. On the public simulation pilot with synthetic library exposure, log-Moran ranked better, and the expanded real DLPFC marker audit showed similar recovery. [Original benchmark](docs/confirmatory-benchmark.md) · [External benchmark](docs/external-moran-ablation.md) · [Real tissue](docs/real-data-results.md) |
| Do depth strata or refitting help? | In matched tests they shifted some calls without clear improvements in real marker recovery or rank stability. One-dispersion fixed fit is the simpler residual comparator. Targeted tests: depth-stratified dispersion did not change calibration even at an eightfold dispersion ratio; fixed-fit p-values are slightly conservative with few spots and refit matches an oracle null. [Ablation on Visium and seqFISH](docs/real-moran-ablation.md) · [Targeted sensitivity tests](docs/sensitivity-analyses.md) |
| Can we trust a call? | Nominal FDR and realized false discoveries diverged on external simulations. On real data, prioritize a fixed budget and quantify rank stability. Report Monte Carlo precision separately. [Spatial resampling](docs/spatial-resampling.md) · [Decision guide](docs/real-data-decisions.md) |

## Pipeline and evidence

- [CPU prediction pipeline](docs/pipeline.md) exports spatial scores, ranks, top-50/top-100 frequencies and Monte Carlo tail intervals.
- [Benchmark protocol](docs/benchmark.md) explains the matched comparisons and remaining validation.
- [Reproduction index](spatial_benchmark/README.md) maps the runnable scripts to their outputs.
- [Literature review](docs/literature.md) · [Dataset and software catalog](docs/resources.md) · [Earlier overall-SVG experiments](docs/earlier-work.md)

Domain-specific SVGs are a future extension. The [domain-SVG extension branch](https://github.com/wpuzhu/BIOINF-590-Individual-Project/tree/domain-svg-extension) preserves that pilot, code, and outputs.
