# BIOINF 590 · Spatially variable genes in real tissue

**Can we find spatial expression patterns worth following up at a fixed discovery budget?** The project uses measured tissue to compare reproducibility and known-truth controls to check the trade-off between finding more signals and making more false calls.

## Start with the real results

- [Six DLPFC sections from three donors](docs/real-data-results.md) compares Refit Moran, log-normalized Moran and the earlier ensemble on a common gene panel across four list sizes.
- [Choosing a candidate list without ground truth](docs/real-data-decisions.md) explains how to use replication, negative controls and follow-up budgets to judge the precision–recall trade-off.
- [Run the CPU pipeline](docs/pipeline.md) to rank candidates from a local count H5AD.

Refit Moran tests spatial autocorrelation after adjusting for spot depth and gene count variance. It is the lead **candidate method** from the known-truth benchmark. The real-data audit asks whether its rankings recur across sections and donors. Agreement measures reproducibility. Realized false-discovery rates require known truth or an independently justified reference.

- [Confirmatory benchmark](docs/confirmatory-benchmark.md) covers the official Hotspot comparison, the refitting ablation, and the external and real-tissue validation protocols.

- [Spatial resampling](docs/spatial-resampling.md) compares per-gene score and rank stability and Monte Carlo uncertainty across calibration methods.

## Supporting material

[Literature review](docs/literature.md) · [Dataset and software catalog](docs/resources.md) · [Earlier experiments and reports](docs/earlier-work.md)
