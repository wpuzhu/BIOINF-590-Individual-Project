# BIOINF 590 · Spatially variable gene detection

Can we combine spatially variable gene (SVG) callers to recover more true genes at a comparable false-discovery rate, while showing which calls survive changes in depth, spatial sampling and method choice?

- [CPU inference pipeline](docs/pipeline.md) explains how to score a local count matrix and reproduce the focal audit.
- [Original benchmark report](docs/summary-report.md) connects the research question, experimental design and original results.
- [Overall-SVG optimization](docs/svg-optimization.md) compares the prior ensemble with depth-adjusted Moran rankings and negative-binomial null calibration.
- [Literature review](docs/literature.md) covers SVG definitions, method families, benchmarks, published ensembles and the remaining research gap.
- [Methods and benchmark protocol](docs/benchmark.md) specifies the ensemble, uncertainty outputs, baselines, experimental units and decision criteria.
- [Dataset and software catalog](docs/resources.md) lists acquisition sources, inputs, evidence and implementation status.
- [Novelty audit and revised proposal](docs/novelty.md) identifies what is established, what remains testable, and how to adapt the design to other SVG definitions.
- [Expanded real-data verification](spatial_benchmark/results/transfer_predictions/README.md) adds Visium, seqFISH and Slide-seqV2 results and compares the ensemble with simpler scores.
- [Direct real-data predictions](docs/prediction.md) explains the fixed inference workflow and links to the ranked gene tables from three Visium and two MERFISH sections.
- [Existing domain-marker pilot](spatial_benchmark/FRAMEWORK.md) summarizes the branch's completed simulations. [Reproduction commands](spatial_benchmark/README.md) cover the simulator, tests and DLPFC runner.

**Refit Moran** is the lead method for overall SVGs based on held-out simulations. The repository includes real-section candidate rankings, the matched DLPFC CPU comparator for domain markers and the previous simulation outputs. Comparisons with official published callers and independent donor validation are open.
