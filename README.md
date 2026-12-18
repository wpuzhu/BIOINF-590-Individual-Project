# Evaluating the Complementarity of Spatially Variable Gene Detection Methods

BIOINF 590 · [Multi-specialist results: 1+1 through 1+4](spatial_benchmark/extension/multi/README.md)

A laboratory can follow up only a fixed number of genes. When a specialist promotes one candidate, another may lose its place. This benchmark tracks both sides of that exchange for whole-section spatially variable gene (SVG) rankings.

**[Results at a glance](spatial_benchmark/overview/README.md)** · [All pair comparisons](spatial_benchmark/overview/pairs.csv) · [Reproduce the study](spatial_benchmark/README.md)

Specialists recovered patterns that broader methods missed in controlled simulations. Those gains depended on the data, the exposure assumption and the number of genes selected. Opening the specialist reserve to the entire ranking did not consistently improve recovery across the two external simulation designs.

## Read the evidence in order

| Stage | Main comparison | Evidence |
|---|---|---|
| 1. Pattern coverage | 13 scores on six simulated panels; coordinate rotation on two | [Pattern recall](spatial_benchmark/extension/patterns.csv) · [Rotation](spatial_benchmark/extension/rotations.csv) |
| 2. Shortlist decisions | Full fusion and restricted nominations on the same 30 five-pattern panels | [Gains and losses](spatial_benchmark/extension/strategies.csv) |
| 3. External simulation | Four labeled scDesign3 panels with two exposures and two depths | [Design and results](spatial_benchmark/extension/external/README.md) |
| 4. Measured tissue | Cortex, breast and olfactory bulb markers; SRTsim resampling of cortex | [Section results](spatial_benchmark/extension/sections.csv) · [Cortex comparison](spatial_benchmark/extension/external/totals.csv) |
| 5. Eligibility and budget | 18 pairs, eight reservation fractions, restricted versus unrestricted | [Analysis](spatial_benchmark/extension/external/unrestricted.md) · [Detailed runs](spatial_benchmark/extension/external/reserve_grid.zip) |
| 6. Multiple specialists | Fixed-budget comparison of all specialist subsets of sizes 1–4 | [Summary](spatial_benchmark/extension/multi/summary.csv) · [Controlled-panel selection](spatial_benchmark/extension/multi/transfer_primary.csv) |

## Report and supporting material

The [PDF](spatial_benchmark/extension/report.pdf), [LaTeX source](spatial_benchmark/extension/report.tex) and [Overleaf archive](spatial_benchmark/extension/overleaf.zip) predate the measured-cortex SRTsim, expanded scDesign3 and unrestricted reserve and multi-specialist analyses. Use the results above for the latest comparisons.

[Data catalog](docs/resources.md) · [Literature](docs/literature.md) · [Depth and robustness checks](docs/study.md) · [Historical experiments](docs/history.md)
