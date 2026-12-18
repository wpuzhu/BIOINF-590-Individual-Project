# BIOINF 590 | When should a specialist change a spatial gene shortlist?

[Measured cortex resampled with SRTsim and four scDesign3 comparisons](spatial_benchmark/extension/external/README.md)

We measure which spatially variable genes a specialist adds and which ones it displaces at a fixed follow-up budget. The study concerns whole sections. Adaptive activation and domain-specific localisation are future work.

**Start here:** [Report](spatial_benchmark/extension/report.pdf) · [Overleaf project](spatial_benchmark/extension/overleaf.zip) · [Code and data guide](spatial_benchmark/extension/README.md)

| Question | Observation | Results |
|---|---|---|
| Who covers multiple shapes? | Hotspot led mean recall and Moran led minimum recall on six matched panels with 13 scores. | [Shapes](spatial_benchmark/extension/patterns.csv) |
| Do rotations matter? | Axis Fourier retained 14/48 vs 39.75 for directional Fourier on average. | [All methods](spatial_benchmark/extension/rotations.csv) |
| Combining full rankings | At α = 0.7, Moran + Geary recovered 27.80 true genes per 40 vs. 27.63 for Moran. A Trend reserve added five positives across 30 panels. | [Recovery](spatial_benchmark/extension/recovery.svg) · [Matched comparisons](spatial_benchmark/extension/strategies.csv) |
| Do reserves help in tissue? | Two shared breast marker additions at 1%, no net gains at 5%. No net gains in bulb. Small cortical changes. | [Tissue](spatial_benchmark/extension/tissue.svg) · [All sections](spatial_benchmark/extension/sections.csv) |

## Earlier controls and provenance

Earlier analyses: [Five rounds of evidence](docs/study.md) · [Code and replication](spatial_benchmark/README.md) · [Original controlled experiments](spatial_benchmark/audit/README.md)

| Question | Main observation | Evidence |
|---|---|---|
| Is the depth result consistent? | Residual minus log Moran AP with observed totals: +.194 to +.321 across four settings. | [Paired comparisons](spatial_benchmark/audit/paired.csv) |
| Does the generator predetermine the result? | Under Poisson-lognormal noise the gap with independent depth measurements grew from .097 to .352 when the same depth distribution became spatial. | [Alternative models](spatial_benchmark/audit/independent.csv) |
| Does the coordinate frame matter? | Rotating identical data 45 degrees cut axis Fourier AP from .674 to .254. | [Rotation check](spatial_benchmark/audit/rotation.csv) |
| Does a shorter list change the story? | At 1% three neighbourhood scores recovered 6–7 of 18 bulb markers; at 10% all recovered 18. | [Section results](spatial_benchmark/audit/budgets.csv) |

These are exploratory checks. Simulation labels, semi-synthetic controls and tissue annotations answer different questions. The [external pilot](docs/external-moran-ablation.md) lacks a corrected matched constant-exposure comparison.

[Historical experiments and branch provenance](docs/history.md) · [Data catalog](docs/resources.md) · [Literature](docs/literature.md)
