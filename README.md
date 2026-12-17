# BIOINF 590 | When do spatial gene rankings change?

We study how sequencing depth and pattern geometry affect which genes enter a follow-up list, then check those rankings against tissue markers and regional annotations.

**Start here:** [Five rounds of evidence](docs/study.md) · [Code and replication](spatial_benchmark/README.md) · [Original controlled experiments](spatial_benchmark/audit/README.md)

| Question | Main observation | Evidence |
|---|---|---|
| Is the depth result consistent? | Residual minus log Moran AP with observed totals: +.194 to +.321 across four settings. | [Paired comparisons](spatial_benchmark/audit/paired.csv) |
| Does the generator predetermine the result? | Under Poisson-lognormal noise the gap with independent depth measurements grew from .097 to .352 when the same depth distribution became spatial. | [Alternative models](spatial_benchmark/audit/independent.csv) |
| Does the coordinate frame matter? | Rotating identical data 45 degrees cut axis Fourier AP from .674 to .254. | [Rotation check](spatial_benchmark/audit/rotation.csv) |
| Does a shorter list change the story? | At 1% three neighbourhood scores recovered 6–7 of 18 bulb markers; at 10% all recovered 18. | [Section results](spatial_benchmark/audit/budgets.csv) |
| Does a marker localise? | EPCAM had higher normalised expression in invasive regions in four sections under two weighting schemes. | [Regional comparisons](spatial_benchmark/audit/regional_contrasts.csv) |

These are exploratory checks. Simulation labels, semi-synthetic controls and tissue annotations answer different questions. The [external pilot](docs/external-moran-ablation.md) lacks a corrected matched constant-exposure comparison.

[Historical experiments and branch provenance](docs/history.md) · [Data catalog](docs/resources.md) · [Literature](docs/literature.md)
