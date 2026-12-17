# BIOINF 590 | Which spatial genes should we follow up?

> [Steps 5–6 audit and six new tissue sections](spatial_benchmark/audit/README.md). Archived constant-exposure results kept log Moran library-adjusted. The updated runner applies the selected exposure to both methods; corrected external results are pending.

**Can we recover spatial expression patterns missed by a strong detector without promoting sequencing-depth effects or displacing better candidates?** This repository studies section-wide spatially variable genes (SVGs). A high score prioritizes a gene for inspection; it does not locate a biomarker or establish clinical relevance.

[Read the research walkthrough](docs/study.md) · [Reproduce results](spatial_benchmark/README.md) · [Score a new section](docs/pipeline.md) · [Literature](docs/literature.md)

## Follow the evidence

| Stage | Question | Evidence |
|---|---|---|
| 1. Target | Does expression vary beyond depth? | [Controlled exposure experiments](spatial_benchmark/abcd/README.md) |
| 2. Inference | Did we improve ranking or just change the threshold? | [R checkpoint](docs/r-benchmark-local-checkpoint.md) · [Sensitivity](docs/sensitivity-analyses.md) |
| 3. Generalization | Does the result survive a different generator or platform? | [Public simulations](docs/external-moran-ablation.md) · [17-section controls](docs/real-benchmark.md) |
| 4. Missed signals | Where do individual detectors fail? | [Matched detectors and specialist trial](spatial_benchmark/specialists/README.md) |
| 5. Tissue evidence | Do the rankings replicate or recover reference markers? | [Full panel](docs/real-data-results.md) · [Matched panel](spatial_benchmark/results/r_official_benchmark/recovery/README.md) · [Stability](docs/spatial-resampling.md) |

**Current decision.** Keep a strong depth-aware baseline. Report raw-count associations separately. The wave specialist gained 11 net hits across 30 wave-present simulations, lost three across 30 wave-absent simulations and did not increase reference-marker recovery in six sections. Treat it as an exploratory review list.

## Where things live

- `docs/`: [study and branch map](docs/study.md), [protocol](docs/benchmark.md), [data catalog](docs/resources.md), [earlier studies](docs/earlier-work.md).
- `spatial_benchmark/`: shared implementations in `stbench/` and `realbench/`, runners in `scripts/`, archived outputs in `results/`. The self-contained `abcd/` and `specialists/` studies keep their own tables beside their scripts.
- [Decision guide](docs/real-data-decisions.md) · [R environment](spatial_benchmark/environments/README_r_official.md) · [Official implementation audit](docs/r-official-benchmark.md).

Start on **main**. Historical experiment branches are retained for provenance. The current reports supersede the older PDF for the scope and conclusions of the project.
