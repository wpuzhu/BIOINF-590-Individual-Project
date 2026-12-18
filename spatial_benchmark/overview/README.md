# Specialist contributions at fixed shortlist sizes

[Home](../../README.md) · [Reproduction guide](../README.md) · [Overview CSV](overview.csv) · [Pair-level CSV](pairs.csv)

## Reading the comparison

Each cell counts **better / tied / worse** outcomes across the same 18 pairings: Moran, Geary or Hotspot with Trend, Quadratic, Scan, MultiScan, Fourier or Wave (directional Fourier). The first three columns compare with the corresponding generalist alone. The last isolates the effect of letting specialists nominate genes from the lower half. A tie in recovery can hide changes in gene identity.

| Setting | Full fusion | Restricted reserve | Open reserve | Open vs. restricted |
|---|---:|---:|---:|---:|
| Controlled NB, 48 | — | 15 / 1 / 2 | 14 / 1 / 3 | 4 / 11 / 3 |
| scDesign3, 20% | 11 / 4 / 3 | 0 / 16 / 2 | 0 / 15 / 3 | 0 / 17 / 1 |
| Measured DLPFC, 20 | 3 / 2 / 13 | 0 / 18 / 0 | 0 / 18 / 0 | 0 / 18 / 0 |
| SRTsim cortex, 20 | 3 / 1 / 14 | 6 / 12 / 0 | 6 / 12 / 0 | 0 / 18 / 0 |
| Measured breast, 5% | — | 0 / 18 / 0 | 0 / 18 / 0 | 0 / 18 / 0 |
| Measured bulb, 5% | — | 0 / 18 / 0 | 0 / 18 / 0 | 0 / 18 / 0 |

Full depth, library exposure where varied. A dash means no matched full-fusion result in this comparison. The [five-pattern experiment](../extension/strategies.csv) uses other panels and a smaller method set. Cells share inputs and methods; they are not independent replications.

## From ranking scores to genes

Full fusion blends the higher percentile (70%) with the mean percentile (30%). Both reserve rules nominate round(K/8) genes, then fill from the generalist without duplicates. Restricted nominations come from its top half; open nominations can come from anywhere. Overlap reduces actual replacements. Rounding to even yields zero nominations for K = 4.

For example, full Moran + Fourier on measured cortex added two reference markers and displaced nine across six sections: 48 + 2 − 9 = 41. A gene missing from the reference list may still be spatial. Controlled simulations and scDesign3 count labeled positives; tissue and SRTsim count marker occurrences. SRTsim averages ten draws after summing sections and shares its templates with measured cortex.

## Data dictionary

- **source, depth, exposure, budget** identify the design. Depth 0.25 means binomial thinning. Original uses the panel's existing exposure. Budgets apply per section.
- **baseline_hits** counts positives selected by the generalist. Each strategy's net equals gains minus losses against that baseline. Blank full columns denote unavailable comparisons.
- **open_minus_restricted** is the difference between the two reserve net counts. **lower_entries** counts newly admitted genes and **lower_hits** the positives among them.
- See [fraction sensitivity](../extension/external/unrestricted.md) for the full grid. Comparisons are exploratory and do not estimate tissue false discovery rates.

Run [build.py](build.py) from any directory with Python and pandas to regenerate both CSVs from [totals](../extension/external/totals.csv) and [unrestricted](../extension/external/unrestricted.csv). The script verifies the shared baselines and restricted counts before merging.
