# Verified local benchmark checkpoint

The official R comparison completed before the execution environment went offline.
All 64 cases and 576 base-method gene-level test outputs passed the saved-output
validation. This checkpoint preserves rounded means observed in the completed
summary; detailed local artifacts and later follow-ups were not yet uploaded.

The design has four independent seeds, requested n=100/400, full/quarter depth,
regular/stressed geometry and dispersion, mixed/all-null panels, 240 genes, and
999 bootstrap draws. There are 32 mixed and 32 all-null cases, not 64 independent
replicates. R used SPARK 1.1.1 and official-source nnSVG 1.17.1 with BRISC 1.0.6.

| Method | AP | Recall at BH q=.10 | Mean realized FDP | All-null panels with a call |
|---|---:|---:|---:|---:|
| Residual Moran, one dispersion, fixed | .692 | .407 | .064 | 0/32 |
| Residual Moran, one dispersion, refit | .692 | .422 | .080 | 0/32 |
| Official Hotspot | .672 | .447 | .166 | 14/32 |
| SPARK-X with exposure covariate | .530 | .219 | .055 | 8/32 |
| nnSVG on exposure-normalized log counts | .564 | .427 | .431 | 27/32 |
| Log Moran, analytic tail | .426 | .788 | .793 | 32/32 |

These are errors against constant-relative-abundance biological labels. Spatial
depth makes raw counts spatially associated even for label-null genes. Unadjusted
SPARK-X therefore tests a different working null; its .833 mixed-panel FDP against
these labels is not evidence of a violation of its own raw-count null. A separate
flat-depth control was in progress when the environment disconnected. Transformed
Gaussian working nulls also need not match constant count-relative-abundance nulls.

## Completed paired ablation

On four seeds, eight regular full-depth 400-spot panels, the count-null bootstrap
changed log-Moran calibration while preserving its observed statistic:

| Method | Mixed recall | Mixed mean realized FDP | AP |
|---|---:|---:|---:|
| Exposure-normalized log Moran, analytic tail | .812 | .667 | .729 |
| Same statistic, fitted NB count-null bootstrap | .500 | .075 | .729 |
| Count-null log Moran, ranking by calibrated p | — | — | .761 |
| Residual Moran with the same fixed-fit NB draws | .738 | .062 | .901 |

All eight ablations reproduced the saved residual-Moran p-values using identical
NB draws. This separates count-null calibration from the choice of residual
statistic. It is a new repository ablation, not a claim that parametric bootstrap
calibration is a new statistical theory.

## Consensus audit

The pinned official Castl raw-combination core returned p≤.05 about 14.1% of the
time when supplied three valid independent uniform p-values, and likewise for
three identical copies. Averaging the same Cauchy transforms yielded about 5%.
This is a raw combined-p scaling check, not a statement that final BY FDR is 14.1%.

In the matched benchmark, official Castl's adjusted-constituent p-value aggregation
had mixed mean FDP .469 under the common BH rule and .290 under its BY rule at
q=.10. The separately named mean-Cauchy arm gave .353 and .205, respectively.
Rescaling alone did not repair problematic constituent tests. Returned-p rounding
also created ties: raw-constituent Castl combined p-values were exactly zero for
about 27.8% of genes on average. The AP difference after rescaling partly reflects
finite-precision ties, not new ranking information in exact arithmetic.

## Uncertainty, prior findings, and interrupted work

Four seed clusters support exploratory comparisons, not a definitive population
leaderboard. Zero all-null calls with a finite draw budget does not prove exact
FDR control. Earlier project results used 199 draws and a different spot-count
mix, so their .822 residual-Moran AP cannot be compared as an improvement or
decline attributable solely to the algorithm. Fixed/refit observed rankings are
identical by construction; calibration differs.

The six original public DLPFC H5AD files were recovered and matched the repository
SHA256 manifest. Their completed descriptive dispersion audit found 61.8–74.6% of
eligible genes hit a dispersion floor in at least one depth stratum. Among
unclipped genes, median shallow/deep dispersion ratios ranged 2.58–3.38. These
ratios include biological structure and mean-model error; they are not proof of
a technical depth effect.

The full main grid, exposure-error experiment, log-calibration ablation,
conditional Monte Carlo resolution audit, and uniform Cauchy checks finished
locally. Periodic controls, flat-depth controls, and the matched six-section
real-data R comparison had started but their completion was not verified before
the environment went offline. Do not interpret their planned coverage as results.
The interruption's root cause was not confirmed. Earlier SIGKILL/native failures,
roughly 650 MB R memory for a small nnSVG test, and parallel-worker errors motivated
serial execution and batching. A proposed GitHub Actions recovery uses isolated
runners rather than sharing one constrained machine.

Existing full-panel DLPFC marker recovery and spatial-deletion stability remain
historical evidence. New real-data FDR or donor-held-out predictive results are
not claimed in this checkpoint.
