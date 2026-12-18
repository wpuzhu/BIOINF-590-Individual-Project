# Combining one generalist with multiple specialists

[Project](../../../README.md) · [All primary contrasts](all_primary.csv) · [Size summary](summary.csv) · [NB selection](transfer_primary.csv) · [Detailed results](runs.zip)

Using the same six specialists as the [pair benchmark](../external/README.md), we evaluated all 6, 15, 20 and 15 subsets of sizes one through four for each of Geary, Moran and Hotspot. There are 150 new combinations and 18 reference pairs per rule. No extra slots are allocated to larger ensembles.

## Full fusion: number improving on their own generalist

|Setting|1 of 6 specialists|2|3|4|
|---|---:|---:|---:|---:|
|Controlled NB, top 48|4/18|18/45|37/60|40/45|
|scDesign3, top 20%|11/18|35/45|55/60|41/45|
|SRTsim, top 20|3/18|13/45|32/60|28/45|
|Measured DLPFC, top 20|3/18|11/45|26/60|24/45|
|Breast, top 5%|3/18|9/45|10/60|9/45|
|Bulb, top 5%|0/18|0/45|0/60|0/45|

Full depth and library exposure where varied. Entries count combinations, not independent experiments. SRTsim and measured cortex share templates. Tissue outcomes count reference marker occurrences, not all spatial genes.

## Comparison with stronger alternatives

Six larger full-fusion groups improved over both their own baseline and the best 1+1 for that baseline on both external simulators at these settings. None of the larger reserve groups did. The six were identified after inspecting results. All included directional Fourier (Wave) and all lost markers in bulb. For example, Geary + Quadratic + MultiScan + Wave reached 48 vs 44 in scDesign3, 49.7 vs 46.9 in SRTsim and 51 vs 48 in measured cortex. In breast it tied Geary, and in bulb it lost three. Under constant exposure its cortex change was −1 rather than +3.

For a separate selection check, the transfer tables choose one group per baseline, rule and size on the six controlled NB panels by net recovery, then fewer replacements, then name. The selected Geary four-specialist full fusion (Trend, Quadratic, MultiScan, Wave) gained 13 in NB, 3 in scDesign3, 1.6 in SRTsim, 1 in cortex and 1 in breast, but lost 3 in bulb. These datasets were previously examined. Neither selection exercise provides independent confirmation.

## Computation

Within each panel, average the specialist percentile ranks and rank that average again (average ties). Full fusion uses 70% of the higher of the generalist and pooled percentile and 30% of their mean. This keeps the generalist and specialist block symmetric. Pooling can temper extreme rankings even without adding distinct biological information. Reserve uses the pooled specialist order for round(K/8) nominations from the top half (restricted) or all genes (open), then fills from the baseline. Ties use baseline order for nominations. The one-member case reproduces all 1,332 available pair-level baseline, gain and loss comparisons.

Net is gained minus lost relative to the individual generalist. Sum sections first and average over draws. Summary mean is across combinations within each setting. Beat_members compares with the strongest included specialist paired with that baseline; beat_best_pair compares with all six pairs for that baseline and rule; beat_best_baseline compares with all three generalists. The primary CSVs give net changes; other budgets and exposures are in the archive.

From extension/ after preparing the [original and external inputs](../../README.md), run:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
    python multi/cache.py cortex
    python multi/cache.py /path/to/scDesign3/files
    python multi/compare.py panels
    python multi/compare.py cortex
    python multi/compare.py scDesign3
    python multi/summarize.py panels scDesign3 cortex
    python multi/check.py

For a summary-only rebuild, extract runs.zip with Python zipfile (LZMA), gzip the three trial CSVs panels.csv, scDesign3.csv and cortex.csv into multi/, then run the last two commands.
