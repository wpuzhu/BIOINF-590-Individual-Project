# Restricted and unrestricted specialist nominations

[Current results](../../overview/README.md) · [Reproduction guide](../../README.md)

[All 18 pairs at one eighth](unrestricted.csv) · [Eight fractions and individual runs](reserve_grid.zip)

For each list of K genes, nominate round(fraction × K) specialist favorites, then fill from the generalist without duplicates. The restricted version first removes the bottom half of the generalist ranking from the nomination pool. Unrestricted removes that cutoff. We break specialist ties by generalist rank and round ties to even. Overlapping nominations count toward the quota. A quota is not a forced replacement count; K=4 gives zero slots at one eighth.

At one eighth, results across 18 pairs (better / tied / worse, based on net reference recovery):

|Dataset and budget|Against generalist|Against restricted|
|---|---:|---:|
|Controlled NB, 48|14 / 1 / 3|4 / 11 / 3|
|scDesign3 full depth, 20%, library|0 / 15 / 3|0 / 17 / 1|
|scDesign3 full depth, 20%, constant|0 / 15 / 3|1 / 17 / 0|
|SRTsim cortex, 20, library|6 / 12 / 0|0 / 18 / 0|
|SRTsim cortex, 20, constant|4 / 11 / 3|0 / 18 / 0|
|Measured cortex, 20, library|0 / 18 / 0|0 / 18 / 0|
|Measured breast, 5%|0 / 18 / 0|0 / 18 / 0|
|Measured olfactory bulb, 5%|0 / 18 / 0|0 / 18 / 0|

The primary comparison is against restricted reserve. At library exposure, full depth, scDesign3 top 20% and SRTsim top 20, no identical pair and fraction improved on restricted reserve in both benchmarks at 5, 10, 12.5, 20, 25, 30, 40 or 50%. For example, Geary + Scan at 25% improved over Geary by 1 and 0.5 respectively, but changed recovery relative to restricted by +1 and −0.1. This is descriptive; the grid reuses the same data. Small lists and high baseline recovery limit the possible gains. SRTsim preserves measured ranks and shares templates with measured cortex. Marker sets are incomplete; these results cannot rule out other spatial genes.

For each pair, sum sections separately per draw, then average ten draws for SRTsim. Gained, lost and net compare unrestricted against the generalist; restricted columns use the same baseline. Lower_entries counts nominations admitted only by removing the cutoff; lower_hits counts their positives. Change = lower_hits minus displaced_vs_restricted. Slots sum quotas over sections. Original exposure means the existing panel pipeline. Wave means directional Fourier.

Follow the parent and external README input preparation, including original panels, tissue scores, sections.csv and SRTsim draws. Run from extension/:
    
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
    python external/unrestricted.py panels
    python external/unrestricted.py cortex
    python external/unrestricted.py scDesign3 /path/to/extracted/files
    python external/free_summary.py panels cortex scDesign3

Alternatively extract reserve_grid.zip into external/ and run only the last command. Checks compare all 6,048 one-eighth baseline counts and restricted gains and losses against sections.csv and runs.zip.
