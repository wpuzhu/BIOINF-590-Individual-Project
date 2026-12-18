# Supporting evidence: five checks on spatial gene rankings

[Current results](../spatial_benchmark/overview/README.md) · [Reproduction guide](../spatial_benchmark/README.md)

[Project home](../README.md) · [Replication](../spatial_benchmark/README.md)

Each round revisits the interpretation of the preceding results. AP is average precision. Differences compare methods on the same matrix. Intervals below use the 2.5th and 97.5th percentiles of 5,000 bootstrap means of paired seed differences. They describe simulator variability, not independent tissue replication or simultaneous inference.

## 1. Is the pooled advantage an artefact of averaging?

[Paired results](../spatial_benchmark/audit/paired.csv). Split the original 36 runs into four cells with nine seeds each. With observed totals, residual minus log AP is +.321 (quarter regular), +.194 (quarter stressed), +.284 (full regular), +.271 (full stressed). Constant exposure produces +.011 [−.010,.033] in quarter regular but −.143 [−.168,−.114] in quarter stressed. The pooled reversal is not universal. Stress changes mask, exposure and dispersion together. The earlier null shuffle is a diagnostic only.

## 2. Does the advantage require an NB generator?

[Means](../spatial_benchmark/audit/independent.csv) · [Trials](../spatial_benchmark/audit/independent_trials.csv). Use 32 new seeds, 360 spots, 40/240 positive sinusoidal genes with log amplitude .60. Compare Poisson counts and Poisson with independent lognormal multipliers of mean one (log SD .7). Compare uniform, randomly permuted and spatial exposures (same multiset for the latter two). Supply true, panel, constant or conditionally independent Poisson control counts with mean 100 times exposure. The control is simulated, not a measured spike-in.

With controls the paired gaps for flat/random/spatial maps are .014/.083/.410 and .039/.097/.352. Under spatial lognormal noise, constant adjustment gives .394 vs .325, contrary to the earlier ordering. The benchmark still assumes multiplicative exposure and one signal family. The [17-section controls](real-benchmark.md) shuffle observed profiles within depth bins and inject signals; these are not biological labels. See also [R checkpoint](r-benchmark-local-checkpoint.md) and [external offset caveat](external-moran-ablation.md).

## 3. Is Fourier sensitivity caused by rotating the signal or by regenerating observations?

[Means](../spatial_benchmark/audit/rotation.csv) · [Trials](../spatial_benchmark/audit/rotation_trials.csv). Rotate coordinates alone on 36 fresh panels of 500 spots, 16 axis and 16 random waves among 256 genes. Keep counts and depth fixed. Maximise the original four-column projection over frequencies 2–8 and, for the expanded score, four orthogonal frames 22.5 degrees apart. AP at 0/11.25/22.5/45 degrees: .674/.390/.282/.254 vs .823/.575/.823/.823. Grid-aligned invariance follows algebraically; halfway rotations still hurt. The expanded search loses some aligned hits. Budgets 16/32/64 are nested, not replicates.

## 4. Does marker recovery saturate?

[Section counts](../spatial_benchmark/audit/budgets.csv). Hold eligibility and rankings fixed; vary the budget (1%, 5%, 10%). At 1%, Fourier recovers 8/18 bulb occurrences vs Moran 7/18; at 10% it trails 15 to 18. Hotspot’s two extra breast hits over Moran at 10% come from C1 and D1. Repeated markers and sections are dependent. No cutoff was chosen as a confirmatory endpoint.

## 5. Does the region contrast depend on the denominator?

[Regional differences](../spatial_benchmark/audit/regional_contrasts.csv). Subtract connective tissue from invasive cancer. Compare pooled counts per 10,000, the equal-spot mean per 10,000 and the fraction of nonzero spots. EPCAM is positive in 4/4 for all three; KRT18 in 1/4, 2/4 and 4/4. VWF has lower normalised abundance in all four but greater detection in three. Detection depends on depth. Region size and composition vary; these are descriptive contrasts, not patient-level tests. Three sections have CD3E available. Match counts include other annotated tissue classes.

[Earlier work](history.md)
