# When do spatial discoveries reflect depth?

[Case metrics](case_metrics.csv) · [Marker ranks](marker_ranks.csv) · [Earlier checkpoint](../../../../docs/r-benchmark-local-checkpoint.md)

Use this as a four-figure presentation. Results below come from reruns of the branch designs at f3131373, restricted to completed method panels. Gene-wise BH at 10% within each panel. The 64-case checkpoint is historical, not rerun. R batching validation passed locally. Concurrent nnSVG jobs were killed; no incomplete method is scored here.

## 1. Start with the null

Show counts of panels with any calls. Raw SPARK-X: 0/8 under flat depth (mean fraction of p≤.05 = .046), versus 32/32 under spatial depth in the earlier relative-abundance null. Log Moran: 3/8 versus 32/32. Flat seeds 14000–14003 each provide n=100 and 400. Designs differ beyond exposure; this is a diagnostic contrast, not a causal estimate. Spatial depth makes raw counts spatial even at constant relative expression.

## 2. Separate ordering from calibration

Earlier mixed panels: fixed and refitted residual Moran had identical .692 AP; mean FDP .064 versus .080 and recall .407 versus .422. Refitting changes the reference distribution. Show the checkpoint's separate log-statistic ablation next: AP .729 in both arms, FDP .667 to .075 under fitted count-null simulation. Avoid claiming a uniform refit advantage.

## 3. Challenge the spatial model

Seeds 13000–13003; 400 spots, 200 null and 40 signal genes including ten waves per panel. AP and mean realized FDP cover all patterns; hits count only periodic genes. Log Moran uses panel totals here.

|Method|AP|Mean FDP|Wave hits /40|
|---|---:|---:|---:|
|SPARK-X raw|.163|.833|40|
|SPARK-X with exposure, mixture|.930|.100|32|
|SPARK-X with exposure, single|.777|.286|9|
|Log Moran|.671|.823|30|

Plot paired seed points. Raw SPARK-X called every gene. The mixture advantage is specific to this design; compare at equal false-positive budgets next.

## 4. Test whether stable lists recover markers

Six hash-verified DLPFC sections, three donors, 500 sampled spots per section, 11 reference markers plus 245 background genes. Use the branch real runner with --real --real-genes 256 --real-spots 500 --include-markers --threads 1 and summarize_real_r_methods.py. The log statistic uses full-library exposure here.

|Method|Calls summed across sections|Top-20 hits /66|Top-50 hits /66|Mean top-50 overlap same / different donor|
|---|---:|---:|---:|---:|
|Raw SPARK-X|766|38|50|31 / 25|
|Covariate SPARK-X|140|46|58|24 / 20.08|
|Log Moran exposure|240|48|58|26.33 / 23.25|

Connect sections by donor. The adjusted test recovers more marker appearances despite less overlap. Neither overlap nor marker recovery establishes real FDR. These are repeated gene-section observations, not independent validations.

## Next experiment

Hold geometry, underlying rates and pattern strengths fixed; cross flat vs spatial depth with exact vs biased exposure. Compare conditional-only rank aggregation to mixed-target aggregation, best prespecified singleton and a redundant-copy control. Lock weights on development seeds. Report held-out AP, null-tail rates, realized FDP, power by frequency and donor-wise marker recovery. Keep raw-only spatial signals in a separate sensitivity list. Do not infer localization from global scores.

CSV: rate = label-null fraction p≤.05; fdp uses zero when no calls; recall covers all signals; hash identifies counts, coordinates and exposure. Read gene-level label strings using keep_default_na=False. The branch periodic runner's generic small_focal metric is undefined after replacement; compute wave hits from label == periodic and qvalue_BH <= .10 instead.
