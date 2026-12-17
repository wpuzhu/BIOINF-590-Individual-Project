# Real-data benchmark of overall SVG detectors and aggregations

**Question.** On measured spatial transcriptomics sections (not our simulator), which overall-SVG detectors and which ways of combining them rank and call spatial genes best, when do they fail, and is depth adjustment the key ingredient?

Branch `real-data-benchmark`, run 14 December 2026 on 2 CPU cores. Code: [`spatial_benchmark/realbench/`](../spatial_benchmark/realbench) and [`scripts/run_realbench.py`](../spatial_benchmark/scripts/run_realbench.py). All numbers are in [`results/realbench/`](../spatial_benchmark/results/realbench).

## Answers in brief

| Question | Answer from this benchmark | Strength of evidence |
|---|---|---|
| Is depth adjustment the key? | **Yes, when the depth map is spatial**, which is common: 13 of 17 primary sections have depth Moran's I above 0.2. Keeping each section's depth map, unadjusted SPARK-X called 67% of genes that had no spatial signal beyond depth, and raw-count Moran called 71%. With a depth covariate SPARK-X called 12%; residual Moran called 10%. The ranking gain from adjustment is larger in sections with a stronger depth map. | Strong for calls; moderate for ranking (interval for the depth correlation crosses 0 for most pairs) |
| Is log-Moran or SPARK-X best? | Neither. Log-Moran is a solid middle (AP 0.81 with the depth map removed, 0.70 with it kept). **Official SPARK-X is perfectly calibrated when depth is not spatial and the most fooled method when it is** (AP 0.47; 75% FDP at BH 10%). | Strong |
| Which single detector ranks best? | **SpatialDE** (AP 0.84 / 0.79; best in 10 of 17 sections with the depth map kept) and **Hotspot's normal model** (0.83 / 0.80; best in 5) are the most accurate and best calibrated. Residual Moran is the best fast option (0.82 / 0.74). | Moderate: top methods' intervals overlap |
| Do aggregations help? | **Rank-based aggregation of screened, depth-aware members** (Castl rank, mean rank, RRA, Stouffer ranking) matches the best single detectors. **P-value aggregation over all members is harmful**: one miscalibrated member (SpaGFT) makes Fisher, ACAT, harmonic-mean-p and min-p call 29–34% of genes in fully permuted sections. Castl's official p-value module has an extra defect (below). | Strong for the harm; moderate for the benefit |
| Does it differ by platform? | Imaging sections have weaker depth maps (Moran's I of depth 0.07–0.46 vs up to 0.80 for ST), so depth adjustment matters less there; differences between good methods are within noise (only 4 imaging datasets). | Weak (few imaging datasets) |
| Which patterns are hard? | Annotated regions and small focal patches are found far less often than smooth gradients by every method (AP 0.24–0.46 for regions; 0.34–0.64 for focal patches, vs 0.82–0.99 for smooth). | Strong |
| Are reproducible lists accurate lists? | No. Spanve and raw-count Moran had the most reproducible top-100 lists across replicate sections, yet among the worst accuracy. A non-spatial variance ranking was as reproducible (0.64) as log-Moran (0.58), because scores that track abundance are reproducible. | Strong |

## Data

31 public sections from 9 studies, all mirrored on GitHub (the workspace cannot reach Zenodo, Figshare, 10x, Bioconductor or NCBI). [`scripts/fetch_public_data.sh`](../spatial_benchmark/scripts/fetch_public_data.sh) pins the commits.

| Study / platform | Sections | Spots or cells | Genes kept | Source |
|---|---|---|---|---|
| Mouse olfactory bulb, ST (Ståhl 2016) | rep11 (layer labels), rep12 | 262, 282 | 1,000 | MERINGUE, Giotto datasets |
| Breast cancer layers, ST (Ståhl 2016) | 4 layers | 251–264 | 1,000 | MERINGUE |
| HER2+ breast cancer, ST (Andersson 2021) | 8 patients × 2 sections | 176–695 | 1,000 | almaan/her2st |
| Squamous cell carcinoma, ST (Ji 2020) | patient 2, 3 replicates | 638–666 | 1,000 | Giotto datasets |
| Mouse coronal brain, Visium | 1 | 2,702 | 1,000 | MERINGUE |
| Cerebellum Purkinje region, Slide-seq | 1 | 883 | 191 | MERINGUE |
| Somatosensory cortex, osmFISH (Codeluppi 2018) | 1 (central 5,000 of 5,328 cells) | 5,000 | 33 | Giotto datasets |
| Cortex/SVZ and olfactory bulb, seqFISH+ (Eng 2019) | 2 fields of view (cortex FOV 5, bulb FOV 4) | 281, 346 | 1,000 | Giotto datasets |
| Hippocampus field 43, seqFISH (Shah 2016) | 1 | 131 | 249 | SPARK-Analysis |

Genes detected in at least 5% of spots, the 1,000 most expressed kept. **Excluded:** MERFISH hypothalamus (Moffitt 2018) and STARmap tables reachable here are volume-normalised values whose within-cell ratios are not integers, so counts cannot be recovered; DLPFC (spatialLIBD) and the Li & Patel scDesign3 archive are not reachable.

**Primary set** (null and injection experiments): one section per tissue dataset plus the first section of each of the 8 HER2 patients, 17 sections treated as 17 independent datasets. **Replicate set**: 11 pairs of sections from the same tissue or patient.

## Methods compared

| Family | Methods | Implementation |
|---|---|---|
| Graph autocorrelation | Moran's I and Geary's C on log-normalised expression (6-NN), Moran on raw counts | own vectorised code, randomisation-variance normal p |
| Count residual | Residual Moran (NB Pearson residuals, one dispersion), Refit Moran (parametric bootstrap with refit, 199 draws) | project code |
| Kernel | SPARK-X (mixture of 11 kernels, ACAT), + log-depth covariate, on log-normalised input | port of `xzhoulab/SPARK` `sparkx.R`. With two coordinate columns the Davies mixture has equal weights, so the p-value is exactly χ²₂ of stat/λ_G; tested against the quadratic form |
| Count autocorrelation | Hotspot (DANB, default k=30), Hotspot normal model | `hotspotsc` 1.1.3 |
| Gaussian process | SpatialDE (NaiveDE stabilisation, log-depth regressed out) | `SpatialDE` 1.1.3; skipped above 3,000 spots |
| Distribution / spectral / binary | Spanve, SpaGFT, BinSpect-kmeans | `Spanve` 0.1.6, `SpaGFT` 0.1.3, port of Giotto BinSpect |
| Non-spatial control | Highly variable genes | lowess-detrended variance |
| Aggregation | Cauchy/ACAT, Fisher, Stouffer, harmonic mean p (Landau-calibrated), Bonferroni min-p, robust rank aggregation (Kolde), mean rank, **Castl rank, p-value and stability modules** | Castl functions imported unchanged from `TheY11/Castl` |

Aggregations run over 8 members (Moran log, Geary log, SPARK-X, Hotspot, Spanve, SpaGFT, BinSpect, Residual Moran) and over a **screened** set chosen after the permutation runs (Moran log, Geary log, SPARK-X + depth covariate, Hotspot, Residual Moran). The screened set was chosen with the null runs and evaluated on separate injection runs, but it should be confirmed on new sections.

Not run: nnSVG, SPARK, MERINGUE and the official R SPARK-X (no R here), SOMDE (does not build), Sepal (grid only). Small compatibility shims restore removed NumPy/SciPy/pandas aliases for SpatialDE and Spanve; no method logic was changed.

## Controls built from real counts

No parametric simulator is used. Every control re-uses the measured counts.

| Control | Construction | What it tests |
|---|---|---|
| Spots permuted (`perm_global`, 2 seeds) | whole spot profiles shuffled over locations | calibration when nothing is spatial |
| Depth map kept (`perm_depth`, 2 seeds) | profiles shuffled only within depth deciles | whether a method calls genes whose only spatial structure is sequencing depth |
| Injection (`inject_global` 3 seeds, `inject_depth` 2 seeds) | on either background, 10% of genes (≥10) have their **own observed values re-ordered** along a real template: smoothed principal component of the section, annotated layer or cell type, or a focal patch (5% of spots); strength 0.5/0.7/0.9; values only move between spots of similar depth | ranking (AP) and calls (recall, FDP) with exact marginals and realistic depth coupling |
| Thinning (50%, 20%) | binomial thinning of real counts | stability of the top-100 list at lower depth |
| Replicates | original sections of the same tissue/patient | reproducibility of rankings |

An early version re-ordered values across all spots. That broke each injected gene's natural coupling to depth, so depth normalisation alone revealed it: the non-spatial HVG control reached AP 0.61. Re-ordering within depth deciles brought the HVG control back to chance (AP 0.14 against a prevalence of 0.10–0.30).

Uncertainty: means over datasets with 95% intervals from a cluster bootstrap over the 17 independent datasets (2,000 resamples); rank probabilities from the same bootstrap; Friedman tests across datasets (all p < 10⁻⁶).

## Results

### 1. Calibration on real nulls

![Null calibration](real-benchmark/fig1_null_calibration.png)

- With spots permuted, most detectors stay under 5% false calls at BH 10%. **SpaGFT's p-values are not valid** (34% of null genes called; 34–55% of p-values below 0.05 at every detection level).
- With the depth map kept, methods that do not condition on depth call most genes: raw-count Moran 71%, SPARK-X 67% (52% with its native BY 5%), BinSpect 48%. Log-normalisation alone is only a partial fix (log-Moran 35%, SPARK-X on log input 33%). Depth-conditioned methods stay near 10%: residual Moran 10%, Refit Moran 9%, SpatialDE 11%, SPARK-X + depth covariate 12%, Hotspot 17%. **Hotspot's normal model called 1.5%.**
- By detection rate: log-Moran and residual Moran are calibrated in every bin (2.6–6.5% p < 0.05). Hotspot (DANB) inflates for highly detected genes (15% p < 0.05 above 90% detection). **Refit Moran inflates for sparse genes** (18% p < 0.05 at 5–10% detection), which suggests the NB refit null fits sparse genes poorly.

### 2. Ranking accuracy

![Average precision](real-benchmark/fig2_ranking_ap.png)

| Method | AP, depth map removed | AP, depth map kept | FDP at BH 10%, depth kept | Null genes called, depth kept |
|---|---|---|---|---|
| SpatialDE | 0.84 [0.78, 0.89] | 0.79 [0.69, 0.87] | 0.11 | 0.11 |
| Hotspot normal model | 0.83 [0.78, 0.88] | 0.80 [0.74, 0.86] | 0.20 | 0.02 |
| Castl rank, screened members | 0.83 [0.78, 0.88] | 0.74 [0.66, 0.82] | 0.32 (top 10%) | 0.10 (top 10%) |
| Residual Moran | 0.82 [0.78, 0.86] | 0.74 [0.65, 0.81] | 0.43 | 0.11 |
| Moran log | 0.81 [0.76, 0.87] | 0.70 [0.60, 0.79] | 0.64 | 0.35 |
| Refit Moran | 0.80 [0.75, 0.85] | 0.70 [0.59, 0.79] | 0.40 | 0.09 |
| Hotspot (default) | 0.77 [0.70, 0.84] | 0.66 [0.54, 0.77] | 0.49 | 0.17 |
| SPARK-X + depth covariate | 0.72 [0.65, 0.78] | 0.66 [0.57, 0.75] | 0.30 | 0.12 |
| SPARK-X (official recipe) | 0.70 [0.63, 0.77] | 0.47 [0.36, 0.59] | 0.75 | 0.67 |
| SpaGFT | 0.74 [0.67, 0.80] | 0.56 [0.45, 0.67] | 0.84 | 0.67 |
| BinSpect | 0.65 [0.57, 0.73] | 0.54 [0.44, 0.64] | 0.68 | 0.48 |
| Spanve | 0.42 [0.30, 0.55] | 0.43 [0.32, 0.55] | 0.26 | 0.11 |
| HVG (non-spatial control) | 0.14 | 0.13 | – | – |

Full table with every method and metric: [`summary.csv`](../spatial_benchmark/results/realbench/summary.csv).

- **Per section** (depth map kept, detectors only), SpatialDE ranked first in 10 of 17 sections and Hotspot's normal model in 5 ([`extra_winner_by_section.csv`](../spatial_benchmark/results/realbench/extra_winner_by_section.csv)). Among methods run on every dataset, Hotspot's normal model was best in 98% of bootstrap resamples (SpatialDE is excluded there because it skipped osmFISH).
- **FDP at nominal BH 10% is above 10% for almost every method once depth is spatial**, including depth-adjusted ones. Only SpatialDE (11%) is close. Nominal FDR on real tissue is not trustworthy for most detectors.

### 3. Which patterns

![Pattern breakdown](real-benchmark/fig3_pattern_breakdown.png)

Smooth gradients are easy for every spatial method (AP 0.82–0.99). Annotated regions (only 3 labelled sections) and 5%-of-spots patches are hard; SpatialDE drops to 0.28 on regions. AP is comparable down a column (methods), not across columns, because positives per column differ.

### 4. Is depth adjustment the key?

![Depth adjustment](real-benchmark/fig4_depth_adjustment.png)

| Comparison (depth map kept) | Mean AP gain | Gain where depth Moran's I > 0.4 (9 sections) | Gain where ≤ 0.4 (8) | Spearman with depth Moran's I [95% CI] |
|---|---|---|---|---|
| Moran log − Moran raw counts | +0.13 | +0.18 | +0.09 | 0.38 [−0.22, 0.93] |
| SPARK-X + depth covariate − SPARK-X | +0.19 | +0.23 | +0.13 | 0.49 [−0.06, 0.86] |
| Hotspot normal − Hotspot DANB | +0.14 | +0.22 | +0.06 | 0.65 [0.21, 0.89] |
| Residual Moran − Moran log | +0.04 | +0.05 | +0.02 | 0.44 [−0.01, 0.77] |

With the depth map removed the same gains shrink (+0.06, +0.02, +0.06, +0.01). Depth adjustment is the largest single design factor for calls, and it matters for ranking in proportion to how spatial the depth map is. How depth is adjusted matters too: offset NB residuals (residual Moran) and linear regression on depth (Hotspot normal, SpatialDE) beat log-normalisation, and Hotspot's default DANB model is weaker than its own normal model.

**Caveat.** In these controls depth is a nuisance by construction. In real tissue, depth also tracks composition (Bhuva et al. 2024), so adjusting for depth can remove real biology. The controls show what each method does with depth; they cannot say whether a given tissue's depth map is technical.

### 5. Aggregation

- **P-value aggregation inherits the worst member.** With all 8 members, Fisher, ACAT, harmonic mean p and min-p called 29–34% of null genes in fully permuted sections, because SpaGFT's invalid p-values dominate. Screening members fixes most of this (ACAT 6.7%, min-p 6.2%), but depth-kept nulls still reach 37–47% because log-Moran and Geary are in the screened set.
- **Rank aggregation is the safer way to combine.** Castl rank, mean rank and RRA over screened members are within noise of the best single detectors in both backgrounds (AP 0.83/0.74). They do not beat SpatialDE or Hotspot's normal model.
- **Castl's official p-value module has two defects.** It sums, rather than averages, Cauchy statistics, so with 8 independent uniform p-values 29% fall below 0.05 (unit test `test_castl_cauchy_sum_is_anticonservative`). It also does not clip p = 0 or p = 1; tan(±π/2) ≈ ±1.6×10¹⁶ then swamps the sum. SpaGFT returns p = 1 for 12% of genes and Spanve for 4%, which collapses its ranking (AP 0.45 vs 0.70 for ACAT on the same members).
- **Castl's stability module** (artificial genes from shuffled matrix entries) is very conservative: 0.1% of null genes called with spots permuted and 1.3% FDP with injected genes, but recall is only 56% (vs 59–78% for single detectors at BH 10%).

### 6. Sensitivity to graph size and Hotspot model

![Sensitivity](real-benchmark/fig7_sensitivity.png)

A 10–20-neighbour graph ranks slightly better than 6 for Moran and residual Moran (AP +0.01–0.02), and 4 neighbours is worst; intervals overlap. A larger graph raises log-Moran's depth-driven false calls (31% at k=4 to 41% at k=20) but not residual Moran's (10–12%). Hotspot's model choice matters more than its k.

### 7. Robustness, reproducibility and what they do not show

![Robustness and replicates](real-benchmark/fig5_robustness_replicates.png)

After thinning to 20% depth, 52–69% of the top-100 list survives for most detectors (SpaGFT 43%, BinSpect 38%). Across replicate sections, Spanve (73%) and raw-count Moran (62%) share the most genes, but their scores follow abundance (Spearman with mean expression 0.70 and 0.56, vs 0.24 for log-Moran) and depth. The non-spatial HVG ranking is about as reproducible (64%) as log-Moran (58%). **Reproducibility should not be used as a stand-alone measure of accuracy.**

### 8. Runtime

![Runtime](real-benchmark/fig6_runtime.png)

All detectors except SpatialDE and Refit Moran take under 2 s per section; on the 2,702-spot Visium section SpatialDE took 68 s and Refit Moran 49 s. The full benchmark (31 sections; 12 control runs for each of the 17 primary sections) ran in under 2 hours on 2 cores.

## Findings worth following up

1. **Hotspot's normal model beat its default DANB model** on ranking and depth-kept calls. Check on Visium/Slide-seq at scale, and whether DANB's pooled dispersion causes the inflation for highly detected genes.
2. **Refit Moran is anti-conservative for sparse genes** (18% p < 0.05 at 5–10% detection). Try a zero-inflated or pooled-dispersion refit, or apply a detection filter before calling.
3. **SpatialDE was the most accurate and best-calibrated detector** but is cubic in spots. Test SpatialDE2 or nnSVG (R) on the same controls, and a subsampled or inducing-point SpatialDE for large sections.
4. **Use residual Moran (or Hotspot normal) as the default ranker** instead of log-Moran, with a 10-neighbour graph. Gains are modest when depth is not spatial and larger when it is.
5. **Do not trust nominal FDR on real tissue.** Only SpatialDE kept FDP near 10% once depth was spatial. Report fixed-budget lists with the stability measures already in the pipeline, or calibrate the cut-off with the depth-kept permutation control.
6. **Screen ensemble members on real nulls before combining p-values**, and prefer rank aggregation. Castl's p-value module should average Cauchy statistics and clip p-values, as SPARK-X's own ACAT does. Worth reporting to the authors.
7. **SpaGFT's p-values are invalid** under permutation (34–55% below 0.05). Use its score only.
8. **Regions and small focal patches remain the weak spot for every method.** A focused benchmark with more annotated sections (DLPFC layers, once reachable) is needed.
9. **Depth as nuisance or biology.** Repeat the depth-kept controls with depth-matched permutation inside annotated regions; this would separate composition-driven depth from technical depth.
10. **Confirm the screened ensemble and the depth-gain correlation on new sections** (the screen was chosen after the null runs, and 17 datasets give wide intervals). Priority data: DLPFC 12 sections, Li & Patel archive, and Xenium sections with negative-control probes, which would give real-tissue FDR directly.

## Limitations

- **Injection re-orders real values along real templates** but is still a construction. The true SVGs of the original sections are unknown, and the null genes in injection runs are permuted.
- **Depth-kept permutation keeps depth only at decile resolution.** Within-decile depth differences and any non-linear dependence on depth remain in the null genes.
- **Platform coverage is uneven:** 13 sequencing and 4 imaging datasets, one Visium and one Slide-seq section, and seqFISH+ fields of 281–346 cells. Platform conclusions are weak.
- **SPARK-X and BinSpect are ports.** The SPARK-X port is exact for the two-coordinate case and passes a quadratic-form test, but it was not compared with R output here. BinSpect follows Giotto's k-means route but uses a k-NN rather than a Delaunay graph.
- **Coverage gaps:** sensitivity methods were run on one seed of each control (Hotspot normal model has no fully-permuted or thinning runs), and SpatialDE is missing for the 5,000-cell osmFISH section.

## Reproduce

```bash
cd spatial_benchmark
REALBENCH_DATA=~/ext scripts/fetch_public_data.sh
export REALBENCH_DATA=~/ext REALBENCH_CACHE=~/realbench_cache
python scripts/run_realbench.py --sections primary --scenarios perm_global:1,2 perm_depth:1,2 inject_global:1,2,3 inject_depth:1,2 original:0 thin50:1 thin20:1
python scripts/run_realbench.py --sections replicates --scenarios original:0
python scripts/run_realbench.py --sections primary --methods members --scenarios aug_inject_global:1 aug_perm_global:1
python scripts/run_realbench.py --sections primary --methods sensitivity --scenarios perm_depth:1 inject_global:1 inject_depth:1 original:0
python scripts/analyze_realbench.py && python scripts/realbench_extra_stats.py && python scripts/make_realbench_figures.py
python -m unittest tests.test_realbench
```
