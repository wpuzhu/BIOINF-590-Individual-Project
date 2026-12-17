# Depth, pattern recovery and tissue checks

## 5. Which null is being tested?

A conditional null means E[Y_ig | e_i] = e_i q_g: count differences caused by capture depth alone are allowed. This is the internal generator's null. Its depth increases with x (exp[2.8(x−0.5)+noise], log SD 0.25), multiplied by 1 or 0.25. Stress adds a threefold upper-region jump, removes a corner and changes dispersion by location. A null for spatial mean need not be a null for spatial variance. The NB residual model has a structural advantage here.

[36 fresh seeds](offset_trials.csv), balanced over depth and stress, 40/240 positives. Each comparison uses the same counts, six-neighbor graph and depth vector for both transformations. Log uses log(1+10000 Y / normalized library), scaling depth to the mean observed total; residual uses (Y−μ)/sqrt(μ+φμ²), with μ=e times pooled rate and φ estimated by moments. Mean average precision (AP; higher is better):

|Null construction|Depth supplied|Log Moran|Residual Moran|
|---|---|---:|---:|
|Internal|Known generator|.537|.809|
|Internal|Observed panel total|.532|.800|
|Internal|Constant|.344|.277|
|Jointly permuted null rows|Original generator|.641|.384|
|Jointly permuted null rows|Observed panel total|.975|.844|
|Jointly permuted null rows|Constant|.991|.993|

Permutation breaks the link between null counts and original depth but leaves positives untouched. This creates an easy alternative including depth signal. It is a mechanism check, **not** a reproduction of Li et al. An independent-per-gene shuffle is also in the CSV. The apparent winner changes when the adjustment is incompatible with the null.

[External pilot](../../docs/external-moran-ablation.md) · [paper](https://doi.org/10.1186/s13059-025-03731-2) · [public generator](https://github.com/openproblems-bio/task_spatially_variable_genes/blob/main/src/data_processors/simulate_svg/script.R). The public code mixes fitted means with row-permuted means. Zero spatial weight does not guarantee proportionality to the synthetic total. The exact archive version has not been verified. Four templates × two paired depths (full or 25% binomial thinning), 50% positives. Do not compare absolute AP with the internal design.

Archived input metadata match between arms. Fixed-dispersion residual Moran: mean AP .710 → .854, mean realized false discovery proportion .332 → .027, all-null panels with calls 6/8 → 0/8 when switching from scaled full count-layer totals to constant exposure. Log Moran stayed library-adjusted (.729 AP). The revised runner uses the same exposure for both; only smoke-tested on fixtures because the [raw archive](https://zenodo.org/records/18193366) was unavailable. Do not present a corrected external winner. Next: cross both simulators with matched prevalence and thinning, estimate depth on disjoint controls, and repeat all-null calibration by template.

## 6. Which shapes survive a fixed follow-up budget?

Original table: 40 slots among 256 genes; 8 positives per shape × 5 shapes. Each cell averages hits/8 over 30 held-out runs. [Revised trials](pattern_trials.csv) · [recall](pattern_summary.csv). Six shapes × 8 genes plus 208 nulls; take 48 per method per run. Random ranking expects 48/256 = 18.75% recall. AP instead averages precision at successive positive ranks (weighted by recall increments), pooling all shapes. Neither is a significance test.

36 seeds, 500 random positions, 2/4/6 cycles balanced across seeds. NB mean = exposure × rate × (1 + strength × shape), strengths .12 and .24. Shapes share rates and dispersion and have exposure-weighted mean zero and variance one. This equalizes expected totals and relative modulation, not statistical information. Same six scores on tissues and simulations: residual neighbor product (Moran), negative neighbor differences squared (Geary), Hotspot DANB Z, planar projection, axis Fourier projection and max absolute local sum at 10/40 neighbors. Simulations supply generator exposure; tissue uses observed total.

At .24 Fourier recovers 279/288 axis waves vs 93/288 random-angle waves. The paired difference is 64.6 percentage points (95% percentile interval 58.0–70.8 from 5,000 seed bootstraps). Axis waves exactly match the search basis. This estimates sensitivity to alignment under this design, not universal periodic detection. Scan leads on patches and Trend on gradients. Test rotated bases on fresh seeds before claiming generalization.

## Tissue checks

[Pinned sources](fetch.py) · [section summaries](tissue_summary.csv) · [region directions](region_summary.csv). Mouse olfactory bulb Rep11/12: [nine literature markers](https://www.nature.com/articles/s41467-024-44835-w). HER2ST A1–D1: [lineage panel rationale](https://link.springer.com/article/10.1186/s12967-026-08308-6). See tissue_check.py for exact lists. Rank among genes detected at ≥5% of spots. Top decile counts are marker-section occurrences, not independent genes. Mean win is the fraction of 50 non-panel genes outranked, selected by distance in mean-expression and detection ranks. Background genes can also be spatial.

Hotspot, Moran and Geary each recover 18/18 bulb occurrences; breast 22/37, 20/37 and 19/37 respectively. Three A1 markers were ineligible. Separately compare pooled counts per 10,000 in invasive vs connective regions using uniquely matched annotations within 0.1 coordinate units, before filtering. EPCAM is higher in 4/4, KRT18 in 1/4, VWF in 0/4. These are directional descriptions, not malignancy labels, patient-level tests or FDR estimates. Cell composition and region size can change directions.

## Reproduce from this directory

Python 3.12, curl and the parent project's dependencies. Use a clean working directory for generated data. Do not commit downloaded matrices.

```bash
python -m pip install hotspotsc==1.1.3 numpy scipy pandas scikit-learn anndata
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python offsets.py ..
python audit_patterns.py
python fetch.py
python tissue_check.py
python summarize_audit.py
```
