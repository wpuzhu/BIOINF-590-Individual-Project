# Targeted tests of the two sensitivity analyses

The primary residual Moran analysis uses **one dispersion per gene** and a **fixed-fit parametric null**. Two sensitivity analyses each change one assumption:

- **S1, dispersion by depth stratum:** separate dispersions for spots at or below versus above median exposure.
- **S2, refit null:** re-estimate mean and dispersion inside every null draw (parametric bootstrap).

In the matched ablations, each moved recall and FDP by about one point, which left their role unclear. The two experiments here test what each one is meant to fix.

## Main findings

| | Question | Result | Verdict |
|---|---|---|---|
| **S1** | Does one dispersion per gene miscalibrate residual Moran when dispersion differs by depth? | No. With the shallow-to-deep dispersion ratio varied from 1/8 to 8, the null false-positive rate at α = 0.05 stayed at 3.9–4.5% for both variants (nominal 5%), and no all-null scenario produced a call. | The primary analysis is robust to depth-dependent dispersion. S1 is unnecessary for calibration. |
| **S2** | Are fixed-fit p-values calibrated when parameters are estimated? | Fixed-fit p-values are **conservative**. With 100 spots, 2.7–3.1% of null genes had p ≤ 0.05 against 4.5–4.8% for an oracle null that knows the true parameters. Refit matched the oracle (4.6–5.5%). With 400 spots the gap shrank (fixed 3.3–4.8%, refit 4.1–5.3%). Every discordant call went to refit (McNemar p < 0.002 in every regime). | Refit removes a small-sample conservative bias. The bias shrinks as spots increase, which explains the ~1-point recall gain on the 400-spot simulator and the lack of new marker hits on DLPFC (thousands of spots). |

## S1: depth-dependent dispersion

**Design.** The project 20×20 grid uses the simulator's left-to-right exposure gradient, so shallow spots cluster on the left. Each panel has 400 null genes; mixed panels also have 20 gradient, 20 layer and 20 focal SVGs. The true dispersion ratio φ_shallow/φ_deep ranges over 1/8, 1/4, 1/2, 1, 2, 4 and 8, with the geometric mean held at the base value. Each ratio has 6 seeds × 2 depths × mixed or all-null panels, 24 scenarios in total. Both variants share the observed fit and use the same 199 fixed-fit null draws. As a sanity check, S1 recovered the planted ratio: an estimated median of 6.5 for a true ratio of 8.

| φ_shallow/φ_deep | Null p ≤ .05, primary | Null p ≤ .05, S1 | Recall (BH 10%), primary / S1 | FDP, primary / S1 | All-null scenarios with calls |
|---|---|---|---|---|---|
| 1/8 | 4.2% | 4.4% | 64.6% / 63.8% | 5.1% / 6.0% | 0/12 both |
| 1 | 4.2% | 4.2% | 68.9% / 67.4% | 3.8% / 4.0% | 0/12 both |
| 8 | 4.4% | 4.0% | 69.9% / 70.0% | 6.2% / 4.2% | 0/12 both |

Full table: [`pooled.csv`](../spatial_benchmark/results/sensitivity_s1_depth_dispersion/pooled.csv) · figure: [`s1_dose_response.png`](../spatial_benchmark/results/sensitivity_s1_depth_dispersion/s1_dose_response.png)

**Why it holds.** Moran's statistic on residuals measures whether neighbours deviate in the same direction. Unequal variance between regions changes how large residuals are, not whether neighbouring signs agree, so it does not by itself create autocorrelation under the null. The remaining risk would be depth-dependent **mean** misfit, which this experiment does not test.

## S2: fixed fit versus refit against an oracle

**Design.** Every gene is null. The mean count per spot is log-uniform from 0.03 to 20 under the simulator's exposure gradient. Regimes cross 100 or 400 spots with NB size 1, 5 or 50 (high to low dispersion), with 2,000 genes per regime and **999 draws**. Three p-values are computed per gene:

- **oracle:** the true mean and dispersion are used for the observed score and for the null;
- **fixed:** the primary analysis;
- **refit:** S2.

| Spots | NB size | Null p ≤ .05: oracle | fixed (primary) | refit (S2) | KS distance from uniform: fixed / refit |
|---|---|---|---|---|---|
| 100 | 1 | 4.5% | **3.1%** | 5.5% | 0.084 / 0.012 |
| 100 | 5 | 4.8% | **2.7%** | 4.6% | 0.101 / 0.021 |
| 100 | 50 | 4.8% | **2.8%** | 4.8% | 0.107 / 0.020 |
| 400 | 1 | 5.2% | 4.8% | 5.2% | 0.040 / 0.013 |
| 400 | 5 | 4.4% | 3.3% | 4.1% | 0.044 / 0.026 |
| 400 | 50 | 4.5% | 3.5% | 4.7% | 0.068 / 0.031 |

95% Clopper–Pearson intervals and α = 0.01 and 0.10 results: [`pooled_by_regime.csv`](../spatial_benchmark/results/sensitivity_s2_null_calibration/pooled_by_regime.csv) · figure: [`s2_calibration.png`](../spatial_benchmark/results/sensitivity_s2_null_calibration/s2_calibration.png)

**Why fixed fit is conservative.** The observed score is standardised with parameters fitted to that same data, which absorbs part of its variation. Fixed-fit null draws are standardised with parameters that were not fitted to them, so the null scores spread out more and the p-values come out too large. Refit gives every null draw the same fitting step as the observed data. The effect is a small-sample one, and it fades as the number of spots grows.

**What this means for the earlier results.** Because fixed and refit share rankings, refit can only move the threshold. These experiments show which threshold is correct: refit's. The ~1-point higher recall and FDP for refit on the 400-spot project simulator is the size of the conservative bias at 400 spots. DLPFC sections have about 3,500–4,800 spots, where the bias should be smaller still. That fits refit adding 119–146 borderline calls but no new marker hits.

## Suggested wording for the report

> Two sensitivity analyses tested the primary residual Moran analysis. Estimating dispersion separately for shallow and deep spots (S1) did not change calibration even when the true dispersion ratio was eightfold, so the single-dispersion model is adequate for this statistic. Against an oracle null, fixed-fit p-values were conservative with 100 spots (2.7–3.1% of null genes at α = 0.05 versus 4.5–4.8% for the oracle); refitting the null in each draw (S2) matched the oracle. The bias was smaller with 400 spots and should be negligible in full Visium sections.

## Reproduce

```bash
cd spatial_benchmark
python scripts/run_sensitivity_s1_depth_dispersion.py --out results/sensitivity_s1_depth_dispersion          # ~18 min, 1 CPU core
python scripts/run_sensitivity_s2_null_calibration.py --out results/sensitivity_s2_null_calibration --genes 2000  # ~10 min, 1 CPU core
python scripts/summarize_sensitivity.py
```

**Limits:**
- Simulations only: real-tissue dispersion ratios by depth were not measured, because the DLPFC count matrices are not stored in this repository.
- S1 varies dispersion, not a depth-dependent mean.
- S2 uses 999 draws, so p-values below 0.001 are not resolved.
