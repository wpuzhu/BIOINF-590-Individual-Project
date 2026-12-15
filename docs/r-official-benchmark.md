# Official R methods: recovery, matched benchmarking, and interpretation

**Work in progress:** the planned runs are executing. Numerical results and completion coverage will be added after validation.

This report extends the latest `sensitivity-analyses` branch (`6068a377`), preserving
its S1/S2 findings. The priority is executing official R methods, not replacing them
with the project's earlier `sparkx_like` or other approximations. Final numerical
tables are generated from the frozen runs below; development attempts are separate.

## Scientific question and fairness

The primary simulation question is: **does a gene vary spatially beyond a supplied
exposure/depth factor?** The simulator's null is constant relative abundance:

\[
Y_{ig}\sim\mathrm{NB}(\mu_{ig}=e_i\lambda_g,\;\mathrm{Var}(Y_{ig})=\mu_{ig}+\phi_g\mu_{ig}^2).
\]

When exposure is spatially patterned, a null gene can still have spatially varying
raw counts. Unadjusted SPARK-X can correctly detect that raw-count association.
Calling this a false discovery *against the relative-abundance labels* does not
establish that SPARK-X violates its own null hypothesis. The raw and adjusted arms
therefore address different questions. This distinction is the main new diagnostic
proposed here: **audit the target of inference before comparing a leaderboard**.

| Method | Actual implementation and preprocessing | Primary output |
|---|---|---|
| SPARK-X | Official SPARK 1.1.1, raw counts, 11-kernel mixture | Combined raw p-value |
| SPARK-X covariate | Same code and counts; covariates `(1, e/mean(e))` | Conditional association p-value |
| nnSVG | Official nnSVG 1.17.1, BRISC 1.0.6; `log2(1 + Y/(e/mean(e)))`; default 10 neighbors | GP likelihood-ratio statistic and raw p-value |
| Official Hotspot | hotspotsc 1.1.3, DANB model, supplied exposure, unweighted 6-neighbor graph | Z score and raw p-value |
| Residual Moran | Existing project implementation, one dispersion or two depth strata; fixed or refitted parametric bootstrap | Moran-style score and Monte Carlo p-value |
| Log Moran | Existing library-normalized log counts, approximate normal tail | Classical Moran score and approximate p-value |
| Castl | Pinned upstream aggregation core; rank and p-value modes on three named constituents | Consensus rank; official BY decisions and separate common-BH decisions |

BH at q=0.10 is the common comparison rule for raw p-values. SPARK-X's package BY
adjustment is not silently compared with another method's BH. Castl's official
BY decisions are additionally retained. Rank aggregation is not a calibrated test.
Castl's QS and Stabl/artificial-negative modes are not evaluated by simply running
its rank/p-value aggregation functions.

The residual statistic is `sum(r * (W @ r))/sum(r**2)` with row-normalized W and
`r=(Y-mu_hat)/sqrt(mu_hat+phi_hat*mu_hat**2)`. It is a Moran-style quadratic score,
not exactly the centered classical Moran statistic. The fitted mean comes from the
count model, not from Moran's I. Refit and fixed bootstrap arms share the observed
score and simulated matrices within a dispersion specification. Only refit
re-estimates parameters for each bootstrap matrix. Different dispersion
specifications use the same random seed, not identical count matrices.

## Frozen design

* Main simulation: held-out seeds 12000–12003; requested n=100 and n=400; depth 1
  and 0.25; regular and irregular/heterogeneous-dispersion tissues; mixed and
  all-null panels. This is 64 cases but only four independent seed clusters.
  The irregular n=400 case retains fewer than 400 spots; actual dimensions are
  recorded in each input manifest. Panels contain 240 genes (200 null and 40
  spatial genes in mixed panels); 999 bootstrap draws.
* Flat-depth null control: seeds 14000–14003, n=100/400, all-null 240-gene
  panels with independent NB counts and constant exposure. This satisfies the
  unadjusted raw-count spatial null and distinguishes statistical miscalibration
  from the spatial-depth target mismatch.
* Periodic extension: seeds 13000–13003, four additional 400-spot mixed panels.
  Replace the 10 small-focal genes with sinusoidal genes at 2, 4, and 8 cycles
  across the tissue. Include projection-only SPARK-X and nnSVG k=20 sensitivity
  arms. These cases test a different pattern family without tuning on the main
  simulation results. The existing gradient, layer, and focal genes remain. Sinusoidal genes are
  mathematical stress tests; they do not establish periodic biology in adult DLPFC.
* Real-data matched feasibility benchmark: six DLPFC sections, three donors,
  500 deterministically sampled spots per section, the 11 eligible markers from
  the repository's pre-existing expanded reference plus 245 background genes
  chosen by a fixed name hash from the common 5913-gene eligible set. This is a
  deliberately marker-enriched, reduced panel, not a whole-transcriptome FDR
  evaluation. Every compared method gets the same counts, coordinates, genes,
  and full-library depth. Compare top-20/top-50 marker recovery and within/across
  donor agreement. Neither agreement nor marker recovery is a real-data FDR
  estimate or a count-prediction accuracy measure.
* Exposure-error stress test: four independent seeds 15000–15003 and four smooth
  proxy biases (epsilon=0, 0.15, 0.30, 0.60). Within each seed, the counts and true
  null labels are identical. The supplied proxy is `e * exp(epsilon*(2*x-1))`;
  compare SPARK-X with a covariate, official Hotspot, and one/two-stratum Moran.
  This deliberately violates the fitted nuisance mean; false calls against the
  biological labels measure robustness, not calibration under that wrong model.
* Recovered-data dispersion audit: all detection-eligible genes in each full
  section, comparing shallow and deep halves with the original moment estimator.
  Report clipping frequencies and ratios conditional on neither estimate hitting
  the lower bound. Spatial biology and mean-model error can affect these ratios.

The raw H5AD files match the original SHA256 manifest exactly. They are cached
locally and excluded from Git. `download_benchmark_counts.py` recovers those exact
files. No simulated observations are substituted for real tissue measurements.

## Uncertainty and interpretation

Main endpoint intervals resample **seed-level averages**, preserving all correlated
conditions within a seed. Paired differences use the same seed clusters. Four
clusters give exploratory intervals with limited coverage assurance: widening the
number of genes does not create more independent simulation replicates. With four nonzero paired
seed differences, even agreement in every seed gives a minimum two-sided sign-test
p-value of 2/16=0.125; do not declare a statistically established winner from these
bootstrap intervals alone. Report
condition-specific results alongside pooled results, including pattern-specific
recall, p≤0.05 rates among label-null genes, realized FDP, and the fraction of
all-null panels with any BH call.

At 999 draws the minimum Monte Carlo p-value is 0.001. The finite draw budget
limits BH resolution and can make apparently excellent all-null results
conservative. Refitting is a fitted parametric bootstrap, not an exact test under
unknown parameters. A conditional binomial interval for a simulated tail probability
measures simulation error; it does not measure biological uncertainty.

Real sections from the same donor are correlated. There are three donors, not six
independent biological replicates. We report the three within-donor pairs and all
across-donor pairs descriptively. A future population CI should resample donors
and, within donor, tissue sections; a spatial block bootstrap would then address
within-section spatial dependence. Existing shifted-block deletion results measure
perturbation stability and are not automatically confidence intervals.

## Connection to prior project findings

The previous 64-case, 240-gene simulation reported similar average precision for
residual Moran and official Hotspot, with more all-null calls from Hotspot. Its
199-draw bootstrap is coarser than this study's 999-draw version, so changes in
power cannot be assigned solely to a method improvement. The older optimized
analytic "Hotspot-style" score is a separate implementation and is not the official
Hotspot comparator used here.

The external scDesign3-template pilot previously showed that library totals built
from synthetic signal-bearing gene copies can encode the simulated biology. A
constant-exposure arm improved agreement with those absolute-expression labels,
but changed the hypothesis. The present raw-versus-conditional SPARK-X contrast
makes that same target mismatch visible using an official comparator. Constant
exposure is not a universal normalization recommendation.

On the previous full 5913-gene real-data panel, residual and log Moran had similar
cross-section ranking recovery. Full-panel expanded-marker recovery was 36 versus
37 top-100 hits across 66 gene-section opportunities. Those values cannot be
compared numerically with top-20/top-50 recovery on this reduced marker-enriched
panel. The earlier gene-panel sensitivity and spatial-deletion analysis remain
relevant evidence that rankings and apparent stability depend on the tested panel,
spatial scale, and retained tissue.

Claude's S1 simulations varied only dispersion, finding no major null inflation
across ratios 1/8–8. That is evidence for those simulated regimes, not proof that
stratification never matters. S2 showed fixed-fit conservatism at smaller n and
improved marginal calibration with refitting. Its gene-level null intervals do not
supply additional independent tissue replicates. The recovered real-data audit
adds a previously missing check, but cannot by itself identify technical variance
separately from biology.

## Difficulties and reproducibility

R was initially absent. A user-local micromamba environment supplied R 4.4.3,
Bioconductor dependencies, and compilers; official SPARK was compiled from its
pinned source. The first conda nnSVG 1.10.0/BRISC 1.0.6 combination produced native
and parallel-worker failures on larger inputs. Final runs use official nnSVG 1.17.1
from pinned source in an isolated library; the earlier attempts are excluded.
Version change, batching, and reduced concurrency all changed during recovery, so
we cannot uniquely attribute every early failure to one dependency.

Several over-concurrent attempts received SIGKILL; memory pressure is a plausible
cause, supported by observed RAM consumption, but an operating-system OOM trace
was unavailable. A small successful nnSVG test used about 650 MB peak RSS.
Gene batching with garbage collection and bounded concurrency reduces memory
pressure. Tests confirmed unchanged SPARK-X p-values and unchanged nnSVG LR scores
on small batch-versus-unbatched fixtures. Full-matrix allocation also killed an
early real-data Python process, motivating explicit release of the AnnData objects
and batched Python methods. Development included an adapter-startup syntax race;
the frozen run uses a fixed source snapshot. These are execution failures, not
statistical rejections or valid null p-values.

Final failures must remain in the failure table; a missing method output is never
replaced with p=1. Timing includes adapter startup and I/O. The four residual Moran
variants share one simulation loop, so their near-zero incremental timings must
not be read as independent standalone runtimes. Concurrency also affects timings;
these measurements are feasibility evidence, not a hardware-normalized speed claim.

The earlier two-stage pooled/screened null optimization is not an official-method
comparator here. Its selective simulation allocation and approximate pooled tails
need a separate calibration audit before being described as exact or transferring
its apparent power gains to this benchmark.

## Aggregation implementation audit

The pinned Castl core sums three Cauchy transforms and applies a unit-scale Cauchy
inverse tail. An isolated control using valid uniform input p-values found about
14.1% of raw combined p-values below 0.05, for both independent inputs and three
identical copies. Averaging the same transforms gave about 5%. The former agrees
with the exact calculation `0.5 - atan(cot(0.05*pi)/3)/pi = 0.14119`.
This checks raw combined-p calibration; it is **not** a finding that the final BY
procedure has 14.1% FDR. BY may compensate conservatively in some settings.

The benchmark keeps official Castl unchanged and adds a separately named
"Cauchy mean" scale-sensitivity arm with the same constituents and tangent
transformation. Scaling does not add biological evidence, and generally preserves
the ordering while changing significance. Combining misaligned or invalid
constituent tests is a separate problem that normalization alone cannot repair.
This is an implementation audit and a proposed project workflow improvement,
not a claim that equal-weight Cauchy combination is a new statistical method.

## Proposed next study

Use the exposure-sensitivity audit as a gate before consensus aggregation: report
both raw-count spatial association and conditional relative-abundance association,
and flag genes whose conclusions depend strongly on that choice. This is a proposed
workflow for this project, not a claim of a previously unknown statistical method.
Test a consensus built only from methods targeting the same null on an independent
simulator and donor-held-out data; do not select constituents using the evaluated
labels. Add negative-control probes or spike-ins before making real-data FDR claims.
For spatial uncertainty, select a block size using the residual dependence range,
repeat several block sizes, rebuild graphs and refit all nuisance parameters in
each resample, and report rank/selection stability separately from model-based CIs.

## Primary references

1. Zhu, Sun & Zhou (2021), [SPARK-X](https://doi.org/10.1186/s13059-021-02404-0):
   nonparametric spatial association tests and kernel aggregation.
2. Weber et al. (2023), [nnSVG](https://doi.org/10.1038/s41467-023-39748-z):
   nearest-neighbor GP models with gene-specific spatial length scales.
3. [Official Castl source](https://github.com/TheY11/Castl), pinned commit
   `32310aea350be40da4752cd6aeca3365228c70be`: aggregation implementations.
4. [Official SPARK source](https://github.com/xzhoulab/SPARK), pinned commit
   `a8b4bf27b804604dfda53da42992f100b8e4e727`.
5. [Official nnSVG source](https://github.com/lmweber/nnSVG), pinned commit
   `b32f6cffa1eb177a43c7f41c8cf812031317435d`.

6. Yu et al. (2026), [Castl](https://doi.org/10.1093/bib/bbag074): rank, p-value, and artificial-negative aggregation.
7. Liu & Xie (2020), [Cauchy combination test](https://doi.org/10.1080/01621459.2018.1554485).
