# Which spatial signals survive depth adjustment?

The biological target is spatial variation in a gene's rate per unit exposure. Total counts may also capture real cell density and RNA content. Neither question is universally preferable. Specify the target before evaluating an algorithm.

[Earlier benchmark](../../docs/r-benchmark-local-checkpoint.md) · [R controls](../results/r_official_benchmark/recovery/README.md) · [Seed results](replicates.csv) · [Means](means.csv) · [Tissue](tissue.csv)

## How to present the evidence

1. Open with a puzzle. In six DLPFC sections raw SPARK-X produced 766 calls vs 140 with a depth covariate. Why? A call count cannot identify the better procedure.
2. Show the data-generating equation E[Y_ig]=L_i λ_ig. A constant λ does not imply constant counts. In A compare the same exposure histogram, shuffled vs ordered, at each strength. A raw call here is a disagreement with the rate target, not necessarily a size error for the raw test.
3. Ask whether conditioning solves the problem. B keeps the observed matrix fixed and changes only the supplied depth. C makes both spatial scales explicit. Show seed-paired changes in false discovery proportion (FDP) and recall together.
4. Separate ranking from testing. The prior NB ablation kept log Moran AP at .729 while changing mean FDP from .667 to .075. D now asks whether adding a second detector helps on unseen seeds. Plot AP separately from BH decisions.
5. Return to the opening tissue sections. Compare marker hits and depth association at equal list size. Then change the cutoff. Explain what cannot be inferred without independent truth.

## Protocol and reproducibility

From this directory run python abcd.py (NumPy, pandas, SciPy >=1.11, scikit-learn). This is a controlled Python experiment, not a rerun of official R packages. Each test seed 200–211 supplies 100 spots, 40 Poisson genes and, outside A, eight spatial signals. Rates are uniform from 1 to 5 before modulation; spatial multipliers are normalized exponentials of standardized patterns times .32. The same baseline rates and geometries recur within seed. A and C regenerate counts with a shared seed, not identical observations. Random numbers may diverge as means change. Average across seeds, not across individual spots. Twelve seeds are exploratory; e.g., a single panel changes an all-null event rate by 8.3 points.

For each gene condition on its total. Under independent Poisson counts with known exposure and constant rate, locations follow a multinomial with probabilities proportional to exposure. Draw 499 conditional replicates. Compare the observed score with its simulated scores using (1 + exceedances)/500 including ties. Scores use Pearson residuals: local is the mean neighbor-product sum over six directed nearest neighbors divided by residual sum of squares; trend is the fraction of residual energy projected on centered x and y. Neither is the original NB refit test. The p floor .002 lies just below the first BH threshold .0025. BH at .10 within 40 genes. FDP is zero for no calls. Under A mean FDP equals the fraction of panels with any call. Blank values denote undefined metrics or ranks without tests.

- A: flat, shuffled gradient, horizontal gradient and localized patch; log exposure strengths .25/.5/1/2. Raw assumes equal exposure. Oracle supplies exact exposure.
- B: fixed mixed panel; known, independent log error SD .35, smooth vertical log error SD .35, observed total over 40 genes, or compressed exposure L^.6. Panel totals include the tested gene. Simulated reference distributions with estimated exposures are diagnostics, not exact conditional tests.
- C: row names give exposure scale then signal scale then exposure knowledge. Exposure is a horizontal gradient or fixed patch. Rate signals are rotated gradients or random patches. This changes shape as well as scale; alignment varies. It is not a proof of identifiability.
- D: mixture of four gradients and four patches. Local and trend use correct exposures; raw is local with equal assumed depth. Compatible averages two Cauchy transforms; mixed adds raw; duplicate repeats local. Clip p to [.00001,.99999]. These combined p-values are experimental under dependence and discreteness. Rank averages the two within-panel ranks, naive adds raw, weighted uses normalized mean AP on six separate development seeds 100–105 (local .545, trend .455). Weights measure ranking performance, not null validity. Rank-only rows have no BH calls.

For tissue, regenerate the earlier matched brain directory using the R runner and its real summary script (see R controls), then run python tissue.py brain. Use the 256-gene enriched panel and 500 spots per section. Compare raw SPARK-X, covariate SPARK-X and exposure-normalized log Moran, plus unweighted mean ranks of the latter two or all three. Alphabetical tie break. Depth statistic = section median absolute Spearman correlation of the top 50 genes' raw counts with full-library totals. This is descriptive and partly mechanical because genes contribute to totals. No R refitting or new donors in this step. The tissue rankers differ from D; this illustrates a principle rather than validating D's exact algorithm.

## Results to highlight

![Controlled benchmark](panels.png)

- A: at strength 1 the unadjusted local detector called all 40 genes in all 12 gradient panels, but made any call in just 1/12 shuffled panels with the same depth values. With known gradient exposure it called none.
- B: local mean FDP was .057 with known depth, .093 with panel totals, .179 with random error and .817 with smooth error. Error distributions differ; repeat with exactly permuted errors next.
- C: under patchy depth and known exposure, global signals favored trend (recall .854 vs .438); patches favored local (.823 vs .010). Under compressed exposure local FDP exceeded .75 throughout. Accurate exposure and a suitable detector both matter.
- D: adding raw to the two-test Cauchy combination changed AP .958 to .942 but mean FDP .096 to .798. Combined AP matched in nine seeds. Local alone had AP .934 and FDP .057. Rank averaging lost to local in 9/12 seeds. A duplicate barely changed AP but changed decisions. Report uncertainty; this does not establish 10% FDR control.

![Marker recovery](brain.png)

Adjusted plus log recovered 61/66 top-50 marker appearances versus 58 each, but at top 20 the three-method list led with 50 vs 48. The two-method gain at 50 over log came from three one-marker differences; no inference from 66 correlated appearances. Only three donors, selected panel, one spot subsample and incomplete markers. No measured technical exposure or true negatives. Depth adjustment could remove biology. Test independent donors, panel sizes, overdispersion and negative controls before recommending a method.

Run python check.py and python figures.py (Matplotlib) after producing both CSVs. The C panel shows the local test. The same mixed baseline is reused across B and D; do not count those as independent experiments.
