# Earlier specialist experiments and input preparation

[Current results](../overview/README.md) · [Reproduction guide](../README.md)

[Development](development.csv) · [Test outcomes](evaluation.csv) · [Specialist trial](reserve.csv) · [Previous calibration study](../abcd/README.md)

**Earlier presentation:** start with the depth confounding experiment, establish the biological target, then ask which signals survive a fixed follow-up budget. Separate ranking from p-value calibration. Close with the cost of adding a specialist when its target pattern is absent.

## 1. Match the methods before comparing them

Using 500 locations and full-library depth profiles from each of six DLPFC sections, simulate 256 negative-binomial genes, 216 null and eight each with a gradient, layer, localized patch, oblique sinusoid or ring. Vary strength, dispersion and location. Three conditions: observed depths, shuffled depths, or observed depths with correlated blocks of genes AND a smooth exposure error. The stress condition combines two changes; do not attribute its effect to either alone. These are synthetic counts, not tissue validation.

Use identical detectors across these simulations, the earlier four periodic grids and six tissue sections. Hotspot 1.1.3 DANB uses exact six-neighbor search. Residual Moran and negative Geary-style squared differences use a directed six-neighbor graph. Trend projects onto x,y; Fourier projects onto axis-aligned sine/cosine pairs at 2–8 cycles; Scan maximizes absolute standardized neighborhood sums at 10 and 40 neighbors. These five are transparent score implementations on unit-norm Pearson residuals with moment dispersion estimates, not published package tests. SPARK-X raw and covariate from the existing R run are additional comparators on grids and tissue only. No p-values are combined or claimed calibrated here.

## 2. Let selection reject a pair

On 18 development panels compare six singletons and 15 pairs. Combine score percentiles with 70% max and 30% mean. Utility at top 40 = 75% mean shape recall + 25% worst shape recall. Require a .01 gain. Moran + Geary scored .648 versus Hotspot .641. Keep Hotspot. On 30 held-out panels:

|Method|Gradient|Layer|Patch|Wave|Ring|AP|
|---|---:|---:|---:|---:|---:|---:|
|Hotspot|.629|.629|.900|.500|.758|.769|
|Residual Moran|.633|.617|.904|.525|.775|.775|
|Geary|.621|.592|.892|.500|.750|.758|
|Trend|.842|.796|.442|.083|.492|.611|
|Scan|.596|.475|.950|.225|.688|.674|
|Axis Fourier|.292|.171|.758|.254|.392|.429|
|Six mean ranks|.708|.654|.900|.329|.712|.734|

Axis Fourier found 40/40 waves on the original axis-aligned grids but only 25.4% on these irregular panels. Orientation, frequencies, strength and geometry all changed. Do not assign this gap to orientation alone. Selected repeats Hotspot; All is the max/mean blend; Mean is arithmetic rank averaging. FDP40 describes a fixed list, not BH error control.

## 3. A small specialist budget

After seeing these failures we built an exploratory directional wave score: maximum projected energy over 12 directions and 11 frequencies (2–7 cycles), after dividing count residuals by square root exposure and scaling to unit norm. Reserve round(k/8) slots for highest wave scores within Hotspot's top half. Fill remaining slots by Hotspot without repeats. The reserve can overlap the original top k. A separate 30 fresh panels with waves and 30 additional no-wave controls use the same simulator. These reuse geometries; they are not independent biological samples.

|Top 40|Hotspot|Directional alone|Mean of six|Reserve|
|---|---:|---:|---:|---:|
|With waves, 1200 positives|822|562|799|833|
|Without waves, 960 positives|735|431|738|732|

With waves: +15 waves, −3 layers and −1 patch; 10 panels improved, 20 tied. Without waves: −3 gradients, 27 ties. No-wave controls have fewer positives and different seeds. Compare methods within each row. Reserve yielded no marker gain on DLPFC or signal gain on the earlier grid. Keep this as a secondary review list until externally validated. Try a depth-matched negative control for wave evidence before allocating any slots, and evaluate the rule on untouched geometries with equal signal prevalence.

## 4. Tissue checks

Six sections, three donors, 11 enriched reference genes per section. Marker hits at top 20 / 50: Hotspot 46/58, residual Moran 48/58, Geary 48/56, Trend 41/48, Scan 34/55, axis Fourier 31/37, raw SPARK-X 38/50, adjusted SPARK-X 46/58, reserve 46/58 (each out of 66). The earlier adjusted/log pair reached 61/66 at 50, but was explored on these same sections. Markers are incomplete and do not specifically validate waves. No tissue FDR, disease or localization claims.

## Reproduce

Python 3.12, numpy, pandas, scipy, scikit-learn, anndata and hotspotsc==1.1.3. Use fresh output directories. Inputs brain and waves are the matched real and periodic run folders in [recovery](../results/r_official_benchmark/recovery/README.md), including their work folders. Run the real summary first. From this directory, with paths adjusted:

    export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python matched.py brain waves
    python evaluate.py brain waves
    python specialist.py brain waves

Delete or rename the exact cache before changing any input. Local gene_ranks.csv records competition ranks (ties share rank); evaluation uses seeded tie breaks. changes.csv shows entries displaced or added by the specialist. These detailed tables stay local. Simulation seeds 8112–8129 development, 8130–8159 test, 12000–12029 fresh, 12030–12059 no-wave. Tissue and grid scores are reused descriptive checks.
