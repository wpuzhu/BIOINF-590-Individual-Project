# Core benchmark: pattern coverage and shortlist decisions

[Home](../../README.md) · [Current results](../overview/README.md) · [Reproduction sequence](../README.md) · [External simulations](external/README.md) · [Reserve comparison](external/unrestricted.md)

The earlier [PDF](report.pdf), [LaTeX](report.tex) and [Overleaf archive](overleaf.zip) cover the core study. [Tissue plot](tissue.svg) · [Recovery plot](recovery.svg)

## Matched comparisons and separate panel designs

- [Pattern comparison](patterns.csv): six panels (first six seeds of the original six-shape audit, 500 locations, strength 0.24; two per frequency). Mean AP and top-48 shape recall. Greater worst-shape recall indicates broader coverage under this particular design. This is a subset, not another 36 seeds.
- [Rotation](rotations.csv): the first two panels only, same counts and exposure, no rescaling after rotation. Spearman correlation of rankings, shared top-48 count and change in AP versus 0 degrees. A unit rank correlation can hide small numerical changes. Two geometries cannot certify invariance.
- [Trial details](pattern_runs.csv): SRTsim rows use its public 0.99.7 fit_nb_optim and srtsim_count_single routines on the same generated counts, with zero inflation disabled. Original status denotes the template, not a guaranteed null after resampling. The resampled arm supplies observed totals rather than true depth and compares nine scores. It is a sensitivity check, not independent validation or a substitute for the labeled scDesign3 comparison.
- [Direct top-40 comparison](recovery.csv): six singles and all 15 pairs at 11 rank weights. On the first 18 five-pattern panels Moran found 492/720 true positives, the most among singles. The remaining 30 panels were previously inspected. Compare all methods directly against Moran. Hits are means per panel, pattern recalls and their minimum are fractions, gains and losses are totals, and change is the paired mean difference with 95% percentile limits (10,000 resamples of 30 test panels). Wins, ties and defeats count panels. Alpha blends the higher and average percentile; it is blank for singles.
- [Matched strategies](strategies.csv): same test panels, 40 slots and baseline for full ranking (α = 0.7) and five nominations from the top 128. Pattern columns are net counts, not rates. Overlapping nominees use a slot without displacing a gene. These exploratory comparisons are separate from the six-pattern study.
- [Reserve totals](reserves.csv) and [sections](sections.csv): seven candidate baselines including raw SPARK-X as a deliberately unmatched comparator on six simulated and six enriched cortical panels. Three baselines on the full filtered bulb and breast sections. None means no reserve. Changes count replacements, gains and losses count labeled occurrences. Budget is K for cortex and simulation, percentile for bulb/breast. The random reference expects the same number of entrants drawn uniformly outside the core in the eligible half, removing the same baseline tail. It is not a p-value. Results are exploratory, with shared markers and reused tissues.

## Reproduction

Use a clean working directory. Follow [original study](../specialists/README.md) to generate exact/ and brain/ (including work folders and marker files); run [tissue fetch](../audit/fetch.py) in the working directory. Copy all scripts here including safe.py and report.tex plus refs.bib there. Python 3.12, NumPy, pandas, SciPy, scikit-learn, matplotlib, anndata, hotspotsc 1.1.3, SpatialDE 1.1.3 and NaiveDE. SpatialDE requires scipy.misc.derivative (use SciPy 1.14.1 and compatible NumPy); gp.py restores removed array aliases for q-value calculation. R 4.4.3 from the [explicit lock](../environments/r_official_linux64.explicit.txt) with GenomeInfoDbData 1.2.13, SPARK 1.1.1 as in [setup](../environments/README_r_official.md), **use the locked nnSVG 1.10.0** and BRISC 1.0.6. Serial nnSVG skips forced garbage collection before timing each individual fit; the statistic is unchanged. Obtain the [CRAN mirror of SRTsim](https://github.com/cran/SRTsim) version 0.99.7.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python panels.py
python comparison.py
python gp.py
Rscript official.R
Rscript resample.R /path/to/SRTsim
python repeat.py
python ranking.py
python analyse.py
python markers.py
python tables.py
pdflatex report.tex
bibtex report
pdflatex report.tex
pdflatex report.tex
```

The report embeds the table rows; tables.py outputs matching .tex fragments for updating those rows after a new run. Wave denotes directional Fourier. Generated inputs and scores are intermediates. Never reuse them across parameter or software changes. The primary tissue endpoints are reference recovery and displacement. Adaptive activation, spatial domains and regional biomarker inference are future work.
