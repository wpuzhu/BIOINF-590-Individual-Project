# Overall-SVG optimization

The previous project combined spatial rankings and emphasized repeated selection. This round tested whether better count modeling could improve recovery of true overall SVGs while reducing false calls. A gene was considered an overall SVG when its expected relative abundance varied with location. The experiment did not use inferred tissue domains.

## Methods and evaluation

1. **Baselines.** Moran’s I on library-normalized log counts, the existing 75/25 rank ensemble, and the prototype ACAT test for null calibration.
2. **Depth-adjusted Moran.** Fit the null count mean as spot exposure times gene abundance. Standardize each count by a fitted negative-binomial variance, then rank genes by spatial autocorrelation of the residuals.
3. **Multiscale combination.** Add local residual scans at three neighborhood sizes. Standardize each statistic against an independent pilot bank of spot-level sign flips, then use another bank to calibrate the strongest standardized signal. This round tests whether explicitly searching for focal patterns adds value.
4. **Refit Moran.** Fit separate gene dispersions in shallow and deep spots. Simulate under the fitted negative-binomial null and refit means and dispersions in each draw. Use simulated Moran scores to compute a nominal empirical tail probability. This replaces sign flips with a count model capable of reproducing skew and zeros.

Each independent simulation seed generates 240 genes. Mixed tissues have 200 null genes and ten signals of each shape: gradients, curved layers, focal patches and small focal patches. Each seed is evaluated at two depths, with and without a stress condition, and with and without true SVGs. The stress condition includes an irregular tissue mask, a depth shift and spatially varying dispersion. In rounds two and three, stressed tissues use a noisy exposure proxy measured from a simulated background panel. The real-data check uses the cached DLPFC sections 151673 and 151674 with a shared eligible gene panel.

Average precision (AP) measures ranking quality. Recall at 10% realized false-discovery proportion (FDP) is an oracle ranking diagnostic using known labels to select a cutoff. The third round separately evaluates a fixed Benjamini–Hochberg (BH) procedure at nominal 10%, with the same thresholds applied to all methods reporting p-values.

## Initial results

Round one used eight independent seeds and 64 tissue scenarios. Adjusted Moran improved average precision from **0.532 to 0.796** relative to baseline Moran and from **0.483 to 0.796** relative to the old ensemble. It recovered **61.0%** of true SVGs at the oracle FDP cutoff versus **26.9%** for baseline Moran and **21.1%** for the ensemble. Adjusted Moran recovered only **34.7%** of small focal signals, so narrow spatial features are still a weak point.

The multiscale joint score had lower average precision (**0.397**) and its nominal 5% test rejected roughly **46–81%** of genes in all-null tissues, depending on depth and stress. The sign-flip null poorly represented the observed sparse counts. The retained real-data check found **82/100** shared top calls for adjusted Moran, versus **87/100** for baseline Moran and **75/100** for the old ensemble. An adjacent same-donor overlap cannot establish gene-level accuracy. [Round one outputs](../spatial_benchmark/results/svg_optimization_v1)

## Held-out ranking and null calibration

Round two used 12 new seeds and 96 scenarios. The depth-adjusted scores recovered more true genes, with a smaller additional gain from modeling the dispersion separately across depth strata.

| Method | Mean AP | Recall at the oracle 10% FDP cutoff | Small-focal recall at that cutoff |
|---|---:|---:|---:|
| Prior 75/25 ensemble | 0.461 | 19.2% | 2.3% |
| Log-normalized Moran | 0.511 | 23.2% | 2.5% |
| Adjusted Moran | 0.793 | 59.4% | 32.9% |
| Refit Moran | **0.806** | **63.2%** | **39.6%** |

Using a paired bootstrap over the 12 seeds, the Refit Moran gain over Adjusted Moran was 3.8 recall points (95% percentile interval 1.7–5.7). This interval describes variation across seeds in this simulation design. At nominal 5%, Refit Moran rejected 4.9–5.3% of genes in the all-null scenarios when averaged within each stress setting. [Round two outputs](../spatial_benchmark/results/svg_optimization_v2)

Under quarter depth with the stress conditions and a noisy exposure proxy, Refit Moran recovered 46.7% at the oracle cutoff, versus 21.2% for log-normalized Moran and 19.8% for the prior ensemble.

On DLPFC sections 151673 and 151674, Refit Moran shared **89 of 100** top-ranked candidates, versus **87** for log-normalized Moran and **75** for the prior ensemble. All methods ranked the same 953 genes. The two-gene difference over log-normalized Moran comes from one same-donor pair. [Overlap and per-gene scores](../spatial_benchmark/results/svg_optimization_v2)

Round three used six fresh seeds and 48 scenarios to apply a fixed 10% BH procedure. On 24 mixed scenarios, Refit Moran recovered **58.5%** of true genes at **8.0% mean realized FDP**. It made zero calls across 24 entirely null scenarios. The prototype ACAT and sign-flip joint approaches made false calls in all 24. In a separate 12-seed ablation, residual Moran improved mean AP over log-normalized Moran even when given the **same spot totals** (0.806 versus 0.521) or the **same background exposure** (0.811 versus 0.525). [Fixed-threshold results](../spatial_benchmark/results/svg_optimization_v3/null_calibration.csv) · [Exposure ablation](../spatial_benchmark/results/svg_exposure_audit/ranking.csv)

## Follow-up CPU experiment on focal signals

The initial local scan could reward a single extreme residual. The new focal statistic smooths products of neighboring residuals over 8- and 24-neighbor windows. A single extreme value must interact with nearby residuals to contribute, and multiple positive products strengthen the local score. A pilot bank of 32 fitted-null draws standardizes the broad and local statistics. Another 199 draws calibrate the maximum over those statistics. The broad-only comparator uses the same fitted model and the same 199 draws.

We used eight fresh seeds (7100–7107), with full and quarter depth, standard and stressed tissue geometry, and mixed and all-null tissues. This produced 64 scenarios. The broad score and focal extension saw the same genes, counts, coordinates and exposure in each scenario.

| Endpoint | Refit Moran | Refit Moran + focal |
|---|---:|---:|
| Average precision | 0.800 | 0.783 |
| Overall recall at the oracle 10% FDP cutoff | 62.7% | 57.9% |
| Small-focal recall at that cutoff | 35.9% | 45.3% |
| Overall recall with fixed nominal 10% BH | 59.0% | 53.7% |
| Mean realized FDP with fixed nominal 10% BH | 7.3% | 9.9% |
| Scenarios with any calls across 32 all-null scenarios | 0 | 0 |

The small-focal gain was 9.4 percentage points (paired seed-bootstrap 95% percentile interval 5.6–13.8 points). Overall recall fell 4.8 points (interval for the change −7.7 to −2.1 points), with especially large losses for gradients and layers. Both methods made zero calls on entirely null tissues. In mixed tissues, where null and signal genes competed in the same decision, the focal extension produced a higher average false-discovery proportion. **Keep broad Refit Moran as the default for overall SVGs.** The focal score is a useful research option when small patches are the primary target. [Ranking by seed and pattern](../spatial_benchmark/results/svg_focal_audit/ranking.csv) · [Null and fixed-threshold results](../spatial_benchmark/results/svg_focal_audit/calibration.csv) · [Run configuration](../spatial_benchmark/results/svg_focal_audit/design.json)

## Decision and limitations

The observed calibration is specific to these simulations. The count null assumes the specified depth mean and dispersion structure. Correlated technical noise, a mismeasured exposure, or a change in tissue composition could invalidate that null. With 199 draws, the smallest empirical p-value is 0.005, which limits BH power for sparse signals in large panels. The adjacent Visium sections share a donor and provide agreement evidence only. The next benchmark should compare official SPARK-X, nnSVG, Castl and a focal method such as Maxspin, with known-truth simulations from an external generator and independent donor sections. For a focal-first study, predefine focal recall and calibrate its decision separately. [Literature review](literature.md) · [Current CPU pipeline](pipeline.md)

## Reproduction

Run from `spatial_benchmark` with NumPy, SciPy, pandas, scikit-learn, and AnnData installed. The real-data step reads the two inputs from `data/` and can run offline. Output paths must be new directories.

```bash
python scripts/run_svg_optimization.py --out results/reproduce_v1 --real
python scripts/run_svg_optimization.py --out results/reproduce_v2 --seed-start 4100 --replicates 12 --refit --real
python scripts/run_svg_optimization.py --out results/reproduce_v3 --seed-start 5100 --replicates 6 --refit
python scripts/run_svg_optimization.py --out results/reproduce_exposure --seed-start 6100 --replicates 12 --exposure-only
python scripts/run_focal_audit.py --out results/reproduce_focal_audit
python -m unittest discover -s tests
```
