# Reproduce the overall-SVG experiments

Run the commands from this directory with NumPy, SciPy, pandas, scikit-learn and AnnData. Install `hotspotsc` for official Hotspot runs. Use local H5AD inputs and new output directories. The [pipeline guide](../docs/pipeline.md) explains the exported fields.

| Question | Entry points | Saved outputs |
|---|---|---|
| Score a local count section with per-gene uncertainty | `scripts/predict_refit_moran.py` | [Prediction instructions](../docs/pipeline.md) |
| Compare ranking and calibration on the project simulations | `scripts/run_svg_optimization.py`, `scripts/run_refit_hotspot.py`, `scripts/run_log_moran_baseline.py` | [Optimization](../docs/svg-optimization.md) · [Hotspot and matched ablation](results/refit_hotspot_cpu) |
| Compare fixed fit, refitting and log-Moran on public synthetic data | `scripts/run_external_moran_ablation.py` | [External experiment](../docs/external-moran-ablation.md) |
| Compare measured-section rankings and published-marker recovery | `scripts/audit_refit_donors.py`, `scripts/audit_dlpfc_markers.py` | [Real-tissue report](../docs/real-data-results.md) |
| Compare nominal calls on measured counts | `scripts/audit_real_moran_ablation.py`, `scripts/audit_seqfish_moran_ablation.py` | [Real-tissue ablation](../docs/real-moran-ablation.md) |
| Compare per-gene stability and calibration uncertainty | `scripts/run_spatial_resampling.py`, `scripts/summarize_spatial_resampling.py` | [Resampling report](../docs/spatial-resampling.md) |
| Reproduce earlier fixed rank ensemble and focal comparison | `scripts/predict_svg.py`, `scripts/audit_svg_rankings.py`, `scripts/run_focal_audit.py` | [Earlier overall-SVG work](../docs/earlier-work.md) |

```bash
python -m unittest discover -s tests
python scripts/predict_refit_moran.py data/DLPFC_151673.h5ad --out results/new_section
```

## Real-data benchmark (branch `real-data-benchmark`)

| Script | Output |
|---|---|
| `scripts/fetch_public_data.sh` | public sections from GitHub mirrors (pinned commits) |
| `scripts/run_realbench.py` | `results/realbench/raw/<section>/<control>_s<seed>.csv.gz`, one score and p-value column per method |
| `scripts/analyze_realbench.py` | `metrics_long.csv`, `summary.csv` (cluster-bootstrap intervals), `rank_probability.csv`, breakdowns, robustness, replicates |
| `scripts/realbench_extra_stats.py` | `extra_*.csv`: depth-gain correlations, per-section winners, abundance tracking, calibration by sparsity |
| `scripts/make_realbench_figures.py` | `results/realbench/figures/` |
| `realbench/` | loaders, detectors, aggregations and controls; tests in `tests/test_realbench.py` |

See [docs/real-benchmark.md](../docs/real-benchmark.md).
