# Reproduce the overall-SVG experiments
 
[Project home](../README.md) · [Study walkthrough](../docs/study.md)

## Choose a study

| Study | Run from | Inputs and outputs |
|---|---|---|
| Exposure, calibration, combinations | [abcd](abcd/README.md) | Synthetic panels first; tissue and plots need matched R outputs. |
| Official package comparison | [Environment guide](environments/README_r_official.md) | [Protocol](../docs/r-official-benchmark.md) · [Recovered subset](results/r_official_benchmark/recovery/README.md) |
| Specialist selection | [specialists](specialists/README.md) | Needs the brain and waves work directories, not just summary CSVs. |
| Multi-platform controls | [17-section instructions](../docs/real-benchmark.md) | [Implementation](realbench/) · [Results](results/realbench/) |

## Shared scripts

Run the commands from this directory with NumPy, SciPy, pandas, scikit-learn and AnnData. Install `hotspotsc` for official Hotspot runs. Use local H5AD inputs and new output directories. The [pipeline guide](../docs/pipeline.md) explains the exported fields.

| Question | Entry points | Saved outputs |
|---|---|---|
| Score a local count section with per-gene uncertainty | `scripts/predict_refit_moran.py` | [Prediction instructions](../docs/pipeline.md) |
| Compare ranking and calibration on the project simulations | `scripts/run_svg_optimization.py`, `scripts/run_refit_hotspot.py`, `scripts/run_log_moran_baseline.py` | [Optimization](../docs/svg-optimization.md) · [Hotspot and matched ablation](results/refit_hotspot_cpu) |
| Test the two sensitivity analyses directly (S1 depth-stratified dispersion, S2 refit vs fixed against an oracle null) | `scripts/run_sensitivity_s1_depth_dispersion.py`, `scripts/run_sensitivity_s2_null_calibration.py`, `scripts/summarize_sensitivity.py` | [Sensitivity analyses](../docs/sensitivity-analyses.md) · [S1](results/sensitivity_s1_depth_dispersion) · [S2](results/sensitivity_s2_null_calibration) |
| Compare fixed fit, refitting and log-Moran on public synthetic data | `scripts/run_external_moran_ablation.py` | [External experiment](../docs/external-moran-ablation.md) |
| Compare measured-section rankings and published-marker recovery | `scripts/audit_refit_donors.py`, `scripts/audit_dlpfc_markers.py` | [Real-tissue report](../docs/real-data-results.md) |
| Compare nominal calls on measured counts | `scripts/audit_real_moran_ablation.py`, `scripts/audit_seqfish_moran_ablation.py` | [Real-tissue ablation](../docs/real-moran-ablation.md) |
| Compare per-gene stability and calibration uncertainty | `scripts/run_spatial_resampling.py`, `scripts/summarize_spatial_resampling.py` | [Resampling report](../docs/spatial-resampling.md) |
| Reproduce earlier fixed rank ensemble and focal comparison | `scripts/predict_svg.py`, `scripts/audit_svg_rankings.py`, `scripts/run_focal_audit.py` | [Earlier overall-SVG work](../docs/earlier-work.md) |

For the combined test suite run from spatial_benchmark with statsmodels and AnnData installed. Set REALBENCH_DATA to the parent of TheY11_Castl/Castl/castl.py (Castl commit 32310ae; see scripts/fetch_public_data.sh).

```bash
python -m unittest discover -s tests
python scripts/predict_refit_moran.py data/DLPFC_151673.h5ad --out results/new_section
```
