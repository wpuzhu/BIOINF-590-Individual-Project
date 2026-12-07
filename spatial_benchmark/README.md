# Reproduce the SVG prototypes

See the [pilot findings](FRAMEWORK.md) and [proposed benchmark](../docs/benchmark.md). The commands below exercise existing implementations. The kernel statistic is a SPARK-X-style prototype.

| Path | What it contains |
|---|---|
| `stbench/simulate.py` | Simulator with known domains and SVGs: Visium-like hex grid, layered or blob domains, soft boundaries, NB counts, non-spatial cell states. Also perturbation operators (depth thinning, spot dropout, coordinate jitter) |
| `stbench/methods.py` | Domain callers (expression-only and spatial). Global SVG tests: Moran's I, Geary's C, a SPARK-X-style kernel test, HVG. The SpaGCN domain-SVG rule. ACAT and BH |
| `stbench/ensemble.py` | Domain consensus used by the marker pipeline (co-association with pruning and per-spot confidence), plus the majority-vote baseline |
| `stbench/svg_aggregate.py` | Intersection reference (paper) vs ACAT and rank aggregation. Agreement score. Perturbation selection frequencies and stability diagnostics |
| `scripts/run_pilot.py` | Pilot experiments E1–E5 |
| `scripts/make_figures.py` | Figures and `results/pilot/summary.json` |
| `stbench/splitting.py`, `stbench/domain_svg.py`, `stbench/workflow.py` | v2: count splitting, NB offset test, spatial gate, negative controls, SplitStab |
| `stbench/real/` | v2: DLPFC loaders, GPU method wrappers (GraphST, STAGATE, SpaGCN), real-data experiments R1–R6 |
| `scripts/run_validation.py`, `scripts/make_validation_figures.py` | v2 held-out validation V1–V5 (`results/validation/`) |
| `scripts/run_combined.py`, `scripts/make_combined_figures.py` | Combined-framework validation and ablation (`results/combined/`) |
| `scripts/run_real.py`, `scripts/report_real.py`, `configs/` | v2 real-data driver and HTML report |
| `notebooks/colab_spatial_svg_benchmark.ipynb` | v2 Colab runner |
| `tests/` | Unit tests for the simulation and inference prototypes |

```bash
cd spatial_benchmark
python -m pip install numpy scipy scikit-learn pandas matplotlib
python -m unittest discover -s tests          # timing varies
python scripts/run_pilot.py --out results/pilot --workers 2   # ~25 min on 2 cores
python scripts/make_figures.py --pilot results/pilot
python scripts/run_validation.py --out results/validation --workers 2   # v2 validation, ~1-2 h on 2 cores
python scripts/make_validation_figures.py results/validation
python scripts/run_combined.py --out results/combined --workers 2 --B 20   # combined framework, ~30 min on 2 cores
python scripts/make_combined_figures.py results/combined
python scripts/run_real.py --config configs/real_quick.json             # real data (needs anndata, scanpy, huggingface_hub)
```

The simulation needs Python only. For the real-data runner, install anndata, scanpy and huggingface_hub in the same environment. GPU profiles also use optional domain packages. In the [Colab runner](https://colab.research.google.com/github/wpuzhu/BIOINF-590-Individual-Project/blob/main/spatial_benchmark/notebooks/colab_spatial_svg_benchmark.ipynb), select a GPU runtime and set `PROFILE = "gpu_quick"` for the two-section pilot. On a configured CUDA host, run this command from `spatial_benchmark`.

```bash
python scripts/run_real.py --config configs/real_gpu_quick.json --require-cuda
```

For a matched comparison with the CPU arm, put the two input files documented in the [CPU run provenance](results/dlpfc_cpu_comparator/provenance.json) in the `data/` directory before starting the GPU profile. Use a fresh output directory if reusing a path from a different profile. A completed CUDA run requires a checkpoint for each requested sample. Inspect each sample's log for any failures in downstream perturbation runs.

With dependencies installed and those two files cached, the CPU comparator also runs offline. Set `cache_dir` to `data` in a copy of the [saved CPU configuration](results/dlpfc_cpu_comparator/config.json), then pass it to `run_real.py --config` with a separate `--out` directory.
