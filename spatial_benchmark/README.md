# Reproduce the current study

[Home](../README.md) · [Five rounds](../docs/study.md) · [Initial audit and setup](audit/README.md)

Run the commands in audit/README.md from audit/ first (including tissue_check.py, which generates the local marker and region files). Then run:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python robustness.py
```

Outputs: paired.csv, independent.csv, independent_trials.csv, rotation.csv, rotation_trials.csv, budgets.csv and regional_contrasts.csv. The new checks require only NumPy, pandas, SciPy, scikit-learn and the parent stbench module once audit inputs exist. Use fresh output directories for older runners. Do not commit downloaded count matrices.

## Supporting analyses

- [External pilot](../docs/external-moran-ablation.md) and [17-section semi-synthetic controls](../docs/real-benchmark.md)
- [R setup](environments/README_r_official.md) and [recovered outputs](results/r_official_benchmark/recovery/README.md)
- [Historical methods and reproduction index](../docs/history.md)
