"""Extra summaries for the real-data benchmark report (writes results/realbench/extra_*.csv)."""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1] / "results" / "realbench"
long = pd.read_csv(ROOT / "metrics_long.csv")
cov = pd.read_csv(ROOT / "section_covariates.csv")
rng = np.random.default_rng(0)

# 1. depth-adjustment gain vs spatial structure of depth
rows = []
for scen in ("inject_depth", "inject_global"):
    d = long[long.scenario == scen].groupby(["section", "method"])["AP"].mean().unstack()
    d = d.join(cov.set_index("section")[["depth_moran", "kind", "dataset"]])
    for adj, raw in [("Moran log", "Moran raw counts"), ("SPARK-X + depth covariate", "SPARK-X"),
                     ("Residual Moran", "Moran log"), ("Hotspot normal model", "Hotspot"), ("SpatialDE", "Moran log")]:
        g = (d[adj] - d[raw]).dropna()
        x = d.loc[g.index, "depth_moran"]
        boots = []
        for _ in range(2000):
            i = rng.choice(len(g), len(g))
            boots.append(stats.spearmanr(x.iloc[i], g.iloc[i])[0])
        hi_mask = x > 0.4
        rows.append({"scenario": scen, "comparison": f"{adj} - {raw}", "mean_gain": g.mean(),
                     "gain_depth_moran_gt_0.4": g[hi_mask].mean(), "gain_depth_moran_le_0.4": g[~hi_mask].mean(),
                     "spearman_with_depth_moran": stats.spearmanr(x, g)[0],
                     "rho_lo": np.nanpercentile(boots, 2.5), "rho_hi": np.nanpercentile(boots, 97.5),
                     "n_sections": len(g), "n_high": int(hi_mask.sum())})
pd.DataFrame(rows).to_csv(ROOT / "extra_depth_gain.csv", index=False)

# 2. winner per section (inject_depth AP, detectors only)
det = ["Moran log", "Geary log", "Moran raw counts", "Residual Moran", "Refit Moran", "SPARK-X", "SPARK-X + depth covariate",
       "SPARK-X lognorm", "Hotspot", "Hotspot normal model", "SpatialDE", "Spanve", "SpaGFT", "BinSpect"]
w = []
for scen in ("inject_global", "inject_depth"):
    d = long[(long.scenario == scen) & long.method.isin(det)].groupby(["section", "method"])["AP"].mean().unstack()
    for sec, r in d.iterrows():
        r = r.dropna().sort_values(ascending=False)
        w.append({"scenario": scen, "section": sec, "best": r.index[0], "best_AP": r.iloc[0], "second": r.index[1],
                  "second_AP": r.iloc[1], "Moran_log_AP": r.get("Moran log"), "SPARK-X_AP": r.get("SPARK-X")})
pd.DataFrame(w).merge(cov, on="section").to_csv(ROOT / "extra_winner_by_section.csv", index=False)

# 3. abundance tracking on real sections: does a score just follow expression level?
ab = []
for f in glob.glob(str(ROOT / "raw" / "*" / "original_s0.csv.gz")):
    df = pd.read_csv(f)
    for c in df.columns:
        if c.startswith("score|") and np.isfinite(df[c]).sum() > 20:
            ok = np.isfinite(df[c])
            ab.append({"section": Path(f).parent.name, "method": c[6:],
                       "rho_mean_expression": stats.spearmanr(df.loc[ok, c], np.log1p(df.loc[ok, "mean"]))[0],
                       "rho_depth_corr": stats.spearmanr(df.loc[ok, c], df.loc[ok, "depth_corr"].abs())[0]})
ab = pd.DataFrame(ab)
ab.groupby("method")[["rho_mean_expression", "rho_depth_corr"]].median().sort_values("rho_mean_expression").to_csv(ROOT / "extra_abundance_tracking.csv")

# 4. Moran calibration by sparsity
c = pd.read_csv(ROOT / "calibration_by_sparsity.csv")
c[c.method.isin(["Moran log", "Residual Moran", "SPARK-X", "Hotspot", "SpatialDE", "Refit Moran", "SpaGFT"])] \
    .groupby(["method", "detect_bin"]).apply(lambda g: np.average(g.frac_p05, weights=g.n)).unstack().to_csv(ROOT / "extra_calibration_sparsity.csv")
print(pd.DataFrame(rows).round(3).to_string())
print(pd.DataFrame(w).groupby("scenario")["best"].value_counts().to_string())
print(ab.groupby("method")[["rho_mean_expression", "rho_depth_corr"]].median().round(2).sort_values("rho_mean_expression").to_string())
print(pd.read_csv(ROOT / "extra_calibration_sparsity.csv").round(3).to_string())
