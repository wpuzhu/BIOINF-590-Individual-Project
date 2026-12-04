"""Figures for the course report and slides, drawn from saved result files only.
Usage: python scripts/make_report_figures.py OUT_DIR"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1] / "results"
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "report_figures"); OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200})
ACC, BASE, MID, LIGHT = "#d95f02", "#7f7f7f", "#1b9e77", "#bdbdbd"


def save(fig, name):
    fig.tight_layout(); fig.savefig(OUT / name, bbox_inches="tight"); plt.close(fig)


# 1. Domain-marker simulation: validity vs power
a = pd.read_csv(R / "combined/ablation.csv").set_index("approach")
rows = [("Kang liberal", "Kang-style liberal", BASE, (-60, 8)), ("v1 stability (pi>=0.6)", "Same-data stability (v1)", BASE, (-40, -14)),
        ("single split liberal no gate", "Split, no gate", LIGHT, (6, 4)), ("SplitStab liberal no gate", "Split + stability, no gate", LIGHT, (6, 4)),
        ("single split liberal", "Split + gate", MID, (8, -10)), ("SplitStab liberal", "Combined (split + gate + stability)", ACC, (8, 4))]
fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))
for k, lab, c, off in rows:
    axes[0].scatter(a.loc[k, "null_false_calls_mean"], a.loc[k, "recall_1.0"], s=60, color=c, edgecolor="k", lw=.5, zorder=3)
    axes[0].annotate(lab, (a.loc[k, "null_false_calls_mean"], a.loc[k, "recall_1.0"]), xytext=off, textcoords="offset points", fontsize=7.5)
axes[0].scatter(22.8, 0.26, s=60, color=BASE, marker="s", edgecolor="k", lw=.5); axes[0].annotate("Kang-style strict", (22.8, .26), xytext=(5, 4), textcoords="offset points", fontsize=7.5)
axes[0].set_xlabel("false calls per all-null tissue (mean of 4)"); axes[0].set_ylabel("recall, full depth (6 tissues)")
axes[0].set_title("Simulation: validity vs power", fontsize=9); axes[0].set_xlim(-8, 125); axes[0].set_ylim(0, 1)
labs = ["Kang strict", "Kang liberal", "v1", "Split+gate", "Combined"]
full = [0.26, 0.846, 0.796, 0.549, 0.583]; quarter = [0.02, 0.475, 0.407, 0.319, 0.300]
x = np.arange(len(labs))
axes[1].bar(x - .2, full, .4, color=[BASE, BASE, BASE, MID, ACC], label="full depth")
axes[1].bar(x + .2, quarter, .4, color=[BASE, BASE, BASE, MID, ACC], alpha=.45, label="25 % depth")
axes[1].set_xticks(x); axes[1].set_xticklabels(labs, fontsize=8); axes[1].set_ylabel("recall"); axes[1].legend(frameon=False, fontsize=7.5)
axes[1].set_title("Recall by depth (precision of gated methods = 1.00)", fontsize=9)
save(fig, "fig1_domain_sim.png")

# 2. DLPFC comparator
fig, axes = plt.subplots(1, 3, figsize=(11, 3.3))
appr = ["kmeans_smooth", "ward_spatial", "majority (Kang 2025)", "STCC-average", "EnSDD-weights", "PCE (proposed)"]
short = ["k-means\nsmooth", "Ward\nspatial", "majority", "STCC", "EnSDD", "PCE"]
for j, s in enumerate(["151673", "151674"]):
    d = pd.read_csv(R / f"dlpfc_cpu_comparator/{s}/r1_domains.csv").set_index("approach")
    axes[0].bar(np.arange(6) + (j - .5) * .38, d.loc[appr, "ari"], .38, color=[MID, MID, BASE, LIGHT, LIGHT, ACC], alpha=1 if j == 0 else .55, label=s)
axes[0].set_xticks(range(6)); axes[0].set_xticklabels(short, fontsize=7.5); axes[0].set_ylabel("ARI to manual layers")
axes[0].set_title("Domains (dark = 151673, light = 151674)", fontsize=9)
keys = [("paper rule, same data (liberal)", "Kang liberal"), ("v1 stability (liberal rule, same data)", "v1 stability"),
        ("SplitStab combined (proposed)", "Combined"), ("global ACAT (BH<0.05)", "global ACAT")]
for j, s in enumerate(["151673", "151674"]):
    n = json.loads((R / f"dlpfc_cpu_comparator/{s}/r2_null.json").read_text())
    vals = [n[k] for k, _ in keys]
    axes[1].bar(np.arange(4) + (j - .5) * .38, np.array(vals) + .8, .38, color=[BASE, BASE, ACC, LIGHT], alpha=1 if j == 0 else .55)
    for i, v in enumerate(vals):
        axes[1].text(i + (j - .5) * .38, v + 1.5, str(v), ha="center", fontsize=6.5)
axes[1].set_yscale("log"); axes[1].set_xticks(range(4)); axes[1].set_xticklabels([l for _, l in keys], fontsize=7.5)
axes[1].set_ylabel("calls on a slice-calibrated null (of 6,000)"); axes[1].set_title("Null calls on real-slice null", fontsize=9)
sp = []
for s in ["151673", "151674"]:
    d = pd.read_csv(R / f"dlpfc_cpu_comparator/{s}/r3_spikein.csv"); d["s"] = s; sp.append(d)
sp = pd.concat(sp); sp["lab"] = sp.approach.map(lambda t: "Kang strict" if t.startswith("Kang") else "liberal" if t.startswith("majority") else "v1" if t.startswith("v1") else "strict v2" if "strict" in t else "Combined")
g = sp.groupby("lab")[["recall_spiked", "false_call_rate_presumed_null"]].mean().reindex(["Kang strict", "liberal", "v1", "strict v2", "Combined"])
for lab, r in g.iterrows():
    c = ACC if lab == "Combined" else BASE
    axes[2].scatter(r.false_call_rate_presumed_null * 100, r.recall_spiked * 100, s=55, color=c, edgecolor="k", lw=.5)
    axes[2].annotate(lab, (r.false_call_rate_presumed_null * 100, r.recall_spiked * 100), xytext=(5, 3), textcoords="offset points", fontsize=7.5)
axes[2].set_xlabel("% of presumed-null genes called"); axes[2].set_ylabel("% of spiked markers recovered")
axes[2].set_title("Spike-ins (mean of 2 sections)", fontsize=9)
save(fig, "fig2_dlpfc.png")

# 3. Overall-SVG optimization (round 2) + focal audit
r = pd.read_csv(R / "svg_optimization_v2/ranking.csv")
order = ["75/25 ensemble", "Moran log", "Adjusted Moran", "Refit Moran"]
pats = ["gradient", "layer", "focal", "small_focal"]
m = r.groupby("method")[["ap", "recall_at_realized_fdp_10", *pats]].mean().loc[order]
f = pd.read_csv(R / "svg_focal_audit/ranking.csv").groupby("method")[pats].mean()
fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.3))
x = np.arange(len(order))
axes[0].bar(x - .2, m.ap, .4, color=[BASE, BASE, MID, ACC], label="average precision")
axes[0].bar(x + .2, m.recall_at_realized_fdp_10, .4, color=[BASE, BASE, MID, ACC], alpha=.45, label="recall at oracle 10 % FDP")
axes[0].set_xticks(x); axes[0].set_xticklabels(["75/25\nensemble", "log Moran", "adjusted\nMoran", "Refit\nMoran"], fontsize=8)
axes[0].set_ylim(0, 1); axes[0].legend(frameon=False, fontsize=7.5); axes[0].set_title("Round 2: 12 held-out seeds, 96 scenarios", fontsize=9)
xx = np.arange(4)
axes[1].bar(xx - .2, f.loc["Refit Moran"], .4, color=ACC, label="Refit Moran")
axes[1].bar(xx + .2, f.loc["Refit Moran + focal"], .4, color=MID, label="Refit Moran + focal scan")
axes[1].set_xticks(xx); axes[1].set_xticklabels(["gradient", "layer", "focal", "small focal"]); axes[1].set_ylim(0, 1)
axes[1].set_ylabel("recall at oracle 10 % FDP"); axes[1].legend(frameon=False, fontsize=7.5); axes[1].set_title("Focal audit: 8 fresh seeds", fontsize=9)
save(fig, "fig3_svg_opt.png")

# 4. Real-section agreement
ra = pd.read_csv(R / "transfer_predictions/rank_ablation.csv")
ra["pair"] = (ra.section_a.str.replace("dlpfc_", "") + "/" + ra.section_b.str.replace("dlpfc_", "")).str.replace("merfish_bregma_m14/merfish_bregma_m19", "MERFISH −14/−19\n(k = 10)")
piv = ra.pivot_table(index="pair", columns="method", values="overlap")
cols = [("moran_i", "Moran's I", ACC), ("equal_family_mean", "equal-family mean", LIGHT), ("ensemble_75_25", "75/25 ensemble", BASE)]
fig, ax = plt.subplots(figsize=(8.5, 3))
x = np.arange(len(piv))
for i, (c, lab, col) in enumerate(cols):
    ax.bar(x + (i - 1) * .27, piv[c], .27, color=col, label=lab)
ax.set_xticks(x); ax.set_xticklabels(piv.index, fontsize=7); ax.set_ylabel("shared top-k genes")
ax.legend(frameon=False, fontsize=7.5, ncol=3); ax.set_title("Top-list overlap between real sections (k = 100; MERFISH k = 10)", fontsize=9)
save(fig, "fig4_real_overlap.png")
print("figures written to", OUT)
