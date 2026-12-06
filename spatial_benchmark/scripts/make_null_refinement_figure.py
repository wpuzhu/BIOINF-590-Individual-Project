"""Summary table and figure for results/svg_null_refinement.
Usage: python scripts/make_null_refinement_figure.py results/svg_null_refinement"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

d = Path(sys.argv[1]); df = pd.read_csv(d / "null_refinement.csv")
M = ["Refit Moran, per-gene (199)", "Refit Moran, stratified pooled", "Refit Moran, two-stage",
     "Hotspot-style (danb, analytic)", "log Moran (normal approx.)"]
short = ["Refit\nper-gene", "Refit\npooled", "Refit\ntwo-stage", "Hotspot-\nstyle", "log Moran"]
col = ["#7f7f7f", "#1b9e77", "#d95f02", "#7570b3", "#bdbdbd"]
mix, nul = df[~df.all_null], df[df.all_null]


def boot(x, n=2000):
    x = np.asarray(x, float); r = np.random.default_rng(0)
    return np.quantile([r.choice(x, len(x)).mean() for _ in range(n)], [.025, .975]).round(3).tolist()


S = {}
for panel in ["240 genes", "960 genes"]:
    m, n = mix[mix.panel == panel], nul[nul.panel == panel]
    rows = {}
    for k in M:
        a, b = m[m.method == k], n[n.method == k]
        rows[k] = dict(recall=a.bh_recall.mean(), recall_ci=boot(a.bh_recall), fdp=a.bh_fdp.mean(),
                       ap=a.ap.mean(), small_focal=a.recall_small_focal.mean(),
                       any_call_all_null=float((b.bh_calls > 0).mean()), any_call_ci=boot(b.bh_calls > 0),
                       null_frac_005=b.null_frac_005.mean(), seconds=pd.concat([a, b]).seconds.mean(),
                       screened=float(pd.concat([a, b]).screened.mean()) if "screened" in df else None)
    S[panel] = rows
# paired recall difference two-stage vs stratified and vs hotspot (960)
m = mix[mix.panel == "960 genes"].pivot_table(index=["seed", "stress", "depth"], columns="method", values="bh_recall")
S["paired_recall_960"] = {f"two-stage minus {k}": dict(mean=round(float((m["Refit Moran, two-stage"] - m[k]).mean()), 3),
                                                        ci=boot(m["Refit Moran, two-stage"] - m[k]))
                          for k in ["Refit Moran, stratified pooled", "Hotspot-style (danb, analytic)"]}
m = mix.pivot_table(index=["seed", "panel", "stress", "depth"], columns="method", values="ap")
S["paired_ap_all"] = {f"Refit minus {k}": dict(mean=round(float((m["Refit Moran, two-stage"] - m[k]).mean()), 3),
                                               ci=boot(m["Refit Moran, two-stage"] - m[k]))
                      for k in ["Hotspot-style (danb, analytic)", "log Moran (normal approx.)"]}
(d / "summary.json").write_text(json.dumps(S, indent=1, default=float))

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200})
fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4))
for j, panel in enumerate(["240 genes", "960 genes"]):
    x = np.arange(len(M)) + (j - .5) * .38
    v = S[panel]
    axes[0].bar(x, [v[k]["recall"] for k in M], .38, color=col, alpha=.5 if j == 0 else 1)
    axes[1].bar(x, [v[k]["fdp"] for k in M], .38, color=col, alpha=.5 if j == 0 else 1)
    axes[2].bar(x, [v[k]["any_call_all_null"] for k in M], .38, color=col, alpha=.5 if j == 0 else 1)
for ax, t in zip(axes, ["BH recall, mixed tissues", "realised FDP, mixed tissues", "all-null tissues with any BH call"]):
    ax.set_xticks(range(len(M))); ax.set_xticklabels(short, fontsize=7.5); ax.set_title(t + "\nlight = 240 genes, dark = 960 genes", fontsize=8.5)
for ax in axes[1:]:
    ax.axhline(.10, ls=":", color="k", lw=.8)
axes[0].set_ylim(0, 1); axes[1].set_ylim(0, 1); axes[2].set_ylim(0, 1)
fig.tight_layout(); fig.savefig(d / "null_refinement.png", bbox_inches="tight")
for p in ["240 genes", "960 genes"]:
    print(p); print(pd.DataFrame(S[p]).T[["recall", "fdp", "any_call_all_null", "null_frac_005", "ap", "small_focal", "seconds", "screened"]].round(3).to_string())
print(json.dumps({k: S[k] for k in ["paired_recall_960", "paired_ap_all"]}, indent=1))
