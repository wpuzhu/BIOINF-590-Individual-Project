"""Figure, LaTeX table and macros for the pooled-null experiment.
Usage: python scripts/make_pooled_figure.py RESULT_DIR OUT_DIR"""
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

res, out = Path(sys.argv[1]), Path(sys.argv[2]); (out / "figures").mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200})
d = pd.read_csv(res / "pooled_null.csv")
M = ["per-gene (current)", "pooled-z", "strat-z", "normal-z"]
LAB = {"per-gene (current)": "per-gene\n(current)", "pooled-z": "pooled-z", "strat-z": "stratified-z", "normal-z": "normal tail"}
COL = {"per-gene (current)": "#7f7f7f", "pooled-z": "#d95f02", "strat-z": "#1b9e77", "normal-z": "#bdbdbd"}
mix, nul = d[~d.all_null], d[d.all_null]
S = {}
for panel in ["240 genes", "960 genes"]:
    m = mix[mix.panel == panel].groupby("method"); n = nul[nul.panel == panel].groupby("method")
    S[panel] = pd.DataFrame({"recall": m.bh_recall.mean(), "fdp": m.bh_fdp.mean(), "nullfrac": n.null_frac_005.mean(),
                             "anycall": n.bh_calls.apply(lambda x: (x > 0).mean()), "falsecalls_null": n.bh_calls.mean(),
                             "ap": m.ap.mean(), "small": m.recall_small_focal.mean()}).loc[M]
fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
for j, panel in enumerate(["240 genes", "960 genes"]):
    s = S[panel]; x = np.arange(4) + (j - .5) * .38
    axes[0].bar(x, s.recall, .38, color=[COL[k] for k in M], alpha=1 if j else .5)
    axes[1].bar(x, s.fdp, .38, color=[COL[k] for k in M], alpha=1 if j else .5)
    axes[2].bar(x, s.anycall, .38, color=[COL[k] for k in M], alpha=1 if j else .5)
for ax, t in zip(axes, ["BH recall (mixed tissues)", "realised FDP (mixed tissues)", "share of all-null tissues with any call"]):
    ax.set_xticks(range(4)); ax.set_xticklabels([LAB[k] for k in M], fontsize=7.5); ax.set_title(t + "\nlight = 240 genes, dark = 960 genes", fontsize=8.5)
axes[1].axhline(.10, ls=":", color="k", lw=.8); axes[2].axhline(.10, ls=":", color="k", lw=.8); axes[0].set_ylim(0, 1)
fig.tight_layout(); fig.savefig(out / "figures/fig5_pooled.png", bbox_inches="tight"); plt.close(fig)
n_seeds = d.seed.nunique()
rows = []
for panel in ["240 genes", "960 genes"]:
    for k in M:
        s = S[panel].loc[k]
        rows.append(f"{panel} & {k.replace('per-gene (current)','per-gene (current)')} & {s.recall*100:.1f}\\% & {s.fdp*100:.1f}\\% & {s.nullfrac*100:.1f}\\% & {s.anycall*100:.0f}\\% \\\\")
tab = ("\\begin{table}[h]\\centering\\small\n\\caption{Pooled versus per-gene null $p$-values for Refit Moran (%d fresh seeds $\\times$ 2 depths $\\times$ 2 stress settings; BH at 10\\%%). "
       "Recall and realised FDP on mixed tissues; null-gene rejection at $p\\le0.05$ and the share of all-null tissues with any BH call.}\\label{tab:pool}\n"
       "\\begin{tabular}{llcccc}\\toprule\nPanel & $p$-value & BH recall & Realised FDP & Null $p\\le0.05$ & All-null tissues with a call\\\\\\midrule\n" % n_seeds
       + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
(out / "tab_pooled.tex").write_text(tab)
big, small = S["960 genes"], S["240 genes"]
(out / "numbers.tex").write_text(
    f"\\newcommand{{\\POOLRECBIG}}{{{big.loc['pooled-z','recall']*100:.0f}\\%}}\n"
    f"\\newcommand{{\\POOLFDPBIG}}{{{big.loc['pooled-z','fdp']*100:.1f}\\%}}\n"
    f"\\newcommand{{\\POOLRECSMALL}}{{{small.loc['pooled-z','recall']*100:.0f}\\%}}\n"
    f"\\newcommand{{\\PERRECSMALL}}{{{small.loc['per-gene (current)','recall']*100:.0f}\\%}}\n"
    f"\\newcommand{{\\NSEEDS}}{{{n_seeds}}}\n")
for p, s in S.items():
    print(p); print(s.round(3))
