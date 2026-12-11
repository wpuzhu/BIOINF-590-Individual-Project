"""Figures and headline numbers for the S1 and S2 targeted experiments."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

BLUE, GREEN, GRAY, RED = "#2F6B9A", "#6E9A5E", "#8A97A3", "#B5543C"


def cp(k, n):
    lo = stats.beta.ppf(.025, k, n - k + 1) if k > 0 else 0.
    hi = stats.beta.ppf(.975, k + 1, n - k) if k < n else 1.
    return lo, hi


def s1(folder):
    df = pd.read_csv(folder / "scenarios.csv")
    rows = []
    for (ratio, all_null, method), g in df.groupby(["ratio", "all_null", "method"]):
        k = np.round(g.null_fraction_at_005 * g.null_genes).sum(); n = g.null_genes.sum()
        lo, hi = cp(int(k), int(n))
        rows.append(dict(ratio=ratio, all_null=all_null, method=method, null_fpr_005=k / n, lo=lo, hi=hi,
                         bh_recall=g.bh_recall.mean(), bh_fdp=g.bh_fdp.mean(), ap=g.ap.mean(),
                         scenarios_with_calls=int(g.any_call.sum()), scenarios=len(g)))
    pooled = pd.DataFrame(rows)
    pooled.to_csv(folder / "pooled.csv", index=False)
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    for method, color in (("Primary (1 dispersion)", BLUE), ("S1 (2 depth strata)", GREEN)):
        m = pooled[(pooled.method == method)]
        raw = df[df.method == method].assign(k=lambda d: np.round(d.null_fraction_at_005 * d.null_genes))
        allg = raw.groupby("ratio")[["k", "null_genes"]].sum().reset_index()
        allg["fpr"] = allg.k / allg.null_genes
        allg[["lo", "hi"]] = [cp(int(k), int(n)) for k, n in zip(allg.k, allg.null_genes)]
        mixed = m[~m.all_null].sort_values("ratio")
        x = np.log2(allg.ratio)
        ax[0].errorbar(x, allg.fpr, yerr=[allg.fpr - allg.lo, allg.hi - allg.fpr], color=color, marker="o", capsize=3, label=method)
        ax[1].plot(np.log2(mixed.ratio), mixed.bh_recall, color=color, marker="o", label=method)
        ax[2].plot(np.log2(mixed.ratio), mixed.bh_fdp, color=color, marker="o", label=method)
    ax[0].axhline(.05, color=RED, ls="--", lw=1)
    ax[2].axhline(.10, color=RED, ls="--", lw=1)
    for a, t in zip(ax, ("Null genes with p ≤ 0.05 (mixed + all-null)", "Recall at BH 10% (mixed)", "Realised FDP at BH 10% (mixed)")):
        a.set_title(t, fontsize=10); a.set_xlabel("log2(φ shallow / φ deep)")
        a.set_xticks(range(-3, 4)); a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(folder / "s1_dose_response.png", dpi=160); plt.close(fig)
    return pooled


def s2(folder):
    genes = pd.concat([pd.read_csv(p) for p in sorted(folder.glob("genes_*.csv.gz"))])
    rows = []
    for (spots, size), g in genes.groupby(["spots", "true_size"]):
        for method in ("oracle", "fixed", "refit"):
            p = g[f"p_{method}"].to_numpy()
            row = dict(spots=spots, true_size=size, method=method, genes=len(p),
                       ks_vs_uniform=stats.kstest(p, "uniform").statistic,
                       median_abs_diff_from_oracle=np.median(np.abs(p - g.p_oracle)))
            for alpha in (.01, .05, .10):
                k = int((p <= alpha).sum()); lo, hi = cp(k, len(p))
                row[f"fpr_{alpha:g}"], row[f"fpr_{alpha:g}_lo"], row[f"fpr_{alpha:g}_hi"] = k / len(p), lo, hi
            rows.append(row)
        a, b = g.p_fixed <= .05, g.p_refit <= .05
        n01, n10 = int((~a & b).sum()), int((a & ~b).sum())
        rows.append(dict(spots=spots, true_size=size, method="paired: only refit / only fixed at .05",
                         genes=len(g), only_refit=n01, only_fixed=n10,
                         mcnemar_p=stats.binomtest(min(n01, n10), n01 + n10, .5).pvalue if n01 + n10 else 1.))
    pooled = pd.DataFrame(rows)
    pooled.to_csv(folder / "pooled_by_regime.csv", index=False)
    regimes = pooled[pooled.method.isin(["oracle", "fixed", "refit"])]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    labels = [f"{s} spots\nsize {z:g}" for s, z in regimes[["spots", "true_size"]].drop_duplicates().itertuples(index=False)]
    for j, (method, color) in enumerate((("oracle", GRAY), ("fixed", BLUE), ("refit", GREEN))):
        m = regimes[regimes.method == method]
        x = np.arange(len(m)) + (j - 1) * .25
        ax[0].errorbar(x, m["fpr_0.05"], yerr=[m["fpr_0.05"] - m["fpr_0.05_lo"], m["fpr_0.05_hi"] - m["fpr_0.05"]],
                       fmt="o", color=color, capsize=3, label={"fixed": "fixed fit (primary)", "refit": "refit (S2)"}.get(method, method))
    ax[0].axhline(.05, color=RED, ls="--", lw=1)
    ax[0].set_xticks(range(len(labels)), labels, fontsize=8); ax[0].set_title("Null false-positive rate at α = 0.05 (95% CI)", fontsize=10)
    ax[0].legend(frameon=False, fontsize=8); ax[0].spines[["top", "right"]].set_visible(False)
    g = genes[(genes.spots == genes.spots.min())]
    q = np.linspace(0, 1, 201)
    for method, color in (("oracle", GRAY), ("fixed", BLUE), ("refit", GREEN)):
        ax[1].plot(q, np.quantile(g[f"p_{method}"], q), color=color, label=method)
    ax[1].plot([0, 1], [0, 1], color=RED, ls="--", lw=1)
    ax[1].set_xlim(0, .2); ax[1].set_ylim(0, .2)
    ax[1].set_title(f"Lower-tail QQ, {g.spots.iloc[0]} spots (all sizes)", fontsize=10)
    ax[1].set_xlabel("uniform quantile"); ax[1].set_ylabel("p-value quantile"); ax[1].legend(frameon=False, fontsize=8)
    ax[1].spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(folder / "s2_calibration.png", dpi=160); plt.close(fig)
    return pooled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()
    a = s1(args.results / "sensitivity_s1_depth_dispersion")
    b = s2(args.results / "sensitivity_s2_null_calibration")
    pd.set_option("display.width", 200)
    print(a.to_string(index=False)); print(b.to_string(index=False))


if __name__ == "__main__":
    main()
