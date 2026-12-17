"""Figures for the real-data benchmark (reads results/realbench/*.csv)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "results" / "realbench"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True, parents=True)
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})

DETECTORS = ["Moran log", "Geary log", "Moran raw counts", "Residual Moran", "Refit Moran", "SPARK-X",
             "SPARK-X + depth covariate", "SPARK-X lognorm", "Hotspot", "SpatialDE", "Spanve", "SpaGFT", "BinSpect",
             "HVG (non-spatial)"]
AGGS = ["Cauchy/ACAT", "Fisher", "Stouffer", "Harmonic mean p", "Bonferroni min-p", "RRA (Kolde)", "Mean rank",
        "Castl rank (official)", "Castl p-value (official)", "Castl stability (official)"]
DEPTH_ADJ = {"Moran log", "Geary log", "Residual Moran", "Refit Moran", "SPARK-X + depth covariate", "SPARK-X lognorm", "Hotspot normal model",
             "Hotspot", "SpatialDE", "SpaGFT", "BinSpect"}
C_DET, C_AGG, C_RAW = "#2b6cb0", "#c05621", "#9b2c2c"


MAIN = ["Moran log", "Geary log", "Moran raw counts", "Residual Moran", "Refit Moran", "SPARK-X", "SPARK-X + depth covariate",
        "SPARK-X lognorm", "Hotspot", "Hotspot normal model", "SpatialDE", "Spanve", "SpaGFT", "BinSpect",
        "Cauchy/ACAT", "Fisher", "Harmonic mean p", "RRA (Kolde)", "Castl rank (official)", "Castl p-value (official)",
        "Castl stability (official)", "Cauchy/ACAT [screened]", "Stouffer [screened]", "Castl rank (official) [screened]",
        "RRA (Kolde) [screened]"]


def color(m):
    if m in AGGS or m.endswith("[screened]"):
        return C_AGG
    return C_DET if m in DEPTH_ADJ else C_RAW


def forest(ax, d, title, ref=None, xlabel="", order=None, logx=False):
    d = d[d.method.isin(MAIN + ["HVG (non-spatial)"])].set_index("method")
    order = [m for m in (order or d.sort_values("mean").index) if m in d.index]
    y = np.arange(len(order))
    for i, m in enumerate(order):
        r = d.loc[m]
        ax.plot([r.lo, r.hi], [i, i], color=color(m), lw=1.6)
        ax.plot(r["mean"], i, "o", color=color(m), ms=4)
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    if ref is not None:
        ax.axvline(ref, color="grey", ls="--", lw=0.8)
    if logx:
        ax.set_xscale("log")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel(xlabel)


def main():
    s = pd.read_csv(ROOT / "summary.csv")
    long = pd.read_csv(ROOT / "metrics_long.csv")
    get = lambda scen, met, kind="all": s[(s.scenario == scen) & (s.metric == met) & (s.kind == kind)]

    # 1. null calibration
    fig, ax = plt.subplots(1, 2, figsize=(10, 6))
    for a, scen, title in [(ax[0], "perm_global", "Spots permuted: no spatial signal"),
                           (ax[1], "perm_depth", "Permuted within depth deciles: depth map kept")]:
        d = get(scen, "false_call_frac")
        d = d.assign(mean=d["mean"].clip(1e-4), lo=d["lo"].clip(1e-4), hi=d["hi"].clip(1e-4))
        forest(a, d, title, xlabel="fraction of null genes called (BH 10%)", logx=True)
    fig.suptitle("Null calibration on real counts (mean over datasets, 95% cluster-bootstrap interval)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_null_calibration.png")

    # 2. ranking accuracy in two backgrounds
    fig, ax = plt.subplots(1, 2, figsize=(10, 6.2), sharey=False)
    order = get("inject_global", "AP").sort_values("mean")["method"].tolist()
    forest(ax[0], get("inject_global", "AP"), "Injected real templates, depth map removed", xlabel="average precision", order=order)
    forest(ax[1], get("inject_depth", "AP"), "Injected real templates, depth map kept", xlabel="average precision", order=order)
    for a in ax:
        a.axvline(0.1, color="grey", ls=":", lw=0.8)
    fig.tight_layout()
    fig.savefig(FIG / "fig2_ranking_ap.png")

    # 3. breakdown heatmap
    b = pd.read_csv(ROOT / "breakdown_inject.csv")
    b = b[b.scenario == "inject_global"]
    tab = b.groupby(["method", "group", "level"])["AP"].mean().unstack(["group", "level"])
    cols = [("kind", "smooth"), ("kind", "region"), ("kind", "focal"), ("strength", "0.5"), ("strength", "0.7"),
            ("strength", "0.9"), ("expression", "low"), ("expression", "mid"), ("expression", "high")]
    cols = [c for c in cols if c in tab.columns]
    rows = [m for m in order[::-1] if m in tab.index and m in MAIN + ["HVG (non-spatial)"]]
    M = tab.loc[rows, cols].to_numpy(float)
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    im = ax.imshow(M, cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{g}\n{l}" for g, l in cols], fontsize=7.5)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6.5, color="white" if M[i, j] < 0.55 else "black")
    fig.colorbar(im, ax=ax, fraction=0.03, label="average precision")
    ax.set_title("Which patterns each method finds (depth map removed)", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_pattern_breakdown.png")

    # 4. depth question: paired arms vs depth autocorrelation
    pairs = [("Moran log", "Moran raw counts"), ("SPARK-X + depth covariate", "SPARK-X"), ("Residual Moran", "Moran log")]
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), sharey=True)
    d = long[long.scenario == "inject_depth"].groupby(["section", "method", "depth_moran", "kind"])["AP"].mean().reset_index()
    for a, (adj, raw) in zip(ax, pairs):
        w = d.pivot_table(index=["section", "depth_moran", "kind"], columns="method", values="AP").reset_index()
        if adj not in w or raw not in w:
            continue
        for kind, mk in (("sequencing", "o"), ("imaging", "^")):
            ww = w[w.kind == kind]
            a.scatter(ww["depth_moran"], ww[adj] - ww[raw], marker=mk, s=22, label=kind, color=C_DET if kind == "sequencing" else C_AGG)
        a.axhline(0, color="grey", lw=0.8)
        a.set_title(f"{adj}\nminus {raw}", fontsize=8.5)
        a.set_xlabel("Moran's I of spot depth (section)")
    ax[0].set_ylabel("difference in average precision")
    ax[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Depth adjustment helps in proportion to how spatial the depth map is (depth map kept)", fontsize=9.5)
    fig.tight_layout()
    fig.savefig(FIG / "fig4_depth_adjustment.png")

    # 5. robustness and replicate concordance
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 5.2))
    t = get("thin20", "topk_overlap")
    r = get("replicates", "topk_overlap")
    order5 = t.sort_values("mean")["method"].tolist()
    forest(ax[0], t, "Top-100 kept after thinning to 20% depth", xlabel="overlap with full-depth top list", order=order5)
    if len(r):
        forest(ax[1], r, "Top-100 shared between replicate sections", xlabel="overlap between sections", order=order5)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_robustness_replicates.png")

    # 6. runtime
    import json
    rows = []
    for f in (ROOT / "raw").glob("*/timing.json"):
        for k, v in json.loads(f.read_text()).items():
            scen, m = k.split("|", 1)
            if scen.startswith("original") and v["status"] == "ok":
                rows.append({"section": f.parent.name, "method": m, "seconds": v["seconds"], "cells": v["n"] * v["G"]})
    rt = pd.DataFrame(rows)
    if len(rt):
        rt.to_csv(ROOT / "runtime.csv", index=False)
        med = rt[rt.method.isin(MAIN)].groupby("method")["seconds"].median().sort_values()
        fig, ax = plt.subplots(figsize=(5.5, 4.2))
        ax.barh(med.index, med.values, color=[color(m) for m in med.index])
        ax.set_xscale("log")
        ax.set_xlabel("median seconds per section (1 CPU core)")
        fig.tight_layout()
        fig.savefig(FIG / "fig6_runtime.png")
    # 7. sensitivity: graph size and Hotspot model
    sens = ["Moran log k=4", "Moran log", "Moran log k=10", "Moran log k=20", "Residual Moran k=4", "Residual Moran",
            "Residual Moran k=10", "Residual Moran k=20", "Hotspot k=6", "Hotspot k=10", "Hotspot", "Hotspot normal model"]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for a, (scen, met, title) in zip(ax, [("inject_global", "AP", "AP, depth map removed"), ("inject_depth", "AP", "AP, depth map kept"),
                                         ("perm_depth", "false_call_frac", "null genes called, depth map kept")]):
        d = get(scen, met).set_index("method")
        for i, m in enumerate(sens):
            if m in d.index:
                r = d.loc[m]
                a.plot([r.lo, r.hi], [i, i], color=C_DET, lw=1.5)
                a.plot(r["mean"], i, "o", color=C_DET, ms=4)
        a.set_title(title, fontsize=9)
    ax[0].set_yticks(range(len(sens)))
    ax[0].set_yticklabels([m.replace("Moran log", "Moran log k=6").replace("k=6 k=", "k=") if m == "Moran log" else
                           ("Residual Moran k=6" if m == "Residual Moran" else ("Hotspot k=30 (default)" if m == "Hotspot" else m)) for m in sens])
    fig.tight_layout()
    fig.savefig(FIG / "fig7_sensitivity.png")
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
