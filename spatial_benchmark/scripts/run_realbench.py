"""Run every detector on public sections under real-data controls; cache one table per run.

Example:
  REALBENCH_DATA=~/ext python scripts/run_realbench.py --sections primary --scenarios perm_global:1,2 inject_global:1,2,3
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("TQDM_DISABLE", "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd

from realbench import datasets, methods, scenarios

OUT = Path(__file__).resolve().parents[1] / "results" / "realbench" / "raw"

SENSITIVITY = {
    "Moran log k=4": ("Moran log", {"k": 4}), "Moran log k=10": ("Moran log", {"k": 10}), "Moran log k=20": ("Moran log", {"k": 20}),
    "Residual Moran k=4": ("Residual Moran", {"k": 4}), "Residual Moran k=10": ("Residual Moran", {"k": 10}),
    "Residual Moran k=20": ("Residual Moran", {"k": 20}),
    "Hotspot k=6": ("Hotspot", {"n_neighbors": 6}), "Hotspot k=10": ("Hotspot", {"n_neighbors": 10}),
    "Hotspot normal model": ("Hotspot", {"model": "normal"}),
}


def run_one(sec, scenario, seed, method_names, out_dir):
    f = out_dir / f"{scenario}_s{seed}.csv.gz"
    done = pd.read_csv(f) if f.exists() else None
    todo = [m for m in method_names if done is None or f"score|{m}" not in done.columns]
    if not todo:
        return
    aug = scenario.startswith("aug_")
    X, truth, extra = scenarios.build(sec, scenario[4:] if aug else scenario, seed)
    genes = np.asarray(sec.genes, str)
    neg = sec.neg_control if sec.neg_control is not None and np.ndim(sec.neg_control) == 1 else np.zeros(len(genes), bool)
    if aug:   # Castl: append artificial genes made by shuffling every entry of the matrix
        G = X.shape[1]
        X = scenarios.castl_augment(X, np.random.default_rng(seed + 101))
        genes = np.concatenate([genes, [f"ArtGene{i+1}" for i in range(G)]])
        truth = np.concatenate([truth if truth is not None else np.zeros(G), np.zeros(G)])
        neg = np.concatenate([neg, np.ones(G, bool)])
        extra = {k: np.concatenate([v, np.full(G, "" if v.dtype == object else 0, dtype=v.dtype)]) for k, v in extra.items()}
    table = done if done is not None else pd.DataFrame({
        "gene": genes, "truth": truth if truth is not None else np.nan, "artificial": np.char.startswith(genes, "ArtGene"),
        "neg_control": neg,
        "mean": X.mean(0), "detect": (X > 0).mean(0),
        "depth_corr": [np.corrcoef(X[:, g], X.sum(1))[0, 1] if X[:, g].std() > 0 else 0 for g in range(X.shape[1])],
        **extra})
    log = json.loads((out_dir / "timing.json").read_text()) if (out_dir / "timing.json").exists() else {}
    for m in todo:
        base, kw = SENSITIVITY.get(m, (m, {}))
        score, p, secs, status = methods.run_method(base, X, sec.coords, **kw)
        table[f"score|{m}"], table[f"p|{m}"] = score, p
        log[f"{scenario}_s{seed}|{m}"] = {"seconds": round(secs, 2), "status": status, "n": int(X.shape[0]), "G": int(X.shape[1])}
        print(f"  {sec.name} {scenario} s{seed} {m}: {secs:.1f}s {status[:80]}", flush=True)
        table.to_csv(f, index=False)
        (out_dir / "timing.json").write_text(json.dumps(log, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sections", default="primary")
    ap.add_argument("--scenarios", nargs="+", default=["original:0"])
    ap.add_argument("--methods", default="all")
    a = ap.parse_args()
    names = {"primary": datasets.PRIMARY, "all": list(datasets.registry()),
             "replicates": sorted({s for pair in datasets.REPLICATES for s in pair})}.get(a.sections, a.sections.split(","))
    mlist = {"all": list(methods.METHODS), "members": methods.MEMBERS, "sensitivity": list(SENSITIVITY)}.get(a.methods, a.methods.split(","))
    for name in names:
        sec = datasets.load(name)
        out_dir = OUT / name
        out_dir.mkdir(parents=True, exist_ok=True)
        for spec in a.scenarios:
            scen, seeds = spec.split(":")
            for seed in map(int, seeds.split(",")):
                t = time.time()
                run_one(sec, scen, seed, mlist, out_dir)


if __name__ == "__main__":
    main()
