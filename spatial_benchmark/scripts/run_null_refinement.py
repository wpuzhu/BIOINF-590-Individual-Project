"""Make Refit Moran's BH calls calibrated in large panels, and compare with a
Hotspot-style analytic baseline and log Moran's I.

Design: the repository simulator (240 genes) and a 960-gene panel (+720 null
genes), full or 25 % depth, with or without stress, mixed or all-null; 12 fresh
seeds (8200-8211), so 192 tissues. All p-value methods for Refit Moran share
the same fitted model and the same B = 199 first-stage draws.
"""
import argparse, json, sys, time, types
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import anndata  # noqa: F401
except ImportError:
    sys.modules["anndata"] = types.ModuleType("anndata")
from run_svg_optimization import simulate, PATTERNS
from run_pooled_null import big_panel
from stbench.methods import bh, knn_weights, lognorm, morans_i
from stbench.refit_null import RefitMoran, per_gene_p, stratified_p, two_stage_p, hotspot_style


def evaluate(name, p, score, truth, labels, all_null, extra):
    sel = bh(p) <= .10
    r = dict(method=name, bh_calls=int(sel.sum()), bh_false=int((sel & ~truth).sum()),
             bh_fdp=float((sel & ~truth).sum() / max(sel.sum(), 1)),
             null_frac_005=float((p[~truth] <= .05).mean()), null_frac_001=float((p[~truth] <= .01).mean()),
             min_p=float(p.min()), **extra)
    if not all_null:
        r["bh_recall"] = float((sel & truth).sum() / truth.sum())
        r["ap"] = float(average_precision_score(truth, score))
        for pat in PATTERNS:
            m = labels == pat
            r[f"recall_{pat}"] = float((sel & m).sum() / m.sum())
    return r


def one(seed, panel, stress, depth, all_null):
    gen = simulate if panel == "240 genes" else big_panel
    xy, counts, exposure, labels = gen(seed, depth, stress, all_null)
    if stress:
        prng = np.random.default_rng(seed + 200000)
        exposure = np.maximum(.0125, prng.poisson(80 * exposure) / 80)
    truth = labels != "null"; rng = np.random.default_rng(seed + 300001)
    base = dict(seed=seed, panel=panel, stress=stress, depth=depth, all_null=all_null, n_genes=counts.shape[1])
    rows = []
    t = time.time(); model = RefitMoran(counts, exposure, xy); null = model.draws(rng, 199); t_fit = time.time() - t
    obs = model.observed
    rows.append(evaluate("Refit Moran, per-gene (199)", per_gene_p(obs, null), obs, truth, labels, all_null, {**base, "seconds": t_fit}))
    rows.append(evaluate("Refit Moran, stratified pooled", stratified_p(obs, null, counts.mean(0)), obs, truth, labels, all_null, {**base, "seconds": t_fit}))
    t = time.time(); p2, _, cand = two_stage_p(model, rng, null=null); t2 = time.time() - t
    rows.append(evaluate("Refit Moran, two-stage", p2, obs, truth, labels, all_null, {**base, "seconds": t_fit + t2, "screened": len(cand)}))
    t = time.time(); z, ph = hotspot_style(counts, exposure, xy)
    rows.append(evaluate("Hotspot-style (danb, analytic)", ph, z, truth, labels, all_null, {**base, "seconds": time.time() - t}))
    t = time.time(); I, pm = morans_i(lognorm(counts), knn_weights(xy, 6))
    rows.append(evaluate("log Moran (normal approx.)", pm, I, truth, labels, all_null, {**base, "seconds": time.time() - t}))
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed-start", type=int, default=8200); ap.add_argument("--replicates", type=int, default=12)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    jobs = [(s, pn, st, d, an) for s in range(a.seed_start, a.seed_start + a.replicates) for pn in ("240 genes", "960 genes")
            for st in (False, True) for d in (1., .25) for an in (False, True)]
    from multiprocessing import Pool
    rows, t0 = [], time.time()
    with Pool(a.workers) as pool:
        for i, r in enumerate(pool.starmap(one, jobs, chunksize=4)):
            rows += r
    pd.DataFrame(rows).to_csv(a.out / "null_refinement.csv", index=False)
    (a.out / "design.json").write_text(json.dumps(dict(seed_start=a.seed_start, replicates=a.replicates, first_stage_draws=199,
        second_stage_draws=1999, screen=0.01, bh_level=0.10, tissues=len(jobs),
        hotspot_note="re-implementation of Hotspot's danb null with analytic variance, not the hotspotsc package"), indent=2))
    print(f"{len(jobs)} tissues in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
