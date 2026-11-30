"""Evaluate alternative overall-SVG scores on known truth and cached Visium."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from predict_svg import score_section
from stbench.methods import global_svg_tests, acat, bh, knn_weights, lognorm, morans_i
from stbench.multiscale_svg import depth_residuals, multiscale_svg, calibrated_moran

PATTERNS = ("gradient", "layer", "focal", "small_focal")


def simulate(seed, depth, stress=False, all_null=False):
    rng = np.random.default_rng(seed)
    xy = np.indices((20, 20)).reshape(2, -1).T / 19
    x, y = xy.T
    keep = ((x < .68) | (y > .37)) if stress else np.ones(len(x), dtype=bool)
    xy, x, y = xy[keep], x[keep], y[keep]
    exposure = depth * np.exp(2.8 * (x - .5) + rng.normal(0, .25, len(x)))
    if stress:
        exposure *= 1 + 2 * (y > .65)
    genes = 240
    mean = exposure[:, None] * np.exp(rng.uniform(-1.5, 2, genes))
    labels = np.full(genes, "null", dtype="<U12")
    if not all_null:
        for i, pattern in enumerate(PATTERNS):
            for g in range(200 + 10*i, 210 + 10*i):
                strength = rng.uniform(.55, 1.3)
                if pattern == "gradient":
                    position = x * np.cos(g) + y * np.sin(g)
                    shape = 2 * (position - position.mean())
                elif pattern == "layer":
                    shape = (y + .14*np.sin(6*x) > rng.uniform(.25, .75))
                else:
                    cx, cy = xy[rng.integers(len(xy))]
                    radius = .075 if pattern == "small_focal" else .17
                    shape = 1.7 * np.exp(-((x-cx)**2 + (y-cy)**2)/(2*radius**2))
                mean[:, g] *= np.exp(strength * shape)
                labels[g] = pattern
    size = np.exp(rng.uniform(np.log(2), np.log(30), genes))
    if stress:
        size = size * np.where(x[:, None] > .5, .3, 1.5)
    return xy, rng.negative_binomial(size, size / (size + mean)), exposure, labels


def scores(counts, coords, exposure, seed, null_draws=79, refit=False):
    individual, old = score_section(lognorm(counts), coords)
    adjusted = depth_residuals(counts, exposure)
    routes, combined, p = multiscale_svg(adjusted, coords, np.random.default_rng(seed),
                                       null_draws=null_draws)
    global_tests = global_svg_tests(counts, coords)
    old_p = acat(np.stack([global_tests[k][1] for k in ("morans_i", "sparkx_like")]))
    ranks = {
        "Moran log": individual[:, 0], "75/25 ensemble": old,
        "Adjusted Moran": routes[0], "Adjusted focal": routes[1:].max(0),
        "Adjusted joint": combined,
    }
    p_values = {"Adjusted joint": p, "Prototype ACAT": old_p}
    if refit:
        ranks["Refit Moran"], p_values["Refit Moran"] = calibrated_moran(
            counts, exposure, coords, np.random.default_rng(seed + 1))
    return ranks, p_values


def evaluate(labels, ranks, p_values, info):
    truth = labels != "null"
    rows = []
    for name, score in ranks.items():
        if not truth.any():
            continue
        order = np.argsort(-score, kind="stable")
        ranked_truth = truth[order]
        admitted = (np.cumsum(~ranked_truth) / np.arange(1, len(order)+1)) <= .10
        k = np.flatnonzero(admitted)[-1] + 1 if admitted.any() else 0
        selected = order[:k]
        row = dict(info, method=name, ap=average_precision_score(truth, score),
                   recall_at_realized_fdp_10=truth[selected].sum()/truth.sum(),
                   realized_fdp=(~truth[selected]).mean() if k else 0.)
        for pat in PATTERNS:
            row[pat] = (labels[selected] == pat).sum() / (labels == pat).sum()
        rows.append(row)
    null = []
    for name, p in p_values.items():
        selected = bh(p) <= .10
        count = selected.sum()
        null.append(dict(
            info, method=name, null_fraction_at_005=(p[~truth] <= .05).mean(),
            bh_calls=count, bh_false_discovery_proportion=(selected & ~truth).sum() / max(count, 1),
            bh_recall=(selected & truth).sum() / truth.sum() if truth.any() else np.nan,
        ))
    return rows, null


def exposure_audit(counts, coords, exposure):
    """Compare normalizers with the same Moran statistic and exposure inputs."""
    graph = knn_weights(coords, 6)
    observed_total = np.maximum(counts.sum(1), 1)
    matched_total = exposure * (counts.sum() / exposure.sum())
    return {
        "Log Moran, spot total": morans_i(lognorm(counts), graph)[0],
        "Log Moran, background exposure": morans_i(
            np.log1p(1e4 * counts / matched_total[:, None]), graph)[0],
        "Residual Moran, spot total": morans_i(depth_residuals(counts, observed_total), graph)[0],
        "Residual Moran, background exposure": morans_i(depth_residuals(counts, exposure), graph)[0],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--seed-start", type=int, default=3100)
    ap.add_argument("--replicates", type=int, default=8)
    ap.add_argument("--refit", action="store_true")
    ap.add_argument("--exposure-only", action="store_true",
                    help="Run the matched-exposure ranking ablation on mixed tissues")
    args = ap.parse_args()
    if args.exposure_only and (args.refit or args.real):
        ap.error("--exposure-only is a simulation-only ranking ablation")
    args.out.mkdir(parents=True, exist_ok=False)
    rows, null = [], []
    for seed in range(args.seed_start, args.seed_start+args.replicates):
        for stress in (False, True):
            for depth in (1., .25):
                for all_null in ((False,) if args.exposure_only else (False, True)):
                    coords, counts, exposure, labels = simulate(seed, depth, stress, all_null)
                    if stress and (args.refit or args.exposure_only):
                        # An imperfect depth proxy from a disjoint background panel.
                        proxy_rng = np.random.default_rng(seed + 200000)
                        exposure = np.maximum(.0125, proxy_rng.poisson(80 * exposure) / 80)
                    if args.exposure_only:
                        ranks, p = exposure_audit(counts, coords, exposure), {}
                    else:
                        ranks, p = scores(counts, coords, exposure, seed+100000, refit=args.refit)
                    a, b = evaluate(labels, ranks, p, dict(seed=seed, depth=depth,
                                                          stress=stress, all_null=all_null))
                    rows.extend(a)
                    null.extend(b)
        print(f"Finished seed {seed}", flush=True)
    pd.DataFrame(rows).to_csv(args.out / "ranking.csv", index=False)
    if null:
        pd.DataFrame(null).to_csv(args.out / "null_calibration.csv", index=False)
    if args.real:
        run_real(args.out, args.refit)
    (args.out / "design.json").write_text(json.dumps(
        dict(seed_start=args.seed_start, replicates=args.replicates, null_draws=79,
             pilot_draws=24, real=args.real, refit=args.refit, exposure_only=args.exposure_only,
             refit_null_draws=199 if args.refit else None), indent=2) + "\n")


def run_real(out, refit):
    from stbench.real.io import get_counts, load_dlpfc, to_context
    sections = []
    tables = {}
    for sample in ("151673", "151674"):
        data, _ = load_dlpfc(sample, sources=("local",))
        raw_counts, _, _ = get_counts(data)
        exposure = np.asarray(raw_counts.sum(1)).ravel()
        context = to_context(data, max_genes=1000, drop_unlabelled=False)
        sections.append((sample, context, exposure))
    shared = sorted(set(sections[0][1].genes) & set(sections[1][1].genes))
    for sample, context, exposure in sections:
        columns = {gene: i for i, gene in enumerate(context.genes)}
        ranks, p_values = scores(context.counts[:, [columns[g] for g in shared]], context.coords,
                          exposure, int(sample), null_draws=39, refit=refit)
        tables[sample] = pd.DataFrame(dict(gene=shared, **ranks))
        if refit:
            tables[sample]["Refit Moran nominal p"] = p_values["Refit Moran"]
        tables[sample].to_csv(out / f"visium_{sample}.csv", index=False)
        print(f"Finished Visium {sample}", flush=True)
    a, b = tables.values()
    overlaps = []
    for method in a.columns[1:]:
        if method.endswith("nominal p"):
            continue
        k = 100
        common = len(set(a.nlargest(k, method).gene) & set(b.nlargest(k, method).gene))
        overlaps.append(dict(method=method, overlap=common, k=k, eligible=len(shared)))
    pd.DataFrame(overlaps).to_csv(out / "visium_overlap.csv", index=False)


if __name__ == "__main__":
    main()
