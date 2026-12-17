"""Score every cached run, add aggregations, and summarise with cluster-bootstrap uncertainty.

Outputs (results/realbench/):
  metrics_long.csv      one row per section x scenario x seed x method
  breakdown_inject.csv  average precision by pattern kind, strength and expression tertile
  section_covariates.csv
  summary_<scenario>.csv  mean and 95% cluster-bootstrap interval per method
  rank_probability.csv  probability each method ranks first (bootstrap over datasets)
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("TQDM_DISABLE", "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score

from realbench import aggregate, datasets, methods

ROOT = Path(__file__).resolve().parents[1] / "results" / "realbench"
RAW = ROOT / "raw"
Q = 0.10


def bh(p):
    p = np.where(np.isfinite(p), p, 1.0)
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def by(p):
    n = len(p)
    return np.minimum(1, bh(p) * np.sum(1 / np.arange(1, n + 1)))


def method_table(df):
    """dict name -> (score, p, native_calls or None) for detectors and aggregations."""
    out = {}
    for c in df.columns:
        if c.startswith("score|"):
            m = c[6:]
            out[m] = (df[c].to_numpy(float), df[f"p|{m}"].to_numpy(float), None)
    members = [m for m in methods.MEMBERS if m in out and np.isfinite(out[m][0]).any()]
    if len(members) == len(methods.MEMBERS):
        S = np.column_stack([out[m][0] for m in members])
        P = np.column_stack([out[m][1] for m in members])
        for name, v in aggregate.combine(S, P, df["gene"].to_numpy(str)).items():
            out[name] = v
    scr = [m for m in methods.MEMBERS_SCREENED if m in out and np.isfinite(out[m][0]).any()]
    if len(scr) == len(methods.MEMBERS_SCREENED):
        S = np.column_stack([out[m][0] for m in scr])
        P = np.column_stack([out[m][1] for m in scr])
        for name, v in aggregate.combine(S, P, df["gene"].to_numpy(str)).items():
            out[name + " [screened]"] = v
    if "SPARK-X" in out:
        s, p, _ = out["SPARK-X"]
        out["SPARK-X (native BY 5%)"] = (s, p, by(p) < 0.05)
    return out


def scores(df, truth, s):
    s = np.where(np.isfinite(s), s, np.nanmin(s) - 1 if np.isfinite(s).any() else 0)
    return s


def run_metrics(df, name, scen, seed):
    rows = []
    truth = df["truth"].to_numpy()
    has_truth = scen.startswith(("perm", "inject"))
    G = len(df)
    for m, (s, p, native) in method_table(df).items():
        if not np.isfinite(s).any():
            continue
        r = {"section": name, "scenario": scen, "seed": seed, "method": m, "G": G}
        calls = native if native is not None else (bh(p) <= Q if np.isfinite(p).any() else None)
        if np.isfinite(p).any() or native is not None:
            r["n_calls"] = int(calls.sum())
            if np.isfinite(p).any():
                r["frac_p05"] = float(np.mean(np.where(np.isfinite(p), p, 1) < 0.05))
        if has_truth:
            t = truth.astype(bool)
            if scen.startswith("perm"):
                if calls is not None:
                    r["any_call"] = float(calls.any())
                    r["false_call_frac"] = float(calls.mean())
                r["score_depth_rho"] = stats.spearmanr(scores(df, t, s), np.abs(df["depth_corr"]))[0]
            else:
                ss = scores(df, t, s)
                r["AP"] = average_precision_score(t, ss)
                r["AUROC"] = roc_auc_score(t, ss)
                k = int(t.sum())
                r["prec_at_k"] = float(t[np.argsort(-ss)[:k]].mean())
                if calls is not None:
                    r["recall"] = float((calls & t).sum() / t.sum())
                    r["FDP"] = float((calls & ~t).sum() / max(calls.sum(), 1))
        if "neg_control" in df and df["neg_control"].astype(bool).any() and calls is not None:
            r["neg_control_calls"] = float(calls[df["neg_control"].astype(bool).to_numpy()].mean())
        rows.append(r)
    return rows


def breakdown(df, name, seed, scen):
    rows = []
    t = df["truth"].to_numpy().astype(bool)
    kind = df["pattern"].fillna("").astype(str).str.split(":").str[0].to_numpy()
    tert = pd.qcut(df["mean"].rank(method="first"), 3, labels=["low", "mid", "high"]).to_numpy()
    for m, (s, p, _) in method_table(df).items():
        if not np.isfinite(s).any():
            continue
        ss = scores(df, t, s)
        for group, level, mask in ([("kind", k, kind == k) for k in ("smooth", "region", "focal")]
                                   + [("strength", str(w), np.isclose(df["strength"].to_numpy(), w)) for w in (0.5, 0.7, 0.9)]
                                   + [("expression", e, tert == e) for e in ("low", "mid", "high")]):
            if group == "expression":
                sel = mask
            else:
                sel = (~t) | (t & mask)
            if (t & mask).sum() < 2 or (~t & sel).sum() < 2:
                continue
            rows.append({"section": name, "scenario": scen, "seed": seed, "method": m, "group": group, "level": level,
                         "AP": average_precision_score(t[sel], ss[sel]), "prevalence": t[sel].mean(),
                         "n_pos": int((t & mask).sum())})
    return rows


def castl_stability(name):
    """Castl stability module (official stabl_agg) on runs with artificial genes appended."""
    rows = []
    for f in sorted((RAW / name).glob("aug_*.csv.gz")):
        scen, seed = f.name[4:-7].rsplit("_s", 1)
        df = pd.read_csv(f)
        art = df["artificial"].astype(bool).to_numpy()
        lists = []
        for m in methods.MEMBERS:
            if f"p|{m}" not in df or not np.isfinite(df[f"p|{m}"]).any():
                continue
            lists.append(pd.DataFrame({"gene": df["gene"], "pred": (bh(df[f"p|{m}"].to_numpy(float)) < 0.05).astype(int)}))
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            res = aggregate.castl().stabl_agg(lists, gene_col="gene", pred_col="pred").set_index("gene").reindex(df["gene"])
        calls = res["pred"].to_numpy(bool)
        real = ~art
        t = df["truth"].to_numpy(bool)
        r = {"section": name, "scenario": scen, "seed": int(seed), "method": "Castl stability (official)",
             "n_calls": int(calls[real].sum()), "artificial_called": float(calls[art].mean())}
        if scen.startswith("perm"):
            r["any_call"] = float(calls[real].any())
            r["false_call_frac"] = float(calls[real].mean())
        elif scen.startswith("inject"):
            c, tt = calls[real], t[real]
            r["recall"] = float((c & tt).sum() / tt.sum())
            r["FDP"] = float((c & ~tt).sum() / max(c.sum(), 1))
        rows.append(r)
    return rows


def calibration_by_sparsity(names):
    """Fraction of null genes with p < 0.05 under full permutation, by detection-rate bin."""
    rows = []
    for n in names:
        for f in sorted((RAW / n).glob("perm_global_s*.csv.gz")):
            df = pd.read_csv(f)
            bins = pd.cut(df["detect"], [0, 0.1, 0.25, 0.5, 0.9, 1.0], include_lowest=True).astype(str)
            for c in df.columns:
                if c.startswith("p|") and np.isfinite(df[c]).any():
                    for b, g in df.groupby(bins):
                        rows.append({"section": n, "method": c[2:], "detect_bin": b, "frac_p05": float((g[c].fillna(1) < 0.05).mean()), "n": len(g)})
    return pd.DataFrame(rows)


def robustness(name):
    rows = []
    f0 = RAW / name / "original_s0.csv.gz"
    if not f0.exists():
        return rows
    d0 = method_table(pd.read_csv(f0))
    for scen in ("thin50", "thin20"):
        f = RAW / name / f"{scen}_s1.csv.gz"
        if not f.exists():
            continue
        d1 = method_table(pd.read_csv(f))
        for m in d0:
            if m not in d1:
                continue
            a, b = d0[m][0], d1[m][0]
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.sum() < 10:
                continue
            k = min(100, ok.sum() // 5)
            ta = set(np.argsort(-np.where(ok, a, -np.inf))[:k])
            tb = set(np.argsort(-np.where(ok, b, -np.inf))[:k])
            rows.append({"section": name, "scenario": scen, "method": m, "spearman": stats.spearmanr(a[ok], b[ok])[0],
                         "topk_overlap": len(ta & tb) / k, "k": k})
    return rows


def replicate_concordance():
    rows = []
    for a, b in datasets.REPLICATES:
        fa, fb = RAW / a / "original_s0.csv.gz", RAW / b / "original_s0.csv.gz"
        if not (fa.exists() and fb.exists()):
            continue
        da, db = pd.read_csv(fa), pd.read_csv(fb)
        common = np.intersect1d(da["gene"], db["gene"])
        ia = pd.Index(da["gene"]).get_indexer(common)
        ib = pd.Index(db["gene"]).get_indexer(common)
        ta, tb = method_table(da), method_table(db)
        for m in ta:
            if m not in tb:
                continue
            x, y = ta[m][0][ia], tb[m][0][ib]
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() < 20:
                continue
            k = min(100, ok.sum() // 5)
            topa = set(common[ok][np.argsort(-x[ok])[:k]])
            topb = set(common[ok][np.argsort(-y[ok])[:k]])
            rows.append({"pair": f"{a} vs {b}", "dataset": datasets.load(a).dataset, "method": m, "n_genes": int(ok.sum()),
                         "spearman": stats.spearmanr(x[ok], y[ok])[0], "topk_overlap": len(topa & topb) / k, "k": k})
    return rows


def section_covariates(name):
    sec = datasets.load(name)
    from realbench.methods import knn_graph, moran
    depth = sec.counts.sum(1).astype(float)
    I, _, _ = moran(np.log1p(depth)[:, None], knn_graph(sec.coords, 6))
    return {"section": name, "dataset": sec.dataset, "platform": sec.platform, "kind": sec.kind, "n_spots": sec.n,
            "n_genes": sec.counts.shape[1], "median_depth": float(np.median(depth)), "zero_frac": float((sec.counts == 0).mean()),
            "depth_moran": float(I[0]), "has_labels": sec.labels is not None and np.ndim(sec.labels) == 1}


def cluster_boot(df, value, by="method", cluster="dataset", B=2000, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    piv = df.groupby([by, cluster])[value].mean().unstack(cluster)
    clusters = piv.columns.to_numpy()
    for m, row in piv.iterrows():
        v = row.to_numpy(float)
        ok = np.isfinite(v)
        if ok.sum() == 0:
            continue
        boots = [np.nanmean(v[rng.choice(np.where(ok)[0], ok.sum())]) for _ in range(B)]
        out.append({by: m, "mean": np.nanmean(v), "lo": np.percentile(boots, 2.5), "hi": np.percentile(boots, 97.5),
                    "n_clusters": int(ok.sum())})
    return pd.DataFrame(out)


def rank_probability(df, value, higher=True, B=2000, seed=0):
    rng = np.random.default_rng(seed)
    piv = df.groupby(["method", "dataset"])[value].mean().unstack("dataset").dropna()
    M = piv.to_numpy()
    best = np.zeros(len(piv))
    ranks = np.zeros((B, len(piv)))
    for b in range(B):
        idx = rng.choice(M.shape[1], M.shape[1])
        mean = M[:, idx].mean(1)
        r = stats.rankdata(-mean if higher else mean)
        ranks[b] = r
        best[np.argmin(r)] += 1
    fried = stats.friedmanchisquare(*M) if M.shape[0] > 2 and M.shape[1] > 2 else None
    res = pd.DataFrame({"method": piv.index, "p_best": best / B, "mean_rank": ranks.mean(0),
                        "rank_lo": np.percentile(ranks, 2.5, 0), "rank_hi": np.percentile(ranks, 97.5, 0)})
    res["friedman_p"] = fried.pvalue if fried else np.nan
    return res.sort_values("mean_rank")


def main():
    names = sorted(p.name for p in RAW.iterdir() if p.is_dir())
    cov = pd.DataFrame([section_covariates(n) for n in names])
    cov.to_csv(ROOT / "section_covariates.csv", index=False)
    rows, brk, rob = [], [], []
    for n in names:
        rows += castl_stability(n)
        for f in sorted((RAW / n).glob("*.csv.gz")):
            if f.name.startswith("aug_"):
                continue
            scen, seed = f.name[:-7].rsplit("_s", 1)
            df = pd.read_csv(f)
            rows += run_metrics(df, n, scen, int(seed))
            if scen.startswith("inject"):
                brk += breakdown(df, n, int(seed), scen)
        rob += robustness(n)
    long = pd.DataFrame(rows).merge(cov[["section", "dataset", "platform", "kind", "depth_moran"]], on="section")
    long.to_csv(ROOT / "metrics_long.csv", index=False)
    pd.DataFrame(brk).merge(cov[["section", "dataset", "kind"]], on="section").to_csv(ROOT / "breakdown_inject.csv", index=False)
    rob = pd.DataFrame(rob).merge(cov[["section", "dataset", "kind"]], on="section") if rob else pd.DataFrame()
    rob.to_csv(ROOT / "robustness_thinning.csv", index=False)
    calibration_by_sparsity(names).merge(cov[["section", "dataset", "kind"]], on="section").to_csv(ROOT / "calibration_by_sparsity.csv", index=False)
    rep = pd.DataFrame(replicate_concordance())
    rep.to_csv(ROOT / "replicate_concordance.csv", index=False)

    summ = []
    for scen, metric in [("perm_global", "frac_p05"), ("perm_global", "any_call"), ("perm_global", "false_call_frac"),
                         ("perm_depth", "frac_p05"), ("perm_depth", "any_call"), ("perm_depth", "false_call_frac"),
                         ("perm_depth", "score_depth_rho"),
                         ("inject_global", "AP"), ("inject_global", "recall"), ("inject_global", "FDP"), ("inject_global", "AUROC"),
                         ("inject_depth", "AP"), ("inject_depth", "recall"), ("inject_depth", "FDP"),
                         ("original", "n_calls")]:
        d = long[long.scenario == scen].dropna(subset=[metric])
        for kind in ("all", "sequencing", "imaging"):
            dd = d if kind == "all" else d[d.kind == kind]
            if len(dd) == 0:
                continue
            s = cluster_boot(dd, metric)
            s["scenario"], s["metric"], s["kind"] = scen, metric, kind
            summ.append(s)
    for scen in ("thin50", "thin20"):
        if len(rob):
            for metric in ("spearman", "topk_overlap"):
                d = rob[rob.scenario == scen]
                s = cluster_boot(d, metric)
                s["scenario"], s["metric"], s["kind"] = scen, metric, "all"
                summ.append(s)
    if len(rep):
        for metric in ("spearman", "topk_overlap"):
            s = cluster_boot(rep, metric)
            s["scenario"], s["metric"], s["kind"] = "replicates", metric, "all"
            summ.append(s)
    pd.concat(summ).to_csv(ROOT / "summary.csv", index=False)
    rp = []
    for scen in ("inject_global", "inject_depth"):
        d = long[(long.scenario == scen)].dropna(subset=["AP"])
        r = rank_probability(d, "AP")
        r["scenario"] = scen
        rp.append(r)
    pd.concat(rp).to_csv(ROOT / "rank_probability.csv", index=False)
    print("sections:", len(names), "rows:", len(long))


if __name__ == "__main__":
    main()
