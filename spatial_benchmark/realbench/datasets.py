"""Loaders for public spatial transcriptomics sections mirrored on GitHub.

Each loader returns a Section. Raw sources are fetched by scripts/fetch_public_data.sh
into DATA_ROOT; see docs/real-benchmark.md for provenance (repository, commit, file).
"""
from __future__ import annotations

import gzip
import os
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

DATA_ROOT = Path(os.environ.get("REALBENCH_DATA", Path.home() / "ext"))
CACHE = Path(os.environ.get("REALBENCH_CACHE", Path.home() / "realbench_cache"))


@dataclass
class Section:
    name: str
    dataset: str          # replicate group (sections of the same tissue/study)
    platform: str         # ST, Visium, Slide-seq, MERFISH, seqFISH, seqFISH+, osmFISH
    kind: str             # "sequencing" or "imaging"
    counts: np.ndarray    # spots x genes, integer counts
    coords: np.ndarray    # spots x 2
    genes: np.ndarray
    labels: np.ndarray | None = None   # annotated region or cell type, if published
    neg_control: np.ndarray | None = None  # boolean per gene: blank / negative probes
    meta: dict = field(default_factory=dict)

    @property
    def n(self):
        return self.counts.shape[0]


def _dgc(ns):
    i, p, x = np.asarray(ns.i), np.asarray(ns.p), np.asarray(ns.x)
    dim = [int(d) for d in ns.Dim]
    m = sp.csc_matrix((x, i, p), shape=dim)
    rows, cols = ns.Dimnames
    return m, np.asarray(rows, dtype=str), np.asarray(cols, dtype=str)


def _rda(name):
    import rdata
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parsed = rdata.parser.parse_file(DATA_ROOT / "JEFworks-Lab_MERINGUE" / "data" / f"{name}.rda")
        return rdata.conversion.convert(parsed)[name]


def _recover_integer_counts(values):
    """MERFISH tables from Moffitt et al. are counts scaled by a per-cell factor.

    Divide each cell by its smallest non-zero value and round; report the
    worst rounding error so the recovery can be checked.
    """
    v = np.asarray(values, float)
    out = np.zeros_like(v)
    err = 0.0
    for i in range(v.shape[0]):
        nz = v[i][v[i] > 0]
        if nz.size == 0:
            continue
        unit = nz.min()
        q = v[i] / unit
        err = max(err, float(np.abs(q - np.round(q)).max()))
        out[i] = np.round(q)
    return out.astype(np.int32), err


D = lambda *p: DATA_ROOT.joinpath(*p)
GIOTTO = ("drieslab_spatial-datasets", "data")


def mob(rep):
    if rep == 11:
        import rdata
        m = _rda("mOB")
        cnt = m["counts"]
        genes = np.asarray(cnt.coords[cnt.dims[0]].values, str)
        spots = np.asarray(cnt.coords[cnt.dims[1]].values, str)
        X = np.asarray(cnt.values, float).T
        pos = m["pos"].loc[spots].to_numpy(float)
        # layer annotation names are kept as an R attribute that rdata drops; read them directly
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            raw = rdata.parser.parse_file(DATA_ROOT / "JEFworks-Lab_MERINGUE" / "data" / "mOB.rda").object.value[0]
            names = rdata.conversion.convert(raw.value[3].attributes)["names"]
        annot = pd.Series(np.asarray(m["annot"].astype(str)), index=np.asarray(names, str))
        lab = annot.reindex(spots).fillna("unannotated").to_numpy(str)
        return Section("ST_MOB_rep11", "ST_MOB", "ST", "sequencing", X.astype(np.int32), pos, genes, lab)
    expr = pd.read_csv(D(*GIOTTO, "2016_ST_olfactory_bulb", "count_matrix", f"Rep{rep}_MOB_0_expr.txt"), sep="\t", index_col=0)
    loc = pd.read_csv(D(*GIOTTO, "2016_ST_olfactory_bulb", "cell_locations", f"Rep{rep}_MOB_0_location.txt"), sep="\t", index_col=0)
    loc = loc.loc[expr.columns]
    return Section(f"ST_MOB_rep{rep}", "ST_MOB", "ST", "sequencing", expr.T.to_numpy(np.int32), loc[["x", "y"]].to_numpy(float), expr.index.to_numpy(str))


def bcl(slice_id):
    b = _rda("BCL")
    m, genes, spots = _dgc(b["counts"])
    pos = b["pos"].loc[spots]
    keep = (pos["slice"].to_numpy() == slice_id)
    X = m.T.tocsr()[keep].toarray()
    return Section(f"ST_BCL_layer{slice_id}", "ST_BCL", "ST", "sequencing", X.astype(np.int32), pos.loc[keep, ["x", "y"]].to_numpy(float), genes)


def scc(rep):
    expr = pd.read_csv(D(*GIOTTO, "2020_ST_SCC", "count_matrix", f"P2_{rep}_expression.csv"), index_col=0)
    loc = pd.read_csv(D(*GIOTTO, "2020_ST_SCC", "cell_locations", f"P2_{rep}_spatial_locs.csv")).set_index("cell_ID").loc[expr.columns]
    return Section(f"ST_SCC_P2_{rep}", "ST_SCC", "ST", "sequencing", expr.T.to_numpy(np.int32), loc[["pixel_x", "pixel_y"]].to_numpy(float), expr.index.to_numpy(str))


def her2st(sec):
    base = D("almaan_her2st", "data")
    with gzip.open(base / "ST-cnts" / f"{sec}.tsv.gz", "rt") as fh:
        cnt = pd.read_csv(fh, sep="\t", index_col=0)
    sel = pd.read_csv(base / "ST-spotfiles" / f"{sec}_selection.tsv", sep="\t")
    sel = sel[sel["selected"] == 1]
    sel.index = sel["x"].astype(int).astype(str) + "x" + sel["y"].astype(int).astype(str)
    common = cnt.index.intersection(sel.index)
    cnt, sel = cnt.loc[common], sel.loc[common]
    return Section(f"ST_HER2_{sec}", f"ST_HER2_patient{sec[0]}", "ST", "sequencing", cnt.to_numpy(np.int32), sel[["new_x", "new_y"]].to_numpy(float), cnt.columns.to_numpy(str))


def visium_coronal():
    v = _rda("mouseCoronal")
    m, genes, spots = _dgc(v["filteredGenes"])
    pos = v["tissueSpotRotation"].loc[spots].to_numpy(float)
    return Section("Visium_mouse_coronal", "Visium_mouse_coronal", "Visium", "sequencing", m.T.toarray().astype(np.int32), pos, genes)


def slideseq_purkinje():
    v = _rda("purkinje")
    m, genes, spots = _dgc(v["counts"])
    pos = v["pos"].loc[spots].to_numpy(float)
    return Section("SlideSeq_cerebellum_purkinje", "SlideSeq_cerebellum", "Slide-seq", "sequencing", m.T.toarray().astype(np.int32), pos, genes)


def osmfish():
    expr = pd.read_csv(D(*GIOTTO, "2018_osmFISH_SScortex", "count_matrix", "osmFISH_prep_expression.txt"), sep="\t", index_col=0)
    loc = pd.read_csv(D(*GIOTTO, "2018_osmFISH_SScortex", "cell_locations", "osmFISH_prep_cell_coordinates.txt"), sep="\t", index_col=0).loc[expr.columns]
    meta = pd.read_csv(D(*GIOTTO, "2018_osmFISH_SScortex", "raw_data", "osmFISH_prep_cell_metadata.txt"), sep="\t", index_col=0).reindex(expr.columns)
    return Section("osmFISH_SScortex", "osmFISH_SScortex", "osmFISH", "imaging", expr.T.to_numpy(np.int32), loc[["X", "Y"]].to_numpy(float), expr.index.to_numpy(str), meta["ClusterName"].astype(str).to_numpy())


def seqfishplus(tissue, fov):
    """seqFISH+ (Eng et al. 2019). Coordinates are local to each field of view, so each FOV is a section."""
    sub, stem = ("2019_seqfish_plus_SScortex", "cortex_svz") if tissue == "cortex" else ("2019_seqfish_plus_olfactory_bulb", "OB")
    expr = pd.read_csv(D(*GIOTTO, sub, "count_matrix", f"{stem}_expression.txt"), sep=r"\s+", index_col=0)
    loc = pd.read_csv(D(*GIOTTO, sub, "cell_locations", f"{stem}_centroids_coord.txt"), sep="\t")
    ann = pd.read_csv(D(*GIOTTO, sub, "cell_locations", f"{stem}_centroids_annot.txt"), sep="\t")
    assert len(loc) == len(ann) == expr.shape[1]   # rows are in expression-column order
    keep = ann["FOV"].to_numpy() == fov
    lab = ann.loc[keep, "cell_types"].astype(str).to_numpy() if "cell_types" in ann else None
    X = np.round(expr.to_numpy(float).T[keep]).astype(np.int32)
    return Section(f"seqFISHplus_{tissue}_fov{fov}", f"seqFISHplus_{tissue}", "seqFISH+", "imaging", X, loc.loc[keep, ["X", "Y"]].to_numpy(float), expr.index.to_numpy(str), lab)


def seqfish_field43():
    base = D("xzhoulab_SPARK-Analysis", "processed_data")
    cnt = pd.read_csv(base / "seqFISH_field43_countdata.csv", index_col=0)
    info = pd.read_csv(base / "seqFISH_field43_info.csv", index_col=0).loc[cnt.index]
    genes = np.array([g.strip("'") for g in cnt.columns])
    return Section("seqFISH_hippocampus_field43", "seqFISH_hippocampus", "seqFISH", "imaging", cnt.to_numpy(np.int32), info[["x", "y"]].to_numpy(float), genes)


# MERFISH tables reachable here (Moffitt et al. via SPARK-Analysis and Giotto) are
# volume-normalised values, not counts: within-cell ratios are not integers, so the
# counts cannot be recovered. They are excluded from the registry (see docs).
def merfish_bregma011():
    base = D("xzhoulab_SPARK-Analysis", "processed_data")
    cnt = pd.read_csv(base / "MERFISH_Animal18_Bregma0.11_countdata.csv", index_col=0)
    info = pd.read_csv(base / "MERFISH_Animal18_Bregma0.11_info.csv", index_col=0).loc[cnt.index]
    X, err = _recover_integer_counts(cnt.to_numpy())
    genes = cnt.columns.to_numpy(str)
    return Section("MERFISH_hypothalamus_A18_B0.11", "MERFISH_hypothalamus", "MERFISH", "imaging", X, info[["x", "y"]].to_numpy(float), genes,
                   info["Cell_class"].astype(str).to_numpy(), np.char.startswith(genes.astype(str), "Blank"), meta={"rounding_error": err})


def merfish_slice(z):
    sub = "2018_merFISH_science_hypo_preoptic"
    loc = pd.read_csv(D(*GIOTTO, sub, "cell_locations", "merFISH_3D_data_cell_locations.txt"), sep="\t")
    meta = pd.read_csv(D(*GIOTTO, sub, "cell_locations", "merFISH_3D_metadata.txt"), sep="\t")
    keep = np.where(loc["z"].to_numpy() == z)[0]
    expr = pd.read_csv(D(*GIOTTO, sub, "count_matrix", "merFISH_3D_data_expression.txt.gz"), sep="\t", index_col=0)
    vals = expr.iloc[:, keep].T.to_numpy(float)
    X, err = _recover_integer_counts(vals)
    genes = expr.index.to_numpy(str)
    return Section(f"MERFISH_hypothalamus_z{z}", "MERFISH_hypothalamus", "MERFISH", "imaging", X, loc.iloc[keep][["x", "y"]].to_numpy(float), genes,
                   meta.iloc[keep]["orig_cell_types"].astype(str).to_numpy(), np.char.startswith(genes.astype(str), "Blank"), meta={"rounding_error": err})


HER2_PRIMARY = ["A1", "B1", "C1", "D1", "E1", "F1", "G1", "H1"]
HER2_REPLICATE = ["A2", "B2", "C2", "D2", "E2", "F2", "G2", "H2"]


PRIMARY = ["ST_MOB_rep11", "ST_BCL_layer2", "ST_SCC_P2_1"] + [f"ST_HER2_{s}" for s in HER2_PRIMARY] + [
    "Visium_mouse_coronal", "SlideSeq_cerebellum_purkinje", "osmFISH_SScortex",
    "seqFISHplus_cortex_fov5", "seqFISHplus_ob_fov4", "seqFISH_hippocampus_field43"]
# replicate pairs (same tissue or patient, different section) for reproducibility
REPLICATES = [("ST_MOB_rep11", "ST_MOB_rep12"), ("ST_BCL_layer1", "ST_BCL_layer2"), ("ST_BCL_layer3", "ST_BCL_layer4"),
              ("ST_SCC_P2_1", "ST_SCC_P2_2"), ("ST_SCC_P2_1", "ST_SCC_P2_3"), ("ST_SCC_P2_2", "ST_SCC_P2_3")] + [
              (f"ST_HER2_{a}", f"ST_HER2_{b}") for a, b in zip(HER2_PRIMARY, HER2_REPLICATE)]


def registry():
    """name -> loader. Primary sections feed the null/injection experiments."""
    r = {
        "ST_MOB_rep11": lambda: mob(11), "ST_MOB_rep12": lambda: mob(12),
        **{f"ST_BCL_layer{i}": (lambda i=i: bcl(float(i))) for i in range(1, 5)},
        **{f"ST_SCC_P2_{i}": (lambda i=i: scc(i)) for i in range(1, 4)},
        **{f"ST_HER2_{s}": (lambda s=s: her2st(s)) for s in HER2_PRIMARY + HER2_REPLICATE},
        "Visium_mouse_coronal": visium_coronal,
        "SlideSeq_cerebellum_purkinje": slideseq_purkinje,
        "osmFISH_SScortex": osmfish,
        "seqFISHplus_cortex_fov5": lambda: seqfishplus("cortex", 5),
        "seqFISHplus_cortex_fov0": lambda: seqfishplus("cortex", 0),
        "seqFISHplus_ob_fov4": lambda: seqfishplus("ob", 4),
        "seqFISHplus_ob_fov1": lambda: seqfishplus("ob", 1),
        "seqFISH_hippocampus_field43": seqfish_field43,
    }
    return r


def prepare(sec: Section, min_frac=0.05, max_genes=1000, max_spots=5000, seed=0):
    """Drop empty spots, keep genes detected in >= min_frac of spots (top max_genes by mean).

    Negative-control probes are always kept when present. Large sections are cropped
    to a contiguous window (not subsampled) so neighbourhoods stay intact.
    """
    X, C = sec.counts, sec.coords
    keep = X.sum(1) > 0
    X, C = X[keep], C[keep]
    lab = sec.labels[keep] if sec.labels is not None else None
    if X.shape[0] > max_spots:
        centre = np.median(C, 0)
        d = np.max(np.abs(C - centre) / (C.std(0) + 1e-9), 1)
        idx = np.argsort(d)[:max_spots]
        X, C = X[idx], C[idx]
        lab = lab[idx] if lab is not None else None
    det = (X > 0).mean(0)
    ok = det >= min_frac
    neg = sec.neg_control if sec.neg_control is not None else np.zeros(X.shape[1], bool)
    order = np.argsort(-X.mean(0))
    chosen = [g for g in order if ok[g] and not neg[g]][:max_genes]
    chosen = np.array(sorted(set(chosen) | set(np.where(neg & (X.sum(0) > 0))[0])))
    out = Section(sec.name, sec.dataset, sec.platform, sec.kind, X[:, chosen].astype(np.int32), C.astype(float),
                  sec.genes[chosen], lab, neg[chosen], dict(sec.meta))
    out.meta.update(n_spots_raw=int(sec.counts.shape[0]), n_genes_raw=int(sec.counts.shape[1]))
    return out


def load(name, **kw):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{name}.npz"
    if f.exists():
        z = np.load(f, allow_pickle=True)
        return Section(**{k: (z[k].item() if z[k].dtype == object and z[k].shape == () else z[k]) for k in z.files})
    sec = prepare(registry()[name](), **kw)
    np.savez_compressed(f, **{k: (np.array(v, dtype=object) if not isinstance(v, np.ndarray) else v) for k, v in sec.__dict__.items()})
    return sec
