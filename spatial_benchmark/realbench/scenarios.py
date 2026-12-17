"""Controls built from measured counts (no parametric simulator).

perm_global   permute whole spot profiles over locations: every gene is null, depth loses its map
perm_depth    permute spot profiles only within depth deciles: every gene is null for relative
              expression, but the depth map (and genes that track depth) keep their spatial pattern
inject_*      on a permuted background, re-order a gene's own observed values along a real
              template (annotated region, smoothed principal component of the section, or a focal
              patch). The gene keeps its exact marginal distribution; only its placement changes.
thin*         binomial thinning of the real counts (lower depth, same tissue)
"""
from __future__ import annotations

import zlib

import numpy as np

from .methods import knn_graph, lognorm


def perm_global(counts, rng):
    return counts[rng.permutation(len(counts))]


def perm_depth(counts, rng, bins=10):
    depth = counts.sum(1)
    edges = np.quantile(depth, np.linspace(0, 1, bins + 1)[1:-1])
    group = np.searchsorted(edges, depth, side="right")
    idx = np.arange(len(counts))
    for g in np.unique(group):
        members = np.where(group == g)[0]
        idx[members] = rng.permutation(members)
    return counts[idx]


def templates(counts, coords, labels, rng, n_pc=5):
    """Real spatial templates from the original section (standardised vectors)."""
    out = []
    W = knn_graph(coords, 6)
    x = lognorm(counts)
    x = x - x.mean(0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    for j in range(min(n_pc, u.shape[1])):
        t = u[:, j] * s[j]
        for _ in range(3):
            t = W @ t
        out.append(("smooth", f"PC{j+1}", t))
    if labels is not None and np.ndim(labels) == 1 and len(labels) == len(counts):
        vals, cnt = np.unique(labels, return_counts=True)
        for v, c in zip(vals, cnt):
            if 0.05 <= c / len(labels) <= 0.6 and v not in ("unannotated", "nan"):
                out.append(("region", str(v), (labels == v).astype(float)))
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=max(5, int(0.05 * len(coords)))).fit(coords)
    for j in range(5):
        centre = rng.integers(len(coords))
        patch = nn.kneighbors(coords[[centre]], return_distance=False)[0]
        t = np.zeros(len(coords))
        t[patch] = 1
        out.append(("focal", f"patch{j+1}", t))
    return [(kind, name, (t - t.mean()) / (t.std() + 1e-12)) for kind, name, t in out]


def inject(original, background, coords, labels, rng, frac=0.1, strengths=(0.5, 0.7, 0.9), depth_bins=10):
    """Re-order selected genes of `background` along real templates; return counts and truth table.

    Values are re-ordered within depth deciles: a spot only receives a value observed at a spot of
    similar depth. This keeps each positive gene's exact marginal and its natural coupling to
    sequencing depth (re-ordering across all spots would decouple positives from depth and make
    them detectable by depth normalisation alone, even by a non-spatial variance ranking).
    """
    n, G = background.shape
    depth = background.sum(1)
    nb = max(1, min(depth_bins, n // 15))
    edges = np.quantile(depth, np.linspace(0, 1, nb + 1)[1:-1])
    groups = [np.where(np.searchsorted(edges, depth, side="right") == b)[0] for b in range(nb)]
    n_pos = int(min(max(10, round(frac * G)), G // 3))
    pos = rng.choice(G, n_pos, replace=False)
    temps = templates(original, coords, labels, rng)
    kinds = sorted({k for k, _, _ in temps})
    out = background.copy()
    truth = np.zeros(G, bool)
    kind_col = np.array([""] * G, dtype=object)
    strength_col = np.zeros(G)
    for g in pos:
        kind = kinds[rng.integers(len(kinds))]
        choices = [t for t in temps if t[0] == kind]
        _, name, t = choices[rng.integers(len(choices))]
        w = strengths[rng.integers(len(strengths))]
        sign = rng.choice([-1.0, 1.0]) if kind != "smooth" else 1.0
        s = w * sign * t + np.sqrt(1 - w ** 2) * rng.standard_normal(n)
        col = background[:, g].copy()
        for members in groups:
            if len(members) > 1:
                col[members[np.argsort(s[members], kind="stable")]] = np.sort(background[members, g])
        out[:, g] = col
        truth[g], kind_col[g], strength_col[g] = True, f"{kind}:{name}", w
    return out, truth, kind_col, strength_col


def thin(counts, frac, rng):
    return rng.binomial(counts, frac).astype(counts.dtype)


def castl_augment(counts, rng):
    """Castl's artificial negative genes: entries of the whole matrix shuffled and appended."""
    art = rng.permutation(counts.ravel()).reshape(counts.shape)
    return np.hstack([counts, art])


def build(sec, scenario, seed):
    """Return counts, truth (or None), extra columns for one scenario."""
    rng = np.random.default_rng(seed * 7919 + zlib.crc32(sec.name.encode()) % 10007)
    X = sec.counts
    extra = {}
    if scenario == "original":
        return X, None, extra
    if scenario == "perm_global":
        return perm_global(X, rng), np.zeros(X.shape[1], bool), extra
    if scenario == "perm_depth":
        return perm_depth(X, rng), np.zeros(X.shape[1], bool), extra
    if scenario in ("inject_global", "inject_depth"):
        bg = perm_global(X, rng) if scenario == "inject_global" else perm_depth(X, rng)
        Y, truth, kind, strength = inject(X, bg, sec.coords, sec.labels, rng)
        extra = {"pattern": kind, "strength": strength}
        return Y, truth, extra
    if scenario.startswith("thin"):
        return thin(X, int(scenario[4:]) / 100, rng), None, extra
    raise ValueError(scenario)
