#!/usr/bin/env python3
"""
island_rda.py
=============

What structures the island repertoire — host identity, geography, or environment?

Distance-based redundancy analysis (db-RDA; McArdle & Anderson 2001) on Jaccard
distances of island-family presence/absence, plus three-set variance partitioning
(Legendre & Legendre; adjusted R^2 of Peres-Neto et al. 2006) into:

    species (host identity)   |   geography (lat/lon, else location)   |   environment

so you can state how much of the between-genome variation in island content each set
explains, uniquely and jointly. Significance for each fraction is a permutation test of
the pseudo-F from the distance-based hat-matrix decomposition (no normality assumed).

Why db-RDA and adjusted R^2: the response is a dissimilarity (presence/absence), not raw
variables, so the analysis is run on the Gower-centred distance matrix directly
(McArdle-Anderson), and variance fractions use adjusted R^2 because raw R^2 inflates with
the number of predictors and cannot be compared across predictor sets.

Inputs
------
  --family-matrix  family_presence_absence.tsv from cluster_islands.py (family x accession)
  --metadata       accession,species,location[,lat,lon] + any numeric environmental columns
  --env-cols       comma list of environmental columns (default: every numeric metadata
                   column that is not accession/species/location/lat/lon/assembly_N50/
                   completeness/genome_size)

Outputs (--outdir): rda_variance_partition.tsv, rda_tests.tsv, and figures
  cmp_rda_ordination.{png,svg}, cmp_rda_varpart.{png,svg}

Self-test:  python3 island_rda.py --selftest
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

RESERVED = {"accession", "species", "location", "lat", "lon",
            "assembly_n50", "completeness", "genome_size"}
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"], COL["orange"]]


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 300, "savefig.bbox": "tight"})


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


# ---------------------------------------------------------------- core maths
def jaccard(P):
    P = P.astype(bool)
    n = P.shape[0]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            u = (P[i] | P[j]).sum()
            D[i, j] = D[j, i] = (1 - (P[i] & P[j]).sum() / u) if u else 0.0
    return D


def gower(D):
    n = len(D)
    J = np.eye(n) - np.ones((n, n)) / n
    return -0.5 * J @ (D ** 2) @ J


def hat(X):
    """projection onto column space of X (intercept must be included)."""
    return X @ np.linalg.pinv(X.T @ X) @ X.T


def dbrda_r2(G, X):
    """McArdle-Anderson distance-based R^2 = trace(H G H)/trace(G), with H from X."""
    H = hat(X)
    tg = np.trace(G)
    if abs(tg) < 1e-12:
        return 0.0
    return float(np.trace(H @ G @ H) / tg)


def adj_r2(r2, n, m):
    """Ezekiel adjusted R^2; m = number of explanatory columns (excl. intercept)."""
    if n - m - 1 <= 0:
        return float("nan")
    return 1.0 - (1.0 - r2) * (n - 1) / (n - m - 1)


def pseudo_f_perm(G, X, perm, seed=0):
    """pseudo-F for X (with intercept) on G + permutation p-value."""
    n = len(G)
    m = X.shape[1] - 1
    if m < 1 or n - m - 1 <= 0:
        return float("nan"), float("nan"), 0.0
    H = hat(X)
    I = np.eye(n)
    ss_fit = np.trace(H @ G @ H)
    ss_res = np.trace((I - H) @ G @ (I - H))
    F = (ss_fit / m) / (ss_res / (n - m - 1)) if ss_res > 1e-12 else np.inf
    r2 = ss_fit / np.trace(G) if abs(np.trace(G)) > 1e-12 else 0.0
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(perm):
        p = rng.permutation(n)
        Gp = G[np.ix_(p, p)]
        ssf = np.trace(H @ Gp @ H)
        ssr = np.trace((I - H) @ Gp @ (I - H))
        Fp = (ssf / m) / (ssr / (n - m - 1)) if ssr > 1e-12 else np.inf
        if Fp >= F:
            ge += 1
    return F, ge / (perm + 1), r2


def pcoa(D, k=2):
    G = gower(D)
    w, V = np.linalg.eigh(G)
    idx = np.argsort(w)[::-1]
    w, V = w[idx], V[:, idx]
    coords = V[:, :k] * np.sqrt(np.maximum(w[:k], 0))
    tot = np.maximum(w, 0).sum()
    return coords, (np.maximum(w[:k], 0) / tot if tot > 0 else np.zeros(k))


# ---------------------------------------------------------------- design matrices
def dummies(series):
    cats = sorted(pd.unique(series.dropna()))
    if len(cats) <= 1:
        return np.zeros((len(series), 0)), []
    M = np.zeros((len(series), len(cats) - 1))
    for j, c in enumerate(cats[1:]):
        M[:, j] = (series.values == c).astype(float)
    return M, ["%s=%s" % (series.name, c) for c in cats[1:]]


def zscore(M):
    M = np.asarray(M, float)
    if M.size == 0:
        return M
    sd = M.std(0)
    sd[sd == 0] = 1
    return (M - M.mean(0)) / sd


def build_sets(meta, env_cols):
    n = len(meta)
    S, slab = dummies(meta["species"]) if "species" in meta else (np.zeros((n, 0)), [])
    if "lat" in meta and "lon" in meta and meta[["lat", "lon"]].notna().all().all():
        G = zscore(meta[["lat", "lon"]].astype(float).values); glab = ["lat", "lon"]
    elif "location" in meta:
        G, glab = dummies(meta["location"])
    else:
        G, glab = np.zeros((n, 0)), []
    if env_cols:
        E = zscore(meta[env_cols].astype(float).values); elab = list(env_cols)
    else:
        E, elab = np.zeros((n, 0)), []
    return {"species": (S, slab), "geography": (G, glab), "environment": (E, elab)}


def with_intercept(*mats):
    cols = [m for m in mats if m.size]
    n = cols[0].shape[0] if cols else 0
    X = np.hstack([np.ones((n, 1))] + cols) if cols else np.ones((n, 1))
    return X


def adj_for(G_d, sets, names, n):
    mats = [sets[s][0] for s in names if sets[s][0].size]
    m = sum(mm.shape[1] for mm in mats)
    if m == 0:
        return 0.0, 0
    X = with_intercept(*mats)
    return adj_r2(dbrda_r2(G_d, X), n, m), m


def varpart(G_d, sets, n):
    """3-set adjusted-R^2 variance partition. Returns dict of fractions."""
    keys = ["species", "geography", "environment"]
    present = [k for k in keys if sets[k][0].size]
    A = {}
    from itertools import combinations
    for r in range(1, len(present) + 1):
        for combo in combinations(present, r):
            A[frozenset(combo)], _ = adj_for(G_d, sets, list(combo), n)
    full = A.get(frozenset(present), 0.0)
    out = {"total_adjR2": full, "residual": 1 - full}
    for k in present:
        rest = frozenset(c for c in present if c != k)
        out["unique_%s" % k] = full - (A.get(rest, 0.0) if rest else 0.0)
    out["_present"] = present
    out["_A"] = A
    return out


# ---------------------------------------------------------------- run
def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    fam = pd.read_csv(args.family_matrix, sep="\t")
    accs = [c for c in fam.columns if c != "family_id"]
    meta = pd.read_csv(args.metadata, sep="\t")
    if "accession" not in meta.columns:
        meta = meta.rename(columns={meta.columns[0]: "accession"})
    meta.columns = [c.strip() for c in meta.columns]
    meta = meta[meta["accession"].isin(accs)].drop_duplicates("accession")
    accs = [a for a in accs if a in set(meta["accession"])]
    if len(accs) < 4:
        sys.exit("need >=4 genomes with metadata; got %d" % len(accs))
    meta = meta.set_index("accession").loc[accs].reset_index()
    P = fam[accs].astype(float).fillna(0).values.T

    # environmental columns
    if args.env_cols:
        env_cols = [c for c in args.env_cols.split(",") if c in meta.columns]
    else:
        env_cols = [c for c in meta.columns
                    if c.lower() not in RESERVED and pd.api.types.is_numeric_dtype(
                        pd.to_numeric(meta[c], errors="coerce"))
                    and pd.to_numeric(meta[c], errors="coerce").notna().sum() >= len(meta) * 0.8]
        env_cols = [c for c in env_cols if c.lower() not in ("lat", "lon")]
    for c in env_cols:
        meta[c] = pd.to_numeric(meta[c], errors="coerce")
    if env_cols:
        meta[env_cols] = meta[env_cols].fillna(meta[env_cols].mean())

    D = jaccard(P)
    G_d = gower(D)
    n = len(accs)
    sets = build_sets(meta, env_cols)

    # per-set marginal tests
    rows = []
    for name in ("species", "geography", "environment"):
        M, lab = sets[name]
        if not M.size:
            continue
        F, p, r2 = pseudo_f_perm(G_d, with_intercept(M), args.perm)
        rows.append({"predictor_set": name, "n_vars": M.shape[1], "variables": ";".join(lab),
                     "dbRDA_R2": round(r2, 4), "adj_R2": round(adj_r2(r2, n, M.shape[1]), 4),
                     "pseudo_F": round(F, 3) if F == F else "", "p_perm": p})
    # full model
    allM = [sets[k][0] for k in sets if sets[k][0].size]
    if allM:
        F, p, r2 = pseudo_f_perm(G_d, with_intercept(*allM), args.perm)
        rows.append({"predictor_set": "FULL(species+geography+environment)",
                     "n_vars": sum(m.shape[1] for m in allM), "variables": "",
                     "dbRDA_R2": round(r2, 4),
                     "adj_R2": round(adj_r2(r2, n, sum(m.shape[1] for m in allM)), 4),
                     "pseudo_F": round(F, 3) if F == F else "", "p_perm": p})
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "rda_tests.tsv"), sep="\t", index=False)
    print("  stats: rda_tests (%d predictor sets; %d env vars: %s)"
          % (len(rows), len(env_cols), ",".join(env_cols) or "none"))

    total_m = sum(sets[k][0].shape[1] for k in sets)
    computable = (n - total_m - 1) > 0 and total_m > 0
    shared = float("nan")
    if not computable:
        note = ("variance partition not computable: full-model residual df <= 0 "
                "(n=%d genomes, %d predictor columns). Use fewer predictor sets "
                "(e.g. geography OR environment, or location instead of lat/lon) or more genomes." % (n, total_m))
        pd.DataFrame([{"fraction": "NOT_COMPUTABLE", "adj_R2": "", "note": note}]).to_csv(
            os.path.join(args.outdir, "rda_variance_partition.tsv"), sep="\t", index=False)
        sys.stderr.write("  WARN: %s\n" % note)
        print("  (per-set marginal tests in rda_tests.tsv are still valid)")
    else:
        vp = varpart(G_d, sets, n)
        vrows = [{"fraction": "total (species+geography+environment)", "adj_R2": round(vp["total_adjR2"], 4)}]
        for k in vp["_present"]:
            vrows.append({"fraction": "unique_%s" % k, "adj_R2": round(vp["unique_%s" % k], 4)})
        shared = vp["total_adjR2"] - sum(vp["unique_%s" % k] for k in vp["_present"])
        vrows.append({"fraction": "shared/joint", "adj_R2": round(shared, 4)})
        vrows.append({"fraction": "residual (unexplained)", "adj_R2": round(vp["residual"], 4)})
        pd.DataFrame(vrows).to_csv(os.path.join(args.outdir, "rda_variance_partition.tsv"), sep="\t", index=False)
        print("  stats: rda_variance_partition (total adjR2=%.3f)" % vp["total_adjR2"])

    # ----- ordination plot (PCoA, species colour, location shape, env arrows) -----
    coords, expl = pcoa(D, 2)
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    sp = meta["species"].astype(str).values if "species" in meta else np.array(["?"] * n)
    loc = meta["location"].astype(str).values if "location" in meta else np.array(["?"] * n)
    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
    for si, s in enumerate(sorted(set(sp))):
        for li, l in enumerate(sorted(set(loc))):
            m = (sp == s) & (loc == l)
            if m.any():
                ax.scatter(coords[m, 0], coords[m, 1], s=42, color=CYCLE[si % len(CYCLE)],
                           marker=markers[li % len(markers)], edgecolor=COL["dark"],
                           linewidth=0.4, label="%s | %s" % (s, l))
    # envfit-style arrows: correlation of each env var with the 2 PCoA axes
    for j, c in enumerate(env_cols):
        v = zscore(meta[c].values.reshape(-1, 1)).ravel()
        if v.std() == 0:
            continue
        rx = np.corrcoef(v, coords[:, 0])[0, 1]
        ry = np.corrcoef(v, coords[:, 1])[0, 1]
        sc = 0.9 * max(np.abs(coords).max(), 1e-9)
        ax.annotate("", xy=(rx * sc, ry * sc), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color=COL["dark"], lw=1.1))
        ax.text(rx * sc * 1.07, ry * sc * 1.07, c, fontsize=7, color=COL["dark"])
    ax.axhline(0, color=COL["grey"], lw=0.5); ax.axvline(0, color=COL["grey"], lw=0.5)
    ax.set_xlabel("PCoA1 (%.0f%%)" % (100 * expl[0])); ax.set_ylabel("PCoA2 (%.0f%%)" % (100 * expl[1]))
    ax.set_title("Island-content ordination (Jaccard PCoA) with environmental vectors")
    ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")
    save(fig, args.outdir, "cmp_rda_ordination")

    # ----- varpart bar (only when computable) -----
    if computable:
        labels, vals, cols = [], [], []
        for i, k in enumerate(vp["_present"]):
            labels.append("%s\n(unique)" % k); vals.append(max(vp["unique_%s" % k], 0)); cols.append(CYCLE[i])
        labels += ["shared", "residual"]; vals += [max(shared, 0), max(vp["residual"], 0)]
        cols += [COL["grey"], "#DDDDDD"]
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        ax.bar(range(len(vals)), vals, color=cols, edgecolor=COL["dark"], linewidth=0.5)
        ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("adjusted R$^2$ (fraction of island-content variance)")
        ax.set_title("Variance partitioning of island-family content")
        for i, v in enumerate(vals):
            ax.text(i, v + 0.005, "%.2f" % v, ha="center", fontsize=8)
        save(fig, args.outdir, "cmp_rda_varpart")
    print("done. -> %s" % args.outdir)
    return 0


def selftest():
    rng = np.random.default_rng(0)
    # 12 genomes, families correlated with species
    n, nf = 12, 8
    sp = np.array(["A"] * 6 + ["B"] * 6)
    P = np.zeros((n, nf))
    for i in range(n):
        base = 0.8 if sp[i] == "A" else 0.2
        P[i] = (rng.random(nf) < np.where(np.arange(nf) < 4, base, 1 - base)).astype(float)
    D = jaccard(P)
    G = gower(D)
    X = with_intercept(dummies(pd.Series(sp, name="species"))[0])
    F, p, r2 = pseudo_f_perm(G, X, 199)
    assert 0 <= r2 <= 1 and 0 < p <= 1, (r2, p)
    a = adj_r2(0.5, 12, 1)
    assert a < 0.5, a
    # varpart returns sensible structure
    meta = pd.DataFrame({"species": sp, "location": (["L1", "L2", "L3"] * 4),
                         "lat": rng.random(n), "lon": rng.random(n), "temp": rng.random(n)})
    sets = build_sets(meta, ["temp"])
    vp = varpart(G, sets, n)
    assert "unique_species" in vp and "total_adjR2" in vp, vp
    print("SELFTEST PASS (species R2=%.3f p=%.3g; total adjR2=%.3f)" % (r2, p, vp["total_adjR2"]))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family-matrix")
    ap.add_argument("--metadata")
    ap.add_argument("--outdir", default="results/compare/rda")
    ap.add_argument("--env-cols", default="")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.family_matrix or not args.metadata:
        ap.error("--family-matrix and --metadata required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
