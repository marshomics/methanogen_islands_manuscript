#!/usr/bin/env python3
"""
island_rda.py
=============

How much of the between-genome variation in island-family content is explained by each predictor set
(grouping factors such as host species and sampling location, optional environmental covariates, optional
coordinates), uniquely and jointly?

Method: distance-based redundancy analysis (db-RDA; McArdle & Anderson 2001, Ecology 82:290,
doi:10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2) on the Gower-centred matrix of distances between genomes,
with variance partitioning by adjusted R^2 (Ezekiel; Peres-Neto et al. 2006, Ecology 87:2614,
doi:10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2).

Predictor sets
  * one set per --group-cols column (default species,location), coded as dummies;
  * environment: only the columns named by --env-cols (no default; without it the environment fraction is not
    fitted, L07); values are z-scored; every fraction is labelled with the variables it uses;
  * coordinates: only with --coord-cols (e.g. lat,lon).
Genomes with a missing value in any variable used are excluded and counted (no imputation, CS-22); genomes
without island families are excluded and counted (the distance between empty sets is undefined, CS-04);
groups with fewer than 3 genomes are dropped and reported.

Distance: sqrt(Jaccard) by default (--distance sqrt-jaccard), which is Euclidean, so the Gower matrix has no
negative eigenvalues and the fractions are proper variance shares; --distance jaccard is available and its
negative-eigenvalue mass is reported (CS-21).

Tests (rda_tests.tsv; pseudo-F, 999 permutations by default), CS-20:
  marginal     each set alone, objects permuted (confounded with the other sets: not a unique effect);
  conditional  each set given all other sets (the unique fraction): partial db-RDA, permuting residuals of
               the conditioning model, as vegan::anova(dbrda(D ~ X + Condition(W)), model = "reduced");
               F and adjusted R^2 equal vegan 2.7.5 in tests/stats/test_stats_rda.py
               (test_partial_dbrda_matches_vegan, test_varpart_matches_vegan; reference values from
               tests/stats/r/make_rda_reference.R);
  full         all sets together, objects permuted.
q_BH: Benjamini-Hochberg over all tests of the table.

Outputs (--outdir): rda_variance_partition.tsv, rda_tests.tsv, rda_genomes.tsv (genomes used/excluded and why),
metadata_join_report.tsv, figures cmp_rda_ordination.{png,svg} and cmp_rda_varpart.{png,svg} (negative adjusted
fractions are drawn below zero, not clipped).

Self-test:  python3 island_rda.py --selftest
"""

import argparse
import itertools
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import stats  # noqa: E402
from mi_common import status as mstatus  # noqa: E402
import cluster_islands as ci  # noqa: E402
import compare_groups as cg  # noqa: E402

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"], COL["orange"]]
OUTPUTS = ("rda_variance_partition.tsv", "rda_tests.tsv", "rda_genomes.tsv", "metadata_join_report.tsv")
FIGS = ("cmp_rda_ordination", "cmp_rda_varpart")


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
def gower(D):
    n = len(D)
    J = np.eye(n) - np.ones((n, n)) / n
    return -0.5 * J @ (np.asarray(D, float) ** 2) @ J


def hat(X):
    """Orthogonal projector onto the column space of X and its rank (SVD; rank-deficient X allowed)."""
    U, s, _ = np.linalg.svd(np.asarray(X, float), full_matrices=False)
    r = int((s > s[0] * 1e-10).sum()) if len(s) and s[0] > 0 else 0
    U = U[:, :r]
    return U @ U.T, r


def dbrda_r2(G, X):
    """McArdle-Anderson distance-based R^2 = trace(H G H) / trace(G); X includes the intercept."""
    H, _ = hat(X)
    tg = np.trace(G)
    return float(np.trace(H @ G @ H) / tg) if abs(tg) > 1e-12 else 0.0


def adj_r2(r2, n, m):
    """Ezekiel adjusted R^2; m = model rank without the intercept."""
    if n - m - 1 <= 0:
        return float("nan")
    return 1.0 - (1.0 - r2) * (n - 1) / (n - m - 1)


def pseudo_f_test(G, X, W=None, permutations=999, seed=0):
    """db-RDA pseudo-F of X given W (W None: intercept only) with a permutation p-value.

    W given: residuals of the conditioning model are permuted (G_W = (I-H_W) G (I-H_W), rows/columns permuted
    together), the reduced-model permutation of vegan::anova.cca. W None: objects are permuted.
    Returns dict(F, p, df, df_resid, ss, r2_partial).
    """
    n = len(G)
    one = np.ones((n, 1))
    Wf = one if W is None else np.hstack([one, W])
    Hw, rw = hat(Wf)
    Hf, rf = hat(np.hstack([Wf, X]))
    df, dfr = rf - rw, n - rf
    if df <= 0 or dfr <= 0:
        return {"F": math.nan, "p": math.nan, "df": df, "df_resid": dfr, "ss": math.nan, "r2_partial": math.nan}
    I = np.eye(n)
    Gw = (I - Hw) @ G @ (I - Hw)
    Q = Hf - Hw
    R = I - Hf

    def F_of(M):
        ssx = float(np.sum(Q * M))
        ssr = float(np.sum(R * M))
        return (ssx / df) / (ssr / dfr) if ssr > 1e-12 else math.inf, ssx

    Fobs, ssx = F_of(Gw)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(permutations):
        pi = rng.permutation(n)
        if F_of(Gw[np.ix_(pi, pi)])[0] >= Fobs - 1e-12:
            ge += 1
    return {"F": Fobs, "p": (ge + 1) / (permutations + 1), "df": df, "df_resid": dfr, "ss": ssx,
            "r2_partial": ssx / float(np.trace(G)) if abs(np.trace(G)) > 1e-12 else math.nan}


def dummies(series):
    cats = sorted(pd.unique(series.astype(str)))
    if len(cats) <= 1:
        return np.zeros((len(series), 0)), []
    M = np.column_stack([(series.astype(str).values == c).astype(float) for c in cats[1:]])
    return M, ["%s=%s" % (series.name, c) for c in cats[1:]]


def zscore(M):
    M = np.asarray(M, float)
    if M.size == 0:
        return M
    sd = M.std(0)
    sd[sd == 0] = 1
    return (M - M.mean(0)) / sd


def varpart(G, sets, n):
    """Adjusted-R^2 partition for k sets: total, unique per set (total minus the model without it), shared."""
    names = [k for k in sets if sets[k][0].size]
    A = {}
    for r in range(1, len(names) + 1):
        for combo in itertools.combinations(names, r):
            mats = [sets[s][0] for s in combo]
            X = np.hstack([np.ones((n, 1))] + mats)
            _, rank = hat(X)
            A[frozenset(combo)] = (adj_r2(dbrda_r2(G, X), n, rank - 1), rank - 1)
    total = A[frozenset(names)][0]
    out = {"total": total, "unique": {}, "marginal": {}}
    for k in names:
        rest = frozenset(x for x in names if x != k)
        out["unique"][k] = total - (A[rest][0] if rest else 0.0)
        out["marginal"][k] = A[frozenset([k])][0]
    out["shared"] = total - sum(out["unique"].values())
    out["residual"] = 1.0 - total
    out["names"] = names
    return out


def varpart_bar_values(vp):
    """(labels, values, colours) of the variance-partition bar: values exactly as estimated, negative adjusted
    fractions included (never clipped to 0), so the bars sum to 1 like the table (CS-21)."""
    labels, vals, cols = [], [], []
    for i, k in enumerate(vp["names"]):
        labels.append("%s\n(unique)" % k); vals.append(vp["unique"][k]); cols.append(CYCLE[i % len(CYCLE)])
    if len(vp["names"]) >= 2:
        labels.append("shared"); vals.append(vp["shared"]); cols.append(COL["grey"])
    labels.append("residual"); vals.append(vp["residual"]); cols.append("#DDDDDD")
    return labels, vals, cols


def neg_eig_fraction(G):
    w = np.linalg.eigvalsh(G)
    tot = np.abs(w).sum()
    return float(-w[w < 0].sum() / tot) if tot > 0 else 0.0


# ---------------------------------------------------------------- run
def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    for f in OUTPUTS:
        p = os.path.join(args.outdir, f)
        if os.path.exists(p):
            os.remove(p)
    for f in FIGS:
        for ext in (".png", ".svg"):
            p = os.path.join(args.outdir, f + ext)
            if os.path.exists(p):
                os.remove(p)
    group_cols = cg.parse_group_cols(args.group_cols)
    env_cols = [c.strip() for c in args.env_cols.split(",") if c.strip()] if args.env_cols else []
    coord_cols = [c.strip() for c in args.coord_cols.split(",") if c.strip()] if args.coord_cols else []
    if not env_cols:
        print("NOTE: no --env-cols: the environment fraction is not fitted (L07)", file=sys.stderr)
    P_raw = ci.read_family_matrix(args.family_matrix)
    rep = os.path.join(args.outdir, "metadata_join_report.tsv")
    if args.genome_table:
        design, gt, _info = cg.load_design(args.genome_table, args.metadata, group_cols,
                                           args.allow_missing_metadata, rep)
    else:
        print("WARNING: no --genome-table: the analysed universe is taken from the family matrix (genomes without "
              "islands are unknown here)", file=sys.stderr)
        gt = pd.DataFrame({"accession": list(P_raw.index), "status": "ok",
                           "n_islands": P_raw.sum(axis=1).astype(int).values})
        tmp = os.path.join(args.outdir, ".genome_table_from_matrix.tsv")
        mio.write_tsv_atomic(gt, tmp)
        try:
            design, gt, _info = cg.load_design(tmp, args.metadata, group_cols, args.allow_missing_metadata, rep)
        finally:
            os.remove(tmp)
    for c in env_cols + coord_cols:
        if c not in design.columns:
            raise cg.UsageError(f"--env-cols/--coord-cols column {c!r} is not in the metadata "
                                f"({sorted(set(design.columns) - set(cg.GT_COLS))})")
        if c in group_cols:
            raise cg.UsageError(f"{c!r} is both a grouping column and a covariate")
    P, finfo = ci.family_matrix_for(P_raw, gt, list(design["accession"]))
    rich = P.sum(axis=1)
    gen = design[["accession"] + group_cols + env_cols + coord_cols].copy()
    gen["n_families"] = gen["accession"].map(rich).astype(int)
    reason = pd.Series("", index=gen.index)
    reason[gen["n_families"] == 0] = "no island family"
    for c in env_cols + coord_cols:
        v = pd.to_numeric(gen[c], errors="coerce")
        bad = v.isna() & (reason == "")
        reason[bad] = f"missing or non-numeric {c}"
        gen[c] = v
    for c in group_cols:
        bad = (gen[c].astype(str).str.strip() == "") & (reason == "")
        reason[bad] = f"missing {c}"
    use = gen[reason == ""].copy()
    use, small = cg.drop_small_levels(use, group_cols)
    for s in small:
        col, lv = s.split("=", 1)
        lv = lv.rsplit(" (n=", 1)[0]
        m = (gen[col].astype(str) == lv) & (reason == "")
        reason[m] = f"group {s} has fewer than {cg.MIN_GROUP_N} genomes"
    gen["used"] = np.where(reason == "", "yes", "no")
    gen["reason_excluded"] = reason
    mio.write_tsv_atomic(gen, os.path.join(args.outdir, "rda_genomes.tsv"))
    excl = gen[gen["used"] == "no"]["reason_excluded"].str.replace(r"missing or non-numeric .*", "missing covariate",
                                                                   regex=True).value_counts().to_dict()
    print(f"  genomes: {int((gen['used'] == 'yes').sum())} used of {len(gen)}; excluded: {excl}", file=sys.stderr)
    n = len(use)
    if n < 6:
        raise mstatus.NotApplicable(f"only {n} genome(s) usable for db-RDA (need >= 6)")
    X = P.loc[use["accession"]].values
    Dj = stats.jaccard(X)
    D = np.sqrt(Dj) if args.distance == "sqrt-jaccard" else Dj
    G = gower(D)
    neg = neg_eig_fraction(G)
    neg_j = neg_eig_fraction(gower(Dj))
    sets = {}
    for c in group_cols:
        M, lab = dummies(use[c].reset_index(drop=True).rename(c))
        if M.size:
            sets[c] = (M, lab)
    if env_cols:
        sets["environment"] = (zscore(use[env_cols].values.astype(float)), list(env_cols))
    if coord_cols:
        sets["coordinates"] = (zscore(use[coord_cols].values.astype(float)), list(coord_cols))
    names = list(sets)
    if not names:
        raise mstatus.NotApplicable("no predictor set varies among the usable genomes")
    total_m = sum(sets[k][0].shape[1] for k in names)
    rows = []
    label = {k: "%s (%s)" % (k, ";".join(sets[k][1])) for k in names}
    for k in names:
        r = pseudo_f_test(G, sets[k][0], None, args.perm, args.seed)
        rows.append({"test_type": "marginal", "predictor_set": k, "variables": ";".join(sets[k][1]),
                     "conditioned_on": "", "df": r["df"], "df_resid": r["df_resid"], "pseudo_F": r["F"],
                     "p_perm": r["p"], "R2": r["r2_partial"],
                     "adj_R2": adj_r2(r["r2_partial"], n, r["df"]),
                     "permutation": "objects", "note": "not conditional: confounded with the other sets"})
    if len(names) >= 2:
        for k in names:
            W = np.hstack([sets[o][0] for o in names if o != k])
            r = pseudo_f_test(G, sets[k][0], W, args.perm, args.seed)
            rows.append({"test_type": "conditional", "predictor_set": k, "variables": ";".join(sets[k][1]),
                         "conditioned_on": "+".join(label[o] for o in names if o != k), "df": r["df"],
                         "df_resid": r["df_resid"], "pseudo_F": r["F"], "p_perm": r["p"], "R2": r["r2_partial"],
                         "adj_R2": math.nan, "permutation": "residuals of the conditioning model (reduced)",
                         "note": "tests the unique fraction of %s" % k})
    Xall = np.hstack([sets[k][0] for k in names])
    r = pseudo_f_test(G, Xall, None, args.perm, args.seed)
    rows.append({"test_type": "full", "predictor_set": "+".join(names), "variables": ";".join(
        v for k in names for v in sets[k][1]), "conditioned_on": "", "df": r["df"], "df_resid": r["df_resid"],
        "pseudo_F": r["F"], "p_perm": r["p"], "R2": r["r2_partial"], "adj_R2": adj_r2(r["r2_partial"], n, r["df"]),
        "permutation": "objects", "note": ""})
    tests = pd.DataFrame(rows)
    tests["q_BH"] = stats.bh(tests["p_perm"].values)
    tests["n_genomes"] = n
    tests["n_excluded"] = int((gen["used"] == "no").sum())
    tests["distance"] = args.distance
    tests["permutations"] = args.perm
    computable = (n - total_m - 1) > 0
    if computable:
        vp = varpart(G, sets, n)
        un = {r["predictor_set"]: r for r in rows if r["test_type"] == "conditional"}
        for i, rr in tests.iterrows():
            if rr["test_type"] == "conditional":
                tests.loc[i, "adj_R2"] = vp["unique"][rr["predictor_set"]]
        vrows = [{"fraction": "total (%s)" % " + ".join(label[k] for k in names), "adj_R2": vp["total"],
                  "tested_in": "rda_tests.tsv full"}]
        for k in names:
            vrows.append({"fraction": "unique %s" % label[k], "adj_R2": vp["unique"][k],
                          "tested_in": "rda_tests.tsv conditional %s" % k if k in un else "rda_tests.tsv marginal"})
        if len(names) >= 2:
            vrows.append({"fraction": "shared (joint) among %s" % ", ".join(names), "adj_R2": vp["shared"],
                          "tested_in": "not testable (joint fractions have no test)"})
        vrows.append({"fraction": "residual (unexplained)", "adj_R2": vp["residual"], "tested_in": ""})
        vtab = pd.DataFrame(vrows)
        vtab["n_genomes"] = n
        vtab["distance"] = args.distance
        vtab["negative_eigenvalue_fraction"] = neg
        vtab["note"] = ("adjusted R^2 fractions can be negative (no explanatory power beyond chance); they are "
                        "reported and drawn as they are")
    else:
        vtab = pd.DataFrame([{"fraction": "NOT_COMPUTABLE", "adj_R2": math.nan, "tested_in": "",
                              "n_genomes": n, "distance": args.distance, "negative_eigenvalue_fraction": neg,
                              "note": "full-model residual df <= 0 (n=%d genomes, %d predictor columns)" % (n, total_m)}])
    mio.write_tsv_atomic(tests, os.path.join(args.outdir, "rda_tests.tsv"))
    mio.write_tsv_atomic(vtab, os.path.join(args.outdir, "rda_variance_partition.tsv"))
    print("  stats: rda_tests (%d tests), rda_variance_partition; distance %s (negative eigenvalue mass %.2f%%; "
          "plain Jaccard %.2f%%)" % (len(tests), args.distance, 100 * neg, 100 * neg_j))

    # ---- ordination (PCoA of the analysed distance) ----
    coords, w, prop = stats.pcoa(D)
    if coords.shape[1] >= 2:
        fig, ax = plt.subplots(figsize=(5.6, 4.5))
        g1 = use[group_cols[0]].astype(str).values
        g2 = use[group_cols[1]].astype(str).values if len(group_cols) > 1 else np.array([""] * n)
        markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
        for si, s in enumerate(sorted(set(g1))):
            for li, l in enumerate(sorted(set(g2))):
                m = (g1 == s) & (g2 == l)
                if m.any():
                    ax.scatter(coords[m, 0], coords[m, 1], s=42, color=CYCLE[si % len(CYCLE)],
                               marker=markers[li % len(markers)], edgecolor=COL["dark"], linewidth=0.4,
                               label=("%s | %s" % (s, l)).strip(" |"))
        for c in env_cols:
            v = zscore(use[c].values.reshape(-1, 1)).ravel()
            if v.std() == 0:
                continue
            rx = np.corrcoef(v, coords[:, 0])[0, 1]
            ry = np.corrcoef(v, coords[:, 1])[0, 1]
            sc = 0.9 * max(np.abs(coords).max(), 1e-9)
            ax.annotate("", xy=(rx * sc, ry * sc), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="->", color=COL["dark"], lw=1.1))
            ax.text(rx * sc * 1.07, ry * sc * 1.07, c, fontsize=7, color=COL["dark"])
        ax.axhline(0, color=COL["grey"], lw=0.5); ax.axvline(0, color=COL["grey"], lw=0.5)
        ax.set_xlabel("PCoA1 (%.0f%%)" % (100 * prop[0])); ax.set_ylabel("PCoA2 (%.0f%%)" % (100 * prop[1]))
        ax.set_title("Island-content ordination (%s PCoA), %d genomes%s"
                     % (args.distance, n, "; arrows: " + ",".join(env_cols) if env_cols else ""), fontsize=8)
        ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")
        save(fig, args.outdir, "cmp_rda_ordination")

    # ---- variance partition bar: negative fractions drawn below zero (CS-21) ----
    if computable:
        labels, vals, cols = varpart_bar_values(vp)
        fig, ax = plt.subplots(figsize=(1.2 * len(vals) + 2.4, 3.8))
        ax.bar(range(len(vals)), vals, color=cols, edgecolor=COL["dark"], linewidth=0.5)
        ax.axhline(0, color=COL["dark"], lw=0.8)
        ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("adjusted R$^2$")
        ax.set_title("Variance partitioning of island-family content (%d genomes, %s)\nfractions sum to 1; "
                     "negative values are shown as negative" % (n, args.distance), fontsize=8)
        for i, v in enumerate(vals):
            ax.text(i, v + (0.005 if v >= 0 else -0.005), "%.3f" % v, ha="center", va="bottom" if v >= 0 else "top",
                    fontsize=8)
        save(fig, args.outdir, "cmp_rda_varpart")
    print("done. -> %s" % args.outdir)
    return 0


def selftest():
    rng = np.random.default_rng(0)
    n, nf = 14, 10
    sp = np.array(["A"] * 7 + ["B"] * 7)
    P = np.zeros((n, nf))
    for i in range(n):
        base = 0.8 if sp[i] == "A" else 0.2
        P[i] = (rng.random(nf) < np.where(np.arange(nf) < 5, base, 1 - base)).astype(float)
    P[P.sum(1) == 0, 0] = 1
    G = gower(np.sqrt(stats.jaccard(P)))
    S, _ = dummies(pd.Series(sp, name="species"))
    r = pseudo_f_test(G, S, None, 199)
    assert 0 < r["p"] <= 1 and 0 <= r["r2_partial"] <= 1, r
    assert neg_eig_fraction(G) < 1e-8
    L, _ = dummies(pd.Series(["x", "y"] * 7, name="loc"))
    rc = pseudo_f_test(G, L, S, 99)
    assert rc["df"] == 1 and np.isfinite(rc["F"]), rc
    vp = varpart(G, {"species": (S, ["s"]), "loc": (L, ["l"])}, n)
    assert abs(vp["total"] - (vp["unique"]["species"] + vp["unique"]["loc"] + vp["shared"])) < 1e-12
    print("SELFTEST PASS (species F=%.2f p=%.3g; loc|species F=%.2f)" % (r["F"], r["p"], rc["F"]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family-matrix")
    ap.add_argument("--metadata")
    ap.add_argument("--genome-table", default="")
    ap.add_argument("--group-cols", default="species,location")
    ap.add_argument("--env-cols", default="", help="environmental covariates (no default: not fitted without it)")
    ap.add_argument("--coord-cols", default="", help="coordinate columns, e.g. lat,lon (optional set)")
    ap.add_argument("--distance", choices=["sqrt-jaccard", "jaccard"], default="sqrt-jaccard")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--outdir", default="results/compare/rda")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.family_matrix or not args.metadata:
        ap.error("--family-matrix and --metadata required (or --selftest)")
    return run(args)


def _run():
    try:
        mstatus.run_main(main)
    except cg.UsageError as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_USAGE)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
