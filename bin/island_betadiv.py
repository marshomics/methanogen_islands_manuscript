#!/usr/bin/env python3
"""
island_betadiv.py
=================

Three descriptive views of island-family content across groups of genomes, each with a genome-level test.

1. Beta-diversity partition (Baselga 2010, Glob Ecol Biogeogr 19:134, doi:10.1111/j.1466-8238.2009.00490.x).
   Pairwise Sorensen dissimilarity (beta_sor) of island-family content
   is split into turnover (beta_sim, replacement of families) and nestedness-resultant dissimilarity (beta_sne =
   beta_sor - beta_sim), summarised within vs between the levels of each grouping factor. The partition is
   undefined when a genome carries no family (a pair with one empty genome would score as pure nestedness, an
   empty-empty pair as zero dissimilarity), so genomes without island families are excluded and counted (CS-24).
   Within- vs between-group dissimilarity is tested with the difference of means (between - within) as
   statistic and group labels permuted among genomes within strata of the other factors
   (mi_common.stats.genome_permutation_test, one-sided: between > within); pairs are never treated as
   independent observations (CS-23). Effect size: the difference with a delete-one-genome jackknife 95% CI.
   The permutation p asks whether labels are exchangeable among the observed genomes; the jackknife CI
   describes how much the difference varies between samples of genomes, and is wider because one genome
   enters n-1 pairs.
   Turnover and nestedness are reported descriptively; they do not identify ecological mechanisms.

2. Endemism across sites (--site-col, default location). Each family is classed singleton (one genome), private
   (>= 2 genomes, one site), shared (k sites) or core (all sites). Private counts scale with the number of
   genomes sampled per site, so each site's count of private non-singleton families is compared with a
   site-label permutation null (labels permuted within strata of the other grouping factors) and with a
   rarefied count at the smallest site size (CS-25).

3. Family co-occurrence. For family pairs of intermediate prevalence among family-carrying genomes, association
   is tested with the presence of one family permuted among genomes within strata of all grouping factors
   (structure-preserving null), with the Mantel-Haenszel odds ratio and 95% CI. Association is 'co-occur'
   (OR > 1), 'exclude' (OR < 1) or 'none' (OR = 1 or undefined). When no family falls in the prevalence window
   an empty table is written and the reason is reported (CS-26).

Inputs:  --family-matrix family_presence_absence.tsv, --metadata, --genome-table island_summary_per_genome.tsv
         (analysed universe; without it only genomes in the matrix are known), --group-cols species,location
Outputs (--outdir): betadiversity_by_group.tsv, betadiversity_tests.tsv, family_endemism.tsv,
  endemism_by_site.tsv, family_cooccurrence.tsv, betadiv_notes.tsv, metadata_join_report.tsv and figures
  cmp_betadiv_turnover_nestedness, cmp_betadiv_pairwise_scatter, cmp_endemism_upset, cmp_family_cooccurrence.

Caveat: presence is detection-based (a 0 may be a missed call; family_occupancy.py tests empty-site absence).

Self-test:  python3 island_betadiv.py --selftest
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
OUTPUTS = ("betadiversity_by_group.tsv", "betadiversity_tests.tsv", "family_endemism.tsv", "endemism_by_site.tsv",
           "family_cooccurrence.tsv", "betadiv_notes.tsv", "metadata_join_report.tsv")
FIGS = ("cmp_betadiv_turnover_nestedness", "cmp_betadiv_pairwise_scatter", "cmp_endemism_upset",
        "cmp_family_cooccurrence")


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


# ----------------------------------------------------------- Baselga partition
def baselga_pair(x, y):
    """x, y boolean presence vectors -> (beta_sor, beta_sim, beta_sne); NaN where undefined (an empty genome)."""
    x = np.asarray(x, bool); y = np.asarray(y, bool)
    a = int(np.sum(x & y)); b = int(np.sum(x & ~y)); c = int(np.sum(~x & y))
    if x.sum() == 0 or y.sum() == 0:
        return math.nan, math.nan, math.nan
    sor = (b + c) / (2 * a + b + c)
    mbc = min(b, c)
    sim = mbc / (a + mbc)
    return sor, sim, sor - sim


def baselga_matrices(P):
    """Pairwise beta_sor, beta_sim, beta_sne for genomes x families (all genomes must carry >= 1 family)."""
    X = np.asarray(P, bool).astype(int)
    if (X.sum(axis=1) == 0).any():
        raise ValueError("Baselga partition is undefined for genomes without families; remove them first")
    A = X @ X.T
    s = X.sum(axis=1)
    B = s[:, None] - A                     # families of i not in j
    Cm = B.T                                # families of j not in i
    sor = (B + Cm) / (2 * A + B + Cm)
    mbc = np.minimum(B, Cm)
    sim = mbc / (A + mbc)
    np.fill_diagonal(sor, 0.0); np.fill_diagonal(sim, 0.0)
    return {"sor": sor, "sim": sim, "sne": sor - sim}


def _between_minus_within(M, lab):
    iu = np.triu_indices(len(lab), 1)
    same = (lab[:, None] == lab[None, :])[iu]
    v = M[iu]
    if same.all() or (~same).all():
        return math.nan
    return float(v[~same].mean() - v[same].mean())


def jackknife_ci(M, lab, z=1.959963984540054):
    n = len(lab)
    est = _between_minus_within(M, lab)
    vals = []
    for i in range(n):
        keep = np.r_[0:i, i + 1:n]
        vals.append(_between_minus_within(M[np.ix_(keep, keep)], lab[keep]))
    vals = np.array(vals)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 3:
        return est, math.nan, math.nan
    se = math.sqrt((len(vals) - 1) / len(vals) * np.sum((vals - vals.mean()) ** 2))
    return est, est - z * se, est + z * se


def turnover_test(M, labels, strata=None, permutations=999, seed=0):
    """CS-23: within- vs between-group dissimilarity with genome labels permuted (within ``strata``).

    M: genome x genome dissimilarity; labels/strata: one value per genome. Statistic mean(between) -
    mean(within) over genome pairs; p one-sided (between > within) from mi_common.stats.genome_permutation_test
    (labels permuted among genomes, so the n-1 pairs of a genome are never treated as independent).
    Returns dict(estimate, ci_low, ci_high (delete-one-genome jackknife), p, permutations).
    """
    labels = np.asarray(labels).astype(str)
    est, lo, hi = jackknife_ci(M, labels)
    units = pd.DataFrame({"accession": ["g%06d" % i for i in range(len(labels))], "lab": labels,
                          "_k": np.asarray(strata).astype(str) if strata is not None else "all"})

    def stat(u):
        return _between_minus_within(M, u["lab"].values)

    res = stats.genome_permutation_test(units, "accession", "lab", stat, strata_col="_k" if strata is not None else None,
                                        permutations=permutations, seed=seed, alternative="greater")
    return {"estimate": est, "ci_low": lo, "ci_high": hi, "p": res["p"], "permutations": res["permutations"]}


def pair_means(M, lab, other=None):
    iu = np.triu_indices(len(lab), 1)
    same = (lab[:, None] == lab[None, :])[iu]
    keep = np.ones(len(same), bool) if other is None else (other[:, None] == other[None, :])[iu]
    v = M[iu]
    return (v[same & keep], v[~same & keep])


# ----------------------------------------------------------- run
def load_inputs(args, ctx_notes):
    group_cols = cg.parse_group_cols(args.group_cols)
    P_raw = ci.read_family_matrix(args.family_matrix)
    rep = os.path.join(args.outdir, "metadata_join_report.tsv")
    if args.genome_table:
        design, gt, info = cg.load_design(args.genome_table, args.metadata, group_cols, args.allow_missing_metadata,
                                          rep)
    else:
        msg = ("no --genome-table: the analysed universe is taken from the family matrix, so genomes without "
               "islands are unknown here (pass the genome table; contract section 2)")
        print("WARNING: " + msg, file=sys.stderr)
        ctx_notes.append({"analysis": "input", "note": msg})
        gt = pd.DataFrame({"accession": list(P_raw.index), "status": "ok",
                           "n_islands": P_raw.sum(axis=1).astype(int).values})
        tmp = os.path.join(args.outdir, ".genome_table_from_matrix.tsv")
        mio.write_tsv_atomic(gt, tmp)
        try:
            design, gt, info = cg.load_design(tmp, args.metadata, group_cols, args.allow_missing_metadata, rep)
        finally:
            os.remove(tmp)
    P, finfo = ci.family_matrix_for(P_raw, gt, list(design["accession"]))
    return group_cols, design, P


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
    notes = []

    def note(analysis, text):
        notes.append({"analysis": analysis, "note": text})
        print(f"  NOTE [{analysis}]: {text}", file=sys.stderr)

    group_cols, design, P = load_inputs(args, notes)
    rich = P.sum(axis=1)
    ne = design[design["accession"].map(rich) > 0].reset_index(drop=True)
    n_zero = len(design) - len(ne)
    zero_by = design[design["accession"].map(rich) == 0].groupby(group_cols[0]).size().to_dict()
    note("baselga", "%d of %d genomes carry no island family and are excluded from the partition and the "
         "co-occurrence tests (undefined for empty genomes; CS-24); by %s: %s" % (n_zero, len(design), group_cols[0],
                                                                                zero_by))
    if len(ne) < 3:
        raise mstatus.NotApplicable(f"only {len(ne)} genome(s) carry island families")
    Pn = P.loc[ne["accession"]].values.astype(bool)
    mats = baselga_matrices(Pn)

    # ---- 1. partition, within vs between ----
    rows, trows = [], []
    for factor in group_cols:
        others = [g for g in group_cols if g != factor]
        sub, nmiss = cg.complete_rows(ne, [factor] + others)
        if nmiss:
            note("baselga", f"{nmiss} genome(s) without {factor}/{others} values left out of the {factor} comparison")
        if sub[factor].nunique() < 2:
            note("baselga", f"{factor}: fewer than 2 levels among family-carrying genomes; not compared")
            continue
        idx = sub.index.values
        lab = sub[factor].astype(str).values
        oth = cg.strata_codes(sub, others) if others else None
        for comp in ("sor", "sim", "sne"):
            M = mats[comp][np.ix_(idx, idx)]
            w, b = pair_means(M, lab)
            row = {"factor": factor, "component": {"sor": "sorensen", "sim": "turnover_sim",
                                                    "sne": "nestedness_sne"}[comp],
                   "n_genomes": len(sub), "n_excluded_no_family": n_zero,
                   "n_pairs_within": len(w), "n_pairs_between": len(b),
                   "mean_within": float(w.mean()) if len(w) else math.nan,
                   "mean_between": float(b.mean()) if len(b) else math.nan}
            if oth is not None:
                wc, bc = pair_means(M, lab, oth)
                row.update({"conditional_on": "+".join(others), "n_pairs_within_same_strata": len(wc),
                            "n_pairs_between_same_strata": len(bc),
                            "mean_within_same_strata": float(wc.mean()) if len(wc) else math.nan,
                            "mean_between_same_strata": float(bc.mean()) if len(bc) else math.nan})
            rows.append(row)
            if comp == "sne":
                continue                      # nestedness: descriptive only (no directional hypothesis)
            res = turnover_test(M, lab, oth, args.perm, args.seed)
            trows.append({"factor": factor, "component": row["component"],
                          "statistic": "mean(between) - mean(within)", "estimate": res["estimate"],
                          "jackknife_ci_low": res["ci_low"], "jackknife_ci_high": res["ci_high"],
                          "mean_within": row["mean_within"],
                          "mean_between": row["mean_between"], "p": res["p"], "alternative": "greater",
                          "permutations": res["permutations"], "strata": "+".join(others) or "none",
                          "n_genomes": len(sub), "n_excluded_no_family": n_zero,
                          "unit": "genome labels permuted (pairs are not independent)"})
    bt = pd.DataFrame(rows)
    mio.write_tsv_atomic(bt, os.path.join(args.outdir, "betadiversity_by_group.tsv"))
    tt = pd.DataFrame(trows)
    if len(tt):
        tt["q_BH"] = stats.bh(tt["p"].values)
    mio.write_tsv_atomic(tt, os.path.join(args.outdir, "betadiversity_tests.tsv"))
    print("  stats: betadiversity_by_group, betadiversity_tests")
    _partition_figure(bt, tt, group_cols, len(ne), n_zero, args.outdir)
    _turnover_scatter(mats, ne, group_cols[0], args.outdir)

    # ---- 2. endemism ----
    site = args.site_col
    if site not in design.columns:
        note("endemism", f"no {site!r} column in the metadata; endemism skipped")
    else:
        _endemism(args, design, P, site, [g for g in group_cols if g != site], note)

    # ---- 3. co-occurrence ----
    _cooccurrence(args, ne, Pn, list(P.columns), group_cols, note)
    mio.write_tsv_atomic(pd.DataFrame(notes, columns=["analysis", "note"]),
                         os.path.join(args.outdir, "betadiv_notes.tsv"))
    print("done. -> %s" % args.outdir)
    return 0


def _partition_figure(bt, tt, group_cols, n_ne, n_zero, outdir):
    fig, axes = plt.subplots(1, len(group_cols), figsize=(4.5 * len(group_cols), 3.9))
    for ax, factor in zip(np.atleast_1d(axes), group_cols):
        sub = bt[bt["factor"] == factor].set_index("component") if len(bt) else pd.DataFrame()
        if sub.empty:
            ax.axis("off"); continue
        cats = ["within_" + factor, "between_" + factor]
        sim = [sub.loc["turnover_sim", "mean_within"], sub.loc["turnover_sim", "mean_between"]]
        sne = [sub.loc["nestedness_sne", "mean_within"], sub.loc["nestedness_sne", "mean_between"]]
        ax.bar(cats, sim, color=COL["blue"], label="turnover (beta_sim)")
        ax.bar(cats, sne, bottom=sim, color=COL["orange"], label="nestedness (beta_sne)")
        t = tt[(tt["factor"] == factor) & (tt["component"] == "turnover_sim")] if len(tt) else tt
        ptxt = (" (turnover between>within: p=%s, permuted genome labels)" % cg.fmt_p(t["p"].iloc[0])) if len(t) else ""
        ax.set_ylabel("mean Sorensen dissimilarity"); ax.set_title("by %s%s" % (factor, ptxt), fontsize=8)
        plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
        ax.legend(fontsize=7)
    fig.suptitle("Beta-diversity partition, %d family-carrying genomes (%d without families excluded)"
                 % (n_ne, n_zero), fontweight="bold")
    save(fig, outdir, "cmp_betadiv_turnover_nestedness")


def _turnover_scatter(mats, ne, factor, outdir):
    lab = ne[factor].astype(str).values
    iu = np.triu_indices(len(lab), 1)
    same = (lab[:, None] == lab[None, :])[iu]
    sim, sne = mats["sim"][iu], mats["sne"][iu]
    fig, ax = plt.subplots(figsize=(5.3, 5.1))
    ax.plot([0, 1], [1, 0], color=COL["grey"], lw=0.6, ls="--")
    ax.scatter(sim[~same], sne[~same], s=18, color=COL["orange"], alpha=0.5, edgecolor="none",
               label="between %s (n=%d pairs)" % (factor, int((~same).sum())))
    ax.scatter(sim[same], sne[same], s=24, color=COL["blue"], alpha=0.75, edgecolor="none",
               label="within %s (n=%d pairs)" % (factor, int(same.sum())))
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("turnover (beta_sim)"); ax.set_ylabel("nestedness (beta_sne)")
    ax.set_title("Island-content dissimilarity per genome pair\n(%d family-carrying genomes; pairs share genomes)"
                 % len(lab))
    ax.legend(fontsize=7)
    save(fig, outdir, "cmp_betadiv_pairwise_scatter")


def _private_counts(P, site_lab, sites):
    """Per site: number of non-singleton families carried only by genomes of that site."""
    carriers = P.sum(axis=0)
    out = {}
    for s in sites:
        ins = site_lab == s
        in_s = P[ins].sum(axis=0)
        out[s] = int(np.sum((carriers >= 2) & (in_s == carriers)))
    return out


def _endemism(args, design, P, site, others, note):
    d, nmiss = cg.complete_rows(design, [site] + others)
    if nmiss:
        note("endemism", f"{nmiss} genome(s) without {site}/{others} values left out")
    Pm = P.loc[d["accession"]].values
    site_lab = d[site].astype(str).values
    sites = sorted(set(site_lab))
    n_g = Pm.sum(axis=0)
    erows = []
    for k, fid in enumerate(P.columns):
        ss = sorted(set(site_lab[Pm[:, k] > 0]))
        if n_g[k] == 0:
            cat = "not carried by analysed genomes"
        elif n_g[k] == 1:
            cat = "singleton (1 genome)"
        elif len(ss) == 1:
            cat = "private"
        elif len(ss) == len(sites):
            cat = "core (all sites)"
        else:
            cat = "shared (%d sites)" % len(ss)
        row = {"family_id": fid, "n_genomes": int(n_g[k]), "n_sites": len(ss), "sites": ";".join(ss), "category": cat}
        for s in sites:
            row["n_genomes_%s" % s] = int(Pm[site_lab == s, k].sum())
        erows.append(row)
    et = pd.DataFrame(erows)
    mio.write_tsv_atomic(et, os.path.join(args.outdir, "family_endemism.tsv"))
    obs = _private_counts(Pm, site_lab, sites)
    sizes = {s: int((site_lab == s).sum()) for s in sites}
    m = min(sizes.values())
    rng = np.random.default_rng(args.seed)
    rare = {s: [] for s in sites}
    for _ in range(args.rarefy_draws):
        pick = np.concatenate([rng.choice(np.where(site_lab == s)[0], m, replace=False) for s in sites])
        rc = _private_counts(Pm[pick], site_lab[pick], sites)
        for s in sites:
            rare[s].append(rc[s])
    units = d[["accession", site] + others].reset_index(drop=True)
    units["_k"] = cg.strata_codes(units, others)
    srows = []
    for s in sites:
        vals = []

        def stat(u, s=s):
            v = float(_private_counts(Pm, u[site].astype(str).values, [s])[s])
            vals.append(v)
            return v

        res = stats.genome_permutation_test(units, "accession", site, stat, strata_col="_k" if others else None,
                                            permutations=args.perm, seed=args.seed, alternative="greater")
        null = np.array(vals[1:])
        srows.append({"site": s, "n_genomes": sizes[s], "n_private_nonsingleton": obs[s],
                      "n_singleton_families": int(np.sum((n_g == 1) & (Pm[site_lab == s].sum(axis=0) == 1))),
                      "null_mean_private": float(null.mean()), "null_2.5pct": float(np.percentile(null, 2.5)),
                      "null_97.5pct": float(np.percentile(null, 97.5)), "p_more_private_than_null": res["p"],
                      "permutations": res["permutations"], "strata": "+".join(others) or "none",
                      "rarefied_to_genomes": m, "rarefied_private_mean": float(np.mean(rare[s])),
                      "rarefied_2.5pct": float(np.percentile(rare[s], 2.5)),
                      "rarefied_97.5pct": float(np.percentile(rare[s], 97.5)), "rarefaction_draws": args.rarefy_draws})
    st = pd.DataFrame(srows)
    st["q_BH"] = stats.bh(st["p_more_private_than_null"].values)
    mio.write_tsv_atomic(st, os.path.join(args.outdir, "endemism_by_site.tsv"))
    print("  stats: family_endemism, endemism_by_site")
    # UpSet of site intersections (non-singleton families)
    fam_sets = [frozenset(r["sites"].split(";")) for r in erows if r["n_genomes"] >= 2]
    combos = []
    for r in range(1, len(sites) + 1):
        for combo in itertools.combinations(sites, r):
            size = sum(1 for fs in fam_sets if fs == frozenset(combo))
            if size:
                combos.append((combo, size))
    combos.sort(key=lambda x: -x[1])
    if not combos:
        return
    fig = plt.figure(figsize=(max(5, 0.7 * len(combos) + 2), 4.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.3], hspace=0.05)
    axb = fig.add_subplot(gs[0]); axm = fig.add_subplot(gs[1], sharex=axb)
    xs = range(len(combos))
    axb.bar(xs, [s for _c, s in combos], color=COL["purple"], edgecolor=COL["dark"], linewidth=0.4)
    for i, (_c, s) in enumerate(combos):
        axb.text(i, s + 0.1, str(s), ha="center", fontsize=8)
    axb.set_ylabel("island families (>= 2 genomes)")
    axb.set_title("Island-family sharing across %s (singletons excluded; genomes per site: %s)"
                  % (site, ", ".join("%s %d" % (k, v) for k, v in sizes.items())), fontsize=8)
    plt.setp(axb.get_xticklabels(), visible=False)
    for yi, loc in enumerate(sites):
        for xi, (combo, _s) in enumerate(combos):
            axm.scatter(xi, yi, s=80, color=COL["dark"] if loc in combo else "#DDDDDD",
                        edgecolor=COL["dark"], linewidth=0.3, zorder=3)
    for xi, (combo, _s) in enumerate(combos):
        ys = [sites.index(x) for x in combo]
        if len(ys) > 1:
            axm.plot([xi, xi], [min(ys), max(ys)], color=COL["dark"], lw=1.2, zorder=2)
    axm.set_yticks(range(len(sites))); axm.set_yticklabels(sites)
    axm.set_xticks(list(xs)); axm.set_xticklabels([])
    axm.set_ylim(-0.5, len(sites) - 0.5); axm.set_xlabel("site combination")
    save(fig, args.outdir, "cmp_endemism_upset")


COOC_COLS = ["family_a", "family_b", "prevalence_a", "prevalence_b", "n_co_present", "n_genomes", "expected_co_present",
             "or_mh", "or_mh_ci_low", "or_mh_ci_high", "or_marginal", "n_strata_informative", "p", "permutations",
             "strata", "q_BH", "association", "significant", "note"]


def _cooccurrence(args, ne, Pn, fam_ids, group_cols, note):
    path = os.path.join(args.outdir, "family_cooccurrence.tsv")
    d, nmiss = cg.complete_rows(ne, group_cols)
    if nmiss:
        note("cooccurrence", f"{nmiss} genome(s) without {group_cols} values left out")
    X = Pn[d.index.values].astype(int)
    n = len(d)
    prev = X.sum(axis=0)
    lo = max(2, int(round(args.min_prev * n)))
    hi = n - lo
    keep = [k for k in range(len(fam_ids)) if lo <= prev[k] <= hi]
    if len(keep) < 2:
        mio.write_tsv_atomic(pd.DataFrame(columns=COOC_COLS), path)
        note("cooccurrence", "%d famil%s with prevalence in [%d, %d] of %d family-carrying genomes (max prevalence "
             "%d): nothing to test; empty family_cooccurrence.tsv written (CS-26)"
             % (len(keep), "y" if len(keep) == 1 else "ies", lo, hi, n, int(prev.max()) if len(prev) else 0))
        return
    units = d[["accession"] + group_cols].reset_index(drop=True)
    units["_k"] = cg.strata_codes(units, group_cols)
    codes = units["_k"].values
    rows = []
    for ki, kj in itertools.combinations(keep, 2):
        x, y = X[:, ki], X[:, kj]
        exp = sum(x[codes == k].sum() * y[codes == k].sum() / (codes == k).sum() for k in np.unique(codes))
        tabs = [[[int(((x == 1) & (y == 1) & (codes == k)).sum()), int(((x == 1) & (y == 0) & (codes == k)).sum())],
                 [int(((x == 0) & (y == 1) & (codes == k)).sum()), int(((x == 0) & (y == 0) & (codes == k)).sum())]]
                for k in np.unique(codes)]
        cm = stats.cmh_2x2xk(tabs)
        a = int((x & y).sum()); b = int((x & (1 - y)).sum()); c = int(((1 - x) & y).sum()); dd = n - a - b - c
        fm = stats.fisher_2x2(a, b, c, dd)
        informative = sum(1 for k in np.unique(codes)
                          if len(set(x[codes == k])) == 2 and len(set(y[codes == k])) == 2)
        row = {"family_a": fam_ids[ki], "family_b": fam_ids[kj], "prevalence_a": int(prev[ki]),
               "prevalence_b": int(prev[kj]), "n_co_present": a, "n_genomes": n, "expected_co_present": exp,
               "or_mh": cm["or_mh"], "or_mh_ci_low": cm["ci_low"], "or_mh_ci_high": cm["ci_high"],
               "or_marginal": fm["odds_ratio"], "n_strata_informative": informative, "p": np.nan, "permutations": 0,
               "strata": "+".join(group_cols), "association": "none", "note": ""}
        if informative == 0:
            row["note"] = ("no stratum of %s in which both families vary: association not testable within strata "
                           "(the families are confined to different groups)" % "+".join(group_cols))
            rows.append(row)
            continue
        u = units.assign(fa=x.astype(str))

        def stat(uu, y=y, exp=exp):
            return float(y[uu["fa"].values == "1"].sum()) - exp

        res = stats.genome_permutation_test(u, "accession", "fa", stat, strata_col="_k", permutations=args.perm,
                                            seed=args.seed, alternative="two-sided")
        orv = cm["or_mh"]
        if not np.isfinite(orv):
            orv = 1.0 + np.sign(res["statistic"]) if res["statistic"] != 0 else np.nan
        row.update({"p": res["p"], "permutations": res["permutations"],
                    "association": "none" if (not np.isfinite(orv) or orv == 1) else
                    ("co-occur" if orv > 1 else "exclude")})
        rows.append(row)
    out = pd.DataFrame(rows)
    out["q_BH"] = stats.bh(out["p"].values)
    out["significant"] = np.where(out["q_BH"] < args.q, "yes", "no")
    mio.write_tsv_atomic(out[COOC_COLS], path)
    print("  stats: family_cooccurrence (%d pairs tested among %d families, %d with q<%.2f)"
          % (len(out), len(keep), int((out["significant"] == "yes").sum()), args.q))
    sig = out[out["significant"] == "yes"]
    if len(sig):
        _cooccur_plot(sig, args.outdir, args.q)


def _cooccur_plot(sig, outdir, q):
    import networkx as nx
    G = nx.Graph()
    for r in sig.itertuples():
        G.add_edge(r.family_a, r.family_b, typ=r.association)
    fig, ax = plt.subplots(figsize=(6, 5))
    pos = nx.spring_layout(G, seed=1)
    co = [(u, v) for u, v, dd in G.edges(data=True) if dd["typ"] == "co-occur"]
    ex = [(u, v) for u, v, dd in G.edges(data=True) if dd["typ"] == "exclude"]
    nx.draw_networkx_edges(G, pos, edgelist=co, edge_color=COL["green"], width=1.6, ax=ax)
    nx.draw_networkx_edges(G, pos, edgelist=ex, edge_color=COL["red"], width=1.6, style="dashed", ax=ax)
    nx.draw_networkx_nodes(G, pos, node_size=180, node_color=COL["grey"], edgecolors=COL["dark"], ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=6, ax=ax)
    ax.plot([], [], color=COL["green"], label="co-occur"); ax.plot([], [], color=COL["red"], ls="--", label="exclude")
    ax.legend(fontsize=8); ax.axis("off")
    ax.set_title("Island-family associations with q < %.2g (null preserves group structure)" % q)
    save(fig, outdir, "cmp_family_cooccurrence")


def selftest():
    x = np.array([1, 1, 1, 1, 0, 0], bool)
    y_nested = np.array([1, 1, 0, 0, 0, 0], bool)
    y_turn = np.array([0, 0, 0, 0, 1, 1], bool)
    sor_n, sim_n, sne_n = baselga_pair(x, y_nested)
    sor_t, sim_t, sne_t = baselga_pair(x, y_turn)
    assert sne_n > sim_n and sim_t > sne_t and abs((sim_t + sne_t) - sor_t) < 1e-9
    assert all(math.isnan(v) for v in baselga_pair(x, np.zeros(6, bool)))
    M = baselga_matrices(np.array([x, y_nested, y_turn]))
    assert abs(M["sim"][0, 2] - sim_t) < 1e-12 and abs(M["sne"][0, 1] - sne_n) < 1e-12
    print("SELFTEST PASS (nested sne=%.2f>sim=%.2f; turnover sim=%.2f>sne=%.2f; empty genome -> NaN)"
          % (sne_n, sim_n, sim_t, sne_t))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family-matrix")
    ap.add_argument("--metadata")
    ap.add_argument("--genome-table", default="")
    ap.add_argument("--group-cols", default="species,location")
    ap.add_argument("--site-col", default="location", help="metadata column defining sites for endemism")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--outdir", default="results/compare/betadiv")
    ap.add_argument("--min-prev", type=float, default=0.15, help="min prevalence fraction for co-occurrence tests")
    ap.add_argument("--q", type=float, default=0.05)
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--rarefy-draws", type=int, default=1000)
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
