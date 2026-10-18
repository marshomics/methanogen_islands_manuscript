#!/usr/bin/env python3
"""
island_betadiv.py
=================

Three ecological views of the island repertoire across sites and species:

1. Beta-diversity partition (Baselga 2010). Pairwise Sorensen dissimilarity of island-
   family content is split into TURNOVER (beta_sim, replacement of families, consistent
   with local adaptation / strain turnover) and NESTEDNESS (beta_sne, families simply
   lost, consistent with dispersal limitation / richness differences). Summarised
   within vs between species and within vs between location, with a Mann-Whitney test on
   the pairwise turnover values.

2. Endemism / sharing across locations. Each island family is classed as private to one
   site, shared by two, or core (all sites); per-site private counts + an UpSet of the
   site-intersection sizes.

3. Family co-occurrence / mutual exclusivity. For family pairs of intermediate
   prevalence, a 2x2 Fisher test across genomes (BH-FDR) flags families that co-occur
   (odds ratio > 1) or exclude each other (< 1) — for mobile elements, exclusion suggests
   site competition / superinfection immunity, co-occurrence suggests compatible modules.

Inputs:  --family-matrix family_presence_absence.tsv,  --metadata accession,species,location
Outputs (--outdir): betadiversity_by_group.tsv, family_endemism.tsv,
  family_cooccurrence.tsv, and figures cmp_betadiv_turnover_nestedness,
  cmp_endemism_upset, cmp_family_cooccurrence (PNG + editable SVG).

Caveats: presence is detection-based (a 0 may be a missed call, not true absence — see
family_occupancy.py for empty-site-confirmed absence); turnover/nestedness and
co-occurrence are descriptive with the usual small-n permutation/FDR caveats.

Self-test:  python3 island_betadiv.py --selftest
"""

import argparse
import itertools
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from scipy import stats as ss
except Exception:
    ss = None

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "dark": "#333333"}


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 300, "savefig.bbox": "tight"})


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figure)
except Exception:
    px = None


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


# ----------------------------------------------------------- Baselga partition
def baselga_pair(x, y):
    """x,y boolean presence vectors. Returns (sor, sim_turnover, sne_nestedness)."""
    a = int(np.sum(x & y))
    b = int(np.sum(x & ~y))
    c = int(np.sum(~x & y))
    if (2 * a + b + c) == 0:
        return 0.0, 0.0, 0.0
    sor = (b + c) / (2 * a + b + c)
    mbc = min(b, c)
    sim = mbc / (a + mbc) if (a + mbc) > 0 else 0.0
    return sor, sim, max(sor - sim, 0.0)


def betadiv_by_group(P, meta_vals, factor_name):
    """P genomes x families bool; meta_vals per-genome group labels.
    Returns rows + arrays of within/between turnover for the MWU."""
    n = P.shape[0]
    within = {"sor": [], "sim": [], "sne": []}
    between = {"sor": [], "sim": [], "sne": []}
    for i, j in itertools.combinations(range(n), 2):
        sor, sim, sne = baselga_pair(P[i], P[j])
        tgt = within if meta_vals[i] == meta_vals[j] else between
        tgt["sor"].append(sor); tgt["sim"].append(sim); tgt["sne"].append(sne)
    rows = []
    for label, d in (("within_" + factor_name, within), ("between_" + factor_name, between)):
        if d["sor"]:
            rows.append({"comparison": label, "n_pairs": len(d["sor"]),
                         "mean_sorensen": round(float(np.mean(d["sor"])), 4),
                         "mean_turnover_sim": round(float(np.mean(d["sim"])), 4),
                         "mean_nestedness_sne": round(float(np.mean(d["sne"])), 4)})
    p = float("nan")
    if ss is not None and within["sim"] and between["sim"]:
        try:
            p = ss.mannwhitneyu(within["sim"], between["sim"], alternative="two-sided").pvalue
        except Exception:
            p = float("nan")
    return rows, within, between, p


# ----------------------------------------------------------- run
def _turnover_scatter(P, meta, accs, outdir):
    """Per genome-pair Baselga decomposition: turnover (β_sim, x) vs nestedness (β_sne, y),
    coloured within- vs between-species. Shows, pair by pair, whether island-content
    dissimilarity is family REPLACEMENT (turnover; HGT/local adaptation) or nested gain/loss,
    instead of collapsing it to two group means."""
    if px is None or "species" not in meta.columns:
        return
    sp = meta.loc[accs, "species"].astype(str).values
    win, btw = {"sim": [], "sne": []}, {"sim": [], "sne": []}
    n = len(accs)
    for i in range(n):
        for j in range(i + 1, n):
            _, sim, sne = baselga_pair(P[i], P[j])
            d = win if sp[i] == sp[j] else btw
            d["sim"].append(sim); d["sne"].append(sne)
    if len(win["sim"]) + len(btw["sim"]) < 3:
        return
    fig, ax = plt.subplots(figsize=(5.3, 5.1))
    ax.plot([0, 1], [1, 0], color=COL["grey"], lw=0.6, ls="--")
    if btw["sim"]:
        ax.scatter(btw["sim"], btw["sne"], s=18, color=COL["orange"], alpha=0.5,
                   edgecolor="none", label="between species (n=%d)" % len(btw["sim"]))
    if win["sim"]:
        ax.scatter(win["sim"], win["sne"], s=24, color=COL["blue"], alpha=0.75,
                   edgecolor="none", label="within species (n=%d)" % len(win["sim"]))
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("turnover (β_sim)"); ax.set_ylabel("nestedness (β_sne)")
    ax.set_title("Island-content dissimilarity per genome pair\n(toward lower-right = turnover-dominated)")
    ax.legend(fontsize=7)
    save(fig, outdir, "cmp_betadiv_pairwise_scatter")


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    fam = pd.read_csv(args.family_matrix, sep="\t")
    accs = [c for c in fam.columns if c != "family_id"]
    meta = pd.read_csv(args.metadata, sep="\t")
    if "accession" not in meta.columns:
        meta = meta.rename(columns={meta.columns[0]: "accession"})
    meta = meta[meta["accession"].isin(accs)].drop_duplicates("accession").set_index("accession")
    accs = [a for a in accs if a in meta.index]
    if len(accs) < 3:
        sys.exit("need >=3 genomes with metadata")
    fam_ids = fam["family_id"].tolist()
    P = fam[accs].astype(float).fillna(0).values.T.astype(bool)     # genomes x families

    # ---- 1. Baselga turnover/nestedness ----
    all_rows = []
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
    for ax, factor in zip(np.atleast_1d(axes), ("species", "location")):
        if factor not in meta.columns:
            ax.axis("off"); continue
        vals = meta.loc[accs, factor].astype(str).values
        rows, win, btw, pmwu = betadiv_by_group(P, vals, factor)
        for r in rows:
            r["MWU_turnover_within_vs_between_p"] = pmwu
        all_rows += rows
        cats = ["within_" + factor, "between_" + factor]
        sim = [np.mean(win["sim"]) if win["sim"] else 0, np.mean(btw["sim"]) if btw["sim"] else 0]
        sne = [np.mean(win["sne"]) if win["sne"] else 0, np.mean(btw["sne"]) if btw["sne"] else 0]
        ax.bar(cats, sim, color=COL["blue"], label="turnover (β_sim)")
        ax.bar(cats, sne, bottom=sim, color=COL["orange"], label="nestedness (β_sne)")
        ax.set_ylabel("mean Sørensen dissimilarity"); ax.set_title("by %s (MWU p=%.3g)" % (factor, pmwu))
        plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
        ax.legend(fontsize=7)
    fig.suptitle("β-diversity partition: turnover vs nestedness", fontweight="bold")
    save(fig, args.outdir, "cmp_betadiv_turnover_nestedness")
    pd.DataFrame(all_rows).to_csv(os.path.join(args.outdir, "betadiversity_by_group.tsv"), sep="\t", index=False)
    print("  stats: betadiversity_by_group")
    _turnover_scatter(P, meta, accs, args.outdir)

    # ---- 2. endemism / UpSet across locations ----
    if "location" in meta.columns:
        locs = sorted(meta["location"].astype(str).unique())
        loc_of = meta.loc[accs, "location"].astype(str).values
        fam_locs = []          # per family: frozenset of locations present
        for k, fid in enumerate(fam_ids):
            present_locs = {loc_of[i] for i in range(len(accs)) if P[i, k]}
            fam_locs.append((fid, present_locs))
        # endemism table
        erows = []
        for fid, pl in fam_locs:
            if not pl:
                cat = "absent"
            elif len(pl) == 1:
                cat = "private"
            elif len(pl) == len(locs):
                cat = "core(all sites)"
            else:
                cat = "shared(%d sites)" % len(pl)
            erows.append({"family_id": fid, "n_locations": len(pl),
                          "locations": ";".join(sorted(pl)), "category": cat})
        pd.DataFrame(erows).to_csv(os.path.join(args.outdir, "family_endemism.tsv"), sep="\t", index=False)
        print("  stats: family_endemism")
        # UpSet of intersection sizes
        combos = []
        for r in range(1, len(locs) + 1):
            for combo in itertools.combinations(locs, r):
                cs = frozenset(combo)
                size = sum(1 for _f, pl in fam_locs if pl == cs)
                if size:
                    combos.append((combo, size))
        combos.sort(key=lambda x: -x[1])
        if combos:
            fig = plt.figure(figsize=(max(5, 0.7 * len(combos) + 2), 4.2))
            gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.3], hspace=0.05)
            axb = fig.add_subplot(gs[0]); axm = fig.add_subplot(gs[1], sharex=axb)
            xs = range(len(combos))
            axb.bar(xs, [s for _c, s in combos], color=COL["purple"], edgecolor=COL["dark"], linewidth=0.4)
            for i, (_c, s) in enumerate(combos):
                axb.text(i, s + 0.1, str(s), ha="center", fontsize=8)
            axb.set_ylabel("island families"); axb.set_title("Island-family sharing across sites (UpSet)")
            plt.setp(axb.get_xticklabels(), visible=False)
            for yi, loc in enumerate(locs):
                for xi, (combo, _s) in enumerate(combos):
                    on = loc in combo
                    axm.scatter(xi, yi, s=80, color=COL["dark"] if on else "#DDDDDD",
                                edgecolor=COL["dark"], linewidth=0.3, zorder=3)
                # connect dots in each combo
            for xi, (combo, _s) in enumerate(combos):
                ys = [locs.index(l) for l in combo]
                if len(ys) > 1:
                    axm.plot([xi, xi], [min(ys), max(ys)], color=COL["dark"], lw=1.2, zorder=2)
            axm.set_yticks(range(len(locs))); axm.set_yticklabels(locs)
            axm.set_xticks(list(xs)); axm.set_xticklabels([])
            axm.set_ylim(-0.5, len(locs) - 0.5); axm.set_xlabel("site-combination")
            save(fig, args.outdir, "cmp_endemism_upset")

    # ---- 3. co-occurrence / mutual exclusivity ----
    if ss is not None:
        n = len(accs)
        prev = P.sum(axis=0)
        lo = max(2, int(round(args.min_prev * n)))
        hi = n - lo
        keep = [k for k in range(len(fam_ids)) if lo <= prev[k] <= hi]
        pairs, pv = [], []
        for ki, kj in itertools.combinations(keep, 2):
            x, y = P[:, ki], P[:, kj]
            a = int(np.sum(x & y)); b = int(np.sum(x & ~y)); c = int(np.sum(~x & y)); d = int(np.sum(~x & ~y))
            try:
                orr, p = ss.fisher_exact([[a, b], [c, d]])
            except Exception:
                continue
            pairs.append((fam_ids[ki], fam_ids[kj], a, orr)); pv.append(p)
        if pairs:
            q = bh_fdr(pv)
            crows = []
            for (fa, fb, a, orr), p, qq in zip(pairs, pv, q):
                typ = "co-occur" if orr > 1 else "exclude"
                crows.append({"family_a": fa, "family_b": fb, "n_co_present": a,
                              "odds_ratio": round(float(orr), 3) if np.isfinite(orr) else "inf",
                              "p": p, "q_BH": qq, "association": typ,
                              "significant": "yes" if qq < args.q else "no"})
            pd.DataFrame(crows).to_csv(os.path.join(args.outdir, "family_cooccurrence.tsv"), sep="\t", index=False)
            print("  stats: family_cooccurrence (%d pairs tested, %d sig at q<%.2f)"
                  % (len(crows), sum(1 for r in crows if r["significant"] == "yes"), args.q))
            sig = [r for r in crows if r["significant"] == "yes"]
            if sig:
                _cooccur_plot(sig, args.outdir)
    else:
        sys.stderr.write("  (co-occurrence skipped: scipy not available)\n")
    print("done. -> %s" % args.outdir)
    return 0


def _cooccur_plot(sig, outdir):
    try:
        import networkx as nx
        G = nx.Graph()
        for r in sig:
            G.add_edge(r["family_a"], r["family_b"], typ=r["association"])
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
        ax.set_title("Significant island-family associations (q<0.05)")
        save(fig, outdir, "cmp_family_cooccurrence")
    except Exception as ex:
        sys.stderr.write("  (network plot skipped: %s)\n" % ex)


def selftest():
    # turnover vs nestedness: nested pair (y subset of x) -> sne>0, sim small;
    # disjoint pair -> sim high
    x = np.array([1, 1, 1, 1, 0, 0], bool)
    y_nested = np.array([1, 1, 0, 0, 0, 0], bool)
    y_turn = np.array([0, 0, 0, 0, 1, 1], bool)
    sor_n, sim_n, sne_n = baselga_pair(x, y_nested)
    sor_t, sim_t, sne_t = baselga_pair(x, y_turn)
    assert sne_n > sim_n, (sim_n, sne_n)          # nested: nestedness dominates
    assert sim_t > sne_t, (sim_t, sne_t)          # disjoint: turnover dominates
    assert abs((sim_t + sne_t) - sor_t) < 1e-9
    q = bh_fdr([0.001, 0.5, 0.5, 0.5])
    assert q[0] < 0.05 <= q[1]
    print("SELFTEST PASS (nested sne=%.2f>sim=%.2f; turnover sim=%.2f>sne=%.2f)" % (sne_n, sim_n, sim_t, sne_t))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family-matrix")
    ap.add_argument("--metadata")
    ap.add_argument("--outdir", default="results/compare/betadiv")
    ap.add_argument("--min-prev", type=float, default=0.15, help="min prevalence fraction for co-occurrence test")
    ap.add_argument("--q", type=float, default=0.05)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.family_matrix or not args.metadata:
        ap.error("--family-matrix and --metadata required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
