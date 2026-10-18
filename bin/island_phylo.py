#!/usr/bin/env python3
"""
island_phylo.py
===============

Island families on the host phylogeny: how many times was each family gained and lost, and do island
distances follow host distances?

1. Gain/loss per family. Binary character on the host tree, unit-cost Sankoff parsimony, which is exact on
   multifurcating nodes: it gives the minimum number of changes that Hartigan's algorithm for trees with
   polytomies gives (Hartigan 1973, Biometrics 29:53, doi:10.2307/2529676); the intersection-else-union Fitch
   rule does not (CS-28).
   Root: --root as-is | midpoint | outgroup:<tip>. A basal polytomy (the usual form of an unrooted ML tree) is
   reported, as is every multifurcation; the root used is recorded in phylo_info.tsv.
   Root state (CS-27): --root-state absent (default) places an island-free ancestor above the root, so a family
   present in every genome costs one gain on the stem; --root-state free lets the root take its parsimonious
   state (ties: absent), so families can have zero gains ("ancestral"). Gains + losses always equal the
   reported minimum number of changes. Dollo counts (one gain at the carriers' MRCA, losses below it) are
   given alongside.
   Labels: one carrier = 'singleton (terminal, strain-specific acquisition)'; vertical/horizontal labels need
   >= 2 carriers: 'ancestral (present at the root)', 'single gain, carriers form a clade', 'single gain with
   losses', 'multiple gains (candidate horizontal transfer)'.

2. Codivergence per family: a one-sided distance-correlation (Mantel) test, which for one island per genome is
   the permutation test of Hommola et al. 2009 (Mol Biol Evol 26:1457, doi:10.1093/molbev/msp062); genomes with
   several copies of a family enter with their mean island distance. For families with >= --min-carriers
   carriers, the
   correlation of host patristic distance with island distance (100 - ANI, mean over the island pairs of two
   genomes) is tested one-sided (r > 0) with mi_common.stats.mantel. Island distances come from
   cluster_islands.py's within_family_ani.tsv, which lists every within-family pair; a family with a genome
   pair without ANI is not tested (no imputation). Families that are not significant after BH, or cannot
   reach p < alpha with their number of carriers (m! permutations), are labelled 'inconclusive', never
   'horizontal' (CS-29). ParaFit/PACo are not implemented (one island per genome and family makes the
   distance-correlation test the natural global test).

Tips: with --genome-table, tree tips that are not analysed genomes are pruned and analysed genomes without
islands count as absent; without it, tips missing from the family matrix are pruned (and reported).

Outputs (--outdir): family_gain_loss.tsv, cophylogeny_codivergence.tsv, phylo_info.tsv, figures
cmp_phylo_tree_families, cmp_phylo_gains_hist, cmp_phylo_codivergence (PNG + editable SVG).

The host tree should be a core-genome ML tree; the Mash UPGMA of genome_distance.py is only a distance proxy.

Self-test:  python3 island_phylo.py --selftest
"""

import argparse
import copy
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

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "dark": "#333333", "teal": "#009988"}
INF = float("inf")
OUTPUTS = ("family_gain_loss.tsv", "cophylogeny_codivergence.tsv", "phylo_info.tsv")
FIGS = ("cmp_phylo_tree_families", "cmp_phylo_gains_hist", "cmp_phylo_codivergence")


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


# ------------------------------------------------------------- tree
def read_tree(path_or_text, is_text=False):
    import dendropy
    kw = dict(schema="newick", preserve_underscores=True, rooting="default-rooted")
    t = dendropy.Tree.get(data=path_or_text, **kw) if is_text else dendropy.Tree.get(path=path_or_text, **kw)
    labels = [lf.taxon.label for lf in t.leaf_node_iter()]
    dup = sorted({x for x in labels if labels.count(x) > 1})
    if dup:
        raise ValueError(f"duplicated tip labels in the tree: {dup[:5]}")
    return t


def reroot(tree, how):
    """Return (tree, description). how: as-is | midpoint | outgroup:<tip>."""
    t = copy.deepcopy(tree)
    if how == "as-is":
        return t, "as given"
    if how == "midpoint":
        t.reroot_at_midpoint(update_bipartitions=False)
        return t, "midpoint"
    if how.startswith("outgroup:"):
        og = how.split(":", 1)[1]
        node = t.find_node_with_taxon_label(og)
        if node is None:
            raise ValueError(f"outgroup tip {og!r} is not in the tree")
        el = node.edge.length or 0.0
        t.reroot_at_edge(node.edge, length1=el / 2, length2=el / 2, update_bipartitions=False,
                         suppress_unifurcations=True)
        return t, f"outgroup {og}"
    raise ValueError(f"--root must be as-is, midpoint or outgroup:<tip>, not {how!r}")


def prune_to(tree, keep):
    t = copy.deepcopy(tree)
    t.retain_taxa_with_labels(sorted(keep))
    return t


def multifurcations(tree):
    root = tree.seed_node
    poly = [n for n in tree.preorder_node_iter() if len(n.child_nodes()) > 2]
    return len(poly), len(root.child_nodes())


def patristic(tree):
    """{(a, b): distance} for tip labels."""
    pdm = tree.phylogenetic_distance_matrix()
    tx = [lf.taxon for lf in tree.leaf_node_iter()]
    D = {}
    for i in range(len(tx)):
        for j in range(i + 1, len(tx)):
            d = float(pdm(tx[i], tx[j]))
            D[(tx[i].label, tx[j].label)] = D[(tx[j].label, tx[i].label)] = d
    return D


# ------------------------------------------------------------- parsimony
def sankoff(tree, state_of, root_state="absent"):
    """Unit-cost two-state Sankoff parsimony; exact on polytomies (CS-28).

    root_state='absent': an island-free ancestor sits above the root (a stem gain costs 1).
    root_state='free': the root takes its parsimonious state (ties -> absent).
    Returns dict(gains, losses, min_changes, root_state, stem_gain).
    """
    cost = {}
    for n in tree.postorder_node_iter():
        if n.is_leaf():
            s = int(state_of.get(n.taxon.label, 0))
            cost[id(n)] = (0.0, INF) if s == 0 else (INF, 0.0)
        else:
            c0 = c1 = 0.0
            for ch in n.child_nodes():
                a0, a1 = cost[id(ch)]
                c0 += min(a0, a1 + 1)
                c1 += min(a1, a0 + 1)
            cost[id(n)] = (c0, c1)
    r0, r1 = cost[id(tree.seed_node)]
    stem_gain = False
    if root_state == "absent":
        rs = 0 if r0 <= r1 + 1 else 1
        stem_gain = rs == 1
        total = min(r0, r1 + 1)
    elif root_state == "free":
        rs = 0 if r0 <= r1 else 1
        total = min(r0, r1)
    else:
        raise ValueError(root_state)
    gains = 1 if stem_gain else 0
    losses = 0
    state = {id(tree.seed_node): rs}
    for n in tree.preorder_node_iter():
        s = state[id(n)]
        for ch in n.child_nodes():
            a = cost[id(ch)]
            t = s if a[s] <= a[1 - s] + 1 else 1 - s       # ties: no change on this edge
            state[id(ch)] = t
            if s == 0 and t == 1:
                gains += 1
            elif s == 1 and t == 0:
                losses += 1
    assert gains + losses == total, (gains, losses, total)
    return {"gains": int(gains), "losses": int(losses), "min_changes": int(total), "root_state": int(rs),
            "stem_gain": stem_gain}


def dollo(tree, state_of):
    """One gain at the MRCA of the carriers, losses = maximal carrier-free subtrees below it."""
    present = [lf.taxon.label for lf in tree.leaf_node_iter() if state_of.get(lf.taxon.label, 0) == 1]
    if not present:
        return 0, 0, None
    mrca = tree.mrca(taxon_labels=present) if len(present) > 1 else tree.find_node_with_taxon_label(present[0])
    sub_tips = {lf.taxon.label for lf in mrca.leaf_iter()}
    mono = sub_tips == set(present)
    losses = 0
    stack = list(mrca.child_nodes())
    pres = set(present)
    while stack:
        n = stack.pop()
        tips = {lf.taxon.label for lf in n.leaf_iter()}
        if tips.isdisjoint(pres):
            losses += 1
        elif not n.is_leaf():
            stack.extend(n.child_nodes())
    return 1, losses, mono


def gains_hist_bins(gains):
    """Histogram bin edges centred on 0, 1, ..., max(gains): families with zero gains are counted (CS-27)."""
    return np.arange(-0.5, int(max(gains)) + 1.5, 1.0)


def interpret(n_present, gains, losses, mono):
    if n_present == 1:
        return "singleton (terminal, strain-specific acquisition)"
    if gains == 0:
        return "ancestral (present at the root; %d loss%s)" % (losses, "" if losses == 1 else "es")
    if gains == 1 and mono:
        return "single gain, carriers form a clade"
    if gains == 1:
        return "single gain with %d loss%s" % (losses, "" if losses == 1 else "es")
    return "multiple gains (%d): candidate horizontal transfer or recurrent acquisition" % gains


# ------------------------------------------------------------- run
def load_inputs(args):
    import cluster_islands as ci
    P = ci.read_family_matrix(args.family_matrix)
    tree = read_tree(args.tree)
    tips = [lf.taxon.label for lf in tree.leaf_node_iter()]
    norm = {t: mio.norm_acc(t) for t in tips}
    if len(set(norm.values())) != len(norm):
        raise ValueError("tree tip labels collide after accession normalisation")
    for lf in tree.leaf_node_iter():
        lf.taxon.label = norm[lf.taxon.label]
    tips = list(norm.values())
    notes = []
    if args.genome_table:
        gt = mio.load_genome_table(args.genome_table)
        an = mio.analysed_genomes(gt)
        analysed = set(an["accession"])
        nis = dict(zip(an["accession"], an["n_islands"]))
        bad = [a for a in P.index if a not in set(gt["accession"])]
        if bad:
            raise ValueError(f"family matrix genomes not in the genome table: {bad[:5]}")
        need = [a for a in tips if a in analysed and nis.get(a, 0) > 0 and a not in P.index]
        if need:
            raise ValueError(f"analysed genomes with islands lack a family-matrix column: {need[:5]}")
        keep = [t for t in tips if t in analysed]
    else:
        keep = [t for t in tips if t in P.index]
        notes.append("no --genome-table: tips without islands cannot be told from unanalysed tips and are pruned")
    dropped = sorted(set(tips) - set(keep))
    if dropped:
        notes.append("%d tip(s) pruned (not analysed genomes%s): %s%s" % (
            len(dropped), "" if args.genome_table else " / not in the family matrix", ",".join(dropped[:5]),
            "..." if len(dropped) > 5 else ""))
    not_in_tree = sorted(set(P.index) - set(tips))
    if not_in_tree:
        notes.append("%d family-matrix genome(s) not in the tree (ignored): %s" % (len(not_in_tree),
                                                                                ",".join(not_in_tree[:5])))
    if len(keep) < 3:
        raise mstatus.NotApplicable(f"fewer than 3 tree tips are analysed genomes ({len(keep)})")
    if dropped:
        tree = prune_to(tree, keep)
    Pk = P.reindex(index=keep, fill_value=0)
    Pk = Pk.loc[:, Pk.sum(axis=0) > 0]
    for nt in notes:
        print("  NOTE: " + nt, file=sys.stderr)
    return tree, Pk, notes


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
    tree0, P, notes = load_inputs(args)
    tree, root_desc = reroot(tree0, args.root)
    n_poly, root_children = multifurcations(tree)
    if root_children > 2 and args.root == "as-is":
        msg = ("the root has %d children (a basal polytomy, as in an unrooted ML tree): gains and losses depend on "
               "where the tree is rooted; consider --root midpoint or --root outgroup:<tip>" % root_children)
        print("WARNING: " + msg, file=sys.stderr)
        notes.append(msg)
    if n_poly:
        notes.append("%d multifurcating node(s); Sankoff parsimony is exact on them" % n_poly)
    tips = [lf.taxon.label for lf in tree.leaf_node_iter()]
    rows = []
    for fid in P.columns:
        st = {a: int(P.loc[a, fid]) for a in tips}
        npres = sum(st.values())
        sk = sankoff(tree, st, args.root_state)
        free = sankoff(tree, st, "free")
        dg, dl, mono = dollo(tree, st)
        rows.append({"family_id": fid, "n_present_genomes": npres, "n_tips": len(tips),
                     "gains": sk["gains"], "losses": sk["losses"], "min_changes": sk["min_changes"],
                     "root_state_mode": args.root_state, "root_state": sk["root_state"],
                     "stem_gain": "yes" if sk["stem_gain"] else "no",
                     "min_changes_free_root": free["min_changes"], "dollo_gains": dg, "dollo_losses": dl,
                     "carriers_monophyletic": "" if mono is None else ("yes" if mono else "no"),
                     "interpretation": interpret(npres, sk["gains"], sk["losses"], mono)})
    gl = pd.DataFrame(rows)
    mio.write_tsv_atomic(gl, os.path.join(args.outdir, "family_gain_loss.tsv"))
    print("  stats: family_gain_loss (%d families; %d singletons; %d with >= 2 gains)"
          % (len(gl), int((gl["n_present_genomes"] == 1).sum()) if len(gl) else 0,
             int((gl["gains"] >= 2).sum()) if len(gl) else 0))
    if len(gl):
        fig, ax = plt.subplots(figsize=(4.8, 3.4))
        bins = gains_hist_bins(gl["gains"])
        ax.hist(gl["gains"], bins=bins, color=COL["blue"], edgecolor=COL["dark"])
        ax.set_xticks(range(0, int(gl["gains"].max()) + 1))
        ax.set_xlabel("gains on the host tree (Sankoff; root state %s)" % args.root_state)
        ax.set_ylabel("island families")
        ax.set_title("Acquisition events per island family (%d families, %d singletons)"
                     % (len(gl), int((gl["n_present_genomes"] == 1).sum())), fontsize=8)
        save(fig, args.outdir, "cmp_phylo_gains_hist")
    draw_tree_with_families(tree, P, gl, args.outdir, top=args.top_families)
    codiv_rows = codivergence(args, tree, P)
    info = [("tree", os.path.abspath(args.tree)), ("root", root_desc), ("root_children", root_children),
            ("multifurcating_nodes", n_poly), ("root_state_mode", args.root_state), ("n_tips_used", len(tips)),
            ("n_families", len(gl)), ("n_codivergence_tests", codiv_rows)] + [("note", n) for n in notes]
    mio.write_tsv_atomic(pd.DataFrame(info, columns=["key", "value"]), os.path.join(args.outdir, "phylo_info.tsv"))
    print("done. -> %s" % args.outdir)
    return 0


def codivergence(args, tree, P):
    if not (args.within_family_ani and os.path.isfile(args.within_family_ani)):
        print("  (codivergence skipped: no --within-family-ani)", file=sys.stderr)
        return 0
    w = mio.read_tsv(args.within_family_ani)
    need = {"island_uid_a", "island_uid_b", "accession_a", "accession_b", "ANI", "family_id"}
    if not need.issubset(w.columns):
        raise ValueError("within-family ANI table lacks %s (written by the fixed cluster_islands.py; tables keyed by "
                         "bare island_id carry wrong accessions, CS-00)" % sorted(need - set(w.columns)))
    w["ANI"] = pd.to_numeric(w["ANI"], errors="coerce")
    for c in ("accession_a", "accession_b"):
        w[c] = w[c].map(mio.norm_acc)
    Dpat = patristic(tree)
    rows, sx, sy = [], [], []
    for fid in P.columns:
        carriers = sorted(P.index[P[fid] == 1])
        m = len(carriers)
        if m < args.min_carriers:
            continue
        sub = w[(w["family_id"] == fid) & (w["accession_a"] != w["accession_b"])
                & w["accession_a"].isin(carriers) & w["accession_b"].isin(carriers)]
        g = (sub.assign(pair=[tuple(sorted(x)) for x in zip(sub["accession_a"], sub["accession_b"])])
             .groupby("pair")["ANI"].agg(lambda s: np.nan if s.isna().any() else float(np.mean(100.0 - s))))
        ix = {a: i for i, a in enumerate(carriers)}
        DI = np.full((m, m), np.nan); np.fill_diagonal(DI, 0.0)
        for (a, b), v in g.items():
            DI[ix[a], ix[b]] = DI[ix[b], ix[a]] = v
        n_missing = int(np.isnan(DI[np.triu_indices(m, 1)]).sum())
        min_p = max(1.0 / math.factorial(m), 1.0 / (args.perm + 1))
        row = {"family_id": fid, "n_carriers": m, "n_genome_pairs": m * (m - 1) // 2,
               "n_pairs_without_ani": n_missing, "mantel_r": np.nan, "p_perm": np.nan,
               "alternative": "greater (r > 0)", "permutations": args.perm, "min_attainable_p": min_p}
        if n_missing:
            row["interpretation"] = "inconclusive (%d of %d genome pairs lack an ANI; not imputed)" % (
                n_missing, row["n_genome_pairs"])
            rows.append(row)
            continue
        DH = np.zeros((m, m))
        for i in range(m):
            for j in range(i + 1, m):
                DH[i, j] = DH[j, i] = Dpat[(carriers[i], carriers[j])]
        r = stats.mantel(DH, DI, permutations=args.perm, alternative="greater", seed=args.seed)
        row.update({"mantel_r": r["r"], "p_perm": r["p"]})
        rows.append(row)
        iu = np.triu_indices(m, 1)
        sx += list(DH[iu]); sy += list(DI[iu])
    if not rows:
        print("  (codivergence: no family with >= %d carriers)" % args.min_carriers, file=sys.stderr)
        return 0
    preset = [r.get("interpretation", "") for r in rows]
    cd = pd.DataFrame(rows).drop(columns=["interpretation"], errors="ignore")
    cd["q_BH"] = stats.bh(cd["p_perm"].values)
    lab = []
    for pre, r in zip(preset, cd.itertuples()):
        if pre:
            lab.append(pre)
        elif np.isfinite(r.q_BH) and r.q_BH < args.alpha:
            lab.append("codivergence-consistent (positive host-island distance association)")
        elif r.min_attainable_p > args.alpha:
            lab.append("inconclusive (underpowered: %d carriers, minimum attainable p %.3g)" % (r.n_carriers,
                                                                                               r.min_attainable_p))
        else:
            lab.append("inconclusive (no significant association)")
    cd["interpretation"] = lab
    mio.write_tsv_atomic(cd, os.path.join(args.outdir, "cophylogeny_codivergence.tsv"))
    print("  stats: cophylogeny_codivergence (%d families, %d tested)" % (len(cd), int(cd["p_perm"].notna().sum())))
    if sx:
        fig, ax = plt.subplots(figsize=(4.6, 3.6))
        ax.scatter(sx, sy, s=12, color=COL["teal"], alpha=0.5)
        ax.set_xlabel("host patristic distance"); ax.set_ylabel("island distance (100 - ANI)")
        ax.set_title("Island vs host distance within families (%d tested)" % int(cd["p_perm"].notna().sum()))
        save(fig, args.outdir, "cmp_phylo_codivergence")
    return int(cd["p_perm"].notna().sum())


def draw_tree_with_families(tree, P, gl, outdir, top=12):
    leaves = list(tree.leaf_node_iter())
    yof = {id(lf): i for i, lf in enumerate(leaves)}
    x = {}
    for n in tree.preorder_node_iter():
        x[id(n)] = 0.0 if n.parent_node is None else x[id(n.parent_node)] + (n.edge.length or 0.0)
    y = {}
    for n in tree.postorder_node_iter():
        y[id(n)] = yof[id(n)] if n.is_leaf() else float(np.mean([y[id(c)] for c in n.child_nodes()]))
    order_f = gl.sort_values("n_present_genomes", ascending=False)["family_id"].tolist()[:top] if len(gl) else []
    maxd = max(x.values()) or 1.0
    fig, ax = plt.subplots(figsize=(7.5, max(3, 0.32 * len(leaves) + 1)))
    for n in tree.preorder_node_iter():
        if n.parent_node is not None:
            ax.plot([x[id(n.parent_node)], x[id(n)]], [y[id(n)], y[id(n)]], color=COL["dark"], lw=0.8)
        if not n.is_leaf():
            ys = [y[id(c)] for c in n.child_nodes()]
            ax.plot([x[id(n)], x[id(n)]], [min(ys), max(ys)], color=COL["dark"], lw=0.8)
    for lf in leaves:
        ax.text(maxd * 1.005, yof[id(lf)], " " + lf.taxon.label, va="center", fontsize=6)
    xstep = maxd * 0.06
    for fi, fid in enumerate(order_f):
        xx = maxd * 1.2 + fi * xstep
        for lf in leaves:
            on = P.loc[lf.taxon.label, fid] == 1 if lf.taxon.label in P.index else False
            ax.scatter(xx, yof[id(lf)], s=18, color=COL["green"] if on else "#EEEEEE", edgecolor=COL["dark"],
                       linewidth=0.2)
        ax.text(xx, len(leaves) - 0.3, fid.replace("fam_", "f"), rotation=90, fontsize=5, va="bottom", ha="center")
    ax.set_ylim(-1, len(leaves) + 1); ax.set_yticks([]); ax.set_xlabel("branch length")
    ax.set_title("Host tree with island-family presence (top %d families)" % len(order_f))
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    save(fig, outdir, "cmp_phylo_tree_families")


def selftest():
    t = read_tree("((A:1,B:1):1,(C:1,(D:1,E:1):1):1);", is_text=True)
    g = sankoff(t, {"A": 1, "B": 1})
    assert (g["gains"], g["losses"]) == (1, 0), g
    assert sankoff(t, {"A": 1, "D": 1})["gains"] == 2
    star = read_tree("(A:1,B:1,C:1,D:1);", is_text=True)
    s = sankoff(star, {"A": 1, "B": 1})
    assert s["min_changes"] == 2 and s["gains"] + s["losses"] == 2, s
    allp = sankoff(t, {k: 1 for k in "ABCDE"})
    assert (allp["gains"], allp["stem_gain"]) == (1, True), allp
    assert sankoff(t, {k: 1 for k in "ABCDE"}, "free")["gains"] == 0
    dg, dl, mono = dollo(t, {"A": 1, "D": 1})
    assert dg == 1 and dl >= 1 and mono is False
    D = patristic(t)
    assert abs(D[("A", "C")] - 4.0) < 1e-9
    print("SELFTEST PASS (Sankoff exact on a star tree; stem gain for all-present; Dollo; patristic)")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="host phylogeny in Newick")
    ap.add_argument("--family-matrix")
    ap.add_argument("--within-family-ani", default="", help="within_family_ani.tsv (cluster_islands.py)")
    ap.add_argument("--genome-table", default="", help="analysed universe (island_summary_per_genome.tsv)")
    ap.add_argument("--root", default="as-is", help="as-is | midpoint | outgroup:<tip>")
    ap.add_argument("--root-state", choices=["absent", "free"], default="absent")
    ap.add_argument("--min-carriers", type=int, default=4)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--outdir", default="results/compare/phylo")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--top-families", type=int, default=12)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.tree or not args.family_matrix:
        ap.error("--tree and --family-matrix required (or --selftest)")
    return run(args)


def _run():
    try:
        mstatus.run_main(main)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
