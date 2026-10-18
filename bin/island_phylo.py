#!/usr/bin/env python3
"""
island_phylo.py
===============

Put the islands on the host phylogeny and ask how they got there.

Given a host tree (Newick) and the island-family presence/absence matrix:

1. Gain/loss reconstruction per family. Fitch parsimony (root assumed island-absent)
   counts gains (0->1) and losses (1->0) on the tree; Dollo parsimony (gain once, lose
   many) gives the conservative single-origin count. A family whose carriers are
   monophyletic / has one Fitch gain = a single, vertically inherited acquisition; a
   family with several Fitch gains = candidate recurrent horizontal acquisition.

2. Codivergence per family (Hommola et al. 2009). For families carried by >=4 genomes,
   correlate host patristic distance with island sequence distance (1 - ANI/100, from
   cluster_islands' within_family_ani.tsv) across genome pairs, with a permutation test.
   A positive correlation = islands diverge with their hosts (codivergence / vertical);
   ~zero = island similarity is independent of host relatedness (horizontal transfer).

Outputs (--outdir): family_gain_loss.tsv, cophylogeny_codivergence.tsv, and figures
  cmp_phylo_tree_families (host tree with the top families' presence painted),
  cmp_phylo_gains_hist, cmp_phylo_codivergence (PNG + editable SVG).

The host tree should be a core-gene ML tree you supply; the pipeline's Mash UPGMA
(genome_distance.py) is a distance proxy that can be passed here but is not a substitute.

Self-test:  python3 island_phylo.py --selftest
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "dark": "#333333"}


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


# ------------------------------------------------------------- Newick parser
class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name=None, length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None


def parse_newick(s):
    s = s.strip()
    if s.endswith(";"):
        s = s[:-1]
    pos = [0]

    def read_clade():
        node = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                child = read_clade()
                child.parent = node
                node.children.append(child)
                if pos[0] < len(s) and s[pos[0]] == ",":
                    pos[0] += 1
                    continue
                break
            if pos[0] < len(s) and s[pos[0]] == ")":
                pos[0] += 1
        # label (read up to the next structural char; ':' is kept so length parses)
        start = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ",();":
            pos[0] += 1
        token = s[start:pos[0]]
        if ":" in token:
            nm, _, ln = token.partition(":")
            node.name = nm.strip().strip("'\"") or node.name
            try:
                node.length = float(ln)
            except ValueError:
                node.length = 0.0
        elif token:
            node.name = token.strip().strip("'\"")
        return node

    return read_clade()


def tips(node):
    out = []
    stack = [node]
    while stack:
        n = stack.pop()
        if n.children:
            stack.extend(n.children)
        else:
            out.append(n)
    return out


def postorder(node):
    out = []
    stack = [(node, False)]
    while stack:
        n, visited = stack.pop()
        if visited:
            out.append(n)
        else:
            stack.append((n, True))
            for c in n.children:
                stack.append((c, False))
    return out


def patristic(root):
    """tip-name -> tip-name distance dict via ancestor cumulative distances."""
    anc = {}                          # node -> list of (ancestor, dist_from_node_up_to_ancestor)
    for n in postorder(root):
        pass
    # cumulative distance from root
    droot = {}
    order = []
    stack = [(root, 0.0)]
    while stack:
        n, d = stack.pop()
        droot[id(n)] = d
        order.append(n)
        for c in n.children:
            stack.append((c, d + (c.length or 0.0)))
    # ancestor sets with depth for LCA
    depth = {}
    parent = {}
    for n in order:
        parent[id(n)] = n.parent
    tps = tips(root)
    # precompute ancestor chains
    chains = {}
    for t in tps:
        chain = []
        x = t
        while x is not None:
            chain.append(x)
            x = x.parent
        chains[t.name] = chain
    D = {}
    for i in range(len(tps)):
        for j in range(i + 1, len(tps)):
            a, b = tps[i].name, tps[j].name
            sa = set(id(x) for x in chains[a])
            lca = None
            for x in chains[b]:
                if id(x) in sa:
                    lca = x
                    break
            d = (droot[id(tps[i])] - droot[id(lca)]) + (droot[id(tps[j])] - droot[id(lca)])
            D[(a, b)] = D[(b, a)] = d
    return D, tps


# ------------------------------------------------------------- parsimony
def fitch(root, state_of):
    """state_of: tipname->0/1. Returns (gains, losses, min_changes)."""
    down = {}
    changes = 0
    for n in postorder(root):
        if not n.children:
            down[id(n)] = {state_of.get(n.name, 0)}
        else:
            sets = [down[id(c)] for c in n.children]
            inter = set.intersection(*sets)
            if inter:
                down[id(n)] = inter
            else:
                down[id(n)] = set.union(*sets)
                changes += 1
    # up-pass, root prefers absent (0)
    state = {}
    gains = losses = 0
    for n in [x for x in reversed(postorder(root))]:        # preorder
        if n.parent is None:
            state[id(n)] = 0 if 0 in down[id(n)] else 1
        else:
            ps = state[id(n.parent)]
            state[id(n)] = ps if ps in down[id(n)] else (0 if 0 in down[id(n)] else 1)
            if state[id(n)] != ps:
                if ps == 0 and state[id(n)] == 1:
                    gains += 1
                elif ps == 1 and state[id(n)] == 0:
                    losses += 1
    return gains, losses, changes


def subtree_tips(node):
    return set(t.name for t in tips(node))


def dollo(root, state_of):
    """gain once at MRCA of present tips; losses = all-absent maximal subtrees within.
    Returns (gains, losses, monophyletic)."""
    present = {t.name for t in tips(root) if state_of.get(t.name, 0) == 1}
    if not present:
        return 0, 0, None
    # MRCA of present tips
    tps = {t.name: t for t in tips(root)}
    chains = []
    for nm in present:
        chain = []
        x = tps[nm]
        while x is not None:
            chain.append(x); x = x.parent
        chains.append(chain)
    common = set(id(x) for x in chains[0])
    for ch in chains[1:]:
        common &= set(id(x) for x in ch)
    mrca = None
    for x in chains[0]:
        if id(x) in common:
            mrca = x
            break
    mrca_tips = subtree_tips(mrca)
    monophyletic = (mrca_tips == present)
    # count maximal all-absent subtrees under mrca
    losses = 0
    stack = list(mrca.children)
    while stack:
        n = stack.pop()
        st = subtree_tips(n)
        if st and st.isdisjoint(present):
            losses += 1                       # one loss on this stem
        elif n.children:
            stack.extend(n.children)
        # if leaf and present, nothing
    return 1, losses, monophyletic


def mantel(D1, D2, perm=999, seed=0):
    n = len(D1)
    iu = np.triu_indices(n, 1)
    x, y = D1[iu], D2[iu]
    if x.std() == 0 or y.std() == 0 or len(x) < 3:
        return float("nan"), float("nan")
    r = np.corrcoef(x, y)[0, 1]
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(perm):
        p = rng.permutation(n)
        yp = D2[np.ix_(p, p)][iu]
        if abs(np.corrcoef(x, yp)[0, 1]) >= abs(r):
            ge += 1
    return r, ge / (perm + 1)


# ------------------------------------------------------------- run
def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    root = parse_newick(open(args.tree).read())
    Dpat, tps = patristic(root)
    tipnames = [t.name for t in tps]
    fam = pd.read_csv(args.family_matrix, sep="\t")
    accs = [c for c in fam.columns if c != "family_id"]
    shared = [a for a in accs if a in set(tipnames)]
    miss = [a for a in accs if a not in set(tipnames)]
    if miss:
        sys.stderr.write("  NOTE: %d genomes not in tree (ignored): %s%s\n"
                         % (len(miss), ",".join(miss[:5]), "..." if len(miss) > 5 else ""))
    if len(shared) < 3:
        sys.exit("fewer than 3 genomes overlap between tree and family matrix")
    fam_ids = fam["family_id"].tolist()
    Pdf = fam.set_index("family_id")[shared].astype(float).fillna(0)

    # ---- 1. gain/loss per family ----
    rows = []
    for fid in fam_ids:
        st = {a: int(Pdf.loc[fid, a]) for a in shared}
        npres = sum(st.values())
        if npres == 0:
            continue
        g, l, ch = fitch(root, st)
        dg, dl, mono = dollo(root, st)
        interp = ("single vertical acquisition" if (g <= 1 or mono)
                  else "recurrent / horizontal (%d independent gains)" % g)
        rows.append({"family_id": fid, "n_present_genomes": npres,
                     "fitch_gains": g, "fitch_losses": l, "fitch_min_changes": ch,
                     "dollo_gains": dg, "dollo_losses": dl,
                     "carriers_monophyletic": "" if mono is None else ("yes" if mono else "no"),
                     "interpretation": interp})
    gl = pd.DataFrame(rows)
    gl.to_csv(os.path.join(args.outdir, "family_gain_loss.tsv"), sep="\t", index=False)
    print("  stats: family_gain_loss (%d families; %d multi-gain)"
          % (len(gl), int((gl["fitch_gains"] > 1).sum()) if len(gl) else 0))

    # gains histogram
    if len(gl):
        fig, ax = plt.subplots(figsize=(4.6, 3.3))
        maxg = int(gl["fitch_gains"].max())
        ax.hist(gl["fitch_gains"], bins=range(1, maxg + 2), align="left",
                color=COL["blue"], edgecolor=COL["dark"])
        ax.set_xlabel("independent gains on host tree (Fitch)"); ax.set_ylabel("island families")
        ax.set_title("Acquisition events per island family")
        ax.set_xticks(range(1, maxg + 1))
        save(fig, args.outdir, "cmp_phylo_gains_hist")

    # ---- tree with top families painted ----
    draw_tree_with_families(root, Pdf, shared, gl, args.outdir, top=args.top_families)

    # ---- 2. codivergence (Hommola/Mantel) per family ----
    if args.within_family_ani and os.path.isfile(args.within_family_ani):
        ani = pd.read_csv(args.within_family_ani, sep="\t")
        crows = []
        scatter_x, scatter_y = [], []
        for fid in fam_ids:
            sub = ani[ani["family_id"] == fid] if "family_id" in ani.columns else ani.iloc[0:0]
            carriers = [a for a in shared if Pdf.loc[fid, a] == 1] if fid in Pdf.index else []
            carriers = sorted(set(carriers))
            if len(carriers) < 4 or sub.empty:
                continue
            idx = {a: i for i, a in enumerate(carriers)}
            m = len(carriers)
            anis = []
            DPar = np.full((m, m), np.nan)
            for _, r in sub.iterrows():
                a, b = r.get("accession_a"), r.get("accession_b")
                if a in idx and b in idx:
                    d = 1 - float(r["ANI"]) / 100.0
                    DPar[idx[a], idx[b]] = DPar[idx[b], idx[a]] = d
                    anis.append(d)
            if len(anis) < 3:
                continue
            fill = max(anis) if anis else 0.2
            DPar = np.where(np.isnan(DPar), fill, DPar)
            np.fill_diagonal(DPar, 0.0)
            DH = np.zeros((m, m))
            for i in range(m):
                for j in range(i + 1, m):
                    DH[i, j] = DH[j, i] = Dpat.get((carriers[i], carriers[j]), 0.0)
            r, p = mantel(DH, DPar, args.perm)
            if r == r:
                interp = "codivergence (vertical)" if (r > 0 and p < 0.05) else "no codivergence (horizontal/independent)"
                crows.append({"family_id": fid, "n_carriers": m, "mantel_r": round(r, 3),
                              "p_perm": p, "interpretation": interp})
                iu = np.triu_indices(m, 1)
                scatter_x += list(DH[iu]); scatter_y += list(DPar[iu])
        if crows:
            pd.DataFrame(crows).to_csv(os.path.join(args.outdir, "cophylogeny_codivergence.tsv"), sep="\t", index=False)
            print("  stats: cophylogeny_codivergence (%d families tested)" % len(crows))
            if scatter_x:
                fig, ax = plt.subplots(figsize=(4.6, 3.6))
                ax.scatter(scatter_x, scatter_y, s=12, color=COL["teal"] if "teal" in COL else COL["blue"], alpha=0.5)
                ax.set_xlabel("host patristic distance"); ax.set_ylabel("island distance (1 - ANI)")
                ax.set_title("Codivergence: island vs host distance")
                save(fig, args.outdir, "cmp_phylo_codivergence")
    else:
        sys.stderr.write("  (codivergence skipped: no --within-family-ani)\n")
    print("done. -> %s" % args.outdir)
    return 0


def draw_tree_with_families(root, Pdf, shared, gl, outdir, top=12):
    # tip y positions (order = tips() order), x = cumulative branch length
    tps = tips(root)
    yof = {t.name: i for i, t in enumerate(tps)}
    droot = {}
    stack = [(root, 0.0)]
    while stack:
        n, d = stack.pop()
        droot[id(n)] = d
        for c in n.children:
            stack.append((c, d + (c.length or 0.0)))
    # y of internal = mean of children y
    yval = {}
    for n in postorder(root):
        if not n.children:
            yval[id(n)] = yof[n.name]
        else:
            yval[id(n)] = np.mean([yval[id(c)] for c in n.children])
    # choose top families by carrier count
    if len(gl):
        order_f = gl.sort_values("n_present_genomes", ascending=False)["family_id"].tolist()[:top]
    else:
        order_f = []
    maxd = max(droot.values()) or 1.0
    fig, ax = plt.subplots(figsize=(7.5, max(3, 0.32 * len(tps) + 1)))
    # branches
    for n in postorder(root):
        if n.parent is not None:
            x0, x1 = droot[id(n.parent)], droot[id(n)]
            y = yval[id(n)]
            ax.plot([x0, x1], [y, y], color=COL["dark"], lw=0.8)
        if n.children:
            ys = [yval[id(c)] for c in n.children]
            ax.plot([droot[id(n)], droot[id(n)]], [min(ys), max(ys)], color=COL["dark"], lw=0.8)
    xstep = maxd * 0.06 if maxd else 0.06
    x_strip0 = maxd * 1.02
    for t in tps:
        ax.text(maxd * 1.005, yof[t.name], " " + t.name, va="center", fontsize=6)
    # family presence strip
    for fi, fid in enumerate(order_f):
        xx = x_strip0 + maxd * 0.18 + fi * xstep
        for t in tps:
            on = Pdf.loc[fid, t.name] == 1 if (fid in Pdf.index and t.name in shared) else False
            ax.scatter(xx, yof[t.name], s=18,
                       color=COL["green"] if on else "#EEEEEE",
                       edgecolor=COL["dark"], linewidth=0.2)
        ax.text(xx, len(tps) - 0.3, fid.replace("fam_", "f"), rotation=90, fontsize=5, va="bottom", ha="center")
    ax.set_ylim(-1, len(tps) + 1); ax.set_yticks([]); ax.set_xlabel("substitutions / site (branch length)")
    ax.set_title("Host phylogeny with island-family presence (top %d families)" % len(order_f))
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    save(fig, outdir, "cmp_phylo_tree_families")


def selftest():
    nwk = "((A:1,B:1):1,(C:1,(D:1,E:1):1):1);"
    root = parse_newick(nwk)
    assert sorted(t.name for t in tips(root)) == ["A", "B", "C", "D", "E"]
    Dp, _ = patristic(root)
    assert abs(Dp[("A", "B")] - 2.0) < 1e-9, Dp[("A", "B")]
    assert abs(Dp[("A", "C")] - 4.0) < 1e-9, Dp[("A", "C")]   # A->root(2) + root->C(2)
    # family present in A,B (a clade) -> 1 gain, monophyletic
    g, l, ch = fitch(root, {"A": 1, "B": 1, "C": 0, "D": 0, "E": 0})
    dg, dl, mono = dollo(root, {"A": 1, "B": 1, "C": 0, "D": 0, "E": 0})
    assert g == 1 and mono is True, (g, mono)
    # family present in A and D (not a clade) -> 2 gains under Fitch
    g2, _l2, _c2 = fitch(root, {"A": 1, "B": 0, "C": 0, "D": 1, "E": 0})
    assert g2 == 2, g2
    dg2, dl2, mono2 = dollo(root, {"A": 1, "B": 0, "C": 0, "D": 1, "E": 0})
    assert dg2 == 1 and dl2 >= 1 and mono2 is False, (dg2, dl2, mono2)
    # mantel sanity
    D1 = np.array([[0, 1, 2], [1, 0, 1.5], [2, 1.5, 0]])
    r, p = mantel(D1, D1, 99)
    assert abs(r - 1.0) < 1e-9
    print("SELFTEST PASS (clade=1 gain mono; A+D=2 gains, Dollo 1 gain %d losses)" % dl2)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="host phylogeny in Newick")
    ap.add_argument("--family-matrix")
    ap.add_argument("--within-family-ani", default="", help="within_family_ani.tsv (for codivergence)")
    ap.add_argument("--outdir", default="results/compare/phylo")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--top-families", type=int, default=12)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.tree or not args.family_matrix:
        ap.error("--tree and --family-matrix required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
