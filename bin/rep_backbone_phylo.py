#!/usr/bin/env python3
"""
rep_backbone_phylo.py  (idea 9)

Two evolutionary views of the plasmid set that need cluster-scale compute (HMMER/MAFFT/
FastTree and an all-vs-all skani), so the heavy steps run on your machine and this script
provides: a documented command pipeline (--prepare), and verified ingest+analysis+plot paths
for the results (--tree, --skani). The defensible cores (tree label-assortativity, network
community detection, cross-taxon edge tabulation) are exercised by --selftest.

(A) Rep/MOB protein phylogeny  [--tree rep.nwk --annot annot.tsv]
    Do island replication/mobilization proteins form novel archaeal clades, or do they
    intersperse with the 799 reference-plasmid Rep/MOB proteins? Reads a protein tree and a
    label->(source, host_phylum, rep_family) table, then measures source assortativity (mean
    nearest-neighbour same-source rate vs a label-permutation null) and, per island tip, the
    fraction of its k nearest neighbours that are island (high = island-only Rep lineage).

(B) Backbone-sharing network  [--skani allvall.tsv --annot annot.tsv]
    Nodes = the ~166 likely plasmids + 799 reference; edges = skani ANI>=--ani over AF>=--af
    (backbone-level relatedness). Greedy-modularity communities; edges that join different host
    genera/families are tabulated as candidate backbone-exchange (HGT) links.

Outputs (--outdir island_analysis/extra_analyses/rep_backbone):
  rep_assortativity.tsv, rep_island_neighbour_fraction.tsv, fig_rb_01_rep_tree.{png,svg}
  backbone_edges_cross_taxon.tsv, backbone_communities.tsv, fig_rb_02_backbone_network.{png,svg}

Prepare the heavy inputs:  python3 rep_backbone_phylo.py --prepare --outdir extra/rep_backbone
Self-test:                 python3 rep_backbone_phylo.py --selftest
"""
import argparse, os, re, sys, warnings, itertools
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
warnings.filterwarnings("ignore")
PAL = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#7E57C2", "#999999",
       "#117733", "#882255", "#44AA99", "#332288"]
COL = {"island": "#D55E00", "reference": "#0072B2", "dark": "#222222", "grey": "#999999"}

PREPARE_SH = r"""#!/usr/bin/env bash
# rep_backbone_phylo.py --prepare : heavy inputs for idea 9. Run on a machine with
# hmmer, mafft, FastTree (or iqtree), seqkit and skani installed.
set -euo pipefail
ISLAND_PROT=island_analysis/analysis/genomad/islands.renamed_annotate/islands.renamed_proteins.faa
REF_PROT=data/seqs/representative_plasmids_proteins.faa        # prodigal the 799 first if needed
REP_HMM=hmm/rep_mob.hmm                                        # Rep/Par/relaxase HMMs (e.g. PF01051,PF01446,PF03389,Pfam MOB, etc.)
OUT=island_analysis/extra_analyses/rep_backbone
mkdir -p "$OUT"

# (A) Rep/MOB phylogeny -------------------------------------------------------
cat "$ISLAND_PROT" "$REF_PROT" > "$OUT/all_proteins.faa"
hmmsearch --cut_ga --domtblout "$OUT/rep_hits.domtbl" "$REP_HMM" "$OUT/all_proteins.faa" > /dev/null
awk '!/^#/{print $1}' "$OUT/rep_hits.domtbl" | sort -u > "$OUT/rep_ids.txt"
seqkit grep -f "$OUT/rep_ids.txt" "$OUT/all_proteins.faa" > "$OUT/rep.faa"
mafft --auto --thread 8 "$OUT/rep.faa" > "$OUT/rep.aln"
FastTree "$OUT/rep.aln" > "$OUT/rep.nwk"          # protein tree
# build annot.tsv: label<TAB>source(island|reference)<TAB>host_phylum<TAB>rep_family
#   (join protein id -> island/plasmid -> GTDB host phylum; rep_family from the HMM that hit)

# (B) Backbone-sharing network ------------------------------------------------
cat island_analysis/analysis/sequences/islands_plasmid.fna data/seqs/representative_plasmids.fasta > "$OUT/nodes.fna"
skani triangle -t 8 --min-af 30 -i "$OUT/nodes.fna" > "$OUT/skani_allvall.tsv"   # or skani dist

echo "Now: python3 rep_backbone_phylo.py --tree $OUT/rep.nwk --annot $OUT/annot.tsv \\"
echo "                                   --skani $OUT/skani_allvall.tsv --outdir $OUT"
"""


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


# ---------------- (A) Rep/MOB tree ----------------
def patristic_matrix(tree):
    import dendropy
    pdm = tree.phylogenetic_distance_matrix()
    leaves = [l.taxon for l in tree.leaf_node_iter()]
    labels = [t.label for t in leaves]
    n = len(leaves)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = pdm.patristic_distance(leaves[i], leaves[j])
            D[i, j] = D[j, i] = d
    return D, labels


def rep_tree_analysis(tree_path, annot, outdir, k=5, nperm=999):
    import dendropy
    os.makedirs(outdir, exist_ok=True)
    tree = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    D, labels = patristic_matrix(tree)
    n = len(labels)
    a = annot.set_index("label")
    src = np.array([str(a["source"].get(l, "")) if l in a.index else "" for l in labels])
    # nearest-neighbour same-source rate (assortativity)
    nn = []
    for i in range(n):
        order = np.argsort(D[i])
        order = order[order != i][:k]
        same = np.mean([src[j] == src[i] for j in order]) if len(order) else np.nan
        nn.append(same)
    nn = np.array(nn, float)
    obs = np.nanmean(nn)
    rng = np.random.default_rng(0)
    perm = []
    for _ in range(nperm):
        s = rng.permutation(src)
        vals = []
        for i in range(n):
            order = np.argsort(D[i]); order = order[order != i][:k]
            vals.append(np.mean([s[j] == s[i] for j in order]))
        perm.append(np.nanmean(vals))
    perm = np.array(perm)
    p = (np.sum(perm >= obs) + 1) / (nperm + 1)
    pd.DataFrame([dict(metric="mean_kNN_same_source", k=k, observed=obs,
                       null_mean=float(perm.mean()), p=p, n=n)]).to_csv(
        os.path.join(outdir, "rep_assortativity.tsv"), sep="\t", index=False)
    # per island tip: fraction of kNN that are island
    isl_idx = [i for i in range(n) if src[i] == "island"]
    rows = []
    for i in isl_idx:
        order = np.argsort(D[i]); order = order[order != i][:k]
        frac = np.mean([src[j] == "island" for j in order]) if len(order) else np.nan
        rows.append(dict(label=labels[i], island_neighbour_fraction=frac))
    inf = pd.DataFrame(rows)
    inf.to_csv(os.path.join(outdir, "rep_island_neighbour_fraction.tsv"), sep="\t", index=False)

    # figure: simple tree with colored tips (if small) + neighbour-fraction hist
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), gridspec_kw={"width_ratios": [1.5, 1]})
    _draw_tree(axes[0], tree, src, labels)
    axes[0].set_title("Rep/MOB protein tree (tips: island vs reference)")
    if len(inf):
        axes[1].hist(inf["island_neighbour_fraction"].dropna(), bins=np.linspace(0, 1, 11),
                     color=COL["island"], edgecolor=COL["dark"])
        axes[1].axvline(np.mean(src == "island"), ls="--", color=COL["grey"],
                        label="baseline island fraction")
        axes[1].set_xlabel(f"island fraction among {k} nearest Rep neighbours")
        axes[1].set_ylabel("island Rep proteins")
        axes[1].set_title("Do island Reps cluster together?")
        axes[1].legend(fontsize=7, frameon=False)
    save(fig, outdir, "fig_rb_01_rep_tree")
    print("== Rep/MOB tree ==")
    print(f"source assortativity (mean {k}NN same-source): obs={obs:.3f} null={perm.mean():.3f} P={p:.3g}")
    if len(inf):
        print(f"island Reps with majority-island neighbours: {(inf['island_neighbour_fraction']>0.5).mean():.0%}")
    return obs, p


def _draw_tree(ax, tree, src, labels, max_tips=220):
    lab2src = dict(zip(labels, src))
    leaves = list(tree.leaf_node_iter())
    if len(leaves) > max_tips:
        ax.text(0.5, 0.5, f"tree has {len(leaves)} tips\n(label assortativity computed;\nfull tree omitted for clarity)",
                ha="center", va="center", transform=ax.transAxes, fontsize=9, color=COL["dark"])
        ax.axis("off")
        return
    tree.ladderize()
    y = {}
    order = [lf for lf in tree.leaf_node_iter()]
    for i, lf in enumerate(order):
        y[lf] = i
    depth = {}
    for node in tree.preorder_node_iter():
        el = node.edge.length or 0.0
        depth[node] = el if node.parent_node is None else depth[node.parent_node] + max(el, 0)
    for node in tree.postorder_node_iter():
        if not node.is_leaf():
            ys = [y[c] for c in node.child_nodes()]
            y[node] = np.mean(ys)
            for c in node.child_nodes():
                ax.plot([depth[node], depth[c]], [y[c], y[c]], "-", color=COL["grey"], lw=0.6)
            ax.plot([depth[node], depth[node]], [min(ys), max(ys)], "-", color=COL["grey"], lw=0.6)
    for lf in order:
        lab = lf.taxon.label if lf.taxon else ""
        c = COL.get(lab2src.get(lab, ""), COL["grey"])
        ax.plot(depth[lf], y[lf], "o", ms=3, color=c)
    ax.set_yticks([]); ax.set_xlabel("substitutions/site")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["island"], label="island"),
                       Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["reference"], label="reference")],
              fontsize=7, frameon=False, loc="lower right")


# ---------------- (B) backbone network ----------------
def parse_skani(path, ani_thr, af_thr):
    df = pd.read_csv(path, sep="\t")
    cols = {c.lower(): c for c in df.columns}
    def pick(*o):
        for x in o:
            if x in cols:
                return cols[x]
        return None
    qa, qb = pick("ref_file", "ref", "query_file", "query"), pick("query_file", "query", "ref_file", "ref")
    a = pick("ref_name", "ref", "ref_file"); b = pick("query_name", "query", "query_file")
    ani = pick("ani"); af1 = pick("align_fraction_ref", "af_ref", "align_fraction"); af2 = pick("align_fraction_query", "af_query")
    edges = []
    for _, r in df.iterrows():
        na = os.path.basename(str(r[a])); nb = os.path.basename(str(r[b]))
        if na == nb:
            continue
        an = float(r[ani]) if ani and pd.notna(r[ani]) else np.nan
        af = max([float(r[c]) for c in (af1, af2) if c and pd.notna(r[c])] or [np.nan])
        if an >= ani_thr and af >= af_thr:
            edges.append((na, nb, an, af))
    return edges


def backbone_network(skani_path, annot, outdir, ani_thr=80.0, af_thr=50.0):
    import networkx as nx
    os.makedirs(outdir, exist_ok=True)
    edges = parse_skani(skani_path, ani_thr, af_thr)
    G = nx.Graph()
    for na, nb, an, af in edges:
        G.add_edge(na, nb, ani=an, af=af)
    a = annot.set_index("label")
    def attr(node, col):
        nb = re.sub(r"\.(fa|fna|fasta)$", "", node)
        for key in (node, nb):
            if key in a.index:
                return str(a[col].get(key, ""))
        return ""
    for nnode in G.nodes():
        G.nodes[nnode]["source"] = attr(nnode, "source")
        G.nodes[nnode]["phylum"] = attr(nnode, "host_phylum")
        G.nodes[nnode]["genus"] = attr(nnode, "host_genus") if "host_genus" in a.columns else ""
        G.nodes[nnode]["family"] = attr(nnode, "host_family") if "host_family" in a.columns else ""
    comms = list(nx.algorithms.community.greedy_modularity_communities(G)) if G.number_of_edges() else []
    crow = []
    for ci, com in enumerate(comms):
        for nnode in com:
            crow.append(dict(node=nnode, community=ci, source=G.nodes[nnode]["source"],
                             host_phylum=G.nodes[nnode]["phylum"]))
    pd.DataFrame(crow).to_csv(os.path.join(outdir, "backbone_communities.tsv"), sep="\t", index=False)
    # cross-taxon edges
    xrow = []
    for u, v, dat in G.edges(data=True):
        gu, gv = G.nodes[u]["genus"], G.nodes[v]["genus"]
        fu, fv = G.nodes[u]["family"], G.nodes[v]["family"]
        if (gu and gv and gu != gv) or (fu and fv and fu != fv):
            xrow.append(dict(node_a=u, node_b=v, ani=dat["ani"], af=dat["af"],
                             genus_a=gu, genus_b=gv, family_a=fu, family_b=fv,
                             cross_family=int(bool(fu and fv and fu != fv))))
    xdf = pd.DataFrame(xrow)
    xdf.to_csv(os.path.join(outdir, "backbone_edges_cross_taxon.tsv"), sep="\t", index=False)

    # figure
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    if G.number_of_nodes():
        phyla = sorted(set(nx.get_node_attributes(G, "phylum").values()) - {""})
        cmap = {p: PAL[i % len(PAL)] for i, p in enumerate(phyla)}
        pos = nx.spring_layout(G, seed=1, k=0.5 / np.sqrt(max(G.number_of_nodes(), 1)))
        ncol = [cmap.get(G.nodes[n]["phylum"], COL["grey"]) for n in G.nodes()]
        nshape_isl = [n for n in G.nodes() if G.nodes[n]["source"] == "island"]
        nshape_ref = [n for n in G.nodes() if G.nodes[n]["source"] != "island"]
        nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.25, edge_color=COL["grey"])
        nx.draw_networkx_nodes(G, pos, nodelist=nshape_ref, node_color=[cmap.get(G.nodes[n]["phylum"], COL["grey"]) for n in nshape_ref],
                               node_shape="o", node_size=40, ax=ax, edgecolors=COL["dark"], linewidths=0.3)
        nx.draw_networkx_nodes(G, pos, nodelist=nshape_isl, node_color=[cmap.get(G.nodes[n]["phylum"], COL["grey"]) for n in nshape_isl],
                               node_shape="^", node_size=55, ax=ax, edgecolors=COL["dark"], linewidths=0.3)
        from matplotlib.lines import Line2D
        leg = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["grey"], label="reference (circle)"),
               Line2D([0], [0], marker="^", color="w", markerfacecolor=COL["grey"], label="island (triangle)")]
        leg += [Line2D([0], [0], marker="s", color="w", markerfacecolor=cmap[p], label=p) for p in phyla[:8]]
        ax.legend(handles=leg, fontsize=6.5, frameon=False, loc="upper left", ncol=2)
    ax.axis("off")
    ax.set_title(f"Backbone-sharing network (ANI≥{ani_thr}, AF≥{af_thr}); ^=island ○=reference, colour=host phylum")
    save(fig, outdir, "fig_rb_02_backbone_network")
    print("== backbone network ==")
    print(f"nodes {G.number_of_nodes()} edges {G.number_of_edges()} communities {len(comms)} "
          f"cross-taxon edges {len(xdf)}")
    return G, xdf


def selftest():
    import tempfile, dendropy, networkx as nx
    d = tempfile.mkdtemp()
    # (A) tree where island Reps form their own clade -> high assortativity
    nwk = "(((I1:0.1,I2:0.1):0.1,(I3:0.1,I4:0.1):0.1):0.3,((R1:0.1,R2:0.1):0.1,(R3:0.1,R4:0.1):0.1):0.3);"
    tp = os.path.join(d, "rep.nwk"); open(tp, "w").write(nwk)
    annot = pd.DataFrame({"label": ["I1", "I2", "I3", "I4", "R1", "R2", "R3", "R4"],
                          "source": ["island"] * 4 + ["reference"] * 4,
                          "host_phylum": ["Halobacteriota"] * 4 + ["Thermoproteota"] * 4,
                          "host_genus": ["G1", "G1", "G2", "G2", "G3", "G3", "G4", "G4"],
                          "host_family": ["F1", "F1", "F1", "F1", "F2", "F2", "F2", "F2"]})
    obs, p = rep_tree_analysis(tp, annot, os.path.join(d, "out"), k=3, nperm=199)
    assert obs > 0.7, obs   # island/reference Reps strongly assort
    # (B) skani: two within-genus clusters + one cross-genus edge
    sk = pd.DataFrame([
        ["I1.fna", "R1.fna", 99, 90, 90],   # cross-genus (G1 vs G3) backbone link
        ["I3.fna", "I4.fna", 97, 80, 82],   # within G2
        ["R3.fna", "R4.fna", 98, 85, 86],   # within G4
        ["I1.fna", "I2.fna", 40, 10, 12],   # below threshold -> dropped
    ], columns=["Ref_file", "Query_file", "ANI", "Align_fraction_ref", "Align_fraction_query"])
    skp = os.path.join(d, "sk.tsv"); sk.to_csv(skp, sep="\t", index=False)
    annot2 = annot.copy()
    annot2["label"] = ["I1", "I2", "I3", "I4", "R1", "R2", "R3", "R4"]
    G, xdf = backbone_network(skp, annot2, os.path.join(d, "out"), ani_thr=80, af_thr=50)
    assert G.number_of_edges() == 3, G.number_of_edges()
    assert len(xdf) >= 1   # the I1-R1 cross-genus edge detected
    assert os.path.exists(os.path.join(d, "out", "fig_rb_02_backbone_network.svg"))
    assert os.path.exists(os.path.join(d, "out", "fig_rb_01_rep_tree.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="Rep/MOB protein tree (newick)")
    ap.add_argument("--skani", help="skani all-vs-all table among likely plasmids + 799 reference")
    ap.add_argument("--annot", help="label<TAB>source<TAB>host_phylum[<TAB>host_genus<TAB>host_family]")
    ap.add_argument("--ani", type=float, default=80.0)
    ap.add_argument("--af", type=float, default=50.0)
    ap.add_argument("--knn", type=int, default=5)
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/rep_backbone")
    ap.add_argument("--prepare", action="store_true", help="write the heavy-compute shell pipeline and exit")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.prepare:
        os.makedirs(a.outdir, exist_ok=True)
        shp = os.path.join(a.outdir, "prepare_rep_backbone.sh")
        open(shp, "w").write(PREPARE_SH)
        os.chmod(shp, 0o755)
        print(f"wrote {shp} — run it on a machine with hmmer/mafft/FastTree/seqkit/skani, then re-run with --tree/--skani/--annot")
    else:
        if not (a.tree or a.skani):
            sys.exit("Provide --tree and/or --skani (+ --annot), or --prepare, or --selftest.")
        os.makedirs(a.outdir, exist_ok=True)
        annot = pd.read_csv(a.annot, sep="\t", dtype=str) if a.annot else pd.DataFrame(columns=["label", "source"])
        if a.tree:
            rep_tree_analysis(a.tree, annot, a.outdir, k=a.knn)
        if a.skani:
            backbone_network(a.skani, annot, a.outdir, ani_thr=a.ani, af_thr=a.af)
