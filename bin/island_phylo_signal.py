#!/usr/bin/env python3
"""
island_phylo_signal.py  (idea 1)

Is carrying an integrated mobile element a property of a host LINEAGE, or is it scattered
across the tree? Map per-genome MGE load onto the GTDB archaeal species tree and test each
class's load for phylogenetic signal with Blomberg's K (permutation P) and Pagel's lambda
(likelihood-ratio P). Significant signal = closely related genomes resemble each other in
island load beyond chance, i.e. mobilome load is heritable along the archaeal tree.

The GTDB tree is large and not on disk here, so the real run needs --tree (GTDB ar53.tree,
R232). The statistics are exercised by --selftest on a simulated tree (Brownian trait -> high,
significant signal; i.i.d. trait -> none), so the maths is verified before you point it at the
real tree.

Inputs:
  --tree    GTDB ar53 tree (newick); tip labels like RS_GCF_x / GB_GCA_x are matched by accession
  --counts  per_genome_class_counts.tsv
  --meta    ar53_metadata_r232.tsv (optional; for islands-per-Mb)
Outputs (--outdir island_analysis/extra_analyses/phylo_signal):
  phylo_signal_stats.tsv, per_tip_load.tsv, fig_ps_01_signal_by_class.{png,svg}

Run (real):  python3 island_phylo_signal.py --tree gtdb_ar53_r232.tree
Self-test:   python3 island_phylo_signal.py --selftest
"""
import argparse, os, re, sys, warnings
import numpy as np
import pandas as pd
from scipy import optimize, stats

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
COL = {"plasmid": "#0072B2", "virus": "#D55E00", "ICE": "#009E73", "total": "#7E57C2", "grey": "#999999", "dark": "#222222"}
CLASSES = ["plasmid", "virus", "ICE", "phage_plasmid", "other"]


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    return m.group(1) if m else (re.search(r"(\d{6,}\.\d+)", a).group(1) if re.search(r"(\d{6,}\.\d+)", a) else None)


def vcv_from_tree(tree):
    """Variance-covariance matrix C (root-to-MRCA shared path) for the tree's leaves.
    Returns (C, leaf_labels). Works for non-ultrametric trees."""
    import dendropy
    leaves = tree.leaf_nodes()
    idx = {lf: i for i, lf in enumerate(leaves)}
    n = len(leaves)
    # depth from root for every node (preorder)
    depth = {}
    for node in tree.preorder_node_iter():
        el = node.edge.length or 0.0
        el = max(el, 0.0)
        depth[node] = el if node.parent_node is None else depth[node.parent_node] + el
    C = np.zeros((n, n))
    # postorder: each node returns array of descendant leaf indices; pairs across child blocks
    # have their MRCA at this node -> covariance = depth[node]
    desc = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            desc[node] = np.array([idx[node]], dtype=int)
            C[idx[node], idx[node]] = depth[node]
            continue
        blocks = [desc[c] for c in node.child_nodes()]
        d = depth[node]
        for a in range(len(blocks)):
            for b in range(a + 1, len(blocks)):
                ia = blocks[a]; ib = blocks[b]
                C[np.ix_(ia, ib)] = d
                C[np.ix_(ib, ia)] = d
        desc[node] = np.concatenate(blocks) if blocks else np.array([], dtype=int)
    labels = [lf.taxon.label if lf.taxon else str(i) for i, lf in enumerate(leaves)]
    return C, labels


def blombergK(C, x, nperm=999, seed=0):
    """Blomberg's K + permutation P (Cinv fixed; permute trait among tips)."""
    n = len(x)
    Cr = C + np.eye(n) * (np.trace(C) / n) * 1e-6
    Cinv = np.linalg.inv(Cr)
    o = np.ones(n)
    oCo = o @ Cinv @ o

    def ratio(v):
        a = (o @ Cinv @ v) / oCo
        u = v - a
        mse = (u @ Cinv @ u) / (n - 1)
        mse0 = (u @ u) / (n - 1)
        return mse0 / mse if mse > 0 else np.nan

    E = (np.trace(C) - n / oCo) / (n - 1)
    K = ratio(x) / E
    rng = np.random.default_rng(seed)
    obs = ratio(x)
    perm = np.array([ratio(rng.permutation(x)) for _ in range(nperm)])
    p = (np.sum(perm >= obs) + 1) / (nperm + 1)
    return K, p


def pagelLambda(C, x):
    """Pagel's lambda MLE + LR test vs lambda=0."""
    n = len(x)
    o = np.ones(n)
    diag = np.diag(np.diag(C))
    off = C - diag

    def negll(lam):
        Cl = diag + lam * off + np.eye(n) * (np.trace(C) / n) * 1e-6
        try:
            L = np.linalg.cholesky(Cl)
        except np.linalg.LinAlgError:
            return 1e12
        logdet = 2 * np.sum(np.log(np.diag(L)))
        Cinv = np.linalg.inv(Cl)
        a = (o @ Cinv @ x) / (o @ Cinv @ o)
        u = x - a
        s2 = (u @ Cinv @ u) / n
        if s2 <= 0:
            return 1e12
        return 0.5 * (n * np.log(2 * np.pi) + n * np.log(s2) + logdet + n)

    res = optimize.minimize_scalar(negll, bounds=(0, 1), method="bounded")
    lam = float(res.x)
    ll1 = -negll(lam)
    ll0 = -negll(1e-9)
    stat = 2 * (ll1 - ll0)
    p = float(stats.chi2.sf(stat, 1))
    return lam, p


def analyse(C, labels, load, outdir, nperm=999):
    os.makedirs(outdir, exist_ok=True)
    lab2i = {l: i for i, l in enumerate(labels)}
    load = load[load["tip"].isin(lab2i)].copy()
    keep = [lab2i[t] for t in load["tip"]]
    Csub = C[np.ix_(keep, keep)]
    rows = []
    traits = [c for c in ["total"] + CLASSES if c in load.columns]
    for tr in traits:
        x = np.log1p(load[tr].astype(float).values)
        if np.nanstd(x) == 0 or len(x) < 10:
            continue
        K, pK = blombergK(Csub, x, nperm=nperm)
        lam, pL = pagelLambda(Csub, x)
        rows.append(dict(trait=tr, n_tips=len(x), blomberg_K=round(K, 4), K_p=pK,
                         pagel_lambda=round(lam, 4), lambda_p=pL))
    stt = pd.DataFrame(rows)
    stt.to_csv(os.path.join(outdir, "phylo_signal_stats.tsv"), sep="\t", index=False)
    load.to_csv(os.path.join(outdir, "per_tip_load.tsv"), sep="\t", index=False)

    # figure: lambda per trait with significance
    if len(stt):
        fig, ax = plt.subplots(figsize=(5.8, 3.6))
        order = stt.sort_values("pagel_lambda")
        yp = np.arange(len(order))
        cols = [COL.get(t, COL["total"]) for t in order["trait"]]
        ax.barh(yp, order["pagel_lambda"], color=cols, edgecolor=COL["dark"], linewidth=0.4)
        for i, (_, r) in enumerate(order.iterrows()):
            star = "***" if r["lambda_p"] < 0.001 else "**" if r["lambda_p"] < 0.01 else "*" if r["lambda_p"] < 0.05 else "ns"
            ax.text(r["pagel_lambda"] + 0.01, i, f"K={r['blomberg_K']:.2f} {star}", va="center", fontsize=7)
        ax.set_yticks(yp); ax.set_yticklabels(order["trait"])
        ax.set_xlabel("Pagel's λ (0 = no signal, 1 = Brownian)")
        ax.set_xlim(0, 1.15)
        ax.set_title("Phylogenetic signal in MGE load across the archaeal tree")
        save(fig, outdir, "fig_ps_01_signal_by_class")
    print("== phylogenetic signal ==")
    print(stt.to_string(index=False) if len(stt) else "no traits with variance")
    print(f"figures + tables -> {outdir}")
    return stt


def run(tree_path, counts, meta, outdir, nperm=999):
    import dendropy
    pg = pd.read_csv(counts, sep="\t")
    for c in CLASSES:
        if c not in pg.columns:
            pg[c] = 0
    pg["total"] = pg[CLASSES].sum(axis=1)
    pg["nkey"] = pg["accession"].map(nkey)
    tree = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    C, labels = vcv_from_tree(tree)
    # match tips to genomes by nkey
    lab_nk = {l: nkey(l) for l in labels}
    nk2lab = {v: k for k, v in lab_nk.items() if v}
    pg["tip"] = pg["nkey"].map(nk2lab)
    matched = pg.dropna(subset=["tip"])
    sys.stderr.write(f"[phylo signal] tree tips {len(labels)}; matched island genomes {len(matched)}\n")
    load = matched[["tip", "total"] + CLASSES].copy()
    return analyse(C, labels, load, outdir, nperm=nperm)


def selftest():
    import dendropy, random
    rng = np.random.default_rng(0)
    pyrng = random.Random(0)
    taxa = dendropy.TaxonNamespace([f"GB_GCA_{i:09d}.1" for i in range(120)])
    tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.4,
                                                      taxon_namespace=taxa, num_extant_tips=120, rng=pyrng)
    for e in tree.edges():
        if e.length is None:
            e.length = 0.0
    C, labels = vcv_from_tree(tree)
    n = len(labels)
    L = np.linalg.cholesky(C + np.eye(n) * 1e-6)
    bm = L @ rng.standard_normal(n)          # Brownian trait -> strong signal
    iid = rng.standard_normal(n)             # no signal
    Kb, pKb = blombergK(C, bm, nperm=499)
    lamb, pLb = pagelLambda(C, bm)
    Ki, pKi = blombergK(C, iid, nperm=499)
    lami, pLi = pagelLambda(C, iid)
    assert lamb > 0.5 and pLb < 0.05, (lamb, pLb)
    assert lami < 0.6 and pLi > 0.01, (lami, pLi)
    assert Kb > Ki, (Kb, Ki)
    # end-to-end via analyse
    load = pd.DataFrame({"tip": labels, "total": np.maximum(0, np.round(np.expm1(bm - bm.min()))).astype(int)})
    for c in CLASSES:
        load[c] = rng.integers(0, 3, n)
    import tempfile
    d = tempfile.mkdtemp()
    stt = analyse(C, labels, load, os.path.join(d, "out"), nperm=199)
    assert os.path.exists(os.path.join(d, "out", "fig_ps_01_signal_by_class.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="GTDB ar53 tree (newick) — required for the real run")
    ap.add_argument("--counts", default="island_analysis/analysis/per_genome_class_counts.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/phylo_signal")
    ap.add_argument("--nperm", type=int, default=999)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.tree:
        run(a.tree, a.counts, a.meta, a.outdir, nperm=a.nperm)
    else:
        sys.exit("Provide --tree (GTDB ar53.tree) for the real run, or --selftest to verify the maths.")
