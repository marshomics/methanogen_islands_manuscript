#!/usr/bin/env python3
"""
island_phylo_signal.py

Is carrying integrated mobile elements a property of host lineages? Island carriage of every analysed genome
(zero-island genomes included; EA-19) is mapped onto a host phylogeny and tested for phylogenetic signal:

  binary traits   carries any island; carries each MGE class (classes with >= --min-carriers carriers and
                  non-carriers): Fritz & Purvis' D (caper::phylo.d algorithm). P_random is the share of random
                  permutations of the trait with a sum of sister-clade differences <= the observed one (H0: D = 1,
                  no signal); P_brownian (descriptive) the share of Brownian-threshold simulations with a sum >= the
                  observed one (H0: D = 0).
  count trait     islands per genome, log1p-transformed: Blomberg's K (permutation P) and Pagel's lambda
                  (likelihood-ratio test of lambda = 0 against the 50:50 mixture of chi2(0) and chi2(1), because
                  lambda = 0 lies on the boundary; EA-22). Brownian statistics are an approximation for counts.
BH q values are computed over all tests in phylo_signal_stats.tsv.

Tips are matched to genome ids exactly first, then with the GTDB 'RS_'/'GB_' prefix removed, then by GCA/GCF
accession (EA-18); fewer than --min-tip-match of the analysed genomes matched is an error that lists them. The tree
is pruned to the matched genomes before any matrix is built (EA-21), and covariances are measured from the root of
the pruned tree (as ape::vcv after drop.tip). For K and lambda, genomes whose patristic distance is at most
--collapse-tol x tree height (identical genomes on zero-length branches) are merged into one tip carrying their mean
trait; no ridge is added to the covariance matrix, its condition number is reported, and K is always reported with
lambda (EA-20). D uses the full pruned tree (zero-length branches handled as the limit of caper's weights).

Inputs:  --tree NEWICK (host tree with genome-id tips, or a GTDB tree with accession tips)
         --genome-table GT (required)  --counts per_genome_class_counts.tsv (per-class traits)
Outputs (--outdir): phylo_signal_stats.tsv, per_tip_traits.tsv, tip_match_report.tsv, analysis_status.tsv,
         fig_ps_01_signal_by_trait.{png,svg}
Exit codes: 0 ok; 1 error (e.g. too few genomes matched to tips); 2 usage; 3 not applicable (fewer than
--min-tips matched genomes, or no testable trait).

Run:       island_phylo_signal.py --tree host.nwk --genome-table GT --counts PGCC --domain A --outdir OUT
Self-test: island_phylo_signal.py --selftest
"""
import argparse
import os
import re
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import optimize, stats as ss

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio, keys, stats, status  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
COL = {"blue": "#0072B2", "orange": "#D55E00", "green": "#009E73", "purple": "#7E57C2", "grey": "#999999",
       "dark": "#222222"}
TAG = "[phylo signal]"
DOMAIN_ADJ = {"A": "archaeal", "B": "bacterial", "M": "bacterial (code 4)", "G": "bacterial (code 25)"}
# MGE classifier class 'plasmid_score_only': geNomad plasmid score without plasmid replication/hallmark support. It is a
# provisional class of its own: tested like any carriage trait, flagged in the table and figure, never merged into
# 'plasmid'.
PROVISIONAL_DEFAULT = "plasmid_score_only"
NON_CLASS_COLS = {"accession", "genome", "genome_id", "total", "n_islands", "islands", "n_total", "island_uid",
                  "island_id", "status", "status_source"}
OUTPUT_FILES = ["phylo_signal_stats.tsv", "per_tip_traits.tsv", "tip_match_report.tsv", "analysis_status.tsv",
                "per_tip_load.tsv"]
OUTPUT_FIGS = ["fig_ps_01_signal_by_trait", "fig_ps_01_signal_by_class"]


# ------------------------------------------------------------------------------------------------ helpers
def log(msg):
    print(f"{TAG} {msg}", file=sys.stderr, flush=True)


def save_fig(fig, outdir, name):
    for ext in ("png", "svg"):
        fd, tmp = tempfile.mkstemp(prefix=".tmp_", suffix="." + ext, dir=outdir)
        os.close(fd)
        try:
            fig.savefig(tmp, format=ext)
            os.replace(tmp, os.path.join(outdir, f"{name}.{ext}"))
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
    plt.close(fig)


def clear_outputs(outdir):
    removed = 0
    for f in OUTPUT_FILES + [f"{n}.{e}" for n in OUTPUT_FIGS for e in ("png", "svg")]:
        p = os.path.join(outdir, f)
        if os.path.exists(p):
            os.unlink(p)
            removed += 1
    if removed:
        log(f"removed {removed} output file(s) of a previous run")


def write_status(outdir, info):
    rows = [(k, "" if v is None else str(v)) for k, v in info.items()]
    mio.write_tsv_atomic(pd.DataFrame(rows, columns=["key", "value"]), os.path.join(outdir, "analysis_status.tsv"))


# ---- genome-id resolution (identical copies in island_genome_ecology.py and island_marker_sensitivity.py;
#      tests/extra/test_shared_helpers.py keeps them in step)
_GTDB_PREFIX = re.compile(r"^(?:RS_|GB_)")
_ASM_RE = re.compile(r"(?<![A-Za-z0-9])GC[AF]_(\d{9})\.(\d+)")


def asm_key(x):
    """Assembly accession key 'digits.version' shared by GCA_/GCF_ twins, or None."""
    m = _ASM_RE.search(str(x))
    return f"{m.group(1)}.{m.group(2)}" if m else None


def resolve_ids(genomes, candidates, what="identifier"):
    """Map pipeline genome ids onto identifiers of another source (metadata keys, tree tip labels).

    Tried in order, each level only for genomes not matched at an earlier level: (1) identical after
    mi_common.io.norm_acc; (2) identical after removing a GTDB 'RS_'/'GB_' prefix; (3) the same assembly accession
    digits.version (GCA_/GCF_ twins). A genome that matches several candidates at its first matching level, or a
    candidate claimed by several genomes, raises ValueError. Returns {genome: (candidate, method)}.
    """
    cand = list(dict.fromkeys(str(c) for c in candidates))
    exact, strip, asm = {}, {}, {}
    for c in cand:
        n = mio.norm_acc(c)
        exact.setdefault(n, []).append(c)
        strip.setdefault(_GTDB_PREFIX.sub("", n), []).append(c)
        k = asm_key(n)
        if k:
            asm.setdefault(k, []).append(c)
    out, amb = {}, []
    for g in genomes:
        gn = mio.norm_acc(g)
        for method, table, key in (("exact", exact, gn), ("gtdb_prefix", strip, _GTDB_PREFIX.sub("", gn)),
                                   ("assembly_accession", asm, asm_key(gn))):
            if not key:
                continue
            hits = table.get(key, [])
            if len(hits) == 1:
                out[g] = (hits[0], method)
                break
            if len(hits) > 1:
                amb.append(f"{g} -> {hits[:3]} ({method})")
                break
    claimed = {}
    for g, (c, _m) in out.items():
        claimed.setdefault(c, []).append(g)
    multi = [f"{c} <- {gs[:3]}" for c, gs in claimed.items() if len(gs) > 1]
    if amb or multi:
        raise ValueError(f"ambiguous {what} matches: " + "; ".join((amb + multi)[:10]))
    return out


# ---- tree utilities (shared with island_marker_sensitivity.py: read_tree, tree_arrays)
def read_tree(path):
    import dendropy
    try:
        tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    except Exception as e:
        raise SystemExit(f"ERROR: cannot read tree {path}: {e}")
    labels = [lf.taxon.label if lf.taxon is not None else None for lf in tree.leaf_node_iter()]
    if any(lb is None or not str(lb).strip() for lb in labels):
        raise SystemExit(f"ERROR: {path}: tree has unlabelled tips")
    keys.assert_unique(labels, f"tip label in {os.path.basename(path)}")
    return tree


def tree_arrays(tree):
    """Postorder arrays of a dendropy tree: parent, children, branch length (root edge ignored), tip indices and
    labels. Negative or missing branch lengths become 0 (counted)."""
    nodes = list(tree.postorder_node_iter())
    idx = {id(nd): i for i, nd in enumerate(nodes)}
    n = len(nodes)
    parent = np.full(n, -1, dtype=int)
    blen = np.zeros(n)
    children = [[] for _ in range(n)]
    n_missing = n_negative = 0
    for i, nd in enumerate(nodes):
        if nd.parent_node is None:
            continue
        p = idx[id(nd.parent_node)]
        parent[i] = p
        children[p].append(i)
        el = nd.edge.length
        if el is None:
            n_missing += 1
            el = 0.0
        elif el < 0:
            n_negative += 1
            el = 0.0
        blen[i] = float(el)
    root = idx[id(tree.seed_node)]
    tips = np.array([i for i, nd in enumerate(nodes) if nd.is_leaf()], dtype=int)
    labels = [nodes[i].taxon.label for i in tips]
    depth = np.zeros(n)
    for i in range(n - 1, -1, -1):  # reverse postorder = preorder
        if parent[i] >= 0:
            depth[i] = depth[parent[i]] + blen[i]
    return {"parent": parent, "children": children, "blen": blen, "root": root, "tips": tips, "labels": labels,
            "depth": depth, "n_missing_length": n_missing, "n_negative_length": n_negative,
            "root_children": len(children[root])}


def vcv(A):
    """Phylogenetic covariance (shared root-to-MRCA path length) for the tips of tree_arrays A, from its root."""
    tips = A["tips"]
    pos = {t: k for k, t in enumerate(tips)}
    n = len(tips)
    C = np.zeros((n, n))
    desc = {}
    for i in range(len(A["parent"])):  # postorder
        ch = A["children"][i]
        if not ch:
            desc[i] = np.array([pos[i]])
            C[pos[i], pos[i]] = A["depth"][i]
            continue
        blocks = [desc.pop(c) for c in ch]
        d = A["depth"][i]
        for a in range(len(blocks)):
            for b in range(a + 1, len(blocks)):
                C[np.ix_(blocks[a], blocks[b])] = d
                C[np.ix_(blocks[b], blocks[a])] = d
        desc[i] = np.concatenate(blocks)
    return C


# ------------------------------------------------------------------------------------------------ statistics
def blomberg_k(C, x, nperm=999, rng=None):
    """Blomberg's K (phytools::phylosig formula) with a tip-permutation P. No ridge: C must be positive definite."""
    n = len(x)
    L = np.linalg.cholesky(C)                      # raises LinAlgError when C is singular
    Cinv = np.linalg.solve(L.T, np.linalg.solve(L, np.eye(n)))
    sCi = Cinv.sum()
    denom = (np.trace(C) - n / sCi) / (n - 1)

    def k_of(v):
        a = (Cinv @ v).sum() / sCi
        u = v - a
        return float((u @ u) / (u @ Cinv @ u)) / denom

    K = k_of(x)
    rng = rng or np.random.default_rng(0)
    perm = np.array([k_of(rng.permutation(x)) for _ in range(nperm)])
    p = (np.sum(perm >= K - 1e-12) + 1) / (nperm + 1)
    return K, float(p)


def pagel_lambda(C, x, grid=201):
    """Pagel's lambda in [0, 1] by maximum likelihood (grid + bounded refinement) and the LR test of lambda = 0
    referred to the 50:50 mixture of chi2(0) and chi2(1). Returns (lambda, logL, logL0, LR, P)."""
    n = len(x)
    D = np.diag(np.diag(C))
    off = C - D

    def loglik(lam):
        Cl = D + lam * off
        try:
            L = np.linalg.cholesky(Cl)
        except np.linalg.LinAlgError:
            return -np.inf
        z1 = np.linalg.solve(L, np.ones(n))
        zx = np.linalg.solve(L, x)
        a = (z1 @ zx) / (z1 @ z1)
        r = zx - a * z1
        s2 = (r @ r) / n
        if s2 <= 0:
            return -np.inf
        logdet = 2 * np.sum(np.log(np.diag(L)))
        return float(-0.5 * (n * np.log(2 * np.pi * s2) + logdet + n))

    lams = np.linspace(0, 1, grid)
    ll = np.array([loglik(v) for v in lams])
    k = int(np.nanargmax(ll))
    lo, hi = lams[max(k - 1, 0)], lams[min(k + 1, grid - 1)]
    best_l, best_ll = lams[k], ll[k]
    if hi > lo:
        res = optimize.minimize_scalar(lambda v: -loglik(v), bounds=(lo, hi), method="bounded",
                                       options={"xatol": 1e-6})
        if res.success and -res.fun > best_ll:
            best_l, best_ll = float(res.x), float(-res.fun)
    ll0 = loglik(0.0)
    lr = max(0.0, 2 * (best_ll - ll0))
    p = 0.5 * float(ss.chi2.sf(lr, 1)) if lr > 0 else 1.0
    return float(best_l), float(best_ll), float(ll0), float(lr), p


def sister_difference_sums(A, X, eps):
    """Sum of sister-clade differences per column of X (tips x m), the caper::phylo.d / contrCalc('phylo.d')
    algorithm: nodal value = inverse-branch-length weighted mean of the children, contribution = sum of absolute
    child deviations from it, parent branch extended by 1 / sum(1 / b). Zero-length children (<= eps) take
    infinite weight (the limit of the formula)."""
    n_nodes = len(A["parent"])
    nv = np.zeros((n_nodes, X.shape[1]))
    nv[A["tips"]] = X
    bl = A["blen"].copy()
    total = np.zeros(X.shape[1])
    for i in range(n_nodes):  # postorder
        ch = A["children"][i]
        if not ch:
            continue
        b = bl[ch]
        zero = b <= eps
        if zero.any():
            w = zero.astype(float)
            adj = 0.0
        else:
            w = 1.0 / b
            adj = 1.0 / w.sum()
        v = nv[ch]
        val = (w[:, None] * v).sum(axis=0) / w.sum()
        total += np.abs(v - val).sum(axis=0)
        nv[i] = val
        if A["parent"][i] >= 0:
            bl[i] += adj
    return total


def simulate_bm(A, m, rng):
    """m Brownian-motion trait vectors on the tree (unit rate), tips x m."""
    n_nodes = len(A["parent"])
    val = np.zeros((n_nodes, m))
    sd = np.sqrt(A["blen"])
    for i in range(n_nodes - 1, -1, -1):  # preorder
        p = A["parent"][i]
        if p >= 0:
            val[i] = val[p] + rng.standard_normal(m) * sd[i]
    return val[A["tips"]]


def fritz_purvis_d(A, x, nsim=1000, rng=None):
    """Fritz & Purvis (2010) D for a 0/1 tip vector ordered as A['tips']. Returns a dict."""
    rng = rng or np.random.default_rng(0)
    x = np.asarray(x, dtype=float)
    n, k = len(x), int(x.sum())
    eps = 1e-12 * max(float(A["depth"].max()), 1e-300)
    obs = float(sister_difference_sums(A, x[:, None], eps)[0])
    perm = np.argsort(rng.random((n, nsim)), axis=0)
    rand = sister_difference_sums(A, x[perm], eps)
    sim = simulate_bm(A, nsim, rng)
    order = np.argsort(sim, axis=0)
    bm = np.zeros((n, nsim))
    np.put_along_axis(bm, order[n - k:, :], 1.0, axis=0)   # exactly k ones: the k largest simulated values
    brown = sister_difference_sums(A, bm, eps)
    mr, mb = float(rand.mean()), float(brown.mean())
    D = (obs - mb) / (mr - mb) if mr != mb else np.nan
    p_rand = (np.sum(rand <= obs + 1e-9) + 1) / (nsim + 1)
    p_brown = (np.sum(brown >= obs - 1e-9) + 1) / (nsim + 1)
    return {"D": float(D), "obs": obs, "mean_random": mr, "mean_brownian": mb, "p_random": float(p_rand),
            "p_brownian": float(p_brown)}


def collapse_identical(C, tol_rel):
    """Single-linkage groups of tips whose patristic distance is <= tol_rel x tree height. Returns group ids."""
    d = np.diag(C)
    H = float(d.max()) if len(d) else 0.0
    P = d[:, None] + d[None, :] - 2 * C
    thr = tol_rel * H
    n = len(d)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    ii, jj = np.nonzero(np.triu(P <= thr, 1))
    for a, b in zip(ii, jj):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    roots = [find(a) for a in range(n)]
    _, gid = np.unique(roots, return_inverse=True)
    return gid


# ------------------------------------------------------------------------------------------------ analysis
def load_universe(path):
    try:
        gt = mio.load_genome_table(path)
    except (ValueError, OSError) as e:
        raise SystemExit(f"ERROR: --genome-table: {e}")
    ana = mio.analysed_genomes(gt)
    log(f"genome table: {len(gt)} genome(s); {len(ana)} analysed (status ok/no_islands), "
        f"{len(gt) - len(ana)} excluded by status")
    return gt, ana


def class_columns(ct, path):
    """Class-count columns of a per-genome class table (identical copies in island_mge_cooccurrence.py,
    island_genome_ecology.py and island_phylo_signal.py): numeric columns other than ids and totals. A numeric column
    equal to the row sum of the other count columns (e.g. 'total', 'n_classified') is a total, not a class."""
    cand = [c for c in ct.columns if c not in NON_CLASS_COLS]
    if not len(ct):                      # header-only table (no classified island anywhere): every column is a class
        return cand
    numeric = set(mio.numeric_columns(ct[cand])) if cand else set()
    ignored = [c for c in cand if c not in numeric]
    if ignored:
        status.warn(f"{path}: ignoring non-numeric column(s) {ignored}")
    labels = [c for c in cand if c in numeric]
    vals = pd.DataFrame({c: pd.to_numeric(ct[c].replace("", np.nan), errors="coerce") for c in labels})
    totals = [c for c in labels if len(labels) > 2 and vals[c].notna().all() and vals[c].sum() > 0
              and np.allclose(vals[c], vals[[x for x in labels if x != c]].sum(axis=1))]
    if totals:
        status.warn(f"{path}: column(s) {totals} equal the sum of the other count columns and are treated as totals, "
                    "not classes")
    return [c for c in labels if c not in totals]


def class_presence(path, universe, n_islands, exclude):
    ct = mio.read_tsv(path)
    if "accession" not in ct.columns:
        raise SystemExit(f"ERROR: {path}: no 'accession' column")
    ct["accession"] = ct["accession"].map(mio.norm_acc)
    keys.assert_unique(ct["accession"], f"genome accession in {os.path.basename(path)}")
    labels = [c for c in class_columns(ct, path) if c not in exclude]
    if "n_islands" not in ct.columns:
        log(f"{os.path.basename(path)} has no n_islands column (written before the MGE classifier fix): class labels "
            "are used as given; in such tables 'plasmid' can include geNomad-score-only calls (MC-06)")
    for c in labels:
        ct[c] = pd.to_numeric(ct[c].replace("", np.nan), errors="coerce")
    out = pd.DataFrame({"accession": list(universe)}).merge(ct[["accession"] + labels], on="accession", how="left")
    nis = out["accession"].map(n_islands)
    zero = out[labels].isna().all(axis=1) & nis.eq(0)
    out.loc[zero, labels] = 0
    unk = out[labels].isna().all(axis=1)
    if unk.any():
        status.warn(f"{int(unk.sum())} analysed genome(s) have islands but no class counts; they are excluded from "
                    "the per-class traits: " + ", ".join(out.loc[unk, "accession"].head(20)))
    return out, labels


def run(args):
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    clear_outputs(outdir)
    dom = DOMAIN_ADJ[args.domain]
    info = {"script": "island_phylo_signal.py", "status": "", "reason": "", "domain": args.domain}
    if args.meta:
        status.warn("--meta is deprecated for island_phylo_signal.py and ignored (it was never read; island counts "
                    "come from --genome-table)")
    if args.design:
        log("--design is accepted for interface compatibility; the phylogeny, not species/location labels, carries "
            "the population structure in these statistics")
    rng = np.random.default_rng(args.seed)

    gt, ana = load_universe(args.genome_table)
    uni = list(ana["accession"])
    tree = read_tree(args.tree)
    tip_labels = [lf.taxon.label for lf in tree.leaf_node_iter()]
    try:
        m = resolve_ids(uni, tip_labels, what="tree tip")
    except ValueError as e:
        raise SystemExit(f"ERROR: {e}")
    rep = pd.DataFrame({"accession": uni})
    rep["tip_label"] = rep["accession"].map(lambda a: m[a][0] if a in m else "")
    rep["match_method"] = rep["accession"].map(lambda a: m[a][1] if a in m else "not in tree")
    mio.write_tsv_atomic(rep, os.path.join(outdir, "tip_match_report.tsv"))
    n_match = len(m)
    frac = n_match / len(uni) if uni else 0.0
    unmatched = [a for a in uni if a not in m]
    log(f"tree tips {len(tip_labels)}; {n_match} of {len(uni)} analysed genomes matched a tip "
        f"({', '.join(f'{k}: {v}' for k, v in rep['match_method'].value_counts().items())})")
    info.update({"genomes_in_table": len(gt), "genomes_analysed": len(uni), "tree_tips": len(tip_labels),
                 "genomes_matched": n_match, "match_fraction": round(frac, 4)})
    if frac < args.min_tip_match:
        info.update({"status": "failed", "reason": f"{n_match} of {len(uni)} genomes matched tree tips"})
        write_status(outdir, info)
        raise SystemExit(f"ERROR: {n_match} of {len(uni)} analysed genomes matched a tip of {args.tree} "
                         f"({frac:.0%} < --min-tip-match {args.min_tip_match:.0%}); unmatched: "
                         + ", ".join(unmatched[:20]) + (" ..." if len(unmatched) > 20 else "")
                         + ". Tip labels must be genome ids or GTDB/assembly accessions.")
    if unmatched:
        status.warn(f"{len(unmatched)} analysed genome(s) are not in the tree and are excluded: "
                    + ", ".join(unmatched[:20]) + (" ..." if len(unmatched) > 20 else ""))
    if n_match < args.min_tips:
        info.update({"status": "not_applicable", "reason": f"{n_match} matched genomes < --min-tips {args.min_tips}"})
        write_status(outdir, info)
        raise status.NotApplicable(f"phylogenetic signal: only {n_match} analysed genomes are in the tree "
                                   f"(need >= {args.min_tips})")

    # prune first (EA-21), then relabel tips with genome ids
    keep_labels = {m[a][0] for a in m}
    tree.retain_taxa_with_labels(keep_labels)
    lab2gen = {m[a][0]: a for a in m}
    for lf in tree.leaf_node_iter():
        lf.taxon.label = lab2gen[lf.taxon.label]
    A = tree_arrays(tree)
    if A["n_missing_length"] or A["n_negative_length"]:
        status.warn(f"tree has {A['n_missing_length']} edge(s) without a length and {A['n_negative_length']} with a "
                    "negative length; both are treated as 0")
    if A["root_children"] > 2:
        status.warn(f"the pruned tree's root has {A['root_children']} children (unrooted newick?); depths are "
                    "measured from that node, as ape::vcv does")
    H = float(A["depth"][A["tips"]].max())
    if H <= 0:
        raise SystemExit(f"ERROR: {args.tree}: the pruned tree has no positive branch lengths")
    genomes = A["labels"]

    # traits
    t = pd.DataFrame({"accession": genomes})
    t["n_islands"] = t["accession"].map(ana.set_index("accession")["n_islands"]).astype(int)
    t["any_island"] = (t["n_islands"] > 0).astype(int)
    classes = []
    if args.counts:
        pres, classes = class_presence(args.counts, genomes, ana.set_index("accession")["n_islands"],
                                       [x.strip() for x in args.exclude_classes.split(",") if x.strip()])
        for c in classes:
            t[c] = (pres.set_index("accession").loc[genomes, c].values > 0).astype(float)
            t.loc[pres.set_index("accession").loc[genomes, c].isna().values, c] = np.nan

    # collapse identical genomes for K / lambda (EA-20)
    rows = []
    n_tips = len(genomes)
    big = n_tips > args.max_tips
    gid = np.arange(n_tips)
    cond = np.nan
    Cc = None
    if big:
        log(f"{n_tips} tips > --max-tips {args.max_tips}: Blomberg's K and Pagel's lambda are skipped (dense "
            f"{n_tips}x{n_tips} covariance matrix); D is computed on the tree directly")
    else:
        C = vcv(A)
        gid = collapse_identical(C, args.collapse_tol)
        reps = np.array([np.flatnonzero(gid == g)[0] for g in range(gid.max() + 1)])
        Cc = C[np.ix_(reps, reps)]
        if len(reps) > 1:
            Cc = Cc - Cc[~np.eye(len(reps), dtype=bool)].min()   # root at the MRCA of the retained tips
        n_col = n_tips - len(reps)
        if n_col:
            log(f"{n_col} genome(s) on zero-length paths (patristic distance <= {args.collapse_tol:g} x tree height) "
                f"merged: {n_tips} genomes -> {len(reps)} tips for K and lambda")
        cond = float(np.linalg.cond(Cc)) if len(reps) > 1 else np.nan
        if np.isfinite(cond) and cond > 1e10:
            status.warn(f"covariance matrix is ill-conditioned (condition number {cond:.2e}); K and lambda are "
                        "sensitive to the shortest branches")
    t["collapsed_group"] = gid
    t["tip_label_in_tree"] = t["accession"].map(lambda a: m[a][0])
    mio.write_tsv_atomic(t, os.path.join(outdir, "per_tip_traits.tsv"))

    # count trait: K and lambda on collapsed tips
    if not big:
        y = np.log1p(t["n_islands"].to_numpy(dtype=float))
        ym = pd.Series(y).groupby(gid).mean().to_numpy()
        n_c = len(ym)
        base = {"trait": "islands_per_genome", "trait_type": "count (log1p)", "n_genomes": n_tips, "n_tips": n_c,
                "n_present": int((t["n_islands"] > 0).sum()), "condition_number": cond}
        if n_c < args.min_tips or np.ptp(ym) == 0:
            why = "no variation" if n_c >= args.min_tips else f"{n_c} tips after merging < --min-tips"
            for s in ("blomberg_K", "pagel_lambda"):
                rows.append({**base, "statistic": s, "estimate": np.nan, "p": np.nan, "note": f"not tested: {why}"})
        else:
            try:
                K, pK = blomberg_k(Cc, ym, nperm=args.nperm, rng=rng)
                lam, ll1, ll0, lr, pL = pagel_lambda(Cc, ym)
                rows.append({**base, "statistic": "blomberg_K", "estimate": K, "p": pK,
                             "p_test": "permutation: K_perm >= K", "permutations": args.nperm,
                             "note": "Brownian statistic on log1p(count): approximate"})
                rows.append({**base, "statistic": "pagel_lambda", "estimate": lam, "p": pL,
                             "p_test": "LR test lambda = 0, 50:50 chi2(0):chi2(1) mixture", "logL": ll1,
                             "logL_lambda0": ll0, "LR": lr, "note": "Brownian statistic on log1p(count): approximate"})
            except np.linalg.LinAlgError as e:
                raise SystemExit(f"ERROR: covariance matrix is singular after merging identical genomes ({e}); "
                                 "increase --collapse-tol")

    # binary traits: Fritz & Purvis D on the full pruned tree
    binary = ["any_island"] + classes
    prov = set(str(getattr(args, "provisional_classes", PROVISIONAL_DEFAULT) or "").replace(" ", "").split(",")) - {""}
    for b in binary:
        v = t[b].to_numpy(dtype=float)
        ok = np.isfinite(v)
        k, n = int(v[ok].sum()), int(ok.sum())
        base = {"trait": f"carries_{b}" if b != "any_island" else "carries_any_island", "trait_type": "binary",
                "statistic": "fritz_purvis_D", "n_genomes": n, "n_tips": n, "n_present": k,
                "provisional": "yes" if b in prov else "no"}
        if n < n_tips:
            rows.append({**base, "estimate": np.nan, "p": np.nan,
                         "note": "not tested: class counts missing for some genomes"})
            continue
        if k < args.min_carriers or n - k < args.min_carriers:
            rows.append({**base, "estimate": np.nan, "p": np.nan,
                         "note": f"not tested: {k} carriers / {n - k} non-carriers (need >= {args.min_carriers} each)"})
            continue
        r = fritz_purvis_d(A, v, nsim=args.nsim, rng=rng)
        rows.append({**base, "estimate": r["D"], "p": r["p_random"], "p_test": "random permutations: sum <= observed",
                     "p_brownian": r["p_brownian"], "sum_observed": r["obs"], "mean_random": r["mean_random"],
                     "mean_brownian": r["mean_brownian"], "permutations": args.nsim,
                     "note": ("provisional class (geNomad plasmid score without plasmid marker support); "
                              if b in prov else "") + "D = 1 random, D = 0 Brownian threshold"})

    stt = pd.DataFrame(rows)
    stt["provisional"] = stt["provisional"].fillna("no") if "provisional" in stt.columns else "no"
    for c in ("p_test", "p_brownian", "permutations", "logL", "logL_lambda0", "LR", "sum_observed", "mean_random",
              "mean_brownian", "condition_number", "note"):
        if c not in stt.columns:
            stt[c] = np.nan
    stt["q_BH"] = stats.bh(stt["p"].values)
    cols = ["trait", "trait_type", "statistic", "estimate", "p", "q_BH", "p_test", "n_genomes", "n_tips", "n_present",
            "p_brownian", "sum_observed", "mean_random", "mean_brownian", "logL", "logL_lambda0", "LR",
            "condition_number", "permutations", "note", "provisional"]
    stt = stt[cols]
    mio.write_tsv_atomic(stt, os.path.join(outdir, "phylo_signal_stats.tsv"))
    tested = stt[stt["p"].notna()]
    info.update({"tips_after_merge": int(gid.max() + 1), "tests": len(tested), "collapse_tol": args.collapse_tol,
                 "classes": ",".join(classes)})
    if not len(tested):
        reason = "; ".join(f"{r.trait} {r.statistic}: {r.note}" for r in stt.itertuples())
        info.update({"status": "not_applicable", "reason": reason})
        write_status(outdir, info)
        raise status.NotApplicable("phylogenetic signal: no testable trait (" + reason + ")")
    _figure(stt, n_tips, dom, outdir)
    info["status"] = "ok"
    write_status(outdir, info)
    print("== phylogenetic signal ==")
    print(f"{n_tips} analysed genomes in the tree ({int((t['n_islands'] == 0).sum())} without islands)")
    print(stt[["trait", "statistic", "estimate", "p", "q_BH", "n_present", "note"]].to_string(index=False))
    print(f"figures + tables -> {outdir}")
    return stt


def _figure(stt, n_tips, dom, outdir):
    d = stt[stt["statistic"] == "fritz_purvis_D"]
    c = stt[stt["statistic"].isin(["blomberg_K", "pagel_lambda"])]
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 0.45 * max(len(d), 2) + 2.2),
                             gridspec_kw={"width_ratios": [1.4, 1]})
    ax = axes[0]
    yp = np.arange(len(d))[::-1]
    for y, (_, r) in zip(yp, d.iterrows()):
        if np.isfinite(r["estimate"]):
            ax.scatter(r["estimate"], y, s=45, color=COL["blue"] if r["q_BH"] < 0.05 else COL["grey"],
                       edgecolor=COL["dark"], zorder=3)
            ax.annotate(f"D={r['estimate']:.2f}, q={r['q_BH']:.2g}", xy=(r["estimate"], y), xytext=(0, 7),
                        textcoords="offset points", fontsize=6.5, ha="center")
        else:
            ax.text(0.5, y, r["note"], fontsize=6.5, ha="center", va="center", color=COL["grey"],
                    transform=ax.get_yaxis_transform())
    ax.set_ylim(-0.6, len(d) - 0.4)
    ax.axvline(0, ls=":", color=COL["grey"])
    ax.axvline(1, ls="--", color=COL["grey"])
    ax.set_yticks(yp)
    ax.set_yticklabels([f"{r.trait}{' (provisional)' if r.provisional == 'yes' else ''} "
                        f"({int(r.n_present)}/{int(r.n_genomes)})" for r in d.itertuples()], fontsize=7)
    ax.set_xlabel("Fritz & Purvis D (0 = Brownian threshold, 1 = random)")
    ax.set_title("Binary carriage traits (blue: BH q < 0.05 vs random)", fontsize=8)
    ax = axes[1]
    ax.axis("off")
    lines = [f"islands per genome (log1p), {n_tips} genomes:"]
    for r in c.itertuples():
        if np.isfinite(r.estimate):
            lines.append(f"  {r.statistic}: {r.estimate:.3f}  (P = {r.p:.3g}, q = {r.q_BH:.3g}; n tips = {r.n_tips})")
        else:
            lines.append(f"  {r.statistic}: {r.note}")
    cn = c["condition_number"].dropna()
    if len(cn):
        lines.append(f"  covariance condition number: {cn.iloc[0]:.2e}")
    ax.text(0, 0.9, "\n".join(lines), fontsize=7.5, va="top", family="monospace")
    fig.suptitle(f"Phylogenetic signal of island carriage on the {dom} host tree ({n_tips} genomes, zeros included)",
                 fontsize=9)
    save_fig(fig, outdir, "fig_ps_01_signal_by_trait")


# ------------------------------------------------------------------------------------------------ self-test
def simulate(n=80, seed=0):
    """Random tree, a clade-structured binary trait, a Brownian count trait and an i.i.d. binary trait."""
    import dendropy
    import random
    rng = np.random.default_rng(seed)
    taxa = dendropy.TaxonNamespace([f"G{i:04d}" for i in range(n)])
    tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.3, taxon_namespace=taxa,
                                                      num_extant_tips=n, rng=random.Random(seed))
    for e in tree.edges():
        if e.length is None:
            e.length = 0.0
    A = tree_arrays(tree)
    bm = simulate_bm(A, 1, rng)[:, 0]
    labels = A["labels"]
    n_isl = np.clip(np.round(np.exp(bm - bm.mean()) * 1.5), 0, 8).astype(int)
    clade = (bm > np.quantile(bm, 0.6)).astype(int)
    iid = (rng.random(n) < 0.4).astype(int)
    gt = pd.DataFrame({"genome": labels, "accession": labels, "status": np.where(n_isl > 0, "ok", "no_islands"),
                       "n_islands": n_isl})
    counts = pd.DataFrame({"accession": labels, "plasmid": clade, "virus": iid})
    return tree, gt, counts


def selftest():
    d = tempfile.mkdtemp(prefix="phylo_selftest_")
    tree, gt, counts = simulate()
    tp = os.path.join(d, "t.nwk")
    tree.write(path=tp, schema="newick", suppress_rooting=True)
    gt.to_csv(os.path.join(d, "gt.tsv"), sep="\t", index=False)
    counts.to_csv(os.path.join(d, "c.tsv"), sep="\t", index=False)
    ns = build_parser().parse_args(["--tree", tp, "--genome-table", os.path.join(d, "gt.tsv"), "--counts",
                                    os.path.join(d, "c.tsv"), "--outdir", os.path.join(d, "out"), "--nperm", "499",
                                    "--nsim", "499"])
    stt = run(ns).set_index(["trait", "statistic"])
    assert stt.loc[("carries_plasmid", "fritz_purvis_D"), "q_BH"] < 0.05     # clade trait: signal
    assert stt.loc[("carries_virus", "fritz_purvis_D"), "p"] > 0.01          # i.i.d. trait: no signal
    assert stt.loc[("islands_per_genome", "pagel_lambda"), "estimate"] > 0.5
    print("SELFTEST PASS")


# ------------------------------------------------------------------------------------------------ CLI
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="host phylogeny (newick); tips = genome ids or GTDB/assembly accessions")
    ap.add_argument("--genome-table", help="results/island_summary_per_genome.tsv (contract 2.2); required")
    ap.add_argument("--counts", help="per_genome_class_counts.tsv (per-class carriage traits)")
    ap.add_argument("--design", help="accepted for interface compatibility (not used by these statistics)")
    ap.add_argument("--group-cols", default="species,location", help="accepted with --design (not used)")
    ap.add_argument("--domain", default="A", choices=sorted(status.DOMAINS),
                    help="run_pipeline.sh -t value; used in labels (the analysis is domain-neutral)")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="accepted for interface compatibility (no metadata is joined)")
    ap.add_argument("--min-tip-match", type=float, default=0.8,
                    help="stop when fewer than this fraction of analysed genomes match a tip (default 0.8)")
    ap.add_argument("--min-tips", type=int, default=10, help="minimum matched genomes (default 10)")
    ap.add_argument("--min-carriers", type=int, default=3,
                    help="binary traits need this many carriers and non-carriers (default 3)")
    ap.add_argument("--collapse-tol", type=float, default=1e-6,
                    help="merge genomes closer than this x tree height for K and lambda (default 1e-6)")
    ap.add_argument("--max-tips", type=int, default=5000,
                    help="skip K and lambda above this many tips (dense covariance matrix; default 5000)")
    ap.add_argument("--nperm", type=int, default=999, help="permutations for Blomberg's K (default 999)")
    ap.add_argument("--nsim", type=int, default=1000, help="permutations/simulations for D (default 1000)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--exclude-classes", default="unclassified", help="classes not tested (default unclassified)")
    ap.add_argument("--provisional-classes", default=PROVISIONAL_DEFAULT,
                    help="classes tested as their own provisional carriage trait and flagged in the table and figure, "
                         "never merged into another class (default plasmid_score_only)")
    ap.add_argument("--meta", help="deprecated and ignored (never used by this analysis)")
    ap.add_argument("--outdir", default="results/extra_analyses/phylo_signal")
    ap.add_argument("--selftest", action="store_true", help="run the built-in simulation check and exit")
    return ap


def main(argv=None):
    ap = build_parser()
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return 0
    missing = [o for o, v in (("--tree", a.tree), ("--genome-table", a.genome_table)) if not v]
    if missing:
        ap.error("the following arguments are required: " + ", ".join(missing))
    if not 0 < a.min_tip_match <= 1:
        ap.error("--min-tip-match must be in (0, 1]")
    run(a)
    return 0


if __name__ == "__main__":
    status.run_main(main)
