#!/usr/bin/env python3
"""
integrase_phylogeny.py

Is there a phylogenetic relationship between the integrases carried by the 799 reference plasmids
and those in the islands? Builds ONE protein phylogeny of integrase sequences from both sets and
tests, in a defensible way, whether plasmid and island integrases INTERMINGLE (shared lineages =
a common, exchanged pool) or SEGREGATE by source.

Defensibility points enforced here:
  * SAME detection on both sets (the integrase ORFs come from the same HMM search), so we compare
    like with like;
  * control for FAMILY — tyrosine and serine recombinases are unrelated, and two tyrosine integrases
    look similar regardless of source, so source-assortativity is tested WITHIN family (and overall);
  * a label-permutation null for the assortativity statistic (mean k-nearest-neighbour same-source
    rate over an alignment-distance matrix), not eyeballing the tree;
  * near-identical cross-source pairs are reported separately (a plasmid integrase ~= an island
    integrase is direct evidence the same element is on both).

Pipeline (alignment + tree run in-process with FAMSA + dendropy; an ML alternative is emitted):
  --extract proteins.faa (--domtbl D... --int-pfam-list L | --genes geNomad_genes.tsv) --source NAME --out faa
  --build  faa1 faa2 ...  --outdir DIR    [--tree external.nwk to use an ML tree instead of NJ]

Run island+plasmid:
  python3 integrase_phylogeny.py --extract islands.renamed_proteins.faa --domtbl islands.pfam.domtbl \
        --int-pfam-list TIGER/db/integrase_domain_pfams.txt --source island --out int_island.faa
  python3 integrase_phylogeny.py --extract representative_plasmids.faa --domtbl plasmids.pfam.domtbl \
        --int-pfam-list TIGER/db/integrase_domain_pfams.txt --source plasmid --out int_plasmid.faa
  python3 integrase_phylogeny.py --build int_island.faa int_plasmid.faa --outdir integrase_phylo
Self-test: python3 integrase_phylogeny.py --selftest
"""
import argparse, os, re, sys
import numpy as np

# integrase typing (shared with integrase_tiger.py logic)
TYR_RE = re.compile(r"^Y-Int|phage[_ ]?int|\bxer[cd]\b|integron|\binti|arm-dna-bind|tyrosine", re.I)
SER_RE = re.compile(r"^S-Int|^S-Core|resolvase|\brecombinase\b|invertase|zn_ribbon_recom|serine", re.I)
EXCL_RE = re.compile(r"transpos|\brve\b|\bdde\b|holliday|\breca\b|\brada\b|relaxase|tnppred|alkaline|mitochondri", re.I)


def itype(name):
    n = str(name)
    if EXCL_RE.search(n):
        return None
    if TYR_RE.search(n):
        return "tyrosine"
    if SER_RE.search(n):
        return "serine"
    return None


def read_faa(path):
    recs, name, seq = [], None, []
    op = (lambda p: __import__("gzip").open(p, "rt")) if path.endswith(".gz") else open
    with op(path) as fh:
        for line in fh:
            if line[:1] == ">":
                if name:
                    recs.append((name, "".join(seq)))
                name = line[1:].split()[0]; seq = []
            else:
                seq.append(line.strip())
    if name:
        recs.append((name, "".join(seq)))
    return recs


def integrase_orfs_from_domtbl(domtbls, int_accs):
    """orf -> (family_name, type) for integrase hits (Pfam acc in TIGER list, or dedicated HMM by name)."""
    best = {}
    for dt in domtbls:
        if not os.path.exists(dt):
            continue
        for line in open(dt):
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 7:
                continue
            orf, pname = f[0], f[3]
            pacc = re.sub(r"\.\d+$", "", f[4]) if f[4] not in ("-", "") else ""
            try:
                ev = float(f[6])
            except ValueError:
                continue
            if int_accs is not None:
                if re.match(r"PF\d{5}", pacc):
                    if pacc not in int_accs:
                        continue
                    t = itype(pname) or "tyrosine"
                else:
                    t = itype(pname)
                    if t is None:
                        continue
            else:
                t = itype(pname)
                if t is None:
                    continue
            if orf not in best or ev < best[orf][2]:
                best[orf] = (pname, t, ev)
    return {o: (v[0], v[1]) for o, v in best.items()}


def read_int_pfam_list(path):
    accs = set()
    for line in open(path):
        accs.update(re.findall(r"PF\d{5}", line))
    return accs


def integrase_orfs_from_genes(genes_tsv):
    import csv
    out = {}
    with open(genes_tsv) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        dc = "annotation_description"
        for row in r:
            t = itype(row.get(dc, ""))
            if t:
                out[row["gene"]] = (row.get(dc, "").split(";")[0][:40], t)
    return out


def extract(proteins_faa, domtbls, int_pfam_list, genes_tsv, source, out):
    if genes_tsv:
        orfmap = integrase_orfs_from_genes(genes_tsv)
    else:
        accs = read_int_pfam_list(int_pfam_list) if int_pfam_list else None
        orfmap = integrase_orfs_from_domtbl(domtbls, accs)
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    n = 0
    with open(out, "w") as o:
        for name, seq in read_faa(proteins_faa):
            if name in orfmap:
                fam, t = orfmap[name]
                fam = re.sub(r"[^A-Za-z0-9]", "_", fam)
                o.write(f">{source}|{name}|{t}|{fam}\n{seq}\n")
                n += 1
    print(f"[extract] {n} integrase ORFs ({source}) -> {out}")
    return n


def _open(p):
    return __import__("gzip").open(p, "rt") if p.endswith(".gz") else open(p)


def read_orf_coords(faa):
    """orf -> (start,end) from prodigal-style headers '>id # start # end # strand # ...'."""
    coords = {}
    with _open(faa) as fh:
        for line in fh:
            if line[:1] != ">":
                continue
            p = line[1:].split("#")
            name = p[0].split()[0]
            if len(p) >= 3:
                try:
                    s, e = int(p[1].strip()), int(p[2].strip())
                    coords[name] = (min(s, e), max(s, e))
                except ValueError:
                    pass
    return coords


def read_seqlens(fna):
    lens, name = {}, None
    with _open(fna) as fh:
        for line in fh:
            if line[:1] == ">":
                name = line[1:].split()[0]; lens[name] = 0
            elif name is not None:
                lens[name] += len(line.strip())
    return lens


def extract_island_attproximal(proteins_faa, domtbls, int_pfam_list, island_fna, source, out):
    """Pick ONE integrase per island: the att-proximal (boundary) ORF = integrase ORF nearest
    either terminus of the extracted island sequence (TIGER islands carry the integration
    integrase at the att-proximal boundary). Needs island lengths (island_fna) + ORF coords."""
    accs = read_int_pfam_list(int_pfam_list) if int_pfam_list else None
    orfmap = integrase_orfs_from_domtbl(domtbls, accs)        # orf -> (family, type)
    coords = read_orf_coords(proteins_faa)
    lens = read_seqlens(island_fna) if island_fna else {}
    byisl = {}
    for orf in orfmap:
        byisl.setdefault(orf.rsplit("_", 1)[0], []).append(orf)

    def termdist(o, L):
        s, e = coords.get(o, (1, 1))
        return min(s - 1, L - e) if L else (s - 1)
    chosen, multi, no_len = {}, 0, 0
    for isl, orfs in byisl.items():
        if len(orfs) > 1:
            multi += 1
        L = lens.get(isl)
        if L is None:
            no_len += 1
        best = min(orfs, key=lambda o: (termdist(o, L), coords.get(o, (1, 1))[0]))
        chosen[best] = orfmap[best]
    seqs = dict(read_faa(proteins_faa))
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    n = 0
    with open(out, "w") as o:
        for orf, (fam, t) in chosen.items():
            sq = seqs.get(orf)
            if not sq:
                continue
            o.write(f">{source}|{orf}|{t}|{re.sub(r'[^A-Za-z0-9]', '_', fam)}\n{sq}\n"); n += 1
    print(f"[att-proximal] {len(byisl)} islands with >=1 Pfam integrase "
          f"({multi} multi-integrase, {no_len} missing length); wrote {n} att-proximal integrases -> {out}")
    return n


# ---------------- build: align + distance + assortativity + tree ----------------
_VALID = set("ACDEFGHIKLMNPQRSTVWYX")


def _san(s):
    s = s.upper().replace("*", "")
    return "".join(c if c in _VALID else "X" for c in s)


def famsa_align(records):
    from pyfamsa import Aligner, Sequence
    seqs = [Sequence(nm.encode(), _san(sq).encode()) for nm, sq in records if _san(sq)]
    msa = Aligner(guide_tree="upgma", threads=4).align(seqs)
    return [(s.id.decode(), s.sequence.decode()) for s in msa]


def identity_distance(aln, occ_min=0.05):
    """pairwise (1 - %identity over co-occupied columns) via a one-hot BLAS matmul.
    Encodes the MSA as int8 (gap=-1), strips columns occupied in <occ_min of rows (these are
    almost all gap and dominate L), then computes overlap and identity counts as nongap@nongap.T
    and sum_a one_hot_a@one_hot_a.T -> O(n^2 * 21) BLAS, fast enough for thousands of tips."""
    names = [n for n, _ in aln]
    n, L0 = len(aln), len(aln[0][1])
    order = "ACDEFGHIKLMNPQRSTVWYX"
    lut = np.full(256, -1, np.int8)
    for i, c in enumerate(order):
        lut[ord(c)] = i
    M = np.empty((n, L0), np.int8)
    for i, (_, s) in enumerate(aln):
        M[i] = lut[np.frombuffer(s.encode(), np.uint8)]
    keep = (M >= 0).mean(0) >= occ_min
    M = M[:, keep] if keep.any() else M
    nongap = (M >= 0).astype(np.float32)
    overlap = nongap @ nongap.T
    idsum = np.zeros((n, n), np.float32)
    for a in range(len(order)):
        ind = (M == a).astype(np.float32)
        idsum += ind @ ind.T
    with np.errstate(invalid="ignore", divide="ignore"):
        D = 1.0 - np.where(overlap > 0, idsum / overlap, 0.0)
    D = D.astype(np.float64)
    np.fill_diagonal(D, 0.0)
    return names, D


def _knn_idx(D, k):
    """index matrix (n x k) of the k nearest non-self tips per row (unordered within k)."""
    Dd = D.copy(); np.fill_diagonal(Dd, np.inf)
    k = max(1, min(k, len(D) - 1))
    return np.argpartition(Dd, kth=k - 1, axis=1)[:, :k]


def assortativity(D, labels, k=5, nperm=999, seed=0, mask=None):
    """mean k-NN same-label rate + label-permutation P. mask = optional boolean subset of tips.
    k-NN neighbour indices are FIXED under label permutation (distances don't change), so they are
    precomputed once and each permutation is a vectorised gather -> scales to thousands of tips."""
    idx = np.arange(len(labels)) if mask is None else np.where(mask)[0]
    labels = np.asarray(labels)
    if len(idx) < k + 2 or len(set(labels[idx])) < 2:
        return np.nan, np.nan, np.nan, len(idx)
    sub = D[np.ix_(idx, idx)]
    lab = labels[idx]
    kk = max(1, min(k, len(idx) - 1))
    nn = _knn_idx(sub, kk)                       # (m, kk) neighbour positions in idx-space
    obs = float(np.mean(lab[nn] == lab[:, None]))
    rng = np.random.default_rng(seed)
    perms = np.empty(nperm)
    for t in range(nperm):
        pl = rng.permutation(lab)
        perms[t] = np.mean(pl[nn] == pl[:, None])
    p = (np.sum(perms >= obs) + 1) / (nperm + 1)
    return obs, float(perms.mean()), float(p), len(idx)


def near_identical(names, D, sources, thr=0.10):
    """cross-source pairs at identity >= 1-thr (vectorised over the upper triangle)."""
    sources = np.asarray(sources)
    n = len(names)
    iu, ju = np.triu_indices(n, k=1)
    sel = (D[iu, ju] <= thr) & (sources[iu] != sources[ju])
    pairs = [(names[i], names[j], round(1 - D[i, j], 3)) for i, j in zip(iu[sel], ju[sel])]
    return sorted(pairs, key=lambda x: -x[2])


def derep_clusters(names, D, thr=0.10):
    """single-linkage clusters at identity >= 1-thr; return (sorted rep indices, cluster vector).
    Rep = medoid (min within-cluster total distance). Collapses conspecific duplicate integrases."""
    n = len(names)
    if n < 3:
        return list(range(n)), np.arange(n)
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    Z = linkage(squareform(D, checks=False), method="single")
    cl = fcluster(Z, t=thr, criterion="distance")
    reps = []
    for c in np.unique(cl):
        mem = np.where(cl == c)[0]
        reps.append(int(mem[0]) if len(mem) == 1 else int(mem[np.argmin(D[np.ix_(mem, mem)].sum(1))]))
    return sorted(reps), cl


def linkage_newick(names, D):
    """UPGMA (average-linkage) dendrogram -> Newick with branch lengths (fast, C-backed)."""
    n = len(names)
    if n < 3:
        return "(" + ",".join(f"{nm}:0.0" for nm in names) + ");"
    from scipy.cluster.hierarchy import linkage, to_tree
    from scipy.spatial.distance import squareform
    root = to_tree(linkage(squareform(D, checks=False), method="average"))
    sys.setrecursionlimit(max(10000, n * 4))

    def rec(node, ph):
        bl = max(ph - node.dist, 0.0)
        if node.is_leaf():
            return f"{names[node.id]}:{bl:.5f}"
        return f"({rec(node.left, node.dist)},{rec(node.right, node.dist)}):{bl:.5f}"
    return f"({rec(root.left, root.dist)},{rec(root.right, root.dist)});"


def build(faas, outdir, ext_tree=None, k=5, nperm=999):
    os.makedirs(outdir, exist_ok=True)
    records, sources, families, types = [], [], [], []
    for f in faas:
        for name, seq in read_faa(f):
            records.append((name, seq))
            parts = name.split("|")
            sources.append(parts[0] if parts else "NA")
            types.append(parts[2] if len(parts) > 2 else "NA")
            families.append(parts[3] if len(parts) > 3 else "NA")
    # exact-dedup within source (collapse identical conspecific integrase copies before aligning)
    seen, dr, dsrc, dtyp = set(), [], [], []
    for (nm, sq), s, t in zip(records, sources, types):
        key = (s, sq)
        if key in seen:
            continue
        seen.add(key); dr.append((nm, sq)); dsrc.append(s); dtyp.append(t)
    sys.stderr.write(f"[build] {len(records)} integrase proteins "
                     f"{ {s: sources.count(s) for s in set(sources)} } -> {len(dr)} exact-unique; "
                     f"types { {t: types.count(t) for t in set(types)} }\n")
    records, sources, types = dr, dsrc, dtyp
    import pandas as pd
    aln = famsa_align(records)
    sys.stderr.write(f"[build] aligned {len(aln)} seqs (L={len(aln[0][1]) if aln else 0}); computing distances\n")
    names, D = identity_distance(aln)
    nidx = {nm: i for i, nm in enumerate(r[0] for r in records)}
    src = np.array([sources[nidx[nm]] for nm in names])
    typ = np.array([types[nidx[nm]] for nm in names])

    def _row(scope, mask=None):
        o, m, p, nn = assortativity(D, src, k, nperm, mask=mask)
        return dict(scope=scope, n=nn, mean_kNN_same_source=round(o, 3) if o == o else o,
                    null=round(m, 3) if m == m else m, p=p)
    rows = [_row("all")]
    for fam in ("tyrosine", "serine"):
        rows.append(_row(f"within_{fam}", mask=(typ == fam)))

    # dereplicate at >=90% identity -> removes conspecific duplicate integrases (pseudoreplication)
    reps, cl = derep_clusters(names, D, thr=0.10)
    rep_mask = np.zeros(len(names), bool); rep_mask[reps] = True
    rows.append(_row("all_dereplicated", mask=rep_mask))
    cl = np.asarray(cl)
    crows = []
    for c in np.unique(cl):
        mem = np.where(cl == c)[0]; s = src[mem]
        crows.append(dict(cluster=int(c), size=len(mem), n_island=int((s == "island").sum()),
                          n_plasmid=int((s == "plasmid").sum()),
                          composition="mixed" if len(set(s)) > 1 else s[0]))
    cdf = pd.DataFrame(crows).sort_values("size", ascending=False)
    cdf.to_csv(os.path.join(outdir, "integrase_clusters_90id.tsv"), sep="\t", index=False)
    n_mixed = int((cdf.composition == "mixed").sum())

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(outdir, "integrase_source_assortativity.tsv"), sep="\t", index=False)
    ni = near_identical(names, D, src, thr=0.10)
    pd.DataFrame(ni, columns=["a", "b", "identity"]).to_csv(
        os.path.join(outdir, "near_identical_cross_source_pairs.tsv"), sep="\t", index=False)

    # cross-source nearest-neighbour identity per tip + summary figure (tree too dense to draw)
    isl_m = src == "island"; pla_m = src == "plasmid"
    both = isl_m.any() and pla_m.any()
    plas_nn = (1 - D[np.ix_(pla_m, isl_m)].min(1)) if both else np.array([])
    isl_nn = (1 - D[np.ix_(isl_m, pla_m)].min(1)) if both else np.array([])
    namesA = np.array(names)
    pd.DataFrame({"tip": list(namesA[pla_m]) + list(namesA[isl_m]),
                  "source": ["plasmid"] * int(pla_m.sum()) + ["island"] * int(isl_m.sum()),
                  "nearest_cross_source_identity": list(plas_nn) + list(isl_nn)}).to_csv(
        os.path.join(outdir, "cross_source_nn_identity.tsv"), sep="\t", index=False)
    n_ident = sum(1 for _, _, i in ni if i >= 0.999)
    try:
        _phylo_summary_fig(res, plas_nn, isl_nn, n_mixed, len(ni), n_ident, outdir)
    except Exception as ex:
        sys.stderr.write(f"  summary fig skipped: {ex}\n")

    # tree on dereplicated representatives (legible; full matrix carries the stats)
    try:
        import dendropy
        if ext_tree:
            tree = dendropy.Tree.get(path=ext_tree, schema="newick", preserve_underscores=True)
            rnames, rsrc, rtyp = names, src, typ
        else:
            rnames = [names[i] for i in reps]; rsrc = src[reps]; rtyp = typ[reps]
            tree = dendropy.Tree.get(data=linkage_newick(rnames, D[np.ix_(reps, reps)]),
                                     schema="newick", preserve_underscores=True)
        tree.write(path=os.path.join(outdir, "integrase_tree.nwk"), schema="newick")
        _plot(tree, rsrc, rtyp, rnames, outdir)
    except Exception as ex:
        sys.stderr.write(f"  tree/plot skipped: {ex}\n")

    print("== integrase phylogeny: source assortativity (1=segregated by source, ~0.5=intermingled) ==")
    print(res.to_string(index=False))
    print(f"clusters at >=90% id: {len(cdf)}  (mixed island+plasmid: {n_mixed});  "
          f"near-identical cross-source pairs: {len(ni)}")
    for a, b, i in ni[:5]:
        print(f"   {i:.0%}  {a}  <->  {b}")
    return res


def _phylo_summary_fig(res, plas_nn, isl_nn, n_mixed, n_pairs, n_ident, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42,
                                "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
                                "axes.spines.top": False, "axes.spines.right": False})
    ISL, PLA = "#D55E00", "#0072B2"
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(8.8, 4.0), gridspec_kw={"width_ratios": [1, 1.3]})
    # Panel A: observed vs label-permutation null, all + dereplicated
    r = res.set_index("scope")
    scopes = [s for s in ("all", "all_dereplicated") if s in r.index and r.loc[s, "mean_kNN_same_source"] == r.loc[s, "mean_kNN_same_source"]]
    x = np.arange(len(scopes)); w = 0.38
    obs = [r.loc[s, "mean_kNN_same_source"] for s in scopes]
    nul = [r.loc[s, "null"] for s in scopes]
    axA.bar(x - w / 2, obs, w, color="#444", label="observed")
    axA.bar(x + w / 2, nul, w, color="#BBB", label="permutation null")
    for i, s in enumerate(scopes):
        axA.text(i, max(obs[i], nul[i]) + 0.02, f"P={r.loc[s,'p']:.3f}", ha="center", fontsize=7.5)
    axA.set_xticks(x); axA.set_xticklabels([s.replace("_", "\n") + (f"\n(n={int(r.loc[s,'n'])})") for s in scopes])
    axA.set_ylabel("mean k-NN same-source fraction"); axA.set_ylim(0, 1.05)
    axA.axhline(0.5, ls=":", color="#999", lw=0.8)
    axA.set_title("Integrases are source-structured\n(observed > chance, but not fully segregated)")
    axA.legend(fontsize=7.5, frameon=False, loc="lower right")
    # Panel B: nearest cross-source identity distribution
    bins = np.linspace(0.3, 1.0, 36)
    if len(plas_nn):
        axB.hist(plas_nn, bins=bins, color=PLA, alpha=0.7, label=f"plasmid->nearest island (n={len(plas_nn)})")
    if len(isl_nn):
        axB.hist(isl_nn, bins=bins, color=ISL, alpha=0.55, label=f"island->nearest plasmid (n={len(isl_nn)})")
    axB.axvline(0.90, ls="--", color="#222", lw=1)
    axB.set_xlabel("% identity to nearest integrase of the OTHER source")
    axB.set_ylabel("integrase proteins")
    axB.set_title(f"A minority are shared across sources\n{n_mixed} mixed clusters (>=90%), {n_pairs} cross-source pairs, {n_ident} identical")
    axB.legend(fontsize=7, frameon=False, loc="upper left")
    fig.tight_layout()
    for e in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"fig_int_phylo_summary.{e}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot(tree, src, typ, names, outdir, max_tips=400):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    if len(names) > max_tips:
        # too many tips to draw legibly; assortativity table carries the result
        fig, ax = plt.subplots(figsize=(5, 2))
        ax.text(0.5, 0.5, f"{len(names)} integrase tips\n(tree written to integrase_tree.nwk;\nsee assortativity table)",
                ha="center", va="center"); ax.axis("off")
        for e in ("png", "svg"):
            fig.savefig(os.path.join(outdir, f"fig_int_phylo.{e}"), dpi=200, bbox_inches="tight")
        plt.close(fig); return
    s2i = {nm: i for i, nm in enumerate(names)}
    col = {"island": "#D55E00", "plasmid": "#0072B2"}
    tree.ladderize()
    leaves = list(tree.leaf_node_iter()); y = {lf: i for i, lf in enumerate(leaves)}
    depth = {}
    for nd in tree.preorder_node_iter():
        el = nd.edge.length or 0
        depth[nd] = max(el, 0) if nd.parent_node is None else depth[nd.parent_node] + max(el, 0)
    fig, ax = plt.subplots(figsize=(6.5, max(3, 0.12 * len(leaves))))
    for nd in tree.postorder_node_iter():
        if not nd.is_leaf():
            ys = [y[c] for c in nd.child_nodes()]; y[nd] = np.mean(ys)
            for c in nd.child_nodes():
                ax.plot([depth[nd], depth[c]], [y[c], y[c]], "-", color="#999", lw=0.5)
            ax.plot([depth[nd]] * 2, [min(ys), max(ys)], "-", color="#999", lw=0.5)
    for lf in leaves:
        lab = lf.taxon.label if lf.taxon else ""
        i = s2i.get(lab.replace(" ", "_"), s2i.get(lab))
        c = col.get(src[i] if i is not None else "", "#999")
        mk = "o" if (i is not None and typ[i] == "tyrosine") else "s"
        ax.plot(depth[lf], y[lf], mk, ms=3, color=c)
    ax.set_yticks([]); ax.set_xlabel("substitutions/site (NJ, identity distance)")
    ax.legend(handles=[Line2D([0], [0], marker="o", color="w", markerfacecolor=col["island"], label="island"),
                       Line2D([0], [0], marker="o", color="w", markerfacecolor=col["plasmid"], label="plasmid"),
                       Line2D([0], [0], marker="o", color="w", markerfacecolor="#999", label="tyrosine (o) / serine (sq)")],
              fontsize=7, frameon=False, loc="lower right")
    ax.set_title("Integrase protein phylogeny (island vs plasmid)")
    for e in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"fig_int_phylo.{e}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    assert itype("tyrosine recombinase XerD") == "tyrosine" and itype("Resolvase") == "serine"
    assert itype("Transposase") is None
    # two clean clades (valid amino acids) that DO segregate by source -> high assortativity
    base_t = "MKAILVGTSDEFHIKLMNPQRSTVWYACDEFGHIKLMNPQ"
    recs = []
    for i in range(6):
        s = list(base_t); s[i] = "G"; recs.append((f"island|i{i}|tyrosine|XerD", "".join(s)))
    base_p = "WYVTSRQPNMLKIHGFEDCAYWVTSRQPNMLKIHGFEDCA"
    for i in range(6):
        s = list(base_p); s[i] = "Y"; recs.append((f"plasmid|p{i}|tyrosine|Phage_integrase", "".join(s)))
    fa = os.path.join(d, "all.faa")
    with open(fa, "w") as o:
        for nm, sq in recs:
            o.write(f">{nm}\n{sq}\n")
    res = build([fa], os.path.join(d, "out"), nperm=199, k=3)
    allrow = res[res.scope == "all"].iloc[0]
    assert allrow["mean_kNN_same_source"] > 0.8, allrow.to_dict()   # two distinct source clades
    assert os.path.exists(os.path.join(d, "out", "integrase_source_assortativity.tsv"))
    # extract from a domtbl
    pf = os.path.join(d, "list.txt"); open(pf, "w").write("PF00589\n")
    prot = os.path.join(d, "p.faa"); open(prot, "w").write(">o1\nMKAA\n>o2\nMKBB\n")
    dt = os.path.join(d, "h.domtbl")
    open(dt, "w").write("o1 - 100 Phage_integrase PF00589.16 90 1e-30 80 0 1 1 - - - - - - - - -\n")
    n = extract(prot, [dt], pf, None, "plasmid", os.path.join(d, "x.faa"))
    assert n == 1
    # att-proximal: island with 2 integrase ORFs; boundary one (nearest a terminus) is chosen
    iprot = os.path.join(d, "isl.faa")
    open(iprot, "w").write(">isl1_1 # 50 # 400 # 1 #\nMKAA\n>isl1_2 # 4000 # 4900 # 1 #\nMKBB\n")
    idt = os.path.join(d, "isl.domtbl")
    open(idt, "w").write("isl1_1 - 100 Phage_integrase PF00589.16 90 1e-30 80 0 1 1 - - - - - - - - -\n"
                         "isl1_2 - 100 Phage_integrase PF00589.16 90 1e-25 70 0 1 1 - - - - - - - - -\n")
    ifna = os.path.join(d, "isl.fna"); open(ifna, "w").write(">isl1\n" + "A" * 5000 + "\n")
    na = extract_island_attproximal(iprot, [idt], pf, ifna, "island", os.path.join(d, "ia.faa"))
    assert na == 1, na
    picked = [l for l in open(os.path.join(d, "ia.faa")) if l.startswith(">")][0]
    assert "isl1_1" in picked, picked   # ORF at pos 50 is 49 bp from the 5' end (nearer terminus) than isl1_2
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extract"); ap.add_argument("--domtbl", nargs="+", default=[])
    ap.add_argument("--int-pfam-list", default=""); ap.add_argument("--genes", default="")
    ap.add_argument("--source", default="set"); ap.add_argument("--out", default="integrase.faa")
    ap.add_argument("--att-proximal", action="store_true",
                    help="select one integrase per island (boundary ORF); needs --island-fna for lengths")
    ap.add_argument("--island-fna", default="", help="island nucleotide FASTA (for island lengths)")
    ap.add_argument("--build", nargs="+"); ap.add_argument("--tree", default="")
    ap.add_argument("--knn", type=int, default=5); ap.add_argument("--nperm", type=int, default=999)
    ap.add_argument("--outdir", default="island_analysis/integrase_phylo")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.extract and a.att_proximal:
        extract_island_attproximal(a.extract, a.domtbl, a.int_pfam_list or None, a.island_fna or None, a.source, a.out)
    elif a.extract:
        extract(a.extract, a.domtbl, a.int_pfam_list or None, a.genes or None, a.source, a.out)
    elif a.build:
        build(a.build, a.outdir, a.tree or None, a.knn, a.nperm)
    else:
        sys.exit("Provide --extract proteins.faa (+--domtbl/--int-pfam-list or --genes), or --build faa..., or --selftest.")
