#!/usr/bin/env python3
"""
defense_islands.py
==================

Analyse genomic islands in the context of anti-MGE defense systems.

Inputs
------
  --defensefinder  DefenseFinder *systems* table (sys_id, type, subtype, activity,
                   sys_beg, sys_end, protein_in_syst, genes_count, ..., genome[,country,location]).
  --gff-dir        directory of GFF3 files (one per assembly; the annotation DefenseFinder
                   was run on) used to map each defense protein/locus-tag to genome coordinates.
  --island-calls   island_calls.tsv from collect_islands.py, ideally with the mge_class column
                   merged in (classify_and_analyze_islands.py --update-calls); else pass
                   --island-classification island_mge_classification.tsv.
  --metadata       optional accession,species[,location,...] for species grouping; geography
                   (country/location) is read from the DefenseFinder table when present.

What it does
------------
Maps every defense protein to (contig, start, end) via the GFFs, places each defense
SYSTEM on its contig span, and intersects systems (and their genes) with island
coordinates (same genome + contig + overlap). It then asks, defensibly:
  * are defense genes ENRICHED on islands vs the genome background (gene-level Fisher)?
  * which island TYPES (mge_class) carry defense systems, and how often?
  * which defense systems EXACTLY are island-associated (subtype x class; per-subtype
    enrichment with BH-FDR)?
  * are there defense ISLANDS (islands carrying several systems), and which systems
    co-occur on the same island?
  * how does island-borne defense differ WITHIN and BETWEEN species and geography
    (load by group + composition with Fisher/FDR)?

Outputs (--outdir): defense_island_intersections.tsv, defense_systems_annotated.tsv,
defense_enrichment.tsv, defense_subtype_enrichment.tsv, defense_by_group_*.tsv, and
fig_def_*.{png,svg} (publication PNG + editable SVG).

Self-test:  python3 defense_islands.py --selftest
"""

import argparse
import csv
import glob
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figure)
except Exception:
    px = None

try:
    from scipy import stats as ss
except Exception:
    ss = None

CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "plasmid", "other"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733",
             "plasmid": "#4477AA", "other": "#BBBBBB", "island": "#4477AA"}
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "teal": "#009988", "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"],
         COL["orange"], COL["teal"], "#882255", "#44AA99", "#999933", "#AA4499"]


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": COL["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


def write_tsv(df, outdir, name):
    df.to_csv(os.path.join(outdir, name + ".tsv"), sep="\t", index=False)
    print("  table: %s" % name)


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


def norm_acc(a):
    """normalise a genome key for matching across sources."""
    a = str(a)
    a = re.sub(r"\.(fa|fna|fasta)(\.gz)?$", "", a)
    return a


# ------------------------------------------------------------- inputs
def parse_defensefinder(path):
    rows, _ = [], None
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        flds = {c.lower(): c for c in (rd.fieldnames or [])}
        def g(r, *names, d=""):
            for n in names:
                if n in flds:
                    return r.get(flds[n], d)
            return d
        for r in rd:
            prots = [p.strip() for p in (g(r, "protein_in_syst") or "").split(",") if p.strip()]
            genome = g(r, "genome")
            if not genome and prots:
                genome = re.sub(r"_\d+$", "", prots[0])  # strip locus number
            rows.append({
                "sys_id": g(r, "sys_id"), "type": g(r, "type"), "subtype": g(r, "subtype") or g(r, "type"),
                "activity": g(r, "activity"), "genome": norm_acc(genome),
                "country": g(r, "country"), "location": g(r, "location"),
                "proteins": prots, "genes_count": g(r, "genes_count"),
            })
    return rows


def parse_gff_dir(gff_dir):
    """Return prot2coord {id:(stem,contig,start,end)}, genome_cds {stem:[(contig,start,end,gid)]},
    and gff_seqlen {stem:{contig:length}} (##sequence-region if present, else max feature end)."""
    prot2coord, genome_cds = {}, {}
    seqreg, maxend = {}, {}
    files = []
    for ext in ("*.gff", "*.gff3", "*.gff.gz", "*.gff3.gz"):
        files += glob.glob(os.path.join(gff_dir, ext))
    for fp in sorted(files):
        base = os.path.basename(fp)
        stem = norm_acc(re.sub(r"\.gff3?(\.gz)?$", "", base))
        op = gzip.open if fp.endswith(".gz") else open
        try:
            fh = op(fp, "rt")
        except OSError:
            continue
        with fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("##sequence-region"):
                    p = line.split()
                    if len(p) >= 4:
                        try:
                            seqreg.setdefault(stem, {})[p[1]] = int(p[3])
                        except ValueError:
                            pass
                    continue
                if not line or line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in ("CDS", "gene"):
                    continue
                try:
                    seqid, start, end = f[0], int(f[3]), int(f[4])
                except ValueError:
                    continue
                me = maxend.setdefault(stem, {})
                if me.get(seqid, 0) < end:
                    me[seqid] = end
                ids = set()
                for kv in f[8].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        if k.strip().lower() in ("id", "locus_tag", "name", "protein_id", "gene", "old_locus_tag"):
                            v = v.strip()
                            ids.add(v); ids.add(re.sub(r"^(cds|gene|rna)-", "", v))
                gid = sorted(ids, key=len)[0] if ids else "%s:%d" % (seqid, start)
                for i in ids:
                    prot2coord.setdefault(i, (stem, seqid, start, end))
                if f[2] == "CDS":
                    genome_cds.setdefault(stem, []).append((seqid, start, end, gid))
    # merge contig lengths: ##sequence-region authoritative, else max feature end (lower bound)
    seqlen = {}
    for stem in set(seqreg) | set(maxend):
        d = dict(maxend.get(stem, {})); d.update(seqreg.get(stem, {}))
        seqlen[stem] = d
    return prot2coord, genome_cds, seqlen


def load_replicon_lengths(path):
    """replicon_summary.tsv -> {genome: {replicon: length}} (TIGER's contig names + lengths)."""
    rep = {}
    if not path or not os.path.isfile(path):
        return rep
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = norm_acc(r.get("genome") or r.get("accession") or "")
            rl = r.get("replicon"); L = r.get("replicon_length_bp")
            if g and rl and str(L).isdigit():
                rep.setdefault(g, {})[rl] = int(L)
    return rep


def build_contig_remap(gff_seqlen, rep_len):
    """Map (genome, gff_contig) -> island replicon name when a re-headered assembly gives the GFF
    different contig names than TIGER. Matching is by length: single-contig genomes map 1:1
    regardless of name; multi-contig map by exact length (unique within a genome), else to the
    smallest replicon at least as long as the contig's observed extent (a CDS cannot exceed its
    contig). Unresolved contigs are left as-is. Returns (remap, n_mapped, n_unresolved)."""
    remap = {}; n_map = n_un = 0
    for g, gff in gff_seqlen.items():
        tig = rep_len.get(g)
        if not tig:
            continue
        len2rep = {}
        for rep, L in tig.items():
            len2rep.setdefault(L, rep)
        if len(gff) == 1 and len(tig) == 1:
            remap[(g, next(iter(gff)))] = next(iter(tig)); n_map += 1
            continue
        for sid, L in gff.items():
            if L in len2rep:
                remap[(g, sid)] = len2rep[L]; n_map += 1
            else:
                cand = [(rep, TL) for rep, TL in tig.items() if TL >= L]
                if cand:
                    remap[(g, sid)] = min(cand, key=lambda x: x[1])[0]; n_map += 1
                else:
                    n_un += 1
    return remap, n_map, n_un


def load_islands(island_calls, island_classification):
    df = pd.read_csv(island_calls, sep="\t", dtype=str, keep_default_na=False)
    if "mge_class" not in df.columns and island_classification and os.path.isfile(island_classification):
        cl = pd.read_csv(island_classification, sep="\t", dtype=str, keep_default_na=False)
        keep = [c for c in ("accession", "island_id", "mge_class", "mge_confidence") if c in cl.columns]
        df = df.merge(cl[keep], on=["accession", "island_id"], how="left")
    if "mge_class" not in df.columns:
        df["mge_class"] = "island"
        sys.stderr.write("  NOTE: no mge_class in island_calls (and no --island-classification); "
                         "treating all islands as one class.\n")
    df["mge_class"] = df["mge_class"].replace("", "island").fillna("island")
    df["acc_n"] = df["accession"].map(norm_acc)
    for c in ("start", "end"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["start", "end"])
    # index: (acc_n, replicon) -> list of (start,end,island_id,mge_class)
    idx = {}
    for _, r in df.iterrows():
        idx.setdefault((r["acc_n"], r["replicon"]), []).append(
            (int(r["start"]), int(r["end"]), r.get("island_id", ""), r["mge_class"]))
    return df, idx


def gene_island(idx, acc_n, contig, start, end):
    """Return (island_id, mge_class) if the gene midpoint falls in an island, else None."""
    mid = (start + end) / 2.0
    for s, e, iid, klass in idx.get((acc_n, contig), []):
        if s <= mid <= e:
            return iid, klass
    return None


# ------------------------------------------------------------- run
def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    systems = parse_defensefinder(args.defensefinder)
    prot2coord, genome_cds, gff_seqlen = parse_gff_dir(args.gff_dir)
    isl_df, idx = load_islands(args.island_calls, args.island_classification)
    isl_accs = set(isl_df["acc_n"])
    rep_len = load_replicon_lengths(getattr(args, "replicon_summary", ""))
    remap, n_remap, n_unremap = build_contig_remap(gff_seqlen, rep_len)
    if rep_len:
        print("  contig-name remap (GFF -> island replicons by length): %d mapped, %d unresolved" % (n_remap, n_unremap))
    print("defense systems: %d | GFF proteins indexed: %d | islands: %d (%d genomes)"
          % (len(systems), len(prot2coord), len(isl_df), isl_df["acc_n"].nunique()))

    # ---- map systems to coordinates + island intersection ----
    n_prot = n_prot_mapped = 0
    inter_rows = []
    sysrows = []
    genomes_df = set(s["genome"] for s in systems)
    matched_genomes = genomes_df & isl_accs
    for s in systems:
        coords = []
        for p in s["proteins"]:
            n_prot += 1
            c = prot2coord.get(p) or prot2coord.get(re.sub(r"^(cds|gene)-", "", p))
            if c:
                n_prot_mapped += 1
                coords.append(c)  # (stem,contig,start,end)
        on_island = False
        hit_islands = {}
        n_genes_on = 0
        contig = ""; span_s = span_e = None
        if coords:
            # dominant contig
            from collections import Counter
            contig = Counter(x[1] for x in coords).most_common(1)[0][0]
            cc = [x for x in coords if x[1] == contig]
            span_s = min(x[2] for x in cc); span_e = max(x[3] for x in cc)
            for (stem, ctg, st, en) in cc:
                hit = gene_island(idx, s["genome"], remap.get((s["genome"], ctg), ctg), st, en)
                if hit:
                    n_genes_on += 1
                    hit_islands[hit] = hit_islands.get(hit, 0) + 1
            on_island = n_genes_on > 0
        for (iid, klass), ng in hit_islands.items():
            inter_rows.append({"sys_id": s["sys_id"], "type": s["type"], "subtype": s["subtype"],
                               "genome": s["genome"], "country": s["country"], "location": s["location"],
                               "contig": contig, "island_id": iid, "island_mge_class": klass,
                               "n_genes_in_island": ng, "n_genes_total": len(s["proteins"])})
        sysrows.append({"sys_id": s["sys_id"], "type": s["type"], "subtype": s["subtype"],
                        "genome": s["genome"], "country": s["country"], "location": s["location"],
                        "contig": contig, "span_start": span_s if span_s is not None else "",
                        "span_end": span_e if span_e is not None else "",
                        "n_genes_mapped": len(coords), "n_genes_total": len(s["proteins"]),
                        "on_island": "yes" if on_island else "no",
                        "island_mge_class": (sorted(hit_islands, key=lambda k: -hit_islands[k])[0][1] if hit_islands else ""),
                        "island_id": (sorted(hit_islands, key=lambda k: -hit_islands[k])[0][0] if hit_islands else "")})
    sysdf = pd.DataFrame(sysrows)
    write_tsv(sysdf, args.outdir, "defense_systems_annotated")
    if inter_rows:
        write_tsv(pd.DataFrame(inter_rows), args.outdir, "defense_island_intersections")

    # ---- diagnostics ----
    print("  proteins mapped to GFF coords: %d/%d (%.0f%%)" % (n_prot_mapped, n_prot, 100 * n_prot_mapped / max(n_prot, 1)))
    print("  genomes shared (DefenseFinder ∩ islands): %d/%d" % (len(matched_genomes), len(genomes_df)))
    if not matched_genomes:
        sys.stderr.write("  ERROR: no genome IDs shared between DefenseFinder ('genome' col) and island_calls "
                         "('accession'). Ensure both come from the same assemblies (same naming).\n")
    diag = pd.DataFrame([{"metric": "defense_proteins", "n": n_prot},
                         {"metric": "defense_proteins_mapped_to_GFF", "n": n_prot_mapped},
                         {"metric": "systems_total", "n": len(systems)},
                         {"metric": "systems_with_coords", "n": int((sysdf["n_genes_mapped"].astype(int) > 0).sum())},
                         {"metric": "systems_on_island", "n": int((sysdf["on_island"] == "yes").sum())},
                         {"metric": "genomes_defensefinder", "n": len(genomes_df)},
                         {"metric": "genomes_shared_with_islands", "n": len(matched_genomes)},
                         {"metric": "gff_contigs_remapped_to_island_names", "n": n_remap}])
    write_tsv(diag, args.outdir, "defense_mapping_qc")
    _plot_qc(diag, args.outdir)

    # restrict to genomes present in BOTH for the biology
    sysdf_m = sysdf[sysdf["genome"].isin(isl_accs)].copy()

    # ---- gene-level enrichment of defense on islands (background = all CDS) ----
    _enrichment(sysdf_m, systems, prot2coord, genome_cds, idx, isl_accs, args.outdir, remap)

    # ---- island-class associations + which subtypes ----
    if inter_rows:
        idf = pd.DataFrame(inter_rows)
        idf = idf[idf["genome"].isin(isl_accs)]
        _by_island_class(idf, isl_df, args.outdir)
        _subtype_by_class(idf, args.outdir)
        _defense_islands(idf, args.outdir)
        _cooccurrence(idf, args.outdir)

    # ---- composition overall ----
    _composition(sysdf_m, args.outdir)
    _subtype_forest(sysdf_m, args.outdir)

    # ---- within/between species & geography ----
    groups = _build_groups(systems, args.metadata, isl_accs)
    if inter_rows:
        _by_group(pd.DataFrame(inter_rows), sysdf_m, groups, args.outdir)
    print("done. -> %s" % args.outdir)
    return 0


def _enrichment(sysdf_m, systems, prot2coord, genome_cds, idx, isl_accs, outdir, remap=None):
    """Gene-level: are defense genes enriched on islands vs all CDS background?"""
    defense_prot = set()
    for s in systems:
        if norm_acc(s["genome"]) in isl_accs:
            defense_prot.update(s["proteins"])
    # all CDS on/off island, defense vs non-defense
    d_on = d_off = n_on = n_off = 0
    # map defense protein -> on/off via its coord
    for stem, genes in genome_cds.items():
        if stem not in isl_accs:
            continue
        for (ctg, st, en, gid) in genes:
            rctg = remap.get((stem, ctg), ctg) if remap else ctg
            on = gene_island(idx, stem, rctg, st, en) is not None
            is_def = gid in defense_prot
            if is_def:
                d_on += on; d_off += (not on)
            else:
                n_on += on; n_off += (not on)
    rows = [{"set": "defense_genes", "on_island": d_on, "off_island": d_off,
             "frac_on_island": round(d_on / max(d_on + d_off, 1), 4)},
            {"set": "other_genes", "on_island": n_on, "off_island": n_off,
             "frac_on_island": round(n_on / max(n_on + n_off, 1), 4)}]
    orr = pp = float("nan")
    if ss is not None and (d_on + d_off) > 0 and (n_on + n_off) > 0:
        try:
            orr, pp = ss.fisher_exact([[d_on, d_off], [n_on, n_off]])
        except Exception:
            pass
    rows.append({"set": "Fisher defense-vs-other x on/off island", "on_island": "",
                 "off_island": "", "frac_on_island": "OR=%.2f p=%.3g" % (orr, pp)})
    write_tsv(pd.DataFrame(rows), outdir, "defense_enrichment")
    # plot
    fig, ax = plt.subplots(figsize=(4.4, 3.6))
    fr = [d_on / max(d_on + d_off, 1), n_on / max(n_on + n_off, 1)]
    ax.bar(["defense\ngenes", "other\ngenes"], fr, color=[COL["red"], COL["grey"]], edgecolor=COL["dark"])
    for i, v in enumerate(fr):
        ax.text(i, v + 0.01, "%.1f%%" % (100 * v), ha="center", fontsize=9)
    ax.set_ylabel("fraction of genes on an island")
    ax.set_title("Defense genes vs genome background on islands\n(Fisher OR=%.2f, p=%.2g)" % (orr, pp))
    save(fig, outdir, "fig_def_01_enrichment_on_islands")


def _by_island_class(idf, isl_df, outdir):
    # systems per island class (deduplicate sys per class)
    perclass = idf.drop_duplicates(["sys_id", "island_mge_class"]).groupby("island_mge_class").size()
    classes = [c for c in CLASS_ORDER if c in perclass.index] + [c for c in perclass.index if c not in CLASS_ORDER]
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.bar(range(len(classes)), [perclass[c] for c in classes],
           color=[CLASS_COL.get(c, COL["grey"]) for c in classes], edgecolor=COL["dark"])
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=15, ha="right")
    for i, c in enumerate(classes):
        ax.text(i, perclass[c] + 0.3, str(int(perclass[c])), ha="center", fontsize=8)
    ax.set_ylabel("defense systems"); ax.set_title("Island-borne defense systems by island type")
    save(fig, outdir, "fig_def_02_systems_by_island_class")
    # fraction of islands of each class carrying >=1 defense system
    isl_def = idf.drop_duplicates(["genome", "island_id"])[["genome", "island_id", "island_mge_class"]]
    tot = isl_df.assign(acc_n=isl_df["acc_n"]).drop_duplicates(["acc_n", "island_id"])
    rows = []
    for c in classes:
        n_with = (isl_def["island_mge_class"] == c).sum()
        n_tot = (tot["mge_class"] == c).sum()
        rows.append({"mge_class": c, "islands_with_defense": int(n_with), "islands_total": int(n_tot),
                     "fraction": round(n_with / n_tot, 4) if n_tot else 0})
    write_tsv(pd.DataFrame(rows), outdir, "defense_by_island_class")
    fr = [r["fraction"] for r in rows]
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.bar(range(len(classes)), fr, color=[CLASS_COL.get(c, COL["grey"]) for c in classes], edgecolor=COL["dark"])
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=15, ha="right")
    ax.set_ylabel("fraction of islands carrying ≥1 defense system")
    ax.set_title("Defense-carrying fraction by island type")
    save(fig, outdir, "fig_def_02b_fraction_islands_with_defense")


def _subtype_by_class(idf, outdir):
    sub = idf.drop_duplicates(["sys_id", "island_mge_class"])
    ct = pd.crosstab(sub["subtype"], sub["island_mge_class"])
    if ct.empty:
        return
    classes = [c for c in CLASS_ORDER if c in ct.columns] + [c for c in ct.columns if c not in CLASS_ORDER]
    ct = ct[classes]
    ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(1.1 * len(classes) + 3.5, 0.34 * len(ct) + 1.8))
    im = ax.imshow(ct.values, aspect="auto", cmap="magma")
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=20, ha="right")
    ax.set_yticks(range(len(ct))); ax.set_yticklabels(ct.index, fontsize=7)
    for i in range(len(ct)):
        for j in range(len(classes)):
            if ct.values[i, j]:
                ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=6,
                        color="white" if ct.values[i, j] < ct.values.max() / 2 else "black")
    fig.colorbar(im, ax=ax, label="island-borne systems")
    ax.set_title("Which defense systems on which island type")
    save(fig, outdir, "fig_def_03_subtype_by_island_class")


def _defense_islands(idf, outdir):
    per = idf.drop_duplicates(["sys_id", "genome", "island_id"]).groupby(["genome", "island_id"]).size()
    if per.empty:
        return
    vc = per.value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.bar(vc.index, vc.values, color=COL["teal"], edgecolor=COL["dark"])
    ax.set_xlabel("defense systems per (defense-carrying) island"); ax.set_ylabel("islands")
    ax.set_title("Defense-system load per island (defense islands)")
    ax.set_xticks(range(1, int(vc.index.max()) + 1))
    save(fig, outdir, "fig_def_04_defense_islands")
    multi = per[per >= 2]
    if len(multi):
        rows = [{"genome": g, "island_id": i, "n_defense_systems": int(n)} for (g, i), n in multi.sort_values(ascending=False).items()]
        write_tsv(pd.DataFrame(rows), outdir, "defense_multisystem_islands")


def _cooccurrence(idf, outdir):
    sub = idf.drop_duplicates(["sys_id", "genome", "island_id"])
    isl_sub = sub.groupby(["genome", "island_id"])["subtype"].apply(lambda s: sorted(set(s)))
    from collections import Counter
    freq = Counter(c for lst in isl_sub for c in lst)
    cats = [c for c, _n in freq.most_common(12)]
    if len(cats) < 2:
        return
    M = np.zeros((len(cats), len(cats)))
    for lst in isl_sub:
        present = [c for c in cats if c in lst]
        for a in present:
            for b in present:
                M[cats.index(a), cats.index(b)] += 1
    if M.sum() == 0:
        return
    fig, ax = plt.subplots(figsize=(0.5 * len(cats) + 3, 0.5 * len(cats) + 2.5))
    im = ax.imshow(M, cmap="viridis")
    ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats, fontsize=7)
    fig.colorbar(im, ax=ax, label="islands sharing both systems")
    ax.set_title("Defense-system co-occurrence on islands")
    save(fig, outdir, "fig_def_05_subtype_cooccurrence")


def _composition(sysdf_m, outdir):
    fig, ax = plt.subplots(figsize=(6, 3.8))
    vc = sysdf_m["type"].value_counts().head(18)
    onfrac = sysdf_m.groupby("type")["on_island"].apply(lambda s: (s == "yes").mean())
    base = vc.values
    ax.bar(range(len(vc)), base, color=COL["grey"], edgecolor=COL["dark"], label="total")
    ax.bar(range(len(vc)), [v * onfrac.get(t, 0) for v, t in zip(base, vc.index)],
           color=COL["red"], edgecolor=COL["dark"], label="on island")
    ax.set_xticks(range(len(vc))); ax.set_xticklabels(vc.index, rotation=55, ha="right", fontsize=7)
    ax.set_ylabel("systems"); ax.set_title("Defense-system composition (total vs island-borne)")
    ax.legend(fontsize=8)
    save(fig, outdir, "fig_def_06_composition")
    # per-subtype enrichment on islands (system-level Fisher: on-island vs off, subtype vs rest)
    if ss is None:
        return
    rows, pv = [], []
    tot_on = (sysdf_m["on_island"] == "yes").sum(); tot = len(sysdf_m)
    for st in sysdf_m["subtype"].value_counts().index:
        sub = sysdf_m[sysdf_m["subtype"] == st]
        a = (sub["on_island"] == "yes").sum(); b = len(sub) - a
        c = tot_on - a; d = (tot - len(sub)) - c
        if len(sub) < 3:
            continue
        try:
            orr, p = ss.fisher_exact([[a, b], [c, d]])
        except Exception:
            orr, p = np.nan, np.nan
        rows.append({"subtype": st, "n_systems": len(sub), "n_on_island": int(a),
                     "odds_ratio": round(orr, 3) if orr == orr else "", "p": p}); pv.append(p)
    if rows:
        q = bh_fdr(pv)
        for r, qq in zip(rows, q):
            r["q_BH"] = qq
        er = pd.DataFrame(rows).sort_values("p")
        write_tsv(er, outdir, "defense_subtype_enrichment")
        top = er.head(14)
        fig, ax = plt.subplots(figsize=(5.8, 0.4 * len(top) + 1.6))
        frac = top["n_on_island"] / top["n_systems"]
        cols = [COL["red"] if (qq == qq and qq < 0.05) else COL["blue"] for qq in top["q_BH"]]
        ax.barh(range(len(top))[::-1], frac.values, color=cols, edgecolor=COL["dark"])
        ax.set_yticks(range(len(top))[::-1]); ax.set_yticklabels(top["subtype"], fontsize=7)
        ax.set_xlabel("fraction of systems on islands"); ax.set_xlim(0, 1)
        ax.set_title("Which defense systems are island-associated\n(red = enriched on islands, q<0.05)")
        save(fig, outdir, "fig_def_07_subtype_enrichment")


def _subtype_forest(sysdf_m, outdir):
    """Fraction of each defense subtype that is island-borne, with Wilson 95% CIs and the
    genome-wide rate as a reference line. A forest plot shows the effect size AND its
    uncertainty per subtype (and which clear the genome-wide rate), unlike a bar of fractions."""
    if px is None or sysdf_m is None or sysdf_m.empty or "subtype" not in sysdf_m.columns:
        return
    overall = float((sysdf_m["on_island"] == "yes").mean())
    rows = []
    for st, sub in sysdf_m.groupby("subtype"):
        n = len(sub)
        if n < 3:
            continue
        k = int((sub["on_island"] == "yes").sum())
        p, lo, hi = px.wilson(k, n)
        rows.append((st, n, p, lo, hi))
    if len(rows) < 2:
        return
    rows.sort(key=lambda r: r[2])
    labels = ["%s (n=%d)" % (r[0], r[1]) for r in rows]
    est = [r[2] for r in rows]; lo = [r[3] for r in rows]; hi = [r[4] for r in rows]
    fig, ax = plt.subplots(figsize=(6.2, 0.34 * len(rows) + 1.8))
    px.dot_ci(ax, labels, est, lo, hi, color=COL["dark"], ref=overall, sort=False)
    for yi, (_, _, e, clo, chi) in enumerate(rows):
        c = COL["red"] if clo > overall else (COL["blue"] if chi < overall else COL["grey"])
        ax.plot([e], [yi], "o", color=c, ms=6, zorder=5)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of systems on an island (Wilson 95% CI)")
    ax.set_title("Which defense subtypes are island-borne\n(red = CI above, blue = below genome-wide rate %.2f)" % overall)
    save(fig, outdir, "fig_def_10_subtype_forest")


def _build_groups(systems, metadata, isl_accs):
    g = {}
    for s in systems:
        gen = s["genome"]
        g.setdefault(gen, {})
        if s["country"]:
            g[gen]["country"] = s["country"]
        if s["location"]:
            g[gen]["location"] = s["location"]
    if metadata and os.path.isfile(metadata):
        md = pd.read_csv(metadata, sep="\t", dtype=str, keep_default_na=False)
        if "accession" not in md.columns:
            md = md.rename(columns={md.columns[0]: "accession"})
        for _, r in md.iterrows():
            gen = norm_acc(r["accession"])
            g.setdefault(gen, {})
            for c in md.columns:
                if c != "accession" and r.get(c):
                    g[gen][c] = r[c]
    return g


def _by_group(idf, sysdf_m, groups, outdir):
    idf = idf[idf["genome"].isin(set(sysdf_m["genome"]))].copy()
    # candidate grouping factors present
    factors = sorted({k for v in groups.values() for k in v})
    factors = [f for f in factors if f.lower() not in ("country",) or True]  # keep all
    for factor in factors:
        idf[factor] = idf["genome"].map(lambda g: groups.get(g, {}).get(factor, ""))
        vals = [v for v in idf[factor].unique() if v]
        if len(vals) < 2:
            continue
        # 1. island-borne defense load per genome by group
        per = idf.drop_duplicates(["sys_id"]).groupby("genome").size().rename("n_def_island").reset_index()
        per[factor] = per["genome"].map(lambda g: groups.get(g, {}).get(factor, ""))
        per = per[per[factor] != ""]
        order = sorted(per[factor].unique())
        fig, ax = plt.subplots(figsize=(1.2 * len(order) + 2, 3.6))
        data = [per.loc[per[factor] == v, "n_def_island"].values for v in order]
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
        ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order, rotation=20, ha="right")
        for i, (patch, dd) in enumerate(zip(bp["boxes"], data)):
            patch.set_facecolor(CYCLE[i % len(CYCLE)]); patch.set_alpha(0.6)
            if len(dd):
                ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(dd)), dd, s=8, color=COL["dark"], alpha=0.5)
        for m in bp["medians"]:
            m.set_color(COL["dark"])
        ttl = "Island-borne defense load by %s" % factor
        if ss is not None and len(data) >= 2:
            try:
                kp = ss.kruskal(*[d for d in data if len(d)]).pvalue
                ttl += " (KW p=%.3g)" % kp
            except Exception:
                pass
        ax.set_ylabel("island-borne defense systems / genome"); ax.set_title(ttl)
        save(fig, outdir, "fig_def_08_load_by_%s" % factor)
        # 2. island-borne defense composition by group (subtype) + Fisher/FDR
        sub = idf.drop_duplicates(["sys_id"])
        ct = pd.crosstab(sub["subtype"], sub[factor])
        ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).head(12).index]
        prop = ct.div(ct.sum(axis=0), axis=1)
        fig, ax = plt.subplots(figsize=(1.5 * ct.shape[1] + 2.5, 4))
        bottom = np.zeros(ct.shape[1])
        for k, stp in enumerate(prop.index):
            ax.bar(prop.columns, prop.loc[stp], bottom=bottom, label=str(stp), color=CYCLE[k % len(CYCLE)])
            bottom += prop.loc[stp].values
        ax.set_ylabel("proportion of island-borne systems"); ax.set_title("Island-borne defense composition by %s" % factor)
        ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")
        plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
        save(fig, outdir, "fig_def_09_composition_by_%s" % factor)
        if ss is not None:
            rows, pv = [], []
            for stp in ct.index:
                for grp in ct.columns:
                    a = ct.loc[stp, grp]; b = ct.loc[stp].sum() - a
                    c = ct[grp].sum() - a; d = ct.values.sum() - a - b - c
                    try:
                        orr, p = ss.fisher_exact([[a, b], [c, d]])
                    except Exception:
                        orr, p = np.nan, np.nan
                    rows.append({"factor": factor, "subtype": stp, "group": grp, "n": int(a),
                                 "odds_ratio": round(orr, 3) if orr == orr else "", "p": p}); pv.append(p)
            q = bh_fdr([x for x in pv if x == x]); qi = 0
            for r in rows:
                if r["p"] == r["p"]:
                    r["q_BH"] = q[qi]; qi += 1
            write_tsv(pd.DataFrame(rows), outdir, "defense_by_group_%s" % factor)


def _plot_qc(diag, outdir):
    d = diag.set_index("metric")["n"]
    fig, ax = plt.subplots(figsize=(5.4, 3.2))
    keys = ["defense_proteins", "defense_proteins_mapped_to_GFF", "systems_total",
            "systems_with_coords", "systems_on_island"]
    keys = [k for k in keys if k in d.index]
    ax.barh(range(len(keys))[::-1], [d[k] for k in keys], color=COL["blue"], edgecolor=COL["dark"])
    ax.set_yticks(range(len(keys))[::-1]); ax.set_yticklabels(keys, fontsize=8)
    for i, k in enumerate(keys[::-1]):
        ax.text(d[k], i, " %d" % d[k], va="center", fontsize=8)
    ax.set_xlabel("count"); ax.set_title("Defense–island mapping QC")
    save(fig, outdir, "fig_def_00_mapping_qc")


def selftest():
    # GFF parse + intersection logic
    import tempfile
    gdir = tempfile.mkdtemp()
    with open(os.path.join(gdir, "G1.gff"), "w") as fh:
        fh.write("##gff-version 3\n")
        # two defense genes inside an island [1000-5000] on c1, one outside
        fh.write("c1\tx\tCDS\t1100\t1300\t.\t+\t.\tID=G1_00001;locus_tag=G1_00001\n")
        fh.write("c1\tx\tCDS\t1400\t1600\t.\t+\t.\tID=G1_00002;locus_tag=G1_00002\n")
        fh.write("c1\tx\tCDS\t8000\t8200\t.\t+\t.\tID=G1_00009;locus_tag=G1_00009\n")
        fh.write("##FASTA\n>c1\nACGT\n")
    p2c, gcds, _sl = parse_gff_dir(gdir)
    assert p2c["G1_00001"][1:] == ("c1", 1100, 1300), p2c.get("G1_00001")
    assert len(gcds["G1"]) == 3
    idx = {("G1", "c1"): [(1000, 5000, "isl1", "ICE")]}
    assert gene_island(idx, "G1", "c1", 1400, 1600) == ("isl1", "ICE")
    assert gene_island(idx, "G1", "c1", 8000, 8200) is None
    # defensefinder parse
    dfp = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    dfp.write("sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname\tgenome\tcountry\tlocation\n")
    dfp.write("G1_RM_1\tRM\tRM_Type_I\tDefense\tG1_00001\tG1_00002\tG1_00001,G1_00002\t2\tx\tG1\tgabon\tafrican\n")
    dfp.write("G1_Gabija_2\tGabija\tGabija\tDefense\tG1_00009\tG1_00009\tG1_00009\t1\tx\tG1\tgabon\tafrican\n")
    dfp.close()
    sysl = parse_defensefinder(dfp.name)
    assert len(sysl) == 2 and sysl[0]["proteins"] == ["G1_00001", "G1_00002"] and sysl[0]["genome"] == "G1"
    assert sysl[0]["country"] == "gabon"
    assert bh_fdr([0.001, 0.5, 0.5, 0.5])[0] < 0.05
    # contig-name remap: re-headered assembly (GFF '1'/'contig_N' -> island '<genome>_cN') by length
    _rm, _nm, _nu = build_contig_remap(
        {"G1": {"1": 5000}, "G2": {"contig_2": 9000, "contig_1": 3000}},
        {"G1": {"G1_c1": 5000}, "G2": {"G2_c1": 3000, "G2_c2": 9000}})
    assert _rm[("G1", "1")] == "G1_c1", _rm
    assert _rm[("G2", "contig_2")] == "G2_c2" and _rm[("G2", "contig_1")] == "G2_c1", _rm
    os.remove(dfp.name)
    print("SELFTEST PASS (GFF parse + coord intersection + DefenseFinder parse)")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--defensefinder", help="DefenseFinder systems table")
    ap.add_argument("--gff-dir", help="directory of GFF files (one per assembly)")
    ap.add_argument("--island-calls", help="island_calls.tsv (ideally with mge_class)")
    ap.add_argument("--island-classification", default="", help="island_mge_classification.tsv (to add mge_class)")
    ap.add_argument("--replicon-summary", default="", help="replicon_summary.tsv -> remap GFF contig names to "
                    "island replicon names by length (fixes re-headered assemblies; e.g. GFF '1' -> '<genome>_c1')")
    ap.add_argument("--metadata", default="", help="accession,species[,...] (species grouping; geography from DefenseFinder table)")
    ap.add_argument("--outdir", default="defense_islands")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    for req, nm in ((args.defensefinder, "--defensefinder"), (args.gff_dir, "--gff-dir"), (args.island_calls, "--island-calls")):
        if not req:
            ap.error("%s is required (or use --selftest)" % nm)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
