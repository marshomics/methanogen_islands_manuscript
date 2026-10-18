#!/usr/bin/env python3
"""
collect_islands.py
==================

Aggregate TIGER/Islander per-genome output into a set of QC-filtered tables (and
an optional island multi-FASTA). It reads, per genome directory:

    <outbase>/<genome_id>/islesFinal.gff   (the merged + typed island calls)
    <outbase>/<genome_id>/genome.gff       (full tater gene annotation -> cargo)
    <outbase>/<genome_id>/genome.stats     (per-replicon length/CDS -> normalisation)
    <outbase>/<genome_id>/genome.fa        (sizes/GC and --fasta extraction)

QC filter: islands with `typeok == Reject` (TIGER rejects crossover >= 300 bp,
size < 5 kb, or no integrase) are dropped unless --include-rejects.

Outputs
-------
  --out-table      one row per island, with ALL interpretable islesFinal fields
                   plus a per-island gene-content summary (n_genes, n_integrase,
                   n_transposase, n_hypothetical, functional_tags).
  --out-summary    one row per genome: island counts by type/source/site, total
                   island bp, genome length, islands per Mb, % of genome in islands,
                   and status (MISSING_islesFinal for genomes that did not finish).
  --out-genes      one row per (island, gene): the island cargo, from genome.gff
                   features whose midpoint falls inside the island coordinates.
  --out-replicons  one row per replicon: length, GC, island count, island bp, and
                   % of the replicon that is island (for chromosome-vs-plasmid load).
  --out-missing    genome ids with no islesFinal.gff (did not finish / resubmit).
  --fasta FILE     (optional) island nucleotide sequences, extracted from genome.fa
                   via the `coord` field (handles cross/circle segments + strand).

Heavier steps can be turned off: --no-genes (skip genome.gff cargo), --no-stats
(skip genome.stats / per-replicon / density). Other flags: --include-rejects,
--with-seqs (adds attL/attB/attR columns to the island table).

Note on `functional_tags`: integrase/transposase/recombinase come from TIGER's own
HMM-based `annot=` labels (reliable); the remaining categories (restriction-
modification, CRISPR-Cas, toxin-antitoxin, conjugation, replication/partition) are
a keyword scan of prokka `product=` / Pfam names and are a first-pass heuristic,
not curated detection.

Requires only Python 3 (no third-party packages).
"""

import argparse
import csv
import glob
import os
import re
import sys

AA1 = set("ARNDCQEGHILKMFPSTWYVBJZUX")  # one-letter tRNA/tmRNA codes TIGER uses
_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_SEG = re.compile(r"^(.+)/(\d+)-(\d+)$")

# keyword categories for functional_tags (heuristic; product/Pfam substring scan)
_KW = [
    ("restriction-modification", ["restriction", "methyltransferase", "methylase", "hsds", "hsdr", "hsdm"]),
    ("CRISPR-Cas", ["crispr", "cas protein", "cas1", "cas2", "cas3", "cas9", "cmr", "csm", "csn", "cse"]),
    ("toxin-antitoxin", ["toxin", "antitoxin", "addiction", "relbe", "mazef", "vapbc", "higba", "parde"]),
    ("conjugation/mobility", ["conjug", "relaxase", "mobiliz", "type iv secretion", "virb", "coupling protein", "pilus", "trag"]),
    ("replication/partition", ["replication initiation", "repa", "repb", "partition", "parab", "para protein", "parb"]),
]


def acc_re(s):
    m = re.search(r"GC[AF]_\d+\.\d+", s or "")
    return m.group(0) if m else ""


def parse_attrs(col9):
    d = {}
    for kv in col9.split(";"):
        if "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        d[k.strip()] = v
    return d


def type_class(typeok):
    t = (typeok or "").strip()
    tl = t.lower()
    if tl == "reject":
        return "Reject"
    if tl == "phageice":
        return "phage_ICE"
    if tl.startswith("phage"):
        return "phage"
    if tl.startswith("ice"):
        return "ICE"
    if tl == "other":
        return "other"
    return t or "NA"


def source_class(src):
    s = src or ""
    if "," in s:
        return "both"
    if "Islander" in s:
        return "Islander"
    if "TIGER" in s:
        return "TIGER"
    return s or "NA"


def parse_site(island_id):
    toks = (island_id or "").split(".")
    for i, t in enumerate(toks):
        if t.isdigit() and i + 1 < len(toks):
            return toks[i + 1]
    return toks[2] if len(toks) >= 3 else ""


def site_class(site):
    core = (site or "").rstrip("q")
    if core and 1 <= len(core) <= 2 and all(c in AA1 for c in core.upper()):
        return "tRNA/tmRNA"
    return "protein/other" if site else "NA"


def int_type(ints):
    out = []
    s = ints or ""
    if "Y-Int" in s:
        out.append("Y")
    if "S-Int" in s or "S-Core" in s:
        out.append("S")
    return "/".join(out)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def revcomp(s):
    return s.translate(_RC)[::-1]


def gc_pct(seq):
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    at = seq.count("A") + seq.count("T")
    n = gc + at
    return round(100.0 * gc / n, 2) if n else ""


def read_genome_gff(path):
    """replicon -> list of {id,type,L,R,mid,strand,product,pfam,annot}."""
    by_rep = {}
    with open(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            try:
                L, R = int(f[3]), int(f[4])
            except ValueError:
                continue
            a = parse_attrs(f[8])
            by_rep.setdefault(f[0], []).append({
                "id": a.get("ID") or a.get("locus_tag") or "",
                "type": f[2], "L": min(L, R), "R": max(L, R), "mid": (L + R) // 2,
                "strand": f[6], "product": a.get("product", ""),
                "pfam": a.get("pfam1", "") or a.get("pfam", ""), "annot": a.get("annot", ""),
            })
    return by_rep


def read_genome_stats(path):
    """replicon -> {len,circ,rtype,cds}; skips the 'all' row."""
    reps = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or f[0] == "all":
                continue
            try:
                length = int(f[1])
            except ValueError:
                length = None
            reps[f[0]] = {
                "len": length,
                "circ": f[2] if len(f) > 2 else "",
                "rtype": f[3] if len(f) > 3 else "",
                "cds": f[4] if len(f) > 4 else "",
            }
    return reps


def island_intervals(coord, replicon, start, end):
    out = []
    for seg in (coord.split("+") if coord else []):
        m = _SEG.match(seg.strip())
        if m:
            out.append((m.group(1), min(int(m.group(2)), int(m.group(3))),
                        max(int(m.group(2)), int(m.group(3)))))
    if not out:
        try:
            out = [(replicon, min(int(start), int(end)), max(int(start), int(end)))]
        except ValueError:
            out = []
    return out


def genes_in_intervals(intervals, by_rep):
    genes, seen = [], set()
    for c, lo, hi in intervals:
        for g in by_rep.get(c, []):
            if lo <= g["mid"] <= hi:
                key = (c, g["id"], g["L"], g["R"])
                if key not in seen:
                    seen.add(key)
                    genes.append((c, g))
    return genes


def gene_category(annot, product, pfam):
    a = annot or ""
    if a.startswith(("Y-Int", "S-Int", "S-Core")):
        return "integrase"
    if a.startswith("Integron"):
        return "integron-integrase"
    if a.startswith("Tnp"):
        return "transposase"
    if a.startswith("Xer"):
        return "recombinase"
    text = ((product or "") + " " + (pfam or "")).lower()
    if "transposase" in text or "insertion sequence" in text:
        return "transposase"
    if "integrase" in text or "recombinase" in text or "resolvase" in text:
        return "integrase"
    for cat, kws in _KW:
        if any(k in text for k in kws):
            return cat
    if (product or "").lower() in ("hypothetical protein", "", "putative protein"):
        return "hypothetical"
    return "other"


def revcomp_extract(coord, replicon, start, end, seqs):
    segs = coord.split("+") if coord else ["%s/%s-%s" % (replicon, start, end)]
    out = []
    for seg in segs:
        m = _SEG.match(seg.strip())
        if not m:
            return None
        c, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        s = seqs.get(c)
        if s is None:
            return None
        lo, hi = (a, b) if a <= b else (b, a)
        piece = s[lo - 1:hi]
        out.append(revcomp(piece) if a > b else piece)
    return "".join(out) if out else None


def wrap(seq, width=70):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


BASE_COLS = [
    "genome", "accession", "replicon", "start", "end", "strand", "length_bp",
    "score", "pct_support", "supp", "source", "source_class", "type", "type_class",
    "site", "site_class", "integrase_type", "integrase", "compose", "crossover",
    "foreign", "housekeep", "hypoth", "delta_GC", "dinuc", "tandem_power",
    "tandem_pos", "example_ref", "island_id", "coord",
]
EXTRA_COLS = [
    "phage_score", "ice_score", "intLongest", "deltaint", "deltaside",
    "OLL", "OLR", "ORL", "ORR", "int_site", "int_site_type", "trna_dupe",
    "tRNA_len", "qStart", "qEnd", "bit_score", "tandem_id", "ref_db",
]
GENE_COLS = [
    "n_genes", "n_cds", "n_trna_genes", "n_integrase", "n_transposase",
    "n_hypothetical", "functional_tags",
]
SEQ_COLS = ["attL_isleLseq", "attB_unintSeq", "attR_isleRseq"]
TAIL = ["qc_pass"]

SUMMARY_COLS = [
    "genome", "accession", "status", "n_islands", "n_phage", "n_phage_ICE", "n_ICE",
    "n_other", "n_islander_only", "n_tiger_only", "n_both", "n_tRNA_site",
    "n_protein_site", "total_island_bp", "genome_length_bp", "n_replicons",
    "islands_per_Mb", "pct_genome_in_islands", "n_rejected",
]
GENES_OUT_COLS = [
    "genome", "accession", "island_id", "island_type", "island_source", "replicon",
    "gene_id", "gene_type", "gene_start", "gene_end", "gene_strand", "category",
    "product", "pfam", "annot",
]
REPLICON_COLS = [
    "genome", "accession", "replicon", "replicon_length_bp", "replicon_type", "gc_pct",
    "n_islands", "island_bp", "pct_replicon_in_islands",
]


def island_row(gid, acc, cols, attrs, with_seqs):
    typeok = attrs.get("typeok", "")
    tclass = type_class(typeok)
    length = attrs.get("len", "")
    if not length:
        try:
            length = str(int(cols[4]) - int(cols[3]) + 1)
        except (ValueError, IndexError):
            length = ""
    site = parse_site(attrs.get("ID", ""))
    row = {
        "genome": gid, "accession": acc, "replicon": cols[0], "start": cols[3],
        "end": cols[4], "strand": cols[6], "length_bp": length, "score": cols[5],
        "pct_support": cols[7], "supp": attrs.get("supp", ""),
        "source": cols[1], "source_class": source_class(cols[1]),
        "type": typeok, "type_class": tclass,
        "site": site, "site_class": site_class(site),
        "integrase_type": int_type(attrs.get("ints", "")), "integrase": attrs.get("ints", ""),
        "compose": attrs.get("compose", ""), "crossover": attrs.get("crossover", ""),
        "foreign": attrs.get("foreign", ""), "housekeep": attrs.get("housekeep", ""),
        "hypoth": attrs.get("hypoth", ""), "delta_GC": attrs.get("delta_GC", ""),
        "dinuc": attrs.get("dinuc", ""), "tandem_power": attrs.get("tandem_power", ""),
        "tandem_pos": attrs.get("tandem_pos", ""), "example_ref": attrs.get("gnm", ""),
        "island_id": attrs.get("ID", ""), "coord": attrs.get("coord", ""),
        "phage_score": attrs.get("phage", ""), "ice_score": attrs.get("ice", ""),
        "intLongest": attrs.get("intLongest", ""), "deltaint": attrs.get("deltaint", ""),
        "deltaside": attrs.get("deltaside", ""), "OLL": attrs.get("OLL", ""),
        "OLR": attrs.get("OLR", ""), "ORL": attrs.get("ORL", ""), "ORR": attrs.get("ORR", ""),
        "int_site": attrs.get("int_site", ""), "int_site_type": attrs.get("int_site_type", ""),
        "trna_dupe": attrs.get("trna_dupe", ""), "tRNA_len": attrs.get("tRNA_len", ""),
        "qStart": attrs.get("qStart", ""), "qEnd": attrs.get("qEnd", ""),
        "bit_score": attrs.get("bit_score", ""), "tandem_id": attrs.get("tandem", ""),
        "ref_db": attrs.get("db", ""),
        "qc_pass": "0" if tclass == "Reject" else "1",
    }
    if with_seqs:
        row["attL_isleLseq"] = attrs.get("isleLseq", "")
        row["attB_unintSeq"] = attrs.get("unintSeq", "")
        row["attR_isleRseq"] = attrs.get("isleRseq", "")
    return row


def fasta_header(row):
    tag = row["accession"] or row["genome"]
    iid = re.sub(r"\s+", "_", row["island_id"] or "island")
    return ">%s__%s replicon=%s loc=%s-%s strand=%s type=%s source=%s len=%s compose=%s" % (
        tag, iid, row["replicon"], row["start"], row["end"], row["strand"],
        row["type"] or "NA", row["source_class"], row["length_bp"], row["compose"] or "NA")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outbase", default="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/tiger_islander/out")
    ap.add_argument("--isles-name", default="islesFinal.gff")
    ap.add_argument("--gff-name", default="genome.gff")
    ap.add_argument("--stats-name", default="genome.stats")
    ap.add_argument("--genome-name", default="genome.fa")
    ap.add_argument("--out-table", default="island_calls.tsv")
    ap.add_argument("--out-summary", default="island_summary_per_genome.tsv")
    ap.add_argument("--out-genes", default="island_genes.tsv")
    ap.add_argument("--out-replicons", default="replicon_summary.tsv")
    ap.add_argument("--out-missing", default="genomes_without_islesFinal.txt")
    ap.add_argument("--fasta", default="")
    ap.add_argument("--include-rejects", action="store_true")
    ap.add_argument("--with-seqs", action="store_true", help="add attL/attB/attR columns to the island table")
    ap.add_argument("--no-genes", action="store_true", help="skip genome.gff cargo extraction")
    ap.add_argument("--no-stats", action="store_true", help="skip genome.stats / per-replicon / density")
    args = ap.parse_args()

    isle_cols = BASE_COLS + EXTRA_COLS + GENE_COLS + (SEQ_COLS if args.with_seqs else []) + TAIL
    genome_dirs = sorted(d for d in glob.glob(os.path.join(args.outbase, "*")) if os.path.isdir(d))
    if not genome_dirs:
        sys.exit("no genome subdirectories under %s" % args.outbase)

    missing, summaries = [], []
    n_genomes = n_completed = n_islands = n_rejected = 0
    n_seq_written = n_seq_failed = n_no_genome_fa = n_genes_rows = 0
    tot_type, tot_source, tot_site = {}, {}, {}

    tbl = open(args.out_table, "w", newline="")
    w = csv.DictWriter(tbl, fieldnames=isle_cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    fa = open(args.fasta, "w") if args.fasta else None
    gw_fh = open(args.out_genes, "w", newline="")
    gw = csv.DictWriter(gw_fh, fieldnames=GENES_OUT_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    gw.writeheader()
    rep_fh = open(args.out_replicons, "w", newline="")
    repw = csv.DictWriter(rep_fh, fieldnames=REPLICON_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
    repw.writeheader()

    for gd in genome_dirs:
        gid = os.path.basename(gd)
        acc = acc_re(gid) or gid   # fall back to genome id when the name has no GC[AF]_ accession
                                   # (e.g. nanopore IDs like G0023_i2) so downstream joins on
                                   # 'accession' (defense_islands, geNomad merge, --compare) work
        path = os.path.join(gd, args.isles_name)
        n_genomes += 1
        if not os.path.isfile(path):
            missing.append(gid)
            summaries.append({"genome": gid, "accession": acc, "status": "MISSING_islesFinal"})
            continue
        n_completed += 1
        g = {"genome": gid, "accession": acc, "status": "completed", "n_islands": 0,
             "n_phage": 0, "n_phage_ICE": 0, "n_ICE": 0, "n_other": 0,
             "n_islander_only": 0, "n_tiger_only": 0, "n_both": 0,
             "n_tRNA_site": 0, "n_protein_site": 0, "total_island_bp": 0, "n_rejected": 0}

        # lazy per-genome resources
        gseqs = None
        gseqs_tried = False
        by_rep = None
        gff_tried = False
        stats = read_genome_stats(os.path.join(gd, args.stats_name)) if not args.no_stats and os.path.isfile(os.path.join(gd, args.stats_name)) else {}
        rep_island_bp, rep_island_n = {}, {}

        with open(path) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 9:
                    continue
                attrs = parse_attrs(cols[8])
                row = island_row(gid, acc, cols, attrs, args.with_seqs)
                is_reject = row["qc_pass"] == "0"
                if is_reject:
                    g["n_rejected"] += 1
                    n_rejected += 1
                if is_reject and not args.include_rejects:
                    continue

                intervals = island_intervals(row["coord"], row["replicon"], row["start"], row["end"])

                # gene cargo (genome.gff)
                if not args.no_genes:
                    if not gff_tried:
                        gff_tried = True
                        gffp = os.path.join(gd, args.gff_name)
                        by_rep = read_genome_gff(gffp) if os.path.isfile(gffp) else None
                    if by_rep is not None:
                        genes = genes_in_intervals(intervals, by_rep)
                        n_cds = n_trna = n_int = n_tnp = n_hyp = 0
                        tags = set()
                        for c, gene in genes:
                            cat = gene_category(gene["annot"], gene["product"], gene["pfam"])
                            if gene["type"] == "CDS":
                                n_cds += 1
                            elif gene["type"] in ("tRNA", "tmRNA", "rRNA"):
                                n_trna += 1
                            if cat in ("integrase", "integron-integrase"):
                                n_int += 1
                            elif cat == "transposase":
                                n_tnp += 1
                            elif cat == "hypothetical":
                                n_hyp += 1
                            if cat not in ("hypothetical", "other"):
                                tags.add(cat)
                            gw.writerow({
                                "genome": gid, "accession": acc, "island_id": row["island_id"],
                                "island_type": row["type"], "island_source": row["source_class"],
                                "replicon": c, "gene_id": gene["id"], "gene_type": gene["type"],
                                "gene_start": gene["L"], "gene_end": gene["R"], "gene_strand": gene["strand"],
                                "category": cat, "product": gene["product"], "pfam": gene["pfam"],
                                "annot": gene["annot"],
                            })
                            n_genes_rows += 1
                        row.update({"n_genes": len(genes), "n_cds": n_cds, "n_trna_genes": n_trna,
                                    "n_integrase": n_int, "n_transposase": n_tnp, "n_hypothetical": n_hyp,
                                    "functional_tags": ";".join(sorted(tags))})

                w.writerow(row)

                # island sequence (genome.fa)
                if fa is not None:
                    if not gseqs_tried:
                        gseqs_tried = True
                        gfa = os.path.join(gd, args.genome_name)
                        if os.path.isfile(gfa):
                            gseqs = read_fasta(gfa)
                        else:
                            n_no_genome_fa += 1
                    seq = revcomp_extract(row["coord"], row["replicon"], row["start"], row["end"], gseqs) if gseqs else None
                    if seq:
                        fa.write(fasta_header(row) + "\n" + wrap(seq) + "\n")
                        n_seq_written += 1
                    else:
                        n_seq_failed += 1

                # per-replicon island bp (all written islands, including rejects if asked)
                for c, lo, hi in intervals:
                    rep_island_bp[c] = rep_island_bp.get(c, 0) + (hi - lo + 1)

                if is_reject:
                    continue
                # passing-island tallies
                rep_island_n[row["replicon"]] = rep_island_n.get(row["replicon"], 0) + 1
                g["n_islands"] += 1
                n_islands += 1
                tc, sc, stc = row["type_class"], row["source_class"], row["site_class"]
                tot_type[tc] = tot_type.get(tc, 0) + 1
                tot_source[sc] = tot_source.get(sc, 0) + 1
                tot_site[stc] = tot_site.get(stc, 0) + 1
                g["n_phage"] += tc == "phage"
                g["n_phage_ICE"] += tc == "phage_ICE"
                g["n_ICE"] += tc == "ICE"
                g["n_other"] += tc == "other"
                g["n_both"] += sc == "both"
                g["n_islander_only"] += sc == "Islander"
                g["n_tiger_only"] += sc == "TIGER"
                g["n_tRNA_site"] += stc == "tRNA/tmRNA"
                g["n_protein_site"] += stc == "protein/other"
                try:
                    g["total_island_bp"] += int(row["length_bp"])
                except (ValueError, TypeError):
                    pass

        # genome length & density
        glen = sum(v["len"] for v in stats.values() if v["len"]) if stats else 0
        if not glen and gseqs:
            glen = sum(len(s) for s in gseqs.values())
        g["genome_length_bp"] = glen or ""
        g["n_replicons"] = len(stats) if stats else (len(gseqs) if gseqs else "")
        if glen:
            g["islands_per_Mb"] = round(g["n_islands"] / (glen / 1e6), 3)
            g["pct_genome_in_islands"] = round(100.0 * g["total_island_bp"] / glen, 3)
        summaries.append(g)

        # per-replicon rows (union of stats replicons and any with islands)
        if not args.no_stats:
            rep_ids = set(stats.keys()) | set(rep_island_bp.keys()) | set(rep_island_n.keys())
            for c in sorted(rep_ids):
                rlen = stats.get(c, {}).get("len") if stats else None
                if not rlen and gseqs and c in gseqs:
                    rlen = len(gseqs[c])
                ibp = rep_island_bp.get(c, 0)
                repw.writerow({
                    "genome": gid, "accession": acc, "replicon": c,
                    "replicon_length_bp": rlen if rlen else "",
                    "replicon_type": stats.get(c, {}).get("rtype", "") if stats else "",
                    "gc_pct": gc_pct(gseqs[c]) if (gseqs and c in gseqs) else "",
                    "n_islands": rep_island_n.get(c, 0), "island_bp": ibp,
                    "pct_replicon_in_islands": round(100.0 * ibp / rlen, 3) if rlen else "",
                })

    tbl.close()
    gw_fh.close()
    rep_fh.close()
    if fa is not None:
        fa.close()

    with open(args.out_summary, "w", newline="") as fh:
        ws = csv.DictWriter(fh, fieldnames=SUMMARY_COLS, delimiter="\t", lineterminator="\n",
                            extrasaction="ignore", restval="")
        ws.writeheader()
        for g in summaries:
            ws.writerow(g)

    with open(args.out_missing, "w") as fh:
        for gid in missing:
            fh.write(gid + "\n")

    e = sys.stderr.write
    g_with = sum(1 for g in summaries if str(g.get("n_islands", "")).isdigit() and g["n_islands"] > 0)
    e("\n=== island collection summary ===\n")
    e("genome dirs found:        %d\n" % n_genomes)
    e("with islesFinal.gff:      %d\n" % n_completed)
    e("missing islesFinal.gff:   %d  (-> %s)\n" % (len(missing), args.out_missing))
    e("genomes with >=1 island:  %d\n" % g_with)
    e("QC-passing islands:       %d\n" % n_islands)
    e("rejected islands:         %d\n" % n_rejected)
    e("by type:    %s\n" % (", ".join("%s=%d" % (k, tot_type[k]) for k in sorted(tot_type)) or "-"))
    e("by source:  %s\n" % (", ".join("%s=%d" % (k, tot_source[k]) for k in sorted(tot_source)) or "-"))
    e("by site:    %s\n" % (", ".join("%s=%d" % (k, tot_site[k]) for k in sorted(tot_site)) or "-"))
    if not args.no_genes:
        e("island-gene (cargo) rows: %d  (-> %s)\n" % (n_genes_rows, args.out_genes))
    if not args.no_stats:
        e("per-replicon rows:        (-> %s)\n" % args.out_replicons)
    if fa is not None:
        e("island sequences written: %d  (-> %s)\n" % (n_seq_written, args.fasta))
        if n_seq_failed:
            e("  sequence extraction failed: %d\n" % n_seq_failed)
        if n_no_genome_fa:
            e("  genomes missing %s: %d\n" % (args.genome_name, n_no_genome_fa))
    e("\ntable:    %s\nsummary:  %s\ngenes:    %s\nreplicons:%s\nmissing:  %s\n"
      % (args.out_table, args.out_summary, args.out_genes, args.out_replicons, args.out_missing))


if __name__ == "__main__":
    main()
