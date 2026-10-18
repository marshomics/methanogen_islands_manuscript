#!/usr/bin/env python3
"""
build_nuccore_assembly_map.py

Map every nucleotide (contig / replicon) accession to its genome assembly, so the island
presence/absence comparators (which `island_reblast.py` reports as DB subject ids like
`gb|CP070332.2|`) can be resolved to a GTDB species. Built entirely from the genome FASTAs you
already have, no NCBI calls: each FASTA belongs to one assembly, and every sequence header in it
is a contig of that assembly.

Two input layouts (use whichever matches your run):
  --tiger-outbase DIR   walk DIR/<genome>/<genome-name>  (the per-genome genome.fa TIGER used;
                        the assembly accession is taken from the <genome> directory name)
  --genome-dir DIR      a flat directory of assembly FASTAs (assembly accession taken from each
                        filename); --pattern sets the glob(s), default "*.fna,*.fa,*.fasta" (+.gz)

FASTA headers are parsed for the bare accession, handling both `>CP070332.2 ...` and NCBI
`>gb|CP070332.2| ...` deflines. With --meta (GTDB ar53 metadata) the output also carries
gtdb_species / gtdb_genus for a quick QC, but `aggregate_island_presence_absence.py --genome-map`
only needs the first two columns (nuccore_accession <tab> assembly_accession).

Output (--out, default nuccore_assembly_map.tsv): nuccore_accession, assembly_accession[, gtdb_species, gtdb_genus]

Run:        python3 build_nuccore_assembly_map.py --tiger-outbase OUT --meta ar53_metadata_r232.tsv --out map.tsv
Self-test:  python3 build_nuccore_assembly_map.py --selftest
"""
import argparse, glob, gzip, os, re, sys

ASSEMBLY_RE = re.compile(r"GC[AF]_\d+\.\d+")
ACC_RE = re.compile(r"^[A-Za-z]{1,6}(?:_[A-Za-z]{1,6})?\d{4,}\.\d+$")


def assembly_of(path_or_name):
    m = ASSEMBLY_RE.search(path_or_name)
    return m.group(0) if m else None


def acc_from_header(header):
    """header = text after '>'. Return the bare nucleotide accession."""
    tok = header.split()[0] if header.split() else header
    if "|" in tok:
        parts = [p for p in tok.split("|") if p]
        for p in parts:                       # prefer the field that looks like an accession
            if ACC_RE.match(p):
                return p
        # NCBI defline form db|ACC| -> second field; else last non-empty
        if len(parts) >= 2 and parts[0].lower() in ("gb", "emb", "dbj", "ref", "tpg", "tpe", "lcl", "gi"):
            return parts[1]
        return parts[-1] if parts else tok
    return tok


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def iter_genome_fastas(tiger_outbase, genome_name, genome_dir, patterns):
    if tiger_outbase:
        for entry in sorted(os.scandir(tiger_outbase), key=lambda e: e.name):
            if entry.is_dir():
                fa = os.path.join(entry.path, genome_name)
                for cand in (fa, fa + ".gz"):
                    if os.path.exists(cand):
                        yield entry.name, cand
                        break
    if genome_dir:
        for pat in patterns:
            for f in sorted(glob.glob(os.path.join(genome_dir, pat))) + \
                     sorted(glob.glob(os.path.join(genome_dir, pat + ".gz"))):
                yield os.path.basename(f), f


def build(tiger_outbase, genome_name, genome_dir, patterns, meta, out):
    sp_by_nk, ge_by_nk = {}, {}
    if meta and os.path.exists(meta):
        import csv
        with open(meta) as fh:
            r = csv.DictReader(fh, delimiter="\t")
            for row in r:
                a = row.get("accession", "")
                m = re.search(r"GC[AF]_(\d+\.\d+)", a)
                if not m:
                    continue
                nk = m.group(1)
                tax = row.get("gtdb_taxonomy", "")
                sp = ge = ""
                for t in tax.split(";"):
                    t = t.strip()
                    if t.startswith("s__"):
                        sp = t[3:]
                    elif t.startswith("g__"):
                        ge = t[3:]
                sp_by_nk[nk] = sp
                ge_by_nk[nk] = ge

    n_files = n_contigs = n_noasm = 0
    seen = set()
    with open(out, "w") as o:
        hdr = ["nuccore_accession", "assembly_accession"]
        if sp_by_nk:
            hdr += ["gtdb_species", "gtdb_genus"]
        o.write("\t".join(hdr) + "\n")
        for name, path in iter_genome_fastas(tiger_outbase, genome_name, genome_dir, patterns):
            asm = assembly_of(name) or assembly_of(path)
            if not asm:
                n_noasm += 1
                continue
            n_files += 1
            nk = re.search(r"GC[AF]_(\d+\.\d+)", asm).group(1)
            extra = ([sp_by_nk.get(nk, ""), ge_by_nk.get(nk, "")] if sp_by_nk else [])
            try:
                with open_any(path) as fh:
                    for line in fh:
                        if line[:1] == ">":
                            acc = acc_from_header(line[1:].rstrip("\n"))
                            if acc and acc not in seen:
                                seen.add(acc)
                                o.write("\t".join([acc, asm] + extra) + "\n")
                                n_contigs += 1
            except (OSError, UnicodeDecodeError) as ex:
                sys.stderr.write(f"  skip {path}: {ex}\n")
    sys.stderr.write(f"[map] assemblies: {n_files}; contigs mapped: {n_contigs}; "
                     f"files with no assembly accession in name: {n_noasm}\n")
    sys.stderr.write(f"[map] wrote {out}\n")
    return n_contigs


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    # tiger-outbase layout: <outbase>/<genome>/genome.fa
    ob = os.path.join(d, "out"); os.makedirs(os.path.join(ob, "GCA_000006805.1_ASM680v1_genomic"))
    with open(os.path.join(ob, "GCA_000006805.1_ASM680v1_genomic", "genome.fa"), "w") as f:
        f.write(">gb|CP070332.2| Halobacterium chromosome\nACGT\n>CP070333.1 plasmid\nACGT\n")
    # flat genome-dir layout with an NCBI-style and a plain header, plus a .gz
    gd = os.path.join(d, "gd"); os.makedirs(gd)
    with open(os.path.join(gd, "GCF_000025625.1_ASM2562v1.fna"), "w") as f:
        f.write(">emb|AM774415.1| Haloferax\nACGT\n>NZ_CP012345.1 contig2\nACGT\n")
    import gzip as gz
    with gz.open(os.path.join(gd, "GCA_000222.1.fasta.gz"), "wt") as f:
        f.write(">JAQMIA010000035.1 ctg\nACGT\n")
    meta = os.path.join(d, "m.tsv")
    with open(meta, "w") as f:
        f.write("accession\tgtdb_taxonomy\n")
        f.write("GB_GCA_000006805.1\td__Archaea;p__P;c__C;o__O;f__F;g__Halobacterium;s__Halobacterium salinarum\n")
    out = os.path.join(d, "map.tsv")
    n = build(ob, "genome.fa", gd, ["*.fna", "*.fa", "*.fasta"], meta, out)
    rows = [l.rstrip("\n").split("\t") for l in open(out)]
    body = {r[0]: r[1] for r in rows[1:]}
    assert body["CP070332.2"] == "GCA_000006805.1", body
    assert body["CP070333.1"] == "GCA_000006805.1", body
    assert body["AM774415.1"] == "GCF_000025625.1", body
    assert body["NZ_CP012345.1"] == "GCF_000025625.1", body
    assert body["JAQMIA010000035.1"] == "GCA_000222.1", body
    # species annotation present
    assert rows[0][2] == "gtdb_species" and dict(zip(rows[0], rows[1])).get("gtdb_species") == "Halobacterium salinarum"
    # header parser unit checks
    assert acc_from_header("gb|CP070332.2| desc") == "CP070332.2"
    assert acc_from_header("CP070333.1 plasmid") == "CP070333.1"
    assert acc_from_header("emb|AM774415.1|") == "AM774415.1"
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tiger-outbase", default="", help="DIR with per-genome subdirs each holding --genome-name")
    ap.add_argument("--genome-name", default="genome.fa")
    ap.add_argument("--genome-dir", default="", help="flat directory of assembly FASTAs")
    ap.add_argument("--pattern", default="*.fna,*.fa,*.fasta", help="comma-separated globs for --genome-dir")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv", help="GTDB ar53 metadata (optional QC annotation)")
    ap.add_argument("--out", default="nuccore_assembly_map.tsv")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif not (a.tiger_outbase or a.genome_dir):
        sys.exit("Provide --tiger-outbase or --genome-dir (or --selftest).")
    else:
        build(a.tiger_outbase or None, a.genome_name, a.genome_dir or None,
              [p.strip() for p in a.pattern.split(",") if p.strip()], a.meta or None, a.out)
