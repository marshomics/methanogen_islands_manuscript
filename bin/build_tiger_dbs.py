#!/usr/bin/env python3
"""
build_tiger_dbs.py
==================

Build per-species reference BLAST databases for TIGER from genomes you already
have locally, bypassing SmartDBs' NCBI re-download. For an archaea-only TIGER
run this is the cheapest path: it reuses your downloaded GTDB archaeal genomes
and never touches the bacterial half.

TIGER's `-db` is a BLAST database of reference genomes of the query's species.
This script:
  1. reads GTDB taxonomy from the ar53 metadata and maps each genome to its
     local FASTA by GenBank accession;
  2. groups genomes by GTDB species; for a species with fewer than --min-refs
     local genomes (e.g. singletons) it climbs the taxonomy (genus -> family ->
     order -> class) until the group has enough reference genomes, so TIGER can
     always find an uninterrupted reference;
  3. caps each group at --max-refs genomes (GTDB representatives first) to keep
     BLAST fast;
  4. concatenates the members and runs `makeblastdb -parse_seqids -dbtype nucl`,
     the exact format SmartDBs produces (so it is drop-in for `tiger.pl -db`),
     laid out as <outdir>/<class>/<family>/<dbname>;
  5. writes genome_to_db.tsv mapping every query genome to the db it should use.

Note vs SmartDBs: SmartDBs uses Mash distances to pick a diverse, size-tuned
reference set per species; this uses representatives-first within the taxon,
which is a reasonable, reproducible approximation but not identical.

Usage
-----
  python3 build_tiger_dbs.py \
      --metadata data/metadata/ar53_metadata_r232.tsv \
      --genome-dir /ebio/abt3_scratch/jmarsh/.../gtdb_archaea/seqs \
      --outdir /ebio/abt3_scratch/jmarsh/.../gtdb_archaea/tiger_dbs \
      --min-refs 3 --max-refs 200 --threads 8
Then per query genome, set TIGER -db to the db_prefix from genome_to_db.tsv.

Requires: makeblastdb (NCBI BLAST+), Python 3. No third-party packages.
"""

import argparse
import csv
import glob
import os
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

csv.field_size_limit(10 ** 7)
RANKS = ["species", "genus", "family", "order", "class"]
PREFIX = {"species": "s__", "genus": "g__", "family": "f__", "order": "o__", "class": "c__"}


def acc_re(s):
    m = re.search(r"GC[AF]_\d+\.\d+", s or "")
    return m.group(0) if m else ""


def sanitize(s):
    return re.sub(r"[^A-Za-z0-9.]+", "_", s).strip("_") or "NA"


def parse_tax(tax):
    d = {r: "" for r in RANKS}
    for tok in (tax or "").split(";"):
        tok = tok.strip()
        for r, p in PREFIX.items():
            if tok.startswith(p):
                d[r] = tok[len(p):].strip()
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--genome-dir", required=True)
    ap.add_argument("--pattern", default="*.fna")
    ap.add_argument("--outdir", default="tiger_dbs")
    ap.add_argument("--acc-col", default="ncbi_genbank_assembly_accession")
    ap.add_argument("--tax-col", default="gtdb_taxonomy")
    ap.add_argument("--rep-col", default="gtdb_representative")
    ap.add_argument("--min-refs", type=int, default=3)
    ap.add_argument("--max-refs", type=int, default=200)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--makeblastdb", default="makeblastdb")
    ap.add_argument("--no-build", action="store_true", help="plan + write tables, skip makeblastdb")
    args = ap.parse_args()

    # local genomes by accession
    file_by_acc = {}
    for p in glob.glob(os.path.join(args.genome_dir, args.pattern)):
        a = acc_re(os.path.basename(p))
        if a:
            file_by_acc.setdefault(a, p)
    sys.stderr.write("local genome files: %d\n" % len(file_by_acc))

    # metadata: accession -> taxonomy + rep
    info = {}
    with open(args.metadata, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a = acc_re(r.get(args.acc_col, ""))
            if not a or a not in file_by_acc:
                continue
            tx = parse_tax(r.get(args.tax_col, ""))
            if not tx["species"]:
                continue
            rep = str(r.get(args.rep_col, "")).strip().lower() in ("t", "true", "1", "yes")
            info[a] = {"tax": tx, "rep": rep, "file": file_by_acc[a]}
    sys.stderr.write("genomes with taxonomy + local file: %d\n" % len(info))
    if not info:
        sys.exit("no genomes matched between metadata and --genome-dir")

    # members per taxon at each rank
    by_rank = {r: {} for r in RANKS}
    for a, d in info.items():
        for r in RANKS:
            t = d["tax"][r]
            if t:
                by_rank[r].setdefault(t, []).append(a)

    # resolve each species to the lowest rank whose taxon has >= min_refs genomes
    def resolve(species_acc_list, sp_tax):
        for r in RANKS:
            t = sp_tax[r]
            if t and len(by_rank[r].get(t, [])) >= args.min_refs:
                return r, t
        # nothing reaches min_refs; use the highest available rank we have
        for r in reversed(RANKS):
            if sp_tax[r]:
                return r, sp_tax[r]
        return "species", sp_tax["species"]

    # group_key -> set(accessions); and genome -> group_key
    groups = {}
    genome_group = {}
    for sp, accs in by_rank["species"].items():
        sp_tax = info[accs[0]]["tax"]
        level, taxon = resolve(accs, sp_tax)
        gkey = (level, taxon)
        members = by_rank[level][taxon]
        groups[gkey] = members
        for a in accs:
            genome_group[a] = gkey

    # cap members (reps first, then by accession) and pick a lineage for layout
    def cap(members):
        members = sorted(members, key=lambda a: (0 if info[a]["rep"] else 1, a))
        return members[:args.max_refs]

    def dbname(level, taxon):
        suffix = "" if level == "species" else "__" + level
        return sanitize(taxon) + suffix

    os.makedirs(args.outdir, exist_ok=True)
    plan = []  # (gkey, db_prefix, fa_path, members)
    for (level, taxon), members in groups.items():
        rep_lin = info[members[0]]["tax"]
        cls = sanitize(rep_lin["class"] or "NA"); fam = sanitize(rep_lin["family"] or "NA")
        d = os.path.join(args.outdir, cls, fam)
        os.makedirs(d, exist_ok=True)
        name = dbname(level, taxon)
        prefix = os.path.join(d, name)
        plan.append(((level, taxon), prefix, prefix + ".fa", cap(members)))

    # write lookups before building (so they exist even with --no-build)
    with open(os.path.join(args.outdir, "db_summary.tsv"), "w", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(["db_name", "level", "taxon", "n_members", "db_prefix"])
        for (level, taxon), prefix, fa, mem in plan:
            w.writerow([os.path.basename(prefix), level, taxon, len(mem), os.path.abspath(prefix)])
    prefix_by_group = {gkey: prefix for gkey, prefix, fa, mem in plan}
    with open(os.path.join(args.outdir, "genome_to_db.tsv"), "w", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "gtdb_species", "db_level", "db_taxon", "db_prefix", "genome_file"])
        for a, d in sorted(info.items()):
            gkey = genome_group[a]
            w.writerow([a, d["tax"]["species"], gkey[0], gkey[1],
                        os.path.abspath(prefix_by_group[gkey]), d["file"]])

    sys.stderr.write("databases to build: %d (from %d genomes)\n" % (len(plan), len(info)))
    levels = {}
    for (lvl, _), *_ in plan:
        levels[lvl] = levels.get(lvl, 0) + 1
    sys.stderr.write("  by level: %s\n" % levels)
    if args.no_build:
        sys.stderr.write("wrote db_summary.tsv + genome_to_db.tsv (--no-build; databases not built)\n")
        return

    if shutil.which(args.makeblastdb) is None:
        sys.exit("makeblastdb not found (conda install -c bioconda blast); or use --no-build")

    def build(item):
        (level, taxon), prefix, fa, members = item
        with open(fa, "wb") as out:
            for a in members:
                with open(info[a]["file"], "rb") as src:
                    shutil.copyfileobj(src, out)
        rc = os.system("%s -parse_seqids -in '%s' -dbtype nucl -out '%s' -title '%s' >/dev/null 2>&1"
                       % (args.makeblastdb, fa, prefix, os.path.basename(prefix)))
        if rc == 0:
            os.remove(fa)            # keep only the BLAST db, drop the concatenated fasta
        return os.path.basename(prefix), rc, len(members)

    ok = fail = 0
    with ThreadPoolExecutor(max_workers=args.threads) as ex:
        for name, rc, n in [f.result() for f in as_completed(ex.submit(build, it) for it in plan)]:
            ok += rc == 0; fail += rc != 0
            if rc != 0:
                sys.stderr.write("  FAILED makeblastdb: %s\n" % name)

    print("\n=== summary ===", file=sys.stderr)
    print("databases built: %d | failed: %d | genomes used: %d" % (ok, fail, len(info)), file=sys.stderr)
    print("lookup: %s/genome_to_db.tsv  (per-query TIGER -db)" % args.outdir, file=sys.stderr)


if __name__ == "__main__":
    main()
