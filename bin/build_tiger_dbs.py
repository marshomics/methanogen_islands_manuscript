#!/usr/bin/env python3
"""
build_tiger_dbs.py
==================

Per-taxon reference BLAST databases for TIGER from local genomes (run_pipeline.sh --ref-meta), instead of one
combined database of all inputs.

  1. genomes: --genome-list (one path per line; what run_pipeline.sh passes) or --genome-dir + --pattern. The
     genome id is the file name minus .gz and the sequence extension (contract 2.3), the same id
     run_one_genome.sh uses; .fna/.fa/.fasta/.fas, optionally gzipped.
  2. taxonomy: GTDB metadata (accession or ncbi_genbank_assembly_accession + gtdb_taxonomy) or a GTDB-Tk summary
     (user_genome + classification). A genome is matched to a metadata row by --genome-map (genome_id ->
     metadata accession), else by its genome id, else by the GCA_/GCF_ accession in its id (exact, then the
     GCA/GCF twin with the same number and version). GTDB's RS_/GB_ prefixes are ignored.
  3. reference set per species: the lowest rank, up to --max-level (default genus), whose taxon holds at least
     --min-refs genomes OTHER than the query (the query is removed again at run time by leave-one-out). When even
     --max-level has fewer, its taxon is used if it has any other genome and the genome is flagged
     below_min_refs; with no other genome at all the genome is unplaced (error).
  4. at most --max-refs members per DB (GTDB representatives first, then by id).
  5. each DB is built from renamed contigs (<genome_id>__<contig>, contract section 1), every member file
     normalised (CRLF, missing final newline, gzip), with a members manifest <db>.members.tsv (accession,
     source_file, sha256, n_contigs); an existing DB is reused only when its manifest is identical.
  6. genome_to_db.tsv (accession = genome id, gtdb_species, db_level, db_taxon, db_prefix, genome_file, n_refs,
     below_min_refs, metadata_accession) and db_summary.tsv are removed at the start and written only after every
     DB was built, so a failed run never leaves a lookup behind.

Exit status: 0 success; 1 a DB failed to build, a genome could not be placed or matched, or an input is invalid.

  python3 build_tiger_dbs.py --metadata ar53_metadata.tsv --genome-list logs/genomes.list --outdir tiger_dbs
"""

import argparse
import csv
import glob
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402

csv.field_size_limit(10 ** 8)
RANKS = ["species", "genus", "family", "order", "class"]
PREFIX = {"species": "s__", "genus": "g__", "family": "f__", "order": "o__", "class": "c__"}
DEFAULT_PATTERNS = ["*.fna", "*.fa", "*.fasta", "*.fas", "*.fna.gz", "*.fa.gz", "*.fasta.gz", "*.fas.gz"]
ACC_RE = re.compile(r"GC[AF]_\d+\.\d+")


def strip_gtdb_prefix(a):
    a = (a or "").strip()
    return a[3:] if a[:3] in ("RS_", "GB_") else a


def twin(acc):
    return ("GCF_" + acc[4:]) if acc.startswith("GCA_") else ("GCA_" + acc[4:]) if acc.startswith("GCF_") else ""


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


def fasta_records(path):
    """(line, is_header) of one assembly, normalised exactly as run_one_genome.sh stages it."""
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rb") as fh:
        text = fh.read().decode("latin-1").replace("\r\n", "\n").replace("\r", "\n")
    for ln in text.split("\n"):
        if ln.strip():
            yield (ln.rstrip(), True) if ln.startswith(">") else (ln.strip(), False)


def genome_digest(gid, path):
    """sha256 (same as run_one_genome.sh input_sha256), contig ids; validates the reference-DB identifiers."""
    h, first, contigs = hashlib.sha256(), True, []
    for ln, is_header in fasta_records(path):
        h.update((ln if first else "\n" + ln).encode("latin-1"))
        first = False
        if is_header:
            cid = ln[1:].split(None, 1)[0] if ln[1:].strip() else ""
            if not cid or "|" in cid or "__" in cid:
                raise ValueError("%s: contig identifier %r is empty or contains '|' or '__'" % (path, cid))
            if len(gid) + 2 + len(cid) > 50:
                raise ValueError("%s: %s__%s exceeds the 50-character makeblastdb -parse_seqids limit" % (path, gid, cid))
            contigs.append(cid)
    if not contigs:
        raise ValueError("%s contains no sequences" % path)
    if len(set(contigs)) != len(contigs):
        raise ValueError("%s has duplicate contig identifiers" % path)
    return h.hexdigest(), len(contigs)


def pick_column(header, wanted, candidates, what):
    if wanted:
        if wanted not in header:
            sys.exit("ERROR: --metadata lacks the %s column %r; columns: %s" % (what, wanted, ", ".join(header[:20])))
        return wanted
    for c in candidates:
        if c in header:
            return c
    sys.exit("ERROR: --metadata has none of the %s columns %s (set it explicitly)" % (what, ", ".join(candidates)))


def build_one(item, makeblastdb):
    """Build one DB unless its manifest is unchanged. Returns (prefix, status, message)."""
    prefix, members, manifest_text = item["prefix"], item["members"], item["manifest"]
    mpath = prefix + ".members.tsv"
    if os.path.exists(mpath) and open(mpath).read() == manifest_text:
        chk = subprocess.run(["blastdbcmd", "-db", prefix, "-info"], capture_output=True, text=True)
        if chk.returncode == 0:
            return prefix, "reused", "manifest unchanged"
    d = os.path.dirname(prefix)
    base = os.path.basename(prefix)
    if os.path.exists(mpath):
        os.remove(mpath)
    for f in os.listdir(d):
        if f.startswith(base + ".") and f != base + ".members.tsv":
            os.remove(os.path.join(d, f))
    fa = prefix + ".build.fna"
    with open(fa, "w", encoding="latin-1") as out:
        for gid, path in members:
            for ln, is_header in fasta_records(path):
                out.write(">%s__%s\n" % (gid, ln[1:].split(None, 1)[0]) if is_header else ln + "\n")
    r = subprocess.run([makeblastdb, "-parse_seqids", "-in", fa, "-dbtype", "nucl", "-out", prefix, "-title", base],
                       capture_output=True, text=True)
    os.remove(fa)
    if r.returncode != 0:
        return prefix, "failed", (r.stderr or r.stdout).strip()[-300:]
    mio.write_text_atomic(manifest_text, mpath)
    return prefix, "built", "%d members" % len(members)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", required=True, help="GTDB metadata TSV or GTDB-Tk summary")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--genome-list", help="file with one genome path per line (run_pipeline.sh passes logs/genomes.list)")
    src.add_argument("--genome-dir", help="directory of genome assemblies")
    ap.add_argument("--pattern", action="append", default=None,
                    help="glob in --genome-dir (repeatable; default: %s)" % " ".join(DEFAULT_PATTERNS))
    ap.add_argument("--genome-map", default="", help="TSV genome_id<TAB>metadata_accession (header line required)")
    ap.add_argument("--outdir", default="tiger_dbs")
    ap.add_argument("--acc-col", default="", help="metadata accession column (default: accession, user_genome or "
                                                  "ncbi_genbank_assembly_accession)")
    ap.add_argument("--tax-col", default="", help="taxonomy column (default: gtdb_taxonomy or classification)")
    ap.add_argument("--rep-col", default="gtdb_representative")
    ap.add_argument("--min-refs", type=int, default=3, help="reference genomes required besides the query")
    ap.add_argument("--max-refs", type=int, default=200)
    ap.add_argument("--max-level", default="genus", choices=RANKS, help="highest rank used for a reference set")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--makeblastdb", default="makeblastdb")
    ap.add_argument("--no-build", action="store_true", help="plan and write the tables only")
    a = ap.parse_args(argv)
    if a.min_refs < 1 or a.max_refs < 2 or a.threads < 1:
        ap.error("--min-refs >= 1, --max-refs >= 2 and --threads >= 1 are required")
    # A lookup from an earlier run must never survive a run that fails or changes the plan (CC-25): remove it first;
    # it is written again only after every database of this run was built.
    gtd_path, summ_path = os.path.join(a.outdir, "genome_to_db.tsv"), os.path.join(a.outdir, "db_summary.tsv")
    for stale in (gtd_path, summ_path):
        if os.path.exists(stale):
            os.remove(stale)

    # genomes and their ids (contract 2.3)
    if a.genome_list:
        paths = [l.strip() for l in open(a.genome_list) if l.strip()]
    else:
        paths = sorted({p for pat in (a.pattern or DEFAULT_PATTERNS)
                        for p in glob.glob(os.path.join(a.genome_dir, pat)) if os.path.isfile(p)})
    if not paths:
        sys.exit("ERROR: no genome files given")
    files = {}
    for p in paths:
        if not os.path.isfile(p):
            sys.exit("ERROR: genome file not found: %s" % p)
        gid = mio.norm_acc(p)
        if gid in files:
            sys.exit("ERROR: genome id %s comes from two files: %s and %s" % (gid, files[gid], p))
        files[gid] = os.path.abspath(p)
    sys.stderr.write("genome files: %d\n" % len(files))

    # metadata rows by normalised accession
    with open(a.metadata, newline="") as fh:
        rd = csv.DictReader((l.replace("\r", "") for l in fh), delimiter="\t")
        header = rd.fieldnames or []
        acc_col = pick_column(header, a.acc_col, ["accession", "user_genome", "ncbi_genbank_assembly_accession"], "accession")
        tax_col = pick_column(header, a.tax_col, ["gtdb_taxonomy", "classification"], "taxonomy")
        meta = {}
        for r in rd:
            k = strip_gtdb_prefix(r.get(acc_col, ""))
            if k:
                if k in meta:
                    sys.exit("ERROR: --metadata lists %s twice" % k)
                meta[k] = r
    gmap = {}
    if a.genome_map:
        for r in mio.read_tsv(a.genome_map).itertuples(index=False):
            gmap[mio.norm_acc(r[0])] = strip_gtdb_prefix(r[1])

    info, unmatched = {}, []
    for gid, path in sorted(files.items()):
        keys = [gmap[gid]] if gid in gmap else [gid]
        m = ACC_RE.search(gid)
        if gid not in gmap and m:
            keys += [m.group(0), twin(m.group(0))]
        row = next((meta[k] for k in keys if k and k in meta), None)
        if row is None:
            unmatched.append(gid)
            continue
        tx = parse_tax(row.get(tax_col, ""))
        if not tx["species"]:
            unmatched.append(gid + "(no species in %s)" % tax_col)
            continue
        rep = str(row.get(a.rep_col, "")).strip().lower() in ("t", "true", "1", "yes")
        info[gid] = {"tax": tx, "rep": rep, "file": path, "meta_acc": strip_gtdb_prefix(row.get(acc_col, ""))}
    if unmatched:
        sys.exit("ERROR: %d genome(s) have no taxonomy in %s: %s (use --genome-map genome_id<TAB>accession)"
                 % (len(unmatched), a.metadata, ", ".join(unmatched[:20])))

    # validate every genome now (identifiers, sha256) so a bad file fails before any build
    digest = {}
    for gid, d in info.items():
        try:
            digest[gid] = genome_digest(gid, d["file"])
        except (ValueError, OSError, EOFError) as e:
            sys.exit("ERROR: %s" % e)

    by_rank = {r: {} for r in RANKS}
    for gid, d in info.items():
        for r in RANKS:
            if d["tax"][r]:
                by_rank[r].setdefault(d["tax"][r], []).append(gid)
    top = RANKS.index(a.max_level)

    def cap(members):
        return sorted(members, key=lambda g: (0 if info[g]["rep"] else 1, g))[:a.max_refs]

    groups, placed, unplaced = {}, {}, []
    for sp in sorted(by_rank["species"]):
        accs = by_rank["species"][sp]
        tx = info[accs[0]]["tax"]
        choice = None
        for r in RANKS[:top + 1]:
            t = tx[r]
            if t and len(by_rank[r][t]) - 1 >= a.min_refs:   # the query itself is not a reference (CC-24)
                choice = (r, t, False)
                break
        if choice is None:
            r = next((r for r in reversed(RANKS[:top + 1]) if tx[r]), "species")
            t = tx[r]
            if len(by_rank[r][t]) - 1 >= 1:
                choice = (r, t, True)
        if choice is None:
            unplaced.extend(accs)
            continue
        level, taxon, below = choice
        groups[(level, taxon)] = cap(by_rank[level][taxon])
        for g in accs:
            placed[g] = (level, taxon, below)
    if unplaced:
        sys.exit("ERROR: %d genome(s) have no other genome of their taxon up to --max-level %s: %s"
                 % (len(unplaced), a.max_level, ", ".join(sorted(unplaced)[:20])))

    os.makedirs(a.outdir, exist_ok=True)
    plan = []
    for (level, taxon), members in sorted(groups.items()):
        lin = info[members[0]]["tax"]
        d = os.path.join(a.outdir, sanitize(lin["class"] or "NA"), sanitize(lin["family"] or "NA"))
        os.makedirs(d, exist_ok=True)
        prefix = os.path.abspath(os.path.join(d, sanitize(taxon) + ("" if level == "species" else "__" + level)))
        manifest = "accession\tsource_file\tsha256\tn_contigs\n" + "".join(
            "%s\t%s\t%s\t%d\n" % (g, info[g]["file"], digest[g][0], digest[g][1]) for g in members)
        plan.append({"key": (level, taxon), "prefix": prefix, "members": [(g, info[g]["file"]) for g in members],
                     "manifest": manifest})
    prefix_of = {p["key"]: p["prefix"] for p in plan}
    members_of = {p["key"]: {g for g, _ in p["members"]} for p in plan}

    levels = {}
    for p in plan:
        levels[p["key"][0]] = levels.get(p["key"][0], 0) + 1
    sys.stderr.write("databases: %d (by level: %s) for %d genomes\n" % (len(plan), levels, len(info)))
    if not a.no_build:
        if shutil.which(a.makeblastdb) is None:
            sys.exit("ERROR: makeblastdb not found (bioconda blast), or use --no-build")
        with ThreadPoolExecutor(max_workers=a.threads) as ex:
            results = list(ex.map(lambda it: build_one(it, a.makeblastdb), plan))
        failed = [(p, msg) for p, st, msg in results if st == "failed"]
        for p, st, msg in results:
            sys.stderr.write("  %s %s: %s\n" % (st, os.path.basename(p), msg))
        if failed:
            sys.exit("ERROR: %d of %d databases failed to build (no genome_to_db.tsv written): %s"
                     % (len(failed), len(plan), "; ".join("%s: %s" % (os.path.basename(p), m) for p, m in failed[:5])))

    rows = ["db_name\tlevel\ttaxon\tn_members\tdb_prefix"]
    for p in plan:
        rows.append("%s\t%s\t%s\t%d\t%s" % (os.path.basename(p["prefix"]), p["key"][0], p["key"][1], len(p["members"]), p["prefix"]))
    mio.write_text_atomic("\n".join(rows) + "\n", summ_path)
    rows = ["accession\tgtdb_species\tdb_level\tdb_taxon\tdb_prefix\tgenome_file\tn_refs\tbelow_min_refs\tmetadata_accession"]
    for gid in sorted(placed):
        level, taxon, below = placed[gid]
        n_refs = len(members_of[(level, taxon)] - {gid})
        rows.append("\t".join([gid, info[gid]["tax"]["species"], level, taxon, prefix_of[(level, taxon)],
                               info[gid]["file"], str(n_refs), "yes" if below else "no", info[gid]["meta_acc"]]))
    mio.write_text_atomic("\n".join(rows) + "\n", gtd_path)
    n_below = sum(1 for v in placed.values() if v[2])
    sys.stderr.write("genome_to_db.tsv: %d genomes; %d with fewer than %d references (below_min_refs=yes)%s\n"
                     % (len(placed), n_below, a.min_refs, " [--no-build: DBs not built]" if a.no_build else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
