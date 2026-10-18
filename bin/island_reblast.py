#!/usr/bin/env python3
"""
island_reblast.py
=================

For each island called by TIGER/Islander, find ALL reference genomes in the
species database in which the locus is UNINTERRUPTED (island absent) — i.e. the
genomes that are collinear with the host across the integration site but lack the
island. TIGER's `islesFinal.gff` reports only a single example (`gnm`); this gives
the complete island presence/absence picture across the reference set.

Method (re-implements TIGER's comparative logic, batched per genome)
--------------------------------------------------------------------
For each island (taken from collect_islands.py's island_calls.tsv):
  1. extract the F bp immediately LEFT of the island and the F bp immediately RIGHT
     of it from the host genome.fa (the backbone flanks abutting the island);
  2. blastn both flanks against the host's reference BLAST database (the `ref_db`
     recorded by TIGER, i.e. the per-genome leave-one-out DB; falls back to
     <outbase>/<genome>/loo_db);
  3. for each reference subject hit by BOTH flanks, co-oriented:
        gap between the two flank hits <= --gap-max         -> island_absent
        gap > --gap-max                                     -> interrupted (locus
                                                               present, with an
                                                               insertion ~ the island)
     opposite strands -> inverted; overlapping -> overlap; one flank -> one_flank.

Only `compose=simple` islands are handled (the runs used TIGER `intact` mode, which
produces only simple islands); any non-simple island is reported as skipped.

Outputs
-------
  --out-status    long table: one row per (island, reference subject) with status,
                  gap, and per-flank identity/coverage/coordinates.
  --out-summary   one row per island: counts of island_absent / interrupted / etc.
                  references, the list of island-absent references, and TIGER's own
                  single `gnm` example for comparison.

Run on the cluster (needs BLAST+ `blastn` and the reference DBs). Pure-Python parse
and classification can be checked offline with `--selftest`.

Usage
-----
  python3 island_reblast.py \
      --islands island_calls.tsv \
      --outbase /ebio/abt3_scratch/jmarsh/.../tiger_islander/out \
      --out-status island_reference_status.tsv \
      --out-summary island_presence_absence.tsv
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BLAST_FMT = "6 qseqid sseqid pident length qlen qstart qend sstart send slen bitscore"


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


def extract_flanks(seq, L, R, F, min_flank):
    """1-based inclusive island [L,R]; return (left_flank, right_flank) or None each."""
    n = len(seq)
    lflank = seq[max(0, L - F - 1):max(0, L - 1)]
    rflank = seq[min(n, R):min(n, R + F)]
    return (lflank if len(lflank) >= min_flank else None,
            rflank if len(rflank) >= min_flank else None)


def interval_gap(a, b):
    """gap (bp) between two sorted intervals; None if they overlap."""
    a0, a1 = a
    b0, b1 = b
    if a1 < b0:
        return b0 - a1 - 1
    if b1 < a0:
        return a0 - b1 - 1
    return None


def classify(lh, rh, gap_max):
    """lh/rh: best hit dicts with ss,se (subject coords). Returns (status, gap)."""
    l_strand = "+" if lh["ss"] <= lh["se"] else "-"
    r_strand = "+" if rh["ss"] <= rh["se"] else "-"
    a = (min(lh["ss"], lh["se"]), max(lh["ss"], lh["se"]))
    b = (min(rh["ss"], rh["se"]), max(rh["ss"], rh["se"]))
    gap = interval_gap(a, b)
    if l_strand != r_strand:
        return ("inverted", gap)
    if gap is None:
        return ("overlap", None)
    if gap <= gap_max:
        return ("island_absent", gap)
    return ("interrupted", gap)


def parse_blast(lines, min_pident, min_cov):
    """lines: iterable of BLAST_FMT rows. Returns {idx: {'L':{subj:hit}, 'R':{subj:hit}}}
    keeping the best-bitscore hit per (island, side, subject) passing filters."""
    best = {}
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        q, s = f[0], f[1]
        try:
            pid = float(f[2]); length = int(f[3]); qlen = int(f[4])
            ss = int(f[7]); se = int(f[8]); bit = float(f[10])
        except ValueError:
            continue
        if "__" not in q:
            continue
        idx, side = q.rsplit("__", 1)
        if side not in ("L", "R"):
            continue
        cov = length / qlen if qlen else 0.0
        if pid < min_pident or cov < min_cov:
            continue
        d = best.setdefault(idx, {"L": {}, "R": {}})[side]
        if s not in d or bit > d[s]["bit"]:
            d[s] = {"pid": pid, "cov": cov, "ss": ss, "se": se, "bit": bit}
    return best


def run_blastn(qfa, db, threads, blastn):
    cmd = [blastn, "-query", qfa, "-db", db, "-outfmt", BLAST_FMT,
           "-max_target_seqs", "100000", "-dust", "no", "-soft_masking", "false",
           "-evalue", "1e-10", "-num_threads", str(threads)]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip() or "blastn failed (rc=%d)" % p.returncode)
    return p.stdout.splitlines()


STATUS_COLS = ["island_id", "genome", "accession", "ref_subject", "status", "gap_bp",
               "island_len", "flank_bp", "l_pident", "l_cov", "r_pident", "r_cov",
               "l_sstart", "l_send", "r_sstart", "r_send"]
SUMMARY_COLS = ["island_id", "genome", "accession", "replicon", "start", "end",
                "island_len", "source", "type", "ref_db", "flank_bp",
                "n_subjects_both_flanks", "n_island_absent", "n_interrupted",
                "n_inverted_or_overlap", "n_one_flank_only", "tiger_example_gnm",
                "island_absent_refs"]


def process_island(idx, isl, hits, gap_max, max_list):
    """isl: island metadata dict. hits: {'L':{subj:hit},'R':{subj:hit}}. Returns
    (list of status rows, summary dict)."""
    L = hits.get("L", {})
    R = hits.get("R", {})
    rows = []
    n_abs = n_int = n_inv = n_one = 0
    absent_refs = []
    subjects = set(L) | set(R)
    n_both = 0
    for s in sorted(subjects):
        lh, rh = L.get(s), R.get(s)
        if lh and rh:
            n_both += 1
            status, gap = classify(lh, rh, gap_max)
            if status == "island_absent":
                n_abs += 1
                absent_refs.append(s)
            elif status == "interrupted":
                n_int += 1
            else:
                n_inv += 1
            rows.append({
                "island_id": isl["island_id"], "genome": isl["genome"], "accession": isl["accession"],
                "ref_subject": s, "status": status, "gap_bp": "" if gap is None else gap,
                "island_len": isl["island_len"], "flank_bp": isl["flank_bp"],
                "l_pident": round(lh["pid"], 1), "l_cov": round(lh["cov"], 3),
                "r_pident": round(rh["pid"], 1), "r_cov": round(rh["cov"], 3),
                "l_sstart": lh["ss"], "l_send": lh["se"], "r_sstart": rh["ss"], "r_send": rh["se"],
            })
        else:
            n_one += 1
            h = lh or rh
            side = "L" if lh else "R"
            rows.append({
                "island_id": isl["island_id"], "genome": isl["genome"], "accession": isl["accession"],
                "ref_subject": s, "status": "one_flank_only(%s)" % side, "gap_bp": "",
                "island_len": isl["island_len"], "flank_bp": isl["flank_bp"],
                "l_pident": round(h["pid"], 1) if lh else "", "l_cov": round(h["cov"], 3) if lh else "",
                "r_pident": round(h["pid"], 1) if rh else "", "r_cov": round(h["cov"], 3) if rh else "",
                "l_sstart": h["ss"] if lh else "", "l_send": h["se"] if lh else "",
                "r_sstart": h["ss"] if rh else "", "r_send": h["se"] if rh else "",
            })
    summary = {
        "island_id": isl["island_id"], "genome": isl["genome"], "accession": isl["accession"],
        "replicon": isl["replicon"], "start": isl["start"], "end": isl["end"],
        "island_len": isl["island_len"], "source": isl["source"], "type": isl["type"],
        "ref_db": isl["ref_db"], "flank_bp": isl["flank_bp"],
        "n_subjects_both_flanks": n_both, "n_island_absent": n_abs, "n_interrupted": n_int,
        "n_inverted_or_overlap": n_inv, "n_one_flank_only": n_one,
        "tiger_example_gnm": isl["tiger_gnm"],
        "island_absent_refs": ";".join(absent_refs[:max_list]) + ("..." if len(absent_refs) > max_list else ""),
    }
    return rows, summary


def selftest():
    seq = "A" * 100 + "C" * 50 + "G" * 200 + "T" * 100  # 450 bp; island = G-run [151,350]
    lf, rf = extract_flanks(seq, 151, 350, 40, 20)
    assert lf == "C" * 40 and len(lf) == 40, lf                       # 40 bp ending at 150 (all in the C-run 101-150)
    assert rf == "T" * 40 and len(rf) == 40, rf                       # 40 bp from 351
    lf2, rf2 = extract_flanks(seq, 5, 350, 40, 20)
    assert lf2 is None, "short left flank should be None"             # only 4 bp left of pos5
    assert interval_gap((1, 100), (105, 200)) == 4
    assert interval_gap((105, 200), (1, 100)) == 4
    assert interval_gap((1, 100), (50, 200)) is None
    # classify: adjacent same-strand -> island_absent
    assert classify({"ss": 1, "se": 100}, {"ss": 110, "se": 210}, 1000)[0] == "island_absent"
    # far apart -> interrupted
    assert classify({"ss": 1, "se": 100}, {"ss": 5100, "se": 5200}, 1000)[0] == "interrupted"
    # opposite strands -> inverted
    assert classify({"ss": 1, "se": 100}, {"ss": 210, "se": 110}, 1000)[0] == "inverted"
    # parse_blast + process_island end-to-end on synthetic hits
    lines = [
        "\t".join(["0__L", "refA", "99.0", "40", "40", "1", "40", "1", "40", "9999", "80"]),
        "\t".join(["0__R", "refA", "99.0", "40", "40", "1", "40", "60", "99", "9999", "80"]),   # gap 19 -> absent
        "\t".join(["0__L", "refB", "98.0", "40", "40", "1", "40", "1", "40", "9999", "78"]),
        "\t".join(["0__R", "refB", "98.0", "40", "40", "1", "40", "5000", "5039", "9999", "78"]),  # gap ~ island -> interrupted
        "\t".join(["0__L", "refC", "97.0", "40", "40", "1", "40", "1", "40", "9999", "70"]),       # one flank only
        "\t".join(["0__L", "refD", "50.0", "40", "40", "1", "40", "1", "40", "9999", "30"]),       # below pident -> dropped
    ]
    best = parse_blast(lines, 90.0, 0.5)
    isl = {"island_id": "isl0", "genome": "g", "accession": "GCA_x", "replicon": "c1",
           "start": "151", "end": "350", "island_len": "200", "source": "TIGER",
           "type": "other", "ref_db": "db", "flank_bp": 40, "tiger_gnm": "refA"}
    rows, summ = process_island("0", isl, best.get("0", {}), 1000, 25)
    assert summ["n_island_absent"] == 1 and summ["island_absent_refs"] == "refA", summ
    assert summ["n_interrupted"] == 1, summ
    assert summ["n_one_flank_only"] == 1, summ
    assert "refD" not in {r["ref_subject"] for r in rows}, "refD should be filtered"
    sys.stderr.write("selftest OK\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--islands", default="island_calls.tsv", help="island_calls.tsv from collect_islands.py")
    ap.add_argument("--outbase", default="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/tiger_islander/out")
    ap.add_argument("--genome-name", default="genome.fa")
    ap.add_argument("--loo-name", default="loo_db", help="fallback reference DB name in the genome dir")
    ap.add_argument("--flank", type=int, default=2000)
    ap.add_argument("--min-flank", type=int, default=200)
    ap.add_argument("--gap-max", type=int, default=1000, help="max flank gap to call island_absent")
    ap.add_argument("--min-pident", type=float, default=90.0)
    ap.add_argument("--min-cov", type=float, default=0.5)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--blastn", default="blastn")
    ap.add_argument("--max-list", type=int, default=25, help="cap on island_absent_refs listed in the summary")
    ap.add_argument("--out-status", default="island_reference_status.tsv")
    ap.add_argument("--out-summary", default="island_presence_absence.tsv")
    ap.add_argument("--keep-tmp", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        selftest()
        return

    # group islands by genome
    by_genome = {}
    with open(args.islands) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by_genome.setdefault(r["genome"], []).append(r)
    if not by_genome:
        sys.exit("no islands read from %s" % args.islands)

    st_fh = open(args.out_status, "w", newline="")
    stw = csv.DictWriter(st_fh, fieldnames=STATUS_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
    stw.writeheader()
    su_fh = open(args.out_summary, "w", newline="")
    suw = csv.DictWriter(su_fh, fieldnames=SUMMARY_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
    suw.writeheader()

    n_isl = n_done = n_skipped = n_blastfail = 0
    for genome, rows in sorted(by_genome.items()):
        gdir = os.path.join(args.outbase, genome)
        gfa = os.path.join(gdir, args.genome_name)
        seqs = read_fasta(gfa) if os.path.isfile(gfa) else {}
        dbs = [r.get("ref_db", "") for r in rows if r.get("ref_db", "")]
        db = dbs[0] if dbs else os.path.join(gdir, args.loo_name)

        qrecs, meta = [], {}
        for i, r in enumerate(rows):
            n_isl += 1
            idx = str(i)
            m = {
                "island_id": r.get("island_id", ""), "genome": genome,
                "accession": r.get("accession", ""), "replicon": r.get("replicon", ""),
                "start": r.get("start", ""), "end": r.get("end", ""),
                "island_len": r.get("length_bp", ""), "source": r.get("source_class", r.get("source", "")),
                "type": r.get("type", ""), "ref_db": r.get("ref_db", "") or db,
                "tiger_gnm": r.get("example_ref", ""), "flank_bp": args.flank, "skip": "",
            }
            compose = (r.get("compose", "") or "simple")
            if compose != "simple":
                m["skip"] = "non_simple_skipped"
            elif not seqs:
                m["skip"] = "no_genome_fa"
            else:
                seq = seqs.get(r.get("replicon", ""))
                if seq is None:
                    m["skip"] = "replicon_not_found"
                else:
                    try:
                        L, R = int(r["start"]), int(r["end"])
                        lf, rf = extract_flanks(seq, L, R, args.flank, args.min_flank)
                    except (ValueError, KeyError):
                        lf = rf = None
                        m["skip"] = "bad_coords"
                    if not m["skip"]:
                        if lf is None and rf is None:
                            m["skip"] = "flank_too_short"
                        if lf:
                            qrecs.append((idx + "__L", lf))
                        if rf:
                            qrecs.append((idx + "__R", rf))
            meta[idx] = m

        # blast all flanks for this genome at once
        best = {}
        if qrecs:
            with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False, dir=gdir if os.path.isdir(gdir) else None) as tf:
                for qid, s in qrecs:
                    tf.write(">%s\n%s\n" % (qid, s))
                qfa = tf.name
            try:
                lines = run_blastn(qfa, db, args.threads, args.blastn)
                best = parse_blast(lines, args.min_pident, args.min_cov)
            except (RuntimeError, FileNotFoundError) as ex:
                n_blastfail += 1
                sys.stderr.write("WARN: blastn failed for %s (db=%s): %s\n" % (genome, db, ex))
            finally:
                if not args.keep_tmp and os.path.exists(qfa):
                    os.remove(qfa)

        for idx, m in meta.items():
            if m["skip"]:
                n_skipped += 1
                suw.writerow({**{k: m.get(k, "") for k in SUMMARY_COLS},
                              "n_subjects_both_flanks": 0, "n_island_absent": "",
                              "island_absent_refs": m["skip"]})
                continue
            rows_out, summ = process_island(idx, m, best.get(idx, {}), args.gap_max, args.max_list)
            for ro in rows_out:
                stw.writerow(ro)
            suw.writerow(summ)
            n_done += 1

    st_fh.close()
    su_fh.close()
    e = sys.stderr.write
    e("\n=== island re-BLAST summary ===\n")
    e("islands read:         %d\n" % n_isl)
    e("islands re-blasted:   %d\n" % n_done)
    e("islands skipped:      %d (non-simple / missing genome.fa / short flanks)\n" % n_skipped)
    if n_blastfail:
        e("genomes w/ blast fail:%d\n" % n_blastfail)
    e("status table:  %s\nsummary table: %s\n" % (args.out_status, args.out_summary))


if __name__ == "__main__":
    main()
