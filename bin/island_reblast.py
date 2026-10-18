#!/usr/bin/env python3
"""
island_reblast.py
=================

For each island called by TIGER/Islander, classify every reference genome of the island's reference BLAST
database by what it has at the island's integration site: the site is empty (island absent), occupied by an
insertion of the island's size, occupied by another insertion, rearranged, split by a contig break, or only
one flank is found. TIGER's islesFinal.gff names a single example reference (``gnm``); this gives the full
per-reference picture.

Method
------
For each island (collect_islands.py's island_calls.tsv; keys are island_uid, contract 1):
  1. extract F bp upstream of the island's first base and F bp downstream of its last base, in island
     orientation (cross/circle coordinates handled; flanks wrap around the origin of contigs known to be
     circular), from the host genome.fa;
  2. blastn both flanks against the host's reference DB (the ``ref_db`` TIGER recorded; if that path no longer
     exists it is resolved under --outbase, CC-21);
  3. map every BLAST subject to its reference genome: subject ids are ``<accession>__<contig>``
     (contract 1; mi_common.keys.split_uid), or come from --subject-map / --subject-map-from-outbase for
     databases built before contigs were renamed. Unresolvable subjects are an error (CC-20);
  4. per (island, reference GENOME) pick the flank pair jointly: among HSP pairs on the same contig, the
     co-oriented pair in the order an uninterrupted locus implies (L before R on the plus strand, R before L
     on the minus strand; across the origin when the contig is circular) with the smallest gap (CC-17):

        gap <= --gap-max (overlap up to --max-overlap allowed)  -> island_absent        (site empty)
        gap / island_len in --same-size (default 0.8-1.25)      -> interrupted_same_size (site occupied by an
                                                                   insertion of the island's size; the only
                                                                   carriage-like class, CC-18)
        other gap <= --max-isle (default 200 kb)                 -> other_insertion
        gap > --max-isle, or co-oriented but wrong order        -> rearranged
        flanks on opposite strands                              -> inverted
        flank hits overlap by more than --max-overlap           -> overlap
        both flanks found, only on different contigs            -> split_by_contig_break (uninformative)
        one flank found                                         -> one_flank_only(L) / one_flank_only(R)
        reference in the DB but no flank hit                    -> no_hit (when the DB member list is known)

     ``site_state`` condenses this to empty / occupied_same_size / occupied_other / uninformative.

Thresholds (CC-19): the defaults (90% identity, 50% query coverage, 1-kb gap, 2-kb flanks, 200-bp minimum
flank) are not tuned values, so every island is re-classified over a grid (--grid) and the stability is
written to --out-sensitivity. With --metadata (and --species-col) every count is also split into same-species
and cross-species references, the per-stratum flank identity distribution is written to --out-identity,
and --conspecific-only restricts the reference set to conspecifics.

Failures (CC-21, L11): a BLAST failure, missing database or unresolvable subject is status ``blast_failed`` /
``db_missing`` / ``subject_unresolved`` in the summary (counts blank) and makes the script exit 1 after all
genomes are processed; skipped islands carry the reason in ``status``. An island table without islands
gives header-only outputs and exit 3 (not applicable, contract 6). blastn runs single-threaded by default
(--threads, L13) with a timeout (--blast-timeout); --jobs runs genomes in parallel.

Outputs
-------
  --out-status       one row per (island, reference genome): status, site_state, gap (also gap/island_len and
                     the gap coordinates on the reference contig), per-flank identity/coverage/coordinates.
  --out-summary      one row per island: status, per-class counts of reference GENOMES, the complete
                     (uncapped, CC-22) island_absent_refs and same_size_insertion_refs lists, grid range.
  --out-sensitivity  per grid point (and stratum): class counts and agreement with the default call.
  --out-identity     flank identity quantiles per stratum (same/cross species), with --metadata.

Usage
-----
  python3 island_reblast.py --islands island_calls.tsv --outbase OUT/per_genome \\
      --genome-table island_summary_per_genome.tsv \\
      --out-status island_reference_status.tsv --out-summary island_presence_absence.tsv
"""

import argparse
import concurrent.futures
import glob
import itertools
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import status as mstatus  # noqa: E402
import collect_islands as ci  # noqa: E402  (shared parsers: safe_island_id, read_fasta, revcomp)

BLAST_FMT = "6 qseqid sseqid pident length qlen qstart qend sstart send slen bitscore"
_SEG = re.compile(r"^(.+)/(\d+)-(\d+)$")
MAX_HSPS_PER_SUBJECT = 25        # per (island, flank, subject), best by bitscore
FAIL_STATUSES = ("blast_failed", "db_missing", "subject_unresolved")
STATUS_CLASSES = ["island_absent", "interrupted_same_size", "other_insertion", "rearranged", "inverted",
                  "overlap", "split_by_contig_break", "one_flank_only(L)", "one_flank_only(R)", "no_hit"]
SITE_STATE = {"island_absent": "empty", "interrupted_same_size": "occupied_same_size",
              "other_insertion": "occupied_other"}


# ------------------------------------------------------------------------------- flanks
def parse_segments(coord, replicon, start, end):
    """[(contig, a, b)] in island orientation (a > b: the segment is read on the minus strand)."""
    segs = []
    for seg in (coord.split("+") if coord else []):
        m = _SEG.match(seg.strip())
        if not m:
            raise ValueError("unparsable coord segment %r" % seg)
        segs.append((m.group(1), int(m.group(2)), int(m.group(3))))
    if not segs:
        a, b = int(start), int(end)
        segs = [(replicon, a, b)]
    return segs


def _window(seq, lo, hi, circular):
    """1-based inclusive [lo, hi] of seq; wraps around the origin when circular, else truncated."""
    n = len(seq)
    if circular and n:
        if hi - lo + 1 >= n:
            return seq
        return "".join(seq[(p - 1) % n] for p in range(lo, hi + 1)) if (lo < 1 or hi > n) else seq[lo - 1:hi]
    lo, hi = max(1, lo), min(n, hi)
    return seq[lo - 1:hi] if hi >= lo else ""


def extract_flanks(segs, contigs, F, min_flank, circular=None):
    """(left, right) flank sequences in island orientation; None for a flank shorter than min_flank.

    left  = F bp upstream of the island's first base, right = F bp downstream of its last base.
    ``circular`` maps contig -> True when the contig is known to be circular (flanks then wrap).
    """
    circular = circular or {}
    c0, a0, b0 = segs[0]
    c1, a1, b1 = segs[-1]
    s0, s1 = contigs.get(c0), contigs.get(c1)
    if s0 is None or s1 is None:
        raise KeyError(c0 if s0 is None else c1)
    if a0 <= b0:
        left = _window(s0, a0 - F, a0 - 1, circular.get(c0))
    else:
        left = ci.revcomp(_window(s0, a0 + 1, a0 + F, circular.get(c0)))
    if a1 <= b1:
        right = _window(s1, b1 + 1, b1 + F, circular.get(c1))
    else:
        right = ci.revcomp(_window(s1, b1 - F, b1 - 1, circular.get(c1)))
    return (left if len(left) >= min_flank else None, right if len(right) >= min_flank else None)


# ------------------------------------------------------------------------------- BLAST hits
def parse_blast(lines, min_pident, min_cov):
    """BLAST_FMT rows -> {island_uid: {'L': {subject: [hit, ...]}, 'R': {...}}}.

    Every HSP passing the filters is kept (best MAX_HSPS_PER_SUBJECT per island/flank/subject by bitscore),
    not just the best one per flank, so the L/R pair can be chosen jointly (CC-17). Coverage is the query
    span (qend - qstart + 1) / qlen. ``slen`` is kept for wrap-around gaps.
    """
    out = {}
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        q, s = f[0], f[1]
        try:
            pid = float(f[2]); qlen = int(f[4]); qs = int(f[5]); qe = int(f[6])
            ss = int(f[7]); se = int(f[8]); slen = int(f[9]); bit = float(f[10])
        except ValueError:
            continue
        if "__" not in q:
            continue
        uid, side = q.rsplit("__", 1)
        if side not in ("L", "R"):
            continue
        cov = (abs(qe - qs) + 1) / qlen if qlen else 0.0
        if pid < min_pident or cov < min_cov:
            continue
        d = out.setdefault(uid, {"L": {}, "R": {}})[side].setdefault(s, [])
        d.append({"subject": s, "pid": pid, "cov": cov, "ss": ss, "se": se, "slen": slen, "bit": bit,
                  "lo": min(ss, se), "hi": max(ss, se), "strand": "+" if ss <= se else "-"})
    for uid in out:
        for side in ("L", "R"):
            for s, lst in out[uid][side].items():
                lst.sort(key=lambda h: -h["bit"])
                del lst[MAX_HSPS_PER_SUBJECT:]
    return out


def pair_eval(lh, rh, circular, max_overlap):
    """Evaluate one same-contig (L, R) HSP pair.

    Returns (kind, gap, wraps, gap_start, gap_end); kind is 'ordered' (co-oriented and in the order of an
    uninterrupted locus, possibly across the origin of a circular contig), 'overlap' (ordered but the hits
    overlap by more than max_overlap), 'wrong_order' (co-oriented, order inconsistent with the strand) or
    'opposite' (strands differ). gap < 0 is an overlap; gap_start/gap_end are the gap's coordinates on the
    subject (start > end when the gap spans the origin).
    """
    if lh["strand"] != rh["strand"]:
        return "opposite", None, False, None, None
    slen = lh["slen"] or rh["slen"]
    first, second = (lh, rh) if lh["strand"] == "+" else (rh, lh)   # expected order on the plus strand
    if second["lo"] > first["lo"]:
        gap = second["lo"] - first["hi"] - 1
        if gap < -max_overlap:
            return "overlap", gap, False, None, None
        if gap <= 0:
            return "ordered", gap, False, None, None
        return "ordered", gap, False, first["hi"] + 1, second["lo"] - 1
    if circular and slen:
        gap = (slen - first["hi"]) + (second["lo"] - 1)
        if gap <= 0:
            return "ordered", gap, True, None, None
        g0 = first["hi"] + 1 if first["hi"] < slen else 1
        g1 = second["lo"] - 1 if second["lo"] > 1 else slen
        return "ordered", gap, True, g0, g1
    return "wrong_order", None, False, None, None


KIND_RANK = {"ordered": 0, "overlap": 1, "wrong_order": 2, "opposite": 3}


def classify_reference(L, R, island_len, p, circular_of):
    """Classify one (island, reference genome).

    L, R: {subject: [hits]} restricted to the reference genome; p: thresholds dict (gap_max, max_overlap,
    max_isle, same_lo, same_hi); circular_of(subject) -> True/False/None. Returns a dict with status, gap,
    the chosen pair (lh, rh) and notes.
    """
    same = sorted(set(L) & set(R))
    best = None
    n_pairs = 0
    for s in same:
        circ = bool(circular_of(s))
        for lh, rh in itertools.product(L[s], R[s]):
            n_pairs += 1
            kind, gap, wraps, g0, g1 = pair_eval(lh, rh, circ, p["max_overlap"])
            key = (KIND_RANK[kind], abs(gap) if gap is not None else 0, -(lh["bit"] + rh["bit"]))
            if best is None or key < best[0]:
                best = (key, kind, gap, wraps, g0, g1, lh, rh)
    res = {"status": "", "gap": None, "wraps": False, "gap_start": None, "gap_end": None, "lh": None, "rh": None,
           "notes": [], "n_pairs": n_pairs}
    if best is not None:
        _, kind, gap, wraps, g0, g1, lh, rh = best
        res.update(gap=gap, wraps=wraps, lh=lh, rh=rh)
        if kind == "ordered":
            res.update(gap_start=g0, gap_end=g1)
            ratio = gap / island_len if (island_len and gap is not None) else None
            if gap <= p["gap_max"]:
                res["status"] = "island_absent"
            elif gap > p["max_isle"]:
                res["status"] = "rearranged"
                res["notes"].append("flanks %d bp apart (> max-isle %d)" % (gap, p["max_isle"]))
            elif ratio is not None and p["same_lo"] <= ratio <= p["same_hi"]:
                res["status"] = "interrupted_same_size"
            else:
                res["status"] = "other_insertion"
            if wraps:
                res["notes"].append("gap spans the origin of the circular subject")
        elif kind == "overlap":
            res["status"] = "overlap"
        elif kind == "wrong_order":
            res["status"] = "rearranged"
            res["notes"].append("flank order inconsistent with strand")
            slen = lh["slen"] or rh["slen"]
            if slen and circular_of(lh["subject"]) is None:
                first, second = (lh, rh) if lh["strand"] == "+" else (rh, lh)
                wgap = (slen - first["hi"]) + (second["lo"] - 1)
                res["notes"].append("would be a %d-bp gap across the origin if %s is circular (circularity "
                                    "unknown: pass --assembly-info)" % (wgap, lh["subject"]))
        else:
            res["status"] = "inverted"
        if len(set(L) | set(R)) > 1:
            res["notes"].append("other contigs hit: %d" % (len(set(L) | set(R)) - 1))
    elif L and R:
        res["status"] = "split_by_contig_break"
        res["lh"] = max((h for hs in L.values() for h in hs), key=lambda h: h["bit"])
        res["rh"] = max((h for hs in R.values() for h in hs), key=lambda h: h["bit"])
    elif L or R:
        side, D = ("L", L) if L else ("R", R)
        res["status"] = "one_flank_only(%s)" % side
        h = max((h for hs in D.values() for h in hs), key=lambda h: h["bit"])
        res["lh" if side == "L" else "rh"] = h
    else:
        res["status"] = "no_hit"
    return res


# ------------------------------------------------------------------------------- inputs
def load_islands(path):
    """island_calls.tsv as a DataFrame keyed by island_uid (baseline tables are upgraded: '|' in island_id
    becomes '_' as collect_islands.py writes it, then keys.add_uid). QC-rejected rows are dropped."""
    df = mio.read_tsv(path)
    if df.empty:
        return df, 0
    need = [c for c in ("genome", "accession", "island_id", "replicon", "start", "end") if c not in df.columns]
    if need:
        raise ValueError("%s lacks column(s) %s" % (path, need))
    if "island_uid" not in df.columns or not (df["island_uid"].str.len() > 0).any():
        if "tiger_island_id" not in df.columns:
            df["tiger_island_id"] = df["island_id"]
        df["island_id"] = df["island_id"].map(ci.safe_island_id)
        if "island_uid" in df.columns:
            df = df.drop(columns=["island_uid"])
    df = keys.add_uid(df)
    keys.assert_unique(df["island_uid"], "island_uid in %s" % path)
    n_rej = 0
    if "qc_pass" in df.columns:
        rej = df["qc_pass"] == "0"
        n_rej = int(rej.sum())
        df = df[~rej].copy()
    return df, n_rej


def blast_db_exists(db):
    return any(os.path.exists(db + ext) for ext in (".nal", ".nsq", ".nin", ".nhr", ".ndb", ".00.nsq", ".00.nin"))


def resolve_db(recorded, outbase, genome, loo_name):
    """The BLAST DB to use: the recorded ref_db when it exists, else the same name under --outbase/<genome>,
    else <outbase>/<genome>/<loo_name>. Returns (path or None, note)."""
    gdir = os.path.join(outbase, genome)
    cands = []
    if recorded:
        cands.append(recorded if os.path.isabs(recorded) else os.path.join(gdir, recorded))
        cands.append(os.path.join(gdir, os.path.basename(recorded.rstrip("/"))))
    cands.append(os.path.join(gdir, loo_name))
    seen = []
    for cnd in cands:
        if cnd in seen:
            continue
        seen.append(cnd)
        if blast_db_exists(cnd):
            note = "" if (recorded and cnd == cands[0]) else "ref_db %r not found; using %s" % (recorded, cnd)
            return cnd, note
    return None, "no BLAST database at %s" % ", ".join(seen)


def run_blastn(qfa, db, threads, blastn, timeout):
    cmd = [blastn, "-query", qfa, "-db", db, "-outfmt", BLAST_FMT, "-max_target_seqs", "100000", "-dust", "no",
           "-soft_masking", "false", "-evalue", "1e-10", "-num_threads", str(threads)]
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                           timeout=timeout if timeout and timeout > 0 else None)
    except subprocess.TimeoutExpired:
        raise RuntimeError("blastn timed out after %s s (--blast-timeout)" % timeout)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip()[-500:] or "blastn failed (rc=%d)" % p.returncode)
    return p.stdout.splitlines()


def list_db_members(db, blastdbcmd, timeout):
    """Sequence ids in a BLAST DB (alias DBs honour their seqid list), or None when they cannot be listed."""
    try:
        p = subprocess.run([blastdbcmd, "-db", db, "-entry", "all", "-outfmt", "%a"], stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, text=True, timeout=timeout if timeout and timeout > 0 else None)
    except (OSError, subprocess.TimeoutExpired):
        return None
    if p.returncode != 0:
        return None
    return [x.strip() for x in p.stdout.splitlines() if x.strip()]


class SubjectMapper:
    """BLAST subject id -> (reference accession, contig).

    Order: explicit --subject-map, then the contract's '<accession>__<contig>' id (keys.split_uid), with
    genome ids mapped to their table accession through ``alias``. Unknown -> None (caller fails, CC-20).
    """

    def __init__(self, explicit=None, alias=None):
        self.explicit = explicit or {}
        self.alias = alias or {}

    def __call__(self, subject):
        s = (subject or "").strip()
        if s in self.explicit:
            return self.explicit[s]
        if s.startswith("lcl|"):
            s = s[4:]
            if s in self.explicit:
                return self.explicit[s]
        try:
            acc, contig = keys.split_uid(s)
        except ValueError:
            return None
        return self.alias.get(mio.norm_acc(acc), acc), contig


def load_subject_map(path):
    df = mio.read_tsv(path)
    for c in ("subject", "accession"):
        if c not in df.columns:
            raise ValueError("%s: --subject-map needs columns subject, accession" % path)
    keys.assert_unique(df["subject"], "subject in %s" % path)
    return {s: (mio.norm_acc(a), s) for s, a in zip(df["subject"], df["accession"])}


def subject_map_from_outbase(outbase, gids, genome_name, alias):
    """Map contig ids of <outbase>/<gid>/genome.fa to genomes (for reference DBs built before contigs were
    renamed '<accession>__<contig>'). A contig id in two genomes is an error (CS-13)."""
    m, where = {}, {}
    for gid in gids:
        fa = os.path.join(outbase, gid, genome_name)
        if not os.path.isfile(fa):
            mstatus.warn("--subject-map-from-outbase: %s missing; its contigs cannot be resolved" % fa)
            continue
        with open(fa, errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    cid = line[1:].split()[0] if line[1:].split() else ""
                    if cid in where and where[cid] != gid:
                        raise ValueError("contig id %r occurs in %s and %s; rebuild the reference DB with "
                                         "'<accession>__<contig>' ids or pass --subject-map" % (cid, where[cid], gid))
                    where[cid] = gid
                    m[cid] = (alias.get(gid, gid), cid)
    return m


def parse_grid(spec, defaults):
    """'pident=85,90,95;cov=0.3,0.5,0.8;gap=250,1000,2000;min_flank=200,1000' -> list of points (dicts).
    The default point is always included. 'none' -> only the default point."""
    d = dict(defaults)
    if not spec or spec.strip().lower() == "none":
        return [d]
    vals = {"pident": [d["pident"]], "cov": [d["cov"]], "gap": [d["gap"]], "min_flank": [d["min_flank"]]}
    for part in spec.split(";"):
        if not part.strip():
            continue
        k, _, v = part.partition("=")
        k = k.strip()
        if k not in vals:
            raise ValueError("--grid: unknown key %r (use pident, cov, gap, min_flank)" % k)
        conv = int if k in ("gap", "min_flank") else float
        try:
            vals[k] = sorted(set(conv(x) for x in v.split(",") if x.strip()) | {d[k]})
        except ValueError:
            raise ValueError("--grid: bad values for %s: %r" % (k, v))
    pts = [dict(pident=a, cov=b, gap=g, min_flank=f) for a in vals["pident"] for b in vals["cov"]
           for g in vals["gap"] for f in vals["min_flank"]]
    return pts


def filter_hits(hits, pident, cov):
    out = {}
    for s, lst in hits.items():
        keep = [h for h in lst if h["pid"] >= pident and h["cov"] >= cov]
        if keep:
            out[s] = keep
    return out


def _f(x, nd):
    return "" if x is None else round(x, nd)


# ------------------------------------------------------------------------------- per genome
def prepare_genome(genome, rows, args, circ_of_query):
    """Build island records and flank queries for one genome (no BLAST yet)."""
    gfa = os.path.join(args.outbase, genome, args.genome_name)
    seqs, fa_err = None, "%s missing" % gfa
    if os.path.isfile(gfa):
        try:
            seqs = ci.read_fasta(gfa)
        except (OSError, ValueError) as e:
            fa_err = "cannot read %s: %s" % (gfa, e)
    min_flank_floor = min(args._min_flank_floor, args.min_flank)
    recs, queries = [], []
    for _, r in rows.iterrows():
        rec = {"island_uid": r["island_uid"], "island_id": r["island_id"], "genome": genome,
               "accession": r["accession"], "replicon": r.get("replicon", ""), "start": r.get("start", ""),
               "end": r.get("end", ""), "source": r.get("source_class", "") or r.get("source", ""),
               "type": r.get("type", ""), "ref_db": r.get("ref_db", ""), "flank_bp": args.flank,
               "tiger_example_gnm": r.get("example_ref", ""), "status": "ok", "status_reason": "",
               "l_flank_bp": "", "r_flank_bp": "", "island_len": None}
        try:
            rec["island_len"] = int(r.get("length_bp", "") or 0) or None
        except ValueError:
            rec["island_len"] = None
        if seqs is None:
            rec.update(status="skipped_no_genome_fa", status_reason=fa_err)
        else:
            try:
                segs = parse_segments(r.get("coord", ""), r.get("replicon", ""), r.get("start", ""), r.get("end", ""))
                lf, rf = extract_flanks(segs, seqs, args.flank, min_flank_floor, circ_of_query)
                if rec["island_len"] is None:
                    rec["island_len"] = sum(abs(b - a) + 1 for _, a, b in segs)
            except KeyError as e:
                rec.update(status="skipped_replicon_not_found", status_reason="contig %s not in %s" % (e, gfa))
            except ValueError as e:
                rec.update(status="skipped_bad_coords", status_reason=str(e))
            else:
                rec["l_flank_bp"] = len(lf) if lf else 0
                rec["r_flank_bp"] = len(rf) if rf else 0
                if lf is None and rf is None:
                    rec.update(status="skipped_flank_too_short",
                               status_reason="both flanks shorter than %d bp" % min_flank_floor)
                else:
                    if lf:
                        queries.append((rec["island_uid"] + "__L", lf))
                    if rf:
                        queries.append((rec["island_uid"] + "__R", rf))
        recs.append(rec)
    return recs, queries


def blast_genome(genome, recs, queries, args):
    """Run BLAST for one genome. Returns (hits, members, db, db_note, error_status, error_reason)."""
    dbs = sorted(set(r["ref_db"] for r in recs if r["ref_db"])) or [""]
    if len(dbs) > 1:
        mstatus.warn("%s: islands record %d different ref_db paths; using %s" % (genome, len(dbs), dbs[0]))
    if not queries:
        return {}, None, "", "", None, ""
    db, note = resolve_db(dbs[0], args.outbase, genome, args.loo_name)
    if db is None:
        return {}, None, "", note, "db_missing", note
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False,
                                     dir=args.tmpdir or None, prefix="reblast_%s_" % re.sub(r"\W", "_", genome)) as tf:
        for qid, s in queries:
            tf.write(">%s\n%s\n" % (qid, s))
        qfa = tf.name
    try:
        lines = run_blastn(qfa, db, args.threads, args.blastn, args.blast_timeout)
    except (RuntimeError, OSError) as ex:
        return {}, None, db, note, "blast_failed", "blastn failed (db=%s): %s" % (db, ex)
    finally:
        if not args.keep_tmp and os.path.exists(qfa):
            os.remove(qfa)
    hits = parse_blast(lines, args._pident_floor, args._cov_floor)
    members = list_db_members(db, args.blastdbcmd, args.blast_timeout) if not args.no_db_members else None
    return hits, members, db, note, None, ""


# ------------------------------------------------------------------------------- output layout
STATUS_COLS = ["island_uid", "island_id", "genome", "accession", "ref_accession", "ref_subject", "ref_contig",
               "status", "site_state", "gap_bp", "gap_over_island_len", "gap_wraps_origin", "ref_gap_start",
               "ref_gap_end", "island_len", "flank_bp", "l_flank_bp", "r_flank_bp", "l_subject", "r_subject",
               "subject_len", "subject_circular", "l_pident", "l_cov", "r_pident", "r_cov", "l_sstart", "l_send",
               "r_sstart", "r_send", "n_l_hsps", "n_r_hsps", "ref_same_species", "notes"]
COUNT_KEYS = ["island_absent", "interrupted_same_size", "other_insertion", "rearranged", "split_by_contig_break",
              "one_flank_only", "no_hit"]
SUMMARY_COLS = ["island_uid", "island_id", "genome", "accession", "replicon", "start", "end", "island_len",
                "source", "type", "ref_db", "flank_bp", "l_flank_bp", "r_flank_bp", "status", "status_reason",
                "n_ref_genomes_in_db", "n_ref_genomes_hit", "n_ref_genomes_both_flanks", "n_island_absent",
                "n_interrupted_same_size", "n_other_insertion", "n_rearranged", "n_inverted_or_overlap",
                "n_split_by_contig_break", "n_one_flank_only", "n_no_hit", "n_self_hits_dropped",
                "n_ref_same_species", "n_island_absent_same_species", "n_interrupted_same_size_same_species",
                "n_one_flank_only_same_species", "n_island_absent_cross_species",
                "n_interrupted_same_size_cross_species", "n_one_flank_only_cross_species",
                "n_island_absent_grid_min", "n_island_absent_grid_max", "tiger_example_gnm",
                "island_absent_refs", "same_size_insertion_refs"]
SENS_COLS = ["min_pident", "min_cov", "gap_max", "min_flank", "is_default", "stratum", "n_pairs"] + \
            ["n_" + k for k in STATUS_CLASSES] + ["n_changed_vs_default", "frac_unchanged_vs_default"]
IDENT_COLS = ["stratum", "n_flank_hits", "min", "q05", "q25", "median", "q75", "max", "cutoff",
              "frac_below_cutoff"]


def _count_key(status):
    if status.startswith("one_flank_only"):
        return "one_flank_only"
    if status in ("inverted", "overlap"):
        return "inverted_or_overlap"
    return status


def _quantile(xs, q):
    xs = sorted(xs)
    if not xs:
        return ""
    k = (len(xs) - 1) * q
    lo, hi = int(k), min(int(k) + 1, len(xs) - 1)
    return round(xs[lo] + (xs[hi] - xs[lo]) * (k - lo), 2)


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--islands", default="island_calls.tsv", help="island_calls.tsv from collect_islands.py")
    ap.add_argument("--outbase", required=True, help="per-genome output directory (<outdir>/per_genome)")
    ap.add_argument("--genome-table", default="", help="island_summary_per_genome.tsv (genome ids, tiger_mode)")
    ap.add_argument("--assembly-info", default="",
                    help="per-contig TSV accession, contig, circular (Y/N): circular query contigs get wrapped "
                         "flanks and circular reference contigs wrap-around gaps (CC-17)")
    ap.add_argument("--subject-map", default="", help="TSV subject, accession for DBs without <accession>__<contig> ids")
    ap.add_argument("--subject-map-from-outbase", action="store_true",
                    help="map subject contig ids through the genome.fa files under --outbase (old reference DBs)")
    ap.add_argument("--metadata", default="", help="metadata TSV with accession and --species-col (CC-19 strata)")
    ap.add_argument("--species-col", default="species")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--conspecific-only", action="store_true", help="use only same-species references (needs --metadata)")
    ap.add_argument("--genome-name", default="genome.fa")
    ap.add_argument("--loo-name", default="loo_db", help="fallback reference DB name in the genome dir")
    ap.add_argument("--flank", type=int, default=2000)
    ap.add_argument("--min-flank", type=int, default=200)
    ap.add_argument("--gap-max", type=int, default=1000, help="max flank gap to call island_absent")
    ap.add_argument("--max-overlap", type=int, default=300,
                    help="flank hits may overlap by up to this many bp (shared att direct repeat; TIGER rejects "
                         "crossovers >= 300 bp)")
    ap.add_argument("--max-isle", type=int, default=200000, help="largest insertion considered (TIGER maxIsle)")
    ap.add_argument("--same-size", default="0.8,1.25", help="gap/island_len range for interrupted_same_size")
    ap.add_argument("--min-pident", type=float, default=90.0)
    ap.add_argument("--min-cov", type=float, default=0.5, help="minimum query coverage of a flank HSP")
    ap.add_argument("--grid", default="pident=85,90,95;cov=0.3,0.5,0.8;gap=250,1000,2000;min_flank=200,1000",
                    help="threshold grid for --out-sensitivity ('none' to skip)")
    ap.add_argument("--threads", type=int, default=1, help="threads per blastn (L13: default 1)")
    ap.add_argument("--jobs", type=int, default=1, help="genomes BLASTed in parallel")
    ap.add_argument("--blast-timeout", type=int, default=3600, help="seconds per blastn call (0 = none)")
    ap.add_argument("--blastn", default="blastn")
    ap.add_argument("--blastdbcmd", default="blastdbcmd")
    ap.add_argument("--no-db-members", action="store_true", help="do not list DB members (no no_hit rows)")
    ap.add_argument("--max-list", type=int, default=0, help="deprecated; lists are complete (CC-22)")
    ap.add_argument("--out-status", default="island_reference_status.tsv")
    ap.add_argument("--out-summary", default="island_presence_absence.tsv")
    ap.add_argument("--out-sensitivity", default="", help="default: <out-summary stem>_sensitivity.tsv")
    ap.add_argument("--out-identity", default="", help="default: <out-summary stem>_flank_identity.tsv")
    ap.add_argument("--tmpdir", default="")
    ap.add_argument("--keep-tmp", action="store_true")
    return ap


def _stem_path(p, suffix):
    root, ext = os.path.splitext(p)
    return root + suffix + (ext or ".tsv")


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.max_list:
        mstatus.warn("--max-list is deprecated and ignored: island_absent_refs is always complete (CC-22)")
    try:
        lo, hi = (float(x) for x in args.same_size.split(","))
    except ValueError:
        print("ERROR: --same-size must be 'low,high', e.g. 0.8,1.25", file=sys.stderr)
        return mstatus.EXIT_USAGE
    args.out_sensitivity = args.out_sensitivity or _stem_path(args.out_summary, "_sensitivity")
    args.out_identity = args.out_identity or _stem_path(args.out_summary, "_flank_identity")
    outs = [args.out_status, args.out_summary, args.out_sensitivity, args.out_identity]
    for p in outs:              # never leave a previous run's tables behind a failed run
        if os.path.isfile(p):
            os.remove(p)
    defaults = dict(pident=args.min_pident, cov=args.min_cov, gap=args.gap_max, min_flank=args.min_flank)
    try:
        grid = parse_grid(args.grid, defaults)
    except ValueError as e:
        print("ERROR: %s" % e, file=sys.stderr)
        return mstatus.EXIT_USAGE
    args._pident_floor = min(p["pident"] for p in grid)
    args._cov_floor = min(p["cov"] for p in grid)
    args._min_flank_floor = min(p["min_flank"] for p in grid)
    if args.conspecific_only and not args.metadata:
        print("ERROR: --conspecific-only needs --metadata", file=sys.stderr)
        return mstatus.EXIT_USAGE

    isl, n_rej = load_islands(args.islands)
    if isl.empty:
        for p, cols in ((args.out_status, STATUS_COLS), (args.out_summary, SUMMARY_COLS),
                        (args.out_sensitivity, SENS_COLS), (args.out_identity, IDENT_COLS)):
            ci.write_rows(p, cols, [])
        raise mstatus.NotApplicable("no islands in %s (%d QC-rejected row(s) skipped); wrote header-only "
                                    "re-BLAST tables" % (args.islands, n_rej))
    if n_rej:
        mstatus.warn("%d QC-rejected island(s) (qc_pass=0) not re-BLASTed" % n_rej)

    # genome ids, accessions and circularity hints
    alias, gids_all, mode_of = {}, [], {}
    if args.genome_table:
        gt = mio.load_genome_table(args.genome_table)
        for g, a, m in zip(gt.get("genome", gt["accession"]), gt["accession"], gt.get("tiger_mode", [""] * len(gt))):
            alias[mio.norm_acc(g)] = a
            alias[a] = a
            gids_all.append(g)
            mode_of[a] = m
    for g, a in zip(isl["genome"], isl["accession"]):
        alias.setdefault(mio.norm_acc(g), a)
        alias.setdefault(a, a)
        if g not in gids_all:
            gids_all.append(g)
    if not args.genome_table and args.subject_map_from_outbase:
        gids_all = sorted(set(gids_all) | set(os.path.basename(d) for d in
                                               glob.glob(os.path.join(args.outbase, "*")) if os.path.isdir(d)))
        for g in gids_all:
            alias.setdefault(mio.norm_acc(g), ci.genome_accession(g))
    asm = ci.load_assembly_info(args.assembly_info, alias, keep_unknown=True) if args.assembly_info else {}

    def circular(acc, contig):
        if (acc, contig) in asm:
            return asm[(acc, contig)][0] == "Y"
        if mode_of.get(acc) == "circleOrigin":
            return True           # tiger --tiger-mode auto chose circleOrigin: every contig circular
        return None

    explicit = load_subject_map(args.subject_map) if args.subject_map else {}
    if args.subject_map_from_outbase:
        explicit.update(subject_map_from_outbase(args.outbase, gids_all, args.genome_name, alias))
    mapper = SubjectMapper(explicit, alias)

    species = {}
    if args.metadata:
        uni = sorted(set(isl["accession"]))
        md, _ = mio.load_metadata(args.metadata, universe=uni, required=(args.species_col,),
                                  allow_missing=args.allow_missing_metadata,
                                  report_path=os.path.join(os.path.dirname(os.path.abspath(args.out_summary)),
                                                           "metadata_join_report.tsv"))
        md_all, _ = mio.load_metadata(args.metadata, required=(args.species_col,))
        species = {a: s for a, s in zip(md_all["accession"], md_all[args.species_col]) if s}

    # ---- BLAST per genome (optionally in parallel)
    groups = {g: sub for g, sub in isl.groupby("genome", sort=True)}
    prepared = {}
    for genome, sub in groups.items():
        acc0 = sub["accession"].iloc[0]
        circ_q = {c: True for (a, c), v in asm.items() if a == acc0 and v[0] == "Y"}
        if mode_of.get(acc0) == "circleOrigin":
            circ_q = {c: True for c in set(sub["replicon"])} | circ_q
        prepared[genome] = prepare_genome(genome, sub, args, circ_q)
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(blast_genome, g, prepared[g][0], prepared[g][1], args): g for g in prepared}
        for fu in concurrent.futures.as_completed(futs):
            results[futs[fu]] = fu.result()

    p_base = {"max_overlap": args.max_overlap, "max_isle": args.max_isle, "same_lo": lo, "same_hi": hi}
    status_rows, summary_rows = [], []
    sens = {}            # (point idx, stratum) -> counts
    default_calls = {}   # (uid, ref) -> status at default point
    grid_calls = {}      # point idx -> {(uid, ref): status}
    ident = {"all": [], "same_species": [], "cross_species": []}
    n_fail_genomes, n_self, unresolved_all = 0, 0, set()
    def_idx = next(i for i, pt in enumerate(grid) if all(pt[k] == defaults[k] for k in defaults))

    for genome in sorted(prepared):
        recs, _ = prepared[genome]
        hits, members, db, note, err, err_reason = results[genome]
        if note and not err:
            mstatus.warn("%s: %s" % (genome, note))
        # map subjects -> reference genomes
        unresolved = set()
        by_ref = {}
        for uid, sides in hits.items():
            for side in ("L", "R"):
                for subj, hs in sides[side].items():
                    m = mapper(subj)
                    if m is None:
                        unresolved.add(subj)
                        continue
                    by_ref.setdefault(uid, {}).setdefault(m[0], {"L": {}, "R": {}})[side][subj] = hs
        if unresolved and not err:
            err = "subject_unresolved"
            err_reason = ("%d BLAST subject id(s) cannot be mapped to a reference genome (expected "
                          "'<accession>__<contig>'; use --subject-map or --subject-map-from-outbase): %s"
                          % (len(unresolved), ", ".join(sorted(unresolved)[:5])))
            unresolved_all |= unresolved
        member_refs = None
        if members is not None and not err:
            member_refs = set()
            n_unres_m = 0
            for sid in members:
                m = mapper(sid)
                if m is None:
                    n_unres_m += 1
                else:
                    member_refs.add(m[0])
            if n_unres_m:
                mstatus.warn("%s: %d DB member id(s) not mappable to a genome; no_hit counts exclude them" % (genome, n_unres_m))
        if err:
            n_fail_genomes += 1
            mstatus.warn("%s: %s" % (genome, err_reason))
        for rec in recs:
            srow = {k: rec.get(k, "") for k in SUMMARY_COLS}
            srow["island_len"] = rec["island_len"] or ""
            if err and rec["status"] == "ok":
                rec["status"], rec["status_reason"] = err, err_reason
            srow["status"], srow["status_reason"] = rec["status"], rec["status_reason"]
            srow["ref_db"] = db or rec["ref_db"]
            if rec["status"] != "ok":
                summary_rows.append(srow)
                continue
            uid, acc = rec["island_uid"], rec["accession"]
            refs = dict(by_ref.get(uid, {}))
            if acc in refs:
                n_self += 1
                srow["n_self_hits_dropped"] = 1
                del refs[acc]
            else:
                srow["n_self_hits_dropped"] = 0
            sp_q = species.get(acc)
            def same_sp(ref):
                sr = species.get(ref)
                return None if (sp_q is None or sr is None) else (sr == sp_q)
            universe = set(refs) | ((member_refs - {acc}) if member_refs is not None else set())
            if args.conspecific_only:
                universe = {r for r in universe if same_sp(r) is True}
            flank_len = {"L": rec["l_flank_bp"] or 0, "R": rec["r_flank_bp"] or 0}
            # classification at every grid point
            n_abs_grid = []
            for pi, pt in enumerate(grid):
                p = dict(p_base, gap_max=pt["gap"])
                calls = grid_calls.setdefault(pi, {})
                n_abs_pt = 0
                for ref in sorted(universe):
                    sides = refs.get(ref, {"L": {}, "R": {}})
                    L = filter_hits(sides["L"], pt["pident"], pt["cov"]) if flank_len["L"] >= pt["min_flank"] else {}
                    R = filter_hits(sides["R"], pt["pident"], pt["cov"]) if flank_len["R"] >= pt["min_flank"] else {}
                    res = classify_reference(L, R, rec["island_len"], p,
                                             lambda s, ref=ref: circular(ref, mapper(s)[1]))
                    calls[(uid, ref)] = res["status"]
                    n_abs_pt += res["status"] == "island_absent"
                    if pi == def_idx:
                        default_calls[(uid, ref)] = res
                n_abs_grid.append(n_abs_pt)
            # rows at the default point
            cnt = {k: 0 for k in COUNT_KEYS + ["inverted_or_overlap"]}
            strat = {"same": {k: 0 for k in COUNT_KEYS}, "cross": {k: 0 for k in COUNT_KEYS}}
            absent_refs, same_refs = [], []
            n_both = n_hit = 0
            n_same_sp = 0
            for ref in sorted(universe):
                res = default_calls[(uid, ref)]
                st = res["status"]
                cnt[_count_key(st)] += 1
                ssp = same_sp(ref)
                n_same_sp += ssp is True
                if ssp is not None and _count_key(st) in strat["same"]:
                    strat["same" if ssp else "cross"][_count_key(st)] += 1
                if st != "no_hit":
                    n_hit += 1
                if st in ("island_absent", "interrupted_same_size", "other_insertion", "rearranged", "inverted", "overlap"):
                    n_both += 1
                if st == "island_absent":
                    absent_refs.append(ref)
                if st == "interrupted_same_size":
                    same_refs.append(ref)
                lh, rh = res["lh"], res["rh"]
                sub_l = lh["subject"] if lh else ""
                sub_r = rh["subject"] if rh else ""
                subj = sub_l if (sub_l == sub_r or not sub_r) else (sub_r if not sub_l else sub_l + ";" + sub_r)
                contig = mapper(subj)[1] if subj and ";" not in subj and mapper(subj) else ""
                circ = circular(ref, contig) if contig else None
                gap = res["gap"]
                status_rows.append({
                    "island_uid": uid, "island_id": rec["island_id"], "genome": genome, "accession": acc,
                    "ref_accession": ref, "ref_subject": subj, "ref_contig": contig, "status": st,
                    "site_state": SITE_STATE.get(st, "uninformative"),
                    "gap_bp": "" if gap is None or st in ("split_by_contig_break",) else gap,
                    "gap_over_island_len": (round(gap / rec["island_len"], 3) if (gap is not None and rec["island_len"]
                                            and st in ("island_absent", "interrupted_same_size", "other_insertion", "rearranged")) else ""),
                    "gap_wraps_origin": ("yes" if res["wraps"] else "no") if gap is not None else "",
                    "ref_gap_start": res["gap_start"] or "", "ref_gap_end": res["gap_end"] or "",
                    "island_len": rec["island_len"] or "", "flank_bp": args.flank,
                    "l_flank_bp": rec["l_flank_bp"], "r_flank_bp": rec["r_flank_bp"],
                    "l_subject": sub_l, "r_subject": sub_r,
                    "subject_len": (lh or rh)["slen"] if (lh or rh) else "",
                    "subject_circular": "" if circ is None else ("Y" if circ else "N"),
                    "l_pident": _f(lh["pid"], 1) if lh else "", "l_cov": _f(lh["cov"], 3) if lh else "",
                    "r_pident": _f(rh["pid"], 1) if rh else "", "r_cov": _f(rh["cov"], 3) if rh else "",
                    "l_sstart": lh["ss"] if lh else "", "l_send": lh["se"] if lh else "",
                    "r_sstart": rh["ss"] if rh else "", "r_send": rh["se"] if rh else "",
                    "n_l_hsps": sum(len(v) for v in refs.get(ref, {"L": {}})["L"].values()) if ref in refs else 0,
                    "n_r_hsps": sum(len(v) for v in refs.get(ref, {"R": {}})["R"].values()) if ref in refs else 0,
                    "ref_same_species": "" if ssp is None else ("yes" if ssp else "no"),
                    "notes": "; ".join(res["notes"]),
                })
                # flank identity distribution (best HSP per flank with default coverage, any identity >= floor)
                for side in ("L", "R"):
                    best = [h for hs in refs.get(ref, {"L": {}, "R": {}})[side].values() for h in hs if h["cov"] >= args.min_cov]
                    if best:
                        pid = max(best, key=lambda h: h["bit"])["pid"]
                        ident["all"].append(pid)
                        if ssp is not None:
                            ident["same_species" if ssp else "cross_species"].append(pid)
            srow.update({
                "n_ref_genomes_in_db": len(member_refs - {acc}) if member_refs is not None else "",
                "n_ref_genomes_hit": n_hit, "n_ref_genomes_both_flanks": n_both,
                "n_island_absent": cnt["island_absent"], "n_interrupted_same_size": cnt["interrupted_same_size"],
                "n_other_insertion": cnt["other_insertion"], "n_rearranged": cnt["rearranged"],
                "n_inverted_or_overlap": cnt["inverted_or_overlap"],
                "n_split_by_contig_break": cnt["split_by_contig_break"], "n_one_flank_only": cnt["one_flank_only"],
                "n_no_hit": cnt["no_hit"] if member_refs is not None else "",
                "island_absent_refs": ";".join(absent_refs), "same_size_insertion_refs": ";".join(same_refs),
            })
            if species:
                srow.update({
                    "n_ref_same_species": n_same_sp,
                    "n_island_absent_same_species": strat["same"]["island_absent"],
                    "n_interrupted_same_size_same_species": strat["same"]["interrupted_same_size"],
                    "n_one_flank_only_same_species": strat["same"]["one_flank_only"],
                    "n_island_absent_cross_species": strat["cross"]["island_absent"],
                    "n_interrupted_same_size_cross_species": strat["cross"]["interrupted_same_size"],
                    "n_one_flank_only_cross_species": strat["cross"]["one_flank_only"],
                })
            srow["n_island_absent_grid_min"] = min(n_abs_grid)
            srow["n_island_absent_grid_max"] = max(n_abs_grid)
            summary_rows.append(srow)

    # ---- sensitivity over the grid (per stratum), agreement with the default call
    def stratum_of(uid_ref):
        uid, ref = uid_ref
        acc = keys.split_uid(uid)[0]
        sq, sr = species.get(acc), species.get(ref)
        if sq is None or sr is None:
            return None
        return "same_species" if sq == sr else "cross_species"
    strata = ["all"] + (["same_species", "cross_species"] if species else [])
    pair_stratum = {k: stratum_of(k) for k in default_calls} if species else {}
    sens_rows = []
    for pi, pt in enumerate(grid):
        calls = grid_calls.get(pi, {})
        for stv in strata:
            ks = [k for k in calls if stv == "all" or pair_stratum.get(k) == stv]
            row = {"min_pident": pt["pident"], "min_cov": pt["cov"], "gap_max": pt["gap"],
                   "min_flank": pt["min_flank"], "is_default": "yes" if pi == def_idx else "no",
                   "stratum": stv, "n_pairs": len(ks)}
            for c in STATUS_CLASSES:
                row["n_" + c] = sum(1 for k in ks if calls[k] == c)
            changed = sum(1 for k in ks if calls[k] != default_calls[k]["status"])
            row["n_changed_vs_default"] = changed
            row["frac_unchanged_vs_default"] = round(1 - changed / len(ks), 4) if ks else ""
            sens_rows.append(row)
    ident_rows = []
    for stv in ("all", "same_species", "cross_species"):
        xs = ident[stv]
        if stv != "all" and not species:
            continue
        ident_rows.append({"stratum": stv, "n_flank_hits": len(xs), "min": _quantile(xs, 0), "q05": _quantile(xs, 0.05),
                           "q25": _quantile(xs, 0.25), "median": _quantile(xs, 0.5), "q75": _quantile(xs, 0.75),
                           "max": _quantile(xs, 1), "cutoff": args.min_pident,
                           "frac_below_cutoff": round(sum(1 for x in xs if x < args.min_pident) / len(xs), 4) if xs else ""})

    ci.write_rows(args.out_status, STATUS_COLS, status_rows)
    ci.write_rows(args.out_summary, SUMMARY_COLS, summary_rows)
    ci.write_rows(args.out_sensitivity, SENS_COLS, sens_rows)
    ci.write_rows(args.out_identity, IDENT_COLS, ident_rows)

    e = sys.stderr.write
    n_ok = sum(1 for r in summary_rows if r["status"] == "ok")
    by_status = {}
    for r in summary_rows:
        by_status[r["status"]] = by_status.get(r["status"], 0) + 1
    e("\n=== island re-BLAST summary ===\n")
    e("islands read:          %d (%d QC-rejected skipped)\n" % (len(isl), n_rej))
    e("islands classified:    %d\n" % n_ok)
    e("by status:             %s\n" % ", ".join("%s=%d" % kv for kv in sorted(by_status.items())))
    e("(island, reference genome) rows: %d\n" % len(status_rows))
    tot = {}
    for r in status_rows:
        tot[r["status"]] = tot.get(r["status"], 0) + 1
    e("  %s\n" % ", ".join("%s=%d" % (k, tot.get(k, 0)) for k in STATUS_CLASSES))
    e("grid points: %d (default: pident=%s cov=%s gap=%s min_flank=%s)\n" % (
        len(grid), args.min_pident, args.min_cov, args.gap_max, args.min_flank))
    if not species:
        e("note: no --metadata, so same-species and cross-species references are pooled (CC-19)\n")
    if n_self:
        mstatus.warn("%d island(s) had BLAST hits in their own genome (leave-one-out DB not applied?); "
                     "those hits were dropped (n_self_hits_dropped)" % n_self)
    e("status table:  %s\nsummary table: %s\nsensitivity:   %s\nflank identity:%s\n" % (
        args.out_status, args.out_summary, args.out_sensitivity, args.out_identity))
    if n_fail_genomes:
        print("ERROR: re-BLAST failed for %d genome(s) (status %s in %s); see the warnings above" % (
            n_fail_genomes, "/".join(FAIL_STATUSES), args.out_summary), file=sys.stderr)
        return mstatus.EXIT_ERROR
    return mstatus.EXIT_OK


if __name__ == "__main__":
    mstatus.run_main(main)
