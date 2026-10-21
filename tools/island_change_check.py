#!/usr/bin/env python3
"""Evidence for tests/integration/followup_effects.py's 'records_in' condition: why an island's TIGER record
(islesFinal.gff) differs between two runs of the same genome when its call (coordinates) does not.

    island_change_check.py [--draws TSV] --pair RUN GID OLDDIR NEWDIR [--pair RUN GID OLDDIR NEWDIR ...] > TSV

OLDDIR and NEWDIR are the genome's per-genome output directories in the old and the new run; --draws is
tools/attr_draws.py output (the old code's hash-seed draws of the panel genomes). For every island of islesFinal.gff
(by suffix, as tools/attr_draws.py) whose record differs, every differing field is explained or the island fails:
  call       start or end differ: a changed call, judged elsewhere (the panel's calls_in_draws); result 'call'
  draws      both values are among the old code's draws of this island (attribute values as tools/attr_draws.py
             reads them: the first entry of a ';'-list; the GFF columns as _source, _score, _strand, _phase)
  reference  gnm, OU, q1, q2 or unintSeq (the reference's uninterrupted site), and tools/candidate_support.py finds
             the same candidate selected from the same candidates (the hit restated in another, equally supporting
             reference genome's coordinates)
  selection  an attribute of TIGER's candidates (or a reference-derived one), and tools/candidate_support.py finds
             another of the same candidates selected (verdict tie)
  order      the same ';'- or ','-list of entries in another order (TIGER wrote lists such as tandem= and ints=
             unsorted before patch 13; only the first ';' entry survives GFF attribute parsing)
  piece      tandem= names another piece of the same island (each value is one of the pieces in its unchanged coord=,
             an island across a contig's origin)
Paths inside the genome's own directory (db=, the leave-one-out BLAST database) are compared relative to it.
One row per differing island: check island_change, run RUN, key GID|island ID (islesFinal ID=), result ok, fail or
call, detail field:explanation; ... Standard library only (runs with the cluster environment's python3).
"""
import argparse
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import candidate_support as CS  # noqa: E402

REFERENCE = ("gnm", "OU", "q1", "q2", "unintSeq")
COLUMNS = {"_source": 1, "_score": 5, "_strand": 6, "_phase": 7}   # column 8: support, % of the genome's best


def records(path, home):
    """{island suffix: (naive attributes, list-aware attributes)} of a TIGER GFF; GFF columns as _source/_score/_strand/_phase
    and start/end in both; home (the genome's directory) written <DIR> in attribute values."""
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= 8 or f[2] != "island":
                continue
            naive = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            full, key = {}, None
            for tok in f[8].split(";"):
                if "=" in tok:
                    key, val = tok.split("=", 1)
                    full[key] = val
                elif key is not None:
                    full[key] += ";" + tok
            for d in (naive, full):
                for k in list(d):
                    d[k] = d[k].replace(home, "<DIR>")
                d.update(start=f[3], end=f[4], **{k: f[i] for k, i in COLUMNS.items()})
            out[CS.suffix(naive.get("ID", ""))] = (naive, full)
    return out


def load_draws(path):
    if not path:
        return {}
    with open(path) as fh:
        rows = csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")
        return {r["key"]: set(r["detail"].split(";")) for r in rows if r["check"] == "attr_draws"}


def pieces(coord):
    """The (start, end) pairs of a coord= value such as c3/121782-149991+c2/1-5860."""
    out = set()
    for part in coord.split("+"):
        m = re.search(r"(\d+)-(\d+)$", part)
        if m:
            out.add(tuple(sorted((int(m.group(1)), int(m.group(2))))))
    return out


def explain(gid, sfx, old, new, draws, verdict, cand_keys=()):
    """(result, detail) for one island whose record differs; verdict: tools/candidate_support.py's result."""
    same_candidate = verdict == "ok"
    (on, of), (nn, nf) = old, new
    if (on["start"], on["end"]) != (nn["start"], nn["end"]):
        return "call", "start-end %s-%s -> %s-%s" % (on["start"], on["end"], nn["start"], nn["end"])
    notes, bad = [], []
    for k in sorted(set(of) | set(nf)):
        if of.get(k) == nf.get(k):
            continue
        x, y = on.get(k, ""), nn.get(k, "")
        seen = draws.get("islesFinal.gff|%s|%s|%s" % (gid, sfx, k))
        xs, ys = of.get(k, "").split(";"), nf.get(k, "").split(";")
        xc, yc = of.get(k, "").split(","), nf.get(k, "").split(",")
        tp = [re.fullmatch(r"C(\d+)-(\d+)\(\d+\)", v) for v in (x, y)]
        own = pieces(of.get("coord", "")) if of.get("coord") == nf.get("coord") else set()
        if seen is not None and {x, y} <= seen:
            notes.append(k + ":draws")
        elif k in REFERENCE and same_candidate:
            notes.append(k + ":reference")
        elif verdict == "tie" and (k in REFERENCE or k in cand_keys):
            notes.append(k + ":selection")
        elif (len(xs) > 1 and sorted(xs) == sorted(ys)) or (len(xc) > 1 and sorted(xc) == sorted(yc)):
            notes.append(k + ":order")
        elif k == "tandem" and all(tp) and own and all(
                tuple(sorted((int(m.group(1)), int(m.group(2))))) in own for m in tp):
            notes.append(k + ":piece")
        else:
            bad.append(k)
    if bad:
        return "fail", "unexplained: %s; %s" % (",".join(bad), "; ".join(notes))
    return "ok", "; ".join(notes)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draws")
    ap.add_argument("--pair", nargs=4, action="append", required=True, metavar=("RUN", "GID", "OLDDIR", "NEWDIR"))
    a = ap.parse_args()
    draws = load_draws(a.draws)
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["check", "run", "key", "result", "detail"])
    for run, gid, od, nd in a.pair:
        od, nd = os.path.normpath(od), os.path.normpath(nd)
        o, n = records(os.path.join(od, "islesFinal.gff"), od), records(os.path.join(nd, "islesFinal.gff"), nd)
        cand = {"old": CS.rows(os.path.join(od, "genome.island.gff"), od),
                "new": CS.rows(os.path.join(nd, "genome.island.gff"), nd)}
        final = {side: {f: {CS.suffix(r.get("ID", "")): r for r in CS.rows(os.path.join(d, f), d)} for f in CS.FINAL}
                 for side, d in (("old", od), ("new", nd))}
        for sfx in sorted(set(o) | set(n)):
            iid = (n.get(sfx) or o.get(sfx))[0].get("ID", sfx)
            if sfx not in o or sfx not in n:
                w.writerow(["island_change", run, "%s|%s" % (gid, iid), "fail",
                            "island only in the %s run" % ("new" if sfx in n else "old")])
                continue
            if o[sfx][1] == n[sfx][1]:
                continue
            verdict = CS.check_island(sfx, cand, final)[0]
            keys = set().union(*cand["old"], *cand["new"]) - {"seqid", "start", "end", "score"}
            result, detail = explain(gid, sfx, o[sfx], n[sfx], draws, verdict, keys)
            w.writerow(["island_change", run, "%s|%s" % (gid, iid), result, detail])


if __name__ == "__main__":
    sys.exit(main())
