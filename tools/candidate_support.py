#!/usr/bin/env python3
"""Evidence for tests/integration/followup_effects.py's 'attr_draws' condition: whether an island whose reference hit
(OU, q1, q2) differs between two runs is the same TIGER candidate, measured against another reference genome.

    candidate_support.py --pair RUN KEY OLDDIR NEWDIR [--pair RUN KEY OLDDIR NEWDIR ...] > TSV

OLDDIR and NEWDIR are the per-genome output directories of one genome in the old and the new run. KEY is that
directory's path inside the harvested run, as followup_effects.py names files (without the file name). For every
island of islesFinal.gff (by suffix, as in tools/attr_draws.py), its candidates are the island rows of the run's
genome.island.gff that lie on the same sequence and overlap the island. One row per island: check candidate_support,
run RUN, key KEY|suffix, result ok when
  (1) the old and the new candidates are the same multiset once the reference-derived attributes (gnm, OU, q1, q2) are
      set aside: the same candidates, with the same coordinates and support (score, bitsum, crossover, side, flip, ...);
      a path inside the genome's own directory (db=, the leave-one-out BLAST database) is compared relative to it,
      and a ';'-list value (tandem=) and the integrase list ints= as their sorted entries (TIGER wrote such lists
      in hash order before patch 13);
  (2) in islesFinal.gff and in genome.island.merge.gff the island's reference hit (OU) is that of a candidate of the
      same run, and the old and the new selected candidates are the same once those attributes are set aside;
result tie when (1) holds but another of those candidates is selected, both selected candidates being among the
candidates of both runs (a choice among the same candidates; patch 13 only adds lower-priority sort keys or fixes
an order that was arbitrary, so with the same candidates a different choice is a tie broken by its total order);
and result fail otherwise, with the detail saying what differs. Standard library only (runs with the cluster
environment's python3).
"""
import argparse
import collections
import csv
import os
import sys

REF_DERIVED = ("gnm", "OU", "q1", "q2")
FINAL = ("islesFinal.gff", "genome.island.merge.gff")
SHOWN = ("bitsum", "side", "flip")


def rows(path, home=None):
    """The island rows of a TIGER GFF: attribute dicts that also hold seqid, start, end and score; the directory
    home (the genome's own) is written <DIR> in attribute values; a value continued past ';' (an attribute whose value
    is a ';'-list) keeps all its entries, sorted."""
    out = []
    if not os.path.isfile(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "island":
                kv, key = {}, None
                for tok in f[8].split(";"):
                    if "=" in tok:
                        key, val = tok.split("=", 1)
                        kv[key] = [val]
                    elif key is not None:
                        kv[key].append(tok)
                kv = {k: ";".join(sorted(v)) if len(v) > 1 else v[0] for k, v in kv.items()}
                if home:
                    kv = {k: v.replace(home, "<DIR>") for k, v in kv.items()}
                kv.update(seqid=f[0], start=f[3], end=f[4], score=f[5])
                out.append(kv)
    return out


def suffix(island_id):
    return island_id.split(".", 1)[1] if "." in island_id else island_id


def support(kv):
    """A candidate without its reference-derived attributes (the integrase list as a set)."""
    return tuple(sorted((k, ",".join(sorted(v.split(","))) if k == "ints" else v) for k, v in kv.items()
                        if k not in REF_DERIVED))


def overlapping(cands, isl):
    s, e = int(isl["start"]), int(isl["end"])
    return [c for c in cands if c["seqid"] == isl["seqid"] and int(c["start"]) <= e and int(c["end"]) >= s]


def selected(cands, isl):
    """The candidates whose reference hit is the island's."""
    return [c for c in overlapping(cands, isl) if c.get("OU") == isl.get("OU")]


def check_island(sfx, cand, final):
    """cand: {side: candidate rows}; final: {side: {file: {suffix: island row}}}; returns (result, detail)."""
    isl = {side: final[side]["islesFinal.gff"].get(sfx) for side in ("old", "new")}
    if not all(isl.values()):
        return "fail", "island only in the %s run" % ("new" if isl["new"] else "old")
    ov = {side: overlapping(cand[side], isl["old"]) + [c for c in overlapping(cand[side], isl["new"])
                                                         if c not in overlapping(cand[side], isl["old"])]
          for side in ("old", "new")}
    so, sn = (collections.Counter(support(c) for c in ov[side]) for side in ("old", "new"))
    if not ov["old"]:
        return "fail", "no candidate overlaps the island"
    if so != sn:
        return "fail", "the candidates differ beyond %s (%d only old, %d only new)" % (
            ",".join(REF_DERIVED), sum((so - sn).values()), sum((sn - so).values()))
    picks, files = [], []
    for f in FINAL:
        io, inew = final["old"][f].get(sfx), final["new"][f].get(sfx)
        if io is None and inew is None:
            continue
        if io is None or inew is None:
            return "fail", "%s: island only in the %s run" % (f, "new" if inew else "old")
        po, pn = selected(cand["old"], io), selected(cand["new"], inew)
        if not po or not pn:
            return "fail", "%s: no candidate of the %s run has the island's OU" % (f, "old" if not po else "new")
        if len({support(c) for c in po}) != 1 or len({support(c) for c in pn}) != 1:
            return "fail", "%s: the island's reference hit is that of several candidates" % f
        if support(po[0]) != support(pn[0]):
            pool = set(so) & set(sn)
            if support(po[0]) in pool and support(pn[0]) in pool:
                tie = "%s: another of the same candidates selected (%s -> %s)" % (
                    f, ",".join("%s=%s" % (k, po[0].get(k)) for k in SHOWN if k in po[0]),
                    ",".join("%s=%s" % (k, pn[0].get(k)) for k in SHOWN if k in pn[0]))
                return "tie", tie
            return "fail", "%s: different candidates selected" % f
        picks.append(po[0])
        files.append(f)
    gnm = lambda side: sorted({c.get("gnm", "") for c in ov[side]})
    shown = ",".join("%s=%s" % (k, picks[0][k]) for k in SHOWN if k in picks[0])
    return "ok", "%d candidates with equal support; the same candidate (%s) selected in %s; references %s -> %s" % (
        len(ov["old"]), shown, " and ".join(files), "|".join(gnm("old")), "|".join(gnm("new")))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pair", nargs=4, action="append", required=True, metavar=("RUN", "KEY", "OLDDIR", "NEWDIR"))
    a = ap.parse_args()
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["check", "run", "key", "result", "detail"])
    for run, key, od, nd in a.pair:
        dirs = (("old", os.path.normpath(od)), ("new", os.path.normpath(nd)))
        cand = {side: rows(os.path.join(d, "genome.island.gff"), d) for side, d in dirs}
        final = {side: {f: {suffix(r.get("ID", "")): r for r in rows(os.path.join(d, f), d)} for f in FINAL}
                 for side, d in dirs}
        for sfx in sorted(set(final["old"]["islesFinal.gff"]) | set(final["new"]["islesFinal.gff"])):
            result, detail = check_island(sfx, cand, final)
            w.writerow(["candidate_support", run, "%s|%s" % (key.rstrip("/"), sfx), result, detail])


if __name__ == "__main__":
    sys.exit(main())
