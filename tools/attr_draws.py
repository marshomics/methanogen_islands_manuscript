#!/usr/bin/env python3
"""Evidence for tests/integration/followup_effects.py's 'attr_draws' condition: the values each attribute of each
TIGER island takes across the old code's hash-seed draws (the seed experiment's old runs and the recorded run).

    attr_draws.py --draw DIR [--draw DIR ...] > TSV       (DIR: a per-genome output directory, e.g. seed_3/<gid>)

For islesFinal.gff and genome.island.merge.gff of every DIR: one row per (file, genome, island, attribute) with the
set of values seen (check attr_draws; key file|gid|island suffix|attribute; detail values joined by ';'). The island
suffix is its ID without TIGER's nickname (NoNick.7.K and GCF_000006805_1_ASM680v1.7.K are both 7.K); the coordinates
are attributes 'start' and 'end', the GFF source, score, strand and phase columns '_source', '_score', '_strand' and
'_phase' (TIGER writes the island's support as a percentage of the genome's best in column 8). An
attribute an island lacks in a draw counts as the value '' there, and the draw's own directory is written <DIR> in
attribute values (db=, the leave-one-out BLAST database). Standard library only.
"""
import argparse
import collections
import csv
import os
import sys

FILES = ("islesFinal.gff", "genome.island.merge.gff")


def islands(path, home=None):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "island":
                kv = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                if home:
                    kv = {k: v.replace(home, "<DIR>") for k, v in kv.items()}
                kv["start"], kv["end"] = f[3], f[4]
                kv["_source"], kv["_score"], kv["_strand"], kv["_phase"] = f[1], f[5], f[6], f[7]
                out[suffix(kv.get("ID", ""))] = kv
    return out


def suffix(island_id):
    return island_id.split(".", 1)[1] if "." in island_id else island_id


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draw", action="append", required=True)
    a = ap.parse_args()
    seen = collections.defaultdict(set)
    n = collections.Counter()
    draws = collections.defaultdict(list)          # (file, gid, island suffix) -> its attributes in each draw
    for d in a.draw:
        gid = os.path.basename(os.path.normpath(d))
        for f in FILES:
            p = os.path.join(d, f)
            if not os.path.isfile(p):
                continue
            n[(f, gid)] += 1
            for sfx, kv in islands(p, os.path.normpath(d)).items():
                draws[(f, gid, sfx)].append(kv)
    for (f, gid, sfx), kvs in draws.items():
        for k in set().union(*kvs):
            for kv in kvs:
                seen[(f, gid, sfx, k)].add(kv.get(k, ""))
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["check", "run", "key", "result", "detail"])
    for (f, gid, sfx, k), vals in sorted(seen.items()):
        w.writerow(["attr_draws", "*", f"{f}|{gid}|{sfx}|{k}", "ok", ";".join(sorted(vals))])
    for (f, gid), k in sorted(n.items()):
        w.writerow(["attr_draws_n", "*", f"{f}|{gid}", "ok", str(k)])


if __name__ == "__main__":
    sys.exit(main())
