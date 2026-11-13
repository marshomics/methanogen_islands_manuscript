#!/usr/bin/env python3
"""Size of the coordinate changes found by summarise.py: shifts.py CMPDIR SUMMARY_PREFIX PER_GENOME"""
import collections, os, re, statistics, sys
cmpdir, prefix, pg = sys.argv[1:4]


def pieces(coord):
    out = []
    for p in coord.split("+"):
        m = re.match(r"(.*)/(\d+)-(\d+)$", p)
        out.append((m.group(1), int(m.group(2)), int(m.group(3))))
    return out


def length(coord):
    return sum(abs(a - b) + 1 for _, a, b in pieces(coord))


def tiger_coords(gid):
    out = set()
    for l in open(os.path.join(cmpdir, "diff", gid, "genome.island.merge.gff")):
        m = re.search(r"(?:^|;)coord=([^;]*)", l)
        if m:
            out.add(m.group(1))
    return out


def final_ids(gid):
    """IDs and coords of the delivered islesFinal.gff rows (after typing)."""
    out = {}
    p = os.path.join(pg, gid, "islesFinal.gff")
    if os.path.isfile(p):
        for l in open(p):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 9:
                i = re.search(r"(?:^|;)ID=([^;]*)", f[8]); c = re.search(r"(?:^|;)coord=([^;]*)", f[8])
                out[i.group(1) if i else ""] = c.group(1) if c else ""
    return out


lines = [l.rstrip("\n").split("\t") for l in open(prefix + ".islands.tsv")]
rows = [dict(zip(lines[0], r)) for r in lines[1:]]
cc = [r for r in rows if r["change"] == "coord_changed"]
n = collections.Counter(); deltas = []; which = collections.Counter(); out = []
for r in cc:
    tc = tiger_coords(r["gid"])
    n["new_coord_is_a_TIGER_call"] += r["new_coord"] in tc
    n["delivered_coord_is_a_TIGER_call"] += r["delivered_coord"] in tc
    pa, pb = pieces(r["delivered_coord"]), pieces(r["new_coord"])
    d = length(r["new_coord"]) - length(r["delivered_coord"])
    deltas.append(d)
    if len(pa) == len(pb) == 2 and pa[0] == pb[0] and pa[1][0] == pb[1][0] and pa[1][1] == pb[1][1]:
        which["only the end of piece 2 differs"] += 1
    elif len(pa) == len(pb) == 2 and pa[0] == pb[0]:
        which["piece 2 differs otherwise"] += 1
    else:
        which["other (%d->%d pieces)" % (len(pa), len(pb))] += 1
    fi = final_ids(r["gid"])
    in_final = r["delivered_coord"] in fi.values()
    n["delivered_island_is_in_islesFinal"] += in_final
    out.append((r["gid"], r["delivered_source"], r["delivered_id"], r["delivered_coord"], r["new_source"], r["new_id"], r["new_coord"],
                str(length(r["delivered_coord"])), str(length(r["new_coord"])), str(d), str(int(in_final)), str(int(r["new_coord"] in tc))))
print("coordinate-changed islands", len(cc), "in genomes", len({r["gid"] for r in cc}))
print(dict(n)); print(dict(which))
ab = sorted(abs(d) for d in deltas)
q = lambda p: ab[min(len(ab) - 1, int(p * len(ab)))]
print("abs length change bp: min %d median %d p75 %d p90 %d p95 %d max %d" % (ab[0], statistics.median(ab), q(.75), q(.9), q(.95), ab[-1]))
print("longer in new", sum(d > 0 for d in deltas), "shorter", sum(d < 0 for d in deltas), "same length", sum(d == 0 for d in deltas))
for t in (10, 100, 500, 1000, 5000):
    print("  |change| > %d bp: %d" % (t, sum(a > t for a in ab)))
rel = sorted(abs(int(o[9])) / max(1, int(o[7])) for o in out)
print("relative change: median %.4f p90 %.4f p95 %.4f max %.3f; >10%%: %d" % (statistics.median(rel), rel[int(.9 * len(rel))], rel[int(.95 * len(rel))], rel[-1], sum(x > .1 for x in rel)))
print("source change", dict(collections.Counter(o[1] + "->" + o[4] for o in out)))
print("ID changed", sum(o[2] != o[5] for o in out))
with open(prefix + ".coord_changes.tsv", "w") as fh:
    fh.write("gid\tdelivered_source\tdelivered_id\tdelivered_coord\tnew_source\tnew_id\tnew_coord\tdelivered_bp\tnew_bp\tdelta_bp\tdelivered_in_islesFinal\tnew_coord_is_TIGER_call\n")
    for o in out:
        fh.write("\t".join(o) + "\n")
