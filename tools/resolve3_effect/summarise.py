#!/usr/bin/env python3
"""Summarise the resolve3 comparison (compare.py): summarise.py CMPDIR OUT_PREFIX"""
import collections, glob, os, re, sys

cmpdir, prefix = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(os.path.join(cmpdir, "rows", "task_*.tsv"))):
    lines = [l.rstrip("\n").split("\t") for l in open(f)]
    rows += [dict(zip(lines[0], r)) for r in lines[1:]]
print("genomes compared", len(rows), "distinct", len({r["gid"] for r in rows}))
for k in ("rc_old", "rc_new", "rc_new2", "old_eq_raw", "new_eq_final", "new_eq_raw", "new2_eq_new", "note"):
    print(k, dict(collections.Counter(r[k] for r in rows)))
for k in ("old_nameless_rows", "old_repeated_ids", "new_nameless_rows", "new_repeated_ids"):
    print(k, "genomes with >0:", sum(1 for r in rows if r[k] not in ("0", "NA")), "total", sum(int(r[k]) for r in rows if r[k] != "NA"))
print("delivered final islands", sum(int(r["n_delivered_final"]) for r in rows), "new islands", sum(int(r["n_new"]) for r in rows))


def attr(a, k):
    m = re.search(r"(?:^|;)%s=([^;]*)" % k, a)
    return m.group(1) if m else ""


def load(path):
    out = []
    if os.path.isfile(path):
        for l in open(path):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 9:
                out.append(dict(seq=f[0], source=f[1], L=f[3], R=f[4], score=f[5], strand=f[6], supp=f[7], attrs=f[8],
                                id=attr(f[8], "ID"), coord=attr(f[8], "coord"), line=l))
    return out


def pieces(coord):
    out = []
    for p in coord.split("+"):
        m = re.match(r"(.*)/(\d+)-(\d+)$", p)
        if m:
            a, b = int(m.group(2)), int(m.group(3))
            out.append((m.group(1), min(a, b), max(a, b)))
    return out


def overlap(c1, c2):
    for (s1, a1, b1) in pieces(c1):
        for (s2, a2, b2) in pieces(c2):
            if s1 == s2 and a1 <= b2 and a2 <= b1:
                return True
    return False


cat = collections.Counter()
per_genome = []
detail = []
for r in rows:
    if r["new_eq_final"] == "1":
        continue
    d = os.path.join(cmpdir, "diff", r["gid"])
    fin, new = load(os.path.join(d, "delivered.final.gff")), load(os.path.join(d, "new.gff"))
    fk = {x["coord"]: x for x in fin}
    nk = {x["coord"]: x for x in new}
    g = collections.Counter()
    same = set(fk) & set(nk)
    for c in same:
        a, b = fk[c], nk[c]
        if a["line"] == b["line"]:
            g["identical"] += 1
            continue
        ch = [k for k in ("seq", "source", "L", "R", "strand", "id", "score", "supp") if a[k] != b[k]]
        if a["attrs"] != b["attrs"] and not ch:
            ch = ["attributes_only"]
        elif a["attrs"] != b["attrs"] and set(ch) <= {"score", "supp"}:
            ch.append("other_attributes") if re.sub(r"(?:^|;)(?:ID|coord)=[^;]*", "", a["attrs"]) != re.sub(r"(?:^|;)(?:ID|coord)=[^;]*", "", b["attrs"]) else None
        g["same_coord_changed:" + "+".join(ch)] += 1
        detail.append((r["gid"], "same_coord_changed:" + "+".join(ch), a["source"], a["id"], c, b["source"], b["id"], c))
    only_f = [fk[c] for c in fk if c not in same]
    only_n = [nk[c] for c in nk if c not in same]
    used = set()
    for a in only_f:
        m = [b for b in only_n if id(b) not in used and overlap(a["coord"], b["coord"])]
        if m:
            b = m[0]; used.add(id(b))
            g["coord_changed:%s->%s" % (a["source"], b["source"])] += 1
            detail.append((r["gid"], "coord_changed", a["source"], a["id"], a["coord"], b["source"], b["id"], b["coord"]))
        else:
            g["only_delivered:%s" % a["source"]] += 1
            detail.append((r["gid"], "only_delivered", a["source"], a["id"], a["coord"], "", "", ""))
    for b in only_n:
        if id(b) not in used:
            g["only_new:%s" % b["source"]] += 1
            detail.append((r["gid"], "only_new", "", "", "", b["source"], b["id"], b["coord"]))
    cat.update(g)
    per_genome.append((r["gid"], r["n_delivered_final"], r["n_new"], "; ".join("%s=%d" % kv for kv in sorted(g.items()))))
print("genomes with new != delivered final:", len(per_genome))
for k, v in sorted(cat.items(), key=lambda kv: -kv[1]):
    print("  %6d  %s" % (v, k))
kinds = collections.Counter()
for gid, a, b, s in per_genome:
    kinds[" | ".join(sorted({re.sub(r"=\d+", "", x).split(":")[0] for x in s.split("; ") if not x.startswith("identical")}))] += 1
print("genome-level patterns:")
for k, v in kinds.most_common():
    print("  %5d  %s" % (v, k))
with open(prefix + ".genomes.tsv", "w") as fh:
    fh.write("gid\tn_delivered_final\tn_new\tchanges\n")
    for x in per_genome:
        fh.write("\t".join(x) + "\n")
with open(prefix + ".islands.tsv", "w") as fh:
    fh.write("gid\tchange\tdelivered_source\tdelivered_id\tdelivered_coord\tnew_source\tnew_id\tnew_coord\n")
    for x in detail:
        fh.write("\t".join(x) + "\n")
with open(prefix + ".all_rows.tsv", "w") as fh:
    cols = list(rows[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda r: r["gid"]):
        fh.write("\t".join(r[c] for c in cols) + "\n")
