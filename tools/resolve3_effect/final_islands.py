#!/usr/bin/env python3
"""Which of the islands that the patched resolve3.pl changes are among the run's final islands (island_calls.tsv)?
final_islands.py SUMMARY_PREFIX ISLAND_CALLS.tsv"""
import collections, csv, sys
prefix, calls = sys.argv[1], sys.argv[2]
final = {}
with open(calls) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        final[(r["genome"], r["coord"])] = r
genomes_final = {g for g, _ in final}
rows = list(csv.DictReader(open(prefix + ".islands.tsv"), delimiter="\t"))
shift = {(r["gid"], r["delivered_coord"]): r for r in csv.DictReader(open(prefix + ".coord_changes.tsv"), delimiter="\t")}
print("final islands", len(final), "in genomes", len(genomes_final))
cat = collections.Counter(); cls = collections.Counter(); big = collections.Counter(); out = []
gset = set()
for r in rows:
    kind = r["change"].split(":")[0]
    if kind == "only_new":
        cat["only_new (resolve3 level)"] += 1
        continue
    f = final.get((r["gid"], r["delivered_coord"]))
    cat[kind + (" | final island" if f else " | not a final island (rejected by typing or collection)")] += 1
    if f:
        gset.add(r["gid"])
        if kind == "coord_changed":
            cls[f["mge_class"]] += 1
            s = shift[(r["gid"], r["delivered_coord"])]
            d = abs(int(s["delta_bp"]))
            b = "<=10 bp" if d <= 10 else "11-100 bp" if d <= 100 else "101-1000 bp" if d <= 1000 else ">1 kb"
            big[b] += 1
            out.append([r["gid"], f["island_uid"], f["mge_class"], f["mge_category"], f["source"], f["length_bp"], s["delivered_coord"], s["new_source"], s["new_id"], s["new_coord"], s["delta_bp"]])
        else:
            out.append([r["gid"], f["island_uid"], f["mge_class"], f["mge_category"], f["source"], f["length_bp"], r["delivered_coord"], r["new_source"], r["new_id"], r["new_coord"], kind])
for k, v in sorted(cat.items()):
    print("  %5d  %s" % (v, k))
print("genomes with at least one affected final island:", len(gset))
print("coordinate-changed final islands by delivered MGE class:", dict(cls.most_common()))
print("coordinate-changed final islands by size of change:", dict(big))
allcls = collections.Counter(r["mge_class"] for r in final.values())
print("all final islands by MGE class:", dict(allcls.most_common()))
with open(prefix + ".final_islands_affected.tsv", "w") as fh:
    fh.write("gid\tisland_uid\tmge_class\tmge_category\tdelivered_source\tdelivered_length_bp\tdelivered_coord\tnew_source\tnew_id\tnew_coord\tdelta_bp_or_change\n")
    for o in out:
        fh.write("\t".join(o) + "\n")
