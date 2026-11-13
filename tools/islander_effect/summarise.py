#!/usr/bin/env python3
"""Summarise the Islander comparison (compare.py): summarise.py CMPDIR OUT_PREFIX [RUN/results/island_calls.tsv]"""
import collections, csv, glob, os, re, sys

cmpdir, prefix = sys.argv[1], sys.argv[2]
calls = sys.argv[3] if len(sys.argv) > 3 else None


def table(sub):
    out = []
    for f in sorted(glob.glob(os.path.join(cmpdir, sub, "task_*.tsv"))):
        lines = [l.rstrip("\n").split("\t") for l in open(f)]
        out += [dict(zip(lines[0], r)) for r in lines[1:]]
    return out


def attr(a, k):
    m = re.search(r"(?:^|;)%s=([^;]*)" % k, a)
    return m.group(1) if m else ""


def load(path):
    out = []
    if os.path.isfile(path):
        for l in open(path):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 9:
                out.append(dict(seq=f[0], source=f[1], L=int(f[3]), R=int(f[4]), attrs=f[8], id=attr(f[8], "ID"),
                                coord=attr(f[8], "coord"), ints=attr(f[8], "intList"), line=l))
    return out


G, Cn = table("genomes"), table("contigs")
print("genomes", len(G), "distinct", len({r["gid"] for r in G}), "| by outcome", dict(collections.Counter(r["status_outcome"] for r in G)))
print("errors", [r["gid"] + ": " + r["note"] for r in G if r["note"].startswith("error")][:5])
num = lambda r, k: int(r[k]) if r[k] not in ("NA", "") else 0
print("contigs", sum(num(r, "contigs") for r in G), "with tRNA-fragment hits", sum(num(r, "contigs_with_trna_hits") for r in G),
      "run (>= 2 candidates)", sum(num(r, "contigs_run") for r in G), "=", len(Cn), "contig rows")
print("rc_old", dict(collections.Counter(r["rc_old"] for r in Cn)), "rc_new", dict(collections.Counter(r["rc_new"] for r in Cn)))
print("old_eq_delivered", dict(collections.Counter(r["old_eq_delivered"] for r in Cn)),
      "new_eq_delivered", dict(collections.Counter(r["new_eq_delivered"] for r in Cn)))
print("Islander islands on the contigs run: delivered", sum(int(r["n_delivered"]) for r in Cn), "new", sum(int(r["n_new"]) for r in Cn),
      "| without integrase: delivered", sum(int(r["n_delivered_no_integrase"]) for r in Cn), "new", sum(int(r["n_new_no_integrase"]) for r in Cn))
changed = [r for r in G if num(r, "contigs_new_ne_delivered") > 0]
print("genomes with changed Islander output", len(changed), "| assembled_eq_delivered", dict(collections.Counter(r["assembled_eq_delivered"] for r in changed)),
      "| resolve3_changed", dict(collections.Counter(r["resolve3_changed"] for r in changed)))

final = {}
if calls:
    for r in csv.DictReader(open(calls), delimiter="\t"):
        final[(r["genome"], r["coord"])] = r

# ---- Islander level: per changed contig, which islands went, came, stayed
isl_rows = []; cat = collections.Counter()
for r in Cn:
    if r["new_eq_delivered"] == "1":
        continue
    d = os.path.join(cmpdir, "diff", r["gid"], r["contig"])
    a, b = load(os.path.join(d, "delivered.gff")), load(os.path.join(d, "new.gff"))
    ka = {(x["L"], x["R"]): x for x in a}; kb = {(x["L"], x["R"]): x for x in b}
    for k in sorted(set(ka) | set(kb)):
        if k in ka and k in kb:
            what = "same coordinates" + ("" if ka[k]["line"] == kb[k]["line"] else ", other attributes")
        elif k in ka:
            ov = [j for j in kb if j not in ka and j[0] <= k[1] and k[0] <= j[1]]
            what = ("delivered only, no integrase" if not ka[k]["ints"] else "delivered only, with integrase") + (" (inside a new island)" if ov else "")
        else:
            ov = [j for j in ka if j not in kb and j[0] <= k[1] and k[0] <= j[1]]
            what = "new only" + (" (covers %d delivered island(s))" % len(ov) if ov else "")
        cat[what] += 1
        x = ka.get(k) or kb[k]
        isl_rows.append([r["gid"], r["contig"], str(k[0]), str(k[1]), str(k[1] - k[0] + 1), what, (ka[k]["ints"] if k in ka else ""), (kb[k]["ints"] if k in kb else "")])
print("Islander islands on changed contigs:")
for k, v in sorted(cat.items(), key=lambda kv: -kv[1]):
    print("  %5d  %s" % (v, k))
with open(prefix + ".islander_islands.tsv", "w") as fh:
    fh.write("gid\tcontig\tstart\tend\tlength_bp\tchange\tdelivered_intList\tnew_intList\n")
    for x in isl_rows:
        fh.write("\t".join(x) + "\n")

# ---- resolve3 level (new resolve3.pl with the run's islander.gff vs with the new one)
r3 = []; rcat = collections.Counter(); fcat = collections.Counter(); fgen = set()
for r in changed:
    d = os.path.join(cmpdir, "diff", r["gid"])
    a, b = load(os.path.join(d, "resolve3.base.gff")), load(os.path.join(d, "resolve3.new.gff"))
    if not (os.path.isfile(os.path.join(d, "resolve3.base.gff")) and os.path.isfile(os.path.join(d, "resolve3.new.gff"))):
        rcat["genome without a resolve3 comparison"] += 1
        continue
    ka = {x["coord"]: x for x in a}; kb = {x["coord"]: x for x in b}
    for c in sorted(set(ka) | set(kb)):
        if c in ka and c in kb:
            if ka[c]["line"] == kb[c]["line"]:
                continue
            what = "same coordinates, other columns or attributes" + (" (source %s -> %s)" % (ka[c]["source"], kb[c]["source"]) if ka[c]["source"] != kb[c]["source"] else "")
        elif c in ka:
            what = "base only (%s)" % ka[c]["source"]
        else:
            what = "new only (%s)" % kb[c]["source"]
        rcat[what] += 1
        f = final.get((r["gid"], c)) if c in ka else None
        if f:
            fcat[what + " | " + f["mge_category"]] += 1; fgen.add(r["gid"])
        x = ka.get(c) or kb[c]
        r3.append([r["gid"], what, x["source"], x["id"], c, f["island_uid"] if f else "", f["mge_category"] if f else "", f["mge_class"] if f else ""])
print("resolve3 islands that differ (new resolve3.pl, run's islander.gff vs new islander.gff):")
for k, v in sorted(rcat.items(), key=lambda kv: -kv[1]):
    print("  %5d  %s" % (v, k))
print("of these, final islands of the run (island_calls.tsv), by change and MGE category: genomes", len(fgen))
for k, v in sorted(fcat.items(), key=lambda kv: -kv[1]):
    print("  %5d  %s" % (v, k))
with open(prefix + ".resolve3_islands.tsv", "w") as fh:
    fh.write("gid\tchange\tsource\tid\tcoord\tfinal_island_uid\tmge_category\tmge_class\n")
    for x in r3:
        fh.write("\t".join(x) + "\n")
with open(prefix + ".genomes.tsv", "w") as fh:
    cols = list(G[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in sorted(changed, key=lambda r: r["gid"]):
        fh.write("\t".join(r[c] for c in cols) + "\n")
