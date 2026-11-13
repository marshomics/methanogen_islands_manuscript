#!/usr/bin/env python3
"""Cut a resolve3.pl test fixture out of a finished per-genome directory.

    make_resolve3_fixture.py PER_GENOME_DIR FIXTURE_DIR CALL_INDEX [CALL_INDEX ...]

Keeps the chosen rows (0-based) of genome.island.merge.gff and, of every other file resolve3.pl reads, only the
records of the contigs those calls lie on: genome.fa, genome.gff, genome.stats (plus its whole-genome 'all' row, so
the composition background is the real genome's), trna/ttm.gff and islander/islander.gff. Coordinates are not
changed. The fixtures under tests/calling/fixtures/resolve3_* were made with this script from the GTDB r232 archaea
run (pipeline commit 979de01); their README.txt files give the source genome and the call rows.
"""
import os, re, sys

src, dst, picks = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3:]]
calls = [l for l in open(os.path.join(src, "genome.island.merge.gff")) if l.count("\t") >= 8]
keep = [calls[i] for i in picks]
contigs = set()
for l in keep:
    f = l.rstrip("\n").split("\t")
    contigs.add(f[0])
    m = re.search(r"(?:^|;)coord=([^;]*)", f[8])
    contigs.update(re.findall(r"([^/+]+)/", m.group(1)) if m else [])
os.makedirs(os.path.join(dst, "trna"), exist_ok=True)
os.makedirs(os.path.join(dst, "islander"), exist_ok=True)
with open(os.path.join(dst, "genome.island.merge.gff"), "w") as fh:
    fh.writelines(keep)
for name, also in (("genome.gff", ()), ("genome.stats", ("all",)), ("trna/ttm.gff", ()), ("islander/islander.gff", ())):
    with open(os.path.join(dst, name), "w") as fh:
        for l in open(os.path.join(src, name)):
            if l.startswith("#") or l.split("\t")[0] in contigs or l.split("\t")[0] in also:
                fh.write(l)
with open(os.path.join(dst, "genome.fa"), "w") as fh:
    on = False
    for l in open(os.path.join(src, "genome.fa")):
        if l.startswith(">"):
            on = l[1:].split()[0] in contigs
        if on:
            fh.write(l)
print("fixture %s: %d calls, contigs %s" % (dst, len(keep), " ".join(sorted(contigs))))
