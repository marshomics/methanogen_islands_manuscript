#!/usr/bin/env python3
"""dedup_island_ids.py RESOLVE3_GFF TIGER_CALLS_GFF   (meth_islands patch 16; run by bin/run_one_genome.sh)

resolve3.pl rebuilds every island ID from TIGER's short name, so two non-overlapping TIGER calls that TIGER named
N.20.T and N.20.T.2 (for example a single-contig and a cross-contig island at the same target gene) both leave
resolve3.pl as N.20.T. typing.pl then gives the two islands one Isles/ name (gff2fa.pl writes only the first
sequence of a cross-contig name), renames the second N.20.T.2, finds no phage/ICE result for it and stops the
genome (patch 10). Found in the GTDB r232 archaea run at 979de01: GCA_003151535.1.

Only when an ID occurs more than once in RESOLVE3_GFF, every occurrence but one gets a unique ID. The occurrence
whose TIGER call (same coord attribute) carries the ID itself keeps it, else the first one. Each other occurrence
takes the ID of its TIGER call when exactly one TIGER call has its coord and that ID is not yet used in
RESOLVE3_GFF, else ID.K with the smallest K >= 2 that neither file uses. Only the ID attribute changes; the
original file is kept as resolve3.raw.gff beside it (unless an earlier step already kept it) and every rename is
listed in resolve3_renamed.tsv. A file
without duplicated IDs is not touched and no other file is written.

Exit status: 0 done (renamed or nothing to do); 1 unreadable or malformed input; 2 usage error."""
import os
import re
import shutil
import sys
from collections import Counter, defaultdict

ID_RE = re.compile(r"(^|;)ID=([^;]*)")
COORD_RE = re.compile(r"(^|;)coord=([^;]*)")


def read_rows(path):
    """[(line, fields)] for every line; fields is None for lines that are not 9-column features."""
    with open(path, newline="") as fh:
        lines = fh.read().splitlines(keepends=True)
    out = []
    for line in lines:
        f = line.rstrip("\r\n").split("\t")
        out.append((line, f if len(f) >= 9 and not line.startswith("#") else None))
    return out


def attr(fields, rx):
    m = rx.search(fields[8])
    return m.group(2) if m else None


def plan_renames(rows, tiger_rows):
    """[(row_index, old_id, new_id, coord, how)] for the rows of `rows` whose ID must change."""
    ids = [(i, attr(f, ID_RE)) for i, (_, f) in enumerate(rows) if f is not None]
    if any(not v for _, v in ids):
        raise ValueError("a feature row has no ID")
    dup = {v for v, n in Counter(v for _, v in ids).items() if n > 1}
    if not dup:
        return []
    by_coord = defaultdict(list)
    tiger_ids = set()
    for _, f in tiger_rows:
        if f is None:
            continue
        c, v = attr(f, COORD_RE), attr(f, ID_RE)
        if v:
            tiger_ids.add(v)
            if c:
                by_coord[c].append(v)
    taken = {v for _, v in ids}
    renames = []
    for old in sorted(dup, key=lambda v: min(i for i, w in ids if w == v)):
        group = [i for i, v in ids if v == old]
        tig = {}
        for i in group:
            c = attr(rows[i][1], COORD_RE)
            cands = by_coord.get(c, []) if c else []
            tig[i] = cands[0] if len(cands) == 1 else None
        keeper = next((i for i in group if tig[i] == old), group[0])
        for i in group:
            if i == keeper:
                continue
            new, how = tig[i], "tiger_id"
            if not new or new == old or new in taken:
                k = 2
                while "%s.%d" % (old, k) in taken or "%s.%d" % (old, k) in tiger_ids:
                    k += 1
                new, how = "%s.%d" % (old, k), "suffix"
            taken.add(new)
            renames.append((i, old, new, attr(rows[i][1], COORD_RE) or "", how))
    return renames


def main(argv):
    if len(argv) != 3:
        sys.stderr.write(__doc__)
        return 2
    res, tig = argv[1], argv[2]
    try:
        rows = read_rows(res)
        tiger_rows = read_rows(tig) if os.path.exists(tig) else []
        renames = plan_renames(rows, tiger_rows)
    except (OSError, ValueError) as e:
        sys.stderr.write("dedup_island_ids.py: %s: %s\n" % (res, e))
        return 1
    n = sum(1 for _, f in rows if f is not None)
    if not renames:
        print("dedup_island_ids: %d island IDs, none duplicated; %s unchanged" % (n, os.path.basename(res)))
        return 0
    d = os.path.dirname(os.path.abspath(res))
    raw, tsv = os.path.join(d, "resolve3.raw.gff"), os.path.join(d, "resolve3_renamed.tsv")
    if not os.path.exists(raw):   # an earlier pre-typing step (patch 17) may have kept it already
        shutil.copyfile(res, raw)
    new_of = {i: new for i, _, new, _, _ in renames}
    out = []
    for i, (line, f) in enumerate(rows):
        if i in new_of:
            eol = line[len(line.rstrip("\r\n")):]
            f = list(f)
            f[8] = ID_RE.sub(lambda m: m.group(1) + "ID=" + new_of[i], f[8], count=1)
            line = "\t".join(f) + eol
        out.append(line)
    tmp = res + ".tmp"
    with open(tmp, "w", newline="") as fh:
        fh.write("".join(out))
    os.replace(tmp, res)
    with open(tsv, "w") as fh:
        fh.write("row\told_id\tnew_id\tcoord\thow\n")
        for i, old, new, coord, how in renames:
            fh.write("%d\t%s\t%s\t%s\t%s\n" % (i + 1, old, new, coord, how))
    print("dedup_island_ids: %d of %d island IDs renamed (%s); original kept as resolve3.raw.gff, renames in "
          "resolve3_renamed.tsv" % (len(renames), n, ", ".join("%s -> %s" % (o, w) for _, o, w, _, _ in renames)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
