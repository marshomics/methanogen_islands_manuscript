#!/usr/bin/env python3
"""drop_unplaced_islands.py RESOLVE3_GFF   (meth_islands patch 17; run by bin/run_one_genome.sh before dedup_island_ids.py)

resolve3.pl can write an island row without a sequence name (empty first column, coord=/R-L), for example an
'Inferred' island cut from a tandem array (GTDB r232 archaea run at 979de01: GCA_030607735.1, N.2.? of 1,750 bp).
gff2fa.pl cannot extract its sequence (collectSeq.pl -e ''), so typing.pl finds no phage/ICE result for it and stops
the genome (patch 10), which also loses the genome's other islands.

Only when such rows exist, they are removed from RESOLVE3_GFF before typing. The original file is kept as
resolve3.raw.gff beside it (unless an earlier step already kept it) and every removed row is listed in
resolve3_dropped.tsv. A file without such rows is not touched and no other file is written.

Exit status: 0 done (rows removed or nothing to do); 1 unreadable input; 2 usage error."""
import os
import re
import shutil
import sys

ID_RE = re.compile(r"(^|;)ID=([^;]*)")
COORD_RE = re.compile(r"(^|;)coord=([^;]*)")


def main(argv):
    if len(argv) != 2:
        sys.stderr.write(__doc__)
        return 2
    res = argv[1]
    try:
        with open(res, newline="") as fh:
            lines = fh.read().splitlines(keepends=True)
    except OSError as e:
        sys.stderr.write("drop_unplaced_islands.py: %s: %s\n" % (res, e))
        return 1
    keep, dropped = [], []
    for n, line in enumerate(lines, start=1):
        f = line.rstrip("\r\n").split("\t")
        if len(f) >= 9 and not line.startswith("#") and f[0].strip() == "":
            m, c = ID_RE.search(f[8]), COORD_RE.search(f[8])
            dropped.append((n, m.group(2) if m else "", f[1], f[3], f[4], c.group(2) if c else ""))
        else:
            keep.append(line)
    n_rows = sum(1 for l in lines if len(l.rstrip("\r\n").split("\t")) >= 9 and not l.startswith("#"))
    if not dropped:
        print("drop_unplaced_islands: %d island rows, all placed on a sequence; %s unchanged" % (n_rows, os.path.basename(res)))
        return 0
    d = os.path.dirname(os.path.abspath(res))
    raw, tsv = os.path.join(d, "resolve3.raw.gff"), os.path.join(d, "resolve3_dropped.tsv")
    if not os.path.exists(raw):
        shutil.copyfile(res, raw)
    tmp = res + ".tmp"
    with open(tmp, "w", newline="") as fh:
        fh.write("".join(keep))
    os.replace(tmp, res)
    with open(tsv, "w") as fh:
        fh.write("row\tid\tsource\tstart\tend\tcoord\treason\n")
        for n, iid, src, s, e, coord in dropped:
            fh.write("%d\t%s\t%s\t%s\t%s\t%s\tno sequence name\n" % (n, iid, src, s, e, coord))
    print("drop_unplaced_islands: %d of %d island rows had no sequence name and were removed before typing (%s); original "
          "kept as resolve3.raw.gff, rows in resolve3_dropped.tsv" % (len(dropped), n_rows, ", ".join(x[1] for x in dropped)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
