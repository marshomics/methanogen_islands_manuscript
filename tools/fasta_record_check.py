#!/usr/bin/env python3
"""Evidence for tests/integration/followup_effects.py's 'fasta_digests' transform: the island FASTA of two runs, as
records (header, sequence), with and without regard to order.

    fasta_record_check.py --old RUNDIR --new RUNDIR --label RUN [--old RUNDIR --new RUNDIR --label RUN ...] > TSV

For results/island_sequences.fna, and for the MGE screen's renamed copy (results/mge/island_seqs.renamed.fna, headers
mapped back to island_uid through each run's results/mge/island_seq_map.tsv): sha256 of each file, the number of
records, whether the record lists are equal in order and as sets, and the records only in one run. Standard library
only (runs with the cluster environment's python3).
"""
import argparse
import csv
import hashlib
import os
import sys


def records(path):
    out, h, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if h is not None:
                    out.append((h, "".join(seq)))
                h, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if h is not None:
        out.append((h, "".join(seq)))
    return out


def id_map(rundir):
    p = os.path.join(rundir, "results", "mge", "island_seq_map.tsv")
    if not os.path.isfile(p):
        return {}
    with open(p) as fh:
        return {r["new_id"]: r["island_uid"] for r in csv.DictReader(fh, delimiter="\t")}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--old", action="append", required=True)
    ap.add_argument("--new", action="append", required=True)
    ap.add_argument("--label", action="append", required=True)
    a = ap.parse_args()
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "file", "old_sha256", "new_sha256", "records_old", "records_new", "same_order", "same_set",
                "only_old", "only_new"])
    for od, nd, label in zip(a.old, a.new, a.label):
        for rel, mapped in (("results/island_sequences.fna", False), ("results/mge/island_seqs.renamed.fna", True)):
            po, pn = os.path.join(od, rel), os.path.join(nd, rel)
            if not (os.path.isfile(po) and os.path.isfile(pn)):
                w.writerow([label, rel, "MISSING" if not os.path.isfile(po) else sha(po),
                            "MISSING" if not os.path.isfile(pn) else sha(pn), "", "", "", "", "", ""])
                continue
            ro, rn = records(po), records(pn)
            if mapped:
                mo, mn = id_map(od), id_map(nd)
                ro = [(mo.get(h, h), s) for h, s in ro]
                rn = [(mn.get(h, h), s) for h, s in rn]
            so, sn = set(ro), set(rn)
            w.writerow([label, rel, sha(po), sha(pn), len(ro), len(rn), "yes" if ro == rn else "no",
                        "yes" if so == sn else "no", ",".join(sorted(h for h, _ in so - sn)),
                        ",".join(sorted(h for h, _ in sn - so))])


if __name__ == "__main__":
    sys.exit(main())
