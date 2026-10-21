#!/usr/bin/env python3
"""Compare a reproduction of the archaeal replication screen calibration with the calibration of record.

usage: calibration_reproduction.py --record-out DIR --record-work DIR --repro-out DIR --repro-work DIR --out TSV

Both runs are `tools/archrep_calibrate.py run` on the same inputs (the reproduction at a later commit whose pinned
calibration code differs, e.g. by a fix outside the code the calibration executes). Compared:
  table  every evidence table the runs wrote (archrep_calibration_*.tsv except the manifest): sha256 of the bytes;
  raw    the search records and their metadata in the work directories: records.jsonl.gz and pairs.jsonl.gz (sha256
         of the decompressed content; gzip headers carry a time stamp), meta.json (bytes), host_genes/ (one digest
         over the sorted file names and contents: the prodigal gene calls of the plasmid hosts).
The manifests are compared by tools/check_tiers.py --part calibration from the committed copies (inputs, constants,
counts and selections must agree; run stamps and the digests of code that changed may differ).
Writes rows kind, file, sha256_record, sha256_reproduction, status (identical | differs | only_record |
only_reproduction); exit 0 when every row is identical, 1 otherwise."""
import argparse
import gzip
import hashlib
import os
import sys

import pandas as pd

RAW = ["records.jsonl.gz", "pairs.jsonl.gz", "meta.json"]


def digest(path):
    h = hashlib.sha256()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def dir_digest(d):
    """One sha256 over the sorted (name, content digest) pairs of a directory's files; None if it is missing."""
    if not os.path.isdir(d):
        return None
    h = hashlib.sha256()
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        if os.path.isfile(p):
            h.update(f.encode() + b"\t" + digest(p).encode() + b"\n")
    return h.hexdigest()


def compare(record_out, record_work, repro_out, repro_work):
    def tables(d):
        return {f for f in os.listdir(d) if f.startswith("archrep_calibration_") and f.endswith(".tsv")
                and f != "archrep_calibration_manifest.tsv"} if os.path.isdir(d) else set()
    items = [("table", f, os.path.join(record_out, f), os.path.join(repro_out, f))
             for f in sorted(tables(record_out) | tables(repro_out))]
    items += [("raw", f, os.path.join(record_work, f), os.path.join(repro_work, f)) for f in RAW]
    rows = []
    for kind, name, a, b in items:
        ha = digest(a) if os.path.isfile(a) else None
        hb = digest(b) if os.path.isfile(b) else None
        rows.append((kind, name, ha, hb))
    rows.append(("raw", "host_genes/", dir_digest(os.path.join(record_work, "host_genes")),
                 dir_digest(os.path.join(repro_work, "host_genes"))))
    out = []
    for kind, name, ha, hb in rows:
        status = ("identical" if ha == hb else "differs") if ha and hb else ("only_record" if ha else
                                                                            "only_reproduction" if hb else "missing")
        out.append({"kind": kind, "file": name, "sha256_record": ha or "", "sha256_reproduction": hb or "",
                    "status": status})
    return pd.DataFrame(out, columns=["kind", "file", "sha256_record", "sha256_reproduction", "status"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for o in ("--record-out", "--record-work", "--repro-out", "--repro-work", "--out"):
        ap.add_argument(o, required=True)
    a = ap.parse_args(argv)
    df = compare(a.record_out, a.record_work, a.repro_out, a.repro_work)
    df.to_csv(a.out, sep="\t", index=False)
    bad = df[df["status"] != "identical"]
    print("%d of %d compared files identical%s" % (len(df) - len(bad), len(df),
                                                   "; not: " + ", ".join(bad["file"]) if len(bad) else ""))
    return 0 if bad.empty else 1


if __name__ == "__main__":
    sys.exit(main())
