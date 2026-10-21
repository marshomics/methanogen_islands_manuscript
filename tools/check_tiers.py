#!/usr/bin/env python3
"""Gate oracle of the tiered MGE classification (scope `tiers`; ledgers .unlazy/tiers/).

    python tools/check_tiers.py --part bundle        TIERS_BUNDLE_OK       (leaf-T1:A1)
    python tools/check_tiers.py --part calibration   TIERS_CALIBRATION_OK  (leaf-T1:A3)
    python tools/check_tiers.py --part columns       TIERS_COLUMNS_OK      (leaf-T2:C2)
    python tools/check_tiers.py --part legacy        TIERS_LEGACY_OK       (leaf-T2:C3)
    python tools/check_tiers.py --part criteria      TIERS_CRITERIA_OK     (leaf-T2:C4)
    python tools/check_tiers.py --part decoys        TIERS_DECOYS_OK       (leaf-T4:V1)
    python tools/check_tiers.py --part positives     TIERS_POSITIVES_OK    (leaf-T4:V2)
    python tools/check_tiers.py --part runs          TIERS_RUNS_OK         (node-T5:N4)
    python tools/check_tiers.py --part docs          TIERS_DOCS_OK         (node-T5:N9)
    python tools/check_tiers.py --part effects       TIERS_EFFECTS_OK      (node-T5:N10)

bundle: refs/archaeal_replication/refs.faa is the attached reference file (sha256 below, measured on 2026-10-21 from
artifact 63613746), every record parses with a unique id and its declared length, families.tsv has one row per
protein with a cluster C01-C16, the family label of its header and a known protein type and class, and
provenance.tsv's counts and checksums equal the files. Prints the token and exits 0 only when every check passes.
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import csv
import hashlib
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REFS = os.path.join(REPO, "refs", "archaeal_replication")
ATTACHMENT_SHA256 = "86879935eb58b9f2f9225dc9c97dd96e09513b39e52b8c66e5e8a40acf1271de"
FAMILY_COLUMNS = ["protein_id", "source", "cluster", "family", "protein_type", "length_aa", "origin", "arcog",
                  "prior_class"]
PROTEIN_TYPES = {"rolling-circle Rep (HUH endonuclease)", "Rep", "RepH", "SF1 helicase", "primase-polymerase",
                 "MCM helicase", "Orc1/Cdc6"}
CLASSES = {"plasmid_specific", "paralog_prone"}
AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZUO*]+$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(path):
    recs, cur = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = [line[1:], []]
                recs.append(cur)
            elif cur is not None:
                cur[1].append(line.strip())
    return [(h, "".join(s)) for h, s in recs]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def part_bundle():
    errs = []
    faa, fam, prov = (os.path.join(REFS, f) for f in ("refs.faa", "families.tsv", "provenance.tsv"))
    for p in (faa, fam, prov):
        if not os.path.isfile(p):
            return [f"missing {os.path.relpath(p, REPO)}"]
    got = sha256(faa)
    if got != ATTACHMENT_SHA256:
        errs.append(f"refs.faa sha256 {got[:12]} != attachment {ATTACHMENT_SHA256[:12]}")
    recs = read_fasta(faa)
    ids = [h.split()[0] for h, _ in recs]
    if len(set(ids)) != len(ids):
        errs.append("duplicate protein ids in refs.faa")
    label = {}
    for h, s in recs:
        pid = h.split()[0]
        if not s or not AA.match(s):
            errs.append(f"{pid}: empty or non-amino-acid sequence")
        m = re.search(r"\baa=(\d+)\b", h)
        if not m or int(m.group(1)) != len(s):
            errs.append(f"{pid}: declared length {m.group(1) if m else 'absent'} != {len(s)}")
        lm = re.search(r"cluster=(C\d+) \(([^)]*)\)", h)
        dm = re.search(r"\((C\d+), 80% id\)", h)
        label[pid] = (lm.group(1), lm.group(2)) if lm else ((dm.group(1), "pFZ1-type Orc1/Cdc6") if dm else (None, None))
    rows = read_tsv(fam)
    if rows and list(rows[0].keys()) != FAMILY_COLUMNS:
        errs.append(f"families.tsv columns {list(rows[0].keys())} != {FAMILY_COLUMNS}")
    fam_ids = [r["protein_id"] for r in rows]
    if sorted(fam_ids) != sorted(ids):
        errs.append(f"families.tsv ids differ from refs.faa: {len(set(ids) - set(fam_ids))} missing, "
                    f"{len(set(fam_ids) - set(ids))} extra, {len(fam_ids) - len(set(fam_ids))} duplicated")
    lengths = {h.split()[0]: len(s) for h, s in recs}
    for r in rows:
        pid = r["protein_id"]
        cl, lab = label.get(pid, (None, None))
        if not re.fullmatch(r"C(0[1-9]|1[0-6])", r["cluster"] or ""):
            errs.append(f"{pid}: cluster {r['cluster']!r} not in C01-C16")
        if (r["cluster"], r["family"]) != (cl, lab):
            errs.append(f"{pid}: family {r['cluster']}/{r['family']!r} != header {cl}/{lab!r}")
        if r["protein_type"] not in PROTEIN_TYPES:
            errs.append(f"{pid}: protein_type {r['protein_type']!r}")
        if r["prior_class"] not in CLASSES:
            errs.append(f"{pid}: prior_class {r['prior_class']!r}")
        if str(lengths.get(pid)) != r["length_aa"]:
            errs.append(f"{pid}: length_aa {r['length_aa']} != {lengths.get(pid)}")
    kv = {r["key"]: r["value"] for r in read_tsv(prov)}
    want = {"refs_faa_sha256": got, "families_tsv_sha256": sha256(fam), "n_proteins": str(len(recs)),
            "n_literature": str(sum(r["source"] == "literature" for r in rows)),
            "n_database": str(sum(r["source"] == "database" for r in rows)),
            "n_clusters": str(len({r["cluster"] for r in rows})), "refs_faa_bytes": str(os.path.getsize(faa))}
    for k, v in want.items():
        if kv.get(k) != v:
            errs.append(f"provenance.tsv {k}={kv.get(k)!r} != measured {v!r}")
    for k in ("source", "artifact_version"):
        if not kv.get(k):
            errs.append(f"provenance.tsv lacks {k}")
    if not errs:
        print(f"{len(recs)} proteins, {want['n_clusters']} clusters, {want['n_literature']} literature + "
              f"{want['n_database']} database; families and provenance consistent")
    return errs


PARTS = {"bundle": (part_bundle, "TIERS_BUNDLE_OK")}
ALL_PARTS = ["bundle", "calibration", "columns", "legacy", "criteria", "decoys", "positives", "runs", "docs", "effects"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", required=True, choices=ALL_PARTS)
    a = ap.parse_args()
    if a.part not in PARTS:
        print(f"TIERS: part {a.part} not implemented yet")
        return 1
    fn, token = PARTS[a.part]
    errs = fn()
    if errs:
        print(f"TIERS_{a.part.upper()}: {len(errs)} problem(s)")
        for e in errs[:40]:
            print(" - " + e)
        return 1
    print(token)
    return 0


if __name__ == "__main__":
    sys.exit(main())
