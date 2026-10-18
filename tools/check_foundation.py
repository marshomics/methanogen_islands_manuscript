#!/usr/bin/env python3
"""Gate oracle for the Foundation leaf.

    python tools/check_foundation.py [--check all|owners|fixtures|library|contract]

owners    tools/finding_owners.tsv lists exactly the 162 finding ids of audit/findings.json, one owner each,
          and every finding's file belongs to its owner per tools/check_leaf.py's ownership map
fixtures  tests/fixtures/MANIFEST.sha256 matches the fixture files (none added, removed or changed)
library   tests/common passes (bin/mi_common checked against R reference values)
contract  CONTRACT.md is revision 1 and names every leaf in its ownership table
Prints FOUNDATION_<CHECK>_OK and exits 0 only when the requested checks pass.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_leaf  # noqa: E402


def check_owners():
    errs = []
    with open(os.path.join(REPO, "audit", "findings.json")) as fh:
        F = {f["id"]: f for f in json.load(fh)["findings"]}
    with open(os.path.join(REPO, "tools", "finding_owners.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["id"] for r in rows]
    if len(F) != 162:
        errs.append(f"audit/findings.json has {len(F)} findings, expected 162")
    if sorted(ids) != sorted(F):
        errs.append(f"owner table ids differ from audit ids: missing {sorted(set(F) - set(ids))[:5]}, "
                    f"extra {sorted(set(ids) - set(F))[:5]}")
    if len(ids) != len(set(ids)):
        errs.append("owner table has duplicated ids")
    for r in rows:
        if r["owner"] not in check_leaf.OWNS:
            errs.append(f"{r['id']}: unknown owner {r['owner']!r}")
        elif not check_leaf.owned(F[r["id"]]["script"], r["owner"]):
            errs.append(f"{r['id']}: file {F[r['id']]['script']} is not owned by {r['owner']}")
    return errs


def check_fixtures():
    errs = []
    man = os.path.join(REPO, "tests", "fixtures", "MANIFEST.sha256")
    want = {}
    for line in open(man):
        h, p = line.rstrip("\n").split(None, 1)
        want[p.strip()] = h
    have = {}
    for root, _, files in os.walk(os.path.join(REPO, "tests", "fixtures")):
        for f in files:
            if f == "MANIFEST.sha256" or "__pycache__" in root:
                continue
            p = os.path.relpath(os.path.join(root, f), REPO)
            with open(os.path.join(REPO, p), "rb") as fh:
                have[p] = hashlib.sha256(fh.read()).hexdigest()
    for p in sorted(set(want) | set(have)):
        if p not in have:
            errs.append(f"fixture removed: {p}")
        elif p not in want:
            errs.append(f"fixture added without manifest entry: {p}")
        elif want[p] != have[p]:
            errs.append(f"fixture changed: {p}")
    return errs


def check_library():
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests/common"],
                       cwd=REPO, capture_output=True, text=True)
    tail = (p.stdout + p.stderr).strip().splitlines()[-12:]
    if p.returncode != 0:
        return ["tests/common failed:\n" + "\n".join(tail)]
    print("tests/common:", tail[-1] if tail else "ok")
    return []


def check_contract():
    s = open(os.path.join(REPO, "CONTRACT.md")).read()
    errs = []
    if "(revision 1)" not in s.splitlines()[0]:
        errs.append("CONTRACT.md is not revision 1")
    for leaf in ("Calling", "Aggregation", "MGE classifier", "Defense cargo", "Comparative stats", "Extra analyses"):
        if f"| {leaf} |" not in s:
            errs.append(f"CONTRACT.md ownership table lacks {leaf}")
    return errs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", default="all", choices=["all", "owners", "fixtures", "library", "contract"])
    a = ap.parse_args()
    fns = {"owners": check_owners, "fixtures": check_fixtures, "library": check_library, "contract": check_contract}
    errs = []
    for k in (fns if a.check == "all" else [a.check]):
        errs += fns[k]()
    if errs:
        print(f"FOUNDATION_{a.check.upper()}: {len(errs)} problem(s)")
        for e in errs:
            print(" -", e)
        sys.exit(1)
    print(f"FOUNDATION_{a.check.upper()}_OK")


if __name__ == "__main__":
    main()
