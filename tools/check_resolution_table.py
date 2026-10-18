#!/usr/bin/env python3
"""Gate oracle H1: resolutions/RESOLUTIONS.md lists all 162 findings with status, change, test and commit, and is
exactly what tools/make_resolution_table.py generates from resolutions/*.json and the git history.

    python tools/check_resolution_table.py

Checks
  - every audit finding has exactly one record across the six leaf files, and no record names an unknown id;
    every record is the one its owner leaf should have written (tools/finding_owners.tsv)
  - statuses are valid; 'superseded' points at a fixed / fixed_guard record
  - every fixed / fixed_guard record has at least one test and at least one FIX(<ID>) commit reachable from HEAD
  - must-fix findings that are not fixed / fixed_guard / superseded are listed (reported, not hidden)
  - the file equals the generator's output byte for byte (regenerate with tools/make_resolution_table.py)
Prints RESOLUTION_TABLE_OK and exits 0 only when all checks pass.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_resolution_table as M  # noqa: E402

VALID = {"fixed", "fixed_guard", "documented", "not_reproduced", "superseded"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expect", type=int, default=162, help="number of audit findings expected")
    a = ap.parse_args()
    text, findings, recs, probs = M.build()
    owners = M.load_owners()
    commits = M.fix_commits()
    errs = list(probs)
    if len(findings) != a.expect:
        errs.append(f"audit/findings.json has {len(findings)} findings, expected {a.expect}")
    missing = sorted(set(findings) - set(recs))
    extra = sorted(set(recs) - set(findings))
    if missing:
        errs.append(f"{len(missing)} finding(s) without a record: {missing[:10]}")
    if extra:
        errs.append(f"records for unknown ids: {extra[:10]}")
    for fid, r in sorted(recs.items()):
        if fid not in findings:
            continue
        if r["_leaf"] != owners.get(fid):
            errs.append(f"{fid}: record in resolutions/{r['_leaf']}.json but owner is {owners.get(fid)}")
        st = r.get("status")
        if st not in VALID:
            errs.append(f"{fid}: invalid status {st!r}")
            continue
        if st in ("fixed", "fixed_guard"):
            if not r.get("tests"):
                errs.append(f"{fid}: {st} without tests")
            if not commits.get(fid):
                errs.append(f"{fid}: {st} but no FIX({fid}) commit reachable from HEAD")
        if st == "superseded":
            by = recs.get(r.get("by"), {})
            if by.get("status") not in ("fixed", "fixed_guard"):
                errs.append(f"{fid}: superseded by {r.get('by')!r}, which is not fixed")
    soft = [f"{fid} ({recs[fid].get('status')})" for fid, f in sorted(findings.items())
            if f["severity"] == "must-fix" and fid in recs
            and recs[fid].get("status") not in ("fixed", "fixed_guard", "superseded")]
    path = os.path.join(M.REPO, M.OUT)
    if not os.path.exists(path):
        errs.append(f"{M.OUT} does not exist (run tools/make_resolution_table.py)")
    elif open(path).read() != text:
        errs.append(f"{M.OUT} differs from the generator output (stale or hand-edited; regenerate it)")
    st_counts = {}
    for r in recs.values():
        st_counts[r.get("status")] = st_counts.get(r.get("status"), 0) + 1
    print("records by status:", dict(sorted(st_counts.items(), key=lambda kv: str(kv[0]))))
    if soft:
        print(f"must-fix findings not fixed in code ({len(soft)}): {', '.join(soft)}")
    if errs:
        for e in errs:
            print("FAIL:", e)
        sys.exit(1)
    print("RESOLUTION_TABLE_OK")


if __name__ == "__main__":
    main()
