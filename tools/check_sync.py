#!/usr/bin/env python3
"""Gate oracle H2: the morty working copy is at the final local commit with a clean tree.

    python tools/check_sync.py [--record .unlazy/fixes/evidence/morty_sync.tsv]
                               [--path /ebio/abt3_scratch/jmarsh/software/meth_islands_fixed]

The record is written on morty by tools/morty_sync_record.sh and harvested into the local repo. It is kept out
of git (.unlazy/ is ignored) because committing it would move HEAD past the state it describes.
Checks: the record parses and names the expected working copy; its HEAD equals the local `git rev-parse HEAD`;
`git status --porcelain` there was empty and exited 0 (no modified, staged or untracked non-ignored files);
the record is not older than the local HEAD commit (a record made before the final commit is stale).
Prints SYNC_OK and exits 0 only when all checks pass. Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import datetime as dt
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_RECORD = os.path.join(".unlazy", "fixes", "evidence", "morty_sync.tsv")
DEFAULT_PATH = "/ebio/abt3_scratch/jmarsh/software/meth_islands_fixed"
KEYS = ["path", "head", "branch", "status_rc", "porcelain_count", "diff_count", "porcelain_head", "git_version",
        "host", "recorded_at"]


def git(*a):
    return subprocess.run(["git", *a], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()


def parse(path):
    rec, errs = {}, []
    with open(path) as fh:
        lines = fh.read().splitlines()
    if not lines or lines[0] != "key\tvalue":
        errs.append("record header is not 'key<TAB>value'")
    for ln in lines[1:]:
        k, _, v = ln.partition("\t")
        if k in rec:
            errs.append(f"duplicated key {k}")
        rec[k] = v
    miss = [k for k in KEYS if k not in rec]
    if miss:
        errs.append(f"record lacks keys {miss}")
    return rec, errs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--record", default=DEFAULT_RECORD)
    ap.add_argument("--path", default=DEFAULT_PATH)
    a = ap.parse_args()
    rp = a.record if os.path.isabs(a.record) else os.path.join(REPO, a.record)
    if not os.path.exists(rp):
        print(f"FAIL: no sync record at {a.record} (run tools/morty_sync_record.sh on morty and harvest it)")
        sys.exit(1)
    rec, errs = parse(rp)
    head = git("rev-parse", "HEAD")
    if rec.get("path") != a.path:
        errs.append(f"record describes {rec.get('path')!r}, expected {a.path!r}")
    if rec.get("head") != head:
        errs.append(f"morty HEAD {rec.get('head', '')[:12]} != local HEAD {head[:12]}")
    if rec.get("status_rc") != "0":
        errs.append(f"git status on morty exited {rec.get('status_rc')}")
    if rec.get("porcelain_count") != "0" or rec.get("diff_count") != "0":
        errs.append(f"morty tree not clean: porcelain {rec.get('porcelain_count')}, diff {rec.get('diff_count')}: "
                    f"{rec.get('porcelain_head', '')[:300]}")
    try:
        t_rec = dt.datetime.strptime(rec.get("recorded_at", ""), "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc)
        t_head = dt.datetime.fromtimestamp(int(git("log", "-1", "--format=%ct", "HEAD")), tz=dt.timezone.utc)
        if t_rec < t_head:
            errs.append(f"record ({t_rec:%Y-%m-%dT%H:%M:%SZ}) predates the local HEAD commit ({t_head:%Y-%m-%dT%H:%M:%SZ})")
    except ValueError as e:
        errs.append(f"bad recorded_at: {e}")
    if errs:
        for e in errs:
            print("FAIL:", e)
        sys.exit(1)
    print(f"morty {rec['path']} at {head[:12]} ({rec.get('branch')}), clean, recorded {rec['recorded_at']}")
    print("SYNC_OK")


if __name__ == "__main__":
    main()
