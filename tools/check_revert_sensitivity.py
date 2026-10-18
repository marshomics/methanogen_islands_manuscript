#!/usr/bin/env python3
"""Gate oracle N7: every test that certifies a must-fix finding fails when that finding's fix is reverted.

    python tools/check_revert_sensitivity.py [--base 7e09a8fce30f...] [--all] [--ids ID,...] [--jobs N]

For each record with status fixed / fixed_guard (must-fix findings; every finding with --all):
  1. extract HEAD into a temporary tree (git archive) and run the record's tests there: they must pass;
  2. restore the record's code files (its 'files', minus tests/, docs/, resolutions/) to their --base version
     (delete files that did not exist at --base) and run the same tests again: at least one must fail.
Tests marked 'morty' are deselected off morty; a record whose tests are all morty-only is reported as
'morty-only' (covered by tools/check_calling_evidence.py and the baseline scenario runs, not here).
Prints REVERT_SENSITIVITY_OK and exits 0 only when every assessable record behaves as above.
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import concurrent.futures as cf
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = "7e09a8fce30f3c93fe83c0a128ad20897509ed32"
LEAVES = ["calling", "aggregation", "mge", "defense", "stats", "extra"]
NOT_CODE = ("tests/", "docs/", "resolutions/", "audit/")


def git(*a, binary=False):
    p = subprocess.run(["git", *a], cwd=REPO, capture_output=True, check=True)
    return p.stdout if binary else p.stdout.decode()


def records(all_findings):
    with open(os.path.join(REPO, "audit", "findings.json")) as fh:
        sev = {f["id"]: f["severity"] for f in json.load(fh)["findings"]}
    out = []
    for leaf in LEAVES:
        p = os.path.join(REPO, "resolutions", f"{leaf}.json")
        if not os.path.exists(p):
            continue
        for r in json.load(open(p)).get("records", []):
            if r.get("status") in ("fixed", "fixed_guard") and (all_findings or sev.get(r["id"]) == "must-fix"):
                out.append(dict(r, _leaf=leaf, _severity=sev.get(r["id"])))
    return out


def pytest(tree, tests):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    env.pop("GIT_DIR", None)
    env.pop("GIT_WORK_TREE", None)
    args = [sys.executable, "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider", "-m", "not morty", *tests]
    p = subprocess.run(args, cwd=tree, capture_output=True, text=True, env=env, timeout=1800)
    tail = (p.stdout + p.stderr).strip().splitlines()[-1:] or [""]
    return p.returncode, tail[0]


def assess(rec, head_tar, base):
    tests = sorted(set(rec.get("tests") or []))
    code = [f for f in rec.get("files") or [] if not f.startswith(NOT_CODE)]
    with tempfile.TemporaryDirectory(prefix="revert_") as tmp:
        tarfile.open(fileobj=io.BytesIO(head_tar)).extractall(tmp, filter="data")
        rc, tail = pytest(tmp, tests)
        if rc == 5 or "deselected" in tail and "passed" not in tail and "failed" not in tail:
            return rec["id"], "morty-only", tail
        if rc != 0:
            return rec["id"], "FAIL_ON_FIXED", tail
        if not code:
            return rec["id"], "NO_CODE_FILES", "record lists no code files to revert"
        for f in code:
            dst = os.path.join(tmp, f)
            try:
                blob = git("show", f"{base}:{f}", binary=True)
            except subprocess.CalledProcessError:
                if os.path.exists(dst):
                    os.remove(dst)
                continue
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(dst, "wb") as fh:
                fh.write(blob)
        rc2, tail2 = pytest(tmp, tests)
        if rc2 == 0:
            return rec["id"], "INSENSITIVE", f"tests still pass with {code} reverted ({tail2})"
        return rec["id"], "sensitive", tail2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--ids", default="")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    recs = records(a.all)
    if a.ids:
        want = set(a.ids.split(","))
        recs = [r for r in recs if r["id"] in want]
    if not recs:
        print("FAIL: no fixed records to assess (resolutions/*.json missing?)")
        sys.exit(1)
    head_tar = git("archive", "--format=tar", "HEAD", binary=True)
    res = []
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for out in ex.map(lambda r: assess(r, head_tar, a.base), recs):
            res.append(out)
            print(f"{out[0]:6s} {out[1]:14s} {out[2][:150]}")
    bad = [r for r in res if r[1] in ("FAIL_ON_FIXED", "INSENSITIVE", "NO_CODE_FILES")]
    counts = {}
    for r in res:
        counts[r[1]] = counts.get(r[1], 0) + 1
    print("summary:", counts)
    if bad:
        print(f"FAIL: {len(bad)} record(s): {[(r[0], r[1]) for r in bad]}")
        sys.exit(1)
    print("REVERT_SENSITIVITY_OK")


if __name__ == "__main__":
    main()
