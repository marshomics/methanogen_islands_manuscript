#!/usr/bin/env python3
"""Gate oracle N7: every test that certifies a must-fix finding fails when that finding's fix is reverted.

    python tools/check_revert_sensitivity.py [--base 7e09a8fce30f...] [--all] [--ids ID,...] [--jobs N]

For each record with status fixed / fixed_guard (must-fix findings; every finding with --all):
  1. extract HEAD into a temporary tree (git archive) and run the record's tests there: they must pass;
  2. restore the record's code files (its 'files', minus tests/, docs/, resolutions/) to their --base version
     (delete files that did not exist at --base) and run the same tests again: at least one must fail.
Tests marked 'morty' are deselected off morty; a record whose tests are all morty-only is reported as
'morty-only' (covered by tools/check_calling_evidence.py and the baseline scenario runs, not here).
Failures on the reverted tree are classified from pytest's short summary: 'sensitive' when at least one test
fails on an assertion or a domain exception, 'sensitive(trivial)' when every failure is an import error, a missing
attribute/function, or a CLI usage error (SystemExit 2 / 'unrecognized arguments'), which shows only that the
new interface is gone, not that the old behaviour is caught. Trivial-only records are listed for review (they
do not fail the gate by themselves; the leaf's baseline evidence and the parent review judge them).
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
    # COLUMNS: pytest truncates short-summary lines to the terminal width, which would hide the exception type
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", COLUMNS="4000")
    env.pop("GIT_DIR", None)
    env.pop("GIT_WORK_TREE", None)
    args = [sys.executable, "-m", "pytest", "-q", "-rfE", "--tb=line", "-p", "no:cacheprovider", "-m", "not morty", *tests]
    p = subprocess.run(args, cwd=tree, capture_output=True, text=True, env=env, timeout=1800)
    out = (p.stdout + p.stderr).strip().splitlines()
    fails = [ln for ln in out if ln.startswith(("FAILED ", "ERROR "))]
    tail = (out[-1:] or [""])[0]
    return p.returncode, tail, fails


TRIVIAL = re.compile(r"(ImportError|ModuleNotFoundError|AttributeError: module|has no attribute|cannot import name|"
                     r"SystemExit: 2|unrecognized arguments|the following arguments are required|usage:|"
                     r"FileNotFoundError: \[Errno 2\] No such file or directory: '[^']*bin/)")


def collectable(tree, tests):
    """Drop node ids pytest cannot collect because their module skips itself here (e.g. a module-level
    importorskip of an optional tool); returns (kept, dropped)."""
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", COLUMNS="4000")
    env.pop("GIT_DIR", None)
    env.pop("GIT_WORK_TREE", None)
    p = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", "-m",
                        "not morty", *tests], cwd=tree, capture_output=True, text=True, env=env, timeout=600)
    if "found no collectors" not in (p.stdout + p.stderr):
        return tests, []
    ok = set(ln.strip() for ln in p.stdout.splitlines() if "::" in ln)
    kept = [t for t in tests if t in ok or any(o.startswith(t + "[") or o.startswith(t + "::") for o in ok)]
    return kept, [t for t in tests if t not in kept]


def assess(rec, head_tar, base):
    tests = sorted(set(rec.get("tests") or []))
    code = [f for f in rec.get("files") or [] if not f.startswith(NOT_CODE)]
    with tempfile.TemporaryDirectory(prefix="revert_") as tmp:
        tarfile.open(fileobj=io.BytesIO(head_tar)).extractall(tmp, filter="data")
        tests, dropped = collectable(tmp, tests)
        if not tests:
            return rec["id"], "env-skipped", f"no test collectable here (module-level skips): {dropped[:2]}"
        rc, tail, _ = pytest(tmp, tests)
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
        rc2, tail2, fails = pytest(tmp, tests)
        if rc2 == 0:
            return rec["id"], "INSENSITIVE", f"tests still pass with {code} reverted ({tail2})"
        if fails and all(TRIVIAL.search(f) for f in fails):
            return rec["id"], "sensitive(trivial)", f"{tail2} | {fails[0][:160]}"
        real = [f for f in fails if not TRIVIAL.search(f)]
        note = f" (env-skipped here: {len(dropped)})" if dropped else ""
        return rec["id"], "sensitive", f"{tail2}{note} | {(real or fails or [''])[0][:160]}"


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
    envs = [r[0] for r in res if r[1] == "env-skipped"]
    if envs:
        print(f"not assessable here (all tests skipped by an optional dependency): {envs}")
    triv = [r[0] for r in res if r[1] == "sensitive(trivial)"]
    if triv:
        print(f"review: {len(triv)} record(s) caught only through interface errors: {triv}")
    if bad:
        print(f"FAIL: {len(bad)} record(s): {[(r[0], r[1]) for r in bad]}")
        sys.exit(1)
    print("REVERT_SENSITIVITY_OK")


if __name__ == "__main__":
    main()
