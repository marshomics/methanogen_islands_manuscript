#!/usr/bin/env python3
"""Gate oracle for the follow-up patches (scope .unlazy/followups; TIGER patches 13-14, figure-title spacing).

    python tools/check_followups.py --part series        FOLLOWUP_SERIES_OK       (leaf-F1:T1)
    python tools/check_followups.py --part tie-unit      FOLLOWUP_TIE_UNIT_OK     (leaf-F1:T2)
    python tools/check_followups.py --part seed-guard    FOLLOWUP_SEED_GUARD_OK   (leaf-F1:T3)
    python tools/check_followups.py --part docs          FOLLOWUP_DOCS_OK         (node-F4:N11)
    python tools/check_followups.py --part before-after  FOLLOWUP_BEFORE_AFTER_OK (node-F4:N9)

series      tools/tiger_manifest.py --check passes (MANIFEST.tsv equals the manifest rebuilt from the series),
            patches/tiger has patch 13, and the series and setup.sh tests pass
tie-unit    tests/calling/test_calling_determinism.py passes on the working tree, and every one of its tests fails
            when the calling helpers hand out the files of RELEASE1 (MI_CALLING_BASELINE=1 MI_CALLING_BASE=RELEASE1)
seed-guard  the same for the runner's hash-seed test
A token is printed and the exit status is 0 only when every condition of the part holds.
Git: honours GIT_DIR/GIT_WORK_TREE (the sandbox forbids paths named .git).
"""
import argparse
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RELEASE1 = "7e7c0d2a0ddb8a1cd87e4899f77d6c57f565f24c"   # the release before the follow-up patches


def sh(cmd, env=None):
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    e.update(env or {})
    return subprocess.run(cmd, cwd=REPO, env=e, capture_output=True, text=True)


def git(*args):
    return sh(["git", *args])


def pytest(targets, env=None):
    r = sh([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-o", "addopts=", *targets], env)
    out = r.stdout + r.stderr
    counts = {k: int(n) for n, k in re.findall(r"(\d+) (passed|failed|error|errors|skipped|deselected)", out)}
    return r.returncode, counts, out


def must_pass_and_fail_on_release1(targets, label):
    errs = []
    rc, n, out = pytest(targets)
    if rc != 0 or n.get("passed", 0) == 0 or n.get("failed", 0) or n.get("error", 0) or n.get("errors", 0):
        errs.append(f"{label}: tests do not pass on the working tree (rc {rc}, {n}):\n{out[-1500:]}")
    total = n.get("passed", 0)
    rc_b, nb, out_b = pytest(targets, {"MI_CALLING_BASELINE": "1", "MI_CALLING_BASE": RELEASE1})
    if rc_b == 0 or nb.get("passed", 0) or nb.get("failed", 0) != total:
        errs.append(f"{label}: on {RELEASE1[:7]} expected all {total} test(s) to fail, got {nb}:\n{out_b[-1500:]}")
    return errs, total


def part_series():
    errs = []
    r = sh([sys.executable, os.path.join("tools", "tiger_manifest.py"), "--check"])
    if r.returncode != 0 or "TIGER_MANIFEST_OK" not in r.stdout:
        errs.append("MANIFEST.tsv: " + (r.stdout + r.stderr)[-1200:])
    names = sorted(f for f in os.listdir(os.path.join(REPO, "patches", "tiger")) if re.match(r"\d\d-.*\.patch$", f))
    if not any(n.startswith("13-") for n in names):
        errs.append(f"patches/tiger has no patch 13: {names[-3:]}")
    if git("merge-base", "--is-ancestor", RELEASE1, "HEAD").returncode != 0:
        errs.append(f"{RELEASE1[:7]} is not an ancestor of HEAD")
    rc, n, out = pytest(["tests/calling/test_calling_tiger.py::test_patch_series_reproduces_tracked_tree",
                         "tests/calling/test_calling_tiger.py::test_setup_patches_pristine_and_baseline_trees"])
    if rc != 0 or n.get("passed", 0) != 2:
        errs.append(f"series/setup tests: rc {rc}, {n}\n{out[-1500:]}")
    return errs, "FOLLOWUP_SERIES_OK", f"{len(names)} patches"


def part_tie_unit():
    errs, total = must_pass_and_fail_on_release1(["tests/calling/test_calling_determinism.py"], "tie-unit")
    return errs, "FOLLOWUP_TIE_UNIT_OK", f"{total} test(s) pass here and fail on {RELEASE1[:7]}"


def part_seed_guard():
    errs, total = must_pass_and_fail_on_release1(
        ["tests/calling/test_calling_runner.py::test_perl_hash_seed_is_pinned_unless_the_caller_sets_it"],
        "seed-guard")
    return errs, "FOLLOWUP_SEED_GUARD_OK", f"{total} test(s) pass here and fail on {RELEASE1[:7]}"


def not_written(name):
    def f():
        return [f"part {name} is not implemented yet"], None, ""
    return f


PARTS = {"series": part_series, "tie-unit": part_tie_unit, "seed-guard": part_seed_guard,
         "docs": not_written("docs"), "before-after": not_written("before-after")}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", required=True, choices=sorted(PARTS))
    a = ap.parse_args()
    errs, token, info = PARTS[a.part]()
    if errs:
        print("\n".join(errs))
        sys.exit(1 if token else 2)
    print(f"{info}\n{token}")


if __name__ == "__main__":
    main()
