#!/usr/bin/env python3
"""Run tests/integration/before_after.py and record its inputs (gate node-F4:N9).

    python tools/before_after_record.py --v2 tests/integration/runs/methanogens --fixed W/after ... [--out MD --tsv TSV]

Takes the options of tests/integration/before_after.py, runs it, and writes docs/reports/before_after.inputs.tsv:
one row per input option (--v2, --fixed, --fixed-extra, --before-extra, --june, --aggregation, --signatures-offline,
--signatures-run, --notes) with the path relative to the repository and its digest (sha256 of a file; for a
directory, sha256 over its sorted relative file paths and their digests, __pycache__ ignored), plus the generator's
commit and its verdict line. tools/check_followups.py --part before-after re-runs the generator on these inputs.
"""
import hashlib
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEN = os.path.join(REPO, "tests", "integration", "before_after.py")
INPUTS = ["--v2", "--fixed", "--fixed-extra", "--before-extra", "--june", "--aggregation", "--signatures-offline",
          "--signatures-run", "--notes"]
SIDECAR = os.path.join(REPO, "docs", "reports", "before_after.inputs.tsv")


def digest(path):
    if os.path.isfile(path):
        return hashlib.sha256(open(path, "rb").read()).hexdigest()
    h = hashlib.sha256()
    for dp, dn, fn in os.walk(path):
        dn[:] = sorted(d for d in dn if d != "__pycache__")
        for f in sorted(fn):
            if f.endswith(".pyc"):
                continue
            p = os.path.join(dp, f)
            h.update(os.path.relpath(p, path).encode() + b"\0" + hashlib.sha256(open(p, "rb").read()).hexdigest().encode() + b"\n")
    return "dir:" + h.hexdigest()


def rel(path):
    return os.path.relpath(os.path.realpath(path), os.path.realpath(REPO))


def main(argv):
    opts, i = {}, 0
    while i < len(argv):
        if argv[i].startswith("--") and i + 1 < len(argv):
            opts[argv[i]] = argv[i + 1]; i += 2
        else:
            sys.exit(f"unexpected argument {argv[i]}")
    if "--june" not in opts:
        opts["--june"] = os.path.join(REPO, "tests", "fixtures", "june", "output")
    for o in INPUTS:
        if o in opts and not os.path.exists(opts[o]):
            sys.exit(f"{o} {opts[o]}: not found")
    cmd = [sys.executable, GEN] + [x for o, v in opts.items() for x in (o, v)]
    r = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    sys.stdout.write(r.stdout[-3000:]); sys.stderr.write(r.stderr[-3000:])
    verdict = next((l for l in r.stdout.splitlines()[::-1] if l.startswith("BEFORE_AFTER_")), "none")
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    rows = ["# Inputs of docs/reports/before_after.{md,tsv} (tools/before_after_record.py; gate node-F4:N9).",
            f"# generator_commit\t{head}", f"# verdict\t{verdict}", "option\tpath\tdigest"]
    for o in INPUTS:
        if o in opts:
            rows.append(f"{o}\t{rel(opts[o])}\t{digest(opts[o])}")
    for o in ("--out", "--tsv"):
        if o in opts:
            rows.append(f"{o}\t{rel(opts[o])}\toutput")
    with open(SIDECAR, "w") as fh:
        fh.write("\n".join(rows) + "\n")
    print(f"wrote {rel(SIDECAR)}")
    return r.returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
