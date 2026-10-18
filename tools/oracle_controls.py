#!/usr/bin/env python3
"""Negative controls for the integration oracles: on the base commit (no module fixes yet) they must fail.

    python tools/oracle_controls.py --base <commit>

Extracts <commit> into a temporary directory (git archive) and runs tools/check_interfaces.py and
tools/check_calling_evidence.py from it. Each must exit non-zero with its specific failure messages, otherwise the
oracle could not detect the absence of the fixes it certifies. Prints ORACLE_CONTROLS_OK.
"""
import argparse
import io
import os
import subprocess
import sys
import tarfile
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    a = ap.parse_args()
    blob = subprocess.run(["git", "archive", "--format=tar", a.base], cwd=REPO, capture_output=True, check=True).stdout
    errs = []
    with tempfile.TemporaryDirectory(prefix="oracle_ctl_") as tmp:
        tarfile.open(fileobj=io.BytesIO(blob)).extractall(tmp, filter="data")
        env = dict(os.environ, GIT_WORK_TREE=tmp)
        if env.get("GIT_DIR"):
            env["GIT_DIR"] = os.path.abspath(os.path.join(REPO, env["GIT_DIR"]))
        r = subprocess.run([sys.executable, os.path.join(tmp, "tools", "check_interfaces.py")], cwd=tmp,
                           capture_output=True, text=True, env=env)
        out = r.stdout + r.stderr
        if r.returncode == 0 or "does not accept --genome-table" not in out or "INTERFACES_OK" in out:
            errs.append(f"check_interfaces.py did not fail on {a.base[:10]} (rc={r.returncode})")
        r = subprocess.run([sys.executable, os.path.join(tmp, "tools", "check_calling_evidence.py"), "--head", a.base],
                           cwd=tmp, capture_output=True, text=True, env=env)
        out = r.stdout + r.stderr
        if r.returncode == 0 or "evidence file missing" not in out or "CALLING_EVIDENCE_OK" in out:
            errs.append(f"check_calling_evidence.py did not fail on {a.base[:10]} (rc={r.returncode})")
    if errs:
        print("ORACLE_CONTROLS:", "; ".join(errs))
        sys.exit(1)
    print("ORACLE_CONTROLS_OK")


if __name__ == "__main__":
    main()
