#!/usr/bin/env python3
"""Negative controls for the integration oracles: on the base commit (no module fixes yet) they must fail.

    python tools/oracle_controls.py --base <commit>

Extracts <commit> into a temporary directory (git archive), overlays the current tools/ (so oracles added after
<commit> are controlled too) and the current tests/fixtures/ (input data only; refused if it holds code), and runs every integration oracle there. Each must exit non-zero with its specific
failure message, otherwise it could not detect the absence of what it certifies:
  check_interfaces.py            (N2)  'does not accept --genome-table'
  check_calling_evidence.py      (G6)  'evidence file missing'
  check_run.py --run controls    (I1)  'no evidence directory'
  check_run.py --run methanogens (I2)  'no evidence directory'
  check_signatures.py            (I3)  'signatures not absent'      (only once the tool exists)
  offline_regression.py          (N4)  'OFFLINE_REGRESSION' failure (only once the tool exists)
  check_revert_sensitivity.py    (N7)  'no fixed records'
  check_resolution_table.py      (H1)  'without a record'
  check_sync.py                  (H2)  'no sync record'
Prints ORACLE_CONTROLS_OK.
"""
import argparse
import io
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONTROLS = [
    (["check_interfaces.py"], "does not accept --genome-table", "INTERFACES_OK"),
    (["check_calling_evidence.py", "--head", "{base}"], "evidence file missing", "CALLING_EVIDENCE_OK"),
    (["check_run.py", "--run", "controls"], "no evidence directory", "RUN_CONTROLS_OK"),
    (["check_run.py", "--run", "methanogens"], "no evidence directory", "RUN_METHANOGENS_OK"),
    (["check_signatures.py"], "signatures not absent", "SIGNATURES_ABSENT_OK"),
    (["offline_regression.py", "--inputs", "{inputs}"], "OFFLINE_REGRESSION_FAIL", "OFFLINE_REGRESSION_OK"),
    (["check_revert_sensitivity.py"], "no fixed records", "REVERT_SENSITIVITY_OK"),
    (["check_resolution_table.py"], "without a record", "RESOLUTION_TABLE_OK"),
    (["check_sync.py"], "no sync record", "SYNC_OK"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    a = ap.parse_args()
    blob = subprocess.run(["git", "archive", "--format=tar", a.base], cwd=REPO, capture_output=True, check=True).stdout
    errs, ran = [], 0
    with tempfile.TemporaryDirectory(prefix="oracle_ctl_") as tmp:
        tarfile.open(fileobj=io.BytesIO(blob)).extractall(tmp, filter="data")
        shutil.rmtree(os.path.join(tmp, "tools"), ignore_errors=True)
        shutil.copytree(os.path.join(REPO, "tools"), os.path.join(tmp, "tools"),
                        ignore=shutil.ignore_patterns("__pycache__"))
        # test fixtures are input data (no code): the current ones are overlaid so that an oracle fails on the base
        # commit because the module fixes are missing, not because a fixture added later is
        fx = os.path.join(REPO, "tests", "fixtures")
        code = [os.path.join(d, f) for d, _, fs in os.walk(fx) for f in fs if f.endswith((".py", ".sh", ".R"))]
        if code:
            raise SystemExit(f"ORACLE_CONTROLS: tests/fixtures holds code, refusing to overlay it: {code[:3]}")
        shutil.rmtree(os.path.join(tmp, "tests", "fixtures"), ignore_errors=True)
        shutil.copytree(fx, os.path.join(tmp, "tests", "fixtures"))
        inputs = os.environ.get("MI_JUNE_INPUTS") or os.path.join(os.path.dirname(REPO), "june_inputs")
        env = dict(os.environ, GIT_WORK_TREE=tmp, MPLBACKEND="Agg")
        if env.get("GIT_DIR"):
            env["GIT_DIR"] = os.path.abspath(os.path.join(REPO, env["GIT_DIR"]))
        for argv, must_say, must_not in CONTROLS:
            tool = os.path.join(tmp, "tools", argv[0])
            if not os.path.exists(tool):
                if argv[0] in ("check_signatures.py", "offline_regression.py"):
                    continue  # written for gates N4/I3; controlled once present
                errs.append(f"{argv[0]} missing")
                continue
            args = [x.replace("{base}", a.base).replace("{inputs}", inputs) for x in argv[1:]]
            r = subprocess.run([sys.executable, tool, *args], cwd=tmp, capture_output=True, text=True, env=env)
            out = r.stdout + r.stderr
            ran += 1
            if r.returncode == 0 or must_say not in out or must_not in out:
                errs.append(f"{' '.join(argv)} did not fail as expected on {a.base[:10]} (rc={r.returncode}): "
                            f"{out.strip().splitlines()[-1:] if out.strip() else ''}")
    if errs:
        print("ORACLE_CONTROLS:", "; ".join(errs))
        sys.exit(1)
    print(f"{ran} oracles fail on {a.base[:10]} as required")
    print("ORACLE_CONTROLS_OK")


if __name__ == "__main__":
    main()
