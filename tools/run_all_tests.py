#!/usr/bin/env python3
"""Run the whole test suite (tests marked 'morty' are skipped unless MI_ON_MORTY=1). Prints ALL_TESTS_OK on success."""
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
args = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests"]
if not os.environ.get("MI_ON_MORTY"):
    args += ["-m", "not morty"]
p = subprocess.run(args, cwd=REPO, capture_output=True, text=True)
lines = (p.stdout + p.stderr).strip().splitlines()
print("\n".join(lines[-25:]))
if p.returncode != 0:
    sys.exit(1)
print("ALL_TESTS_OK")
