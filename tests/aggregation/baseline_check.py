#!/usr/bin/env python3
"""Run the Aggregation tests against the fixed scripts (bin/ at HEAD) and against the base-commit scripts, and
write the per-test outcomes as evidence.

    GIT_DIR=../mi_gitdir GIT_WORK_TREE=. python tests/aggregation/baseline_check.py \
        [--base 7e09a8fce30f3c93fe83c0a128ad20897509ed32] [--blast-bin DIR]

The baseline is `git archive <base> bin` extracted to a temporary directory; the tests load the scripts from
there when MI_AGG_IMPL_DIR is set (tests/aggregation/agg_helpers.py). Both passes run the same test files from
this working tree, from a scratch working directory (nothing is written into the repository except the two
evidence tables).

Outputs (tests/aggregation/evidence/):
  baseline_vs_fixed.tsv             one row per test: finding ids named in its docstring, outcome on the fixed
                                    scripts, outcome on the baseline scripts, first line of the baseline failure
  baseline_vs_fixed_by_finding.tsv  per owned finding: tests, tests passing on the fixed scripts, tests that fail
                                    on the baseline and pass on the fixed scripts
Both start with '# pipeline_commit: <HEAD>' (the commit the fixed outcomes refer to). HEAD must have no
uncommitted changes to the leaf's owned files outside tests/aggregation/evidence/.

Exit 0 when every test passes (or skips) on the fixed scripts and every owned finding has at least one test that
fails on the baseline and passes on the fixed scripts; else 1.
"""
import argparse
import ast
import csv
import datetime
import io
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
EVID = os.path.join(HERE, "evidence")
OWNED = ["bin/collect_islands.py", "bin/island_reblast.py", "bin/plot_islands.py", "bin/plot_extras.py",
         "tests/aggregation", "resolutions/aggregation.json", "docs/fixes/aggregation.md"]
ID_RE = re.compile(r"\b(?:L\d{2}|[A-Z]{2}-\d{2})\b")
BASE = "7e09a8fce30f3c93fe83c0a128ad20897509ed32"


def git(*args, binary=False):
    p = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=not binary)
    if p.returncode != 0:
        raise SystemExit("git %s failed: %s" % (" ".join(args), p.stderr if not binary else p.stderr.decode()))
    return p.stdout


def owned_ids():
    with open(os.path.join(REPO, "tools", "finding_owners.tsv")) as fh:
        return sorted(r["id"] for r in csv.DictReader(fh, delimiter="\t") if r["owner"] == "aggregation")


def docstring_ids():
    """test node id -> finding ids named in the test function's docstring."""
    out = {}
    for fn in sorted(os.listdir(HERE)):
        if not (fn.startswith("test_") and fn.endswith(".py")):
            continue
        tree = ast.parse(open(os.path.join(HERE, fn)).read())
        for node in tree.body:
            if isinstance(node, ast.FunctionDef) and node.name.startswith("test"):
                out["tests/aggregation/%s::%s" % (fn, node.name)] = sorted(set(ID_RE.findall(ast.get_docstring(node) or "")))
    return out


def run_pytest(label, impl_dir, blast_bin, scratch):
    xml = os.path.join(scratch, "%s.xml" % label)
    env = dict(os.environ)
    env.pop("MI_AGG_IMPL_DIR", None)
    if impl_dir:
        env["MI_AGG_IMPL_DIR"] = impl_dir
    if blast_bin:
        env["MI_BLAST_BIN"] = blast_bin
    cwd = tempfile.mkdtemp(prefix="cwd_%s_" % label, dir=scratch)
    cmd = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-m", "not morty", "--rootdir", REPO,
           "--junitxml", xml, "-o", "junit_family=xunit2", os.path.join(REPO, "tests", "aggregation")]
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=3600)
    tail = (p.stdout + p.stderr).strip().splitlines()[-1:] or [""]
    print("[%s] pytest exit %d: %s" % (label, p.returncode, tail[0]))
    res = {}
    for tc in ET.parse(xml).getroot().iter("testcase"):
        mod = tc.get("classname", "").split(".")[-1]
        node = "tests/aggregation/%s.py::%s" % (mod, tc.get("name"))
        outcome, msg = "passed", ""
        for child in tc:
            if child.tag in ("failure", "error", "skipped"):
                outcome = {"failure": "failed", "error": "error", "skipped": "skipped"}[child.tag]
                msg = (child.get("message") or child.text or "").strip()
                break
        msg = " ".join(msg.split())
        res[node] = (outcome, msg[:240])
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=BASE, help="base commit (default %(default)s)")
    ap.add_argument("--blast-bin", default=os.environ.get("MI_BLAST_BIN", ""),
                    help="directory with BLAST+ for the real-BLAST test (default $MI_BLAST_BIN; else it skips)")
    a = ap.parse_args(argv)
    head = git("rev-parse", "HEAD").strip()
    base = git("rev-parse", a.base).strip()
    dirty = [l for l in git("status", "--porcelain", "--", *OWNED).splitlines()
             if l.strip() and "tests/aggregation/evidence/" not in l and "__pycache__" not in l]
    if dirty:
        raise SystemExit("uncommitted changes to owned files (commit first; the evidence must name the commit "
                         "it was produced from):\n" + "\n".join(dirty))
    scratch = tempfile.mkdtemp(prefix="agg_baseline_check_")
    tar = git("archive", "--format=tar", base, "bin", binary=True)
    with tarfile.open(fileobj=io.BytesIO(tar)) as tf:
        tf.extractall(os.path.join(scratch, "base"), filter="data")
    base_bin = os.path.join(scratch, "base", "bin")
    fixed = run_pytest("fixed", None, a.blast_bin, scratch)
    baseline = run_pytest("baseline", base_bin, a.blast_bin, scratch)
    ids = docstring_ids()
    os.makedirs(EVID, exist_ok=True)
    try:
        import pytest
        pv = pytest.__version__
    except Exception:
        pv = "?"
    hdr = ["# pipeline_commit: %s" % head,
           "# base_commit: %s" % base,
           "# generated: %s" % datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "# python %s, pytest %s, platform %s" % (sys.version.split()[0], pv, sys.platform),
           "# fixed = bin/ at pipeline_commit; baseline = `git archive base_commit bin`, loaded by the same tests "
           "via MI_AGG_IMPL_DIR",
           "# real BLAST+: %s" % (a.blast_bin or "not given (test_real_blast_end_to_end skips)"),
           "# command: python tests/aggregation/baseline_check.py --base %s%s" % (base, (" --blast-bin " + a.blast_bin) if a.blast_bin else "")]
    rows = []
    for node in sorted(set(fixed) | set(baseline)):
        fo, _ = fixed.get(node, ("absent", ""))
        bo, bm = baseline.get(node, ("absent", ""))
        demo = "yes" if fo == "passed" and bo in ("failed", "error") else "no"
        rows.append([node, ";".join(ids.get(node.split("[", 1)[0], [])), fo, bo, demo, bm])
    with open(os.path.join(EVID, "baseline_vs_fixed.tsv"), "w") as fh:
        fh.write("\n".join(hdr) + "\n")
        fh.write("\t".join(["test", "finding_ids", "fixed", "baseline", "fails_on_baseline_passes_fixed",
                            "baseline_message"]) + "\n")
        for r in rows:
            fh.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
    own = owned_ids()
    summ, missing = [], []
    for fid in own:
        t = [r for r in rows if fid in r[1].split(";")]
        demo = [r[0].split("::")[1] for r in t if r[4] == "yes"]
        summ.append([fid, str(len(t)), str(sum(r[2] == "passed" for r in t)), str(len(demo)), ";".join(demo)])
        if not demo:
            missing.append(fid)
    with open(os.path.join(EVID, "baseline_vs_fixed_by_finding.tsv"), "w") as fh:
        fh.write("\n".join(hdr) + "\n")
        fh.write("\t".join(["finding_id", "n_tests", "n_pass_fixed", "n_fail_baseline_pass_fixed",
                            "tests_fail_baseline_pass_fixed"]) + "\n")
        for r in summ:
            fh.write("\t".join(r) + "\n")
    bad_fixed = [r[0] for r in rows if r[2] not in ("passed", "skipped")]
    print("tests: %d; fixed: %d passed, %d skipped, %d failed; baseline: %d failed/error; %d demonstrate a fix"
          % (len(rows), sum(r[2] == "passed" for r in rows), sum(r[2] == "skipped" for r in rows), len(bad_fixed),
             sum(r[3] in ("failed", "error") for r in rows), sum(r[4] == "yes" for r in rows)))
    print("wrote %s and %s (pipeline_commit %s)" % (os.path.join(EVID, "baseline_vs_fixed.tsv"),
                                                   os.path.join(EVID, "baseline_vs_fixed_by_finding.tsv"), head[:12]))
    if bad_fixed:
        print("FAILED on the fixed scripts: %s" % ", ".join(bad_fixed), file=sys.stderr)
    if missing:
        print("findings without a test failing on the baseline: %s" % ", ".join(missing), file=sys.stderr)
    return 1 if (bad_fixed or missing) else 0


if __name__ == "__main__":
    sys.exit(main())
