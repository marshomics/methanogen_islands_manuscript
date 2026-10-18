#!/usr/bin/env python3
"""Gate oracle for one fix leaf (contract sections 9 and 10).

    python tools/check_leaf.py --leaf mge --base <commit> [--check all|records|tests|ownership|syntax|evidence]

Checks
  records    resolutions/<leaf>.json covers exactly the leaf's findings (tools/finding_owners.tsv), with the
             fields each status requires; listed files exist; 'superseded' points at a fixed record
  tests      every test cited by a record exists, its docstring names the finding id, and pytest passes on
             tests/<leaf>/ and tests/common/ (tests marked 'morty' are skipped off morty)
  ownership  every path changed between --base and --head (default HEAD, plus uncommitted work) belongs to the
             leaf (contract section 9); after a merge pass --head leaf/<name>
  syntax     changed Python files compile, changed shell scripts pass 'bash -n'
  evidence   evidence files cited by records exist, name a commit, and the leaf's owned files are unchanged
             between that commit and HEAD (stale evidence fails)
Prints LEAF_<LEAF>_<CHECK>_OK and exits 0 only when the requested checks all pass.
Git: honours GIT_DIR/GIT_WORK_TREE (the sandbox forbids paths named .git).
"""
import argparse
import ast
import csv
import fnmatch
import json
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEST_DIRS = {"calling": "tests/calling", "aggregation": "tests/aggregation", "mge": "tests/mge",
             "defense": "tests/defense", "stats": "tests/stats", "extra": "tests/extra"}
OWNS = {
    "calling": ["run_pipeline.sh", "bin/run_one_genome.sh", "setup.sh", "cluster/**", "bin/build_tiger_dbs.py",
                "TIGER/**", "patches/**", "environment.yml", "environment-mge.yml", "environment-annotation.yml",
                "tests/calling/**", "resolutions/calling.json", "docs/fixes/calling.md"],
    "aggregation": ["bin/collect_islands.py", "bin/island_reblast.py", "bin/plot_islands.py", "bin/plot_extras.py",
                    "tests/aggregation/**", "resolutions/aggregation.json", "docs/fixes/aggregation.md"],
    "mge": ["bin/classify_and_analyze_islands.py", "bin/classify_islands.py", "bin/run_mge_screen.sh", "tests/mge/**",
            "resolutions/mge.json", "docs/fixes/mge.md"],
    "defense": ["bin/defense_islands.py", "bin/adaptive_cargo.py", "bin/annotate_cargo.sh",
                "bin/island_replication_arcogs.py", "hmms/*.tsv", "tests/defense/**", "resolutions/defense.json",
                "docs/fixes/defense.md"],
    "stats": ["bin/compare_groups.py", "bin/cluster_islands.py", "bin/family_occupancy.py", "bin/crispr_match.py",
              "bin/run_crispr.sh", "bin/island_betadiv.py", "bin/island_rda.py", "bin/island_phylo.py",
              "bin/genome_distance.py", "tests/stats/**", "resolutions/stats.json", "docs/fixes/stats.md"],
    "extra": ["bin/island_marker_sensitivity.py", "bin/island_genome_ecology.py", "bin/island_mge_cooccurrence.py",
              "bin/island_phylo_signal.py", "tests/extra/**", "resolutions/extra.json", "docs/fixes/extra.md"],
}
STATUSES = {"fixed", "fixed_guard", "documented", "not_reproduced", "superseded"}
ID_RE = re.compile(r"\b(?:L\d{2}|[A-Z]{2}-\d{2})\b")


def owned(path, leaf):
    path = path.replace("\\", "/")
    for pat in OWNS[leaf]:
        if pat.endswith("/**"):
            if path == pat[:-3] or path.startswith(pat[:-2]):
                return True
        elif fnmatch.fnmatchcase(path, pat):
            return True
    return False


def git(*args):
    r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def leaf_ids(leaf):
    with open(os.path.join(REPO, "tools", "finding_owners.tsv")) as fh:
        return {r["id"] for r in csv.DictReader(fh, delimiter="\t") if r["owner"] == leaf}


def all_ids():
    with open(os.path.join(REPO, "tools", "finding_owners.tsv")) as fh:
        return {r["id"] for r in csv.DictReader(fh, delimiter="\t")}


def load_records(leaf):
    p = os.path.join(REPO, "resolutions", f"{leaf}.json")
    if not os.path.exists(p):
        return None, [f"missing resolutions/{leaf}.json"]
    try:
        with open(p) as fh:
            d = json.load(fh)
    except Exception as e:
        return None, [f"resolutions/{leaf}.json is not valid JSON: {e}"]
    return d, []


def check_records(leaf, d):
    errs = []
    if d.get("leaf") != leaf:
        errs.append(f"'leaf' is {d.get('leaf')!r}, expected {leaf!r}")
    if d.get("contract_revision") != 1:
        errs.append(f"contract_revision is {d.get('contract_revision')!r}, expected 1")
    recs = d.get("records") or []
    ids = [r.get("id") for r in recs]
    want = leaf_ids(leaf)
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup:
        errs.append(f"duplicated record ids: {dup}")
    if set(ids) - want:
        errs.append(f"records for findings not owned by {leaf}: {sorted(set(ids) - want)}")
    if want - set(ids):
        errs.append(f"{len(want - set(ids))} owned finding(s) without a record: {sorted(want - set(ids))}")
    by_id = {r.get("id"): r for r in recs}
    for r in recs:
        rid, st = r.get("id"), r.get("status")
        if st not in STATUSES:
            errs.append(f"{rid}: status {st!r} not in {sorted(STATUSES)}")
            continue
        if not str(r.get("summary", "")).strip():
            errs.append(f"{rid}: empty summary")
        for f in r.get("files", []):
            if not os.path.exists(os.path.join(REPO, f)):
                errs.append(f"{rid}: listed file does not exist: {f}")
        if st in ("fixed", "fixed_guard"):
            if not r.get("tests"):
                errs.append(f"{rid}: status {st} needs at least one test")
            if not r.get("files"):
                errs.append(f"{rid}: status {st} needs the changed files")
            if not str(r.get("verification", "")).strip():
                errs.append(f"{rid}: status {st} needs 'verification'")
        if st == "documented":
            docs = r.get("docs") or []
            if not docs or not all(os.path.exists(os.path.join(REPO, x)) for x in docs):
                errs.append(f"{rid}: documented needs existing 'docs' path(s)")
            if not str(r.get("rationale", "")).strip():
                errs.append(f"{rid}: documented needs a rationale")
        if st == "not_reproduced" and not str(r.get("verification", "")).strip():
            errs.append(f"{rid}: not_reproduced needs the evidence in 'verification'")
        if st == "superseded":
            by = r.get("by")
            if by not in all_ids():
                errs.append(f"{rid}: superseded 'by' {by!r} is not a finding id")
            elif by in by_id and by_id[by].get("status") not in ("fixed", "fixed_guard"):
                errs.append(f"{rid}: superseded by {by}, which is not fixed")
    return errs


def _docstrings(path):
    with open(path) as fh:
        tree = ast.parse(fh.read(), filename=path)
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            out[node.name] = ast.get_docstring(node) or ""
        if isinstance(node, ast.ClassDef):
            for sub in node.body:
                if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    out[f"{node.name}::{sub.name}"] = ast.get_docstring(sub) or ""
    return out


def check_tests(leaf, d, run=True):
    errs = []
    tdir = TEST_DIRS[leaf]
    for r in d.get("records") or []:
        for t in r.get("tests", []):
            if "::" not in t:
                errs.append(f"{r.get('id')}: test {t!r} is not a pytest node id (file::function)")
                continue
            path, func = t.split("::", 1)
            func = func.split("[", 1)[0]
            if not path.startswith(tdir + "/") and not path.startswith("tests/common/"):
                errs.append(f"{r.get('id')}: test {t} is outside {tdir}/")
            fp = os.path.join(REPO, path)
            if not os.path.exists(fp):
                errs.append(f"{r.get('id')}: test file missing: {path}")
                continue
            ds = _docstrings(fp)
            if func not in ds:
                errs.append(f"{r.get('id')}: test function not found: {t}")
            elif r.get("id") not in ID_RE.findall(ds[func]):
                errs.append(f"{r.get('id')}: docstring of {t} does not name {r.get('id')}")
    if run:
        args = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", tdir, "tests/common"]
        if not os.environ.get("MI_ON_MORTY"):
            args += ["-m", "not morty"]
        p = subprocess.run(args, cwd=REPO, capture_output=True, text=True)
        tail = "\n".join((p.stdout + p.stderr).strip().splitlines()[-15:])
        if p.returncode != 0:
            errs.append(f"pytest failed (exit {p.returncode}):\n{tail}")
        else:
            print(f"pytest: {tail.splitlines()[-1] if tail else 'ok'}")
    return errs


def changed_paths(base, head="HEAD"):
    paths = set(git("diff", "--name-only", f"{base}..{head}").split())
    if head == "HEAD":  # include uncommitted work only when checking the working tree
        paths |= set(git("diff", "--name-only", "HEAD").split())
        paths |= set(git("ls-files", "--others", "--exclude-standard").split())
    junk = ("__pycache__/", ".pytest_cache/")
    return sorted(p for p in paths if p and not any(j in p for j in junk) and not p.endswith(".pyc"))


def check_ownership(leaf, base, head="HEAD"):
    bad = [p for p in changed_paths(base, head) if not owned(p, leaf)]
    return [f"changed path not owned by {leaf}: {p}" for p in bad]


def check_syntax(leaf, base):
    errs = []
    for p in changed_paths(base):
        fp = os.path.join(REPO, p)
        if not os.path.exists(fp):
            continue
        if p.endswith(".py"):
            r = subprocess.run([sys.executable, "-m", "py_compile", fp], capture_output=True, text=True)
            if r.returncode:
                errs.append(f"py_compile {p}: {r.stderr.strip()[-300:]}")
        elif p.endswith(".sh"):
            r = subprocess.run(["bash", "-n", fp], capture_output=True, text=True)
            if r.returncode:
                errs.append(f"bash -n {p}: {r.stderr.strip()[-300:]}")
    return errs


def check_evidence(leaf, d):
    errs = []
    head = git("rev-parse", "HEAD").strip()
    owned_paths = [p for p in git("ls-files").split() if owned(p, leaf) and not p.startswith(TEST_DIRS[leaf] + "/evidence/")]
    for r in d.get("records") or []:
        for ev in r.get("evidence", []):
            fp = os.path.join(REPO, ev)
            if not os.path.exists(fp):
                errs.append(f"{r.get('id')}: evidence file missing: {ev}")
                continue
            m = re.search(r"pipeline_commit\s*[=:\t]\s*([0-9a-f]{7,40})", open(fp, errors="replace").read())
            if not m:
                errs.append(f"{r.get('id')}: evidence {ev} does not record pipeline_commit")
                continue
            c = m.group(1)
            try:
                git("merge-base", "--is-ancestor", c, head)
            except RuntimeError:
                errs.append(f"{r.get('id')}: evidence commit {c} is not an ancestor of HEAD")
                continue
            diff = git("diff", "--name-only", c, head, "--", *owned_paths).split() if owned_paths else []
            if diff:
                errs.append(f"{r.get('id')}: evidence {ev} predates changes to {diff[:5]} (stale; re-run it)")
    return errs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--leaf", required=True, choices=sorted(OWNS))
    ap.add_argument("--base", required=True, help="commit the leaf started from")
    ap.add_argument("--head", default="HEAD", help="ref whose changes since --base are checked for ownership (e.g. leaf/mge after a merge)")
    ap.add_argument("--check", default="all", choices=["all", "records", "tests", "ownership", "syntax", "evidence"])
    a = ap.parse_args()
    d, errs = load_records(a.leaf)
    todo = ["records", "tests", "ownership", "syntax", "evidence"] if a.check == "all" else [a.check]
    for chk in todo:
        if chk == "records" and d is not None:
            errs += check_records(a.leaf, d)
        elif chk == "tests" and d is not None:
            errs += check_tests(a.leaf, d)
        elif chk == "ownership":
            errs += check_ownership(a.leaf, a.base, a.head)
        elif chk == "syntax":
            errs += check_syntax(a.leaf, a.base)
        elif chk == "evidence" and d is not None:
            errs += check_evidence(a.leaf, d)
    if errs:
        print(f"LEAF_{a.leaf.upper()}_{a.check.upper()}: {len(errs)} problem(s)")
        for e in errs:
            print(" -", e)
        sys.exit(1)
    n = len((d or {}).get("records") or [])
    print(f"{n} records checked for {a.leaf}")
    print(f"LEAF_{a.leaf.upper()}_{a.check.upper()}_OK")


if __name__ == "__main__":
    main()
