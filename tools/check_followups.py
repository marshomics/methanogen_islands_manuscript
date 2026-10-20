#!/usr/bin/env python3
"""Gate oracle for the follow-up patches (scope .unlazy/followups; TIGER patches 13-14, figure-title spacing).

    python tools/check_followups.py --part series        FOLLOWUP_SERIES_OK       (leaf-F1:T1)
    python tools/check_followups.py --part tie-unit      FOLLOWUP_TIE_UNIT_OK     (leaf-F1:T2)
    python tools/check_followups.py --part seed-guard    FOLLOWUP_SEED_GUARD_OK   (leaf-F1:T3)
    python tools/check_followups.py --part hash-scan     FOLLOWUP_HASH_SCAN_OK    (leaf-F1:T6)
    python tools/check_followups.py --part docs          FOLLOWUP_DOCS_OK         (node-F4:N11)
    python tools/check_followups.py --part before-after  FOLLOWUP_BEFORE_AFTER_OK (node-F4:N9)

series      tools/tiger_manifest.py --check passes (MANIFEST.tsv equals the manifest rebuilt from the series),
            patches/tiger has patch 13, and the series and setup.sh tests pass
tie-unit    the merge.pl tie test of tests/calling/test_calling_determinism.py passes on the working tree, and every
            one of its cases fails when the calling helpers hand out the files of RELEASE1 (MI_CALLING_BASELINE=1
            MI_CALLING_BASE=RELEASE1)
seed-guard  the same for the runner's hash-seed test
hash-scan   the same for the static hash-order test, and tools/perl_hash_order.py reports no site in the working
            tree's TIGER/bin and at least one in RELEASE1's
before-after docs/reports/before_after.inputs.tsv (tools/before_after_record.py) names the generator's inputs: every
            input still has its recorded digest, --v2 is the harvested methanogen run of a fresh pipeline commit
            (an ancestor of HEAD with run_pipeline.sh, setup.sh, bin/, cluster/, TIGER/, patches/, hmms/ and the
            environment files unchanged since; not the 7234c7c run of the 2026-10-19 release), re-running
            tests/integration/before_after.py on them prints BEFORE_AFTER_ATTRIBUTED_OK and reproduces
            docs/reports/before_after.tsv byte for byte and before_after.md except its generation date
docs        no paragraph, list item or JSON string of the tracked documentation (*.md, PROVENANCE*, patch files,
            resolutions/*.json, bin/ scripts; not tests/fixtures/ or audit/, the audit's dated record) states that TIGER
            cannot type an island as ICE unless it carries the marker 'Corrected 2026-10-20', while the same scan of
            RELEASE1 finds such statements; the newest CHANGELOG release lists patches 13 and 14 and both figure fixes;
            README.md and docs/output_guide.md describe the hash-seed guard and the protein-level ICE.hmm search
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
    errs, total = must_pass_and_fail_on_release1(
        ["tests/calling/test_calling_determinism.py::test_merge_ties_do_not_depend_on_perl_hash_order"], "tie-unit")
    return errs, "FOLLOWUP_TIE_UNIT_OK", f"{total} test(s) pass here and fail on {RELEASE1[:7]}"


def part_seed_guard():
    errs, total = must_pass_and_fail_on_release1(
        ["tests/calling/test_calling_runner.py::test_perl_hash_seed_is_pinned_unless_the_caller_sets_it"],
        "seed-guard")
    return errs, "FOLLOWUP_SEED_GUARD_OK", f"{total} test(s) pass here and fail on {RELEASE1[:7]}"


def part_hash_scan():
    import shutil
    import tarfile
    import tempfile
    errs, total = must_pass_and_fail_on_release1(
        ["tests/calling/test_calling_determinism.py::test_calling_scripts_visit_hash_keys_in_sorted_order"], "hash-scan")
    tool = os.path.join("tools", "perl_hash_order.py")
    r = sh([sys.executable, tool])
    if r.returncode != 0 or "PERL_HASH_ORDER_OK" not in r.stdout:
        errs.append("working tree: " + r.stdout[-1500:])
    tmp = tempfile.mkdtemp(dir=os.path.join(REPO, ".."))
    try:
        tar = subprocess.run(["git", "archive", "--format=tar", RELEASE1, "--", "TIGER/bin"], cwd=REPO,
                             capture_output=True)
        with tarfile.open(fileobj=__import__("io").BytesIO(tar.stdout)) as tf:
            tf.extractall(tmp)
        rb = sh([sys.executable, tool, "--bin", os.path.join(tmp, "TIGER", "bin")])
        m = re.search(r"(\d+) scripts, (\d+) site", rb.stdout)
        n_base = int(m.group(2)) if m else 0
        if rb.returncode == 0 or n_base == 0:
            errs.append(f"{RELEASE1[:7]}: the check reports no site (positive control failed): {rb.stdout[-500:]}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return errs, "FOLLOWUP_HASH_SCAN_OK", f"0 sites here, {n_base} in {RELEASE1[:7]}; {total} test(s) pass here and fail there"


CLAIMS = [r"never types an island as ICE", r"never-types-an-island-as-ice", r"ICE markers are never found",
          r"never finds ICE markers", r"no ICE domain is found", r"TIGER (as installed )?never (reports|types)",
          r"never reports `?ICE1",
          # TIGER's tie-breaking stated as a property of the current code (patch 13 removed it)
          r"vary between runs of identical calling code", r"differ by 1-3 bp between runs of identical",
          r"TIGER breaks ties[^.]{0,120}hash order", r"depends on TIGER's tie-breaking",
          r"the methanogen run is one draw"]
MARKS = ("corrected 2026-10-20", "resolved in the 2026-10-20 release", "resolved 2026-10-20")


def doc_files(ref):
    """{path: text} of the documentation files tracked at ref ('' = the working tree)."""
    ls = git("ls-files") if not ref else git("ls-tree", "-r", "--name-only", ref)
    out = {}
    for f in ls.stdout.split("\n"):
        if not f or f.startswith(("tests/fixtures/", "audit/")):
            continue
        if not (f.endswith((".md", ".patch", ".py", ".sh")) and (f.endswith((".md", ".patch")) or f.startswith("bin/"))
                or os.path.basename(f).startswith("PROVENANCE") or re.match(r"resolutions/[^/]+\.json$", f)):
            continue
        if ref:
            r = git("show", f"{ref}:{f}")
            if r.returncode == 0:
                out[f] = r.stdout
        elif os.path.isfile(os.path.join(REPO, f)):
            out[f] = open(os.path.join(REPO, f), errors="replace").read()
    return out


def units(path, text):
    if path.endswith(".json"):
        import json
        found = []
        def walk(v):
            if isinstance(v, str):
                found.append(v)
            elif isinstance(v, dict):
                for x in v.values():
                    walk(x)
            elif isinstance(v, list):
                for x in v:
                    walk(x)
        try:
            walk(json.loads(text))
        except ValueError:
            return [text]
        return found
    out, cur = [], []
    for line in text.split("\n"):
        if not line.strip() or re.match(r"\s*([-*]|\d+\.|#+)\s", line):
            if cur:
                out.append("\n".join(cur))
            cur = [line] if line.strip() else []
        else:
            cur.append(line)
    if cur:
        out.append("\n".join(cur))
    return out


def claims(ref):
    hits = []
    for f, text in sorted(doc_files(ref).items()):
        for u in units(f, text):
            flat = " ".join(u.split())   # a phrase may be wrapped across lines
            if any(re.search(c, flat, re.I) for c in CLAIMS) and not any(m in flat.lower() for m in MARKS):
                hits.append((f, flat[:140]))
    return hits


def part_docs():
    errs = []
    now, base = claims(""), claims(RELEASE1)
    for f, u in now:
        errs.append(f"{f}: uncorrected claim: {u}")
    if not base:
        errs.append(f"the scan finds no claim in {RELEASE1[:7]} (positive control failed)")
    ch = open(os.path.join(REPO, "CHANGELOG.md")).read()
    rel = re.split(r"\n## ", ch)
    top = rel[1] if len(rel) > 1 else ""
    if "2026-10-20" not in top.split("\n")[0]:
        errs.append("CHANGELOG.md: the newest release is not the 2026-10-20 follow-up: " + top.split("\n")[0][:80])
    for need in (r"patch 13|13-sorted-tie-breaks", r"patch 14|14-ice-protein-search", r"cmp_family_sharing",
                 r"fig_co_03_prevalence"):
        if not re.search(need, top):
            errs.append(f"CHANGELOG.md: the 2026-10-20 release does not mention {need}")
    for f in ("README.md", os.path.join("docs", "output_guide.md")):
        t = open(os.path.join(REPO, f)).read()
        if not re.search(r"PERL_HASH_SEED|perl_hash_seed", t):
            errs.append(f"{f}: no description of the hash-seed guard")
        if not re.search(r"ICE\.hmm[^\n]{0,240}translated genes", t):
            errs.append(f"{f}: no description of the protein-level ICE.hmm search")
    return errs, "FOLLOWUP_DOCS_OK", f"{len(base)} uncorrected claim(s) in {RELEASE1[:7]}, {len(now)} now"


def part_before_after():
    import shutil
    import tempfile
    sys.path.insert(0, os.path.join(REPO, "tools"))
    from before_after_record import digest  # noqa: E402
    from check_run import PIPELINE_PATHS  # noqa: E402
    errs = []
    side = os.path.join(REPO, "docs", "reports", "before_after.inputs.tsv")
    if not os.path.isfile(side):
        return [f"{side}: missing (run tools/before_after_record.py)"], None, ""
    rows = [l.rstrip("\n").split("\t") for l in open(side) if l.strip() and not l.startswith("#")][1:]
    opts = {r[0]: r[1] for r in rows if r[2] != "output"}
    for o, path, dg in rows:
        if dg == "output":
            continue
        p = os.path.join(REPO, path)
        if not os.path.exists(p):
            errs.append(f"{o} {path}: missing"); continue
        if digest(p) != dg:
            errs.append(f"{o} {path}: changed since the report was generated")
    v2 = opts.get("--v2", "")
    if os.path.normpath(v2) != os.path.join("tests", "integration", "runs", "methanogens"):
        errs.append(f"--v2 is {v2!r}, not the harvested methanogen run")
    ri = os.path.join(REPO, v2, "logs", "run_info.tsv")
    kv = dict(l.rstrip("\n").split("\t", 1) for l in open(ri) if "\t" in l) if os.path.isfile(ri) else {}
    c = kv.get("pipeline_commit", "")
    if not re.fullmatch(r"[0-9a-f]{40}", c):
        errs.append(f"{ri}: no pipeline_commit")
    else:
        if c.startswith("7234c7c"):
            errs.append("--v2 is the 7234c7c run of the 2026-10-19 release, not the new harvest")
        if git("merge-base", "--is-ancestor", c, "HEAD").returncode != 0:
            errs.append(f"run commit {c[:12]} is not an ancestor of HEAD")
        changed = git("diff", "--name-only", c, "HEAD", "--", *PIPELINE_PATHS).stdout.split()
        if changed:
            errs.append(f"pipeline paths changed since the run's commit {c[:12]}: {changed[:5]}")
    tmp = tempfile.mkdtemp(dir=os.path.join(REPO, ".."))
    try:
        md, tsv = os.path.join(tmp, "before_after.md"), os.path.join(tmp, "before_after.tsv")
        cmd = [sys.executable, os.path.join("tests", "integration", "before_after.py")]
        for o, p in opts.items():
            cmd += [o, p]
        r = sh(cmd + ["--out", md, "--tsv", tsv])
        if "BEFORE_AFTER_ATTRIBUTED_OK" not in r.stdout:
            errs.append("re-run: " + (r.stdout + r.stderr)[-800:])
        if os.path.isfile(tsv):
            ref = open(os.path.join(REPO, "docs", "reports", "before_after.tsv"), "rb").read()
            new = open(tsv, "rb").read()
            if new != ref:
                errs.append("docs/reports/before_after.tsv differs from the re-run")
            if b"UNATTRIBUTED" in new:
                errs.append("docs/reports/before_after.tsv has UNATTRIBUTED rows")
        if os.path.isfile(md):
            date = re.compile(r"(Generated by `tests/integration/before_after.py` on )\d{4}-\d{2}-\d{2}")
            a = date.sub(r"\1DATE", open(os.path.join(REPO, "docs", "reports", "before_after.md")).read())
            b = date.sub(r"\1DATE", open(md).read())
            if a != b:
                errs.append("docs/reports/before_after.md differs from the re-run (date excepted)")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return errs, "FOLLOWUP_BEFORE_AFTER_OK", f"re-run on {len(opts)} recorded inputs; run commit {c[:7]}"


def not_written(name):
    def f():
        return [f"part {name} is not implemented yet"], None, ""
    return f


PARTS = {"series": part_series, "tie-unit": part_tie_unit, "seed-guard": part_seed_guard, "hash-scan": part_hash_scan,
         "docs": part_docs, "before-after": part_before_after}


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
