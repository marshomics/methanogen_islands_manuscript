#!/usr/bin/env python3
"""Gate oracle for TIGER patch 14 (ice.pl searches ICE.hmm against the island's proteins); leaf-F2:C1-C3.

    python tools/check_ice_validation.py --tests tests/calling/evidence/ice_morty_tests.tsv          ICE_TESTS_OK
    python tools/check_ice_validation.py --aice tests/calling/evidence/ice_aice_validation.tsv       ICE_AICE_OK
    python tools/check_ice_validation.py --negatives tests/calling/evidence/ice_negative_controls.tsv ICE_NEGATIVES_OK

--tests      tests/calling/morty/run_ice_tests.sh output: every test of tests/calling/test_calling_ice.py PASSED in
             mode 'normal' and FAILED with an AssertionError in mode 'baseline' (base RELEASE1; a setup error or any
             other exception does not count); the commit is fresh (an ancestor of HEAD with TIGER/, patches/tiger/,
             the test file and its fixtures unchanged since)
--aice       tools/ice_validation.py collect output, codes 'old' (commit RELEASE1) and 'new' (fresh as above): every
             element of tests/calling/ice_positives.tsv with required=1 is present under both codes with the same
             accession, range and sequence digest, ice.pl ended normally, the old ice.pl reports no RepSAv2 gene and
             the new one at least one, with its best RepSAv2 hit at or below the cutoff (ice.pl's $ICE_EVALUE)
--negatives  tools/ice_validation.py scores output (--max: HMMER's filters off) over the island proteins of the final
             runs: one row per island of each run named in the '# run' provenance lines, the row count equal to the
             islands the harvested run records (tests/integration/runs/<run>/per_genome/*/status.tsv n_islands), all
             rows from the run's pipeline commit, which must be the harvested runs' commit; reports the proteins at
             or below each tabulated cutoff and the best score (the numbers docs/fixes/calling.md cites)
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import csv
import glob
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RELEASE1 = "7e7c0d2a0ddb8a1cd87e4899f77d6c57f565f24c"
ICE_FILES = ["TIGER", os.path.join("patches", "tiger"), os.path.join("tests", "calling", "test_calling_ice.py"),
             os.path.join("tests", "calling", "fixtures", "ice")]
TESTS = ["test_ice_annotates_repsa_on_a_real_aice",
         "test_ice_hmm_is_searched_against_proteins_with_the_documented_cutoff"]


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)


def fresh(commit, paths):
    if git("merge-base", "--is-ancestor", commit, "HEAD").returncode != 0:
        return [f"commit {commit[:12]} is not an ancestor of HEAD"]
    changed = git("diff", "--name-only", commit, "HEAD", "--", *paths).stdout.split()
    return [f"files changed since {commit[:12]} (stale; re-run): {changed[:6]}"] if changed else []


def read(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    prov = [l for l in lines if l.startswith("#")]
    rows = list(csv.DictReader([l for l in lines if not l.startswith("#")], delimiter="\t"))
    return prov, rows


def cutoff():
    m = re.search(r"my \$ICE_EVALUE = '([0-9.eE+-]+)'", open(os.path.join(REPO, "TIGER", "bin", "ice.pl")).read())
    if not m:
        sys.exit("TIGER/bin/ice.pl: $ICE_EVALUE not found")
    return float(m.group(1))


def check_tests(path):
    prov, rows = read(path)
    errs = []
    commits = {r["commit"] for r in rows}
    if len(commits) != 1:
        return [f"{len(commits)} commits in {path}"], ""
    commit = commits.pop()
    errs += fresh(commit, ICE_FILES)
    reasons = []
    for mode, want in (("normal", "PASSED"), ("baseline", "FAILED")):
        got = {r["test"]: r for r in rows if r["mode"] == mode}
        for t in TESTS:
            r = got.get(t)
            if not r or r["outcome"] != want:
                errs.append(f"{mode}: {t} {r['outcome'] if r else 'absent'}, expected {want}")
            elif mode == "baseline":
                why = r.get("reason", "")
                if not why.startswith("AssertionError"):
                    errs.append(f"baseline: {t} failed with {why[:120]!r}, not an AssertionError")
                reasons.append(f"  baseline {t}: {why[:160]}")
        if mode == "baseline" and {r["base"] for r in rows if r["mode"] == mode} != {RELEASE1}:
            errs.append(f"baseline rows do not name base {RELEASE1[:12]}")
    return errs, f"ice tests at {commit[:7]}: {len(TESTS)} pass, and fail with {RELEASE1[:7]}'s ice.pl\n" + "\n".join(reasons)


def check_aice(path):
    prov, rows = read(path)
    errs = []
    _, spec = read(os.path.join(REPO, "tests", "calling", "ice_positives.tsv"))
    required = [s for s in spec if s.get("required") == "1"]
    by = {(r["code"], r["label"]): r for r in rows}
    commits = {c: {r["commit"] for r in rows if r["code"] == c} for c in ("old", "new")}
    if commits["old"] != {RELEASE1}:
        errs.append(f"old rows name {sorted(commits['old'])}, expected {RELEASE1[:12]}")
    if len(commits["new"]) != 1:
        return errs + [f"new rows name {sorted(commits['new'])}"], ""
    new = next(iter(commits["new"]))
    errs += fresh(new, ICE_FILES[:2])
    cut = cutoff()
    lines = []
    for s in required:
        o, n = by.get(("old", s["label"])), by.get(("new", s["label"]))
        if not o or not n:
            errs.append(f"{s['label']}: missing under {'old' if not o else 'new'}")
            continue
        for k in ("accession", "range", "sequence_sha256"):
            if o[k] != n[k]:
                errs.append(f"{s['label']}: {k} differs between old and new")
        if not s["accession"].startswith(o["accession"].split(".")[0]):
            errs.append(f"{s['label']}: accession {o['accession']} is not the spec's {s['accession']}")
        for r, code in ((o, "old"), (n, "new")):
            if r["ice_exit"] != "ok":
                errs.append(f"{s['label']} {code}: ice.pl {r['ice_exit']}")
        if int(o["repsav2_genes"] or 0) != 0:
            errs.append(f"{s['label']}: the old ice.pl reports {o['repsav2_genes']} RepSAv2 gene(s)")
        if int(n["repsav2_genes"] or 0) < 1:
            errs.append(f"{s['label']}: the new ice.pl reports no RepSAv2 gene")
        elif n["repsav2_best_evalue"] == "none" or float(n["repsav2_best_evalue"]) > cut:
            errs.append(f"{s['label']}: best RepSAv2 hit {n['repsav2_best_evalue']} above the cutoff {cut:g}")
        lines.append(f"  {s['label']:16s} RepSAv2 genes {o['repsav2_genes']} -> {n['repsav2_genes']} "
                     f"(best E {n['repsav2_best_evalue']}); ICE genes {o['ice_genes']} -> {n['ice_genes']}; "
                     f"ICE call {o['ice_call']} -> {n['ice_call']}")
    return errs, f"AICE validation: old {RELEASE1[:7]} vs new {new[:7]}, cutoff {cut:g}\n" + "\n".join(lines)


def check_negatives(path):
    prov, rows = read(path)
    errs = []
    runs = [l.split("\t")[1] for l in prov if l.startswith("# run\t")]
    pc = [l.split("\t")[1] for l in prov if l.startswith("# pipeline_commit\t")]
    if not runs or len(pc) != 1:
        return [f"{path}: needs '# run' lines and one '# pipeline_commit' line"], ""
    if any(r.get("mode") != "max" for r in rows):
        errs.append("rows not scored with --max (HMMER filters off)")
    cut = cutoff()
    info = []
    for run in runs:
        st = glob.glob(os.path.join(REPO, "tests", "integration", "runs", run, "per_genome", "*", "status.tsv"))
        if not st:
            errs.append(f"{run}: no harvested run under tests/integration/runs/{run}")
            continue
        expect, commits = 0, set()
        for p in st:
            kv = {r[0]: r[1] for r in csv.reader(open(p), delimiter="\t") if len(r) >= 2}
            commits.add(kv.get("pipeline_commit", ""))
            if kv.get("n_islands", "").isdigit():
                expect += int(kv["n_islands"])
        got = [r for r in rows if r["label"] == run]
        if len(got) != expect:
            errs.append(f"{run}: {len(got)} island rows, the harvested run has {expect} islands")
        if commits != {pc[0]}:
            errs.append(f"{run}: harvested at {sorted(c[:7] for c in commits)}, scores name {pc[0][:7]}")
        n_cut = sum(int(r[f"n_le_{c}"]) for r in got for c in ["1e-5"] if f"n_le_{c}" in r)
        best = min((float(r["best_evalue"]) for r in got if r["best_evalue"] != "none"), default=None)
        info.append(f"  {run:14s} islands {len(got)}, proteins {sum(int(r['proteins']) for r in got)}, "
                    f"at E<=1e-5: {n_cut}, best E {best if best is not None else 'none'}")
    return errs, f"negative controls at {pc[0][:7]} (cutoff {cut:g})\n" + "\n".join(info)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--tests"); g.add_argument("--aice"); g.add_argument("--negatives")
    a = ap.parse_args()
    if a.tests:
        (errs, info), tok = check_tests(a.tests), "ICE_TESTS_OK"
    elif a.aice:
        (errs, info), tok = check_aice(a.aice), "ICE_AICE_OK"
    else:
        (errs, info), tok = check_negatives(a.negatives), "ICE_NEGATIVES_OK"
    print(info)
    if errs:
        print("\n".join(errs[:40]))
        sys.exit(1)
    print(tok)


if __name__ == "__main__":
    main()
