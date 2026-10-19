#!/usr/bin/env python3
"""Gate oracle for the Calling leaf's morty runs.

    python tools/check_calling_evidence.py [--head HEAD]

Each scenario below must have tests/calling/evidence/<scenario>.tsv: two columns key<TAB>value with at least
'scenario', 'pipeline_commit' (the git commit of the code that ran), 'result' (PASS or FAIL) and the
scenario's own keys. A scenario passes only if result is PASS, every listed condition holds on the recorded
values, the commit is an ancestor of --head and no Calling-owned file changed between that commit and --head.
Prints CALLING_EVIDENCE_OK when all scenarios pass.
"""
import argparse
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_leaf  # noqa: E402


def _int(x):
    try:
        return int(str(x).strip())
    except ValueError:
        return None


def ratio_full(v):
    try:
        a, b = str(v).split("/")
        return int(a) == int(b) and int(b) > 0
    except ValueError:
        return False


# scenario -> (findings, description, [(key, condition text, predicate)])
SCENARIOS = {
    "S01_nrc1_reference_island": (["L06", "CC-06"], "H. salinarum NRC-1 (-t A, complete) still yields the reference "
        "Islander+TIGER island at NC_002607.1:748843-755584 (output_guide example)",
        [("status", "== ok", lambda v: v == "ok"), ("reference_island_found", "== yes", lambda v: v == "yes"),
         ("called_coords", "recorded", lambda v: bool(v))]),
    "S02_ecoli_mg1655_sites": (["L06"], "E. coli MG1655 (-t B) islands at the five sites found in the October test "
        "(thrW, argU, ydfJ, argW, eutA) are still called (>=80% reciprocal overlap)",
        [("expected_sites_found", "k/k with k>0", ratio_full)]),
    "S03_relative_output_dir": (["L10"], "a run with relative -i/-o paths calls the same islands as with absolute paths",
        [("run_rc", "== 0", lambda v: _int(v) == 0), ("n_islands_relative", "> 0", lambda v: (_int(v) or 0) > 0),
         ("same_as_absolute", "== yes", lambda v: v == "yes")]),
    "S04_missing_perl_module": (["L12"], "preflight refuses to start when IPC::Run3 cannot be loaded",
        [("preflight_rc", "!= 0", lambda v: _int(v) not in (None, 0)),
         ("message_names_module", "== yes", lambda v: v == "yes")]),
    "S05_islander_failure_propagates": (["CC-08", "L12"], "a failure inside islander.pl (annotation step) gives "
        "rc_islander != 0, genome outcome 'failed', driver exit != 0",
        [("rc_islander", "!= 0", lambda v: _int(v) not in (None, 0)), ("outcome", "== failed", lambda v: v == "failed"),
         ("run_rc", "!= 0", lambda v: _int(v) not in (None, 0))]),
    "S06_zero_island_genome": (["L01"], "a genome without islands completes with done-marker outcome no_islands and an "
        "empty islesFinal.gff, and is skipped on restart (the genome-table side is checked in the integration runs)",
        [("outcome", "== no_islands", lambda v: v == "no_islands"), ("islesFinal_rows", "== 0", lambda v: _int(v) == 0),
         ("restart_skipped", "== yes", lambda v: v == "yes")]),
    "S07_gz_input_leave_one_out": (["L04"], "with gzipped inputs the query genome is excluded from its own reference DB",
        [("query_excluded_from_db", "== yes", lambda v: v == "yes"), ("n_db_members", "> 0", lambda v: (_int(v) or 0) > 0)]),
    "S08_origin_spanning_island": (["L06"], "NRC-1 rotated so the reference island spans the origin: intact mode misses "
        "it, circleOrigin (chosen by --tiger-mode auto with --assembly-info circular=Y) recovers it",
        [("intact_found", "== no", lambda v: v == "no"), ("circleOrigin_found", "== yes", lambda v: v == "yes"),
         ("auto_mode", "== circleOrigin", lambda v: v == "circleOrigin")]),
    "S09_contig_split_island": (["L06"], "NRC-1 split inside the reference island into two contigs: intact misses it, "
        "cross (chosen by auto for drafts) recovers it",
        [("intact_found", "== no", lambda v: v == "no"), ("cross_found", "== yes", lambda v: v == "yes"),
         ("auto_mode", "== cross", lambda v: v == "cross")]),
    "S10_plasmid_replicon_islands_kept": (["L05", "CC-34"], "an island on a replicon typed as plasmid via "
        "--assembly-info is kept by resolve3 and its replicon type is recorded",
        [("plm_island_kept", "== yes", lambda v: v == "yes"), ("replicon_type_recorded", "== yes", lambda v: v == "yes")]),
    "S11_failed_list_reset": (["CC-00"], "a re-run does not carry stale failed.list entries",
        [("stale_entries_after_rerun", "== 0", lambda v: _int(v) == 0)]),
    "S12_reblast_threads": (["L13"], "--reblast completes with --reblast-threads 1 next to -j > 1",
        [("reblast_rc", "== 0", lambda v: _int(v) == 0), ("jobs", ">= 2", lambda v: (_int(v) or 0) >= 2),
         ("seconds", "< 1800", lambda v: _int(v) is not None and 0 <= _int(v) < 1800)]),  # 0 s is a measurement
    "S13_preflight_versions": (["L12"], "preflight checks every required tool and writes logs/versions.tsv",
        [("missing_tools", "== none", lambda v: v == "none"), ("versions_rows", ">= 10", lambda v: (_int(v) or 0) >= 10)]),
    "S14_sge_batch_runner": (["CC-26"], "the SGE runner generated by cluster/make_tiger_batches.py calls "
        "bin/run_one_genome.sh and keeps TIGER calls",
        [("uses_run_one_genome", "== yes", lambda v: v == "yes"), ("outcome", "in ok,no_islands",
                                                                 lambda v: v in ("ok", "no_islands")),
         ("tiger_calls_kept", "== yes", lambda v: v == "yes")]),
}


def read_kv(path):
    kv = {}
    with open(path, errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#") or "\t" not in line:
                continue
            k, v = line.split("\t", 1)
            if k == "key":
                continue
            kv[k.strip()] = v.strip()
    return kv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--head", default="HEAD")
    a = ap.parse_args()
    head = check_leaf.git("rev-parse", a.head).strip()
    owned_paths = [p for p in check_leaf.git("ls-tree", "-r", "--name-only", head).split()
                   if check_leaf.owned(p, "calling") and not p.startswith("tests/calling/evidence/")]
    errs = []
    for sc, (ids, desc, conds) in SCENARIOS.items():
        fp = os.path.join(REPO, "tests", "calling", "evidence", f"{sc}.tsv")
        if not os.path.exists(fp):
            errs.append(f"{sc} ({','.join(ids)}): evidence file missing - {desc}")
            continue
        kv = read_kv(fp)
        if kv.get("scenario") != sc:
            errs.append(f"{sc}: 'scenario' is {kv.get('scenario')!r}")
        if kv.get("result") != "PASS":
            errs.append(f"{sc}: result is {kv.get('result')!r}")
        for key, text, pred in conds:
            if key not in kv:
                errs.append(f"{sc}: key {key!r} missing")
            elif not pred(kv[key]):
                errs.append(f"{sc}: {key}={kv[key]!r} fails condition {text}")
        c = kv.get("pipeline_commit", "")
        if not c or c == "unknown":
            errs.append(f"{sc}: no pipeline_commit")
            continue
        try:
            check_leaf.git("merge-base", "--is-ancestor", c, head)
        except RuntimeError:
            errs.append(f"{sc}: commit {c} is not an ancestor of {a.head}")
            continue
        changed = check_leaf.git("diff", "--name-only", c, head, "--", *owned_paths).split()
        if changed:
            errs.append(f"{sc}: stale - Calling files changed after {c[:10]}: {changed[:4]}")
    if errs:
        print(f"CALLING_EVIDENCE: {len(errs)} problem(s)")
        for e in errs:
            print(" -", e)
        sys.exit(1)
    print(f"{len(SCENARIOS)} scenarios verified at {head[:10]}")
    print("CALLING_EVIDENCE_OK")


if __name__ == "__main__":
    main()
