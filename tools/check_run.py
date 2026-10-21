#!/usr/bin/env python3
"""Gate oracle I1/I2: a recorded pipeline run on morty completed on the current code.

    python tools/check_run.py --run controls|methanogens [--root tests/integration/runs]

Evidence: <root>/<name>/ as produced on morty by tools/run_recorded.sh (logs/run_info.tsv) and
tools/harvest_run.sh (copies plus MANIFEST.sha256). 'controls' = runs controls_bact (4 E. coli, -t B) and
controls_arch (3 H. salinarum, -t A); 'methanogens' = run methanogens (the 73 June genomes, -t A, June module set).

Checks per run
  integrity   every harvested file matches MANIFEST.sha256 (computed on morty); no unlisted files
  freshness   run_info names a 40-hex pipeline_commit that is an ancestor of HEAD, the morty tree had no tracked
              changes, and no pipeline file (driver, bin/, TIGER/, patches/, cluster/, hmms/, refs/, setup.sh,
              environment*.yml) changed between that commit and HEAD
  command     exit_code 0; -t matches; every required module flag present; every module flag in the command maps
              to the step(s) it must produce (an unmapped flag fails: no silent pass)
  steps       logs/steps.tsv has the contract header; statuses within the allowed set (controls: OK or
              NOT_APPLICABLE, core steps OK; methanogens: OK for the core and the June modules, OK or NOT_APPLICABLE
              for modules beyond the June set); each requested module produced its step(s); no step ran with
              dropped contract options and logs/versions.tsv records no script skew
  genomes     logs/genomes.list = the expected genome set; one done marker per genome with the contract keys in
              order, the run's pipeline_commit, outcome ok|no_islands, all rc 0, n_islands consistent with the
              outcome; genome table one row per listed genome, status = marker outcome, contract columns present,
              n_islands + n_rejected = marker n_islands (islesFinal rows), QC-passing island_calls rows =
              n_islands; marker 'ok' with table 'no_islands' only when every island was rejected
  islands     (controls) every reference island in tools/run_expectations/controls_islands.tsv overlapped by a
              called island on the same contig with reciprocal overlap >= its threshold; recall of all baseline
              calls is printed for the manual review
Prints RUN_CONTROLS_OK / RUN_METHANOGENS_OK and exits 0 only when every check passes.
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import csv
import hashlib
import os
import re
import shlex
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECT = os.path.join(REPO, "tools", "run_expectations")
PIPELINE_PATHS = ["run_pipeline.sh", "setup.sh", "bin", "cluster", "TIGER", "patches", "hmms", "refs",
                  "environment.yml", "environment-mge.yml", "environment-annotation.yml"]
MARKER_KEYS = ["gid", "input", "tax", "nickname", "tiger_mode", "rc_islander", "rc_tiger", "rc_resolve",
               "rc_typing", "n_islands", "outcome", "finished_at", "pipeline_commit"]
STEPS_HEADER = ["step", "status", "rc", "reason", "seconds"]
STEP_STATUSES = {"OK", "FAILED", "SKIPPED", "NOT_APPLICABLE"}
GENOME_TABLE_COLS = ["genome", "status", "n_islands", "n_contigs", "n50_bp", "tiger_mode"]
# Module flag -> step name(s) the driver logs for it in logs/steps.tsv.  Confirmed against run_pipeline.sh
# after the Calling leaf merged (tests/common/test_gate_tools.py::test_check_run_step_map_matches_driver).
FLAG_STEPS = {
    "--reblast": ["reblast"],
    "--cluster-islands": ["cluster", "family_occupancy"],   # family_occupancy needs --reblast too (both in every run)
    "--classify-mge": ["mge_screen", "classify_mge", "archaeal_replication"],   # archaeal_replication: OK for -t A,
                                                                               # NOT_APPLICABLE for -t B/M/G
    "--defensefinder": ["defense"],
    "--replication-arcogs": ["replication_arcogs", "replication_arcogs_search"],  # _search: before classify_mge,
                                                                                 # -t A with --classify-mge only
    "--annotate-cargo": ["annotate_cargo"],
    "--tree": ["tree"],
    "--compare": ["compare", "adaptive_cargo"],
    "--rda": ["rda"],
    "--betadiv": ["betadiv"],
    "--phylo": ["phylo"],
    "--crispr": ["crispr"],
    "--extra-analyses": ["marker_sensitivity", "genome_ecology", "mge_cooccurrence"],
}
CORE_STEPS = ["preflight", "calling", "collect", "plots"]
# steps the driver records only in special cases: refdb/refdb_coverage with --ref-meta, cluster_outputs when
# cluster_islands.py exits 0 without its tables, phylo_signal with --phylo and --extra-analyses
CONDITIONAL_STEPS = ["refdb", "refdb_coverage", "cluster_outputs", "phylo_signal"]
JUNE_FLAGS = ["--reblast", "--compare", "--cluster-islands", "--classify-mge", "--rda", "--betadiv", "--crispr",
              "--defensefinder", "--replication-arcogs"]
CONTROL_FLAGS = JUNE_FLAGS + ["--annotate-cargo", "--extra-analyses"]
ECOLI = ["GCF_000005845.2_ASM584v2", "GCF_000007445.1_ASM744v1", "GCF_000008865.2_ASM886v2", "GCF_000013305.1_ASM1330v1"]
HSAL = ["GCF_000006805.1_ASM680v1", "GCF_000069025.1_ASM6902v1", "GCF_004799605.1_ASM479960v1"]


def june_genomes():
    p = os.path.join(REPO, "tests", "fixtures", "june", "output", "logs", "genomes.list")
    return sorted(gid_of(x) for x in open(p).read().split())


def gid_of(path):
    b = os.path.basename(path.strip())
    b = re.sub(r"\.gz$", "", b)
    return re.sub(r"\.(fna|fa|fasta|fas)$", "", b)


RUNS = {
    "controls": [dict(name="controls_bact", tax="B", genomes=sorted(ECOLI), flags=CONTROL_FLAGS,
                      allowed={"OK", "NOT_APPLICABLE"}, references=True),
                 dict(name="controls_arch", tax="A", genomes=sorted(HSAL), flags=CONTROL_FLAGS,
                      allowed={"OK", "NOT_APPLICABLE"}, references=True)],
    "methanogens": [dict(name="methanogens", tax="A", genomes=None, flags=JUNE_FLAGS + ["--allow-missing-metadata"],
                         allowed={"OK"}, optional_allowed={"OK", "NOT_APPLICABLE"}, references=False,
                         outdir_suffix="output_v2")],
}


def git(*a, check=True):
    p = subprocess.run(["git", *a], cwd=REPO, capture_output=True, text=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"git {' '.join(a)}: {p.stderr.strip()}")
    return p


def read_kv(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    if not lines or lines[0] != "key\tvalue":
        raise ValueError(f"{os.path.basename(path)}: header is not 'key<TAB>value'")
    keys, d = [], {}
    for ln in lines[1:]:
        k, _, v = ln.partition("\t")
        keys.append(k)
        d[k] = v
    return keys, d


def read_tsv(path):
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames or [], list(rd)


def check_integrity(d):
    errs = []
    mf = os.path.join(d, "MANIFEST.sha256")
    if not os.path.exists(mf):
        return ["MANIFEST.sha256 missing"]
    listed = {}
    for ln in open(mf):
        if ln.strip():
            h, p = ln.rstrip("\n").split(None, 1)
            listed[p.lstrip("*")] = h
    on_disk = set()
    for base, _, files in os.walk(d):
        for f in files:
            rel = os.path.relpath(os.path.join(base, f), d)
            if rel != "MANIFEST.sha256":
                on_disk.add(rel)
    if on_disk - set(listed):
        errs.append(f"files not in the morty manifest: {sorted(on_disk - set(listed))[:5]}")
    for p, h in listed.items():
        fp = os.path.join(d, p)
        if not os.path.exists(fp):
            errs.append(f"manifest file missing locally: {p}")
        elif hashlib.sha256(open(fp, "rb").read()).hexdigest() != h:
            errs.append(f"checksum mismatch: {p}")
    return errs


def check_fresh(info):
    errs = []
    c = info.get("pipeline_commit", "")
    if not re.fullmatch(r"[0-9a-f]{40}", c):
        return [f"pipeline_commit {c!r} is not a full commit id"]
    if info.get("tracked_changes") != "0":
        errs.append(f"morty tree had {info.get('tracked_changes')} tracked change(s) when the run started")
    if git("merge-base", "--is-ancestor", c, "HEAD", check=False).returncode != 0:
        return errs + [f"run commit {c[:10]} is not an ancestor of HEAD"]
    changed = git("diff", "--name-only", c, "HEAD", "--", *PIPELINE_PATHS).stdout.split()
    if changed:
        errs.append(f"pipeline files changed since the run commit {c[:10]} (stale; re-run): {changed[:6]}")
    return errs


def command_flags(cmd):
    toks = shlex.split(cmd)
    return toks, {t for t in toks if t.startswith("--")}


def check_command(spec, info):
    errs = []
    if info.get("exit_code") != "0":
        errs.append(f"driver exit code {info.get('exit_code')}")
    toks, flags = command_flags(info.get("command", ""))
    if "-t" not in toks or toks[toks.index("-t") + 1] != spec["tax"]:
        errs.append(f"command does not run -t {spec['tax']}")
    for f in spec["flags"]:
        if f not in flags:
            errs.append(f"required flag {f} not in the command")
    if spec.get("outdir_suffix") and not info.get("outdir", "").rstrip("/").endswith(spec["outdir_suffix"]):
        errs.append(f"outdir {info.get('outdir')!r} is not ...{spec['outdir_suffix']}")
    module_flags = sorted(f for f in flags if f in set(CONTROL_FLAGS) | set(JUNE_FLAGS) | set(FLAG_STEPS))
    unmapped = [f for f in module_flags if f not in FLAG_STEPS]
    if unmapped:
        errs.append(f"no step mapping for module flag(s) {unmapped} (tools/check_run.py FLAG_STEPS)")
    return errs, module_flags


def check_steps(spec, d, module_flags):
    errs = []
    p = os.path.join(d, "logs", "steps.tsv")
    if not os.path.exists(p):
        return ["logs/steps.tsv missing"]
    cols, rows = read_tsv(p)
    if cols != STEPS_HEADER:
        errs.append(f"steps.tsv header {cols} != {STEPS_HEADER}")
    # a step is optional when every module flag that produces it is outside the run's required flags; optional
    # steps may also be NOT_APPLICABLE where the spec says so (e.g. marker sensitivity without source-clade hosts)
    producers = {}
    for f, steps in FLAG_STEPS.items():
        for st in steps:
            producers.setdefault(st, set()).add(f)
    required = set(spec["flags"])
    seen = {}
    for r in rows:
        st = r.get("step")
        seen.setdefault(st, []).append(r.get("status"))
        optional = st in producers and not (producers[st] & required)
        allowed = spec.get("optional_allowed", spec["allowed"]) if optional else spec["allowed"]
        if r.get("status") not in STEP_STATUSES:
            errs.append(f"step {st}: unknown status {r.get('status')!r}")
        elif r.get("status") not in allowed:
            errs.append(f"step {st}: {r.get('status')} (rc {r.get('rc')}; {r.get('reason')})")
        if "MI_ALLOW_SCRIPT_SKEW" in (r.get("reason") or ""):
            errs.append(f"step {st} ran with dropped contract options ({r.get('reason')})")
    for s in CORE_STEPS:
        if seen.get(s) != ["OK"]:
            errs.append(f"core step {s}: {seen.get(s)}")
    for f in module_flags:
        for s in FLAG_STEPS.get(f, []):
            if s not in seen:
                errs.append(f"{f} requested but no '{s}' step logged")
    vp = os.path.join(d, "logs", "versions.tsv")
    if os.path.exists(vp) and "skew allowed" in open(vp, errors="replace").read():
        errs.append("logs/versions.tsv records script skew (MI_ALLOW_SCRIPT_SKEW=1): not a run of the merged contract")
    return errs


def check_genomes(spec, d, info):
    errs = []
    want = spec["genomes"] if spec["genomes"] is not None else june_genomes()
    gl = os.path.join(d, "logs", "genomes.list")
    listed = sorted(gid_of(x) for x in open(gl).read().split()) if os.path.exists(gl) else []
    if listed != sorted(want):
        errs.append(f"genomes.list has {len(listed)} genomes; expected {len(want)} "
                    f"(missing {sorted(set(want) - set(listed))[:4]}, extra {sorted(set(listed) - set(want))[:4]})")
    markers = {}
    for gid in listed:
        p = os.path.join(d, "per_genome", gid, "status.tsv")
        if not os.path.exists(p):
            errs.append(f"{gid}: no done marker")
            continue
        try:
            keys, m = read_kv(p)
        except ValueError as e:
            errs.append(f"{gid}: {e}")
            continue
        if keys != MARKER_KEYS:
            errs.append(f"{gid}: marker keys {keys} != contract order")
        markers[gid] = m
        if m.get("gid") != gid:
            errs.append(f"{gid}: marker gid {m.get('gid')!r}")
        if m.get("pipeline_commit") != info.get("pipeline_commit"):
            errs.append(f"{gid}: marker commit {m.get('pipeline_commit', '')[:10]} != run commit")
        if m.get("tax") != spec["tax"]:
            errs.append(f"{gid}: tax {m.get('tax')!r} != {spec['tax']}")
        if m.get("tiger_mode") not in ("intact", "circleOrigin", "cross"):
            errs.append(f"{gid}: tiger_mode {m.get('tiger_mode')!r}")
        if any(m.get(k) != "0" for k in ("rc_islander", "rc_tiger", "rc_resolve", "rc_typing")):
            errs.append(f"{gid}: non-zero step rc {[m.get(k) for k in ('rc_islander', 'rc_tiger', 'rc_resolve', 'rc_typing')]}")
        n = m.get("n_islands", "")
        if not n.isdigit():
            errs.append(f"{gid}: n_islands {n!r}")
        elif m.get("outcome") != ("ok" if int(n) > 0 else "no_islands"):
            errs.append(f"{gid}: outcome {m.get('outcome')!r} with n_islands {n}")
    gt = os.path.join(d, "results", "island_summary_per_genome.tsv")
    if not os.path.exists(gt):
        return errs + ["genome table results/island_summary_per_genome.tsv missing"]
    cols, rows = read_tsv(gt)
    miss = [c for c in GENOME_TABLE_COLS if c not in cols]
    if miss:
        errs.append(f"genome table lacks columns {miss}")
    by = {r.get("genome"): r for r in rows}
    if sorted(by) != listed or len(rows) != len(listed):
        errs.append(f"genome table has {len(rows)} rows for {len(listed)} listed genomes")
    ic = os.path.join(d, "results", "island_calls.tsv")
    calls = read_tsv(ic)[1] if os.path.exists(ic) else []
    per = {}
    for r in calls:
        if str(r.get("qc_pass", "1")).strip() in ("1", "True", "true", "yes", ""):
            per[r.get("genome")] = per.get(r.get("genome"), 0) + 1
    for gid, m in markers.items():
        r = by.get(gid, {})
        n_marker = int(m["n_islands"]) if str(m.get("n_islands", "")).isdigit() else None
        n_tab = _intish(r.get("n_islands")) or 0
        n_rej = _intish(r.get("n_rejected")) or 0
        st, oc = r.get("status"), m.get("outcome")
        # marker n_islands counts islesFinal.gff rows (rejects included); the genome table counts QC-passing islands
        if not (st == oc or (oc == "ok" and st == "no_islands" and n_tab == 0 and n_rej > 0)):
            errs.append(f"{gid}: genome table status {st!r} vs marker outcome {oc!r} (n_islands {n_tab}, rejected {n_rej})")
        if n_marker is not None and n_tab + n_rej != n_marker:
            errs.append(f"{gid}: genome table n_islands {n_tab} + n_rejected {n_rej} != marker n_islands {n_marker}")
        if per.get(gid, 0) != n_tab:
            errs.append(f"{gid}: {per.get(gid, 0)} QC-passing rows in island_calls.tsv != genome table n_islands {n_tab}")
    return errs


def _intish(v):
    try:
        return int(float(str(v).strip()))
    except (TypeError, ValueError):
        return None


def overlap(a0, a1, b0, b1):
    a0, a1, b0, b1 = min(a0, a1), max(a0, a1), min(b0, b1), max(b0, b1)
    ov = max(0, min(a1, b1) - max(a0, b0) + 1)
    return min(ov / (a1 - a0 + 1), ov / (b1 - b0 + 1))


def check_references(d, genomes):
    errs = []
    _, calls = read_tsv(os.path.join(d, "results", "island_calls.tsv"))
    _, refs = read_tsv(os.path.join(EXPECT, "controls_islands.tsv"))
    _, base = read_tsv(os.path.join(EXPECT, "controls_baseline_calls.tsv"))

    def best(gid, contig, s, e):
        b = 0.0
        for c in calls:
            if c.get("genome") == gid and c.get("replicon") == contig:
                b = max(b, overlap(int(c["start"]), int(c["end"]), s, e))
        return b
    for r in refs:
        if r["gid"] not in genomes:
            continue
        ov = best(r["gid"], r["contig"], int(r["start"]), int(r["end"]))
        if ov < float(r["min_reciprocal_overlap"]):
            errs.append(f"reference island {r['gid']} {r['contig']}:{r['start']}-{r['end']} not called "
                        f"(best reciprocal overlap {ov:.2f})")
    rec = [best(b["gid"], b["contig"], int(b["start"]), int(b["end"])) >= 0.5 for b in base if b["gid"] in genomes]
    print(f"  baseline-call recall (reciprocal overlap >= 0.5): {sum(rec)}/{len(rec)}; "
          f"islands called now: {sum(1 for c in calls if c.get('genome') in genomes)}")
    return errs


def check_one(spec, root):
    d = os.path.join(root, spec["name"])
    if not os.path.isdir(d):
        return [f"no evidence directory {os.path.relpath(d, REPO)}"]
    errs = check_integrity(d)
    try:
        _, info = read_kv(os.path.join(d, "logs", "run_info.tsv"))
    except (OSError, ValueError) as e:
        return errs + [f"run_info: {e}"]
    if info.get("run") != spec["name"]:
        errs.append(f"run_info names run {info.get('run')!r}")
    errs += check_fresh(info)
    e2, module_flags = check_command(spec, info)
    errs += e2
    errs += check_steps(spec, d, module_flags)
    errs += check_genomes(spec, d, info)
    if spec["references"] and os.path.exists(os.path.join(d, "results", "island_calls.tsv")):
        errs += check_references(d, set(spec["genomes"]))
    return errs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, choices=sorted(RUNS))
    ap.add_argument("--root", default=os.path.join("tests", "integration", "runs"))
    a = ap.parse_args()
    root = a.root if os.path.isabs(a.root) else os.path.join(REPO, a.root)
    bad = False
    for spec in RUNS[a.run]:
        print(f"[{spec['name']}]")
        errs = check_one(spec, root)
        for e in errs:
            print("  FAIL:", e)
        bad |= bool(errs)
    if not FLAG_STEPS or not CORE_STEPS:
        print("FAIL: step map not configured (FLAG_STEPS / CORE_STEPS empty)")
        bad = True
    if bad:
        sys.exit(1)
    print(f"RUN_{a.run.upper()}_OK")


if __name__ == "__main__":
    main()
