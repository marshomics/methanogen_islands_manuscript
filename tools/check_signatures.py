#!/usr/bin/env python3
"""Gate oracle I3: every must-fix signature is absent from the regenerated outputs.

    python tools/check_signatures.py [--root tests/integration/runs] [--inputs DIR] [--report TSV] [--keep DIR]

Sections (each signature must be DETECTED before and ABSENT after; NOT_MEASURABLE on either side fails):
  A  20 output-visible signatures (tools/signatures.py). before: the June output tables (tests/fixtures/june/output,
     baseline scripts). after: the harvested regenerated run <root>/methanogens (tools/harvest_run.sh). Signatures
     drawn in figures (DC-03, DC-04) are read from a re-render: the fixed defense_islands.py on the harvested inputs
     under tools/figprobe.py, valid only if every regenerated table equals the harvested one.
  B  extra-analysis signatures EA-00/01/02/06/12/13/14/15 (tools/ea_signatures.py). before: the baseline scripts on
     the June tables (probes A and B of tools/offline_regression.py). after: the fixed scripts re-run under
     tools/figprobe.py on the harvested classifier outputs with the run's recorded settings, valid only if every
     regenerated table equals the harvested results/extra_analyses tables.
  C  calling signatures L10, CC-08, CC-26 (latent in the June outputs: the June run used absolute paths, no Islander
     sub-command failed and the cluster path was not used). Matched pairs from tests/integration/latent_calling.sh:
     the same trigger, inputs and database run on the original tree (ff68960, modes from the June tree, content
     identical to it) and on the current tree; one judge per signature reads both sides (<root>/latent_calling).
  D  DC-27 (cargo DefenseFinder parser): baseline vs fixed parser on the control run's DefenseFinder output (pending
     until recorded).
--inputs: the June DefenseFinder table, GFFs and assemblies (as tools/offline_regression.py).
Prints SIGNATURES_ABSENT_OK, else 'signatures not absent: ...' with the failing rows.
"""
import argparse
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_run as R  # noqa: E402
import ea_signatures as E  # noqa: E402
import offline_regression as O  # noqa: E402
import signatures as S  # noqa: E402

RUNS = os.path.join(REPO, "tests", "integration", "runs")
OUTPUT_VISIBLE = list(S.DETECTORS)
DEF_DIR = "results/defense_islands"
EA_DIR = "results/extra_analyses"


# A re-render runs here, the harvested run on morty: floating-point results differ in the last digits between hosts
# (BLAS builds, libm; the methanogen re-render differs by <= 2.3e-14 relative). Numeric cells therefore compare within
# RTOL/ATOL; text cells, headers and row counts must be identical. Tables equal only within tolerance are listed.
RTOL, ATOL = 1e-9, 1e-12
WITHIN_TOLERANCE = []
# Statistics that are the end point of an iterative fit at a parameter boundary: on under-dispersed counts the
# negative-binomial dispersion goes to 0, so the NB-vs-Poisson likelihood-ratio statistic is zero up to the
# optimiser's tolerance and its boundary p-value 0.5 * P(chi2_1 > LR) ~ 0.5 - 0.4 * sqrt(LR) is ~0.5; their digits
# differ between hosts (methanogen re-render: LR 1.4e-6 vs 4.6e-6, p 0.4995 vs 0.4991). Such a cell matches when both
# values are at the boundary (LR <= 1e-4, i.e. p >= 0.495); off the boundary RTOL/ATOL apply.
BOUNDARY_COLS = {"nb_vs_poisson_lr": lambda v: 0 <= v <= 1e-4, "nb_vs_poisson_p": lambda v: 0.495 <= v <= 0.5}
BOUNDARY_MATCHES = set()


def _cell_equal(x, y, col=None):
    if x == y:
        return True
    try:
        a, b = float(x), float(y)
    except ValueError:
        return False
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    if abs(a - b) <= ATOL + RTOL * abs(b):
        return True
    at_boundary = BOUNDARY_COLS.get(col)
    if at_boundary and at_boundary(a) and at_boundary(b):
        BOUNDARY_MATCHES.add(col)
        return True
    return False


def _table_diff(pa, pb):
    """None if the tables are equal (bytes, or cell by cell within RTOL/ATOL), else the first difference."""
    with open(pa, "rb") as x, open(pb, "rb") as y:
        if x.read() == y.read():
            return None
    la = [ln.rstrip("\n").split("\t") for ln in open(pa, encoding="utf-8")]
    lb = [ln.rstrip("\n").split("\t") for ln in open(pb, encoding="utf-8")]
    if not la or not lb or la[0] != lb[0]:
        return "header differs"
    if len(la) != len(lb):
        return f"{len(la) - 1} rows regenerated vs {len(lb) - 1} harvested"
    for i, (ra, rb) in enumerate(zip(la, lb)):
        if len(ra) != len(rb):
            return f"row {i}: {len(ra)} vs {len(rb)} fields"
        for col, x, y in zip(la[0], ra, rb):
            if not _cell_equal(x, y, col):
                return f"row {i} column {col}: {x!r} regenerated vs {y!r} harvested"
    return None


def _identical(a_dir, b_dir, names=None):
    """Compare the TSVs of two directories (b = harvested reference): identical headers, row counts and text cells,
    numeric cells within RTOL/ATOL. Returns a list of differences; tables equal only within tolerance are recorded
    in WITHIN_TOLERANCE."""
    diffs = []
    names = names or sorted(f for f in os.listdir(b_dir) if f.endswith(".tsv"))
    for f in names:
        pa, pb = os.path.join(a_dir, f), os.path.join(b_dir, f)
        if not os.path.exists(pa):
            diffs.append(f"{f}: not regenerated")
            continue
        d = _table_diff(pa, pb)
        if d:
            diffs.append(f"{f}: differs ({d})")
        else:
            with open(pa, "rb") as x, open(pb, "rb") as y:
                if x.read() != y.read():
                    WITHIN_TOLERANCE.append(os.path.join(os.path.basename(os.path.normpath(b_dir)), f))
    return diffs


def overlay(run, dest):
    """A material directory that links the harvested run read-only and can hold recorded figures."""
    os.makedirs(dest)
    for x in os.listdir(run):
        os.symlink(os.path.join(run, x), os.path.join(dest, x))
    os.makedirs(os.path.join(dest, "figprobe"))
    return dest


def local_genome_list(run, fna, dest):
    gl = [x for x in open(os.path.join(run, "logs", "genomes.list")).read().split() if x]
    loc = [os.path.join(fna, os.path.basename(x)) for x in gl]
    miss = [x for x in loc if not os.path.exists(x)]
    with open(dest, "w") as fh:
        fh.write("\n".join(loc) + "\n")
    return miss


def rerender_defense(run, inp, mat, work):
    """Re-run the fixed defense_islands.py on the harvested inputs under figprobe; [] when the regenerated tables
    equal the harvested ones, else the problems."""
    res = os.path.join(run, "results")
    if not os.path.isdir(os.path.join(run, DEF_DIR)):
        return ["harvest has no results/defense_islands"]
    out = os.path.join(work, "defense_rerender")
    gl = os.path.join(work, "genomes.local.list")
    miss = local_genome_list(run, inp["fna"], gl)
    if miss:
        return [f"{len(miss)} assemblies of logs/genomes.list missing under {inp['fna']}"]
    args = [os.path.join(REPO, "bin", "defense_islands.py"), "--defensefinder", inp["df"], "--gff-dir", inp["gff"],
            "--island-calls", os.path.join(res, "island_calls.tsv"),
            "--island-classification", os.path.join(res, "island_mge_analysis", "island_mge_classification.tsv"),
            "--genome-table", os.path.join(res, "island_summary_per_genome.tsv"),
            "--replicon-summary", os.path.join(res, "replicon_summary.tsv"), "--genome-list", gl,
            "--group-cols", "species,location", "--metadata", O.META, "--allow-missing-metadata", "--outdir", out]
    fam = os.path.join(res, "families", "island_families.tsv")
    if os.path.exists(fam):
        args += ["--families", fam]
    steps = []
    O.run(steps, "defense_islands", args, REPO, os.path.join(mat, "figprobe", "defense_islands.json"))
    if steps[0]["rc"] != 0:
        return [f"defense re-render failed rc={steps[0]['rc']}: {steps[0]['stderr'][-300:]}"]
    return [f"defense re-render: {d}" for d in _identical(out, os.path.join(run, DEF_DIR))]


def section_A(root, inp, work):
    rows, problems = [], []
    run = os.path.join(root, "methanogens")
    if not os.path.isdir(run):
        return rows, [f"no harvested run at {run}"]
    mat = overlay(run, os.path.join(work, "methanogens_material"))
    problems += rerender_defense(run, inp, mat, work)
    june = S.Material(O.JUNE, label="june", metadata=O.META)
    after = S.Material(mat, label="methanogens", metadata=O.META)
    b, a = S.run_detectors(june, OUTPUT_VISIBLE, code="baseline"), S.run_detectors(after, OUTPUT_VISIBLE, code="fixed")
    for fid in OUTPUT_VISIBLE:
        ok = b[fid].state == S.DETECTED and a[fid].state == S.ABSENT
        rows.append({"section": "A", "id": fid, "before_state": b[fid].state, "before_detail": b[fid].detail,
                     "after_state": a[fid].state, "after_detail": a[fid].detail, "verdict": "PASS" if ok else "FAIL"})
    return rows, problems


def _status(d):
    p = os.path.join(d, "analysis_status.tsv")
    if not os.path.exists(p):
        return {}
    t = S.read_tsv(p)
    return dict(zip(t["key"], t["value"]))


def recorded_repo_file(run, flag):
    """(local path, problems) of a file option in the run's recorded driver command (logs/run_info.tsv). The recorded
    path is mapped from the run's checkout (the directory of run_pipeline.sh) to this checkout and must be a tracked
    file, unchanged since the run's pipeline_commit and without local changes. (None, []) when the run did not pass
    the option."""
    info = os.path.join(run, "logs", "run_info.tsv")
    if not os.path.exists(info):
        return None, [f"{run}: no logs/run_info.tsv (the run's inputs cannot be reproduced)"]
    kv = dict(ln.rstrip("\n").split("\t", 1) for ln in open(info) if "\t" in ln)
    toks = shlex.split(kv.get("command", ""))
    if flag not in toks:
        return None, []
    i = toks.index(flag)
    if i + 1 >= len(toks):
        return None, [f"recorded command has {flag} without a value"]
    drv = next((t for t in toks if os.path.basename(t) == "run_pipeline.sh"), None)
    if not drv:
        return None, ["recorded command does not name run_pipeline.sh"]
    rel = os.path.relpath(toks[i + 1], os.path.dirname(drv))
    if rel.startswith(os.pardir):
        return None, [f"{flag} {toks[i + 1]} is outside the run's checkout {os.path.dirname(drv)}"]
    commit = kv.get("pipeline_commit", "")
    local = os.path.join(REPO, rel)
    tracked = R.git("ls-files", "--error-unmatch", "--", rel, check=False).returncode == 0
    if not (tracked and os.path.isfile(local)
            and R.git("diff", "--quiet", commit, "HEAD", "--", rel, check=False).returncode == 0
            and R.git("diff", "--quiet", "HEAD", "--", rel, check=False).returncode == 0):
        return None, [f"{flag} {rel}: not a tracked file unchanged since the run's commit {commit[:12]}"]
    return local, []


def rerender_ea(run, work):
    """The fixed extra analyses on the harvested classifier outputs, in the EA-material layout, with the settings
    the run recorded; returns (material dir, problems)."""
    res = os.path.join(run, "results")
    if not os.path.isdir(os.path.join(run, EA_DIR)):
        return None, ["harvest has no results/extra_analyses (run without --extra-analyses?)"]
    d = os.path.join(work, "ea_rerender")
    # the inputs the run's driver passed: its --gtdb-meta table (the scripts' --meta; key 'accession', as the
    # driver) and its --compare design, both tracked files of the run's checkout, unchanged since the run's commit
    gtdb, problems = recorded_repo_file(run, "--gtdb-meta")
    design, p2 = recorded_repo_file(run, "--compare")
    problems += p2
    if design and os.path.realpath(design) != os.path.realpath(O.META):
        problems.append(f"ea re-render: the run's --compare design is {design}, not {O.META}")
    if problems:
        return None, problems
    rec = _status(os.path.join(run, EA_DIR, "mge_cooccurrence"))
    settings = {k: rec[k] for k in ("permutations", "seed", "min_islands", "min_class_genomes") if rec.get(k)}
    st = O.run_fixed_ea(d, res, gtdb, settings=settings)
    problems = O.step_problems(st, "ea re-render")
    for name, sub in O.EA_OUT.items():
        ref = os.path.join(run, EA_DIR, sub)
        if not os.path.isdir(ref):
            problems.append(f"harvest lacks {EA_DIR}/{sub}")
            continue
        problems += [f"ea re-render {sub}: {x}" for x in _identical(os.path.join(d, sub), ref)]
    return d, problems


def section_B(root, work):
    rows, problems = [], []
    run = os.path.join(root, "methanogens")
    if not os.path.isdir(run):
        return rows, [f"no harvested run at {run}"]
    O.run_baseline_ea(os.path.join(work, "before_ea"))
    probes = {k: E.EAMaterial(os.path.join(work, "before_ea", f"probe{k}")) for k in "AB"}
    d, problems = rerender_ea(run, work)
    if d is None:
        return rows, problems
    after = E.EAMaterial(d)
    rb = {k: E.run_detectors(v) for k, v in probes.items()}
    ra = E.run_detectors(after)
    for fid in E.DETECTORS:
        bs = rb[O.EA_BEFORE_PROBE[fid]][fid]
        ok = bs.state == S.DETECTED and ra[fid].state == S.ABSENT
        rows.append({"section": "B", "id": fid, "before_state": bs.state, "before_detail": bs.detail,
                     "after_state": ra[fid].state, "after_detail": ra[fid].detail, "verdict": "PASS" if ok else "FAIL"})
    return rows, problems


CALL_IDS = ("L10", "CC-08", "CC-26")
DONE_RE = re.compile(r"rc islander=(\S+) tiger=(\S+) resolve=(\S+) typing=([^\s)]+)")
CALLER_OUTPUTS = ("genome.island.gff", "genome.island.merge.gff", "islander.gff", "islander/islander.gff",
                  "islesFinal.gff")


def _lines(path):
    return [x.strip() for x in open(path)] if os.path.exists(path) else []


def _kv(path):
    out = {}
    for ln in _lines(path)[1:]:
        k, _, v = ln.partition("\t")
        out[k] = v
    return out


def _gff_rows(path):
    return [ln.rstrip("\n").split("\t") for ln in open(path)
            if not ln.startswith("#") and len(ln.split("\t")) >= 9] if os.path.exists(path) else []


def _listing(side):
    return {ln.split("\t", 1)[0] for ln in _lines(os.path.join(side, "files.tsv")) if ln}


def _rc(side):
    v = (_lines(os.path.join(side, "rc.txt")) or [""])[0]
    return int(v) if re.fullmatch(r"-?\d+", v) else None


def judge_l10(side):
    """L10 on one side: the driver run from inside the side directory with relative -i/-o."""
    genomes, files, rc = _lines(os.path.join(side, "genomes.txt")), _listing(side), _rc(side)
    if not genomes or not files:
        return S.unmeasurable("no genome list or no output listing")
    pg = "rel/per_genome/"
    staged = [g for g in genomes if pg + g + "/genome.fa" in files]
    if len(staged) < len(genomes):
        return S.unmeasurable(f"the per-genome runner staged {len(staged)} of {len(genomes)} genomes (driver exit {rc})")
    ran = [g for g in genomes if any(pg + g + "/" + x in files for x in CALLER_OUTPUTS)]
    failed = [g for g in genomes if any(g in ln for ln in _lines(os.path.join(side, "rel", "logs", "failed.list")))]
    n_isl = sum(len(_gff_rows(os.path.join(side, "rel", "per_genome", g, "islesFinal.gff"))) for g in genomes)
    shell = sum("No such file or directory" in ln for ln in _lines(os.path.join(side, "driver.log")))
    n = len(genomes)
    if not ran and not failed:
        return S.detected(f"relative -i/-o: no caller output in any of {n} staged genomes, none reported failed, "
                          f"{n_isl} islands, driver exit {rc}; {shell} 'No such file or directory' line(s) in the "
                          f"driver log", n_genomes=n)
    if len(ran) == n and n_isl > 0 and not failed and rc == 0:
        return S.absent(f"relative -i/-o: callers ran in all {n} genomes, {n_isl} islands, none failed, driver exit 0",
                        n_islands=n_isl)
    return S.unmeasurable(f"callers ran in {len(ran)} of {n} genomes, {len(failed)} failed, {n_isl} islands, "
                          f"driver exit {rc}")


def judge_cc08(side):
    """CC-08 on one side: the per-genome runner with Islander's annotation step failing (prokka shim)."""
    genomes, rc = _lines(os.path.join(side, "genomes.txt")), _rc(side)
    calls = [ln.split("\t") for ln in _lines(os.path.join(side, "shim_calls.tsv")) if ln]
    fired = sum(1 for c in calls if len(c) > 1 and c[1] == "fail")
    if len(genomes) != 1:
        return S.unmeasurable(f"expected one genome, got {genomes}")
    if not fired:
        return S.unmeasurable(f"the prokka shim never failed ({len(calls)} call(s)): Islander did not reach its "
                              f"annotation step, so the trigger did not occur")
    wd = os.path.join(side, "per_genome", genomes[0])
    log = "\n".join(_lines(os.path.join(wd, "run.log")))
    st = _kv(os.path.join(wd, "status.tsv"))
    done = DONE_RE.findall(log)
    rc_isl = st.get("rc_islander") or (done[-1][0] if done else None)
    outcome = st.get("outcome", "")
    msgs = log.count("failed with error message")
    what = (f"Islander's annotation failed ({fired} failing prokka call(s) under islander.pl, {msgs} 'failed with "
            f"error message' line(s) in run.log)")
    if rc_isl is None or rc is None:
        return S.unmeasurable(f"{what}; islander exit status or runner exit status not recorded")
    if rc_isl == "0" and rc == 0 and outcome != "failed":
        return S.detected(f"{what}, yet rc islander=0, outcome {outcome or 'not recorded'}, runner exit 0", n_calls=fired)
    if rc_isl not in ("0", "NA") and rc != 0 and outcome in ("", "failed"):
        return S.absent(f"{what}: rc islander={rc_isl}, outcome {outcome or 'not recorded'}, runner exit {rc}")
    return S.unmeasurable(f"{what}: rc islander={rc_isl}, outcome {outcome or 'not recorded'}, runner exit {rc}")


def judge_cc26(side):
    """CC-26 on one side: the cluster path's per-genome runner on a genome without an Islander call."""
    genomes, files, rc = _lines(os.path.join(side, "genomes.txt")), _listing(side), _rc(side)
    if len(genomes) != 1:
        return S.unmeasurable(f"expected one genome, got {genomes}")
    g = genomes[0]
    wd = os.path.join(side, "per_genome", g)
    isl_rel = next((x for x in ("islander/islander.gff", "islander.gff") if f"per_genome/{g}/{x}" in files), None)
    if isl_rel is None or f"per_genome/{g}/genome.island.merge.gff" not in files:
        return S.unmeasurable(f"a caller did not write its output (islander.gff {'present' if isl_rel else 'missing'}, "
                              f"TIGER merge {'present' if f'per_genome/{g}/genome.island.merge.gff' in files else 'missing'};"
                              f" runner exit {rc})")
    isl = _gff_rows(os.path.join(wd, isl_rel))
    tig = _gff_rows(os.path.join(wd, "genome.island.merge.gff"))
    final_present = f"per_genome/{g}/islesFinal.gff" in files
    kept = [r for r in _gff_rows(os.path.join(wd, "islesFinal.gff")) if "TIGER" in r[1]]
    ledgers = [ln for r, _, fs in os.walk(os.path.join(side, "jobs")) for f in fs if f.endswith(".exit_codes.tsv")
               for ln in _lines(os.path.join(r, f)) if ln]
    recorded = [ln for ln in ledgers if not ln.startswith("0\t")]
    runner = next((ln for p in sorted(files) if re.search(r"(^|/)tiger_b\d+\.sh$", p)
                   for ln in _lines(os.path.join(side, p)) if ln.startswith("RUNNER=")), "")
    via = runner.split("=", 1)[1] if runner else "jobs/run_tiger_islander.sh" if "jobs/run_tiger_islander.sh" in files else "?"
    if isl:
        return S.unmeasurable(f"Islander called {len(isl)} island(s): the trigger (no Islander call) does not hold")
    if not tig:
        return S.unmeasurable("TIGER made no call: there is no TIGER island to lose")
    base = f"{len(tig)} TIGER call(s) and no Islander call (runner {via})"
    if not kept and rc == 0 and not recorded:
        return S.detected(f"{base}: islesFinal.gff {'has no TIGER row' if final_present else 'not written'}, job exit 0, "
                          f"no failure recorded", n_lost=len(tig))
    if kept:
        return S.absent(f"{base}: {len(kept)} TIGER island(s) in islesFinal.gff, job exit {rc}, "
                        f"{len(recorded)} failure(s) recorded", n_kept=len(kept))
    return S.unmeasurable(f"{base}: no TIGER row in islesFinal.gff, job exit {rc}, {len(recorded)} failure(s) recorded")


JUDGES_C = {"L10": judge_l10, "CC-08": judge_cc08, "CC-26": judge_cc26}


def section_C(root):
    ev = os.path.join(root, "latent_calling")
    if not os.path.isdir(ev):
        return [{"section": "C", "id": i, "before_state": "", "before_detail": "", "after_state": "",
                 "after_detail": "", "verdict": "FAIL"} for i in CALL_IDS], [f"no calling-signature evidence at {ev}"]
    problems = [f"latent_calling: {x}" for x in _manifest_ok(ev)]
    info = _kv(os.path.join(ev, "info.tsv"))
    if info.get("baseline_commit") != S.BASELINE:
        problems.append(f"latent_calling: baseline_commit {info.get('baseline_commit')!r} is not {S.BASELINE[:10]}")
    if info.get("base_tree_files_differing_from_original") != "0":
        problems.append(f"latent_calling: the before tree differs from the original tree in "
                        f"{info.get('base_tree_files_differing_from_original')!r} file(s)")
    problems += [f"latent_calling: {x}" for x in R.check_fresh(info)]
    rows = []
    for i in CALL_IDS:
        b = JUDGES_C[i](os.path.join(ev, i, "before"))
        a = JUDGES_C[i](os.path.join(ev, i, "after"))
        ok = b.state == S.DETECTED and a.state == S.ABSENT
        rows.append({"section": "C", "id": i, "before_state": b.state, "before_detail": b.detail,
                     "after_state": a.state, "after_detail": a.detail, "verdict": "PASS" if ok else "FAIL"})
    return rows, problems


def _manifest_ok(d):
    import hashlib
    mf = os.path.join(d, "MANIFEST.sha256")
    if not os.path.exists(mf):
        return ["MANIFEST.sha256 missing"]
    bad, listed = [], set()
    for ln in open(mf):
        h, _, rel = ln.rstrip("\n").partition("  ")
        listed.add(rel)
        p = os.path.join(d, rel)
        if not os.path.exists(p) or hashlib.sha256(open(p, "rb").read()).hexdigest() != h:
            bad.append(rel)
    extra = [os.path.relpath(os.path.join(r, f), d) for r, _, fs in os.walk(d) for f in fs
             if f != "MANIFEST.sha256" and os.path.relpath(os.path.join(r, f), d) not in listed]
    return [f"checksum mismatch or missing: {bad[:3]}"] * bool(bad) + [f"unlisted files: {extra[:3]}"] * bool(extra)


def _df_rows(cur):
    t = cur[cur["tool"].isin(["DefenseFinder", "AntiDefenseFinder"])].copy()
    uid = t["island_uid"] if "island_uid" in t.columns else t["accession"] + "__" + t["island_id"]
    return t, uid


def _tables(d, pattern):
    import glob
    return [S.read_tsv(p) for p in sorted(glob.glob(os.path.join(d, "**", pattern), recursive=True))]


def judge_cargo(side_dir, ids, fixed):
    """DC-27 on one side of the latent-cargo evidence."""
    cur_p = os.path.join(side_dir, "curated_cargo.tsv")
    if not os.path.exists(cur_p):
        return S.unmeasurable("curated_cargo.tsv not written")
    df_dir = os.path.join(side_dir, "cargo_raw", "defensefinder")
    genes = sum(len(t.drop_duplicates()) for t in _tables(df_dir, "*genes*.tsv"))
    systems = sum(len(t.drop_duplicates()) for t in _tables(df_dir, "*systems*.tsv"))   # DefenseFinder 3.0.0 repeats lines
    rows, uid = _df_rows(S.read_tsv(cur_p))
    bad = sorted(set(uid[~uid.isin(ids)]))
    if not genes and not systems:
        return S.unmeasurable("DefenseFinder reported nothing on these islands: no positive to parse")
    if bad:
        return S.detected(f"{int((~uid.isin(ids)).sum())} of {len(rows)} DefenseFinder rows name no island of the "
                          f"FASTA (e.g. {bad[:3]}); {genes} gene hits, {systems} systems", n_bad=len(bad))
    if not len(rows):
        return S.detected(f"DefenseFinder reported {genes} gene hits / {systems} systems but no curated row survived")
    if fixed and len(rows) != systems:
        return S.detected(f"{len(rows)} curated rows for {systems} DefenseFinder systems (one row per system expected)")
    return S.absent(f"{len(rows)} DefenseFinder rows, all on islands of the FASTA ({len(set(uid))} islands); "
                    f"{systems} systems, {genes} gene hits")


def section_D(root):
    ev = os.path.join(root, "latent_cargo")
    if not os.path.isdir(ev):
        return [{"section": "D", "id": "DC-27", "before_state": "", "before_detail": "", "after_state": "",
                 "after_detail": "", "verdict": "FAIL"}], [f"no cargo-parser evidence at {ev}"]
    problems = [f"latent_cargo: {x}" for x in _manifest_ok(ev)]
    ids = set(x.strip() for x in open(os.path.join(ev, "island_ids.txt")) if x.strip())
    b = judge_cargo(os.path.join(ev, "before"), ids, fixed=False)
    a = judge_cargo(os.path.join(ev, "after"), ids, fixed=True)
    ok = b.state == S.DETECTED and a.state == S.ABSENT
    return [{"section": "D", "id": "DC-27", "before_state": b.state, "before_detail": b.detail,
             "after_state": a.state, "after_detail": a.detail, "verdict": "PASS" if ok else "FAIL"}], problems

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=RUNS)
    ap.add_argument("--inputs")
    ap.add_argument("--report")
    ap.add_argument("--keep", help="keep the working directory here")
    ap.add_argument("--sections", default="A,B,C,D")
    a = ap.parse_args()
    work = a.keep or tempfile.mkdtemp(prefix="check_signatures_")
    os.makedirs(work, exist_ok=True)
    rows, problems = [], []
    try:
        try:
            inp = O.resolve_inputs(a.inputs)
        except SystemExit as e:
            inp, problems = None, [str(e)]
        secs = a.sections.split(",")
        if "A" in secs and inp:
            r, p = section_A(a.root, inp, work)
            rows, problems = rows + r, problems + p
        if "B" in secs:
            r, p = section_B(a.root, work)
            rows, problems = rows + r, problems + p
        if "C" in secs:
            r, p = section_C(a.root)
            rows, problems = rows + r, problems + p
        if "D" in secs:
            r, p = section_D(a.root)
            rows, problems = rows + r, problems + p
    except Exception as e:  # an oracle that crashes has certified nothing
        problems.append(f"{type(e).__name__}: {e}")
    finally:
        if not a.keep:
            shutil.rmtree(work, ignore_errors=True)
    if a.report and rows:
        pd.DataFrame(rows).to_csv(a.report, sep="\t", index=False, lineterminator="\n")
    for r in rows:
        print(f"{r['section']} {r['id']:6s} {r['verdict']:5s} before {r['before_state'] or '-':15s} "
              f"after {r['after_state'] or '-':15s} {r['after_detail'][:110]}")
    if WITHIN_TOLERANCE:
        print(f"re-rendered tables equal to the harvested ones within rtol {RTOL:g} / atol {ATOL:g}, not "
              f"byte-identical ({len(WITHIN_TOLERANCE)}): {', '.join(WITHIN_TOLERANCE)}"
              + (f"; boundary statistics matched as both at the boundary: {', '.join(sorted(BOUNDARY_MATCHES))}"
                 if BOUNDARY_MATCHES else ""))
    fails = [r["id"] for r in rows if r["verdict"] != "PASS"]
    if fails or problems or not rows:
        print(f"signatures not absent: {fails}; problems: {problems}")
        return 1
    print(f"SIGNATURES_ABSENT_OK: {len(rows)} signatures DETECTED before and ABSENT after")
    return 0


if __name__ == "__main__":
    sys.exit(main())
