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
  C  calling signatures L10, CC-08, CC-26: before/after evidence of the calling scenarios (pending until recorded).
  D  DC-27 (cargo DefenseFinder parser): baseline vs fixed parser on the control run's DefenseFinder output (pending
     until recorded).
--inputs: the June DefenseFinder table, GFFs and assemblies (as tools/offline_regression.py).
Prints SIGNATURES_ABSENT_OK, else 'signatures not absent: ...' with the failing rows.
"""
import argparse
import json
import os
import shutil
import sys
import tempfile

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import ea_signatures as E  # noqa: E402
import offline_regression as O  # noqa: E402
import signatures as S  # noqa: E402

RUNS = os.path.join(REPO, "tests", "integration", "runs")
OUTPUT_VISIBLE = list(S.DETECTORS)
DEF_DIR = "results/defense_islands"
EA_DIR = "results/extra_analyses"


def _identical(a_dir, b_dir, names=None):
    """Compare the TSVs of two directories (b = harvested reference). Returns a list of differences."""
    diffs = []
    names = names or sorted(f for f in os.listdir(b_dir) if f.endswith(".tsv"))
    for f in names:
        pa, pb = os.path.join(a_dir, f), os.path.join(b_dir, f)
        if not os.path.exists(pa):
            diffs.append(f"{f}: not regenerated")
            continue
        with open(pa, "rb") as x, open(pb, "rb") as y:
            if x.read() != y.read():
                diffs.append(f"{f}: differs")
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


def rerender_ea(run, work):
    """The fixed extra analyses on the harvested classifier outputs, in the EA-material layout, with the settings
    the run recorded; returns (material dir, problems)."""
    res = os.path.join(run, "results")
    if not os.path.isdir(os.path.join(run, EA_DIR)):
        return None, ["harvest has no results/extra_analyses (run without --extra-analyses?)"]
    d = os.path.join(work, "ea_rerender")
    gtdb = None  # the methanogen run has no GTDB-format table (pipeline genome ids); the design is the run metadata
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


def section_C(root):
    ev = os.path.join(root, "latent_calling")
    ids = ("L10", "CC-08", "CC-26")
    if not os.path.isdir(ev):
        return [{"section": "C", "id": i, "before_state": "", "before_detail": "", "after_state": "",
                 "after_detail": "", "verdict": "FAIL"} for i in ids], [f"no calling-scenario evidence at {ev}"]
    raise NotImplementedError("section C reader is written when the calling evidence format is fixed")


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
    genes = sum(len(t) for t in _tables(df_dir, "*genes*.tsv"))
    systems = sum(len(t) for t in _tables(df_dir, "*systems*.tsv"))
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
    fails = [r["id"] for r in rows if r["verdict"] != "PASS"]
    if fails or problems or not rows:
        print(f"signatures not absent: {fails}; problems: {problems}")
        return 1
    print(f"SIGNATURES_ABSENT_OK: {len(rows)} signatures DETECTED before and ABSENT after")
    return 0


if __name__ == "__main__":
    sys.exit(main())
