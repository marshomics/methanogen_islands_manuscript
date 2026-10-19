#!/usr/bin/env python3
"""Gate oracle N4: offline regression on the June 2026 tables.

    python tools/offline_regression.py [--inputs DIR] [--work DIR] [--perm 999] [--keep]

before  the June run's own output tables (tests/fixtures/june/output, written by the baseline scripts); for the
        extra analyses, which June did not run, the baseline scripts (git BASELINE) on the June tables with
        GTDB-format metadata built from the real assembly attributes: probe A keyed by the pipeline genome ids
        (the natural case), probe B with the join forced through pseudo-GCA ids (the audit's method)
after   the fixed scripts of this tree on contract-format June inputs: safe island ids and island_uid, the contract
        genome table (statuses from the June run logs as established by the audit: the 13 MISSING_islesFinal
        genomes finished with rc 0; lengths, contigs and N50 from tests/fixtures/june/derived), provisional
        island-id families, the June re-BLAST table through --legacy-status, and the real June DefenseFinder table,
        GFFs and assemblies (--inputs: a directory with gff_combined/, defensefinder/defense_systems_combined.txt and
        fna_combined/; defaults to $MI_JUNE_INPUTS, then ../june_inputs, else the morty project paths)
Every signature in OFFLINE must be DETECTED before and ABSENT after (tools/signatures.py). Signatures that need
island sequences or the per-genome run directories (L01, CS-00, CS-14) are judged by tools/check_signatures.py on
the regenerated run. Prints OFFLINE_REGRESSION_OK, else OFFLINE_REGRESSION_FAIL with the failing rows.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import signatures as S  # noqa: E402

JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
RES = os.path.join(JUNE, "results")
META = os.path.join(REPO, "nanopore_metadata_cds.txt")
ATTR = os.path.join(REPO, "tests", "fixtures", "june", "derived", "june_genome_attributes.tsv")
BIN = os.path.join(REPO, "bin")
FIGPROBE = os.path.join(REPO, "tools", "figprobe.py")
MORTY = {"gff": "/ebio/abt3_projects2/methanogen_defense/data/gff_combined",
         "df": "/ebio/abt3_projects2/methanogen_defense/data/defensefinder/defense_systems_combined.txt",
         "fna": "/ebio/abt3_projects2/methanogen_defense/data/fna_combined"}
OFFLINE = ["L02", "L03", "MC-00", "MC-06", "MC-08", "DC-00", "DC-02", "DC-03", "DC-04", "DC-05", "DC-22", "DC-23",
           "DC-24", "CS-03", "CS-11", "CS-23", "CS-24"]
NOT_OFFLINE = {"L01": "needs the per-genome run directories (done markers)",
               "CS-00": "needs the island sequences (skani clustering)",
               "CS-14": "needs the spacer BLAST inputs"}
LINEAGE = {"smithii": "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;"
                      "g__Methanocatella;s__Methanocatella smithii",
           "intestini": "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;"
                        "g__Methanocatella;s__Methanocatella intestini"}


def read(p):
    return S.read_tsv(p)


def write(df, p):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    df.to_csv(p, sep="\t", index=False, lineterminator="\n")


def resolve_inputs(arg):
    cands = [arg] if arg else [os.environ.get("MI_JUNE_INPUTS", ""), os.path.join(os.path.dirname(REPO), "june_inputs")]
    for c in cands:
        if c and os.path.isdir(os.path.join(c, "gff_combined")):
            return {"gff": os.path.join(c, "gff_combined"),
                    "df": os.path.join(c, "defensefinder", "defense_systems_combined.txt"),
                    "fna": os.path.join(c, "fna_combined")}
    if all(os.path.exists(v) for v in MORTY.values()):
        return dict(MORTY)
    raise SystemExit("OFFLINE_REGRESSION_FAIL: June DefenseFinder/GFF/assembly inputs not found (--inputs DIR)")


# ------------------------------------------------------------------------------------------- contract inputs
def build_inputs(after, inp):
    res = os.path.join(after, "results")
    gt = read(os.path.join(RES, "island_summary_per_genome.tsv"))
    n = pd.to_numeric(gt["n_islands"], errors="coerce").fillna(0).astype(int)
    legacy = gt["status"].tolist()
    gt["status"] = ["ok" if (s == "completed" and k > 0) else "no_islands" if s in ("completed", "MISSING_islesFinal")
                    else "not_run" for s, k in zip(legacy, n)]
    gt["n_islands"] = n.astype(str)
    gt["status_source"] = "june_run_log (audit L01: rc 0, no islands from either caller)"
    at = read(ATTR).set_index("accession")
    gt["genome_length_bp"] = gt["accession"].map(at["genome_size"])
    gt["n_contigs"] = gt["accession"].map(at["contig_count"])
    gt["n50_bp"] = gt["accession"].map(at["n50_contigs"])
    gt["tiger_mode"] = "intact"
    write(gt, os.path.join(res, "island_summary_per_genome.tsv"))
    raw = read(os.path.join(RES, "island_calls.tsv"))
    calls = raw.copy()
    calls["island_id"] = raw["island_id"].map(S.safe_island_id)
    calls.insert(0, "island_uid", calls["accession"] + "__" + calls["island_id"])
    calls["tiger_island_id"] = raw["island_id"]
    calls = calls.rename(columns={"pct_support": "supp_pct_of_genome_max"})
    assert not calls["island_uid"].duplicated().any()
    write(calls, os.path.join(res, "island_calls.tsv"))
    for f in ("island_genes.tsv", "island_reference_status.tsv", "island_presence_absence.tsv"):
        t = read(os.path.join(RES, f))
        if "island_id" in t.columns:
            t["island_id"] = t["island_id"].map(S.safe_island_id)
        if f == "island_genes.tsv":
            t.insert(0, "island_uid", t["accession"] + "__" + t["island_id"])
        write(t, os.path.join(res, f))
    shutil.copy(os.path.join(RES, "replicon_summary.tsv"), os.path.join(res, "replicon_summary.tsv"))
    for sub in ("genomad", "checkv", "vs2"):
        shutil.copytree(os.path.join(RES, "mge", sub), os.path.join(res, "mge", sub))
    shutil.copy(os.path.join(RES, "mge", "island_seq_map.tsv"), os.path.join(res, "mge", "island_seq_map.tsv"))
    # provisional families: every island takes the family of its TIGER island_id (the audit's mapping; CS-00 needs
    # sequences for the real clustering)
    f = read(os.path.join(RES, "families", "island_families.tsv"))
    fam_of = dict(zip(f["island_id"].map(S.safe_island_id), f["family_id"]))
    fam = pd.DataFrame({"island_uid": calls["island_uid"], "accession": calls["accession"],
                        "island_id": calls["island_id"], "family_id": calls["island_id"].map(fam_of),
                        "length_bp": calls["length_bp"]})
    fam["family_size"] = fam.groupby("family_id")["island_uid"].transform("size")
    fam["family_n_genomes"] = fam.groupby("family_id")["accession"].transform("nunique")
    write(fam.sort_values(["family_id", "island_uid"]), os.path.join(res, "families", "island_families.tsv"))
    pa = (pd.crosstab(fam["family_id"], fam["accession"]) > 0).astype(int).reset_index()
    write(pa, os.path.join(res, "families", "family_presence_absence.tsv"))
    rs = read(os.path.join(RES, "island_reference_status.tsv"))
    accs = set(gt["accession"])
    rows = []
    for s in sorted(set(rs["ref_subject"])):
        m = re.match(r"^(.*)_c\d+$", s)
        if not m or m.group(1) not in accs:
            raise SystemExit(f"OFFLINE_REGRESSION_FAIL: re-BLAST subject {s!r} has no accession")
        rows.append((s, m.group(1)))
    write(pd.DataFrame(rows, columns=["contig", "accession"]), os.path.join(after, "inputs", "contig_map.tsv"))
    gl = [os.path.join(inp["fna"], os.path.basename(x)) for x in open(os.path.join(JUNE, "logs", "genomes.list")).read().split()]
    missing = [x for x in gl if not os.path.exists(x)]
    if missing:
        raise SystemExit(f"OFFLINE_REGRESSION_FAIL: {len(missing)} June assemblies missing under {inp['fna']}")
    os.makedirs(os.path.join(after, "logs"), exist_ok=True)
    open(os.path.join(after, "logs", "genomes.list"), "w").write("\n".join(gl) + "\n")
    return res


# -------------------------------------------------------------------------------------------- fixed run
def run(steps, name, args, cwd, probe=None):
    cmd = [sys.executable] + ([FIGPROBE, probe] if probe else []) + args
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    env.pop("GIT_DIR", None)
    env.pop("GIT_WORK_TREE", None)
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=env, timeout=7200)
    steps.append({"step": name, "rc": p.returncode, "stdout": p.stdout[-20000:], "stderr": p.stderr[-20000:]})
    return p


def run_fixed(after, res, inp, perm):
    steps = []
    fig = os.path.join(after, "figprobe")
    os.makedirs(fig, exist_ok=True)
    gt = os.path.join(res, "island_summary_per_genome.tsv")
    common = ["--metadata", META, "--allow-missing-metadata"]
    cls_dir = os.path.join(res, "island_mge_analysis")
    run(steps, "classify_and_analyze_islands", [os.path.join(BIN, "classify_and_analyze_islands.py"),
        "--island-calls", os.path.join(res, "island_calls.tsv"), "--genomad-dir", os.path.join(res, "mge"),
        "--island-genes", os.path.join(res, "island_genes.tsv"),
        "--checkv", os.path.join(res, "mge", "checkv", "quality_summary.tsv"),
        "--virsorter", os.path.join(res, "mge", "vs2", "final-viral-score.tsv"), "--outdir", cls_dir,
        "--domain", "A", "--legacy-island-ids", "--genome-table", gt, "--permutations", str(perm)] + common,
        REPO, os.path.join(fig, "classify.json"))
    cls = os.path.join(cls_dir, "island_mge_classification.tsv")
    fam = os.path.join(res, "families", "island_families.tsv")
    mat = os.path.join(res, "families", "family_presence_absence.tsv")
    run(steps, "compare_groups", [os.path.join(BIN, "compare_groups.py"), "--results", res,
        "--outdir", os.path.join(after, "compare"), "--genome-table", gt, "--family-matrix", mat, "--families", fam,
        "--mge-classification", cls, "--perm", str(perm)] + common, REPO, os.path.join(fig, "compare_groups.json"))
    run(steps, "island_betadiv", [os.path.join(BIN, "island_betadiv.py"), "--family-matrix", mat, "--genome-table", gt,
        "--outdir", os.path.join(after, "compare", "betadiv"), "--perm", str(perm)] + common, REPO)
    run(steps, "family_occupancy", [os.path.join(BIN, "family_occupancy.py"), "--families", fam,
        "--status", os.path.join(res, "island_reference_status.tsv"), "--legacy-status",
        "--island-calls", os.path.join(res, "island_calls.tsv"),
        "--contig-map", os.path.join(after, "inputs", "contig_map.tsv"), "--genome-table", gt,
        "--outdir", os.path.join(res, "family_occupancy"), "--perm", str(perm)] + common, REPO)
    run(steps, "defense_islands", [os.path.join(BIN, "defense_islands.py"), "--defensefinder", inp["df"],
        "--gff-dir", inp["gff"], "--island-calls", os.path.join(res, "island_calls.tsv"),
        "--island-classification", cls, "--genome-table", gt,
        "--replicon-summary", os.path.join(res, "replicon_summary.tsv"),
        "--genome-list", os.path.join(after, "logs", "genomes.list"), "--families", fam, "--group-cols", "species,location",
        "--outdir", os.path.join(res, "defense_islands")] + common, REPO, os.path.join(fig, "defense_islands.json"))
    run(steps, "adaptive_cargo", [os.path.join(BIN, "adaptive_cargo.py"), "--genes", os.path.join(res, "island_genes.tsv"),
        "--island-calls", os.path.join(res, "island_calls.tsv"), "--genome-table", gt, "--group-cols", "species,location",
        "--domain", "A", "--families", fam, "--defense-islands-dir", os.path.join(res, "defense_islands"),
        "--outdir", os.path.join(after, "compare", "adaptive_cargo")] + common, REPO)
    json.dump(steps, open(os.path.join(after, "steps.json"), "w"), indent=1)
    return steps


def run_fixed_ea(d, res, gtdb_meta=None, settings=None):
    """The fixed extra analyses in the EA-material layout (tools/ea_signatures.py) on the fixed classifier's tables:
    'design' = the June driver configuration (run metadata as the design, no GTDB table); 'gtdb' = additionally the
    GTDB-format metadata of probe A (keyed by the pipeline genome ids), the like-for-like case of the baseline probes.
    settings: co-occurrence settings as recorded in a run's analysis_status.tsv (permutations, seed, min_islands,
    min_class_genomes); default 9999 permutations, seed 1, the script's own thresholds."""
    os.makedirs(os.path.join(d, "bin"), exist_ok=True)
    os.makedirs(os.path.join(d, "figprobe"), exist_ok=True)
    cls_dir = os.path.join(res, "island_mge_analysis")
    os.makedirs(os.path.join(d, "inputs"), exist_ok=True)
    missing = [f for f in ("per_genome_class_counts.tsv", "island_mge_classification.tsv")
               if not os.path.exists(os.path.join(cls_dir, f))]
    if missing:  # the classifier did not produce what the extra analyses read: nothing can be measured
        steps = [{"step": n, "rc": -1, "stdout": "", "stderr": f"input missing: {missing} (classifier output)"}
                 for n in EA_SCRIPTS]
        json.dump(steps, open(os.path.join(d, "steps.json"), "w"), indent=1)
        return steps
    for f in ("per_genome_class_counts.tsv", "island_mge_classification.tsv"):
        shutil.copy(os.path.join(cls_dir, f), os.path.join(d, "inputs", f))
    gids = read(os.path.join(res, "island_summary_per_genome.tsv"))["accession"]
    write(pd.DataFrame({"genome": gids, "accession": gids}), os.path.join(d, "ids.tsv"))
    gt = os.path.join(res, "island_summary_per_genome.tsv")
    design = ["--genome-table", gt, "--design", META, "--group-cols", "species,location", "--allow-missing-metadata",
              "--domain", "A"]
    meta = ["--gtdb-meta", gtdb_meta, "--meta-key", "accession"] if gtdb_meta else []
    steps = []
    for name in EA_SCRIPTS:
        src = os.path.join(d, "bin", f"{name}.py")
        shutil.copy(os.path.join(BIN, f"{name}.py"), src)
        if name == "island_marker_sensitivity":
            args = ["--class-tsv", os.path.join(d, "inputs", "island_mge_classification.tsv")] + meta
        else:
            args = ["--counts", os.path.join(d, "inputs", "per_genome_class_counts.tsv")] + \
                   (meta if name == "island_genome_ecology" else [])
        if name == "island_mge_cooccurrence":
            st_ = dict({"permutations": "9999", "seed": "1"}, **(settings or {}))
            args += ["--nperm", str(st_["permutations"]), "--seed", str(st_["seed"])]
            for k, flag in (("min_islands", "--min-islands"), ("min_class_genomes", "--min-class-genomes")):
                if st_.get(k) not in (None, ""):
                    args += [flag, str(st_[k])]
        # the tree's bin/ copy runs (sibling imports resolve against the tree); the copy in bin/ is the source record
        run(steps, name, [os.path.join(BIN, f"{name}.py")] + args + design + ["--outdir", os.path.join(d, EA_OUT[name])],
            REPO, os.path.join(d, "figprobe", f"{name}.json"))
    json.dump(steps, open(os.path.join(d, "steps.json"), "w"), indent=1)
    return steps


# ------------------------------------------------------------------------------------- baseline EA probe
EA_SCRIPTS = ("island_mge_cooccurrence", "island_genome_ecology", "island_marker_sensitivity")
EA_OUT = {"island_mge_cooccurrence": "mge_cooccurrence", "island_genome_ecology": "genome_ecology",
          "island_marker_sensitivity": "marker_sensitivity"}


def pseudo_gca(ids):
    """Pipeline genome id -> pseudo-GCA accession that the baseline nkey() parses (the audit's forced join)."""
    return {g: f"GCA_{900000001 + i:09d}.1" for i, g in enumerate(sorted(ids))}


def gtdb_metadata(ids_map):
    """GTDB-format metadata from the real assembly attributes; taxonomy from the run metadata's species.
    checkm2_completeness is not available for these assemblies and is left empty (never invented)."""
    at = read(ATTR)
    md = S.metadata(S.Material(JUNE, metadata=META))
    sp = dict(zip(md["accession"], md["species"].str.strip()))
    rows = []
    for _, r in at.iterrows():
        g = r["accession"]
        rows.append({"accession": ids_map.get(g, g), "gtdb_taxonomy": LINEAGE.get(sp.get(g, ""), ""),
                     "genome_size": r["genome_size"], "gc_percentage": r["gc_percentage"],
                     "coding_density": r["coding_density"], "contig_count": r["contig_count"],
                     "n50_contigs": r["n50_contigs"], "checkm2_completeness": ""})
    return pd.DataFrame(rows)


def run_baseline_ea(before):
    """Baseline extra analyses (git BASELINE) on the June tables: probe A keyed by the pipeline ids, probe B with
    pseudo-GCA ids. Each probe directory holds the inputs, ids.tsv, steps.json, figprobe/ and the outputs."""
    counts = read(os.path.join(RES, "island_mge_analysis", "per_genome_class_counts.tsv"))
    cls = read(os.path.join(RES, "island_mge_analysis", "island_mge_classification.tsv"))
    ids = sorted(read(ATTR)["accession"])
    for probe, ids_map in (("A", {g: g for g in ids}), ("B", pseudo_gca(ids))):
        d = os.path.join(before, f"probe{probe}")
        os.makedirs(os.path.join(d, "bin"), exist_ok=True)
        os.makedirs(os.path.join(d, "figprobe"), exist_ok=True)
        write(pd.DataFrame(sorted(ids_map.items()), columns=["genome", "accession"]), os.path.join(d, "ids.tsv"))
        write(gtdb_metadata(ids_map), os.path.join(d, "inputs", "gtdb_metadata.tsv"))
        c = counts.copy()
        c["accession"] = c["accession"].map(ids_map)
        write(c, os.path.join(d, "inputs", "per_genome_class_counts.tsv"))
        k = cls.copy()
        for col in ("accession", "genome"):
            k[col] = k[col].map(ids_map)
        write(k, os.path.join(d, "inputs", "island_mge_classification.tsv"))
        steps = []
        for name in EA_SCRIPTS:
            src = os.path.join(d, "bin", f"{name}.py")
            with open(src, "wb") as fh:
                fh.write(S.git_show(f"bin/{name}.py"))
            inputs = (["--class-tsv", os.path.join(d, "inputs", "island_mge_classification.tsv")]
                      if name == "island_marker_sensitivity" else
                      ["--counts", os.path.join(d, "inputs", "per_genome_class_counts.tsv")])
            run(steps, name, [src] + inputs + ["--meta", os.path.join(d, "inputs", "gtdb_metadata.tsv"),
                "--outdir", os.path.join(d, EA_OUT[name])], d, os.path.join(d, "figprobe", f"{name}.json"))
        json.dump(steps, open(os.path.join(d, "steps.json"), "w"), indent=1)



# ----------------------------------------------------------------------------------------------- judgement
# latent findings: the probe the audit measured each one on (A = natural ids, B = join forced)
EA_BEFORE_PROBE = {"EA-00": "B", "EA-01": "B", "EA-02": "A", "EA-06": "A", "EA-12": "A", "EA-13": "B", "EA-14": "B",
                   "EA-15": "B"}
NOTES = {
    "MC-00": "fixed classifier makes 0 REP/PAR calls on June; the rule's positive controls (Rep_1 PF01446, Rep_3 "
             "PF01051, RepA text) are tests/mge/test_panels.py::test_rad3_rpa_dnac_are_not_rep and "
             "::test_rep_family_from_rep_gene_evidence",
    "MC-06": "0 'plasmid' calls on June: the 23 score-only islands carry the provisional label plasmid_score_only",
    "DC-03": "on June no subtype is significant under the fixed test, so every bar is grey; the reader itself is "
             "validated on the baseline figure (fidelity check F6)",
    "EA-13": "reference null = island labels shuffled within the script's own strata, island counts per genome fixed "
             "(baseline: its genome-size deciles; the audit's unstratified reference gave 2.84 for plasmid-virus)",
    "EA-06": "baseline genome ecology then fails with a ValueError here (the audit saw MissingDataError on morty); "
             "per_genome_traits.tsv is written before the failure in both environments",
}
# numbers the audit recorded for the baseline probes (findings EA-00/01/02/06/12/13): the probe reconstruction is
# faithful only if the baseline scripts reproduce them
AUDIT_EXPECTED_B = {("plasmid", "virus"): 4.28, ("plasmid", "phage_plasmid"): 5.61, ("plasmid", "other"): 5.46,
                    ("virus", "phage_plasmid"): 4.13, ("virus", "other"): 5.92, ("phage_plasmid", "other"): 4.26}


def _steps(path):
    with open(path) as fh:
        return json.load(fh)


def step_problems(steps, where):
    bad = []
    for st in steps:
        if st["rc"] == 0:
            continue
        if st["step"] == "island_marker_sensitivity" and st["rc"] == 3 and "NOT_APPLICABLE:" in st["stderr"]:
            continue
        tail = [x for x in st["stderr"].splitlines() if x.strip()][-1:] or [""]
        bad.append(f"{where}: {st['step']} rc={st['rc']} ({tail[0][:140]})")
    return bad


def fidelity(work, june):
    """Checks that the before side reconstructs what the audit measured."""
    out = []
    pa, pb = (os.path.join(work, "before_ea", f"probe{k}") for k in "AB")
    sa = {x["step"]: x for x in _steps(os.path.join(pa, "steps.json"))}
    sb = {x["step"]: x for x in _steps(os.path.join(pb, "steps.json"))}
    t = read(os.path.join(pa, "genome_ecology", "per_genome_traits.tsv")) \
        if os.path.exists(os.path.join(pa, "genome_ecology", "per_genome_traits.tsv")) else None
    ok = t is not None and len(t) == 57 and set(t["genome_size"]) == {"1859729"}
    out.append(("F1 EA-06 probe A: 57 genomes all genome_size 1,859,729", ok,
                "" if t is None else f"{len(t)} rows, values {sorted(set(t['genome_size']))[:3]}"))
    oe = read(os.path.join(pa, "mge_cooccurrence", "cooccurrence_observed_expected.tsv"))
    ok = "[cooccurrence] 57 genomes with size" in sa["island_mge_cooccurrence"]["stderr"] + \
        sa["island_mge_cooccurrence"]["stdout"] and bool((S.num(oe["observed"]) == S.num(oe["expected"])).all())
    out.append(("F2 EA-12 probe A: 57 genomes with size; observed == expected for all pairs", ok, f"{len(oe)} pairs"))
    ms = sa["island_marker_sensitivity"]
    ok = ms["rc"] == 1 and "[join] 0/24" in ms["stderr"] + ms["stdout"]
    out.append(("F3 EA-02 probe A: '[join] 0/24', exit 1", ok, f"rc={ms['rc']}"))
    mb = sb["island_marker_sensitivity"]["stdout"] + sb["island_marker_sensitivity"]["stderr"]
    ok = "other archaea 4.2% (n=24)" in mb and "source clades nan% (n=0)" in mb and "FINDING:" in mb
    out.append(("F4 EA-00/01 probe B: 'source clades nan% (n=0) vs other archaea 4.2% (n=24)' + FINDING", ok, ""))
    ob = read(os.path.join(pb, "mge_cooccurrence", "cooccurrence_observed_expected.tsv"))
    got = {(a, b): float(e) for a, b, e in zip(ob["class_a"], ob["class_b"], ob["expected"])}
    diff = {k: (v, got.get(k)) for k, v in AUDIT_EXPECTED_B.items() if got.get(k) is None or abs(got[k] - v) > 0.005}
    out.append(("F5 EA-13 probe B: size-decile expectations equal the audit's six values", not diff,
                f"mismatches {diff}" if diff else "6/6 equal"))
    figs, regen, notes = S.baseline_defense_rerender(june)
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import figprobe as F
    rec = S.judge_fig07_record(F._axes(figs["fig_def_07_subtype_enrichment"].axes[0]),
                               regen["defense_subtype_enrichment"])
    ip = S.d_DC03(june)
    ok = rec.state == ip.state == S.DETECTED and rec.numbers.get("wrong") == \
        [w.strip(" '[]") for w in ip.detail.split(": [", 1)[1].split("] (")[0].split(",")]
    out.append(("F6 DC-03 recorded-figure reader reproduces the in-process baseline judgement", ok,
                f"{rec.numbers.get('wrong')}; re-render: {'; '.join(notes)}"))
    return out


def judge(work):
    import ea_signatures as E
    june = S.Material(JUNE, label="june", metadata=META)
    after = S.Material(os.path.join(work, "after"), label="after", metadata=META)
    rows = []
    b, a = S.run_detectors(june, OFFLINE, code="baseline"), S.run_detectors(after, OFFLINE, code="fixed")
    for fid in OFFLINE:
        ok = b[fid].state == S.DETECTED and a[fid].state == S.ABSENT
        rows.append({"id": fid, "kind": "output-visible", "before_source": "June output tables (baseline scripts)",
                     "before_state": b[fid].state, "before_detail": b[fid].detail,
                     "after_source": "fixed scripts, contract-format June inputs", "after_state": a[fid].state,
                     "after_detail": a[fid].detail, "verdict": "PASS" if ok else "FAIL", "note": NOTES.get(fid, "")})
    probes = {k: E.EAMaterial(os.path.join(work, "before_ea", f"probe{k}")) for k in "AB"}
    fixed = {k: E.EAMaterial(os.path.join(work, "after_ea", k)) for k in ("design", "gtdb")}
    rb = {k: E.run_detectors(v) for k, v in probes.items()}
    ra = {k: E.run_detectors(v) for k, v in fixed.items()}
    for fid in E.DETECTORS:
        pb = EA_BEFORE_PROBE[fid]
        bs, af = rb[pb][fid], [ra[k][fid] for k in ("design", "gtdb")]
        ok = bs.state == S.DETECTED and all(x.state == S.ABSENT for x in af)
        rows.append({"id": fid, "kind": "latent (extra analyses)",
                     "before_source": f"baseline scripts on June tables, probe {pb}", "before_state": bs.state,
                     "before_detail": bs.detail, "after_source": "fixed scripts: design | gtdb",
                     "after_state": " | ".join(x.state for x in af),
                     "after_detail": " || ".join(x.detail for x in af), "verdict": "PASS" if ok else "FAIL",
                     "note": NOTES.get(fid, "")})
    for fid, why in NOT_OFFLINE.items():
        rows.append({"id": fid, "kind": "output-visible", "before_source": "", "before_state": "", "before_detail": "",
                     "after_source": "", "after_state": "", "after_detail": "", "verdict": "DEFERRED",
                     "note": f"not offline-measurable ({why}); judged by tools/check_signatures.py on the regenerated run"})
    return rows, fidelity(work, june)


def main():
    try:
        return _main()
    except SystemExit:
        raise
    except Exception as e:  # an oracle that crashes has certified nothing
        import traceback
        traceback.print_exc()
        print(f"OFFLINE_REGRESSION_FAIL: {type(e).__name__}: {e}")
        return 1


def _main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", help="directory with gff_combined/, defensefinder/, fna_combined/ (June)")
    ap.add_argument("--work", help="working directory (default: a temporary directory, removed unless --keep)")
    ap.add_argument("--perm", type=int, default=999, help="permutations for the fixed scripts (default 999)")
    ap.add_argument("--report", help="write the per-signature table (TSV) here")
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    inp = resolve_inputs(a.inputs)
    # absolute: the baseline probes run their scripts from other working directories
    work = os.path.abspath(a.work) if a.work else tempfile.mkdtemp(prefix="offline_regression_")
    os.makedirs(work, exist_ok=True)
    try:
        after = os.path.join(work, "after")
        if os.path.exists(after) or os.path.exists(os.path.join(work, "before_ea")):
            raise SystemExit(f"OFFLINE_REGRESSION_FAIL: work directory {work} is not empty")
        res = build_inputs(after, inp)
        problems = step_problems(run_fixed(after, res, inp, a.perm), "after")
        run_baseline_ea(os.path.join(work, "before_ea"))
        for cfg, meta in (("design", None),
                          ("gtdb", os.path.join(work, "before_ea", "probeA", "inputs", "gtdb_metadata.tsv"))):
            problems += step_problems(run_fixed_ea(os.path.join(work, "after_ea", cfg), res, meta), f"after_ea/{cfg}")
        rows, fid = judge(work)
        rep = pd.DataFrame(rows)
        if a.report:
            os.makedirs(os.path.dirname(os.path.abspath(a.report)), exist_ok=True)
            rep.to_csv(a.report, sep="\t", index=False, lineterminator="\n")
        for r in rows:
            print(f"{r['id']:6s} {r['verdict']:8s} before {r['before_state'] or '-':15s} after {r['after_state'] or '-'}")
        for name, ok, det in fid:
            print(f"{'ok  ' if ok else 'FAIL'} {name}{' -- ' + det if det else ''}")
        for p_ in problems:
            print(f"FAIL step {p_}")
        fails = [r["id"] for r in rows if r["verdict"] == "FAIL"] + [n for n, ok, _ in fid if not ok] + problems
        n_pass = sum(r["verdict"] == "PASS" for r in rows)
        if fails:
            print(f"OFFLINE_REGRESSION_FAIL ({len(fails)}): {fails}")
            return 1
        print(f"OFFLINE_REGRESSION_OK: {n_pass} signatures DETECTED before and ABSENT after "
              f"({len(OFFLINE)} output-visible, {n_pass - len(OFFLINE)} latent); {len(fid)} fidelity checks; "
              f"deferred to I3: {', '.join(NOT_OFFLINE)}")
        return 0
    finally:
        if not a.work and not a.keep:
            shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
