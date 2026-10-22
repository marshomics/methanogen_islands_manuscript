#!/usr/bin/env python3
"""Write the evidence files of leaf 'mge' (tests/mge/evidence/), stamped with the commit they were made from.

  python tests/mge/make_evidence.py june  --base 7e09a8fce30f3c93fe83c0a128ad20897509ed32
  python tests/mge/make_evidence.py morty --job-out hpc/<job>/out

Run from the repository root with GIT_DIR/GIT_WORK_TREE set as for tools/check_leaf.py. Refuses to run when
owned files differ from HEAD (the evidence would not correspond to a commit).

june : re-classifies the June 2026 run with the fixed classifier (contract-conformant copy of the inputs, as in
       tests/mge/conftest.py), runs the must-fix tests against the baseline scripts (git show <base>:...) and against
       this commit, and writes june_before_after.md.
morty: compiles the outputs of the end-to-end job (tests/mge/evidence/morty_job/run_e2e.sh: real geNomad, CheckV
       and CONJscan screen, classifier and legacy entry point, failed re-run) into morty_e2e.md.
"""
import argparse
import datetime
import os
import re
import subprocess
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "bin"))
EVID = os.path.join(HERE, "evidence")
OWNED = ["bin/classify_and_analyze_islands.py", "bin/classify_islands.py", "bin/run_mge_screen.sh", "tests/mge",
         "resolutions/mge.json", "docs/fixes/mge.md"]
MUSTFIX = ["tests/mge/test_june_regression.py::test_no_phage_plasmid_call_rests_on_rad3_or_parb",
           "tests/mge/test_june_regression.py::test_score_only_plasmid_calls_are_not_plasmid",
           "tests/mge/test_june_regression.py::test_scores_not_described_as_calibrated",
           "tests/mge/test_legacy.py::test_legacy_phage_plasmid_needs_plasmid_replication_evidence"]


def git(*a):
    return subprocess.run(["git"] + list(a), cwd=REPO, capture_output=True, text=True, check=True).stdout


def head_commit():
    dirty = [ln for ln in git("status", "--porcelain", "--", *OWNED).splitlines()
             if not ln[3:].startswith("tests/mge/evidence/") and "__pycache__" not in ln]
    if dirty:
        sys.exit("owned files differ from HEAD; commit first:\n" + "\n".join(dirty))
    return git("rev-parse", "HEAD").strip()


def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def md_table(df):
    cols = [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def versions():
    import numpy, scipy, statsmodels
    return "python %s; pandas %s; numpy %s; scipy %s; statsmodels %s" % (
        sys.version.split()[0], pd.__version__, numpy.__version__, scipy.__version__, statsmodels.__version__)


def pytest_nodes(nodes, env_extra):
    env = dict(os.environ, **env_extra)
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-rA"] + nodes, cwd=REPO,
                       capture_output=True, text=True, env=env)
    lines = (p.stdout + p.stderr).splitlines()
    keep = [ln for ln in lines if re.match(r"^(PASSED|FAILED|ERROR) ", ln) or re.match(r"^E\s+(Assertion|assert)", ln)]
    keep = [ln[:400] for ln in keep]
    tail = [ln for ln in lines if re.search(r"\d+ (passed|failed)", ln)]
    return p.returncode, keep + tail[-1:]


def june(args):
    import classify_and_analyze_islands as caa
    from conftest import build_june_workspace, run_classifier
    from mi_common import io as mio
    commit = head_commit()
    tmp = tempfile.mkdtemp(prefix="mge_evidence_")
    ws = build_june_workspace(os.path.join(tmp, "ws"))
    out = os.path.join(tmp, "out")
    run_classifier(ws, out, ["--genome-table", ws["genome_table"], "--metadata", ws["metadata"],
                             "--allow-missing-metadata", "--permutations", "9999"])
    new = tsv(os.path.join(out, "island_mge_classification.tsv"))
    old = tsv(ws["june_classification"])
    old["island_id"] = old["island_id"].map(caa.legacy_island_id)
    m = new.merge(old, on=["accession", "island_id"], suffixes=("", "_june"))
    m["june"] = m["mge_class_june"] + " / " + m["mge_confidence_june"] + " / " + m["decision_rule_june"].str.split().str[0]
    m["fixed"] = m["mge_class"] + " / " + m["mge_confidence"] + " / " + m["decision_rule"].str.split().str[0]
    cross = m.groupby(["june", "fixed"]).size().rename("islands").reset_index()
    per = m[["island_uid", "genomad_seq_name", "june", "fixed", "rep_genes", "par_genes", "plasmid_hallmark_annotations",
             "n_plasmid_markers", "n_plasmid_markers_integrase", "n_corroborations", "tail"]]
    per = per[(m["mge_class_june"] != m["mge_class"]) | (m["mge_confidence_june"] != m["mge_confidence"])]
    car = tsv(os.path.join(out, "cmp_class_carriage_by_group.tsv"))
    car = car[["mge_class", "factor", "test", "contrast", "n_genomes", "odds_ratio", "or_ci_low", "or_ci_high", "p",
               "q_BH", "levels"]]
    for c in ("odds_ratio", "or_ci_low", "or_ci_high", "p", "q_BH"):
        car[c] = [("%.3g" % float(x)) if x not in ("", "nan") else "" for x in car[c]]
    enr = tsv(os.path.join(out, "cargo_enrichment_by_class.tsv"))
    enr = enr[["mge_class", "category", "unit", "n_units_class", "with_class", "n_units_rest", "with_rest", "odds_ratio",
               "p", "q_BH", "p_method"]]
    # provisional proxy families (not a pipeline output): islands in geNomad's plasmid_summary with an identical
    # marker_enrichment and hallmark count and a length in the same 1-kb bin; every other island is its own family
    cls = new.copy()
    key = []
    for r in cls.to_dict("records"):
        me = r.get("genomad_plasmid_marker_enrichment", "")
        if me not in ("", "NA", "nan"):
            key.append("proxy:%s|%s|%dkb" % (me, r.get("genomad_plasmid_n_hallmarks", ""), int(float(r["length_bp"]) // 1000)))
        else:
            key.append("single:" + r["island_uid"])
    fam = dict(zip(cls["island_uid"], key))
    genes = caa.uid_table(caa.apply_legacy_ids(mio.read_tsv(ws["genes"]), "island_genes"), "island_genes")
    cargo = caa.island_cargo(cls, genes)
    pe = caa.cargo_enrichment(cls, cargo, fam_of=fam)
    pe = pe[pe["category"] == "restriction-modification"][["mge_class", "category", "unit", "n_families_class",
                                                           "with_class", "n_families_rest", "with_rest", "n_islands_class",
                                                           "odds_ratio", "p", "q_BH"]]
    so = cls[cls["mge_class"] == "plasmid_score_only"]
    n_proxy = len({fam[u] for u in so["island_uid"]})
    with tempfile.TemporaryDirectory() as bd:
        for f in ("classify_and_analyze_islands.py", "classify_islands.py"):
            open(os.path.join(bd, f), "w").write(git("show", "%s:bin/%s" % (args.base, f)))
        rc_b, lines_b = pytest_nodes(MUSTFIX, {"MGE_CLASSIFIER": os.path.join(bd, "classify_and_analyze_islands.py"),
                                              "MGE_LEGACY": os.path.join(bd, "classify_islands.py")})
    rc_f, lines_f = pytest_nodes(MUSTFIX, {})
    L = ["# Leaf 'mge': June 2026 run re-classified, must-fix tests on baseline and fix", "",
         "pipeline_commit: %s" % commit, "baseline_commit: %s" % args.base,
         "generated: %s (UTC)" % datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M"), "environment: %s" % versions(), "",
         "Inputs: tests/fixtures/june/output (76 islands, 73 genomes), read through --legacy-island-ids (28/76 June "
         "island ids contain '|'; collect_islands.py's safe_island_id rule gives e.g. NoNick.56.HYP_DUF11); genome "
         "table derived from the June "
         "island_summary_per_genome.tsv as in tests/mge/conftest.py; metadata nanopore_metadata_cds.txt with "
         "--allow-missing-metadata (G0315_i2 has no metadata).", "",
         "## 1. Must-fix tests against the baseline scripts (%s)" % args.base[:10], "",
         "pytest exit code %d (expected: failures)." % rc_b, "", "```"] + lines_b + ["```", "",
         "## 2. The same tests against this commit", "", "pytest exit code %d (expected: 0)." % rc_f, "", "```"] + \
        lines_f + ["```", "",
                   "## 3. June classification before (June run) and after (this commit)", "",
                   "June: %s" % ", ".join("%s=%d" % kv for kv in old.groupby(["mge_class"]).size().items()),
                   "", "Fixed: %s" % ", ".join("%s=%d" % kv for kv in new.groupby(["mge_class"]).size().items()), "",
                   md_table(cross), "", "Islands whose class or confidence changed (%d):" % len(per), "",
                   md_table(per), "",
                   "## 4. Genome-level carriage (cmp_class_carriage_by_group.tsv)", "", md_table(car), "",
                   "## 5. Cargo enrichment as run (no valid families table: within-genome permutation, 9999)", "",
                   md_table(enr), "",
                   "## 6. Provisional: restriction-modification enrichment on proxy families", "",
                   "Not a pipeline output. The June island_families.tsv is refused (duplicated island keys), so this "
                   "uses a proxy: islands in geNomad's plasmid_summary with identical marker_enrichment, hallmark "
                   "count and 1-kb length bin form one family; all other islands are singletons. The %d score-only "
                   "islands fall into %d proxy families." % (len(so), n_proxy), "", md_table(pe), ""]
    os.makedirs(EVID, exist_ok=True)
    keep = ["island_uid", "accession", "island_id", "genomad_seq_name", "mge_class", "mge_class_label", "mge_confidence",
            "decision_rule", "mge_class_june", "mge_confidence_june", "decision_rule_june", "virion_module", "tail",
            "n_corroborations", "rep_genes", "par_genes", "plasmid_hallmark_annotations", "n_plasmid_markers",
            "n_plasmid_markers_integrase", "genomad_plasmid_score", "genomad_virus_score", "genomad_chromosome_score",
            "annotation_coverage"]
    tab = m[keep].copy()
    tab.insert(0, "pipeline_commit", commit)
    tab.to_csv(os.path.join(EVID, "june_fixed_classification.tsv"), sep="\t", index=False)
    L.insert(L.index("## 1. Must-fix tests against the baseline scripts (%s)" % args.base[:10]),
             "Per-island table: tests/mge/evidence/june_fixed_classification.tsv.\n")
    path = os.path.join(EVID, "june_before_after.md")
    open(path, "w").write("\n".join(L))
    print("wrote", path, "(commit %s; baseline rc %d; fixed rc %d)" % (commit[:10], rc_b, rc_f))
    if rc_f != 0 or rc_b == 0:
        sys.exit("unexpected test outcome: baseline rc %d, fixed rc %d" % (rc_b, rc_f))


def morty(args):
    commit = head_commit()
    o = args.job_out
    info = open(os.path.join(o, "run_info.txt")).read()
    m = re.search(r"source_commit\s+([0-9a-f]{40})", info)
    if not m or m.group(1) != commit:
        sys.exit("job source commit %s is not HEAD %s: re-run the job from HEAD" % (m.group(1) if m else None, commit))

    def rd(name, n=None):
        p = os.path.join(o, name)
        if not os.path.isfile(p):
            return "(missing: %s)" % name
        lines = open(p, errors="replace").read().rstrip("\n").splitlines()
        return "\n".join(lines if n is None else lines[-n:])
    man = tsv(os.path.join(o, "mge_screen_manifest.tsv"))
    cls = tsv(os.path.join(o, "island_mge_classification.tsv"))
    leg = tsv(os.path.join(o, "legacy_classification.tsv"))
    a = cls.set_index("island_uid")[["mge_class", "mge_confidence", "decision_rule"]].sort_index()
    b = leg.assign(island_uid=leg["accession"] + "__" + leg["island_id"]).set_index("island_uid")[
        ["mge_class", "mge_confidence", "decision_rule"]].sort_index()
    same = a.equals(b)
    if args.reference:      # a classification table made elsewhere: named with the commit it records
        rt = tsv(args.reference)
        made = sorted(set(rt["pipeline_commit"])) if "pipeline_commit" in rt.columns else ["unknown commit"]
        ref_what = "by the classifier of %s (%s)" % (", ".join(c[:7] for c in made), os.path.relpath(args.reference, REPO))
    else:                   # the June fixture classified here, by this commit's classifier (as `june` does)
        from conftest import build_june_workspace, run_classifier
        tmp = tempfile.mkdtemp(prefix="mge_morty_reference_")
        ws = build_june_workspace(os.path.join(tmp, "ws"))
        run_classifier(ws, os.path.join(tmp, "out"), ["--genome-table", ws["genome_table"], "--metadata",
                                                      ws["metadata"], "--allow-missing-metadata", "--permutations",
                                                      "999"])
        rt = tsv(os.path.join(tmp, "out", "island_mge_classification.tsv"))
        ref_what = "at this commit (classified here by this commit's classifier)"
    r = rt.set_index("island_uid")[["mge_class", "mge_confidence", "decision_rule"]]
    j = a.join(r, rsuffix="_fixture")
    diff = j[(j["mge_class"] != j["mge_class_fixture"]) | (j["mge_confidence"] != j["mge_confidence_fixture"])]
    ref = (len(j), diff.reset_index())
    L = ["# Leaf 'mge': end-to-end run with the real tools on morty", "",
         "pipeline_commit: %s" % commit, "generated: %s (UTC)" % datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M"),
         "", "Job script: tests/mge/evidence/morty_job/run_e2e.sh (inputs prepared by prep_inputs.py). June island "
         "sequences (76, read with --legacy-island-ids: '|' -> '_' by the safe_island_id rule), geNomad 1.13.0 + DB 1.9, CheckV 1.1.1 + DB 1.5, CONJScan 2.1 "
         "profiles (hmmsearch --cut_ga); VirSorter2 skipped (--skip-vs2: not initialised in that environment).", "",
         "## Run info", "", "```", info.strip(), "```", "", "## 1. Screen (run_mge_screen.sh)", "", "```",
         rd("screen.log", 25), "```", "", md_table(man), "",
         "## 2. Classifier on the fresh outputs", "", "```", rd("classify.log", 30), "```", "",
         "Classes: %s" % ", ".join("%s/%s=%d" % (k[0], k[1], n) for k, n in
                                    cls.groupby(["mge_class", "mge_confidence"]).size().items()), "",
         "Per-class FASTA (sequences/):", "", "```", rd("sequences_listing.txt"), "```", ""]
    L += ["Compared with the classification of the June fixture outputs (geNomad 1.12.0) %s: %d islands, %d with "
          "a different class or confidence." % (ref_what, ref[0], len(ref[1])), ""]
    if len(ref[1]):
        L += [md_table(ref[1]), ""]
    L += ["## 3. Legacy entry point (classify_islands.py) on the same outputs", "",
          "Identical class, confidence and rule for all islands: %s" % same, "", "```", rd("legacy.log", 12), "```", "",
          "## 4. Failed re-run (changed input, geNomad database missing)", "", "```", rd("screen_stale.log", 12), "```", "",
          "Directory after the failed run:", "", "```", rd("mge_listing_after_failed_run.txt"), "```", "",
          "Classifier on that directory:", "", "```", rd("classify_stale.log", 6), "```", ""]
    os.makedirs(EVID, exist_ok=True)
    path = os.path.join(EVID, "morty_e2e.md")
    open(path, "w").write("\n".join(L))
    print("wrote", path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    j = sub.add_parser("june")
    j.add_argument("--base", default="7e09a8fce30f3c93fe83c0a128ad20897509ed32")
    mo = sub.add_parser("morty")
    mo.add_argument("--job-out", required=True)
    mo.add_argument("--reference", help="a June fixture classification table made elsewhere (named in the evidence with "
                    "the commit it records); default: classify the June fixture here, at this commit")
    a = ap.parse_args()
    june(a) if a.cmd == "june" else morty(a)


if __name__ == "__main__":
    main()
