#!/usr/bin/env python3
"""Gate oracle leaf-F3:P1: the figure title of every figure drawn by compare_groups.py and island_mge_cooccurrence.py
keeps clear of the panels, and nothing is drawn outside the figure.

    python tools/check_figure_layout.py --base 7e7c0d2 [--keep DIR]

Both scripts run twice, as they are in the working tree and as they are in --base, under tools/figprobe.py with
MI_FIGPROBE_LAYOUT=1 (tools/figure_layout.py measures every saved figure on its rendered text), on real inputs:
  compare_groups.py           the June 2026 methanogen run in contract format (tests/stats/stats_june_inputs.py, as
                              tests/stats/make_june_evidence.py uses it), 199 permutations
  island_mge_cooccurrence.py  the classifier counts of the harvested methanogen run
                              (tests/integration/runs/methanogens) with its genome table, the design the run used
                              (nanopore_metadata_cds.txt, species and location) and the settings it recorded
FIGURE_LAYOUT_OK when every figure the working-tree scripts save has no layout issue, the working-tree scripts saved
cmp_family_sharing and fig_co_03_prevalence, and with the --base scripts both of these have a figure-title issue
(so the check can see the defect it is meant to rule out). --keep keeps the outputs (figures, probe JSON).
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import csv
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOLS = os.path.join(REPO, "tools")
TARGETS = {"compare_groups.py": "cmp_family_sharing", "island_mge_cooccurrence.py": "fig_co_03_prevalence"}
RUN = os.path.join(REPO, "tests", "integration", "runs", "methanogens")
DESIGN = os.path.join(REPO, "nanopore_metadata_cds.txt")


def base_bin(base, dest):
    r = subprocess.run(["git", "archive", "--format=tar", base, "bin"], cwd=REPO, capture_output=True)
    if r.returncode != 0:
        sys.exit(f"git archive {base} bin failed: {r.stderr.decode()[-300:]}")
    with tarfile.open(fileobj=io.BytesIO(r.stdout)) as tf:
        tf.extractall(dest, filter="tar") if hasattr(tarfile, "data_filter") else tf.extractall(dest)
    return os.path.join(dest, "bin")


def june_inputs(d):
    sys.path.insert(0, os.path.join(REPO, "tests", "stats"))
    import stats_june_inputs as J  # noqa: E402
    res = J.results_dir(os.path.join(d, "results"))
    fam, mat = J.corrected_families(os.path.join(d, "fam"))
    return ["--results", res, "--family-matrix", mat, "--families", fam, "--perm", "199", "--metadata", J.METADATA,
            "--allow-missing-metadata"]


def cooccurrence_inputs():
    st = os.path.join(RUN, "results", "extra_analyses", "mge_cooccurrence", "analysis_status.tsv")
    rec = {r[0]: r[1] for r in csv.reader(open(st), delimiter="\t") if len(r) >= 2}
    args = ["--counts", os.path.join(RUN, "results", "island_mge_analysis", "per_genome_class_counts.tsv"),
            "--nperm", rec.get("permutations", "9999"), "--seed", rec.get("seed", "1")]
    for k, flag in (("min_islands", "--min-islands"), ("min_class_genomes", "--min-class-genomes")):
        if rec.get(k):
            args += [flag, rec[k]]
    return args + ["--genome-table", os.path.join(RUN, "results", "island_summary_per_genome.tsv"), "--design", DESIGN,
                   "--group-cols", "species,location", "--allow-missing-metadata", "--domain", "A"]


def probe(bindir, script, args, out, tag):
    os.makedirs(out, exist_ok=True)
    rec = os.path.join(out, f"{tag}.figprobe.json")
    env = dict(os.environ, MI_FIGPROBE_LAYOUT="1", MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "figprobe.py"), rec, os.path.join(bindir, script)] + args
                       + ["--outdir", out], cwd=REPO, env=env, capture_output=True, text=True)
    figs = json.load(open(rec)) if os.path.exists(rec) else {}
    return r.returncode, figs, (r.stdout + r.stderr)[-1500:]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base", required=True)
    ap.add_argument("--keep")
    a = ap.parse_args()
    parent = os.path.dirname(REPO)
    tmp = a.keep or tempfile.mkdtemp(prefix="figlayout_", dir=parent if os.access(parent, os.W_OK) else None)
    os.makedirs(tmp, exist_ok=True)
    errs, lines = [], []
    try:
        inputs = {"compare_groups.py": june_inputs(os.path.join(tmp, "june")),
                  "island_mge_cooccurrence.py": cooccurrence_inputs()}
        trees = {"working tree": os.path.join(REPO, "bin"), a.base: base_bin(a.base, os.path.join(tmp, "base"))}
        for label, bindir in trees.items():
            for script, target in TARGETS.items():
                tag = ("head" if label == "working tree" else "base") + "_" + script[:-3]
                rc, figs, tail = probe(bindir, script, inputs[script], os.path.join(tmp, tag), tag)
                if rc != 0:
                    errs.append(f"{label} {script} exited {rc}:\n{tail}")
                    continue
                bad = {k: v.get("layout_issues", ["no layout record"]) for k, v in figs.items()
                       if v.get("layout_issues", ["no layout record"])}
                lines.append(f"{label:12s} {script:28s} {len(figs):3d} figures, {len(bad)} with layout issues")
                for k, v in sorted(bad.items()):
                    lines.append(f"    {k}: {'; '.join(v[:3])}{' ...' if len(v) > 3 else ''}")
                if label == "working tree":
                    if target not in figs:
                        errs.append(f"{script} did not save {target}")
                    if bad:
                        errs.append(f"{script}: {len(bad)} figure(s) with layout issues: {sorted(bad)}")
                elif not any("figure title" in x for x in bad.get(target, [])):
                    errs.append(f"{a.base} {script}: no figure-title issue found in {target} (the check cannot see "
                                f"the defect it rules out)")
    finally:
        if not a.keep:
            shutil.rmtree(tmp, ignore_errors=True)
    print("\n".join(lines))
    if errs:
        print("\n".join(errs))
        sys.exit(1)
    print("FIGURE_LAYOUT_OK")


if __name__ == "__main__":
    main()
