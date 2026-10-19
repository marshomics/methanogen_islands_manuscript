#!/usr/bin/env python3
"""Summarise a run of the fixed collect_islands.py / island_reblast.py / plot_islands.py on the complete June
output (73 genomes) against the June tables in tests/fixtures/june/output/results, as evidence.

The run itself is tests/aggregation/june_validation_job.sh, executed on morty against the June per-genome
directory (read-only) with the production environment; this script reads its out/ directory:

    python tests/aggregation/june_validation.py --run-dir hpc/<job>/out \
        [--out tests/aggregation/evidence/june_validation_morty.tsv]

The evidence table starts with '# pipeline_commit: <sha>' taken from <run-dir>/commit.txt (the commit whose
`git archive` was run); the script refuses to write it when that commit is not HEAD.
"""
import argparse
import os
import re
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output", "results")


def rd(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, help="out/ directory of june_validation_job.sh")
    ap.add_argument("--out", default=os.path.join(HERE, "evidence", "june_validation_morty.tsv"))
    a = ap.parse_args(argv)
    R = os.path.join(a.run_dir, "results")
    commit = open(os.path.join(a.run_dir, "commit.txt")).read().split()[0]
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    if commit != head:
        raise SystemExit("run-dir commit %s is not HEAD %s: re-run the job at HEAD" % (commit, head))
    sge = open(os.path.join(a.run_dir, "sge_aggval.log"), errors="replace").read()
    host = (re.search(r"running on: (\S+) slots=(\S+) jobid=(\S+)", sge) or [None])
    blast = re.search(r"blastn: (\S+)", sge)
    rc = dict(l.split(" rc=") for l in open(os.path.join(a.run_dir, "rc.txt")).read().split("\n") if " rc=" in l)
    rows = []
    add = lambda finding, metric, june, new, note="": rows.append([finding, metric, str(june), str(new), note])

    # ---------------------------------------------------------------- genome table (CC-14, CC-13)
    js, vs = rd(os.path.join(JUNE, "island_summary_per_genome.tsv")), rd(os.path.join(R, "island_summary_per_genome.tsv"))
    add("CC-14", "genomes in genome table", len(js), len(vs), "one row per logs/genomes.list entry")
    add("CC-14", "status counts", js["status"].value_counts().to_dict(), vs["status"].value_counts().to_dict())
    m = js.merge(vs, on="genome", suffixes=("_j", "_v"))
    add("CC-14", "June MISSING_islesFinal genomes, new status", int((m.status_j == "MISSING_islesFinal").sum()),
        m.loc[m.status_j == "MISSING_islesFinal", "status_v"].value_counts().to_dict(), "from run.log completion records")
    add("CC-14", "status_source", "", vs["status_source"].value_counts().to_dict())
    add("CC-14", "resubmit list (failed/not_run)", "13 (MISSING_islesFinal)",
        sum(1 for l in open(os.path.join(R, "genomes_without_islesFinal.txt")) if l.strip()))
    nj = pd.to_numeric(m.n_islands_j, errors="coerce").fillna(0).astype(int)
    add("CC-14", "n_islands equal per genome", "", "%d/%d" % (int((nj == m.n_islands_v.astype(int)).sum()), len(m)),
        "total %d vs %d" % (nj.sum(), m.n_islands_v.astype(int).sum()))
    c = m[m.status_j == "completed"]
    for col in ("genome_length_bp", "n_replicons", "total_island_bp", "n_rejected"):
        add("CC-14", "%s equal (June-completed genomes)" % col, "", "%d/%d" % (int((c[col + "_j"] == c[col + "_v"]).sum()), len(c)))
    jr, vr = rd(os.path.join(JUNE, "replicon_summary.tsv")), rd(os.path.join(R, "replicon_summary.tsv"))
    add("CC-13", "replicon_summary rows", len(jr), len(vr), "rows for every analysed genome")
    add("CC-13", "replicon rows with blank GC", int((jr["gc_pct"] == "").sum()), int((vr["gc_pct"] == "").sum()))

    # ---------------------------------------------------------------- islands and cargo (CC-11, CC-12, CC-15, CC-16)
    jc, vc = rd(os.path.join(JUNE, "island_calls.tsv")), rd(os.path.join(R, "island_calls.tsv"))
    jc["iid"] = jc["island_id"].str.replace("|", "_", regex=False)
    mm = jc.merge(vc, left_on=["genome", "iid"], right_on=["genome", "island_id"], suffixes=("_j", "_v"))
    add("CC-16", "islands matched by island_id ('|' -> '_')", len(jc), "%d of %d" % (len(mm), len(vc)))
    add("CC-16", "island ids containing '|' (June) / in new island_id", int(jc["island_id"].str.contains("|", regex=False).sum()),
        int(vc["island_id"].str.contains("|", regex=False).sum()))
    for col in ("start", "end", "strand", "length_bp", "coord", "type_class", "source_class", "site_class", "supp", "score",
                "delta_GC", "foreign", "n_cds", "n_integrase"):
        add("CC-16" if col == "site_class" else "regression", "%s equal" % col, "", "%d/%d" % (int((mm[col + "_j"] == mm[col + "_v"]).sum()), len(mm)))
    add("CC-11", "column 8 name", "pct_support" if "pct_support" in jc else "", "supp_pct_of_genome_max" if "supp_pct_of_genome_max" in vc else "")
    jg, vg = rd(os.path.join(JUNE, "island_genes.tsv")), rd(os.path.join(R, "island_genes.tsv"))
    jg["iid"] = jg["island_id"].str.replace("|", "_", regex=False)
    vg["iid"] = vg["island_id"]
    g = jg.merge(vg, on=["genome", "iid", "gene_start", "gene_end"], suffixes=("_j", "_v"))
    add("CC-12", "gene rows (June/new/matched)", len(jg), "%d/%d" % (len(vg), len(g)))
    add("CC-12", "category counts", jg["category"].value_counts().to_dict(), vg["category"].value_counts().to_dict())
    moved = g[(g.category_j == "hypothetical") & (g.category_v != "hypothetical")]
    add("CC-12", "June 'hypothetical' genes now categorised", "", len(moved),
        "evidence %s; categories %s" % (moved.category_evidence.str.split(":").str[0].value_counts().to_dict(),
                                         moved.category_v.value_counts().to_dict()))
    add("CC-12", "genes newly 'hypothetical'", "", int(((g.category_j != "hypothetical") & (g.category_v == "hypothetical")).sum()))
    mm["dh"] = mm.n_hypothetical_j.astype(int) - mm.n_hypothetical_v.astype(int)
    per = moved.groupby(["genome", "iid"]).size()
    both = pd.concat([mm.set_index(["genome", "iid"])["dh"], per.rename("moved")], axis=1).fillna(0)
    add("CC-15", "n_hypothetical change explained by newly categorised genes", "",
        "%s (%d islands, %d genes)" % (bool((both["dh"] == both["moved"]).all()), int((mm.dh != 0).sum()), int(mm.dh.sum())))

    # ---------------------------------------------------------------- re-BLAST (CC-17 .. CC-22, L11)
    st, su = rd(os.path.join(R, "island_reference_status.tsv")), rd(os.path.join(R, "island_presence_absence.tsv"))
    jst, jsu = rd(os.path.join(JUNE, "island_reference_status.tsv")), rd(os.path.join(JUNE, "island_presence_absence.tsv"))
    add("CC-20", "status rows (June: per contig; new: per reference genome)", len(jst), len(st))
    add("CC-20", "(island, reference genome) pairs unique", "", bool(st[["island_uid", "ref_accession"]].drop_duplicates().shape[0] == len(st)))
    add("CC-18", "status counts", jst["status"].value_counts().to_dict(), st["status"].value_counts().to_dict())
    add("CC-21", "summary status", "", su["status"].value_counts().to_dict())
    add("CC-20", "reference genomes per DB (min-max)", "", "%s-%s" % (su.n_ref_genomes_in_db.astype(int).min(), su.n_ref_genomes_in_db.astype(int).max()))
    add("CC-20", "self hits dropped", "", int(su.n_self_hits_dropped.astype(int).sum()))
    jsu["uid"] = jsu.accession + "__" + jsu.island_id.str.replace("|", "_", regex=False)
    s = su.merge(jsu, left_on="island_uid", right_on="uid", suffixes=("_v", "_j"))
    av, aj = s.n_island_absent_v.astype(int), s.n_island_absent_j.astype(int)
    add("CC-17", "island_absent total; equal per island", aj.sum(), "%d; %d/%d islands equal" % (av.sum(), int((av == aj).sum()), len(s)))
    # June rows are per (island, reference contig), new rows per (island, reference genome): compare per pair
    c2g = dict(zip(st.ref_contig, st.ref_accession))
    jst["pair"] = (jst.accession + "__" + jst.island_id.str.replace("|", "_", regex=False) + "|"
                   + [c2g.get(x) or re.sub(r"_c\d+$", "", x) for x in jst.ref_subject])
    st["pair"] = st.island_uid + "|" + st.ref_accession
    ji = jst[jst.status == "interrupted"].drop_duplicates("pair")
    to = ji[["pair"]].merge(st[["pair", "status"]], on="pair", how="left")["status"].replace("", "no new row")
    add("CC-18", "June 'interrupted' (island, reference genome) pairs -> new status", len(ji),
        to.fillna("no new row").value_counts().to_dict(), "partition of the June pairs")
    jp = jst.drop_duplicates("pair")[["pair", "status"]]
    src = []
    for k in ("interrupted_same_size", "other_insertion", "rearranged"):
        f = st[st.status == k][["pair"]].merge(jp, on="pair", how="left")["status"].fillna("no June row")
        src.append("%s %d <- June %s" % (k, len(f), f.value_counts().to_dict()))
    add("CC-18", "new insertion classes: total <- June status of the same pairs", "", "; ".join(src))
    add("CC-20", "one_flank_only (June per contig) -> one_flank_only + split_by_contig_break (per genome)",
        int(s.n_one_flank_only_j.astype(int).sum()), "%d + %d" % (s.n_one_flank_only_v.astype(int).sum(), s.n_split_by_contig_break.astype(int).sum()))
    add("CC-20", "islands with more one_flank_only references than reference genomes", "", int((s.n_one_flank_only_v.astype(int) > s.n_ref_genomes_in_db.astype(int)).sum()))
    o = st[(st.island_id == "NoNick.57.HYP") & (st.ref_accession == "G0174_i2")]
    jo = jst[(jst.island_id == "NoNick.57.HYP") & (jst.ref_subject == "G0174_i2_c1")]
    add("CC-17", "origin-spanning pairs vs G0174_i2_c1 (no --assembly-info)", ";".join(jo.status + ":" + jo.get("gap_bp", pd.Series([""] * len(jo)))),
        ";".join(o.status), "notes: " + (o.notes.iloc[0] if len(o) else ""))
    add("CC-22", "longest island_absent_refs list (entries); '...' present", "", "%d; %s" % (
        su.island_absent_refs.map(lambda x: len([t for t in x.split(";") if t])).max(), bool(su.island_absent_refs.str.contains(r"\.\.\.", regex=True).any())))
    sens = rd(os.path.join(R, "island_presence_absence_sensitivity.tsv"))
    sa = sens[sens.stratum == "all"] if (sens.stratum == "all").any() else sens
    na = sa.n_island_absent.astype(int)
    add("CC-19", "grid points; island_absent range over grid", "", "%d; %d-%d" % (len(sa), na.min(), na.max()),
        "min at %s; max at %s" % (sa.loc[na.idxmin(), ["min_pident", "min_cov", "gap_max", "min_flank"]].tolist(),
                                  sa.loc[na.idxmax(), ["min_pident", "min_cov", "gap_max", "min_flank"]].tolist()))
    idt = rd(os.path.join(R, "island_presence_absence_flank_identity.tsv"))
    for _, r in idt.iterrows():
        add("CC-19", "flank identity (%s): n, q05, median, frac below cut-off %s" % (r["stratum"], r["cutoff"]), "",
            "%s, %s, %s, %s" % (r["n_flank_hits"], r["q05"], r["median"], r["frac_below_cutoff"]))

    # ---------------------------------------------------------------- plots and tests
    pl = open(os.path.join(a.run_dir, "plots.log")).read()
    fl = re.search(r"figures: .*", pl)
    add("CC-31", "plot_islands summary line", "", fl.group(0) if fl else "")
    glm = os.path.join(a.run_dir, "plots", "bio_10_load_vs_genome_size_glm.tsv")
    if os.path.exists(glm):
        t = rd(glm)
        r = t[t.term.str.contains("log2_genome_Mb")].iloc[0]
        add("CC-28", "bio_10 GLM (family, n, rate ratio per doubling [95% CI], LR p)", "",
            "%s, %s, %.3g [%.3g, %.3g], %.3g" % (r["family"], r["n"], float(r["rate_ratio"]), float(r["rr_ci_low"]),
                                                float(r["rr_ci_high"]), float(r["lr_p"])),
            "%d analysed genomes with 0 islands included" % int(((vs["status"] == "no_islands")).sum()))
    pt = open(os.path.join(a.run_dir, "pytest.log")).read().strip().splitlines()
    add("tests", "pytest tests/aggregation tests/common -m 'not morty' on morty", "", pt[-1] if pt else "")
    hdr = ["# pipeline_commit: %s" % commit,
           "# run: tests/aggregation/june_validation_job.sh on %s (SGE job %s, %s slots); BLAST+ %s; exit codes %s"
           % (host.group(1) if host else "?", host.group(3) if host else "?", host.group(2) if host else "?",
              blast.group(1) if blast else "?", rc),
           "# inputs: June per-genome output (read-only) /ebio/abt3_scratch/jmarsh/software/meth_islands/output/per_genome",
           "# compared with: tests/fixtures/june/output/results (tables written by the baseline scripts in June)"]
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("\n".join(hdr) + "\n" + "\t".join(["finding", "metric", "june", "fixed", "note"]) + "\n")
        for r in rows:
            fh.write("\t".join(x.replace("\t", " ").replace("\n", " ") for x in r) + "\n")
    print("wrote %s (%d metrics, pipeline_commit %s)" % (a.out, len(rows), commit[:12]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
