#!/usr/bin/env python3
"""June 2026 regression evidence for the stats leaf (findings L02, L03, L07, L08, CS-00..CS-30).

before  the June run's own tables (tests/fixtures/june/output; scripts of commit 7e09a8f on the bundled, CS-00
        corrupted families)
after   the scripts of this commit on contract-format June inputs (tests/stats/stats_june_inputs.py: safe island
        ids, contract genome table, provisional corrected families, legacy re-BLAST table via --legacy-status)

Usage:  python tests/stats/make_june_evidence.py [--out tests/stats/evidence/june_regression.txt]
The header records pipeline_commit (HEAD of the repository holding this file); run it after the last commit of
the leaf's scripts so the evidence is not stale (tools/check_leaf.py --check evidence).
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stats_june_inputs as J  # noqa: E402

sys.path.insert(0, J.BIN)
import cluster_islands as ci  # noqa: E402
import crispr_match as cm  # noqa: E402
from mi_common import io as mio  # noqa: E402


def git(*args):
    for cmd in (["git", "-C", J.REPO, *args],
                ["git", "--git-dir", os.path.join(os.path.dirname(J.REPO), "mi_gitdir"), *args]):
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode == 0:
            return p.stdout.strip()
    raise RuntimeError("git %s failed" % " ".join(args))


def t(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def f3(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if v != v:
        return "NA"
    return "%.3g" % v


def run_fixed(d, perm):
    res = J.results_dir(os.path.join(d, "results"))
    fam, mat = J.corrected_families(os.path.join(d, "fam"))
    cmap = J.contig_map(d)
    gt = os.path.join(res, "island_summary_per_genome.tsv")
    common = ["--metadata", J.METADATA, "--allow-missing-metadata"]
    jobs = {
        "cg": ("compare_groups.py", ["--results", res, "--outdir", os.path.join(d, "cg"), "--family-matrix", mat,
                                     "--families", fam, "--perm", perm] + common),
        "bd": ("island_betadiv.py", ["--family-matrix", mat, "--genome-table", gt, "--outdir", os.path.join(d, "bd"),
                                     "--perm", perm] + common),
        "rda": ("island_rda.py", ["--family-matrix", mat, "--genome-table", gt, "--outdir", os.path.join(d, "rda"),
                                  "--env-cols", "gc,cds"] + common),
        "rda_j": ("island_rda.py", ["--family-matrix", mat, "--genome-table", gt, "--outdir", os.path.join(d, "rda_j"),
                                    "--env-cols", "gc,cds", "--distance", "jaccard"] + common),
        "occ": ("family_occupancy.py", ["--families", fam, "--status", os.path.join(res, "island_reference_status.tsv"),
                                        "--legacy-status", "--contig-map", cmap, "--genome-table", gt,
                                        "--outdir", os.path.join(d, "occ"), "--perm", perm] + common),
    }
    for k, (script, args) in jobs.items():
        p = J.run(os.path.join(J.BIN, script), args)
        if p.returncode != 0:
            raise RuntimeError(f"{script} failed (exit {p.returncode}):\n{p.stderr[-3000:]}")
    return {"res": res, "fam": fam, "mat": mat, **{k: os.path.join(d, k) for k in jobs}}


def rows_for(a, perm):
    B = J.JUNE
    out = []

    def add(fid, qty, before, after, src):
        out.append((fid, qty, str(before), str(after), src))

    # ---------------------------------------------------------------- universe, load (L02, L03, L08, CS-05)
    bl = t(os.path.join(B, "compare", "stats", "load_tests.tsv"))
    al = t(os.path.join(a["cg"], "stats", "load_tests.tsv")).set_index("factor")
    kw = bl[(bl.factor == "species") & (bl.metric == "islands_per_Mb") & (bl.test == "Kruskal-Wallis")].iloc[0]
    kwn = bl[(bl.factor == "species") & (bl.metric == "n_islands") & (bl.test == "Kruskal-Wallis")].iloc[0]
    nb = sum(int(x) for x in kw["n"].split(";"))
    add("L02", "genomes in the species load test (zero-island genomes)", f"{nb} (zeros dropped)",
        f"{al.loc['species', 'n_genomes']} ({al.loc['species', 'n_zero_island_genomes']} zero-island)",
        "load_tests.tsv")
    add("L03", "species test of island load", f"Kruskal-Wallis on islands/Mb p={f3(kw['p'])} "
        f"(on n_islands p={f3(kwn['p'])})", f"count GLM LR p={f3(al.loc['species', 'p'])}; "
        f"{al.loc['species', 'rate_ratios_95CI']}", "load_tests.tsv")
    add("L03", "location test of island load (conditional on species)", "Kruskal-Wallis / MWU per level",
        f"LR p={f3(al.loc['location', 'p'])}; {al.loc['location', 'rate_ratios_95CI']}", "load_tests.tsv")
    nbg = t(os.path.join(B, "compare", "stats", "load_negbinom_glm.tsv")).set_index("term")
    add("CS-05", "count model", f"NB with alpha fixed at 1; species coef {f3(nbg.loc['species[T.smithii]', 'coef'])} "
        f"p={f3(nbg.loc['species[T.smithii]', 'p'])}, no SE",
        f"{al.loc['species', 'family']} (Pearson dispersion {f3(al.loc['species', 'pearson_dispersion_poisson'])}, "
        f"NB vs Poisson p={f3(al.loc['species', 'nb_vs_poisson_p'])}), offset {al.loc['species', 'offset']}",
        "load_negbinom_glm.tsv -> load_tests.tsv")
    au = t(os.path.join(a["cg"], "stats", "analysis_universe.tsv"))
    rep = t(os.path.join(a["cg"], "metadata_join_report.tsv"))
    miss = rep[(rep["in_universe"].str.lower().isin(["true", "1", "yes"])) &
               (~rep["in_metadata"].str.lower().isin(["true", "1", "yes"]))]["accession"].tolist()
    add("L08", "analysed genomes / without metadata / in design",
        "genomes without metadata dropped silently (inner join; G0315_i2)", f"{len(au)} / {len(miss)} ({','.join(miss)}) / "
        f"{int(au['in_design'].str.lower().isin(['true', '1', 'yes']).sum()) if 'in_design' in au else 'NA'}",
        "analysis_universe.tsv, metadata_join_report.tsv")

    # ---------------------------------------------------------------- families (CS-00)
    calls = J.read(os.path.join(B, "results", "island_calls.tsv"))
    carriers = set(calls["accession"])
    jm = J.read(J.bundled_family_matrix())
    jcols = [c for c in jm.columns if c != "family_id"]
    has_fam = {c for c in jcols if (pd.to_numeric(jm[c], errors="coerce").fillna(0) > 0).any()}
    zeroed = sorted(carriers - has_fam)
    fam = t(a["fam"])
    add("CS-00", "island-carrying genomes without any family in the family matrix", f"{len(zeroed)} of {len(carriers)}",
        f"0 of {fam['accession'].nunique()} ({len(fam)} islands in {fam['family_id'].nunique()} families; "
        "provisional island-id families)", "family_presence_absence.tsv")
    try:
        gtab = mio.load_genome_table(os.path.join(a["res"], "island_summary_per_genome.tsv"))
        ci.family_matrix_for(ci.read_family_matrix(J.bundled_family_matrix()), gtab,
                             list(mio.analysed_genomes(gtab)["accession"]))
        verdict = "accepted"
    except Exception as e:  # noqa: BLE001 - the message is the evidence
        verdict = "rejected: " + str(e).split("\n")[0][:160]
    add("CS-00", "June bundled matrix read by family_matrix_for()", "used as is", verdict, "cluster_islands.py")

    # ---------------------------------------------------------------- PERMANOVA, PERMDISP (CS-03, CS-04)
    bp = t(os.path.join(B, "compare", "stats", "family_permanova.tsv")).set_index("factor")
    ap = t(os.path.join(a["cg"], "stats", "family_permanova.tsv")).set_index("term")
    for fct, other in (("species", "location"), ("location", "species")):
        add("CS-03", f"PERMANOVA {fct}", f"F={f3(bp.loc[fct, 'pseudo_F'])} p={f3(bp.loc[fct, 'p'])} (one factor at a "
            "time, unrestricted permutations; 57 genomes, 29 of them empty through CS-00)",
            f"{fct} | {other}: F={f3(ap.loc[fct, 'F'])} p={f3(ap.loc[fct, 'p'])} (marginal SS, permuted within "
            f"{ap.loc[fct, 'strata']}; n={ap.loc[fct, 'n_genomes']})", "family_permanova.tsv")
    pdp = t(os.path.join(a["cg"], "stats", "family_permdisp.tsv")).set_index("factor")
    add("CS-04", "genomes without families in distance analyses",
        "two empty genomes at D=0 (406 of 1596 pairs); island-free genomes absent from the matrix",
        f"excluded and counted: {ap.loc['species', 'n_excluded_no_family']}", "family_permanova.tsv")
    add("CS-03", "PERMDISP species", "not run", f"F={f3(pdp.loc['species', 'F'])} p={f3(pdp.loc['species', 'p'])} "
        f"({pdp.loc['species', 'mean_distance_to_centroid']})", "family_permdisp.tsv")

    # ---------------------------------------------------------------- composition (CS-06, CS-07)
    bm = t(os.path.join(B, "compare", "stats", "mge_class_enrichment_by_species.tsv"))
    am = t(os.path.join(a["cg"], "stats", "mge_class_enrichment_by_species.tsv"))
    for cls in ("other", "plasmid"):
        b = bm[(bm.mge_class == cls) & (bm.group == "smithii")]
        r = am[am.mge_class == cls]
        bb = (f"island-level Fisher OR={f3(b.iloc[0]['odds_ratio'])} p={f3(b.iloc[0]['p'])} "
              f"({len(bm[bm.mge_class == cls])} mirrored rows)") if len(b) else "no row"
        aa = (f"genome-level carriers {r.iloc[0]['carriers_level']}/{r.iloc[0]['n_genomes_level']} vs "
              f"{r.iloc[0]['carriers_reference']}/{r.iloc[0]['n_genomes_reference']}, OR_MH={f3(r.iloc[0]['or_mh'])} "
              f"p={f3(r.iloc[0]['p'])} ({len(r)} row)") if len(r) else "no row"
        add("CS-06", f"MGE class '{cls}' smithii vs intestini", bb, aa, "mge_class_enrichment_by_species.tsv")
    notes = t(os.path.join(a["cg"], "stats", "notes.tsv"))
    src = os.path.join(B, "compare", "stats", "source_enrichment_by_species.tsv")
    nsrc = len(t(src)) if os.path.exists(src) else 0
    srcnote = notes[notes.apply(lambda r: "source" in " ".join(r.values).lower(), axis=1)]
    add("CS-07", "caller-source enrichment", f"{nsrc} rows tested (one category: TIGER)",
        ("not tested: " + srcnote.iloc[0].values[-1][:120]) if len(srcnote) else "not written", "notes.tsv")

    # ---------------------------------------------------------------- sharing (CS-08)
    bs = t(os.path.join(B, "compare", "stats", "family_sharing_classification.tsv"))
    asc = t(os.path.join(a["cg"], "stats", "family_sharing_classification.tsv"))
    an = t(os.path.join(a["cg"], "stats", "family_sharing_null.tsv")).set_index("factor")
    scol = next(c for c in asc.columns if c.startswith("scope_species"))
    add("CS-08", "families: cross-species / single-species / singleton",
        "%d / %d / (singletons counted as single-species)" % ((bs.scope_species == "cross-species").sum(),
                                                             (bs.scope_species == "single-species").sum()),
        "%d / %d / %d; null mean cross %s, two-sided p=%s" % (
            (asc[scol] == "cross-species").sum(), (asc[scol] == "single-species").sum(),
            asc[scol].str.startswith("singleton").sum(), f3(an.loc["species", "null_mean_cross"]),
            f3(an.loc["species", "p_two_sided"])), "family_sharing_classification.tsv, family_sharing_null.tsv")
    dd = notes[notes.apply(lambda r: "distance-decay" in " ".join(r.values).lower() or
                           "distance_decay" in " ".join(r.values).lower(), axis=1)]
    add("CS-10", "distance-decay Mantel", "two-sided whenever lat/lon exist; not run (no lat/lon)",
        (dd.iloc[0].values[-1][:140] if len(dd) else "no note"), "notes.tsv")

    # ---------------------------------------------------------------- beta diversity (CS-23..CS-26)
    bb = t(os.path.join(B, "compare", "betadiv", "betadiversity_by_group.tsv")).set_index("comparison")
    ab = t(os.path.join(a["bd"], "betadiversity_by_group.tsv"))
    abt = t(os.path.join(a["bd"], "betadiversity_tests.tsv"))
    g = ab.set_index(["factor", "component"])
    add("CS-24", "within-species turnover / nestedness",
        f"{f3(bb.loc['within_species', 'mean_turnover_sim'])} / {f3(bb.loc['within_species', 'mean_nestedness_sne'])}",
        f"{f3(g.loc[('species', 'turnover_sim'), 'mean_within'])} / "
        f"{f3(g.loc[('species', 'nestedness_sne'), 'mean_within'])} (n={g.loc[('species', 'turnover_sim'), 'n_genomes']}, "
        f"{g.loc[('species', 'turnover_sim'), 'n_excluded_no_family']} empty genomes excluded)",
        "betadiversity_by_group.tsv")
    add("CS-24", "within-location turnover / nestedness",
        f"{f3(bb.loc['within_location', 'mean_turnover_sim'])} / {f3(bb.loc['within_location', 'mean_nestedness_sne'])}",
        f"{f3(g.loc[('location', 'turnover_sim'), 'mean_within'])} / "
        f"{f3(g.loc[('location', 'nestedness_sne'), 'mean_within'])}", "betadiversity_by_group.tsv")
    r = abt[(abt.factor == "species") & (abt.component == "turnover_sim")].iloc[0]
    add("CS-23", "species turnover test", f"pairwise MWU p={f3(bb.loc['within_species', 'MWU_turnover_within_vs_between_p'])}",
        f"genome-label permutation within location p={f3(r['p'])} (one-sided); between-within {f3(r['estimate'])} "
        f"jackknife 95% CI [{f3(r['jackknife_ci_low'])}, {f3(r['jackknife_ci_high'])}]", "betadiversity_tests.tsv")
    be = t(os.path.join(B, "compare", "betadiv", "family_endemism.tsv"))
    ae = t(os.path.join(a["bd"], "family_endemism.tsv"))
    ccol = next(c for c in ae.columns if c in ("class", "endemism_class", "category"))
    es = t(os.path.join(a["bd"], "endemism_by_site.tsv"))
    add("CS-25", "endemism classes", "; ".join("%s %d" % (k, v) for k, v in be["category"].value_counts().items()),
        "; ".join("%s %d" % (k, v) for k, v in ae[ccol].value_counts().items()) + "; site null p: " +
        ", ".join("%s %s" % (s, f3(p)) for s, p in zip(es["site"], es["p_more_private_than_null"])),
        "family_endemism.tsv, endemism_by_site.tsv")
    co = t(os.path.join(a["bd"], "family_cooccurrence.tsv"))
    if len(co):
        q = pd.to_numeric(co.get("q_BH", pd.Series(dtype=str)), errors="coerce")
        aco = f"{len(co)} pairs, {int(pd.to_numeric(co['p'], errors='coerce').notna().sum())} testable, {int((q < 0.05).sum())} q<0.05"
    else:
        aco = "no family in the prevalence window"
    add("CS-26", "family co-occurrence", "prevalence window [9,48] left 0 families: no file, no message", aco, "family_cooccurrence.tsv")

    # ---------------------------------------------------------------- db-RDA (L07, CS-20..CS-22)
    br = t(os.path.join(B, "compare", "rda", "rda_tests.tsv")).set_index("predictor_set")
    bv = t(os.path.join(B, "compare", "rda", "rda_variance_partition.tsv")).set_index("fraction")
    ar = t(os.path.join(a["rda"], "rda_tests.tsv"))
    av = t(os.path.join(a["rda"], "rda_variance_partition.tsv"))
    avj = t(os.path.join(a["rda_j"], "rda_variance_partition.tsv"))
    add("L07", "environment predictor set", f"default gc;cds (adj R2 {f3(br.loc['environment', 'adj_R2'])})",
        "only with --env-cols (here gc,cds)", "rda_tests.tsv")
    cond = ar[ar.test_type == "conditional"].set_index("predictor_set")
    for s in cond.index:
        add("CS-20", f"unique fraction {s}", ("unique_%s adj R2 %s, untested" % (
            "geography" if s == "location" else s,
            f3(bv.loc["unique_%s" % ("geography" if s == "location" else s), "adj_R2"]))
            if "unique_%s" % ("geography" if s == "location" else s) in bv.index else "not reported"),
            f"partial db-RDA F={f3(cond.loc[s, 'pseudo_F'])} p={f3(cond.loc[s, 'p_perm'])} "
            f"adj R2 {f3(cond.loc[s, 'adj_R2'])} (| {cond.loc[s, 'conditioned_on']})", "rda_tests.tsv")
    add("CS-21", "negative eigenvalue mass (plain Jaccard / sqrt-Jaccard)",
        "Jaccard only; not reported (audit: 0.2% on the bundled matrix)",
        f"{f3(100 * float(avj['negative_eigenvalue_fraction'].iloc[0]))}% / "
        f"{f3(100 * float(av['negative_eigenvalue_fraction'].iloc[0]))}%", "rda_variance_partition.tsv")
    gx = t(os.path.join(a["rda"], "rda_genomes.tsv"))
    ucol = next(c for c in gx.columns if c in ("used", "in_model"))
    rcol = next(c for c in gx.columns if c in ("reason_excluded", "reason", "excluded_reason"))
    exc = gx[~gx[ucol].str.lower().isin(["true", "1", "yes"])][rcol].value_counts().to_dict()
    add("CS-22", "genomes excluded from db-RDA", "missing covariates mean-imputed silently (gc, cds complete in June)",
        str(exc), "rda_genomes.tsv")

    # ---------------------------------------------------------------- occupancy (CS-11..CS-13)
    truth = set(zip(fam["family_id"], fam["accession"]))
    bo = t(os.path.join(B, "results", "family_occupancy", "family_genome_occupancy_long.tsv"))
    bpres = set(zip(bo.loc[bo.state == "present", "family_id"], bo.loc[bo.state == "present", "accession"]))
    ao = t(os.path.join(a["occ"], "family_genome_occupancy_long.tsv"))
    apres = set(zip(ao.loc[ao.state == "present", "family_id"], ao.loc[ao.state == "present", "accession"]))
    add("CS-11", "true (family, genome) carriage pairs labelled present", f"{len(truth & bpres)} of {len(truth)}",
        f"{len(truth & apres)} of {len(truth)}", "family_genome_occupancy_long.tsv")
    so = t(os.path.join(a["occ"], "site_occupants.tsv"))
    vc = so.loc[so.reblast_status == "interrupted", "verdict"].value_counts().to_dict()
    add("CS-11", "interrupted sites: same / other / unknown occupant", "all 'occupied_by_other' (unchecked)",
        f"{vc.get('same', 0)} / {vc.get('other', 0)} / {vc.get('unknown', 0)}", "site_occupants.tsv")
    bc = t(os.path.join(B, "results", "family_occupancy", "family_carriage_by_group.tsv"))
    ac = t(os.path.join(a["occ"], "family_carriage_by_group.tsv"))
    b1 = bc[(bc.factor == "species") & (bc.family_id == "fam_00001") & (bc.group == "smithii")].iloc[0]
    a1 = ac[(ac.factor == "species") & (ac.family_id == "fam_00001")].iloc[0]
    add("CS-12", "fam_00001 smithii vs intestini carriage", f"present {b1['present']} / absent {b1['confirmed_absent']} "
        f"vs {b1['present_other']} / {b1['absent_other']}; Fisher p={f3(b1['p'])}",
        f"present {a1['present_level']} / empty-site absent {a1['empty_site_absent_level']} vs "
        f"{a1['present_reference']} / {a1['empty_site_absent_reference']}; OR_MH={f3(a1['or_mh'])} "
        f"p={f3(a1['p'])} (within {a1['strata']})", "family_carriage_by_group.tsv")
    qa = pd.to_numeric(ac["q_BH"], errors="coerce")
    qb = pd.to_numeric(bc["q_BH"], errors="coerce")
    add("CS-12", "carriage rows / tested / q<0.05", f"{len(bc)} / {int(pd.to_numeric(bc['p'], errors='coerce').notna().sum())} "
        f"/ {int((qb < 0.05).sum())} (mirrored rows)", f"{len(ac)} / {int(pd.to_numeric(ac['p'], errors='coerce').notna().sum())} "
        f"/ {int((qa < 0.05).sum())}", "family_carriage_by_group.tsv")
    st = J.read(os.path.join(B, "results", "island_reference_status.tsv"))
    add("CS-13", "re-BLAST subjects resolved to genomes", "last-file-wins contig map",
        f"{st['ref_subject'].nunique()} subjects via --contig-map; duplicate contig ids are an error (none in June)",
        "family_occupancy.py --legacy-status")

    # ---------------------------------------------------------------- CRISPR (CS-14, CS-16)
    h = J.read(os.path.join(B, "compare", "crispr", "crispr_spacer_island_hits.tsv"))
    lost = int((h["family_id"].str.strip() == "").sum()) if "family_id" in h else len(h)
    fam_of = dict(zip(fam["island_uid"], fam["family_id"]))
    h2 = h.copy()
    h2["target_island_uid"] = h2["target_accession"] + "__" + h2["target_island"].map(J.sid)
    h2["family_id"] = h2["target_island_uid"].map(fam_of)
    s = cm.summarize(h2, "family_id").set_index("family_id")
    bsum = t(os.path.join(B, "compare", "crispr", "crispr_targeting_summary.tsv")).set_index("family_id")
    add("CS-14", "spacer hits without a family", f"{lost} of {len(h)}", f"{int(h2['family_id'].isna().sum())} of {len(h2)}",
        "crispr_spacer_island_hits.tsv")
    add("CS-16", "fam_00002 targeting", f"{bsum.loc['fam_00002', 'n_spacer_hits']} hits, "
        f"{bsum.loc['fam_00002', 'n_distinct_host_genomes']} hosts",
        f"{s.loc['fam_00002', 'n_spacer_island_pairs']} spacer-island pairs, {s.loc['fam_00002', 'n_distinct_spacers']} "
        f"distinct spacers, {s.loc['fam_00002', 'n_distinct_host_genomes']} hosts", "crispr_targeting_summary.tsv")

    for fid, why in (("CS-01", "island sequences are not in the bundle (skani not rerun); see test_stats_cluster.py"),
                     ("CS-02", "skani ran in June; failure path tested in test_stats_cluster.py"),
                     ("CS-09", "June within_family_ani.tsv has thresholded edges keyed by bare ids; refused, see tests"),
                     ("CS-15", "no raw BLAST table in the bundle; see test_stats_crispr.py"),
                     ("CS-17", "no island CRISPR arrays in the bundle; see test_stats_crispr.py"),
                     ("CS-18", "run_crispr.sh not rerun on June genomes; end-to-end test with minced+BLAST"),
                     ("CS-19", "as CS-18"),
                     ("CS-27", "no host tree in the bundle; see test_stats_phylo.py"),
                     ("CS-28", "as CS-27"), ("CS-29", "as CS-27"),
                     ("CS-30", "genome_distance.py was not run in June; see test_stats_genome_distance.py")):
        add(fid, "June measurement", "n/a", "n/a", why)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(HERE, "evidence", "june_regression.txt"))
    ap.add_argument("--perm", type=int, default=999)
    args = ap.parse_args(argv)
    head = git("rev-parse", "HEAD")
    dirty = git("status", "--porcelain", "--", "bin", "tests/stats")
    with tempfile.TemporaryDirectory(prefix="june_evidence_") as d:
        a = run_fixed(d, args.perm)
        rows = rows_for(a, args.perm)
    lines = [f"pipeline_commit={head}", f"base_commit={J.BASE_COMMIT}",
             f"worktree_clean_for_bin_and_tests_stats={'yes' if not dirty else 'no'}",
             f"permutations={args.perm}\tseed=0",
             f"python={sys.version.split()[0]}\tnumpy={np.__version__}\tpandas={pd.__version__}",
             "before=June 2026 run tables (tests/fixtures/june/output), scripts of base_commit on the bundled families",
             "after=scripts of pipeline_commit on contract-format June inputs (tests/stats/stats_june_inputs.py)",
             "", "finding\tquantity\tbefore\tafter\tsource"]
    lines += ["\t".join(r) for r in rows]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {args.out} ({len(rows)} rows; pipeline_commit={head[:12]})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
