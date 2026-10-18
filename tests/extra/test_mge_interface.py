"""Post-merge MGE classifier interface (driver notice after the MGE leaf returned).

island_mge_classification.tsv and per_genome_class_counts.tsv are keyed by island_uid / accession; mge_class takes the
values virus, phage_plasmid, ICE, IME, plasmid, plasmid_score_only, other and unclassified; the counts table has a row
for every analysed genome (zero-island genomes included) with status and n_islands. plasmid_score_only (geNomad
plasmid score without plasmid marker support) is a provisional class of its own here: tested or modelled like any
class, flagged in tables and figures, never merged into 'plasmid'. Tables written before the MGE fix keep working
through explicit legacy paths.

The new-format June inputs are built from the MGE leaf's June reclassification (fixtures/README.md)."""
import random

import dendropy
import numpy as np
import pytest

from extra_testlib import (JUNE_CLASS, JUNE_COUNTS, JUNE_DESIGN, MGE_CLASS_ORDER, gtdb_meta_local, june_fixed_class_table,
                           june_fixed_counts, june_genome_table, read_tsv, run_script, svg_text)


@pytest.fixture(scope="module")
def newfmt(tmp_path_factory):
    d = tmp_path_factory.mktemp("mge_newfmt")
    gt = june_genome_table(d / "gt.tsv")
    labels = read_tsv(gt)["accession"].tolist()
    taxa = dendropy.TaxonNamespace(labels)
    tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.3, taxon_namespace=taxa,
                                                      num_extant_tips=len(labels), rng=random.Random(3))
    for e in tree.edges():
        if e.length is None:
            e.length = 0.0
    tree.write(path=str(d / "tree.nwk"), schema="newick", suppress_rooting=True)
    return {"d": d, "gt": gt, "counts": june_fixed_counts(d / "counts.tsv", gt),
            "cls": june_fixed_class_table(d / "cls.tsv"), "meta": gtdb_meta_local(d / "meta.tsv"),
            "tree": d / "tree.nwk"}


def test_ea12_ea17_cooccurrence_on_fixed_classifier_counts(newfmt):
    """EA-12, EA-17: on the fixed classifier's June counts (zero-island genomes, status and n_islands columns, eight
    classes) only the class columns are classes; classes without carriers (plasmid, phage_plasmid, ICE, IME) never
    enter a pair; plasmid_score_only is tested as its own provisional class, flagged in class_prevalence.tsv, in every
    pair containing it and in the figures, and never merged into plasmid."""
    out = newfmt["d"] / "co"
    p = run_script("island_mge_cooccurrence.py", ["--counts", newfmt["counts"], "--genome-table", newfmt["gt"],
                                                  "--design", JUNE_DESIGN, "--allow-missing-metadata", "--outdir", out,
                                                  "--nperm", 499])
    assert p.returncode == 0, p.stderr
    assert "no n_islands column" not in p.stderr and "ignoring non-numeric" not in p.stderr
    prev = read_tsv(out / "class_prevalence.tsv").set_index("class")
    assert set(prev.index) == set(MGE_CLASS_ORDER)
    assert prev.loc["plasmid_score_only", "provisional"] == "yes" and prev.loc["plasmid_score_only", "tested"] == "yes"
    assert prev.loc["plasmid_score_only", "genomes_present_analysed"] == 23
    assert prev.loc["plasmid", "genomes_present_analysed"] == 0 and prev.loc["plasmid", "tested"] == "no"
    assert (prev.drop(index="plasmid_score_only")["provisional"] == "no").all()
    assert set(prev.index[prev["tested"] == "yes"]) == {"virus", "plasmid_score_only", "other"}
    oe = read_tsv(out / "cooccurrence_observed_expected.tsv")
    assert len(oe) == 3 and set(oe["class_a"]) | set(oe["class_b"]) == {"virus", "plasmid_score_only", "other"}
    has = oe["class_a"].eq("plasmid_score_only") | oe["class_b"].eq("plasmid_score_only")
    assert (oe.loc[has, "provisional_classes"] == "plasmid_score_only").all()
    assert oe.loc[~has, "provisional_classes"].isna().all()
    assert "plasmid_score_only (provisional)" in svg_text(out / "fig_co_01_obs_exp_heatmap.svg")
    assert "never merged into 'plasmid': plasmid_score_only" in p.stdout


def test_ea12_legacy_counts_table_is_named(tmp_path):
    """EA-12: a class-count table written before the MGE fix (no n_islands column; June: 'plasmid' includes 23
    score-only calls) goes through an explicit legacy path: its labels are used as given and stderr says so."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    p = run_script("island_mge_cooccurrence.py", ["--counts", JUNE_COUNTS, "--genome-table", gt, "--design",
                                                  JUNE_DESIGN, "--allow-missing-metadata", "--outdir", tmp_path / "o",
                                                  "--nperm", 99])
    assert p.returncode == 0, p.stderr
    assert "no n_islands column (written before the MGE classifier fix)" in p.stderr
    assert "'plasmid' can include geNomad-score-only calls" in p.stderr


def test_ea07_ea08_ecology_on_fixed_classifier_counts(newfmt):
    """EA-07, EA-08: genome ecology reads the fixed classifier's counts (zero-island genomes, status, n_islands): status
    and n_islands are not classes, plasmid_score_only is modelled as its own provisional response (flagged in
    count_glm_fits.tsv), and classes without carriers are reported as not fitted."""
    out = newfmt["d"] / "ge"
    p = run_script("island_genome_ecology.py", ["--genome-table", newfmt["gt"], "--counts", newfmt["counts"],
                                                "--design", JUNE_DESIGN, "--allow-missing-metadata", "--outdir", out])
    assert p.returncode == 0, p.stderr
    fits = read_tsv(out / "count_glm_fits.tsv").set_index("response")
    assert fits.loc["plasmid_score_only", "provisional"] == "yes"
    assert fits.loc["plasmid_score_only", "status"] == "fitted"
    assert fits.loc["n_islands", "provisional"] == "no" and fits.loc["virus", "provisional"] == "no"
    assert fits.loc["plasmid", "status"].startswith("not fitted: 0 carriers")
    assert "status" not in fits.index and list(fits.index).count("n_islands") == 1
    assert "provisional class(es) modelled as their own response" in p.stderr


def test_ea19_phylo_signal_on_fixed_classifier_counts(newfmt):
    """EA-19: carriage traits follow the fixed classifier's classes: carries_plasmid_score_only is tested as its own
    provisional trait (flagged in phylo_signal_stats.tsv and the figure), carries_plasmid has no June carrier and is
    not tested, and neither n_islands nor status becomes a trait."""
    out = newfmt["d"] / "ps"
    p = run_script("island_phylo_signal.py", ["--tree", newfmt["tree"], "--genome-table", newfmt["gt"], "--counts",
                                              newfmt["counts"], "--outdir", out, "--nperm", 199, "--nsim", 199])
    assert p.returncode == 0, p.stderr
    stt = read_tsv(out / "phylo_signal_stats.tsv")
    row = stt[stt["trait"] == "carries_plasmid_score_only"].iloc[0]
    assert row["provisional"] == "yes" and row["note"].startswith("provisional class") and np.isfinite(row["estimate"])
    assert int(row["n_present"]) == 23 and int(row["n_genomes"]) == 73
    assert np.isnan(stt.loc[stt["trait"] == "carries_plasmid", "p"]).all()
    assert not stt["trait"].isin(["carries_n_islands", "carries_status"]).any()
    assert (stt.loc[stt["trait"] != "carries_plasmid_score_only", "provisional"] == "no").all()
    assert "carries_plasmid_score_only (provisional)" in svg_text(out / "fig_ps_01_signal_by_trait.svg")


def test_ea00_ea02_marker_sensitivity_on_fixed_classifier_table(newfmt):
    """EA-00, EA-02: the fixed classifier's June table (island_uid, safe island ids, plasmid_score_only) needs no legacy
    option; the score-defined reference set is the same 23 islands, all plasmid_score_only, and the composition table
    reports them on their own rows (provisional, never merged into plasmid)."""
    out = newfmt["d"] / "ms"
    p = run_script("island_marker_sensitivity.py", ["--class-tsv", newfmt["cls"], "--genome-table", newfmt["gt"],
                                                    "--meta", newfmt["meta"], "--outdir", out])
    assert p.returncode == 3, p.stderr            # June: no source-clade host and no tree with source clades
    assert "legacy" not in p.stderr
    ri = read_tsv(out / "reference_islands.tsv")
    assert (ri["island_uid"] == ri["accession"] + "__" + ri["island_id"]).all()
    ref = ri[ri["in_reference_set"] == 1]
    assert len(ref) == 23 and set(ref["mge_class"]) == {"plasmid_score_only"}
    comp = read_tsv(out / "plasmid_call_composition.tsv")
    so = comp[comp["mge_class"] == "plasmid_score_only"]
    assert len(so) == 1 and int(so["n_islands"].iloc[0]) == 23 and "never merged into plasmid" in so["class_note"].iloc[0]
    assert "plasmid" not in set(comp["mge_class"])


def test_ea00_legacy_score_only_plasmid_calls_are_named(tmp_path):
    """EA-00: a classification table written before the MGE fix, whose 'plasmid' calls include the score-only R6 calls,
    is read through the explicit legacy path: the 23 R6 'plasmid' calls are named on stderr and in the composition
    table as what the fixed classifier calls plasmid_score_only, and the score-defined reference set is unchanged."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    out = tmp_path / "ms"
    p = run_script("island_marker_sensitivity.py", ["--class-tsv", JUNE_CLASS, "--legacy-island-ids", "--genome-table",
                                                    gt, "--meta", meta, "--outdir", out])
    assert p.returncode == 3, p.stderr
    assert "23 'plasmid' call(s) rest on the geNomad score alone" in p.stderr
    comp = read_tsv(out / "plasmid_call_composition.tsv")
    r6 = comp[(comp["mge_class"] == "plasmid") & comp["decision_rule"].str.startswith("R6")]
    assert len(r6) == 1 and int(r6["n_islands"].iloc[0]) == 23
    assert r6["class_note"].iloc[0].startswith("legacy classification")
    ri = read_tsv(out / "reference_islands.tsv")
    assert int(ri["in_reference_set"].sum()) == 23
