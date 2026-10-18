"""Regression tests on the June 2026 run of 73 Methanobrevibacter genomes (DC-00, DC-02, DC-10, DC-11, DC-14).

Two sources: (a) the baseline June result tables in tests/fixtures/june (read-only), re-evaluated with the
corrected rules; (b) a six-genome extract of the real inputs (tests/defense/data/june_extract: trimmed Prokka GFFs
and the DefenseFinder systems of those genomes, 45 systems) run through the fixed script."""
import os

import pandas as pd
import pytest

import defense_islands as di
import defense_june_inputs as J
import defense_testlib as T

BASE = os.path.join(J.RESULTS, "defense_islands")


@pytest.fixture(scope="module")
def extract_run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("june_extract")
    paths = J.extract_inputs(str(tmp / "in"))
    out = str(tmp / "out")
    T.run_script("defense_islands.py", T.defense_cli(paths, out, ["--permutations", "199", "--bootstrap", "200"]))
    rd = lambda name: T.read(os.path.join(out, name))
    return rd


def _baseline_intersections():
    it = pd.read_csv(os.path.join(BASE, "defense_island_intersections.tsv"), sep="\t", dtype=str)
    it["n_in"], it["n_tot"] = it["n_genes_in_island"].astype(int), it["n_genes_total"].astype(int)
    return it


def test_june_every_defense_cds_is_counted(extract_run):
    """DC-00, DC-12: on the real Prokka GFFs (17 of the 33 G0349_i1 defense CDS carry a Name= symbol) every
    distinct defense CDS is counted on or off island; protein ids resolve within their own genome."""
    qc = extract_run("defense_mapping_qc.tsv").set_index("metric")["n"]
    stats = pd.read_csv(os.path.join(J.EXTRACT, "extract_stats.tsv"), sep="\t")
    assert int(qc["defense_proteins"]) == int(stats["n_defense_proteins"].sum()) == 150
    assert qc["defense_proteins_mapped_to_GFF"] == "150" and qc["defense_proteins_unmapped"] == "0"
    # primary universe = genomes with islands (G0010_i1 has none: its 35 defense CDS are only in the second row)
    n_g0010 = int(stats.set_index("genome").loc["G0010_i1", "n_defense_proteins"])
    assert qc["defense_cds_distinct_mapped"] == qc["defense_cds_counted_on_plus_off"] == str(150 - n_g0010 - 2)
    assert (qc["defense_cds_distinct_mapped_all_analysed_genomes"]
            == qc["defense_cds_counted_on_plus_off_all_analysed_genomes"] == "148")      # 150 minus 2 anti-CRISPR
    ge = extract_run("defense_enrichment.tsv").set_index(["genomes", "set"])
    for universe, total in (("with_islands", 113), ("all_analysed", 148)):
        r = ge.loc[(universe, "defense_genes")]
        assert int(r["on_island"]) + int(r["off_island"]) == int(r["total"]) == total


def test_june_antidefense_is_reported_separately(extract_run):
    """DC-02: the acriii1 anti-CRISPRs of G0120_i2 and G0363_i4 (phage_plasmid islands) are anti-defense; the
    phage_plasmid islands of the extract carry no defense system."""
    an = extract_run("antidefense_systems_annotated.tsv")
    assert sorted(an["genome"]) == ["G0120_i2", "G0363_i4"] and set(an["subtype"]) == {"acriii1"}
    assert set(an["on_island"]) == {"yes"} and set(an["island_mge_class"]) == {"phage_plasmid"}
    sa = extract_run("defense_systems_annotated.tsv")
    assert "acriii1" not in set(sa["subtype"])
    bc = extract_run("defense_by_island_class.tsv").set_index("mge_class")
    assert int(bc.loc["phage_plasmid", "islands_with_system"]) == 0


def test_june_phage_plasmid_defense_was_anticrispr_only():
    """DC-02: in the June baseline all 11 'defense' systems on phage_plasmid islands were acriii1; without them
    0 of the 12 phage_plasmid islands carry a defense system (baseline table: 11 of 12)."""
    it = _baseline_intersections()
    bc = pd.read_csv(os.path.join(BASE, "defense_by_island_class.tsv"), sep="\t").set_index("mge_class")
    assert bc.loc["phage_plasmid", "islands_with_defense"] == 11 and bc.loc["phage_plasmid", "islands_total"] == 12
    anti = it["type"].str.startswith("Anti")
    assert anti.sum() == 11 and set(it.loc[anti, "subtype"]) == {"acriii1"}
    assert set(it.loc[anti, "island_mge_class"]) == {"phage_plasmid"}
    assert (it.loc[~anti, "island_mge_class"] == "phage_plasmid").sum() == 0


def test_june_majority_rule_counts():
    """DC-14, DC-02: re-evaluating the baseline intersections, the majority rule leaves 43 of the 46 island-
    overlapping defense systems island-borne (57 in the baseline incl. 11 anti-CRISPRs); RM_Type_I 24 -> 21."""
    it = _baseline_intersections()
    d = it[~it["type"].str.startswith("Anti")]
    assert len(d) == 46 and d["sys_id"].is_unique
    maj = [di.on_island_by_rule(a, b, "majority") for a, b in zip(d["n_in"], d["n_tot"])]
    assert sum(maj) == 43
    rm = d["subtype"] == "RM_Type_I"
    assert rm.sum() == 24 and sum(m for m, r in zip(maj, rm) if r) == 21


def test_june_partial_system_is_not_island_borne(extract_run):
    """DC-14: G0120_i2_RM_Type_I_7 has 2 of 5 genes inside island NoNick.8.Methylase_S; it is a partial
    placement, island-borne only under the 'any gene' sensitivity rule (the baseline called it island-borne)."""
    base = pd.read_csv(os.path.join(BASE, "defense_systems_annotated.tsv"), sep="\t", dtype=str).set_index("sys_id")
    assert base.loc["G0120_i2_RM_Type_I_7", "on_island"] == "yes"
    s = extract_run("defense_systems_annotated.tsv").set_index("sys_id").loc["G0120_i2_RM_Type_I_7"]
    assert (s["n_genes_in_island"], s["n_genes_total"], s["placement"]) == ("2", "5", "partial")
    assert s["on_island"] == "no" and s["on_island_any"] == "yes"
    full = extract_run("defense_systems_annotated.tsv").set_index("sys_id").loc["G0349_i1_RM_Type_I_7"]
    assert full["on_island"] == "yes" and full["island_mge_class"] == "plasmid"


def test_june_draft_contigs_map_one_to_one(extract_run):
    """DC-10, DC-11: the 107 contig_N contigs of the G0115_i2 draft map one-to-one to their re-headered
    replicons by exact length (not by name order: contig_10 is G0115_i2_c2); every system is placed."""
    cm = extract_run("defense_contig_map.tsv")
    g = cm[cm["accession"] == "G0115_i2"]
    assert len(g) == 107 and g["replicon"].is_unique and (g["gff_length"] == g["replicon_length"]).all()
    assert g.set_index("gff_contig").loc["contig_10", "replicon"] == "G0115_i2_c2"
    qc = extract_run("defense_mapping_qc.tsv").set_index("metric")["n"]
    assert qc["contigs_ambiguous"] == "0" and qc["systems_placed"] == qc["systems_total"] == "45"


def test_legacy_june_island_ids_follow_the_collect_islands_rule():
    """DC-12: the June baseline tables are keyed only after the collect_islands.py island_id rule ('|' -> '_',
    whitespace -> '_', '__' -> '_'): 28 of the 76 island ids change, island_uid stays unique and the TIGER id is
    kept; the scripts themselves refuse '|' ids instead of rewriting them."""
    from mi_common import keys
    calls = J.island_table("island_calls.tsv")
    assert len(calls) == 76 and int((calls["island_id"] != calls["tiger_island_id"]).sum()) == 28
    assert calls["island_uid"].is_unique and not calls["island_id"].str.contains(r"\||__").any()
    row = calls[(calls["accession"] == "G0120_i2") & (calls["tiger_island_id"] == "NoNick.56.HYP|DUF11")].iloc[0]
    assert row["island_id"] == "NoNick.56.HYP_DUF11" and row["island_uid"] == "G0120_i2__NoNick.56.HYP_DUF11"
    assert J.safe_island_id("NoNick.171.Chlam_PMP|DUF772") == "NoNick.171.Chlam_PMP_DUF772"
    assert J.safe_island_id("a_|_b  c") == "a_b_c" and "supp_pct_of_genome_max" in calls.columns
    with pytest.raises(ValueError):
        keys.island_uid("G0120_i2", "NoNick.56.HYP|DUF11")
    raw = pd.read_csv(os.path.join(J.RESULTS, "island_calls.tsv"), sep="\t", dtype=str)
    with pytest.raises(ValueError, match="collect_islands"):
        di.with_uid(raw, "legacy island_calls.tsv")


def test_families_tables_are_keyed_by_island_uid(tmp_path):
    """DC-07, DC-18, DC-25: --families tables (cluster_islands.py: island_uid, accession, island_id, family_id,
    family_size, ...) are read by island_uid; duplicated keys and island_uid values that disagree with
    accession/island_id are refused, so the June island_families.tsv (76 rows, 35 distinct islands) is never used."""
    from mi_common import keys
    isl = J.island_table("island_calls.tsv")[["accession", "island_id", "island_uid"]]
    new = isl.assign(family_id=[f"F{i // 2}" for i in range(len(isl))], family_size=2, family_n_genomes=2, length_bp=1000)
    p = str(tmp_path / "fam.tsv")
    new.to_csv(p, sep="\t", index=False)
    fam, n_missing = di.load_families(p, isl)
    assert n_missing == 0 and fam["G0120_i2__NoNick.56.HYP_DUF11"] == new.set_index("island_uid").loc[
        "G0120_i2__NoNick.56.HYP_DUF11", "family_id"]
    legacy = J.island_table(os.path.join("families", "island_families.tsv"))
    assert len(legacy) == 76 and legacy["island_uid"].nunique() == 35
    q = str(tmp_path / "legacy.tsv")
    legacy.to_csv(q, sep="\t", index=False)
    with pytest.raises(keys.DuplicateKeyError):
        di.load_families(q, isl)
    bad = new.copy()
    bad.loc[1, "island_uid"] = bad.loc[0, "island_uid"]
    r = str(tmp_path / "bad.tsv")
    bad.to_csv(r, sep="\t", index=False)
    with pytest.raises(ValueError, match="disagree"):
        di.load_families(r, isl)
