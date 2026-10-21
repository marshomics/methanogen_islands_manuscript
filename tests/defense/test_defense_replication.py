"""Tests for bin/island_replication_arcogs.py without HMMER (findings DC-15 to DC-21): acceptance, statistics and
the island universe, with the search adapter replaced by synthetic hits. HMMER-backed tests are in
test_defense_replication_hmm.py."""
import itertools
import math
import os

import numpy as np
import pandas as pd
import pytest

import defense_testlib as T
import island_replication_arcogs as ira
from mi_common import stats

Hit = ira.Hit
META = {"arCOG00467": {"subsystem": "Initiation (Orc1/Cdc6)", "tier": "core", "category": "L"},
        "arCOG06276": {"subsystem": "Plasmid/viral primase (PrimPol)", "tier": "plasmid/viral", "category": "X"}}


def _recs(n, z=2000):
    recs = [{"idx": i, "accession": f"g{i}", "island_uid": f"g{i}__i1", "gene_id": f"p{i}", "md5": f"m{i}",
             "sequence": "M"} for i in range(n)]
    return recs, {f"g{i}": z for i in range(n)}


def test_panel_hit_outscored_by_another_profile_is_not_assigned():
    """DC-15: a protein is assigned to a panel profile only when that profile is its best hit among all searched
    profiles; outscored panel hits are candidates (with the reason), ties are not assigned."""
    recs, Z = _recs(3)
    hits = {0: [Hit("arCOG00467", 135.5, 1e-40, [(1e-40, 1, 180)], 200), Hit("arCOG90001", 220.2, 1e-60, [(1e-60, 1, 190)], 200)],
            1: [Hit("arCOG00467", 80.0, 1e-20, [(1e-20, 1, 180)], 200)],
            2: [Hit("arCOG00467", 50.0, 1e-12, [(1e-12, 1, 180)], 200), Hit("arCOG90002", 50.0, 1e-12, [(1e-12, 1, 180)], 200)]}
    acc, cand = ira.assign(hits, recs, set(META), Z, 1e-5, 1e-5, 0.5, "all")
    assert [r["idx"] for r in acc] == [1]
    reasons = {r["idx"]: r["reason"] for r in cand}
    assert reasons[0] == "outscored by arCOG90001 (220.2 vs 135.5 bits)" and reasons[2] == "tie for best score"
    panel_only = {0: [hits[0][0]]}                     # --competition panel: only panel profiles were searched
    acc2, _c = ira.assign(panel_only, recs, set(META), Z, 1e-5, 1e-5, 0.5, "panel")
    assert [r["idx"] for r in acc2] == [0] and acc2[0]["competition"] == "panel"


def test_one_profile_per_protein_with_runner_up():
    """DC-15: one protein gets at most one profile; the runner-up profile and the score margin are recorded."""
    recs, Z = _recs(1)
    hits = {0: [Hit("arCOG00467", 90.0, 1e-25, [(1e-25, 1, 180)], 200), Hit("arCOG06276", 70.0, 1e-18, [(1e-18, 1, 180)], 200)]}
    acc, cand = ira.assign(hits, recs, set(META), Z, 1e-5, 1e-5, 0.5, "all")
    assert len(acc) == 1 and acc[0]["profile_id"] == "arCOG00467"
    assert (acc[0]["runner_up_profile"], acc[0]["score_margin"]) == ("arCOG06276", 20.0)
    assert len(cand) == 1 and cand[0]["profile_id"] == "arCOG06276"


def test_evalue_is_on_the_genome_proteome_scale():
    """DC-16: E = P x Z with Z = the genome's proteome size, so acceptance does not depend on how many island
    proteins were searched; Z is written with every hit."""
    h = Hit("arCOG00467", 40.0, 4e-9, [(4e-9, 1, 180)], 200)
    for n_searched in (1, 50, 5000):
        recs, _z = _recs(n_searched)
        Z = {f"g{i}": 2000 for i in range(n_searched)}
        acc, _c = ira.assign({0: [h]}, recs, set(META), Z, 1e-5, 1e-5, 0.5, "all")
        assert len(acc) == 1 and acc[0]["evalue"] == pytest.approx(8e-6) and acc[0]["Z"] == 2000
    acc, _c = ira.assign({0: [h]}, _recs(1)[0], set(META), {"g0": 3000}, 1e-5, 1e-5, 0.5, "all")
    assert acc == []                                    # 1.2e-5 > 1e-5 for a larger proteome


def test_proteome_size_is_z(tmp_path):
    """DC-16: island_proteins() reports Z = number of proteins in per_genome/<genome>/protein/protein.faa."""
    base = tmp_path / "pg"
    (base / "G1" / "protein").mkdir(parents=True)
    with open(base / "G1" / "protein" / "protein.faa", "w") as fh:
        for i in range(37):
            fh.write(f">G1_{i:05d} hypothetical protein\nMKVLLA{'W' * (i % 5)}\n")
    genes = T.write_tsv(str(tmp_path / "g.tsv"), ["accession", "island_id", "gene_id", "gene_type"],
                        [("G1", "I1", "G1_00001", "CDS"), ("G1", "I1", "G1_00002", "CDS")])
    isl = pd.DataFrame({"accession": ["G1"], "island_id": ["I1"], "island_uid": ["G1__I1"]})
    recs, n_genes, n_found, Z, missing = ira.island_proteins(genes, isl, str(base))
    assert Z == {"G1": 37} and len(recs) == 2 and missing == []


def test_proteome_under_the_genome_directory(tmp_path):
    """island_proteins() finds per_genome/<genome>/protein/protein.faa when the per-genome directory (the input file's
    stem, island_genes column genome) differs from the accession (GCF_000006805.1_ASM680v1 vs GCF_000006805.1);
    before, such genomes were reported without proteome and none of their islands was searched."""
    base = tmp_path / "pg"
    gdir = "GCF_000001.1_ASM1v1"
    (base / gdir / "protein").mkdir(parents=True)
    with open(base / gdir / "protein" / "protein.faa", "w") as fh:
        for i in range(5):
            fh.write(f">X_{i:05d} hypothetical protein\nMKVLLAW\n")
    genes = T.write_tsv(str(tmp_path / "g.tsv"), ["genome", "accession", "island_id", "gene_id", "gene_type"],
                        [(gdir, "GCF_000001.1", "I1", "X_00001", "CDS")])
    isl = pd.DataFrame({"accession": ["GCF_000001.1"], "island_id": ["I1"], "island_uid": ["GCF_000001.1__I1"]})
    recs, n_genes, n_found, Z, missing = ira.island_proteins(genes, isl, str(base))
    assert Z == {"GCF_000001.1": 5} and len(recs) == 1 and missing == []


def test_coverage_is_the_union_of_accepted_domains():
    """DC-17: coverage = union of the HMM intervals of the domains passing --dom-evalue / model length, so a
    split hit (two domains of 30%) counts 60%; a domain above the domain threshold does not count."""
    assert ira.union_coverage([(1, 40), (30, 80)], 100) == pytest.approx(0.8)
    assert ira.union_coverage([(1, 30), (61, 90)], 100) == pytest.approx(0.6)
    recs, Z = _recs(2)
    split = Hit("arCOG00467", 60.0, 1e-14, [(1e-14, 1, 60), (1e-13, 121, 180)], 200)
    weak = Hit("arCOG00467", 60.0, 1e-14, [(1e-14, 1, 60), (1e-3, 61, 180)], 200)
    acc, _c = ira.assign({0: [split], 1: [weak]}, recs, set(META), Z, 1e-5, 1e-5, 0.5, "all")
    assert [r["idx"] for r in acc] == [0] and acc[0]["coverage"] == pytest.approx(0.6) and acc[0]["n_domains"] == 2


def _universe(classes):
    return pd.DataFrame({"island_uid": [f"g{i}__i1" for i in range(len(classes))], "mge_class": classes})


def _hits(idx, profile="arCOG00467", md5=None):
    return pd.DataFrame({"island_uid": [f"g{i}__i1" for i in idx], "accession": [f"g{i}" for i in idx],
                         "profile_id": profile, "md5": md5 if md5 is not None else [f"m{i}" for i in idx]})


def test_copies_of_one_element_count_once():
    """DC-18: carriers sharing an identical hit protein are one copy group; with fewer than --min-carriers copy
    groups the profile is reported as not testable instead of being tested."""
    uni = _universe(["virus"] * 6 + ["plasmid"] * 10)
    pres, enr, *_ = ira.compute(_hits(range(6), md5=["same"] * 6), uni, META, None, 5, None)
    assert pres.iloc[0]["n_islands_carrying"] == 6 and pres.iloc[0]["n_copy_groups"] == 1
    assert set(enr["status"]) == {"not_testable"} and enr["p"].isna().all()
    pres, enr, *_ = ira.compute(_hits(range(6)), uni, META, None, 5, None)
    assert set(enr["status"]) == {"tested"}
    assert ira.copy_groups(["a", "b", "c", "d"], ["m1", "m2", "m1", "m3"]) == {
        "copygroup:a": {"a", "c"}, "copygroup:b": {"b"}, "copygroup:d": {"d"}}


def test_families_are_the_unit_when_given():
    """DC-18: with --families the unit is the island family (copies of one family are one carrier)."""
    uni = _universe(["virus"] * 6 + ["plasmid"] * 10)
    fam = {f"g{i}__i1": ("famV" if i < 6 else f"f{i}") for i in range(16)}
    pres, enr, *_ = ira.compute(_hits(range(6)), uni, META, fam, 5, None)
    assert pres.iloc[0]["n_families_carrying"] == 1 and set(enr["unit"]) == {"island family"}
    assert set(enr["status"]) == {"not_testable"}


def test_min_attainable_p_is_the_most_extreme_table():
    """DC-18: min_attainable_p equals the smallest two-sided Fisher p over all tables with the given margins."""
    for n_car, n_cls, n_tot in [(2, 17, 76), (5, 12, 76), (3, 3, 10), (6, 40, 50), (1, 1, 2)]:
        ps = []
        for a in range(max(0, n_car - (n_tot - n_cls)), min(n_car, n_cls) + 1):
            b, c = n_car - a, n_cls - a
            ps.append(stats.fisher_2x2(a, b, c, n_tot - n_cls - b)["p"])
        assert ira.min_attainable_p(n_car, n_cls, n_tot) == pytest.approx(min(ps), rel=1e-12)
    assert math.isnan(ira.min_attainable_p(0, 5, 10))


def test_replication_defined_classes_are_flagged_circular():
    """DC-19: plasmid/viral-tier profiles are not tested against plasmid or phage_plasmid (classes whose call can
    rest on replication genes); they are flagged 'circular' with the class-call evidence; other cells are tested."""
    uni = _universe(["plasmid"] * 6 + ["virus"] * 6 + ["phage_plasmid"] * 4)
    ev = {f"g{i}__i1": ("yes" if i < 3 else "no") for i in range(16)}
    pres, enr, *_ = ira.compute(_hits(range(9), profile="arCOG06276"), uni, META, None, 5, ev)
    e = enr.set_index("mge_class")
    assert e.loc["plasmid", "status"] == "circular" and e.loc["phage_plasmid", "status"] == "circular"
    assert "evidence: no,yes" in e.loc["plasmid", "note"] and e.loc["virus", "status"] == "tested"
    pres, enr, *_ = ira.compute(_hits(range(9)), uni, META, None, 5, ev)          # core tier: tested everywhere
    assert set(enr["status"]) == {"tested"}


def test_odds_ratio_is_the_conditional_mle():
    """DC-20: the odds ratio is the conditional MLE with the exact CI of the same Fisher test (2 of 17 vs 0 of 59
    gives OR = inf, not the Haldane-corrected 19.19)."""
    uni = _universe(["virus"] * 17 + ["plasmid"] * 59)
    pres, enr, *_ = ira.compute(_hits(range(2)), uni, META, None, 1, None)
    v = enr.set_index("mge_class").loc["virus"]
    f = stats.fisher_2x2(2, 0, 15, 59)
    assert math.isinf(v["odds_ratio"]) and v["p"] == pytest.approx(f["p"]) and v["ci_low"] == pytest.approx(f["ci_low"])
    assert abs(v["odds_ratio"] - (2.5 * 59.5) / (0.5 * 15.5)) > 1


def _cli_inputs(tmp, with_proteome=("R0", "R1", "R2", "R3")):
    """Five genomes with one island each; R4 has no proteome; R3's island has no MGE class."""
    gt, calls, genes = [], [], []
    for k in range(5):
        g = f"R{k}"
        gt.append((g, "ok", 1, 1000000))
        calls.append((g, "I1", f"{g}_c1", 100, 5000, ["virus", "virus", "plasmid", "", "plasmid"][k]))
        genes += [(g, "I1", f"{g}_00001", "CDS"), (g, "I1", f"{g}_00002", "CDS")]
        if g in with_proteome:
            d = os.path.join(tmp, "pg", g, "protein")
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "protein.faa"), "w") as fh:
                for i in range(1, 101):
                    fh.write(f">{g}_{i:05d}\nMKVLAAG{'W' * (i % 7)}\n")
    hmm = os.path.join(tmp, "db.h3m")
    open(hmm, "w").write("placeholder\n")
    panel = T.write_tsv(os.path.join(tmp, "panel.tsv"), ["subsystem", "tier", "arCOG", "category", "gene", "annotation"],
                        [("Initiation (Orc1/Cdc6)", "core", "arCOG00467", "L", "orc1", "Orc1"),
                         ("PCNA", "core", "arCOG00488", "L", "pcna", "PCNA")])
    return ["--island-calls", T.island_calls(os.path.join(tmp, "calls.tsv"), calls),
            "--island-genes", T.write_tsv(os.path.join(tmp, "genes.tsv"), ["accession", "island_id", "gene_id", "gene_type"], genes),
            "--genome-table", T.genome_table(os.path.join(tmp, "gt.tsv"), gt), "--outbase", os.path.join(tmp, "pg"),
            "--hmm-db", hmm, "--arcog-table", panel, "--min-carriers", "1"]


def test_unsearched_islands_are_excluded_and_unclassified_is_kept(tmp_path, monkeypatch):
    """DC-21: islands without searched proteins (no proteome) are reported and excluded from the denominators;
    islands without an MGE class are 'unclassified' (not merged into 'other'); missing panel HMMs are listed."""
    def fake_search(hmm_db, panel, recs, cpus, competition="all"):
        out = {r["idx"]: [Hit("arCOG00467", 80.0, 1e-20, [(1e-20, 1, 180)], 200)] for r in recs if r["gene_id"].endswith("1")}
        return out, ["arCOG00488"], 13095, []
    monkeypatch.setattr(ira, "run_hmmsearch", fake_search)
    out = str(tmp_path / "out")
    assert ira.main(_cli_inputs(str(tmp_path)) + ["--outdir", out]) == 0
    isl = T.read(os.path.join(out, "replication_arcog_islands.tsv")).set_index("accession")
    assert (isl.loc["R4", "proteome_found"], isl.loc["R4", "searched"]) == ("no", "no")
    assert isl.loc["R3", "mge_class"] == "unclassified" and isl.loc["R0", "n_proteins_searched"] == "2"
    enr = T.read(os.path.join(out, "replication_arcog_class_enrichment.tsv")).set_index("mge_class")
    assert enr.loc["plasmid", "n_class"] == "1" and enr.loc["virus", "n_class"] == "2"   # R4's plasmid excluded
    assert "unclassified" in enr.index and "other" not in enr.index
    hits = T.read(os.path.join(out, "replication_arcog_hits.tsv"))
    assert set(hits["Z"]) == {"100"} and len(hits) == 4
    assert list(T.read(os.path.join(out, "replication_arcog_missing_hmms.tsv"))["profile_id"]) == ["arCOG00488"]


def test_bacterial_domain_is_not_applicable(tmp_path):
    """DC-15: the panel and its competition database are archaeal arCOGs; --domain B exits 3 (NOT_APPLICABLE)."""
    p = T.run_script("island_replication_arcogs.py", _cli_inputs(str(tmp_path)) + ["--outdir", str(tmp_path / "o"),
                                                                                  "--domain", "B"])
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr


def test_plasmid_score_only_is_its_own_circular_class():
    """DC-19: plasmid_score_only (geNomad plasmid score without hallmark support) stays a class of its own, is not
    merged into plasmid, and plasmid/viral-tier profiles are not tested against it; IME is tested normally."""
    uni = _universe(["plasmid_score_only"] * 5 + ["IME"] * 5 + ["plasmid"] * 3 + ["virus"] * 5)
    pres, enr, classes, n_by_class, *_ = ira.compute(_hits(range(10), profile="arCOG06276"), uni, META, None, 5, None)
    e = enr.set_index("mge_class")
    assert n_by_class["plasmid"] == 3 and n_by_class["plasmid_score_only"] == 5
    assert e.loc["plasmid_score_only", "status"] == "circular" and e.loc["plasmid", "status"] == "circular"
    assert e.loc["IME", "status"] == "tested" and e.loc["virus", "status"] == "tested"
    assert classes.index("IME") < classes.index("plasmid") < classes.index("plasmid_score_only")
