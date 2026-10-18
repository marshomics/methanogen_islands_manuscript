"""Genome-level comparative statistics and cargo enrichment of the MGE classifier (leaf 'mge')."""
import os

import numpy as np
import pandas as pd

import classify_and_analyze_islands as caa
from conftest import JUNE, run_classifier
from mi_common import stats


def _cls(rows):
    """Minimal classification table: rows of (accession, island_id, mge_class)."""
    df = pd.DataFrame(rows, columns=["accession", "island_id", "mge_class"])
    df["island_uid"] = df["accession"] + "__" + df["island_id"]
    return df


def _universe(ok, no_islands):
    acc = list(ok) + list(no_islands)
    return pd.DataFrame({"accession": acc, "status": ["ok"] * len(ok) + ["no_islands"] * len(no_islands),
                         "genome_length_bp": [2.0e6] * len(acc)})


def _tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def test_per_genome_counts_include_zero_island_genomes():
    """MC-12, MC-15: per-genome tables cover every analysed genome (zero-island genomes and genomes without a class
    get 0), so ICE/plasmid load and prevalence use the analysed-genome denominator."""
    cls = _cls([("G1", "i1", "ICE"), ("G1", "i2", "virus"), ("G2", "i1", "ICE"), ("G3", "i1", "other"),
                ("GX", "i1", "ICE")])
    uni = _universe(["G1", "G2", "G3"], ["G4", "G5", "G6"])
    c = caa.per_genome_counts(cls, uni).set_index("accession")
    assert len(c) == 6 and "GX" not in c.index          # outside the analysed universe -> excluded
    assert c["ICE"].to_dict() == {"G1": 1, "G2": 1, "G3": 0, "G4": 0, "G5": 0, "G6": 0}
    assert c["n_islands"].to_dict() == {"G1": 2, "G2": 1, "G3": 1, "G4": 0, "G5": 0, "G6": 0}
    meta = pd.DataFrame({"accession": ["G%d" % i for i in range(1, 7)], "species": list("aabbab")})
    d, f, _ = caa.prepare_design(caa.per_genome_counts(cls, uni), uni, meta, ["species"])
    t = caa.glm_by_group(d, ["ICE"], f)
    assert t["n_genomes"].iloc[0] == 6 and t["n_carrier_genomes"].iloc[0] == 2
    assert t["test"].iloc[0] == "descriptive only"       # < 3 carriers: no test on carriers only


def test_nested_and_invalid_factors_are_dropped():
    """MC-12: a grouping factor that is a deterministic coarsening of another (region of location) is dropped in
    either order; identical partitions keep the first; numeric and single-level columns are not factors."""
    loc = ["gabon"] * 4 + ["germany"] * 3 + ["vietnam"] * 3
    reg = ["africa"] * 4 + ["eurasia"] * 6
    meta = pd.DataFrame({"accession": ["G%d" % i for i in range(10)], "location": loc, "region": reg,
                         "loc_copy": [x.upper() for x in loc], "gc": [str(30 + i) for i in range(10)],
                         "one": ["x"] * 10})
    uni = _universe(meta["accession"], [])
    counts = caa.per_genome_counts(_cls([("G0", "i1", "virus")]), uni)
    for order in (["location", "region"], ["region", "location"]):
        _d, f, notes = caa.prepare_design(counts, uni, meta, order)
        assert f == ["location"], (order, f)
        assert any("'region' is a deterministic function of 'location'" in n for n in notes)
    _d, f, notes = caa.prepare_design(counts, uni, meta, ["location", "loc_copy", "gc", "one", "absent"])
    assert f == ["location"]
    assert any("numeric" in n for n in notes) and any("single level" in n for n in notes)
    assert any("not in the metadata" in n for n in notes)


def test_june_genome_level_tables(june_run):
    """MC-12: June comparisons are genome-level over the 73 analysed genomes (16 without islands), adjusted across the
    whole table, and the score-only plasmid-like carriage by species is tested within location strata (CMH)."""
    out = june_run["out"]
    pg = _tsv(os.path.join(out, "per_genome_class_counts.tsv"))
    assert len(pg) == 73 and (pg["n_islands"] == "0").sum() == 16
    assert pd.to_numeric(pg["n_islands"]).sum() == 76
    car = _tsv(os.path.join(out, "cmp_class_carriage_by_group.tsv"))
    r = car[(car["mge_class"] == "plasmid_score_only") & (car["factor"] == "species")].iloc[0]
    assert r["test"] == "CMH (stratified by location)" and r["n_genomes"] == "72"
    assert r["contrast"] == "smithii vs intestini"
    assert float(r["odds_ratio"]) < 0.2 and float(r["p"]) < 1e-3
    for name in ("cmp_class_by_group.tsv", "cmp_class_carriage_by_group.tsv"):
        t = _tsv(os.path.join(out, name))
        assert "region" not in set(t["factor"])
        p = pd.to_numeric(t["p"], errors="coerce").values
        np.testing.assert_allclose(pd.to_numeric(t["q_BH"], errors="coerce").values, stats.bh(p), equal_nan=True)
    glm = _tsv(os.path.join(out, "cmp_class_by_group.tsv"))
    tested = glm[glm["test"].str.startswith("count GLM LR")]
    assert len(tested) and set(tested["n_genomes"]) <= {"72", "71", "70"}
    assert (tested["conditioned_on"] != "").all()


def test_cargo_enrichment_counts_families_once():
    """MC-13: with an island-family table, recurrent copies of one element count once (family units), so ten
    copies of one R-M-carrying family are not ten independent observations; universal and 'integrase' categories
    are not tested."""
    rows = [("G%d" % i, "i1", "plasmid_score_only") for i in range(10)] + \
           [("G%d" % i, "i2", "plasmid_score_only") for i in (10, 11)] + \
           [("H%d" % i, "i1", "other") for i in range(10)]
    cls = _cls(rows)
    cargo = {u: {"integrase", "universal"} for u in cls["island_uid"]}
    for i in range(10):
        cargo["G%d__i1" % i] |= {"restriction-modification"}
    cargo["H0__i1"] |= {"restriction-modification"}
    cargo["H1__i1"] |= {"restriction-modification"}
    fam = {u: ("F1" if u.endswith("__i1") and u.startswith("G") else "fam_" + u) for u in cls["island_uid"]}
    t = caa.cargo_enrichment(cls, cargo, fam_of=fam)
    assert "integrase" not in set(t["category"])
    assert t.loc[t["category"] == "universal", "notes"].str.contains("universal").all()
    r = t[(t["mge_class"] == "plasmid_score_only") & (t["category"] == "restriction-modification")].iloc[0]
    assert (r["unit"], r["n_units_class"], r["with_class"], r["n_islands_class"]) == ("island family", 3, 1, 12)
    assert r["p"] > 0.3
    isl = stats.fisher_2x2(10, 2, 2, 8)               # what an island-level test would claim
    assert isl["p"] < 0.01


def test_cargo_enrichment_without_families_permutes_within_genomes():
    """MC-13: without families the p-value comes from permuting class labels within genomes; when no genome has two
    islands the labels cannot move and nothing is significant, whatever the island-level odds ratio."""
    rows = [("G%d" % i, "i1", "plasmid_score_only") for i in range(10)] + [("H%d" % i, "i1", "other") for i in range(10)]
    cls = _cls(rows)
    cargo = {u: ({"restriction-modification"} if u.startswith("G") else set()) for u in cls["island_uid"]}
    cargo["H0__i1"] = {"restriction-modification"}
    t = caa.cargo_enrichment(cls, cargo, permutations=199, seed=1)
    r = t[t["mge_class"] == "plasmid_score_only"].iloc[0]
    assert r["unit"] == "island" and "permuted within genomes" in r["p_method"]
    assert r["p"] == 1.0 and "descriptive" in r["notes"]


def test_reference_set_is_every_other_island():
    """MC-14: the reference set of a class is every other classified island, including islands without any
    categorised cargo."""
    cls = _cls([("G%d" % i, "i1", "plasmid_score_only") for i in range(4)] +
               [("H%d" % i, "i1", "other") for i in range(6)])
    cargo = {u: set() for u in cls["island_uid"]}
    for u in ("G0__i1", "G1__i1", "G2__i1", "H0__i1"):
        cargo[u] = {"transposase"}
    t = caa.cargo_enrichment(cls, cargo, fam_of={u: u for u in cls["island_uid"]})
    r = t[t["mge_class"] == "plasmid_score_only"].iloc[0]
    assert (r["n_units_class"], r["n_units_rest"], r["with_class"], r["with_rest"]) == (4, 6, 3, 1)


def test_heatmap_masks_zero_and_infinite_odds_ratios():
    """MC-18: odds ratios of 0 or infinity are masked and labelled instead of being drawn as log2 OR = -3 or breaking
    the colour scale; universal categories are left out."""
    enr = pd.DataFrame([
        dict(mge_class="virus", category="R-M", odds_ratio=0.0, p=0.01, q_BH=0.02, notes="", unit="island"),
        dict(mge_class="other", category="R-M", odds_ratio=np.inf, p=0.01, q_BH=0.02, notes="", unit="island"),
        dict(mge_class="virus", category="transposase", odds_ratio=4.0, p=0.2, q_BH=0.3, notes="", unit="island"),
        dict(mge_class="other", category="transposase", odds_ratio=0.25, p=0.2, q_BH=0.3, notes="", unit="island"),
        dict(mge_class="virus", category="all", odds_ratio=np.nan, p=np.nan, q_BH=np.nan, unit="island",
             notes="universal category (carried by every unit)")])
    classes, cats, OR, Q, lab = caa.cargo_or_matrix(enr)
    assert classes == ["virus", "other"] and cats == ["R-M", "transposase"]
    assert np.isnan(OR[0]).all() and lab == {(0, 0): "OR 0", (0, 1): "OR ∞"}
    np.testing.assert_allclose(OR[1], [2.0, -2.0])
    assert not np.isin(OR[np.isfinite(OR)], [-3.0]).any()


def test_ice_evidence_counts_distinct_genes_without_integrase():
    """MC-20: ICE/IME evidence counts distinct conjugation genes (a relaxase that also matches an MPF/T4CP profile
    counts once) and has no constant integrase layer."""
    one = {"relaxase_genes": "g1", "mpf_genes": "T4CP=g1", "has_integrase": "1", "relaxase": "1", "conj_full": "0",
           "n_mpf_components": "1"}
    n, labels, tier = caa.ice_evidence_layers(one)
    assert (n, tier) == (1, "weak (1)") and "integrase" not in labels
    full = {"relaxase_genes": "g1", "mpf_genes": "T4CP=g1;VirB4=g2;VirB6=g3", "has_integrase": "1"}
    n, labels, tier = caa.ice_evidence_layers(full)
    assert (n, tier) == (3, "strong (>=3 layers)") and labels == ["T4CP", "VirB4", "VirB6", "relaxase"]


def test_june_families_table_with_duplicate_keys_is_refused(june_ws, tmp_path):
    """MC-13: the June island_families.tsv (76 rows, 41 duplicated accession+island_id keys) cannot define family
    units; the classifier refuses it instead of silently counting islands."""
    fam = _tsv(os.path.join(JUNE, "results", "families", "island_families.tsv"))
    fam["island_id"] = fam["island_id"].str.replace("|", "+", regex=False)
    assert fam.duplicated(["accession", "island_id"]).sum() == 41
    path = tmp_path / "island_families.tsv"
    fam.to_csv(path, sep="\t", index=False)
    p = run_classifier(june_ws, tmp_path / "out", ["--families", str(path)], check=False)
    assert p.returncode == 1, p.stderr[-2000:]
    assert "duplicate" in p.stderr.lower() and "island_uid" in p.stderr


def test_plasmid_and_ice_blocks_use_genome_denominators(june_run, june_ws, tmp_path):
    """MC-15, MC-16, MC-20, MC-12: with plasmid, ICE and IME islands present (June rows relabelled), the class blocks
    write their tables and figures; ICE load is tested over every genome with metadata (zeros included), prevalence
    uses the 73 analysed genomes, ICE evidence counts distinct conjugation genes without an integrase layer, and
    mobility never says 'non-mobilizable'."""
    from mi_common import io as mio
    from conftest import META
    cls = june_run["cls"].copy()
    other = cls.index[cls["mge_class"] == "other"]
    pl, ice, ime = other[:6], other[6:11], other[11:13]
    seq = cls["genomad_seq_name"]
    cls.loc[pl, ["mge_class", "rep_gene", "rep_genes", "rep_family"]] = ["plasmid", "1", "", "Rep_3 (PF01051)"]
    cls.loc[pl, "rep_genes"] = seq[pl] + "_2"
    cls.loc[pl[:2], ["relaxase", "relaxase_genes"]] = ["1", ""]
    cls.loc[pl[:2], "relaxase_genes"] = seq[pl[:2]] + "_5"
    for idx, kind in ((ice, "ICE"), (ime, "IME")):
        cls.loc[idx, ["mge_class", "relaxase"]] = [kind, "1"]
        cls.loc[idx, "relaxase_genes"] = seq[idx] + "_3"
    cls.loc[ice, ["conj_full", "n_mpf_components"]] = ["1", "2"]
    cls.loc[ice, "mpf_genes"] = "T4CP=" + seq[ice] + "_3;VirB4=" + seq[ice] + "_4"
    cls = caa.add_layer_columns(cls)
    uni, _ = caa.load_universe(june_ws["genome_table"])
    counts = caa.per_genome_counts(cls, uni)
    meta, _r = mio.load_metadata(META, universe=list(uni["accession"]), key="accession", allow_missing=True,
                                 report_path=str(tmp_path / "join.tsv"))
    design, factors, _n = caa.prepare_design(counts, uni, meta, ["species", "location"])
    classes = [c for c in caa.TESTED_CLASSES if counts[c].sum() > 0]
    glm = caa.glm_by_group(design, classes, factors)
    genes = caa.uid_table(mio.read_tsv(june_ws["genes"]), "island_genes")
    cargo = caa.island_cargo(cls, genes)
    enr = caa.cargo_enrichment(cls, cargo, None, 99, 0)
    caa.set_style()
    out = str(tmp_path / "blocks")
    os.makedirs(out)
    for kind in ("plasmid", "ICE"):
        assert caa.class_block(kind, cls, cargo, design, factors, glm, enr, counts, uni, out, True) is None
    ps = _tsv(os.path.join(out, "plasmid_islands_summary.tsv"))
    assert len(ps) == 6 and (ps["plasmid_evidence"].str.contains("rep_gene")).all()
    assert set(ps["mobility"]) == {"mobilizable (relaxase)", "no relaxase detected"}
    assert len(_tsv(os.path.join(out, "plasmid_score_only_islands.tsv"))) == 23
    ic = _tsv(os.path.join(out, "ice_islands_summary.tsv"))
    assert len(ic) == 5 and set(ic["ice_evidence_score"]) == {"2"} and not ic["ice_evidence"].str.contains("integrase").any()
    assert set(ic["ice_completeness"]) == {"complete (MPF + relaxase)"}
    r = glm[(glm["mge_class"] == "ICE") & (glm["factor"] == "species")].iloc[0]
    assert r["n_genomes"] == 72 and r["n_carrier_genomes"] == len(set(cls.loc[ice, "accession"]))
    n_pl = len(set(cls.loc[pl, "accession"]))
    svg = open(os.path.join(out, "fig_plasmid_10_prevalence.svg")).read()
    assert "Prevalence: %d/73 analysed genomes" % n_pl in svg
    for f in ("fig_ice_07_load_by_species.svg", "fig_plasmid_01_mobility.svg", "fig_plasmid_02_rep_families.svg",
              "fig_ice_01_completeness.svg"):
        assert os.path.isfile(os.path.join(out, f)), f
    txt = "".join(open(os.path.join(out, f)).read() for f in os.listdir(out) if f.endswith((".tsv", ".svg")))
    assert "non-mobilizable" not in txt.replace("is not 'non-mobilizable'", "")
