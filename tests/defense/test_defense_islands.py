"""Tests for bin/defense_islands.py (findings DC-00 to DC-14). Tests whose docstring says 'baseline-capable' run
through the command line only and are also run against the audited script by baseline_check.py."""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import defense_testlib as T

SCRIPT = "defense_islands.py"


def _run(paths, out, extra=(), check=True):
    return T.run_script(SCRIPT, T.defense_cli(paths, out, extra), check=check)


def _gene_row(out, name="defense_genes"):
    d = T.read(os.path.join(out, "defense_enrichment.tsv"))
    if "genomes" in d.columns:
        d = d[d["genomes"] == "with_islands"]
    return d.set_index("set").loc[name]


# ----------------------------------------------------------------------------------------------- must-fix
def test_every_alias_of_a_cds_is_matched(tmp_path):
    """DC-00 (baseline-capable): a defense CDS whose shortest alias is a gene symbol (Name=/gene=) must still count
    as a defense gene; defense genes on + off island equal the distinct defense CDS of the island genomes."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    row = _gene_row(out)
    # island genomes G0, G1, G2, G4: RM_Type_I (4 CDS) + Gabija (2 CDS) each; half of them carry Name=/gene=
    assert int(row["on_island"]) + int(row["off_island"]) == 4 * 6
    assert int(row["on_island"]) == 3 * 3          # 3 RM genes inside the island in G0, G2, G4


def test_antidefense_systems_are_not_defense(tmp_path):
    """DC-02 (baseline-capable): Anti_CRISPR (DefenseFinder activity Antidefense) is excluded from every defense
    table; the phage_plasmid island carrying only an anti-CRISPR does not count as defense-carrying."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    sa = T.read(os.path.join(out, "defense_systems_annotated.tsv"))
    assert not sa["type"].str.startswith("Anti").any()
    bc = T.read(os.path.join(out, "defense_by_island_class.tsv")).set_index("mge_class")
    col = "islands_with_system" if "islands_with_system" in bc.columns else "islands_with_defense"
    assert int(bc.loc["phage_plasmid", col]) == 1      # G0 (RM island) yes, G1 (anti-CRISPR only) no


def test_antidefense_reported_separately(tmp_path):
    """DC-02: anti-defense systems are kept in their own tables (antidefense_systems_annotated.tsv, by class)."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    an = T.read(os.path.join(out, "antidefense_systems_annotated.tsv"))
    assert sorted(an["sys_id"]) == ["G0_Anti_CRISPR_3", "G1_Anti_CRISPR_3"] and set(an["on_island"]) == {"yes"}
    ac = T.read(os.path.join(out, "antidefense_by_island_class.tsv")).set_index("mge_class")
    assert int(ac.loc["phage_plasmid", "islands_with_system"]) == 2
    qc = T.read(os.path.join(out, "defense_mapping_qc.tsv")).set_index("metric")["n"]
    assert qc["systems_antidefense"] == "2" and qc["activity_from_column"] == "14"   # 12 defense + 2 anti-defense


def _contrast_inputs(tmp, n=12):
    """Per genome: one 'PD-T4-7' system inside the island, two 'RM_Type_IV_1' and one 'Gabija' off-island."""
    gdir = os.path.join(tmp, "gff")
    os.makedirs(gdir, exist_ok=True)
    rows, calls, gt = [], [], []
    for k in range(n):
        g = f"H{k}"
        cds = [("1", 200 + j * 600, 650 + j * 600, f"ID={g}_{j + 1:05d};locus_tag={g}_{j + 1:05d}") for j in range(40)]
        T.write_gff(os.path.join(gdir, g + ".gff"), {"1": 30000}, cds)
        rows += [T.df_row(g, f"{g}_PD_1", "PD-T4-7", "PD-T4-7", "Defense", [f"{g}_00010"]),
                 T.df_row(g, f"{g}_RM4_2", "RM", "RM_Type_IV_1", "Defense", [f"{g}_00030"]),
                 T.df_row(g, f"{g}_RM4_3", "RM", "RM_Type_IV_1", "Defense", [f"{g}_00035"]),
                 T.df_row(g, f"{g}_Gab_4", "Gabija", "Gabija", "Defense", [f"{g}_00038"])]
        calls.append((g, "I1", f"{g}_c1", 5000, 7000, "plasmid"))
        gt.append((g, "ok", 1, 30000))
    return {"defensefinder": T.write_tsv(os.path.join(tmp, "df.tsv"), T.DF_HEADER, rows), "gff_dir": gdir,
            "island_calls": T.island_calls(os.path.join(tmp, "calls.tsv"), calls),
            "genome_table": T.genome_table(os.path.join(tmp, "gt.tsv"), gt),
            "replicon_summary": T.write_tsv(os.path.join(tmp, "rep.tsv"), ["accession", "replicon", "replicon_length_bp"],
                                            [(f"H{k}", f"H{k}_c1", 30000) for k in range(n)])}


def test_fig07_colours_follow_the_direction_of_the_effect(tmp_path):
    """DC-03 (baseline-capable): in fig_def_07 red marks only significant ENRICHMENT (q<0.05, OR>1); a significantly
    depleted subtype (RM_Type_IV_1: 0 of 24 on islands) must not be drawn red."""
    paths = _contrast_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    er = T.read(os.path.join(out, "defense_subtype_enrichment.tsv"))
    bars = T.svg_bar_fills(os.path.join(out, "fig_def_07_subtype_enrichment.svg"))
    assert bars, "no bars found in fig_def_07"
    red = "#ee6677"
    if bars[0][0].startswith("bar__"):
        by_sub = {g.split("__", 2)[2]: fill for g, fill in bars}
    else:                                              # baseline: bars follow the table order
        by_sub = dict(zip(er["subtype"].head(len(bars)), (f for _g, f in bars)))
    for _, r in er.iterrows():
        if r["subtype"] not in by_sub or r["q_BH"] in ("", "nan"):
            continue
        q, o = float(r["q_BH"]), float(r["odds_ratio"]) if r["odds_ratio"] not in ("", "nan") else np.nan
        is_red = by_sub[r["subtype"]] == red
        assert is_red == (q < 0.05 and o > 1), (r["subtype"], q, o, by_sub[r["subtype"]])
    assert "RM_Type_IV_1" in by_sub and by_sub["RM_Type_IV_1"] != red


def test_fig07_depleted_subtypes_have_their_own_colour(tmp_path):
    """DC-03: significantly depleted subtypes are blue, non-significant grey; the legend names both."""
    paths = _contrast_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    er = T.read(os.path.join(out, "defense_subtype_enrichment.tsv")).set_index("subtype")
    assert er.loc["RM_Type_IV_1", "direction"] == "depleted" and er.loc["PD-T4-7", "direction"] == "enriched"
    svg = open(os.path.join(out, "fig_def_07_subtype_enrichment.svg")).read()
    assert "bar__depleted__RM_Type_IV_1" in svg and "depleted on islands (q&lt;0.05, OR&lt;1)" in svg


def test_load_comparison_includes_zero_load_genomes(tmp_path):
    """DC-04 (baseline-capable): the per-genome island-borne defense load by species includes the genomes with no
    island-borne system (one point per genome with metadata in fig_def_08)."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    pts = T.svg_point_counts(os.path.join(out, "fig_def_08_load_by_species.svg"))
    assert sum(pts.values()) == 6, pts                 # 6 genomes with metadata, 3 of them with zero load


def test_load_model_uses_all_analysed_genomes(tmp_path):
    """DC-04: defense_per_genome.tsv lists every analysed genome (zeros included) and the count GLM uses all."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    pg = T.read(os.path.join(out, "defense_per_genome.tsv")).set_index("accession")
    assert len(pg) == 6 and (pg["n_defense_on_island"].astype(int) == 0).sum() == 3
    lt = T.read(os.path.join(out, "defense_island_load_tests.tsv"))
    assert set(lt["n"].astype(int)) == {6} and set(lt["term"]) == {"species", "location"}


def _many_subtypes_inputs(tmp, n_sub=13):
    """13 island-borne subtypes over 6 genomes, plus off-island systems; the last subtype has a single system."""
    gdir = os.path.join(tmp, "gff")
    os.makedirs(gdir, exist_ok=True)
    rows, calls, gt = [], [], []
    for k in range(6):
        g = f"S{k}"
        cds = [("1", 200 + j * 600, 650 + j * 600, f"ID={g}_{j + 1:05d};locus_tag={g}_{j + 1:05d}") for j in range(60)]
        T.write_gff(os.path.join(gdir, g + ".gff"), {"1": 40000}, cds)
        subs = [f"Sub{i:02d}" for i in range(n_sub - 1)] if k < 3 else [f"Sub{i:02d}" for i in range(4)]
        if k == 0:
            subs = subs + [f"Sub{n_sub - 1:02d}"]
        for i, st in enumerate(subs):                   # inside the island 1000-20000
            rows.append(T.df_row(g, f"{g}_{st}_{i}", st, st, "Defense", [f"{g}_{2 + i:05d}"]))
        rows.append(T.df_row(g, f"{g}_off_99", "Gabija", "Gabija", "Defense", [f"{g}_00050"]))
        calls.append((g, "I1", f"{g}_c1", 1000, 20000, "plasmid"))
        gt.append((g, "ok", 1, 40000))
    return {"defensefinder": T.write_tsv(os.path.join(tmp, "df.tsv"), T.DF_HEADER, rows), "gff_dir": gdir,
            "island_calls": T.island_calls(os.path.join(tmp, "calls.tsv"), calls),
            "genome_table": T.genome_table(os.path.join(tmp, "gt.tsv"), gt),
            "replicon_summary": T.write_tsv(os.path.join(tmp, "rep.tsv"), ["accession", "replicon", "replicon_length_bp"],
                                            [(f"S{k}", f"S{k}_c1", 40000) for k in range(6)]),
            "metadata": T.write_tsv(os.path.join(tmp, "meta.tsv"), ["accession", "species"],
                                    [(f"S{k}", "smithii" if k < 3 else "intestini") for k in range(6)])}


def test_group_composition_uses_the_full_table(tmp_path):
    """DC-05 (baseline-capable): the group composition tests cover all 13 island-borne subtypes (the plot may show a
    top-12 selection, the tests and their denominators must not)."""
    paths = _many_subtypes_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out, T.opt(SCRIPT, "--group-cols", "species"))
    t = T.read(os.path.join(out, "defense_by_group_species.tsv"))
    assert "Sub12" in set(t["subtype"])                # the 13th, rarest subtype is reported (tested or not)
    if "carriers_by_level" in t.columns:               # fixed: carriage counted on all genomes
        r = t.set_index("subtype").loc["Sub04"]       # Sub00-Sub03 are carried by every genome, Sub04 by smithii
        assert r["carriers_by_level"] == "intestini 0/3; smithii 3/3"


def test_composition_plot_proportions_are_of_the_full_table(tmp_path):
    """DC-05: fig_def_09 shows the top subtypes plus an 'other subtypes' remainder, proportions of all systems."""
    paths = _many_subtypes_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out, ["--group-cols", "species"])
    comp = T.read(os.path.join(out, "defense_composition_by_species.tsv"))
    sm = comp[comp["level"] == "smithii"]
    assert len(set(sm["subtype"])) == 13
    assert abs(sm["prop_of_island_borne_systems"].astype(float).sum() - 1.0) < 1e-9
    assert "other subtypes" in open(os.path.join(out, "fig_def_09_composition_by_species.svg")).read()


# ----------------------------------------------------------------------------------------------- should-fix / minor
def test_system_level_test_replaces_gene_level_p(tmp_path):
    """DC-01: the gene-level table is descriptive (no p-value); inference is a system-level O/E against random
    placement on the own genome with a genome-cluster bootstrap CI and an exact Poisson-binomial p."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    ge = T.read(os.path.join(out, "defense_enrichment.tsv"))
    assert not ({"p", "q_BH", "odds_ratio"} & set(ge.columns)) and ge["note"].str.startswith("descriptive").all()
    se = T.read(os.path.join(out, "defense_system_enrichment.tsv")).iloc[0]
    assert int(se["observed_on_island"]) == 3 and 0 < float(se["expected_on_island"]) < 3
    assert float(se["ci_low"]) <= float(se["obs_exp_ratio"]) <= float(se["ci_high"])
    assert 0 < float(se["p"]) < 1 and "Poisson-binomial" in se["p_method"]


def test_placement_probability_matches_enumeration():
    """DC-01: the random-placement probability equals brute-force enumeration of every start position."""
    import defense_islands as di
    rng = np.random.default_rng(3)
    for _ in range(25):
        L = int(rng.integers(400, 1500))
        isl = di.merge_intervals(sorted((int(s), int(s + rng.integers(20, 200))) for s in rng.integers(1, L - 50, 3)))
        n = int(rng.integers(1, 6))
        span = int(rng.integers(60, 300))
        offs = sorted(float(x) / 2 for x in rng.integers(0, 2 * (span - 1), n))
        for rule in ("any", "majority", "all"):
            need = di.rule_threshold(n, rule)
            hit = 0
            for orient in (offs, [span - 1 - o for o in offs]):
                for p in range(1, L - span + 2):
                    c = sum(any(s <= p + o <= e for s, e in isl) for o in orient)
                    hit += c >= need
            exp = hit / (2 * (L - span + 1))
            got = di.placement_probability(offs, span, [(L, isl)], rule)
            assert abs(got - exp) < 1e-12, (rule, got, exp)


def test_species_test_is_conditional_on_location(tmp_path):
    """DC-06: species is tested within location strata (exact conditional test); one row per subtype for a
    two-level factor (no mirrored group rows); location is tested within species strata."""
    import defense_islands as di
    # confounded design: all carriers are 'a' genomes, but 'a' occurs (almost) only in location X
    rows = []
    for i in range(10):
        rows.append(("a%d" % i, "a", "X", 1 if i < 6 else 0))
    for i in range(10):
        rows.append(("b%d" % i, "b", "X" if i < 2 else "Y", 1 if i == 0 else 0))
    gd = pd.DataFrame(rows, columns=["accession", "species", "location", "carrier"])
    strat = di.carriage_test(gd, "species", ["location"], "carrier", 999, 0, 3)
    marg = di.carriage_test(gd, "species", [], "carrier", 999, 0, 3)
    assert strat["test"] == "exact_conditional_stratified" and marg["test"] == "exact_conditional_fisher"
    assert strat["strata"] == "location" and "X: a 6/10, b 1/2" in strat["carriers_by_stratum"]
    from mi_common import stats
    f = stats.fisher_2x2(6, 4, 1, 1)                   # the only informative stratum is X
    assert strat["p"] == pytest.approx(f["p"], rel=1e-9) and marg["p"] < strat["p"]
    loc = di.carriage_test(gd, "location", ["species"], "carrier", 999, 0, 3)
    assert loc["strata"] == "species"


def test_species_and_location_tables_have_one_row_per_subtype(tmp_path):
    """DC-06: defense_by_group_<factor>.tsv has one test per subtype (not one per group level)."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    t = T.read(os.path.join(out, "defense_by_group_species.tsv"))
    assert t["subtype"].is_unique and "group" not in t.columns
    assert set(t["strata"]) == {"location"}


def test_families_collapse_homologous_island_copies(tmp_path):
    """DC-07: with --families, on-island copies of one island family count once (acquisitions), and the number of
    distinct families is reported next to the counts."""
    paths = _contrast_inputs(str(tmp_path))
    fam = T.write_tsv(str(tmp_path / "fam.tsv"), ["accession", "island_id", "family_id"],
                      [(f"H{k}", "I1", "famA") for k in range(12)])
    out = str(tmp_path / "out")
    _run(paths, out, ["--families", fam])
    er = T.read(os.path.join(out, "defense_subtype_enrichment.tsv")).set_index("subtype")
    r = er.loc["PD-T4-7"]
    assert r["test"] == "fisher_island_family_acquisitions" and r["n_families_on_island"] == "1"
    assert r["n_on_island"] == "12" and "1 (family, subtype) acquisition" in r["note"]
    out2 = str(tmp_path / "out2")
    _run(paths, out2)
    r2 = T.read(os.path.join(out2, "defense_subtype_enrichment.tsv")).set_index("subtype").loc["PD-T4-7"]
    assert r2["test"] == "exact_conditional_stratified_by_genome" and float(r["p"]) > float(r2["p"])


def test_numeric_metadata_columns_are_not_groups(tmp_path):
    """DC-08: only --group-cols are grouping factors; a numeric column given there (gc) becomes a covariate of the
    load model and gets no group-comparison table."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    p = _run(paths, out, ["--group-cols", "species,gc"])
    assert not os.path.exists(os.path.join(out, "defense_by_group_gc.tsv"))
    assert os.path.exists(os.path.join(out, "defense_by_group_species.tsv"))
    terms = set(T.read(os.path.join(out, "defense_island_load_tests.tsv"))["term"])
    assert terms == {"species", "gc"} and "covariates" in p.stderr
    out2 = str(tmp_path / "out2")
    _run(paths, out2)                                  # default species,location: no gc table either
    assert not os.path.exists(os.path.join(out2, "defense_by_group_gc.tsv"))


def test_defensefinder_geography_is_not_merged_with_metadata(tmp_path):
    """DC-09: DefenseFinder 'location'/'country' are kept as df_location/df_country and never become levels of
    the metadata factor; group levels come from the metadata alone."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    sa = T.read(os.path.join(out, "defense_systems_annotated.tsv"))
    assert {"df_location", "df_country"} <= set(sa.columns) and set(sa["df_location"]) == {"african"}
    lv = T.read(os.path.join(out, "defense_island_load_by_group.tsv"))
    assert set(lv.loc[lv["factor"] == "location", "level"]) == {"gabon", "germany"}


def test_contig_map_is_one_to_one_and_refuses_ambiguity(tmp_path):
    """DC-10: contigs map by name, sequence or a unique exact length; equal-length contigs are ambiguous (not
    mapped); systems on them are not placed; counts per method are in the QC table."""
    import defense_islands as di
    g = di.GffGenome("G", "x")
    g.contig, g.start, g.end = ["a", "b", "c"], [1, 1, 1], [10, 10, 10]
    g.seqlen = {"a": 5000, "b": 5000, "c": 7000}
    cmap, rows = di.build_contig_map({"G": g}, {"G"}, {"G": {"G_c1": 5000, "G_c2": 5000, "G_c3": 7000}}, {}, {})
    m = {r["gff_contig"]: r["method"] for r in rows}
    assert cmap == {("G", "c"): "G_c3"} and m["a"] == m["b"] == "ambiguous_length"
    g.seqhash = {"a": ("h1", 5000), "b": ("h2", 5000)}
    cmap, rows = di.build_contig_map({"G": g}, {"G"}, {"G": {"G_c1": 5000, "G_c2": 5000, "G_c3": 7000}},
                                     {"G": {"G_c1": "h2", "G_c2": "h1"}}, {})
    assert cmap[("G", "a")] == "G_c2" and cmap[("G", "b")] == "G_c1"
    # a GFF without ##sequence-region lengths is not mapped by its feature extent
    g2 = di.GffGenome("H", "y")
    g2.contig, g2.seqlen = ["x1"], {}
    cmap, rows = di.build_contig_map({"H": g2}, {"H"}, {"H": {"H_c1": 9000}}, {}, {})
    assert cmap == {} and rows[0]["method"] == "unresolved"


def test_unplaced_systems_are_na_and_excluded(tmp_path):
    """DC-11: a system whose proteins are not in the GFF gets on_island = NA, is excluded from the tests and is
    counted; below --min-mapped-fraction the run fails."""
    paths = T.defense_inputs(str(tmp_path))
    with open(paths["defensefinder"], "a") as fh:
        fh.write("\t".join(map(str, T.df_row("G0", "G0_Ghost_9", "Gabija", "Gabija", "Defense", ["G0_99998", "G0_99999"]))) + "\n")
    out = str(tmp_path / "out")
    _run(paths, out)
    sa = T.read(os.path.join(out, "defense_systems_annotated.tsv")).set_index("sys_id")
    assert sa.loc["G0_Ghost_9", "on_island"] == "NA" and sa.loc["G0_Ghost_9", "placement_status"] == "no_coordinates"
    qc = T.read(os.path.join(out, "defense_mapping_qc.tsv")).set_index("metric")["n"]
    assert qc["systems_unplaced_no_coordinates"] == "1"
    pg = T.read(os.path.join(out, "defense_per_genome.tsv")).set_index("accession")
    assert pg.loc["G0", "n_defense_unplaced"] == "1"
    p = _run(paths, str(tmp_path / "out2"), ["--min-mapped-fraction", "0.99"], check=False)
    assert p.returncode == 1 and "could be placed" in p.stderr


def test_protein_ids_are_keyed_by_genome(tmp_path):
    """DC-12: Prokka ids that repeat across genomes (genome_00001 in every GFF) map within their own genome;
    without a genome column, ids found in several GFFs abort the run."""
    tmp = str(tmp_path)
    gdir = os.path.join(tmp, "gff")
    os.makedirs(gdir)
    for g, start in (("A", 1000), ("B", 9000)):
        T.write_gff(os.path.join(gdir, g + ".gff"), {"1": 20000},
                    [("1", start, start + 400, "ID=genome_00001;locus_tag=genome_00001"),
                     ("1", 15000, 15400, "ID=genome_00002;locus_tag=genome_00002")])
    df = T.write_tsv(os.path.join(tmp, "df.tsv"), T.DF_HEADER,
                     [T.df_row("A", "sysA", "RM", "RM_Type_I", "Defense", ["genome_00001"]),
                      T.df_row("B", "sysB", "RM", "RM_Type_I", "Defense", ["genome_00001"])])
    paths = {"defensefinder": df, "gff_dir": gdir,
             "island_calls": T.island_calls(os.path.join(tmp, "c.tsv"), [("A", "I1", "1", 800, 1600, "plasmid")]),
             "genome_table": T.genome_table(os.path.join(tmp, "g.tsv"), [("A", "ok", 1, 20000), ("B", "no_islands", 0, 20000)])}
    out = os.path.join(tmp, "out")
    _run(paths, out)
    sa = T.read(os.path.join(out, "defense_systems_annotated.tsv")).set_index("sys_id")
    assert sa.loc["sysA", "span_start"] == "1000" and sa.loc["sysB", "span_start"] == "9000"
    assert sa.loc["sysA", "on_island"] == "yes" and sa.loc["sysB", "on_island"] == "no"
    d = pd.read_csv(df, sep="\t", dtype=str).drop(columns=["genome"])
    d.to_csv(df, sep="\t", index=False)
    p = _run(paths, os.path.join(tmp, "out2"), check=False)
    assert p.returncode == 1 and "several GFFs" in p.stderr


def test_forest_reference_is_labelled_pooled_and_leave_one_out(tmp_path):
    """DC-13: the forest-plot reference is the pooled rate across all defense systems (labelled so), and each
    subtype is shown against the rate of the other subtypes (leave-one-out)."""
    paths = _contrast_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    _run(paths, out)
    svg = open(os.path.join(out, "fig_def_10_subtype_forest.svg")).read()
    assert "pooled rate across all defense systems" in svg and "genome-wide" not in svg
    er = T.read(os.path.join(out, "defense_subtype_enrichment.tsv")).set_index("subtype")
    assert float(er.loc["PD-T4-7", "rest_frac_on_island"]) == 0.0
    assert float(er.loc["PD-T4-7", "pooled_frac_on_island"]) == pytest.approx(12 / 48)


def test_majority_rule_for_island_borne_systems(tmp_path):
    """DC-14: a system is island-borne when most of its genes are inside (default); 'any gene' is reported as a
    sensitivity column and is selectable with --island-rule any."""
    import defense_islands as di
    assert di.on_island_by_rule(2, 5, "majority") is False and di.on_island_by_rule(3, 5, "majority") is True
    assert di.on_island_by_rule(2, 4, "majority") is False and di.on_island_by_rule(1, 5, "any") is True
    assert di.on_island_by_rule(4, 5, "all") is False
    paths = T.defense_inputs(str(tmp_path))
    with open(paths["defensefinder"], "a") as fh:      # 1 of 3 genes inside the G0 island
        fh.write("\t".join(map(str, T.df_row("G0", "G0_edge_8", "Zorya", "Zorya", "Defense",
                                             ["G0_00012", "G0_00013", "G0_00014"]))) + "\n")
    out = str(tmp_path / "out")
    _run(paths, out)
    s = T.read(os.path.join(out, "defense_systems_annotated.tsv")).set_index("sys_id").loc["G0_edge_8"]
    assert (s["n_genes_in_island"], s["placement"], s["on_island"], s["on_island_any"]) == ("1", "partial", "no", "yes")
    out2 = str(tmp_path / "out2")
    _run(paths, out2, ["--island-rule", "any"])
    s2 = T.read(os.path.join(out2, "defense_systems_annotated.tsv")).set_index("sys_id").loc["G0_edge_8"]
    assert s2["on_island"] == "yes"


def test_cli_contract_options_and_exit_codes(tmp_path):
    """DC-04, DC-08: the script accepts the contract options (--genome-table, --group-cols, --families, --domain,
    --allow-missing-metadata) and requires --genome-table; no islands in the analysed genomes is exit 3."""
    paths = T.defense_inputs(str(tmp_path))
    out = str(tmp_path / "out")
    p = T.run_script(SCRIPT, ["--defensefinder", paths["defensefinder"], "--gff-dir", paths["gff_dir"],
                              "--island-calls", paths["island_calls"], "--outdir", out])
    assert p.returncode == 2 and "--genome-table" in p.stderr
    empty = T.island_calls(str(tmp_path / "none.tsv"), [])
    gt = T.genome_table(str(tmp_path / "gt0.tsv"), [(f"G{k}", "no_islands", 0, 20000) for k in range(6)])
    p = _run({**paths, "island_calls": empty, "genome_table": gt}, out, ["--domain", "A"], check=False)
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr


def test_load_model_that_cannot_be_fitted_is_reported(tmp_path):
    """DC-04: when no grouping factor has two levels the load table says 'not estimated' with the reason instead of
    being left out."""
    paths = T.defense_inputs(str(tmp_path))
    paths["metadata"] = T.write_tsv(str(tmp_path / "meta1.tsv"), ["accession", "species", "location"],
                                    [(f"G{k}", "smithii", "gabon") for k in range(6)])
    out = str(tmp_path / "out")
    _run(paths, out)
    lt = T.read(os.path.join(out, "defense_island_load_tests.tsv"))
    assert len(lt) == 1 and lt.iloc[0]["note"].startswith("not estimated: no grouping factor")
    assert not os.path.exists(os.path.join(out, "defense_island_load_model.tsv"))


def test_mge_classes_are_kept_as_given(tmp_path):
    """DC-02: per-class tables use the classification table's classes as given (it wins over an mge_class column
    of island_calls): plasmid_score_only, IME and unclassified are rows of their own, never merged into plasmid."""
    paths = T.defense_inputs(str(tmp_path))
    calls = T.read(paths["island_calls"])
    calls["mge_class"] = "other"                                     # stale copy in island_calls
    calls.to_csv(paths["island_calls"], sep="\t", index=False)
    uids = sorted(calls["accession"] + "__" + calls["island_id"])
    assert len(uids) == 4
    cls = T.write_tsv(str(tmp_path / "cls.tsv"), ["accession", "island_id", "island_uid", "mge_class"],
                      [(u.split("__")[0], u.split("__")[1], u, c)
                       for u, c in zip(uids[:3], ("plasmid_score_only", "IME", "plasmid"))])
    out = str(tmp_path / "out")
    _run({**paths, "island_classification": cls}, out)
    bc = T.read(os.path.join(out, "defense_by_island_class.tsv")).set_index("mge_class")
    assert set(bc.index) == {"plasmid_score_only", "IME", "plasmid", "unclassified"}
    assert set(bc["islands_total"]) == {"1"}


# ------------------------------------------------------------------ integration: DefenseFinder 3.0.0 output (no audit id)
def _qc(out, metric):
    return float(T.read(os.path.join(out, "defense_mapping_qc.tsv")).set_index("metric").loc[metric, "n"])


def test_exact_duplicate_defensefinder_rows_are_dropped(tmp_path):
    """Integration (DefenseFinder 3.0.0 prints some system lines twice): an exact duplicate row is dropped and
    counted in defense_mapping_qc.tsv; every table equals the run without the copy, so nothing is counted twice."""
    paths = T.defense_inputs(str(tmp_path))
    ref = str(tmp_path / "ref")
    _run(paths, ref)
    lines = open(paths["defensefinder"]).read().splitlines()
    with open(paths["defensefinder"], "a") as fh:
        fh.write(lines[1] + "\n")
    out = str(tmp_path / "out")
    p = _run(paths, out)
    assert "1 exact duplicate DefenseFinder row(s) dropped" in p.stdout + p.stderr
    assert _qc(out, "defensefinder_exact_duplicate_rows_dropped") == 1
    assert _qc(ref, "defensefinder_exact_duplicate_rows_dropped") == 0
    for name in ("defense_systems_annotated.tsv", "defense_by_island_class.tsv", "defense_enrichment.tsv"):
        pd.testing.assert_frame_equal(T.read(os.path.join(out, name)), T.read(os.path.join(ref, name)))


def test_conflicting_defensefinder_rows_still_stop_the_run(tmp_path):
    """Integration: a sys_id repeated with different content (another protein list) is not a harmless copy: the run
    stops with the duplicated (genome, sys_id) error."""
    paths = T.defense_inputs(str(tmp_path))
    lines = open(paths["defensefinder"]).read().splitlines()
    f = lines[1].split("\t")
    f[6] = f[6].split(",")[0]
    with open(paths["defensefinder"], "a") as fh:
        fh.write("\t".join(f) + "\n")
    p = _run(paths, str(tmp_path / "out"), check=False)
    assert p.returncode != 0 and "duplicated DefenseFinder (genome, sys_id)" in p.stdout + p.stderr



def _ncbi_named(paths, tmp):
    """The same inputs with NCBI-style names: genome ids GCF_00000000k.1_ASMkv1 (GFF file names, DefenseFinder
    'genome' column) and accessions GCF_00000000k.1 (genome table, island calls, replicons, metadata)."""
    gid = {f"G{k}": f"GCF_00000000{k}.1_ASM{k}v1" for k in range(10)}
    acc = {f"G{k}": f"GCF_00000000{k}.1" for k in range(10)}
    out = dict(paths)
    gdir = os.path.join(tmp, "gff_ncbi")
    os.makedirs(gdir)
    for f in os.listdir(paths["gff_dir"]):
        stem = f.split(".")[0]
        with open(os.path.join(paths["gff_dir"], f)) as src, open(os.path.join(gdir, gid[stem] + ".gff"), "w") as dst:
            dst.write(src.read())
    out["gff_dir"] = gdir
    for key, cols in (("defensefinder", {"genome": gid}), ("genome_table", {"genome": gid, "accession": acc}),
                      ("island_calls", {"genome": gid, "accession": acc}),
                      ("replicon_summary", {"genome": gid, "accession": acc}), ("metadata", {"accession": acc})):
        d = T.read(paths[key])
        for c, m in cols.items():
            if c in d.columns:
                d[c] = d[c].map(lambda v: m.get(v, v))
        out[key] = os.path.join(tmp, "ncbi_" + os.path.basename(paths[key]))
        d.to_csv(out[key], sep="\t", index=False)
    return out, gid, acc


def test_inputs_named_by_ncbi_genome_id_map_to_the_accession(tmp_path):
    """Integration (no audit id): with NCBI file names the genome table keys genomes by the assembly accession
    (GCF_000005845.2) while GFF files and DefenseFinder name them by the genome id (GCF_000005845.2_ASM584v2). The
    defense step maps the ids to the accessions: every table equals the run on the same data with plain names."""
    paths = T.defense_inputs(str(tmp_path))
    ref = str(tmp_path / "ref")
    _run(paths, ref)
    npaths, gid, acc = _ncbi_named(paths, str(tmp_path))
    out = str(tmp_path / "ncbi")
    _run(npaths, out)
    assert _qc(out, "analysed_genomes_with_gff") == _qc(ref, "analysed_genomes_with_gff") == 6
    back = {v: k for m in (gid, acc) for k, v in m.items()}
    for name in ("defense_systems_annotated.tsv", "defense_by_island_class.tsv", "defense_enrichment.tsv",
                 "defense_mapping_qc.tsv"):
        a = T.read(os.path.join(out, name))
        for c in a.columns:
            if a[c].dtype == object:
                a[c] = a[c].replace(back, regex=False)
                for v, k in sorted(back.items(), key=lambda kv: -len(kv[0])):
                    a[c] = a[c].str.replace(v, k, regex=False)
        pd.testing.assert_frame_equal(a, T.read(os.path.join(ref, name)), check_dtype=False)
