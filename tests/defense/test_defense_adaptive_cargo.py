"""Tests for bin/adaptive_cargo.py (findings DC-22 to DC-26). 'baseline-capable' tests use only the command line
options of the audited script (--genes, --metadata, --outdir) and are also run against it by baseline_check.py."""
import os

import pandas as pd
import pytest

import defense_testlib as T

SCRIPT = "adaptive_cargo.py"
HYP = ("hypothetical protein", "")
GENES = {   # (genome, island): [(product, pfam)]  -- pfam as in the June island_genes.tsv (family names) or accessions
    ("C0", "I1"): [("Type-1 restriction enzyme MjaXIP specificity protein", "Methylase_S"), ("hypothetical protein", "PF02384.19")],
    ("C1", "I1"): [("Glutamate dehydrogenase", ""), ("DNA polymerase II large subunit", "")],
    ("C1", "I2"): [("hypothetical protein", "Methylase_S")],
    ("C2", "I1"): [("Leader peptidase", ""), ("Acriflavin resistance protein", ""), ("Macro domain protein", "")],
    ("C2", "I2"): [("hypothetical protein", "N6_Mtase")],
    ("C3", "I1"): [("[NiFe] hydrogenase large subunit", "")],
    ("C4", "I1"): [("Mercuric reductase MerA", "")],
    ("C5", "I1"): [("Coenzyme F420 hydrogenase subunit alpha", "")],
    ("C6", "I1"): [("Type I restriction-modification system methylation subunit", "")],
    ("C6", "I2"): [("Methyl-coenzyme M reductase subunit alpha", "")],
}
SPECIES = {f"C{k}": ("smithii" if k < 4 else "intestini") for k in range(8)}
LOCATION = {f"C{k}": ("gabon" if k % 2 == 0 else "germany") for k in range(8)}


def cargo_inputs(tmp):
    """8 genomes; C0-C6 have islands I1, I2 (each with a hypothetical gene), C7 has no island."""
    rows, calls, gt = [], [], []
    n = 0
    for k in range(8):
        g = f"C{k}"
        isl = ("I1", "I2") if k < 7 else ()
        for i, iid in enumerate(isl):
            calls.append((g, iid, f"{g}_c1", 1000 + 20000 * i, 15000 + 20000 * i, "plasmid"))
            for prod, pf in GENES.get((g, iid), []) + [HYP]:
                n += 1
                rows.append((g, g, iid, f"{g}_c1", f"{g}_{n:05d}", "CDS", prod, pf))
        gt.append((g, "ok" if isl else "no_islands", len(isl), 2000000))
    return {"genes": T.write_tsv(os.path.join(tmp, "island_genes.tsv"),
                                 ["genome", "accession", "island_id", "replicon", "gene_id", "gene_type", "product", "pfam"], rows),
            "island_calls": T.island_calls(os.path.join(tmp, "calls.tsv"), calls),
            "genome_table": T.genome_table(os.path.join(tmp, "gt.tsv"), gt),
            "metadata": T.write_tsv(os.path.join(tmp, "meta.tsv"), ["accession", "species", "location"],
                                    [(g, SPECIES[g], LOCATION[g]) for g in sorted(SPECIES)])}


def _run(paths, out, extra=(), check=True):
    args = ["--genes", paths["genes"], "--metadata", paths["metadata"], "--outdir", out]
    args += T.opt(SCRIPT, "--genome-table", paths["genome_table"]) + T.opt(SCRIPT, "--island-calls", paths["island_calls"])
    args += T.opt(SCRIPT, "--permutations", 199)
    return T.run_script(SCRIPT, args + list(extra), check=check)


@pytest.fixture(scope="module")
def cargo(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("cargo")
    paths = cargo_inputs(str(tmp))
    out = str(tmp / "out")
    p = _run(paths, out)
    return {"out": out, "paths": paths, "proc": p, "tmp": tmp}


def _tags(out):
    g = T.read(os.path.join(out, "adaptive_cargo_genes.tsv"))
    return {p: set(d["category"]) for p, d in g.groupby("product")}, g


def test_panel_terms_match_whole_words_only(cargo):
    """DC-22 (baseline-capable): no substring false positives - dehydrogenase is not a hydrogenase, polymerase and
    leader are not heavy-metal (mera/lead), acriflavin and macro are not anti-CRISPR (acr), [NiFe] is not NifE."""
    tags, _g = _tags(cargo["out"])
    expected = {"Glutamate dehydrogenase": set(), "DNA polymerase II large subunit": set(), "Leader peptidase": set(),
                "Acriflavin resistance protein": set(), "Macro domain protein": set(),
                "[NiFe] hydrogenase large subunit": {"hydrogenase"}, "Mercuric reductase MerA": {"heavy_metal_resistance"},
                "Coenzyme F420 hydrogenase subunit alpha": {"hydrogenase"}}
    for prod, cats in expected.items():
        assert tags.get(prod, set()) == cats, (prod, tags.get(prod))


def test_restriction_modification_found_from_pfam_and_type1_names(cargo):
    """DC-23 (baseline-capable): RM cargo is tagged from the Pfam column (Methylase_S, N6_Mtase, PF02384) and from
    'Type-1 restriction enzyme' products, not only from product phrases."""
    _tags_, g = _tags(cargo["out"])
    rm = g[g["category"] == "restriction_modification"]
    assert len(rm) == 5
    assert set(rm["accession"]) == {"C0", "C1", "C2", "C6"}


def _island_denominators(out, factor):
    path = os.path.join(out, f"adaptive_cargo_counts_{factor}.tsv")
    first = open(path).readline().rstrip("\n").split("\t")
    if "total_islands_per_group->" in first:          # baseline layout: totals appended to the header
        i = first.index("total_islands_per_group->")
        return dict(zip(first[1:i], map(int, first[i + 1:])))
    ct = T.read(path)
    return {g: int(n) for g, n in ct.groupby("group")["n_islands_in_group"].first().items()}


def test_denominators_are_all_islands_of_the_group(cargo):
    """DC-24 (baseline-capable): the per-group island denominator is every island of the group's genomes, including
    islands without any panel hit (smithii 8 islands, intestini 6; gabon 8, germany 6)."""
    assert _island_denominators(cargo["out"], "species") == {"smithii": 8, "intestini": 6}
    assert _island_denominators(cargo["out"], "location") == {"gabon": 8, "germany": 6}


def test_heatmap_fraction_uses_all_islands(cargo):
    """DC-24: fraction_islands = islands with the category / all islands of the group; genome carriage is reported
    on all genomes of the group (the zero-island genome C7 included)."""
    ct = T.read(os.path.join(cargo["out"], "adaptive_cargo_counts_species.tsv"))
    r = ct[(ct["category"] == "restriction_modification") & (ct["group"] == "smithii")].iloc[0]
    assert (r["n_islands_with_category"], r["n_islands_in_group"]) == ("3", "8")
    assert float(r["fraction_islands"]) == pytest.approx(3 / 8)
    r = ct[(ct["category"] == "restriction_modification") & (ct["group"] == "intestini")].iloc[0]
    assert (r["n_genomes_with_category"], r["n_genomes_in_group"]) == ("1", "4")


def test_group_tests_are_genome_level_and_stratified(cargo):
    """DC-25: one genome-level test per category: species carriage stratified by location (exact conditional
    test), every analysed genome counted (zero-island genome included), no island-level Fisher rows per group."""
    et = T.read(os.path.join(cargo["out"], "adaptive_cargo_enrichment_species.tsv"))
    assert et["category"].is_unique and "group" not in et.columns
    r = et.set_index("category").loc["restriction_modification"]
    assert (r["test"], r["strata"], r["n_genomes"]) == ("exact_conditional_stratified", "location", "8")
    assert r["carriers_by_level"] == "intestini 1/4; smithii 3/4"
    low = et.set_index("category").loc["hydrogenase"]          # 2 carrier genomes < --min-carriers 3
    assert low["p"] in ("", "NA", "nan") and "carrier" in low["note"]


def test_families_report_distinct_elements(cargo, tmp_path):
    """DC-25: with --families the number of distinct island families carrying each category is reported, so
    copies of one element are visible as such."""
    fam = T.write_tsv(str(tmp_path / "fam.tsv"), ["accession", "island_id", "family_id"],
                      [(f"C{k}", i, "famRM" if (f"C{k}", i) in {("C0", "I1"), ("C1", "I2"), ("C2", "I2")} else f"f{k}{i}")
                       for k in range(7) for i in ("I1", "I2")])
    out = str(tmp_path / "out")
    _run(cargo["paths"], out, ["--families", fam])
    et = T.read(os.path.join(out, "adaptive_cargo_enrichment_species.tsv")).set_index("category")
    assert et.loc["restriction_modification", "n_island_families_carrying"] == "2"   # famRM + C6's island


def test_counts_table_is_rectangular_with_lf_and_mcr_is_core(cargo):
    """DC-26 (baseline-capable): counts tables are rectangular TSV with LF line ends; methyl-coenzyme M reductase is
    methanogenesis_core, not a methylotrophic methyltransferase."""
    for f in ("species", "location"):
        raw = open(os.path.join(cargo["out"], f"adaptive_cargo_counts_{f}.tsv"), "rb").read()
        assert b"\r" not in raw
        lines = raw.decode().rstrip("\n").split("\n")
        assert len({len(x.split("\t")) for x in lines}) == 1
    tags, _g = _tags(cargo["out"])
    assert tags.get("Methyl-coenzyme M reductase subunit alpha") == {"methanogenesis_core"}
    if os.path.exists(os.path.join(cargo["out"], "adaptive_cargo_annotation_qc.tsv")):   # legacy table: no cross-check
        qc = T.read(os.path.join(cargo["out"], "adaptive_cargo_annotation_qc.tsv"))
        assert not qc["metric"].str.contains("_vs_category_").any()


def test_outputs_documented_and_stale_outputs_removed(cargo, tmp_path):
    """DC-26: the docstring lists the outputs actually written; outputs of a previous run are removed."""
    doc = T.script_help(SCRIPT)
    for name in ("adaptive_cargo_islands.tsv", "adaptive_cargo_annotation_qc.tsv", "adaptive_cargo_panel_validation.tsv"):
        assert name in open(os.path.join(T.impl_bin(), SCRIPT)).read() and os.path.exists(os.path.join(cargo["out"], name))
    out = str(tmp_path / "out")
    os.makedirs(out)
    stale = os.path.join(out, "adaptive_cargo_enrichment_country.tsv")
    open(stale, "w").write("old\n")
    _run(cargo["paths"], out)
    assert not os.path.exists(stale)


def test_panel_validation_on_labelled_examples(cargo):
    """DC-22: every category reaches precision 1 on the labelled examples (hmms/adaptive_cargo_labelled_set.tsv),
    including negatives such as CfbC (Fer4_NifH, coenzyme F430 synthesis) for nitrogen fixation."""
    v = T.read(os.path.join(cargo["out"], "adaptive_cargo_panel_validation.tsv"))
    prec = pd.to_numeric(v["precision"], errors="coerce").dropna()
    assert len(prec) >= 10 and (prec == 1).all()
    lab = T.read_commented(os.path.join(T.REPO, "hmms", "adaptive_cargo_labelled_set.tsv"))
    assert lab["product"].str.contains("CfbC").any()


def test_curated_tool_evidence_is_merged_by_island_uid(cargo, tmp_path):
    """DC-23: curated DefenseFinder/AMRFinderPlus evidence (annotate_cargo.sh curated_cargo.tsv) adds categories
    to the island it names (by island_uid), e.g. an RM system on an island without RM Pfam hits."""
    cur = T.write_tsv(str(tmp_path / "cur.tsv"),
                      ["accession", "island_id", "tool", "system", "island_uid", "activity", "detail", "n_proteins", "proteins"],
                      [("C4", "I2", "DefenseFinder", "RM_Type_II", "C4__I2", "Defense", "", 2, "C4__I2_1,C4__I2_2")])
    out = str(tmp_path / "out")
    _run(cargo["paths"], out, ["--curated-cargo", cur])
    isl = T.read(os.path.join(out, "adaptive_cargo_islands.tsv")).set_index("island_uid")
    assert "restriction_modification" in isl.loc["C4__I2", "categories"].split(";")
    assert "DefenseFinder" in isl.loc["C4__I2", "evidence"]


def test_non_archaeal_domain_is_not_applicable(cargo, tmp_path):
    """DC-22: the panel is curated for archaea; --domain B exits 3 (NOT_APPLICABLE) instead of applying it."""
    p = _run(cargo["paths"], str(tmp_path / "out"), ["--domain", "B"], check=False)
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr


def test_collect_islands_gene_table_format(tmp_path):
    """DC-22, DC-23: with the current island_genes.tsv (island_uid, category codes, category_evidence, pfam_all,
    functional_tags codes, unescaped products) Pfam evidence comes from pfam + pfam_all ('name(accession)'),
    functional_tags is never keyword-scanned, products are not unescaped twice, and the panel's RM/TA calls are
    cross-checked against the category codes in adaptive_cargo_annotation_qc.tsv."""
    cols = ["genome", "accession", "island_id", "island_uid", "replicon", "gene_id", "gene_type", "gene_start",
            "gene_end", "category", "category_evidence", "functional_tags", "product", "pfam", "pfam_all", "cog"]
    rows = [("N0", "N0", "I1", "N0__I1", "N0_c1", "N0_1", "CDS", 100, 900, "RM", "pfam:N6_Mtase(PF02384);also:REP",
             "RM;REP", "hypothetical protein", "", "N6_Mtase(PF02384.19);HTH_19(PF12844.10)", ""),
            ("N0", "N0", "I1", "N0__I1", "N0_c1", "N0_2", "CDS", 1000, 1900, "", "", "restriction-modification",
             "Glutamate dehydrogenase", "", "", ""),
            ("N0", "N0", "I1", "N0__I1", "N0_c1", "N0_3", "CDS", 2000, 2900, "TA", "product:toxin", "TA",
             "ABC transporter%2C permease", "", "", ""),
            ("N1", "N1", "I1", "N1__I1", "N1_c1", "N1_1", "CDS", 100, 900, "RM", "product:restriction", "RM",
             "putative restriction endonuclease", "", "", "")]
    genes = T.write_tsv(str(tmp_path / "genes.tsv"), cols, rows)
    calls = T.island_calls(str(tmp_path / "calls.tsv"), [("N0", "I1", "N0_c1", 1, 5000, "plasmid"),
                                                         ("N1", "I1", "N1_c1", 1, 5000, "virus")])
    gt = T.genome_table(str(tmp_path / "gt.tsv"), [("N0", "ok", 1, 2000000), ("N1", "ok", 1, 2000000)])
    out = str(tmp_path / "out")
    T.run_script(SCRIPT, ["--genes", genes, "--island-calls", calls, "--genome-table", gt, "--outdir", out], check=True)
    g = T.read(os.path.join(out, "adaptive_cargo_genes.tsv"))
    by = {gid: set(d["category"]) for gid, d in g.groupby("gene_id")}
    assert by["N0_1"] == {"restriction_modification"} and "N0_2" not in by
    assert by["N0_3"] == {"transporter"} and set(g.loc[g["gene_id"] == "N0_3", "product"]) == {"ABC transporter%2C permease"}
    assert g.loc[g["gene_id"] == "N0_1", "evidence"].iloc[0] == "pfam:PF02384"
    qc = T.read(os.path.join(out, "adaptive_cargo_annotation_qc.tsv")).set_index("metric")["value"]
    assert qc["island_genes_format"].startswith("collect_islands")
    assert (qc["restriction_modification_vs_category_RM_both"], qc["restriction_modification_vs_category_RM_category_only"]) == ("2", "0")
    assert qc["toxin_antitoxin_vs_category_TA_category_only"] == "1"
