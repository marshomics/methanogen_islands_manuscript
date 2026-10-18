"""Gene typing of the MGE classifier: accession-first panels, negative controls, CONJscan roles (leaf 'mge')."""
import os

import pandas as pd

import classify_and_analyze_islands as caa

HERE = os.path.dirname(os.path.abspath(__file__))
# genes of the June geNomad run (island_seqs.renamed_genes.tsv) that created the audit's artefacts
RAD3 = ("PF13307;PF04851;TIGR00604;COG1199;K03722", "DNA repair helicase (rad3)")
SPO0J = ("PF02195;COG1475;TIGR00180", "Chromosome segregation protein Spo0J, contains ParB-like nuclease domain")
BRXCD = ("PF10923;COG1474;TIGR02928;K04800", "BREX system ATP-binding protein BrxC/D")
HK97_MCP = ("PF17236;TIGR01554;COG4653", "Phage capsid-like protein")
TERL = ("PF03354;COG5410;TIGR01547", "phage terminase, large subunit, PBSX family")
TERS = ("PF07141;COG2826", "Putative bacteriophage terminase small subunit")
PORTAL = ("PF04860;COG5518;TIGR01540", "Bacteriophage capsid portal protein")


def comps(acc="", desc="", conjscan="", allow_text=None):
    return caa.type_gene(desc, acc, conjscan, allow_text=allow_text)[0]


def test_rad3_rpa_dnac_are_not_rep():
    """MC-00: 'repa' must not match 'repair'; Rad3, RPA and DnaC are never a plasmid Rep (June genes and probes)."""
    assert "rep" not in comps(*RAD3)
    assert "rad3_xpd_helicase" in caa.type_gene(RAD3[1], RAD3[0])[1]
    for probe in ("DNA repair helicase (rad3)", "dna repair protein rada", "replication protein a",
                  "DNA replication protein DnaC", "Replication factor A (RPA)",
                  "orc1/cdc6 family replication initiation protein", BRXCD[1]):
        assert "rep" not in comps(desc=probe, allow_text=True), probe
    assert "rep" in comps(desc="RepA plasmid replication protein", allow_text=True)
    assert "rep" in comps(acc="PF01051")             # Rep_3, Pfam 34.0 'Initiator Replication protein'
    assert "rep" in comps(acc="PF01446;COG5655")     # Rep_1


def test_partition_negative_controls():
    """MC-00: 'chromosome partition', 'soj', bare 'parb' and 'para' (separase, paralog) never make a Par gene."""
    assert "par" not in comps(*SPO0J)
    for probe in ("chromosome partition protein smc", "separase", "Paraquat-inducible protein", "paralog family",
                  "Soj ParA family ATPase", SPO0J[1]):
        assert "par" not in comps(desc=probe, allow_text=True), probe
    assert "par" in comps(desc="plasmid partition protein ParM", allow_text=True)
    assert "par" in comps(acc="PF06406")              # StbA (ParM family), plasmid-specific


def test_parb_counts_only_as_plasmid_hallmark():
    """MC-00: a ParB-like gene is partition evidence only when geNomad flags it as a plasmid hallmark."""
    ev = caa.empty_evidence()
    caa.add_gene(ev, "x_1", SPO0J[1], SPO0J[0], "", "0", "1", "GENOMAD.006288.VV", False)
    assert ev["par_genes"] == [] and caa.module_flags(ev)["par_gene"] == 0
    ev = caa.empty_evidence()
    caa.add_gene(ev, "x_2", "ParB/RepB/Spo0J family partition protein", "PF02195;TIGR00180", "", "1", "0",
                 "GENOMAD.000001.PP", False)
    f = caa.module_flags(ev)
    assert f["par_gene"] == 1 and f["plasmid_hallmark_nonconj"] == 1


def test_brex_and_rad3_hallmarks_do_not_count():
    """MC-00, MC-06: a geNomad plasmid hallmark with a non-replication identity (BREX BrxC/D) is not counted."""
    ev = caa.empty_evidence()
    caa.add_gene(ev, "x_1", BRXCD[1], BRXCD[0], "", "1", "0", "GENOMAD.171680.PC", False)
    f = caa.module_flags(ev)
    assert f["plasmid_hallmark"] == 1 and f["plasmid_hallmark_nonconj"] == 0 and f["plasmid_hallmark_vetoed"] == 1
    assert "not counted: brex" in ev["hallmark_annotations"][0]


def test_virion_lexicon_is_specific():
    """MC-01: 'phage' is not tail evidence, 'mcp' is not capsid, small terminase is not large terminase, and one
    'capsid portal' gene is a portal only (capsid and terminase/portal must come from distinct genes)."""
    for probe in ("phage protein", "phage integrase family", "Caudovirus prohead serine protease", "prohead protease",
                  "Tail-specific protease"):
        assert "tail" not in comps(desc=probe, allow_text=True), probe
    assert "capsid" not in comps(desc="methyl-accepting chemotaxis protein (mcp) signalling domain", allow_text=True)
    assert "terminase_large" not in comps(*TERS) and "terminase_small" in comps(*TERS)
    assert "terminase_large" not in comps(desc="putative bacteriophage terminase small subunit", allow_text=True)
    assert set(comps(*PORTAL)) == {"portal"}
    assert "capsid" in comps(*HK97_MCP) and "terminase_large" in comps(*TERL)
    ev = caa.empty_evidence()   # a single gene typed capsid AND portal cannot form a module on its own
    ev["capsid_genes"], ev["portal_genes"] = ["g1"], ["g1"]
    assert caa.module_flags(ev)["virion_module"] == 0
    ev["terminase_large_genes"] = ["g2"]
    assert caa.module_flags(ev)["virion_module"] == 1


def test_relaxase_and_t4ss_negative_controls():
    """MC-02: MobA molybdenum-cofactor guanylyltransferase, 'strain', 'extradiol', non-relaxase nickases and type II/
    IV pilus or archaellum ATPases never count as relaxase or MPF."""
    for probe in ("molybdenum cofactor guanylyltransferase moba", "DNA nickase", "strain constraint protein"):
        assert "relaxase" not in comps(desc=probe, allow_text=True), probe
    got = comps(desc="extradiol ring-cleavage dioxygenase", allow_text=True)
    assert not set(got) & set(caa.MPF_COMPONENTS)
    assert "relaxase" not in comps(acc="PF12804;TIGR02665;COG0746", desc="molybdenum cofactor guanylyltransferase MobA")
    assert not set(comps(acc="PF00437", desc="type II secretion system protein E")) & set(caa.MPF_COMPONENTS)
    assert "relaxase" in comps(acc="PF03432")
    assert "relaxase" in comps(conjscan="MOBP1") and "T4CP" in comps(conjscan="t4cp2")
    assert "VirB4" in comps(acc="TIGR00929")


def test_every_conjscan_profile_has_a_role():
    """MC-02, MC-04: every CONJScan 2.1 profile name maps to relaxase, T4CP, VirB4 or a distinct MPF component."""
    names = [l.strip() for l in open(os.path.join(HERE, "data", "conjscan_profile_names.txt")) if l.strip()
             and not l.startswith("#")]
    assert len(names) == 125
    roles = {n: caa.conjscan_role(n)[0] for n in names}
    assert all(roles.values())
    assert {n for n, r in roles.items() if r == "relaxase"} == {"MOBB", "MOBC", "MOBF", "MOBH", "MOBM", "MOBP1",
                                                                "MOBP2", "MOBP3", "MOBQ", "MOBT", "MOBV"}
    assert roles["virb4"] == "VirB4" and roles["I_traU"] == "VirB4" and roles["tcpA"] == "T4CP"
    assert caa.conjscan_role("T4SS_MOBQ")[0] == "relaxase" and caa.conjscan_role("NA")[0] is None


def test_every_panel_accession_is_verified():
    """MC-00, MC-01, MC-02, MC-17: each panel accession was checked against Pfam 34.0, TIGRFAMs 15.0, eggNOG 5.0.2 or
    geNomad marker co-annotations, for the same component; rejected candidates are not in the panel."""
    v = pd.read_csv(os.path.join(HERE, "data", "panel_accessions_verified.tsv"), sep="\t", comment="#", dtype=str,
                    keep_default_na=False)
    used = v[v["panel_decision"] == "used"].set_index("accession")
    for comp, acc, ref, _desc in caa.PANEL_ACCESSIONS:
        assert acc in used.index, acc
        assert used.at[acc, "panel_component"] == comp, (acc, comp)
        assert used.at[acc, "reference"] != "NOT FOUND", acc
        if ref.startswith("Pfam") or ref.startswith("TIGRFAMs"):
            assert used.at[acc, "reference"] == ref, acc
    rejected = set(v.loc[v["panel_decision"] == "rejected", "accession"])
    assert rejected and not rejected & {a for _c, a, _r, _d in caa.PANEL_ACCESSIONS}
    assert {"PF17236", "PF20441", "PF07261", "TIGR01610", "PF00437"} <= rejected | set(
        v.loc[v["panel_decision"] == "negative_control", "accession"])
    for neg in caa.NEGATIVE_SPEC.values():
        for acc in neg["accessions"]:
            assert acc in set(v["accession"]), acc


def test_text_terms_only_without_accessions():
    """MC-00, MC-02: word-boundary text terms are a fallback for genes without any profile accession."""
    assert "rep" not in comps(acc="PF13307", desc="RepA plasmid replication protein")
    assert "rep" in comps(acc="", desc="RepA plasmid replication protein")


def test_panel_controls_pass():
    """MC-00, MC-01, MC-02: the built-in negative/positive controls (also run by --selftest) all pass."""
    assert caa.check_panel_controls() == []


def test_rep_family_from_rep_gene_evidence():
    """MC-17: rep_family is typed from the same accessions as rep_gene; bare 'primase'/'dnaA' are not Rep families."""
    for probe in ("DNA primase", "chromosomal replication initiator protein DnaA", "DnaA-like protein"):
        assert "rep" not in comps(desc=probe, allow_text=True), probe
    ev = caa.empty_evidence()
    caa.add_gene(ev, "x_1", "Initiator Replication protein", "PF01051;COG5527", "", "1", "0", "GENOMAD.1.PP", False)
    assert caa.module_flags(ev)["rep_gene"] == 1
    assert ev["rep_families"] and "Rep_3 (PF01051)" in ev["rep_families"][0]
