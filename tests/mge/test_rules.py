"""Decision rules R0-R7 of the MGE classifier on synthetic islands (leaf 'mge')."""
import subprocess
import sys


import classify_and_analyze_islands as caa

T = dict(caa.DEFAULT_THR)
CHROM = dict(has_genomad=1, genomad_virus_score=0.05, genomad_plasmid_score=0.05, genomad_chromosome_score=0.9,
             annotation_coverage=0.1)
VIRUS = dict(CHROM, genomad_virus_score=0.9, genomad_chromosome_score=0.05)


def d(row, **thr):
    return caa.decide(row, dict(T, **thr))


def test_phage_plasmid_needs_replication_module_and_plasmid_support():
    """MC-03: a virion island is phage_plasmid only with a plasmid replication module (Rep or plasmid hallmark) AND
    plasmid score >= chromosome score; otherwise it is a virus."""
    pp = dict(VIRUS, virion_module=1, rep_gene=1, genomad_virus_score=0.6, genomad_plasmid_score=0.3,
              genomad_chromosome_score=0.1)
    assert d(pp)[0] == "phage_plasmid"
    no_support = dict(pp, genomad_plasmid_score=0.05, genomad_chromosome_score=0.35)
    k, _c, rule, notes = d(no_support)
    assert (k, rule) == ("virus", "R1b virion_module") and "not called phage_plasmid" in notes[0]
    assert d(dict(VIRUS, virion_module=1, rep_gene=0, plasmid_hallmark_nonconj=0))[0] == "virus"


def test_phage_plasmid_strong_rule_matches_documentation():
    """MC-03: STRONG = (virion module complete or corroborated) AND Rep + Par; the rule text says the same."""
    pp = dict(VIRUS, virion_module=1, rep_gene=1, par_gene=1, genomad_virus_score=0.6, genomad_plasmid_score=0.3,
              genomad_chromosome_score=0.1, checkv_viral_genes=5, checkv_host_genes=0)
    assert d(pp)[:2] == ("phage_plasmid", "strong")
    assert d(dict(pp, par_gene=0))[:2] == ("phage_plasmid", "provisional")
    weak = dict(pp, checkv_viral_genes="", genomad_virus_score=0.5, genomad_plasmid_score=0.4, genomad_chromosome_score=0.1)
    assert d(weak)[:2] == ("phage_plasmid", "provisional")
    assert d(dict(weak, virion_full=1))[:2] == ("phage_plasmid", "strong")
    txt = dict((r, t) for r, _k, t in caa.rule_text(T))["R1a"]
    assert "Rep and a Par gene" in txt and "tail gene" in txt and "corroborated" in txt


def test_ice_needs_two_mpf_components():
    """MC-04: one T4SS gene or one CONJscan gene is not an ICE; >= 2 distinct MPF components are; STRONG needs a
    relaxase or T4CP (as documented)."""
    ev = caa.empty_evidence()
    caa.add_gene(ev, "g_1", "", "", "virb4", "1", "0", "", False)
    f = caa.module_flags(ev)
    assert f["n_mpf_components"] == 1 and f["conj_full"] == 0
    assert d(dict(CHROM, **f))[0] == "other"
    caa.add_gene(ev, "g_2", "", "", "T_virB6", "1", "0", "", False)
    f = caa.module_flags(ev)
    assert f["conj_full"] == 1 and d(dict(CHROM, **f))[:2] == ("ICE", "provisional")
    caa.add_gene(ev, "g_3", "", "", "t4cp1", "1", "0", "", False)
    f = caa.module_flags(ev)
    assert d(dict(CHROM, **f))[:2] == ("ICE", "strong")
    ev2 = caa.empty_evidence()     # two labels on ONE gene are one component
    caa.add_gene(ev2, "g_1", "", "PF03135;PF02534", "", "1", "0", "", False)
    assert caa.module_flags(ev2)["n_mpf_components"] == 1


def test_relaxase_only_is_ime_not_ice():
    """MC-05: integrase + relaxase without an MPF module is an IME, never 'ICE'."""
    k, c, rule, _n = d(dict(CHROM, relaxase=1, relaxase_evidence="conjscan"))
    assert (k, c, rule) == ("IME", "strong", "R5 relaxase_no_mpf")
    assert d(dict(CHROM, relaxase=1, relaxase_evidence="term"))[:2] == ("IME", "provisional")


def test_score_only_plasmid_is_labelled_and_not_plasmid():
    """MC-06: a geNomad plasmid score >= cutoff without a plasmid replication gene is 'plasmid-like (score only)';
    the island integrase marker is reported, not counted."""
    so = dict(CHROM, genomad_plasmid_score=0.95, genomad_chromosome_score=0.03, n_plasmid_markers=0,
              n_plasmid_markers_integrase=1)
    k, c, rule, notes = d(so)
    assert (k, c, rule) == ("plasmid_score_only", "provisional", "R6 genomad_plasmid_score_only")
    assert "integrase" in notes[0] and caa.CLASS_LABEL[k] == "plasmid-like (score only)"
    assert d(dict(so, rep_gene=1))[:2] == ("plasmid", "strong")
    assert d(dict(so, plasmid_hallmark_nonconj=1))[:2] == ("plasmid", "strong")
    assert d(dict(CHROM, rep_gene=1))[0] == "other"        # Rep but plasmid score < chromosome score
    assert d(dict(CHROM, rep_gene=1, genomad_plasmid_score=0.5, genomad_chromosome_score=0.4))[:2] == \
        ("plasmid", "provisional")


def test_other_is_provisional_without_positive_evidence():
    """MC-07: absence of a module is not strong evidence; 'other' is strong only when geNomad is confidently
    chromosome AND >= 50% of genes are annotated."""
    assert d(dict(CHROM, n_genes=20))[:2] == ("other", "provisional")
    assert d(dict(CHROM, annotation_coverage=0.8))[:2] == ("other", "strong")
    assert d(dict(CHROM, annotation_coverage=0.8, genomad_chromosome_score=0.6, genomad_plasmid_score=0.2,
                  genomad_virus_score=0.2))[:2] == ("other", "provisional")


def test_missing_genomad_record_is_unclassified():
    """MC-11: an island without a geNomad record is 'unclassified' (R0), not 'other', and is not a tested class."""
    k, c, rule, _n = d(dict(has_genomad=0))
    assert (k, c, rule) == ("unclassified", "", "R0 no_genomad_record")
    assert "unclassified" not in caa.TESTED_CLASSES
    assert any(r == "R0" for r, _k, _t in caa.rule_text(T))


def test_min_plasmid_hallmark_zero_disables_hallmarks():
    """MC-21: --min-plasmid-hallmark 0 means 'hallmarks not used', never 'every island has a plasmid module'."""
    row = dict(CHROM, genomad_plasmid_score=0.95, genomad_chromosome_score=0.03, plasmid_hallmark_nonconj=0)
    assert caa.derive_flags(row, dict(T, min_plasmid_hallmark=0))["plasmid_module"] == 0
    assert caa.derive_flags(dict(row, plasmid_hallmark_nonconj=3), dict(T, min_plasmid_hallmark=0))["plasmid_module"] == 0
    assert caa.derive_flags(dict(row, rep_gene=1), dict(T, min_plasmid_hallmark=0))["plasmid_module"] == 1
    assert caa.derive_flags(dict(row, plasmid_hallmark_nonconj=1), T)["plasmid_module"] == 1
    assert d(dict(VIRUS, virion_module=1), min_plasmid_hallmark=0)[0] == "virus"
    p = subprocess.run([sys.executable, caa.__file__, "--island-calls", "x", "--min-plasmid-hallmark", "-1"],
                       capture_output=True, text=True)
    assert p.returncode == 2 and "min-plasmid-hallmark" in p.stderr


def test_module_negative_virus_confidence_depends_on_domain():
    """MC-09 and bacterial-compatibility row (L452): R4 stays provisional for archaea; for bacteria >= 2 tools agree
    -> strong."""
    r4 = dict(VIRUS, virus_hallmark=2, checkv_viral_genes=4, checkv_host_genes=1, vs2_max_score=0.9)
    assert d(r4, domain="A")[:3] == ("virus", "provisional", "R4 viral_signal_no_module")
    assert d(r4, domain="B")[:2] == ("virus", "strong")
    assert d(dict(r4, checkv_viral_genes="", vs2_max_score=""), domain="B")[:2] == ("virus", "provisional")
    a = dict((r, t) for r, _k, t in caa.rule_text(dict(T, domain="A")))["R4"]
    b = dict((r, t) for r, _k, t in caa.rule_text(dict(T, domain="B")))["R4"]
    assert "archaeal" in a and "archaeal" not in b


def test_provirus_region_counts_as_genomad_viral_corroboration():
    """MC-22: a geNomad provirus region inside the island corroborates viral calls (R1/R4)."""
    row = dict(CHROM, virion_module=1, genomad_provirus=1)
    f = caa.derive_flags(row, T)
    assert f["genomad_viral"] == 1 and f["n_corroborations"] == 1
    assert d(row)[:2] == ("virus", "strong")
    assert d(dict(row, genomad_provirus=0))[:2] == ("virus", "provisional")


def test_rule_order_and_classes_documented():
    """MC-10, MC-11: every class the code can emit is documented by exactly the rules RULE text lists."""
    emitted = {k for _r, k, _t in caa.RULES}
    assert emitted == set(caa.CLASS_ORDER)
    assert [r for r, _k, _t in caa.RULES] == ["R0", "R1a", "R1b", "R2", "R3", "R4", "R5", "R6", "R7"]


def test_score_only_islands_are_not_exported_as_plasmids(tmp_path):
    """MC-06: score-only plasmid-like islands go to their own FASTA, never into sequences/islands_plasmid.fna."""
    import pandas as pd
    cls = pd.DataFrame({"island_uid": ["G1__a", "G2__b", "G3__c"], "mge_class": ["plasmid", "plasmid_score_only", "virus"],
                        "mge_confidence": ["strong", "provisional", "strong"],
                        "decision_rule": ["R3 plasmid_module", "R6 score_only", "R1b virion_module"]})
    caa.export_class_fasta(cls, {"G1__a": "ACGT", "G2__b": "GGCC", "G3__c": "TTAA"}, str(tmp_path))
    pl = open(tmp_path / "sequences" / "islands_plasmid.fna").read()
    so = open(tmp_path / "sequences" / "islands_plasmid_score_only.fna").read()
    assert ">G1__a " in pl and "G2__b" not in pl
    assert ">G2__b mge_class=plasmid_score_only confidence=provisional rule=R6" in so


def test_legacy_fasta_headers_match_legacy_keys(tmp_path):
    """MC-06, MC-19: with --legacy-island-ids, June-era FASTA headers ('|' in the island id) are keyed with the same
    safe_island_id rule as the tables, so the per-class FASTA export finds every island."""
    fa = tmp_path / "isl.fna"
    fa.write_text(">G0038_i2__NoNick.56.HYP|DUF11 replicon=x\nACGT\nAC\n>G1__a\nGG\n")
    assert caa.read_island_seqs(str(fa), legacy=True) == {"G0038_i2__NoNick.56.HYP_DUF11": "ACGTAC", "G1__a": "GG"}
    assert "G0038_i2__NoNick.56.HYP|DUF11" in caa.read_island_seqs(str(fa))
