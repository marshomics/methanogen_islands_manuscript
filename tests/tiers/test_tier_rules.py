"""Mechanism categories and evidence tiers of bin/classify_and_analyze_islands.py (TIER_RULES, decide_tier).

Every rule is shown to fire on a synthetic island that meets it and not on its nearest miss; the selection order;
the rule table as the single statement of the criteria; archaeal evidence used for --domain A only; one protein one
gene when Prokka genes (TIGER Pfam, archaeal screens) and geNomad genes describe the same protein.
"""
import random

import pytest

import classify_and_analyze_islands as caa

BASE = dict(virion=False, virion_full=False, tools=0, checkv_ok=False, element=True, viral_signal=False, rep=False,
            replicon=False, rep_line=False, extra_copy=False, p_ge_c=False, p_gt_c=False, homology=False,
            relaxase=False, relaxase_kinds=set(), t4cp=False, virb4=False, n_mpf=0, screened=True,
            genomad_plasmid_confident=False, archaea=False, mode="geNomad", boundaries_inferred=False)
RULE = {rid: (cat, tier) for rid, cat, tier, _t in caa.TIER_RULES}


def E(**kw):
    e = dict(BASE)
    e.update(kw)
    return e


def call(**kw):
    cat, tier, rule, sec, flags = caa.decide_tier(E(**kw))
    return cat, tier, rule


VIRION_FULL = dict(virion=True, virion_full=True)
REPLICON = dict(rep=True, replicon=True, rep_line=True)


def test_phage_plasmid_tiers_and_nearest_misses():
    assert call(**VIRION_FULL, **REPLICON, p_ge_c=True) == ("phage_plasmid", 1, "PP1")
    assert call(virion=True, tools=1, **REPLICON, p_ge_c=True) == ("phage_plasmid", 1, "PP1")   # corroborated
    assert call(**VIRION_FULL, **REPLICON) == ("phage_plasmid", 2, "PP2")                     # no plasmid support
    assert call(virion=True, **REPLICON, p_ge_c=True) == ("phage_plasmid", 2, "PP2")          # incomplete, no tool
    assert call(virion=True, rep=True, rep_line=True, p_ge_c=True) == ("phage_plasmid", 2, "PP2")
    # a single replication gene without plasmid support is not a phage-plasmid: provirus wins the tie with IP2
    assert call(virion=True, rep=True, rep_line=True)[:2] == ("provirus", 2)


def test_provirus_tiers_and_nearest_misses():
    pv1 = dict(**VIRION_FULL, tools=1, checkv_ok=True, element=True)
    assert call(**pv1) == ("provirus", 1, "PV1")
    for miss in (dict(virion_full=False), dict(tools=0), dict(checkv_ok=False), dict(element=False)):
        assert call(**dict(pv1, **miss)) == ("provirus", 2, "PV2"), miss
    assert call(viral_signal=True) == ("provirus", 3, "PV3")
    assert call() == ("unclassified", "", "U")


def test_integrated_plasmid_tiers_and_nearest_misses():
    ip1 = dict(**REPLICON, p_ge_c=True, p_gt_c=True, homology=True, element=True)
    assert call(**ip1) == ("integrated_plasmid", 1, "IP1")
    for miss in (dict(p_gt_c=False), dict(homology=False), dict(element=False), dict(replicon=False)):
        assert call(**dict(ip1, **miss)) == ("integrated_plasmid", 2, "IP2"), miss
    assert call(rep_line=True) == ("integrated_plasmid", 2, "IP2")          # a non-conjugative plasmid hallmark
    assert call(extra_copy=True) == ("integrated_plasmid", 3, "IP3")
    assert call(extra_copy=True, **REPLICON)[2] == "IP2"                    # the extra copy is then not the basis


def test_ice_and_ime_tiers_and_nearest_misses():
    ice1 = dict(n_mpf=3, t4cp=True, virb4=True, relaxase=True, relaxase_kinds={"conjscan"})
    assert call(**ice1) == ("ICE", 1, "ICE1")
    assert call(**dict(ice1, virb4=False)) == ("ICE", 2, "ICE2")
    assert call(**dict(ice1, n_mpf=2)) == ("ICE", 2, "ICE2")
    assert call(n_mpf=2, t4cp=True) == ("ICE", 2, "ICE2")
    assert call(n_mpf=2) == ("ICE", 3, "ICE3")
    assert call(n_mpf=1, relaxase=True, relaxase_kinds={"conjscan"}) == ("IME", 1, "IME1")
    assert call(relaxase=True, relaxase_kinds={"accession"}) == ("IME", 2, "IME2")
    assert call(relaxase=True, relaxase_kinds={"tiger_pfam"}) == ("IME", 2, "IME2")
    assert call(relaxase=True, relaxase_kinds={"term"}) == ("IME", 3, "IME3")
    assert call(n_mpf=1) == ("unclassified", "", "U")                       # one MPF component is no module


def test_score_only_and_not_screened():
    cat, tier, rule, sec, flags = caa.decide_tier(E(genomad_plasmid_confident=True))
    assert (cat, tier, rule) == ("unclassified", "", "U") and "plasmid_score_only" in flags
    assert caa.decide_tier(E(screened=False, **VIRION_FULL))[:3] == ("not_screened", "", "NS")


def test_selection_best_tier_then_precedence_and_secondary_modules():
    cat, tier, rule, sec, flags = caa.decide_tier(E(virion=True, **REPLICON, p_ge_c=True, p_gt_c=True, homology=True,
                                                    element=False))
    assert (cat, rule) == ("phage_plasmid", "PP2")        # PP2 ties PV2 and IP2 (no element) -> phage_plasmid first
    assert {r for _c, _t, r in sec} == {"PV2", "IP2"}
    cat, tier, rule, sec, flags = caa.decide_tier(E(virion=True, **REPLICON, p_ge_c=True, p_gt_c=True, homology=True,
                                                    element=True))
    assert (cat, rule) == ("integrated_plasmid", "IP1")   # best tier wins: a partial, unsupported virion module is T2
    assert ("phage_plasmid", 2, "PP2") in sec and "multi_module" in flags
    cat, tier, rule, sec, flags = caa.decide_tier(E(virion=True, **REPLICON, p_ge_c=False, p_gt_c=False,
                                                    homology=True, element=True))
    assert (cat, rule) == ("phage_plasmid", "PP2") and ("provirus", 2, "PV2") in sec
    cat, tier, rule, sec, flags = caa.decide_tier(E(n_mpf=2, viral_signal=True))
    assert (cat, rule) == ("ICE", "ICE3") and sec == [("provirus", 3, "PV3")] and "multi_module" in flags
    cat, tier, rule, sec, flags = caa.decide_tier(E(n_mpf=3, t4cp=True, virb4=True, relaxase=True,
                                                    relaxase_kinds={"accession"}, virion=True))
    assert (cat, rule) == ("ICE", "ICE1") and sec == [("provirus", 2, "PV2")]


def test_every_decision_matches_the_rule_table():
    rng = random.Random(0)
    seen = set()
    for _ in range(4000):
        kw = {k: rng.random() < 0.35 for k, v in BASE.items() if isinstance(v, bool) and k not in ("screened",)}
        kw.update(tools=rng.choice((0, 0, 1, 2)), n_mpf=rng.choice((0, 0, 1, 2, 3)), screened=rng.random() < 0.95,
                  relaxase_kinds=set(rng.sample(["conjscan", "accession", "tiger_pfam", "term"], rng.randint(0, 2))))
        cat, tier, rule, sec, flags = caa.decide_tier(E(**kw))
        assert RULE[rule] == (cat, tier)
        assert all(RULE[r] == (c, t) for c, t, r in sec) and cat not in {c for c, _t, _r in sec}
        seen.add(rule)
    assert seen == set(RULE)
    doc = caa.tier_criteria_markdown()
    assert all("| %s | %s |" % (rid, cat) in doc for rid, cat, _t, _x in caa.TIER_RULES)
    assert set(caa.TIER_PRECEDENCE) == {r for r, (c, t) in RULE.items() if t != ""}
    assert {c for c, _t in RULE.values()} == set(caa.TIER_CATEGORIES)


ROW = dict(island_uid="G1__i1", has_genomad=1, genomad_plasmid_score=0.1, genomad_chromosome_score=0.8,
           genomad_virus_score=0.1, genomad_argmax="chromosome", genomad_confident=1, n_corroborations=0,
           source_class="TIGER", site_class="tRNA_site", n_plasmid_markers=0)


def ctx(*prokka, gcoords=(("isl_1", (1, 900)), ("isl_2", (1001, 1600)))):
    return {"ev": caa.empty_evidence(), "gcoords": list(gcoords), "segs": [("c1", 1001, 5000)],
            "prokka": [dict(dict(replicon="c1", category="", pfam_all="", pfam=""), **p) for p in prokka]}


ARCH = {"islands": {"G1__i1": {"status": "searched"}}, "manifest": {"n_references": "386"},
        "hits": {"G1__i1": [dict(gene_id="G1_00001", cluster="C01", protein_type="rolling-circle Rep", credited="1",
                                 outcome="plasmid-specific family", family_class="plasmid_specific")]}}
PARA = {"islands": {"G1__i1": {"status": "searched"}}, "manifest": {},
        "hits": {"G1__i1": [dict(gene_id="G1_00001", cluster="C16", protein_type="Orc1/Cdc6", credited="1",
                                 outcome="extra copy closer to plasmid references", family_class="paralog_prone")]}}
G1 = dict(gene_id="G1_00001", gene_start=1001, gene_end=1900)


def tier_of(domain, archrep=None, arcog=None, c=None, row=ROW):
    thr = dict(caa.DEFAULT_THR, domain=domain)
    e = caa.tier_evidence(row, c or ctx(G1), thr, {}, archrep, arcog)
    return caa.decide_tier(e)[:3], e


def test_archaeal_evidence_changes_the_outcome_for_archaea_only():
    assert tier_of("A", ARCH)[0] == ("integrated_plasmid", 2, "IP2")
    for dom in ("B", "M", "G"):
        (res, e) = tier_of(dom, ARCH)
        assert res == ("unclassified", "", "U") and e["display"]["archaeal_searches"].startswith("not applicable")
    assert tier_of("A", PARA)[0] == ("integrated_plasmid", 3, "IP3")
    assert tier_of("B", PARA)[0] == ("unclassified", "", "U")
    rows = {"G1__i1": [dict(gene_id="G1_00001", arCOG="arCOG06276", tier="plasmid/viral", subsystem="PrimPol")]}
    assert tier_of("A", None, rows)[0][2] == "IP2"
    caspo = {"G1__i1": [dict(gene_id="G1_00001", arCOG="arCOG15271", tier="plasmid/viral", subsystem="Casposon")]}
    assert tier_of("A", None, caspo)[0][2] == "U"                       # casposon PolB is not plasmid replication
    core = {"G1__i1": [dict(gene_id="G1_00001", arCOG="arCOG00467", tier="core", subsystem="Initiation (Orc1/Cdc6)")]}
    (res, e) = tier_of("A", None, core)
    assert res[2] == "U" and "arcog_host_replication(supporting)" in e["display"]["mge_evidence_lines"]
    # IP1 needs homology: for archaea a credited attached-reference gene supplies it
    strong = dict(ROW, genomad_plasmid_score=0.7, genomad_chromosome_score=0.2, genomad_argmax="plasmid")
    c2 = ctx(G1, dict(gene_id="G1_00002", gene_start=2001, gene_end=2600, pfam_all="ParBc"))
    ev = c2["ev"]
    ev["par_genes"].append("isl_2")
    assert tier_of("A", ARCH, c=c2, row=strong)[0] == ("integrated_plasmid", 1, "IP1")
    assert tier_of("B", ARCH, c=ctx(G1, dict(gene_id="G1_00002", gene_start=2001, gene_end=2600)), row=strong)[0][2] == "U"


def test_plasmid_hallmark_needs_plasmid_support():
    """IP2 revision after the validation gate (leaf-T4:V2): a non-conjugative geNomad plasmid hallmark is replication
    evidence only with geNomad plasmid score >= chromosome score (7 of 200 methanogen chromosome windows carried a
    hallmark-flagged radical SAM protein with chromosome-like scores); a Rep gene needs no score support."""
    def with_hallmark():
        c = ctx(G1)
        c["ev"]["plasmid_hallmark_nonconj_genes"].append("isl_1")
        return c
    for dom in ("A", "B"):
        assert tier_of(dom, c=with_hallmark())[0] == ("unclassified", "", "U")          # ROW: plasmid 0.1 < 0.8
        supported = dict(ROW, genomad_plasmid_score=0.5, genomad_chromosome_score=0.4)
        assert tier_of(dom, c=with_hallmark(), row=supported)[0] == ("integrated_plasmid", 2, "IP2")
        equal = dict(ROW, genomad_plasmid_score=0.45, genomad_chromosome_score=0.45)
        assert tier_of(dom, c=with_hallmark(), row=equal)[0] == ("integrated_plasmid", 2, "IP2")
        c = ctx(G1)
        c["ev"]["rep_genes"].append("isl_1")
        assert tier_of(dom, c=c)[0] == ("integrated_plasmid", 2, "IP2")                  # a Rep gene: no support needed
    (res, e) = tier_of("B", c=with_hallmark())
    assert "plasmid_hallmark" in e["display"]["mge_evidence_lines"]                       # still reported


PFAM = {"Phage_capsid": "PF05065", "Terminase_6": "PF03237", "Phage_portal": "PF04860", "Rep_3": "PF01051"}


def test_tiger_pfam_genes_map_onto_genomad_genes():
    thr = dict(caa.DEFAULT_THR, domain="B")
    # Prokka capsid gene on geNomad gene isl_1, terminase on isl_2: a virion module of two distinct genes
    c = ctx(dict(G1, pfam_all="Phage_capsid"), dict(gene_id="G1_00002", gene_start=2001, gene_end=2600,
                                                     pfam_all="Terminase_6"))
    e = caa.tier_evidence(ROW, c, thr, PFAM)
    assert e["virion"] and e["display"]["tier_virion_genes"] == "isl_1;isl_2"
    # the same protein typed capsid by TIGER Pfam and terminase by geNomad is ONE gene: no virion module
    c = ctx(dict(G1, pfam_all="Phage_capsid"))
    c["ev"]["terminase_large_genes"].append("isl_1")
    e = caa.tier_evidence(ROW, c, thr, PFAM)
    assert not e["virion"] and e["display"]["tier_virion_genes"] == "isl_1"
    # a Prokka gene without a geNomad counterpart keeps its own key; the island integrase is never module evidence
    c = ctx(dict(G1, pfam_all="Rep_3"), gcoords=())
    e = caa.tier_evidence(ROW, c, thr, PFAM)
    assert e["rep"] and e["display"]["tier_rep_genes"] == "prokka:G1_00001(tiger_pfam)"
    c = ctx(dict(G1, pfam_all="Rep_3", category="integrase"))
    assert not caa.tier_evidence(ROW, c, thr, PFAM)["rep"]


def test_tiger_pfam_table_is_tigers_pfam_release():
    m = caa.load_tiger_pfam_map()
    assert len(m) == 12273 and m["Phage_capsid"] == "PF05065" and m["ParBc"] == "PF02195"
