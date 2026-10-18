"""Re-classification of the June 2026 run (76 islands, 73 genomes) with the fixed classifier (leaf 'mge').

The three must-fix tests are black-box: they run the script named by MGE_CLASSIFIER (default: this repository's
bin/classify_and_analyze_islands.py) with options the baseline script also accepts, and check the outputs against
evidence computed independently from the geNomad gene table. With MGE_CLASSIFIER pointing at the baseline script
(git show 7e09a8fce30f:bin/classify_and_analyze_islands.py) they fail; with the fixed script they pass.
"""
import glob
import os
import re

import pandas as pd
import pytest

import classify_and_analyze_islands as caa
from conftest import AGG, CLASSIFIER, JUNE, run_classifier

def _tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def full_run(june_ws, tmp_path_factory):
    """One run of MGE_CLASSIFIER with figures, using only options the baseline script accepts."""
    out = tmp_path_factory.mktemp("june_full")
    run_classifier(june_ws, out, ["--with-figures"])
    cls = _tsv(os.path.join(out, "island_mge_classification.tsv"))
    mp = _tsv(os.path.join(june_ws["mge"], "island_seq_map.tsv"))
    sid = {(a, i): s for s, a, i in zip(mp["new_id"], mp["accession"], mp["island_id"])}
    cls["seq"] = [sid[(a, i)] for a, i in zip(cls["accession"], cls["island_id"])]
    return {"out": str(out), "cls": cls}


def test_no_phage_plasmid_call_rests_on_rad3_or_parb(full_run, gene_evidence):
    """MC-00 (must-fix): no island is phage_plasmid without a plasmid hallmark or plasmid-specific Rep gene; in the
    June run the 12 baseline phage_plasmid calls had only Rad3 'DNA repair' (11) or ParB-like nuclease (1) genes."""
    pp = full_run["cls"][full_run["cls"]["mge_class"] == "phage_plasmid"]
    bad = [s for s in pp["seq"] if gene_evidence.get(s, {}).get("plasmid_hallmarks", 0) == 0
           and gene_evidence.get(s, {}).get("rep_genes", 0) == 0]
    assert bad == [], "%d phage_plasmid call(s) without plasmid replication evidence: %s" % (len(bad), bad)
    rad3 = [s for s, e in gene_evidence.items() if e["rad3_or_parb"]]
    assert len(rad3) >= 12
    assert not set(rad3) & set(pp["seq"])


def test_score_only_plasmid_calls_are_not_plasmid(full_run, gene_evidence):
    """MC-06 (must-fix): an island whose only plasmid evidence is geNomad's score (no plasmid hallmark, no Rep gene;
    23 of the 24 June 'plasmid' calls) is not called 'plasmid'; the fixed classifier labels it
    'plasmid-like (score only)'."""
    cls = full_run["cls"]
    agg = _tsv(AGG).set_index("seq_name")
    score_only = [s for s in cls["seq"] if float(agg.at[s, "plasmid_score"]) >= 0.7
                  and gene_evidence.get(s, {}).get("plasmid_hallmarks", 0) == 0
                  and gene_evidence.get(s, {}).get("rep_genes", 0) == 0]
    assert len(score_only) == 23
    called = cls[cls["seq"].isin(score_only)]
    assert (called["mge_class"] != "plasmid").all(), called["mge_class"].value_counts().to_dict()
    plasmid = cls[cls["mge_class"] == "plasmid"]
    assert all(gene_evidence[s]["plasmid_hallmarks"] or gene_evidence[s]["rep_genes"] for s in plasmid["seq"])
    if "mge_class_label" in cls.columns:
        assert set(called["mge_class"]) == {"plasmid_score_only"}
        assert set(called["mge_class_label"]) == {"plasmid-like (score only)"}


def _calibrated_claims(text):
    return re.findall(r"(?<![Uu]n)calibrated\b[^.\n]{0,40}", text)


def test_scores_not_described_as_calibrated(full_run):
    """MC-08 (must-fix): geNomad ran uncalibrated (fdr = NA in every summary row), so neither the criteria document,
    the figures nor the script's own help call the scores 'calibrated'."""
    for t in ("island_seqs.renamed_plasmid_summary.tsv", "island_seqs.renamed_virus_summary.tsv"):
        fdr = _tsv(os.path.join(JUNE, "results", "mge", "genomad", "island_seqs.renamed_summary", t))["fdr"]
        assert set(fdr) == {"NA"}
    doc = open(os.path.join(full_run["out"], "classification_criteria.md")).read()
    assert _calibrated_claims(doc) == [], _calibrated_claims(doc)
    svgs = glob.glob(os.path.join(full_run["out"], "*.svg"))
    assert len(svgs) >= 10
    claims = {os.path.basename(f): _calibrated_claims(open(f).read()) for f in svgs}
    assert {k: v for k, v in claims.items() if v} == {}
    import subprocess, sys
    h = subprocess.run([sys.executable, CLASSIFIER, "--help"], capture_output=True, text=True).stdout
    assert _calibrated_claims(h) == [], _calibrated_claims(h)


def test_june_reclassification_counts(june_run):
    """MC-00, MC-01, MC-03, MC-06, MC-07: June calls move as the audit predicts: phage_plasmid 12 -> 0 (the 12
    become strong viruses), plasmid 24 -> 0 (23 score-only, T262_i2 with a BREX hallmark -> other), 'other' is
    provisional."""
    cls = june_run["cls"]
    got = cls.groupby(["mge_class", "mge_confidence"]).size().to_dict()
    assert got == {("virus", "strong"): 26, ("virus", "provisional"): 3, ("plasmid_score_only", "provisional"): 23,
                   ("other", "provisional"): 24}, got
    old = pd.read_csv(os.path.join(JUNE, "results", "island_mge_analysis", "island_mge_classification.tsv"), sep="\t",
                      dtype=str, keep_default_na=False)
    old["island_id"] = old["island_id"].str.replace("|", "+", regex=False)
    m = cls.merge(old, on=["accession", "island_id"], suffixes=("", "_june"))
    assert len(m) == 76
    assert set(m.loc[m["mge_class_june"] == "phage_plasmid", "mge_class"]) == {"virus"}
    assert set(m.loc[m["mge_class_june"] == "phage_plasmid", "mge_confidence"]) == {"strong"}
    assert set(m.loc[m["decision_rule_june"].str.startswith("R6"), "mge_class"]) == {"plasmid_score_only"}
    t262 = cls[cls["accession"] == "T262_i2"].iloc[0]
    assert (t262["mge_class"], t262["plasmid_hallmark"], t262["plasmid_hallmark_nonconj"]) == ("other", "1", "0")
    assert "not counted: brex" in t262["plasmid_hallmark_annotations"]


def test_score_only_marker_is_the_integrase(june_run):
    """MC-06: in 20 of 23 score-only islands the only plasmid-specific geNomad marker lies on the island integrase,
    which is reported and never counted as plasmid evidence."""
    so = june_run["cls"][june_run["cls"]["mge_class"] == "plasmid_score_only"]
    n = ((so["n_plasmid_markers"] == "0") & (so["n_plasmid_markers_integrase"] == "1")).sum()
    assert n == 20
    assert (so["genomad_plasmid_n_hallmarks"] == "0").all() and set(so["genomad_plasmid_marker_enrichment"]) >= {"1.7129"}
    assert (june_run["cls"]["integrase_genes"] != "").all()


def test_provenance_reproduces_every_call(june_run):
    """MC-10: the table records every decision variable; re-deriving each call from it gives the recorded class,
    confidence and rule; genomad_call is blank unless geNomad is confident; 'conjugation' is split."""
    cls = june_run["cls"]
    for col in ("capsid", "terminase", "portal", "tail", "virion_full", "conj_full", "relaxase", "cv_viral",
                "vs2_viral", "genomad_viral", "n_corroborations", "plasmid_module", "plasmid_support", "genomad_argmax",
                "genomad_confident", "annotation_coverage"):
        assert col in cls.columns, col
    assert "conjugation" not in cls.columns
    thr = caa.read_parameters(os.path.join(june_run["out"], "classification_parameters.tsv"))
    assert caa.reproduce_check(cls, thr) == []
    nc = cls[cls["genomad_confident"] == "0"]
    assert len(nc) > 0 and (nc["genomad_call"] == "").all() and (nc["genomad_argmax"] != "").all()
    # negative control: remove the three corroborations of a tail-less R1b virus -> the recorded 'strong' must no
    # longer reproduce
    i = cls.index[(cls["decision_rule"] == "R1b virion_module") & (cls["tail"] == "0")][0]
    tamper = cls.copy()
    tamper.loc[i, ["checkv_viral_genes", "vs2_max_score", "genomad_provirus"]] = ["", "", "0"]
    tamper.loc[i, ["genomad_virus_score", "genomad_chromosome_score"]] = ["0.3", "0.6"]
    errs = caa.reproduce_check(tamper, thr)
    assert any("strong" in e and "provisional" in e for e in errs), errs
    doc = open(os.path.join(june_run["out"], "classification_criteria.md")).read()
    assert "76/76 reproduced" in doc


def test_genomad_proviruses_are_used(june_run):
    """MC-22: geNomad's provirus regions (isl000056, isl000058, isl000061) are ingested as viral corroboration."""
    cls = june_run["cls"].set_index("genomad_seq_name")
    for s in ("isl000056", "isl000058", "isl000061"):
        assert cls.at[s, "genomad_provirus"] == "1" and cls.at[s, "genomad_provirus_regions"]
        assert float(cls.at[s, "genomad_provirus_fraction"]) > 0.9
    assert (june_run["cls"]["genomad_provirus"] == "1").sum() == 3


def test_no_non_mobilizable_claims(june_run):
    """MC-16: absence of relaxase hits is reported as 'no relaxase detected' with what was searched, never as
    'non-mobilizable'."""
    txt = "".join(open(f).read() for f in glob.glob(os.path.join(june_run["out"], "*.tsv")) +
                  glob.glob(os.path.join(june_run["out"], "*.md")))
    assert "non-mobilizable" not in txt.replace("never asserts 'non-mobilizable'", "")
    so = _tsv(os.path.join(june_run["out"], "plasmid_score_only_islands.tsv"))
    assert set(so["mobility"]) == {"no relaxase detected"}
    assert set(june_run["cls"]["conjugation_search"]) == {"geNomad CONJscan annotations"}
