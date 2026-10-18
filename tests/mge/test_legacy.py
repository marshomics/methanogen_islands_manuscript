"""Legacy bin/classify_islands.py (leaf 'mge'): it shares the fixed module detection and rules by import.

Black-box like test_june_regression.py: the environment variable MGE_LEGACY selects the script (e.g. the baseline
extracted with git show) to show that the MC-00 test fails on the baseline legacy classifier.
"""
import os
import subprocess
import sys

import pandas as pd
import pytest

from conftest import LEGACY, REPO, supports


def _tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def legacy_run(june_ws, tmp_path_factory):
    out = tmp_path_factory.mktemp("legacy") / "island_mge_classification.tsv"
    args = [sys.executable, LEGACY, "--genomad-dir", os.path.join(june_ws["mge"], "genomad"),
            "--map", os.path.join(june_ws["mge"], "island_seq_map.tsv"), "--checkv", june_ws["checkv"],
            "--virsorter", june_ws["vs2"], "--island-calls", june_ws["calls"], "--out", str(out)]
    if supports(LEGACY, "--island-genes"):
        args += ["--island-genes", june_ws["genes"], "--domain", "A"]
    p = subprocess.run(args, capture_output=True, text=True, cwd=REPO)
    assert p.returncode == 0, p.stderr[-3000:]
    tab = _tsv(out)
    mp = _tsv(os.path.join(june_ws["mge"], "island_seq_map.tsv"))
    sid = {(a, i): s for s, a, i in zip(mp["new_id"], mp["accession"], mp["island_id"])}
    tab["seq"] = [sid[(a, i)] for a, i in zip(tab["accession"], tab["island_id"])]
    return {"tab": tab, "proc": p}


def test_legacy_phage_plasmid_needs_plasmid_replication_evidence(legacy_run, gene_evidence):
    """MC-00, MC-24: the legacy classifier no longer calls phage_plasmid from Rad3 'DNA repair' or ParB-like
    nuclease genes (its own 'repa'/'para' substring lexicon produced the same artefact)."""
    pp = legacy_run["tab"][legacy_run["tab"]["mge_class"] == "phage_plasmid"]
    bad = [s for s in pp["seq"] if not (gene_evidence[s]["plasmid_hallmarks"] or gene_evidence[s]["rep_genes"])]
    assert bad == [], "%d legacy phage_plasmid call(s) without plasmid replication evidence: %s" % (len(bad), bad)


def test_legacy_matches_main_classifier(legacy_run, june_run):
    """MC-24: the legacy and the pipeline classifier give identical calls (one rule set, two entry points), and the
    legacy script says it is superseded."""
    a = legacy_run["tab"].set_index(["accession", "island_id"])[["mge_class", "mge_confidence", "decision_rule"]]
    b = june_run["cls"].set_index(["accession", "island_id"])[["mge_class", "mge_confidence", "decision_rule"]]
    assert len(a) == len(b) == 76
    pd.testing.assert_frame_equal(a.sort_index(), b.sort_index())
    assert "superseded by classify_and_analyze_islands.py" in legacy_run["proc"].stderr
    assert {"has_capsid", "plasmid_rep", "plasmid_par", "t4ss"} <= set(legacy_run["tab"].columns)


def test_legacy_has_no_substring_lexicon():
    """MC-00, MC-24: the legacy script carries no keyword lexicon of its own (the 'repa'/'para' tuples are gone);
    module detection is imported from classify_and_analyze_islands.py."""
    src = open(os.path.join(REPO, "bin", "classify_islands.py")).read()
    assert '"repa"' not in src and '"para"' not in src and "REP = (" not in src
    assert "import classify_and_analyze_islands as caa" in src
    p = subprocess.run([sys.executable, os.path.join(REPO, "bin", "classify_islands.py"), "--selftest"],
                       capture_output=True, text=True, cwd=REPO)
    assert p.returncode == 0 and "SELFTEST (legacy wrapper) PASS" in p.stdout, p.stdout + p.stderr
