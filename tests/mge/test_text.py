"""Text and figures derived from the run's thresholds, method, score type and domain (leaf 'mge')."""
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import classify_and_analyze_islands as caa
from conftest import CLASSIFIER, REPO


@pytest.fixture
def captured(monkeypatch):
    figs = {}

    def fake_save(fig, outdir, name):
        figs[name] = fig
    monkeypatch.setattr(caa, "save", fake_save)
    return figs


def _df(n=9):
    rng = np.random.default_rng(0)
    return pd.DataFrame({"mge_class": ["virus", "other", "plasmid_score_only"] * (n // 3),
                         "mge_confidence": ["strong", "provisional", "provisional"] * (n // 3),
                         "genomad_virus_score": rng.uniform(0, 1, n), "genomad_plasmid_score": rng.uniform(0, 1, n),
                         "genomad_chromosome_score": rng.uniform(0, 1, n), "length_bp": rng.integers(5000, 50000, n)})


def test_decision_space_cutoff_follows_threshold(captured):
    """MC-09, MC-08: the decision-space figure draws and names the run's genomad_min_score (not a hard-coded 0.7) and
    says whether the scores are raw or calibrated."""
    thr = dict(caa.DEFAULT_THR, genomad_min_score=0.85)
    caa.plot_score_decision_space(_df(), "unused", thr, "raw aggregated score (uncalibrated)")
    ax = captured["fig_17_score_decision_space"].axes[0]
    assert "cutoff 0.85" in ax.get_title() and "geNomad raw aggregated scores" in ax.get_title()
    xs = {round(float(x), 3) for ln in ax.lines for x in ln.get_xdata()}
    ys = {round(float(y), 3) for ln in ax.lines for y in ln.get_ydata()}
    assert 0.85 in xs and 0.85 in ys and 0.7 not in xs | ys
    caa.plot_score_decision_space(_df(), "unused", thr, "calibrated score (geNomad score calibration; FDR reported)")
    assert "geNomad calibrated scores" in captured["fig_17_score_decision_space"].axes[0].get_title()


def test_composition_title_names_the_method(captured):
    """MC-09: the composition figure names the classification method actually used instead of always '(geNomad)'."""
    caa.plot_class_composition(_df(), "unused", "annotation_fallback")
    t = captured["fig_01_class_composition"].axes[0].get_title()
    assert "annotation_fallback" in t and "geNomad" not in t
    caa.plot_class_composition(_df(), "unused", "geNomad")
    assert "(geNomad)" in captured["fig_01_class_composition"].axes[0].get_title()


def test_criteria_text_follows_domain(june_run, tmp_path):
    """MC-09 and bacterial-compatibility rows (L452, L1689): the criteria document states the input domain; archaeal
    caveats appear only for archaea, bacteria get their own R4 rule (strong with >= 2 tools) and caveat, and codes
    4/25 are checked against geNomad's predicted genetic code."""
    cls = june_run["cls"]
    txt = {}
    for dom in ("A", "B", "M"):
        d = tmp_path / dom
        d.mkdir()
        caa.write_criteria_doc(str(d), dict(caa.DEFAULT_THR, domain=dom), "geNomad", cls,
                               "raw aggregated score (uncalibrated)", {}, len(cls), {"11"})
        txt[dom] = open(d / "classification_criteria.md").read()
    assert "input domain: **A (archaea)**" in txt["A"]
    assert "archaeal viruses and plasmids are under-represented" in txt["A"]
    assert "Always provisional for archaeal input" in txt["A"]
    for dom in ("B", "M"):
        assert "archaeal virus" not in txt[dom] and "under-represented" not in txt[dom]
        assert "Always provisional for archaeal input" not in txt[dom]
        assert "Bacterial input" in txt[dom] and "STRONG if >= 2 tools corroborate" in txt[dom]
    assert "input domain: **B (bacteria)**" in txt["B"]
    assert "the domain implies code 4; geNomad predicted genes with code(s) 11. Gene-based modules may be " \
           "incomplete." in txt["M"]


def test_domain_default_is_announced(june_ws, tmp_path):
    """MC-09: without --domain the classifier says that it assumes archaea (run_pipeline.sh should pass -t)."""
    args = [sys.executable, CLASSIFIER, "--island-calls", june_ws["calls"], "--genomad-dir", june_ws["mge"],
            "--island-genes", june_ws["genes"], "--outdir", str(tmp_path / "o"), "--no-figures", "--legacy-island-ids"]
    p = subprocess.run(args, capture_output=True, text=True, cwd=REPO)
    assert p.returncode == 0, p.stderr[-2000:]
    assert "--domain not given" in p.stderr and "archaea" in p.stderr
