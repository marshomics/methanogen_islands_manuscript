"""Readers behind the signature detectors: figure recording (tools/figprobe.py), the fig_def_07 judge, and the
extra-analysis detectors' helpers (tools/ea_signatures.py)."""
import json
import os
import subprocess
import sys
import textwrap

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import ea_signatures as E  # noqa: E402
import signatures as S  # noqa: E402

LEG = [("enriched on islands (q<0.05, OR>1)", "#cc3311"), ("depleted on islands (q<0.05, OR<1)", "#0077bb"),
       ("not significant", "#bbbbbb")]
ENR = pd.DataFrame([("A", "3.0", "0.01"), ("B", "0.2", "0.01"), ("C", "1.1", "0.6")],
                   columns=["subtype", "odds_ratio", "q_BH"])
TITLE_KEY = "Which defense systems are island-associated\n(red = enriched on islands, q<0.05)"


def _rec(bars, legend=None, title=""):
    return {"title": title, "xlabel": "", "yticks": [float(i) for i in range(len(bars))],
            "yticklabels": [b[0] for b in bars], "legend": [x for x, _ in (legend or [])],
            "legend_colors": [c for _, c in (legend or [])],
            "bars": [{"x": 0.0, "y": i - 0.4, "w": 1.0, "h": 0.8, "color": c} for i, (_, c) in enumerate(bars)]}


def test_fig07_legend_colours_matching_the_table_are_absent():
    r = S.judge_fig07_record(_rec([("A", "#cc3311"), ("B", "#0077bb"), ("C", "#bbbbbb")], LEG), ENR)
    assert r.state == S.ABSENT, r


def test_fig07_depleted_subtype_in_enriched_colour_is_detected():
    r = S.judge_fig07_record(_rec([("A", "#cc3311"), ("B", "#cc3311"), ("C", "#bbbbbb")], LEG), ENR)
    assert r.state == S.DETECTED and r.numbers["wrong"] == ["B"], r


def test_fig07_significant_subtype_drawn_not_significant_is_detected():
    r = S.judge_fig07_record(_rec([("A", "#bbbbbb"), ("B", "#0077bb"), ("C", "#bbbbbb")], LEG), ENR)
    assert r.state == S.DETECTED and r.numbers["wrong"] == ["A"], r


def test_fig07_title_colour_key():
    good = S.judge_fig07_record(_rec([("A", "#ee6677"), ("B", "#4477aa"), ("C", "#4477aa")], title=TITLE_KEY), ENR)
    bad = S.judge_fig07_record(_rec([("A", "#ee6677"), ("B", "#ee6677"), ("C", "#4477aa")], title=TITLE_KEY), ENR)
    missed = S.judge_fig07_record(_rec([("A", "#4477aa"), ("B", "#4477aa"), ("C", "#4477aa")], title=TITLE_KEY), ENR)
    assert good.state == S.ABSENT, good
    assert bad.state == S.DETECTED and bad.numbers["wrong"] == ["B"], bad          # the June defect (DC-03)
    assert missed.state == S.DETECTED and missed.numbers["wrong"] == ["A"], missed  # enriched but not drawn red


def test_fig07_without_colour_semantics_is_not_measurable():
    assert S.judge_fig07_record(_rec([("A", "#ee6677")], title="Subtypes"), ENR).state == S.NOT_MEASURABLE


def test_figprobe_follows_atomic_rename_and_passes_exit_status(tmp_path):
    script = tmp_path / "s.py"
    script.write_text(textwrap.dedent('''
        import os, sys, tempfile
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        out = sys.argv[1]
        fig, ax = plt.subplots()
        ax.bar([0, 1], [1, 2], color=["#ff0000", "#00ff00"])
        ax.set_title("T1")
        for ext in ("png", "svg"):
            fd, tmp = tempfile.mkstemp(prefix=".tmp_", suffix="." + ext, dir=out)
            os.close(fd)
            fig.savefig(tmp, format=ext)
            os.replace(tmp, os.path.join(out, "fig_a." + ext))
        fig2, ax2 = plt.subplots()
        ax2.set_title("T2")
        ax2.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#0000ff", label="L")])
        fig2.savefig(os.path.join(out, "fig_b.png"))
        sys.exit(3)
    '''))
    out = tmp_path / "o"
    out.mkdir()
    rec_path = tmp_path / "rec.json"
    p = subprocess.run([sys.executable, os.path.join(REPO, "tools", "figprobe.py"), str(rec_path), str(script), str(out)],
                       capture_output=True, text=True)
    assert p.returncode == 3, p.stderr
    rec = json.load(open(rec_path))
    assert sorted(rec) == ["fig_a", "fig_b"]
    a = rec["fig_a"]["axes"][0]
    assert a["title"] == "T1" and [b["color"] for b in a["bars"]] == ["#ff0000", "#00ff00"]
    assert rec["fig_b"]["axes"][0]["legend"] == ["L"] and rec["fig_b"]["axes"][0]["legend_colors"] == ["#0000ff"]


def test_bh_matches_statsmodels_and_the_audit_example():
    from statsmodels.stats.multitest import multipletests
    rng = np.random.default_rng(0)
    for _ in range(25):
        p = np.round(rng.uniform(0, 1, rng.integers(1, 30)) ** 2, 3)
        assert np.allclose(E.bh(p), multipletests(p, method="fdr_bh")[1])
    p = np.array([0.004, 0.0045, 0.03, 0.031, 0.032, 0.5, 0.7, 0.9, 1, 1])  # EA-14: ties and the step-up minimum
    assert np.allclose(E.bh(p)[:5], [0.0225, 0.0225, 0.064, 0.064, 0.064])


def test_is_literal_separates_fixed_text_from_formatted_text():
    src = 'x = 3\nprint("FINDING: calls concentrate in the source clade")\nprint(f"source {x}% (n={x}) vs other")\n'
    lits = E.literals(src)
    assert E.is_literal("FINDING: calls concentrate in the source clade", lits)
    assert not E.is_literal("source 3% (n=3) vs other", lits)


def test_count_preserving_null_exact_small_cases():
    # one stratum, two genomes with two islands each, labels {a, a, b, b}: P(a genome carries a and b) = 4/6
    counts = pd.DataFrame({"accession": ["g1", "g2"], "a": ["1", "1"], "b": ["1", "1"]})
    m, se = E.count_preserving_null(counts, ["g1", "g2"], {"g1": "s", "g2": "s"}, ["a", "b"], [("a", "b")],
                                    reps=20000, seed=1)[("a", "b")]
    assert abs(m - 4 / 3) < 4 * se + 1e-9
    # single-island genomes can never carry two classes (what a presence-shuffling null ignores, EA-13)
    one = pd.DataFrame({"accession": ["g1", "g2"], "a": ["1", "0"], "b": ["0", "1"]})
    assert E.count_preserving_null(one, ["g1", "g2"], {"g1": "s", "g2": "s"}, ["a", "b"], [("a", "b")],
                                   reps=500)[("a", "b")][0] == 0
    # strata are respected: labels never move between strata
    two = pd.DataFrame({"accession": ["g1", "g2"], "a": ["2", "0"], "b": ["0", "2"]})
    assert E.count_preserving_null(two, ["g1", "g2"], {"g1": "s1", "g2": "s2"}, ["a", "b"], [("a", "b")],
                                   reps=500)[("a", "b")][0] == 0


def _ea_material(root, ref_rows, thr="0.7"):
    os.makedirs(os.path.join(root, "marker_sensitivity"))
    os.makedirs(os.path.join(root, "inputs"))
    with open(os.path.join(root, "steps.json"), "w") as fh:
        json.dump([{"step": "island_marker_sensitivity", "rc": 0, "stdout": "", "stderr": ""}], fh)
    pd.DataFrame(ref_rows).to_csv(os.path.join(root, "marker_sensitivity", "reference_islands.tsv"), sep="\t",
                                  index=False)
    pd.DataFrame({"key": ["score_threshold"], "value": [thr]}).to_csv(
        os.path.join(root, "marker_sensitivity", "analysis_status.tsv"), sep="\t", index=False)
    attr = os.path.join(root, "attr.tsv")
    pd.DataFrame({"accession": ["g1"], "genome_size": ["1000000"]}).to_csv(attr, sep="\t", index=False)
    return E.EAMaterial(root, attributes=attr)


def test_ea00_reference_set_must_be_selected_by_score_alone(tmp_path):
    base = dict(island_uid="u", accession="g1", mge_class="plasmid_score_only", decision_rule="R6", reppar="0",
                maint="0", mob="0", host_mapped="0", is_source="")
    rows = [dict(base, island_uid="u1", genomad_plasmid_score="0.9", in_reference_set="1"),
            dict(base, island_uid="u2", genomad_plasmid_score="0.1", in_reference_set="0")]
    assert E.d_EA00(_ea_material(str(tmp_path / "a"), rows)).state == S.ABSENT
    rows[1] = dict(rows[1], in_reference_set="1", reppar="1")  # a low-score island admitted because it has a marker
    assert E.d_EA00(_ea_material(str(tmp_path / "b"), rows)).state == S.DETECTED


def test_no_detector_reports_absence_on_an_empty_material(tmp_path):
    """Absence must be measured: every detector is NOT_MEASURABLE when its inputs are missing (both code paths)."""
    meta = os.path.join(REPO, "nanopore_metadata_cds.txt")
    for code in ("baseline", "fixed"):
        res = S.run_detectors(S.Material(str(tmp_path), metadata=meta), code=code)
        assert {k: v.state for k, v in res.items() if v.state != S.NOT_MEASURABLE} == {}, code


def test_no_ea_detector_reports_absence_when_the_scripts_wrote_nothing(tmp_path):
    root = tmp_path / "ea"
    (root / "bin").mkdir(parents=True)
    for n in E.EA_SCRIPTS:
        (root / "bin" / f"{n}.py").write_text("x = 1\n")
    (root / "steps.json").write_text(json.dumps([]))
    assert all(v.state == S.NOT_MEASURABLE for v in E.run_detectors(E.EAMaterial(str(root))).values())
    (root / "steps.json").write_text(json.dumps([{"step": n, "rc": 1, "stdout": "", "stderr": "ValueError: x"}
                                                 for n in E.EA_SCRIPTS]))
    assert all(v.state == S.NOT_MEASURABLE for v in E.run_detectors(E.EAMaterial(str(root))).values())
