"""Figure-title spacing of compare_groups.py (follow-up to the audit; tools/figure_layout.py, gate leaf-F3:P1)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_figure_layout as CFL  # noqa: E402


def test_compare_groups_figures_keep_their_titles_clear(tmp_path):
    """Follow-up (figure-title spacing): every figure compare_groups.py draws from the June 2026 run keeps its figure
    title clear of panel titles, axis labels, tick labels and legends; cmp_family_sharing's figure title overlapped
    its two-line panel titles."""
    rc, figs, tail = CFL.probe(os.path.join(REPO, "bin"), "compare_groups.py", CFL.june_inputs(str(tmp_path / "june")),
                               str(tmp_path / "out"), "compare_groups")
    assert rc == 0, tail
    assert "cmp_family_sharing" in figs and len(figs) >= 20, sorted(figs)
    bad = {k: v.get("layout_issues") for k, v in figs.items() if v.get("layout_issues", ["no layout record"])}
    assert not bad, bad
