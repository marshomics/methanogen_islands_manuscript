"""Figure-title spacing of island_mge_cooccurrence.py (follow-up to the audit; tools/figure_layout.py, gate
leaf-F3:P1)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_figure_layout as CFL  # noqa: E402


def test_cooccurrence_figures_keep_their_titles_clear(tmp_path):
    """Follow-up (figure-title spacing): the three figures island_mge_cooccurrence.py draws from the harvested
    methanogen run keep their figure titles clear of panel titles, axis labels, tick labels and legends;
    fig_co_03_prevalence's figure title touched the left panel's title."""
    rc, figs, tail = CFL.probe(os.path.join(REPO, "bin"), "island_mge_cooccurrence.py", CFL.cooccurrence_inputs(),
                               str(tmp_path / "out"), "cooccurrence")
    assert rc == 0, tail
    assert {"fig_co_01_obs_exp_heatmap", "fig_co_02_obs_vs_null", "fig_co_03_prevalence"} <= set(figs), sorted(figs)
    bad = {k: v.get("layout_issues") for k, v in figs.items() if v.get("layout_issues", ["no layout record"])}
    assert not bad, bad
