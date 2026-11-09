"""Patch 18: the figures of bin/island_replication_arcogs.py cannot fail on size. In the GTDB r232 archaea run (11,425
islands) figure 3 drew one 0.4-inch row per island carrying a replication protein and needed a 417,600-px PNG;
matplotlib refused it, so the pre-classification search exited 1 after writing its tables and the MGE tiers were
computed without the replication-arCOG evidence."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

import island_replication_arcogs as ira

META = {"arCOG00467": {"subsystem": "Initiation (Orc1/Cdc6)", "tier": "core", "category": "L"},
        "arCOG06276": {"subsystem": "Plasmid/viral primase (PrimPol)", "tier": "plasmid/viral", "category": "X"}}


def _hits(n):
    rows = [{"island_uid": f"g{i:05d}__i1", "profile_id": "arCOG00467"} for i in range(n)]
    rows += [{"island_uid": f"g{i:05d}__i1", "profile_id": "arCOG06276"} for i in range(0, n, 7)]
    return pd.DataFrame(rows)


def test_island_carriage_figure_is_drawn_at_full_scale(tmp_path):
    ira.set_style()
    h = _hits(4000)
    ira.fig_island_carriage(h, {u: "unclassified" for u in h.island_uid}, META, str(tmp_path))
    with Image.open(tmp_path / "repl_03_island_carriage.png") as im:
        assert max(im.size) < 2 ** 16
    svg = (tmp_path / "repl_03_island_carriage.svg").read_text()
    assert f"top {ira.MAX_ISLAND_ROWS} of 4000 islands by number of replication subsystems" in svg


def test_capped_figure_keeps_the_islands_with_most_subsystems():
    h = _hits(400)
    h["subsystem"] = h.profile_id.map(lambda a: META[a]["subsystem"])
    shown = ira.carriage_islands(h, {u: "unclassified" for u in h.island_uid})
    both = {f"g{i:05d}__i1" for i in range(0, 400, 7)}
    assert len(shown) == ira.MAX_ISLAND_ROWS and both <= set(shown) and shown == sorted(shown)


def test_small_figure_is_unchanged(tmp_path):
    ira.set_style()
    h = _hits(20)
    ira.fig_island_carriage(h, {u: "unclassified" for u in h.island_uid}, META, str(tmp_path))
    svg = (tmp_path / "repl_03_island_carriage.svg").read_text()
    assert "Which islands carry replication proteins" in svg and "by number of replication subsystems" not in svg
    assert svg.count("g000") >= 20


def test_save_lowers_png_resolution_instead_of_failing(tmp_path):
    fig, ax = plt.subplots(figsize=(4, 400))          # 120,000 px tall at 300 dpi
    ax.plot([0, 1], [0, 1])
    ira.save(fig, str(tmp_path), "tall")
    with Image.open(tmp_path / "tall.png") as im:
        assert max(im.size) < 2 ** 16
    assert (tmp_path / "tall.svg").exists()
