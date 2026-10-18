#!/usr/bin/env python3
"""Bold-modern, publication-ready vector figure of the archaeal plasmid database curation pipeline.
Numbers are the authoritative curation funnel (each step sums to the next). PNG + editable SVG.
Run: python3 make_pipeline_figure.py   | self-test: --selftest
"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
})
OUT = "island_analysis/pipeline_figure"
# bold, saturated but professional phase palette
ACQ, DEREP, QC, CLASS, END = "#1F4E79", "#138086", "#2E8B57", "#C8762B", "#7D2E2E"
RED, INK, CHIP = "#C0392B", "#222222", "#EEF1F4"
COMP = {"plain": "#2E6DA4", "viral-gene": "#E8A33D", "prophage": "#5C9A6B", "phage-plasmid": "#B5564A"}


def card(ax, cx, cy, w, h, fc, count, label, tc="white", fs_c=23, fs_l=9.5):
    ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h,
                 boxstyle="round,pad=0.02,rounding_size=2.2", fc=fc, ec="none", zorder=3))
    ax.text(cx, cy + h * 0.16, f"{count:,}" if isinstance(count, int) else count,
            ha="center", va="center", fontsize=fs_c, fontweight="bold", color=tc, zorder=4)
    ax.text(cx, cy - h * 0.28, label, ha="center", va="center", fontsize=fs_l, color=tc, zorder=4)


def chip(ax, x, y, text, fc, tc, ha, fs=8.0, mono=False):
    ax.text(x, y, text, ha=ha, va="center", fontsize=fs, color=tc, zorder=5,
            family="monospace" if mono else None,
            bbox=dict(boxstyle="round,pad=0.4", fc=fc, ec="none"))


def arrow(ax, x, y0, y1, color="#AEB6BF", lw=3.2):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=18,
                 lw=lw, color=color, zorder=2, shrinkA=0, shrinkB=0))


def build():
    fig, ax = plt.subplots(figsize=(10.5, 14.2))
    ax.set_xlim(0, 100); ax.set_ylim(0, 122); ax.axis("off")
    cx, W, H = 50, 30, 8.2
    ax.text(50, 119, "Curation of the archaeal plasmid database", ha="center", fontsize=17, fontweight="bold", color=INK)
    ax.text(50, 115.3, "n = 799 host-associated archaeal plasmids", ha="center", fontsize=11, color="#666")

    # phase labels (left edge, bold colour tabs)
    for ylo, yhi, name, col in [(96, 109, "ACQUISITION", ACQ), (82, 91, "DEREPLICATION", DEREP),
                                 (40, 78, "QUALITY CONTROL", QC), (14, 36, "CLASSIFICATION", CLASS)]:
        ax.add_patch(FancyBboxPatch((2, ylo), 1.4, yhi - ylo, boxstyle="round,pad=0,rounding_size=0.6", fc=col, ec="none"))
        ax.text(5, (ylo + yhi) / 2, name, rotation=90, ha="center", va="center", fontsize=8.5,
                fontweight="bold", color=col)

    # ---- Acquisition: three sources -> merge ----
    sy = 104
    for sx, n, lab in [(26, 1601, "NCBI"), (50, 607, "PLSDB"), (74, 1108, "JGI/IMG")]:
        card(ax, sx, sy, 18, 7.2, ACQ, n, lab, fs_c=17, fs_l=9)
    # JGI sub-steps
    ax.text(74, 99.6, "isolate 805  →  complete 188", ha="center", fontsize=7.5, color="#555", style="italic")
    for sx in (26, 50, 74):
        ax.add_patch(FancyArrowPatch((sx, sy - 3.7), (cx, 96.5), arrowstyle="-|>", mutation_scale=14,
                     lw=2.2, color="#AEB6BF", zorder=2))
    card(ax, cx, 92.5, W, H, ACQ, 2396, "merged & filtered inputs")

    # ---- spine steps (count, label, phase colour, tool tag, exclusion) ----
    steps = [
        (84, DEREP, 906, "dereplication", "Mash · d ≤ 0.01", "−1,490", "redundant"),
        (72, QC, 825, "host linkage", "species-level host", "−81", "no host"),
        (62, QC, 822, "taxonomy QC", "GTDB-Tk r232", "−3", "unclassifiable"),
        (52, QC, 819, "chromosome / chromid removal", "≥ 10 archaeal single-copy markers", "−3", "chromosome"),
        (34, CLASS, 799, "MGE classification", "geNomad ≥ 0.70 · VirSorter2 · CheckV", "−20", "viruses (7 hc + 13 prov)"),
        (22, CLASS, 799, "contamination screen", "geNomad chrom ≥ 0.70 · ≥5 USCG · no Rep/Par/MOB", "0", "removed ✓"),
    ]
    prev_y = 92.5 - H / 2
    for (y, col, n, lab, tool, exc, why) in steps:
        arrow(ax, cx, prev_y, y + H / 2)
        card(ax, cx, y, W, H, col, n, lab)
        chip(ax, cx - W / 2 - 2, y, tool, CHIP, INK, "right", fs=7.6, mono=True)
        ecol = "#5C9A6B" if exc == "0" else RED
        chip(ax, cx + W / 2 + 2, y, f"{exc}  {why}", ecol if exc == "0" else "#F6DAD6",
             "white" if exc == "0" else RED, "left", fs=7.8)
        prev_y = y - H / 2

    # ---- endpoint ----
    arrow(ax, cx, prev_y, 13.2, color=END, lw=4)
    card(ax, cx, 8.6, W + 6, 9.4, END, 799, "host-associated archaeal plasmids", fs_c=27, fs_l=10)

    # ---- composition stacked bar ----
    comp = [("plain", 408), ("viral-gene", 385), ("prophage", 5), ("phage-plasmid", 1)]
    x0, bw, by, bh = 18, 64, 1.6, 2.2
    tot = 799; xc = x0
    for name, v in comp:
        w = bw * v / tot
        ax.add_patch(FancyBboxPatch((xc, by), max(w, 0.5), bh, boxstyle="round,pad=0,rounding_size=0.3",
                     fc=COMP[name], ec="white", lw=0.8, zorder=3))
        xc += w
    lx = 18
    for name, v in comp:
        ax.add_patch(FancyBboxPatch((lx, -2.0), 1.6, 1.6, boxstyle="round,pad=0,rounding_size=0.3", fc=COMP[name], ec="none"))
        ax.text(lx + 2.1, -1.2, f"{name} {v}", ha="left", va="center", fontsize=8, color=INK)
        lx += 16
    ax.text(50, 4.4, "composition (n = 799)", ha="center", fontsize=8.5, color="#666", fontweight="bold")

    os.makedirs(OUT, exist_ok=True)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"Fig_plasmid_pipeline.{e}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def selftest():
    global OUT
    import tempfile
    OUT = os.path.join(tempfile.mkdtemp(), "out")
    build()
    assert os.path.exists(os.path.join(OUT, "Fig_plasmid_pipeline.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else (build() or print(f"wrote {OUT}/Fig_plasmid_pipeline.png/.svg"))
