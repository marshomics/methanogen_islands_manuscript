#!/usr/bin/env python3
"""Publication multi-panel figure integrating island architecture, host phylogeny (GTDB class-level
taxonomy cladogram) and strain-level presence/absence, all from the real tables.

Panel A: GTDB class cladogram + aligned tracks (island load; strain-variable species stacked by MGE
         class; strain-variable fraction among testable islands).
Panel B: to-scale island architecture catalogue (conserved integrase+att backbone; class cargo).
Panel C: strain-level presence/absence schematic + occupancy matrix.
Panel D: sampling-dependence control.
Inputs: island_analysis/polymorphic_species/per_class_integrated.tsv (+ constants from the analyses).
Run from repo root: python3 make_integrated_island_figure.py  | self-test: --selftest
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle, Polygon, Patch

plt.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8,
    "axes.titlesize": 9.5, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
MGE = {"plasmid": "#0072B2", "virus": "#D55E00", "ICE": "#009E73", "phage_plasmid": "#CC79A7", "other": "#999999"}
GENE = {"int": "#E6A817", "att": "#CC2222", "trna": "#222222", "rep": "#0072B2", "vir": "#D55E00",
        "conj": "#009E73", "acc": "#BBBBBB"}
PHYL_ORDER = ["Nanobdellota", "Micrarchaeota", "AGJL01", "Methanobacteriota", "Methanobacteriota_B",
              "Halobacteriota", "Thermoplasmatota", "Thermoproteota"]
PHYLCOL = {"Nanobdellota": "#882255", "Micrarchaeota": "#AA4499", "AGJL01": "#888888",
           "Methanobacteriota": "#44AA99", "Methanobacteriota_B": "#117733", "Halobacteriota": "#0072B2",
           "Thermoplasmatota": "#009E73", "Thermoproteota": "#D55E00"}
OUT = "island_analysis/integrated_figure"


def arrow(ax, x, y, dx, color, h=0.5, lab=None, fs=5.6):
    hw = h; hl = min(abs(dx) * 0.45, 1.4)
    ax.add_patch(FancyArrow(x, y, dx, 0, width=hw * 0.62, head_width=hw, head_length=hl,
                            length_includes_head=True, color=color, ec="#333", lw=0.3))
    if lab:
        ax.text(x + dx / 2, y + hw * 0.95, lab, ha="center", va="bottom", fontsize=fs, color="#222")


def tri(ax, x, y, color, s=0.5):
    ax.add_patch(Polygon([(x - s * 0.5, y - s), (x + s * 0.5, y - s), (x, y + s * 0.2)], closed=True,
                         color=color, ec="#333", lw=0.3))


# ---------------- Panel A: cladogram + tracks ----------------
def panelA(axT, ax1, ax2, ax3, tab):
    tips = list(tab.index)
    n = len(tips)
    y = {t: n - 1 - i for i, t in enumerate(tips)}            # top-to-bottom in table order
    # cladogram: root(0) -> phylum(1) -> class tip(2)
    axT.set_xlim(-1.7, 5.2); axT.set_ylim(-1, n)
    xr, xp, xt = 1.35, 2.0, 2.8
    phyla = [p for p in PHYL_ORDER if p in set(tab.phylum)]
    ymid = {}
    for p in phyla:
        cl = [t for t in tips if tab.loc[t, "phylum"] == p]
        ys = [y[t] for t in cl]; ymid[p] = float(np.mean(ys))
        axT.plot([xp, xp], [min(ys), max(ys)], color=PHYLCOL.get(p, "#888"), lw=2.4)   # phylum spine
        for t in cl:
            axT.plot([xp, xt], [y[t], y[t]], color="#999", lw=0.7)                      # phylum -> class
            axT.text(xt + 0.08, y[t], t, va="center", fontsize=6.6, color="#222")
        axT.plot([xr, xp], [ymid[p], ymid[p]], color="#999", lw=0.8)                    # root -> phylum
        axT.text(xr - 0.12, ymid[p], p, va="center", ha="right", fontsize=6.3,
                 color=PHYLCOL.get(p, "#888"), fontweight="bold")
    ym = [ymid[p] for p in phyla]
    axT.plot([xr, xr], [min(ym), max(ym)], color="#999", lw=0.9)                        # root spine
    axT.axis("off"); axT.set_title("Host lineage (GTDB class)", fontsize=8.5, loc="left")
    yy = [y[t] for t in tips]
    # T1 island load (log)
    ax1.barh(yy, tab.n_islands, color=[PHYLCOL.get(p, "#888") for p in tab.phylum], height=0.66, ec="#333", lw=0.3)
    ax1.set_xscale("log"); ax1.set_xlim(8, 3500)
    for t in tips:
        ax1.text(tab.loc[t, "n_islands"] * 1.1, y[t], int(tab.loc[t, "n_islands"]), va="center", fontsize=5.6)
    ax1.set_title("islands", fontsize=8); ax1.set_yticks([]); ax1.set_ylim(-1, n)
    # T2 strain-variable species, stacked by MGE class
    left = np.zeros(n)
    for c in ["plasmid", "ICE", "phage_plasmid"]:
        vals = np.array([tab.loc[t, c] for t in tips])
        ax2.barh(yy, vals, left=left, color=MGE[c], height=0.66, ec="#333", lw=0.2, label=c.replace("_", "-"))
        left += vals
    for t in tips:
        tot = int(tab.loc[t, ["plasmid", "ICE", "phage_plasmid"]].sum())
        if tot:
            ax2.text(tot + 1.5, y[t], tot, va="center", fontsize=5.6)
    ax2.set_title("strain-variable species\n(by MGE class)", fontsize=8); ax2.set_yticks([])
    ax2.set_ylim(-1, n); ax2.set_xlim(0, max(8, left.max() * 1.18))
    ax2.legend(frameon=False, fontsize=6, loc="lower right", ncol=1)
    # T3 strain-variable fraction (testable)
    ax3.barh(yy, tab.sv_pct, color="#555", height=0.66, ec="#333", lw=0.3)
    ax3.axvline(86, ls="--", color="#D55E00", lw=1)
    ax3.text(86, n - 0.2, "86%", color="#D55E00", fontsize=6, ha="center", va="bottom")
    for t in tips:
        ax3.text(min(tab.loc[t, "sv_pct"] + 2, 86), y[t], f"{tab.loc[t,'sv_pct']:.0f}", va="center", fontsize=5.6)
    ax3.set_title("% strain-variable\n(testable islands)", fontsize=8); ax3.set_yticks([])
    ax3.set_ylim(-1, n); ax3.set_xlim(0, 108)


# ---------------- Panel B: architecture catalogue ----------------
def panelB(ax):
    ax.set_xlim(-3, 125); ax.set_ylim(-0.5, 11.5); ax.axis("off")
    ax.set_title("Island architecture (to scale; conserved integrase + att backbone)", fontsize=8.5, loc="left")
    rows = [
        ("plasmid", 20, "#0072B2", [("rep", 3, "Rep"), ("rep", 3, "ParA"), ("rep", 3, "ParB")], "n=1,091 · 20 kb"),
        ("virus", 16, "#D55E00", [("vir", 3, "TerL"), ("vir", 2.5, "portal"), ("vir", 3, "MCP"), ("vir", 2.5, "tail")], "n=541 · 16 kb"),
        ("ICE", 113, "#009E73", [("conj", 8, "VirB4/T4SS"), ("conj", 4, "VirD4"), ("conj", 4, "relaxase"), ("acc", 30, "cargo")], "n=135 · 113 kb"),
        ("phage_plasmid", 54, "#CC79A7", [("vir", 4, "MCP"), ("vir", 3, "TerL"), ("rep", 3, "Rep"), ("acc", 10, "")], "n=8 · 54 kb"),
        ("other", 16, "#999999", [("acc", 3, ""), ("acc", 3, ""), ("acc", 3, "")], "n=2,379 · 16 kb"),
    ]
    yv = 10
    for name, kb, col, cargo, tag in rows:
        ax.text(-3, yv + 0.8, name.replace("_", "-"), fontsize=7.5, fontweight="bold", color=col)
        ax.text(125, yv + 0.8, tag, fontsize=6.3, ha="right", color="#444")
        ax.plot([0, kb], [yv, yv], color="#777", lw=0.8, zorder=0)        # backbone to scale
        tri(ax, 0.6, yv, GENE["att"], 0.42)                              # attL
        ax.add_patch(Rectangle((1.2, yv - 0.32), 1.1, 0.64, color=GENE["trna"]))  # tRNA
        x0, intw, gap = 2.8, 2.2, 0.5
        avail = kb - 0.8 - (x0 + intw + gap)                              # space left for cargo
        tot = sum(w for _, w, _ in cargo) + gap * len(cargo)
        sc = min(1.0, avail / tot) if tot > 0 else 1.0                    # compress cargo to fit backbone
        x = x0
        arrow(ax, x, yv, intw, GENE["int"], 0.62, "int"); x += intw + gap
        for typ, w, lab in cargo:
            ww = max(w * sc, 0.8)
            arrow(ax, x, yv, ww, GENE[typ], 0.62, lab if (ww > 1.4 or kb > 30) else None)
            x += ww + gap * sc
        tri(ax, min(kb - 0.4, x), yv, GENE["att"], 0.42)                 # attR
        yv -= 2.05
    ax.plot([90, 100], [-0.2, -0.2], color="#222", lw=1.4)
    ax.text(95, 0.1, "10 kb", fontsize=6, ha="center")


# ---------------- Panel C: presence/absence schematic + matrix ----------------
def panelC(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    ax.set_title("Strain-level presence / absence", fontsize=8.5, loc="left")
    # strain 1 occupied
    ax.text(0, 8.7, "strain 1 (+)", fontsize=6.8, color="#222")
    ax.plot([0, 9], [8.2, 8.2], color="#777", lw=0.8)
    ax.add_patch(Rectangle((1, 7.95), 0.7, 0.5, color=GENE["trna"]))
    tri(ax, 2.0, 8.2, GENE["att"], 0.3); tri(ax, 6.6, 8.2, GENE["att"], 0.3)
    ax.add_patch(Rectangle((2.2, 7.9), 4.2, 0.6, color=MGE["plasmid"], alpha=0.85))
    arrow(ax, 2.4, 8.2, 1.2, GENE["int"], 0.42)
    ax.text(4.6, 8.55, "integrated island", fontsize=5.8, ha="center")
    # strain 2 empty
    ax.text(0, 6.9, "strain 2 (−)", fontsize=6.8, color="#222")
    ax.plot([0, 9], [6.4, 6.4], color="#777", lw=0.8)
    ax.add_patch(Rectangle((1, 6.15), 0.7, 0.5, color=GENE["trna"]))
    tri(ax, 2.0, 6.4, GENE["att"], 0.3)
    ax.text(3.4, 6.7, "empty att site", fontsize=5.8, ha="left", color="#666")
    # occupancy matrix
    ax.text(0, 5.2, "occupancy (strains × loci)", fontsize=6.8)
    rng = np.random.default_rng(3)
    cols = 6; rowsn = 5
    for r in range(rowsn):
        ax.text(-0.1, 4.4 - r * 0.62, f"S{r+1}", fontsize=5.5, ha="right", va="center")
        for c in range(cols):
            filled = rng.random() < 0.45
            ax.add_patch(Rectangle((0.4 + c * 0.78, 4.15 - r * 0.62), 0.62, 0.46,
                                   facecolor=(MGE["plasmid"] if filled else "white"), ec="#555", lw=0.4))
    ax.text(0.4, 0.45, "filled = island present   open = empty site", fontsize=5.6)
    ax.text(0.4, -0.05, "median 3 conspecific strains empty (range 1–79)", fontsize=5.6, color="#444")


# ---------------- Panel D: sampling control ----------------
def panelD(ax):
    bins = ["0", "1–9", "10–49", "≥50"]
    pct = [0, 83, 94, 100]; nn = [579, 362, 133, 17]
    x = np.arange(4)
    ax.bar(x, pct, color="#777", ec="#333", lw=0.4, width=0.62)
    for i, (p, m) in enumerate(zip(pct, nn)):
        ax.text(i, p + 2, f"{p}%\n(n={m})", ha="center", fontsize=6)
    ax.set_xticks(x); ax.set_xticklabels(bins); ax.set_ylim(0, 112)
    ax.set_xlabel("conspecific comparator genomes", fontsize=7)
    ax.set_ylabel("% strain-variable", fontsize=7)
    ax.set_title("Detection is sampling-limited", fontsize=8.5, loc="left")


def build(tab):
    fig = plt.figure(figsize=(12.5, 13.0))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.18, 1.0], hspace=0.16)
    top = outer[0].subgridspec(1, 4, width_ratios=[2.4, 1.0, 1.5, 1.2], wspace=0.08)
    axT = fig.add_subplot(top[0]); ax1 = fig.add_subplot(top[1]); ax2 = fig.add_subplot(top[2]); ax3 = fig.add_subplot(top[3])
    panelA(axT, ax1, ax2, ax3, tab)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.14)
    axB = fig.add_subplot(bot[0]); panelB(axB)
    rr = bot[1].subgridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.42)
    axC = fig.add_subplot(rr[0]); panelC(axC)
    axD = fig.add_subplot(rr[1]); panelD(axD)
    for ax, L in [(axT, "A"), (axB, "B"), (axC, "C"), (axD, "D")]:
        ax.text(-0.02, 1.02, L, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")
    fig.suptitle("Integrated archaeal genomic islands: architecture, host lineage and strain-level turnover",
                 fontweight="bold", fontsize=11.5, y=0.995)
    os.makedirs(OUT, exist_ok=True)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"Fig_integrated_islands.{e}"))
    plt.close(fig)


def main():
    tab = pd.read_csv("island_analysis/polymorphic_species/per_class_integrated.tsv", sep="\t", index_col=0)
    build(tab)
    print(f"wrote {OUT}/Fig_integrated_islands.png/.svg  ({len(tab)} classes)")


def selftest():
    global OUT
    import tempfile
    OUT = os.path.join(tempfile.mkdtemp(), "out")
    tab = pd.DataFrame({
        "phylum": ["Halobacteriota", "Halobacteriota", "Thermoproteota", "Nanobdellota"],
        "n_islands": [1892, 383, 187, 25], "plasmid": [81, 10, 8, 1], "ICE": [3, 1, 0, 0],
        "phage_plasmid": [2, 1, 0, 0], "sv": [710, 219, 110, 16], "tested": [821, 248, 122, 19],
        "sv_pct": [86.5, 88.3, 90.2, 84.2], "poly_species": [86, 12, 8, 1]},
        index=["Halobacteria", "Methanosarcinia", "Thermoprotei_A", "Nanobdellia"])
    build(tab)
    assert os.path.exists(os.path.join(OUT, "Fig_integrated_islands.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
