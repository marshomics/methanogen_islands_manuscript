#!/usr/bin/env python3
"""Phage-plasmid islands: descriptive evidence + host lineage (n is tiny, so NO enrichment test).

8 island records = 6 distinct elements (two detected in two genomes each). Each carries BOTH a
geNomad virion module and a plasmid module (decision rule R1). We show, per element, the viral
evidence (virus hallmark genes, CheckV viral genes) that dominates the call, and the host lineage.
Outputs island_analysis/phage_plasmid/{pp_islands.tsv, fig_phage_plasmid.png/svg}.
Run from repo root:  python3 island_phage_plasmid.py   | self-test: --selftest
"""
import os, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8,
    "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
VHALL, CHKV = "#D55E00", "#E69F00"           # viral evidence
PHYL = {"Halobacteriota": "#0072B2", "Thermoplasmatota": "#009E73"}
OUT = "island_analysis/phage_plasmid"


def nk(a):
    m = re.search(r"GC[AF]_(\d+)\.(\d+)", str(a))
    return m.group(1) if m else None


def rk(s, p):
    for t in str(s).split(";"):
        t = t.strip()
        if t.startswith(p):
            return t[3:]
    return ""


def panel(ax, L):
    ax.text(-0.02, 1.04, L, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")


def load(cls_path, meta_path):
    d = pd.read_csv(cls_path, sep="\t")
    pp = d[d.mge_class == "phage_plasmid"].copy()
    pp["nk"] = pp.accession.map(nk)
    meta = pd.read_csv(meta_path, sep="\t", usecols=["accession", "gtdb_taxonomy"], low_memory=False)
    meta["nk"] = meta.accession.map(nk)
    for r, pre in (("phylum", "p__"), ("class", "c__"), ("family", "f__")):
        meta[r] = meta.gtdb_taxonomy.map(lambda s: rk(s, pre))
    pp = pp.merge(meta[["nk", "phylum", "class", "family"]].drop_duplicates("nk"), on="nk", how="left")
    return pp


def figure(pp):
    n_isl = len(pp)
    # collapse to distinct elements (same island_id found in >1 genome)
    el = (pp.sort_values("accession").groupby("island_id")
          .agg(length_bp=("length_bp", "first"), virus_hallmark=("virus_hallmark", "max"),
               checkv_viral_genes=("checkv_viral_genes", "max"), genomad_call=("genomad_call", "first"),
               phylum=("phylum", "first"), klass=("class", "first"), family=("family", "first"),
               n_genomes=("accession", "nunique")).reset_index())
    el = el.sort_values("length_bp")
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(8.8, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    abbr = {"virus": "virus", "chromosome": "chrom.", "plasmid": "plasmid"}
    # Panel A: per-element viral evidence
    y = np.arange(len(el)); h = 0.38
    axA.barh(y + h / 2, el.virus_hallmark, h, color=VHALL, edgecolor="#222", linewidth=0.3, label="virus hallmark genes")
    axA.barh(y - h / 2, el.checkv_viral_genes, h, color=CHKV, edgecolor="#222", linewidth=0.3, label="CheckV viral genes")
    lab = [f"{r.island_id}  [geNomad: {abbr.get(r.genomad_call, r.genomad_call)}]\n{r.klass}, {r.length_bp/1000:.0f} kb"
           + (f" (×{int(r.n_genomes)} genomes)" if r.n_genomes > 1 else "") for _, r in el.iterrows()]
    axA.set_yticks(y); axA.set_yticklabels(lab, fontsize=6.2)
    axA.set_xlim(0, max(el.checkv_viral_genes.max(), el.virus_hallmark.max()) * 1.12)
    axA.set_xlabel("genes per element"); axA.legend(frameon=False, loc="lower right")
    axA.set_title("Viral evidence per element\n(all carry a virion module AND a Rep/Par plasmid gene)")
    panel(axA, "A")
    # Panel B: host lineage (element level), coloured by phylum
    cc = el.groupby(["phylum", "klass"]).size().reset_index(name="n").sort_values("n", ascending=True)
    yb = np.arange(len(cc))
    axB.barh(yb, cc.n, color=[PHYL.get(p, "#999999") for p in cc.phylum], edgecolor="#222", linewidth=0.3)
    axB.set_yticks(yb); axB.set_yticklabels(cc.klass, fontsize=7)
    axB.set_xlabel("distinct elements"); axB.set_xticks(range(0, int(cc.n.max()) + 1))
    from matplotlib.patches import Patch
    axB.legend(handles=[Patch(facecolor=PHYL[p], label=p) for p in PHYL if p in set(cc.phylum)],
               frameon=False, loc="lower right", title=None)
    axB.set_title(f"Host lineage ({n_isl} islands = {len(el)} elements)\ntoo few for enrichment testing")
    panel(axB, "B")
    fig.suptitle("Phage-plasmid islands are a rare, virus-dominated dual-signal class", fontweight="bold", fontsize=10, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.85])
    os.makedirs(OUT, exist_ok=True)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"fig_phage_plasmid.{e}"))
    plt.close(fig)
    return el


def main():
    pp = load("island_analysis/analysis/island_mge_classification.tsv", "data/metadata/ar53_metadata_r232.tsv")
    os.makedirs(OUT, exist_ok=True)
    keep = ["island_id", "accession", "length_bp", "plasmid_module", "virion_module", "plasmid_hallmark",
            "virus_hallmark", "checkv_viral_genes", "genomad_plasmid_score", "genomad_virus_score",
            "genomad_call", "site_class", "phylum", "class", "family"]
    pp[[c for c in keep if c in pp.columns]].to_csv(os.path.join(OUT, "pp_islands.tsv"), sep="\t", index=False)
    el = figure(pp)
    print(f"phage-plasmid: {len(pp)} islands = {len(el)} distinct elements")
    print(f"  plasmid_hallmark present in {int((pp.plasmid_hallmark>0).sum())}/{len(pp)}; "
          f"both modules in {int(((pp.plasmid_module>0)&(pp.virion_module>0)).sum())}/{len(pp)}")
    print(f"  geNomad call: {dict(pp.genomad_call.value_counts())}")
    print(f"  size kb: {pp.length_bp.min()/1e3:.0f}-{pp.length_bp.max()/1e3:.0f} (median {pp.length_bp.median()/1e3:.0f})")
    print(f"  classes (element level): {dict(el.klass.value_counts())}")
    print(f"wrote -> {OUT}")


def selftest():
    global OUT
    import tempfile
    OUT = os.path.join(tempfile.mkdtemp(), "out")
    pp = pd.DataFrame({
        "island_id": ["i1", "i2", "i2", "i3", "i4", "i5"], "accession": [f"GCA_{i:09d}.1" for i in range(6)],
        "mge_class": ["phage_plasmid"] * 6, "length_bp": [40000, 60000, 60000, 35000, 100000, 50000],
        "plasmid_module": [1] * 6, "virion_module": [1] * 6, "plasmid_hallmark": [0] * 6,
        "virus_hallmark": [8, 7, 7, 9, 14, 4], "checkv_viral_genes": [13, 9, 10, 12, 16, 10],
        "genomad_call": ["virus", "virus", "virus", "virus", "chromosome", "virus"],
        "phylum": ["Halobacteriota", "Halobacteriota", "Halobacteriota", "Thermoplasmatota", "Halobacteriota", "Thermoplasmatota"],
        "class": ["Halobacteria", "Halobacteria", "Halobacteria", "Thermoplasmata", "Archaeoglobi", "Thermoplasmata"],
        "family": ["F1", "F2", "F2", "F3", "F4", "F3"]})
    el = figure(pp)
    assert len(el) == 5 and os.path.exists(os.path.join(OUT, "fig_phage_plasmid.svg")), len(el)
    print("SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        main()
