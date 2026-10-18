#!/usr/bin/env python3
"""Species with strain-level presence/absence of plasmid / ICE / phage-plasmid islands.

An island is 'strain-variable' (same-species polymorphic) when it is present in one strain and the
empty integration site is found in >=1 conspecific strain (n_same_species_absent>0), from the
~22k-genome TIGER2/Islander run. Detection requires conspecific comparators, so we report the rate
among TESTABLE islands (>=1 conspecific comparator mapped) and show the sampling dependence
explicitly. Outputs the polymorphic-species table + a 4-panel figure.
Run from repo root:  python3 island_polymorphic_species.py   | self-test: --selftest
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
CLASSCOL = {"plasmid": "#0072B2", "ICE": "#009E73", "phage_plasmid": "#CC79A7"}
PHYL = {"Halobacteriota": "#0072B2", "Thermoproteota": "#D55E00", "Thermoplasmatota": "#009E73",
        "Methanobacteriota": "#E69F00", "Asgardarchaeota": "#CC79A7"}
OTHERC = "#999999"
OUT = "island_analysis/polymorphic_species"
MGE = ["plasmid", "ICE", "phage_plasmid"]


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


def load(pa_path, meta_path):
    pa = pd.read_csv(pa_path, sep="\t")
    pa["nss"] = pd.to_numeric(pa.get("n_same_species_absent"), errors="coerce").fillna(0)
    pa["nmap"] = pd.to_numeric(pa.get("n_comparators_mapped"), errors="coerce").fillna(0)
    pa["ss_poly"] = (pa.nss > 0).astype(int)
    pa["testable"] = (pa.nmap > 0).astype(int)
    pa["nk"] = pa.accession.map(nk)
    meta = pd.read_csv(meta_path, sep="\t", usecols=["accession", "gtdb_taxonomy"], low_memory=False)
    meta["nk"] = meta.accession.map(nk)
    for r, pre in (("phylum", "p__"), ("class", "c__"), ("family", "f__")):
        meta[r] = meta.gtdb_taxonomy.map(lambda s: rk(s, pre))
    return pa.merge(meta[["nk", "phylum", "class", "family"]].drop_duplicates("nk"), on="nk", how="left")


def figure(pa):
    poly = pa[(pa.mge_class.isin(MGE)) & (pa.ss_poly == 1)]
    fig = plt.figure(figsize=(9.2, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.42)
    # A: strain-variable among TESTABLE islands, by class
    axA = fig.add_subplot(gs[0, 0])
    rows = []
    for c in MGE:
        s = pa[pa.mge_class == c]; t = s[s.testable == 1]
        rows.append((c, int(s.ss_poly.sum()), len(t), 100 * t.ss_poly.mean() if len(t) else 0,
                     poly[poly.mge_class == c].host_species.nunique()))
    rd = pd.DataFrame(rows, columns=["cls", "n_poly_isl", "n_testable", "pct_testable", "n_species"])
    x = np.arange(len(MGE))
    axA.bar(x, rd.pct_testable, color=[CLASSCOL[c] for c in MGE], edgecolor="#222", linewidth=0.4, width=0.6)
    for i, r in rd.iterrows():
        axA.text(i, r.pct_testable + 2, f"{r.pct_testable:.0f}%\n({r.n_poly_isl}/{r.n_testable})", ha="center", fontsize=7)
    axA.set_xticks(x); axA.set_xticklabels(["plasmid", "ICE", "phage-\nplasmid"]); axA.set_ylim(0, 109)
    axA.set_ylabel("% strain-variable among testable islands")
    axA.set_title("Where an empty site can be tested, MGE\nislands are usually strain-variable"); panel(axA, "A")
    # B: lineage of polymorphic species (union), by GTDB class, coloured by phylum
    axB = fig.add_subplot(gs[0, 1])
    sp = poly.drop_duplicates("host_species")
    cc = sp.groupby(["class", "phylum"]).size().reset_index(name="n").sort_values("n", ascending=True).tail(11)
    yb = np.arange(len(cc))
    axB.barh(yb, cc.n, color=[PHYL.get(p, OTHERC) for p in cc.phylum], edgecolor="#222", linewidth=0.3)
    axB.set_yticks(yb); axB.set_yticklabels(cc["class"], fontsize=6.8)
    axB.set_xlabel("polymorphic species")
    from matplotlib.patches import Patch
    ph = [p for p in PHYL if p in set(sp.phylum)]
    axB.legend(handles=[Patch(facecolor=PHYL[p], label=p) for p in ph] + [Patch(facecolor=OTHERC, label="other phyla")],
               frameon=False, loc="lower right", fontsize=6)
    axB.set_title(f"Lineages of the {sp.host_species.nunique()} polymorphic species\n(plasmid/ICE/PP union)"); panel(axB, "B")
    # C: depth (how many conspecific strains have the empty site)
    axC = fig.add_subplot(gs[1, 0])
    d = poly[poly.mge_class == "plasmid"].nss
    axC.hist(np.clip(d, 0, 30), bins=np.arange(0, 32, 2), color=CLASSCOL["plasmid"], edgecolor="#222", linewidth=0.3)
    axC.axvline(d.median(), ls="--", color="#222", lw=1)
    axC.text(d.median() + 0.5, axC.get_ylim()[1] * 0.85, f"median {d.median():.0f}", fontsize=7)
    axC.set_xlabel("conspecific strains with the empty site (clipped at 30)")
    axC.set_ylabel("strain-variable plasmid islands")
    axC.set_title("Depth of turnover: from single-strain\ngains to widespread presence/absence"); panel(axC, "C")
    # D: sampling dependence (the confound)
    axD = fig.add_subplot(gs[1, 1])
    pl = pa[pa.mge_class == "plasmid"]
    bins = [(0, 1, "0"), (1, 10, "1-9"), (10, 50, "10-49"), (50, 1e9, "50+")]
    pr, nn = [], []
    for lo, hi, lab in bins:
        sub = pl[(pl.nmap >= lo) & (pl.nmap < hi)]
        pr.append(100 * sub.ss_poly.mean() if len(sub) else 0); nn.append(len(sub))
    xb = np.arange(len(bins))
    axD.bar(xb, pr, color="#777", edgecolor="#222", linewidth=0.4, width=0.6)
    for i, (p, n) in enumerate(zip(pr, nn)):
        axD.text(i, p + 2, f"{p:.0f}%\n(n={n})", ha="center", fontsize=7)
    axD.set_xticks(xb); axD.set_xticklabels([b[2] for b in bins]); axD.set_ylim(0, 109)
    axD.set_xlabel("conspecific comparator genomes available")
    axD.set_ylabel("% of plasmid islands strain-variable")
    axD.set_title("Detection is sampling-limited\n(0% with no comparator -> 100% when well-sampled)"); panel(axD, "D")
    fig.suptitle("Strain-level presence/absence of MGE islands within archaeal species", fontweight="bold", fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    os.makedirs(OUT, exist_ok=True)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"fig_polymorphic_species.{e}"))
    plt.close(fig)
    return rd, sp


def main():
    pa = load("island_analysis/island_presence_absence.tsv", "data/metadata/ar53_metadata_r232.tsv")
    os.makedirs(OUT, exist_ok=True)
    poly = pa[(pa.mge_class.isin(MGE)) & (pa.ss_poly == 1)]
    # per-species table
    tab = (poly.assign(one=1).pivot_table(index=["host_species", "phylum", "class", "family"],
           columns="mge_class", values="ss_poly", aggfunc="sum", fill_value=0).reset_index())
    depth = poly.groupby("host_species").nss.max().rename("max_empty_conspecifics")
    tab = tab.merge(depth, on="host_species", how="left").sort_values(MGE[0] if MGE[0] in tab else "host_species", ascending=False)
    tab.to_csv(os.path.join(OUT, "polymorphic_species.tsv"), sep="\t", index=False)
    rd, sp = figure(pa)
    print(rd.to_string(index=False))
    print(f"\nUNION polymorphic species (plasmid/ICE/PP): {sp.host_species.nunique()}")
    print("phylum:", dict(sp.phylum.value_counts()))
    print("class :", dict(sp["class"].value_counts().head(8)))
    print(f"wrote -> {OUT}")


def selftest():
    global OUT
    import tempfile
    OUT = os.path.join(tempfile.mkdtemp(), "out")
    rng = np.random.default_rng(0); n = 200
    cls = rng.choice(["plasmid", "ICE", "phage_plasmid"], n, p=[.8, .15, .05])
    nmap = rng.choice([0, 5, 20], n, p=[.4, .4, .2])
    nss = np.where(nmap > 0, rng.integers(0, 8, n), 0)
    pa = pd.DataFrame({"accession": [f"GCA_{i:09d}.1" for i in range(n)], "mge_class": cls,
                       "host_species": [f"sp{i%40}" for i in range(n)], "n_same_species_absent": nss,
                       "n_comparators_mapped": nmap,
                       "phylum": rng.choice(["Halobacteriota", "Thermoproteota", "Thermoplasmatota"], n),
                       "class": rng.choice(["Halobacteria", "Thermoprotei_A", "Thermoplasmata"], n),
                       "family": rng.choice(["F1", "F2", "F3"], n)})
    pa["nss"] = pa.n_same_species_absent; pa["nmap"] = pa.n_comparators_mapped
    pa["ss_poly"] = (pa.nss > 0).astype(int); pa["testable"] = (pa.nmap > 0).astype(int)
    rd, sp = figure(pa)
    assert os.path.exists(os.path.join(OUT, "fig_polymorphic_species.svg")) and len(rd) == 3
    print("SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        main()
