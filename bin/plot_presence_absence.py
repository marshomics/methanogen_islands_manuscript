#!/usr/bin/env python3
"""
plot_presence_absence.py

Publication-ready figures for the plasmid-island strain-level presence/absence (occupied vs empty
integration site) analysis, from aggregate_island_presence_absence.py output. Six standalone panels
plus one combined main figure, each as 300-dpi PNG and editable-text SVG.

  fig_pa_01_relatedness        of the 1091 plasmid islands: same-species-polymorphic / same-genus /
                               cross / not-polymorphic
  fig_pa_02_emptysite_spectrum how many conspecific strains carry the empty site, per island
  fig_pa_03_by_confidence      % polymorphic and % same-species-polymorphic by plasmid-confidence set
                               (the candidate set is MORE strain-variable than the gene-backed set)
  fig_pa_04_size               island length vs polymorphism (polymorphic islands are smaller)
  fig_pa_05_host_class         where the polymorphic plasmid islands sit across host classes
  fig_pa_06_site               polymorphism by integration-site type (tRNA/tmRNA vs protein/other)
  fig_pa_main                  2x3 combined main figure

Inputs (defaults wired to the repo):
  --pa island_analysis/island_presence_absence.tsv     --classification island_mge_classification.tsv
  --besthits besthits_with_confidence.tsv              --meta ar53_metadata_r232.tsv
Run: python3 plot_presence_absence.py   |   self-test: python3 plot_presence_absence.py --selftest
"""
import argparse, os, re, sys
import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
C = {"same_species": "#0072B2", "same_genus": "#56B4E9", "cross": "#E69F00", "not_poly": "#BBBBBB",
     "candidate": "#D55E00", "gene-backed": "#0072B2", "backbone-only": "#009E73", "confirmed": "#7E57C2",
     "poly": "#0072B2", "dark": "#222222", "grey": "#999999", "amber": "#E69F00"}
SETS = ["candidate", "gene-backed", "backbone-only", "confirmed"]


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    m = re.search(r"GC[AF]_(\d+\.\d+)", str(a))
    return m.group(1) if m else None


def rank(s, pre):
    for t in str(s).split(";"):
        t = t.strip()
        if t.startswith(pre):
            return t[3:]
    return ""


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0, c - h), min(1, c + h)


def yerr(p, lo, hi):
    p = np.asarray(p, float)
    return np.vstack([np.clip(p - np.asarray(lo, float), 0, None),
                      np.clip(np.asarray(hi, float) - p, 0, None)])


def load(pa_path, class_path, besthits_path, meta_path):
    pa = pd.read_csv(pa_path, sep="\t", dtype=str, keep_default_na=False)
    for c in ["n_island_absent", "n_same_species_absent", "n_same_genus_absent"]:
        pa[c] = pd.to_numeric(pa[c], errors="coerce")
    pa = pa[pa["mge_class"] == "plasmid"].copy()
    if "key" not in pa.columns:
        pa["key"] = pa["accession"].astype(str) + "||" + pa["island_id"].astype(str)
    cls = pd.read_csv(class_path, sep="\t", dtype=str, keep_default_na=False)
    cls["key"] = cls["accession"] + "||" + cls["island_id"]
    cls["k2"] = cls["accession"] + "__" + cls["island_id"]
    cls["len_kb"] = pd.to_numeric(cls["length_bp"], errors="coerce") / 1000
    cls["gp"] = pd.to_numeric(cls["genomad_plasmid_score"], errors="coerce")
    hall = pd.to_numeric(cls["plasmid_hallmark"], errors="coerce").fillna(0) > 0
    cls["maint"] = (cls["rep_gene"] == "1") | (cls["par_gene"] == "1") | hall
    if besthits_path and os.path.exists(besthits_path):
        bh = pd.read_csv(besthits_path, sep="\t", dtype=str, keep_default_na=False)
        cls["tier"] = cls["k2"].map(dict(zip(bh["island_id"], bh["tier"])))
    else:
        cls["tier"] = ""
    cls["confirmed"] = cls["tier"] == "known_plasmid"
    cls["dbpos"] = cls["tier"].isin(["known_plasmid", "similar_backbone"])
    cls["set"] = np.where(cls["confirmed"], "confirmed",
                  np.where(cls["maint"], "gene-backed",
                  np.where(cls["dbpos"], "backbone-only", "candidate")))
    md = pd.read_csv(meta_path, sep="\t", dtype=str, keep_default_na=False, usecols=["accession", "gtdb_taxonomy"])
    md["nkey"] = md["accession"].map(nkey)
    md["host_class"] = md["gtdb_taxonomy"].map(lambda s: rank(s, "c__"))
    md = md.drop_duplicates("nkey")
    pa["nkey"] = pa["accession"].map(nkey)
    pa = pa.merge(cls[["key", "set", "len_kb", "site_class", "gp"]], on="key", how="left")
    pa = pa.merge(md[["nkey", "host_class"]], on="nkey", how="left")
    pa["poly"] = pa["n_island_absent"] > 0
    pa["ssp"] = pa["n_same_species_absent"] > 0
    pa["sg_only"] = (pa["n_same_genus_absent"] > 0) & (~pa["ssp"])
    pa["cat"] = np.where(pa["ssp"], "same_species",
                np.where(pa["sg_only"], "same_genus",
                np.where(pa["poly"], "cross", "not_poly")))
    return pa


# ---------------- panels ----------------
def panel_relatedness(ax, pa):
    n = len(pa)
    order = ["same_species", "same_genus", "cross", "not_poly"]
    labs = {"same_species": "same-species\npolymorphic", "same_genus": "same-genus\n(diff species)",
            "cross": "cross-taxon /\nunresolved", "not_poly": "not polymorphic\n(no empty site)"}
    counts = [int((pa["cat"] == k).sum()) for k in order]
    left = 0
    for k, c in zip(order, counts):
        ax.barh(0, c, left=left, color=C["same_species" if k == "same_species" else
                                        "same_genus" if k == "same_genus" else
                                        "cross" if k == "cross" else "not_poly"],
                edgecolor="white", linewidth=1)
        if c / n > 0.03:
            ax.text(left + c / 2, 0, f"{c}\n{100*c/n:.0f}%", ha="center", va="center",
                    color="white" if k in ("same_species",) else C["dark"], fontsize=8.5, fontweight="bold")
        left += c
    ax.set_xlim(0, n); ax.set_ylim(-0.5, 0.5); ax.set_yticks([])
    ax.set_xlabel(f"plasmid islands (n={n})")
    ax.set_title("Strain-level present / absent status of plasmid islands")
    ax.legend(handles=[Patch(facecolor=C[k2], label=labs[k].replace("\n", " "))
                       for k, k2 in zip(order, ["same_species", "same_genus", "cross", "not_poly"])],
              loc="upper center", bbox_to_anchor=(0.5, -0.35), ncol=2, fontsize=7.5, frameon=False)


def panel_spectrum(ax, pa):
    v = pa.loc[pa["ssp"], "n_same_species_absent"].dropna().astype(int)
    cap = 15
    vc = np.clip(v, 0, cap)
    ax.hist(vc, bins=np.arange(1, cap + 2) - 0.5, color=C["same_species"], edgecolor=C["dark"], linewidth=0.3)
    ax.axvline(v.median(), ls="--", color=C["amber"], lw=1.2, label=f"median = {int(v.median())}")
    ax.set_xticks(list(range(1, cap + 1)))
    ax.set_xticklabels([str(i) for i in range(1, cap)] + [f"{cap}+"], fontsize=7)
    ax.set_xlabel("conspecific strains with the empty site")
    ax.set_ylabel("plasmid islands")
    ax.set_title(f"Depth of polymorphism (n={len(v)} same-species; max {int(v.max())})")
    ax.legend(fontsize=8, frameon=False)


def panel_by_confidence(ax, pa):
    present = [s for s in SETS if (pa["set"] == s).any()]
    x = np.arange(len(present)); w = 0.38
    poly = []; ssp = []; sslo = []; sshi = []; ns = []
    for s in present:
        sub = pa[pa["set"] == s]; n = len(sub); ns.append(n)
        poly.append(sub["poly"].mean() * 100)
        p, lo, hi = wilson(int(sub["ssp"].sum()), n)
        ssp.append(p * 100); sslo.append(lo * 100); sshi.append(hi * 100)
    ax.bar(x - w / 2, poly, w, color=C["grey"], edgecolor=C["dark"], linewidth=0.4, label="polymorphic")
    ax.bar(x + w / 2, ssp, w, color=C["same_species"], edgecolor=C["dark"], linewidth=0.4, label="same-species polymorphic")
    ax.errorbar(x + w / 2, ssp, yerr=yerr(ssp, sslo, sshi), fmt="none", ecolor=C["dark"], elinewidth=0.7, capsize=2)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{s}\n(n={n})" for s, n in zip(present, ns)], fontsize=7.5)
    ax.set_ylabel("% of plasmid islands"); ax.set_ylim(0, 100)
    ax.set_title("Strain variability by plasmid-confidence set")
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")


def panel_size(ax, pa):
    groups = [("same-species\npolymorphic", pa[pa["ssp"]]),
              ("polymorphic\n(other)", pa[pa["poly"] & ~pa["ssp"]]),
              ("not\npolymorphic", pa[~pa["poly"]])]
    data = [g["len_kb"].dropna().values for _, g in groups]
    cols = [C["same_species"], C["same_genus"], C["not_poly"]]
    bx = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    for patch, c in zip(bx["boxes"], cols):
        patch.set_facecolor(c); patch.set_alpha(0.9); patch.set_edgecolor(C["dark"])
    for med in bx["medians"]:
        med.set_color(C["dark"])
    ax.set_yscale("log")
    ax.set_xticklabels([f"{lab}\n(n={len(g)})" for lab, g in groups], fontsize=7.5)
    ax.set_ylabel("island length (kb, log)")
    a = pa.loc[pa["poly"], "len_kb"].dropna(); b = pa.loc[~pa["poly"], "len_kb"].dropna()
    if len(a) > 5 and len(b) > 5:
        p = stats.mannwhitneyu(a, b).pvalue
        ax.text(0.97, 0.96, f"polymorphic vs not\nMann–Whitney P={p:.1e}", transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color=C["dark"])
    ax.set_title("Polymorphic plasmid islands are smaller")


def panel_host_class(ax, pa, top=8):
    keep = pa["host_class"].replace("", np.nan).dropna()
    order = keep.value_counts().head(top).index.tolist()
    ss = [int(((pa["host_class"] == c) & pa["ssp"]).sum()) for c in order]
    op = [int(((pa["host_class"] == c) & pa["poly"] & ~pa["ssp"]).sum()) for c in order]
    npn = [int(((pa["host_class"] == c) & ~pa["poly"]).sum()) for c in order]
    y = np.arange(len(order))[::-1]
    ax.barh(y, ss, color=C["same_species"], edgecolor="white", linewidth=0.4, label="same-species polymorphic")
    ax.barh(y, op, left=ss, color=C["same_genus"], edgecolor="white", linewidth=0.4, label="other polymorphic")
    ax.barh(y, npn, left=np.array(ss) + np.array(op), color=C["not_poly"], edgecolor="white", linewidth=0.4, label="not polymorphic")
    ax.set_yticks(y); ax.set_yticklabels(order, fontsize=7.5)
    ax.set_xlabel("plasmid islands")
    ax.set_title("Host-class distribution (haloarchaea-dominated)")
    ax.legend(fontsize=7, frameon=False, loc="lower right")


def panel_site(ax, pa):
    sc = pa["site_class"].replace("", np.nan).dropna().unique()
    order = [s for s in ["tRNA/tmRNA", "protein/other"] if s in set(pa["site_class"])]
    x = np.arange(len(order)); w = 0.38
    poly = []; ssp = []; lo = []; hi = []; ns = []
    for s in order:
        sub = pa[pa["site_class"] == s]; n = len(sub); ns.append(n)
        poly.append(sub["poly"].mean() * 100)
        p, l, h = wilson(int(sub["poly"].sum()), n); lo.append(l * 100); hi.append(h * 100)
        ssp.append(sub["ssp"].mean() * 100)
    ax.bar(x - w / 2, poly, w, color=C["grey"], edgecolor=C["dark"], linewidth=0.4, label="polymorphic")
    ax.errorbar(x - w / 2, poly, yerr=yerr(poly, lo, hi), fmt="none", ecolor=C["dark"], elinewidth=0.7, capsize=2)
    ax.bar(x + w / 2, ssp, w, color=C["same_species"], edgecolor=C["dark"], linewidth=0.4, label="same-species polymorphic")
    ax.set_xticks(x); ax.set_xticklabels([f"{s}\n(n={n})" for s, n in zip(order, ns)], fontsize=7.5)
    ax.set_ylabel("% of plasmid islands"); ax.set_ylim(0, 100)
    ax.set_title("Polymorphism by integration-site type")
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")


def run(pa_path, class_path, besthits_path, meta_path, outdir):
    os.makedirs(outdir, exist_ok=True)
    pa = load(pa_path, class_path, besthits_path, meta_path)
    sys.stderr.write(f"[plot] plasmid islands: {len(pa)}; polymorphic {int(pa.poly.sum())}; "
                     f"same-species {int(pa.ssp.sum())}\n")
    panels = [("fig_pa_01_relatedness", panel_relatedness, (6.6, 2.8)),
              ("fig_pa_02_emptysite_spectrum", panel_spectrum, (6.0, 4.0)),
              ("fig_pa_03_by_confidence", panel_by_confidence, (6.2, 4.0)),
              ("fig_pa_04_size", panel_size, (5.6, 4.0)),
              ("fig_pa_05_host_class", panel_host_class, (6.4, 4.0)),
              ("fig_pa_06_site", panel_site, (5.2, 4.0))]
    for name, fn, size in panels:
        fig, ax = plt.subplots(figsize=size)
        fn(ax, pa)
        save(fig, outdir, name)
    # combined main figure (2x3)
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.2))
    panel_relatedness(axes[0, 0], pa)
    panel_by_confidence(axes[0, 1], pa)
    panel_spectrum(axes[0, 2], pa)
    panel_size(axes[1, 0], pa)
    panel_host_class(axes[1, 1], pa)
    panel_site(axes[1, 2], pa)
    fig.suptitle("Strain-level presence/absence of plasmid islands across the archaeal reference set",
                 fontweight="bold", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save(fig, outdir, "fig_pa_main")
    print(f"[plot] wrote 7 figures (PNG+SVG) -> {outdir}")
    return pa


def selftest():
    import tempfile
    rng = np.random.default_rng(0); n = 400
    d = tempfile.mkdtemp()
    accs = [f"GCA_{i:09d}.1" for i in range(n)]
    iid = [f"NoNick.{i}.K" for i in range(n)]
    nabs = rng.integers(0, 12, n)
    nssp = np.where(nabs > 0, rng.integers(0, nabs + 1), 0)
    pa = pd.DataFrame({"accession": accs, "island_id": iid, "mge_class": "plasmid",
                       "n_island_absent": nabs, "n_same_species_absent": nssp,
                       "n_same_genus_absent": np.where((nabs > 0) & (nssp == 0), 1, 0)})
    pp = os.path.join(d, "pa.tsv"); pa.to_csv(pp, sep="\t", index=False)
    cls = pd.DataFrame({"accession": accs, "island_id": iid,
                        "length_bp": rng.integers(5000, 80000, n), "plasmid_hallmark": "0",
                        "rep_gene": np.where(rng.random(n) < 0.12, "1", "0"), "par_gene": "0",
                        "genomad_plasmid_score": rng.uniform(0.7, 0.99, n).round(3),
                        "site_class": rng.choice(["tRNA/tmRNA", "protein/other"], n)})
    cp = os.path.join(d, "cls.tsv"); cls.to_csv(cp, sep="\t", index=False)
    md = pd.DataFrame({"accession": [f"GB_GCA_{i:09d}.1" for i in range(n)],
                       "gtdb_taxonomy": ["d__Archaea;p__Halobacteriota;c__Halobacteria;o__O;f__F;g__G;s__S"] * n})
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    pa2 = run(pp, cp, "", mp, os.path.join(d, "out"))
    assert (pa2["mge_class"] == "plasmid").all() and len(pa2) == n
    for f in ["fig_pa_01_relatedness", "fig_pa_03_by_confidence", "fig_pa_main"]:
        assert os.path.exists(os.path.join(d, "out", f + ".svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pa", default="island_analysis/island_presence_absence.tsv")
    ap.add_argument("--classification", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--besthits", default="island_analysis/island_plasmid_comparison/besthits_with_confidence.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/presence_absence_figures")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.pa, a.classification, a.besthits, a.meta, a.outdir)
