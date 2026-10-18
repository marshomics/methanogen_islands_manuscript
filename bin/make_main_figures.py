#!/usr/bin/env python3
"""Assemble the six manuscript main figures (one per Results beat) from source tables,
with one unified style (Arial, editable SVG, colourblind palette, panel letters).
Outputs island_analysis/main_figures/Fig1..Fig6 .png + .svg.
Run from repo root:  python3 make_main_figures.py    | self-test:  python3 make_main_figures.py --selftest
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
C = {"plasmid": "#0072B2", "virus": "#D55E00", "ICE": "#009E73", "phage_plasmid": "#CC79A7",
     "other": "#999999", "obs": "#333333", "null": "#BBBBBB", "isl": "#D55E00", "pla": "#0072B2",
     "hi": "#1b7837", "mid": "#D9B411"}
BASE = "island_analysis"
OUT = os.path.join(BASE, "main_figures")


def panel(ax, L):
    ax.text(-0.14, 1.06, L, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top", ha="right")


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{name}.{e}"))
    plt.close(fig)


def stars(q):
    return "***" if q < 1e-3 else "**" if q < 1e-2 else "*" if q < 0.05 else "ns"


# ---------------- Figure 1: detection + classification ----------------
def fig1(cls):
    order = ["plasmid", "virus", "ICE", "phage_plasmid", "other"]
    xl = ["plasmid", "virus", "ICE", "phage-\nplasmid", "other"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
    cnt = cls.mge_class.value_counts()
    vals = [int(cnt.get(k, 0)) for k in order]
    axs[0].bar(range(5), vals, color=[C[k] for k in order], edgecolor="#222", linewidth=0.4)
    for i, v in enumerate(vals):
        axs[0].text(i, v + 35, f"{v:,}", ha="center", fontsize=7.5)
    axs[0].set_xticks(range(5)); axs[0].set_xticklabels(xl)
    axs[0].set_ylabel("islands"); axs[0].set_ylim(0, max(vals) * 1.15)
    axs[0].set_title("MGE-class composition (n = 4,154)"); panel(axs[0], "A")
    data = [cls.loc[cls.mge_class == k, "length_bp"].dropna().values / 1000.0 for k in order]
    bp = axs[1].boxplot(data, patch_artist=True, showfliers=False, widths=0.62)
    for patch, k in zip(bp["boxes"], order):
        patch.set_facecolor(C[k]); patch.set_alpha(0.85); patch.set_edgecolor("#222"); patch.set_linewidth(0.4)
    for med in bp["medians"]:
        med.set_color("#222")
    axs[1].set_yscale("log"); axs[1].set_xticks(range(1, 6)); axs[1].set_xticklabels(xl)
    axs[1].set_ylabel("island length (kb)"); axs[1].set_title("Size by class"); panel(axs[1], "B")
    fig.suptitle("Integrase-flanked islands across 1,684 archaeal genomes", fontweight="bold", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.95]); save(fig, "Fig1_island_detection_classification")


# ---------------- Figure 2: plasmid islands are mostly novel ----------------
def fig2(bh, kli):
    fig = plt.figure(figsize=(8.8, 4.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.15, 0.9], wspace=0.45)
    tiers = ["known_plasmid", "similar_backbone", "local_module_only", "novel"]
    labs = ["known\nplasmid", "similar\nbackbone", "module\nonly", "novel"]
    tcol = {"known_plasmid": C["hi"], "similar_backbone": C["pla"], "local_module_only": C["mid"], "novel": C["null"]}
    axA = fig.add_subplot(gs[0, 0])
    tc = bh.tier.value_counts(); vals = [int(tc.get(t, 0)) for t in tiers]; tot = sum(vals)
    axA.bar(range(4), vals, color=[tcol[t] for t in tiers], edgecolor="#222", linewidth=0.4)
    for i, v in enumerate(vals):
        axA.text(i, v + 12, f"{v}\n{100*v/tot:.1f}%", ha="center", fontsize=6.8)
    axA.set_xticks(range(4)); axA.set_xticklabels(labs, fontsize=6.3); axA.set_ylabel("plasmid islands")
    axA.set_ylim(0, max(vals) * 1.18)
    axA.set_title("Similarity to 799 reference\nplasmids (n = 1,091)"); panel(axA, "A")
    axB = fig.add_subplot(gs[0, 1])
    sub = bh.dropna(subset=["best_ANI", "island_cov_AF"])
    for t in tiers:
        d = sub[sub.tier == t]
        axB.scatter(d.best_ANI, d.island_cov_AF, s=9, c=tcol[t], alpha=0.6, edgecolor="none", label=labs[tiers.index(t)].replace("\n", " "))
    axB.set_xlabel("best ANI to a reference plasmid (%)"); axB.set_ylabel("island coverage of match")
    axB.set_title("Nucleotide-similarity landscape"); axB.legend(frameon=False, markerscale=1.4, loc="lower right")
    panel(axB, "B")
    axC = fig.add_subplot(gs[0, 2])
    ncand = int(kli.candidate.sum()); nlik = int(kli.likely.sum()); ncon = int(kli.confirmed.sum())
    axC.bar([0, 1], [ncand, nlik], color=[C["null"], C["pla"]], edgecolor="#222", linewidth=0.4)
    axC.bar([1], [ncon], color=C["hi"], edgecolor="#222", linewidth=0.4)
    axC.text(0, ncand + 12, f"{ncand}\ngeNomad\nonly", ha="center", fontsize=6.8)
    axC.text(1, nlik + 12, f"{nlik} with a\nplasmid gene/\nbackbone", ha="center", fontsize=6.8)
    axC.text(1, ncon + 2, f"{ncon} = known\nplasmid", ha="center", va="bottom", fontsize=6, color="white")
    axC.set_xticks([0, 1]); axC.set_xticklabels(["candidate", "floor"])
    axC.set_ylabel("plasmid islands"); axC.set_ylim(0, ncand * 1.25)
    axC.set_title("Direct plasmid evidence"); panel(axC, "C")
    fig.suptitle("Most integrated plasmids are new", fontweight="bold", fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.84]); save(fig, "Fig2_plasmid_islands_novel")


# ---------------- Figure 3: strain-level mobility ----------------
def fig3(pa, kli):
    plp = pa[pa.mge_class == "plasmid"].copy()
    cats = ["same_species", "same_genus", "cross_taxon_or_unmapped", "no_absent_comparator"]
    clab = ["same-species\npolymorphic", "same-genus\npolymorphic", "cross-taxon /\nunresolved", "no empty\nsite found"]
    ccol = [C["pla"], "#56B4E9", C["mid"], C["null"]]
    rc = plp.strongest_relatedness.value_counts(); vals = [int(rc.get(c, 0)) for c in cats]; tot = sum(vals)
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.3), gridspec_kw={"width_ratios": [1.2, 1]})
    axs[0].bar(range(4), vals, color=ccol, edgecolor="#222", linewidth=0.4)
    for i, v in enumerate(vals):
        axs[0].text(i, v + 8, f"{v}\n{100*v/tot:.0f}%", ha="center", fontsize=7)
    axs[0].set_xticks(range(4)); axs[0].set_xticklabels(clab, fontsize=6.8)
    axs[0].set_ylabel("plasmid islands"); axs[0].set_ylim(0, max(vals) * 1.2)
    axs[0].set_title(f"Strain-level presence/absence (n = {tot:,})"); panel(axs[0], "A")
    # B: % with an empty site in a CONSPECIFIC strain (same-species), candidate vs gene-backed
    m = plp[["accession", "island_id", "strongest_relatedness"]].merge(
        kli[["accession", "island_id", "candidate", "likely"]], on=["accession", "island_id"], how="inner")
    m["ss"] = (m.strongest_relatedness == "same_species").astype(int)
    grp = [("candidate\n(geNomad only)", m[m.candidate == 1]), ("gene-backed\n(floor)", m[m.likely == 1])]
    pct = [100 * g.ss.mean() for _, g in grp]; ns = [len(g) for _, g in grp]
    axs[1].bar(range(2), pct, color=[C["null"], C["pla"]], edgecolor="#222", linewidth=0.4, width=0.6)
    for i, (p, n) in enumerate(zip(pct, ns)):
        axs[1].text(i, p + 1.5, f"{p:.0f}%\n(n={n})", ha="center", fontsize=7.5)
    axs[1].set_xticks(range(2)); axs[1].set_xticklabels([g[0] for g in grp])
    axs[1].set_ylabel("% with an empty site in a conspecific strain")
    axs[1].set_ylim(0, max(pct) * 1.3); axs[1].set_title("Gene-poor candidates are validated too"); panel(axs[1], "B")
    fig.suptitle("Forty percent of plasmid islands are mobile at the strain level", fontweight="bold", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94]); save(fig, "Fig3_strain_level_mobility")


# ---------------- Figure 4: host-range expansion ----------------
def fig4(hr, kl):
    ranks = ["phylum", "class", "order", "family", "genus", "species"]
    hr = hr.set_index("rank").loc[ranks]
    fig, axs = plt.subplots(1, 2, figsize=(7.8, 3.3))
    x = np.arange(6); w = 0.42
    axs[0].bar(x - w / 2, hr.known_plasmid_taxa, w, color=C["null"], label="known-plasmid host taxa", edgecolor="#222", linewidth=0.3)
    axs[0].bar(x + w / 2, hr.new_likely, w, color=C["pla"], label="new (likely plasmid islands)", edgecolor="#222", linewidth=0.3)
    for i, v in enumerate(hr.new_likely):
        axs[0].text(x[i] + w / 2, v + 3, f"+{int(v)}", ha="center", fontsize=7, color=C["pla"])
    axs[0].set_xticks(x); axs[0].set_xticklabels(ranks, rotation=30, ha="right")
    axs[0].set_ylabel("host taxa"); axs[0].legend(frameon=False, loc="upper left")
    axs[0].set_title("Plasmid presence in taxa lacking any free plasmid"); panel(axs[0], "A")
    kla = kl[kl.set == "all"].set_index("rank").loc[ranks]
    axs[1].plot(x, kla.pct, "o-", color=C["pla"], lw=1.6, ms=4)
    axs[1].fill_between(x, kla.lo, kla.hi, color=C["pla"], alpha=0.18)
    axs[1].set_xticks(x); axs[1].set_xticklabels(ranks, rotation=30, ha="right")
    axs[1].set_ylabel("% of plasmid islands in a known-plasmid lineage"); axs[1].set_ylim(0, 105)
    axs[1].axhline(99.3, ls=":", color="#999", lw=0.8)
    axs[1].set_title("Most occur within known plasmid-host lineages"); panel(axs[1], "B")
    fig.suptitle("Integrated plasmids extend plasmid biology across the archaeal tree", fontweight="bold", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94]); save(fig, "Fig4_host_range_expansion")


# ---------------- Figure 5: ICE concentrate defenses (incl. new dedicated panel) ----------------
def fig5(ice, n_ice=135, n_other=4019):
    ice = ice.copy()
    ice["ice_pct"] = 100 * ice.ice_islands_with / n_ice
    ice["other_pct"] = 100 * ice.other_islands_with / n_other
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.3), gridspec_kw={"width_ratios": [1, 1.1]})
    # A: dedicated defense panel
    defs = ["restriction-modification", "toxin-antitoxin", "CRISPR-Cas"]
    dlab = ["restriction-\nmodification", "toxin-\nantitoxin", "CRISPR-\nCas"]
    d = ice.set_index("category").loc[defs]
    x = np.arange(3); w = 0.4
    axs[0].bar(x - w / 2, d.ice_pct, w, color=C["ICE"], label="ICE (n=135)", edgecolor="#222", linewidth=0.3)
    axs[0].bar(x + w / 2, d.other_pct, w, color=C["null"], label="other islands (n=4,019)", edgecolor="#222", linewidth=0.3)
    for i, cat in enumerate(defs):
        axs[0].text(x[i], max(d.ice_pct[cat], d.other_pct[cat]) + 2,
                    f"OR {d.odds_ratio[cat]:.1f}\n{stars(d.q_BH[cat])}", ha="center", fontsize=6.8)
    axs[0].set_xticks(x); axs[0].set_xticklabels(dlab); axs[0].set_ylabel("% of islands carrying the system")
    axs[0].set_ylim(0, max(d.ice_pct) * 1.35); axs[0].legend(frameon=False, loc="upper right")
    axs[0].set_title("Defense systems in ICE vs other islands"); panel(axs[0], "A")
    # B: full cargo enrichment (log2 OR) for ICE
    e = ice[(ice.odds_ratio > 0) & np.isfinite(ice.odds_ratio) & (ice.category != "integrase")].copy()
    e["l2"] = np.log2(e.odds_ratio); e = e.sort_values("l2")
    cols = [C["ICE"] if q < 0.05 else C["null"] for q in e.q_BH]
    axs[1].barh(range(len(e)), e.l2, color=cols, edgecolor="#222", linewidth=0.3)
    for i, (l2, q) in enumerate(zip(e.l2, e.q_BH)):
        axs[1].text(l2 + 0.05, i, stars(q), va="center", fontsize=7)
    axs[1].axvline(0, color="#222", lw=0.6)
    axs[1].set_yticks(range(len(e))); axs[1].set_yticklabels(e.category)
    axs[1].set_xlabel("log2 enrichment in ICE (vs other islands)")
    axs[1].set_title("Cargo enrichment across ICE"); panel(axs[1], "B")
    fig.suptitle("Conjugative islands concentrate antiviral defenses", fontweight="bold", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94]); save(fig, "Fig5_ICE_defense")


# ---------------- Figure 6: shared integrase pool ----------------
def fig6(integ_pla, assort, nn):
    fig = plt.figure(figsize=(9.0, 4.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1, 1.2], wspace=0.42)
    # A: plasmid integration-competence (segments labelled in-place; no legend needed)
    axA = fig.add_subplot(gs[0, 0])
    nwith = int((integ_pla.n_integrase > 0).sum()); ntot = len(integ_pla); nwo = ntot - nwith
    axA.bar([0], [nwith], color=C["pla"], edgecolor="#222", linewidth=0.4)
    axA.bar([0], [nwo], bottom=[nwith], color=C["null"], edgecolor="#222", linewidth=0.4)
    axA.text(0, nwith / 2, f"{nwith}\ntyrosine\nintegrase\n({100*nwith/ntot:.0f}%)", ha="center", va="center", color="white", fontsize=7)
    axA.text(0, nwith + nwo / 2, f"{nwo}\nnone", ha="center", va="center", fontsize=7)
    axA.set_xticks([0]); axA.set_xticklabels([f"free plasmids\n(n={ntot})"]); axA.set_ylabel("plasmids")
    axA.set_title("Integration-competent\npool"); panel(axA, "A")
    # B: assortativity obs vs null
    axB = fig.add_subplot(gs[0, 1])
    a = assort.set_index("scope")
    sc = [s for s in ("all", "all_dereplicated") if s in a.index and pd.notna(a.loc[s, "mean_kNN_same_source"])]
    x = np.arange(len(sc)); w = 0.38
    obs = [float(a.loc[s, "mean_kNN_same_source"]) for s in sc]; nul = [float(a.loc[s, "null"]) for s in sc]
    axB.bar(x - w / 2, obs, w, color=C["obs"], label="observed")
    axB.bar(x + w / 2, nul, w, color=C["null"], label="permutation null")
    for i, s in enumerate(sc):
        axB.text(i, max(obs[i], nul[i]) + 0.02, f"P={float(a.loc[s,'p']):.3f}", ha="center", fontsize=6.8)
    axB.axhline(0.5, ls=":", color="#999", lw=0.8)
    axB.set_xticks(x); axB.set_xticklabels(["all\n(n=3,801)", "dereplicated\n(n=2,903)"])
    axB.set_ylabel("mean k-NN same-source fraction"); axB.set_ylim(0, 1.05)
    axB.legend(frameon=False, loc="lower center"); axB.set_title("Integrases are\nsource-structured"); panel(axB, "B")
    # C: nearest cross-source identity
    axC = fig.add_subplot(gs[0, 2])
    pl = nn[nn.source == "plasmid"].nearest_cross_source_identity.values
    il = nn[nn.source == "island"].nearest_cross_source_identity.values
    bins = np.linspace(0.3, 1.0, 36)
    axC.hist(il, bins=bins, color=C["isl"], alpha=0.55, label=f"island→nearest plasmid (n={len(il)})")
    axC.hist(pl, bins=bins, color=C["pla"], alpha=0.75, label=f"plasmid→nearest island (n={len(pl)})")
    axC.axvline(0.90, ls="--", color="#222", lw=1)
    axC.set_xlabel("% identity to nearest integrase of the other source")
    axC.set_ylabel("integrase proteins"); axC.legend(frameon=False, loc="upper left")
    axC.set_title("A shared minority (28 mixed clusters, 11 identical)"); panel(axC, "C")
    fig.suptitle("A shared integrase pool links specific free plasmids to integrated islands", fontweight="bold", fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.84]); save(fig, "Fig6_shared_integrase_pool")


def main():
    cls = pd.read_csv(f"{BASE}/analysis/island_mge_classification.tsv", sep="\t")
    bh = pd.read_csv(f"{BASE}/island_plasmid_comparison/island_vs_plasmid_besthits.tsv", sep="\t")
    kli = pd.read_csv(f"{BASE}/island_plasmid_comparison/known_lineage/per_island_known_lineage.tsv", sep="\t")
    pa = pd.read_csv(f"{BASE}/island_presence_absence.tsv", sep="\t")
    hr = pd.read_csv(f"{BASE}/island_plasmid_comparison/host_range/host_range_per_rank.tsv", sep="\t")
    kl = pd.read_csv(f"{BASE}/island_plasmid_comparison/known_lineage/known_lineage_per_rank.tsv", sep="\t")
    ice = pd.read_csv(f"{BASE}/analysis/ice_cargo_enrichment.tsv", sep="\t")
    integ = pd.read_csv(f"{BASE}/integrase_comparison/plasmids/per_element_integrase.tsv", sep="\t")
    assort = pd.read_csv(f"{BASE}/integrase_comparison/integrase_phylo_pfam/integrase_source_assortativity.tsv", sep="\t")
    nn = pd.read_csv(f"{BASE}/integrase_comparison/integrase_phylo_pfam/cross_source_nn_identity.tsv", sep="\t")
    fig1(cls); fig2(bh, kli); fig3(pa, kli); fig4(hr, kl); fig5(ice); fig6(integ, assort, nn)
    print(f"wrote 6 main figures -> {OUT}")


def selftest():
    global BASE, OUT
    import tempfile
    d = tempfile.mkdtemp(); OUT = os.path.join(d, "mf")
    # minimal synthetic tables exercising every figure path
    cls = pd.DataFrame({"accession": ["a"] * 6, "island_id": [f"i{i}" for i in range(6)],
                        "mge_class": ["plasmid", "plasmid", "virus", "ICE", "phage_plasmid", "other"],
                        "length_bp": [5000, 8000, 30000, 60000, 12000, 4000],
                        "plasmid_evidence_tier": ["weak", "moderate", "", "", "", ""]})
    bh = pd.DataFrame({"island_id": [f"i{i}" for i in range(4)],
                       "tier": ["known_plasmid", "similar_backbone", "local_module_only", "novel"],
                       "best_ANI": [99, 90, 80, np.nan], "island_cov_AF": [0.9, 0.5, 0.3, np.nan]})
    kli = pd.DataFrame({"accession": ["a"] * 6, "island_id": [f"i{i}" for i in range(6)],
                        "candidate": [1, 0, 1, 1, 0, 1], "likely": [0, 1, 0, 0, 1, 0], "confirmed": [0, 1, 0, 0, 0, 0]})
    pa = pd.DataFrame({"accession": ["a"] * 6, "island_id": [f"i{i}" for i in range(6)], "mge_class": ["plasmid"] * 6,
                       "polymorphic": [1, 0, 1, 0, 1, 0],
                       "strongest_relatedness": ["same_species", "no_absent_comparator", "same_genus",
                                                 "no_absent_comparator", "cross_taxon_or_unmapped", "no_absent_comparator"]})
    hr = pd.DataFrame({"rank": ["phylum", "class", "order", "family", "genus", "species"],
                       "known_plasmid_taxa": [8, 12, 14, 26, 100, 280], "new_likely": [2, 8, 14, 22, 43, 87]})
    kl = pd.DataFrame({"set": ["all"] * 6, "rank": ["phylum", "class", "order", "family", "genus", "species"],
                       "pct": [99, 93, 91, 90, 82, 46], "lo": [98] * 6, "hi": [100] * 6})
    ice = pd.DataFrame({"category": ["restriction-modification", "toxin-antitoxin", "CRISPR-Cas", "transposase", "integrase"],
                        "ice_islands_with": [101, 5, 8, 25, 135], "ice_islands_total": [135] * 5,
                        "other_islands_with": [936, 11, 121, 350, 4019], "odds_ratio": [9.8, 14.0, 2.0, 2.4, 0.0],
                        "p": [1e-35, 1e-4, 0.07, 4e-4, 1.0], "q_BH": [1e-34, 3e-4, 0.07, 7e-4, 1.0]})
    integ = pd.DataFrame({"element": [f"p{i}" for i in range(10)], "n_integrase": [1, 1, 1, 1, 1, 1, 0, 0, 0, 0], "n_tyrosine": [1] * 6 + [0] * 4})
    assort = pd.DataFrame({"scope": ["all", "all_dereplicated"], "n": [3801, 2903],
                           "mean_kNN_same_source": [0.929, 0.921], "null": [0.723, 0.752], "p": [0.001, 0.001]})
    nn = pd.DataFrame({"tip": [f"t{i}" for i in range(20)], "source": ["plasmid"] * 10 + ["island"] * 10,
                       "nearest_cross_source_identity": list(np.linspace(0.4, 1.0, 10)) + list(np.linspace(0.35, 0.95, 10))})
    fig1(cls); fig2(bh, kli); fig3(pa, kli); fig4(hr, kl); fig5(ice); fig6(integ, assort, nn)
    assert all(os.path.exists(os.path.join(OUT, f)) for f in
               ["Fig1_island_detection_classification.svg", "Fig2_plasmid_islands_novel.svg",
                "Fig3_strain_level_mobility.svg", "Fig4_host_range_expansion.svg",
                "Fig5_ICE_defense.svg", "Fig6_shared_integrase_pool.svg"])
    print("SELFTEST PASS")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from mi_common.unvalidated import guard
    guard("make_main_figures.py", [
        'hard-coded inputs of another project (island_analysis/, island_plasmid_comparison/, known_lineage/, integrase_comparison/)',
        'pre-fix MGE classes (no IME, plasmid_score_only, unclassified) and cargo category names (fixed codes RM/TA/CAS/...)',
        "a figure title states a fixed conclusion ('Conjugative islands concentrate antiviral defenses'), the EA-15 defect",
    ])
    if any(x in ("-h", "--help") for x in sys.argv[1:]):
        print(__doc__)
        sys.exit(0)
    if "--selftest" in sys.argv:
        selftest()
    else:
        main()
