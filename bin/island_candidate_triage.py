#!/usr/bin/env python3
"""
island_candidate_triage.py  (idea 8)

The plasmid-island analysis hinges on the 925 islands that geNomad scored as plasmid but that
carry no detectable Rep/Par/hallmark gene and match no known plasmid beyond a local module.
This script triages those 925 on INTRINSIC features that need no new tool, benchmarked against
the islands we are sure about: the 8 confirmed (database-identical) and the gene-backed plasmid
islands (Rep/Par/hallmark present). The aim is to split the 925 into those that look like intact,
cleanly-integrated plasmids (whose replicon gene is merely undetected) versus gene-poor,
host-composition, no-integrase sequences that look like relics or mis-scored chromosome.

Features (same measurement basis for every set): gene density (CDS/kb), compositional
foreignness |island-host GC|, integrase present, integration at a tRNA/tmRNA site, length,
geNomad plasmid score. Plasmid-consistency criteria are calibrated on the gene-backed +
confirmed template, then applied to the candidates; all thresholds are recorded.

Inputs:  --class-tsv island_mge_classification.tsv  --besthits besthits_with_confidence.tsv
         --ref summary_statistics/...final.tsv (799 reference; size/GC context only)
Outputs (--outdir island_analysis/extra_analyses/candidate_triage):
  candidate_triage.tsv, triage_summary.tsv, feature_stats_by_set.tsv
  fig_ct_01_features_by_set.{png,svg}  fig_ct_02_integration_context.{png,svg}
  fig_ct_03_candidate_tiers.{png,svg}

Run: python3 island_candidate_triage.py  |  self-test: python3 island_candidate_triage.py --selftest
"""
import argparse, os, sys, warnings
import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
warnings.filterwarnings("ignore")
COL = {"confirmed": "#009E73", "gene": "#0072B2", "cand": "#D55E00", "ref": "#999999",
       "amber": "#E69F00", "dark": "#222222", "grey": "#999999"}
AME_DGC = 0.05  # |island-host GC| amelioration threshold (matches classify_and_analyze_islands.py)


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def run(class_tsv, besthits, ref, outdir):
    os.makedirs(outdir, exist_ok=True)
    df = pd.read_csv(class_tsv, sep="\t", dtype=str)
    df = df[df["mge_class"] == "plasmid"].copy()
    df["key"] = df["accession"].astype(str) + "__" + df["island_id"].astype(str)
    bh = pd.read_csv(besthits, sep="\t", dtype=str)
    df = df.merge(bh[["island_id", "tier"]].rename(columns={"island_id": "key"}), on="key", how="left")
    cov = df["tier"].notna().sum()
    sys.stderr.write(f"[triage] {len(df)} plasmid islands; tier joined for {cov}\n")

    # numeric features
    df["len"] = pd.to_numeric(df["length_bp"], errors="coerce")
    df["len_kb"] = df["len"] / 1000.0
    df["n_cds_n"] = pd.to_numeric(df["n_cds"], errors="coerce")
    df["gene_density"] = df["n_cds_n"] / df["len_kb"]
    df["abs_dGC"] = pd.to_numeric(df["delta_GC"], errors="coerce").abs()
    df["gp"] = pd.to_numeric(df["genomad_plasmid_score"], errors="coerce")
    df["integrase"] = (df["has_integrase"].astype(str) == "1").astype(int)
    df["trna"] = (df["site_class"].astype(str) == "tRNA/tmRNA").astype(int)
    hall = pd.to_numeric(df["plasmid_hallmark"], errors="coerce").fillna(0) > 0
    df["maint"] = ((df["rep_gene"].astype(str) == "1") | (df["par_gene"].astype(str) == "1") | hall).astype(int)

    df["confirmed"] = (df["tier"] == "known_plasmid").astype(int)
    df["dbpos"] = df["tier"].isin(["known_plasmid", "similar_backbone"]).astype(int)
    df["likely"] = ((df["dbpos"] == 1) | (df["maint"] == 1)).astype(int)
    df["candidate"] = (df["likely"] == 0).astype(int)

    # set labels
    def setlab(r):
        if r["confirmed"]:
            return "confirmed"
        if r["maint"]:
            return "gene-backed"
        if r["candidate"]:
            return "candidate"
        return "other-likely"   # similar_backbone w/o gene
    df["set"] = df.apply(setlab, axis=1)
    n = df["set"].value_counts().to_dict()
    sys.stderr.write(f"[triage] sets: {n}\n")

    # template = gene-backed + confirmed -> calibrate plasmid-consistent ranges
    tmpl = df[(df["maint"] == 1) | (df["confirmed"] == 1)]
    gd_p25 = float(np.nanpercentile(tmpl["gene_density"], 25))

    # Host-chromosome GC offset is deliberately NOT a criterion: plasmid and chromosomal GC are
    # typically similar, so |island-host GC| does not indicate plasmid identity (if anything it
    # tracks recent foreign origin, which would argue against, not for, a plasmid). Integrase is
    # also uninformative (every TIGER/Islander island is integrase-flanked). The triage therefore
    # rests on the two intrinsic signals that vary and bear on being a genuine, intact integrative
    # element: gene density (intact vs gene-poor) and tRNA/tmRNA site-specific integration. A small
    # clearly gene-poor tail is flagged relic/artifact-like on an absolute floor.
    GD_RELIC = 0.6   # CDS/kb; below the ~5th percentile of confirmed+gene-backed plasmids (~0.76)
    cand = df[df["candidate"] == 1].copy()
    cand["C1_gene_density"] = (cand["gene_density"] >= gd_p25).astype(int)   # intact, plasmid-grade gene density
    cand["C2_trna_site"] = cand["trna"]                                      # site-specific integration
    cand["criteria_met"] = cand[["C1_gene_density", "C2_trna_site"]].sum(axis=1)

    def tier(r):
        if r["gene_density"] < GD_RELIC:
            return "gene-poor (relic/artifact-like)"
        if r["C1_gene_density"] == 1 and r["C2_trna_site"] == 1:
            return "intact, site-specific integration"
        return "ambiguous"
    cand["triage_tier"] = cand.apply(tier, axis=1)
    cand_out = cand[["key", "accession", "island_id", "tier", "len_kb", "gene_density",
                     "integrase", "trna", "abs_dGC", "gp", "C1_gene_density",
                     "C2_trna_site", "criteria_met", "triage_tier"]]
    cand_out.to_csv(os.path.join(outdir, "candidate_triage.tsv"), sep="\t", index=False)
    TIERS = ["intact, site-specific integration", "ambiguous", "gene-poor (relic/artifact-like)"]
    tsum = cand["triage_tier"].value_counts().reindex(TIERS).fillna(0).astype(int)
    tsum.to_csv(os.path.join(outdir, "triage_summary.tsv"), sep="\t", header=["n_candidates"])

    # feature stats by set
    sets = ["confirmed", "gene-backed", "candidate"]
    fr = []
    for s in sets:
        g = df[df["set"] == s]
        fr.append(dict(set=s, n=len(g),
                       median_gene_density=g["gene_density"].median(),
                       median_abs_dGC=g["abs_dGC"].median(),
                       median_len_kb=g["len_kb"].median(),
                       frac_integrase=g["integrase"].mean(),
                       frac_trna=g["trna"].mean(),
                       median_genomad=g["gp"].median()))
    fstats = pd.DataFrame(fr)
    fstats.to_csv(os.path.join(outdir, "feature_stats_by_set.tsv"), sep="\t", index=False)

    # reference plasmid sizes (context)
    refdf = None
    if ref and os.path.exists(ref):
        try:
            refdf = pd.read_csv(ref, sep="\t", dtype=str)
            refdf["len_kb"] = pd.to_numeric(refdf["size_bp"], errors="coerce") / 1000.0
        except Exception:
            refdf = None

    # ---- fig 1: feature distributions by set ----
    palette = {"confirmed": COL["confirmed"], "gene-backed": COL["gene"], "candidate": COL["cand"]}

    def box_panel(ax, col, title, logy=False, add_ref=False):
        data, labs, cols = [], [], []
        for s in sets:
            v = df.loc[df["set"] == s, col].dropna()
            data.append(v.values); labs.append(f"{s}\n(n={len(v)})"); cols.append(palette[s])
        if add_ref and refdf is not None:
            v = refdf["len_kb"].dropna()
            data.append(v.values); labs.append(f"reference 799\n(n={len(v)})"); cols.append(COL["ref"])
        bx = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
        for patch, c in zip(bx["boxes"], cols):
            patch.set_facecolor(c); patch.set_alpha(0.85); patch.set_edgecolor(COL["dark"])
        for med in bx["medians"]:
            med.set_color(COL["dark"])
        ax.set_xticklabels(labs, fontsize=7)
        ax.set_title(title, fontsize=9)
        if logy:
            ax.set_yscale("log")

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.1))
    box_panel(axes[0], "gene_density", "Gene density (CDS / kb)")
    axes[0].axhline(gd_p25, ls="--", lw=0.8, color=COL["amber"])
    axes[0].text(0.5, gd_p25, f" template P25={gd_p25:.2f}", fontsize=6.5, color=COL["amber"], va="bottom")
    box_panel(axes[1], "len_kb", "Length (kb)", logy=True, add_ref=True)
    box_panel(axes[2], "gp", "geNomad plasmid score")
    a = df.loc[df.set == "candidate", "gene_density"].dropna()
    b = df.loc[df.set == "gene-backed", "gene_density"].dropna()
    if len(a) > 5 and len(b) > 5:
        u, p = stats.mannwhitneyu(a, b)
        axes[0].text(0.98, 0.97, f"cand vs gene-backed\nMann–Whitney P={p:.1e}", transform=axes[0].transAxes,
                     ha="right", va="top", fontsize=6.5, color=COL["dark"])
    fig.suptitle("Intrinsic features of plasmid islands: confirmed vs gene-backed vs candidate\n"
                 "(host-GC offset excluded: plasmid and chromosomal GC are typically similar)",
                 fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.86])
    save(fig, outdir, "fig_ct_01_features_by_set")

    # ---- fig 2: integration context ----
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    x = np.arange(len(sets)); w = 0.38
    fi = [df.loc[df.set == s, "integrase"].mean() for s in sets]
    ft = [df.loc[df.set == s, "trna"].mean() for s in sets]
    ax.bar(x - w / 2, fi, w, color=COL["gene"], edgecolor=COL["dark"], linewidth=0.4, label="integrase present")
    ax.bar(x + w / 2, ft, w, color=COL["amber"], edgecolor=COL["dark"], linewidth=0.4, label="tRNA/tmRNA site")
    ax.set_xticks(x); ax.set_xticklabels([f"{s}\n(n={n.get(s,0)})" for s in sets])
    ax.set_ylabel("fraction of islands")
    ax.set_ylim(0, 1.05)
    ax.set_title("Clean MGE-integration signals by set")
    ax.legend(fontsize=7, frameon=False)
    save(fig, outdir, "fig_ct_02_integration_context")

    # ---- fig 3: candidate triage tiers + criteria-met ----
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.9))
    order = TIERS
    cols3 = [COL["confirmed"], COL["amber"], COL["cand"]]
    counts = [int((cand["triage_tier"] == t).sum()) for t in order]
    axes[0].bar(range(3), counts, color=cols3, edgecolor=COL["dark"], linewidth=0.4)
    axes[0].set_xticks(range(3))
    axes[0].set_xticklabels(["intact +\nsite-specific", "ambiguous", "gene-poor\n(relic/artifact)"], fontsize=7.5)
    for i, c in enumerate(counts):
        axes[0].text(i, c, f" {c}\n({c/len(cand):.0%})", ha="center", va="bottom", fontsize=8)
    axes[0].set_ylabel("candidate islands")
    axes[0].set_ylim(0, max(counts) * 1.18)
    axes[0].set_title(f"Triage of the {len(cand)} gene-less candidates")
    cm = cand["criteria_met"].value_counts().reindex([0, 1, 2]).fillna(0).astype(int)
    axes[1].bar(cm.index, cm.values, color=COL["gene"], edgecolor=COL["dark"], linewidth=0.4)
    axes[1].set_xticks([0, 1, 2])
    axes[1].set_xlabel("intactness criteria met (of 2)")
    axes[1].set_ylabel("candidate islands")
    axes[1].set_title("C1 gene density ≥ template P25 · C2 tRNA/tmRNA site\n(host-GC offset not used)")
    save(fig, outdir, "fig_ct_03_candidate_tiers")

    print("== candidate triage ==")
    print(f"sets: confirmed {n.get('confirmed',0)} | gene-backed {n.get('gene-backed',0)} | "
          f"candidate {n.get('candidate',0)} | other-likely {n.get('other-likely',0)}")
    print(f"template gene-density P25 = {gd_p25:.2f} CDS/kb ; gene-poor floor < {GD_RELIC} CDS/kb ; "
          f"host-GC offset NOT used (plasmid~=chromosome GC)")
    print("candidate triage tiers (integrase non-informative: all islands integrase-flanked):")
    for t in order:
        c = int((cand["triage_tier"] == t).sum())
        print(f"  {t:34s} {c:4d} ({c/len(cand):.0%})")
    print("feature medians by set:")
    print(fstats.to_string(index=False))
    print(f"figures + tables -> {outdir}")
    return df, cand


def selftest():
    rng = np.random.default_rng(7)
    rows = []
    # 8 confirmed: intact, integrase, trna, foreign
    for i in range(8):
        rows.append(dict(kind="known_plasmid", rep=0, par=0, hall=0, integ=1, trna=1,
                         length=rng.integers(20000, 60000), ncds=lambda L: 0, dgc=-0.08))
    # 130 gene-backed: rep/par present, intact
    for i in range(130):
        rows.append(dict(kind="novel", rep=1, par=0, hall=0, integ=1, trna=1,
                         length=rng.integers(15000, 50000), ncds=0, dgc=-0.06))
    # 400 candidates: mix of intact (plasmid-like) and gene-poor relics
    for i in range(400):
        intact = rng.random() < 0.4
        rows.append(dict(kind="novel", rep=0, par=0, hall=0,
                         integ=int(intact or rng.random() < 0.3),
                         trna=int(intact or rng.random() < 0.5),
                         length=rng.integers(8000, 40000),
                         ncds=0, dgc=(-0.08 if intact else -0.01)))
    recs = []
    for i, r in enumerate(rows):
        L = int(r["length"])
        dens = (1.05 if r["kind"] != "relic" else 0.4)
        ncds = max(1, int(L / 1000 * (1.05 if (r["integ"] and abs(r["dgc"]) > 0.04) else 0.5)))
        recs.append(dict(accession=f"GCA_{i:09d}.1", island_id=f"isl{i}", mge_class="plasmid",
                         length_bp=L, n_cds=ncds, n_genes=ncds, delta_GC=r["dgc"],
                         rep_gene=r["rep"], par_gene=r["par"], plasmid_hallmark=r["hall"],
                         relaxase=0, has_integrase=r["integ"],
                         site_class=("tRNA/tmRNA" if r["trna"] else "protein/other"),
                         genomad_plasmid_score=round(rng.uniform(0.7, 0.99), 3)))
    cls = pd.DataFrame(recs)
    bh = pd.DataFrame({"island_id": [f"{r.accession}__{r.island_id}" for r in cls.itertuples()],
                       "tier": [("known_plasmid" if i < 8 else "novel") for i in range(len(cls))]})
    import tempfile
    d = tempfile.mkdtemp()
    cp = os.path.join(d, "c.tsv"); cls.to_csv(cp, sep="\t", index=False)
    bp = os.path.join(d, "b.tsv"); bh.to_csv(bp, sep="\t", index=False)
    df, cand = run(cp, bp, None, os.path.join(d, "out"))
    assert (df["set"] == "confirmed").sum() == 8
    assert (df["set"] == "candidate").sum() == 400
    assert (cand["triage_tier"] == "intact, site-specific integration").sum() > 0
    assert (cand["triage_tier"] == "gene-poor (relic/artifact-like)").sum() > 0
    assert os.path.exists(os.path.join(d, "out", "fig_ct_03_candidate_tiers.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--class-tsv", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--besthits", default="island_analysis/island_plasmid_comparison/besthits_with_confidence.tsv")
    ap.add_argument("--ref", default="summary_statistics/plasmids_clusters_d0.01.representatives.gcf_filled.seqfilled.withpath.mge.filtered.final.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/candidate_triage")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.class_tsv, a.besthits, a.ref, a.outdir)
