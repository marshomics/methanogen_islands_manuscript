#!/usr/bin/env python3
"""
island_plasmid_known_lineage.py

Question: are the 1,091 plasmid-classified islands found in lineages that ALREADY contain a
plasmid in the reference set? For each island we take its host genome's GTDB lineage and ask, at
each rank (species -> phylum), whether that taxon hosts at least one of the 799 reference
plasmids. This is the per-island, island-weighted complement of the host-range EXPANSION analysis
(which counted unique NEW taxa); here the unit is the island, so heavily-sampled clades count many
times.

Defensible reading: a high fraction in already-plasmid-bearing lineages is consistent with the
calls being genuine plasmids (they occur where plasmids are documented, not in plasmid-free corners
of the tree). It is NOT independent proof: (1) both the islands and the reference oversample the
same clades (haloarchaea), so co-membership partly reflects shared sampling; (2) taxonomic
co-membership is a lineage-level prior, not island-level evidence; (3) "no reference plasmid in the
lineage" only means absent from THIS reference, so the novel-lineage fraction is a floor.

Inputs (defaults wired to the repo):
  --class-tsv island_mge_classification.tsv   --besthits besthits_with_confidence.tsv
  --meta ar53_metadata_r232.tsv               --ref 799-plasmid representatives .final.tsv
Outputs (--outdir island_analysis/island_plasmid_comparison/known_lineage):
  per_island_known_lineage.tsv, known_lineage_per_rank.tsv, novel_lineage_islands.tsv
  fig_kl_01_pct_in_known_lineage.{png,svg}  fig_kl_02_most_specific_rank.{png,svg}
  fig_kl_03_host_class_composition.{png,svg}

Run: python3 island_plasmid_known_lineage.py   |   self-test: python3 island_plasmid_known_lineage.py --selftest
"""
import argparse, os, re, sys
import numpy as np
import pandas as pd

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
COL = {"all": "#0072B2", "cand": "#D55E00", "none": "#D55E00", "halo": "#009E73",
       "grey": "#999999", "dark": "#222222"}
RANKS = ["phylum", "class", "order", "family", "genus", "species"]
RANKS_FINE_FIRST = list(reversed(RANKS))  # species -> phylum


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    return m.group(1) if m else None


def parse_tax(s):
    o = {k: "" for k in RANKS}
    pref = {"p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
    if isinstance(s, str):
        for tok in s.split(";"):
            tok = tok.strip()
            if len(tok) > 3 and tok[1] == "_" and tok[0] in pref:
                o[pref[tok[0]]] = tok[3:]
    return o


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


def build_refsets(ref):
    rs = {}
    for r in RANKS:
        col = "gtdb_" + r
        rs[r] = set(x for x in ref[col].dropna().astype(str) if x and x.lower() != "nan")
    return rs


def run(class_tsv, besthits, meta, ref_path, outdir):
    os.makedirs(outdir, exist_ok=True)
    ref = pd.read_csv(ref_path, sep="\t", dtype=str)
    refset = build_refsets(ref)
    sys.stderr.write("[ref] host taxa: " + ", ".join(f"{r}={len(refset[r])}" for r in RANKS) + "\n")

    cls = pd.read_csv(class_tsv, sep="\t", dtype=str)
    pl = cls[cls["mge_class"] == "plasmid"].copy()
    n_total = len(pl)
    md = pd.read_csv(meta, sep="\t", dtype=str, usecols=["accession", "gtdb_taxonomy"])
    md["nkey"] = md["accession"].map(nkey)
    md = md.dropna(subset=["nkey"]).drop_duplicates("nkey")
    tax = md["gtdb_taxonomy"].map(parse_tax)
    for r in RANKS:
        md[r] = [t[r] for t in tax]
    pl["nkey"] = pl["accession"].map(nkey)
    pl = pl.merge(md[["nkey"] + RANKS], on="nkey", how="left")
    pl = pl[pl["phylum"].notna() & (pl["phylum"] != "")].copy()
    sys.stderr.write(f"[islands] {len(pl)}/{n_total} plasmid islands mapped to a GTDB host lineage\n")

    # confidence sets via besthits tier + gene content
    bh = pd.read_csv(besthits, sep="\t", dtype=str)
    tier = dict(zip(bh["island_id"], bh["tier"]))
    pl["key"] = pl["accession"] + "__" + pl["island_id"]
    pl["sim_tier"] = pl["key"].map(tier)
    hall = pd.to_numeric(pl["plasmid_hallmark"], errors="coerce").fillna(0) > 0
    pl["maint"] = ((pl["rep_gene"] == "1") | (pl["par_gene"] == "1") | hall)
    pl["dbpos"] = pl["sim_tier"].isin(["known_plasmid", "similar_backbone"])
    pl["confirmed"] = pl["sim_tier"] == "known_plasmid"
    pl["likely"] = pl["dbpos"] | pl["maint"]
    pl["candidate"] = ~pl["likely"]

    # per-island in-reference flags + most-specific known rank
    for r in RANKS:
        pl["inref_" + r] = pl[r].isin(refset[r])

    def most_specific(row):
        for r in RANKS_FINE_FIRST:
            if row["inref_" + r]:
                return r
        return "none"
    pl["known_rank"] = pl.apply(most_specific, axis=1)
    pl["in_known_lineage_any"] = pl["known_rank"] != "none"

    out_cols = ["key", "accession", "island_id"] + RANKS + ["sim_tier", "candidate", "likely",
               "confirmed"] + ["inref_" + r for r in RANKS] + ["known_rank", "in_known_lineage_any"]
    pl[out_cols].to_csv(os.path.join(outdir, "per_island_known_lineage.tsv"), sep="\t", index=False)
    pl[pl["known_rank"] == "none"][["accession", "island_id"] + RANKS].to_csv(
        os.path.join(outdir, "novel_lineage_islands.tsv"), sep="\t", index=False)

    sets = {"all": pl, "candidate (925)": pl[pl["candidate"]],
            "likely (166)": pl[pl["likely"]], "confirmed (8)": pl[pl["confirmed"]]}

    # per-rank fraction table
    rows = []
    for sname, sub in sets.items():
        for r in RANKS:
            k = int(sub["inref_" + r].sum()); n = len(sub)
            p, lo, hi = wilson(k, n)
            rows.append(dict(set=sname, rank=r, n_in_reference_lineage=k, n_total=n,
                             pct=round(100 * p, 1), lo=round(100 * lo, 1), hi=round(100 * hi, 1)))
        a = int(sub["in_known_lineage_any"].sum())
        rows.append(dict(set=sname, rank="ANY_rank", n_in_reference_lineage=a, n_total=len(sub),
                         pct=round(100 * a / len(sub), 1) if len(sub) else np.nan, lo=np.nan, hi=np.nan))
    per_rank = pd.DataFrame(rows)
    per_rank.to_csv(os.path.join(outdir, "known_lineage_per_rank.tsv"), sep="\t", index=False)

    # ---- fig 1: per-rank % in a reference-plasmid lineage (all vs candidates) ----
    order_lr = ["species", "genus", "family", "order", "class", "phylum"]
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    x = np.arange(len(order_lr)); w = 0.38
    for i, (sname, c) in enumerate((("all", COL["all"]), ("candidate (925)", COL["cand"]))):
        sub = per_rank[per_rank.set == sname].set_index("rank")
        vals = [sub.loc[r, "pct"] for r in order_lr]
        lo = [sub.loc[r, "lo"] for r in order_lr]; hi = [sub.loc[r, "hi"] for r in order_lr]
        nlab = int(sub.loc["species", "n_total"])
        ax.bar(x + (i - 0.5) * w, vals, w, color=c, edgecolor=COL["dark"], linewidth=0.4,
               label=f"{sname} (n={nlab})")
        ax.errorbar(x + (i - 0.5) * w, vals, yerr=yerr(vals, lo, hi), fmt="none",
                    ecolor=COL["dark"], elinewidth=0.7, capsize=2)
    ax.set_xticks(x); ax.set_xticklabels(order_lr)
    ax.set_ylabel("% of islands whose host lineage\nalready hosts a reference plasmid")
    ax.set_ylim(0, 105)
    ax.set_title("Plasmid islands occur in lineages already known to carry plasmids")
    ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    save(fig, outdir, "fig_kl_01_pct_in_known_lineage")

    # ---- fig 2: most-specific rank at which the lineage is already plasmid-bearing ----
    seg = ["species", "genus", "family", "order", "class", "phylum", "none"]
    ramp = ["#08519c", "#3182bd", "#6baed6", "#9ecae1", "#c6dbef", "#deebf7", COL["none"]]
    fig, ax = plt.subplots(figsize=(6.8, 3.6))
    setnames = ["all", "candidate (925)", "likely (166)"]
    ypos = np.arange(len(setnames))
    for yi, sname in enumerate(setnames):
        sub = sets[sname]; n = len(sub)
        left = 0
        for s, c in zip(seg, ramp):
            frac = (sub["known_rank"] == s).mean() * 100 if n else 0
            ax.barh(yi, frac, left=left, color=c, edgecolor="white", linewidth=0.5)
            if frac >= 5:
                ax.text(left + frac / 2, yi, f"{frac:.0f}", ha="center", va="center",
                        fontsize=7, color=("white" if s in ("species", "genus", "none") else COL["dark"]))
            left += frac
    ax.set_yticks(ypos); ax.set_yticklabels([f"{s}\n(n={len(sets[s])})" for s in setnames])
    ax.set_xlim(0, 100); ax.set_xlabel("% of islands")
    ax.set_title("Most specific rank at which the host lineage already has a reference plasmid")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=c, label=s) for s, c in zip(seg, ramp)],
              fontsize=7, frameon=False, ncol=7, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    save(fig, outdir, "fig_kl_02_most_specific_rank")

    # ---- fig 3: host-class composition (sampling context for the caveat) ----
    cc = pl["class"].value_counts().head(8)
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    colors = [COL["halo"] if c == "Halobacteria" else COL["grey"] for c in cc.index]
    ax.barh(np.arange(len(cc))[::-1], cc.values, color=colors, edgecolor=COL["dark"], linewidth=0.4)
    ax.set_yticks(np.arange(len(cc))[::-1]); ax.set_yticklabels(cc.index)
    ax.set_xlabel("plasmid islands (host class)")
    ax.set_title("Host-class composition: islands and reference are both haloarchaea-dominated\n"
                 "(so lineage overlap partly reflects shared sampling)")
    save(fig, outdir, "fig_kl_03_host_class_composition")

    # console
    a = sets["all"]
    print("== plasmid islands in already-plasmid-bearing lineages ==")
    print(f"mapped plasmid islands: {len(a)} / {n_total}")
    for r in order_lr:
        k = int(a["inref_" + r].sum())
        print(f"  {r:8s}: {k}/{len(a)} = {100*k/len(a):.1f}% in a reference-plasmid {r}")
    print(f"  ANY rank: {int(a['in_known_lineage_any'].sum())}/{len(a)} = "
          f"{100*a['in_known_lineage_any'].mean():.1f}%")
    print(f"  islands in NO reference-plasmid lineage at any rank: {int((a['known_rank']=='none').sum())}")
    print(f"  context: {100*(a['class']=='Halobacteria').mean():.0f}% of islands are Halobacteria (haloarchaea)")
    print(f"outputs -> {outdir}")
    return pl, per_rank


def selftest():
    ref = pd.DataFrame({
        "gtdb_phylum": ["Halobacteriota", "Thermoproteota"],
        "gtdb_class": ["Halobacteria", "Thermoproteia"],
        "gtdb_order": ["Halobacterales", "Sulfolobales"],
        "gtdb_family": ["Haloferacaceae", "Sulfolobaceae"],
        "gtdb_genus": ["Halorubrum", "Saccharolobus"],
        "gtdb_species": ["Halorubrum ezzemoulense", "Saccharolobus shibatae"],
    })
    refset = build_refsets(ref)
    assert refset["genus"] == {"Halorubrum", "Saccharolobus"}
    # island in known species, known genus only, and a wholly novel phylum
    def tx(p, c, o, f, g, s):
        return f"d__Archaea;p__{p};c__{c};o__{o};f__{f};g__{g};s__{s}"
    cls = pd.DataFrame({
        "accession": ["GCA_000000001.1", "GCA_000000002.1", "GCA_000000003.1"],
        "island_id": ["i1", "i2", "i3"], "mge_class": "plasmid",
        "rep_gene": "0", "par_gene": "0", "plasmid_hallmark": "0"})
    md = pd.DataFrame({
        "accession": ["GB_GCA_000000001.1", "GB_GCA_000000002.1", "GB_GCA_000000003.1"],
        "gtdb_taxonomy": [
            tx("Halobacteriota", "Halobacteria", "Halobacterales", "Haloferacaceae", "Halorubrum", "Halorubrum ezzemoulense"),
            tx("Halobacteriota", "Halobacteria", "Halobacterales", "Haloferacaceae", "Halorubrum", "Halorubrum NOVELsp"),
            tx("Nanobdellota", "Nanobdellia", "Nanobdellales", "Nanobdellaceae", "NovGen", "NovGen sp1")]})
    bh = pd.DataFrame({"island_id": ["GCA_000000001.1__i1", "GCA_000000002.1__i2", "GCA_000000003.1__i3"],
                       "tier": ["novel", "novel", "novel"]})
    import tempfile
    d = tempfile.mkdtemp()
    cp = os.path.join(d, "c.tsv"); cls.to_csv(cp, sep="\t", index=False)
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    bp = os.path.join(d, "b.tsv"); bh.to_csv(bp, sep="\t", index=False)
    rp = os.path.join(d, "r.tsv"); ref.to_csv(rp, sep="\t", index=False)
    pl, per = run(cp, bp, mp, rp, os.path.join(d, "out"))
    kr = dict(zip(pl.island_id, pl.known_rank))
    assert kr["i1"] == "species", kr      # exact species in reference
    assert kr["i2"] == "genus", kr        # genus in reference, species not
    assert kr["i3"] == "none", kr         # novel phylum -> no reference plasmid at any rank
    assert os.path.exists(os.path.join(d, "out", "fig_kl_02_most_specific_rank.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--class-tsv", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--besthits", default="island_analysis/island_plasmid_comparison/besthits_with_confidence.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--ref", default="summary_statistics/plasmids_clusters_d0.01.representatives.gcf_filled.seqfilled.withpath.mge.filtered.final.tsv")
    ap.add_argument("--outdir", default="island_analysis/island_plasmid_comparison/known_lineage")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.class_tsv, a.besthits, a.meta, a.ref, a.outdir)
