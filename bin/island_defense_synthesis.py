#!/usr/bin/env python3
"""
island_defense_synthesis.py  (idea 7)

Host-MGE conflict at the genome level, synthesising two modules already in the pipeline
(defense_islands.py = DefenseFinder; crispr_match.py = spacer->island hits) into one picture:

  (1) Arms race / tolerance: does a genome's anti-MGE defense-system count rise or fall with
      its integrated-MGE load? Spearman + a negative-binomial GLM of island load on defense
      count, adjusted for genome size (bigger genomes carry more of both).
  (2) Self-targeting: which integrated islands are hit by their OWN host's CRISPR spacers
      (host of spacer == host of island)? Self-spacer hits flag active or recent host-MGE
      conflict; split by MGE class (viruses are expected to be targeted far more than plasmids).

These genome-level views are NOT produced by the island-level defense/CRISPR modules, so this
script consumes their outputs rather than recomputing them. Inputs are not on disk here, so the
logic is verified by --selftest and the real run is a plug-in of the two tables.

Inputs:
  --defense      DefenseFinder systems table (or defense_systems_annotated.tsv); genome accession
                 auto-detected, or set --defense-acc-col
  --crispr-hits  crispr_spacer_island_hits.tsv from crispr_match.py
  --counts       per_genome_class_counts.tsv     --meta ar53_metadata_r232.tsv
  --class-tsv    island_mge_classification.tsv (to label self-targeted islands by MGE class)
Outputs (--outdir island_analysis/extra_analyses/defense_synthesis):
  per_genome_defense_mge.tsv, self_targeting_by_class.tsv, arms_race_stats.tsv
  fig_df_01_arms_race.{png,svg}  fig_df_02_self_targeting.{png,svg}

Run: python3 island_defense_synthesis.py --defense df_systems.tsv --crispr-hits hits.tsv
Self-test: python3 island_defense_synthesis.py --selftest
"""
import argparse, os, re, sys, warnings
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
COL = {"blue": "#0072B2", "orange": "#D55E00", "green": "#009E73", "amber": "#E69F00",
       "purple": "#7E57C2", "grey": "#999999", "dark": "#222222"}
CLASSES = ["plasmid", "virus", "ICE", "phage_plasmid", "other"]
ACC_RE = re.compile(r"GC[AF]_\d+\.\d+")


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    return m.group(1) if m else None


def extract_acc(s):
    if not isinstance(s, str):
        return None
    m = ACC_RE.search(s)
    return m.group(0) if m else None


def defense_per_genome(defense_path, acc_col=None):
    df = pd.read_csv(defense_path, sep="\t", dtype=str)
    if acc_col and acc_col in df.columns:
        acc = df[acc_col].map(extract_acc)
    else:
        # pick the column whose values most often contain a GCA/GCF accession
        best, bestfrac = None, 0
        for c in df.columns:
            frac = df[c].astype(str).str.contains(ACC_RE).mean()
            if frac > bestfrac:
                best, bestfrac = c, frac
        if bestfrac < 0.5:
            raise SystemExit("Could not find a genome-accession column in the defense table; pass --defense-acc-col")
        acc = df[best].map(extract_acc)
        sys.stderr.write(f"[defense] genome accession taken from column '{best}'\n")
    df = df.assign(_acc=acc).dropna(subset=["_acc"])
    g = df.groupby("_acc").size().rename("defense_count").reset_index().rename(columns={"_acc": "accession"})
    return g


def run(defense, crispr_hits, counts, meta, class_tsv, outdir, acc_col=None):
    os.makedirs(outdir, exist_ok=True)
    pg = pd.read_csv(counts, sep="\t")
    for c in CLASSES:
        if c not in pg.columns:
            pg[c] = 0
    pg["islands_total"] = pg[CLASSES].sum(axis=1)
    pg["nkey"] = pg["accession"].map(nkey)

    md = pd.read_csv(meta, sep="\t", dtype=str, usecols=["accession", "genome_size"])
    md["nkey"] = md["accession"].map(nkey)
    md["genome_size"] = pd.to_numeric(md["genome_size"], errors="coerce")
    md = md.dropna(subset=["genome_size"]).drop_duplicates("nkey")

    dfg = defense_per_genome(defense, acc_col)
    dfg["nkey"] = dfg["accession"].map(nkey)

    g = pg.merge(md[["nkey", "genome_size"]], on="nkey", how="left")
    g = g.merge(dfg[["nkey", "defense_count"]], on="nkey", how="left")
    g["defense_count"] = g["defense_count"].fillna(0).astype(int)
    g = g.dropna(subset=["genome_size"])
    sys.stderr.write(f"[defense synthesis] {len(g)} genomes; defense annotated for {(g.defense_count>0).sum()}\n")

    # ---- self-targeting from CRISPR hits ----
    self_rows = None
    if crispr_hits and os.path.exists(crispr_hits):
        ch = pd.read_csv(crispr_hits, sep="\t", dtype=str)
        # expect columns identifying spacer host, island accession, island id, self flag
        # be tolerant about column names
        colmap = {c.lower(): c for c in ch.columns}
        def pick(*opts):
            for o in opts:
                if o in colmap:
                    return colmap[o]
            return None
        c_isl_acc = pick("island_accession", "target_accession", "island_acc", "tacc")
        c_isl_id = pick("island_id", "island")
        c_self = pick("relation", "self", "category", "targeting")
        # build island key and join mge_class
        cls = pd.read_csv(class_tsv, sep="\t", dtype=str)
        cls["key"] = cls["accession"].astype(str) + "__" + cls["island_id"].astype(str)
        keymap = dict(zip(cls["key"], cls["mge_class"]))
        if c_isl_acc and c_isl_id:
            ch["key"] = ch[c_isl_acc].astype(str) + "__" + ch[c_isl_id].astype(str)
        elif c_isl_id:
            ch["key"] = ch[c_isl_id].astype(str)
        else:
            ch["key"] = None
        ch["mge_class"] = ch["key"].map(keymap)
        if c_self:
            isself = ch[c_self].astype(str).str.lower().str.contains("self")
        else:
            isself = pd.Series(False, index=ch.index)
        ch["is_self"] = isself
        # per class: how many distinct islands targeted, and self-targeted
        tot_by_class = cls["mge_class"].value_counts()
        rows = []
        for cl in CLASSES:
            hit_isl = ch.loc[ch.mge_class == cl, "key"].nunique()
            self_isl = ch.loc[(ch.mge_class == cl) & (ch.is_self), "key"].nunique()
            rows.append(dict(mge_class=cl, n_islands=int(tot_by_class.get(cl, 0)),
                             targeted=hit_isl, self_targeted=self_isl,
                             frac_targeted=hit_isl / tot_by_class.get(cl, np.nan) if tot_by_class.get(cl, 0) else np.nan,
                             frac_self=self_isl / tot_by_class.get(cl, np.nan) if tot_by_class.get(cl, 0) else np.nan))
        self_rows = pd.DataFrame(rows)
        self_rows.to_csv(os.path.join(outdir, "self_targeting_by_class.tsv"), sep="\t", index=False)
        # add per-genome self-target count
        if c_isl_acc:
            sg = ch[ch.is_self].assign(_nk=ch.loc[ch.is_self, c_isl_acc].map(nkey))
            selfg = sg.groupby("_nk").size().rename("self_targeted_islands").reset_index().rename(columns={"_nk": "nkey"})
            g = g.merge(selfg, on="nkey", how="left")
            g["self_targeted_islands"] = g["self_targeted_islands"].fillna(0).astype(int)

    g.to_csv(os.path.join(outdir, "per_genome_defense_mge.tsv"), sep="\t", index=False)

    # ---- arms-race stats: Spearman + NB GLM ----
    rho, prho = stats.spearmanr(g["defense_count"], g["islands_total"])
    arm = [dict(test="spearman_defense_vs_islands", stat=rho, p=prho, n=len(g))]
    try:
        import statsmodels.api as sm
        d = g.copy()
        d["log10_size"] = np.log10(d["genome_size"])
        Z = pd.DataFrame({"defense_z": (d.defense_count - d.defense_count.mean()) / d.defense_count.std(ddof=0),
                          "size_z": (d.log10_size - d.log10_size.mean()) / d.log10_size.std(ddof=0)})
        Z = sm.add_constant(Z)
        y = d["islands_total"].astype(float).values
        poi = sm.GLM(y, Z, family=sm.families.Poisson()).fit()
        alpha = max(1e-3, sm.OLS(((y - poi.mu) ** 2 - y) / poi.mu, poi.mu).fit().params[0])
        res = sm.GLM(y, Z, family=sm.families.NegativeBinomial(alpha=alpha)).fit()
        arm.append(dict(test="NB_islands~defense(+size) IRR_per_SD_defense",
                        stat=float(np.exp(res.params["defense_z"])), p=float(res.pvalues["defense_z"]), n=len(d)))
    except Exception as ex:
        sys.stderr.write(f"  NB GLM skipped: {ex}\n")
    pd.DataFrame(arm).to_csv(os.path.join(outdir, "arms_race_stats.tsv"), sep="\t", index=False)

    # ---- fig 1: arms race ----
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.scatter(g["defense_count"], g["islands_total"], s=12, alpha=0.5, color=COL["blue"], edgecolor="none")
    if g["defense_count"].nunique() > 3:
        qb = pd.qcut(g["defense_count"].rank(method="first"), min(8, g["defense_count"].nunique()), labels=False)
        med = g.groupby(qb).agg(x=("defense_count", "median"), y=("islands_total", "median"))
        ax.plot(med["x"], med["y"], "-o", color=COL["orange"], ms=4, label="binned medians")
        ax.legend(fontsize=7, frameon=False)
    ax.set_xlabel("anti-MGE defense systems per genome")
    ax.set_ylabel("integrated islands per genome")
    ax.set_title(f"Defense vs MGE load (Spearman rho={rho:.2f}, P={prho:.1e})")
    save(fig, outdir, "fig_df_01_arms_race")

    # ---- fig 2: self-targeting by class ----
    if self_rows is not None:
        sr = self_rows[self_rows["n_islands"] > 0]
        fig, ax = plt.subplots(figsize=(6.0, 3.8))
        x = np.arange(len(sr)); w = 0.4
        ax.bar(x - w / 2, sr["frac_targeted"], w, color=COL["grey"], edgecolor=COL["dark"], linewidth=0.4, label="targeted by any spacer")
        ax.bar(x + w / 2, sr["frac_self"], w, color=COL["orange"], edgecolor=COL["dark"], linewidth=0.4, label="self-targeted (own host)")
        ax.set_xticks(x); ax.set_xticklabels(sr["mge_class"])
        ax.set_ylabel("fraction of islands")
        ax.set_title("CRISPR targeting of integrated islands by MGE class")
        ax.legend(fontsize=7, frameon=False)
        save(fig, outdir, "fig_df_02_self_targeting")

    print("== defense / MGE synthesis ==")
    print(pd.DataFrame(arm).to_string(index=False))
    if self_rows is not None:
        print(self_rows.to_string(index=False))
    print(f"figures + tables -> {outdir}")
    return g


def selftest():
    rng = np.random.default_rng(11)
    n = 600
    import tempfile
    d = tempfile.mkdtemp()
    size = rng.uniform(1.5e6, 5e6, n)
    accs = [f"GCA_{i:09d}.1" for i in range(n)]
    pg = pd.DataFrame({"accession": accs, "plasmid": rng.integers(0, 4, n), "virus": rng.integers(0, 3, n),
                       "ICE": rng.integers(0, 2, n), "phage_plasmid": 0, "other": rng.integers(0, 3, n)})
    cp = os.path.join(d, "c.tsv"); pg.to_csv(cp, sep="\t", index=False)
    md = pd.DataFrame({"accession": [f"GB_GCA_{i:09d}.1" for i in range(n)], "genome_size": size.astype(int).astype(str)})
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    # defense systems table: more systems in genomes with more islands (arms race)
    isl = pg[["plasmid", "virus", "ICE", "other"]].sum(axis=1).values
    dl = []
    for a, k in zip(accs, isl):
        for j in range(int(rng.poisson(1 + 0.5 * k))):
            dl.append(dict(sys_id=f"{a}__ctg_{j}", type="RM", subtype="RM_TypeII"))
    dfsys = pd.DataFrame(dl)
    dp = os.path.join(d, "df.tsv"); dfsys.to_csv(dp, sep="\t", index=False)
    # classification table (for class labels of crispr hits)
    clrows = []
    for a in accs[:200]:
        for t in ["isl1", "isl2"]:
            clrows.append(dict(accession=a, island_id=t, mge_class=rng.choice(["virus", "plasmid"], p=[0.6, 0.4])))
    cls = pd.DataFrame(clrows); cltp = os.path.join(d, "cls.tsv"); cls.to_csv(cltp, sep="\t", index=False)
    # crispr hits: viruses self-targeted more than plasmids
    hits = []
    for _, r in cls.iterrows():
        if r.mge_class == "virus" and rng.random() < 0.5:
            hits.append(dict(island_accession=r.accession, island_id=r.island_id, relation="self"))
        elif r.mge_class == "plasmid" and rng.random() < 0.1:
            hits.append(dict(island_accession=r.accession, island_id=r.island_id, relation="cross_species"))
    chp = os.path.join(d, "hits.tsv"); pd.DataFrame(hits).to_csv(chp, sep="\t", index=False)
    g = run(dp, chp, cp, mp, cltp, os.path.join(d, "out"))
    arm = pd.read_csv(os.path.join(d, "out", "arms_race_stats.tsv"), sep="\t")
    assert arm.iloc[0]["stat"] > 0  # positive defense-island association recovered
    st = pd.read_csv(os.path.join(d, "out", "self_targeting_by_class.tsv"), sep="\t").set_index("mge_class")
    assert st.loc["virus", "frac_self"] > st.loc["plasmid", "frac_self"]  # viruses self-targeted more
    assert os.path.exists(os.path.join(d, "out", "fig_df_02_self_targeting.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from mi_common.unvalidated import guard
    guard("island_defense_synthesis.py", [
        'counts anti-defense (Anti_CRISPR) systems as defense when given the raw DefenseFinder table (the DC-02 defect)',
        "joins genome size through a numeric accession key and drop_duplicates('nkey'): unkeyed genomes all inherit one size (the EA-06/EA-12 defect)",
        'pre-fix MGE classes (plasmid, virus, ICE, phage_plasmid, other)',
    ])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--defense", help="DefenseFinder systems table (or defense_systems_annotated.tsv)")
    ap.add_argument("--defense-acc-col", help="column holding the genome accession (else auto-detected)")
    ap.add_argument("--crispr-hits", help="crispr_spacer_island_hits.tsv from crispr_match.py")
    ap.add_argument("--counts", default="island_analysis/analysis/per_genome_class_counts.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--class-tsv", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/defense_synthesis")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.defense:
        run(a.defense, a.crispr_hits, a.counts, a.meta, a.class_tsv, a.outdir, acc_col=a.defense_acc_col)
    else:
        sys.exit("Provide --defense (DefenseFinder systems table); --crispr-hits optional. Or --selftest.")
