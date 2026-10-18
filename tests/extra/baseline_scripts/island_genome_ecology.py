#!/usr/bin/env python3
"""
island_genome_ecology.py  (idea 5)

Genome-intrinsic ecology of the mobilome: does a host genome's size, GC, or coding density
predict how many integrated islands it carries, once assembly fragmentation is controlled?
(Environmental ecology is out: there is no sample metadata. This is genome ecology only.)

The honest confounder is assembly contiguity: fragmented MAGs both look "smaller/odd" and lose
or split islands. So island count is modelled with a negative-binomial GLM that includes
log10(contig_count) and CheckM2 completeness as covariates, and the genome-size / GC / coding-
density effects are read AFTER that control. Bivariate Spearman correlations (including the
confounders) are reported alongside for transparency.

Denominator caveat: only island-bearing genomes are in per_genome_class_counts (no list of
zero-island surveyed genomes is available), so this models load GIVEN >=1 island, not presence.

Inputs:
  --counts island_analysis/analysis/per_genome_class_counts.tsv
  --meta   data/metadata/ar53_metadata_r232.tsv
Outputs (--outdir island_analysis/extra_analyses/genome_ecology):
  per_genome_traits.tsv, spearman_correlations.tsv, nb_glm_<resp>.tsv
  fig_ge_01_islands_vs_genomesize.{png,svg}
  fig_ge_02_load_vs_GC_coding.{png,svg}
  fig_ge_03_nb_coefficients.{png,svg}
  fig_ge_04_assembly_confound.{png,svg}

Run: python3 island_genome_ecology.py   |   self-test: python3 island_genome_ecology.py --selftest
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
COL = {"blue": "#0072B2", "green": "#009E73", "orange": "#D55E00", "amber": "#E69F00",
       "purple": "#7E57C2", "grey": "#999999", "dark": "#222222"}
PHYL_COL = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#7E57C2", "#999999"]
CLASSES = ["plasmid", "virus", "ICE", "phage_plasmid", "other"]


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    if m:
        return m.group(1)
    m = re.search(r"(\d{6,}\.\d+)", a)
    return m.group(1) if m else None


def phylum_of(s):
    if not isinstance(s, str):
        return ""
    for tok in s.split(";"):
        tok = tok.strip()
        if tok.startswith("p__"):
            return tok[3:]
    return ""


def nb_glm(df, resp, preds):
    """Negative-binomial GLM on standardized predictors. Returns coef table (IRR per SD)."""
    import statsmodels.api as sm
    d = df.dropna(subset=[resp] + preds).copy()
    Z = pd.DataFrame({p: (d[p] - d[p].mean()) / d[p].std(ddof=0) for p in preds})
    Z = sm.add_constant(Z)
    y = d[resp].astype(float).values
    # estimate alpha via a Poisson-then-NB2 aux regression, then fit NB GLM
    poi = sm.GLM(y, Z, family=sm.families.Poisson()).fit()
    mu = poi.mu
    aux = ((y - mu) ** 2 - y) / mu
    alpha = max(1e-3, sm.OLS(aux, mu).fit().params[0])
    res = sm.GLM(y, Z, family=sm.families.NegativeBinomial(alpha=alpha)).fit()
    ci = res.conf_int()
    out = pd.DataFrame({
        "term": res.params.index, "coef": res.params.values,
        "se": res.bse.values, "p": res.pvalues.values,
        "IRR_per_SD": np.exp(res.params.values),
        "IRR_lo": np.exp(ci[0].values), "IRR_hi": np.exp(ci[1].values),
    })
    out.attrs["alpha"] = alpha
    out.attrs["n"] = len(d)
    return out, d


def run(counts, meta, outdir):
    os.makedirs(outdir, exist_ok=True)
    pg = pd.read_csv(counts, sep="\t")
    for c in CLASSES:
        if c not in pg.columns:
            pg[c] = 0
    pg["islands"] = pg[CLASSES].sum(axis=1)
    pg["nkey"] = pg["accession"].map(nkey)

    md = pd.read_csv(meta, sep="\t", dtype=str,
                     usecols=["accession", "gtdb_taxonomy", "genome_size", "gc_percentage",
                              "coding_density", "n50_contigs", "contig_count", "checkm2_completeness"])
    md["nkey"] = md["accession"].map(nkey)
    md = md.drop_duplicates("nkey")
    md["phylum"] = md["gtdb_taxonomy"].map(phylum_of)
    g = pg.merge(md, on="nkey", how="left")
    for c in ["genome_size", "gc_percentage", "coding_density", "n50_contigs", "contig_count", "checkm2_completeness"]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    g = g.dropna(subset=["genome_size", "gc_percentage", "coding_density", "contig_count"]).copy()
    g["genome_Mb"] = g["genome_size"] / 1e6
    g["islands_per_Mb"] = g["islands"] / g["genome_Mb"]
    g["log10_genome_size"] = np.log10(g["genome_size"])
    g["log10_contig_count"] = np.log10(g["contig_count"].clip(lower=1))
    g.to_csv(os.path.join(outdir, "per_genome_traits.tsv"), sep="\t", index=False)
    sys.stderr.write(f"[genome ecology] {len(g)} island-bearing genomes with traits\n")

    # ---- Spearman correlations (expose confounders too) ----
    corr_rows = []
    for resp in ["islands", "islands_per_Mb", "plasmid", "virus"]:
        for trait in ["genome_Mb", "gc_percentage", "coding_density", "contig_count",
                      "n50_contigs", "checkm2_completeness"]:
            sub = g.dropna(subset=[resp, trait])
            if len(sub) >= 20:
                rho, p = stats.spearmanr(sub[resp], sub[trait])
                corr_rows.append(dict(response=resp, trait=trait, n=len(sub), spearman_rho=rho, p=p))
    corr = pd.DataFrame(corr_rows)
    corr.to_csv(os.path.join(outdir, "spearman_correlations.tsv"), sep="\t", index=False)

    # ---- NB GLM (adjusted effects) ----
    preds = ["log10_genome_size", "gc_percentage", "coding_density", "log10_contig_count", "checkm2_completeness"]
    glm_total, _ = nb_glm(g, "islands", preds)
    glm_total.to_csv(os.path.join(outdir, "nb_glm_islands.tsv"), sep="\t", index=False)
    for resp in ["plasmid", "virus"]:
        try:
            t, _ = nb_glm(g, resp, preds)
            t.to_csv(os.path.join(outdir, f"nb_glm_{resp}.tsv"), sep="\t", index=False)
        except Exception as ex:
            sys.stderr.write(f"  NB GLM {resp} skipped: {ex}\n")

    # ---- fig 1: islands vs genome size, colored by phylum ----
    top_ph = g["phylum"].value_counts().head(6).index.tolist()
    g["phylum_grp"] = np.where(g["phylum"].isin(top_ph), g["phylum"], "other")
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for i, ph in enumerate(top_ph + ["other"]):
        sub = g[g["phylum_grp"] == ph]
        ax.scatter(sub["genome_Mb"], sub["islands"], s=14, alpha=0.6,
                   color=PHYL_COL[i % len(PHYL_COL)], edgecolor="none", label=f"{ph} (n={len(sub)})")
    rho, p = stats.spearmanr(g["genome_Mb"], g["islands"])
    ax.set_xlabel("host genome size (Mb)")
    ax.set_ylabel("integrated islands per genome")
    ax.set_title(f"Island load vs genome size (Spearman rho={rho:.2f}, P={p:.1e})")
    ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="upper left")
    save(fig, outdir, "fig_ge_01_islands_vs_genomesize")

    # ---- fig 2: islands-per-Mb vs GC and vs coding density ----
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.9))
    for ax, trait, lab in ((axes[0], "gc_percentage", "host genome GC (%)"),
                           (axes[1], "coding_density", "host coding density")):
        ax.scatter(g[trait], g["islands_per_Mb"], s=12, alpha=0.5, color=COL["blue"], edgecolor="none")
        rho, p = stats.spearmanr(g[trait], g["islands_per_Mb"])
        # lowess-ish: binned medians
        try:
            qb = pd.qcut(g[trait], 10, duplicates="drop")
            med = g.groupby(qb, observed=True).agg(x=(trait, "median"), y=("islands_per_Mb", "median"))
            ax.plot(med["x"], med["y"], "-o", color=COL["orange"], ms=4, lw=1.5, label="decile medians")
        except Exception:
            pass
        ax.set_xlabel(lab); ax.set_ylabel("islands per Mb")
        ax.set_title(f"Spearman rho={rho:.2f}, P={p:.1e}", fontsize=9)
        ax.legend(fontsize=7, frameon=False)
    fig.suptitle("Mobilome density vs host compositional traits", fontweight="bold")
    save(fig, outdir, "fig_ge_02_load_vs_GC_coding")

    # ---- fig 3: NB coefficient forest (adjusted IRR per SD) ----
    cf = glm_total[glm_total["term"] != "const"].copy()
    pretty = {"log10_genome_size": "genome size (log10)", "gc_percentage": "GC %",
              "coding_density": "coding density", "log10_contig_count": "contig count (log10)\n[assembly fragmentation]",
              "checkm2_completeness": "completeness"}
    cf["label"] = cf["term"].map(pretty)
    cf = cf.iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    ypos = np.arange(len(cf))
    colors = [COL["green"] if lo > 1 else COL["orange"] if hi < 1 else COL["grey"]
              for lo, hi in zip(cf["IRR_lo"], cf["IRR_hi"])]
    ax.errorbar(cf["IRR_per_SD"], ypos,
                xerr=[cf["IRR_per_SD"] - cf["IRR_lo"], cf["IRR_hi"] - cf["IRR_per_SD"]],
                fmt="o", color=COL["dark"], ecolor=COL["grey"], capsize=3, ms=0)
    ax.scatter(cf["IRR_per_SD"], ypos, c=colors, s=55, zorder=3, edgecolor=COL["dark"], linewidth=0.5)
    ax.axvline(1.0, ls="--", color=COL["grey"], lw=0.9)
    ax.set_yticks(ypos); ax.set_yticklabels(cf["label"], fontsize=8)
    ax.set_xlabel("incidence-rate ratio per 1 SD (NB GLM, all terms mutually adjusted)")
    ax.set_title("What predicts island load, holding assembly quality constant")
    save(fig, outdir, "fig_ge_03_nb_coefficients")

    # ---- fig 4: assembly-fragmentation confound (transparency) ----
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.scatter(g["contig_count"], g["islands"], s=12, alpha=0.5, color=COL["purple"], edgecolor="none")
    rho, p = stats.spearmanr(g["contig_count"], g["islands"])
    ax.set_xscale("log")
    ax.set_xlabel("contig count (assembly fragmentation, log scale)")
    ax.set_ylabel("integrated islands per genome")
    ax.set_title(f"Why fragmentation is a model covariate (Spearman rho={rho:.2f}, P={p:.1e})")
    save(fig, outdir, "fig_ge_04_assembly_confound")

    # console
    print("== genome ecology ==")
    print(f"genomes analysed: {len(g)} (island-bearing only)")
    print("NB GLM islands ~ size+GC+coding+contigs+completeness (IRR per SD):")
    for _, r in glm_total[glm_total.term != "const"].iterrows():
        flag = "*" if r["p"] < 0.05 else " "
        print(f"  {flag} {r['term']:22s} IRR={r['IRR_per_SD']:.3f} [{r['IRR_lo']:.3f},{r['IRR_hi']:.3f}] P={r['p']:.2e}")
    print(f"figures + tables -> {outdir}")
    return g


def selftest():
    rng = np.random.default_rng(1)
    n = 800
    gsize = rng.uniform(1.2e6, 5.5e6, n)
    contigs = rng.integers(1, 400, n)
    gc = rng.uniform(35, 68, n)
    coding = rng.uniform(0.78, 0.92, n)
    # true: more islands with bigger genome and more contigs (fragmentation), GC neutral
    mu = np.exp(-2 + 0.5 * (np.log10(gsize) - 6.3) * 3 + 0.4 * (np.log10(contigs) - 1.5))
    islands = rng.poisson(np.clip(mu, 0.2, 50)) + 1
    pg = pd.DataFrame({"accession": [f"GCA_{i:09d}.1" for i in range(n)],
                       "plasmid": rng.integers(0, 3, n), "virus": rng.integers(0, 2, n),
                       "ICE": 0, "phage_plasmid": 0, "other": islands})
    md = pd.DataFrame({"accession": [f"GB_GCA_{i:09d}.1" for i in range(n)],
                       "gtdb_taxonomy": ["d__Archaea;p__Halobacteriota;c__Halobacteria;o__O;f__F;g__G;s__S"] * n,
                       "genome_size": gsize.astype(int).astype(str),
                       "gc_percentage": gc.round(2).astype(str),
                       "coding_density": coding.round(3).astype(str),
                       "n50_contigs": rng.integers(1e4, 5e5, n).astype(str),
                       "contig_count": contigs.astype(str),
                       "checkm2_completeness": rng.uniform(85, 100, n).round(1).astype(str)})
    import tempfile
    d = tempfile.mkdtemp()
    cp = os.path.join(d, "c.tsv"); pg.to_csv(cp, sep="\t", index=False)
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    g = run(cp, mp, os.path.join(d, "out"))
    t = pd.read_csv(os.path.join(d, "out", "nb_glm_islands.tsv"), sep="\t")
    irr = t.set_index("term")["IRR_per_SD"]
    assert irr["log10_genome_size"] > 1.0, irr  # recovers positive size effect
    assert irr["log10_contig_count"] > 1.0, irr  # recovers fragmentation effect
    assert os.path.exists(os.path.join(d, "out", "fig_ge_03_nb_coefficients.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", default="island_analysis/analysis/per_genome_class_counts.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/genome_ecology")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.counts, a.meta, a.outdir)
