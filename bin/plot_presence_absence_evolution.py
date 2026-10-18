#!/usr/bin/env python3
"""
plot_presence_absence_evolution.py

Deeper, sampling-controlled figures for the plasmid-island strain-level presence/absence data.
The detection of strain-variability scales steeply with how many conspecific genomes were
available to compare (a per-island confound), so naive per-lineage / per-cargo rates are
misleading. These figures (a) quantify that sampling dependence, (b) show the headline
candidate-vs-gene-backed difference SURVIVES it, and (c) report what predicts variability after
holding conspecific sampling constant.

Sampling-depth proxy = number of conspecific genomes in GTDB ar53 (a monotone proxy for the
per-species reference-DB depth the reblast actually queried; the exact denominator would be
island_reblast n_subjects_both_flanks, not in this output). Effect SIGNS/ranks are robust to the
proxy; absolute OR magnitudes are approximate.

  fig_pae_01_sampling_dependence  polymorphism detection vs conspecific sampling (per-island binned
                                  + logistic fit; per-order points fall on the same trend)
  fig_pae_02_genebacked_curves    P(polymorphic) vs sampling, gene-backed vs candidate (the headline
                                  difference holds at every sampling depth)
  fig_pae_03_adjusted_drivers     forest of sampling-adjusted odds ratios (gene content, cargo, order)
  + adjusted_drivers.tsv

Inputs: --pa island_presence_absence.tsv  --classification ...  --besthits ...  --summary
        plasmid_islands_summary.tsv  --meta ar53_metadata_r232.tsv
Run: python3 plot_presence_absence_evolution.py | self-test: python3 plot_presence_absence_evolution.py --selftest
"""
import argparse, os, re, sys, warnings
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
warnings.filterwarnings("ignore")
C = {"cand": "#D55E00", "gene": "#0072B2", "fit": "#222222", "grey": "#999999", "amber": "#E69F00",
     "up": "#009E73", "down": "#D55E00", "ns": "#999999", "dark": "#222222"}
CARGO = ["transposase", "restriction-modification", "CRISPR-Cas", "replication/partition"]
ORDERS = ["Sulfolobales", "Methanosarcinales", "Nitrososphaerales", "Methanomicrobiales", "Bathyarchaeales"]


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    m = re.search(r"GC[AF]_(\d+\.\d+)", str(a)); return m.group(1) if m else None


def rk(s, p):
    for t in str(s).split(";"):
        t = t.strip()
        if t.startswith(p):
            return t[3:]
    return ""


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0, c - h), min(1, c + h)


def glm(d, cols):
    import statsmodels.api as sm
    X = sm.add_constant(d[cols].astype(float))
    m = sm.GLM(d["poly"].values, X, family=sm.families.Binomial()).fit()
    ci = m.conf_int()
    return m, ci


def load(pa_p, cls_p, bh_p, sum_p, meta_p):
    pa = pd.read_csv(pa_p, sep="\t", dtype=str, keep_default_na=False)
    pa["n_island_absent"] = pd.to_numeric(pa["n_island_absent"], errors="coerce")
    pa = pa[pa["mge_class"] == "plasmid"].copy()
    pa["poly"] = (pa["n_island_absent"] > 0).astype(int)
    pa["key"] = pa["accession"] + "||" + pa["island_id"]
    pa["nkey"] = pa["accession"].map(nkey)
    md = pd.read_csv(meta_p, sep="\t", dtype=str, usecols=["accession", "gtdb_taxonomy"])
    md["species"] = md["gtdb_taxonomy"].map(lambda s: rk(s, "s__"))
    spc = md["species"].value_counts().to_dict()
    md["nkey"] = md["accession"].map(nkey); md["order"] = md["gtdb_taxonomy"].map(lambda s: rk(s, "o__"))
    md = md.drop_duplicates("nkey")
    pa = pa.merge(md[["nkey", "species", "order"]], on="nkey", how="left")
    pa["nconsp"] = pd.to_numeric(pa["species"].map(spc), errors="coerce").clip(lower=1)
    pa["log_samp"] = np.log10(pa["nconsp"])
    cls = pd.read_csv(cls_p, sep="\t", dtype=str, keep_default_na=False)
    cls["key"] = cls["accession"] + "||" + cls["island_id"]; cls["k2"] = cls["accession"] + "__" + cls["island_id"]
    hall = pd.to_numeric(cls["plasmid_hallmark"], errors="coerce").fillna(0) > 0
    cls["genebacked"] = ((cls["rep_gene"] == "1") | (cls["par_gene"] == "1") | hall).astype(int)
    pa = pa.merge(cls[["key", "genebacked"]], on="key", how="left")
    if sum_p and os.path.exists(sum_p):
        ps = pd.read_csv(sum_p, sep="\t", dtype=str, keep_default_na=False)
        ps["key"] = ps["accession"] + "||" + ps["island_id"]
        pa = pa.merge(ps[["key", "cargo_categories"]], on="key", how="left")
    else:
        pa["cargo_categories"] = ""
    for cg in CARGO:
        pa["cg_" + cg] = pa["cargo_categories"].fillna("").str.contains(re.escape(cg)).astype(int)
    pa = pa.dropna(subset=["log_samp", "genebacked"]).copy()
    return pa


# ---------------- figures ----------------
def fig_sampling(pa, outdir):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))
    ax = axes[0]
    pa["bin"] = pd.qcut(pa["log_samp"], 8, duplicates="drop")
    xs, ys, lo, hi = [], [], [], []
    for b, g in pa.groupby("bin", observed=True):
        p, l, h = wilson(int(g["poly"].sum()), len(g))
        xs.append(10 ** g["log_samp"].median()); ys.append(p); lo.append(l); hi.append(h)
    ax.errorbar(xs, ys, yerr=[np.array(ys) - lo, np.array(hi) - ys], fmt="o", color=C["gene"],
                ecolor=C["grey"], capsize=2, ms=5, label="observed (sampling octiles)")
    m, _ = glm(pa, ["log_samp"])
    gx = np.linspace(pa["log_samp"].min(), pa["log_samp"].max(), 100)
    gp = 1 / (1 + np.exp(-(m.params["const"] + m.params["log_samp"] * gx)))
    ax.plot(10 ** gx, gp, "-", color=C["fit"], lw=2, label="logistic fit")
    ax.set_xscale("log"); ax.set_xlabel("conspecific genomes available (GTDB ar53, log)")
    ax.set_ylabel("P(island strain-variable)"); ax.set_ylim(0, 1)
    ax.set_title("Detection of strain-variability scales with sampling\nOR=%.1f per 10x genomes (P=%.0e)"
                 % (np.exp(m.params["log_samp"]), m.pvalues["log_samp"]))
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    # right: order points on the same trend
    ax2 = axes[1]
    for o, g in pa.groupby("order"):
        if len(g) >= 15:
            ax2.scatter(g["nconsp"].median(), g["poly"].mean(), s=20 + len(g) / 3,
                        color=C["amber"], edgecolor=C["dark"], zorder=3)
            ax2.annotate(o, (g["nconsp"].median(), g["poly"].mean()), fontsize=7,
                         xytext=(4, 3), textcoords="offset points")
    ax2.plot(10 ** gx, gp, "-", color=C["fit"], lw=2)
    ax2.set_xscale("log"); ax2.set_xlim(0.8, max(pa["nconsp"].max(), 50))
    ax2.set_xlabel("median conspecific genomes (per order)")
    ax2.set_ylabel("order polymorphism rate"); ax2.set_ylim(0, 1)
    ax2.set_title("Per-order rates fall on the sampling trend\n(high-turnover orders are the deeply-sampled ones)")
    fig.tight_layout()
    save(fig, outdir, "fig_pae_01_sampling_dependence")


def fig_genebacked(pa, outdir):
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for lab, mask, col in (("candidate / other", pa["genebacked"] == 0, C["cand"]),
                           ("gene-backed (Rep/Par/hallmark)", pa["genebacked"] == 1, C["gene"])):
        sub = pa[mask]
        try:
            sub = sub.assign(b=pd.qcut(sub["log_samp"], 5, duplicates="drop"))
            xs, ys, lo, hi = [], [], [], []
            for b, g in sub.groupby("b", observed=True):
                p, l, h = wilson(int(g["poly"].sum()), len(g))
                xs.append(10 ** g["log_samp"].median()); ys.append(p); lo.append(l); hi.append(h)
            ax.errorbar(xs, ys, yerr=[np.array(ys) - lo, np.array(hi) - ys], fmt="o", color=col,
                        ecolor=col, capsize=2, ms=5, alpha=0.9)
        except ValueError:
            pass
        m, _ = glm(sub, ["log_samp"])
        gx = np.linspace(pa["log_samp"].min(), pa["log_samp"].max(), 100)
        gp = 1 / (1 + np.exp(-(m.params["const"] + m.params["log_samp"] * gx)))
        ax.plot(10 ** gx, gp, "-", color=col, lw=2, label=f"{lab} (n={len(sub)})")
    mm, ci = glm(pa, ["log_samp", "genebacked"])
    ax.set_xscale("log"); ax.set_xlabel("conspecific genomes available (log)")
    ax.set_ylabel("P(island strain-variable)"); ax.set_ylim(0, 1)
    ax.set_title("Gene-backed islands are more FIXED than candidates\n"
                 "sampling-adjusted OR=%.2f (P=%.0e) — holds at every depth"
                 % (np.exp(mm.params["genebacked"]), mm.pvalues["genebacked"]))
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    save(fig, outdir, "fig_pae_02_genebacked_curves")


def fig_drivers(pa, outdir):
    terms = ["log_samp", "genebacked"] + ["cg_" + c for c in CARGO]
    for o in ORDERS:
        pa["ord_" + o] = (pa["order"] == o).astype(int)
        if pa["ord_" + o].sum() >= 15:
            terms.append("ord_" + o)
    m, ci = glm(pa, terms)
    rows = []
    pretty = {"log_samp": "conspecific sampling (per 10x)", "genebacked": "gene-backed (Rep/Par/hallmark)",
              "cg_transposase": "cargo: transposase", "cg_restriction-modification": "cargo: restriction-modification",
              "cg_CRISPR-Cas": "cargo: CRISPR-Cas", "cg_replication/partition": "cargo: replication/partition"}
    for o in ORDERS:
        pretty["ord_" + o] = f"host order: {o}"
    for t in terms:
        rows.append(dict(term=pretty.get(t, t), OR=np.exp(m.params[t]),
                         lo=np.exp(ci.loc[t, 0]), hi=np.exp(ci.loc[t, 1]), p=m.pvalues[t]))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, "adjusted_drivers.tsv"), sep="\t", index=False)
    df = df.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.8, 0.42 * len(df) + 1.4))
    y = np.arange(len(df))
    cols = [C["up"] if (r.lo > 1) else C["down"] if (r.hi < 1) else C["ns"] for r in df.itertuples()]
    ax.errorbar(df["OR"], y, xerr=[df["OR"] - df["lo"], df["hi"] - df["OR"]], fmt="none",
                ecolor=C["grey"], elinewidth=0.8, capsize=2)
    ax.scatter(df["OR"], y, c=cols, s=55, edgecolor=C["dark"], linewidth=0.5, zorder=3)
    ax.axvline(1, ls="--", color=C["grey"], lw=0.9)
    ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels(df["term"], fontsize=8)
    for r, yy in zip(df.itertuples(), y):
        star = "***" if r.p < 1e-3 else "**" if r.p < 1e-2 else "*" if r.p < 0.05 else ""
        ax.text(r.hi * 1.05, yy, star, va="center", fontsize=9, color=C["dark"])
    ax.set_xlabel("odds ratio for being strain-variable (95% CI), all terms mutually adjusted")
    ax.set_title("What predicts strain-variability, holding conspecific sampling constant")
    save(fig, outdir, "fig_pae_03_adjusted_drivers")
    return df


def run(pa_p, cls_p, bh_p, sum_p, meta_p, outdir):
    os.makedirs(outdir, exist_ok=True)
    pa = load(pa_p, cls_p, bh_p, sum_p, meta_p)
    sys.stderr.write(f"[evo] plasmid islands with sampling+set: {len(pa)}; polymorphic {int(pa.poly.sum())}\n")
    fig_sampling(pa, outdir)
    fig_genebacked(pa, outdir)
    df = fig_drivers(pa, outdir)
    print("== sampling-adjusted drivers of strain-variability (OR, P) ==")
    print(df.sort_values("OR")[["term", "OR", "lo", "hi", "p"]].to_string(index=False))
    print(f"figures + adjusted_drivers.tsv -> {outdir}")
    return pa


def selftest():
    rng = np.random.default_rng(0); n = 800
    import tempfile
    d = tempfile.mkdtemp()
    nconsp = rng.integers(1, 40, n)
    gb = rng.integers(0, 2, n)
    # truth: polymorphism rises with sampling, gene-backed lowers it
    eta = -2 + 1.6 * np.log10(nconsp) - 1.2 * gb
    poly = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(int)
    accs = [f"GCA_{i:09d}.1" for i in range(n)]
    iid = [f"i{i}" for i in range(n)]
    pa = pd.DataFrame({"accession": accs, "island_id": iid, "mge_class": "plasmid",
                       "n_island_absent": poly * rng.integers(1, 5, n)})
    pp = os.path.join(d, "pa.tsv"); pa.to_csv(pp, sep="\t", index=False)
    cls = pd.DataFrame({"accession": accs, "island_id": iid, "plasmid_hallmark": "0",
                        "rep_gene": gb.astype(str), "par_gene": "0"})
    cp = os.path.join(d, "c.tsv"); cls.to_csv(cp, sep="\t", index=False)
    ps = pd.DataFrame({"accession": accs, "island_id": iid,
                       "cargo_categories": rng.choice(["transposase", "restriction-modification", "integrase"], n)})
    sp = os.path.join(d, "s.tsv"); ps.to_csv(sp, sep="\t", index=False)
    # build meta so that conspecific count == nconsp (one species per count bucket)
    rowsm = []
    for i in range(n):
        for j in range(int(nconsp[i])):
            rowsm.append({"accession": f"GB_GCA_{i:09d}_{j}.1" if j else f"GB_GCA_{i:09d}.1",
                          "gtdb_taxonomy": f"d__Archaea;p__P;c__C;o__Sulfolobales;f__F;g__G;s__sp{i}"})
    md = pd.DataFrame(rowsm)
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    pa2 = run(pp, cp, "", sp, mp, os.path.join(d, "out"))
    drv = pd.read_csv(os.path.join(d, "out", "adjusted_drivers.tsv"), sep="\t").set_index("term")
    assert drv.loc["conspecific sampling (per 10x)", "OR"] > 1.5     # sampling positive
    assert drv.loc["gene-backed (Rep/Par/hallmark)", "OR"] < 0.8     # gene-backed negative survives
    for f in ["fig_pae_01_sampling_dependence", "fig_pae_02_genebacked_curves", "fig_pae_03_adjusted_drivers"]:
        assert os.path.exists(os.path.join(d, "out", f + ".svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from mi_common.unvalidated import guard
    guard("plot_presence_absence_evolution.py", [
        "default inputs belong to another project's layout (island_analysis/..., besthits_with_confidence.tsv)",
        'joins GTDB metadata through a numeric accession key (nkey) (the EA-02/EA-06 defect)',
        'uses the pre-fix MGE classes and presence/absence vocabulary',
    ])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pa", default="island_analysis/island_presence_absence.tsv")
    ap.add_argument("--classification", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--besthits", default="island_analysis/island_plasmid_comparison/besthits_with_confidence.tsv")
    ap.add_argument("--summary", default="island_analysis/analysis/plasmid_islands_summary.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/presence_absence_figures")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.pa, a.classification, a.besthits, a.summary, a.meta, a.outdir)
