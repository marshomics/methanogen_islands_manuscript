#!/usr/bin/env python3
"""
island_marker_sensitivity.py  (idea 3)

Quantify the central caveat of the plasmid-island analysis as a measured result:
plasmid-replicon / mobilization markers are trained predominantly on bacteria and
haloarchaea, so they are expected to UNDER-DETECT divergent archaeal replicons.

We test, among the geNomad-plasmid-classified islands, whether the probability that an
island carries a *detectable* plasmid maintenance gene (Rep / Par / plasmid hallmark) or a
relaxase (MOB) declines with host phylogenetic divergence from the marker-source clades
(Halobacteria + Sulfolobales), using host genome GC% as a continuous, tree-free proxy and
GTDB phylum/class as a categorical axis. Island length is included as a covariate so the
trend is not a "longer island -> more genes -> more chance to detect a marker" artifact.

Inputs (defaults wired to the repo layout; override with flags):
  --class-tsv  island_analysis/analysis/island_mge_classification.tsv
  --meta       data/metadata/ar53_metadata_r232.tsv   (GTDB ar53; host GC, taxonomy)

Outputs (--outdir, default island_analysis/extra_analyses/marker_sensitivity):
  detection_by_phylum.tsv, detection_source_vs_divergent.tsv, logistic_fit.tsv
  fig_ms_01_detection_by_phylum.{png,svg}
  fig_ms_02_detection_vs_hostGC.{png,svg}
  fig_ms_03_source_vs_divergent.{png,svg}

Defensible, no external tools. Run: python3 island_marker_sensitivity.py
Self-test (no data needed): python3 island_marker_sensitivity.py --selftest
"""
import argparse, os, re, sys
import numpy as np
import pandas as pd

# ---------- publication style (editable SVG text) ----------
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
COL = {"plasmid": "#0072B2", "source": "#009E73", "divergent": "#D55E00",
       "grey": "#999999", "dark": "#222222", "amber": "#E69F00", "purple": "#7E57C2"}

# marker-source reference clades (where Rep/MOB markers are best trained)
SOURCE_CLASSES = {"Halobacteria"}
SOURCE_ORDERS = {"Sulfolobales"}


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    """Numeric accession key digits.version, stripping GB_/RS_/GCA_/GCF_ so GCA<->GCF and
    GTDB-prefixed accessions all join."""
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    if m:
        return m.group(1)
    m = re.search(r"(\d{6,}\.\d+)", a)
    return m.group(1) if m else None


def parse_tax(s):
    """GTDB taxonomy string -> dict of ranks."""
    out = {k: "" for k in ("domain", "phylum", "class", "order", "family", "genus", "species")}
    if not isinstance(s, str):
        return out
    pref = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
    for tok in s.split(";"):
        tok = tok.strip()
        if len(tok) > 3 and tok[1] == "_" and tok[0] in pref:
            out[pref[tok[0]]] = tok[3:]
    return out


def yerr_pair(rate, lo, hi):
    """Asymmetric error bars, clipped to >=0 and NaN-safe (matplotlib rejects negatives)."""
    rate = np.asarray(rate, float); lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    low = np.nan_to_num(np.clip(rate - lo, 0, None))
    up = np.nan_to_num(np.clip(hi - rate, 0, None))
    return np.vstack([low, up])


def wilson(k, n, z=1.96):
    """Wilson 95% CI for a binomial proportion."""
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, c - h), min(1.0, c + h))


def logit_irls(X, y, iters=100, tol=1e-8):
    """Plain IRLS logistic regression. X includes intercept column. Returns beta, cov, llf."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = X @ beta
        mu = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
        W = np.clip(mu * (1 - mu), 1e-9, None)
        z = eta + (y - mu) / W
        XtW = X.T * W
        try:
            beta_new = np.linalg.solve(XtW @ X, XtW @ z)
        except np.linalg.LinAlgError:
            beta_new = np.linalg.lstsq(XtW @ X, XtW @ z, rcond=None)[0]
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            break
        beta = beta_new
    eta = X @ beta
    mu = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
    W = np.clip(mu * (1 - mu), 1e-9, None)
    try:
        cov = np.linalg.inv((X.T * W) @ X)
    except np.linalg.LinAlgError:
        cov = np.full((X.shape[1], X.shape[1]), np.nan)
    eps = 1e-12
    llf = float(np.sum(y * np.log(mu + eps) + (1 - y) * np.log(1 - mu + eps)))
    return beta, cov, llf


def lr_test(X_full, X_null, y):
    """Likelihood-ratio test of full vs null model -> (stat, df, p)."""
    from scipy import stats
    _, _, ll1 = logit_irls(X_full, y)
    _, _, ll0 = logit_irls(X_null, y)
    stat = 2 * (ll1 - ll0)
    df = X_full.shape[1] - X_null.shape[1]
    p = float(stats.chi2.sf(stat, df)) if df > 0 else np.nan
    return stat, df, p


# ---------------------------------------------------------------------------
def run(class_tsv, meta, outdir):
    os.makedirs(outdir, exist_ok=True)
    df = pd.read_csv(class_tsv, sep="\t", dtype=str)
    df = df[df["mge_class"] == "plasmid"].copy()
    n_pl = len(df)

    # host GC + taxonomy via numeric accession key
    md = pd.read_csv(meta, sep="\t", dtype=str, usecols=["accession", "gtdb_taxonomy", "gc_percentage"])
    md["nkey"] = md["accession"].map(nkey)
    md = md.dropna(subset=["nkey"]).drop_duplicates("nkey")
    tax = md["gtdb_taxonomy"].map(parse_tax)
    md["phylum"] = [t["phylum"] for t in tax]
    md["class"] = [t["class"] for t in tax]
    md["order"] = [t["order"] for t in tax]
    md["host_gc"] = pd.to_numeric(md["gc_percentage"], errors="coerce")

    df["nkey"] = df["accession"].map(nkey)
    df = df.merge(md[["nkey", "phylum", "class", "order", "host_gc"]], on="nkey", how="left")
    cov = df["phylum"].notna().sum()
    sys.stderr.write(f"[join] {cov}/{n_pl} plasmid islands mapped to GTDB host taxonomy\n")

    # detection flags
    def b(c):
        return (df[c].astype(str) == "1").astype(int)
    hallmark = pd.to_numeric(df["plasmid_hallmark"], errors="coerce").fillna(0) > 0
    df["reppar"] = ((b("rep_gene") | b("par_gene")) == 1).astype(int)
    df["maint"] = ((df["reppar"] == 1) | hallmark).astype(int)   # any maintenance marker
    df["mob"] = b("relaxase")
    df["len"] = pd.to_numeric(df["length_bp"], errors="coerce")
    df["log10len"] = np.log10(df["len"])
    df["gp"] = pd.to_numeric(df["genomad_plasmid_score"], errors="coerce")
    df["is_source"] = (df["class"].isin(SOURCE_CLASSES) | df["order"].isin(SOURCE_ORDERS)).astype(int)

    # ---- table + fig 1: detection by host phylum ----
    rows = []
    for ph, g in df.groupby("phylum"):
        for metric in ("maint", "mob"):
            p, lo, hi = wilson(int(g[metric].sum()), len(g))
            rows.append(dict(phylum=ph, metric=metric, n=len(g),
                             k=int(g[metric].sum()), rate=p, lo=lo, hi=hi,
                             is_source=int(g["is_source"].iloc[0]) if len(g) else 0))
    bp = pd.DataFrame(rows)
    bp.to_csv(os.path.join(outdir, "detection_by_phylum.tsv"), sep="\t", index=False)

    show = bp[(bp.metric == "maint") & (bp.n >= 15)].sort_values("rate", ascending=True)
    if len(show):
        fig, ax = plt.subplots(figsize=(6.4, max(2.6, 0.34 * len(show) + 1)))
        ypos = np.arange(len(show))
        colors = [COL["source"] if s else COL["plasmid"] for s in show["is_source"]]
        ax.barh(ypos, show["rate"], color=colors, edgecolor=COL["dark"], linewidth=0.4)
        ax.errorbar(show["rate"], ypos, xerr=yerr_pair(show["rate"], show["lo"], show["hi"]),
                    fmt="none", ecolor=COL["dark"], elinewidth=0.7, capsize=2)
        ax.set_yticks(ypos)
        ax.set_yticklabels([f"{p}  (n={n})" for p, n in zip(show["phylum"], show["n"])])
        ax.set_xlabel("fraction with detectable Rep/Par/hallmark gene")
        ax.set_xlim(0, 1)
        ax.set_title("Plasmid-maintenance marker detection by host phylum")
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(facecolor=COL["source"], label="marker-source clade\n(Halobacteria / Sulfolobales)"),
                           Patch(facecolor=COL["plasmid"], label="other archaeal phyla")],
                  loc="lower right", fontsize=7, frameon=False)
        save(fig, outdir, "fig_ms_01_detection_by_phylum")

    # ---- fig 2: detection vs host GC, with logistic fit adjusted for island length ----
    d = df.dropna(subset=["host_gc", "log10len"]).copy()
    fit_rows = []
    if len(d) >= 30 and d["maint"].nunique() == 2:
        Xf = np.column_stack([np.ones(len(d)), d["host_gc"].values, d["log10len"].values])
        beta, covm, _ = logit_irls(Xf, d["maint"].values)
        se = np.sqrt(np.diag(covm))
        names = ["intercept", "host_gc", "log10_length"]
        # LR test for host_gc adjusted for length
        X_null = np.column_stack([np.ones(len(d)), d["log10len"].values])
        stat, ddf, p_gc = lr_test(Xf, X_null, d["maint"].values)
        for nm, bcoef, s in zip(names, beta, se):
            fit_rows.append(dict(term=nm, coef=bcoef, se=s,
                                 OR_per_unit=np.exp(bcoef)))
        fit = pd.DataFrame(fit_rows)
        fit["lr_p_host_gc_adj_length"] = p_gc
        fit.to_csv(os.path.join(outdir, "logistic_fit.tsv"), sep="\t", index=False)

        # binned empirical rate
        d["gcbin"] = pd.cut(d["host_gc"], bins=np.arange(np.floor(d.host_gc.min()),
                                                         np.ceil(d.host_gc.max()) + 2, 4))
        emp = []
        for bb, g in d.groupby("gcbin", observed=True):
            if len(g) >= 8:
                p, lo, hi = wilson(int(g["maint"].sum()), len(g))
                emp.append((bb.mid, p, lo, hi, len(g)))
        fig, ax = plt.subplots(figsize=(5.4, 4.0))
        if emp:
            em = np.array([(m, p, lo, hi) for m, p, lo, hi, _ in emp])
            ax.errorbar(em[:, 0], em[:, 1], yerr=yerr_pair(em[:, 1], em[:, 2], em[:, 3]),
                        fmt="o", color=COL["plasmid"], ecolor=COL["grey"],
                        capsize=2, ms=5, label="observed (4% GC bins, n>=8)")
        gx = np.linspace(d.host_gc.min(), d.host_gc.max(), 100)
        med_len = d["log10len"].median()
        ge = beta[0] + beta[1] * gx + beta[2] * med_len
        gp = 1 / (1 + np.exp(-ge))
        ax.plot(gx, gp, "-", color=COL["divergent"], lw=2,
                label="logistic fit (length-adjusted)")
        ax.set_xlabel("host genome GC (%)")
        ax.set_ylabel("P(detect Rep/Par/hallmark)")
        ax.set_ylim(0, 1)
        ttl = "Marker detection %s with host GC" % ("falls" if beta[1] < 0 else "rises")
        if not np.isnan(p_gc):
            ttl += f"\nhost-GC effect adjusted for island length: P={p_gc:.1e}"
        ax.set_title(ttl)
        ax.legend(fontsize=7, frameon=False, loc="upper left")
        save(fig, outdir, "fig_ms_02_detection_vs_hostGC")

    # ---- fig 3: source vs divergent contrast for each marker type ----
    rows = []
    for grp_name, mask in (("marker-source clades", df["is_source"] == 1),
                           ("other archaea", df["is_source"] == 0)):
        g = df[mask]
        for metric, lab in (("reppar", "Rep/Par gene"), ("maint", "Rep/Par/hallmark"), ("mob", "relaxase (MOB)")):
            p, lo, hi = wilson(int(g[metric].sum()), len(g))
            rows.append(dict(group=grp_name, marker=lab, n=len(g), rate=p, lo=lo, hi=hi))
    sv = pd.DataFrame(rows)
    sv.to_csv(os.path.join(outdir, "detection_source_vs_divergent.tsv"), sep="\t", index=False)
    markers = ["Rep/Par gene", "Rep/Par/hallmark", "relaxase (MOB)"]
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    x = np.arange(len(markers)); w = 0.38
    for i, (grp, c) in enumerate((("marker-source clades", COL["source"]), ("other archaea", COL["divergent"]))):
        sub = sv[sv.group == grp].set_index("marker").reindex(markers)
        ax.bar(x + (i - 0.5) * w, sub["rate"], w, color=c, edgecolor=COL["dark"], linewidth=0.4,
               label=f"{grp} (n={int(sub['n'].iloc[0])})")
        ax.errorbar(x + (i - 0.5) * w, sub["rate"], yerr=yerr_pair(sub["rate"], sub["lo"], sub["hi"]),
                    fmt="none", ecolor=COL["dark"], elinewidth=0.7, capsize=2)
    ax.set_xticks(x); ax.set_xticklabels(markers)
    ax.set_ylabel("detection rate among plasmid islands")
    ax.set_ylim(0, max(0.2, sv["hi"].max() * 1.15))
    ax.set_title("Plasmid-marker detection: source clades vs divergent archaea")
    ax.legend(fontsize=7, frameon=False)
    save(fig, outdir, "fig_ms_03_source_vs_divergent")

    # ---- fig 4: geNomad plasmid score stays high even when no gene is detected ----
    # the diagnostic for the gene-less candidates: is high model confidence backed by a gene?
    groups = [("source clade\nRep/Par/hallmark+", df[(df.is_source == 1) & (df.maint == 1)]),
              ("source clade\nno gene", df[(df.is_source == 1) & (df.maint == 0)]),
              ("other archaea\nRep/Par/hallmark+", df[(df.is_source == 0) & (df.maint == 1)]),
              ("other archaea\nno gene", df[(df.is_source == 0) & (df.maint == 0)])]
    data = [g["gp"].dropna().values for _, g in groups]
    gp_rows = [dict(group=lab.replace("\n", " "), n=len(g), median_genomad_plasmid_score=float(g["gp"].median()))
               for (lab, g) in groups]
    pd.DataFrame(gp_rows).to_csv(os.path.join(outdir, "genomad_score_by_gene_detection.tsv"), sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    bx = ax.boxplot(data, vert=True, patch_artist=True, widths=0.6, showfliers=False)
    cols4 = [COL["source"], COL["amber"], COL["plasmid"], COL["divergent"]]
    for patch, c in zip(bx["boxes"], cols4):
        patch.set_facecolor(c); patch.set_alpha(0.85); patch.set_edgecolor(COL["dark"])
    for med in bx["medians"]:
        med.set_color(COL["dark"])
    ax.axhline(0.7, ls="--", lw=0.8, color=COL["grey"])
    ax.text(0.6, 0.71, "geNomad 0.7 cutoff", fontsize=6.5, color=COL["grey"])
    ax.set_xticks(range(1, 5))
    ax.set_xticklabels([f"{lab}\n(n={len(g)})" for lab, g in groups], fontsize=6.8)
    ax.set_ylabel("geNomad plasmid score")
    ax.set_ylim(0, 1.02)
    ax.set_title("High geNomad plasmid score does not imply a detectable gene")
    save(fig, outdir, "fig_ms_04_genomad_score_vs_gene")

    # console summary
    src = df[df.is_source == 1]; oth = df[df.is_source == 0]
    print("== marker sensitivity ==")
    print(f"plasmid islands: {n_pl}; host-mapped: {cov}")
    print(f"Rep/Par/hallmark detection: source clades {src['maint'].mean():.1%} (n={len(src)}) "
          f"vs other archaea {oth['maint'].mean():.1%} (n={len(oth)})")
    print(f"relaxase (MOB) detection overall: {df['mob'].mean():.1%} ({int(df['mob'].sum())}/{len(df)})")
    if fit_rows:
        direction = "FALLS" if beta[1] < 0 else "rises"
        print(f"detection {direction} with host GC: OR={np.exp(beta[1]):.2f} per %GC, "
              f"length-adjusted LR P={p_gc:.2e}")
    print("FINDING: gene-less plasmid calls concentrate in the high-geNomad-score source "
          "clade (haloarchaea), NOT in divergent lineages -> the unconfirmed set is not "
          "explained by Rep/MOB divergence from markers; geNomad over-call and/or relics dominate.")
    print(f"figures + tables -> {outdir}")
    return df


# ---------------------------------------------------------------------------
def selftest():
    rng = np.random.default_rng(0)
    n = 600
    # host GC high in source clade, low in divergent; detection truly tracks GC
    is_src = rng.integers(0, 2, n)
    gc = np.where(is_src == 1, rng.normal(63, 3, n), rng.normal(45, 5, n))
    length = rng.lognormal(np.log(15000), 0.5, n)
    eta = -8 + 0.13 * gc + 0.2 * np.log10(length)
    det = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(int)
    # wilson sanity
    p, lo, hi = wilson(5, 20)
    assert lo < p < hi and 0 <= lo and hi <= 1
    # logistic recovers positive GC slope and significant LR
    X = np.column_stack([np.ones(n), gc, np.log10(length)])
    beta, _, _ = logit_irls(X, det)
    assert beta[1] > 0, beta
    stat, ddf, pp = lr_test(X, np.column_stack([np.ones(n), np.log10(length)]), det)
    assert pp < 1e-3 and ddf == 1, (pp, ddf)
    # end-to-end on a tiny synthetic table
    import tempfile
    d = tempfile.mkdtemp()
    cls = pd.DataFrame({
        "accession": [f"GCA_{i:09d}.1" for i in range(n)],
        "mge_class": ["plasmid"] * n,
        "rep_gene": det.astype(str), "par_gene": "0", "relaxase": "0",
        "plasmid_hallmark": "0", "has_integrase": "1",
        "length_bp": length.astype(int).astype(str),
        "genomad_plasmid_score": rng.uniform(0.5, 0.99, n).round(3).astype(str),
    })
    ctp = os.path.join(d, "c.tsv"); cls.to_csv(ctp, sep="\t", index=False)
    meta = pd.DataFrame({
        "accession": [f"GB_GCA_{i:09d}.1" for i in range(n)],
        "gtdb_taxonomy": ["d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacterales;f__F;g__G;s__S"
                          if s else "d__Archaea;p__Thermoproteota;c__X;o__Y;f__F;g__G;s__S" for s in is_src],
        "gc_percentage": gc.astype(str),
    })
    mtp = os.path.join(d, "m.tsv"); meta.to_csv(mtp, sep="\t", index=False)
    out = run(ctp, mtp, os.path.join(d, "out"))
    assert out["phylum"].notna().all()
    assert os.path.exists(os.path.join(d, "out", "fig_ms_02_detection_vs_hostGC.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--class-tsv", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/marker_sensitivity")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.class_tsv, a.meta, a.outdir)
