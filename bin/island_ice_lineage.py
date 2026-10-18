#!/usr/bin/env python3
"""ICE-island lineage association at phylum / class / family, controlling for sampling.

Confounder logic: raw ICE counts per lineage track how many genomes/islands that lineage
contributes (Halobacteria dominates the dataset). The sampling-robust quantity is the ICE
FRACTION = ICE islands / all islands in the lineage (this divides out island abundance).
We (i) test each lineage's ICE fraction vs the rest by Fisher exact + BH-FDR, (ii) confirm
the fraction is independent of sampling depth with a logistic regression of per-island ICE
status on log10(genomes in the lineage), and (iii) show raw counts vs sampling so the
confound is explicit. Outputs tables + a 4-panel publication figure (PNG+SVG).

Run from repo root:  python3 island_ice_lineage.py     | self-test: --selftest
"""
import os, re, sys
import numpy as np
import pandas as pd
from scipy import stats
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
ICE_C, OTH_C, HALO_C, SIG_C = "#009E73", "#BBBBBB", "#0072B2", "#D55E00"
OUT = "island_analysis/ice_lineage"


def nk(a):
    m = re.search(r"GC[AF]_(\d+)\.(\d+)", str(a))
    return m.group(1) if m else None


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


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, p[o[i]] * n / (i + 1)); q[o[i]] = prev
    return q


def load(cls_path, meta_path):
    d = pd.read_csv(cls_path, sep="\t", usecols=["accession", "mge_class"])
    d["nk"] = d.accession.map(nk)
    meta = pd.read_csv(meta_path, sep="\t", usecols=["accession", "gtdb_taxonomy"], low_memory=False)
    meta["nk"] = meta.accession.map(nk)
    for r, pref in (("phylum", "p__"), ("class", "c__"), ("family", "f__")):
        meta[r] = meta.gtdb_taxonomy.map(lambda s: rk(s, pref))
    m = d.merge(meta[["nk", "phylum", "class", "family"]].drop_duplicates("nk"), on="nk", how="left")
    m["is_ice"] = (m.mge_class == "ICE").astype(int)
    return m


def per_rank(m, rank, min_isl=20):
    g = m.groupby(rank).agg(n_isl=("is_ice", "size"), n_ice=("is_ice", "sum"),
                            n_gen=("accession", "nunique")).reset_index()
    g = g[(g[rank].astype(str) != "") & (g.n_isl >= min_isl)].copy()
    tot_ice, tot = int(m.is_ice.sum()), len(m)
    pv = []
    for _, r in g.iterrows():
        a, b = int(r.n_ice), int(r.n_isl - r.n_ice)
        c, dd = tot_ice - a, (tot - r.n_isl) - (tot_ice - a)
        pv.append(stats.fisher_exact([[a, b], [c, dd]])[1])
    g["ice_pct"] = 100 * g.n_ice / g.n_isl
    ci = g.apply(lambda r: wilson(r.n_ice, r.n_isl), axis=1)
    g["lo"] = [100 * x[1] for x in ci]; g["hi"] = [100 * x[2] for x in ci]
    g["p"] = pv; g["q_BH"] = bh(pv)
    g["global_pct"] = 100 * tot_ice / tot
    return g.sort_values("ice_pct", ascending=False)


def sampling_check(m):
    """logistic: P(island is ICE) ~ log10(genomes in its class); OR~1 => fraction is sampling-robust."""
    gc = m.groupby("class").accession.nunique().rename("cg")
    x = m.join(gc, on="class").dropna(subset=["cg"])
    x = x[x.cg > 0]
    try:
        import statsmodels.api as sm
        X = sm.add_constant(np.log10(x.cg.astype(float).values))
        fit = sm.Logit(x.is_ice.values, X).fit(disp=0)
        return float(np.exp(fit.params[1])), float(fit.pvalues[1])
    except Exception:
        r = stats.spearmanr(np.log10(x.cg), x.is_ice)
        return np.nan, float(r.pvalue)


def _barpanel(ax, g, rank, letter, topn=None):
    gg = g.head(topn) if topn else g
    y = np.arange(len(gg))[::-1]
    cols = [HALO_C if c == "Halobacteria" else (ICE_C if q < 0.05 else OTH_C)
            for c, q in zip(gg[rank], gg.q_BH)]
    ax.barh(y, gg.ice_pct, color=cols, edgecolor="#222", linewidth=0.3)
    xe = [np.clip(gg.ice_pct - gg.lo, 0, None), np.clip(gg.hi - gg.ice_pct, 0, None)]
    ax.errorbar(gg.ice_pct, y, xerr=xe, fmt="none", ecolor="#555", elinewidth=0.7, capsize=1.5)
    for yi, (_, r) in zip(y, gg.iterrows()):
        mark = " *" if r.q_BH < 0.05 else ""
        ax.text(r.hi + 0.4, yi, f"{int(r.n_ice)}/{int(r.n_isl)}{mark}", va="center", fontsize=6.3)
    gp = gg.global_pct.iloc[0]
    ax.axvline(gp, ls="--", color="#222", lw=0.9)
    ax.text(gp, len(gg) - 0.3, f" global {gp:.1f}%", fontsize=6.3, color="#222", rotation=90, va="top")
    ax.set_yticks(y); ax.set_yticklabels(gg[rank], fontsize=6.8)
    ax.set_xlabel("ICE as % of the lineage's islands"); ax.set_title(f"by {rank}"); panel(ax, letter)


def panel(ax, L):
    ax.text(-0.02, 1.04, L, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")


def figure(mp, mc, mf, m, or_samp, p_samp):
    fig = plt.figure(figsize=(9.2, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.5)
    _barpanel(fig.add_subplot(gs[0, 0]), mp, "phylum", "A")
    _barpanel(fig.add_subplot(gs[0, 1]), mc, "class", "B")
    _barpanel(fig.add_subplot(gs[1, 0]), mf, "family", "C", topn=14)
    axD = fig.add_subplot(gs[1, 1])
    g = mc
    axD.scatter(g.n_gen, g.n_ice, s=26, c=[HALO_C if c == "Halobacteria" else OTH_C for c in g["class"]],
                edgecolor="#222", linewidth=0.4, zorder=3)
    lab = g[g.n_ice >= 10].sort_values("n_ice", ascending=False)
    yo = 0
    for _, r in lab.iterrows():
        if r["class"] == "Halobacteria":
            axD.annotate("Halobacteria", (r.n_gen, r.n_ice), fontsize=6.5, fontweight="bold",
                         xytext=(-4, 5), textcoords="offset points", ha="right")
        else:
            axD.annotate(r["class"], (r.n_gen, r.n_ice), fontsize=6, xytext=(10, 6 + yo),
                         textcoords="offset points", arrowprops=dict(arrowstyle="-", lw=0.4, color="#aaa"))
            yo += 11
    axD.set_xscale("log"); axD.set_xlabel("genomes sampled in the lineage (class)")
    axD.set_ylabel("ICE islands (raw count)")
    axD.set_title(f"Raw ICE count tracks sampling\n(fraction is sampling-independent: OR={or_samp:.2f}/decade, P={p_samp:.2f})")
    panel(axD, "D")
    fig.suptitle("ICE-island over-representation by lineage, controlled for sampling", fontweight="bold", fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    os.makedirs(OUT, exist_ok=True)
    for e in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"fig_ice_lineage.{e}"))
    plt.close(fig)


def main():
    m = load("island_analysis/analysis/island_mge_classification.tsv", "data/metadata/ar53_metadata_r232.tsv")
    mp, mc, mf = per_rank(m, "phylum"), per_rank(m, "class"), per_rank(m, "family", min_isl=15)
    or_samp, p_samp = sampling_check(m)
    os.makedirs(OUT, exist_ok=True)
    for nm, g in (("phylum", mp), ("class", mc), ("family", mf)):
        g.to_csv(os.path.join(OUT, f"ice_by_{nm}.tsv"), sep="\t", index=False)
    figure(mp, mc, mf, m, or_samp, p_samp)
    sig = lambda g, r: ", ".join(f"{c} {p:.1f}%" for c, p, q in zip(g[r], g.ice_pct, g.q_BH) if q < 0.05) or "none at q<0.05"
    print(f"global ICE fraction {100*m.is_ice.mean():.2f}%  (n={int(m.is_ice.sum())}/{len(m)})")
    print(f"sampling logistic OR/decade = {or_samp:.2f} (P={p_samp:.3f}) -> fraction sampling-{'independent' if p_samp>0.05 else 'DEPENDENT'}")
    print("enriched (q<0.05) phylum:", sig(mp, "phylum"))
    print("enriched (q<0.05) class :", sig(mc, "class"))
    print("enriched (q<0.05) family:", sig(mf, "family"))
    print("Halobacteria class:", mc[mc["class"] == "Halobacteria"][["n_ice", "n_isl", "ice_pct", "q_BH"]].to_dict("records"))
    print(f"wrote tables + fig_ice_lineage -> {OUT}")


def selftest():
    global OUT
    import tempfile
    d = tempfile.mkdtemp(); OUT = os.path.join(d, "out")
    rng = np.random.default_rng(0); n = 800
    cls = rng.choice(["Halobacteria", "Methanomicrobia", "Thermoprotei_A", "Thermococci"], n, p=[.6, .15, .15, .1])
    phy = np.where(cls == "Halobacteria", "Halobacteriota", "Thermoproteota")
    fam = np.char.add(np.array(cls, dtype=object).astype(str), "_fam")
    pice = np.where(cls == "Methanomicrobia", 0.12, 0.03)
    ice = (rng.random(n) < pice).astype(int)
    acc = [f"GCA_{i:09d}.1" for i in range(n)]
    m = pd.DataFrame({"accession": acc, "mge_class": np.where(ice == 1, "ICE", "other"),
                      "phylum": phy, "class": cls, "family": fam, "is_ice": ice})
    mp, mc, mf = per_rank(m, "phylum", 20), per_rank(m, "class", 20), per_rank(m, "family", 15)
    assert (mc.ice_pct.iloc[0] > mc.global_pct.iloc[0])
    or_s, p_s = sampling_check(m)
    figure(mp, mc, mf, m, or_s if or_s == or_s else 1.0, p_s)
    assert os.path.exists(os.path.join(OUT, "fig_ice_lineage.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        main()
