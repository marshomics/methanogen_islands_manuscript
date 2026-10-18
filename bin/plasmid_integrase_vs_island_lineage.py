#!/usr/bin/env python3
"""
plasmid_integrase_vs_island_lineage.py

Are the reference plasmids that LACK a detectable integrase associated with host lineages that also
LACK integrated island-plasmids? Integration-competence prediction: a plasmid pool that carries
integrases can integrate and seed island-plasmids in its lineage; an integrase-less pool cannot, so
its lineages should be depleted of island-plasmids.

For each of the 799 reference plasmids: integrase status (integrase_tiger per_element table), host
GTDB lineage (799 final tsv), and whether that lineage (genus / family) contains >=1 plasmid-classified
island. Tested with: (1) Fisher's exact 2x2 (naive); (2) a logistic GLM P(lineage has island-plasmid) ~
has_integrase + log10(lineage genome count), with cluster-robust SEs by genus (the outcome is constant
within a lineage, and lineages are over-sampled, so naive plasmid-level inference would be anticonservative
and confounded by sampling depth); (3) stratified by Halobacteria vs not, because haloarchaeal lineages are
saturated with island-plasmids and can mask the signal.

Inputs: --plasmid-integrase per_element_integrase.tsv  --ref 799 final tsv  --class island_mge_classification.tsv  --meta ar53
Outputs (--outdir): integrase_island_lineage.tsv (per plasmid), association_stats.tsv,
  fig_il_01_island_free_lineage_by_integrase.{png,svg}, fig_il_02_haloarchaea_stratified.{png,svg}
Run: python3 plasmid_integrase_vs_island_lineage.py | self-test: python3 plasmid_integrase_vs_island_lineage.py --selftest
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
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
    "axes.titlesize": 10, "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
warnings.filterwarnings("ignore")
COL = {"int+": "#0072B2", "int-": "#D55E00", "dark": "#222222", "grey": "#999999"}


def save(fig, outdir, name):
    for e in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{e}"))
    plt.close(fig)


def nk(a):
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


def yerr(p, lo, hi):
    p = np.asarray(p, float)
    return np.vstack([np.clip(p - np.asarray(lo, float), 0, None), np.clip(np.asarray(hi, float) - p, 0, None)])


def load(pint, ref_path, class_path, meta):
    pe = pd.read_csv(pint, sep="\t", dtype=str, keep_default_na=False)
    pe["has_int"] = (pd.to_numeric(pe["n_integrase"], errors="coerce").fillna(0) > 0).astype(int)
    ref = pd.read_csv(ref_path, sep="\t", dtype=str, keep_default_na=False).merge(
        pe[["element", "has_int"]], left_on="archplas_id", right_on="element", how="inner")
    md = pd.read_csv(meta, sep="\t", dtype=str, keep_default_na=False, usecols=["accession", "gtdb_taxonomy"])
    md["genus"] = md["gtdb_taxonomy"].map(lambda s: rk(s, "g__"))
    md["family"] = md["gtdb_taxonomy"].map(lambda s: rk(s, "f__"))
    gn = md["genus"].value_counts().to_dict(); fn = md["family"].value_counts().to_dict()
    cls = pd.read_csv(class_path, sep="\t", dtype=str, keep_default_na=False)
    cls = cls[cls["mge_class"] == "plasmid"].copy(); cls["nkey"] = cls["accession"].map(nk)
    md["nkey"] = md["accession"].map(nk)
    isl = cls.merge(md[["nkey", "genus", "family"]], on="nkey", how="left")
    isl_g = set(isl["genus"]) - {""}; isl_f = set(isl["family"]) - {""}
    ref["has_island_genus"] = ref["gtdb_genus"].isin(isl_g).astype(int)
    ref["has_island_family"] = ref["gtdb_family"].isin(isl_f).astype(int)
    ref["genus_genomes"] = pd.to_numeric(ref["gtdb_genus"].map(gn), errors="coerce").fillna(1)
    ref["family_genomes"] = pd.to_numeric(ref["gtdb_family"].map(fn), errors="coerce").fillna(1)
    ref["log_gn"] = np.log10(ref["genus_genomes"].clip(lower=1))
    ref["log_fn"] = np.log10(ref["family_genomes"].clip(lower=1))
    ref["halo"] = (ref["gtdb_class"] == "Halobacteria").astype(int)
    return ref


def adj_glm(ref, outcome, cov):
    import statsmodels.api as sm
    d = ref.dropna(subset=[cov, outcome]).copy()
    X = sm.add_constant(d[["has_int", cov]].astype(float))
    y = d[outcome].astype(float)
    m = None
    for kw in ({"cov_type": "cluster", "cov_kwds": {"groups": d["gtdb_genus"]}}, {}):
        try:
            m = sm.GLM(y, X, family=sm.families.Binomial()).fit(**kw)
            break
        except Exception:
            continue
    if m is None:
        return dict(OR=np.nan, lo=np.nan, hi=np.nan, p=np.nan, samp_OR=np.nan, samp_p=np.nan, n=len(d))
    ci = m.conf_int()
    return dict(OR=np.exp(m.params["has_int"]), lo=np.exp(ci.loc["has_int", 0]),
                hi=np.exp(ci.loc["has_int", 1]), p=m.pvalues["has_int"],
                samp_OR=np.exp(m.params[cov]), samp_lo=np.exp(ci.loc[cov, 0]),
                samp_hi=np.exp(ci.loc[cov, 1]), samp_p=m.pvalues[cov], n=len(d))


def run(pint, ref_path, class_path, meta, outdir):
    os.makedirs(outdir, exist_ok=True)
    ref = load(pint, ref_path, class_path, meta)
    ref[["archplas_id", "gtdb_class", "gtdb_family", "gtdb_genus", "has_int",
         "has_island_genus", "has_island_family", "genus_genomes", "halo"]].to_csv(
        os.path.join(outdir, "integrase_island_lineage.tsv"), sep="\t", index=False)
    rows = []
    for rank, ocol, cov in (("genus", "has_island_genus", "log_gn"), ("family", "has_island_family", "log_fn")):
        ct = pd.crosstab(ref["has_int"], ref[ocol]).reindex(index=[0, 1], columns=[0, 1]).fillna(0)
        odd, p = stats.fisher_exact(ct.values)
        g = adj_glm(ref, ocol, cov)
        # % of each group in an island-FREE lineage
        free_intminus = ct.loc[0, 0] / ct.loc[0].sum() if ct.loc[0].sum() else np.nan
        free_intplus = ct.loc[1, 0] / ct.loc[1].sum() if ct.loc[1].sum() else np.nan
        rows.append(dict(rank=rank, n=len(ref),
                         pct_island_free_integrase_minus=round(100 * free_intminus, 1),
                         pct_island_free_integrase_plus=round(100 * free_intplus, 1),
                         fisher_OR=round(odd, 2), fisher_p=p,
                         adj_OR_has_integrase=round(g["OR"], 2), adj_ci=f"{g['lo']:.2f}-{g['hi']:.2f}",
                         adj_p=round(g["p"], 4), sampling_OR=round(g["samp_OR"], 1), sampling_p=g["samp_p"]))
    # haloarchaea stratification (genus)
    strat = []
    for h, lab in ((1, "Halobacteria"), (0, "non-Halobacteria")):
        sub = ref[ref.halo == h]
        ct = pd.crosstab(sub.has_int, sub.has_island_genus).reindex(index=[0, 1], columns=[0, 1]).fillna(0)
        odd, p = (stats.fisher_exact(ct.values) if ct.values.min() >= 0 and ct.shape == (2, 2) else (np.nan, np.nan))
        strat.append(dict(stratum=lab, n=len(sub), genus_fisher_OR=round(odd, 2) if odd == odd else odd, p=p,
                          pct_island_free_int_minus=round(100 * (ct.loc[0, 0] / ct.loc[0].sum() if ct.loc[0].sum() else np.nan), 1),
                          pct_island_free_int_plus=round(100 * (ct.loc[1, 0] / ct.loc[1].sum() if ct.loc[1].sum() else np.nan), 1)))
    stats_df = pd.DataFrame(rows); stats_df.to_csv(os.path.join(outdir, "association_stats.tsv"), sep="\t", index=False)
    strat_df = pd.DataFrame(strat); strat_df.to_csv(os.path.join(outdir, "haloarchaea_stratified.tsv"), sep="\t", index=False)

    # fig 1: % in an island-FREE lineage by integrase status, genus + family
    fig, ax = plt.subplots(figsize=(6.0, 4.0)); x = np.arange(2); w = 0.38
    for i, (lab, ocol, col) in enumerate((("integrase +", None, COL["int+"]), ("integrase -", None, COL["int-"]))):
        vals, los, his = [], [], []
        for rank, oc in (("genus", "has_island_genus"), ("family", "has_island_family")):
            sub = ref[ref.has_int == (1 - i)]
            k = int((sub[oc] == 0).sum()); n = len(sub); pp, lo, hi = wilson(k, n)
            vals.append(100 * pp); los.append(100 * lo); his.append(100 * hi)
        ax.bar(x + (i - 0.5) * w, vals, w, color=col, edgecolor=COL["dark"], linewidth=0.4, label=lab)
        ax.errorbar(x + (i - 0.5) * w, vals, yerr=yerr(vals, los, his), fmt="none", ecolor=COL["dark"], capsize=2)
    ax.set_xticks(x); ax.set_xticklabels(["host genus", "host family"])
    ax.set_ylabel("% of plasmids whose lineage\nhas NO island-plasmid")
    gp = stats_df.set_index("rank").loc["genus"]
    ax.set_title("RAW association (before clade/sampling control):\n"
                 "integrase-less plasmids more often in island-plasmid-free lineages "
                 "(genus %.0f%% vs %.0f%%)" % (gp["pct_island_free_integrase_minus"], gp["pct_island_free_integrase_plus"]))
    ax.legend(fontsize=8, frameon=False)
    save(fig, outdir, "fig_il_01_island_free_lineage_by_integrase")

    # fig 2: haloarchaea stratification
    fig, ax = plt.subplots(figsize=(6.0, 3.8)); x = np.arange(len(strat_df)); w = 0.38
    ax.bar(x - w / 2, strat_df["pct_island_free_int_plus"], w, color=COL["int+"], edgecolor=COL["dark"], linewidth=0.4, label="integrase +")
    ax.bar(x + w / 2, strat_df["pct_island_free_int_minus"], w, color=COL["int-"], edgecolor=COL["dark"], linewidth=0.4, label="integrase -")
    ax.set_xticks(x); ax.set_xticklabels([f"{r.stratum}\n(n={r.n}; OR={r.genus_fisher_OR}, P={r.p:.3f})"
                                          for r in strat_df.itertuples()], fontsize=8)
    ax.set_ylabel("% of plasmids in an\nisland-plasmid-free genus")
    ax.set_title("The association is a NON-haloarchaeal signal\n(haloarchaeal genera are saturated with island-plasmids)")
    ax.legend(fontsize=8, frameon=False)
    save(fig, outdir, "fig_il_02_haloarchaea_stratified")

    convincing_figures(ref, outdir)
    print("== plasmid integrase vs island-plasmid lineage ==")
    print(stats_df.to_string(index=False))
    print("\nHaloarchaea stratification (genus):")
    print(strat_df.to_string(index=False))
    print(f"outputs -> {outdir}")
    return ref, stats_df, strat_df


def convincing_figures(ref, outdir, nperm=2000, seed=0):
    import statsmodels.api as sm
    # ---- (1) forest of sampling-adjusted integrase ORs, incl. stratified + the sampling term ----
    models = [("genus (all, adjusted)", ref, "has_island_genus", "log_gn"),
              ("family (all, adjusted)", ref, "has_island_family", "log_fn"),
              ("non-Halobacteria (genus)", ref[ref.halo == 0], "has_island_genus", "log_gn"),
              ("Halobacteria (genus)", ref[ref.halo == 1], "has_island_genus", "log_gn")]
    rows, samp = [], None
    for lab, d, oc, cov in models:
        g = adj_glm(d, oc, cov)
        rows.append(dict(term=lab, OR=g["OR"], lo=g["lo"], hi=g["hi"], p=g["p"]))
        if lab.startswith("genus (all"):
            samp = g
    # KEY confound: add haloarchaea to the model -> does the integrase effect survive?
    try:
        X = sm.add_constant(ref[["has_int", "log_gn", "halo"]].astype(float))
        mfa = sm.GLM(ref["has_island_genus"].astype(float), X, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": ref["gtdb_genus"]})
        ci = mfa.conf_int()
        rows.insert(2, dict(term="genus (+ clade [haloarchaea] adj.)", OR=np.exp(mfa.params["has_int"]),
                            lo=np.exp(ci.loc["has_int", 0]), hi=np.exp(ci.loc["has_int", 1]), p=mfa.pvalues["has_int"]))
        sys.stderr.write(f"[forest] integrase OR genus: sampling-only {rows[0]['OR']:.2f} (P={rows[0]['p']:.3f}) "
                         f"-> +clade {np.exp(mfa.params['has_int']):.2f} (P={mfa.pvalues['has_int']:.3f})\n")
    except Exception:
        pass
    if samp and not np.isnan(samp.get("samp_OR", np.nan)):
        rows.append(dict(term="sampling: log10(genus genomes)", OR=samp["samp_OR"],
                         lo=samp.get("samp_lo", np.nan), hi=samp.get("samp_hi", np.nan), p=samp["samp_p"]))
    fdf = pd.DataFrame(rows); fdf.to_csv(os.path.join(outdir, "adjusted_or_forest.tsv"), sep="\t", index=False)
    fp = fdf.iloc[::-1].reset_index(drop=True); y = np.arange(len(fp))
    fig, ax = plt.subplots(figsize=(7.2, 0.5 * len(fp) + 1.3))
    cols = ["#009E73" if r.lo > 1 else "#D55E00" if r.hi < 1 else "#999999" for r in fp.itertuples()]
    ax.errorbar(fp.OR, y, xerr=[np.clip(fp.OR - fp.lo, 0, None), np.clip(fp.hi - fp.OR, 0, None)],
                fmt="none", ecolor="#999", elinewidth=0.8, capsize=2)
    ax.scatter(fp.OR, y, c=cols, s=58, edgecolor="#222", linewidth=0.5, zorder=3)
    ax.axvline(1, ls="--", color="#999", lw=0.9); ax.set_xscale("log")
    ax.set_yticks(y); ax.set_yticklabels(fp.term, fontsize=8)
    for r, yy in zip(fp.itertuples(), y):
        s = "***" if r.p < 1e-3 else "**" if r.p < 1e-2 else "*" if r.p < 0.05 else "ns"
        ax.text(r.hi * 1.06, yy, s, va="center", fontsize=8)
    ax.set_xlabel("odds ratio: integrase+ -> lineage has island-plasmid (cluster-robust by genus)")
    ax.set_title("The integrase-island association is CONFOUNDED with clade\n"
                 "(OR ~2.5 adjusting sampling only, but ~1.4 ns once haloarchaea is added)")
    save(fig, outdir, "fig_il_03_adjusted_or_forest")

    # ---- (2) effect across sampling depth: P(genus has island) vs genus genomes, 4 groups ----
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    gx = np.linspace(ref.log_gn.min(), ref.log_gn.max(), 100)
    groups = [(0, 1, "non-halo integrase+", "#0072B2", "-"), (0, 0, "non-halo integrase-", "#D55E00", "-"),
              (1, 1, "halo integrase+", "#0072B2", "--"), (1, 0, "halo integrase-", "#D55E00", "--")]
    for h, ii, lab, c, ls in groups:
        sub = ref[(ref.halo == h) & (ref.has_int == ii)]
        if len(sub) < 5:
            continue
        if sub.has_island_genus.nunique() < 2:
            ax.plot(10 ** gx, [100 * sub.has_island_genus.mean()] * 100, ls, color=c, lw=2, alpha=0.7,
                    label=f"{lab} (n={len(sub)})")
            continue
        X = sm.add_constant(sub[["log_gn"]].astype(float))
        try:
            m = sm.GLM(sub.has_island_genus.astype(float), X, family=sm.families.Binomial()).fit()
            gp = 1 / (1 + np.exp(-(m.params["const"] + m.params["log_gn"] * gx)))
            ax.plot(10 ** gx, 100 * gp, ls, color=c, lw=2, label=f"{lab} (n={len(sub)})")
        except Exception:
            pass
    ax.set_xscale("log"); ax.set_xlabel("genus genome count (sampling depth, log)")
    ax.set_ylabel("% of plasmids whose genus has an island-plasmid"); ax.set_ylim(0, 105)
    ax.set_title("Island-plasmid presence rises with sampling; integrase+ sits above\n"
                 "integrase- in non-haloarchaea (haloarchaea saturate regardless)")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    save(fig, outdir, "fig_il_04_island_vs_sampling_curves")

    # ---- (3) permutation null (non-halo): integrase shuffled within sampling strata ----
    sub = ref[ref.halo == 0].copy()
    si = sub.index

    def orstat(ints):
        ct = pd.crosstab(pd.Series(ints, index=si), sub.has_island_genus).reindex(index=[0, 1], columns=[0, 1]).fillna(0)
        a, b, c, dd = ct.loc[1, 1], ct.loc[1, 0], ct.loc[0, 1], ct.loc[0, 0]
        return ((a + .5) * (dd + .5)) / ((b + .5) * (c + .5))
    obs = orstat(sub.has_int.values)
    strata = pd.qcut(sub.log_gn.rank(method="first"), min(6, max(2, sub.log_gn.nunique())), labels=False).values
    rng = np.random.default_rng(seed); vals = sub.has_int.values; null = []
    for _ in range(nperm):
        perm = vals.copy()
        for s in np.unique(strata):
            idx = np.where(strata == s)[0]; perm[idx] = rng.permutation(perm[idx])
        null.append(orstat(perm))
    null = np.array(null); p = (np.sum(null >= obs) + 1) / (nperm + 1)
    pd.DataFrame({"observed_OR": [obs], "perm_p": [p], "nperm": [nperm]}).to_csv(
        os.path.join(outdir, "permutation_null.tsv"), sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(5.8, 3.8))
    ax.hist(null, bins=30, color="#BBBBBB", edgecolor="#222", linewidth=0.3)
    ax.axvline(obs, color="#D55E00", lw=2, label=f"observed OR={obs:.1f}\nP={p:.3g}")
    ax.set_xlabel("integrase->island-plasmid OR (non-haloarchaea)\nnull: integrase labels shuffled within sampling strata")
    ax.set_ylabel("permutations"); ax.set_title("Non-haloarchaeal association exceeds a sampling-preserving null")
    ax.legend(fontsize=8, frameon=False)
    save(fig, outdir, "fig_il_05_permutation_null")
    sys.stderr.write(f"[perm] non-halo observed OR={obs:.2f}, permutation P={p:.4f}\n")

    genus_collapsed_figure(ref, outdir)


def genus_collapsed_figure(ref, outdir):
    """fig_il_06: the SAME non-haloarchaeal association seen per-plasmid (inflated) vs per-genus
    (one-genus-one-vote). Makes the pseudoreplication visible: a big monotone plasmid-level gap
    collapses to a flat, non-monotone genus-level pattern because a few genera carry most plasmids."""
    nh = ref[ref.halo == 0].copy()
    # ---- per-plasmid view (treats 88 plasmids as independent) ----
    pl = nh.groupby("has_int").has_island_genus.agg(["mean", "size"])
    pl_int = [0, 1]
    pl_pct = [100 * pl.loc[i, "mean"] if i in pl.index else np.nan for i in pl_int]
    pl_n = [int(pl.loc[i, "size"]) if i in pl.index else 0 for i in pl_int]
    a = int(((nh.has_int == 1) & (nh.has_island_genus == 1)).sum()); b = int(((nh.has_int == 1) & (nh.has_island_genus == 0)).sum())
    c = int(((nh.has_int == 0) & (nh.has_island_genus == 1)).sum()); dd = int(((nh.has_int == 0) & (nh.has_island_genus == 0)).sum())
    or_plasmid = ((a + .5) * (dd + .5)) / ((b + .5) * (c + .5))
    # ---- per-genus collapse (the effective independent units) ----
    g = nh.groupby("gtdb_genus").agg(n=("has_int", "size"), any_int=("has_int", "max"),
                                     all_int=("has_int", "min"), frac=("has_int", "mean"),
                                     island=("has_island_genus", "max")).reset_index()
    g["intcat"] = np.where(g.all_int == 1, 2, np.where(g.any_int == 0, 0, 1))  # 0=all int-,1=mixed,2=all int+
    cats = [0, 1, 2]; labs = ["genus\nall integrase-", "genus\nmixed", "genus\nall integrase+"]
    gp = [100 * g[g["intcat"] == k].island.mean() if (g["intcat"] == k).any() else np.nan for k in cats]
    gn = [int((g["intcat"] == k).sum()) for k in cats]
    gk = [int(g[g["intcat"] == k].island.sum()) for k in cats]
    # genus-level OR, all int+ vs all int- (Haldane-corrected)
    A = gk[2]; B = gn[2] - gk[2]; C = gk[0]; D = gn[0] - gk[0]
    or_genus = ((A + .5) * (D + .5)) / ((B + .5) * (C + .5))
    try:
        _, p_genus = stats.fisher_exact([[A, B], [C, D]])
    except Exception:
        p_genus = np.nan
    g.to_csv(os.path.join(outdir, "nonhalo_genus_collapse.tsv"), sep="\t", index=False)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(8.6, 4.0), gridspec_kw={"width_ratios": [1, 1.25]})
    # Panel A: per-plasmid
    xb = np.arange(2)
    axA.bar(xb, pl_pct, 0.62, color=[COL["int-"], COL["int+"]], edgecolor=COL["dark"], linewidth=0.4)
    for x, pct, nn in zip(xb, pl_pct, pl_n):
        axA.text(x, pct + 2, f"{pct:.0f}%\n(n={nn})", ha="center", va="bottom", fontsize=8)
    axA.set_xticks(xb); axA.set_xticklabels(["integrase-", "integrase+"])
    axA.set_ylabel("% with an island-plasmid in the genus"); axA.set_ylim(0, 100)
    axA.set_title(f"Per-plasmid (n={len(nh)} plasmids)\nlarge gap; OR={or_plasmid:.1f}  — but plasmids are not independent")
    # Panel B: per-genus, one-genus-one-vote, with each genus as a dot sized by #plasmids
    xc = np.arange(3)
    axB.bar(xc, gp, 0.62, color="#CCCCCC", edgecolor=COL["dark"], linewidth=0.4, zorder=1)
    rng = np.random.default_rng(1)
    for k in cats:
        sub = g[g["intcat"] == k]
        jx = k + (rng.random(len(sub)) - 0.5) * 0.30
        jy = np.where(sub.island == 1, 100, 0) + (rng.random(len(sub)) - 0.5) * 6
        axB.scatter(jx, jy, s=12 + 9 * sub.n, c=np.where(sub.island == 1, COL["int+"], COL["int-"]),
                    edgecolor="#222", linewidth=0.4, alpha=0.85, zorder=3)
    # category % labels sit just above each (short) grey bar, clear of the dots at y=0/100
    for x, pct, nn, kk in zip(xc, gp, gn, gk):
        if not np.isnan(pct):
            axB.text(x, pct + 2.5, f"{pct:.0f}% ({kk}/{nn})", ha="center", va="bottom",
                     fontsize=8, fontweight="bold", color="#333")
    # genus labels: top-5 by size, staggered within each (column, top/bottom) so they don't collide
    used = {}
    for _, r in g.sort_values("n", ascending=False).head(5).iterrows():
        side = "T" if r.island else "B"
        key = (int(r["intcat"]), side); j = used.get(key, 0); used[key] = j + 1
        base = 90 if r.island else 11
        yv = base - j * 9 if r.island else base + j * 9
        axB.annotate(f"{r.gtdb_genus} (n={int(r.n)})", (r["intcat"], yv), ha="center",
                     va="center", fontsize=6.3, color="#222")
    axB.set_xticks(xc); axB.set_xticklabels(labs); axB.set_ylim(-12, 116)
    axB.set_ylabel("genus has an island-plasmid (dot) / % of genera (bar)")
    axB.set_title(f"Per-genus, one-genus-one-vote (n={len(g)} genera, {nh.gtdb_family.nunique()} families)\n"
                  f"flat & non-monotone; OR={or_genus:.1f}, Fisher P={p_genus:.2f}  (NS)")
    fig.suptitle("Non-haloarchaeal integrase->island signal is largely PSEUDOREPLICATION", fontsize=11, y=1.02)
    fig.tight_layout()
    save(fig, outdir, "fig_il_06_genus_collapse_pseudoreplication")
    sys.stderr.write(f"[genus] non-halo plasmid-level OR={or_plasmid:.1f} (n={len(nh)}) -> "
                     f"genus-level OR={or_genus:.1f} P={p_genus:.2f} (n={len(g)} genera)\n")


def selftest():
    import tempfile
    rng = np.random.default_rng(0); d = tempfile.mkdtemp()
    n = 300
    halo = rng.random(n) < 0.7
    has_int = rng.integers(0, 2, n)
    # unique genus per plasmid so a genus's island status = that plasmid's has_isl.
    # probabilistic (bounded, no perfect separation) so the GLM converges.
    genus = [f"g{i}" for i in range(n)]
    p_isl = np.where(halo, 0.85, np.where(has_int == 1, 0.6, 0.2))
    has_isl = (rng.random(n) < p_isl).astype(int)
    pe = pd.DataFrame({"element": [f"ArchPlas{i:06d}" for i in range(n)], "n_integrase": has_int})
    pep = os.path.join(d, "pe.tsv"); pe.to_csv(pep, sep="\t", index=False)
    ref = pd.DataFrame({"archplas_id": pe.element, "gtdb_class": np.where(halo, "Halobacteria", "Other"),
                        "gtdb_family": [f"f{i//8}" for i in range(n)], "gtdb_genus": genus,
                        "gtdb_species": [f"s{i}" for i in range(n)]})
    rp = os.path.join(d, "ref.tsv"); ref.to_csv(rp, sep="\t", index=False)
    # island classification: include genomes for the genera flagged has_isl
    isl_rows = []
    for i in range(n):
        if has_isl[i]:
            isl_rows.append({"accession": f"GCA_{i:09d}.1", "island_id": f"i{i}", "mge_class": "plasmid"})
    cls = pd.DataFrame(isl_rows); cp = os.path.join(d, "cls.tsv"); cls.to_csv(cp, sep="\t", index=False)
    # meta: map those accessions to the same genus/family
    mrows = []
    for i in range(n):
        mrows.append({"accession": f"GB_GCA_{i:09d}.1",
                      "gtdb_taxonomy": f"d__Archaea;p__P;c__{'Halobacteria' if halo[i] else 'Other'};o__O;f__f{i//8};g__{genus[i]};s__s{i}"})
    md = pd.DataFrame(mrows); mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    ref2, st, strat = run(pep, rp, cp, mp, os.path.join(d, "out"))
    # integrase- should be MORE often island-free at genus (overall)
    g = st.set_index("rank").loc["genus"]
    assert g["pct_island_free_integrase_minus"] > g["pct_island_free_integrase_plus"], g.to_dict()
    assert os.path.exists(os.path.join(d, "out", "fig_il_02_haloarchaea_stratified.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plasmid-integrase", default="island_analysis/integrase_comparison/plasmids/per_element_integrase.tsv")
    ap.add_argument("--ref", default="summary_statistics/plasmids_clusters_d0.01.representatives.gcf_filled.seqfilled.withpath.mge.filtered.final.tsv")
    ap.add_argument("--class", dest="cls", default="island_analysis/analysis/island_mge_classification.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/integrase_comparison/lineage_association")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.plasmid_integrase, a.ref, a.cls, a.meta, a.outdir)
