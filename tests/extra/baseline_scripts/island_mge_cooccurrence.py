#!/usr/bin/env python3
"""
island_mge_cooccurrence.py  (idea 6)

Do MGE classes co-occur or exclude one another within a genome, beyond what genome size
alone predicts? Larger genomes carry more of everything, which manufactures spurious positive
co-occurrence, so the null holds genome size constant.

Two complementary tests on per-genome class presence/absence:
  (1) Permutation null: each class's presence vector is shuffled WITHIN genome-size deciles,
      preserving its size-dependent prevalence while breaking cross-class association. Observed
      pair co-occurrence is compared to this null -> z-score, empirical two-sided P, log2(obs/exp).
  (2) Logistic cross-check: P(class A present) ~ class B present + log10(genome size); the
      size-adjusted odds ratio for B is the partial association.

Inputs:  --counts per_genome_class_counts.tsv   --meta ar53_metadata_r232.tsv
Outputs (--outdir island_analysis/extra_analyses/mge_cooccurrence):
  class_prevalence.tsv, cooccurrence_observed_expected.tsv, pairwise_logistic_OR.tsv
  fig_co_01_obs_exp_heatmap.{png,svg}  fig_co_02_logistic_OR.{png,svg}
  fig_co_03_prevalence_by_size.{png,svg}

Run: python3 island_mge_cooccurrence.py  |  self-test: python3 island_mge_cooccurrence.py --selftest
"""
import argparse, os, re, sys, warnings, itertools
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
COL = {"blue": "#0072B2", "green": "#009E73", "orange": "#D55E00", "grey": "#999999", "dark": "#222222"}
MGE = ["plasmid", "virus", "ICE", "phage_plasmid"]
ALL = ["plasmid", "virus", "ICE", "phage_plasmid", "other"]


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def nkey(a):
    if not isinstance(a, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", a)
    return m.group(1) if m else (re.search(r"(\d{6,}\.\d+)", a).group(1) if re.search(r"(\d{6,}\.\d+)", a) else None)


def perm_within_strata(v, strata_idx, nperm, rng):
    """Return (nperm, N) matrix; each row is v permuted independently within each stratum."""
    N = len(v)
    P = np.tile(v.astype(np.int8), (nperm, 1))
    for idx in strata_idx:
        if len(idx) > 1:
            block = np.tile(v[idx], (nperm, 1))
            P[:, idx] = rng.permuted(block, axis=1)
    return P


def logistic_OR(pres, A, B, logsize):
    """Size-adjusted OR for B predicting A presence (IRLS logistic)."""
    y = pres[A].values.astype(float)
    X = np.column_stack([np.ones(len(y)), pres[B].values.astype(float), logsize])
    beta = np.zeros(3)
    for _ in range(100):
        eta = np.clip(X @ beta, -30, 30)
        mu = 1 / (1 + np.exp(-eta))
        W = np.clip(mu * (1 - mu), 1e-9, None)
        z = eta + (y - mu) / W
        try:
            bn = np.linalg.solve((X.T * W) @ X, (X.T * W) @ z)
        except np.linalg.LinAlgError:
            bn = np.linalg.lstsq((X.T * W) @ X, (X.T * W) @ z, rcond=None)[0]
        if np.max(np.abs(bn - beta)) < 1e-8:
            beta = bn; break
        beta = bn
    eta = np.clip(X @ beta, -30, 30); mu = 1 / (1 + np.exp(-eta)); W = np.clip(mu * (1 - mu), 1e-9, None)
    try:
        cov = np.linalg.inv((X.T * W) @ X)
        se = np.sqrt(cov[1, 1])
    except np.linalg.LinAlgError:
        se = np.nan
    from scipy import stats
    zst = beta[1] / se if se and not np.isnan(se) else np.nan
    p = 2 * stats.norm.sf(abs(zst)) if not np.isnan(zst) else np.nan
    return np.exp(beta[1]), np.exp(beta[1] - 1.96 * se), np.exp(beta[1] + 1.96 * se), p


def run(counts, meta, outdir, nperm=2000, seed=0):
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(seed)
    pg = pd.read_csv(counts, sep="\t")
    for c in ALL:
        if c not in pg.columns:
            pg[c] = 0
    pg["nkey"] = pg["accession"].map(nkey)
    md = pd.read_csv(meta, sep="\t", dtype=str, usecols=["accession", "genome_size"])
    md["nkey"] = md["accession"].map(nkey)
    md["genome_size"] = pd.to_numeric(md["genome_size"], errors="coerce")
    md = md.dropna(subset=["genome_size"]).drop_duplicates("nkey")
    g = pg.merge(md[["nkey", "genome_size"]], on="nkey", how="left").dropna(subset=["genome_size"]).reset_index(drop=True)
    sys.stderr.write(f"[cooccurrence] {len(g)} genomes with size\n")

    pres = pd.DataFrame({c: (g[c] > 0).astype(int) for c in ALL})
    logsize = np.log10(g["genome_size"].values)
    prev = pd.DataFrame({"class": ALL,
                         "n_present": [int(pres[c].sum()) for c in ALL],
                         "prevalence": [pres[c].mean() for c in ALL],
                         "mean_count_when_present": [g.loc[pres[c] == 1, c].mean() for c in ALL]})
    prev.to_csv(os.path.join(outdir, "class_prevalence.tsv"), sep="\t", index=False)

    # size deciles -> strata index lists
    try:
        dec = pd.qcut(g["genome_size"], 10, labels=False, duplicates="drop")
    except ValueError:
        dec = pd.qcut(g["genome_size"].rank(method="first"), 10, labels=False)
    strata_idx = [np.where(dec.values == s)[0] for s in np.unique(dec.values)]

    # permutation matrices per class
    Pmat = {c: perm_within_strata(pres[c].values, strata_idx, nperm, rng) for c in ALL}

    rows = []
    for a, b in itertools.combinations(ALL, 2):
        obs = int((pres[a].values & pres[b].values).sum())
        null = (Pmat[a].astype(bool) & Pmat[b].astype(bool)).sum(axis=1)
        exp = float(null.mean()); sd = float(null.std(ddof=1))
        z = (obs - exp) / sd if sd > 0 else np.nan
        # empirical two-sided p
        p_emp = (np.sum(np.abs(null - exp) >= abs(obs - exp)) + 1) / (nperm + 1)
        l2 = np.log2(obs / exp) if exp > 0 and obs > 0 else (np.nan if obs == 0 and exp == 0 else -np.inf if obs == 0 else np.inf)
        rows.append(dict(class_a=a, class_b=b, observed=obs, expected=round(exp, 2),
                         z=round(z, 3) if not np.isnan(z) else np.nan, log2_obs_exp=round(l2, 3),
                         p_perm=p_emp))
    oe = pd.DataFrame(rows)
    # BH-FDR on permutation p
    from scipy import stats as _st
    m = len(oe)
    order = oe["p_perm"].rank(method="first")
    oe["q_perm"] = np.minimum(1, oe["p_perm"] * m / order)
    oe.to_csv(os.path.join(outdir, "cooccurrence_observed_expected.tsv"), sep="\t", index=False)

    # logistic OR (size-adjusted), both directions averaged
    lr = []
    for a, b in itertools.combinations(ALL, 2):
        oab = logistic_OR(pres, a, b, logsize)
        oba = logistic_OR(pres, b, a, logsize)
        lr.append(dict(class_a=a, class_b=b, OR_a_on_b=oab[0], OR_b_on_a=oba[0],
                       OR_mean=np.sqrt(oab[0] * oba[0]) if oab[0] > 0 and oba[0] > 0 else np.nan,
                       p_a=oab[3], p_b=oba[3]))
    lrt = pd.DataFrame(lr)
    lrt.to_csv(os.path.join(outdir, "pairwise_logistic_OR.tsv"), sep="\t", index=False)

    # ---- fig 1: log2(obs/exp) heatmap with significance ----
    # restrict to classes with enough genomes for the test to have power (drop phage_plasmid, n~8)
    hm = [c for c in ALL if int(prev.loc[prev["class"] == c, "n_present"].iloc[0]) >= 30]
    M = pd.DataFrame(np.nan, index=hm, columns=hm)
    Q = pd.DataFrame(np.nan, index=hm, columns=hm)
    for _, r in oe.iterrows():
        if r.class_a in hm and r.class_b in hm:
            v = r.log2_obs_exp if np.isfinite(r.log2_obs_exp) else np.nan
            M.loc[r.class_a, r.class_b] = v; M.loc[r.class_b, r.class_a] = v
            Q.loc[r.class_a, r.class_b] = r.q_perm; Q.loc[r.class_b, r.class_a] = r.q_perm
    fin = M.values[np.isfinite(M.values)]
    vmax = float(np.nanmax(np.abs(fin))) if fin.size else 0.5
    vmax = max(vmax, 0.05)
    fig, ax = plt.subplots(figsize=(5.8, 5.0))
    im = ax.imshow(M.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(hm))); ax.set_xticklabels(hm, rotation=40, ha="right")
    ax.set_yticks(range(len(hm))); ax.set_yticklabels(hm)
    for i in range(len(hm)):
        for j in range(len(hm)):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", color=COL["grey"])
            elif np.isfinite(M.values[i, j]):
                q = Q.values[i, j]
                star = "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns"
                tc = "white" if abs(M.values[i, j]) > 0.55 * vmax else COL["dark"]
                ax.text(j, i, f"{M.values[i, j]:+.2f}\n{star}", ha="center", va="center",
                        fontsize=7.5, color=tc)
    cb = fig.colorbar(im, ax=ax, shrink=0.78); cb.set_label("log2(observed / size-matched expected)")
    ax.set_title("MGE-class co-occurrence vs size-controlled null\n"
                 "+ co-occur, − exclude; */**/*** = BH-q<0.05/0.01/0.001 (phage_plasmid omitted, n=8)")
    save(fig, outdir, "fig_co_01_obs_exp_heatmap")

    # ---- fig 2: size-adjusted logistic OR (MGE classes only) ----
    pairs = list(itertools.combinations(MGE, 2))
    vals = []
    for a, b in pairs:
        rr = lrt[(lrt.class_a == a) & (lrt.class_b == b)]
        if len(rr) == 0:
            rr = lrt[(lrt.class_a == b) & (lrt.class_b == a)]
        vals.append((f"{a} – {b}", float(rr["OR_mean"].iloc[0])))
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    lab = [v[0] for v in vals]; orv = [v[1] for v in vals]
    yp = np.arange(len(lab))
    ax.scatter(orv, yp, s=60, color=[COL["green"] if o > 1 else COL["orange"] for o in orv],
               edgecolor=COL["dark"], zorder=3)
    ax.axvline(1, ls="--", color=COL["grey"])
    ax.set_yticks(yp); ax.set_yticklabels(lab)
    ax.set_xlabel("size-adjusted odds ratio (geometric mean of both directions)")
    ax.set_title("Pairwise co-occurrence, adjusted for genome size (logistic)")
    save(fig, outdir, "fig_co_02_logistic_OR")

    # ---- fig 3: prevalence by genome-size decile (shows the dependence the null removes) ----
    g["sizedec"] = dec
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    cmap = {"plasmid": COL["blue"], "virus": COL["orange"], "ICE": COL["green"], "phage_plasmid": COL["dark"]}
    midsize = g.groupby("sizedec")["genome_size"].median() / 1e6
    for c in MGE:
        pr = pres.assign(sizedec=dec).groupby("sizedec")[c].mean()
        ax.plot(midsize.values, pr.values, "-o", ms=4, color=cmap[c], label=c)
    ax.set_xlabel("genome size decile (median Mb)")
    ax.set_ylabel("fraction of genomes with class present")
    ax.set_title("Class prevalence rises with genome size\n(the confound the permutation null controls for)")
    ax.legend(fontsize=7, frameon=False)
    save(fig, outdir, "fig_co_03_prevalence_by_size")

    print("== MGE co-occurrence (size-controlled) ==")
    print(prev.to_string(index=False))
    print("\nsignificant pairs (BH-q<0.05):")
    sig = oe[oe.q_perm < 0.05].sort_values("z")
    print(sig[["class_a", "class_b", "observed", "expected", "log2_obs_exp", "z", "q_perm"]].to_string(index=False) if len(sig) else "  none")
    print(f"figures + tables -> {outdir}")
    return oe, lrt


def selftest():
    rng = np.random.default_rng(3)
    n = 1500
    size = rng.uniform(1.5e6, 5e6, n)
    s = (size - size.min()) / (size.max() - size.min())
    # prevalence rises with size for all; plus an EXTRA positive plasmid-virus link, and ICE excludes virus
    pl = (rng.random(n) < 0.2 + 0.5 * s).astype(int)
    vi = (rng.random(n) < 0.1 + 0.4 * s + 0.25 * pl).astype(int)   # plasmid->virus positive
    ic = (rng.random(n) < 0.1 + 0.3 * s - 0.15 * vi).clip(0, 1)
    ic = (rng.random(n) < np.clip(0.1 + 0.3 * s - 0.2 * vi, 0, 1)).astype(int)
    pp = (rng.random(n) < 0.02 + 0.05 * s).astype(int)
    pg = pd.DataFrame({"accession": [f"GCA_{i:09d}.1" for i in range(n)],
                       "plasmid": pl * rng.integers(1, 4, n), "virus": vi * rng.integers(1, 3, n),
                       "ICE": ic, "phage_plasmid": pp, "other": rng.integers(0, 4, n)})
    md = pd.DataFrame({"accession": [f"GB_GCA_{i:09d}.1" for i in range(n)], "genome_size": size.astype(int).astype(str)})
    import tempfile
    d = tempfile.mkdtemp()
    cp = os.path.join(d, "c.tsv"); pg.to_csv(cp, sep="\t", index=False)
    mp = os.path.join(d, "m.tsv"); md.to_csv(mp, sep="\t", index=False)
    oe, lrt = run(cp, mp, os.path.join(d, "out"), nperm=800, seed=1)
    pv = oe[((oe.class_a == "plasmid") & (oe.class_b == "virus"))].iloc[0]
    assert pv["z"] > 2 and pv["log2_obs_exp"] > 0, pv  # detects the injected positive link above size
    assert os.path.exists(os.path.join(d, "out", "fig_co_01_obs_exp_heatmap.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", default="island_analysis/analysis/per_genome_class_counts.tsv")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv")
    ap.add_argument("--outdir", default="island_analysis/extra_analyses/mge_cooccurrence")
    ap.add_argument("--nperm", type=int, default=2000)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.counts, a.meta, a.outdir, nperm=a.nperm)
