#!/usr/bin/env python3
"""
compare_groups.py
=================

Comparative analysis of genomic islands WITHIN and BETWEEN groups (e.g. two species
sampled at three locations), driven by a sample-metadata table. Reads the
collect_islands.py tables (+ optional island-family matrix, genome distances,
re-BLAST presence/absence, curated cargo) and emits publication figures (PNG + an
editable-text SVG for Illustrator) plus statistics tables.

Metadata TSV (header required) must contain: accession, species, location.
Optional columns used when present: lat, lon (decimal degrees, for distance-decay),
assembly_N50, completeness, genome_size (covariate diagnostics).

Defensibility is built in: counts are modelled with a negative-binomial GLM
(genome-size offset) when statsmodels is available, else Kruskal-Wallis; categorical
contrasts use Fisher/chi-square with Benjamini-Hochberg FDR; community structure uses
PERMANOVA and (partial) Mantel via label/matrix permutation; assembly quality is
shown as a covariate. Every analysis block is independent and skipped (with a note)
if its inputs are missing. See docs/analysis_plan.md for the full rationale + caveats.

Usage:
  python3 compare_groups.py --results RESULTS_DIR --metadata metadata.tsv --outdir OUT \
      [--family-matrix .../family_presence_absence.tsv] \
      [--within-family-ani .../within_family_ani.tsv] \
      [--genome-distances .../genome_distances.tsv] \
      [--curated-cargo .../curated_cargo.tsv] [--perm 999]
"""

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore")
try:
    from scipy import stats as ss
except Exception:
    ss = None

C = {"blue": "#4477AA", "cyan": "#66CCEE", "green": "#228833", "yellow": "#CCBB44",
     "red": "#EE6677", "purple": "#AA3377", "grey": "#BBBBBB", "dark": "#333333",
     "orange": "#EE7733", "teal": "#009988"}
CYCLE = [C["blue"], C["red"], C["green"], C["yellow"], C["purple"], C["cyan"],
         C["orange"], C["teal"], C["grey"]]


def set_style(svg_paths=False):
    matplotlib.rcParams.update({
        "svg.fonttype": "path" if svg_paths else "none",
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": C["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    })


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figure)
except Exception:
    px = None


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str) if (path and os.path.isfile(path)) else None


def numc(df, col):
    return pd.to_numeric(df[col], errors="coerce") if (df is not None and col in df.columns) else pd.Series(dtype=float)


def write_stats(outdir, name, df):
    p = os.path.join(outdir, "stats", name + ".tsv")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    df.to_csv(p, sep="\t", index=False)
    print("  stats: %s" % name)


# --------------------------------------------------------------- statistics
def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


def kw_and_pairwise(values_by_group):
    """Kruskal-Wallis omnibus + pairwise Mann-Whitney (BH). Returns dict."""
    groups = [g for g, v in values_by_group.items() if len(v) >= 1]
    data = [np.asarray(values_by_group[g], float) for g in groups]
    data = [d[~np.isnan(d)] for d in data]
    res = {"groups": groups, "n": [len(d) for d in data], "kw_p": np.nan, "pairwise": []}
    usable = [d for d in data if len(d) >= 2]
    if ss is not None and len(usable) >= 2 and sum(len(d) for d in usable) >= 5:
        try:
            res["kw_p"] = ss.kruskal(*[d for d in data if len(d) > 0]).pvalue
        except Exception:
            pass
        pv, pairs = [], []
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                if len(data[i]) >= 2 and len(data[j]) >= 2:
                    try:
                        p = ss.mannwhitneyu(data[i], data[j], alternative="two-sided").pvalue
                    except Exception:
                        p = np.nan
                    pairs.append((groups[i], groups[j])); pv.append(p)
        q = bh_fdr([x for x in pv if x == x]) if any(x == x for x in pv) else []
        qi = 0
        for (a, b), p in zip(pairs, pv):
            qq = q[qi] if (p == p and len(q)) else np.nan
            if p == p:
                qi += 1
            res["pairwise"].append((a, b, p, qq))
    return res


def permanova(D, labels, perm=999, seed=0):
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels); n = len(labels)
    groups = np.unique(labels); a = len(groups)
    if a < 2 or n <= a:
        return np.nan, np.nan
    D2 = D ** 2
    sst = D2[np.triu_indices(n, 1)].sum() / n

    def ssw(lab):
        s = 0.0
        for g in groups:
            idx = np.where(lab == g)[0]; ng = len(idx)
            if ng > 1:
                sub = D2[np.ix_(idx, idx)]
                s += sub[np.triu_indices(ng, 1)].sum() / ng
        return s
    sw = ssw(labels)
    if sw <= 0:
        return np.nan, np.nan
    F = ((sst - sw) / (a - 1)) / (sw / (n - a))
    cnt = 1
    for _ in range(perm):
        pl = rng.permutation(labels)
        swp = ssw(pl)
        Fp = ((sst - swp) / (a - 1)) / (swp / (n - a)) if swp > 0 else np.inf
        if Fp >= F:
            cnt += 1
    return F, cnt / (perm + 1)


def _utri(M):
    return M[np.triu_indices(len(M), 1)]


def mantel(D1, D2, perm=999, seed=0, partial=None):
    rng = np.random.default_rng(seed); n = len(D1)
    x, y = _utri(D1), _utri(D2)
    if x.std() == 0 or y.std() == 0:
        return np.nan, np.nan
    if partial is not None:
        z = _utri(partial)
        if z.std() > 0:
            x = x - np.polyval(np.polyfit(z, x, 1), z)
            y = y - np.polyval(np.polyfit(z, y, 1), z)
    if x.std() == 0 or y.std() == 0:
        return np.nan, np.nan
    r = np.corrcoef(x, y)[0, 1]; cnt = 1
    for _ in range(perm):
        p = rng.permutation(n)
        D2p = D2[np.ix_(p, p)]
        yp = _utri(D2p)
        if partial is not None:
            zp = _utri(partial[np.ix_(p, p)])
            if zp.std() > 0:
                yp = yp - np.polyval(np.polyfit(zp, yp, 1), zp)
        if abs(np.corrcoef(x, yp)[0, 1]) >= abs(r):
            cnt += 1
    return r, cnt / (perm + 1)


def pcoa(D, k=2):
    n = len(D); D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    w, V = np.linalg.eigh(B)
    idx = np.argsort(w)[::-1]; w = w[idx]; V = V[:, idx]
    coords = V[:, :k] * np.sqrt(np.maximum(w[:k], 0))
    tot = np.maximum(w, 0).sum()
    expl = (np.maximum(w[:k], 0) / tot) if tot > 0 else np.zeros(k)
    return coords, expl


def jaccard_matrix(P):
    n = P.shape[0]; D = np.zeros((n, n)); Pb = P.astype(bool)
    for i in range(n):
        for j in range(i + 1, n):
            u = (Pb[i] | Pb[j]).sum()
            D[i, j] = D[j, i] = (1 - (Pb[i] & Pb[j]).sum() / u) if u else 0.0
    return D


def haversine_matrix(lat, lon):
    lat = np.radians(np.asarray(lat, float)); lon = np.radians(np.asarray(lon, float))
    n = len(lat); D = np.zeros((n, n))
    for i in range(n):
        dlat = lat - lat[i]; dlon = lon - lon[i]
        h = np.sin(dlat / 2) ** 2 + np.cos(lat[i]) * np.cos(lat) * np.sin(dlon / 2) ** 2
        D[i] = 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))
    return D


# --------------------------------------------------------------- plot blocks
def grouped_box(ax, df, value, group, order=None, title="", ylab=""):
    order = order or sorted(df[group].dropna().unique())
    data = [pd.to_numeric(df.loc[df[group] == g, value], errors="coerce").dropna().values for g in order]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order, rotation=20, ha="right")
    for i, (patch, d) in enumerate(zip(bp["boxes"], data)):
        patch.set_facecolor(CYCLE[i % len(CYCLE)]); patch.set_alpha(0.6)
        if len(d):
            ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(d)), d, s=8,
                       color=C["dark"], alpha=0.5, zorder=3)
    for m in bp["medians"]:
        m.set_color(C["dark"])
    ax.set_title(title); ax.set_ylabel(ylab)


def block_load(calls, summary, meta, outdir, perm):
    if summary is None:
        return
    s = summary.merge(meta, on="accession", how="inner")
    s = s[s.get("status", "completed") == "completed"] if "status" in s.columns else s
    if s.empty:
        return
    metrics = [("islands_per_Mb", "islands per Mb"),
               ("n_islands", "islands per genome"),
               ("pct_genome_in_islands", "% of genome in islands")]
    rows = []
    for factor in ("species", "location"):
        if factor not in s.columns:
            continue
        fig, axes = plt.subplots(1, len(metrics), figsize=(4.2 * len(metrics), 3.6))
        for ax, (m, lab) in zip(np.atleast_1d(axes), metrics):
            grouped_box(ax, s, m, factor, title="%s by %s" % (lab, factor), ylab=lab)
            vbg = {g: pd.to_numeric(s.loc[s[factor] == g, m], errors="coerce").dropna().values
                   for g in s[factor].dropna().unique()}
            res = kw_and_pairwise(vbg)
            rows.append({"factor": factor, "metric": m, "test": "Kruskal-Wallis",
                         "groups": ";".join(map(str, res["groups"])), "n": ";".join(map(str, res["n"])),
                         "p": res["kw_p"]})
            for a, b, p, q in res["pairwise"]:
                rows.append({"factor": factor, "metric": m, "test": "MWU %s vs %s" % (a, b),
                             "groups": "%s;%s" % (a, b), "n": "", "p": p, "q_BH": q})
        fig.suptitle("Island burden by %s" % factor, fontweight="bold")
        save(fig, outdir, "cmp_load_by_%s" % factor)
    # negative-binomial GLM (count ~ species + location, offset log genome size)
    try:
        import statsmodels.api as sm
        import statsmodels.formula.api as smf
        d = s.copy()
        d["n_islands"] = pd.to_numeric(d["n_islands"], errors="coerce")
        d["glen"] = pd.to_numeric(d.get("genome_length_bp", d.get("genome_size", np.nan)), errors="coerce")
        d = d.dropna(subset=["n_islands"])
        # categorical dtype avoids needing patsy's C() (which collides with the color dict 'C')
        for f in ("species", "location"):
            if f in d.columns:
                d[f] = d[f].astype("category")
        if {"species", "location"}.issubset(d.columns) and d["species"].nunique() >= 2:
            formula = "n_islands ~ species + location" if d["location"].nunique() >= 2 else "n_islands ~ species"
            kw = {}
            if d["glen"].notna().all() and (d["glen"] > 0).all():
                kw["offset"] = np.log(d["glen"].values)
            mod = smf.glm(formula, data=d, family=sm.families.NegativeBinomial(), **kw).fit()
            gl = pd.DataFrame({"term": mod.params.index, "coef": mod.params.values,
                               "p": mod.pvalues.values})
            write_stats(outdir, "load_negbinom_glm", gl)
    except Exception as ex:
        sys.stderr.write("  (negbin GLM skipped: %s)\n" % ex)
    if rows:
        write_stats(outdir, "load_tests", pd.DataFrame(rows))
    # covariate diagnostics: load vs assembly quality
    for cov in ("assembly_N50", "completeness"):
        x = numc(s, cov)
        y = numc(s, "islands_per_Mb")
        m = x.notna() & y.notna()
        if m.sum() >= 5:
            fig, ax = plt.subplots(figsize=(4.2, 3.3))
            ax.scatter(x[m], y[m], s=14, color=C["grey"], edgecolor=C["dark"], linewidth=0.3)
            rho = ss.spearmanr(x[m], y[m]) if ss else None
            ax.set_xlabel(cov); ax.set_ylabel("islands per Mb")
            ax.set_title("Diagnostic — detection vs %s%s" % (cov, ("\nSpearman rho=%.2f p=%.3g" % (rho.correlation, rho.pvalue)) if rho else ""))
            save(fig, outdir, "cmp_diag_load_vs_%s" % cov)


def block_categorical(calls, meta, outdir, colname, fname, title):
    if calls is None or colname not in calls.columns:
        return
    d = calls.merge(meta, on="accession", how="inner")
    for factor in ("species", "location"):
        if factor not in d.columns:
            continue
        ct = pd.crosstab(d[colname], d[factor])
        if ct.shape[0] < 1 or ct.shape[1] < 2:
            continue
        prop = ct / ct.sum(axis=0)
        fig, ax = plt.subplots(figsize=(1.4 * ct.shape[1] + 2, 3.8))
        bottom = np.zeros(ct.shape[1])
        for i, cat in enumerate(prop.index):
            ax.bar(prop.columns, prop.loc[cat], bottom=bottom, label=str(cat),
                   color=CYCLE[i % len(CYCLE)])
            bottom += prop.loc[cat].values
        ax.set_ylabel("proportion"); ax.set_title("%s by %s" % (title, factor))
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
        plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
        save(fig, outdir, "cmp_%s_by_%s" % (fname, factor))
        # per-category enrichment: group vs rest, Fisher + BH
        if ss is not None:
            rows, pv = [], []
            for cat in ct.index:
                for grp in ct.columns:
                    a = ct.loc[cat, grp]; b = ct.loc[cat].sum() - a
                    c = ct[grp].sum() - a; dd = ct.values.sum() - a - b - c
                    try:
                        OR, p = ss.fisher_exact([[a, b], [c, dd]])
                    except Exception:
                        OR, p = np.nan, np.nan
                    rows.append({"factor": factor, colname: cat, "group": grp,
                                 "in_group": int(a), "odds_ratio": OR, "p": p}); pv.append(p)
            q = bh_fdr([x for x in pv if x == x])
            qi = 0
            for r in rows:
                if r["p"] == r["p"]:
                    r["q_BH"] = q[qi]; qi += 1
            write_stats(outdir, "%s_enrichment_by_%s" % (fname, factor), pd.DataFrame(rows))


def block_site_heatmap(calls, meta, outdir):
    if calls is None or "site" not in calls.columns:
        return
    d = calls.merge(meta, on="accession", how="inner")
    d = d[d.get("site_class", "") == "tRNA/tmRNA"] if "site_class" in d.columns else d
    if d.empty:
        return
    for factor in ("species", "location"):
        if factor not in d.columns:
            continue
        top = d["site"].value_counts().head(15).index
        sub = d[d["site"].isin(top)]
        ct = pd.crosstab(sub["site"], sub[factor])
        if ct.empty:
            continue
        fig, ax = plt.subplots(figsize=(1.1 * ct.shape[1] + 2.5, 0.3 * ct.shape[0] + 1.5))
        im = ax.imshow(ct.values, aspect="auto", cmap="viridis")
        ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
        ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index)
        for i in range(ct.shape[0]):
            for j in range(ct.shape[1]):
                ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=7,
                        color="white" if ct.values[i, j] < ct.values.max() / 2 else "black")
        fig.colorbar(im, ax=ax, label="islands")
        ax.set_title("tRNA integration-site usage by %s" % factor)
        save(fig, outdir, "cmp_site_usage_by_%s" % factor)


def block_cargo(genes, meta, outdir, curated=None):
    src = []
    if genes is not None and "category" in genes.columns:
        src.append((genes, "category", "cargo_category"))
    if curated is not None and "system" in curated.columns:
        src.append((curated, "system", "curated_system"))
    for tbl, col, fname in src:
        if "accession" not in tbl.columns:
            continue
        d = tbl.merge(meta, on="accession", how="inner")
        d = d[~d[col].isin(["hypothetical", "other", ""])] if col == "category" else d
        for factor in ("species", "location"):
            if factor not in d.columns or d.empty:
                continue
            ct = pd.crosstab(d[col], d[factor])
            if ct.empty:
                continue
            fig, ax = plt.subplots(figsize=(1.3 * ct.shape[1] + 3, 0.35 * ct.shape[0] + 2))
            im = ax.imshow(ct.values, aspect="auto", cmap="magma")
            ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
            ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index, fontsize=7)
            fig.colorbar(im, ax=ax, label="island genes")
            ax.set_title("%s by %s" % (fname.replace("_", " "), factor))
            save(fig, outdir, "cmp_%s_by_%s" % (fname, factor))


def block_amelioration(calls, meta, outdir):
    if calls is None:
        return
    d = calls.merge(meta, on="accession", how="inner")
    cols = [c for c in ("foreign", "delta_GC", "dinuc") if c in d.columns]
    if not cols:
        return
    for factor in ("species", "location"):
        if factor not in d.columns:
            continue
        fig, axes = plt.subplots(1, len(cols), figsize=(3.6 * len(cols), 3.3))
        for ax, c in zip(np.atleast_1d(axes), cols):
            grouped_box(ax, d, c, factor, title=c, ylab=c)
        fig.suptitle("Acquired-DNA signal (amelioration) by %s" % factor, fontweight="bold")
        save(fig, outdir, "cmp_amelioration_by_%s" % factor)


def block_family(fam, meta, gdist, outdir, perm):
    if fam is None:
        return None
    accs = [c for c in fam.columns if c != "family_id"]
    P = fam[accs].astype(float).fillna(0).values.T            # genomes x families
    accs = list(accs)
    md = meta.set_index("accession")
    keep = [i for i, a in enumerate(accs) if a in md.index]
    if len(keep) < 3:
        return None
    P = P[keep]; accs = [accs[i] for i in keep]
    sp = md.loc[accs, "species"].astype(str).values if "species" in md.columns else np.array(["?"] * len(accs))
    loc = md.loc[accs, "location"].astype(str).values if "location" in md.columns else np.array(["?"] * len(accs))
    D = jaccard_matrix(P)

    # ----- PCoA + PERMANOVA -----
    try:
        coords, expl = pcoa(D, 2)
        fig, ax = plt.subplots(figsize=(5.2, 4.2))
        markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
        locs = sorted(set(loc)); sps = sorted(set(sp))
        for si, s in enumerate(sps):
            for li, l in enumerate(locs):
                m = (sp == s) & (loc == l)
                if m.any():
                    ax.scatter(coords[m, 0], coords[m, 1], s=40, color=CYCLE[si % len(CYCLE)],
                               marker=markers[li % len(markers)], edgecolor=C["dark"], linewidth=0.4,
                               label="%s | %s" % (s, l))
        ax.set_xlabel("PCoA1 (%.0f%%)" % (100 * expl[0])); ax.set_ylabel("PCoA2 (%.0f%%)" % (100 * expl[1]))
        ax.set_title("Island-family content (Jaccard PCoA)")
        ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")
        save(fig, outdir, "cmp_family_pcoa")
        rows = []
        for factor, lab in ((sp, "species"), (loc, "location")):
            F, p = permanova(D, factor, perm)
            rows.append({"factor": lab, "test": "PERMANOVA", "pseudo_F": F, "p": p, "permutations": perm})
        write_stats(outdir, "family_permanova", pd.DataFrame(rows))
    except Exception as ex:
        sys.stderr.write("  (PCoA/PERMANOVA skipped: %s)\n" % ex)

    # ----- distance-decay (Mantel; partial Mantel controlling genome distance) -----
    if "lat" in md.columns and "lon" in md.columns:
        try:
            lat = pd.to_numeric(md.loc[accs, "lat"], errors="coerce").values
            lon = pd.to_numeric(md.loc[accs, "lon"], errors="coerce").values
            if np.isfinite(lat).all() and np.isfinite(lon).all():
                G = haversine_matrix(lat, lon)
                r, p = mantel(D, G, perm)
                rows = [{"test": "Mantel (island-Jaccard vs geographic km)", "r": r, "p": p}]
                Dc = None
                if gdist is not None:
                    gd = gdist.set_index(gdist.columns[0])
                    common = [a for a in accs if a in gd.index and a in gd.columns]
                    if len(common) == len(accs):
                        Dc = gd.loc[accs, accs].astype(float).values
                        rp, pp = mantel(D, G, perm, partial=Dc)
                        rows.append({"test": "partial Mantel (control genome distance)", "r": rp, "p": pp})
                write_stats(outdir, "distance_decay_mantel", pd.DataFrame(rows))
                fig, ax = plt.subplots(figsize=(4.6, 3.6))
                ax.scatter(_utri(G), _utri(D), s=10, color=C["teal"], alpha=0.5)
                ax.set_xlabel("geographic distance (km)"); ax.set_ylabel("island-content dissimilarity (Jaccard)")
                ax.set_title("Distance-decay (Mantel r=%.2f, p=%.3g)" % (r, p))
                save(fig, outdir, "cmp_distance_decay")
        except Exception as ex:
            sys.stderr.write("  (distance-decay skipped: %s)\n" % ex)

    # ----- shared-family classification + clustered presence/absence heatmap -----
    try:
        nfam = P.shape[1]
        n_g = P.sum(axis=0)
        sp_span = np.array([len(set(sp[P[:, k] > 0])) for k in range(nfam)])
        loc_span = np.array([len(set(loc[P[:, k] > 0])) for k in range(nfam)])
        cls = pd.DataFrame({
            "scope_species": np.where(sp_span >= 2, "cross-species", "single-species"),
            "scope_location": np.where(loc_span >= 2, "cross-location", "single-location"),
            "n_genomes": n_g.astype(int),
        })
        write_stats(outdir, "family_sharing_classification", cls.reset_index(drop=True))
        # bar of sharing scope
        fig, ax = plt.subplots(1, 2, figsize=(7, 3.2))
        cls["scope_species"].value_counts().reindex(["single-species", "cross-species"]).plot.bar(
            ax=ax[0], color=[C["blue"], C["red"]]); ax[0].set_title("families by species scope"); ax[0].set_ylabel("families")
        cls["scope_location"].value_counts().reindex(["single-location", "cross-location"]).plot.bar(
            ax=ax[1], color=[C["green"], C["orange"]]); ax[1].set_title("families by location scope")
        for a in ax:
            plt.setp(a.get_xticklabels(), rotation=15, ha="right")
        fig.suptitle("Island-family sharing within vs between groups", fontweight="bold")
        save(fig, outdir, "cmp_family_sharing")
        # clustered presence/absence heatmap (multi-genome families only)
        multi = np.where(n_g >= 2)[0]
        if len(multi) >= 2:
            from scipy.cluster.hierarchy import linkage, leaves_list
            from scipy.spatial.distance import squareform
            sub = P[:, multi]
            gorder = leaves_list(linkage(squareform(jaccard_matrix(sub), checks=False), method="average")) \
                if len(accs) >= 3 else range(len(accs))
            forder = leaves_list(linkage(squareform(jaccard_matrix(sub.T), checks=False), method="average")) \
                if len(multi) >= 3 else range(len(multi))
            gorder = list(gorder); forder = list(forder)
            mat = sub[np.ix_(gorder, forder)].T
            fig, ax = plt.subplots(figsize=(0.28 * len(accs) + 3, 0.18 * len(multi) + 2.5))
            ax.imshow(mat, aspect="auto", cmap="Greys", interpolation="nearest")
            ax.set_yticks([]); ax.set_ylabel("island families (shared)")
            ax.set_xticks(range(len(gorder)))
            ax.set_xticklabels(["%s | %s | %s" % (accs[g], sp[g], loc[g]) for g in gorder],
                               rotation=90, fontsize=6)
            ax.set_title("Island-family presence/absence (clustered)")
            save(fig, outdir, "cmp_family_presence_absence_heatmap")
    except Exception as ex:
        sys.stderr.write("  (family sharing/heatmap skipped: %s)\n" % ex)

    # ----- diversity: richness per genome + rarefaction by group -----
    try:
        rich = P.sum(axis=1)
        dr = pd.DataFrame({"accession": accs, "species": sp, "location": loc, "family_richness": rich})
        for factor in ("species", "location"):
            fig, ax = plt.subplots(figsize=(4.6, 3.3))
            grouped_box(ax, dr, "family_richness", factor, title="island-family richness by %s" % factor,
                        ylab="distinct families / genome")
            save(fig, outdir, "cmp_richness_by_%s" % factor)
        # rarefaction (family accumulation vs genomes sampled) per species
        rng = np.random.default_rng(0)
        fig, ax = plt.subplots(figsize=(5, 3.6))
        for si, s in enumerate(sorted(set(sp))):
            idx = np.where(sp == s)[0]
            if len(idx) < 2:
                continue
            xs = range(1, len(idx) + 1); ys = []
            for k in xs:
                accum = [(P[rng.choice(idx, k, replace=False)].sum(axis=0) > 0).sum() for _ in range(50)]
                ys.append(np.mean(accum))
            ax.plot(list(xs), ys, marker="o", ms=3, color=CYCLE[si % len(CYCLE)], label=s)
        ax.set_xlabel("genomes sampled"); ax.set_ylabel("distinct island families")
        ax.set_title("Island-family accumulation (rarefaction) by species"); ax.legend()
        save(fig, outdir, "cmp_rarefaction_by_species")
    except Exception as ex:
        sys.stderr.write("  (diversity skipped: %s)\n" % ex)
    return {"accs": accs, "sp": sp, "loc": loc, "P": P}


def block_occupancy(results_dir, meta, outdir):
    pa = read_tsv(os.path.join(results_dir, "island_presence_absence.tsv"))
    if pa is None:
        return
    d = pa.merge(meta, on="accession", how="left") if "accession" in pa.columns else pa
    if "n_island_absent" not in d.columns:
        return
    d["n_island_absent"] = pd.to_numeric(d["n_island_absent"], errors="coerce")
    for factor in ("species", "location"):
        if factor not in d.columns or d[factor].isna().all():
            continue
        fig, ax = plt.subplots(figsize=(4.6, 3.3))
        grouped_box(ax, d.dropna(subset=["n_island_absent"]), "n_island_absent", factor,
                    title="island-free reference genomes by %s" % factor, ylab="# references lacking the island")
        save(fig, outdir, "cmp_occupancy_by_%s" % factor)


def block_hgt(within_ani, gdist, meta, outdir):
    if within_ani is None or gdist is None:
        return
    if not {"accession_a", "accession_b", "ANI"}.issubset(within_ani.columns):
        return
    gd = gdist.set_index(gdist.columns[0])
    md = meta.set_index("accession")
    xs, ys, same = [], [], []
    for _, r in within_ani.iterrows():
        a, b = r["accession_a"], r["accession_b"]
        if a in gd.index and b in gd.columns and a != b:
            try:
                d = float(gd.loc[a, b]); ani = float(r["ANI"])
            except Exception:
                continue
            xs.append(d); ys.append(ani)
            sa = md.loc[a, "species"] if a in md.index and "species" in md.columns else None
            sb = md.loc[b, "species"] if b in md.index and "species" in md.columns else None
            same.append(sa == sb and sa is not None)
    if len(xs) < 3:
        return
    xs = np.array(xs); ys = np.array(ys); same = np.array(same)
    fig, ax = plt.subplots(figsize=(4.8, 3.6))
    ax.scatter(xs[same], ys[same], s=14, color=C["blue"], alpha=0.6, label="same species")
    ax.scatter(xs[~same], ys[~same], s=16, color=C["red"], alpha=0.7, marker="^", label="cross species")
    ax.set_xlabel("genome Mash distance"); ax.set_ylabel("island ANI (%)")
    ttl = "Island conservation vs host divergence (HGT signal)"
    if ss is not None and len(xs) >= 5:
        rho = ss.spearmanr(xs, ys)
        ttl += "\nSpearman rho=%.2f p=%.3g" % (rho.correlation, rho.pvalue)
    ax.set_title(ttl); ax.legend()
    save(fig, outdir, "cmp_island_ani_vs_genome_distance")


def block_overview(summary, meta, outdir):
    if summary is None:
        return
    s = summary.merge(meta, on="accession", how="inner")
    if not {"species", "location"}.issubset(s.columns) or s.empty:
        return
    ct = pd.crosstab(s["species"], s["location"])
    write_stats(outdir, "group_sizes", ct.reset_index())
    fig, ax = plt.subplots(figsize=(1.2 * ct.shape[1] + 2, 0.5 * ct.shape[0] + 2))
    im = ax.imshow(ct.values, cmap="Blues", aspect="auto")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index)
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            ax.text(j, i, int(ct.values[i, j]), ha="center", va="center")
    ax.set_title("Sampling design — genomes per species x location")
    save(fig, outdir, "cmp_00_design")


def block_load_raincloud(summary, meta, outdir):
    """Island load by group as violin + box + every genome as a point, with a Kruskal–Wallis p.
    Shows the full per-genome distribution and n behind each group, not a bar/box of central
    tendency — the defensible way to compare burden across species / locations."""
    if px is None or summary is None:
        return
    df = summary.copy()
    if "status" in df.columns:
        df = df[df["status"] == "completed"]
    keep = ["accession"] + [c for c in ("species", "location") if c in meta.columns]
    df = df.merge(meta[keep].drop_duplicates("accession"), on="accession", how="inner")
    for factor in ("species", "location"):
        if factor not in df.columns:
            continue
        order = [g for g in sorted(df[factor].dropna().astype(str).unique()) if g != ""]
        groups = [numc(df[df[factor].astype(str) == g], "islands_per_Mb").dropna().values for g in order]
        if len(order) < 2 or sum(len(x) for x in groups) < 3:
            continue
        p = None
        try:
            from scipy import stats as _ss
            nz = [v for v in groups if len(v)]
            if len(nz) >= 2:
                p = float(_ss.kruskal(*nz).pvalue)
        except Exception:
            p = None
        fig, ax = plt.subplots(figsize=(max(5, 1.15 * len(order) + 2), 3.9))
        px.violin_points(ax, groups, labels=order,
                         colors=[px.CYCLE[i % len(px.CYCLE)] for i in range(len(order))])
        ax.set_ylabel("islands per Mb")
        ax.set_title("Island load by %s%s" % (factor, ("  (Kruskal–Wallis p=%.3g)" % p) if p is not None else ""))
        plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
        save(fig, outdir, "cmp_load_raincloud_by_%s" % factor)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--family-matrix", default="")
    ap.add_argument("--within-family-ani", default="")
    ap.add_argument("--genome-distances", default="")
    ap.add_argument("--curated-cargo", default="")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--svg-paths", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    set_style(args.svg_paths)

    meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
    if "accession" not in meta.columns:
        meta = meta.rename(columns={meta.columns[0]: "accession"})
    for req in ("species", "location"):
        if req not in meta.columns:
            sys.exit("metadata must contain a '%s' column (and 'accession'); got %s"
                     % (req, list(meta.columns)))

    R = args.results
    calls = read_tsv(os.path.join(R, "island_calls.tsv"))
    summary = read_tsv(os.path.join(R, "island_summary_per_genome.tsv"))
    genes = read_tsv(os.path.join(R, "island_genes.tsv"))
    fam = read_tsv(args.family_matrix) if args.family_matrix else None
    gdist = read_tsv(args.genome_distances) if args.genome_distances else None
    wani = read_tsv(args.within_family_ani) if args.within_family_ani else None
    curated = read_tsv(args.curated_cargo) if args.curated_cargo else None

    print("Comparative analysis -> %s (perm=%d)" % (args.outdir, args.perm))
    blocks = [
        ("design overview", lambda: block_overview(summary, meta, args.outdir)),
        ("island burden", lambda: block_load(calls, summary, meta, args.outdir, args.perm)),
        ("island burden (raincloud)", lambda: block_load_raincloud(summary, meta, args.outdir)),
        ("type composition", lambda: block_categorical(calls, meta, args.outdir, "type_class", "type", "island type")),
        ("source composition", lambda: block_categorical(calls, meta, args.outdir, "source_class", "source", "caller agreement")),
        ("MGE class composition", lambda: block_categorical(calls, meta, args.outdir, "mge_class", "mge_class", "island MGE class")),
        ("integration sites", lambda: block_site_heatmap(calls, meta, args.outdir)),
        ("cargo categories", lambda: block_cargo(genes, meta, args.outdir, curated)),
        ("amelioration", lambda: block_amelioration(calls, meta, args.outdir)),
        ("family content (PCoA/PERMANOVA/Mantel/sharing/diversity)",
         lambda: block_family(fam, meta, gdist, args.outdir, args.perm)),
        ("locus occupancy", lambda: block_occupancy(R, meta, args.outdir)),
        ("HGT (island ANI vs genome distance)", lambda: block_hgt(wani, gdist, meta, args.outdir)),
    ]
    for label, fn in blocks:
        try:
            fn()
        except Exception as ex:
            sys.stderr.write("  block '%s' skipped: %s\n" % (label, ex))
    print("done. figures + stats/ in %s" % args.outdir)


if __name__ == "__main__":
    main()
