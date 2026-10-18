#!/usr/bin/env python3
"""
plot_islands.py
===============

Publication-ready figures from the collect_islands.py output tables. Two groups:

  Diagnostic        : pipeline QC, island length, score/support, crossover, source.
  Biological /       : island type composition, integration-site / tRNA hotspots,
  ecological /         island load (islands per Mb, % of genome in islands),
  evolutionary         cargo functional categories, replicon island load
                       (chromosome vs plasmid), island size by type, and (optional)
                       island load by host taxon.

Every figure is written as BOTH:
  * <name>.png  (300 dpi, raster preview), and
  * <name>.svg  with text kept as EDITABLE TEXT objects (svg.fonttype='none'),
    in a standard sans-serif font, so it opens cleanly in Adobe Illustrator /
    Inkscape and the labels stay editable.

Inputs (from collect_islands.py, in --results):
  island_calls.tsv (required), island_summary_per_genome.tsv, island_genes.tsv,
  replicon_summary.tsv. Each plot is skipped (with a note) if its inputs are absent.

Usage:
  python3 plot_islands.py --results OUTDIR/results --outdir OUTDIR/plots
                          [--taxonomy accession_to_taxon.tsv] [--svg-paths]
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figures)
except Exception:              # never let a helper import break the core plots
    px = None

# muted, color-blind-friendly palette
C = {"blue": "#4477AA", "cyan": "#66CCEE", "green": "#228833", "yellow": "#CCBB44",
     "red": "#EE6677", "purple": "#AA3377", "grey": "#BBBBBB", "dark": "#333333"}
TYPE_COLORS = {"phage": C["red"], "phage_ICE": C["purple"], "ICE": C["blue"],
               "other": C["grey"], "Reject": "#DDDDDD"}
SOURCE_COLORS = {"both": C["green"], "Islander": C["blue"], "TIGER": C["yellow"]}


def set_style(svg_paths=False):
    matplotlib.rcParams.update({
        "svg.fonttype": "path" if svg_paths else "none",  # 'none' = editable text
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": C["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    })


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  wrote %s.{png,svg}" % name)


def num(df, col):
    return pd.to_numeric(df[col], errors="coerce") if col in df.columns else pd.Series(dtype=float)


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str) if os.path.isfile(path) else None


# --------------------------------------------------------------------- plots
def fig_qc(summary, outdir):
    if summary is None:
        return
    status = summary.get("status", pd.Series(dtype=str))
    completed = int((status == "completed").sum())
    missing = int((status == "MISSING_islesFinal").sum())
    n_isl = int(num(summary, "n_islands").fillna(0).sum())
    n_rej = int(num(summary, "n_rejected").fillna(0).sum())
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 3.2))
    ax[0].bar(["completed", "no islesFinal"], [completed, missing],
              color=[C["green"], C["red"]])
    ax[0].set_ylabel("genomes"); ax[0].set_title("Pipeline completion")
    ax[1].bar(["kept (QC-pass)", "rejected"], [n_isl, n_rej],
              color=[C["blue"], C["grey"]])
    ax[1].set_ylabel("islands"); ax[1].set_title("Island QC")
    for a in ax:
        for p in a.patches:
            a.annotate("%d" % p.get_height(), (p.get_x() + p.get_width() / 2, p.get_height()),
                       ha="center", va="bottom", fontsize=8)
    fig.suptitle("Diagnostic — pipeline & island QC", fontweight="bold")
    save(fig, outdir, "diag_01_pipeline_qc")


def fig_length(calls, outdir):
    L = num(calls, "length_bp").dropna()
    if L.empty:
        return
    L = L[L > 0]
    fig, ax = plt.subplots(figsize=(5, 3.4))
    bins = np.logspace(np.log10(max(1, L.min())), np.log10(L.max()), 40)
    ax.hist(L, bins=bins, color=C["blue"], edgecolor="white", linewidth=0.3)
    ax.set_xscale("log")
    ax.set_xlabel("island length (bp)"); ax.set_ylabel("islands")
    ax.set_title("Diagnostic — island length distribution\n(median %s bp, n=%d)"
                 % (f"{int(L.median()):,}", len(L)))
    ax.axvline(L.median(), color=C["red"], ls="--", lw=1)
    save(fig, outdir, "diag_02_island_length")


def fig_conf(calls, outdir):
    s = num(calls, "score").dropna()
    sup = num(calls, "pct_support").dropna()
    if s.empty and sup.empty:
        return
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 3.2))
    if not s.empty:
        ax[0].hist(s, bins=30, color=C["blue"], edgecolor="white", linewidth=0.3)
    ax[0].set_xlabel("island score (col 6)"); ax[0].set_ylabel("islands")
    ax[0].set_title("Island score")
    if not sup.empty:
        ax[1].hist(sup, bins=30, color=C["cyan"], edgecolor="white", linewidth=0.3)
    ax[1].set_xlabel("% support (col 8)"); ax[1].set_ylabel("islands")
    ax[1].set_title("Support")
    fig.suptitle("Diagnostic — confidence metrics", fontweight="bold")
    save(fig, outdir, "diag_03_confidence")


def fig_crossover(calls, outdir):
    x = num(calls, "crossover").dropna()
    x = x[x >= 0]
    if x.empty:
        return
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(x, bins=40, color=C["purple"], edgecolor="white", linewidth=0.3)
    ax.axvline(300, color=C["red"], ls="--", lw=1, label="reject >=300 bp")
    ax.set_xlabel("crossover / att direct-repeat (bp)"); ax.set_ylabel("islands")
    ax.set_title("Diagnostic — attachment-site crossover length"); ax.legend()
    save(fig, outdir, "diag_04_crossover")


def fig_source(calls, outdir):
    if "source_class" not in calls.columns:
        return
    vc = calls["source_class"].value_counts()
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    cols = [SOURCE_COLORS.get(k, C["grey"]) for k in vc.index]
    ax.bar(vc.index, vc.values, color=cols)
    for i, v in enumerate(vc.values):
        ax.annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Diagnostic — caller agreement (source)")
    save(fig, outdir, "diag_05_source")


def fig_type(calls, outdir):
    if "type_class" not in calls.columns:
        return
    vc = calls["type_class"].value_counts()
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    cols = [TYPE_COLORS.get(k, C["grey"]) for k in vc.index]
    ax.bar(vc.index, vc.values, color=cols)
    for i, v in enumerate(vc.values):
        ax.annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Island type composition")
    plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    save(fig, outdir, "bio_01_island_type")


def fig_site(calls, outdir):
    if "site_class" not in calls.columns:
        return
    fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.4))
    vc = calls["site_class"].value_counts()
    ax[0].bar(vc.index, vc.values, color=[C["green"], C["yellow"], C["grey"]][:len(vc)])
    for i, v in enumerate(vc.values):
        ax[0].annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax[0].set_ylabel("islands"); ax[0].set_title("Integration-site class")
    plt.setp(ax[0].get_xticklabels(), rotation=15, ha="right")
    # tRNA hotspots: top 'site' tokens among tRNA-anchored islands
    trna = calls[calls["site_class"] == "tRNA/tmRNA"] if "site_class" in calls.columns else calls.iloc[0:0]
    if "site" in trna.columns and not trna.empty:
        top = trna["site"].value_counts().head(12)
        ax[1].barh(top.index[::-1], top.values[::-1], color=C["blue"])
        ax[1].set_xlabel("islands"); ax[1].set_title("tRNA/tmRNA integration hotspots")
    else:
        ax[1].axis("off")
    fig.suptitle("Ecological — where islands integrate", fontweight="bold")
    save(fig, outdir, "bio_02_integration_sites")


def fig_load(summary, outdir):
    if summary is None:
        return
    comp = summary[summary.get("status", "") == "completed"] if "status" in summary.columns else summary
    n = num(comp, "n_islands").dropna()
    permb = num(comp, "islands_per_Mb").dropna()
    if n.empty and permb.empty:
        return
    fig, ax = plt.subplots(1, 2, figsize=(7, 3.3))
    if not n.empty:
        ax[0].hist(n, bins=range(0, int(n.max()) + 2), color=C["blue"],
                   edgecolor="white", linewidth=0.3, align="left")
    ax[0].set_xlabel("islands per genome"); ax[0].set_ylabel("genomes")
    ax[0].set_title("Island count per genome")
    if not permb.empty:
        ax[1].hist(permb, bins=30, color=C["green"], edgecolor="white", linewidth=0.3)
        ax[1].axvline(permb.median(), color=C["red"], ls="--", lw=1)
    ax[1].set_xlabel("islands per Mb"); ax[1].set_ylabel("genomes")
    ax[1].set_title("Island density")
    fig.suptitle("Ecological — island load across genomes", fontweight="bold")
    save(fig, outdir, "bio_03_island_load")


def fig_pct_genome(summary, outdir):
    if summary is None:
        return
    p = num(summary, "pct_genome_in_islands").dropna()
    if p.empty:
        return
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(p, bins=30, color=C["yellow"], edgecolor="white", linewidth=0.3)
    ax.axvline(p.median(), color=C["red"], ls="--", lw=1, label="median %.2f%%" % p.median())
    ax.set_xlabel("% of genome in islands"); ax.set_ylabel("genomes")
    ax.set_title("Evolutionary — genome fraction that is islands"); ax.legend()
    save(fig, outdir, "bio_04_pct_genome_in_islands")


def fig_cargo(calls, genes, outdir):
    counts = None
    if genes is not None and "category" in genes.columns:
        counts = genes["category"].value_counts()
        counts = counts[~counts.index.isin(["hypothetical", "other"])]
        title = "Biological — island cargo gene categories"
    elif calls is not None and "functional_tags" in calls.columns:
        from collections import Counter
        cc = Counter()
        for t in calls["functional_tags"].dropna():
            for tag in str(t).split(";"):
                if tag:
                    cc[tag] += 1
        counts = pd.Series(cc).sort_values(ascending=False)
        title = "Biological — island functional tags (islands with >=1 gene)"
    if counts is None or counts.empty:
        return
    counts = counts.head(14)
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    ax.barh(counts.index[::-1], counts.values[::-1], color=C["purple"])
    ax.set_xlabel("count"); ax.set_title(title)
    save(fig, outdir, "bio_05_cargo_categories")


def fig_replicon(replicons, outdir):
    if replicons is None:
        return
    length = num(replicons, "replicon_length_bp")
    pct = num(replicons, "pct_replicon_in_islands")
    nis = num(replicons, "n_islands")
    if length.dropna().empty:
        return
    rtype = replicons.get("replicon_type", pd.Series(["NA"] * len(replicons)))
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    have_types = set(rtype.dropna().unique()) & {"Chr", "Plm", "Int", "Vir", "Scf"}
    if {"Chr", "Plm"} & have_types:
        for t, col in (("Chr", C["blue"]), ("Plm", C["red"]), ("Int", C["yellow"])):
            m = rtype == t
            if m.any():
                ax.scatter(length[m] / 1e6, pct[m], s=14, alpha=0.6, color=col, label=t)
        ax.legend(title="replicon")
    else:
        ax.scatter(length / 1e6, pct, s=14, alpha=0.6, color=C["blue"])
    ax.set_xlabel("replicon length (Mb)"); ax.set_ylabel("% of replicon in islands")
    ax.set_title("Ecological — island load vs replicon size")
    save(fig, outdir, "bio_06_replicon_load")


def fig_size_by_type(calls, outdir):
    if "type_class" not in calls.columns:
        return
    df = calls.copy()
    df["L"] = num(df, "length_bp")
    df = df.dropna(subset=["L"])
    order = [t for t in ["phage", "phage_ICE", "ICE", "other"] if t in set(df["type_class"])]
    data = [df.loc[df["type_class"] == t, "L"].values for t in order]
    if not data or all(len(d) == 0 for d in data):
        return
    fig, ax = plt.subplots(figsize=(5, 3.4))
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order)
    for patch, t in zip(bp["boxes"], order):
        patch.set_facecolor(TYPE_COLORS.get(t, C["grey"])); patch.set_alpha(0.7)
    for med in bp["medians"]:
        med.set_color(C["dark"])
    ax.set_yscale("log"); ax.set_ylabel("island length (bp)")
    ax.set_title("Evolutionary — island size by type")
    save(fig, outdir, "bio_07_size_by_type")


def fig_taxonomy(summary, taxonomy_path, outdir):
    if summary is None or not taxonomy_path or not os.path.isfile(taxonomy_path):
        return
    tax = pd.read_csv(taxonomy_path, sep="\t", dtype=str, header=None, names=["accession", "taxon"])
    comp = summary[summary.get("status", "") == "completed"] if "status" in summary.columns else summary
    df = comp.merge(tax, on="accession", how="inner")
    df["perMb"] = num(df, "islands_per_Mb")
    df = df.dropna(subset=["perMb"])
    if df.empty:
        return
    grp = df.groupby("taxon")["perMb"]
    order = grp.median().sort_values(ascending=False).index[:15]
    data = [df.loc[df["taxon"] == t, "perMb"].values for t in order]
    fig, ax = plt.subplots(figsize=(max(5, 0.5 * len(order) + 2), 3.8))
    bp = ax.boxplot(data, patch_artist=True, showfliers=False)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(list(order))
    for patch in bp["boxes"]:
        patch.set_facecolor(C["green"]); patch.set_alpha(0.6)
    ax.set_ylabel("islands per Mb"); ax.set_title("Ecological — island load by host taxon")
    plt.setp(ax.get_xticklabels(), rotation=40, ha="right")
    save(fig, outdir, "bio_08_load_by_taxon")


# ------------------------------------------------------------------ additive integrated figures
# These KEEP every existing figure and add distribution / relationship / effect-size views
# that are harder to mislead with than bar-of-means. All are guarded and no-op without plot_extras.
def _completed(summary):
    if summary is None:
        return None
    return summary[summary["status"] == "completed"] if "status" in summary.columns else summary


def fig_size_ecdf(calls, outdir):
    """Full island-size distribution as an ECDF, overall and split by type, with a KS test —
    shows the entire size spectrum and whether phage-like islands differ in size, not just a mean."""
    if calls is None or px is None or "length_bp" not in calls.columns:
        return
    L = num(calls, "length_bp")
    tc = calls["type_class"] if "type_class" in calls.columns else pd.Series(["all"] * len(calls))
    series, labels, colors = [L.dropna().values], ["all islands"], [C["dark"]]
    cats = [c for c in ("phage", "other", "ICE", "phage_ICE") if (tc == c).any()]
    for i, c in enumerate(cats):
        series.append(L[tc == c].dropna().values)
        labels.append(c)
        colors.append(TYPE_COLORS.get(c, px.CYCLE[i % len(px.CYCLE)]))
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    px.ecdf(ax, series, labels=labels, colors=colors)
    ax.set_xlabel("island length (bp)")
    ax.set_title("Island size distribution (ECDF)")
    if (tc == "phage").any() and (tc == "other").any():
        p = px.ks_pvalue(L[tc == "phage"].dropna().values, L[tc == "other"].dropna().values)
        if p is not None:
            ax.text(0.97, 0.05, "phage vs other  KS p=%.2g" % p, transform=ax.transAxes,
                    ha="right", va="bottom", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.85))
    save(fig, outdir, "bio_09_size_ecdf")


def fig_load_vs_size(summary, outdir):
    """Island count vs genome size AND size-normalised load vs genome size. The paired panels
    make the detection/biology confound explicit: if per-Mb load is flat, the raw trend is size."""
    comp = _completed(summary)
    if comp is None or px is None:
        return
    gMb = num(comp, "genome_length_bp") / 1e6
    if gMb.notna().sum() < 3:
        return
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
    px.scatter_fit(ax[0], gMb.values, num(comp, "n_islands").values)
    ax[0].set_xlabel("genome size (Mb)"); ax[0].set_ylabel("islands per genome")
    ax[0].set_title("Island count vs genome size")
    px.scatter_fit(ax[1], gMb.values, num(comp, "islands_per_Mb").values)
    ax[1].set_xlabel("genome size (Mb)"); ax[1].set_ylabel("islands per Mb")
    ax[1].set_title("Size-normalised load vs genome size")
    fig.suptitle("Is island load a genome-size / detection effect?", fontweight="bold")
    save(fig, outdir, "bio_10_load_vs_genome_size")


def fig_amelioration(calls, outdir):
    """Foreignness vs GC deviation per island, coloured by type, sized by length — a single
    integrated view of how host-like (ameliorated) each element is, a proxy for residence time."""
    if calls is None or px is None or not {"delta_GC", "foreign"} <= set(calls.columns):
        return
    dg = num(calls, "delta_GC"); fo = num(calls, "foreign"); L = num(calls, "length_bp")
    tc = calls["type_class"] if "type_class" in calls.columns else pd.Series(["island"] * len(calls))
    m = dg.notna() & fo.notna()
    if m.sum() < 3:
        return
    rankpct = L.rank(pct=True).fillna(0.5)
    fig, ax = plt.subplots(figsize=(5.8, 4.3))
    cats = [c for c in ("phage", "other", "ICE", "phage_ICE") if ((tc == c) & m).any()] or ["island"]
    for c in cats:
        sel = (m & (tc == c)) if c != "island" else m
        ax.scatter(dg[sel], fo[sel], s=20 + 80 * rankpct[sel], color=TYPE_COLORS.get(c, C["blue"]),
                   alpha=0.6, edgecolor="none", label="%s (n=%d)" % (c, int(sel.sum())))
    ax.axvline(0, color="#999999", ls="--", lw=0.8)
    ax.axhline(float(fo[m].median()), color="#999999", ls=":", lw=0.8)
    ax.set_xlabel("ΔGC (island − host;  ≈0 = host-like / ameliorated)")
    ax.set_ylabel("foreignness score (higher = less host-like)")
    ax.set_title("Amelioration: foreignness vs GC deviation\n(point size ∝ island length)")
    ax.legend(frameon=False, fontsize=7)
    save(fig, outdir, "bio_11_amelioration")


def fig_coding_density(calls, outdir):
    """CDS-per-kb and unknown-gene fraction vs island length, each with an OLS fit + CI — asks
    whether bigger islands are gene-sparse / dark-matter-rich, the signature of structural cargo."""
    if calls is None or px is None or "length_bp" not in calls.columns:
        return
    L = num(calls, "length_bp")
    ncds = num(calls, "n_cds") if "n_cds" in calls.columns else num(calls, "n_genes")
    dens = ncds / (L / 1000.0)
    m = L.notna() & dens.notna() & (L > 0)
    if m.sum() < 3:
        return
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
    px.scatter_fit(ax[0], L[m].values, dens[m].values)
    ax[0].set_xscale("log"); ax[0].set_xlabel("island length (bp, log)")
    ax[0].set_ylabel("CDS per kb"); ax[0].set_title("Coding density vs island size")
    ng = num(calls, "n_genes"); nhyp = num(calls, "n_hypothetical")
    hf = (nhyp / ng).where(ng > 0)
    m2 = L.notna() & hf.notna() & (L > 0)
    if m2.sum() >= 3:
        px.scatter_fit(ax[1], L[m2].values, hf[m2].values)
    ax[1].set_xscale("log"); ax[1].set_xlabel("island length (bp, log)")
    ax[1].set_ylabel("fraction hypothetical genes"); ax[1].set_ylim(0, 1.02)
    ax[1].set_title("Unknown-gene fraction vs size")
    fig.suptitle("Island gene content vs size", fontweight="bold")
    save(fig, outdir, "bio_12_coding_density")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="dir with collect_islands.py outputs")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--taxonomy", default="", help="optional accession<TAB>taxon TSV (no header)")
    ap.add_argument("--svg-paths", action="store_true",
                    help="render SVG text as vector paths instead of editable text "
                         "(use only if the editing machine lacks the font)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    set_style(svg_paths=args.svg_paths)

    calls = read_tsv(os.path.join(args.results, "island_calls.tsv"))
    summary = read_tsv(os.path.join(args.results, "island_summary_per_genome.tsv"))
    genes = read_tsv(os.path.join(args.results, "island_genes.tsv"))
    replicons = read_tsv(os.path.join(args.results, "replicon_summary.tsv"))
    if calls is None:
        sys.exit("island_calls.tsv not found in %s — run collect_islands.py first" % args.results)

    jobs = [
        ("pipeline QC", lambda: fig_qc(summary, args.outdir)),
        ("island length", lambda: fig_length(calls, args.outdir)),
        ("confidence", lambda: fig_conf(calls, args.outdir)),
        ("crossover", lambda: fig_crossover(calls, args.outdir)),
        ("source", lambda: fig_source(calls, args.outdir)),
        ("island type", lambda: fig_type(calls, args.outdir)),
        ("integration sites", lambda: fig_site(calls, args.outdir)),
        ("island load", lambda: fig_load(summary, args.outdir)),
        ("% genome in islands", lambda: fig_pct_genome(summary, args.outdir)),
        ("cargo categories", lambda: fig_cargo(calls, genes, args.outdir)),
        ("replicon load", lambda: fig_replicon(replicons, args.outdir)),
        ("size by type", lambda: fig_size_by_type(calls, args.outdir)),
        ("load by taxon", lambda: fig_taxonomy(summary, args.taxonomy, args.outdir)),
        ("size ECDF (integrated)", lambda: fig_size_ecdf(calls, args.outdir)),
        ("load vs genome size (integrated)", lambda: fig_load_vs_size(summary, args.outdir)),
        ("amelioration (integrated)", lambda: fig_amelioration(calls, args.outdir)),
        ("coding density (integrated)", lambda: fig_coding_density(calls, args.outdir)),
    ]
    print("Writing figures to %s (PNG + editable-text SVG)" % args.outdir)
    made = 0
    for label, fn in jobs:
        try:
            fn()
            made += 1
        except Exception as ex:  # one bad plot must not kill the rest
            sys.stderr.write("  skipped '%s': %s\n" % (label, ex))
    print("done (%d plot groups attempted)." % made)


if __name__ == "__main__":
    main()
