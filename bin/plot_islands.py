#!/usr/bin/env python3
"""
plot_islands.py
===============

Publication figures from the collect_islands.py tables. Two groups:

  Diagnostic : genome status, island QC, island length, score and raw TIGER support, crossover, source.
  Biological : island type composition, integration sites, island load (zero-island genomes included),
               genome fraction in islands, cargo categories, replicon load, size by type, load by taxon,
               size ECDF, island count vs genome size (count model), GC deviation vs Pfam
               foreign-enrichment, gene content vs size.

Every figure is written as <name>.png (300 dpi) and <name>.svg with editable text (svg.fonttype='none').

Inputs (in --results): island_calls.tsv (required), island_summary_per_genome.tsv (the genome table;
--genome-table overrides), island_genes.tsv, replicon_summary.tsv. Optional: --taxonomy (accession, taxon;
header optional), --families (island families, e.g. results/families/island_families.tsv), --domain A|B|M|G
(labels only; the figures are domain-neutral).

Statistics on figures follow contract section 5: per-genome quantities use the analysed universe (genome
status ok or no_islands, zeros included); island counts against genome size are a Poisson/NB count model with
a log(genome length) offset (mi_common.stats.count_glm), never a regression of islands-per-Mb on genome size
(a ratio against its own denominator, CC-28); the phage-vs-other size test is run on one value per island
family (--families), and is not shown when only non-independent island-level values exist (CC-29).

Every figure is attempted; skipped figures (inputs absent) and failed figures (exceptions) are listed at the
end with their reasons, and a figure's files from a previous run are removed before it is drawn, so a skipped
or failed figure leaves nothing that looks current. Exit code 1 if any figure failed (--allow-figure-errors:
0), and with --strict also if any was skipped (CC-31).

Usage:
  python3 plot_islands.py --results OUTDIR/results --outdir OUTDIR/plots
                          [--genome-table FILE] [--domain A] [--taxonomy FILE [--allow-missing-metadata]]
                          [--families FILE] [--svg-paths]
"""

import argparse
import os
import sys
import tempfile
import traceback

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys, stats  # noqa: E402
from mi_common import status as mstatus  # noqa: E402
import collect_islands as ci  # noqa: E402  (category labels, safe_island_id)
import plot_extras as px  # noqa: E402

# muted, color-blind-friendly palette
C = {"blue": "#4477AA", "cyan": "#66CCEE", "green": "#228833", "yellow": "#CCBB44",
     "red": "#EE6677", "purple": "#AA3377", "grey": "#BBBBBB", "dark": "#333333"}
TYPE_COLORS = {"phage": C["red"], "phage_ICE": C["purple"], "ICE": C["blue"],
               "other": C["grey"], "Reject": "#DDDDDD"}
SOURCE_COLORS = {"both": C["green"], "Islander": C["blue"], "TIGER": C["yellow"]}
SITE_COLORS = {"tRNA/tmRNA": C["green"], "protein/other": C["yellow"], "mixed": C["purple"], "NA": C["grey"]}
STATUS_COLORS = {"ok": C["green"], "no_islands": C["cyan"], "failed": C["red"], "not_run": C["grey"]}
REPLICON_COLORS = {"Chr": C["blue"], "Plm": C["red"], "Int": C["yellow"], "Vir": C["purple"], "Scf": C["grey"]}


class Skip(Exception):
    """A figure cannot be drawn from the available inputs (reported, not an error)."""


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
    return name


def num(df, col):
    return pd.to_numeric(df[col], errors="coerce") if (df is not None and col in df.columns) else pd.Series(dtype=float)


def read_tsv(path):
    return mio.read_tsv(path) if path and os.path.isfile(path) else None


LEGACY_STATUS = {"completed": None, "MISSING_islesFinal": "not_run"}


def load_genomes(path):
    """Genome table -> (all genomes, analysed universe). Tables from the baseline collect_islands.py
    ('completed' / 'MISSING_islesFinal') are mapped with a warning: their zero-island genomes are recorded as
    MISSING_islesFinal and cannot be told apart from unfinished ones, so they are missing from load figures."""
    if not path or not os.path.isfile(path):
        return None, None
    try:
        gt = mio.load_genome_table(path)
    except ValueError as e:
        raw = mio.read_tsv(path)
        if "status" not in raw.columns or not set(raw["status"]) <= set(LEGACY_STATUS) | set(mio.GENOME_STATUSES):
            raise
        mstatus.warn("%s is a baseline genome table (%s); re-run collect_islands.py: genomes without islands are "
                     "recorded there as MISSING_islesFinal and are excluded from the load figures" % (path, e))
        n = pd.to_numeric(raw["n_islands"], errors="coerce").fillna(0)
        raw["status"] = [("ok" if k > 0 else "no_islands") if s == "completed" else LEGACY_STATUS.get(s, s)
                         for s, k in zip(raw["status"], n)]
        tmp = os.path.join(tempfile.mkdtemp(prefix="plot_islands_"), "genomes.tsv")
        mio.write_tsv_atomic(raw, tmp)
        gt = mio.load_genome_table(tmp)
    uni = mio.analysed_genomes(gt)
    print("genome table: %d genomes, %d analysed (status ok/no_islands; %d with zero islands), %d excluded by status"
          % (len(gt), len(uni), int((uni["n_islands"] == 0).sum()), len(gt) - len(uni)))
    return gt, uni


def domain_label(domain):
    return " — %s" % mstatus.domain_name(domain) if domain else ""


def _note(ax, txt, loc=(0.97, 0.05), ha="right", va="bottom"):
    ax.text(loc[0], loc[1], txt, transform=ax.transAxes, ha=ha, va=va, fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9))


# --------------------------------------------------------------------- diagnostic figures
def fig_qc(genomes, calls, outdir, dl=""):
    if genomes is None:
        raise Skip("no genome table")
    order = [s for s in mio.GENOME_STATUSES]
    counts = [int((genomes["status"] == s).sum()) for s in order]
    n_rej = int(num(genomes, "n_rejected").fillna(0).sum())
    n_isl = int(num(genomes, "n_islands").fillna(0).sum())
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
    ax[0].bar(order, counts, color=[STATUS_COLORS[s] for s in order])
    ax[0].set_ylabel("genomes"); ax[0].set_title("Genome status (n=%d listed)" % len(genomes))
    ax[1].bar(["kept (QC-pass)", "rejected"], [n_isl, n_rej], color=[C["blue"], C["grey"]])
    ax[1].set_ylabel("islands"); ax[1].set_title("Island QC")
    for a in ax:
        for p in a.patches:
            a.annotate("%d" % p.get_height(), (p.get_x() + p.get_width() / 2, p.get_height()),
                       ha="center", va="bottom", fontsize=8)
    plt.setp(ax[0].get_xticklabels(), rotation=15, ha="right")
    fig.suptitle("Diagnostic — pipeline & island QC" + dl, fontweight="bold")
    return save(fig, outdir, "diag_01_pipeline_qc")


def fig_length(calls, outdir, dl=""):
    L = num(calls, "length_bp").dropna()
    L = L[L > 0]
    if L.empty:
        raise Skip("no island lengths")
    fig, ax = plt.subplots(figsize=(5, 3.4))
    bins = np.logspace(np.log10(max(1, L.min())), np.log10(max(L.max(), L.min() + 1)), 40)
    ax.hist(L, bins=bins, color=C["blue"], edgecolor="white", linewidth=0.3)
    ax.set_xscale("log")
    ax.set_xlabel("island length (bp)"); ax.set_ylabel("islands")
    ax.set_title("Diagnostic — island length distribution%s\n(median %s bp, n=%d islands)"
                 % (dl, f"{int(L.median()):,}", len(L)))
    ax.axvline(L.median(), color=C["red"], ls="--", lw=1)
    return save(fig, outdir, "diag_02_island_length")


def fig_conf(calls, outdir, dl=""):
    """Island score and RAW TIGER support. Column 8 of islesFinal.gff (supp_pct_of_genome_max, formerly
    'pct_support') is support relative to the best island of the same genome, 100 by construction for every
    genome's best island, so it is not plotted as a support measure (CC-11)."""
    s = num(calls, "score").dropna()
    sup = num(calls, "supp").dropna()
    if s.empty and sup.empty:
        raise Skip("no score or supp column")
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 3.2))
    if not s.empty:
        ax[0].hist(s, bins=30, color=C["blue"], edgecolor="white", linewidth=0.3)
    ax[0].set_xlabel("island score (islesFinal column 6)"); ax[0].set_ylabel("islands")
    ax[0].set_title("Island score")
    if not sup.empty:
        ax[1].hist(sup, bins=30, color=C["cyan"], edgecolor="white", linewidth=0.3)
    ax[1].set_xlabel("TIGER support (raw supp)"); ax[1].set_ylabel("islands")
    ax[1].set_title("Support (raw, not normalised to the genome's best call)")
    fig.suptitle("Diagnostic — confidence metrics" + dl, fontweight="bold")
    return save(fig, outdir, "diag_03_confidence")


def fig_crossover(calls, outdir, dl=""):
    x = num(calls, "crossover").dropna()
    x = x[x >= 0]
    if x.empty:
        raise Skip("no crossover values")
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(x, bins=40, color=C["purple"], edgecolor="white", linewidth=0.3)
    ax.axvline(300, color=C["red"], ls="--", lw=1, label="reject >=300 bp")
    ax.set_xlabel("crossover / att direct-repeat (bp)"); ax.set_ylabel("islands")
    ax.set_title("Diagnostic — attachment-site crossover length" + dl); ax.legend()
    return save(fig, outdir, "diag_04_crossover")


def fig_source(calls, outdir, dl=""):
    if "source_class" not in calls.columns:
        raise Skip("no source_class column")
    vc = calls["source_class"].value_counts()
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    ax.bar(vc.index, vc.values, color=[SOURCE_COLORS.get(k, C["grey"]) for k in vc.index])
    for i, v in enumerate(vc.values):
        ax.annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Diagnostic — caller agreement (source)" + dl)
    return save(fig, outdir, "diag_05_source")


def fig_type(calls, outdir, dl=""):
    if "type_class" not in calls.columns:
        raise Skip("no type_class column")
    vc = calls["type_class"].value_counts()
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    ax.bar(vc.index, vc.values, color=[TYPE_COLORS.get(k, C["grey"]) for k in vc.index])
    for i, v in enumerate(vc.values):
        ax.annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Island type composition" + dl)
    plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    return save(fig, outdir, "bio_01_island_type")


def fig_site(calls, outdir, dl=""):
    if "site_class" not in calls.columns:
        raise Skip("no site_class column")
    fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.4))
    vc = calls["site_class"].value_counts()
    ax[0].bar(vc.index, vc.values, color=[SITE_COLORS.get(k, C["grey"]) for k in vc.index])  # by class name
    for i, v in enumerate(vc.values):
        ax[0].annotate("%d" % v, (i, v), ha="center", va="bottom", fontsize=8)
    ax[0].set_ylabel("islands"); ax[0].set_title("Integration-site class")
    plt.setp(ax[0].get_xticklabels(), rotation=15, ha="right")
    trna = calls[calls["site_class"] == "tRNA/tmRNA"]
    if "site" in trna.columns and not trna.empty:
        top = trna["site"].value_counts().head(12)
        ax[1].barh(top.index[::-1], top.values[::-1], color=C["blue"])
        ax[1].set_xlabel("islands"); ax[1].set_title("tRNA/tmRNA integration hotspots")
    else:
        ax[1].axis("off")
        ax[1].text(0.5, 0.5, "no tRNA/tmRNA-anchored islands", ha="center", va="center", fontsize=8, color="#666")
    fig.suptitle("Ecological — where islands integrate" + dl, fontweight="bold")
    return save(fig, outdir, "bio_02_integration_sites")


# --------------------------------------------------------------------- biological figures
def fig_load(uni, outdir, dl=""):
    """Islands per genome over the analysed universe (zero-island genomes included; L02/CC-28)."""
    if uni is None or uni.empty:
        raise Skip("no analysed genomes")
    n = uni["n_islands"].astype(int)
    permb = num(uni, "islands_per_Mb").dropna()
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
    ax[0].hist(n, bins=range(0, int(n.max()) + 2), color=C["blue"], edgecolor="white", linewidth=0.3, align="left")
    ax[0].set_xlabel("islands per genome"); ax[0].set_ylabel("genomes")
    ax[0].set_title("Islands per genome (n=%d, %d with 0)" % (len(n), int((n == 0).sum())))
    if not permb.empty:
        ax[1].hist(permb, bins=30, color=C["green"], edgecolor="white", linewidth=0.3)
        ax[1].axvline(permb.median(), color=C["red"], ls="--", lw=1)
    ax[1].set_xlabel("islands per Mb (descriptive)"); ax[1].set_ylabel("genomes")
    ax[1].set_title("Island density (descriptive only)")
    fig.suptitle("Ecological — island load across genomes" + dl, fontweight="bold", y=1.03)
    return save(fig, outdir, "bio_03_island_load")


def fig_pct_genome(uni, outdir, dl=""):
    if uni is None or uni.empty:
        raise Skip("no analysed genomes")
    p = num(uni, "pct_genome_in_islands").dropna()
    if p.empty:
        raise Skip("no pct_genome_in_islands values")
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(p, bins=30, color=C["yellow"], edgecolor="white", linewidth=0.3)
    ax.axvline(p.median(), color=C["red"], ls="--", lw=1, label="median %.2f%%" % p.median())
    ax.set_xlabel("% of genome in islands"); ax.set_ylabel("genomes")
    ax.set_title("Evolutionary — genome fraction that is islands%s\n(n=%d analysed genomes, zeros included)" % (dl, len(p)))
    ax.legend()
    return save(fig, outdir, "bio_04_pct_genome_in_islands")


def _cat_label(c):
    return ci.CATEGORY_LABELS.get(c, c)


def fig_cargo(calls, genes, outdir, dl=""):
    counts = None
    if genes is not None and "category" in genes.columns:
        counts = genes["category"].value_counts()
        counts = counts[~counts.index.isin(["hypothetical", "other", ""])]
        title = "Biological — island cargo gene categories"
    elif calls is not None and "functional_tags" in calls.columns:
        from collections import Counter
        cc = Counter(t for v in calls["functional_tags"] for t in str(v).split(";") if t)
        counts = pd.Series(cc, dtype=int).sort_values(ascending=False)
        title = "Biological — island functional tags (islands with >=1 gene)"
    if counts is None or counts.empty:
        raise Skip("no categorised cargo genes")
    counts = counts.head(14)
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.barh([_cat_label(c) for c in counts.index[::-1]], counts.values[::-1], color=C["purple"])
    ax.set_xlabel("genes"); ax.set_title(title + dl)
    return save(fig, outdir, "bio_05_cargo_categories")


def fig_replicon(replicons, outdir, dl=""):
    if replicons is None:
        raise Skip("no replicon_summary.tsv")
    length = num(replicons, "replicon_length_bp")
    pct = num(replicons, "pct_replicon_in_islands")
    if length.dropna().empty:
        raise Skip("no replicon lengths")
    rtype = replicons["replicon_type"] if "replicon_type" in replicons.columns else pd.Series([""] * len(replicons))
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    typed = set(rtype) & {"Chr", "Plm", "Int", "Vir"}
    if typed:
        for t in ("Chr", "Plm", "Int", "Vir", "Scf"):
            m = rtype == t
            if m.any():
                ax.scatter(length[m] / 1e6, pct[m], s=14, alpha=0.6, color=REPLICON_COLORS[t], label="%s (n=%d)" % (t, int(m.sum())))
        src = replicons["replicon_type_source"].value_counts().to_dict() if "replicon_type_source" in replicons.columns else {}
        ax.legend(title="replicon type" + (" (%s)" % ", ".join("%s: %d" % kv for kv in sorted(src.items())) if src else ""),
                  fontsize=7, title_fontsize=7)
    else:
        ax.scatter(length / 1e6, pct, s=14, alpha=0.6, color=C["blue"])
        _note(ax, "replicons untyped (pass --assembly-info to collect_islands.py)", loc=(0.97, 0.95), va="top")
    ax.set_xlabel("replicon length (Mb)"); ax.set_ylabel("% of replicon in islands")
    ax.set_title("Ecological — island load vs replicon size" + dl)
    return save(fig, outdir, "bio_06_replicon_load")


def fig_size_by_type(calls, outdir, dl=""):
    if "type_class" not in calls.columns:
        raise Skip("no type_class column")
    df = calls.copy()
    df["L"] = num(df, "length_bp")
    df = df.dropna(subset=["L"])
    order = [t for t in ["phage", "phage_ICE", "ICE", "other"] if t in set(df["type_class"])]
    data = [df.loc[df["type_class"] == t, "L"].values for t in order]
    if not data or all(len(d) == 0 for d in data):
        raise Skip("no typed islands with length")
    fig, ax = plt.subplots(figsize=(5, 3.4))
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(["%s\n(n=%d)" % (t, len(d)) for t, d in zip(order, data)])
    for patch, t in zip(bp["boxes"], order):
        patch.set_facecolor(TYPE_COLORS.get(t, C["grey"])); patch.set_alpha(0.7)
    for med in bp["medians"]:
        med.set_color(C["dark"])
    ax.set_yscale("log"); ax.set_ylabel("island length (bp)")
    ax.set_title("Evolutionary — island size by type" + dl)
    return save(fig, outdir, "bio_07_size_by_type")


def load_taxonomy(path, universe, allow_missing, report_path):
    """accession -> taxon via mio.load_metadata (CRLF-safe; duplicate/empty keys are errors; analysed genomes
    without a taxon are an error unless --allow-missing-metadata). A header line is optional."""
    first = open(path, errors="replace").readline().rstrip("\r\n").split("\t")
    src = path
    if first[0].strip().lower() != "accession":
        tmp = os.path.join(tempfile.mkdtemp(prefix="plot_islands_tax_"), "taxonomy.tsv")
        with open(path, errors="replace") as fh:
            body = fh.read()
        mio.write_text_atomic("accession\ttaxon\n" + body, tmp)
        src = tmp
    df, _ = mio.load_metadata(src, universe=universe, required=(), allow_missing=allow_missing, report_path=report_path)
    col = "taxon" if "taxon" in df.columns else [c for c in df.columns if c != "accession"][0]
    return dict(zip(df["accession"], df[col]))


def fig_taxonomy(uni, taxonomy_path, allow_missing, outdir, dl=""):
    if not taxonomy_path:
        raise Skip("no --taxonomy")
    if uni is None or uni.empty:
        raise Skip("no analysed genomes")
    tax = load_taxonomy(taxonomy_path, list(uni["accession"]), allow_missing,
                        os.path.join(outdir, "metadata_join_report.tsv"))
    df = uni[uni["accession"].isin(tax)].copy()
    df["taxon"] = df["accession"].map(tax)
    if df.empty:
        raise Skip("no analysed genome has a taxon")
    order = list(df.groupby("taxon")["n_islands"].median().sort_values(ascending=False).index[:15])
    groups = [df.loc[df["taxon"] == t, "n_islands"].astype(float).values for t in order]
    fig, ax = plt.subplots(figsize=(max(5, 0.6 * len(order) + 2), 3.8))
    px.violin_points(ax, groups, labels=order, colors=[C["green"]] * len(order))
    ax.set_ylabel("islands per genome (zeros included)")
    ax.set_title("Ecological — island count by host taxon%s\n(descriptive; n=%d genomes)" % (dl, len(df)))
    plt.setp(ax.get_xticklabels(), rotation=40, ha="right")
    return save(fig, outdir, "bio_08_load_by_taxon")


def _family_lengths(calls, families_path):
    """One length per island family (median of members) and the family's type (all members agree, else
    excluded). Returns (DataFrame family_id, L, type_class), n_mixed."""
    fam = mio.read_tsv(families_path)
    if "family_id" not in fam.columns:
        raise Skip("%s has no family_id column" % families_path)
    if "island_uid" not in fam.columns or not (fam["island_uid"].str.len() > 0).any():
        fam["island_id"] = fam["island_id"].map(ci.safe_island_id)
        fam = keys.add_uid(fam.drop(columns=[c for c in ("island_uid",) if c in fam.columns]))
    c = calls[["island_uid", "type_class", "length_bp"]].copy()
    m = c.merge(fam[["island_uid", "family_id"]], on="island_uid", how="left")
    miss = int((m["family_id"].isna() | (m["family_id"] == "")).sum())
    if miss:
        mstatus.warn("%d island(s) have no family in %s; they are their own family in the size test" % (miss, families_path))
        m.loc[m["family_id"].isna() | (m["family_id"] == ""), "family_id"] = "single:" + m["island_uid"]
    m["L"] = pd.to_numeric(m["length_bp"], errors="coerce")
    rows, n_mixed = [], 0
    for fid, sub in m.groupby("family_id"):
        types = set(sub["type_class"])
        if len(types) != 1:
            n_mixed += 1
            continue
        rows.append((fid, float(sub["L"].median()), types.pop()))
    return pd.DataFrame(rows, columns=["family_id", "L", "type_class"]), n_mixed, miss


def fig_size_ecdf(calls, families_path, outdir, dl=""):
    """Island-size ECDFs by type. Islands are nested in genomes and many are copies of one element, so a test
    over islands is not valid: the phage-vs-other KS test is computed on one value per island family when
    --families is given, otherwise only n is shown (CC-29)."""
    if "length_bp" not in calls.columns:
        raise Skip("no length_bp column")
    L = num(calls, "length_bp")
    tc = calls["type_class"] if "type_class" in calls.columns else pd.Series(["all"] * len(calls))
    series, labels, colors = [L.dropna().values], ["all islands"], [C["dark"]]
    cats = [c for c in ("phage", "other", "ICE", "phage_ICE") if (tc == c).any()]
    for i, c in enumerate(cats):
        series.append(L[tc == c].dropna().values)
        labels.append(c)
        colors.append(TYPE_COLORS.get(c, px.CYCLE[i % len(px.CYCLE)]))
    fig, ax = plt.subplots(figsize=(5.8, 3.9))
    px.ecdf(ax, series, labels=labels, colors=colors)
    ax.set_xlabel("island length (bp)")
    ax.set_title("Island size distribution (ECDF)" + dl)
    n_gen = calls["accession"].nunique() if "accession" in calls.columns else 0
    if (tc == "phage").any() and (tc == "other").any():
        if families_path:
            fl, n_mixed, n_single = _family_lengths(calls, families_path)
            a = fl.loc[fl["type_class"] == "phage", "L"].values
            b = fl.loc[fl["type_class"] == "other", "L"].values
            p = px.ks_pvalue(a, b)
            txt = ("phage vs other, one value (median length) per island family:\nKS p=%s (families %d vs %d)%s%s" % (
                ("%.2g" % p) if p is not None else "n/a (<3 per group)", len(a), len(b),
                ("\n%d mixed-type families excluded" % n_mixed) if n_mixed else "",
                ("\n%d islands without a family counted as singletons" % n_single) if n_single else ""))
        else:
            txt = ("no test shown: %d islands from %d genomes are not independent\n(shared elements); pass "
                   "--families for a family-level test" % (int(L.notna().sum()), n_gen))
        _note(ax, txt)
    return save(fig, outdir, "bio_09_size_ecdf")


def fig_load_vs_size(uni, outdir, dl=""):
    """Island count vs genome size with a count model: n_islands ~ log2(genome size) with offset
    log(genome length) (mi_common.stats.count_glm; Poisson unless NB is supported). exp(coefficient) is the
    multiplicative change in island density (islands per bp) per doubling of genome size; 1 = islands scale in
    proportion to genome size. Zero-island genomes are included. Replaces the islands-per-Mb vs size panel,
    whose correlation is produced by the ratio construction (CC-28)."""
    if uni is None or uni.empty:
        raise Skip("no analysed genomes")
    d = uni[["accession", "n_islands", "genome_length_bp"]].copy()
    d["genome_length_bp"] = pd.to_numeric(d["genome_length_bp"], errors="coerce")
    n_missing = int(d["genome_length_bp"].isna().sum())
    d = d.dropna(subset=["genome_length_bp"])
    d = d[d["genome_length_bp"] > 0]
    if len(d) < 3 or d["genome_length_bp"].nunique() < 2:
        raise Skip("fewer than 3 genomes with distinct genome sizes")
    d["log2_genome_Mb"] = np.log2(d["genome_length_bp"] / 1e6)
    fit = stats.count_glm(d, "n_islands", ["log2_genome_Mb"], offset="genome_length_bp")
    co = fit["coefficients"].set_index("term")
    term = [t for t in co.index if "log2_genome_Mb" in t]
    lr = fit["lr_tests"].set_index("term")
    tab = fit["coefficients"].copy()
    tab.insert(0, "model", "n_islands ~ log2(genome Mb) + offset(log genome bp)")
    for k in ("family", "n", "dropped", "alpha", "pearson_dispersion_poisson", "nb_vs_poisson_p"):
        tab[k] = fit[k]
    tab["lr_chi2"] = [lr["lr_chi2"].get("log2_genome_Mb", np.nan) if "log2_genome_Mb" in t else np.nan for t in tab["term"]]
    tab["lr_p"] = [lr["p"].get("log2_genome_Mb", np.nan) if "log2_genome_Mb" in t else np.nan for t in tab["term"]]
    tab["n_excluded_no_length"] = n_missing
    mio.write_tsv_atomic(tab, os.path.join(outdir, "bio_10_load_vs_genome_size_glm.tsv"))
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    rng = np.random.default_rng(0)
    x = d["genome_length_bp"].values / 1e6
    y = d["n_islands"].astype(float).values
    ax.scatter(x, y + rng.uniform(-0.12, 0.12, len(y)), s=18, alpha=0.6, color=C["blue"], edgecolor="none")
    if term:
        b0 = float(co.loc["Intercept", "estimate"]) if "Intercept" in co.index else 0.0
        b1 = float(co.loc[term[0], "estimate"])
        xs = np.linspace(x.min(), x.max(), 100)
        mu = np.exp(b0 + np.log(xs * 1e6) + b1 * np.log2(xs))
        ax.plot(xs, mu, color=C["red"], lw=1.6, label="fitted mean (%s)" % fit["family"])
        rr = co.loc[term[0]]
        z = 1.959963984540054
        beta = 1 + rr["estimate"] / np.log(2)
        b_lo, b_hi = 1 + (rr["estimate"] - z * rr["se"]) / np.log(2), 1 + (rr["estimate"] + z * rr["se"]) / np.log(2)
        txt = ("%s GLM, offset log(genome length); n=%d genomes (%d with 0 islands)\n"
               "island density rate ratio per doubling of genome size: %.2f (95%% CI %.2f-%.2f)\n"
               "= scaling exponent %.2f (%.2f to %.2f; 1 = proportional to size), LR p=%.2g\n"
               "observed sizes %.2f-%.2f Mb (%.2f doublings); Pearson dispersion %.2f"
               % (fit["family"], fit["n"], int((y == 0).sum()), rr["rate_ratio"], rr["rr_ci_low"], rr["rr_ci_high"],
                  beta, b_lo, b_hi, lr["p"].get("log2_genome_Mb", np.nan), x.min(), x.max(),
                  np.log2(x.max() / x.min()), fit["pearson_dispersion_poisson"]))
        _note(ax, txt, loc=(0.02, 0.98), ha="left", va="top")
        ax.legend(loc="lower right", frameon=False, fontsize=7)
    ax.set_xlabel("genome size (Mb)"); ax.set_ylabel("islands per genome (jittered)")
    ax.set_title("Island count vs genome size" + dl)
    return save(fig, outdir, "bio_10_load_vs_genome_size")


def fig_gc_vs_foreign(calls, outdir, dl=""):
    """delta_GC against resolve3's Foreign() score per island. 'foreign' is the mean foreign-enrichment
    weight of the island's Pfam-annotated proteins minus the genome mean: gene content, not composition, so the
    panel makes no amelioration or residence-time claim (CC-30). delta_GC is (island - genome) GC as a
    fraction (-0.02 = 2 percentage points lower)."""
    if not {"delta_GC", "foreign"} <= set(calls.columns):
        raise Skip("no delta_GC/foreign columns")
    dg = num(calls, "delta_GC"); fo = num(calls, "foreign"); L = num(calls, "length_bp")
    tc = calls["type_class"] if "type_class" in calls.columns else pd.Series(["island"] * len(calls))
    m = dg.notna() & fo.notna()
    if m.sum() < 3:
        raise Skip("fewer than 3 islands with delta_GC and foreign")
    rankpct = L.rank(pct=True).fillna(0.5)
    fig, ax = plt.subplots(figsize=(5.8, 4.3))
    cats = [c for c in ("phage", "other", "ICE", "phage_ICE") if ((tc == c) & m).any()] or ["island"]
    for c in cats:
        sel = (m & (tc == c)) if c != "island" else m
        ax.scatter(dg[sel], fo[sel], s=20 + 80 * rankpct[sel], color=TYPE_COLORS.get(c, C["blue"]),
                   alpha=0.6, edgecolor="none", label="%s (n=%d)" % (c, int(sel.sum())))
    ax.axvline(0, color="#999999", ls="--", lw=0.8)
    ax.set_xlabel("ΔGC, island − genome (fraction)")
    ax.set_ylabel("Pfam foreign-enrichment, island − genome\n(TIGER resolve3 Foreign() score)")
    ax.set_title("GC deviation and Pfam foreign-enrichment per island%s\n(point size: island length rank)" % dl)
    ax.legend(frameon=False, fontsize=7)
    return save(fig, outdir, "bio_11_gc_vs_pfam_foreign")


def fig_coding_density(calls, outdir, dl=""):
    """CDS per kb and the hypothetical fraction (n_hypothetical / n_cds: both count CDS only, CC-15) against
    island length, each with an OLS fit and Spearman rho (descriptive, island level)."""
    if "length_bp" not in calls.columns or "n_cds" not in calls.columns:
        raise Skip("no length_bp/n_cds columns (run collect_islands.py without --no-genes)")
    L = num(calls, "length_bp")
    ncds = num(calls, "n_cds")
    dens = ncds / (L / 1000.0)
    m = L.notna() & dens.notna() & (L > 0)
    if m.sum() < 3:
        raise Skip("fewer than 3 islands with cargo counts")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
    px.scatter_fit(ax[0], L[m].values, dens[m].values)
    ax[0].set_xscale("log"); ax[0].set_xlabel("island length (bp, log)")
    ax[0].set_ylabel("CDS per kb"); ax[0].set_title("Coding density vs island size")
    nhyp = num(calls, "n_hypothetical")
    hf = (nhyp / ncds).where(ncds > 0)
    m2 = L.notna() & hf.notna() & (L > 0)
    if m2.sum() >= 3:
        px.scatter_fit(ax[1], L[m2].values, hf[m2].values)
    ax[1].set_xscale("log"); ax[1].set_xlabel("island length (bp, log)")
    ax[1].set_ylabel("hypothetical CDS / all CDS"); ax[1].set_ylim(0, 1.02)
    ax[1].set_title("Unknown-gene fraction vs size")
    fig.suptitle("Island gene content vs size (descriptive, islands not independent)" + dl, fontweight="bold")
    return save(fig, outdir, "bio_12_coding_density")


def _remove_previous(outdir, outputs):
    """Delete a figure's files from a previous run (<stem>.png/.svg, or a named table) before drawing it."""
    for name in outputs:
        paths = [name] if "." in name else [name + ".png", name + ".svg"]
        for f in paths:
            fp = os.path.join(outdir, f)
            if os.path.isfile(fp):
                os.remove(fp)


# --------------------------------------------------------------------- main
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="dir with collect_islands.py outputs")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genome-table", default="",
                    help="genome table (default <results>/island_summary_per_genome.tsv); per-genome figures use "
                         "its analysed genomes (status ok/no_islands), zero-island genomes included")
    ap.add_argument("--domain", default="", choices=["", "A", "B", "M", "G"], help="run domain (figure labels only)")
    ap.add_argument("--taxonomy", default="", help="accession<TAB>taxon TSV (header optional) for bio_08")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="draw bio_08 without analysed genomes that lack a taxon (warned) instead of failing it")
    ap.add_argument("--families", default="",
                    help="island families TSV (family_id + island_uid or accession/island_id): family-level size test")
    ap.add_argument("--strict", action="store_true", help="exit 1 also when a figure is skipped for missing inputs")
    ap.add_argument("--allow-figure-errors", action="store_true",
                    help="exit 0 even if a figure raised an error (the errors are still listed)")
    ap.add_argument("--svg-paths", action="store_true",
                    help="render SVG text as vector paths instead of editable text "
                         "(use only if the editing machine lacks the font)")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    set_style(svg_paths=args.svg_paths)
    dl = domain_label(args.domain)
    calls = read_tsv(os.path.join(args.results, "island_calls.tsv"))
    if calls is None:
        print("ERROR: island_calls.tsv not found in %s — run collect_islands.py first" % args.results, file=sys.stderr)
        return mstatus.EXIT_ERROR
    if "island_uid" not in calls.columns or not (calls["island_uid"].str.len() > 0).any():
        calls["island_id"] = calls["island_id"].map(ci.safe_island_id)
        calls = keys.add_uid(calls.drop(columns=[c for c in ("island_uid",) if c in calls.columns]))
    if "qc_pass" in calls.columns:
        calls = calls[calls["qc_pass"] != "0"].copy()   # --include-rejects rows are not islands
    gt_path = args.genome_table or os.path.join(args.results, "island_summary_per_genome.tsv")
    genomes, uni = load_genomes(gt_path)
    genes = read_tsv(os.path.join(args.results, "island_genes.tsv"))
    replicons = read_tsv(os.path.join(args.results, "replicon_summary.tsv"))
    o = args.outdir
    # (label, draw, output files the figure writes: removed first, so a failed or skipped figure never leaves
    # a previous run's file that looks current; contract 6). bio_11_amelioration is the baseline name of bio_11.
    jobs = [
        ("pipeline QC", lambda: fig_qc(genomes, calls, o, dl), ["diag_01_pipeline_qc"]),
        ("island length", lambda: fig_length(calls, o, dl), ["diag_02_island_length"]),
        ("confidence", lambda: fig_conf(calls, o, dl), ["diag_03_confidence"]),
        ("crossover", lambda: fig_crossover(calls, o, dl), ["diag_04_crossover"]),
        ("source", lambda: fig_source(calls, o, dl), ["diag_05_source"]),
        ("island type", lambda: fig_type(calls, o, dl), ["bio_01_island_type"]),
        ("integration sites", lambda: fig_site(calls, o, dl), ["bio_02_integration_sites"]),
        ("island load", lambda: fig_load(uni, o, dl), ["bio_03_island_load"]),
        ("% genome in islands", lambda: fig_pct_genome(uni, o, dl), ["bio_04_pct_genome_in_islands"]),
        ("cargo categories", lambda: fig_cargo(calls, genes, o, dl), ["bio_05_cargo_categories"]),
        ("replicon load", lambda: fig_replicon(replicons, o, dl), ["bio_06_replicon_load"]),
        ("size by type", lambda: fig_size_by_type(calls, o, dl), ["bio_07_size_by_type"]),
        ("load by taxon", lambda: fig_taxonomy(uni, args.taxonomy, args.allow_missing_metadata, o, dl),
         ["bio_08_load_by_taxon", "metadata_join_report.tsv"]),
        ("size ECDF", lambda: fig_size_ecdf(calls, args.families, o, dl), ["bio_09_size_ecdf"]),
        ("island count vs genome size", lambda: fig_load_vs_size(uni, o, dl),
         ["bio_10_load_vs_genome_size", "bio_10_load_vs_genome_size_glm.tsv"]),
        ("GC deviation vs Pfam foreign-enrichment", lambda: fig_gc_vs_foreign(calls, o, dl),
         ["bio_11_gc_vs_pfam_foreign", "bio_11_amelioration"]),
        ("coding density", lambda: fig_coding_density(calls, o, dl), ["bio_12_coding_density"]),
    ]
    print("Writing figures to %s (PNG + editable-text SVG)" % o)
    made, skipped, failed = [], [], []
    for label, fn, outputs in jobs:
        _remove_previous(o, outputs)
        try:
            fn()
            made.append(label)
        except Skip as ex:
            skipped.append((label, str(ex)))
        except Exception as ex:  # every figure is attempted; failures are listed and set the exit code
            failed.append((label, "%s: %s" % (type(ex).__name__, ex)))
            traceback.print_exc(file=sys.stderr)
        finally:
            plt.close("all")
    print("figures: %d attempted, %d made, %d skipped, %d failed" % (len(jobs), len(made), len(skipped), len(failed)))
    for label, why in skipped:
        print("  skipped  %-40s %s" % (label, why))
    for label, why in failed:
        print("  FAILED   %-40s %s" % (label, why), file=sys.stderr)
    if failed and not args.allow_figure_errors:
        print("ERROR: %d figure(s) failed (--allow-figure-errors to exit 0)" % len(failed), file=sys.stderr)
        return mstatus.EXIT_ERROR
    if skipped and args.strict:
        print("ERROR: %d figure(s) skipped and --strict given" % len(skipped), file=sys.stderr)
        return mstatus.EXIT_ERROR
    return mstatus.EXIT_OK


if __name__ == "__main__":
    mstatus.run_main(main)
