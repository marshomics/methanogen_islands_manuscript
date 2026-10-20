#!/usr/bin/env python3
"""
compare_groups.py
=================

Comparative analysis of genomic islands within and between groups of genomes (e.g. two species sampled at
three locations), driven by a genome table, a metadata table and the collect_islands.py results. Emits figures
(PNG + editable-text SVG) and statistics tables under <outdir>/stats.

Design (contract sections 2, 3 and 5)
  * Unit and universe: the genome. The analysed genomes are those with status ok or no_islands in
    --genome-table (default <results>/island_summary_per_genome.tsv); genomes without islands enter every
    load test, model and figure as n_islands = 0 (L02). stats/analysis_universe.tsv lists every genome of the
    genome table with the analyses it entered and why it was left out of the others.
  * Metadata: joined with mi_common.io.load_metadata(). An analysed genome without metadata stops the run
    unless --allow-missing-metadata (then it is listed and left out); <outdir>/metadata_join_report.tsv
    records every accession (L08).
  * Grouping factors: --group-cols (default species,location). Columns that parse as numbers are rejected.
    Every factor is tested conditional on the others (species and location are confounded in the
    methanogen design): count models with marginal likelihood-ratio tests, PERMANOVA with marginal sums of
    squares and permutations within strata of the other factors, and genome-level permutation tests within
    strata. Groups with fewer than 3 genomes are reported descriptively, without a p-value.

Analyses
  load        islands per genome: count GLM (mi_common.stats.count_glm: Poisson log link, offset
              log(genome length), dispersion estimated, negative binomial only if the boundary-corrected LR
              test supports it) with rate ratios, 95% CIs and drop-one LR tests per factor (L03, CS-05).
              Missing genome lengths stop the run. Islands per Mb and % genome in islands are descriptive.
  composition island type / caller source / MGE class: genome-level carriage of each category among
              island-carrying genomes, tested by permuting group labels among genomes within strata of the
              other factors; Mantel-Haenszel odds ratio with 95% CI; one row per test for two-level factors;
              columns with a single category are not tested (CS-06, CS-07).
  family      island-family content: Jaccard distances between genomes that carry >= 1 family (the distance
              between two empty sets is undefined, so island-free genomes are excluded and counted; whether
              groups differ in carrying islands is the load test) (CS-04); PERMANOVA with all factors jointly,
              marginal SS and restricted permutations, plus PERMDISP per factor (CS-03); family sharing
              classes with family_id and singletons as their own class, against a genome-label permutation
              null (CS-08); one-sided Mantel distance-decay only with more than 3 distinct sites (CS-10).
  distance    island ANI vs host genome distance for every within-family genome pair: per-family one-sided
              Mantel tests and a pooled within-family test that permutes genomes within families (CS-09).
  figures     design, load, composition, integration sites, cargo, amelioration, occupancy (descriptive).

A block whose inputs are absent is skipped with a note (stats/notes.tsv and stderr). A block that fails makes
the script exit 1 after the other blocks ran. Outputs of an earlier run in --outdir are removed first.

Usage:
  python3 compare_groups.py --results RESULTS_DIR --metadata metadata.tsv --outdir OUT \\
      [--genome-table RESULTS_DIR/island_summary_per_genome.tsv] [--group-cols species,location] \\
      [--family-matrix .../family_presence_absence.tsv] [--within-family-ani .../within_family_ani.tsv] \\
      [--genome-distances .../genome_distances.tsv] [--families .../island_families.tsv] \\
      [--curated-cargo .../curated_cargo.tsv] [--perm 999] [--seed 0] [--allow-missing-metadata]
"""

import argparse
import glob
import math
import os
import sys
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import stats  # noqa: E402
from mi_common import status as mstatus  # noqa: E402

try:
    import plot_extras as px   # shared figure primitives (owned by the aggregation leaf)
except Exception:  # pragma: no cover - figure helper only
    px = None

C = {"blue": "#4477AA", "cyan": "#66CCEE", "green": "#228833", "yellow": "#CCBB44",
     "red": "#EE6677", "purple": "#AA3377", "grey": "#BBBBBB", "dark": "#333333",
     "orange": "#EE7733", "teal": "#009988"}
CYCLE = [C["blue"], C["red"], C["green"], C["yellow"], C["purple"], C["cyan"],
         C["orange"], C["teal"], C["grey"]]
MIN_GROUP_N = 3          # contract 5.2: fewer genomes in a group -> descriptive only
DEFAULT_GROUP_COLS = ("species", "location")


class UsageError(Exception):
    """Bad option values (exit code 2)."""


# ============================================================================ shared design helpers
def parse_group_cols(text):
    cols = [c.strip() for c in str(text or "").split(",") if c.strip()]
    if not cols:
        raise UsageError("--group-cols is empty")
    if len(set(cols)) != len(cols):
        raise UsageError(f"--group-cols lists a column twice: {cols}")
    return cols


GT_COLS = ("accession", "status", "n_islands", "genome_length_bp", "total_island_bp", "islands_per_Mb",
           "pct_genome_in_islands", "n_contigs", "n50_bp", "n_replicons", "tiger_mode")


def load_design(genome_table, metadata, group_cols, allow_missing=False, report_path=None,
                length_fallback="genome_size"):
    """Analysed genomes (status ok/no_islands) joined to their metadata (contract sections 2 and 3).

    Returns (design, genome_table_df, info). ``design`` has one row per analysed genome with metadata:
    the genome-table columns in GT_COLS, every metadata column (renamed ``meta_<name>`` on a name clash, never
    merged), numeric n_islands and genome_length_bp (filled from metadata ``length_fallback`` only where the
    genome table has no value; reported).
    """
    gt = mio.load_genome_table(genome_table)
    an = mio.analysed_genomes(gt)
    meta, rep = mio.load_metadata(metadata, universe=list(an["accession"]), required=tuple(group_cols),
                                  allow_missing=allow_missing, report_path=report_path)
    num = [c for c in group_cols if c in mio.numeric_columns(meta[[c]])]
    if num:
        raise UsageError(f"grouping column(s) {num} hold numbers; numeric columns are covariates, not groups "
                         "(choose --group-cols from categorical metadata columns)")
    left = an[[c for c in GT_COLS if c in an.columns]].copy()
    ren = {c: f"meta_{c}" for c in meta.columns if c != "accession" and c in left.columns}
    if ren:
        print(f"WARNING: metadata column(s) {sorted(ren)} also exist in the genome table; read as "
              f"{sorted(ren.values())}", file=sys.stderr)
        meta = meta.rename(columns=ren)
    design = left.merge(meta, on="accession", how="inner", validate="one_to_one")
    design["n_islands"] = pd.to_numeric(design["n_islands"], errors="raise").astype(int)
    glen = pd.to_numeric(design.get("genome_length_bp", pd.Series(np.nan, index=design.index)), errors="coerce")
    n_fb = 0
    fb_col = ren.get(length_fallback, length_fallback)
    if fb_col in design.columns:
        fb = pd.to_numeric(design[fb_col], errors="coerce")
        use = glen.isna() & fb.notna()
        n_fb = int(use.sum())
        both = glen.notna() & fb.notna()
        if both.any():
            rel = ((glen[both] - fb[both]).abs() / glen[both]).max()
            if rel > 0.01:
                print(f"WARNING: genome lengths in the genome table and metadata column {fb_col!r} differ by up to "
                      f"{100 * rel:.1f}%; the genome table is used", file=sys.stderr)
        glen = glen.where(~use, fb)
    if n_fb:
        print(f"NOTE: genome length taken from metadata column {fb_col!r} for {n_fb} genome(s) without "
              "genome_length_bp in the genome table", file=sys.stderr)
    design["genome_length_bp"] = glen
    for c in group_cols:
        design[c] = design[c].astype(str).str.strip()
    design = design.sort_values("accession").reset_index(drop=True)
    st_counts = gt["status"].value_counts().to_dict()
    info = {"n_genome_table": len(gt), "n_analysed": len(an), "status_counts": st_counts,
            "n_excluded_status": int(len(gt) - len(an)), "n_missing_metadata": len(rep.missing),
            "missing_metadata": list(rep.missing), "n_design": len(design), "n_length_from_metadata": n_fb,
            "group_cols": list(group_cols)}
    print(f"design: {len(gt)} genomes in the genome table, {len(an)} analysed (status ok/no_islands), "
          f"{len(rep.missing)} without metadata, {len(design)} in the design", file=sys.stderr)
    return design, gt, info


def strata_codes(df, cols):
    if not cols:
        return np.array(["all"] * len(df), dtype=object)
    return df[list(cols)].astype(str).agg("|".join, axis=1).values


def complete_rows(df, cols):
    """Rows with a value in every column of ``cols`` (missing values are excluded and counted, never imputed)."""
    ok = np.ones(len(df), dtype=bool)
    for c in cols:
        v = df[c]
        ok &= v.notna().values & (v.astype(str).str.strip() != "").values & (v.astype(str) != "nan").values
    return df[ok].copy(), int((~ok).sum())


def drop_small_levels(df, cols, min_n=MIN_GROUP_N):
    """Remove genomes in factor levels with fewer than ``min_n`` genomes; return (df, list of dropped levels)."""
    dropped = []
    changed = True
    while changed:
        changed = False
        for c in cols:
            vc = df[c].value_counts()
            small = list(vc[vc < min_n].index)
            if small:
                dropped += [f"{c}={s} (n={int(vc[s])})" for s in small]
                df = df[~df[c].isin(small)]
                changed = True
    return df.copy(), dropped


def tested_levels(levels):
    """Two levels -> one contrast (second vs first); more -> each level vs the rest."""
    levels = sorted(levels)
    if len(levels) == 2:
        return [(levels[1], levels[0])]
    return [(lv, "rest") for lv in levels]


def stratified_binary_test(df, y_col, factor, level, reference, strata_cols, perm=999, seed=0,
                           min_n=MIN_GROUP_N):
    """Genome-level association of a binary outcome with ``factor == level`` conditional on strata.

    df: one row per genome (accession, y_col 0/1, factor, strata columns). The p-value is a two-sided
    permutation test that permutes the group label among genomes within strata of ``strata_cols``
    (mi_common.stats.genome_permutation_test) with S = sum_k (O_k - E_k), the Mantel-Haenszel numerator, which is
    exactly centred under the restricted permutation. Effect sizes: Mantel-Haenszel common odds ratio with 95% CI
    (stats.cmh_2x2xk), the marginal conditional-MLE odds ratio with exact CI (stats.fisher_2x2), carriage
    proportions with Wilson CIs. Groups with fewer than ``min_n`` genomes get no p-value.
    """
    d = df.copy()
    if reference == "rest":
        d = d.copy()
    else:
        d = d[d[factor].isin([level, reference])].copy()
    d["_in"] = (d[factor] == level).astype(int)
    d["_y"] = pd.to_numeric(d[y_col]).astype(int)
    d["_k"] = strata_codes(d, strata_cols)
    a = int(((d["_in"] == 1) & (d["_y"] == 1)).sum())
    b = int(((d["_in"] == 1) & (d["_y"] == 0)).sum())
    c = int(((d["_in"] == 0) & (d["_y"] == 1)).sum())
    dd = int(((d["_in"] == 0) & (d["_y"] == 0)).sum())
    n_in, n_out = a + b, c + dd
    pin, pin_lo, pin_hi = stats.wilson(a, n_in)
    pout, pout_lo, pout_hi = stats.wilson(c, n_out)
    row = {"level": level, "reference": reference, "n_level": n_in, "n_reference": n_out,
           "positive_level": a, "positive_reference": c,
           "prop_level": pin, "prop_level_ci_low": pin_lo, "prop_level_ci_high": pin_hi,
           "prop_reference": pout, "prop_reference_ci_low": pout_lo, "prop_reference_ci_high": pout_hi,
           "strata": "+".join(strata_cols) if strata_cols else "none"}
    fm = stats.fisher_2x2(a, b, c, dd) if min(n_in, n_out) > 0 else None
    row.update({"or_marginal": fm["odds_ratio"] if fm else math.nan,
                "or_marginal_ci_low": fm["ci_low"] if fm else math.nan,
                "or_marginal_ci_high": fm["ci_high"] if fm else math.nan})
    tabs, informative = [], 0
    for k, sub in d.groupby("_k"):
        t = [[int(((sub._in == 1) & (sub._y == 1)).sum()), int(((sub._in == 1) & (sub._y == 0)).sum())],
             [int(((sub._in == 0) & (sub._y == 1)).sum()), int(((sub._in == 0) & (sub._y == 0)).sum())]]
        tabs.append(t)
        if sub["_in"].nunique() == 2 and sub["_y"].nunique() == 2:
            informative += 1
    cm = stats.cmh_2x2xk(tabs)
    row.update({"or_mh": cm["or_mh"], "or_mh_ci_low": cm["ci_low"], "or_mh_ci_high": cm["ci_high"],
                "n_strata_informative": informative, "p": math.nan, "permutations": 0, "note": ""})
    if min(n_in, n_out) < min_n:
        row["note"] = f"fewer than {min_n} genomes in a group: descriptive only"
        return row
    if a + c == 0 or b + dd == 0:
        row["note"] = "outcome does not vary: not tested"
        return row
    if informative == 0:
        row["note"] = ("no stratum of " + "+".join(strata_cols) + " contains both groups with both outcomes: "
                       "not testable conditionally") if strata_cols else "no variation: not tested"
        return row
    yv = d["_y"].values
    exp = 0.0
    for k, sub in d.groupby("_k"):
        exp += sub["_in"].sum() * sub["_y"].sum() / len(sub)
    units = d[["accession", "_in", "_k"]].reset_index(drop=True)

    def stat(u):
        return float(yv[u["_in"].values == 1].sum()) - exp

    res = stats.genome_permutation_test(units, "accession", "_in", stat, strata_col="_k" if strata_cols else None,
                                        permutations=perm, seed=seed, alternative="two-sided")
    row.update({"p": res["p"], "permutations": res["permutations"], "statistic_O_minus_E": res["statistic"]})
    return row


def write_stats(outdir, name, df):
    p = os.path.join(outdir, "stats", name + ".tsv")
    mio.write_tsv_atomic(df, p)
    print("  stats: %s" % name)


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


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


def fmt_p(p):
    return "NA" if p is None or not np.isfinite(p) else ("%.2g" % p)


def pretty_term(term):
    """'C(Q("species"))[T.smithii]' -> ('species', 'smithii')."""
    if term.startswith("C(Q(\"") and "[T." in term:
        col = term[len("C(Q(\""):term.index("\"))")]
        return col, term[term.index("[T.") + 3:-1]
    if term.startswith("Q(\""):
        return term[3:-2], ""
    return term, ""


# ============================================================================ context
class Ctx:
    def __init__(self, args):
        self.args = args
        self.outdir = args.outdir
        self.perm = args.perm
        self.seed = args.seed
        self.group_cols = parse_group_cols(args.group_cols)
        self.notes = []
        self.universe_flags = {}

    def note(self, block, text):
        self.notes.append({"block": block, "note": text})
        print(f"  NOTE [{block}]: {text}", file=sys.stderr)

    def flag(self, acc, key, val):
        self.universe_flags.setdefault(acc, {})[key] = val

    def others(self, f):
        return [g for g in self.group_cols if g != f]


def clean_stale(outdir):
    """Remove this script's outputs from an earlier run (contract section 6)."""
    pats = [os.path.join(outdir, "stats", "*.tsv"), os.path.join(outdir, "cmp_*.png"),
            os.path.join(outdir, "cmp_*.svg"), os.path.join(outdir, "metadata_join_report.tsv")]
    for pat in pats:
        for p in glob.glob(pat):
            os.remove(p)


def read_tsv_opt(path):
    return mio.read_tsv(path) if (path and os.path.isfile(path)) else None


# ============================================================================ design overview
def block_overview(ctx):
    d = ctx.design
    gc = ctx.group_cols
    if len(gc) >= 2:
        ct = pd.crosstab(d[gc[0]], [d[c] for c in gc[1:]])
        ct.columns = ["|".join(map(str, c)) if isinstance(c, tuple) else str(c) for c in ct.columns]
    else:
        ct = d[gc[0]].value_counts().sort_index().to_frame("n_genomes")
    out = ct.reset_index()
    write_stats(ctx.outdir, "group_sizes", out)
    fig, ax = plt.subplots(figsize=(1.2 * ct.shape[1] + 2.5, 0.5 * ct.shape[0] + 2))
    im = ax.imshow(ct.values, cmap="Blues", aspect="auto")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index)
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            ax.text(j, i, int(ct.values[i, j]), ha="center", va="center")
    fig.colorbar(im, ax=ax, label="genomes")
    inf = ctx.info
    ax.set_title("Sampling design: %d analysed genomes (zero-island genomes included)\n%d excluded by status, "
                 "%d without metadata" % (len(d), inf["n_excluded_status"], inf["n_missing_metadata"]))
    save(fig, ctx.outdir, "cmp_00_design")


# ============================================================================ load (L02, L03, CS-05)
def grouped_box(ax, df, value, group, order=None, title="", ylab=""):
    order = order or sorted(df[group].dropna().unique())
    data = [pd.to_numeric(df.loc[df[group] == g, value], errors="coerce").dropna().values for g in order]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels(["%s\n(n=%d)" % (g, len(x)) for g, x in zip(order, data)], rotation=0)
    for i, (patch, x) in enumerate(zip(bp["boxes"], data)):
        patch.set_facecolor(CYCLE[i % len(CYCLE)]); patch.set_alpha(0.6)
        if len(x):
            ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(x)), x, s=8,
                       color=C["dark"], alpha=0.5, zorder=3)
    for m in bp["medians"]:
        m.set_color(C["dark"])
    ax.set_title(title); ax.set_ylabel(ylab)


def block_load(ctx):
    d = ctx.design.copy()
    if d["genome_length_bp"].isna().any():
        miss = list(d.loc[d["genome_length_bp"].isna(), "accession"])
        raise ValueError(f"genome length unknown for {len(miss)} analysed genome(s) {miss[:10]}: the count model "
                         "needs log(genome length) as offset (genome_length_bp in the genome table or "
                         "genome_size in the metadata)")
    d["islands_per_Mb"] = d["n_islands"] / (d["genome_length_bp"] / 1e6)
    tib = pd.to_numeric(d.get("total_island_bp", pd.Series(np.nan, index=d.index)), errors="coerce")
    tib = tib.where(~((d["n_islands"] == 0) & tib.isna()), 0.0)
    d["pct_genome_in_islands"] = 100.0 * tib / d["genome_length_bp"]
    gc = ctx.group_cols
    model_d, n_missing = complete_rows(d, gc)
    if n_missing:
        ctx.note("load", f"{n_missing} genome(s) without a value in {gc} left out of the count model")
    model_d, small = drop_small_levels(model_d, gc)
    if small:
        ctx.note("load", "groups with fewer than %d genomes reported descriptively only, not modelled: %s"
                 % (MIN_GROUP_N, "; ".join(small)))
    terms = [f for f in gc if model_d[f].nunique() >= 2]
    for acc in d["accession"]:
        ctx.flag(acc, "load_model", "yes" if acc in set(model_d["accession"]) else "no")
    # descriptive table, all design genomes (zeros included)
    drows = []
    for f in gc:
        for lv, sub in d.groupby(f):
            drows.append({"factor": f, "level": lv, "n_genomes": len(sub),
                          "n_zero_island_genomes": int((sub["n_islands"] == 0).sum()),
                          "n_islands_total": int(sub["n_islands"].sum()),
                          "mean_islands_per_genome": sub["n_islands"].mean(),
                          "sd_islands_per_genome": sub["n_islands"].std(ddof=1) if len(sub) > 1 else math.nan,
                          "median_islands_per_genome": sub["n_islands"].median(),
                          "mean_islands_per_Mb": sub["islands_per_Mb"].mean(),
                          "median_islands_per_Mb": sub["islands_per_Mb"].median(),
                          "mean_pct_genome_in_islands": sub["pct_genome_in_islands"].mean(),
                          "median_genome_Mb": sub["genome_length_bp"].median() / 1e6,
                          "in_count_model": "yes" if lv in set(model_d[f]) else "no (fewer than %d genomes)"
                          % MIN_GROUP_N, "note": "descriptive; ratios are not tested (L03)"})
    write_stats(ctx.outdir, "load_descriptive", pd.DataFrame(drows))
    glm_res = None
    if not terms:
        ctx.note("load", "no grouping factor with >= 2 testable levels; count model not fitted")
    else:
        glm_res = stats.count_glm(model_d, "n_islands", terms, offset="genome_length_bp", family="auto")
        co = glm_res["coefficients"].copy()
        parsed = co["term"].map(pretty_term)
        co.insert(1, "factor", [p[0] for p in parsed])
        co.insert(2, "level", [p[1] for p in parsed])
        refs = {f: sorted(model_d[f].unique())[0] for f in terms}
        co.insert(3, "reference", [refs.get(f, "") for f in co["factor"]])
        for k in ("family", "alpha", "theta", "pearson_dispersion_poisson", "nb_vs_poisson_p", "n", "dropped",
                  "formula"):
            co[k] = glm_res[k]
        co["offset"] = "log(genome_length_bp)"
        co["notes"] = "; ".join(glm_res["notes"])
        write_stats(ctx.outdir, "load_count_glm", co)
        lr = glm_res["lr_tests"].copy()
        lr["q_BH"] = stats.bh(lr["p"].values)
        rows = []
        for r in lr.itertuples():
            sub = co[co["factor"] == r.term]
            rr = "; ".join("%s vs %s: %.3g [%.3g, %.3g]" % (s.level, s.reference, s.rate_ratio, s.rr_ci_low,
                                                            s.rr_ci_high) for s in sub.itertuples())
            lv = model_d[r.term].value_counts().sort_index()
            rows.append({"factor": r.term, "test": "likelihood-ratio drop-one (marginal), count GLM",
                         "conditional_on": "+".join(t for t in terms if t != r.term) or "none",
                         "df": r.df, "lr_chi2": r.lr_chi2, "p": r.p, "q_BH": r.q_BH, "rate_ratios_95CI": rr,
                         "family": glm_res["family"], "alpha": glm_res["alpha"],
                         "pearson_dispersion_poisson": glm_res["pearson_dispersion_poisson"],
                         "nb_vs_poisson_p": glm_res["nb_vs_poisson_p"], "n_genomes": glm_res["n"],
                         "n_zero_island_genomes": int((model_d["n_islands"] == 0).sum()),
                         "levels_n": ";".join("%s:%d" % (k, v) for k, v in lv.items()),
                         "offset": "log(genome_length_bp)", "formula": glm_res["formula"],
                         "notes": "; ".join(glm_res["notes"])})
        write_stats(ctx.outdir, "load_tests", pd.DataFrame(rows))
        ctx.load_tests = pd.DataFrame(rows)
    # figures
    for f in gc:
        sub = d[d[f].astype(str).str.len() > 0]
        if sub[f].nunique() < 1:
            continue
        lab = ""
        if glm_res is not None and f in set(glm_res["lr_tests"]["term"]):
            r = ctx.load_tests.set_index("factor").loc[f]
            lab = " (count GLM, %s; LR p=%s)" % (r["family"], fmt_p(r["p"]))
        fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.8))
        grouped_box(axes[0], sub, "n_islands", f, title="islands per genome" + lab, ylab="islands per genome")
        grouped_box(axes[1], sub, "islands_per_Mb", f, title="islands per Mb (descriptive)", ylab="islands per Mb")
        grouped_box(axes[2], sub, "pct_genome_in_islands", f, title="% of genome in islands (descriptive)",
                    ylab="% of genome in islands")
        fig.suptitle("Island load by %s: %d genomes, %d without islands" % (f, len(sub), int((sub.n_islands == 0).sum())),
                     fontweight="bold")
        save(fig, ctx.outdir, "cmp_load_by_%s" % f)
        if px is not None and hasattr(px, "violin_points"):
            order = sorted(sub[f].unique())
            groups = [sub.loc[sub[f] == g, "n_islands"].astype(float).values for g in order]
            fig, ax = plt.subplots(figsize=(max(5, 1.15 * len(order) + 2), 3.9))
            px.violin_points(ax, groups, labels=order, colors=[CYCLE[i % len(CYCLE)] for i in range(len(order))])
            ax.set_ylabel("islands per genome")
            ax.set_title("Island load by %s%s" % (f, lab))
            plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
            save(fig, ctx.outdir, "cmp_load_raincloud_by_%s" % f)
    block_load_quality(ctx, model_d, terms)


def block_load_quality(ctx, model_d, terms):
    """Detection vs assembly quality: log2 of the quality covariate in the count model (rate ratio per doubling)."""
    trans = {"n50_bp": ("log2", "per doubling"), "assembly_N50": ("log2", "per doubling"),
             "n_contigs": ("log2", "per doubling"), "completeness": ("x/10", "per 10 percentage points")}
    cands = [c for c in trans if c in model_d.columns]
    rows = []
    for cov in cands:
        x = pd.to_numeric(model_d[cov], errors="coerce")
        q = np.log2(x.where(x > 0)) if trans[cov][0] == "log2" else x / 10.0
        dd = model_d.assign(_q=q)
        dd, n_miss = complete_rows(dd, ["_q"])
        if len(dd) < 10 or dd["_q"].nunique() < 3:
            ctx.note("load", f"quality diagnostic for {cov} skipped: {len(dd)} genome(s) with a positive value")
            continue
        res = stats.count_glm(dd, "n_islands", list(terms) + ["_q"], offset="genome_length_bp", family="auto")
        co = res["coefficients"].set_index("term")
        lr = res["lr_tests"].set_index("term")
        qt = 'Q("_q")'
        rows.append({"covariate": cov, "transform": trans[cov][0], "rate_ratio_unit": trans[cov][1],
                     "rate_ratio_per_unit": co.loc[qt, "rate_ratio"],
                     "rr_ci_low": co.loc[qt, "rr_ci_low"], "rr_ci_high": co.loc[qt, "rr_ci_high"],
                     "lr_chi2": lr.loc["_q", "lr_chi2"], "df": lr.loc["_q", "df"], "p": lr.loc["_q", "p"],
                     "adjusted_for": "+".join(terms) or "none", "family": res["family"], "n_genomes": res["n"],
                     "n_missing_covariate": n_miss})
        fig, ax = plt.subplots(figsize=(4.4, 3.4))
        ax.scatter(x.loc[dd.index], dd["n_islands"] + np.random.default_rng(0).normal(0, 0.05, len(dd)), s=14,
                   color=C["grey"], edgecolor=C["dark"], linewidth=0.3)
        ax.set_xlabel(cov); ax.set_ylabel("islands per genome (jittered)")
        ax.set_title("Detection vs %s\nRR %s %.2f [%.2f, %.2f], LR p=%s (n=%d)"
                     % (cov, trans[cov][1], rows[-1]["rate_ratio_per_unit"], rows[-1]["rr_ci_low"],
                        rows[-1]["rr_ci_high"], fmt_p(rows[-1]["p"]), res["n"]))
        if trans[cov][0] == "log2":
            ax.set_xscale("log")
        save(fig, ctx.outdir, "cmp_diag_load_vs_%s" % cov)
    if rows:
        write_stats(ctx.outdir, "load_quality_diagnostic", pd.DataFrame(rows))


# ============================================================================ composition (CS-06, CS-07)
def block_categorical(ctx, colname, fname, title, untested=(), provisional=()):
    """Composition of islands by a categorical column, tested as genome-level carriage (CS-06, CS-07).

    ``untested`` categories are drawn but not tested as a class; ``provisional`` categories are tested on their own
    and flagged (provisional = yes), never merged into another class.
    """
    if fname == "mge_class" and getattr(ctx, "mge_error", None):
        raise ValueError(ctx.mge_error)
    calls = ctx.calls
    if calls is None or colname not in calls.columns:
        ctx.note(fname, f"island_calls.tsv has no {colname!r} column; composition by {colname} skipped")
        return
    d = ctx.design
    isl = calls[calls["accession"].isin(set(d["accession"]))].copy()
    isl[colname] = isl[colname].astype(str).str.strip()
    n_blank = int((isl[colname] == "").sum())
    isl = isl[isl[colname] != ""]
    if n_blank:
        ctx.note(fname, f"{n_blank} island(s) without a {colname} value left out")
    cats = sorted(isl[colname].unique())
    if len(cats) < 2:
        ctx.note(fname, f"{colname} has a single category {cats} ({len(isl)} islands): no enrichment test (CS-07)")
    test_cats = [c for c in cats if c not in untested]
    for c in sorted(set(cats) & set(untested)):
        ctx.note(fname, f"{int((isl[colname] == c).sum())} island(s) of {colname} {c!r} are drawn in the composition "
                        "figure but not tested as a class")
    for c in sorted(set(cats) & set(provisional)):
        ctx.note(fname, f"{colname} {c!r} ({int((isl[colname] == c).sum())} islands) is a provisional class: tested "
                        "on its own (provisional = yes), never merged into another class")
    carriers = d[d["accession"].isin(set(isl["accession"]))].copy()
    gc = ctx.group_cols
    fam_of = ctx.fam_of
    for factor in gc:
        sub, nmiss = complete_rows(carriers, [factor] + ctx.others(factor))
        if nmiss:
            ctx.note(fname, f"{nmiss} island-carrying genome(s) without {factor}/{ctx.others(factor)} values left out")
        isub = isl[isl["accession"].isin(set(sub["accession"]))].merge(sub[["accession", factor]], on="accession")
        if isub.empty or sub[factor].nunique() < 2:
            continue
        ct = pd.crosstab(isub[colname], isub[factor])
        prop = ct / ct.sum(axis=0)
        gsize = sub.groupby(factor).size()
        fig, ax = plt.subplots(figsize=(1.4 * ct.shape[1] + 2.4, 3.8))
        bottom = np.zeros(ct.shape[1])
        for i, cat in enumerate(prop.index):
            ax.bar(range(ct.shape[1]), prop.loc[cat].values, bottom=bottom, label=str(cat),
                   color=CYCLE[i % len(CYCLE)])
            bottom += prop.loc[cat].values
        ax.set_xticks(range(ct.shape[1]))
        ax.set_xticklabels(["%s\n%d islands / %d genomes" % (g, ct[g].sum(), gsize.get(g, 0)) for g in ct.columns],
                           fontsize=7)
        ax.set_ylabel("proportion of islands"); ax.set_title("%s by %s (descriptive)" % (title, factor))
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
        save(fig, ctx.outdir, "cmp_%s_by_%s" % (fname, factor))
        if len(cats) < 2:
            continue
        others = ctx.others(factor)
        rows = []
        for cat in test_cats:
            carry = set(isl.loc[isl[colname] == cat, "accession"])
            g = sub[["accession", factor] + others].copy()
            g["carries"] = g["accession"].isin(carry).astype(int)
            for lv, ref in tested_levels(sub[factor].unique()):
                r = stratified_binary_test(g, "carries", factor, lv, ref, others, ctx.perm, ctx.seed)
                ni = isl[(isl[colname] == cat) & isl["accession"].isin(set(g.loc[g[factor] == lv, "accession"]))]
                nr = isl[(isl[colname] == cat) & isl["accession"].isin(
                    set(g.loc[(g[factor] != lv) if ref == "rest" else (g[factor] == ref), "accession"]))]
                row = {"factor": factor, colname: cat, "group": lv, "reference": ref,
                       **({"provisional": "yes" if cat in provisional else "no"} if provisional else {}),
                       "test": "genome-level carriage; group labels permuted among genomes within strata",
                       "n_genomes_level": r["n_level"], "n_genomes_reference": r["n_reference"],
                       "carriers_level": r["positive_level"], "carriers_reference": r["positive_reference"],
                       "islands_level": len(ni), "islands_reference": len(nr)}
                if fam_of is not None:
                    row["families_level"] = ni["island_uid"].map(fam_of).nunique()
                    row["families_reference"] = nr["island_uid"].map(fam_of).nunique()
                for k in ("prop_level", "prop_level_ci_low", "prop_level_ci_high", "prop_reference",
                          "prop_reference_ci_low", "prop_reference_ci_high", "or_mh", "or_mh_ci_low",
                          "or_mh_ci_high", "or_marginal", "or_marginal_ci_low", "or_marginal_ci_high", "strata",
                          "n_strata_informative", "p", "permutations", "note"):
                    row[k] = r.get(k)
                rows.append(row)
        out = pd.DataFrame(rows)
        if out.empty:
            ctx.note(fname, f"no testable {colname} category for {factor}")
            continue
        out["q_BH"] = stats.bh(out["p"].values)
        out["unit"] = "genome (island-carrying genomes; zero-island genomes are in the load test)"
        write_stats(ctx.outdir, "%s_enrichment_by_%s" % (fname, factor), out)


def block_site_heatmap(ctx):
    calls = ctx.calls
    if calls is None or "site" not in calls.columns:
        return
    d = calls[calls["accession"].isin(set(ctx.design["accession"]))].merge(
        ctx.design[["accession"] + ctx.group_cols], on="accession")
    if "site_class" in d.columns:
        d = d[d["site_class"] == "tRNA/tmRNA"]
    if d.empty:
        ctx.note("sites", "no tRNA/tmRNA integration sites among the islands; site figure skipped")
        return
    for factor in ctx.group_cols:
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
        ax.set_title("tRNA integration-site usage by %s (islands; descriptive)" % factor)
        save(fig, ctx.outdir, "cmp_site_usage_by_%s" % factor)


def block_cargo(ctx):
    src = []
    if ctx.genes is not None and "category" in ctx.genes.columns:
        src.append((ctx.genes, "category", "cargo_category"))
    if ctx.curated is not None and "system" in ctx.curated.columns:
        src.append((ctx.curated, "system", "curated_system"))
    for tbl, col, fname in src:
        if "accession" not in tbl.columns:
            ctx.note("cargo", f"{fname}: table has no accession column; skipped")
            continue
        t = tbl.copy()
        t["accession"] = t["accession"].map(mio.norm_acc)
        dd = t.merge(ctx.design[["accession"] + ctx.group_cols], on="accession", how="inner")
        if col == "category":
            dd = dd[~dd[col].isin(["hypothetical", "other", ""])]
        for factor in ctx.group_cols:
            if dd.empty:
                continue
            ct = pd.crosstab(dd[col], dd[factor])
            if ct.empty:
                continue
            fig, ax = plt.subplots(figsize=(1.3 * ct.shape[1] + 3, 0.35 * ct.shape[0] + 2))
            im = ax.imshow(ct.values, aspect="auto", cmap="magma")
            ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
            ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index, fontsize=7)
            fig.colorbar(im, ax=ax, label="island genes")
            ax.set_title("%s by %s (gene counts; descriptive)" % (fname.replace("_", " "), factor))
            save(fig, ctx.outdir, "cmp_%s_by_%s" % (fname, factor))


def block_amelioration(ctx):
    calls = ctx.calls
    if calls is None:
        return
    d = calls[calls["accession"].isin(set(ctx.design["accession"]))].merge(
        ctx.design[["accession"] + ctx.group_cols], on="accession")
    cols = [c for c in ("foreign", "delta_GC", "dinuc") if c in d.columns]
    if not cols or d.empty:
        return
    for factor in ctx.group_cols:
        fig, axes = plt.subplots(1, len(cols), figsize=(3.6 * len(cols), 3.5))
        for ax, c in zip(np.atleast_1d(axes), cols):
            grouped_box(ax, d, c, factor, title=c, ylab=c)
        fig.suptitle("Acquired-DNA signal by %s (islands, %d genomes; descriptive)"
                     % (factor, d["accession"].nunique()), fontweight="bold")
        save(fig, ctx.outdir, "cmp_amelioration_by_%s" % factor)


# ============================================================================ families (CS-03, CS-04, CS-08, CS-10)
def _strata_note(df, term, others):
    """Which strata of the other factors carry information about ``term`` (CS-03: e.g. location is estimable
    mainly within one species), derived from the data."""
    if not others:
        return "unrestricted permutations"
    parts = []
    for k, sub in df.groupby(list(others)):
        k = k if isinstance(k, tuple) else (k,)
        vc = sub[term].value_counts().sort_index()
        if len(vc) > 1:
            parts.append("%s: %s" % ("|".join(map(str, k)), ", ".join("%s %d" % (a, b) for a, b in vc.items())))
    return ("permuted within %s; strata with >1 %s level: %s" % ("+".join(others), term, "; ".join(parts) or "none"))


def haversine_matrix(lat, lon):
    lat = np.radians(np.asarray(lat, float)); lon = np.radians(np.asarray(lon, float))
    n = len(lat); D = np.zeros((n, n))
    for i in range(n):
        dlat = lat - lat[i]; dlon = lon - lon[i]
        h = np.sin(dlat / 2) ** 2 + np.cos(lat[i]) * np.cos(lat) * np.sin(dlon / 2) ** 2
        D[i] = 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))
    return D


def read_genome_distances(path):
    g = mio.read_tsv(path)
    first = g.columns[0]
    g[first] = g[first].map(mio.norm_acc)
    g = g.set_index(first)
    g.columns = [mio.norm_acc(c) for c in g.columns]
    M = g.apply(pd.to_numeric, errors="coerce")
    if M.isna().any().any():
        raise ValueError(f"{path}: genome distance matrix has missing values")
    return M


def block_family(ctx):
    import cluster_islands as ci
    if ctx.P_raw is None:
        ctx.note("family", "no --family-matrix: family analyses skipped")
        return
    d = ctx.design
    gc = ctx.group_cols
    Pfull, finfo = ci.family_matrix_for(ctx.P_raw, ctx.gt, list(d["accession"]))
    ctx.Pfull = Pfull
    rich = Pfull.sum(axis=1)
    for acc in d["accession"]:
        ctx.flag(acc, "n_families", int(rich.get(acc, 0)))
    nonempty = d[d["accession"].map(rich) > 0].copy()
    zero = d[d["accession"].map(rich) == 0]
    zcount = zero.groupby(gc[0]).size().to_dict() if len(zero) else {}
    ctx.note("family", "%d of %d design genomes carry no island family and are excluded from Jaccard-based tests "
             "(distance between empty sets is undefined; CS-04); by %s: %s"
             % (len(zero), len(d), gc[0], zcount))
    dist_d, nmiss = complete_rows(nonempty, gc)
    if nmiss:
        ctx.note("family", f"{nmiss} genome(s) without values in {gc} left out of the distance tests")
    dist_d, small = drop_small_levels(dist_d, gc)
    if small:
        ctx.note("family", "levels with fewer than %d family-carrying genomes left out of PERMANOVA/PERMDISP: %s"
                 % (MIN_GROUP_N, "; ".join(small)))
    for acc in d["accession"]:
        ctx.flag(acc, "family_distance_tests", "yes" if acc in set(dist_d["accession"]) else
                 ("no (no families)" if rich.get(acc, 0) == 0 else "no (missing or small group)"))
    terms = [f for f in gc if dist_d[f].nunique() >= 2]
    if len(dist_d) >= 4 and terms:
        P = Pfull.loc[dist_d["accession"]].values
        D = stats.jaccard(P)
        design = dist_d[terms].reset_index(drop=True)
        tab = stats.permanova(D, design, terms, strata="other", permutations=ctx.perm, seed=ctx.seed)
        tests = tab[tab["term"].isin(terms)].copy()
        tab["q_BH"] = np.nan
        tab.loc[tests.index, "q_BH"] = stats.bh(tests["p"].values)
        tab["n_genomes"] = len(dist_d)
        tab["n_excluded_no_family"] = len(zero)
        tab["distance"] = "Jaccard (binary presence of island families)"
        tab["model"] = "~ " + " + ".join(terms) + " (marginal SS, adonis2 by='margin')"
        tab["note"] = [(_strata_note(dist_d, t, [o for o in terms if o != t]) if t in terms else "") for t in tab["term"]]
        write_stats(ctx.outdir, "family_permanova", tab)
        drows = []
        for f in terms:
            pdp = stats.permdisp(D, dist_d[f].values, permutations=ctx.perm, seed=ctx.seed)
            drows.append({"factor": f, "test": "PERMDISP (betadisper, centroid)", "F": pdp["F"], "p": pdp["p"],
                          "permutations": pdp["permutations"], "n_genomes": len(dist_d),
                          "mean_distance_to_centroid": "; ".join("%s: %.3f" % (k, v) for k, v in
                                                                 pdp["mean_distance_to_centroid"].items()),
                          "levels_n": "; ".join("%s: %d" % (k, v) for k, v in dist_d[f].value_counts().sort_index().items())})
        dd = pd.DataFrame(drows)
        dd["q_BH"] = stats.bh(dd["p"].values)
        write_stats(ctx.outdir, "family_permdisp", dd)
        coords, w, prop = stats.pcoa(D)
        if coords.shape[1] >= 2:
            fig, ax = plt.subplots(figsize=(5.4, 4.3))
            markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
            g1 = dist_d[gc[0]].values
            g2 = dist_d[gc[1]].values if len(gc) > 1 else np.array([""] * len(dist_d))
            for si, s in enumerate(sorted(set(g1))):
                for li, l in enumerate(sorted(set(g2))):
                    m = (g1 == s) & (g2 == l)
                    if m.any():
                        ax.scatter(coords[m, 0], coords[m, 1], s=40, color=CYCLE[si % len(CYCLE)],
                                   marker=markers[li % len(markers)], edgecolor=C["dark"], linewidth=0.4,
                                   label=("%s | %s" % (s, l)).strip(" |"))
            neg = float(-w[w < 0].sum() / np.abs(w).sum()) if np.abs(w).sum() > 0 else 0.0
            ax.set_xlabel("PCoA1 (%.0f%%)" % (100 * prop[0])); ax.set_ylabel("PCoA2 (%.0f%%)" % (100 * prop[1]))
            pt = tab.set_index("term")
            ax.set_title("Island-family content (Jaccard PCoA), %d genomes\n%d island-free genomes not shown; %s"
                         % (len(dist_d), len(zero), "; ".join("%s|others p=%s" % (t, fmt_p(pt.loc[t, "p"]))
                                                               for t in terms))
                         + ("; negative eigenvalues %.1f%%" % (100 * neg) if neg > 0 else ""), fontsize=8)
            ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")
            save(fig, ctx.outdir, "cmp_family_pcoa")
        block_distance_decay(ctx, dist_d, D)
    else:
        ctx.note("family", f"{len(dist_d)} family-carrying genome(s) with testable groups: PERMANOVA not run")
    block_family_sharing(ctx, nonempty)
    block_family_diversity(ctx, Pfull)


def block_distance_decay(ctx, dist_d, D):
    if not {"lat", "lon"}.issubset(dist_d.columns):
        ctx.note("distance_decay", "no lat/lon columns in the metadata: distance-decay Mantel not run (location is "
                                   "tested by the PERMANOVA term; CS-10)")
        return
    sub = dist_d.assign(_lat=pd.to_numeric(dist_d["lat"], errors="coerce"),
                        _lon=pd.to_numeric(dist_d["lon"], errors="coerce"))
    ok = sub["_lat"].notna() & sub["_lon"].notna()
    if (~ok).any():
        ctx.note("distance_decay", f"{int((~ok).sum())} genome(s) without lat/lon left out")
    idx = np.where(ok.values)[0]
    sub = sub[ok]
    n_sites = len(set(zip(sub["_lat"].round(6), sub["_lon"].round(6))))
    G = haversine_matrix(sub["_lat"].values, sub["_lon"].values)
    Dj = D[np.ix_(idx, idx)]
    n_dist = len(np.unique(np.round(G[np.triu_indices(len(G), 1)], 3)))
    if n_sites <= 3:
        ctx.note("distance_decay", "only %d distinct sampling sites (%d distinct geographic distances): a Mantel test "
                 "would be a site contrast confounded with the other factors, not distance-decay; not run "
                 "(the location term of family_permanova.tsv tests location conditional on the others) (CS-10)"
                 % (n_sites, n_dist))
        return
    rows = []
    r = stats.mantel(Dj, G, permutations=ctx.perm, alternative="greater", seed=ctx.seed)
    rows.append({"test": "Mantel, island-family Jaccard vs geographic km (one-sided, r > 0)", "r": r["r"],
                 "p": r["p"], "permutations": r["permutations"], "n_genomes": len(sub), "n_sites": n_sites,
                 "n_distinct_distances": n_dist, "partial_on": ""})
    if ctx.gdist is None:
        ctx.note("distance_decay", "no --genome-distances: partial Mantel (controlling relatedness) not run")
    else:
        miss = [a for a in sub["accession"] if a not in ctx.gdist.index]
        if miss:
            ctx.note("distance_decay", f"partial Mantel skipped: {len(miss)} genome(s) missing from the genome "
                     f"distance matrix {miss[:5]}")
        else:
            Dc = ctx.gdist.loc[list(sub["accession"]), list(sub["accession"])].values.astype(float)
            rp = stats.mantel(Dj, G, permutations=ctx.perm, alternative="greater", partial=Dc, seed=ctx.seed)
            rows.append({"test": "partial Mantel, controlling genome distance (one-sided)", "r": rp["r"],
                         "p": rp["p"], "permutations": rp["permutations"], "n_genomes": len(sub),
                         "n_sites": n_sites, "n_distinct_distances": n_dist, "partial_on": "genome distance"})
    out = pd.DataFrame(rows)
    out["q_BH"] = stats.bh(out["p"].values)
    write_stats(ctx.outdir, "distance_decay_mantel", out)
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    iu = np.triu_indices(len(G), 1)
    ax.scatter(G[iu], Dj[iu], s=10, color=C["teal"], alpha=0.5)
    ax.set_xlabel("geographic distance (km)"); ax.set_ylabel("island-family Jaccard dissimilarity")
    ax.set_title("Distance-decay (%d sites; one-sided Mantel r=%.2f, p=%s)" % (n_sites, r["r"], fmt_p(r["p"])))
    save(fig, ctx.outdir, "cmp_distance_decay")


def _span_count(Pm, labels, multi_idx):
    """Number of multi-genome families whose carriers span >= 2 label levels."""
    n = 0
    for k in multi_idx:
        if len(set(labels[Pm[:, k] > 0])) >= 2:
            n += 1
    return n


def block_family_sharing(ctx, nonempty):
    Pfull = ctx.Pfull
    gc = ctx.group_cols
    P = Pfull.loc[nonempty["accession"]]
    if P.shape[1] == 0:
        return
    Pm = P.values
    n_g = Pm.sum(axis=0)
    cls = pd.DataFrame({"family_id": P.columns, "n_genomes": n_g.astype(int)})
    if ctx.fam_sizes is not None:
        cls["n_islands"] = cls["family_id"].map(ctx.fam_sizes).fillna(0).astype(int)
    multi_idx = np.where(n_g >= 2)[0]
    null_rows = []
    for f in gc:
        lab = nonempty[f].astype(str).str.strip().values
        known = lab != ""                                   # a missing value is not a level (never 'cross-group')
        lv = [";".join(sorted(set(lab[(Pm[:, k] > 0) & known]))) for k in range(Pm.shape[1])]
        span = np.array([len(set(lab[(Pm[:, k] > 0) & known])) for k in range(Pm.shape[1])])
        cls["scope_%s" % f] = np.where(n_g == 1, "singleton (1 genome)",
                                       np.where(span >= 2, "cross-%s" % f, "single-%s" % f))
        cls["%s_levels" % f] = lv
        others = ctx.others(f)
        sub, nmiss = complete_rows(nonempty, [f] + others)
        if len(multi_idx) == 0 or sub[f].nunique() < 2:
            continue
        rows_idx = [list(nonempty["accession"]).index(a) for a in sub["accession"]]
        Ps = Pm[rows_idx]
        mi = np.where(Ps.sum(axis=0) >= 2)[0]
        units = sub[["accession", f] + others].reset_index(drop=True)
        units["_k"] = strata_codes(units, others)
        vals = []

        def stat(u, Ps=Ps, mi=mi, f=f):
            v = float(_span_count(Ps, u[f].astype(str).values, mi))
            vals.append(v)
            return v

        kw = dict(strata_col="_k" if others else None, permutations=ctx.perm, seed=ctx.seed)
        lo = stats.genome_permutation_test(units, "accession", f, stat, alternative="less", **kw)
        null = np.array(vals[1:])
        obs = vals[0]
        p_hi = (np.sum(null >= obs - 1e-12) + 1) / (len(null) + 1)
        null_rows.append({"factor": f, "n_multi_genome_families": len(mi), "observed_cross": int(obs),
                          "null_mean_cross": float(null.mean()), "null_2.5pct": float(np.percentile(null, 2.5)),
                          "null_97.5pct": float(np.percentile(null, 97.5)),
                          "p_fewer_cross_than_null": lo["p"], "p_more_cross_than_null": float(p_hi),
                          "p_two_sided": float(min(1.0, 2 * min(lo["p"], p_hi))), "permutations": lo["permutations"],
                          "strata": "+".join(others) or "none", "n_genomes": len(sub),
                          "unit": "family-carrying genomes; labels permuted among genomes within strata"})
    write_stats(ctx.outdir, "family_sharing_classification", cls)
    if null_rows:
        nr = pd.DataFrame(null_rows)
        nr["q_BH"] = stats.bh(nr["p_two_sided"].values)
        write_stats(ctx.outdir, "family_sharing_null", nr)
    # constrained layout reserves room for the figure title above the two-line panel titles (they overlapped)
    fig, axes = plt.subplots(1, len(gc), figsize=(3.8 * len(gc), 3.4), layout="constrained")
    for ax, f in zip(np.atleast_1d(axes), gc):
        order = ["singleton (1 genome)", "single-%s" % f, "cross-%s" % f]
        vc = cls["scope_%s" % f].value_counts().reindex(order, fill_value=0)
        ax.bar(range(3), vc.values, color=[C["grey"], C["blue"], C["red"]])
        ax.set_xticks(range(3)); ax.set_xticklabels(order, rotation=15, ha="right", fontsize=7)
        ttl = "families by %s scope" % f
        m = [r for r in null_rows if r["factor"] == f]
        if m:
            ttl += "\ncross: %d obs vs %.1f expected (p=%s)" % (m[0]["observed_cross"], m[0]["null_mean_cross"],
                                                                fmt_p(m[0]["p_two_sided"]))
        ax.set_title(ttl, fontsize=8); ax.set_ylabel("island families")
    fig.suptitle("Island-family sharing within vs between groups", fontweight="bold")
    save(fig, ctx.outdir, "cmp_family_sharing")
    # presence/absence heatmap of multi-genome families (genomes carrying >= 1 of them)
    if len(multi_idx) >= 2:
        sub = Pm[:, multi_idx]
        keep = sub.sum(axis=1) > 0
        accs = list(nonempty["accession"][keep])
        sub = sub[keep]
        if len(accs) >= 2:
            from scipy.cluster.hierarchy import linkage, leaves_list
            from scipy.spatial.distance import squareform
            go = leaves_list(linkage(squareform(stats.jaccard(sub), checks=False), method="average")) \
                if len(accs) >= 3 else list(range(len(accs)))
            fo = leaves_list(linkage(squareform(stats.jaccard(sub.T), checks=False), method="average")) \
                if sub.shape[1] >= 3 else list(range(sub.shape[1]))
            mat = sub[np.ix_(list(go), list(fo))].T
            labs = nonempty.set_index("accession").loc[accs]
            fig, ax = plt.subplots(figsize=(0.28 * len(accs) + 3, 0.18 * len(fo) + 2.5))
            ax.imshow(mat, aspect="auto", cmap="Greys", interpolation="nearest")
            ax.set_yticks([]); ax.set_ylabel("island families in >= 2 genomes")
            ax.set_xticks(range(len(go)))
            ax.set_xticklabels([" | ".join([accs[g]] + [str(labs.iloc[g][c]) for c in gc]) for g in go],
                               rotation=90, fontsize=6)
            ax.set_title("Shared island families (%d genomes carrying one; %d genomes without)"
                         % (len(accs), len(ctx.design) - len(accs)))
            save(fig, ctx.outdir, "cmp_family_presence_absence_heatmap")


def block_family_diversity(ctx, Pfull):
    d = ctx.design.copy()
    d["family_richness"] = d["accession"].map(Pfull.sum(axis=1)).fillna(0).astype(int)
    for f in ctx.group_cols:
        fig, ax = plt.subplots(figsize=(4.6, 3.4))
        grouped_box(ax, d, "family_richness", f, title="island-family richness by %s (all genomes; descriptive)" % f,
                    ylab="distinct families / genome")
        save(fig, ctx.outdir, "cmp_richness_by_%s" % f)
    f = ctx.group_cols[0]
    rng = np.random.default_rng(ctx.seed)
    P = Pfull.loc[d["accession"]].values
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for si, s in enumerate(sorted(d[f].unique())):
        idx = np.where(d[f].values == s)[0]
        if len(idx) < 2:
            continue
        xs = list(range(1, len(idx) + 1))
        ys = [np.mean([(P[rng.choice(idx, k, replace=False)].sum(axis=0) > 0).sum() for _ in range(50)]) for k in xs]
        ax.plot(xs, ys, marker="o", ms=3, color=CYCLE[si % len(CYCLE)], label="%s (n=%d)" % (s, len(idx)))
    ax.set_xlabel("genomes sampled (island-free genomes included)"); ax.set_ylabel("distinct island families")
    ax.set_title("Island-family accumulation by %s" % f); ax.legend()
    save(fig, ctx.outdir, "cmp_rarefaction_by_%s" % f)


# ============================================================================ island vs genome distance (CS-09)
def pooled_within_r(blocks):
    num = sx = sy = 0.0
    for gd, idist in blocks:
        iu = np.triu_indices(len(gd), 1)
        x, y = gd[iu], idist[iu]
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok] - x[ok].mean(), y[ok] - y[ok].mean()
        num += float(x @ y); sx += float(x @ x); sy += float(y @ y)
    return num / math.sqrt(sx * sy) if sx > 0 and sy > 0 else math.nan


def stratified_mantel(blocks, permutations=999, seed=0):
    """Pooled within-family correlation of genome distance and island distance; one-sided permutation test that
    permutes genome labels within each family (rows/columns of each family's island-distance matrix)."""
    obs = pooled_within_r(blocks)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(permutations):
        pb = []
        for gd, idist in blocks:
            pi = rng.permutation(len(gd))
            pb.append((gd, idist[np.ix_(pi, pi)]))
        if pooled_within_r(pb) >= obs - 1e-12:
            ge += 1
    return obs, (ge + 1) / (permutations + 1)


def block_island_vs_genome_distance(ctx):
    if ctx.wani is None or ctx.gdist is None:
        ctx.note("distance", "needs --within-family-ani and --genome-distances; island-vs-genome distance skipped")
        return
    w = ctx.wani
    need = {"island_uid_a", "island_uid_b", "accession_a", "accession_b", "ANI", "family_id"}
    if not need.issubset(w.columns):
        raise ValueError("within-family ANI table lacks %s (written by the fixed cluster_islands.py; tables keyed "
                         "by bare island_id carry wrong accessions, CS-00): re-run clustering"
                         % sorted(need - set(w.columns)))
    w = w.copy()
    w["ANI"] = pd.to_numeric(w["ANI"], errors="coerce")
    for c in ("accession_a", "accession_b"):
        w[c] = w[c].map(mio.norm_acc)
    design_accs = set(ctx.design["accession"])
    n_all = len(w)
    w = w[(w["accession_a"] != w["accession_b"]) & w["accession_a"].isin(design_accs)
          & w["accession_b"].isin(design_accs)]
    miss_g = sorted((set(w["accession_a"]) | set(w["accession_b"])) - set(ctx.gdist.index))
    if miss_g:
        ctx.note("distance", f"{len(miss_g)} genome(s) missing from the genome distance matrix; their pairs are left "
                 f"out: {miss_g[:5]}")
        w = w[w["accession_a"].isin(ctx.gdist.index) & w["accession_b"].isin(ctx.gdist.index)]
    n_noani = int(w["ANI"].isna().sum())
    w = w[w["ANI"].notna()]
    ctx.note("distance", f"{len(w)} within-family island pairs in different design genomes with ANI used "
             f"({n_all} pairs in the table; {n_noani} without a skani value)")
    if len(w) < 3:
        return
    w["idist"] = 100.0 - w["ANI"]
    w["gdist"] = [float(ctx.gdist.loc[a, b]) for a, b in zip(w["accession_a"], w["accession_b"])]
    sp = ctx.design.set_index("accession")[ctx.group_cols[0]]
    w["same_" + ctx.group_cols[0]] = [sp.get(a) == sp.get(b) for a, b in zip(w["accession_a"], w["accession_b"])]
    rows, blocks = [], []
    for fid, sub in w.groupby("family_id"):
        g = (sub.assign(pair=[tuple(sorted(x)) for x in zip(sub.accession_a, sub.accession_b)])
             .groupby("pair")["idist"].mean())                # multi-copy genomes: mean over island pairs
        accs = sorted({a for p in g.index for a in p})
        m = len(accs)
        if m < 3:
            continue
        ix = {a: i for i, a in enumerate(accs)}
        Di = np.full((m, m), np.nan); np.fill_diagonal(Di, 0.0)
        for (a, b), v in g.items():
            Di[ix[a], ix[b]] = Di[ix[b], ix[a]] = v
        Dg = ctx.gdist.loc[accs, accs].values.astype(float)
        complete = bool(np.isfinite(Di).all())
        blocks.append((Dg, Di))
        row = {"family_id": fid, "test": "Mantel, island distance (100-ANI) vs genome distance (one-sided, r > 0)",
               "n_genomes": m, "n_genome_pairs": int(np.isfinite(Di[np.triu_indices(m, 1)]).sum()),
               "complete_pairs": "yes" if complete else "no", "r": math.nan, "p": math.nan,
               "min_attainable_p": max(1.0 / math.factorial(m), 1.0 / (ctx.perm + 1)), "note": ""}
        if not complete:
            row["note"] = "not every genome pair has an ANI; per-family Mantel not run (no imputation)"
        elif m < 4:
            row["note"] = "fewer than 4 genomes: per-family Mantel not run"
        else:
            r = stats.mantel(Dg, Di, permutations=ctx.perm, alternative="greater", seed=ctx.seed)
            row.update({"r": r["r"], "p": r["p"]})
        rows.append(row)
    if blocks:
        r, p = stratified_mantel(blocks, ctx.perm, ctx.seed)
        rows.append({"family_id": "ALL (pooled within-family)", "test": "within-family r, genomes permuted within "
                     "families (one-sided, r > 0)", "n_genomes": int(sum(len(b[0]) for b in blocks)),
                     "n_genome_pairs": int(sum(np.isfinite(b[1][np.triu_indices(len(b[1]), 1)]).sum() for b in blocks)),
                     "complete_pairs": "", "r": r, "p": p, "min_attainable_p": 1.0 / (ctx.perm + 1),
                     "note": "%d families with >= 3 genomes" % len(blocks)})
    if rows:
        out = pd.DataFrame(rows)
        out["q_BH"] = stats.bh(out["p"].values)
        write_stats(ctx.outdir, "island_vs_genome_distance", out)
    same = w["same_" + ctx.group_cols[0]].values
    fig, ax = plt.subplots(figsize=(4.9, 3.7))
    ax.scatter(w["gdist"][same], w["ANI"][same], s=14, color=C["blue"], alpha=0.6, label="same %s" % ctx.group_cols[0])
    ax.scatter(w["gdist"][~same], w["ANI"][~same], s=16, color=C["red"], alpha=0.7, marker="^",
               label="different %s" % ctx.group_cols[0])
    ax.set_xlabel("host genome distance"); ax.set_ylabel("island ANI (%)")
    ttl = "Island ANI vs host genome distance\n(%d within-family pairs, %d families)" % (len(w), w["family_id"].nunique())
    if blocks:
        ttl += "; pooled within-family r=%.2f, p=%s" % (r, fmt_p(p))
    ax.set_title(ttl, fontsize=8); ax.legend(fontsize=7)
    save(fig, ctx.outdir, "cmp_island_ani_vs_genome_distance")


# ============================================================================ occupancy (descriptive)
def block_occupancy(ctx):
    pa = read_tsv_opt(os.path.join(ctx.args.results, "island_presence_absence.tsv"))
    if pa is None:
        return
    if "accession" not in pa.columns or "n_island_absent" not in pa.columns:
        ctx.note("occupancy", "island_presence_absence.tsv lacks accession/n_island_absent; figure skipped")
        return
    pa = pa.copy()
    pa["accession"] = pa["accession"].map(mio.norm_acc)
    d = pa.merge(ctx.design[["accession"] + ctx.group_cols], on="accession", how="inner")
    d["n_island_absent"] = pd.to_numeric(d["n_island_absent"], errors="coerce")
    for factor in ctx.group_cols:
        fig, ax = plt.subplots(figsize=(4.6, 3.4))
        grouped_box(ax, d.dropna(subset=["n_island_absent"]), "n_island_absent", factor,
                    title="reference genomes with an empty site, per island, by %s (descriptive)" % factor,
                    ylab="references lacking the island")
        save(fig, ctx.outdir, "cmp_occupancy_by_%s" % factor)


# ============================================================================ MGE classes
MGE_UNTESTED = ("unclassified",)
MGE_PROVISIONAL = ("plasmid_score_only",)


def attach_mge_classes(calls, path):
    """Replace island_calls' mge_class by the MGE leaf's island_mge_classification.tsv, keyed by island_uid.

    Every called island needs a class (a stale table is an error for the MGE block); classified islands that are
    not called (e.g. failed qc_pass) are ignored. Returns (calls, note).
    """
    m = mio.read_tsv(path)
    if "mge_class" not in m.columns:
        raise ValueError(f"{path}: no mge_class column")
    if "accession" in m.columns and "island_id" in m.columns:
        m["accession"] = m["accession"].map(mio.norm_acc)
        m = keys.add_uid(m)
    elif "island_uid" not in m.columns:
        raise ValueError(f"{path}: needs island_uid (or accession and island_id)")
    keys.assert_unique(m["island_uid"], f"island_uid in {path}")
    cls = dict(zip(m["island_uid"], m["mge_class"].astype(str).str.strip()))
    missing = sorted(set(calls["island_uid"]) - set(cls))
    if missing:
        raise ValueError(f"{path}: {len(missing)} called island(s) have no MGE class, e.g. {missing[:5]} (stale "
                         "classification? rerun the MGE step)")
    out = calls.copy()
    new = out["island_uid"].map(cls)
    note = f"mge_class from {os.path.basename(path)} (keyed by island_uid)"
    if "mge_class" in out.columns:
        n_diff = int((out["mge_class"].astype(str).str.strip() != new).sum())
        note += f"; replaces the island_calls.tsv column ({n_diff} island(s) differ)"
    extra = len(set(cls) - set(calls["island_uid"]))
    if extra:
        note += f"; {extra} classified island(s) not in the calls ignored"
    out["mge_class"] = new
    return out, note


# ============================================================================ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="results directory of collect_islands.py")
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genome-table", default="", help="island_summary_per_genome.tsv [<results>/...]")
    ap.add_argument("--group-cols", default=",".join(DEFAULT_GROUP_COLS))
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--family-matrix", default="")
    ap.add_argument("--families", default="", help="island_families.tsv (distinct families next to counts)")
    ap.add_argument("--within-family-ani", default="")
    ap.add_argument("--genome-distances", default="")
    ap.add_argument("--curated-cargo", default="")
    ap.add_argument("--mge-classification", default="",
                    help="island_mge_classification.tsv [<results>/island_mge_analysis/...]; without it the mge_class "
                         "column of island_calls.tsv is used (pre-contract runs)")
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--svg-paths", action="store_true")
    args = ap.parse_args(argv)
    if args.perm < 99:
        raise UsageError("--perm must be >= 99")
    os.makedirs(os.path.join(args.outdir, "stats"), exist_ok=True)
    clean_stale(args.outdir)
    set_style(args.svg_paths)
    ctx = Ctx(args)
    gt_path = args.genome_table or os.path.join(args.results, "island_summary_per_genome.tsv")
    ctx.design, ctx.gt, ctx.info = load_design(gt_path, args.metadata, ctx.group_cols, args.allow_missing_metadata,
                                               os.path.join(args.outdir, "metadata_join_report.tsv"))
    if len(ctx.design) < 3:
        raise mstatus.NotApplicable(f"only {len(ctx.design)} analysed genome(s) with metadata")
    R = args.results
    calls = read_tsv_opt(os.path.join(R, "island_calls.tsv"))
    if calls is not None:
        calls["accession"] = calls["accession"].map(mio.norm_acc)
        if "qc_pass" in calls.columns:
            fail = ~calls["qc_pass"].astype(str).str.strip().str.lower().isin(["1", "yes", "true", "y", "pass", ""])
            if fail.any():
                print(f"NOTE: {int(fail.sum())} island(s) with qc_pass != 1 in island_calls.tsv left out",
                      file=sys.stderr)
                calls = calls[~fail].copy()
        calls = keys.add_uid(calls)
        keys.assert_unique(calls["island_uid"], "island_uid in island_calls.tsv")
        bad = sorted(set(calls["accession"]) - set(ctx.gt["accession"]))
        if bad:
            raise ValueError(f"island_calls.tsv has islands of {len(bad)} genome(s) not in the genome table: {bad[:5]}")
        nis = ctx.design.set_index("accession")["n_islands"]
        cnt = calls.groupby("accession").size()
        mism = [a for a in nis.index if int(cnt.get(a, 0)) != int(nis[a])]
        if mism:
            raise ValueError(f"island_calls.tsv and the genome table disagree on the island count of {len(mism)} "
                             f"genome(s), e.g. {mism[:5]}")
    ctx.mge_error = None
    mpath = args.mge_classification or os.path.join(R, "island_mge_analysis", "island_mge_classification.tsv")
    if calls is not None and os.path.isfile(mpath):
        try:
            calls, mnote = attach_mge_classes(calls, mpath)
            ctx.note("mge_class", mnote)
        except ValueError as e:
            ctx.mge_error = str(e)
    elif args.mge_classification:
        raise UsageError(f"--mge-classification {args.mge_classification!r} not found")
    elif calls is not None and "mge_class" in calls.columns:
        ctx.note("mge_class", "no island_mge_classification.tsv: mge_class taken from island_calls.tsv (pre-contract "
                              "run; legacy class values)")
    ctx.calls = calls
    ctx.genes = read_tsv_opt(os.path.join(R, "island_genes.tsv"))
    ctx.curated = read_tsv_opt(args.curated_cargo)
    import cluster_islands as ci
    ctx.P_raw = ci.read_family_matrix(args.family_matrix) if args.family_matrix else None
    ctx.fam_of, ctx.fam_sizes = None, None
    if args.families:
        fams = ci.read_island_families(args.families)
        ctx.fam_of = dict(zip(fams["island_uid"], fams["family_id"]))
        ctx.fam_sizes = fams.groupby("family_id").size().to_dict()
    ctx.gdist = read_genome_distances(args.genome_distances) if args.genome_distances else None
    ctx.wani = read_tsv_opt(args.within_family_ani)
    ctx.Pfull = None
    ctx.load_tests = None
    print("Comparative analysis -> %s (perm=%d, groups=%s)" % (args.outdir, args.perm, ",".join(ctx.group_cols)))
    blocks = [
        ("design overview", lambda: block_overview(ctx)),
        ("island load", lambda: block_load(ctx)),
        ("type composition", lambda: block_categorical(ctx, "type_class", "type", "island type")),
        ("source composition", lambda: block_categorical(ctx, "source_class", "source", "caller agreement")),
        ("MGE class composition", lambda: block_categorical(ctx, "mge_class", "mge_class", "island MGE class",
                                                            untested=MGE_UNTESTED, provisional=MGE_PROVISIONAL)),
        ("integration sites", lambda: block_site_heatmap(ctx)),
        ("cargo categories", lambda: block_cargo(ctx)),
        ("amelioration", lambda: block_amelioration(ctx)),
        ("family content", lambda: block_family(ctx)),
        ("island vs genome distance", lambda: block_island_vs_genome_distance(ctx)),
        ("locus occupancy", lambda: block_occupancy(ctx)),
    ]
    failed = []
    for label, fn in blocks:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=UserWarning)
                fn()
        except (mstatus.NotApplicable, UsageError):
            raise
        except Exception as ex:  # reported and turned into exit 1 below; never hidden
            import traceback
            traceback.print_exc()
            failed.append(label)
            ctx.note(label, f"FAILED: {type(ex).__name__}: {ex}")
    uni = ctx.gt[["accession", "status", "n_islands"]].copy()
    uni["in_design"] = uni["accession"].isin(set(ctx.design["accession"])).map({True: "yes", False: "no"})
    uni["reason_not_in_design"] = np.where(
        uni["in_design"] == "yes", "",
        np.where(~uni["status"].isin(mio.ANALYSED_STATUSES), "status " + uni["status"], "no metadata"))
    for key in ("load_model", "n_families", "family_distance_tests"):
        uni[key] = [ctx.universe_flags.get(a, {}).get(key, "") for a in uni["accession"]]
    write_stats(args.outdir, "analysis_universe", uni)
    write_stats(args.outdir, "notes", pd.DataFrame(ctx.notes, columns=["block", "note"]))
    if failed:
        print("ERROR: block(s) failed: %s" % ", ".join(failed), file=sys.stderr)
        return 1
    print("done. figures + stats/ in %s" % args.outdir)
    return 0


def _run():
    try:
        mstatus.run_main(main)
    except UsageError as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_USAGE)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
