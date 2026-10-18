#!/usr/bin/env python3
"""
island_genome_ecology.py

Genome ecology of the mobilome: do host genome traits (genome size, GC, coding density, assembly fragmentation,
completeness) predict how many islands a genome carries, once species and sampling location are held fixed?

Universe and response (EA-07): every analysed genome of the genome table (status ok/no_islands), zero-island
genomes included; the response is n_islands from the genome table (per-class responses from --counts). Counts are
modelled with mi_common.stats.count_glm: Poisson log-link with a log(genome size) offset, dispersion estimated, and
negative binomial only when the boundary-corrected NB-vs-Poisson likelihood-ratio test supports it. Each term is
tested by a drop-one likelihood-ratio test; BH q values are computed over all tests of the output table.

Traits come from the pipeline's own genome table first (genome_length_bp, n_contigs or n_replicons, n50_bp), then from
--meta (GTDB-format columns gc_percentage, coding_density, checkm2_completeness, ...), then from numeric --design
columns; trait_sources.tsv records which column was used. Joins are on the pipeline genome id (EA-06): metadata
keys are matched exactly, then with the GTDB 'RS_'/'GB_' prefix removed, then by GCA/GCF accession (twins), and an
ambiguous match is an error. Genomes without metadata stop the run unless --allow-missing-metadata is given
(contract section 3).

Species and location (EA-08): with --design, the --group-cols (default species,location) enter the model as
covariates. A trait whose multiple correlation with species (--taxon-col) exceeds --max-taxon-r (default 0.8) is a
species marker in this design; it is not fitted and the reason is reported. Zero-variance traits are dropped with a
warning (EA-10). Spearman correlations are descriptive, marginal (not adjusted for species/location), BH-adjusted, and
ratio responses such as islands per Mb are not correlated with their own denominator (EA-09).

Inputs:  --genome-table GT (required)  --counts per_genome_class_counts.tsv  --meta GTDB-format metadata
         --design species/location table (the --compare table)
Outputs (--outdir):
  per_genome_traits.tsv, trait_sources.tsv, trait_screen.tsv, spearman_correlations.tsv,
  count_glm_fits.tsv, count_glm_coefficients.tsv, count_glm_lr_tests.tsv, design_covariates.tsv,
  metadata_join_report.tsv (design),
  metadata_join_report_meta.tsv (--meta), meta_id_matches.tsv, analysis_status.tsv,
  fig_ge_01_islands_vs_genomesize, fig_ge_02_islands_vs_composition, fig_ge_03_count_glm, fig_ge_04_fragmentation
Exit codes: 0 ok; 1 error (including a failed model fit); 2 usage; 3 not applicable (too few genomes, or no trait
can be estimated separately from species/location).

Run:       island_genome_ecology.py --genome-table GT --counts PGCC --design DESIGN --domain A --outdir OUT
Self-test: island_genome_ecology.py --selftest
"""
import argparse
import os
import re
import sys
import tempfile
import warnings

import numpy as np
import pandas as pd
from scipy import stats as ss

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio, keys, stats, status  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401

matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
COL = {"blue": "#0072B2", "green": "#009E73", "orange": "#D55E00", "amber": "#E69F00",
       "purple": "#7E57C2", "grey": "#999999", "dark": "#222222"}
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#7E57C2", "#999999"]
TAG = "[genome ecology]"
DOMAIN_ADJ = {"A": "archaeal", "B": "bacterial", "M": "bacterial (code 4)", "G": "bacterial (code 25)"}
# MGE classifier class 'plasmid_score_only': geNomad plasmid score without plasmid replication/hallmark support. It is a
# provisional class of its own: modelled like any class, flagged in count_glm_fits.tsv, never merged into 'plasmid'.
PROVISIONAL_DEFAULT = "plasmid_score_only"
NON_CLASS_COLS = {"accession", "genome", "genome_id", "total", "n_islands", "islands", "n_total", "island_uid",
                  "island_id", "status", "status_source"}
MISSING_TOKENS = {"", "NA", "N/A", "na", "n/a", "nan", "NaN", "None", "none", "null", "NULL"}

# canonical trait -> (candidate sources in order of preference, transform, label)
TRAITS = {
    "genome_size": ([("genome_table", "genome_length_bp"), ("meta", "genome_size"), ("design", "genome_size")],
                    "log10", "genome size (log10 bp)"),
    "gc_percentage": ([("meta", "gc_percentage"), ("design", "gc_percentage"), ("design", "gc")],
                      None, "GC (%)"),
    "coding_density": ([("meta", "coding_density"), ("design", "coding_density")], None, "coding density"),
    "contig_count": ([("genome_table", "n_contigs"), ("genome_table", "n_replicons"), ("meta", "contig_count"),
                      ("design", "contig_count")], "log10", "contig count (log10)"),
    "completeness": ([("meta", "checkm2_completeness"), ("design", "checkm2_completeness"),
                      ("design", "completeness")], None, "completeness (%)"),
    "n50": ([("genome_table", "n50_bp"), ("meta", "n50_contigs"), ("design", "assembly_N50")], "log10",
            "N50 (log10 bp)"),
}
DEFAULT_TRAITS = "genome_size,gc_percentage,coding_density,contig_count,completeness"
OUTPUT_FILES = ["per_genome_traits.tsv", "trait_sources.tsv", "trait_screen.tsv", "spearman_correlations.tsv",
                "count_glm_fits.tsv", "count_glm_coefficients.tsv", "count_glm_lr_tests.tsv",
                "metadata_join_report.tsv", "metadata_join_report_meta.tsv", "meta_id_matches.tsv",
                "design_covariates.tsv", "analysis_status.tsv",
                # outputs of the pre-2026-10 version
                "nb_glm_islands.tsv", "nb_glm_plasmid.tsv", "nb_glm_virus.tsv"]
OUTPUT_FIGS = ["fig_ge_01_islands_vs_genomesize", "fig_ge_02_islands_vs_composition", "fig_ge_03_count_glm",
               "fig_ge_04_fragmentation", "fig_ge_02_load_vs_GC_coding", "fig_ge_03_nb_coefficients",
               "fig_ge_04_assembly_confound"]


# ------------------------------------------------------------------------------------------------ helpers
def log(msg):
    print(f"{TAG} {msg}", file=sys.stderr, flush=True)


def save_fig(fig, outdir, name):
    """Write <name>.png and <name>.svg atomically (temporary file + rename)."""
    for ext in ("png", "svg"):
        fd, tmp = tempfile.mkstemp(prefix=".tmp_", suffix="." + ext, dir=outdir)
        os.close(fd)
        try:
            fig.savefig(tmp, format=ext)
            os.replace(tmp, os.path.join(outdir, f"{name}.{ext}"))
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
    plt.close(fig)


def clear_outputs(outdir):
    removed = 0
    for f in OUTPUT_FILES + [f"{n}.{e}" for n in OUTPUT_FIGS for e in ("png", "svg")]:
        p = os.path.join(outdir, f)
        if os.path.exists(p):
            os.unlink(p)
            removed += 1
    if removed:
        log(f"removed {removed} output file(s) of a previous run")


def write_status(outdir, info):
    rows = [(k, "" if v is None else str(v)) for k, v in info.items()]
    mio.write_tsv_atomic(pd.DataFrame(rows, columns=["key", "value"]), os.path.join(outdir, "analysis_status.tsv"))


def parse_list(s):
    return [x.strip() for x in str(s or "").split(",") if x.strip()]


def to_num(s):
    s = s.astype(str).str.strip()
    return pd.to_numeric(s.where(~s.isin(MISSING_TOKENS)), errors="coerce")


# ---- genome-id resolution (identical copies in island_marker_sensitivity.py and island_phylo_signal.py;
#      tests/extra/test_shared_helpers.py keeps them in step)
_GTDB_PREFIX = re.compile(r"^(?:RS_|GB_)")
_ASM_RE = re.compile(r"(?<![A-Za-z0-9])GC[AF]_(\d{9})\.(\d+)")


def asm_key(x):
    """Assembly accession key 'digits.version' shared by GCA_/GCF_ twins, or None."""
    m = _ASM_RE.search(str(x))
    return f"{m.group(1)}.{m.group(2)}" if m else None


def resolve_ids(genomes, candidates, what="identifier"):
    """Map pipeline genome ids onto identifiers of another source (metadata keys, tree tip labels).

    Tried in order, each level only for genomes not matched at an earlier level: (1) identical after
    mi_common.io.norm_acc; (2) identical after removing a GTDB 'RS_'/'GB_' prefix; (3) the same assembly accession
    digits.version (GCA_/GCF_ twins). A genome that matches several candidates at its first matching level, or a
    candidate claimed by several genomes, raises ValueError. Returns {genome: (candidate, method)}.
    """
    cand = list(dict.fromkeys(str(c) for c in candidates))
    exact, strip, asm = {}, {}, {}
    for c in cand:
        n = mio.norm_acc(c)
        exact.setdefault(n, []).append(c)
        strip.setdefault(_GTDB_PREFIX.sub("", n), []).append(c)
        k = asm_key(n)
        if k:
            asm.setdefault(k, []).append(c)
    out, amb = {}, []
    for g in genomes:
        gn = mio.norm_acc(g)
        for method, table, key in (("exact", exact, gn), ("gtdb_prefix", strip, _GTDB_PREFIX.sub("", gn)),
                                   ("assembly_accession", asm, asm_key(gn))):
            if not key:
                continue
            hits = table.get(key, [])
            if len(hits) == 1:
                out[g] = (hits[0], method)
                break
            if len(hits) > 1:
                amb.append(f"{g} -> {hits[:3]} ({method})")
                break
    claimed = {}
    for g, (c, _m) in out.items():
        claimed.setdefault(c, []).append(g)
    multi = [f"{c} <- {gs[:3]}" for c, gs in claimed.items() if len(gs) > 1]
    if amb or multi:
        raise ValueError(f"ambiguous {what} matches: " + "; ".join((amb + multi)[:10]))
    return out


def load_meta_resolved(path, key_col, universe, allow_missing, report_path, min_fraction, tag, required=(),
                       what="analysed genome(s)"):
    """Load a metadata table keyed by genome id or GTDB/assembly accession and join it to the analysed genomes.

    The table is validated with mi_common.io.load_metadata (CRLF, empty or duplicated keys, required columns), its
    keys are resolved to genome ids with resolve_ids(), and the re-keyed table is joined with
    load_metadata(universe=...) so the contract rules (stop on missing genomes unless allow_missing, join report)
    apply unchanged. Metadata rows that match no genome stay in the re-keyed table under their own key (which cannot
    equal a genome id: that would have been an exact match), so the join summary and report list them as 'not in the
    analysed set'. Fewer than min_fraction of the genomes matched is an error even with allow_missing.
    Returns (table keyed by 'accession' = genome id, JoinReport, matches DataFrame, full validated table).
    """
    md, _ = mio.load_metadata(path, universe=None, key=key_col, required=required)
    try:
        m = resolve_ids(universe, md[key_col], what=f"{os.path.basename(path)} key")
    except ValueError as e:
        raise SystemExit(f"ERROR: {e}")
    rows = md.set_index(key_col)
    keep = [g for g in universe if g in m]
    sub = rows.loc[[m[g][0] for g in keep]].reset_index()
    sub = sub.rename(columns={key_col: "meta_key"})
    if "accession" in sub.columns:
        sub = sub.rename(columns={"accession": "meta_accession"})
    sub.insert(0, "accession", keep)
    sub["meta_match"] = [m[g][1] for g in keep]
    used_keys = {m[g][0] for g in keep}
    rest = rows.loc[[k for k in rows.index if k not in used_keys]].reset_index()
    rest = rest.rename(columns={key_col: "meta_key"})
    if "accession" in rest.columns:
        rest = rest.rename(columns={"accession": "meta_accession"})
    rest.insert(0, "accession", rest["meta_key"])
    rest["meta_match"] = ""
    sub = pd.concat([sub, rest], ignore_index=True)
    tmpd = tempfile.mkdtemp(prefix="meta_join_")
    tmp = os.path.join(tmpd, os.path.basename(path) + ".rekeyed.tsv")
    try:
        mio.write_tsv_atomic(sub, tmp)
        md2, rep = mio.load_metadata(tmp, universe=list(universe), key="accession", allow_missing=allow_missing,
                                     report_path=report_path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
        os.rmdir(tmpd)
    n_u = len(set(universe))
    frac = len(rep.matched) / n_u if n_u else 0.0
    log(f"{tag}: {len(rep.matched)} of {n_u} {what} matched in {path} "
        f"({len(md) - len(rep.matched)} metadata row(s) unused)")
    if frac < min_fraction:
        raise SystemExit(f"ERROR: only {len(rep.matched)} of {n_u} {what} ({frac:.0%}) matched {path} "
                         f"(--min-match-fraction {min_fraction}); check that its key column {key_col!r} holds the "
                         "pipeline genome ids or GTDB/assembly accessions")
    matches = pd.DataFrame([(g, m[g][0], m[g][1]) for g in keep], columns=["accession", "meta_key", "match_method"])
    return md2, rep, matches, md


def load_universe(path):
    try:
        gt = mio.load_genome_table(path)
    except (ValueError, OSError) as e:
        raise SystemExit(f"ERROR: --genome-table: {e}")
    ana = mio.analysed_genomes(gt)
    log(f"genome table: {len(gt)} genome(s); {len(ana)} analysed (status ok/no_islands), "
        f"{len(gt) - len(ana)} excluded by status")
    return gt, ana


def class_columns(ct, path):
    """Class-count columns of a per-genome class table (identical copies in island_mge_cooccurrence.py,
    island_genome_ecology.py and island_phylo_signal.py): numeric columns other than ids and totals. A numeric column
    equal to the row sum of the other count columns (e.g. 'total', 'n_classified') is a total, not a class."""
    cand = [c for c in ct.columns if c not in NON_CLASS_COLS]
    if not len(ct):                      # header-only table (no classified island anywhere): every column is a class
        return cand
    numeric = set(mio.numeric_columns(ct[cand])) if cand else set()
    ignored = [c for c in cand if c not in numeric]
    if ignored:
        status.warn(f"{path}: ignoring non-numeric column(s) {ignored}")
    labels = [c for c in cand if c in numeric]
    vals = pd.DataFrame({c: pd.to_numeric(ct[c].replace("", np.nan), errors="coerce") for c in labels})
    totals = [c for c in labels if len(labels) > 2 and vals[c].notna().all() and vals[c].sum() > 0
              and np.allclose(vals[c], vals[[x for x in labels if x != c]].sum(axis=1))]
    if totals:
        status.warn(f"{path}: column(s) {totals} equal the sum of the other count columns and are treated as totals, "
                    "not classes")
    return [c for c in labels if c not in totals]


def load_class_counts(path, universe, n_islands, exclude):
    """Per-class counts on the analysed universe; zero-island genomes absent from the table get zeros, genomes with
    islands but no row get NaN (class labels unknown)."""
    ct = mio.read_tsv(path)
    if "accession" not in ct.columns:
        raise SystemExit(f"ERROR: {path}: no 'accession' column")
    ct["accession"] = ct["accession"].map(mio.norm_acc)
    keys.assert_unique(ct["accession"], f"genome accession in {os.path.basename(path)}")
    labels = class_columns(ct, path)
    if "n_islands" not in ct.columns:
        log(f"{os.path.basename(path)} has no n_islands column (written before the MGE classifier fix): class labels "
            "are used as given; in such tables 'plasmid' can include geNomad-score-only calls (MC-06)")
    for c in labels:
        ct[c] = to_num(ct[c])
    extra = sorted(set(ct["accession"]) - set(universe))
    if extra:
        status.warn(f"{len(extra)} genome(s) in {path} are not analysed genomes and are ignored: "
                    + ", ".join(extra[:20]) + (" ..." if len(extra) > 20 else ""))
    out = pd.DataFrame({"accession": list(universe)}).merge(ct[["accession"] + labels], on="accession", how="left")
    nisl = out["accession"].map(n_islands)
    zero = out[labels].isna().all(axis=1) & nisl.eq(0)
    out.loc[zero, labels] = 0
    unk = out[labels].isna().all(axis=1)
    if unk.any():
        status.warn(f"{int(unk.sum())} analysed genome(s) have islands but no class counts; they are excluded from "
                    "per-class models: " + ", ".join(out.loc[unk, "accession"].head(20)))
    return out, [c for c in labels if c not in exclude]


def r_with(x, factors_df):
    """Multiple correlation of a numeric vector with categorical factor(s) (sqrt of the OLS R^2 on dummies)."""
    ok = np.isfinite(x) & factors_df.notna().all(axis=1).values
    if ok.sum() < 3:
        return np.nan
    y = x[ok]
    X = pd.get_dummies(factors_df[ok].astype(str), drop_first=True).astype(float).values
    X = np.column_stack([np.ones(len(y)), X])
    if X.shape[1] == 1 or np.var(y) == 0:
        return np.nan if np.var(y) == 0 else 0.0
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r2 = 1 - np.sum((y - X @ beta) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(np.sqrt(max(0.0, min(1.0, r2))))


PRETTY_TERM = re.compile(r'^(?:C\(Q\("(?P<c>[^"]+)"\)\)\[T\.(?P<lv>.+)\]|Q\("(?P<n>[^"]+)"\))$')


def pretty_term(t):
    m = PRETTY_TERM.match(t)
    if not m:
        return t, ""
    if m.group("c"):
        return m.group("c"), m.group("lv")
    return m.group("n"), ""


# ------------------------------------------------------------------------------------------------ analysis
def run(args):
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    clear_outputs(outdir)
    dom = DOMAIN_ADJ[args.domain]
    info = {"script": "island_genome_ecology.py", "status": "", "reason": "", "domain": args.domain}
    exclude = parse_list(args.exclude_classes)
    group_cols = parse_list(args.group_cols) if args.design else []
    taxon_col = args.taxon_col or (group_cols[0] if group_cols else "")
    if args.design and taxon_col and taxon_col not in group_cols:
        group_cols = [taxon_col] + group_cols

    gt, ana = load_universe(args.genome_table)
    uni = list(ana["accession"])
    g = ana[["accession", "n_islands"]].copy().reset_index(drop=True)
    info.update({"genomes_in_table": len(gt), "genomes_analysed": len(ana),
                 "genomes_excluded_by_status": len(gt) - len(ana),
                 "zero_island_genomes": int((g["n_islands"] == 0).sum())})

    # ---- sources
    src = {"genome_table": ana.set_index("accession")}
    if args.meta:
        md, _rep, matches, _full = load_meta_resolved(args.meta, args.meta_key, uni, args.allow_missing_metadata,
                                               os.path.join(outdir, "metadata_join_report_meta.tsv"),
                                               args.min_match_fraction, "--meta")
        mio.write_tsv_atomic(matches, os.path.join(outdir, "meta_id_matches.tsv"))
        src["meta"] = md.set_index("accession")
    design = None
    if args.design:
        design, _drep = mio.load_metadata(args.design, universe=uni, key="accession", required=group_cols,
                                          allow_missing=args.allow_missing_metadata,
                                          report_path=os.path.join(outdir, "metadata_join_report.tsv"))
        num = [c for c in group_cols if c in mio.numeric_columns(design[[c]])]
        if num:
            raise SystemExit(f"ERROR: --group-cols {num} parse as numbers; numeric columns are covariates, not "
                             "grouping factors (contract section 3)")
        design = design.set_index("accession")
        src["design"] = design
        cov_rows = []
        for c in list(group_cols):
            v = g["accession"].map(design[c]).astype(object)
            g[c] = v.where(~v.astype(str).isin(MISSING_TOKENS))
            n_lv, n_g = int(g[c].nunique()), int(g[c].notna().sum())
            limit = max(2, n_g // 5)
            freq = g[c].value_counts()
            order = sorted(freq.index, key=lambda lv: (-freq[lv], str(lv)))
            # the most frequent level is the reference, so a rare level (e.g. one genome without islands) cannot make
            # every contrast degenerate; levels with < 3 genomes are reported
            g[c] = pd.Categorical(g[c], categories=order)
            row = {"covariate": c, "levels": n_lv, "genomes_with_value": n_g, "max_levels": limit,
                   "reference_level": order[0] if order else "", "levels_with_lt3_genomes": int((freq < 3).sum()),
                   "used": "yes", "reason": ""}
            if n_lv > limit:
                # one fixed effect per level would saturate the model (e.g. GTDB species with one genome each)
                row.update(used="no", reason=f"{n_lv} levels for {n_g} genomes (> {limit}): too many for a fixed "
                                             "effect; use a coarser column (e.g. genus) to adjust for it")
                status.warn(f"design column {c!r} is not used as a covariate: {row['reason']}")
                group_cols.remove(c)
            cov_rows.append(row)
        mio.write_tsv_atomic(pd.DataFrame(cov_rows), os.path.join(outdir, "design_covariates.tsv"))
        if taxon_col and taxon_col not in group_cols:
            status.warn(f"traits cannot be screened for collinearity with {taxon_col!r} (not usable as a covariate)")
            taxon_col = ""
    else:
        status.warn("no --design given: species and location are not adjusted for, and traits cannot be screened "
                    "for collinearity with taxon (pass the --compare table as --design)")

    # ---- class counts
    classes = []
    if args.counts:
        cc, classes = load_class_counts(args.counts, uni, ana.set_index("accession")["n_islands"], exclude)
        g = g.merge(cc, on="accession", how="left")

    # ---- traits: choose one source column per canonical trait (highest coverage, then preference order)
    wanted = parse_list(args.traits)
    unknown = [t for t in wanted if t not in TRAITS]
    if unknown:
        raise SystemExit(f"ERROR: unknown --traits {unknown}; known: {sorted(TRAITS)}")
    # genome size is always sourced (offset); contig count and N50 are always sourced for the descriptive outputs
    source_traits = list(dict.fromkeys(wanted + ["genome_size", "contig_count", "n50"]))
    srows = []
    for t in source_traits:
        cands, transform, label = TRAITS[t]
        best = None
        for s, col in cands:
            if s in src and col in src[s].columns:
                v = to_num(g["accession"].map(src[s][col]).astype(object))
                cov = int(v.notna().sum())
                if cov and (best is None or cov > best[2]):
                    best = (s, col, cov, v)
        if best is None:
            srows.append({"trait": t, "source": "", "column": "", "genomes_with_value": 0,
                          "genomes_analysed": len(g), "transform": transform or "none", "label": label})
            continue
        s, col, cov, v = best
        if transform == "log10":
            bad = v.notna() & (v <= 0)
            if bad.any():
                status.warn(f"trait {t}: {int(bad.sum())} non-positive value(s) in {s}:{col} set to missing")
                v = v.where(~bad)
            g[t + "_raw"] = v
            g[t] = np.log10(v)
        else:
            g[t + "_raw"] = v
            g[t] = v
        srows.append({"trait": t, "source": s, "column": col, "genomes_with_value": int(g[t].notna().sum()),
                      "genomes_analysed": len(g), "transform": transform or "none", "label": label})
    sources = pd.DataFrame(srows)
    mio.write_tsv_atomic(sources, os.path.join(outdir, "trait_sources.tsv"))
    avail = set(sources.loc[sources["genomes_with_value"] > 0, "trait"])
    if "genome_size" in avail:
        g["genome_size_bp"] = g["genome_size_raw"]
    mio.write_tsv_atomic(g, os.path.join(outdir, "per_genome_traits.tsv"))
    log(f"{len(g)} analysed genome(s) ({int((g['n_islands'] == 0).sum())} without islands); traits available: "
        + (", ".join(t for t in source_traits if t in avail) or "none"))

    # ---- trait screen (availability, variance, collinearity with taxon)
    model_traits = wanted
    have_taxon = bool(taxon_col) and taxon_col in g.columns
    screen = []
    for t in model_traits:
        row = {"trait": t, "label": TRAITS[t][2], "n": 0, "sd": np.nan, "r_with_taxon": np.nan,
               "r_with_design": np.nan, "decision": "", "reason": ""}
        if t not in avail:
            row.update(decision="not available", reason="no source column (genome table, --meta, --design)")
            screen.append(row)
            continue
        x = g[t].to_numpy(dtype=float)
        ok = np.isfinite(x)
        row["n"] = int(ok.sum())
        row["sd"] = float(np.std(x[ok], ddof=0)) if ok.any() else np.nan
        if ok.sum() < 2 or np.ptp(x[ok]) == 0:
            row.update(decision="dropped", reason="zero variance among genomes with a value")
            status.warn(f"trait {t} has zero variance and is not fitted")
            screen.append(row)
            continue
        if have_taxon:
            row["r_with_taxon"] = r_with(x, g[[taxon_col]])
        if group_cols:
            row["r_with_design"] = r_with(x, g[group_cols])
        if have_taxon and np.isfinite(row["r_with_taxon"]) and row["r_with_taxon"] > args.max_taxon_r:
            row.update(decision="dropped", reason=f"collinear with {taxon_col} (R = {row['r_with_taxon']:.2f} > "
                                                  f"{args.max_taxon_r}): a {taxon_col} marker in this design")
            status.warn(f"trait {t} is not fitted: {row['reason']}")
        else:
            row["decision"] = "fitted"
        screen.append(row)
    scr = pd.DataFrame(screen)
    mio.write_tsv_atomic(scr, os.path.join(outdir, "trait_screen.tsv"))
    fit_traits = list(scr.loc[scr["decision"] == "fitted", "trait"])

    # ---- Spearman (descriptive, marginal)
    responses = ["n_islands"] + [c for c in classes if (g[c] > 0).sum() >= args.min_class_genomes]
    corr = []
    for resp in responses:
        for t in [x for x in source_traits if x in avail]:
            sub = g[[resp, t]].dropna()
            if len(sub) < 10 or sub[t].nunique() < 2 or sub[resp].nunique() < 2:
                corr.append({"response": resp, "trait": t, "n": len(sub), "spearman_rho": np.nan, "p": np.nan,
                             "note": "fewer than 10 genomes or no variation"})
                continue
            rho, p = ss.spearmanr(sub[resp], sub[t])
            corr.append({"response": resp, "trait": t, "n": len(sub), "spearman_rho": float(rho), "p": float(p),
                         "note": "marginal (not adjusted for species/location)"})
    cr = pd.DataFrame(corr, columns=["response", "trait", "n", "spearman_rho", "p", "note"])
    cr["q_BH"] = stats.bh(cr["p"].values) if len(cr) else []
    mio.write_tsv_atomic(cr, os.path.join(outdir, "spearman_correlations.tsv"))

    # ---- count GLMs
    offset = "genome_size_bp" if "genome_size" in avail else None
    if offset is None:
        status.warn("genome size not available: counts are modelled without a log(genome size) offset")
    terms_z = []
    for t in fit_traits:
        x = g[t]
        g[t + "_z"] = (x - x.mean()) / x.std(ddof=0)
        terms_z.append(t + "_z")
    terms = terms_z + group_cols
    fits, coefs, lrs, failures = [], [], [], []

    def fit_one(resp):
        cols = [resp] + terms + ([offset] if offset else [])
        d = g[cols].copy()
        n_drop = int(d.isna().any(axis=1).sum())
        d = d.dropna()
        base = {"response": resp, "n": len(d), "excluded_missing": n_drop, "offset": f"log({offset})" if offset else "",
                "terms": ",".join(terms)}
        if len(d) < args.min_genomes:
            fits.append({**base, "status": f"not fitted: {len(d)} genomes < --min-genomes {args.min_genomes}"})
            return None
        if d[resp].nunique() < 2:
            fits.append({**base, "status": "not fitted: response has no variation"})
            return None
        try:
            with warnings.catch_warnings():
                # NB likelihood evaluated at the alpha -> 0 boundary emits log(0) RuntimeWarnings; the NB-vs-Poisson
                # test and any fit failure are reported by count_glm itself (fits table, notes)
                warnings.simplefilter("ignore", RuntimeWarning)
                res = stats.count_glm(d, resp, terms, offset=offset, family="auto")
        except Exception as e:  # reported and turned into exit 1 below, never hidden
            fits.append({**base, "status": f"failed: {type(e).__name__}: {e}"})
            failures.append(f"{resp}: {e}")
            return None
        fits.append({**base, "status": "fitted", "family": res["family"], "alpha": res["alpha"],
                     "theta": res["theta"], "nb_vs_poisson_lr": res["nb_vs_poisson_lr"],
                     "nb_vs_poisson_p": res["nb_vs_poisson_p"],
                     "pearson_dispersion_poisson": res["pearson_dispersion_poisson"], "aic": res["aic"],
                     "converged": res["converged"], "formula": res["formula"], "notes": "; ".join(res["notes"])})
        cf = res["coefficients"].copy()
        cf.insert(0, "response", resp)
        names = [pretty_term(t) for t in cf["term"]]
        cf["variable"] = [n for n, _ in names]
        cf["level"] = [lv for _, lv in names]
        cf["unit"] = ["per SD" if v.endswith("_z") else ("vs reference level" if lv else "")
                      for v, lv in names]
        coefs.append(cf)
        lt = res["lr_tests"].copy()
        lt.insert(0, "response", resp)
        lrs.append(lt)
        return res

    main_res = None
    if terms:
        main_res = fit_one("n_islands")
        for c in classes:
            ncar = int((g[c] > 0).sum())
            nnon = int((g[c] == 0).sum())
            if ncar >= args.min_class_genomes and nnon >= args.min_class_genomes:
                fit_one(c)
            else:
                fits.append({"response": c, "n": int(g[c].notna().sum()),
                             "status": f"not fitted: {ncar} carriers / {nnon} non-carriers "
                                       f"(need >= {args.min_class_genomes} each)"})
    fit_df = pd.DataFrame(fits)
    if len(fit_df):
        prov = set(parse_list(getattr(args, "provisional_classes", PROVISIONAL_DEFAULT) or ""))
        fit_df["provisional"] = ["yes" if r in prov else "no" for r in fit_df["response"]]
        prov_fit = sorted(set(fit_df.loc[fit_df["provisional"] == "yes", "response"]))
        if prov_fit:
            log(f"provisional class(es) modelled as their own response, never merged into 'plasmid': "
                f"{', '.join(prov_fit)}")
    mio.write_tsv_atomic(fit_df, os.path.join(outdir, "count_glm_fits.tsv"))
    cf_df = pd.concat(coefs, ignore_index=True) if coefs else pd.DataFrame(
        columns=["response", "term", "estimate", "se", "z", "p", "rate_ratio", "rr_ci_low", "rr_ci_high"])
    mio.write_tsv_atomic(cf_df, os.path.join(outdir, "count_glm_coefficients.tsv"))
    lr_df = pd.concat(lrs, ignore_index=True) if lrs else pd.DataFrame(columns=["response", "term", "df",
                                                                                 "lr_chi2", "p"])
    lr_df["q_BH"] = stats.bh(lr_df["p"].values) if len(lr_df) else []
    mio.write_tsv_atomic(lr_df, os.path.join(outdir, "count_glm_lr_tests.tsv"))

    # ---- figures
    sp = cr.set_index(["response", "trait"]) if len(cr) else None
    color_by = taxon_col if have_taxon else None
    _fig_scatter(g, "genome_size_raw", 1e-6, "host genome size (Mb)", "fig_ge_01_islands_vs_genomesize",
                 "genome_size", sp, color_by, dom, outdir, logx=False)
    comp = [t for t in ("gc_percentage", "coding_density") if t in avail]
    if comp:
        _fig_composition(g, comp, sp, color_by, dom, outdir)
    else:
        log("fig_ge_02 skipped: neither GC nor coding density is available")
    if "contig_count" in avail:
        _fig_scatter(g, "contig_count_raw", 1.0, "contig count (log scale)", "fig_ge_04_fragmentation",
                     "contig_count", sp, color_by, dom, outdir, logx=True)
    if main_res is not None:
        _fig_forest(main_res, scr, fit_df, dom, outdir)

    # ---- status
    info.update({"traits_fitted": ",".join(fit_traits),
                 "traits_dropped": "; ".join(f"{r.trait}: {r.reason}" for r in scr.itertuples()
                                             if r.decision != "fitted"),
                 "covariates": ",".join(group_cols), "offset": offset or "none",
                 "models_fitted": int((fit_df.get("status", pd.Series(dtype=str)) == "fitted").sum())})
    print("== genome ecology ==")
    print(f"genomes analysed: {len(g)} (including {int((g['n_islands'] == 0).sum())} without islands); "
          f"covariates: {', '.join(group_cols) or 'none'}; offset: {('log ' + offset) if offset else 'none'}")
    for r in scr.itertuples():
        print(f"  trait {r.trait:15s} {r.decision}{(': ' + r.reason) if r.reason else ''}")
    if failures:
        info.update({"status": "failed", "reason": "; ".join(failures)})
        write_status(outdir, info)
        raise SystemExit("ERROR: count model fit failed: " + "; ".join(failures))
    if not fit_traits:
        reason = ("no genome trait can be estimated: " +
                  "; ".join(f"{r.trait} {r.reason}" for r in scr.itertuples()))
        info.update({"status": "not_applicable", "reason": reason})
        write_status(outdir, info)
        raise status.NotApplicable("genome ecology: " + reason)
    if main_res is None:
        st = fit_df.loc[fit_df["response"] == "n_islands", "status"]
        reason = st.iloc[0] if len(st) else "model not fitted"
        info.update({"status": "not_applicable", "reason": f"n_islands model {reason}"})
        write_status(outdir, info)
        raise status.NotApplicable(f"genome ecology: n_islands model {reason}")
    lt = lr_df[lr_df["response"] == "n_islands"]
    print(f"n_islands model: {main_res['family']} (Pearson dispersion of the Poisson fit "
          f"{main_res['pearson_dispersion_poisson']:.2f}; NB-vs-Poisson P {main_res['nb_vs_poisson_p']:.2g}), "
          f"n = {main_res['n']}")
    for r in lt.itertuples():
        print(f"  LR test {r.term:22s} chi2={r.lr_chi2:.2f} df={r.df} P={r.p:.3g} q_BH={r.q_BH:.3g}")
    info.update({"status": "ok", "family": main_res["family"], "n_model": main_res["n"]})
    write_status(outdir, info)
    print(f"figures + tables -> {outdir}")
    return {"genomes": g, "fits": fit_df, "coefficients": cf_df, "lr": lr_df, "screen": scr, "spearman": cr}


def _spearman_note(sp, resp, trait):
    if sp is None or (resp, trait) not in sp.index:
        return ""
    r = sp.loc[(resp, trait)]
    if not np.isfinite(r["spearman_rho"]):
        return f"Spearman not computed ({r['note']})"
    return f"Spearman rho = {r['spearman_rho']:.2f}, BH q = {r['q_BH']:.2g} (n = {int(r['n'])}; marginal)"


def _scatter_groups(ax, g, x, scale, color_by, max_levels=7):
    if color_by:
        vals = g[color_by].astype(object)
        freq = vals.value_counts()                      # NaN (genome without a design value) is not a level
        top = list(freq.index[:max_levels])
        grp = vals.where(vals.isin(top), f"other ({max(len(freq) - len(top), 0)} levels)")
        grp = grp.where(vals.notna(), f"no {color_by} value")
        for i, lv in enumerate(top + [v for v in grp.unique() if v not in top]):
            sub = g[grp == lv]
            if len(sub):
                ax.scatter(sub[x] * scale, sub["n_islands"], s=16, alpha=0.7,
                           color=PALETTE[i % len(PALETTE)] if lv in top else COL["grey"], edgecolor="none",
                           label=f"{lv} (n={len(sub)})")
        ax.legend(fontsize=6.5, frameon=False, title=color_by, title_fontsize=7)
    else:
        ax.scatter(g[x] * scale, g["n_islands"], s=16, alpha=0.7, color=COL["blue"], edgecolor="none")


def _fig_scatter(g, x, scale, xlabel, name, trait, sp, color_by, dom, outdir, logx):
    if x not in g.columns or g[x].notna().sum() == 0:
        return
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    _scatter_groups(ax, g, x, scale, color_by)
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _pos: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.FuncFormatter(   # label 2, 3, 5 (x 10^k) only
            lambda v, _pos: f"{v:g}" if f"{v:g}".lstrip("0.")[:1] in ("2", "3", "5") else ""))
        ax.tick_params(axis="x", which="minor", labelsize=6)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("islands per genome")
    ax.set_title(f"Islands per genome vs {TRAITS[trait][2]} ({int(g[x].notna().sum())} {dom} genomes, zeros "
                 f"included)\n{_spearman_note(sp, 'n_islands', trait)}", fontsize=8)
    save_fig(fig, outdir, name)


def _fig_composition(g, comp, sp, color_by, dom, outdir):
    fig, axes = plt.subplots(1, len(comp), figsize=(4.4 * len(comp), 3.9), squeeze=False)
    for ax, t in zip(axes[0], comp):
        _scatter_groups(ax, g, t + "_raw", 1.0, color_by)
        ax.set_xlabel(TRAITS[t][2])
        ax.set_ylabel("islands per genome")
        ax.set_title(_spearman_note(sp, "n_islands", t), fontsize=7.5)
    fig.suptitle(f"Islands per genome vs host composition ({len(g)} analysed {dom} genomes; n per panel = genomes "
                 "with a value)", fontsize=9)
    save_fig(fig, outdir, "fig_ge_02_islands_vs_composition")


def _fig_forest(res, scr, fit_df, dom, outdir):
    cf = res["coefficients"]
    names = [pretty_term(t) for t in cf["term"]]
    cf = cf.assign(variable=[v for v, _ in names])
    cf = cf[cf["variable"].str.endswith("_z")].copy()       # traits only; design covariates are in the tables
    if not len(cf):
        return
    lab = []
    for v in cf["variable"]:
        t = v[:-2]
        lab.append(f"{TRAITS[t][2]} (per SD)" + ("\n[beyond proportional: offset]" if t == "genome_size" else ""))
    cf["label"] = lab
    cf = cf.iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.4, 0.45 * len(cf) + 1.8))
    yp = np.arange(len(cf))
    colors = [COL["green"] if lo > 1 else COL["orange"] if hi < 1 else COL["grey"]
              for lo, hi in zip(cf["rr_ci_low"], cf["rr_ci_high"])]
    ax.errorbar(cf["rate_ratio"], yp, xerr=[cf["rate_ratio"] - cf["rr_ci_low"], cf["rr_ci_high"] - cf["rate_ratio"]],
                fmt="none", ecolor=COL["grey"], capsize=3)
    ax.scatter(cf["rate_ratio"], yp, c=colors, s=50, zorder=3, edgecolor=COL["dark"], linewidth=0.5)
    ax.axvline(1.0, ls="--", color=COL["grey"], lw=0.9)
    ax.set_xscale("log")
    fmt = matplotlib.ticker.FuncFormatter(lambda v, _pos: f"{v:g}")
    ax.xaxis.set_major_formatter(fmt)
    ax.xaxis.set_minor_formatter(fmt)
    ax.tick_params(axis="x", which="minor", labelsize=6)
    ax.set_yticks(yp)
    ax.set_yticklabels(cf["label"], fontsize=7.5)
    ax.set_xlabel("rate ratio with 95% CI (all terms mutually adjusted)")
    covs = [v for v, lv in names if lv and not v.endswith("_z")]
    adj = ", ".join(f"{v} ({covs.count(v) + 1} levels)" for v in dict.fromkeys(covs)) or "none"
    ttl = (f"Island count model: {res['family']}, n = {res['n']} {dom} genomes"
           + (f", offset log({res['offset']})" if res["offset"] else ", no offset")
           + f"\nadjusted for: {adj}; Pearson dispersion (Poisson fit) {res['pearson_dispersion_poisson']:.2f}")
    collin = [f"{r.trait} (R = {r.r_with_taxon:.2f})" for r in scr.itertuples()
              if r.decision == "dropped" and str(r.reason).startswith("collinear")]
    zero = [r.trait for r in scr.itertuples() if r.decision == "dropped" and "zero variance" in str(r.reason)]
    na = [r.trait for r in scr.itertuples() if r.decision == "not available"]
    if collin:
        ttl += "\nnot fitted, taxon markers: " + ", ".join(collin)
    if zero:
        ttl += "\nnot fitted, zero variance: " + ", ".join(zero)
    if na:
        ttl += "\nnot available: " + ", ".join(na)
    ax.set_title(ttl, fontsize=7.5)
    save_fig(fig, outdir, "fig_ge_03_count_glm")


# ------------------------------------------------------------------------------------------------ self-test
def simulate(n=300, seed=1, beta_size=1.0, beta_contig=0.35):
    """Synthetic genomes with a detectable genome-size and fragmentation effect on island counts (no clipping)."""
    rng = np.random.default_rng(seed)
    size = rng.uniform(1.5e6, 6.0e6, n)
    contigs = rng.integers(1, 300, n)
    gc = rng.uniform(30, 65, n)
    coding = rng.uniform(0.78, 0.92, n)
    comp = rng.uniform(85, 100, n)
    eta = (np.log(1.2) + beta_size * (np.log10(size) - np.log10(size).mean()) / np.log10(size).std()
           + beta_contig * (np.log10(contigs) - np.log10(contigs).mean()) / np.log10(contigs).std())
    y = rng.poisson(np.exp(eta))
    acc = [f"GCA_{i:09d}.1" for i in range(n)]
    gt = pd.DataFrame({"genome": acc, "accession": acc, "status": np.where(y > 0, "ok", "no_islands"),
                       "n_islands": y, "genome_length_bp": size.astype(int), "n_contigs": contigs})
    meta = pd.DataFrame({"accession": ["GB_" + a for a in acc], "gc_percentage": gc.round(2),
                         "coding_density": coding.round(4), "checkm2_completeness": comp.round(1),
                         "gtdb_taxonomy": "d__Archaea;p__X;c__Y;o__Z;f__F;g__G;s__S"})
    design = pd.DataFrame({"accession": acc, "species": rng.choice(["sp1", "sp2", "sp3"], n),
                           "location": rng.choice(["loc1", "loc2"], n)})
    return gt, meta, design


def selftest():
    d = tempfile.mkdtemp(prefix="ecology_selftest_")
    gt, meta, design = simulate()
    paths = {}
    for k, df in (("gt", gt), ("meta", meta), ("design", design)):
        paths[k] = os.path.join(d, k + ".tsv")
        df.to_csv(paths[k], sep="\t", index=False)
    ns = build_parser().parse_args(["--genome-table", paths["gt"], "--meta", paths["meta"], "--design",
                                    paths["design"], "--outdir", os.path.join(d, "out")])
    res = run(ns)
    cf = res["coefficients"]
    main = cf[cf["response"] == "n_islands"].set_index("variable")
    size, contig = main.loc["genome_size_z"], main.loc["contig_count_z"]
    # the simulated effects (log-rate +1.0 per SD of log genome size, +0.35 per SD of log contig count) are recovered:
    # the 95% CIs exclude 1 (genome size is tested beyond proportional scaling, so its true rate ratio per SD is
    # exp(1.0 - sd(ln size)) > 1)
    assert size["rr_ci_low"] > 1.0, size
    assert contig["rr_ci_low"] > 1.0, contig
    print("SELFTEST PASS")


# ------------------------------------------------------------------------------------------------ CLI
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome-table", help="results/island_summary_per_genome.tsv (contract 2.2); required")
    ap.add_argument("--counts", help="per_genome_class_counts.tsv (per-class responses; optional)")
    ap.add_argument("--meta", help="GTDB-format metadata (gc_percentage, coding_density, checkm2_completeness, ...)")
    ap.add_argument("--gtdb-meta", dest="meta", help="alias of --meta")
    ap.add_argument("--meta-key", default="accession",
                    help="key column of --meta: pipeline genome ids or GTDB/assembly accessions (default accession)")
    ap.add_argument("--design", help="species/location table (the --compare table); --group-cols are covariates")
    ap.add_argument("--group-cols", default="species,location",
                    help="design columns entered as categorical covariates (default species,location)")
    ap.add_argument("--taxon-col", default="",
                    help="design column used for the trait collinearity screen (default: first --group-cols)")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="continue without analysed genomes that lack metadata (listed on stderr)")
    ap.add_argument("--min-match-fraction", type=float, default=0.5,
                    help="stop when fewer than this fraction of analysed genomes match --meta (default 0.5)")
    ap.add_argument("--domain", default="A", choices=sorted(status.DOMAINS),
                    help="run_pipeline.sh -t value; used in labels (the analysis is domain-neutral)")
    ap.add_argument("--traits", default=DEFAULT_TRAITS, help=f"model traits (default {DEFAULT_TRAITS}); "
                                                            f"known: {', '.join(TRAITS)}")
    ap.add_argument("--max-taxon-r", type=float, default=0.8,
                    help="do not fit traits whose multiple correlation with --taxon-col exceeds this (default 0.8)")
    ap.add_argument("--min-genomes", type=int, default=10, help="minimum genomes for a model (default 10)")
    ap.add_argument("--min-class-genomes", type=int, default=5,
                    help="per-class models need this many carriers and non-carriers (default 5)")
    ap.add_argument("--exclude-classes", default="unclassified", help="classes never modelled (default unclassified)")
    ap.add_argument("--provisional-classes", default=PROVISIONAL_DEFAULT,
                    help="classes modelled as their own provisional response and flagged in count_glm_fits.tsv, never "
                         "merged into another class (default plasmid_score_only)")
    ap.add_argument("--outdir", default="results/extra_analyses/genome_ecology")
    ap.add_argument("--selftest", action="store_true", help="run the built-in simulation check and exit")
    return ap


def main(argv=None):
    ap = build_parser()
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return 0
    if not a.genome_table:
        ap.error("the following arguments are required: --genome-table")
    warnings.filterwarnings("ignore", category=FutureWarning)
    run(a)
    return 0


if __name__ == "__main__":
    status.run_main(main)
