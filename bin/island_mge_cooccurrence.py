#!/usr/bin/env python3
"""
island_mge_cooccurrence.py

Do MGE classes share host genomes more (co-occur) or less (exclude) often than expected when every genome keeps
its own number of islands and population structure is held fixed?

Two classes can share a genome only if it carries at least two islands, and genomes with more islands carry more
classes. The null model therefore keeps each genome's island count fixed and shuffles the class labels of the
islands among genomes (EA-13). Only genomes with >= --min-islands islands (default 2) are tested. Labels are
shuffled within strata of the design factors (--design, --group-cols, default species x location; EA-16), so
classes that differ in prevalence between species or sampling sites are not reported as excluding each other.
Genome size is not used: the island count, which is what genome size would act through, is held fixed exactly.

For every pair of classes carried by >= --min-class-genomes tested genomes, the observed number of genomes carrying
both classes is compared with the null distribution: expected value, central 95% null interval,
log2((observed + 0.5) / (expected + 0.5)), one-sided and two-sided permutation P, and Benjamini-Hochberg q over all
tested pairs (mi_common.stats.bh; EA-14). Classes below the threshold are listed with their counts and never enter a
pair (EA-15, EA-17). Pairs whose null distribution has no variation (all strata hold a single tested genome) get no
P-value.

Inputs
  --counts        per_genome_class_counts.tsv: accession + one count column per MGE class
  --genome-table  results/island_summary_per_genome.tsv; the analysed universe is status ok/no_islands
  --design        species/location table (the --compare table); strata are the --group-cols
Outputs (--outdir)
  class_prevalence.tsv              per class: genomes carrying it (all analysed / tested), tested or omitted + why
  strata.tsv                        genomes and islands per stratum, informative strata
  genome_inputs.tsv                 per analysed genome: island count, classified islands, stratum, used or why not
  cooccurrence_observed_expected.tsv  one row per tested class pair
  metadata_join_report.tsv          design join (contract section 3), when --design is given
  analysis_status.tsv               status (ok | not_applicable), reason, counts
  fig_co_01_obs_exp_heatmap.{png,svg}, fig_co_02_obs_vs_null.{png,svg}, fig_co_03_prevalence.{png,svg}

Exit codes: 0 ok; 1 error; 2 usage; 3 not applicable (fewer than 3 tested genomes or 2 testable classes, or no
stratum in which labels can be exchanged).

Run:       island_mge_cooccurrence.py --counts PGCC --genome-table GT --design DESIGN --domain A --outdir OUT
Self-test: island_mge_cooccurrence.py --selftest
"""
import argparse
import itertools
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio, keys, stats, status  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
COL = {"blue": "#0072B2", "green": "#009E73", "orange": "#D55E00", "grey": "#999999", "dark": "#222222",
       "amber": "#E69F00", "purple": "#7E57C2", "sky": "#56B4E9", "pink": "#CC79A7"}
PALETTE = [COL[k] for k in ("blue", "orange", "green", "purple", "amber", "sky", "pink", "dark")]
TAG = "[cooccurrence]"
DOMAIN_ADJ = {"A": "archaeal", "B": "bacterial", "M": "bacterial (code 4)", "G": "bacterial (code 25)"}
# MGE classifier class 'plasmid_score_only': geNomad plasmid score without plasmid replication/hallmark support. It is a
# provisional class of its own: tested like any class, flagged in every table and figure, never merged into 'plasmid'.
PROVISIONAL_DEFAULT = "plasmid_score_only"
_PROV = set()


def disp(c):
    """Class name for figures: provisional classes are marked."""
    return f"{c} (provisional)" if c in _PROV else c
NON_CLASS_COLS = {"accession", "genome", "genome_id", "total", "n_islands", "islands", "n_total", "island_uid",
                  "island_id", "status", "status_source"}
MISSING_TOKENS = {"", "NA", "N/A", "na", "n/a", "nan", "NaN", "None", "none", "null", "NULL"}
OUTPUT_FILES = ["class_prevalence.tsv", "strata.tsv", "genome_inputs.tsv", "cooccurrence_observed_expected.tsv",
                "metadata_join_report.tsv", "analysis_status.tsv",
                # outputs of the pre-2026-10 version, removed so they cannot be mistaken for current results
                "pairwise_logistic_OR.tsv"]
OUTPUT_FIGS = ["fig_co_01_obs_exp_heatmap", "fig_co_02_obs_vs_null", "fig_co_03_prevalence",
               "fig_co_02_logistic_OR", "fig_co_03_prevalence_by_size"]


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
    """Remove this script's outputs from a previous run so a failed or skipped run leaves nothing stale."""
    removed = []
    for f in OUTPUT_FILES + [f"{n}.{e}" for n in OUTPUT_FIGS for e in ("png", "svg")]:
        p = os.path.join(outdir, f)
        if os.path.exists(p):
            os.unlink(p)
            removed.append(f)
    if removed:
        log(f"removed {len(removed)} output file(s) of a previous run")


def write_status(outdir, info):
    rows = [(k, "" if v is None else str(v)) for k, v in info.items()]
    mio.write_tsv_atomic(pd.DataFrame(rows, columns=["key", "value"]), os.path.join(outdir, "analysis_status.tsv"))


def parse_list(s):
    return [x.strip() for x in str(s or "").split(",") if x.strip()]


def load_universe(path):
    """Analysed genomes (status ok/no_islands) from the genome table (contract 2.2)."""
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


def load_class_counts(path, exclude):
    """Per-genome class counts -> (table, label columns). Every numeric column other than ids/totals is a class."""
    try:
        ct = mio.read_tsv(path)
    except OSError as e:
        raise SystemExit(f"ERROR: --counts: {e}")
    if "accession" not in ct.columns:
        raise SystemExit(f"ERROR: {path}: no 'accession' column; columns are {list(ct.columns)}")
    ct["accession"] = ct["accession"].map(mio.norm_acc)
    if (ct["accession"] == "").any():
        raise SystemExit(f"ERROR: {path}: {(ct['accession'] == '').sum()} row(s) with an empty accession")
    keys.assert_unique(ct["accession"], f"genome accession in {os.path.basename(path)}")
    labels = class_columns(ct, path)
    if not labels:
        raise SystemExit(f"ERROR: {path}: no numeric class-count columns found")
    if "n_islands" not in ct.columns:
        log(f"{os.path.basename(path)} has no n_islands column (written before the MGE classifier fix): class labels "
            "are used as given; in such tables 'plasmid' can include geNomad-score-only calls (MC-06)")
    for c in labels:
        v = pd.to_numeric(ct[c].replace("", np.nan), errors="coerce")
        if v.isna().any():
            raise SystemExit(f"ERROR: {path}: column {c!r} has {int(v.isna().sum())} empty value(s)")
        if (v < 0).any() or not np.allclose(v, np.round(v)):
            raise SystemExit(f"ERROR: {path}: column {c!r} must hold non-negative integer counts")
        ct[c] = v.round().astype(int)
    bad_ex = [c for c in exclude if c not in labels]
    if bad_ex:
        log(f"--exclude-classes {bad_ex} not present in the counts table (nothing to exclude)")
    return ct[["accession"] + labels], labels


def reconcile(ana, ct, labels):
    """Join class counts onto the analysed universe; zero-island genomes get zeros, others must have counts."""
    uni = ana[["accession", "n_islands"]].copy()
    extra = sorted(set(ct["accession"]) - set(uni["accession"]))
    if extra:
        status.warn(f"{len(extra)} genome(s) in the class-count table are not analysed genomes (status not "
                    f"ok/no_islands, or absent from the genome table) and are ignored: {', '.join(extra[:20])}"
                    + (" ..." if len(extra) > 20 else ""))
    g = uni.merge(ct, on="accession", how="left", indicator=True)
    no_row = g["_merge"].eq("left_only")
    zero = no_row & g["n_islands"].eq(0)
    g.loc[zero, labels] = 0
    unclassified = no_row & g["n_islands"].gt(0)
    if unclassified.any():
        lst = list(g.loc[unclassified, "accession"])
        status.warn(f"{len(lst)} analysed genome(s) have islands but no row in the class-count table; they are "
                    f"excluded (class labels unknown): {', '.join(lst[:20])}" + (" ..." if len(lst) > 20 else ""))
    g["n_classified"] = g[labels].sum(axis=1)
    g.loc[unclassified, "n_classified"] = np.nan
    mism = (~unclassified) & g["n_classified"].ne(g["n_islands"])
    if mism.any():
        ex = ", ".join(f"{a} ({int(n)} islands, {int(c)} classified)" for a, n, c in
                       g.loc[mism, ["accession", "n_islands", "n_classified"]].head(10).itertuples(index=False))
        status.warn(f"{int(mism.sum())} genome(s) have a classified-island total that differs from n_islands in "
                    f"the genome table; the classified islands are used: {ex}")
    g["input_note"] = np.select([unclassified, zero, mism], ["islands present but no class counts (excluded)",
                                                             "no islands (zero counts)",
                                                             "classified total differs from n_islands"], "")
    return g.drop(columns="_merge"), extra


def load_strata(design, group_cols, universe_ids, allow_missing, outdir):
    """Stratum label per analysed genome from the design table (contract section 3)."""
    if not design:
        status.warn("no --design given: labels are permuted without strata, so species/location structure is "
                    "NOT controlled (pass the --compare table as --design)")
        return pd.Series("all", index=list(universe_ids)), "none (no --design)"
    cols = parse_list(group_cols)
    if not cols:
        raise SystemExit("ERROR: --group-cols is empty")
    md, rep = mio.load_metadata(design, universe=list(universe_ids), key="accession", required=cols,
                                allow_missing=allow_missing,
                                report_path=os.path.join(outdir, "metadata_join_report.tsv"))
    num = [c for c in cols if c in mio.numeric_columns(md[[c]])]
    if num:
        raise SystemExit(f"ERROR: --group-cols {num} parse as numbers; numeric columns are covariates, not strata "
                         "(contract section 3)")
    md = md.set_index("accession")
    lab = pd.Series(index=list(universe_ids), dtype=object)
    for acc in lab.index:
        if acc not in md.index:
            continue
        vals = [md.at[acc, c] for c in cols]
        if any(str(v).strip() in MISSING_TOKENS for v in vals):
            continue
        lab[acc] = "|".join(f"{c}={v}" for c, v in zip(cols, vals))
    n_missing_val = int(sum(1 for a in lab.index if a in md.index and pd.isna(lab[a])))
    if n_missing_val:
        status.warn(f"{n_missing_val} genome(s) have an empty value in {cols} and are excluded from the test")
    return lab, " x ".join(cols)


def presence_matrix(island_genome, island_label, n_genomes, n_labels):
    P = np.zeros((n_genomes, n_labels), dtype=np.int32)
    P[island_genome, island_label] = 1
    return P


def stratum_groups(island_stratum):
    """Island positions per stratum (strata with a single island cannot change and are left out)."""
    groups = [np.flatnonzero(island_stratum == s) for s in np.unique(island_stratum)]
    return [g for g in groups if len(g) > 1]


def shuffle_within(island_label, groups, rng):
    """One null draw: the class labels are permuted among the islands of each stratum. Island positions (and so each
    genome's island count) are untouched, and each stratum keeps its multiset of class labels."""
    lab = island_label.copy()
    for gi in groups:
        lab[gi] = island_label[gi][rng.permutation(len(gi))]
    return lab


def cooccurrence_null(island_genome, island_label, island_stratum, n_genomes, n_labels, tested, nperm, rng):
    """Null co-occurrence counts from nperm draws of shuffle_within(); returns an array (nperm, K, K) for the tested
    label indices (diagonal: genomes carrying the class)."""
    groups = stratum_groups(island_stratum)
    K = len(tested)
    out = np.empty((nperm, K, K), dtype=np.int32)
    for b in range(nperm):
        lab = shuffle_within(island_label, groups, rng)
        Pt = presence_matrix(island_genome, lab, n_genomes, n_labels)[:, tested]
        out[b] = Pt.T @ Pt
    return out


def pair_table(obs, null, tested_names, n_genomes, n_islands, strata_desc, n_informative, nperm, alpha):
    rows = []
    K = len(tested_names)
    for i, j in itertools.combinations(range(K), 2):
        d = null[:, i, j].astype(float)
        o = int(obs[i, j])
        e = float(d.mean())
        lo, hi = (float(x) for x in np.percentile(d, [2.5, 97.5]))
        if d.var() == 0:
            pg = pl = p2 = np.nan
            note = "null has no variation (no stratum with exchangeable labels); not tested"
        else:
            pg = (np.sum(d >= o) + 1) / (nperm + 1)
            pl = (np.sum(d <= o) + 1) / (nperm + 1)
            p2 = min(1.0, 2 * min(pg, pl))
            note = ""
        rows.append({"class_a": tested_names[i], "class_b": tested_names[j],
                     "n_genomes_tested": n_genomes, "n_islands_tested": n_islands,
                     "genomes_with_a": int(obs[i, i]), "genomes_with_b": int(obs[j, j]),
                     "observed": o, "expected": round(e, 4), "null_q025": lo, "null_q975": hi,
                     "log2_obs_exp_pc": round(float(np.log2((o + 0.5) / (e + 0.5))), 4),
                     "p_greater": pg, "p_less": pl, "p_two_sided": p2, "permutations": nperm,
                     "strata": strata_desc, "n_informative_strata": n_informative, "note": note})
    oe = pd.DataFrame(rows)
    if len(oe):
        oe["q_BH"] = stats.bh(oe["p_two_sided"].values)
        oe["direction"] = np.where(oe["q_BH"] < alpha,
                                   np.where(oe["observed"] > oe["expected"], "co-occur", "exclude"),
                                   np.where(oe["q_BH"].isna(), "not tested", "none"))
        cols = list(oe.columns)
        cols.insert(cols.index("permutations"), cols.pop(cols.index("q_BH")))
        cols.insert(cols.index("permutations"), cols.pop(cols.index("direction")))
        oe = oe[cols]
    return oe


def stars(q):
    if not np.isfinite(q):
        return "n.t."
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns"


def omitted_text(prev):
    om = prev[prev["tested"] == "no"]
    if not len(om):
        return "omitted classes: none"
    parts = [f"{r['class']} (n={int(r['genomes_present_tested'])})" for _, r in om.iterrows()]
    return "omitted: " + ", ".join(parts)


# ------------------------------------------------------------------------------------------------ main analysis
def run(args):
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    clear_outputs(outdir)
    dom = DOMAIN_ADJ[args.domain]
    if args.meta:
        status.warn("--meta is deprecated for island_mge_cooccurrence.py and ignored: genome size is no longer "
                    "used (the null holds each genome's island count fixed instead)")
    if args.min_islands < 2:
        status.warn(f"--min-islands {args.min_islands}: genomes with a single island cannot hold a pair; they "
                    "only add labels to the permutation pool")
    if args.min_class_genomes < 1:
        raise SystemExit("ERROR: --min-class-genomes must be >= 1")
    rng = np.random.default_rng(args.seed)
    exclude = parse_list(args.exclude_classes)
    global _PROV
    _PROV = set(parse_list(getattr(args, "provisional_classes", PROVISIONAL_DEFAULT) or ""))
    info = {"script": "island_mge_cooccurrence.py", "status": "", "reason": "", "domain": f"{args.domain} ({dom})"}

    gt, ana = load_universe(args.genome_table)
    ct, labels = load_class_counts(args.counts, exclude)
    g, extra = reconcile(ana, ct, labels)
    strata, strata_desc = load_strata(args.design, args.group_cols, g["accession"], args.allow_missing_metadata,
                                      outdir)
    g["stratum"] = g["accession"].map(strata)
    info.update({"genomes_in_table": len(gt), "genomes_analysed": len(ana),
                 "genomes_excluded_by_status": len(gt) - len(ana),
                 "genomes_in_counts_not_analysed": len(extra),
                 "genomes_without_class_counts": int(g["n_classified"].isna().sum()),
                 "genomes_without_stratum": int(g["stratum"].isna().sum()), "strata": strata_desc})

    usable = g["n_classified"].notna() & g["stratum"].notna()
    g["used"] = usable & (g["n_classified"] >= args.min_islands)
    g["why_not_used"] = np.select(
        [g["n_classified"].isna(), g["stratum"].isna(), g["n_classified"] < args.min_islands],
        ["no class counts", "no stratum (design metadata missing or empty)",
         f"fewer than {args.min_islands} classified islands"], "")
    gi = g[["accession", "n_islands", "n_classified", "stratum", "used", "why_not_used", "input_note"]].copy()
    gi["used"] = gi["used"].map({True: "yes", False: "no"})
    mio.write_tsv_atomic(gi, os.path.join(outdir, "genome_inputs.tsv"))

    tg = g[g["used"]].reset_index(drop=True)
    tested_candidates = [c for c in labels if c not in exclude]
    prev = pd.DataFrame({
        "class": labels,
        "genomes_present_analysed": [int((g.loc[usable, c] > 0).sum()) for c in labels],
        "prevalence_analysed": [float((g.loc[usable, c] > 0).mean()) if usable.any() else np.nan for c in labels],
        "islands_analysed": [int(g.loc[usable, c].sum()) for c in labels],
        "genomes_present_tested": [int((tg[c] > 0).sum()) for c in labels],
        "islands_tested": [int(tg[c].sum()) for c in labels],
    })
    prev["n_genomes_analysed"] = int(usable.sum())
    prev["n_genomes_tested"] = len(tg)
    prev["tested"] = [
        "yes" if (c in tested_candidates and n >= args.min_class_genomes) else "no"
        for c, n in zip(prev["class"], prev["genomes_present_tested"])]
    prev["reason"] = [
        "" if t == "yes" else ("excluded by --exclude-classes" if c in exclude
                               else f"carried by {n} < {args.min_class_genomes} tested genomes (--min-class-genomes)")
        for c, t, n in zip(prev["class"], prev["tested"], prev["genomes_present_tested"])]
    prev["provisional"] = ["yes" if c in _PROV else "no" for c in prev["class"]]
    mio.write_tsv_atomic(prev, os.path.join(outdir, "class_prevalence.tsv"))

    # strata table
    srows = []
    for s, sub in g[usable].groupby("stratum"):
        t = sub[sub["used"]]
        srows.append({"stratum": s, "genomes_analysed": len(sub), "genomes_tested": len(t),
                      "islands_tested": int(t["n_classified"].sum()),
                      "informative": "yes" if len(t) >= 2 else "no"})
    st = pd.DataFrame(srows, columns=["stratum", "genomes_analysed", "genomes_tested", "islands_tested",
                                      "informative"])
    mio.write_tsv_atomic(st, os.path.join(outdir, "strata.tsv"))
    n_inf = int((st["informative"] == "yes").sum()) if len(st) else 0
    log(f"{len(tg)} genome(s) with >= {args.min_islands} classified islands in {len(st[st.genomes_tested > 0])} "
        f"stratum/strata ({n_inf} with >= 2 tested genomes); strata: {strata_desc}")

    tested = [c for c in labels if prev.set_index("class").at[c, "tested"] == "yes"]
    info.update({"genomes_tested": len(tg), "classes_tested": ",".join(tested),
                 "classes_omitted": omitted_text(prev), "min_islands": args.min_islands,
                 "min_class_genomes": args.min_class_genomes, "permutations": args.nperm, "seed": args.seed,
                 "informative_strata": n_inf})

    reasons = []
    if len(tg) < 3:
        reasons.append(f"only {len(tg)} genome(s) carry >= {args.min_islands} classified islands (need >= 3)")
    if len(tested) < 2:
        reasons.append(f"only {len(tested)} class(es) are carried by >= {args.min_class_genomes} tested genomes "
                       f"(need >= 2; {omitted_text(prev)})")
    if not reasons and n_inf == 0:
        reasons.append("no stratum holds >= 2 tested genomes, so labels cannot be exchanged between genomes")
    if reasons:
        info.update({"status": "not_applicable", "reason": "; ".join(reasons)})
        write_status(outdir, info)
        raise status.NotApplicable("MGE co-occurrence: " + "; ".join(reasons))

    # islands of the tested genomes
    lab_idx = {c: k for k, c in enumerate(labels)}
    counts = tg[labels].to_numpy(dtype=int)
    island_genome = np.repeat(np.repeat(np.arange(len(tg)), len(labels)), counts.ravel())
    island_label = np.repeat(np.tile(np.arange(len(labels)), len(tg)), counts.ravel())
    s_codes = pd.factorize(tg["stratum"])[0]
    island_stratum = s_codes[island_genome]
    tidx = np.array([lab_idx[c] for c in tested])
    P_obs = presence_matrix(island_genome, island_label, len(tg), len(labels))[:, tidx]
    obs = P_obs.T @ P_obs
    null = cooccurrence_null(island_genome, island_label, island_stratum, len(tg), len(labels), tidx,
                             args.nperm, rng)
    oe = pair_table(obs, null, tested, len(tg), int(counts.sum()), strata_desc, n_inf, args.nperm, args.alpha)
    if len(oe):
        oe["provisional_classes"] = [",".join(c for c in (a, b) if c in _PROV)
                                     for a, b in zip(oe["class_a"], oe["class_b"])]
    mio.write_tsv_atomic(oe, os.path.join(outdir, "cooccurrence_observed_expected.tsv"))

    # ---- figures (titles are built from the data)
    subtitle = (f"{len(tg)} {dom} genomes with >= {args.min_islands} islands; {args.nperm} label permutations "
                f"within strata: {strata_desc}")
    _fig_heatmap(oe, tested, prev, subtitle, args, outdir)
    _fig_obs_vs_null(oe, subtitle, outdir)
    _fig_prevalence(g[usable], tested, strata_desc, dom, outdir)

    sig = oe[oe["direction"].isin(["co-occur", "exclude"])]
    info.update({"status": "ok", "pairs_tested": int(oe["p_two_sided"].notna().sum()),
                 "pairs_significant_q": int(len(sig)), "alpha": args.alpha})
    write_status(outdir, info)
    print("== MGE co-occurrence (island counts fixed; strata: %s) ==" % strata_desc)
    print(f"genomes analysed: {int(usable.sum())}; tested (>= {args.min_islands} islands): {len(tg)}; "
          f"classes tested: {', '.join(tested)}; {omitted_text(prev)}")
    prov_t = [c for c in tested if c in _PROV]
    if prov_t:
        print(f"provisional class(es) tested as their own class, never merged into 'plasmid': {', '.join(prov_t)}")
    show = oe[["class_a", "class_b", "observed", "expected", "null_q025", "null_q975", "p_two_sided", "q_BH",
               "direction"]]
    print(show.to_string(index=False))
    print(f"pairs with BH q < {args.alpha}: {len(sig)}" + (
        "" if not len(sig) else " (" + "; ".join(f"{r.class_a}-{r.class_b} {r.direction}"
                                                  for r in sig.itertuples()) + ")"))
    print(f"figures + tables -> {outdir}")
    return oe


def _fig_heatmap(oe, tested, prev, subtitle, args, outdir):
    K = len(tested)
    M = pd.DataFrame(np.nan, index=tested, columns=tested)
    Q = pd.DataFrame(np.nan, index=tested, columns=tested)
    for r in oe.itertuples():
        M.loc[r.class_a, r.class_b] = M.loc[r.class_b, r.class_a] = r.log2_obs_exp_pc
        Q.loc[r.class_a, r.class_b] = Q.loc[r.class_b, r.class_a] = r.q_BH
    fin = M.values[np.isfinite(M.values)]
    vmax = max(float(np.max(np.abs(fin))) if fin.size else 0.5, 0.05)
    fig, ax = plt.subplots(figsize=(1.2 * K + 2.8, 1.0 * K + 2.2))
    im = ax.imshow(M.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(K))
    ax.set_xticklabels([disp(c) for c in tested], rotation=40, ha="right")
    ax.set_yticks(range(K))
    ax.set_yticklabels([disp(c) for c in tested])
    for i in range(K):
        for j in range(K):
            if i == j:
                ax.text(j, i, "-", ha="center", va="center", color=COL["grey"])
            elif np.isfinite(M.values[i, j]):
                tc = "white" if abs(M.values[i, j]) > 0.55 * vmax else COL["dark"]
                ax.text(j, i, f"{M.values[i, j]:+.2f}\n{stars(Q.values[i, j])}", ha="center", va="center",
                        fontsize=7.5, color=tc)
    cb = fig.colorbar(im, ax=ax, shrink=0.78)
    cb.set_label("log2((observed + 0.5) / (expected + 0.5))")
    ax.set_title("MGE-class co-occurrence vs island-count-preserving null\n" + subtitle + "\n"
                 + f"{omitted_text(prev)} (threshold: >= {args.min_class_genomes} tested genomes)\n"
                 + "*/**/*** BH q < 0.05/0.01/0.001; ns not significant; n.t. not testable", fontsize=7.5)
    save_fig(fig, outdir, "fig_co_01_obs_exp_heatmap")


def _fig_obs_vs_null(oe, subtitle, outdir):
    lab = [f"{disp(a)} - {disp(b)}" for a, b in zip(oe["class_a"], oe["class_b"])]
    yp = np.arange(len(oe))[::-1]
    fig, ax = plt.subplots(figsize=(6.2, 0.42 * len(oe) + 1.6))
    ax.hlines(yp, oe["null_q025"], oe["null_q975"], color=COL["grey"], lw=4, alpha=0.6,
              label="null 95% interval")
    ax.scatter(oe["expected"], yp, marker="|", s=160, color=COL["dark"], label="null mean (expected)", zorder=3)
    colors = [COL["green"] if d == "co-occur" else COL["orange"] if d == "exclude" else COL["blue"]
              for d in oe["direction"]]
    ax.scatter(oe["observed"], yp, s=40, color=colors, edgecolor=COL["dark"], zorder=4, label="observed")
    for y, (_, r) in zip(yp, oe.iterrows()):
        txt = f"q={r['q_BH']:.2g}" if np.isfinite(r["q_BH"]) else "not tested"
        ax.text(max(r["null_q975"], r["observed"]) + 0.3, y, txt, va="center", fontsize=6.5)
    ax.set_yticks(yp)
    ax.set_yticklabels(lab)
    ax.set_xlabel("genomes carrying both classes")
    ax.set_title("Observed co-occurrence and its permutation null\n" + subtitle, fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    save_fig(fig, outdir, "fig_co_02_obs_vs_null")


def _fig_prevalence(ga, tested, strata_desc, dom, outdir):
    ga = ga.copy()
    ga["bin"] = pd.cut(ga["n_classified"], [-0.5, 0.5, 1.5, 2.5, 3.5, np.inf], labels=["0", "1", "2", "3", ">=4"])
    # constrained layout reserves room for the figure title above the panel titles (it touched the left one)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8), gridspec_kw={"width_ratios": [1, 1.4]}, layout="constrained")
    ax = axes[0]
    bins = [b for b in ["0", "1", "2", "3", ">=4"] if (ga["bin"] == b).any()]
    nb = ga["bin"].value_counts()
    for k, c in enumerate(tested):
        pr = [(ga.loc[ga["bin"] == b, c] > 0).mean() for b in bins]
        ax.plot(range(len(bins)), pr, "-o", ms=4, color=PALETTE[k % len(PALETTE)], label=disp(c))
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels([f"{b}\n(n={int(nb.get(b, 0))})" for b in bins])
    ax.set_xlabel("classified islands per genome")
    ax.set_ylabel("fraction of genomes carrying the class")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("Class prevalence by island count\n(held fixed by the null)", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False)
    ax = axes[1]
    strata = sorted(ga["stratum"].dropna().unique())
    ns = ga["stratum"].value_counts()
    w = 0.8 / max(len(tested), 1)
    for k, c in enumerate(tested):
        pr = [(ga.loc[ga["stratum"] == s, c] > 0).mean() for s in strata]
        ax.bar(np.arange(len(strata)) + (k - (len(tested) - 1) / 2) * w, pr, w,
               color=PALETTE[k % len(PALETTE)], label=disp(c))
    ax.set_xticks(range(len(strata)))
    ax.set_xticklabels([" / ".join(v.split("=", 1)[-1] for v in s.split("|")) + f" (n={int(ns.get(s, 0))})"
                        for s in strata], fontsize=6.5, rotation=35, ha="right")
    ax.set_ylabel("fraction of genomes carrying the class")
    ax.set_ylim(0, 1.02)
    ax.set_title(f"Class prevalence by stratum ({strata_desc}; labels are permuted within strata)", fontsize=8)
    fig.suptitle(f"MGE-class prevalence among {len(ga)} analysed {dom} genomes", fontsize=9)
    save_fig(fig, outdir, "fig_co_03_prevalence")


# ------------------------------------------------------------------------------------------------ self-test
def simulate(n_genomes=400, seed=7, assoc=True):
    """Synthetic survey: two populations with different class mixes, many single-island genomes, and (assoc=True)
    an extra plasmid-virus pairing in multi-island genomes. Returns (counts, genome table, design) DataFrames."""
    rng = np.random.default_rng(seed)
    classes = ["plasmid", "virus", "ICE", "other"]
    rows, gt, de = [], [], []
    for i in range(n_genomes):
        acc = f"GCA_{i:09d}.1"
        pop = "A" if i < n_genomes // 2 else "B"
        mix = np.array([0.45, 0.15, 0.15, 0.25]) if pop == "A" else np.array([0.15, 0.45, 0.15, 0.25])
        n = int(rng.choice([0, 1, 2, 3, 4], p=[0.15, 0.5, 0.2, 0.1, 0.05]))
        lab = list(rng.choice(classes, size=n, p=mix))
        if assoc and n >= 2 and rng.random() < 0.5:
            lab[0], lab[1] = "plasmid", "virus"
        c = {k: lab.count(k) for k in classes}
        if n:
            rows.append({"accession": acc, **c})
        gt.append({"genome": acc, "accession": acc, "status": "ok" if n else "no_islands", "n_islands": n,
                   "genome_length_bp": int(rng.uniform(1.6e6, 2.2e6))})
        de.append({"accession": acc, "species": "sp" + pop, "location": rng.choice(["x", "y"])})
    return pd.DataFrame(rows), pd.DataFrame(gt), pd.DataFrame(de)


def selftest():
    d = tempfile.mkdtemp(prefix="cooc_selftest_")
    ct, gt, de = simulate(assoc=True)
    paths = {}
    for name, df in (("counts", ct), ("gt", gt), ("design", de)):
        paths[name] = os.path.join(d, name + ".tsv")
        df.to_csv(paths[name], sep="\t", index=False)
    ns = argparse.Namespace(counts=paths["counts"], genome_table=paths["gt"], design=paths["design"],
                            group_cols="species,location", allow_missing_metadata=False, domain="A",
                            outdir=os.path.join(d, "out"), nperm=999, seed=1, min_islands=2, min_class_genomes=3,
                            exclude_classes="unclassified", alpha=0.05, meta=None,
                            provisional_classes=PROVISIONAL_DEFAULT)
    oe = run(ns).set_index(["class_a", "class_b"])
    assert oe.loc[("plasmid", "virus"), "direction"] == "co-occur", oe.loc[("plasmid", "virus")]
    # without the injected pairing, the population structure must not create exclusion under the stratified null
    ct0, gt0, de0 = simulate(assoc=False, seed=11)
    for name, df in (("counts", ct0), ("gt", gt0), ("design", de0)):
        df.to_csv(paths[name], sep="\t", index=False)
    ns.outdir = os.path.join(d, "out0")
    oe0 = run(ns)
    assert not (oe0["direction"] == "exclude").any(), oe0
    print("SELFTEST PASS")


# ------------------------------------------------------------------------------------------------ CLI
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", help="per_genome_class_counts.tsv (accession + class count columns)")
    ap.add_argument("--genome-table", help="results/island_summary_per_genome.tsv (contract 2.2); required")
    ap.add_argument("--design", help="species/location table (the --compare table); strata = --group-cols")
    ap.add_argument("--group-cols", default="species,location",
                    help="design columns whose combinations are the permutation strata (default species,location)")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="continue without analysed genomes that lack design metadata (listed on stderr)")
    ap.add_argument("--domain", default="A", choices=sorted(status.DOMAINS),
                    help="run_pipeline.sh -t value; used in labels (the analysis is domain-neutral)")
    ap.add_argument("--outdir", default="results/extra_analyses/mge_cooccurrence")
    ap.add_argument("--nperm", type=int, default=9999, help="label permutations (default 9999)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--min-islands", type=int, default=2,
                    help="test only genomes with at least this many classified islands (default 2)")
    ap.add_argument("--min-class-genomes", type=int, default=3,
                    help="test a class only if at least this many tested genomes carry it (default 3)")
    ap.add_argument("--exclude-classes", default="unclassified",
                    help="classes kept in the label pool but never tested (default unclassified)")
    ap.add_argument("--provisional-classes", default=PROVISIONAL_DEFAULT,
                    help="classes tested as their own provisional class and flagged in tables and figures, never "
                         "merged into another class (default plasmid_score_only: geNomad plasmid score without "
                         "plasmid marker support)")
    ap.add_argument("--alpha", type=float, default=0.05, help="BH q threshold for the direction label")
    ap.add_argument("--meta", help="deprecated and ignored (genome size is no longer used)")
    ap.add_argument("--selftest", action="store_true", help="run the built-in simulation check and exit")
    return ap


def main(argv=None):
    ap = build_parser()
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return 0
    missing = [o for o, v in (("--counts", a.counts), ("--genome-table", a.genome_table)) if not v]
    if missing:
        ap.error("the following arguments are required: " + ", ".join(missing))
    if a.nperm < 99:
        ap.error("--nperm must be >= 99")
    run(a)
    return 0


if __name__ == "__main__":
    status.run_main(main)
