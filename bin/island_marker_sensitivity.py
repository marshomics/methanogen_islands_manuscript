#!/usr/bin/env python3
"""
island_marker_sensitivity.py

Are plasmid replication/partition (Rep/Par), plasmid-hallmark and relaxase (MOB) markers detected less often on
plasmid-like islands of hosts that are phylogenetically far from the clades the marker sets were built from?

Reference set (EA-00). The baseline MGE classifier called an island 'plasmid' either because a plasmid module
(Rep/Par/hallmark) was found (R3) or, without one, because geNomad's plasmid score was high (R6), so the share of
plasmid calls carrying a marker is a property of the decision rules, not a detection rate. The fixed classifier keeps
the two apart: 'plasmid' needs a plasmid replication module, and score-only calls are the provisional class
'plasmid_score_only'. Either way, the class decides nothing here: the reference set is defined without the markers,
as every analysed island whose geNomad plasmid score is >= --score-threshold (default 0.7), whatever class the
pipeline gave it. Score-only islands therefore belong to it by definition, and no class is merged into another. The
detection rate is the share of reference islands with a marker. Rep/Par (from the island annotation) is the primary
outcome; Rep/Par/hallmark and relaxase are secondary (geNomad hallmarks also feed geNomad's score, so the hallmark
outcome is not independent of the reference definition). plasmid_call_composition.tsv reports how the classifier's
calls split by class, decision rule and marker status, labelled as classifier composition, with plasmid and
plasmid_score_only (or, in legacy tables, R3 and R6 'plasmid' calls) on separate rows.

Marker-source clades (EA-03) are a parameter (--source-clades, GTDB rank tokens). For archaea (--domain A) the default
is c__Halobacteria,o__Sulfolobales: the archaeal plasmid replicons and mobilisation genes behind current replicon and
MOB marker sets come mainly from haloarchaeal (e.g. pNRC100, pHV) and Sulfolobales (pRN, pNOB8/pKEF conjugative)
plasmids. There is no default for bacterial domains (B, M, G): pass --source-clades or the analysis is not applicable.

Contrasts (each reported with n islands, n genomes and n host clusters; EA-01, EA-04):
  A. source-clade hosts vs other hosts: detection-rate difference with genome-cluster bootstrap CIs and a
     permutation P with labels permuted among genomes (all islands of a genome move together); needs
     >= --min-genomes-per-group genomes per group.
  B. divergence: patristic distance from each host to the nearest source-clade tip in --tree (host GC is no longer
     used as a proxy). Island-level logistic regression on divergence and log10 island length with cluster-robust
     (host species) standard errors, t reference with G - 1 df; needs >= --min-clusters species.
Hosts without taxonomy are never counted as 'other' (EA-02): they are reported as unmapped in every table. The
per-phylum table groups by phylum and source status, so mixed phyla are split, not labelled by their first row
(EA-05). Nothing is concluded unless it was tested; titles and console lines report estimates, CIs and P values.

Inputs: --class-tsv island_mge_classification.tsv  --genome-table GT  --meta GTDB-format host metadata (taxonomy;
        gtdb_taxonomy or classification column)  [--tree host/GTDB tree with source-clade tips]
        Islands are keyed by island_uid = accession__island_id. Tables written before the collect_islands fix carry
        raw TIGER ids ('|'); they are refused unless --legacy-island-ids converts them with collect_islands'
        safe_island_id rule (raw id kept in tiger_island_id).
Outputs (--outdir): reference_islands.tsv, plasmid_call_composition.tsv, detection_by_phylum.tsv,
        detection_source_vs_divergent.tsv, logistic_fit.tsv, genomad_score_by_gene_detection.tsv,
        metadata_join_report_meta.tsv, meta_id_matches.tsv, analysis_status.tsv, fig_ms_01..04
Exit codes: 0 ok; 1 error; 2 usage; 3 not applicable (no source clades for this domain, no host taxonomy, or neither
contrast testable: e.g. no source-clade host and no --tree).

Run:       island_marker_sensitivity.py --class-tsv CLS --genome-table GT --meta META [--tree T] --domain A --outdir O
Self-test: island_marker_sensitivity.py --selftest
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

matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
COL = {"plasmid": "#0072B2", "source": "#009E73", "divergent": "#D55E00", "grey": "#999999", "dark": "#222222",
       "amber": "#E69F00", "purple": "#7E57C2"}
TAG = "[marker sensitivity]"
DOMAIN_ADJ = {"A": "archaeal", "B": "bacterial", "M": "bacterial (code 4)", "G": "bacterial (code 25)"}
DEFAULT_SOURCE = {"A": "c__Halobacteria,o__Sulfolobales"}
OUTCOMES = {"reppar": "Rep/Par gene", "maint": "Rep/Par/hallmark", "mob": "relaxase (MOB)"}
RANKS = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
MISSING_TOKENS = {"", "NA", "N/A", "na", "n/a", "nan", "NaN", "None", "none", "null", "NULL"}
OUTPUT_FILES = ["reference_islands.tsv", "plasmid_call_composition.tsv", "detection_by_phylum.tsv",
                "detection_source_vs_divergent.tsv", "logistic_fit.tsv", "genomad_score_by_gene_detection.tsv",
                "metadata_join_report_meta.tsv", "metadata_join_report.tsv", "meta_id_matches.tsv",
                "analysis_status.tsv"]
OUTPUT_FIGS = ["fig_ms_01_detection_by_phylum", "fig_ms_02_detection_vs_divergence", "fig_ms_03_source_vs_divergent",
               "fig_ms_04_genomad_score_vs_gene", "fig_ms_02_detection_vs_hostGC"]


# ------------------------------------------------------------------------------------------------ helpers
def log(msg):
    print(f"{TAG} {msg}", file=sys.stderr, flush=True)


def save_fig(fig, outdir, name):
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


def flag(series):
    """0/1 marker flag from a table column (numbers > 0, or yes/true)."""
    s = series.astype(str).str.strip().str.lower()
    num = pd.to_numeric(s.where(~s.isin({x.lower() for x in MISSING_TOKENS})), errors="coerce")
    return ((num > 0) | s.isin({"yes", "true", "y", "t"})).astype(int)


def parse_tax(s):
    out = {v: "" for v in RANKS.values()}
    if not isinstance(s, str):
        return out
    for tok in s.split(";"):
        tok = tok.strip()
        if len(tok) > 3 and tok[1:3] == "__" and tok[0] in RANKS:
            out[RANKS[tok[0]]] = tok[3:]
    return out


def tax_tokens(s):
    return {t.strip() for t in str(s).split(";") if len(t.strip()) > 3 and t.strip()[1:3] == "__"}


def wilson(k, n):
    return stats.wilson(k, n)


def safe_island_id(tiger_id):
    """island_id rule of the fixed collect_islands.py (same code as collect_islands.safe_island_id): TIGER's id with
    '|' replaced by '_', whitespace runs by '_', and runs of '_' collapsed to one ('__' separates the island_uid)."""
    s = (tiger_id or "").strip().replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    return re.sub(r"_{2,}", "_", s)


def ensure_uid(df, what, legacy=False):
    """Key every island by island_uid = accession__island_id (contract section 1).

    Tables written by the fixed collect_islands.py and MGE classifier carry island_id in its safe form, usually with
    island_uid; an island_uid column must equal keys.island_uid(accession, island_id) and be unique. Legacy tables
    (e.g. the June run) carry TIGER's raw ids, which can contain '|' (28 of the 76 June islands, e.g.
    'NoNick.56.HYP|DUF11'). They are refused unless legacy (--legacy-island-ids) is set; then island_id is converted
    with collect_islands' safe_island_id rule, the raw id is kept in tiger_island_id, and island_uid is built from the
    converted id. Islands are never joined on island_id alone."""
    out = df.copy()
    ids = out["island_id"].astype(str)
    conv = ids.map(safe_island_id)
    raw = ids != conv
    if raw.any():
        ex = list(ids[raw].head(3))
        if not legacy:
            raise SystemExit(f"ERROR: {what}: {int(raw.sum())} island id(s) are raw TIGER ids that an island_uid "
                             f"cannot hold (e.g. {ex}); regenerate the table with the fixed collect_islands.py and "
                             "MGE classifier, or pass --legacy-island-ids to convert them with collect_islands' "
                             "safe_island_id rule")
        if "tiger_island_id" not in out.columns:
            out["tiger_island_id"] = ids
        out["island_id"] = conv
        status.warn(f"{what}: --legacy-island-ids: {int(raw.sum())} legacy island id(s) converted with collect_islands' "
                    f"safe_island_id rule (e.g. {ex[0]} -> {safe_island_id(ex[0])}); the raw ids are kept in "
                    "tiger_island_id")
    try:
        built = [keys.island_uid(a, i) for a, i in zip(out["accession"], out["island_id"])]
    except ValueError as e:
        raise SystemExit(f"ERROR: {what}: {e}")
    keys.assert_unique(built, f"island_uid in {what}")
    if "island_uid" in out.columns:
        given = out["island_uid"].astype(str)
        bad = [(u, b) for u, b in zip(given, built) if u not in ("", "nan") and u != b]
        if bad:
            raise SystemExit(f"ERROR: {what}: {len(bad)} island_uid value(s) disagree with accession/island_id, "
                             f"e.g. {bad[:3]}")
    out["island_uid"] = built
    return out


# ---- genome-id resolution (identical copies in island_genome_ecology.py and island_phylo_signal.py;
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


# ---- tree utilities (same as island_phylo_signal.py)
def read_tree(path):
    import dendropy
    try:
        tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    except Exception as e:
        raise SystemExit(f"ERROR: cannot read tree {path}: {e}")
    labels = [lf.taxon.label if lf.taxon is not None else None for lf in tree.leaf_node_iter()]
    if any(lb is None or not str(lb).strip() for lb in labels):
        raise SystemExit(f"ERROR: {path}: tree has unlabelled tips")
    keys.assert_unique(labels, f"tip label in {os.path.basename(path)}")
    return tree


def tree_arrays(tree):
    """Postorder arrays of a dendropy tree: parent, children, branch length (root edge ignored), tip indices and
    labels. Negative or missing branch lengths become 0 (counted)."""
    nodes = list(tree.postorder_node_iter())
    idx = {id(nd): i for i, nd in enumerate(nodes)}
    n = len(nodes)
    parent = np.full(n, -1, dtype=int)
    blen = np.zeros(n)
    children = [[] for _ in range(n)]
    n_missing = n_negative = 0
    for i, nd in enumerate(nodes):
        if nd.parent_node is None:
            continue
        p = idx[id(nd.parent_node)]
        parent[i] = p
        children[p].append(i)
        el = nd.edge.length
        if el is None:
            n_missing += 1
            el = 0.0
        elif el < 0:
            n_negative += 1
            el = 0.0
        blen[i] = float(el)
    root = idx[id(tree.seed_node)]
    tips = np.array([i for i, nd in enumerate(nodes) if nd.is_leaf()], dtype=int)
    labels = [nodes[i].taxon.label for i in tips]
    depth = np.zeros(n)
    for i in range(n - 1, -1, -1):  # reverse postorder = preorder
        if parent[i] >= 0:
            depth[i] = depth[parent[i]] + blen[i]
    return {"parent": parent, "children": children, "blen": blen, "root": root, "tips": tips, "labels": labels,
            "depth": depth, "n_missing_length": n_missing, "n_negative_length": n_negative,
            "root_children": len(children[root])}


def nearest_marked_distance(A, marked_tip):
    """Patristic distance from every tip to the nearest marked tip (two-pass tree dynamic programme, O(n))."""
    n = len(A["parent"])
    mark = np.zeros(n, dtype=bool)
    mark[A["tips"][np.asarray(marked_tip, dtype=bool)]] = True
    down = np.full(n, np.inf)
    for i in range(n):  # postorder
        ch = A["children"][i]
        if not ch:
            down[i] = 0.0 if mark[i] else np.inf
        else:
            down[i] = min(down[c] + A["blen"][c] for c in ch)
    best = down.copy()
    for i in range(n - 1, -1, -1):  # preorder
        p = A["parent"][i]
        if p >= 0:
            best[i] = min(best[i], best[p] + A["blen"][i])
    return best[A["tips"]]


# ------------------------------------------------------------------------------------------------ statistics
def rate_table_row(sub, outcome):
    k, n = int(sub[outcome].sum()), len(sub)
    p, lo, hi = wilson(k, n)
    return k, n, p, lo, hi


def cluster_logit(d, outcome, x_cols, cluster_col):
    """Logistic regression with cluster-robust (CR1) standard errors; t reference with G - 1 df."""
    import statsmodels.api as sm
    X = sm.add_constant(d[x_cols].to_numpy(dtype=float), has_constant="add")
    y = d[outcome].to_numpy(dtype=float)
    g = pd.factorize(d[cluster_col])[0]
    G = int(g.max() + 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = sm.GLM(y, X, family=sm.families.Binomial()).fit(cov_type="cluster",
                                                             cov_kwds={"groups": g, "use_correction": True})
    beta, se = res.params, res.bse
    tq = ss.t.ppf(0.975, G - 1)
    pv = 2 * ss.t.sf(np.abs(beta / se), G - 1)
    return {"beta": beta, "se": se, "p": pv, "ci_low": beta - tq * se, "ci_high": beta + tq * se, "G": G,
            "converged": bool(res.converged)}


# ------------------------------------------------------------------------------------------------ analysis
def load_universe(path):
    try:
        gt = mio.load_genome_table(path)
    except (ValueError, OSError) as e:
        raise SystemExit(f"ERROR: --genome-table: {e}")
    ana = mio.analysed_genomes(gt)
    log(f"genome table: {len(gt)} genome(s); {len(ana)} analysed (status ok/no_islands), "
        f"{len(gt) - len(ana)} excluded by status")
    return gt, ana


def run(args):
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    clear_outputs(outdir)
    rng = np.random.default_rng(args.seed)
    dom = DOMAIN_ADJ[args.domain]
    info = {"script": "island_marker_sensitivity.py", "status": "", "reason": "", "domain": args.domain,
            "score_threshold": args.score_threshold}
    na_reasons = []

    # ---- source clades and domain (EA-03, contract section 4)
    if args.source_clades:
        source = parse_list(args.source_clades)
        src_origin = "--source-clades"
    elif args.domain in DEFAULT_SOURCE:
        source = parse_list(DEFAULT_SOURCE[args.domain])
        src_origin = f"default for domain {args.domain}"
    else:
        source = []
        src_origin = ""
    bad = [s for s in source if not re.match(r"^[dpcofgs]__\S+$", s)]
    if bad:
        raise SystemExit(f"ERROR: --source-clades {bad}: use GTDB rank tokens such as c__Halobacteria")
    info.update({"source_clades": ",".join(source), "source_clades_from": src_origin})

    # ---- islands of analysed genomes
    gt, ana = load_universe(args.genome_table)
    try:
        cls = mio.read_tsv(args.class_tsv)
    except OSError as e:
        raise SystemExit(f"ERROR: --class-tsv: {e}")
    need = ["accession", "island_id", "genomad_plasmid_score"]
    miss = [c for c in need if c not in cls.columns]
    if miss:
        raise SystemExit(f"ERROR: {args.class_tsv}: missing column(s) {miss}")
    cls["accession"] = cls["accession"].map(mio.norm_acc)
    cls = ensure_uid(cls, os.path.basename(args.class_tsv), legacy=args.legacy_island_ids)
    uni = set(ana["accession"])
    out_uni = ~cls["accession"].isin(uni)
    if out_uni.any():
        status.warn(f"{int(out_uni.sum())} island(s) of {cls.loc[out_uni, 'accession'].nunique()} genome(s) that are "
                    "not analysed genomes are ignored")
    isl = cls[~out_uni].copy()
    for c in ("rep_gene", "par_gene", "plasmid_hallmark", "relaxase"):
        if c not in isl.columns:
            status.warn(f"{args.class_tsv}: no column {c!r}; treated as not detected")
            isl[c] = "0"
    isl["reppar"] = (flag(isl["rep_gene"]) | flag(isl["par_gene"])).astype(int)
    isl["maint"] = (isl["reppar"] | flag(isl["plasmid_hallmark"])).astype(int)
    isl["mob"] = flag(isl["relaxase"])
    isl["score"] = pd.to_numeric(isl["genomad_plasmid_score"].replace("", np.nan), errors="coerce")
    isl["length_bp"] = pd.to_numeric(isl.get("length_bp", pd.Series(np.nan, index=isl.index)), errors="coerce")
    for c in ("mge_class", "decision_rule"):
        if c not in isl.columns:
            isl[c] = ""
    n_noscore = int(isl["score"].isna().sum())
    if n_noscore:
        status.warn(f"{n_noscore} island(s) have no geNomad plasmid score and are not in the reference set")
    isl["in_reference_set"] = (isl["score"] >= args.score_threshold).astype(int)
    ref_n = int(isl["in_reference_set"].sum())
    log(f"{len(isl)} island(s) of analysed genomes; reference set (geNomad plasmid score >= {args.score_threshold}, "
        f"any class): {ref_n} island(s) in {isl.loc[isl.in_reference_set == 1, 'accession'].nunique()} genome(s)")
    info.update({"islands_analysed": len(isl), "islands_without_score": n_noscore, "reference_islands": ref_n})

    # ---- classifier composition (not a sensitivity estimate)
    comp = (isl.groupby(["mge_class", "decision_rule"], dropna=False)
            .agg(n_islands=("island_uid", "size"), n_genomes=("accession", "nunique"),
                 with_reppar=("reppar", "sum"), with_rep_par_hallmark=("maint", "sum"), with_relaxase=("mob", "sum"),
                 in_reference_set=("in_reference_set", "sum"), median_genomad_plasmid_score=("score", "median"))
            .reset_index())
    comp["note"] = ("classifier composition: how calls split by decision rule and marker status; "
                    "not a marker-sensitivity estimate")
    legacy_so = (comp["mge_class"] == "plasmid") & comp["decision_rule"].astype(str).str.startswith("R6")
    comp["class_note"] = np.select(
        [comp["mge_class"] == "plasmid_score_only", legacy_so],
        ["provisional class: geNomad plasmid score without plasmid marker support; reported on its own rows, "
         "never merged into plasmid",
         "legacy classification: score-only 'plasmid' call (rule R6); the fixed classifier calls it "
         "plasmid_score_only"], "")
    n_legacy = int(comp.loc[legacy_so, "n_islands"].sum())
    if n_legacy:
        status.warn(f"{os.path.basename(args.class_tsv)}: {n_legacy} 'plasmid' call(s) rest on the geNomad score alone "
                    "(rule R6; table written before the MGE classifier fix, which calls them plasmid_score_only); "
                    "they are reported as such in plasmid_call_composition.tsv, and the reference set does not use "
                    "classes")
    mio.write_tsv_atomic(comp, os.path.join(outdir, "plasmid_call_composition.tsv"))

    # ---- fig 4: geNomad score by marker status over all analysed islands (descriptive)
    _fig_score(isl, args.score_threshold, dom, outdir)
    sc = []
    for lab, sub in (("Rep/Par/hallmark detected", isl[isl.maint == 1]), ("no Rep/Par/hallmark", isl[isl.maint == 0])):
        sc.append({"group": lab, "n_islands": len(sub), "n_genomes": sub["accession"].nunique(),
                   "median_genomad_plasmid_score": float(sub["score"].median()) if len(sub) else np.nan,
                   "n_score_ge_threshold": int((sub["score"] >= args.score_threshold).sum()),
                   "scope": "all analysed islands (every class)"})
    mio.write_tsv_atomic(pd.DataFrame(sc), os.path.join(outdir, "genomad_score_by_gene_detection.tsv"))

    if not source:
        na_reasons.append(f"no default marker-source clades for domain {args.domain} ({dom}); pass --source-clades")

    # ---- host taxonomy
    hosts = sorted(isl["accession"].unique())
    tax_col = None
    md_full = None
    if not args.meta:
        na_reasons.append("no host taxonomy: pass --meta (GTDB-format table with gtdb_taxonomy or classification)")
        isl["host_mapped"] = 0
        for r in RANKS.values():
            isl["host_" + r] = ""
        isl["is_source"] = np.nan
    else:
        md0 = mio.read_tsv(args.meta, nrows=0)
        cands = [args.taxonomy_col] if args.taxonomy_col else ["gtdb_taxonomy", "classification"]
        tax_col = next((c for c in cands if c in md0.columns), None)
        if tax_col is None:
            raise SystemExit(f"ERROR: {args.meta}: no taxonomy column among {cands}")
        md, _rep, matches, md_full = load_meta_resolved(
            args.meta, args.meta_key, hosts, args.allow_missing_metadata,
            os.path.join(outdir, "metadata_join_report_meta.tsv"), args.min_match_fraction, "--meta",
            required=[tax_col], what="host genome(s)")
        mio.write_tsv_atomic(matches, os.path.join(outdir, "meta_id_matches.tsv"))
        tax = md.set_index("accession")[tax_col]
        tax = tax.where(~tax.astype(str).isin(MISSING_TOKENS))
        isl["taxonomy"] = isl["accession"].map(tax)
        isl["host_mapped"] = isl["taxonomy"].notna().astype(int)
        parsed = isl["taxonomy"].map(parse_tax)
        for r in RANKS.values():
            isl["host_" + r] = [p[r] for p in parsed]
        src = set(source)
        isl["is_source"] = [(1.0 if tax_tokens(t) & src else 0.0) if isinstance(t, str) else np.nan
                            for t in isl["taxonomy"]]
        doms = set(isl.loc[isl.host_mapped == 1, "host_domain"]) - {""}
        exp_dom = "Archaea" if args.domain == "A" else "Bacteria"
        if doms and doms != {exp_dom}:
            status.warn(f"host taxonomy domains {sorted(doms)} differ from --domain {args.domain} ({exp_dom})")
    n_unmapped = int((isl["host_mapped"] == 0).sum())
    info.update({"hosts": len(hosts), "hosts_mapped": int(isl.loc[isl.host_mapped == 1, "accession"].nunique()),
                 "islands_unmapped_host": n_unmapped})

    # ---- cluster unit for the divergence model (host species)
    cluster_col, cluster_level = "accession", "genome"
    if args.design:
        group_cols = parse_list(args.group_cols)
        dmd, _ = mio.load_metadata(args.design, universe=hosts, key="accession", required=group_cols[:1],
                                   allow_missing=args.allow_missing_metadata,
                                   report_path=os.path.join(outdir, "metadata_join_report.tsv"))
        isl["design_species"] = isl["accession"].map(dmd.set_index("accession")[group_cols[0]])
    if (isl["host_mapped"] == 1).any() and (isl.loc[isl.host_mapped == 1, "host_species"] != "").all():
        isl["cluster"] = np.where(isl["host_species"] != "", isl["host_species"], isl["accession"])
        cluster_col, cluster_level = "cluster", "GTDB species"
    elif "design_species" in isl.columns and isl["design_species"].notna().all():
        isl["cluster"] = isl["design_species"]
        cluster_col, cluster_level = "cluster", "design species"
    info["cluster_level"] = cluster_level

    ref = isl[isl["in_reference_set"] == 1].copy()

    # ---- per-phylum table (EA-05)
    ref["source_status"] = np.where(ref["is_source"].isna(), "unmapped",
                                    np.where(ref["is_source"] == 1, "source clade", "other"))
    prow = []
    for (ph, stt), sub in ref.groupby([ref["host_phylum"].replace("", "unknown"), "source_status"]):
        for o, lab in OUTCOMES.items():
            k, n, p, lo, hi = rate_table_row(sub, o)
            prow.append({"phylum": ph, "source_status": stt, "marker": lab, "n_islands": n,
                         "n_genomes": sub["accession"].nunique(), "k": k, "rate": p, "wilson_lo": lo, "wilson_hi": hi,
                         "ci_note": "island-level Wilson interval (descriptive; islands of a genome are not "
                                    "independent)"})
    byph = pd.DataFrame(prow, columns=["phylum", "source_status", "marker", "n_islands", "n_genomes", "k", "rate",
                                       "wilson_lo", "wilson_hi", "ci_note"])
    byph["reference_islands_total"] = len(ref)
    byph["reference_islands_host_unmapped"] = int((ref["source_status"] == "unmapped").sum())
    mio.write_tsv_atomic(byph, os.path.join(outdir, "detection_by_phylum.tsv"))
    _fig_phylum(byph, source, dom, outdir)

    # ---- contrast A: source clade vs other hosts
    known = ref[ref["is_source"].notna()].copy()
    known["group"] = np.where(known["is_source"] == 1, "source clade", "other")
    ng = known.groupby("group")["accession"].nunique().to_dict()
    n_src, n_oth = int(ng.get("source clade", 0)), int(ng.get("other", 0))
    testable_a = bool(source) and n_src >= args.min_genomes_per_group and n_oth >= args.min_genomes_per_group
    why_a = ("" if testable_a else
             ("no marker-source clades defined" if not source else
              f"{n_src} source-clade and {n_oth} other host genome(s) with reference islands "
              f"(need >= {args.min_genomes_per_group} each)"))
    arows = []
    for o, lab in OUTCOMES.items():
        row = {"marker": lab, "outcome": o}
        for gname in ("source clade", "other"):
            sub = known[known["group"] == gname]
            k = int(sub[o].sum())
            pre = "source" if gname == "source clade" else "other"
            row.update({f"{pre}_n_islands": len(sub), f"{pre}_n_genomes": sub["accession"].nunique(),
                        f"{pre}_n_species": int(sub[cluster_col].nunique()) if cluster_col != "accession" else np.nan,
                        f"{pre}_k": k, f"{pre}_rate": k / len(sub) if len(sub) else np.nan})
            if len(sub) and sub["accession"].nunique() >= 2:
                bc = stats.cluster_bootstrap_ci(sub, "accession", lambda u, o=o: u[o].mean(), B=args.nboot,
                                                seed=args.seed)
                row.update({f"{pre}_ci_low": bc["ci_low"], f"{pre}_ci_high": bc["ci_high"]})
            else:
                row.update({f"{pre}_ci_low": np.nan, f"{pre}_ci_high": np.nan})
        row.update({"unmapped_n_islands": int((ref["source_status"] == "unmapped").sum()),
                    "unmapped_n_genomes": ref.loc[ref.source_status == "unmapped", "accession"].nunique()})
        if testable_a:
            def diff(u, o=o):
                a = u.loc[u["group"] == "source clade", o]
                b = u.loc[u["group"] == "other", o]
                return a.mean() - b.mean() if len(a) and len(b) else np.nan
            pt = stats.genome_permutation_test(known, "accession", "group", diff, permutations=args.nperm,
                                               seed=args.seed)
            bc = stats.cluster_bootstrap_ci(known, "accession", diff, B=args.nboot, seed=args.seed)
            row.update({"difference_source_minus_other": pt["statistic"], "diff_ci_low": bc["ci_low"],
                        "diff_ci_high": bc["ci_high"], "p_perm_genomes": pt["p"], "permutations": pt["permutations"],
                        "note": "labels permuted among genomes; CIs by genome-cluster bootstrap"})
        else:
            row.update({"difference_source_minus_other": np.nan, "diff_ci_low": np.nan, "diff_ci_high": np.nan,
                        "p_perm_genomes": np.nan, "permutations": 0, "note": f"not tested: {why_a}"})
        arows.append(row)
    sv = pd.DataFrame(arows)
    sv["q_BH"] = stats.bh(sv["p_perm_genomes"].values)
    mio.write_tsv_atomic(sv, os.path.join(outdir, "detection_source_vs_divergent.tsv"))
    _fig_contrast(sv, testable_a, why_a, len(known), dom, outdir)
    if not testable_a:
        na_reasons.append(f"source-vs-other contrast not testable: {why_a}")

    # ---- contrast B: divergence from the source clades on --tree
    ref["divergence"] = np.nan
    brow = []
    why_b = ""
    if not args.tree:
        why_b = "no --tree (patristic distance to the source clades needs a tree containing them)"
    elif not source:
        why_b = "no marker-source clades defined"
    elif md_full is None:
        why_b = "no --meta taxonomy to locate source-clade tips"
    else:
        tree = read_tree(args.tree)
        A = tree_arrays(tree)
        tips = A["labels"]
        try:
            host_tip = resolve_ids(hosts, tips, what="tree tip")
            tip_meta = resolve_ids(tips, md_full[args.meta_key], what="tree tip in --meta")
        except ValueError as e:
            raise SystemExit(f"ERROR: {e}")
        tax_full = md_full.set_index(args.meta_key)[tax_col]
        src = set(source)
        tip_src = np.array([bool(tax_tokens(tax_full.get(tip_meta[t][0], "")) & src) if t in tip_meta else False
                            for t in tips])
        host_src = isl.drop_duplicates("accession").set_index("accession")["is_source"]
        tip_of = {v[0]: h for h, v in host_tip.items()}
        for i, t in enumerate(tips):
            if t in tip_of and host_src.get(tip_of[t]) == 1:
                tip_src[i] = True
        log(f"tree: {len(tips)} tips, {int(tip_src.sum())} in source clades, {len(host_tip)} of {len(hosts)} hosts "
            "matched")
        if not tip_src.any():
            why_b = f"no tip of {os.path.basename(args.tree)} belongs to the source clades {source}"
        else:
            dist = nearest_marked_distance(A, tip_src)
            dmap = {tips[i]: dist[i] for i in range(len(tips))}
            ref["divergence"] = ref["accession"].map(lambda h: dmap.get(host_tip[h][0], np.nan)
                                                     if h in host_tip else np.nan)
            # hosts without taxonomy stay out of every contrast (EA-02), also when their tip is on the tree
            n_unm = int((ref["host_mapped"] == 0).sum())
            d = ref[ref["host_mapped"] == 1].dropna(subset=["divergence", "length_bp"])
            n_off = int((ref["host_mapped"] == 1).sum()) - len(d)
            d = d[d["length_bp"] > 0].copy()
            n_cl = d[cluster_col].nunique() if len(d) else 0
            if n_cl < args.min_clusters:
                why_b = (f"{n_cl} host {cluster_level} cluster(s) with reference islands on the tree "
                         f"(need >= {args.min_clusters})")
            elif d["divergence"].nunique() < 2:
                why_b = "divergence does not vary among hosts"
            else:
                d["div_z"] = (d["divergence"] - d["divergence"].mean()) / d["divergence"].std(ddof=0)
                d["len_z"] = np.log10(d["length_bp"])
                d["len_z"] = (d["len_z"] - d["len_z"].mean()) / d["len_z"].std(ddof=0)
                for o, lab in OUTCOMES.items():
                    base = {"marker": lab, "outcome": o, "n_islands": len(d), "n_genomes": d["accession"].nunique(),
                            "n_clusters": n_cl, "cluster_level": cluster_level, "events": int(d[o].sum()),
                            "divergence_sd": float(d["divergence"].std(ddof=0)), "n_reference_islands": len(ref),
                            "excluded_unmapped_host": n_unm, "excluded_not_on_tree_or_no_length": n_off}
                    if d[o].nunique() < 2:
                        brow.append({**base, "note": "not tested: outcome has no variation"})
                        continue
                    try:
                        r = cluster_logit(d, o, ["div_z", "len_z"], cluster_col)
                    except Exception as e:
                        brow.append({**base, "note": f"not estimable: {type(e).__name__}: {e}"})
                        continue
                    big = np.abs(r["beta"][1]) > 15 or not np.isfinite(r["se"][1])
                    brow.append({**base, "OR_per_SD_divergence": float(np.exp(r["beta"][1])),
                                 "OR_ci_low": float(np.exp(r["ci_low"][1])), "OR_ci_high": float(np.exp(r["ci_high"][1])),
                                 "p_cluster_robust": float(r["p"][1]),
                                 "OR_per_SD_log10_length": float(np.exp(r["beta"][2])),
                                 "p_length": float(r["p"][2]), "converged": r["converged"],
                                 "note": ("possible separation; estimate unreliable" if big else
                                          f"cluster-robust SE by {cluster_level}, t({r['G'] - 1})")})
                _fig_divergence(d, brow, dom, outdir)
    lf = pd.DataFrame(brow)
    if len(lf):
        if "p_cluster_robust" not in lf.columns:
            lf["p_cluster_robust"] = np.nan
        lf["q_BH"] = stats.bh(lf["p_cluster_robust"].values)
    else:
        lf = pd.DataFrame([{"marker": lab, "outcome": o, "note": f"not tested: {why_b}"} for o, lab in OUTCOMES.items()])
    mio.write_tsv_atomic(lf, os.path.join(outdir, "logistic_fit.tsv"))
    testable_b = "p_cluster_robust" in lf.columns and lf["p_cluster_robust"].notna().any()
    if not testable_b:
        na_reasons.append(f"divergence model not testable: {why_b or 'no outcome estimable'}")

    keep_cols = (["island_uid", "accession", "island_id"] + (["tiger_island_id"] if "tiger_island_id" in isl else [])
                 + ["mge_class", "decision_rule", "score", "in_reference_set", "reppar", "maint", "mob", "length_bp",
                    "host_mapped", "host_phylum", "host_class", "host_order", "host_species", "is_source"])
    out_isl = isl[keep_cols].rename(columns={"score": "genomad_plasmid_score"})
    out_isl["divergence"] = ref["divergence"].reindex(isl.index)   # ref is a row subset of isl (same index)
    mio.write_tsv_atomic(out_isl, os.path.join(outdir, "reference_islands.tsv"))

    # ---- console summary: only computed statements
    print("== marker sensitivity ==")
    print(f"reference set: {ref_n} island(s) with geNomad plasmid score >= {args.score_threshold} (any class) in "
          f"{ref['accession'].nunique()} genome(s); {int((ref['source_status'] == 'unmapped').sum())} with unmapped "
          "host taxonomy")
    for o, lab in OUTCOMES.items():
        k, n = int(ref[o].sum()), len(ref)
        p, lo, hi = wilson(k, n)
        print(f"  {lab} detected: {k}/{n}" + (f" ({p:.1%}; island-level Wilson 95% CI {lo:.1%}-{hi:.1%})" if n else ""))
    for r in sv.itertuples():
        if np.isfinite(r.p_perm_genomes):
            print(f"  source vs other, {r.marker}: {r.source_rate:.1%} ({r.source_k}/{r.source_n_islands}, "
                  f"{r.source_n_genomes} genomes) vs {r.other_rate:.1%} ({r.other_k}/{r.other_n_islands}, "
                  f"{r.other_n_genomes} genomes); difference {r.difference_source_minus_other:+.3f} "
                  f"[{r.diff_ci_low:+.3f}, {r.diff_ci_high:+.3f}], genome-permutation P = {r.p_perm_genomes:.3g}, "
                  f"q = {r.q_BH:.3g}")
    if not testable_a:
        print(f"  source vs other: not tested ({why_a})")
    if testable_b:
        for r in lf.itertuples():
            if np.isfinite(getattr(r, "p_cluster_robust", np.nan)):
                print(f"  divergence, {r.marker}: OR per SD = {r.OR_per_SD_divergence:.2f} [{r.OR_ci_low:.2f}, "
                      f"{r.OR_ci_high:.2f}], P = {r.p_cluster_robust:.3g} (n = {r.n_islands} islands, "
                      f"{r.n_genomes} genomes, {r.n_clusters} {cluster_level} clusters)")
    else:
        print(f"  divergence model: not tested ({why_b or 'no outcome estimable'})")
    info.update({"source_genomes": n_src, "other_genomes": n_oth, "contrast_source_vs_other": "tested" if testable_a
                 else f"not tested: {why_a}", "contrast_divergence": "tested" if testable_b else
                 f"not tested: {why_b or 'no outcome estimable'}"})
    if not (testable_a or testable_b):
        info.update({"status": "not_applicable", "reason": "; ".join(na_reasons)})
        write_status(outdir, info)
        raise status.NotApplicable("marker sensitivity: " + "; ".join(na_reasons))
    info["status"] = "ok"
    write_status(outdir, info)
    print(f"figures + tables -> {outdir}")
    return {"islands": out_isl, "source_vs_other": sv, "logistic": lf, "by_phylum": byph, "composition": comp}


def yerr_pair(rate, lo, hi):
    rate, lo, hi = (np.asarray(v, float) for v in (rate, lo, hi))
    return np.vstack([np.nan_to_num(np.clip(rate - lo, 0, None)), np.nan_to_num(np.clip(hi - rate, 0, None))])


def _fig_score(isl, thr, dom, outdir):
    groups = [("Rep/Par/hallmark\ndetected", isl[isl.maint == 1]), ("no Rep/Par/\nhallmark", isl[isl.maint == 0])]
    data = [g["score"].dropna().values for _, g in groups]
    if not any(len(x) for x in data):
        return
    fig, ax = plt.subplots(figsize=(4.8, 4.0))
    pos = [i + 1 for i, x in enumerate(data) if len(x)]
    bx = ax.boxplot([x for x in data if len(x)], positions=pos, patch_artist=True, widths=0.55, showfliers=False)
    for patch, c in zip(bx["boxes"], [COL["source"], COL["divergent"]]):
        patch.set_facecolor(c)
        patch.set_alpha(0.8)
    for i, x in enumerate(data):
        if len(x):
            ax.scatter(np.full(len(x), i + 1) + np.random.default_rng(i).uniform(-0.12, 0.12, len(x)), x, s=8,
                       color=COL["dark"], alpha=0.6, zorder=3)
    ax.axhline(thr, ls="--", lw=0.8, color=COL["grey"])
    ax.text(0.55, thr + 0.01, f"reference-set threshold {thr}", fontsize=6.5, color=COL["grey"])
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"{lab}\n(n={len(x)})" for (lab, _), x in zip(groups, data)], fontsize=7)
    ax.set_ylabel("geNomad plasmid score")
    ax.set_ylim(0, 1.02)
    med = [f"{np.median(x):.2f}" if len(x) else "NA" for x in data]
    ax.set_title(f"geNomad plasmid score by marker detection\nall {len(isl)} analysed islands ({dom} hosts); "
                 f"medians {med[0]} vs {med[1]}", fontsize=8)
    save_fig(fig, outdir, "fig_ms_04_genomad_score_vs_gene")


def _fig_phylum(byph, source, dom, outdir):
    show = byph[(byph["marker"] == OUTCOMES["reppar"]) & (byph["n_islands"] > 0)].copy()
    if not len(show):
        return
    show = show.sort_values(["rate", "n_islands"])
    fig, ax = plt.subplots(figsize=(6.4, max(2.6, 0.34 * len(show) + 1.2)))
    yp = np.arange(len(show))
    colors = [COL["source"] if s == "source clade" else COL["grey"] if s == "unmapped" else COL["plasmid"]
              for s in show["source_status"]]
    ax.barh(yp, show["rate"], color=colors, edgecolor=COL["dark"], linewidth=0.4)
    ax.errorbar(show["rate"], yp, xerr=yerr_pair(show["rate"], show["wilson_lo"], show["wilson_hi"]), fmt="none",
                ecolor=COL["dark"], elinewidth=0.7, capsize=2)
    ax.set_yticks(yp)
    ax.set_yticklabels([f"{p} [{s}] (n={n} islands, {g} genomes)" for p, s, n, g in
                        zip(show["phylum"], show["source_status"], show["n_islands"], show["n_genomes"])], fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of reference islands with a Rep/Par gene (Wilson 95% CI, island level)")
    ax.set_title(f"Rep/Par detection by host phylum and source status ({dom} hosts)\nsource clades: "
                 f"{', '.join(source) if source else 'none defined'}", fontsize=8)
    save_fig(fig, outdir, "fig_ms_01_detection_by_phylum")


def _fig_contrast(sv, testable, why, n_known, dom, outdir):
    fig, ax = plt.subplots(figsize=(5.8, 3.9))
    x = np.arange(len(sv))
    w = 0.38
    for i, (pre, c, lab) in enumerate((("source", COL["source"], "source-clade hosts"),
                                       ("other", COL["divergent"], "other hosts"))):
        ax.bar(x + (i - 0.5) * w, sv[f"{pre}_rate"].fillna(0), w, color=c, edgecolor=COL["dark"], linewidth=0.4,
               label=f"{lab} (n={int(sv[f'{pre}_n_islands'].iloc[0])} islands, "
                     f"{int(sv[f'{pre}_n_genomes'].iloc[0])} genomes)")
        ax.errorbar(x + (i - 0.5) * w, sv[f"{pre}_rate"], fmt="none", ecolor=COL["dark"], elinewidth=0.7, capsize=2,
                    yerr=yerr_pair(sv[f"{pre}_rate"], sv[f"{pre}_ci_low"], sv[f"{pre}_ci_high"]))
    ax.set_xticks(x)
    ax.set_xticklabels(sv["marker"])
    ax.set_ylabel("detection rate among reference islands")
    ax.set_ylim(0, 1.05)
    if testable:
        parts = [f"{r.marker}: diff {r.difference_source_minus_other:+.2f} "
                 f"[{r.diff_ci_low:+.2f}, {r.diff_ci_high:+.2f}], P={r.p_perm_genomes:.2g}" for r in sv.itertuples()]
        ttl = "Marker detection, source-clade vs other hosts\n" + "\n".join(parts)
    else:
        ttl = f"Marker detection, source-clade vs other hosts\nnot tested: {why}"
    ax.set_title(ttl, fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    save_fig(fig, outdir, "fig_ms_03_source_vs_divergent")


def _fig_divergence(d, brow, dom, outdir):
    r = next((b for b in brow if b["outcome"] == "reppar" and "OR_per_SD_divergence" in b), None)
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    q = pd.qcut(d["divergence"], min(6, d["divergence"].nunique()), duplicates="drop")
    emp = d.groupby(q, observed=True).agg(x=("divergence", "median"), k=("reppar", "sum"), n=("reppar", "size"))
    ci = np.array([stats.wilson(k, n) for k, n in zip(emp["k"], emp["n"])])
    ax.errorbar(emp["x"], ci[:, 0], yerr=yerr_pair(ci[:, 0], ci[:, 1], ci[:, 2]), fmt="o", color=COL["plasmid"],
                ecolor=COL["grey"], capsize=2, label="observed (divergence sextiles; Wilson CI)")
    ax.set_xlabel("patristic distance from host to the nearest source-clade tip")
    ax.set_ylabel("P(Rep/Par gene detected)")
    ax.set_ylim(0, 1)
    if r is not None:
        ttl = (f"Rep/Par detection vs host divergence: OR per SD = {r['OR_per_SD_divergence']:.2f} "
               f"[{r['OR_ci_low']:.2f}, {r['OR_ci_high']:.2f}], P = {r['p_cluster_robust']:.2g}\n"
               f"{r['n_islands']} islands, {r['n_genomes']} genomes, {r['n_clusters']} {r['cluster_level']} "
               "clusters; adjusted for log10 island length")
    else:
        ttl = "Rep/Par detection vs host divergence (model not estimable)"
    ax.set_title(ttl, fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False)
    save_fig(fig, outdir, "fig_ms_02_detection_vs_divergence")


# ------------------------------------------------------------------------------------------------ self-test
def simulate(n_src=40, n_oth=60, seed=0):
    """Synthetic survey with plasmid-like islands in source-clade and other hosts and a known detection gap."""
    rng = np.random.default_rng(seed)
    rows, gt, meta = [], [], []
    for i in range(n_src + n_oth):
        acc = f"GCA_{i:09d}.1"
        src = i < n_src
        taxo = ("d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;f__F;g__G;s__S" + str(i % 15)
                if src else "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__O;f__F;g__G;s__T" + str(i % 20))
        n_isl = int(rng.integers(1, 4))
        for j in range(n_isl):
            score = float(rng.uniform(0.75, 0.99)) if rng.random() < 0.7 else float(rng.uniform(0.0, 0.6))
            det = rng.random() < (0.8 if src else 0.3)
            # fixed MGE classifier semantics: 'plasmid' needs a marker (R3); score-only calls are plasmid_score_only
            rows.append({"accession": acc, "island_id": f"NoNick.{j}.X",
                         "mge_class": "plasmid" if det else ("plasmid_score_only" if score >= 0.7 else "other"),
                         "decision_rule": "R3 plasmid_replication_module" if det else
                         ("R6 genomad_plasmid_score_only" if score >= 0.7 else "R7 no_mge_module"),
                         "rep_gene": int(det), "par_gene": 0, "relaxase": 0, "plasmid_hallmark": 0,
                         "genomad_plasmid_score": round(score, 3), "length_bp": int(rng.uniform(5e3, 6e4))})
        gt.append({"genome": acc, "accession": acc, "status": "ok", "n_islands": n_isl})
        meta.append({"accession": "GB_" + acc, "gtdb_taxonomy": taxo})
    return pd.DataFrame(rows), pd.DataFrame(gt), pd.DataFrame(meta)


def selftest():
    d = tempfile.mkdtemp(prefix="marker_selftest_")
    cls, gt, meta = simulate()
    for k, df in (("cls", cls), ("gt", gt), ("meta", meta)):
        df.to_csv(os.path.join(d, k + ".tsv"), sep="\t", index=False)
    ns = build_parser().parse_args(["--class-tsv", os.path.join(d, "cls.tsv"), "--genome-table",
                                    os.path.join(d, "gt.tsv"), "--meta", os.path.join(d, "meta.tsv"), "--outdir",
                                    os.path.join(d, "out"), "--nperm", "999", "--nboot", "300"])
    res = run(ns)
    sv = res["source_vs_other"].set_index("outcome")
    assert sv.loc["reppar", "p_perm_genomes"] < 0.01 and sv.loc["reppar", "difference_source_minus_other"] > 0.2
    ri = res["islands"]
    # the reference set ignores the classifier's class and decision rule (score-only calls belong to it)
    assert set(ri.loc[ri.in_reference_set == 1, "mge_class"]) >= {"plasmid", "plasmid_score_only"}
    assert set(ri.loc[ri.in_reference_set == 1, "decision_rule"]) >= {"R3 plasmid_replication_module",
                                                                       "R6 genomad_plasmid_score_only"}
    print("SELFTEST PASS")


# ------------------------------------------------------------------------------------------------ CLI
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--class-tsv", help="island_mge_classification.tsv (one row per island)")
    ap.add_argument("--legacy-island-ids", action="store_true",
                    help="convert raw TIGER island ids of tables written before the collect_islands fix (e.g. the "
                         "June run; ids with '|') with collect_islands' safe_island_id rule")
    ap.add_argument("--genome-table", help="results/island_summary_per_genome.tsv (contract 2.2); required")
    ap.add_argument("--meta", help="GTDB-format host metadata with a taxonomy column (gtdb_taxonomy/classification)")
    ap.add_argument("--gtdb-meta", dest="meta", help="alias of --meta")
    ap.add_argument("--meta-key", default="accession",
                    help="key column of --meta: genome ids or GTDB/assembly accessions (default accession)")
    ap.add_argument("--taxonomy-col", default="", help="taxonomy column of --meta (default gtdb_taxonomy, then "
                                                       "classification)")
    ap.add_argument("--tree", help="tree containing the hosts and source-clade genomes (e.g. GTDB-Tk de novo / "
                                   "classify tree); enables the divergence model")
    ap.add_argument("--source-clades", default="",
                    help="GTDB rank tokens of the marker-source clades; default for --domain A: "
                         f"{DEFAULT_SOURCE['A']}; no default for B/M/G")
    ap.add_argument("--score-threshold", type=float, default=0.7,
                    help="geNomad plasmid score defining the reference set (default 0.7)")
    ap.add_argument("--design", help="species/location table; its first --group-cols column is the cluster unit when "
                                     "GTDB species are unavailable")
    ap.add_argument("--group-cols", default="species,location")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="continue without hosts that lack metadata (reported as unmapped, never as 'other')")
    ap.add_argument("--min-match-fraction", type=float, default=0.5,
                    help="stop when fewer than this fraction of host genomes match --meta (default 0.5)")
    ap.add_argument("--domain", default="A", choices=sorted(status.DOMAINS), help="run_pipeline.sh -t value")
    ap.add_argument("--min-genomes-per-group", type=int, default=3,
                    help="source-vs-other test needs this many host genomes per group (default 3)")
    ap.add_argument("--min-clusters", type=int, default=10,
                    help="divergence model needs this many host species clusters (default 10)")
    ap.add_argument("--nperm", type=int, default=9999, help="genome-level permutations (default 9999)")
    ap.add_argument("--nboot", type=int, default=2000, help="genome-cluster bootstrap replicates (default 2000)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default="results/extra_analyses/marker_sensitivity")
    ap.add_argument("--selftest", action="store_true", help="run the built-in simulation check and exit")
    return ap


def main(argv=None):
    ap = build_parser()
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return 0
    missing = [o for o, v in (("--class-tsv", a.class_tsv), ("--genome-table", a.genome_table)) if not v]
    if missing:
        ap.error("the following arguments are required: " + ", ".join(missing))
    if not 0 <= a.score_threshold <= 1:
        ap.error("--score-threshold must be in [0, 1]")
    run(a)
    return 0


if __name__ == "__main__":
    status.run_main(main)
