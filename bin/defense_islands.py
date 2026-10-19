#!/usr/bin/env python3
"""
defense_islands.py
==================

Anti-phage defense systems (DefenseFinder) in the context of genomic islands.

Inputs
------
  --defensefinder FILE|DIR  DefenseFinder systems table(s): sys_id, type, subtype, activity, protein_in_syst, ...
                            Either one combined table with a 'genome' column, or a directory of per-genome
                            DefenseFinder outputs (*_defense_finder_systems.tsv; the genome is the file prefix
                            or the parent directory, whichever is a GFF stem).
  --gff-dir DIR             GFF3 files, one per genome (<genome>.gff[3][.gz]) - the annotation DefenseFinder
                            was run on. Every CDS is indexed under all of its aliases (ID, locus_tag, protein_id,
                            Name, gene, old_locus_tag, Alias, and the aliases of its Parent gene).
  --island-calls FILE       island_calls.tsv (collect_islands.py).
  --island-classification FILE  island_mge_classification.tsv (classify_and_analyze_islands.py), joined on
                            island_uid; it takes precedence over an mge_class column of island_calls. Classes are
                            used as given: IME, plasmid_score_only and unclassified are strata of their own and are
                            never merged into ICE, plasmid or other.
  --genome-table FILE       island_summary_per_genome.tsv: the analysed genome universe (status ok/no_islands).
  --replicon-summary FILE   replicon_summary.tsv (TIGER replicon names and lengths).
  --genome-list FILE        logs/genomes.list (input assemblies): contig sequences for identity-based mapping.
  --contig-map FILE         optional explicit map: accession, gff_contig, replicon.
  --metadata FILE           accession + grouping columns (--group-cols, default species,location).
  --families FILE           island_families.tsv (island_uid -> family_id) from cluster_islands.py.

Method
------
1. Activity (DC-02). Only systems whose DefenseFinder 'activity' is Defense are defense systems. Antidefense
   systems (e.g. Anti_CRISPR) are reported in separate antidefense_* tables and a figure, never as defense.
   Tables without an activity column fall back to the type prefix ('Anti_' = antidefense).
2. Proteins (DC-00, DC-12). DefenseFinder protein ids are looked up in the GFF of their own genome only
   (key = (genome, protein id)); ID-type aliases first, then Name/gene. An id that matches several CDS of a
   genome is ambiguous and left unmapped. Without a genome column a system's genome is the single GFF that
   contains its proteins; proteins found in several GFFs abort the run.
3. Contigs (DC-10). GFF contigs are mapped to the island replicons of the same genome one-to-one, by
   (a) --contig-map, (b) identical name, (c) identical sequence (MD5 of the GFF ##FASTA or <stem>.fna next
   to the GFF vs the input assembly from --genome-list), (d) identical ##sequence-region length that is
   unique on both sides. Anything else is unresolved or ambiguous; counts per method are in
   defense_mapping_qc.tsv and every contig is listed in defense_contig_map.tsv.
4. Placement (DC-11, DC-14). A gene is inside an island when its midpoint lies in the island. A system is
   island-borne under --island-rule (default 'majority': more than half of its mapped genes inside islands;
   'all'; 'any' = at least one gene, reported as on_island_any for sensitivity). Systems without coordinates
   or on unresolved contigs get on_island = NA and are excluded from every test (counted in the QC table);
   the run fails when fewer than --min-mapped-fraction of the systems of analysed genomes can be placed.
5. Gene level (DC-00, DC-01). defense_enrichment.tsv counts every CDS once (defense = the CDS of a mapped
   protein of a Defense system); d_on + d_off is checked against the number of distinct mapped defense CDS.
   Rows for the genomes with islands (as in the baseline) and for all analysed genomes. The table is
   descriptive (genes of one system are not independent draws): no p-value.
6. System level (DC-01; systems of genomes with islands, also for 7). Observed island-borne systems vs the
   number expected if every system were placed
   uniformly at random on its own genome with its gene layout (both orientations) and the same rule;
   O/E with a genome-cluster bootstrap CI and an exact Poisson-binomial p (defense_system_enrichment.tsv).
7. Subtypes (DC-03, DC-07, DC-13). Subtype vs other subtypes x on/off island. Primary test with --families:
   Fisher exact on acquisitions (on-island systems collapsed to distinct (island family, subtype) pairs);
   without families: exact conditional test stratified by genome (on-island status permuted within genomes,
   R mantelhaen.test(exact=TRUE)). Conditional-MLE odds ratios with exact CIs; BH over subtypes.
   fig_def_07: red = enriched (q<0.05, OR>1), blue = depleted (q<0.05, OR<1), grey = not significant.
8. Groups (DC-04, DC-05, DC-06, DC-08, DC-09). Genome is the unit; the universe is the analysed genomes with
   a GFF and metadata, zero-load genomes included. Load: stats.count_glm (Poisson/NB, log genome-length
   offset) with all grouping factors jointly and drop-one LR tests. Carriage of each island-borne subtype:
   for a two-level factor one exact test stratified by the other factor(s); for >2 levels a permutation test
   restricted within strata of the other factor(s). Factor levels with < 3 genomes and subtypes with
   < --min-carriers carrier genomes are reported, not tested. Only --group-cols are factors; numeric columns
   are covariates of the load model. Geography columns of the DefenseFinder table are kept as df_* and
   never merged with the metadata.

Outputs (--outdir)
------------------
  defense_mapping_qc.tsv, defense_contig_map.tsv, defense_systems_annotated.tsv,
  antidefense_systems_annotated.tsv, defense_island_intersections.tsv, antidefense_island_intersections.tsv,
  defense_enrichment.tsv (gene level, descriptive), defense_system_enrichment.tsv, defense_subtype_enrichment.tsv,
  defense_by_island_class.tsv, antidefense_by_island_class.tsv, defense_multisystem_islands.tsv,
  defense_per_genome.tsv, defense_island_load_model.tsv, defense_island_load_tests.tsv,
  defense_by_group_<factor>.tsv, defense_composition_by_<factor>.tsv, metadata_join_report.tsv,
  fig_def_*.{png,svg}. Outputs of a previous run are deleted first.

Exit codes: 0 ok, 1 error, 2 usage, 3 not applicable (no defense systems or no islands in the analysed genomes).
Self-test:  python3 defense_islands.py --selftest
"""

import argparse
import collections
import glob
import gzip
import hashlib
import math
import os
import re
import sys
import urllib.parse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy import stats as ss  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys, stats, status  # noqa: E402

# MGE classes of classify_and_analyze_islands.py; plasmid_score_only (geNomad plasmid score without hallmark/module
# support) is a class of its own and is never merged into plasmid
CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "IME", "plasmid", "plasmid_score_only", "other", "unclassified"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733", "IME": "#CCBB44", "plasmid": "#4477AA",
             "plasmid_score_only": "#66CCEE",
             "other": "#BBBBBB", "unclassified": "#DDDDDD"}
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44", "purple": "#AA3377",
       "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB", "teal": "#009988", "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"], COL["orange"],
         COL["teal"], "#882255", "#44AA99", "#999933", "#AA4499"]
DIRECTION_COL = {"enriched": COL["red"], "depleted": COL["blue"], "ns": COL["grey"], "not_tested": "#EEEEEE"}
ISLAND_RULES = ("majority", "all", "any")
ID_KEYS = ("id", "locus_tag", "protein_id", "old_locus_tag", "alias")
NAME_KEYS = ("name", "gene")
MULTI_VALUE_KEYS = ("alias", "old_locus_tag", "parent")
PREFIX_RE = re.compile(r"^(cds|gene|rna)-", re.I)
ANTI_TYPE_RE = re.compile(r"^anti[_\-]", re.I)
DF_SYSTEMS_SUFFIX = "_defense_finder_systems.tsv"
DF_GEO_COLS = ("country", "location", "region", "continent", "species", "site")
FASTA_EXTS = (".fna", ".fa", ".fasta", ".fas", ".fsa")
OUTPUT_GLOBS = ("defense_*.tsv", "antidefense_*.tsv", "fig_def_*.png", "fig_def_*.svg", "metadata_join_report.tsv")
MIN_GROUP_GENOMES = 3


def note(msg):
    print(msg, file=sys.stderr, flush=True)


def _fmt(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else ("inf" if x > 0 else "-inf")
    return ("%%.%dg" % nd) % x


# ================================================================================ exact statistics
def exact_cmh(tables, conf_level=0.95):
    """Exact conditional test of a common odds ratio of 1 in K stratified 2x2 tables.

    Reproduces R mantelhaen.test(exact=TRUE): the null distribution of S = sum_k a_k given all margins is the
    convolution of the strata's hypergeometric distributions; two-sided p = sum of the probabilities that are
    <= P(S_obs) * (1 + 1e-7); the estimate is the conditional MLE of the common odds ratio and the CI inverts
    the two one-sided exact tests. Table k is [[a, b], [c, d]] (rows = exposure, columns = outcome); strata with
    fewer than 2 observations are dropped. With K = 1 this is Fisher's exact test (R fisher.test).
    """
    tabs = []
    for t in tables:
        a, b, c, d = (int(round(float(x))) for x in np.asarray(t, dtype=float).ravel())
        if min(a, b, c, d) < 0:
            raise ValueError("negative cell count")
        if a + b + c + d >= 2:
            tabs.append((a, b, c, d))
    out = {"statistic": math.nan, "expected": math.nan, "p": math.nan, "p_greater": math.nan,
           "p_less": math.nan, "odds_ratio": math.nan, "ci_low": math.nan, "ci_high": math.nan,
           "n_strata": len(tabs), "n_strata_informative": 0}
    if not tabs:
        return out
    m = [a + b for a, b, c, d in tabs]
    n = [c + d for a, b, c, d in tabs]
    t = [a + c for a, b, c, d in tabs]
    s_obs = sum(a for a, b, c, d in tabs)
    los = [max(0, tk - nk) for tk, nk in zip(t, n)]
    his = [min(mk, tk) for mk, tk in zip(m, t)]
    dist = np.array([1.0])
    for mk, nk, tk, lk, hk in zip(m, n, t, los, his):
        x = np.arange(lk, hk + 1)
        dist = np.convolve(dist, ss.hypergeom.pmf(x, mk + nk, mk, tk))
    dist = dist / dist.sum()
    lo, hi = sum(los), sum(his)
    support = np.arange(lo, hi + 1)
    out["statistic"] = s_obs
    out["n_strata_informative"] = int(sum(h > l for l, h in zip(los, his)))
    if hi == lo:
        out.update(expected=float(lo), p=1.0, p_greater=1.0, p_less=1.0)
        return out
    with np.errstate(divide="ignore"):
        logd = np.log(dist)

    def dn(ncp):
        if ncp == 1:
            return dist
        v = logd + math.log(ncp) * support
        v = np.exp(v - np.max(v))
        return v / v.sum()

    def mn(ncp):
        if ncp == 0:
            return float(lo)
        if math.isinf(ncp):
            return float(hi)
        return float(np.sum(support * dn(ncp)))

    def pn(q, ncp, upper):
        if ncp == 0:
            return float(q <= lo) if upper else float(q >= lo)
        if math.isinf(ncp):
            return float(q <= hi) if upper else float(q >= hi)
        d = dn(ncp)
        return float(d[support >= q].sum()) if upper else float(d[support <= q].sum())

    eps = np.finfo(float).eps
    d1 = dist
    out["p"] = float(min(1.0, d1[d1 <= d1[s_obs - lo] * (1 + 1e-7)].sum()))
    out["p_greater"] = pn(s_obs, 1, True)
    out["p_less"] = pn(s_obs, 1, False)
    mu = mn(1)
    out["expected"] = mu
    # conditional MLE
    if s_obs == lo:
        est = 0.0
    elif s_obs == hi:
        est = math.inf
    elif mu > s_obs:
        est = brentq(lambda x: mn(x) - s_obs, 0.0, 1.0, xtol=1e-12)
    elif mu < s_obs:
        est = 1.0 / brentq(lambda x: mn(1.0 / x) - s_obs, eps, 1.0, xtol=1e-14)
    else:
        est = 1.0
    alpha = (1.0 - conf_level) / 2.0

    def ncp_upper(x):
        if x == hi:
            return math.inf
        p = pn(x, 1, False)
        if p < alpha:
            return brentq(lambda v: pn(x, v, False) - alpha, 0.0, 1.0, xtol=1e-12)
        if p > alpha:
            return 1.0 / brentq(lambda v: pn(x, 1.0 / v, False) - alpha, eps, 1.0, xtol=1e-14)
        return 1.0

    def ncp_lower(x):
        if x == lo:
            return 0.0
        p = pn(x, 1, True)
        if p > alpha:
            return brentq(lambda v: pn(x, v, True) - alpha, 0.0, 1.0, xtol=1e-12)
        if p < alpha:
            return 1.0 / brentq(lambda v: pn(x, 1.0 / v, True) - alpha, eps, 1.0, xtol=1e-14)
        return 1.0

    out.update(odds_ratio=float(est), ci_low=float(ncp_lower(s_obs)), ci_high=float(ncp_upper(s_obs)))
    return out


def poisson_binomial_test(observed, probs):
    """Exact test of an observed count against independent Bernoulli(p_i) trials (Poisson-binomial null).

    Returns (p_two_sided, p_greater, p_less); two-sided p sums the outcomes no more probable than the observed
    one (same convention as exact_cmh / fisher.test)."""
    pmf = np.array([1.0])
    for p in probs:
        p = min(max(float(p), 0.0), 1.0)
        pmf = np.convolve(pmf, [1.0 - p, p])
    k = int(observed)
    if k < 0 or k >= len(pmf):
        raise ValueError("observed count outside the support")
    p_two = float(min(1.0, pmf[pmf <= pmf[k] * (1 + 1e-7)].sum()))
    return p_two, float(pmf[k:].sum()), float(pmf[:k + 1].sum())


def rule_threshold(n_genes, rule):
    """Smallest number of genes inside islands for a system of n_genes to be island-borne under ``rule``."""
    if rule == "any":
        return 1
    if rule == "all":
        return n_genes
    if rule == "majority":
        return n_genes // 2 + 1
    raise ValueError(f"unknown island rule {rule!r}")


def on_island_by_rule(n_in, n_genes, rule):
    if n_genes is None or n_genes <= 0:
        return None
    return n_in >= rule_threshold(n_genes, rule)


def merge_intervals(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(a, b) for a, b in out]


def placement_probability(offsets, span, replicons, rule):
    """Probability that a system placed uniformly at random on its genome is island-borne under ``rule``.

    offsets: gene-midpoint offsets from the span start (0-based; may be x.5). span: span length in bp.
    replicons: [(length, merged island intervals [(start, end)])] for every replicon of the genome. Every start
    position at which the span fits inside a replicon is equally likely; both orientations are averaged.
    """
    n = len(offsets)
    if n == 0 or span <= 0:
        return math.nan
    need = rule_threshold(n, rule)
    total = on = 0.0
    mirrored = [span - 1 - o for o in offsets]
    for length, isl in replicons:
        npos = int(length) - int(span) + 1
        if npos <= 0:
            continue
        total += npos
        if not isl:
            continue
        for offs in (offsets, mirrored):
            ev = collections.Counter()
            for o in offs:
                for s, e in isl:
                    a = max(int(math.ceil(s - o - 1e-9)), 1)
                    b = min(int(math.floor(e - o + 1e-9)), npos)
                    if a <= b:
                        ev[a] += 1
                        ev[b + 1] -= 1
            pts = sorted(ev)
            cur = 0
            for i, x in enumerate(pts):
                cur += ev[x]
                nxt = pts[i + 1] if i + 1 < len(pts) else npos + 1
                if cur >= need and x <= npos:
                    on += (min(nxt, npos + 1) - x) / 2.0
    return on / total if total > 0 else math.nan


# ================================================================================ GFF
class GffGenome:
    """CDS records of one GFF3 file with an alias index (contract section 1: proteins keyed per genome)."""

    def __init__(self, stem, path):
        self.stem, self.path = stem, path
        self.contig, self.start, self.end, self.strand, self.aliases = [], [], [], [], []
        self.id_index, self.name_index = {}, {}
        self.seqlen, self.maxend, self.seqhash = {}, {}, {}
        self.n_malformed = 0
        self.used_gene_features = False

    def lookup(self, pid):
        """CDS indices matching a protein id: ID-type aliases first, then Name/gene."""
        for cand in dict.fromkeys((pid, PREFIX_RE.sub("", pid))):
            for idx in (self.id_index, self.name_index):
                hit = idx.get(cand)
                if hit:
                    return sorted(hit)
        return []

    def __len__(self):
        return len(self.contig)


def _gff_attrs(field):
    out = {}
    for kv in field.split(";"):
        if "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        k = k.strip().lower()
        vals = v.split(",") if k in MULTI_VALUE_KEYS else [v]
        out.setdefault(k, []).extend(urllib.parse.unquote(x).strip() for x in vals if x.strip())
    return out


def _alias_sets(at):
    ids, names = set(), set()
    for keys_, dest in ((ID_KEYS, ids), (NAME_KEYS, names)):
        for k in keys_:
            for v in at.get(k, []):
                if v:
                    dest.add(v)
                    dest.add(PREFIX_RE.sub("", v))
    return ids, names


def _open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")


def fasta_md5(path):
    """{sequence id: (md5 of the upper-case sequence, length)} of a (gzipped) FASTA file."""
    out, cur, h, n = {}, None, None, 0
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = (h.hexdigest(), n)
                cur, h, n = line[1:].split()[0], hashlib.md5(), 0
            elif cur is not None:
                s = line.strip().upper().encode()
                h.update(s)
                n += len(s)
    if cur is not None:
        out[cur] = (h.hexdigest(), n)
    return out


def parse_gff(path, stem):
    """Parse CDS features (multi-row features merged by ID) and index every alias of each CDS."""
    g = GffGenome(stem, path)
    gene_aliases, parents, by_key = {}, [], {}
    seqs, cur = {}, None
    in_fasta = False
    genes_as_cds = []
    with _open_text(path) as fh:
        for line in fh:
            if in_fasta:
                if line.startswith(">"):
                    cur = line[1:].split()[0]
                    seqs[cur] = [hashlib.md5(), 0]
                elif cur is not None:
                    s = line.strip().upper().encode()
                    seqs[cur][0].update(s)
                    seqs[cur][1] += len(s)
                continue
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if line.startswith("##sequence-region"):
                p = line.split()
                if len(p) >= 4 and p[3].isdigit():
                    g.seqlen[p[1]] = int(p[3])
                continue
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                g.n_malformed += 1
                continue
            try:
                s, e = int(f[3]), int(f[4])
            except ValueError:
                g.n_malformed += 1
                continue
            sid, ftype = f[0], f[2]
            if g.maxend.get(sid, 0) < e:
                g.maxend[sid] = e
            if ftype not in ("CDS", "gene"):
                continue
            at = _gff_attrs(f[8])
            ids, names = _alias_sets(at)
            fid = (at.get("id") or [""])[0]
            if ftype == "gene":
                if fid:
                    gene_aliases[fid] = (ids, names)
                genes_as_cds.append((sid, s, e, f[6], ids, names))
                continue
            key = (sid, fid) if fid else None
            if key is not None and key in by_key:            # one CDS written on several rows
                i = by_key[key]
                g.start[i] = min(g.start[i], s)
                g.end[i] = max(g.end[i], e)
                g.aliases[i][0].update(ids)
                g.aliases[i][1].update(names)
                continue
            i = len(g.contig)
            g.contig.append(sid)
            g.start.append(s)
            g.end.append(e)
            g.strand.append(f[6])
            g.aliases.append((set(ids), set(names)))
            parents.append(at.get("parent", []))
            if key is not None:
                by_key[key] = i
    if not g.contig and genes_as_cds:                         # annotation without CDS rows: use genes
        g.used_gene_features = True
        for sid, s, e, st, ids, names in genes_as_cds:
            g.contig.append(sid)
            g.start.append(s)
            g.end.append(e)
            g.strand.append(st)
            g.aliases.append((set(ids), set(names)))
            parents.append([])
    for i, ps in enumerate(parents):                          # inherit the aliases of the parent gene
        for p in ps:
            if p in gene_aliases:
                g.aliases[i][0].update(gene_aliases[p][0])
                g.aliases[i][1].update(gene_aliases[p][1])
    for i, (ids, names) in enumerate(g.aliases):
        for a in ids:
            g.id_index.setdefault(a, set()).add(i)
        for a in names:
            g.name_index.setdefault(a, set()).add(i)
    g.seqhash = {k: (v[0].hexdigest(), v[1]) for k, v in seqs.items()}
    if not g.seqhash:                                         # sidecar FASTA <stem>.fna next to the GFF
        base = re.sub(r"\.gff3?(\.gz)?$", "", path)
        for ext in FASTA_EXTS:
            for cand in (base + ext, base + ext + ".gz"):
                if os.path.isfile(cand):
                    g.seqhash = fasta_md5(cand)
                    break
            if g.seqhash:
                break
    return g


def load_gff_dir(gff_dir, wanted=None, alias=None):
    """{genome: parsed GFF}; a file is keyed by its stem mapped through ``alias`` (genome id -> table accession)."""
    alias = alias or {}
    files = []
    for ext in ("*.gff", "*.gff3", "*.gff.gz", "*.gff3.gz"):
        files += glob.glob(os.path.join(gff_dir, ext))
    if not files:
        raise ValueError(f"--gff-dir {gff_dir}: no *.gff/*.gff3[.gz] files")
    stems = collections.defaultdict(list)
    for fp in files:
        stem = mio.norm_acc(re.sub(r"\.gff3?(\.gz)?$", "", os.path.basename(fp)))
        stems[alias.get(stem, stem)].append(fp)
    dup = {k: v for k, v in stems.items() if len(v) > 1}
    if dup:
        raise ValueError(f"--gff-dir: several GFF files for the same genome: {dict(list(dup.items())[:5])}")
    out = {}
    for stem, (fp,) in sorted(stems.items()):
        if wanted is not None and stem not in wanted:
            continue
        out[stem] = parse_gff(fp, stem)                       # unreadable files raise (no silent skip)
    return out, set(stems)


# ================================================================================ DefenseFinder
def _activity(raw, typ):
    v = re.sub(r"[\s_\-]", "", (raw or "").lower())
    if v in ("defense", "defence"):
        return "Defense", "column"
    if v in ("antidefense", "antidefence"):
        return "Antidefense", "column"
    if v == "":
        return ("Antidefense" if ANTI_TYPE_RE.match(typ or "") else "Defense"), "type_prefix"
    return None, "unknown"


def _df_files(path):
    files = sorted(glob.glob(os.path.join(path, "**", "*" + DF_SYSTEMS_SUFFIX), recursive=True))
    if not files:
        raise ValueError(f"--defensefinder {path}: directory without *{DF_SYSTEMS_SUFFIX} files")
    return files


def read_defensefinder(path, gff_stems):
    """DefenseFinder systems -> one row per system (genome, sys_id, type, subtype, activity, proteins, df_*)."""
    if os.path.isdir(path):
        frames = []
        for f in _df_files(path):
            d = mio.read_tsv(f)
            prefix = mio.norm_acc(os.path.basename(f)[:-len(DF_SYSTEMS_SUFFIX)])
            parent = mio.norm_acc(os.path.basename(os.path.dirname(f)))
            g = prefix if prefix in gff_stems else (parent if parent in gff_stems else None)
            if g is None:
                raise ValueError(f"{f}: neither the file prefix {prefix!r} nor the directory {parent!r} is a GFF stem")
            gcol = next((c for c in d.columns if c.lower() == "genome"), None)
            if gcol and (d[gcol].map(mio.norm_acc) != g).any():
                raise ValueError(f"{f}: 'genome' column disagrees with the genome {g!r} implied by the path")
            d = d.drop(columns=[gcol]) if gcol else d
            d["genome"] = g
            frames.append(d)
        raw = pd.concat(frames, ignore_index=True).fillna("")
    else:
        raw = mio.read_tsv(path)
    n_raw = len(raw)
    raw = raw.drop_duplicates(ignore_index=True)   # DefenseFinder 3.0.0 can print a system line twice
    n_dup = n_raw - len(raw)
    if n_dup:
        status.warn(f"{n_dup} exact duplicate DefenseFinder row(s) dropped (identical in every column); a sys_id "
                    f"repeated with different content still stops the run")
    low = {c.lower(): c for c in raw.columns}
    for req in ("sys_id", "protein_in_syst"):
        if req not in low:
            raise ValueError(f"DefenseFinder table lacks column {req!r}; columns: {list(raw.columns)}")
    if "type" not in low and "subtype" not in low:
        raise ValueError("DefenseFinder table has neither 'type' nor 'subtype'")
    gcol = next((low[c] for c in ("genome", "accession", "assembly") if c in low), None)

    def col(name):
        return raw[low[name]] if name in low else pd.Series([""] * len(raw), index=raw.index)

    out = pd.DataFrame({
        "genome": raw[gcol].map(mio.norm_acc) if gcol else "",
        "sys_id": col("sys_id"),
        "type": col("type"),
        "subtype": col("subtype"),
        "activity_raw": col("activity"),
    })
    out["type"] = np.where(out["type"] == "", out["subtype"], out["type"])
    out["subtype"] = np.where(out["subtype"] == "", out["type"], out["subtype"])
    out["proteins"] = [[p.strip() for p in str(v).split(",") if p.strip()] for v in col("protein_in_syst")]
    out["n_genes_total"] = out["proteins"].map(len)
    act = [_activity(a, t) for a, t in zip(out["activity_raw"], out["type"])]
    out["activity"] = [a for a, _ in act]
    out["activity_source"] = [s for _, s in act]
    bad = sorted(set(out.loc[out["activity"].isna(), "activity_raw"]))
    if bad:
        raise ValueError(f"unknown DefenseFinder activity value(s) {bad}; expected Defense or Antidefense")
    for c in DF_GEO_COLS:                                  # DC-09: never merged with the metadata
        if c in low:
            out["df_" + c] = raw[low[c]].values
    if (out["sys_id"] == "").any():
        raise ValueError(f"{int((out['sys_id'] == '').sum())} DefenseFinder row(s) have an empty sys_id")
    out["activity_conflict"] = (out["activity_source"] == "column") & (
        (out["activity"] == "Defense") == out["type"].str.match(ANTI_TYPE_RE.pattern, case=False))
    out = out.drop(columns=["activity_raw"])
    out.attrs["exact_duplicate_rows_dropped"] = n_dup
    return out


def resolve_system_genomes(sysdf, gffs):
    """Genome of systems without one: the single GFF holding all its proteins (DC-12). Ambiguity aborts.

    A genome named in the table is never replaced (proteins are looked up in that genome's GFF only); a system
    whose named genome has no GFF stays unplaced and is reported."""
    sysdf = sysdf.copy()
    sysdf["genome_source"] = np.where(sysdf["genome"] != "", "table", "")
    todo = sysdf.index[sysdf["genome"] == ""]
    ambiguous, unresolved = [], 0
    for i in todo:
        prots = sysdf.at[i, "proteins"]
        found = {stem for stem, g in gffs.items() if prots and all(len(g.lookup(p)) >= 1 for p in prots)}
        if len(found) == 1:
            sysdf.at[i, "genome"] = found.pop()
            sysdf.at[i, "genome_source"] = "gff_proteins"
        elif len(found) > 1:
            ambiguous.append((sysdf.at[i, "sys_id"], sorted(found)[:4]))
        else:
            unresolved += 1
    if unresolved:
        status.warn(f"{unresolved} DefenseFinder system(s) have no genome and their proteins are in no GFF")
    if ambiguous:
        raise keys.DuplicateKeyError(
            f"{len(ambiguous)} DefenseFinder system(s) without a usable genome have proteins that occur in several "
            f"GFFs, e.g. {ambiguous[:3]}; add a 'genome' column to the DefenseFinder table")
    named = sysdf[sysdf["genome"] != ""]
    keys.assert_unique(named["genome"] + "\t" + named["sys_id"], "DefenseFinder (genome, sys_id)")
    return sysdf


# ================================================================================ genomes and islands
def genome_aliases(gt):
    """{genome id: table accession} where they differ. The genome table keys genomes by the GCA_/GCF_ accession
    inside the genome id (GCF_000005845.2_ASM584v2 -> GCF_000005845.2); GFF files and DefenseFinder tables are
    usually named by the genome id (the input file stem)."""
    if "genome" not in gt.columns:
        return {}
    return {mio.norm_acc(g): a for g, a in zip(gt["genome"], gt["accession"]) if mio.norm_acc(g) and mio.norm_acc(g) != a}


def load_universe(genome_table):
    gt = mio.load_genome_table(genome_table)
    an = mio.analysed_genomes(gt)
    excluded = gt.loc[~gt["accession"].isin(set(an["accession"])), ["accession", "status"]]
    if "genome_length_bp" in an.columns:
        an["genome_length_bp"] = pd.to_numeric(an["genome_length_bp"], errors="coerce")
    else:
        an["genome_length_bp"] = np.nan
    return gt, an, excluded


def with_uid(df, what):
    """Add/validate island_uid (contract section 1). Baseline tables with '|' in island_id cannot be keyed."""
    for c in ("accession", "island_id"):
        if c not in df.columns:
            raise ValueError(f"{what}: missing column {c!r}")
    df = df.copy()
    df["accession"] = df["accession"].map(mio.norm_acc)
    if "island_uid" in df.columns and (df["island_uid"].astype(str).str.len() > 0).all():
        parts = [keys.split_uid(u) for u in df["island_uid"]]
        bad = [u for u, (a, i), aa, ii in zip(df["island_uid"], parts, df["accession"], df["island_id"])
               if a != aa or i != ii]
        if bad:
            raise ValueError(f"{what}: {len(bad)} island_uid value(s) disagree with accession/island_id, e.g. {bad[:3]}")
        return df
    try:
        return keys.add_uid(df)
    except ValueError as e:
        raise ValueError(f"{what}: cannot build island_uid ({e}). Tables written by the baseline pipeline can "
                         "carry '|' in island_id; regenerate them with the fixed collect_islands.py") from e


def load_islands(island_calls, classification, universe):
    df = with_uid(mio.read_tsv(island_calls), island_calls)
    for c in ("replicon", "start", "end"):
        if c not in df.columns:
            raise ValueError(f"{island_calls}: missing column {c!r}")
    keys.assert_unique(df["island_uid"], "island_uid in island_calls")
    n_all = len(df)
    df = df[df["accession"].isin(universe)].copy()
    if n_all - len(df):
        note(f"NOTE: {n_all - len(df)} island(s) of genomes outside the analysed universe are ignored")
    for c in ("start", "end"):
        v = pd.to_numeric(df[c], errors="coerce")
        if v.isna().any():
            raise ValueError(f"{island_calls}: non-numeric {c} for {int(v.isna().sum())} island(s), "
                             f"e.g. {df.loc[v.isna(), 'island_uid'].head(3).tolist()}")
        df[c] = v.astype(int)
    cls = None
    if classification:                       # the MGE classification table wins over an mge_class copy in island_calls
        cl = with_uid(mio.read_tsv(classification), classification)
        keys.assert_unique(cl["island_uid"], "island_uid in the island classification")
        if "mge_class" not in cl.columns:
            raise ValueError(f"{classification}: no mge_class column")
        cls = df["island_uid"].map(dict(zip(cl["island_uid"], cl["mge_class"])))
    elif "mge_class" in df.columns and (df["mge_class"] != "").any():
        cls = df["mge_class"]
    else:
        note("NOTE: no mge_class (island_calls without it and no --island-classification): "
             "all islands are 'unclassified'")
    df["mge_class"] = (cls.fillna("").replace("", "unclassified") if cls is not None else "unclassified")
    n_unc = int((df["mge_class"] == "unclassified").sum())
    if cls is not None and n_unc:
        note(f"NOTE: {n_unc} island(s) without an MGE class are labelled 'unclassified'")
    return df.reset_index(drop=True)


def island_index(isl):
    idx = collections.defaultdict(list)
    for r in isl.itertuples(index=False):
        idx[(r.accession, r.replicon)].append((int(r.start), int(r.end), r.island_uid))
    return {k: sorted(v) for k, v in idx.items()}


def gene_island(idx, acc, replicon, start, end):
    """island_uid of the island containing the gene midpoint (smallest such island), else None."""
    mid = (start + end) / 2.0
    hits = [(e - s, s, uid) for s, e, uid in idx.get((acc, replicon), ()) if s <= mid <= e]
    return min(hits)[2] if hits else None


def load_families(path, islands):
    """island_uid -> family_id; islands absent from the table become singleton families (reported)."""
    fam = with_uid(mio.read_tsv(path), path)
    if "family_id" not in fam.columns:
        raise ValueError(f"{path}: no family_id column")
    keys.assert_unique(fam["island_uid"], "island_uid in the families table")
    m = dict(zip(fam["island_uid"], fam["family_id"]))
    missing = [u for u in islands["island_uid"] if u not in m]
    if missing:
        status.warn(f"{len(missing)} island(s) are not in {path}; each is treated as its own family")
    return {u: m.get(u, "singleton:" + u) for u in islands["island_uid"]}, len(missing)


# ================================================================================ contig mapping
def read_replicons(replicon_summary, islands, genome_list, alias=None):
    """{genome: {replicon: length or None}} and {genome: {replicon: md5}} from the pipeline's own tables."""
    alias = alias or {}
    lens = collections.defaultdict(dict)
    hashes = collections.defaultdict(dict)
    if replicon_summary and os.path.isfile(replicon_summary):
        rs = mio.read_tsv(replicon_summary)
        acol = "accession" if "accession" in rs.columns else "genome"
        for a, r, L in zip(rs[acol], rs["replicon"], rs["replicon_length_bp"]):
            lens[mio.norm_acc(a)][r] = int(L) if str(L).isdigit() else None
    for a, r in zip(islands["accession"], islands["replicon"]):
        lens[a].setdefault(r, None)
    if genome_list:
        with open(genome_list) as fh:
            paths = [ln.strip() for ln in fh if ln.strip()]
        for p in paths:
            g = alias.get(mio.norm_acc(p), mio.norm_acc(p))
            if not os.path.isfile(p):
                status.warn(f"--genome-list: {p} not found; no sequence-based contig mapping for {g}")
                continue
            for rid, (h, L) in fasta_md5(p).items():
                hashes[g][rid] = h
                if lens[g].get(rid) is None:
                    lens[g][rid] = L
    return lens, hashes


def read_contig_map(path):
    if not path:
        return {}
    d = mio.read_tsv(path)
    for c in ("accession", "gff_contig", "replicon"):
        if c not in d.columns:
            raise ValueError(f"--contig-map {path}: missing column {c!r}")
    d["accession"] = d["accession"].map(mio.norm_acc)
    keys.assert_unique(d["accession"] + "\t" + d["gff_contig"], "(accession, gff_contig) in --contig-map")
    return {(a, c): r for a, c, r in zip(d["accession"], d["gff_contig"], d["replicon"])}


def build_contig_map(gffs, need, rep_len, rep_hash, explicit):
    """One-to-one map (genome, gff contig) -> replicon. Returns (map, rows for defense_contig_map.tsv)."""
    cmap, rows = {}, []
    for g in sorted(need):
        gff = gffs[g]
        reps = rep_len.get(g, {})
        rh = rep_hash.get(g, {})
        contigs = sorted(set(gff.contig) | set(gff.seqlen))
        assign = {}
        for ctg in contigs:
            L = gff.seqlen.get(ctg)
            if (g, ctg) in explicit:
                r = explicit[(g, ctg)]
                assign[ctg] = (r, "explicit") if (not reps or r in reps) else (None, "explicit_unknown_replicon")
            elif ctg in reps:
                RL = reps[ctg]
                assign[ctg] = (ctg, "name") if (L is None or RL is None or L == RL) else (None, "name_length_mismatch")
            elif ctg in gff.seqhash and rh:
                hits = [r for r, h in rh.items() if h == gff.seqhash[ctg][0]]
                assign[ctg] = (hits[0], "sequence") if len(hits) == 1 else (
                    (None, "ambiguous_sequence") if hits else (None, "unresolved"))
            elif L is not None and any(v is not None for v in reps.values()):
                same = [r for r, RL in reps.items() if RL == L]
                gsame = [c for c in contigs if gff.seqlen.get(c) == L]
                if len(same) == 1 and len(gsame) == 1:
                    assign[ctg] = (same[0], "length")
                else:
                    assign[ctg] = (None, "ambiguous_length" if (len(same) > 1 or len(gsame) > 1) else "unresolved")
            else:
                assign[ctg] = (None, "unresolved")
        claimed = collections.Counter(r for r, _m in assign.values() if r)
        for ctg, (r, m) in list(assign.items()):
            if r and claimed[r] > 1:
                assign[ctg] = (None, "ambiguous_target")
        for ctg, (r, m) in assign.items():
            if r:
                cmap[(g, ctg)] = r
            rows.append({"accession": g, "gff_contig": ctg, "gff_length": gff.seqlen.get(ctg, ""),
                         "replicon": r or "", "replicon_length": (reps.get(r) if r else "") or "",
                         "method": m})
    return cmap, rows


# ================================================================================ placement
SYSTEM_COLS = ["sys_id", "type", "subtype", "genome", "contig", "span_start", "span_end", "n_genes_mapped",
               "n_genes_total", "on_island", "island_mge_class", "island_id", "accession", "island_uid",
               "activity", "activity_source", "genome_source", "replicon", "contig_map_method",
               "n_genes_on_contig", "n_genes_in_island", "frac_genes_in_island", "placement", "on_island_any",
               "island_rule", "n_proteins_ambiguous", "n_proteins_unmapped", "multi_contig", "placement_status"]


def place_systems(sysdf, gffs, cmap, cmap_method, isl_idx, isl_class, genomes_with_islands, universe, rule):
    """One row per system with its placement, the (system, island) overlaps, layouts and CDS sets."""
    rows, inter, layouts = [], [], {}
    cds_sets = {"Defense": collections.defaultdict(set), "Antidefense": collections.defaultdict(set)}
    df_cols = [c for c in sysdf.columns if c.startswith("df_")]
    for s in sysdf.itertuples(index=False):
        g = s.genome
        r = {"sys_id": s.sys_id, "type": s.type, "subtype": s.subtype, "genome": g, "accession": g,
             "activity": s.activity, "activity_source": s.activity_source, "genome_source": s.genome_source,
             "n_genes_total": s.n_genes_total, "island_rule": rule, "contig": "", "replicon": "",
             "contig_map_method": "", "span_start": "", "span_end": "", "n_genes_mapped": 0,
             "n_genes_on_contig": 0, "n_genes_in_island": "", "frac_genes_in_island": "", "placement": "NA",
             "on_island": "NA", "on_island_any": "NA", "island_mge_class": "", "island_id": "", "island_uid": "",
             "n_proteins_ambiguous": 0, "n_proteins_unmapped": 0, "multi_contig": "no"}
        for c in df_cols:
            r[c] = getattr(s, c)
        gff = gffs.get(g)
        if not g or gff is None:
            r["placement_status"] = "genome_without_gff"
            rows.append(r)
            continue
        if g not in universe:
            r["placement_status"] = "genome_not_analysed"
        mapped = []
        for p in s.proteins:
            hit = gff.lookup(p)
            if len(hit) == 1:
                mapped.append(hit[0])
            elif hit:
                r["n_proteins_ambiguous"] += 1
            else:
                r["n_proteins_unmapped"] += 1
        mapped = sorted(set(mapped))
        r["n_genes_mapped"] = len(mapped)
        cds_sets[s.activity][g].update(mapped)
        if not mapped:
            r.setdefault("placement_status", "no_coordinates")
            rows.append(r)
            continue
        cnt = collections.Counter(gff.contig[i] for i in mapped)
        ctg = sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        on_ctg = [i for i in mapped if gff.contig[i] == ctg]
        span_s = min(gff.start[i] for i in on_ctg)
        span_e = max(gff.end[i] for i in on_ctg)
        r.update(contig=ctg, span_start=span_s, span_end=span_e, n_genes_on_contig=len(on_ctg),
                 multi_contig="yes" if len(cnt) > 1 else "no")
        layouts[(g, s.sys_id)] = ([(gff.start[i] + gff.end[i]) / 2.0 - span_s for i in on_ctg], span_e - span_s + 1)
        if "placement_status" in r:                       # genome outside the analysed universe
            rows.append(r)
            continue
        rep = cmap.get((g, ctg))
        r["contig_map_method"] = cmap_method.get((g, ctg), "not_needed" if g not in genomes_with_islands else "")
        if g not in genomes_with_islands:                 # no islands anywhere in this genome
            r.update(replicon=rep or "", n_genes_in_island=0, frac_genes_in_island=0.0, placement="none",
                     on_island="no", on_island_any="no", placement_status="ok")
            rows.append(r)
            continue
        if rep is None:
            r["placement_status"] = "unresolved_contig"
            rows.append(r)
            continue
        hits = [gene_island(isl_idx, g, rep, gff.start[i], gff.end[i]) for i in on_ctg]
        n_in = sum(h is not None for h in hits)
        per_isl = collections.Counter(h for h in hits if h is not None)
        best = sorted(per_isl.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] if per_isl else ""
        borne = on_island_by_rule(n_in, len(on_ctg), rule)
        r.update(replicon=rep, n_genes_in_island=n_in, frac_genes_in_island=round(n_in / len(on_ctg), 4),
                 placement=("full" if n_in == len(on_ctg) and len(per_isl) == 1 else ("partial" if n_in else "none")),
                 on_island="yes" if borne else "no", on_island_any="yes" if n_in else "no",
                 placement_status="ok")
        if borne:
            r.update(island_uid=best, island_id=keys.split_uid(best)[1], island_mge_class=isl_class[best])
        for uid, ng in sorted(per_isl.items()):
            inter.append({"sys_id": s.sys_id, "type": s.type, "subtype": s.subtype, "activity": s.activity,
                          "genome": g, "accession": g, "island_id": keys.split_uid(uid)[1], "island_uid": uid,
                          "island_mge_class": isl_class[uid], "contig": ctg, "replicon": rep,
                          "n_genes_in_island": ng, "n_genes_on_contig": len(on_ctg),
                          "n_genes_total": s.n_genes_total,
                          "island_borne": "yes" if (borne and uid == best) else "no"})
        rows.append(r)
    out = pd.DataFrame(rows)
    extra = [c for c in out.columns if c not in SYSTEM_COLS]
    return out[SYSTEM_COLS + extra], pd.DataFrame(inter), layouts, cds_sets


def gene_level(gffs, genomes, genomes_with_islands, cmap, isl_idx, cds_sets):
    """CDS counts on/off islands; each CDS counted once (DC-00). Returns (table rows, qc dict)."""
    cnt = {k: [0, 0] for k in ("defense", "antidefense", "other")}
    excl = {k: 0 for k in cnt}
    for g in sorted(genomes):
        gff = gffs[g]
        dset = cds_sets["Defense"].get(g, set())
        aset = cds_sets["Antidefense"].get(g, set()) - dset
        has_isl = g in genomes_with_islands
        for i in range(len(gff)):
            kind = "defense" if i in dset else ("antidefense" if i in aset else "other")
            if has_isl:
                rep = cmap.get((g, gff.contig[i]))
                if rep is None:
                    excl[kind] += 1
                    continue
                on = gene_island(isl_idx, g, rep, gff.start[i], gff.end[i]) is not None
            else:
                on = False
            cnt[kind][0 if on else 1] += 1
    n_def = sum(len(cds_sets["Defense"].get(g, ())) for g in genomes)
    n_anti = sum(len(cds_sets["Antidefense"].get(g, set()) - cds_sets["Defense"].get(g, set())) for g in genomes)
    if sum(cnt["defense"]) + excl["defense"] != n_def or sum(cnt["antidefense"]) + excl["antidefense"] != n_anti:
        raise RuntimeError(f"gene-level counts disagree with the mapped defense CDS: {cnt}, excluded {excl}, "
                           f"distinct defense CDS {n_def}, antidefense {n_anti}")
    rows = []
    for k, label in (("defense", "defense_genes"), ("antidefense", "antidefense_genes"), ("other", "other_genes")):
        on, off = cnt[k]
        rows.append({"set": label, "on_island": on, "off_island": off, "total": on + off,
                     "frac_on_island": round(on / (on + off), 4) if on + off else math.nan,
                     "excluded_unresolved_contig": excl[k]})
    (d_on, d_off), (o_on, o_off) = cnt["defense"], cnt["other"]
    orr = (d_on * o_off) / (d_off * o_on) if d_off and o_on else math.nan
    rows[0]["sample_odds_ratio_vs_other"] = round(orr, 4) if np.isfinite(orr) else orr
    for r in rows:
        r["note"] = ("descriptive: genes of one system or island are not independent draws; "
                     "inference is in defense_system_enrichment.tsv")
    qc = {"defense_cds_distinct_mapped": n_def, "defense_cds_counted_on_plus_off": sum(cnt["defense"]),
          "defense_cds_excluded_unresolved_contig": excl["defense"], "antidefense_cds_distinct_mapped": n_anti,
          "cds_counted_total": sum(sum(v) for v in cnt.values()),
          "cds_excluded_unresolved_contig": sum(excl.values())}
    return rows, qc


def placement_null(placed, layouts, rep_len, isl, genomes_with_islands, rule):
    """p_on per placed system: chance of being island-borne if placed uniformly at random on its own genome."""
    merged = collections.defaultdict(list)
    for r in isl.itertuples(index=False):
        merged[(r.accession, r.replicon)].append((int(r.start), int(r.end)))
    merged = {k: merge_intervals(v) for k, v in merged.items()}
    cache, out = {}, []
    for s in placed.itertuples(index=False):
        g = s.genome
        if g not in genomes_with_islands:
            out.append(0.0)
            continue
        reps = rep_len.get(g, {})
        if not reps or any(v is None for v in reps.values()):
            out.append(math.nan)
            continue
        offs, span = layouts[(g, s.sys_id)]
        key = (g, tuple(offs), span)
        if key not in cache:
            cache[key] = placement_probability(offs, span, [(L, merged.get((g, rp), [])) for rp, L in reps.items()], rule)
        out.append(cache[key])
    return np.asarray(out, float)


# ================================================================================ analyses
def system_enrichment(placed, p_on, rule_label, n_boot, seed):
    """Observed vs expected island-borne systems under random placement (DC-01)."""
    d = placed.assign(on=(placed["on_island"] == "yes").astype(int), p_on=p_on)
    d = d[np.isfinite(d["p_on"])]
    row = {"rule": rule_label, "n_systems": len(d), "n_genomes": int(d["genome"].nunique()),
           "n_systems_without_null": int((~np.isfinite(p_on)).sum()),
           "observed_on_island": int(d["on"].sum()), "expected_on_island": float(d["p_on"].sum()),
           "null": "each system placed uniformly at random on its own genome (gene layout kept, both orientations)"}
    if len(d) == 0 or row["expected_on_island"] <= 0:
        row.update(obs_exp_ratio=math.nan, ci_low=math.nan, ci_high=math.nan, p=math.nan, p_greater=math.nan,
                   note="no systems in genomes with islands")
        return row
    row["obs_exp_ratio"] = row["observed_on_island"] / row["expected_on_island"]

    def stat(u):
        e = u["p_on"].sum()
        return u["on"].sum() / e if e > 0 else math.nan

    ci = stats.cluster_bootstrap_ci(d[["genome", "on", "p_on"]], "genome", stat, B=n_boot, seed=seed)
    p2, pg, _pl = poisson_binomial_test(row["observed_on_island"], d["p_on"].values)
    row.update(ci_low=ci["ci_low"], ci_high=ci["ci_high"], ci_method=f"genome-cluster bootstrap (B={ci['B']})",
               p=p2, p_greater=pg, p_method="exact Poisson-binomial under the random-placement null", note="")
    return row


def subtype_enrichment(placed, p_on, families, isl_uid_class, min_systems=3):
    """Per subtype: on/off island vs the other subtypes (DC-03, DC-07, DC-13)."""
    d = placed.assign(on=(placed["on_island"] == "yes"), on_any=(placed["on_island_any"] == "yes"), p_on=p_on)
    tot_on, tot = int(d["on"].sum()), len(d)
    pooled = tot_on / tot if tot else math.nan
    rows = []
    for st, sub in sorted(d.groupby("subtype"), key=lambda kv: kv[0]):
        rest = d[d["subtype"] != st]
        a, n = int(sub["on"].sum()), len(sub)
        est, lo, hi = (0.0 if abs(v) < 1e-12 else v for v in stats.wilson(a, n))
        fam_on = sorted({families[u] for u in sub.loc[sub["on"], "island_uid"]}) if families is not None else []
        r = {"subtype": st, "type": ";".join(sorted(set(sub["type"]))), "n_systems": n,
             "n_genomes": int(sub["genome"].nunique()), "n_on_island": a, "n_on_island_any_gene": int(sub["on_any"].sum()),
             "frac_on_island": est, "frac_ci_low": lo, "frac_ci_high": hi,
             "n_genomes_on_island": int(sub.loc[sub["on"], "genome"].nunique()),
             "n_islands_on_island": int(sub.loc[sub["on"], "island_uid"].nunique()),
             "n_families_on_island": len(fam_on) if families is not None else "",
             "rest_frac_on_island": (rest["on"].sum() / len(rest)) if len(rest) else math.nan,
             "pooled_frac_on_island": pooled}
        e = sub["p_on"][np.isfinite(sub["p_on"])].sum()
        r["expected_on_island_random_placement"] = e if np.isfinite(sub["p_on"]).all() else math.nan
        r["obs_exp_random_placement"] = (a / e) if (np.isfinite(sub["p_on"]).all() and e > 0) else math.nan
        # within-genome exact test (always computed)
        tabs = []
        for g, gd in d.groupby("genome"):
            x = gd["subtype"] == st
            tabs.append([[int((x & gd["on"]).sum()), int((x & ~gd["on"]).sum())],
                         [int((~x & gd["on"]).sum()), int((~x & ~gd["on"]).sum())]])
        wg = exact_cmh(tabs)
        r["p_within_genome"] = wg["p"]
        if n < min_systems:
            r.update(test="not_tested", odds_ratio=math.nan, ci_low=math.nan, ci_high=math.nan, p=math.nan,
                     note=f"fewer than {min_systems} systems")
        elif families is not None:
            on_rest = rest[rest["on"]]
            c_acq = len({(families[u], s2) for u, s2 in zip(on_rest["island_uid"], on_rest["subtype"])})
            b, dd = int((~sub["on"]).sum()), int((~rest["on"]).sum())
            fr = stats.fisher_2x2(len(fam_on), b, c_acq, dd)
            r.update(test="fisher_island_family_acquisitions", odds_ratio=fr["odds_ratio"], ci_low=fr["ci_low"],
                     ci_high=fr["ci_high"], p=fr["p"], p_family_collapsed=fr["p"],
                     note=f"on-island systems collapsed to {len(fam_on)} (family, subtype) acquisition(s) vs "
                          f"{c_acq} of other subtypes; off-island systems are system units")
        else:
            r.update(test="exact_conditional_stratified_by_genome", odds_ratio=wg["odds_ratio"],
                     ci_low=wg["ci_low"], ci_high=wg["ci_high"], p=wg["p"],
                     note=f"{wg['n_strata_informative']} informative genome strata; no families table "
                          "(homologous copies across genomes are not collapsed)")
        rows.append(r)
    er = pd.DataFrame(rows)
    if er.empty:
        return er
    er["q_BH"] = stats.bh(er["p"].values)
    er["direction"] = [("not_tested" if not np.isfinite(q) else
                        ("enriched" if q < 0.05 and o > 1 else ("depleted" if q < 0.05 and o < 1 else "ns")))
                       for q, o in zip(er["q_BH"], er["odds_ratio"])]
    er = er.sort_values(["p", "subtype"], na_position="last").reset_index(drop=True)
    lead = ["subtype", "n_systems", "n_on_island", "odds_ratio", "ci_low", "ci_high", "p", "q_BH", "direction", "test"]
    return er[lead + [c for c in er.columns if c not in lead]]


def by_island_class(placed, islands, families):
    """Fraction of islands per MGE class carrying >= 1 island-borne system of ``placed`` (one activity)."""
    borne = placed[placed["on_island"] == "yes"]
    isl_with = set(borne["island_uid"])
    present = sorted(set(islands["mge_class"]), key=lambda c: (CLASS_ORDER.index(c) if c in CLASS_ORDER else 99, c))
    rows = []
    for c in present:
        ic = islands[islands["mge_class"] == c]
        k, n = int(ic["island_uid"].isin(isl_with).sum()), len(ic)
        est, lo, hi = (0.0 if abs(v) < 1e-12 else v for v in stats.wilson(k, n))
        r = {"mge_class": c, "islands_with_system": k, "islands_total": n, "fraction": est, "ci_low": lo, "ci_high": hi,
             "n_island_borne_systems": int((borne["island_mge_class"] == c).sum())}
        if families is not None:
            r["families_total"] = len({families[u] for u in ic["island_uid"]})
            r["families_with_system"] = len({families[u] for u in ic["island_uid"] if u in isl_with})
        rows.append(r)
    return pd.DataFrame(rows)


def genome_lengths(an, rep_len, gffs):
    """Genome length per analysed genome: genome table, else complete replicon lengths, else GFF regions."""
    out, src = {}, {}
    for a, L in zip(an["accession"], an["genome_length_bp"]):
        if np.isfinite(L) and L > 0:
            out[a], src[a] = float(L), "genome_table"
            continue
        reps = rep_len.get(a, {})
        if reps and all(v for v in reps.values()):
            out[a], src[a] = float(sum(reps.values())), "replicon_lengths"
        elif a in gffs and gffs[a].seqlen:
            out[a], src[a] = float(sum(gffs[a].seqlen.values())), "gff_sequence_region"
        else:
            out[a], src[a] = math.nan, "unknown"
    return out, src


def per_genome_table(genomes, an, systems, glen, glen_src):
    st = dict(zip(an["accession"], an["status"]))
    nis = dict(zip(an["accession"], an["n_islands"]))
    rows = []
    for g in sorted(genomes):
        sd = systems[(systems["genome"] == g) & (systems["activity"] == "Defense")]
        sa = systems[(systems["genome"] == g) & (systems["activity"] == "Antidefense")]
        n_na = int((sd["on_island"] == "NA").sum())
        rows.append({"accession": g, "status": st.get(g, ""), "n_islands": int(nis.get(g, 0)),
                     "genome_length_bp": glen.get(g, math.nan), "genome_length_source": glen_src.get(g, ""),
                     "n_defense_systems": len(sd), "n_defense_unplaced": n_na,
                     "n_defense_on_island": int((sd["on_island"] == "yes").sum()),
                     "any_defense_on_island": int((sd["on_island"] == "yes").any()),
                     "n_antidefense_systems": len(sa), "n_antidefense_on_island": int((sa["on_island"] == "yes").sum())})
    return pd.DataFrame(rows)


def _chi2_stat(labels, y):
    labels = np.asarray(labels).astype(str)
    y = np.asarray(y, float)
    lv, inv = np.unique(labels, return_inverse=True)
    n_l = np.bincount(inv, minlength=len(lv)).astype(float)
    k_l = np.bincount(inv, weights=y, minlength=len(lv))
    p = y.mean() if len(y) else 0.0
    if p <= 0 or p >= 1:
        return 0.0
    e1, e0 = n_l * p, n_l * (1 - p)
    return float((((k_l - e1) ** 2) / e1).sum() + (((n_l - k_l - e0) ** 2) / e0).sum())


def carriage_test(gd, factor, strata_cols, carrier_col, permutations, seed, min_carriers):
    """Genome-level carriage by ``factor`` conditional on ``strata_cols`` (contract 5.2)."""
    lv = sorted(gd[factor].unique())
    n_car = int(gd[carrier_col].sum())
    by_level = "; ".join(f"{v} {int(gd.loc[gd[factor] == v, carrier_col].sum())}/{int((gd[factor] == v).sum())}" for v in lv)
    strata = gd[strata_cols].astype(str).agg("|".join, axis=1) if strata_cols else pd.Series("all", index=gd.index)
    by_stratum = " | ".join(
        f"{s}: " + ", ".join(f"{v} {int(sd.loc[sd[factor] == v, carrier_col].sum())}/{int((sd[factor] == v).sum())}"
                             for v in lv if (sd[factor] == v).any())
        for s, sd in gd.groupby(strata, sort=True))
    r = {"n_genomes": len(gd), "n_carriers": n_car, "levels": ";".join(lv), "carriers_by_level": by_level,
         "strata": "+".join(strata_cols) if strata_cols else "none", "carriers_by_stratum": by_stratum,
         "contrast": "", "odds_ratio": math.nan, "ci_low": math.nan, "ci_high": math.nan, "statistic": math.nan,
         "p": math.nan, "test": "not_tested", "note": ""}
    if len(lv) < 2:
        r["note"] = "fewer than 2 levels with >= %d genomes" % MIN_GROUP_GENOMES
        return r
    if n_car < min_carriers:
        r["note"] = f"fewer than {min_carriers} carrier genomes"
        return r
    informative = sum(sd[factor].nunique() > 1 for _, sd in gd.groupby(strata))
    if informative == 0:
        r["note"] = f"no stratum of {r['strata']} contains two levels of {factor} (nested or confounded)"
        return r
    if len(lv) == 2:
        tabs = []
        for _, sd in gd.groupby(strata):
            x = sd[factor] == lv[0]
            y = sd[carrier_col] == 1
            tabs.append([[int((x & y).sum()), int((x & ~y).sum())], [int((~x & y).sum()), int((~x & ~y).sum())]])
        e = exact_cmh(tabs)
        r.update(test="exact_conditional" + ("_stratified" if strata_cols else "_fisher"),
                 contrast=f"{lv[0]} vs {lv[1]}", odds_ratio=e["odds_ratio"], ci_low=e["ci_low"],
                 ci_high=e["ci_high"], statistic=e["statistic"], p=e["p"],
                 note=f"{e['n_strata_informative']} informative stratum/strata")
        return r
    u = gd.assign(_stratum=strata.values)
    res = stats.genome_permutation_test(u, "accession", factor, lambda t: _chi2_stat(t[factor].values, t[carrier_col].values),
                                        strata_col="_stratum", permutations=permutations, seed=seed,
                                        alternative="greater")
    r.update(test="permutation_chi2_within_strata", statistic=res["statistic"], p=res["p"],
             note=f"{res['permutations']} permutations of {factor} labels within strata; {informative} informative stratum/strata")
    return r


def nested_in(df, a, b):
    """True when every level of ``b`` maps to a single level of ``a`` (a is a coarsening of b)."""
    return bool((df.groupby(b)[a].nunique() <= 1).all()) and df[a].nunique() < df[b].nunique()


def group_analyses(pg, placed, meta, cat_factors, covariates, args, families):
    """Load GLM and per-subtype carriage tests by group (genome = unit, zeros included). Returns tables."""
    out = {}
    gd = pg.merge(meta[["accession"] + cat_factors + covariates], on="accession", how="inner")
    n0 = len(gd)
    gd = gd[gd["n_defense_unplaced"] == 0].copy()
    n_unplaced = n0 - len(gd)
    if n_unplaced:
        status.warn(f"{n_unplaced} genome(s) with unplaced defense systems are excluded from the group tests")
    for f in cat_factors:
        gd[f] = gd[f].astype(str)
    miss = (gd[cat_factors] == "").any(axis=1) if cat_factors else pd.Series(False, index=gd.index)
    if miss.any():
        status.warn(f"{int(miss.sum())} genome(s) with an empty value in {cat_factors} are excluded from the group tests")
        gd = gd[~miss]
    out["n_genomes_excluded_unplaced"] = n_unplaced
    out["n_genomes_excluded_missing_factor"] = int(miss.sum())
    # nested factors cannot be tested jointly
    use = list(cat_factors)
    for a in cat_factors:
        for b in cat_factors:
            if a != b and a in use and b in use and nested_in(gd, a, b):
                status.warn(f"--group-cols: {a!r} is a coarsening of {b!r}; it is tested without stratifying by "
                            f"{b!r} and left out of the joint load model")
                use.remove(a)
    # drop levels with < 3 genomes
    small = {f: sorted(v for v, n in gd[f].value_counts().items() if n < MIN_GROUP_GENOMES) for f in cat_factors}
    keep = pd.Series(True, index=gd.index)
    for f in use:
        if small[f]:
            note(f"NOTE: {f} level(s) {small[f]} have fewer than {MIN_GROUP_GENOMES} genomes: reported, not tested")
            keep &= ~gd[f].isin(small[f])
    gdt = gd[keep].copy()
    out["genomes"] = gd
    out["small_levels"] = small
    # ---- load model
    terms = [f for f in use if gdt[f].nunique() >= 2] + covariates
    out["terms"] = terms
    off = "genome_length_bp" if np.isfinite(gdt["genome_length_bp"]).all() and (gdt["genome_length_bp"] > 0).all() else None
    if off is None:
        status.warn("genome length unknown for some genomes: the load model has no length offset")
    if terms and len(gdt) > len(terms) + 1:
        try:
            fit = stats.count_glm(gdt, "n_defense_on_island", terms, offset=off, family="auto")
            out["glm"] = fit
        except Exception as e:                              # reported, not hidden
            status.warn(f"island-borne defense load model not estimable: {e}")
            out["glm_error"] = str(e)
    # ---- carriage by subtype
    subtypes = sorted(set(placed.loc[placed["on_island"] == "yes", "subtype"]))
    carry = {}
    borne = placed[placed["on_island"] == "yes"]
    for st in subtypes:
        carry[st] = set(borne.loc[borne["subtype"] == st, "genome"])
    for f in cat_factors:
        strata_cols = [o for o in use if o != f and not nested_in(gd, f, o)]
        sub = gd[~gd[f].isin(small[f])] if small[f] else gd   # small strata still inform the stratified test
        rows = []
        for st in ["any_defense_system"] + subtypes:
            col = "any_defense_on_island" if st == "any_defense_system" else None
            u = sub[["accession", f] + strata_cols].copy()
            u["carrier"] = (sub[col].astype(int).values if col else sub["accession"].isin(carry[st]).astype(int).values)
            r = carriage_test(u, f, strata_cols, "carrier", args.permutations, args.seed, args.min_carriers)
            r = {"factor": f, "subtype": st, **r}
            if families is not None and st != "any_defense_system":
                fam = {families[x] for x in borne.loc[(borne["subtype"] == st) & borne["genome"].isin(set(u.loc[u.carrier == 1, "accession"])), "island_uid"]}
                r["n_island_families_among_carriers"] = len(fam)
            if small[f]:
                r["note"] = (r["note"] + "; " if r["note"] else "") + f"levels with < {MIN_GROUP_GENOMES} genomes not tested: {small[f]}"
            rows.append(r)
        t = pd.DataFrame(rows)
        t["q_BH"] = stats.bh(t["p"].values)
        out.setdefault("carriage", {})[f] = t
        # descriptive composition (full table; DC-05)
        comp = []
        bg = borne[["genome", "subtype"]].merge(gd[["accession", f]].rename(columns={"accession": "genome"}),
                                                on="genome", how="inner")
        for lvl, lg in gd.groupby(f):
            nb = int((bg[f] == lvl).sum())
            for st in subtypes:
                k = int(((bg[f] == lvl) & (bg["subtype"] == st)).sum())
                comp.append({"factor": f, "level": lvl, "n_genomes": len(lg), "subtype": st,
                             "n_island_borne_systems": k, "prop_of_island_borne_systems": (k / nb) if nb else math.nan,
                             "n_carrier_genomes": int(lg["accession"].isin(carry[st]).sum())})
        out.setdefault("composition", {})[f] = pd.DataFrame(comp)
    return out


# ================================================================================ figures
def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": COL["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


def _gid(x):
    return re.sub(r"[^A-Za-z0-9_.\-]", "_", str(x))


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    note(f"  fig: {name}")


def write_tsv(df, outdir, name):
    mio.write_tsv_atomic(df, os.path.join(outdir, name + ".tsv"))
    note(f"  table: {name}")


def fig_qc(qc, outdir):
    keys_ = ["defense_proteins", "defense_proteins_mapped_to_GFF", "systems_in_analysed_genomes", "systems_placed",
             "defense_systems_placed", "defense_systems_on_island", "antidefense_systems_on_island"]
    keys_ = [k for k in keys_ if k in qc]
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    ax.barh(range(len(keys_))[::-1], [qc[k] for k in keys_], color=COL["blue"], edgecolor=COL["dark"])
    ax.set_yticks(range(len(keys_))[::-1])
    ax.set_yticklabels(keys_, fontsize=7)
    for i, k in enumerate(keys_[::-1]):
        ax.text(qc[k], i, " %d" % qc[k], va="center", fontsize=7)
    ax.set_xlabel("count")
    ax.set_title("Defense-island mapping QC (placed = coordinates on a mapped contig)")
    save(fig, outdir, "fig_def_00_mapping_qc")


def fig_gene_level(rows, sysrow, outdir):
    rows = [r for r in rows if r.get("genomes", "with_islands") == "with_islands"]
    fig, ax = plt.subplots(figsize=(4.8, 3.6))
    lab = [r["set"].replace("_", "\n") for r in rows]
    fr = [r["frac_on_island"] if np.isfinite(r["frac_on_island"]) else 0 for r in rows]
    ax.bar(lab, fr, color=[COL["red"], COL["purple"], COL["grey"]][:len(rows)], edgecolor=COL["dark"])
    for i, (v, r) in enumerate(zip(fr, rows)):
        ax.text(i, v, "%.1f%%\n(%d/%d)" % (100 * v, r["on_island"], r["total"]), ha="center", va="bottom", fontsize=7)
    ax.set_ylabel("fraction of CDS on an island (descriptive)")
    t = "Defense genes vs genome background (%d genomes with islands)" % (rows[0]["n_genomes"] if rows else 0)
    if sysrow and np.isfinite(sysrow.get("obs_exp_ratio", math.nan)):
        t += ("\nsystems: %d observed / %.1f expected on islands, O/E %.2f (95%% CI %.2f-%.2f), p=%s"
              % (sysrow["observed_on_island"], sysrow["expected_on_island"], sysrow["obs_exp_ratio"],
                 sysrow["ci_low"], sysrow["ci_high"], _fmt(sysrow["p"])))
    ax.set_title(t, fontsize=8)
    save(fig, outdir, "fig_def_01_enrichment_on_islands")


def fig_by_class(tab, outdir, what, name_counts, name_frac):
    if tab.empty:
        return
    classes = list(tab["mge_class"])
    cols = [CLASS_COL.get(c, COL["grey"]) for c in classes]
    if name_counts:
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        ax.bar(range(len(classes)), tab["n_island_borne_systems"], color=cols, edgecolor=COL["dark"])
        ax.set_xticks(range(len(classes)))
        ax.set_xticklabels(classes, rotation=15, ha="right")
        for i, v in enumerate(tab["n_island_borne_systems"]):
            ax.text(i, v, str(int(v)), ha="center", va="bottom", fontsize=8)
        ax.set_ylabel(f"island-borne {what} systems")
        ax.set_title(f"Island-borne {what} systems by island type")
        save(fig, outdir, name_counts)
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    fr = tab["fraction"].fillna(0).values
    err = np.vstack([fr - tab["ci_low"].fillna(0).values, tab["ci_high"].fillna(0).values - fr])
    ax.bar(range(len(classes)), fr, color=cols, edgecolor=COL["dark"], yerr=np.clip(err, 0, None),
           error_kw={"elinewidth": 0.8, "capsize": 2})
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(["%s\n%d/%d" % (c, k, n) for c, k, n in zip(classes, tab["islands_with_system"], tab["islands_total"])],
                       fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel(f"fraction of islands with >=1 {what} system")
    ax.set_title(f"Islands carrying {what} systems, by island type (Wilson 95% CI)")
    save(fig, outdir, name_frac)


def fig_subtype_by_class(borne, outdir):
    if borne.empty:
        return
    ct = pd.crosstab(borne["subtype"], borne["island_mge_class"])
    classes = [c for c in CLASS_ORDER if c in ct.columns] + [c for c in ct.columns if c not in CLASS_ORDER]
    ct = ct[classes]
    ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False, kind="mergesort").index]
    fig, ax = plt.subplots(figsize=(1.1 * len(classes) + 3.5, 0.34 * len(ct) + 1.8))
    im = ax.imshow(ct.values, aspect="auto", cmap="magma")
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(classes, rotation=20, ha="right")
    ax.set_yticks(range(len(ct)))
    ax.set_yticklabels(ct.index, fontsize=7)
    for i in range(len(ct)):
        for j in range(len(classes)):
            if ct.values[i, j]:
                ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=6,
                        color="white" if ct.values[i, j] < ct.values.max() / 2 else "black")
    fig.colorbar(im, ax=ax, label="island-borne defense systems")
    ax.set_title("Which defense subtypes on which island type")
    save(fig, outdir, "fig_def_03_subtype_by_island_class")


def fig_multisystem(per_isl, outdir):
    if per_isl.empty:
        return
    vc = per_isl["n_defense_systems"].value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.bar(vc.index, vc.values, color=COL["teal"], edgecolor=COL["dark"])
    ax.set_xlabel("island-borne defense systems per defense-carrying island")
    ax.set_ylabel("islands")
    ax.set_xticks(range(1, int(vc.index.max()) + 1))
    ax.set_title("Defense-system load per defense-carrying island")
    save(fig, outdir, "fig_def_04_defense_islands")


def fig_cooccurrence(borne, outdir):
    isl_sub = borne.groupby("island_uid")["subtype"].apply(lambda s: sorted(set(s)))
    freq = collections.Counter(c for lst in isl_sub for c in lst)
    cats = [c for c, _n in sorted(freq.items(), key=lambda kv: (-kv[1], kv[0]))[:12]]
    if len(cats) < 2:
        return
    M = np.zeros((len(cats), len(cats)))
    for lst in isl_sub:
        pres = [c for c in cats if c in lst]
        for a in pres:
            for b in pres:
                M[cats.index(a), cats.index(b)] += 1
    fig, ax = plt.subplots(figsize=(0.5 * len(cats) + 3, 0.5 * len(cats) + 2.5))
    im = ax.imshow(M, cmap="viridis")
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(cats, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(cats)))
    ax.set_yticklabels(cats, fontsize=7)
    fig.colorbar(im, ax=ax, label="islands carrying both (diagonal: islands carrying the subtype)")
    ax.set_title("Defense-system co-occurrence on islands")
    save(fig, outdir, "fig_def_05_subtype_cooccurrence")


def fig_composition(placed, outdir):
    vc = placed["type"].value_counts()
    vc = vc.loc[sorted(vc.index, key=lambda t: (-vc[t], t))].head(18)
    on = placed[placed["on_island"] == "yes"]["type"].value_counts()
    fig, ax = plt.subplots(figsize=(6, 3.8))
    x = np.arange(len(vc))
    ax.bar(x, vc.values, color=COL["grey"], edgecolor=COL["dark"], label="all placed systems")
    ax.bar(x, [on.get(t, 0) for t in vc.index], color=COL["red"], edgecolor=COL["dark"], label="island-borne")
    ax.set_xticks(x)
    ax.set_xticklabels(vc.index, rotation=55, ha="right", fontsize=7)
    ax.set_ylabel("defense systems")
    ax.set_title("Defense-system composition (all vs island-borne)")
    ax.legend(fontsize=8, frameon=False)
    save(fig, outdir, "fig_def_06_composition")


def fig_subtype_enrichment(er, outdir, top_n=14):
    """Bars = fraction on islands; colour by the test's direction (DC-03)."""
    t = er[er["test"] != "not_tested"].head(top_n)
    if t.empty:
        return
    fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(t) + 1.9))
    y = np.arange(len(t))[::-1]
    for yi, (_, r) in zip(y, t.iterrows()):
        b = ax.barh(yi, r["frac_on_island"], color=DIRECTION_COL[r["direction"]], edgecolor=COL["dark"], linewidth=0.5)
        b.patches[0].set_gid("bar__%s__%s" % (r["direction"], _gid(r["subtype"])))
        ax.plot([r["frac_ci_low"], r["frac_ci_high"]], [yi, yi], color=COL["dark"], lw=0.8)
        ax.plot([r["frac_on_island"]], [yi], "o", ms=5, color=DIRECTION_COL[r["direction"]], mec=COL["dark"],
                mew=0.5, zorder=4)                                       # visible also when the fraction is 0
        ax.text(1.0, yi, " %d/%d" % (r["n_on_island"], r["n_systems"]), va="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels(t["subtype"], fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of systems on islands (Wilson 95% CI)")
    tests = sorted(set(t["test"]))
    ax.set_title("Island association of defense subtypes (%s; BH q<0.05)" % ", ".join(x.replace("_", " ") for x in tests),
                 fontsize=8)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=DIRECTION_COL["enriched"], label="enriched on islands (q<0.05, OR>1)"),
                       Patch(color=DIRECTION_COL["depleted"], label="depleted on islands (q<0.05, OR<1)"),
                       Patch(color=DIRECTION_COL["ns"], label="not significant")],
              fontsize=7, frameon=False, loc="lower right")
    save(fig, outdir, "fig_def_07_subtype_enrichment")


def fig_forest(er, outdir):
    """Per-subtype on-island fraction with the pooled rate and each subtype's leave-one-out rate (DC-13)."""
    t = er[er["n_systems"] >= 3].sort_values("frac_on_island", kind="mergesort")
    if len(t) < 2:
        return
    fig, ax = plt.subplots(figsize=(6.4, 0.34 * len(t) + 1.9))
    y = np.arange(len(t))
    pooled = float(t["pooled_frac_on_island"].iloc[0])
    ax.axvline(pooled, color=COL["dark"], ls="--", lw=0.8, label="pooled rate across all defense systems %.2f" % pooled)
    for yi, (_, r) in zip(y, t.iterrows()):
        ax.plot([r["frac_ci_low"], r["frac_ci_high"]], [yi, yi], color=COL["dark"], lw=0.9)
        ax.plot([r["rest_frac_on_island"]], [yi], "|", color=COL["dark"], ms=8)
        ax.plot([r["frac_on_island"]], [yi], "o", color=DIRECTION_COL.get(r["direction"], COL["grey"]), ms=5, zorder=5)
    ax.plot([], [], "|", color=COL["dark"], ms=8, label="rate of the other subtypes (leave-one-out)")
    ax.set_yticks(y)
    ax.set_yticklabels(["%s (n=%d)" % (s, n) for s, n in zip(t["subtype"], t["n_systems"])], fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of systems on an island (Wilson 95% CI)")
    ax.set_title("Island-borne fraction per defense subtype\n(dot colour: red enriched, blue depleted, grey n.s.; "
                 "test as in fig_def_07)", fontsize=8)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    save(fig, outdir, "fig_def_10_subtype_forest")


def fig_load(gd, factor, lrt_p, family, offset, outdir):
    order = sorted(gd[factor].unique())
    data = [gd.loc[gd[factor] == v, "n_defense_on_island"].values for v in order]
    fig, ax = plt.subplots(figsize=(1.25 * len(order) + 2.2, 3.7))
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    for i, (patch, dd) in enumerate(zip(bp["boxes"], data)):
        patch.set_facecolor(CYCLE[i % len(CYCLE)])
        patch.set_alpha(0.55)
        jit = np.random.default_rng(i).normal(i + 1, 0.06, len(dd))
        ax.scatter(jit, dd, s=8, color=COL["dark"], alpha=0.6, gid="points_" + _gid(order[i]))
    for m in bp["medians"]:
        m.set_color(COL["dark"])
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels(["%s\n(n=%d)" % (v, len(d)) for v, d in zip(order, data)], rotation=0)
    ax.set_ylabel("island-borne defense systems per genome")
    t = f"Island-borne defense load by {factor} (all genomes, zeros included)"
    if lrt_p is not None and np.isfinite(lrt_p):
        t += "\n%s GLM%s, all factors jointly; LR test %s: p=%s" % (
            family, " with log genome-length offset" if offset else "", factor, _fmt(lrt_p))
    ax.set_title(t, fontsize=8)
    save(fig, outdir, "fig_def_08_load_by_%s" % _gid(factor))


def fig_group_composition(comp, factor, outdir, top=11):
    if comp.empty:
        return
    ct = comp.pivot_table(index="subtype", columns="level", values="n_island_borne_systems", aggfunc="sum", fill_value=0)
    if ct.values.sum() == 0:
        return
    tot = ct.sum(axis=1)
    order = sorted(ct.index, key=lambda s: (-tot[s], s))
    keep = order[:top]
    plot = ct.loc[keep].copy()
    if len(order) > top:
        plot.loc["other subtypes (%d)" % (len(order) - top)] = ct.loc[order[top:]].sum(axis=0)
    prop = plot.div(ct.sum(axis=0).replace(0, np.nan), axis=1)        # proportions of the FULL table (DC-05)
    fig, ax = plt.subplots(figsize=(1.5 * prop.shape[1] + 2.8, 4))
    bottom = np.zeros(prop.shape[1])
    for k, stp in enumerate(prop.index):
        v = prop.loc[stp].fillna(0).values
        ax.bar([str(c) for c in prop.columns], v, bottom=bottom, label=str(stp), color=CYCLE[k % len(CYCLE)])
        bottom += v
    n = ct.sum(axis=0)
    ax.set_xticks(range(prop.shape[1]))
    ax.set_xticklabels(["%s\n(%d systems)" % (c, n[c]) for c in prop.columns], rotation=0)
    ax.set_ylabel("proportion of island-borne systems")
    ax.set_title(f"Island-borne defense composition by {factor} (descriptive)")
    ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    save(fig, outdir, "fig_def_09_composition_by_%s" % _gid(factor))


# ================================================================================ run
def clean_outputs(outdir):
    n = 0
    for pat in OUTPUT_GLOBS:
        for f in glob.glob(os.path.join(outdir, pat)):
            os.remove(f)
            n += 1
    if n:
        note(f"NOTE: removed {n} output file(s) of a previous run from {outdir}")


def _gff_stems(gff_dir):
    files = []
    for ext in ("*.gff", "*.gff3", "*.gff.gz", "*.gff3.gz"):
        files += glob.glob(os.path.join(gff_dir, ext))
    return {mio.norm_acc(re.sub(r"\.gff3?(\.gz)?$", "", os.path.basename(f))) for f in files}


def parse_group_cols(text, metadata_cols, explicit):
    cols = [c.strip() for c in (text or "").split(",") if c.strip()]
    missing = [c for c in cols if c not in metadata_cols]
    if missing:
        if explicit:
            raise mio.MetadataJoinError(f"--group-cols {missing} not in the metadata columns {sorted(metadata_cols)}")
        note(f"NOTE: default grouping column(s) {missing} not in the metadata; skipped")
    return [c for c in cols if c in metadata_cols]


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    clean_outputs(args.outdir)
    out = args.outdir
    gt, an, excluded = load_universe(args.genome_table)
    universe = set(an["accession"])
    note(f"genome table: {len(gt)} genomes, {len(an)} analysed, {len(excluded)} excluded by status")
    alias = genome_aliases(gt)                     # GFF / DefenseFinder genome ids -> table accessions
    stems = _gff_stems(args.gff_dir)
    if not stems:
        raise ValueError(f"--gff-dir {args.gff_dir}: no GFF files")
    sysdf = read_defensefinder(args.defensefinder, stems)
    n_df_dup = int(sysdf.attrs.get("exact_duplicate_rows_dropped", 0))
    sysdf["genome"] = sysdf["genome"].map(lambda g: alias.get(g, g))
    need_all = (sysdf["genome"] == "").any()
    wanted = None if need_all else ((set(sysdf["genome"]) | universe) & {alias.get(s, s) for s in stems})
    gffs, _ = load_gff_dir(args.gff_dir, wanted, alias)
    sysdf = resolve_system_genomes(sysdf, gffs)
    islands = load_islands(args.island_calls, args.island_classification, universe)
    families, n_fam_missing = (load_families(args.families, islands) if args.families else (None, 0))
    genomes_with_islands = set(islands["accession"])
    isl_idx = island_index(islands)
    isl_class = dict(zip(islands["island_uid"], islands["mge_class"]))
    rep_len, rep_hash = read_replicons(args.replicon_summary, islands, args.genome_list, alias)
    explicit = read_contig_map(args.contig_map)
    need = genomes_with_islands & set(gffs)
    cmap, cmap_rows = build_contig_map(gffs, need, rep_len, rep_hash, explicit)
    cmap_method = {(r["accession"], r["gff_contig"]): r["method"] for r in cmap_rows}
    systems, inter, layouts, cds_sets = place_systems(sysdf, gffs, cmap, cmap_method, isl_idx, isl_class,
                                                      genomes_with_islands, universe, args.island_rule)
    dgen = universe & set(gffs)                                   # defense universe
    in_u = systems[systems["genome"].isin(universe)]
    placed_all = in_u[in_u["on_island"].isin(["yes", "no"])]
    defense = systems[systems["activity"] == "Defense"]
    anti = systems[systems["activity"] == "Antidefense"]
    placed = placed_all[placed_all["activity"] == "Defense"].reset_index(drop=True)
    placed_anti = placed_all[placed_all["activity"] == "Antidefense"].reset_index(drop=True)
    mc = collections.Counter(r["method"] for r in cmap_rows)
    qc = collections.OrderedDict()
    qc["genomes_in_genome_table"] = len(gt)
    qc["genomes_analysed"] = len(an)
    qc["genomes_excluded_by_status"] = len(excluded)
    qc["gff_files"] = len(stems)
    qc["analysed_genomes_with_gff"] = len(dgen)
    qc["analysed_genomes_without_gff"] = len(universe - set(gffs))
    qc["genomes_defensefinder"] = int(systems["genome"].replace("", np.nan).nunique())
    qc["defensefinder_genomes_not_analysed"] = len(set(systems["genome"]) - universe - {""})
    qc["analysed_genomes_with_gff_without_systems"] = len(dgen - set(systems["genome"]))
    qc["defensefinder_exact_duplicate_rows_dropped"] = n_df_dup
    qc["systems_total"] = len(systems)
    qc["systems_defense"] = len(defense)
    qc["systems_antidefense"] = len(anti)
    qc["activity_from_column"] = int((systems["activity_source"] == "column").sum())
    qc["activity_from_type_prefix"] = int((systems["activity_source"] == "type_prefix").sum())
    qc["activity_type_prefix_conflicts"] = int(sysdf["activity_conflict"].sum())
    qc["systems_in_analysed_genomes"] = len(in_u)
    qc["defense_proteins"] = int(in_u["n_genes_total"].sum())
    qc["defense_proteins_mapped_to_GFF"] = int(in_u["n_genes_mapped"].sum())
    qc["defense_proteins_ambiguous_alias"] = int(in_u["n_proteins_ambiguous"].sum())
    qc["defense_proteins_unmapped"] = int(in_u["n_proteins_unmapped"].sum())
    qc["systems_with_coords"] = int((in_u["n_genes_mapped"] > 0).sum())
    qc["systems_partially_mapped"] = int(((in_u["n_genes_mapped"] > 0) & (in_u["n_genes_mapped"] < in_u["n_genes_total"])).sum())
    qc["systems_multi_contig"] = int((in_u["multi_contig"] == "yes").sum())
    qc["gff_contigs_mapped_considered"] = len(cmap_rows)
    for m in ("explicit", "name", "sequence", "length"):
        qc[f"contigs_mapped_{m}"] = mc.get(m, 0)
    qc["contigs_unresolved"] = sum(v for k, v in mc.items() if k in ("unresolved", "name_length_mismatch", "explicit_unknown_replicon"))
    qc["contigs_ambiguous"] = sum(v for k, v in mc.items() if k.startswith("ambiguous"))
    for st in ("no_coordinates", "unresolved_contig", "genome_without_gff"):
        qc[f"systems_unplaced_{st}"] = int((in_u["placement_status"] == st).sum())
    qc["systems_unplaced_genome_without_gff_any_genome"] = int((systems["placement_status"] == "genome_without_gff").sum())
    qc["systems_placed"] = len(placed_all)
    qc["placed_fraction"] = round(len(placed_all) / len(in_u), 4) if len(in_u) else math.nan
    qc["island_rule"] = args.island_rule
    qc["defense_systems_placed"] = len(placed)
    qc["defense_systems_on_island"] = int((placed["on_island"] == "yes").sum())
    qc["systems_on_island"] = qc["defense_systems_on_island"]
    qc["defense_systems_on_island_any_gene"] = int((placed["on_island_any"] == "yes").sum())
    qc["defense_systems_partial_placement"] = int((placed["placement"] == "partial").sum())
    qc["antidefense_systems_placed"] = len(placed_anti)
    qc["antidefense_systems_on_island"] = int((placed_anti["on_island"] == "yes").sum())
    qc["islands_total"] = len(islands)
    qc["islands_in_genomes_with_gff"] = int(islands["accession"].isin(dgen).sum())
    qc["genomes_with_islands"] = len(genomes_with_islands)
    qc["islands_with_defense"] = int(placed.loc[placed["on_island"] == "yes", "island_uid"].nunique())
    if families is not None:
        qc["islands_not_in_families_table"] = n_fam_missing
    write_tsv(pd.DataFrame(cmap_rows, columns=["accession", "gff_contig", "gff_length", "replicon",
                                               "replicon_length", "method"]), out, "defense_contig_map")

    def write_qc():
        write_tsv(pd.DataFrame({"metric": list(qc), "n": list(qc.values())}), out, "defense_mapping_qc")

    frac = qc["placed_fraction"]
    if len(in_u) and frac < args.min_mapped_fraction:
        write_qc()
        write_tsv(in_u[in_u["on_island"] == "NA"], out, "defense_placement_failures")
        raise RuntimeError(f"only {frac:.1%} of the {len(in_u)} DefenseFinder systems of analysed genomes could be "
                           f"placed (< --min-mapped-fraction {args.min_mapped_fraction}); see "
                           f"defense_placement_failures.tsv and defense_contig_map.tsv (naming mismatch between "
                           f"DefenseFinder, GFFs and the island calls?)")
    if len(in_u) and frac < 1:
        status.warn(f"{len(in_u) - len(placed_all)} of {len(in_u)} systems of analysed genomes are unplaced "
                    "(on_island = NA) and excluded from all tests; see defense_mapping_qc.tsv")
    write_tsv(defense.reset_index(drop=True), out, "defense_systems_annotated")
    write_tsv(anti.reset_index(drop=True), out, "antidefense_systems_annotated")
    icols = ["sys_id", "type", "subtype", "activity", "genome", "accession", "island_id", "island_uid",
             "island_mge_class", "contig", "replicon", "n_genes_in_island", "n_genes_on_contig", "n_genes_total",
             "island_borne"]
    inter = inter if not inter.empty else pd.DataFrame(columns=icols)
    write_tsv(inter[inter["activity"] == "Defense"], out, "defense_island_intersections")
    write_tsv(inter[inter["activity"] == "Antidefense"], out, "antidefense_island_intersections")
    if placed.empty:
        write_qc()
        raise status.NotApplicable(f"no placed Defense systems in the {len(dgen)} analysed genomes with a GFF")
    if not genomes_with_islands:
        write_qc()
        raise status.NotApplicable(f"no islands in the {len(an)} analysed genomes")
    # ---- gene level (descriptive): genomes with islands (primary, as in the baseline) and all analysed genomes
    gwi = dgen & genomes_with_islands
    grows, gqc = gene_level(gffs, gwi, genomes_with_islands, cmap, isl_idx, cds_sets)
    grows_all, gqc_all = gene_level(gffs, dgen, genomes_with_islands, cmap, isl_idx, cds_sets)
    for rws, lab, n in ((grows, "with_islands", len(gwi)), (grows_all, "all_analysed", len(dgen))):
        for r in rws:
            r["genomes"], r["n_genomes"] = lab, n
    qc.update(gqc)
    qc.update({k + "_all_analysed_genomes": v for k, v in gqc_all.items()})
    write_tsv(pd.DataFrame(grows + grows_all), out, "defense_enrichment")
    # ---- system level: systems of genomes that carry islands (elsewhere no system can be island-borne)
    placed_i = placed[placed["genome"].isin(genomes_with_islands)].reset_index(drop=True)
    qc["defense_systems_placed_in_genomes_with_islands"] = len(placed_i)
    p_on = placement_null(placed_i, layouts, rep_len, islands, genomes_with_islands, args.island_rule)
    srows = [system_enrichment(placed_i, p_on, args.island_rule, args.bootstrap, args.seed)]
    if args.island_rule != "any":
        anyp = placed_i.assign(on_island=placed_i["on_island_any"])
        p_any = placement_null(anyp, layouts, rep_len, islands, genomes_with_islands, "any")
        srows.append(system_enrichment(anyp, p_any, "any (sensitivity)", args.bootstrap, args.seed))
    write_tsv(pd.DataFrame(srows), out, "defense_system_enrichment")
    # ---- subtypes (systems of genomes with islands)
    er = subtype_enrichment(placed_i, p_on, families, isl_class)
    write_tsv(er, out, "defense_subtype_enrichment")
    # ---- island classes, multi-system islands
    isl_d = islands[islands["accession"].isin(dgen)]               # islands of genomes with an annotation
    bc = by_island_class(placed, isl_d, families)
    write_tsv(bc, out, "defense_by_island_class")
    ac = by_island_class(placed_anti, isl_d, families)
    write_tsv(ac, out, "antidefense_by_island_class")
    borne = placed[placed["on_island"] == "yes"]
    per_isl = (borne.groupby("island_uid").agg(n_defense_systems=("sys_id", "size"),
                                               subtypes=("subtype", lambda s: ";".join(sorted(set(s)))))
               .reset_index())
    per_isl = per_isl.merge(islands[["island_uid", "accession", "island_id", "mge_class"]], on="island_uid", how="left")
    multi = per_isl[per_isl["n_defense_systems"] >= 2].sort_values(["n_defense_systems", "island_uid"], ascending=[False, True])
    write_tsv(multi[["accession", "island_id", "island_uid", "mge_class", "n_defense_systems", "subtypes"]],
              out, "defense_multisystem_islands")
    # ---- per genome
    glen, glen_src = genome_lengths(an, rep_len, gffs)
    pg = per_genome_table(dgen, an, systems[systems["genome"].isin(dgen)], glen, glen_src)
    # ---- groups
    glm_p, glm_fam, glm_off = {}, "", False
    if args.metadata:
        meta_cols = set(mio.read_tsv(args.metadata).columns)
        explicit_cols = args.group_cols is not None
        gcols = parse_group_cols(args.group_cols if explicit_cols else "species,location", meta_cols, explicit_cols)
        meta, _rep = mio.load_metadata(args.metadata, universe=sorted(dgen), required=gcols,
                                       allow_missing=args.allow_missing_metadata,
                                       report_path=os.path.join(out, "metadata_join_report.tsv"))
        num = set(mio.numeric_columns(meta[gcols])) if gcols else set()
        if num:
            note(f"NOTE: numeric column(s) {sorted(num)} are covariates of the load model, not grouping factors (DC-08)")
        cat = [c for c in gcols if c not in num]
        cov = [c for c in gcols if c in num]
        pg["in_metadata"] = pg["accession"].isin(set(meta["accession"])).map({True: "yes", False: "no"})
        if cat or cov:
            ga = group_analyses(pg, placed, meta, cat, cov, args, families)
            if "glm" in ga:
                fit = ga["glm"]
                coef = fit["coefficients"].copy()
                for k in ("family", "alpha", "theta", "nb_vs_poisson_p", "pearson_dispersion_poisson", "n",
                          "dropped", "offset", "formula"):
                    coef[k] = fit[k]
                coef["notes"] = "; ".join(fit["notes"])
                write_tsv(coef, out, "defense_island_load_model")
                lrt = fit["lr_tests"].copy()
                lrt["q_BH"] = stats.bh(lrt["p"].values)
                lrt["family"], lrt["n"], lrt["offset"] = fit["family"], fit["n"], fit["offset"]
                write_tsv(lrt, out, "defense_island_load_tests")
                glm_p = dict(zip(lrt["term"], lrt["p"]))
                glm_fam, glm_off = fit["family"], bool(fit["offset"])
            else:                                         # say why instead of leaving the table out (contract 6)
                why = ga.get("glm_error") or ("no grouping factor or covariate with >= 2 values" if not ga.get("terms")
                                              else "too few genomes for the number of model terms")
                write_tsv(pd.DataFrame([{"term": t, "df": math.nan, "lr_chi2": math.nan, "p": math.nan, "q_BH": math.nan,
                                         "family": "", "n": len(ga["genomes"]), "offset": "",
                                         "note": f"not estimated: {why}"} for t in (ga.get("terms") or ["(none)"])]),
                          out, "defense_island_load_tests")
            gd = ga["genomes"]
            desc = []
            for f in cat:
                for lvl, lg in gd.groupby(f):
                    desc.append({"factor": f, "level": lvl, "n_genomes": len(lg),
                                 "n_carriers": int(lg["any_defense_on_island"].sum()),
                                 "mean_island_borne_systems": lg["n_defense_on_island"].mean(),
                                 "median_island_borne_systems": lg["n_defense_on_island"].median(),
                                 "total_island_borne_systems": int(lg["n_defense_on_island"].sum()),
                                 "tested": "no" if lvl in ga["small_levels"].get(f, []) else "yes"})
            write_tsv(pd.DataFrame(desc), out, "defense_island_load_by_group")
            for f in cat:
                write_tsv(ga["carriage"][f], out, "defense_by_group_%s" % _gid(f))
                write_tsv(ga["composition"][f], out, "defense_composition_by_%s" % _gid(f))
                fig_load(gd, f, glm_p.get(f), glm_fam, glm_off, out)
                fig_group_composition(ga["composition"][f], f, out)
            qc["genomes_in_group_tests"] = len(gd)
            qc["genomes_excluded_unplaced_systems"] = ga["n_genomes_excluded_unplaced"]
    else:
        note("NOTE: no --metadata: group comparisons skipped")
    write_tsv(pg, out, "defense_per_genome")
    write_qc()
    # ---- figures
    for fn in (lambda: fig_qc(qc, out), lambda: fig_gene_level(grows, srows[0], out),
               lambda: fig_by_class(bc, out, "defense", "fig_def_02_systems_by_island_class",
                                    "fig_def_02b_fraction_islands_with_defense"),
               lambda: fig_by_class(ac, out, "antidefense", None, "fig_def_11_antidefense_by_island_class"),
               lambda: fig_subtype_by_class(borne, out), lambda: fig_multisystem(per_isl, out),
               lambda: fig_cooccurrence(borne, out), lambda: fig_composition(placed_i, out),
               lambda: fig_subtype_enrichment(er, out), lambda: fig_forest(er, out)):
        fn()
    note(f"done: {len(placed)} placed defense systems, {qc['defense_systems_on_island']} island-borne "
         f"({args.island_rule} rule) in {len(dgen)} analysed genomes -> {out}")
    return 0


# ================================================================================ CLI
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--defensefinder", help="DefenseFinder systems table, or a directory of *_defense_finder_systems.tsv")
    ap.add_argument("--gff-dir", help="directory of GFF3 files, one per genome (the annotation DefenseFinder used)")
    ap.add_argument("--island-calls", help="island_calls.tsv")
    ap.add_argument("--island-classification", default="", help="island_mge_classification.tsv (mge_class)")
    ap.add_argument("--genome-table", help="island_summary_per_genome.tsv (analysed universe; required)")
    ap.add_argument("--replicon-summary", default="", help="replicon_summary.tsv (replicon names and lengths)")
    ap.add_argument("--genome-list", default="", help="logs/genomes.list: input assemblies for sequence-identity "
                    "contig mapping")
    ap.add_argument("--contig-map", default="", help="explicit contig map: accession, gff_contig, replicon")
    ap.add_argument("--metadata", default="", help="accession + grouping columns")
    ap.add_argument("--group-cols", default=None, help="grouping factors (default species,location); numeric "
                    "columns are covariates of the load model")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="continue without analysed genomes that lack metadata (listed on stderr)")
    ap.add_argument("--families", default="", help="island_families.tsv (island_uid/accession+island_id, family_id)")
    ap.add_argument("--island-rule", choices=ISLAND_RULES, default="majority",
                    help="island-borne system: majority (default) / all / any of its mapped genes inside islands")
    ap.add_argument("--min-mapped-fraction", type=float, default=0.9,
                    help="fail when fewer systems of analysed genomes can be placed (default 0.9)")
    ap.add_argument("--min-carriers", type=int, default=3, help="carrier genomes needed to test a subtype (default 3)")
    ap.add_argument("--permutations", type=int, default=9999)
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--domain", default="", help="A|B|M|G (accepted; DefenseFinder is domain-neutral)")
    ap.add_argument("--outdir", default="defense_islands")
    ap.add_argument("--selftest", action="store_true")
    return ap


def selftest():
    """Synthetic end-to-end check: aliases, anti-defense exclusion, majority rule, zero-load genomes."""
    import tempfile
    d = tempfile.mkdtemp()
    gdir = os.path.join(d, "gff")
    os.makedirs(gdir)
    with open(os.path.join(gdir, "G1.gff"), "w") as fh:
        fh.write("##gff-version 3\n##sequence-region c1 1 20000\n")
        for k, (s, e) in enumerate([(1100, 1300), (1400, 1600), (1700, 1900), (8000, 8200), (9000, 9200)], 1):
            fh.write(f"c1\tx\tCDS\t{s}\t{e}\t.\t+\t0\tID=G1_{k:05d};Name=hsd{k};gene=hsd{k};locus_tag=G1_{k:05d}\n")
    with open(os.path.join(gdir, "G2.gff"), "w") as fh:
        fh.write("##gff-version 3\n##sequence-region c1 1 20000\n")
        fh.write("c1\tx\tCDS\t500\t700\t.\t+\t0\tID=G2_00001;locus_tag=G2_00001\n")
    df = os.path.join(d, "df.tsv")
    with open(df, "w") as fh:
        fh.write("sys_id\ttype\tsubtype\tactivity\tprotein_in_syst\tgenome\n")
        fh.write("G1_RM_1\tRM\tRM_Type_I\tDefense\tG1_00001,G1_00002\tG1\n")
        fh.write("G1_Acr_2\tAnti_CRISPR\tacriii1\tAntidefense\tG1_00003\tG1\n")
        fh.write("G1_Gab_3\tGabija\tGabija\tDefense\tG1_00004,G1_00005\tG1\n")
        fh.write("G2_Gab_1\tGabija\tGabija\tDefense\tG2_00001\tG2\n")
    calls = os.path.join(d, "calls.tsv")
    with open(calls, "w") as fh:
        fh.write("accession\tisland_id\treplicon\tstart\tend\tmge_class\n")
        fh.write("G1\tI1\tc1\t1000\t2000\tICE\n")
    gt = os.path.join(d, "gt.tsv")
    with open(gt, "w") as fh:
        fh.write("accession\tstatus\tn_islands\tgenome_length_bp\nG1\tok\t1\t20000\nG2\tno_islands\t0\t20000\n")
    args = build_parser().parse_args(["--defensefinder", df, "--gff-dir", gdir, "--island-calls", calls,
                                      "--genome-table", gt, "--outdir", os.path.join(d, "out"),
                                      "--bootstrap", "50", "--permutations", "99"])
    run(args)
    rd = lambda n: mio.read_tsv(os.path.join(d, "out", n + ".tsv"))  # noqa: E731
    en = rd("defense_enrichment")
    wi = en[en["genomes"] == "with_islands"].set_index("set")
    al = en[en["genomes"] == "all_analysed"].set_index("set")
    assert (int(wi.loc["defense_genes", "on_island"]), int(wi.loc["defense_genes", "off_island"])) == (2, 2), wi
    assert (int(al.loc["defense_genes", "on_island"]), int(al.loc["defense_genes", "off_island"])) == (2, 3), al
    sa = rd("defense_systems_annotated")
    assert "Antidefense" not in set(sa["activity"]) and len(sa) == 3
    assert rd("antidefense_systems_annotated")["on_island"].tolist() == ["yes"]
    assert sa.set_index("sys_id").loc["G1_RM_1", "on_island"] == "yes"
    pg = rd("defense_per_genome").set_index("accession")
    assert int(pg.loc["G2", "n_defense_on_island"]) == 0
    print("SELFTEST PASS (aliases, anti-defense exclusion, majority rule, zero-load genome) ->", d)
    return 0


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    for req, nm in ((args.defensefinder, "--defensefinder"), (args.gff_dir, "--gff-dir"),
                    (args.island_calls, "--island-calls"), (args.genome_table, "--genome-table")):
        if not req:
            ap.error("%s is required (or use --selftest)" % nm)
    if args.domain:
        try:
            status.domain_name(args.domain)
        except ValueError as e:
            ap.error(str(e))
    if not 0 <= args.min_mapped_fraction <= 1:
        ap.error("--min-mapped-fraction must be in [0, 1]")
    return run(args)


if __name__ == "__main__":
    status.run_main(main)
