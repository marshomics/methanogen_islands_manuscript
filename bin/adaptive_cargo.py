#!/usr/bin/env python3
"""
adaptive_cargo.py
=================

Screen island cargo for gene classes relevant to methanogen niche adaptation and defense, and compare their
carriage between groups of genomes (species, location).

Panel (hmms/adaptive_cargo_panel.tsv, one row per evidence item; --panel to replace it)
  restriction_modification, crispr_cas, anti_crispr, toxin_antitoxin, heavy_metal_resistance, arsenic_resistance,
  nitrogen_fixation, methyltransferase_methanogenesis (methylotrophic methyltransferases), methanogenesis_core
  (MCR, MTR), hydrogenase, cobalamin_corrinoid, transporter, sulfur_metabolism.
  A gene is tagged from
    * its Pfam annotation (island_genes.tsv 'pfam'): exact family accession or name (names of Pfam 35.0 and of
      TIGER's bundled Pfam release are both listed), never a substring;
    * its product: curated phrases matched on token boundaries, case-insensitive (mi_common.match; 'hydrogenase'
      does not match 'dehydrogenase'), and gene symbols matched case-sensitively ('MerA' does not match
      'polymerase', 'NifE' does not match '[NiFe]'); exclusion phrases veto a category's term and symbol hits;
    * optionally curated island-level evidence: --curated-cargo (annotate_cargo.sh: DefenseFinder,
      AntiDefenseFinder, AMRFinderPlus --plus) and --defense-islands-dir (defense_islands.py island-borne systems).
  Per-category precision and recall on the labelled examples hmms/adaptive_cargo_labelled_set.tsv are reported in
  adaptive_cargo_panel_validation.tsv, and annotation coverage in adaptive_cargo_annotation_qc.tsv.
  The panel is archaeal (--domain A). For B/M/G the script exits with code 3 (NOT_APPLICABLE) unless --panel gives
  categories for that domain; bacterial island cargo is better assessed with annotate_cargo.sh (AMRFinderPlus
  --plus, DefenseFinder).

Inputs
  --genes island_genes.tsv  --island-calls island_calls.tsv (the island universe)  --genome-table
  island_summary_per_genome.tsv (analysed genomes)  --metadata accession + --group-cols (default species,location)
  [--families island_families.tsv] [--curated-cargo curated_cargo.tsv] [--defense-islands-dir DIR] [--domain A|B|M|G]

Statistics
  Denominators are all islands (and all analysed genomes) of each group, including islands and genomes without
  any panel hit (DC-24). Tests are at genome level: carriage of a category (>= 1 island with it) per analysed
  genome, zero-island genomes included; for a two-level factor one exact test stratified by the other factor(s)
  (exact conditional / R mantelhaen.test(exact=TRUE)), for >2 levels a permutation test within strata of the other
  factor(s); levels with < 3 genomes and categories with < --min-carriers carrier genomes are reported, not tested;
  BH within each table. With --families the number of distinct island families carrying each category is reported.

Outputs (--outdir)
  adaptive_cargo_genes.tsv              one row per tagged gene x category, with the evidence
  adaptive_cargo_islands.tsv            one row per island of the analysed genomes (categories, evidence)
  adaptive_cargo_counts_<factor>.tsv    per category x group: islands with it / all islands, genomes with it / all
  adaptive_cargo_enrichment_<factor>.tsv  per category: genome-level carriage test, q_BH
  adaptive_cargo_annotation_qc.tsv, adaptive_cargo_panel_validation.tsv, metadata_join_report.tsv
  cmp_adaptive_cargo_by_<factor>.{png,svg}
Outputs of a previous run are deleted first. Exit codes: 0 ok, 1 error, 2 usage, 3 not applicable.

Self-test:  python3 adaptive_cargo.py --selftest
"""

import argparse
import collections
import glob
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys, match, stats, status  # noqa: E402
import defense_islands as dfi  # noqa: E402  (shared exact stratified tests and island-key helpers)

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PANEL = os.path.join(os.path.dirname(HERE), "hmms", "adaptive_cargo_panel.tsv")
DEFAULT_LABELLED = os.path.join(os.path.dirname(HERE), "hmms", "adaptive_cargo_labelled_set.tsv")
OUTPUT_GLOBS = ("adaptive_cargo_*.tsv", "cmp_adaptive_cargo_by_*.png", "cmp_adaptive_cargo_by_*.svg",
                "metadata_join_report.tsv")
PFAM_SPLIT = re.compile(r"[;,|\s()]+")
# island_genes "category" codes (collect_islands.py) that correspond to panel categories; used only for the QC
# cross-check in adaptive_cargo_annotation_qc.tsv, never for tagging (the panel is the single validated rule set)
CATEGORY_CODES = {"RM": "restriction_modification", "TA": "toxin_antitoxin", "CAS": "crispr_cas"}
HYPOTHETICAL = re.compile(r"^(hypothetical|uncharacteri[sz]ed|putative uncharacteri[sz]ed)( protein)?$", re.I)


def note(msg):
    print(msg, file=sys.stderr, flush=True)


# ================================================================================ panel
class CargoPanel:
    """Pfam (accession + exact names) and product-term rules per category (contract: no substring matching)."""

    def __init__(self, rows, domain, source=""):
        self.source = source
        self.domain = domain
        self.categories = []
        self.pfam_acc = collections.defaultdict(set)     # accession -> categories
        self.pfam_name = collections.defaultdict(set)    # lower-case name -> categories
        terms = collections.defaultdict(list)
        symbols = collections.defaultdict(list)
        excl = collections.defaultdict(list)
        for r in rows:
            doms = {d.strip().upper() for d in str(r.get("domains", "")).split(",") if d.strip()}
            if not (doms & {domain, "ALL"}):
                continue
            cat, kind, val = r["category"].strip(), r["kind"].strip().lower(), r["value"].strip()
            if not cat or not val:
                continue
            if cat not in self.categories:
                self.categories.append(cat)
            if kind == "pfam":
                self.pfam_acc[val.split(".")[0]].add(cat)
                for nm in str(r.get("names", "")).split("|"):
                    if nm.strip():
                        self.pfam_name[nm.strip().lower()].add(cat)
            elif kind == "term":
                terms[cat].append(val)
            elif kind == "symbol":
                symbols[cat].append(val)
            elif kind == "exclude":
                excl[cat].append(val)
            else:
                raise ValueError(f"panel {source}: unknown kind {kind!r} (pfam, term, symbol or exclude)")
        self.text = match.Panel({c: {"terms": terms.get(c, []), "exclude": excl.get(c, [])} for c in self.categories})
        self.symbols = {c: match.term_regex(symbols[c], flags=0) for c in self.categories if symbols.get(c)}
        self.exclude = {c: match.term_regex(excl[c]) for c in self.categories if excl.get(c)}

    def explain(self, product, pfam):
        """{category: evidence} for one gene; evidence 'pfam:<id>' wins over 'term:<text>'."""
        out = {}
        tokens = [t for t in PFAM_SPLIT.split(pfam or "") if t]
        accs = match.accessions(pfam or "")
        for a in sorted(accs):
            for c in self.pfam_acc.get(a, ()):
                out.setdefault(c, f"pfam:{a}")
        for t in tokens:
            for c in self.pfam_name.get(t.lower(), ()):
                out.setdefault(c, f"pfam:{t}")
        if product:
            for c, why in self.text.explain(product).items():
                out.setdefault(c, why)
            for c, rx in self.symbols.items():
                m = rx.search(product)
                if m and c not in out and not (c in self.exclude and self.exclude[c].search(product)):
                    out[c] = f"symbol:{m.group(0)}"
        return out


def read_panel(path, domain):
    if not os.path.isfile(path):
        raise ValueError(f"panel file not found: {path}")
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, comment="#")
    need = {"category", "domains", "kind", "value"}
    if need - set(df.columns):
        raise ValueError(f"panel {path}: missing columns {sorted(need - set(df.columns))}")
    return CargoPanel(df.to_dict("records"), domain, path)


def validate_panel(panel, labelled_path):
    """Per-category precision/recall of the panel on labelled examples (DC-22)."""
    if not labelled_path or not os.path.isfile(labelled_path):
        return pd.DataFrame()
    lab = pd.read_csv(labelled_path, sep="\t", dtype=str, keep_default_na=False, comment="#")
    tp, fp, fn = collections.Counter(), collections.Counter(), collections.Counter()
    for r in lab.itertuples(index=False):
        exp = {c for c in r.categories.split(";") if c}
        got = set(panel.explain(r.product, r.pfam))
        for c in got & exp:
            tp[c] += 1
        for c in got - exp:
            fp[c] += 1
        for c in exp - got:
            fn[c] += 1
    rows = []
    for c in panel.categories:
        p = tp[c] / (tp[c] + fp[c]) if tp[c] + fp[c] else math.nan
        rc = tp[c] / (tp[c] + fn[c]) if tp[c] + fn[c] else math.nan
        rows.append({"category": c, "true_positive": tp[c], "false_positive": fp[c], "false_negative": fn[c],
                     "precision": p, "recall": rc, "n_labelled_examples": len(lab)})
    return pd.DataFrame(rows)


# ================================================================================ curated evidence
def curated_categories(tool, system, activity=""):
    t, s = (tool or "").lower(), (system or "")
    sl = s.lower()
    if t == "antidefensefinder" or (t == "defensefinder" and activity.lower().startswith("anti")):
        return ["anti_crispr"] if ("crispr" in sl or re.search(r"(?<![a-z])acr", sl)) else []
    if t == "defensefinder":
        if re.match(r"^rm[_\-]", sl) or "restriction" in sl:
            return ["restriction_modification"]
        if re.match(r"^cas[_\-]", sl) or sl.startswith("cas_class") or "crispr" in sl:
            return ["crispr_cas"]
        return []
    if t == "amrfinderplus":
        parts = [p.strip().upper() for p in re.split(r"[:/]", s)]
        if "METAL" in parts or any(p in ("MERCURY", "COPPER", "CADMIUM", "ZINC", "NICKEL", "COBALT", "SILVER", "LEAD",
                                          "TELLURIUM", "CHROMIUM") for p in parts):
            return ["arsenic_resistance"] if any("ARSEN" in p for p in parts) else ["heavy_metal_resistance"]
        if any("ARSEN" in p for p in parts):
            return ["arsenic_resistance"]
    return []


def read_curated(curated_path, defense_dir, universe_uids):
    """island_uid -> {category: evidence} from annotate_cargo.sh and defense_islands.py outputs."""
    out = collections.defaultdict(dict)
    if curated_path:
        cc = dfi.with_uid(mio.read_tsv(curated_path), curated_path)
        for r in cc.to_dict("records"):
            for c in curated_categories(r.get("tool", ""), r.get("system", ""), r.get("activity", "")):
                out[r["island_uid"]].setdefault(c, f"{r.get('tool', '')}:{r.get('system', '')}")
    if defense_dir:
        for fn, act in (("defense_systems_annotated.tsv", "Defense"), ("antidefense_systems_annotated.tsv", "Antidefense")):
            p = os.path.join(defense_dir, fn)
            if not os.path.isfile(p):
                continue
            t = mio.read_tsv(p)
            if "island_uid" not in t.columns:
                raise ValueError(f"{p}: no island_uid column (defense_islands.py from this pipeline version needed)")
            t = t[(t.get("on_island", "") == "yes") & (t["island_uid"] != "")]
            tool = "DefenseFinder" if act == "Defense" else "AntiDefenseFinder"
            for r in t.to_dict("records"):
                for c in curated_categories(tool, r.get("subtype", "") or r.get("type", ""), act):
                    out[r["island_uid"]].setdefault(c, f"defense_islands:{r.get('subtype', '')}")
    unknown = sorted(set(out) - set(universe_uids))
    if unknown:
        status.warn(f"{len(unknown)} island(s) in the curated evidence are not in the island universe and are ignored, "
                    f"e.g. {unknown[:3]}")
        for u in unknown:
            out.pop(u)
    return out


# ================================================================================ run
def clean_outputs(outdir):
    for pat in OUTPUT_GLOBS:
        for f in glob.glob(os.path.join(outdir, pat)):
            os.remove(f)


def write_tsv(df, outdir, name):
    mio.write_tsv_atomic(df, os.path.join(outdir, name + ".tsv"))
    note(f"  table: {name}")


def load_genes(path, universe):
    """island_genes.tsv rows of the analysed genomes (CDS only).

    Pfam evidence is the union of 'pfam' and 'pfam_all' (collect_islands.py writes every Pfam hit to pfam_all,
    as 'name(accession)' tokens). 'functional_tags' is never read (it holds collect_islands category codes, and
    keyword-scanning it was the DC-22/DC-23 failure). Products of current tables are already URL-unescaped;
    only legacy tables (no pfam_all / category_evidence column) are unescaped here."""
    g = dfi.with_uid(mio.read_tsv(path), path)
    for c in ("gene_id", "product"):
        if c not in g.columns:
            raise ValueError(f"{path}: missing column {c!r}")
    legacy = not ({"pfam_all", "category_evidence"} & set(g.columns))
    if "pfam" not in g.columns and "pfam_all" not in g.columns:
        status.warn(f"{path}: no 'pfam'/'pfam_all' column; tagging from product text only")
    g["pfam"] = [";".join(x for x in (a, b) if x) for a, b in
                 zip(g.get("pfam", pd.Series("", index=g.index)), g.get("pfam_all", pd.Series("", index=g.index)))]
    if "gene_type" in g.columns:
        g = g[g["gene_type"].isin(["CDS", ""])]
    g = g[g["accession"].isin(universe)].copy()
    if legacy:
        g["product"] = g["product"].map(lambda s: urllib.parse.unquote(s))
    g.attrs["format"] = "legacy (URL-escaped products, no pfam_all)" if legacy else "collect_islands (pfam + pfam_all)"
    return g.reset_index(drop=True)


def category_codes(row_cat, row_ev):
    """collect_islands codes of one gene: 'category' plus the ';also:<codes>' list of category_evidence."""
    codes = {c.strip() for c in re.split(r"[;,\s]+", row_cat or "") if c.strip()}
    for m in re.finditer(r"also:([A-Za-z0-9_,\- ]+)", row_ev or ""):
        codes |= {c.strip() for c in re.split(r"[,\s]+", m.group(1)) if c.strip()}
    return codes


def category_agreement(genes, gene_hits):
    """Per code of CATEGORY_CODES: genes tagged by the panel and/or carrying the collect_islands code.

    Only for current collect_islands tables (category codes + category_evidence/pfam_all); the legacy 'category'
    column used another vocabulary, so no cross-check is reported for it."""
    if "category" not in genes.columns or not ({"category_evidence", "pfam_all"} & set(genes.columns)):
        return []
    ev = genes["category_evidence"] if "category_evidence" in genes.columns else pd.Series("", index=genes.index)
    codes = [category_codes(c, e) for c, e in zip(genes["category"], ev)]
    tagged = collections.defaultdict(set)
    if len(gene_hits):
        for cat, row in zip(gene_hits["category"], gene_hits["_row"]):
            tagged[cat].add(int(row))
    rows = []
    for code, cat in CATEGORY_CODES.items():
        has_code = {i for i, cs in enumerate(codes) if code in cs}
        if not has_code and not tagged.get(cat):
            continue
        pan = tagged.get(cat, set())
        rows += [(f"{cat}_vs_category_{code}_both", len(pan & has_code)),
                 (f"{cat}_vs_category_{code}_panel_only", len(pan - has_code)),
                 (f"{cat}_vs_category_{code}_category_only", len(has_code - pan))]
    return rows


def load_island_universe(island_calls, genes, gtab, universe):
    if island_calls:
        isl = dfi.with_uid(mio.read_tsv(island_calls), island_calls)
        keys.assert_unique(isl["island_uid"], "island_uid in island_calls")
        isl = isl[isl["accession"].isin(universe)]
        source = "island_calls"
    else:
        isl = genes.drop_duplicates("island_uid")[["accession", "island_id", "island_uid"]]
        source = "island_genes (no --island-calls)"
        exp = dict(zip(gtab["accession"], gtab["n_islands"]))
        got = isl.groupby("accession").size().to_dict()
        bad = sorted(a for a in universe if int(exp.get(a, 0)) != int(got.get(a, 0)))
        if bad:
            raise ValueError(f"without --island-calls the island universe comes from {source}, but its island counts "
                             f"disagree with the genome table for {len(bad)} genome(s), e.g. {bad[:5]}; pass --island-calls")
    missing_genes = sorted(set(isl["island_uid"]) - set(genes["island_uid"]))
    if missing_genes:
        status.warn(f"{len(missing_genes)} island(s) have no genes in --genes; they count as islands without panel hits")
    return isl[["accession", "island_id", "island_uid"]].reset_index(drop=True), source, len(missing_genes)


def annotation_qc(genes, gene_hits):
    hyp = genes["product"].str.strip().str.match(HYPOTHETICAL.pattern, case=False) | (genes["product"].str.strip() == "")
    has_pf = genes["pfam"].str.strip() != ""
    tagged = gene_hits.drop_duplicates("_row") if len(gene_hits) else gene_hits
    src = collections.Counter()
    for _r, ev in gene_hits.groupby("_row")["evidence"] if len(gene_hits) else []:
        kinds = {e.split(":", 1)[0] for e in ev}
        src["pfam_only" if kinds == {"pfam"} else ("product_only" if kinds <= {"term", "symbol"} else "pfam_and_product")] += 1
    rows = [("cds_genes", len(genes)), ("hypothetical_product", int(hyp.sum())),
            ("fraction_hypothetical", round(hyp.mean(), 4) if len(genes) else math.nan),
            ("with_pfam", int(has_pf.sum())), ("fraction_with_pfam", round(has_pf.mean(), 4) if len(genes) else math.nan),
            ("hypothetical_but_pfam", int((hyp & has_pf).sum())),
            ("informative_annotation", int((~hyp | has_pf).sum())),
            ("genes_tagged", len(tagged)), ("genes_tagged_pfam_only", src["pfam_only"]),
            ("genes_tagged_product_only", src["product_only"]), ("genes_tagged_pfam_and_product", src["pfam_and_product"])]
    return pd.DataFrame(rows, columns=["metric", "value"])


def heatmap(counts, factor, outdir):
    cats = sorted(set(counts.loc[counts["n_islands_with_category"] > 0, "category"]))
    if not cats:
        return
    groups = sorted(set(counts["group"]))
    M = np.zeros((len(cats), len(groups)))
    lab = [["" for _ in groups] for _ in cats]
    for r in counts.itertuples(index=False):
        if r.category in cats:
            i, j = cats.index(r.category), groups.index(r.group)
            M[i, j] = r.fraction_islands if np.isfinite(r.fraction_islands) else 0
            lab[i][j] = "%d/%d" % (r.n_islands_with_category, r.n_islands_in_group)
    ntot = counts.drop_duplicates("group").set_index("group")["n_islands_in_group"]
    fig, ax = plt.subplots(figsize=(1.3 * len(groups) + 3.0, 0.38 * len(cats) + 1.7))
    im = ax.imshow(M, aspect="auto", cmap="magma_r", vmin=0, vmax=max(M.max(), 1e-9))
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(["%s\n(%d islands)" % (g, ntot.get(g, 0)) for g in groups], fontsize=8)
    ax.set_yticks(range(len(cats)))
    ax.set_yticklabels(cats, fontsize=7)
    for i in range(len(cats)):
        for j in range(len(groups)):
            ax.text(j, i, lab[i][j], ha="center", va="center", fontsize=6,
                    color="white" if M[i, j] > M.max() * 0.6 else "black")
    fig.colorbar(im, ax=ax, label="fraction of all islands in the group")
    ax.set_title(f"Adaptive cargo by {factor}: islands carrying each category / all islands (descriptive)", fontsize=8)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"cmp_adaptive_cargo_by_{factor}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    note(f"  fig: cmp_adaptive_cargo_by_{factor}")


def run(args):
    matplotlib.rcParams.update({"svg.fonttype": "none", "font.size": 9, "axes.spines.top": False,
                                "axes.spines.right": False})
    os.makedirs(args.outdir, exist_ok=True)
    clean_outputs(args.outdir)
    domain = (args.domain or "").strip().upper()
    if not domain:
        status.warn("--domain not given; assuming A (archaea), the domain of the default panel")
        domain = "A"
    status.domain_name(domain)
    panel_path = args.panel or DEFAULT_PANEL
    panel = read_panel(panel_path, domain)
    if not panel.categories:
        raise status.NotApplicable(
            f"the adaptive-cargo panel {panel_path} defines no categories for domain {domain} "
            f"({status.domain_name(domain)}); it is curated for archaeal (methanogen) island cargo. Use "
            "annotate_cargo.sh (DefenseFinder, AMRFinderPlus --plus) for bacterial cargo or pass a --panel for this domain")
    val = validate_panel(panel, args.labelled_set if args.labelled_set is not None else
                         (DEFAULT_LABELLED if not args.panel else ""))
    gtab = mio.load_genome_table(args.genome_table)
    an = mio.analysed_genomes(gtab)
    universe = set(an["accession"])
    note(f"genome table: {len(gtab)} genomes, {len(an)} analysed, {len(gtab) - len(an)} excluded by status")
    genes = load_genes(args.genes, universe)
    islands, isl_source, n_isl_no_genes = load_island_universe(args.island_calls, genes, an, universe)
    gene_isl = set(genes["island_uid"]) - set(islands["island_uid"])
    if gene_isl:
        raise ValueError(f"{len(gene_isl)} island(s) in --genes are not in the island universe, e.g. {sorted(gene_isl)[:3]}")
    # ---- tag genes
    hits = []
    for i, r in enumerate(genes.itertuples(index=False)):
        for c, why in panel.explain(r.product, r.pfam).items():
            hits.append({"_row": i, "accession": r.accession, "island_id": r.island_id, "island_uid": r.island_uid,
                         "gene_id": r.gene_id, "category": c, "evidence": why, "product": r.product, "pfam": r.pfam})
    gh = pd.DataFrame(hits, columns=["_row", "accession", "island_id", "island_uid", "gene_id", "category", "evidence",
                                     "product", "pfam"])
    write_tsv(gh.drop(columns="_row"), args.outdir, "adaptive_cargo_genes")
    # ---- island-level categories (gene panel + curated evidence)
    cur = read_curated(args.curated_cargo, args.defense_islands_dir, islands["island_uid"])
    isl_cats = collections.defaultdict(dict)
    for r in gh.itertuples(index=False):
        isl_cats[r.island_uid].setdefault(r.category, r.evidence)
    for u, d in cur.items():
        for c, ev in d.items():
            if c in panel.categories:
                isl_cats[u].setdefault(c, ev)
    families = None
    if args.families:
        families, _nm = dfi.load_families(args.families, islands)
    rows = []
    for r in islands.itertuples(index=False):
        cs = isl_cats.get(r.island_uid, {})
        rows.append({"accession": r.accession, "island_id": r.island_id, "island_uid": r.island_uid,
                     "family_id": families.get(r.island_uid, "") if families else "",
                     "n_categories": len(cs), "categories": ";".join(sorted(cs)),
                     "evidence": ";".join(f"{c}={cs[c]}" for c in sorted(cs))})
    isl_tab = pd.DataFrame(rows)
    write_tsv(isl_tab, args.outdir, "adaptive_cargo_islands")
    qc = annotation_qc(genes, gh)
    qc = pd.concat([qc, pd.DataFrame([("island_genes_format", genes.attrs.get("format", "")),
                                      ("islands_in_universe", len(islands)), ("island_universe_source", isl_source),
                                      ("islands_without_genes", n_isl_no_genes),
                                      ("islands_with_any_category", int((isl_tab["n_categories"] > 0).sum())),
                                      ("islands_with_curated_evidence", len(cur)), ("panel", panel_path),
                                      ("domain", domain)], columns=["metric", "value"])], ignore_index=True)
    for c in panel.categories:
        qc.loc[len(qc)] = (f"islands_with_{c}", int(isl_tab["categories"].str.split(";").map(lambda x: c in x).sum()))
    for metric, n in category_agreement(genes, gh):
        qc.loc[len(qc)] = (metric, n)
    write_tsv(qc, args.outdir, "adaptive_cargo_annotation_qc")
    if not val.empty:
        write_tsv(val, args.outdir, "adaptive_cargo_panel_validation")
        low = val[(val["precision"] < 1) & val["precision"].notna()]
        if len(low):
            status.warn(f"panel precision < 1 on the labelled set for {list(low['category'])}")
    note(f"tagged genes: {gh['_row'].nunique() if len(gh) else 0}; islands with >= 1 category: "
         f"{int((isl_tab['n_categories'] > 0).sum())}/{len(islands)}")
    # ---- groups
    if not args.metadata:
        note("NOTE: no --metadata: group comparisons skipped")
        return 0
    meta_cols = set(mio.read_tsv(args.metadata).columns)
    explicit = args.group_cols is not None
    gcols = dfi.parse_group_cols(args.group_cols if explicit else "species,location", meta_cols, explicit)
    meta, _rep = mio.load_metadata(args.metadata, universe=sorted(universe), required=gcols,
                                   allow_missing=args.allow_missing_metadata,
                                   report_path=os.path.join(args.outdir, "metadata_join_report.tsv"))
    num = set(mio.numeric_columns(meta[gcols])) if gcols else set()
    if num:
        note(f"NOTE: numeric column(s) {sorted(num)} are not grouping factors (DC-08) and are ignored here")
    cat = [c for c in gcols if c not in num]
    if not cat:
        note("NOTE: no categorical grouping columns: group comparisons skipped")
        return 0
    gd = meta[["accession"] + cat].copy()
    for f in cat:
        gd[f] = gd[f].astype(str)
    gd = gd[(gd[cat] != "").all(axis=1)]
    isl_g = isl_tab.merge(gd, on="accession", how="inner")
    carriers = {c: set(isl_g.loc[isl_g["categories"].str.split(";").map(lambda x: c in x), "accession"])
                for c in panel.categories}
    present = [c for c in panel.categories if carriers[c]]
    use = [f for f in cat if not any(f != o and dfi.nested_in(gd, f, o) for o in cat)]
    for f in cat:
        small = sorted(v for v, n in gd[f].value_counts().items() if n < dfi.MIN_GROUP_GENOMES)
        if small:
            note(f"NOTE: {f} level(s) {small} have fewer than {dfi.MIN_GROUP_GENOMES} genomes: reported, not tested")
        counts = []
        for lvl, lg in gd.groupby(f):
            li = isl_g[isl_g[f] == lvl]
            for c in panel.categories:
                has = li["categories"].str.split(";").map(lambda x: c in x)
                k, n = int(has.sum()), len(li)
                kg = int(lg["accession"].isin(carriers[c]).sum())
                r = {"factor": f, "category": c, "group": lvl, "n_islands_with_category": k, "n_islands_in_group": n,
                     "fraction_islands": (k / n) if n else math.nan,
                     "n_genomes_with_category": kg, "n_genomes_in_group": len(lg),
                     "fraction_genomes": kg / len(lg) if len(lg) else math.nan}
                if families:
                    r["n_families_with_category"] = len({families[u] for u in li.loc[has, "island_uid"]})
                counts.append(r)
        ct = pd.DataFrame(counts)
        write_tsv(ct, args.outdir, f"adaptive_cargo_counts_{f}")
        strata_cols = [o for o in use if o != f and not dfi.nested_in(gd, f, o)]
        sub = gd[~gd[f].isin(small)]
        rows_e = []
        for c in present:
            u = sub[["accession", f] + strata_cols].copy()
            u["carrier"] = u["accession"].isin(carriers[c]).astype(int)
            r = dfi.carriage_test(u, f, strata_cols, "carrier", args.permutations, args.seed, args.min_carriers)
            r = {"factor": f, "category": c, **r}
            if families:
                r["n_island_families_carrying"] = len({families[x] for x in isl_g.loc[
                    isl_g["categories"].str.split(";").map(lambda y: c in y), "island_uid"]})
            if small:
                r["note"] = (r["note"] + "; " if r["note"] else "") + f"levels with < {dfi.MIN_GROUP_GENOMES} genomes not tested: {small}"
            rows_e.append(r)
        et = pd.DataFrame(rows_e)
        if len(et):
            et["q_BH"] = stats.bh(et["p"].values)
        write_tsv(et, args.outdir, f"adaptive_cargo_enrichment_{f}")
        heatmap(ct, f, args.outdir)
    note(f"done -> {args.outdir}")
    return 0


def selftest():
    p = read_panel(DEFAULT_PANEL, "A")
    errs = match.check_controls(p.text, must_match={
        "restriction_modification": ["Type-1 restriction enzyme MjaXIP specificity protein"],
        "arsenic_resistance": ["arsenate reductase ArsC"], "nitrogen_fixation": ["nitrogenase iron protein NifH"],
        "anti_crispr": ["anti-CRISPR protein AcrIIA"], "hydrogenase": ["[NiFe] hydrogenase large subunit"]},
        must_not_match={"hydrogenase": ["UDP-glucose 6-dehydrogenase AglM"],
                        "heavy_metal_resistance": ["RNA polymerase-associated protein RapA", "DNA topoisomerase VI"],
                        "nitrogen_fixation": ["[NiFe] hydrogenase large subunit"],
                        "anti_crispr": ["acriflavin resistance protein"],
                        "sulfur_metabolism": ["iron-sulfur cluster assembly protein"]})
    assert not errs, errs
    assert "restriction_modification" in p.explain("hypothetical protein", "Methylase_S")
    v = validate_panel(p, DEFAULT_LABELLED)
    assert (v["precision"].dropna() == 1).all(), v
    print("SELFTEST PASS (anchored panel, labelled-set precision 1.0 for", len(v), "categories)")
    return 0


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", help="island_genes.tsv from collect_islands.py")
    ap.add_argument("--island-calls", default="", help="island_calls.tsv: the island universe (denominators)")
    ap.add_argument("--genome-table", help="island_summary_per_genome.tsv (analysed genomes; required)")
    ap.add_argument("--metadata", default="")
    ap.add_argument("--group-cols", default=None, help="grouping factors (default species,location)")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--families", default="", help="island_families.tsv: report distinct families per category")
    ap.add_argument("--curated-cargo", default="", help="curated_cargo.tsv from annotate_cargo.sh")
    ap.add_argument("--defense-islands-dir", default="", help="defense_islands.py output dir (island-borne systems)")
    ap.add_argument("--domain", default="", help="A|B|M|G (the default panel is archaeal; others exit 3)")
    ap.add_argument("--panel", default="", help="panel TSV (default hmms/adaptive_cargo_panel.tsv)")
    ap.add_argument("--labelled-set", default=None, help="labelled examples for the precision report")
    ap.add_argument("--min-carriers", type=int, default=3)
    ap.add_argument("--permutations", type=int, default=9999)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default="results/compare/adaptive_cargo")
    ap.add_argument("--selftest", action="store_true")
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.genes or not args.genome_table:
        ap.error("--genes and --genome-table are required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    status.run_main(main)
