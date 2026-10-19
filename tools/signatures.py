#!/usr/bin/env python3
"""Bug-signature detectors for the audit's must-fix findings (gates N4 offline_regression, I3 check_signatures).

A detector reads one *material* (a pipeline output directory, or a probe directory produced by running one code
version on fixed inputs) and returns DETECTED (the audit's symptom is present, with the measured numbers),
ABSENT (the property the fix guarantees holds) or NOT_MEASURABLE (the inputs it needs are missing or in a format
it does not know; callers treat this as a failure, never as absence).  The same detector code is applied to the
baseline material (June outputs, or baseline-code probes) and to the fixed material; a gate passes only when it
DETECTS on the baseline and finds the signature ABSENT on the fixed material.

    python tools/signatures.py --material <dir> [--metadata FILE] [--ids L01,CS-00,...]   # development view
"""
import argparse
import contextlib
import importlib.util
import io
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASELINE = "ff6896083f8d3c8c87743e119aa4513664061481"
DETECTED, ABSENT, NOT_MEASURABLE = "DETECTED", "ABSENT", "NOT_MEASURABLE"
GENOME_STATUSES = {"ok", "no_islands", "failed", "not_run"}
LEGACY_ANALYSED = {"completed", "MISSING_islesFinal"}  # June: all 13 MISSING genomes finished rc=0 (audit L01)
ANTI_RE = re.compile(r"^(anti[_-]|acr)", re.I)


class Sig:
    def __init__(self, state, detail, **numbers):
        self.state, self.detail, self.numbers = state, detail, numbers

    def __repr__(self):
        return f"{self.state}: {self.detail}"


def detected(detail, **n):
    return Sig(DETECTED, detail, **n)


def absent(detail, **n):
    return Sig(ABSENT, detail, **n)


def unmeasurable(detail, **n):
    return Sig(NOT_MEASURABLE, detail, **n)


class Material:
    """An output directory plus the metadata file the run used."""

    def __init__(self, root, label="", metadata=None):
        self.root, self.label = root, label or os.path.basename(root.rstrip("/"))
        self.metadata = metadata
        self._cache = {}

    def p(self, rel):
        return os.path.join(self.root, rel)

    def has(self, rel):
        return os.path.exists(self.p(rel))

    def tsv(self, rel):
        if rel not in self._cache:
            self._cache[rel] = read_tsv(self.p(rel))
        return self._cache[rel].copy()

    def text(self, rel):
        with open(self.p(rel), errors="replace") as fh:
            return fh.read()


def read_tsv(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df.columns = [str(c).strip().replace("\r", "") for c in df.columns]
    for c in df.columns:
        df[c] = df[c].astype(str).str.replace("\r", "", regex=False)
    return df


def num(s):
    return pd.to_numeric(s, errors="coerce")


def git_show(path, commit=BASELINE):
    return subprocess.run(["git", "show", f"{commit}:{path}"], cwd=REPO, capture_output=True, check=True).stdout


def baseline_module(name, extra=(), commit=BASELINE):
    """Import bin/<name>.py as it was at <commit> (plus sibling modules in extra) from a temporary directory."""
    tmp = tempfile.mkdtemp(prefix=f"base_{name}_")
    for n in (name, *extra):
        with open(os.path.join(tmp, f"{n}.py"), "wb") as fh:
            fh.write(git_show(f"bin/{n}.py", commit))
    sys.path.insert(0, tmp)
    try:
        spec = importlib.util.spec_from_file_location(f"baseline_{name}", os.path.join(tmp, f"{name}.py"))
        mod = importlib.util.module_from_spec(spec)
        with contextlib.redirect_stdout(io.StringIO()):
            spec.loader.exec_module(mod)
    finally:
        sys.path.remove(tmp)
    return mod, tmp


# ----------------------------------------------------------------------------------------------- shared views
def metadata(m):
    if not m.metadata or not os.path.exists(m.metadata):
        return None
    md = read_tsv(m.metadata)
    if "accession" not in md.columns:
        md = md.rename(columns={md.columns[0]: "accession"})
    md["accession"] = md["accession"].str.strip()
    return md


def genome_table(m):
    rel = "results/island_summary_per_genome.tsv"
    return m.tsv(rel) if m.has(rel) else None


def analysed_genomes(m):
    """Genomes whose island calling completed (contract 2.2); legacy statuses mapped per the audit's L01 check."""
    gt = genome_table(m)
    if gt is None:
        return None
    st = gt["status"]
    ok = st.isin({"ok", "no_islands"}) | (st.isin(LEGACY_ANALYSED) & ~st.isin(GENOME_STATUSES))
    return set(gt.loc[ok, "genome"])


def analysed_with_groups(m, cols=("species", "location")):
    md, an = metadata(m), analysed_genomes(m)
    if md is None or an is None:
        return None
    md = md[md["accession"].isin(an)]
    for c in cols:
        md = md[md[c].str.strip() != ""]
    return md


def safe_island_id(tiger_id):
    """The pipeline's island_id rule (collect_islands.safe_island_id): '|' and whitespace runs -> '_', '__' -> '_'."""
    s = str(tiger_id or "").strip().replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    return re.sub(r"_{2,}", "_", s)


def island_key_frame(df):
    """Unique island key: island_uid when present, else accession__safe_island_id(island_id) (contract section 1;
    legacy June ids contain '|', which the fixed pipeline writes as '_')."""
    if "island_uid" in df.columns:
        return df["island_uid"]
    acc = df["accession"] if "accession" in df.columns else df["genome"]
    return acc + "__" + df["island_id"].map(safe_island_id)


def island_calls(m):
    rel = "results/island_calls.tsv"
    return m.tsv(rel) if m.has(rel) else None


# ------------------------------------------------------------------------------------------------ detectors
def d_L01(m):
    """Zero-island genomes recorded as unfinished: genome-table statuses outside the contract vocabulary, or a
    completed zero-island genome (done marker outcome no_islands) not reported as no_islands."""
    gt = genome_table(m)
    if gt is None or "status" not in gt.columns:
        return unmeasurable("no genome table")
    bad = gt[~gt["status"].isin(GENOME_STATUSES)]
    if len(bad):
        return detected(f"{len(bad)} genome(s) with non-contract status {dict(Counter(bad['status']))}",
                        n_bad=len(bad))
    incons, missing, reject_only = [], [], []
    n_isl = gt["n_islands"] if "n_islands" in gt.columns else [None] * len(gt)
    n_rej = gt["n_rejected"] if "n_rejected" in gt.columns else [None] * len(gt)
    for g, st, ni, nr in zip(gt["genome"], gt["status"], n_isl, n_rej):
        mk = m.p(f"per_genome/{g}/status.tsv")
        if os.path.exists(mk):
            kv = dict(ln.rstrip("\n").split("\t", 1) for ln in open(mk) if "\t" in ln)
            if kv.get("outcome") == st:
                continue
            # documented in docs/output_guide.md: the done marker's outcome counts islesFinal.gff rows, rejected calls
            # included; the genome table's status counts QC-passing islands. A marker 'ok' whose every row is a
            # reject is the table's 'no_islands' with n_islands 0 and n_rejected = the marker's n_islands.
            if (kv.get("outcome") == "ok" and st == "no_islands" and str(ni) == "0"
                    and str(nr) == str(kv.get("n_islands")) and str(nr) not in ("", "0", "None", "NA")):
                reject_only.append(g)
            else:
                incons.append(g)
        else:
            missing.append(g)
    if missing:  # contract: one done marker per genome; without it 'no_islands' cannot be told from a lost genome
        return unmeasurable(f"done markers missing for {len(missing)} of {len(gt)} genomes (per_genome/<g>/status.tsv)")
    if incons:
        return detected(f"{len(incons)} genome(s) whose status differs from the done marker", n_bad=len(incons))
    ro = (f" ({len(reject_only)} reject-only genome(s): marker ok, table no_islands, every islesFinal row rejected)"
          if reject_only else "")
    return absent(f"statuses {dict(Counter(gt['status']))}; consistent with done markers{ro}",
                  n_no_islands=int((gt["status"] == "no_islands").sum()), n_reject_only=len(reject_only))


def _load_n_legacy(m):
    lt = m.tsv("compare/stats/load_tests.tsv")
    kw = lt[(lt["test"] == "Kruskal-Wallis") & (lt["factor"] == "species") & (lt["metric"] == "n_islands")]
    return int(sum(int(x) for x in kw.iloc[0]["n"].split(";")))


def d_L02(m):
    """Load statistics exclude zero-island genomes: the load test's n is below the analysed genomes with
    metadata (species and location known)."""
    ref = analysed_with_groups(m)
    if ref is None:
        return unmeasurable("genome table or metadata missing")
    want = len(ref)
    rel = "compare/stats/load_tests.tsv"
    if not m.has(rel):
        return unmeasurable("no load-test table")
    lt = m.tsv(rel)
    if "metric" in lt.columns:                                   # legacy (June) format
        n = _load_n_legacy(m)
    elif "n_genomes" in lt.columns:                              # fixed format: one LR test per factor
        n = int(num(lt["n_genomes"]).min())
    else:
        return unmeasurable("load-test table in an unknown format")
    if n < want:
        return detected(f"load tests use n={n} of {want} analysed genomes with metadata", n_test=n, n_expected=want)
    zero = int(num(lt["n_zero_island_genomes"]).min()) if "n_zero_island_genomes" in lt.columns else None
    return absent(f"load tests use n={n} = {want} analysed genomes with metadata"
                  + (f" ({zero} without islands)" if zero is not None else ""), n_test=n, n_expected=want)


def d_L03(m):
    """Rank tests on islands per Mb presented as the island-load test instead of a count model with a log
    genome-size offset."""
    rel = "compare/stats/load_tests.tsv"
    if not m.has(rel):
        return unmeasurable("no load-test table")
    lt = m.tsv(rel)
    if "metric" in lt.columns:
        r = lt[(lt["metric"] == "islands_per_Mb") & lt["test"].str.contains("Kruskal|MWU", regex=True)]
        if len(r):
            return detected(f"{len(r)} rank test(s) on islands_per_Mb reported as load tests "
                            f"(species KW p={r.iloc[0]['p']})", n_rank=len(r))
    if {"test", "offset"} <= set(lt.columns):
        rank = lt["test"].str.contains("Kruskal|Mann|MWU|Wilcoxon", case=False, regex=True)
        glm = lt["test"].str.contains("GLM", case=False) & lt["offset"].str.contains(r"log\(", regex=True)
        if rank.any():
            return detected(f"{int(rank.sum())} rank test row(s) in the load-test table")
        if glm.all():
            fam = sorted(set(lt.get("family", pd.Series(["?"]))))
            sp = lt[lt["factor"] == "species"]["rate_ratios_95CI"].tolist() if "rate_ratios_95CI" in lt.columns else []
            return absent(f"count GLM with offset {lt['offset'].iloc[0]} ({'/'.join(fam)}); species {sp[:1]}")
        return detected("load tests without a log genome-size offset")
    return unmeasurable("load-test table in an unknown format")


def d_CS00(m):
    """Islands keyed by the non-unique TIGER island_id: families table not keyed by a unique island key,
    islands missing from it, or island-carrying genomes all-zero in the family matrix."""
    calls = island_calls(m)
    if calls is None or not m.has("results/families/island_families.tsv"):
        return unmeasurable("island_calls or island_families missing")
    fam = m.tsv("results/families/island_families.tsv")
    msgs = []
    if "island_uid" not in fam.columns:
        nu = fam["island_id"].nunique()
        if nu < len(fam):
            msgs.append(f"families keyed by island_id: {nu} unique ids for {len(fam)} islands")
    else:
        if fam["island_uid"].duplicated().any():
            msgs.append("duplicated island_uid in families table")
        want = set(island_key_frame(calls))
        miss = want - set(fam["island_uid"])
        if miss:
            msgs.append(f"{len(miss)} called islands missing from the families table")
    pa_rel = "results/families/family_presence_absence.tsv"
    if m.has(pa_rel):
        pa = m.tsv(pa_rel).set_index("family_id")
        carriers = set(calls["genome"])
        zero = [g for g in pa.columns if g in carriers and (num(pa[g]).fillna(0) == 0).all()]
        if zero:
            msgs.append(f"{len(zero)} of {len([g for g in pa.columns if g in carriers])} island-carrying genome "
                        f"columns all-zero in the family matrix")
    if msgs:
        return detected("; ".join(msgs))
    return absent(f"{len(fam)} islands keyed uniquely; no carrier column all-zero")


def _true_carriage(m):
    """(family, genome) pairs implied by the called islands. Fixed material: families keyed by island_uid.
    Legacy material: the audit's provisional mapping (each island takes the family of its TIGER island_id)."""
    calls = island_calls(m)
    fam = m.tsv("results/families/island_families.tsv")
    if "island_uid" in fam.columns:
        f = dict(zip(fam["island_uid"], fam["family_id"]))
        keys = island_key_frame(calls)
    else:
        f = dict(zip(fam["island_id"], fam["family_id"]))
        keys = calls["island_id"]
    return {(f[k], g) for k, g in zip(keys, calls["genome"]) if f.get(k)}


def d_CS11(m):
    """'occupied_by_other' (or absent) assigned to genomes that carry an island of the family."""
    rel = "results/family_occupancy/family_genome_occupancy_long.tsv"
    if island_calls(m) is None or not m.has(rel) or not m.has("results/families/island_families.tsv"):
        return unmeasurable("island_calls, families or occupancy table missing")
    occ = m.tsv(rel)
    st = {(f, a): s for f, a, s in zip(occ["family_id"], occ["accession"], occ["state"])}
    pairs = _true_carriage(m)
    wrong = Counter(st.get(p, "missing") for p in pairs if not str(st.get(p, "missing")).startswith("present"))
    if wrong:
        return detected(f"{sum(wrong.values())} of {len(pairs)} true carriage pairs not 'present': {dict(wrong)}",
                        n_wrong=sum(wrong.values()), n_pairs=len(pairs))
    return absent(f"all {len(pairs)} carriage pairs 'present'", n_pairs=len(pairs))


def d_CS14(m):
    """CRISPR hits whose target island belongs to a family but carry no family_id; 'acc|island' keys used as
    family ids in the summary."""
    hrel, srel = "compare/crispr/crispr_spacer_island_hits.tsv", "compare/crispr/crispr_targeting_summary.tsv"
    if not m.has(hrel) or not m.has("results/families/island_families.tsv"):
        return unmeasurable("CRISPR hits or families table missing")
    h = m.tsv(hrel)
    fam = m.tsv("results/families/island_families.tsv")
    if "island_uid" in fam.columns:
        fk = set(fam.loc[fam["family_id"] != "", "island_uid"])
        hk = h["target_island_uid"] if "target_island_uid" in h.columns else h["target_accession"] + "__" + h["target_island"]
    else:
        fk = set(fam.loc[fam["family_id"] != "", "island_id"])
        hk = h["target_island"]
    lost = int(((h["family_id"] == "") & hk.isin(fk)).sum())
    pipe = 0
    if m.has(srel):
        s = m.tsv(srel)
        pipe = int(s["family_id"].str.contains("|", regex=False).sum())
    if lost or pipe:
        return detected(f"{lost} of {len(h)} hits lose their family; {pipe} summary rows keyed 'acc|island'",
                        n_lost=lost, n_hits=len(h), n_pipe=pipe)
    return absent(f"all {len(h)} hits to family members carry their family; no 'acc|island' summary keys")


def d_CS03(m):
    """PERMANOVA of species and location one at a time (marginal, no conditional test, no strata, no PERMDISP)."""
    rel = "compare/stats/family_permanova.tsv"
    if not m.has(rel):
        return unmeasurable("no PERMANOVA table")
    t = m.tsv(rel)
    cols = set(t.columns)
    if {"term", "conditioned_on"} <= cols or "model" in cols:
        has_cond = ("conditioned_on" in cols and (t["conditioned_on"] != "").any()) or \
                   ("model" in cols and t["model"].str.contains(r"\+", regex=True).any())
        has_disp = m.has("compare/stats/family_permdisp.tsv") or t.get("test", pd.Series(dtype=str)).str.contains("PERMDISP").any()
        if has_cond and has_disp:
            return absent("joint/conditional PERMANOVA terms and PERMDISP reported")
        return detected(f"conditional terms {has_cond}, PERMDISP {has_disp}")
    factors = list(t.get("factor", []))
    return detected(f"one marginal PERMANOVA per factor ({', '.join(factors)}); no conditional test, strata or PERMDISP",
                    n_rows=len(t))


def d_CS23(m):
    """Within- vs between-group turnover tested with Mann-Whitney over non-independent genome pairs."""
    rel, trel = "compare/betadiv/betadiversity_by_group.tsv", "compare/betadiv/betadiversity_tests.tsv"
    if not m.has(rel) and not m.has(trel):
        return unmeasurable("no betadiversity tables")
    cols = list(m.tsv(rel).columns) if m.has(rel) else []
    mw = [c for c in cols if re.search(r"MWU|mann", c, re.I)]
    if m.has(trel):
        tt = m.tsv(trel)
        mw += [c for c in tt.columns if re.search(r"MWU|mann", c, re.I)]
    if mw:
        return detected(f"pairwise Mann-Whitney column(s) {mw}")
    if m.has(trel):
        unit = " ".join(tt.get("unit", pd.Series(dtype=str)).tolist() + tt.get("test", pd.Series(dtype=str)).tolist())
        if re.search(r"permut", unit, re.I):
            return absent(f"genome-label permutation test ({tt['unit'].iloc[0] if 'unit' in tt.columns else unit[:60]}); "
                          f"strata {sorted(set(tt.get('strata', pd.Series(['?']))))}")
    return unmeasurable("betadiversity test method not identifiable")


def d_CS24(m):
    """Genomes without families enter the Baselga partition (pairs count = all genome pairs including empty)."""
    rel, pa_rel = "compare/betadiv/betadiversity_by_group.tsv", "results/families/family_presence_absence.tsv"
    if not m.has(rel) or not m.has(pa_rel):
        return unmeasurable("betadiversity table or family matrix missing")
    t = m.tsv(rel)
    pa = m.tsv(pa_rel).set_index("family_id")
    cols = list(pa.columns)
    nonempty = [c for c in cols if (num(pa[c]).fillna(0) > 0).any()]
    ne_pairs = math.comb(len(nonempty), 2)
    if "comparison" in t.columns:                                 # legacy format
        sp = t[t["comparison"].str.contains("species")]
        n_pairs = int(num(sp["n_pairs"]).sum())
    elif {"factor", "n_pairs_within", "n_pairs_between", "n_genomes"} <= set(t.columns):
        sp = t[t["factor"] == "species"].iloc[0]
        n_pairs = int(num(pd.Series([sp["n_pairs_within"]])).iloc[0] + num(pd.Series([sp["n_pairs_between"]])).iloc[0])
        n_gen = int(float(sp["n_genomes"]))
        if n_pairs != math.comb(n_gen, 2):
            return detected(f"{n_pairs} species pairs for {n_gen} genomes (expected {math.comb(n_gen, 2)})")
    else:
        return unmeasurable("betadiversity table in an unknown format")
    if len(nonempty) < len(cols) and n_pairs > ne_pairs:
        return detected(f"{n_pairs} species pairs = all {len(cols)} genomes paired, {len(cols) - len(nonempty)} of "
                        f"them without families (non-empty pairs would be {ne_pairs})",
                        n_pairs=n_pairs, n_empty=len(cols) - len(nonempty))
    if n_pairs <= ne_pairs:
        excl = t["n_excluded_no_family"].iloc[0] if "n_excluded_no_family" in t.columns else "?"
        return absent(f"{n_pairs} species pairs <= {ne_pairs} pairs of the {len(nonempty)} genomes with families "
                      f"({excl} genomes without families excluded)")
    return unmeasurable("pair count not interpretable")


# ---------------------------------------------------------------------------------------------- MGE classifier
CLS = "results/island_mge_analysis/island_mge_classification.tsv"
GENOMAD = "results/mge/genomad"
REP_ACC = {"PF01446", "PF01719", "PF01051", "PF02486", "PF06970"}           # Rep_1, Rep_2, Rep_3, Rep_trans, RepA_N
REP_WORD = re.compile(r"\b(?:repa|rep protein|replication initiat\w*|replicase|plasmid replication|rep_[123]|rep_trans)\b", re.I)
PAR_WORD = re.compile(r"\b(?:para|parm|stba|plasmid partition\w*|plasmid segregation)\b", re.I)
NEG_CTRL = re.compile(r"rad3|dna repair|repair helicase|spo0j|parb-like nuclease|chromosome (?:partition|segregation)|\bsmc\b|\brpa\b", re.I)
BASE_REP = ("replication initiation", "rep protein", "repa", "replication protein", "replicase", "rep_1", "rep_2",
            "rep_3", "plasmid replication", "replication-associated", "dnaa-like")
BASE_PAR = ("partition", "para", "parb", "parm", "stba", "soj", "chromosome partition", "plasmid segregation")


def truthy(x):
    return str(x).strip().lower() in ("1", "true", "yes", "y")


def genomad_genes(m):
    """geNomad gene table with an island key column ('key' = island_uid or accession__island_id)."""
    gp = None
    for base, _, files in os.walk(m.p(GENOMAD)):
        for f in files:
            if f.endswith("_genes.tsv") and base.endswith("_annotate"):
                gp = os.path.join(base, f)
    if gp is None:
        return None
    g = read_tsv(gp)
    g["seq"] = g["gene"].str.rsplit("_", n=1).str[0]
    smap = m.p("results/mge/island_seq_map.tsv")
    if os.path.exists(smap):
        sm = read_tsv(smap)
        key = island_key_frame(sm)
        g["key"] = g["seq"].map(dict(zip(sm["new_id"], key)))
    else:
        g["key"] = g["seq"]
    return g


def genomad_summary(m, kind):
    for base, _, files in os.walk(m.p(GENOMAD)):
        for f in files:
            if f.endswith(f"_{kind}_summary.tsv") and base.endswith("_summary"):
                s = read_tsv(os.path.join(base, f))
                smap = m.p("results/mge/island_seq_map.tsv")
                if os.path.exists(smap):
                    sm = read_tsv(smap)
                    key = island_key_frame(sm)
                    s["key"] = s["seq_name"].map(dict(zip(sm["new_id"], key)))
                else:
                    s["key"] = s["seq_name"]
                return s
    return None


def d_MC00(m):
    """REP/PAR module calls whose only supporting genes are negative controls (Rad3 'repair' matching 'repa',
    ParB-like nuclease / chromosome partition), i.e. no verified Rep/Par accession or word-boundary match."""
    if not m.has(CLS):
        return unmeasurable("no classification table")
    c = m.tsv(CLS)
    if not {"rep_gene", "par_gene"} <= set(c.columns):
        return unmeasurable("classification table has no rep_gene/par_gene columns")
    g = genomad_genes(m)
    if g is None:
        return unmeasurable("no geNomad gene table")
    c["key"] = island_key_frame(c)
    bad, n_flag = [], 0
    for _, r in c.iterrows():
        for col, word, base in (("rep_gene", REP_WORD, BASE_REP), ("par_gene", PAR_WORD, BASE_PAR)):
            if not truthy(r[col]):
                continue
            n_flag += 1
            gi = g[g["key"] == r["key"]]
            desc = gi["annotation_description"].str.lower()
            accs = gi["annotation_accessions"].str.upper()
            pos = accs.apply(lambda a: any(x in a for x in REP_ACC)).any() if col == "rep_gene" else False
            pos = pos or desc.str.contains(word).any()
            hits = desc[desc.apply(lambda d: any(k in d for k in base))]
            if not pos and len(hits) and hits.str.contains(NEG_CTRL).all():
                bad.append((r["key"], col, r.get("mge_class", ""), hits.iloc[0][:60]))
    if bad:
        return detected(f"{len(bad)} REP/PAR calls supported only by negative controls, e.g. {bad[0]}; classes "
                        f"{dict(Counter(b[2] for b in bad))}", n_bad=len(bad))
    return absent(f"{n_flag} REP/PAR calls, none supported only by negative controls", n_flag=n_flag)


def d_MC06(m):
    """'plasmid' calls resting only on geNomad's score: class plasmid with no plasmid hallmark and no plasmid
    module evidence (the fix labels them 'plasmid-like (score only)' or requires hallmark/enrichment support)."""
    if not m.has(CLS):
        return unmeasurable("no classification table")
    c = m.tsv(CLS)
    s = genomad_summary(m, "plasmid")
    if s is None:
        return unmeasurable("no geNomad plasmid summary")
    c["key"] = island_key_frame(c)
    nh = dict(zip(s["key"], num(s["n_hallmarks"])))
    mods = [x for x in ("plasmid_module", "rep_gene", "par_gene", "relaxase", "conjugation", "t4ss") if x in c.columns]
    pl = c[c["mge_class"] == "plasmid"]
    score_only = pl[[nh.get(k, 0) == 0 and not any(truthy(r[x]) for x in mods) for k, (_, r) in zip(pl["key"], pl.iterrows())]]
    if len(score_only):
        return detected(f"{len(score_only)} of {len(pl)} 'plasmid' calls have 0 geNomad plasmid hallmarks and no "
                        f"plasmid module (rules {dict(Counter(score_only.get('decision_rule', [])))})",
                        n_score_only=len(score_only), n_plasmid=len(pl))
    return absent(f"{len(pl)} 'plasmid' calls, all with hallmark or module support; "
                  f"score-only labels: {int(c['mge_class'].str.contains('score.only', regex=True).sum())}")


def d_MC08(m):
    """Outputs describe geNomad scores as 'calibrated' although geNomad ran uncalibrated (fdr NA)."""
    s1, s2 = genomad_summary(m, "plasmid"), genomad_summary(m, "virus")
    if s1 is None and s2 is None:
        return unmeasurable("no geNomad summaries")
    fdr = pd.concat([x["fdr"] for x in (s1, s2) if x is not None])
    if num(fdr).notna().any():
        return absent("geNomad FDR present (calibration ran)")
    if not m.has(CLS):
        return unmeasurable(f"classifier outputs missing ({CLS}): its text cannot be read")
    hits = []
    pat = re.compile(r"(?<!un)(?<!not )calibrated", re.I)
    d = m.p("results/island_mge_analysis")
    for f in sorted(os.listdir(d)):
        if f.endswith((".md", ".tsv", ".txt")):
            for i, ln in enumerate(open(os.path.join(d, f), errors="replace")):
                if pat.search(ln):
                    hits.append(f"{f}:{i + 1}")
    for name, fig in (figprobe(m, "classify") or {}).items():  # figure text, when recorded
        for ax in fig.get("axes", []):
            for t in [fig.get("suptitle", ""), ax.get("title", ""), ax.get("xlabel", ""), ax.get("ylabel", "")] + \
                    ax.get("legend", []):
                if pat.search(t or ""):
                    hits.append(f"{name} (figure text)")
    if hits:
        return detected(f"'calibrated' in {len(hits)} line(s) ({', '.join(hits[:3])}) with fdr NA in all "
                        f"{len(fdr)} geNomad rows", n_lines=len(hits))
    return absent(f"no 'calibrated' claim; fdr NA in all {len(fdr)} rows")


# --------------------------------------------------------------------------------------------- defense, cargo
DEF = "results/defense_islands"


def defense_inputs(m):
    """sysdf (all systems), sysdf_m (systems in island-carrying genomes), intersections, island genomes."""
    if not m.has(f"{DEF}/defense_systems_annotated.tsv") or island_calls(m) is None:
        return None
    sysdf = m.tsv(f"{DEF}/defense_systems_annotated.tsv")
    isl = set(island_calls(m)["accession"])
    inter = m.tsv(f"{DEF}/defense_island_intersections.tsv") if m.has(f"{DEF}/defense_island_intersections.tsv") else None
    return sysdf, sysdf[sysdf["genome"].isin(isl)].copy(), inter, isl


def _capture_figs(mod):
    figs = {}
    mod.save = lambda fig, outdir, name: figs.__setitem__(name, fig)
    return figs


def _numeric_sys(df):
    df = df.copy()
    for c in ("span_start", "span_end", "n_genes_mapped", "n_genes_total"):
        if c in df.columns:
            df[c] = num(df[c])
    return df


def baseline_defense_rerender(m):
    """Re-run the baseline defense_islands.py figure/table functions on the material's tables (June) and check
    that they regenerate the material's own tables; returns (figures, regenerated tables, fidelity notes).
    Cached per material; figures are closed after the detectors have read them."""
    if "def_rerender" not in m._cache:
        m._cache["def_rerender"] = _baseline_defense_rerender(m)
    return m._cache["def_rerender"]


def _baseline_defense_rerender(m):
    di = defense_inputs(m)
    if di is None:
        return None
    sysdf, sysdf_m, inter, isl = di
    mod, _ = baseline_module("defense_islands", extra=("plot_extras",))
    figs = _capture_figs(mod)
    out = tempfile.mkdtemp(prefix="def_rerender_")
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        mod._composition(_numeric_sys(sysdf_m), out)
        systems = [dict(genome=g, country=c, location=l) for g, c, l in zip(sysdf["genome"], sysdf["country"], sysdf["location"])]
        groups = mod._build_groups(systems, m.metadata, isl)
        mod._by_group(inter.copy(), _numeric_sys(sysdf_m), groups, out)
    regen = {f[:-4]: read_tsv(os.path.join(out, f)) for f in os.listdir(out) if f.endswith(".tsv")}
    import matplotlib.pyplot as plt
    keep = {k: v for k, v in figs.items() if k in ("fig_def_07_subtype_enrichment", "fig_def_08_load_by_species")}
    for k, v in figs.items():
        if k not in keep:
            plt.close(v)
    figs = keep
    notes = []
    for name in ("defense_subtype_enrichment", "defense_by_group_species", "defense_by_group_location"):
        if name in regen and m.has(f"{DEF}/{name}.tsv"):
            a, b = regen[name], m.tsv(f"{DEF}/{name}.tsv")
            same = list(a.columns) == list(b.columns) and len(a) == len(b) and all(
                np.allclose(num(a[c]).fillna(-1), num(b[c]).fillna(-1), rtol=1e-9) if num(b[c]).notna().any()
                else (a[c] == b[c]).all() for c in b.columns)
            notes.append(f"{name}: {'identical' if same else 'DIFFERS'}")
            if not same:
                raise RuntimeError(f"baseline re-render does not reproduce {name}.tsv; reconstruction invalid")
    return figs, regen, notes


def d_DC02(m):
    """Anti-defense (Anti_CRISPR) systems analysed as defense systems in the statistics tables."""
    rels = [f"{DEF}/defense_subtype_enrichment.tsv"] + [f"{DEF}/{f}" for f in sorted(os.listdir(m.p(DEF)))
                                                         if f.startswith("defense_by_group_")] if m.has(DEF) else []
    rels = [r for r in rels if m.has(r)]
    if not rels:
        return unmeasurable("no defense statistics tables")
    anti_sub, reported = set(), None
    if m.has(f"{DEF}/defense_systems_annotated.tsv"):
        s = m.tsv(f"{DEF}/defense_systems_annotated.tsv")
        is_anti = s["type"].str.match(ANTI_RE) if "activity" not in s.columns else s["activity"].str.lower().str.startswith("anti")
        anti_sub = set(s.loc[is_anti, "subtype"])
    if m.has(f"{DEF}/antidefense_systems_annotated.tsv"):  # fixed format: anti-defense reported in its own table
        reported = m.tsv(f"{DEF}/antidefense_systems_annotated.tsv")
        anti_sub |= set(reported["subtype"])
    found = Counter()
    for r in rels:
        t = m.tsv(r)
        if "subtype" in t.columns:
            for st in t["subtype"]:
                if st in anti_sub or ANTI_RE.match(st):
                    found[os.path.basename(r)] += 1
    if found:
        return detected(f"anti-defense subtypes {sorted(anti_sub)[:3]} in statistics tables {dict(found)}",
                        n_rows=sum(found.values()))
    sep = (f"; {len(reported)} anti-defense system(s) of {reported['subtype'].nunique()} subtype(s) "
           f"({', '.join(sorted(set(reported['subtype']))[:3])}) reported in antidefense_systems_annotated.tsv"
           if reported is not None else "")
    return absent(f"no anti-defense subtype in {len(rels)} statistics tables (anti-defense subtypes known: "
                  f"{len(anti_sub)}){sep}")


def d_DC00(m):
    """Gene-level enrichment counts fewer defense genes than there are distinct defense proteins (one alias per CDS)."""
    di = defense_inputs(m)
    if di is None or not m.has(f"{DEF}/defense_enrichment.tsv"):
        return unmeasurable("defense tables missing")
    sysdf, sysdf_m, _, _ = di
    e = m.tsv(f"{DEF}/defense_enrichment.tsv")
    row = e[e["set"] == "defense_genes"]
    if row.empty:
        return unmeasurable("enrichment table has no defense_genes row")
    reported = int(num(row["on_island"]).iloc[0] + num(row["off_island"]).iloc[0])
    s = _numeric_sys(sysdf_m)
    if "activity" in s.columns:
        s = s[s["activity"].str.lower() == "defense"]
    slots = int(s["n_genes_total"].sum())
    shared = 0
    for (_, _), grp in s.groupby(["genome", "contig"]):
        iv = grp[["span_start", "span_end", "n_genes_total"]].values
        for (a0, a1, an), (b0, b1, bn) in itertools.combinations(iv, 2):
            if min(a1, b1) >= max(a0, b0):
                shared += int(min(an, bn))
    lower = slots - shared
    if reported < lower:
        return detected(f"{reported} defense genes counted; >= {lower} distinct defense proteins "
                        f"({slots} slots - {shared} possible shared)", reported=reported, lower_bound=lower)
    qc = m.p(f"{DEF}/defense_mapping_qc.tsv")
    return absent(f"{reported} defense genes >= lower bound {lower} of distinct defense proteins"
                  + ("; mapping QC table present" if os.path.exists(qc) else ""), reported=reported, lower_bound=lower)


def d_DC03(m, code="baseline"):
    """fig_def_07 colours significantly depleted subtypes red under 'red = enriched on islands'."""
    if code != "baseline":
        return _fixed_DC03(m)
    rr = baseline_defense_rerender(m)
    if rr is None:
        return unmeasurable("defense tables missing")
    figs, regen, notes = rr
    fig = figs.get("fig_def_07_subtype_enrichment")
    if fig is None:
        return unmeasurable("fig_def_07 not drawn")
    return _judge_fig07(fig, regen["defense_subtype_enrichment"], notes)


def _judge_fig07(fig, enr, notes=()):
    ax = fig.axes[0]
    labels = [t.get_text() for t in ax.get_yticklabels()]
    bars = [p for p in ax.patches]
    ypos = [round(b.get_y() + b.get_height() / 2) for b in bars]
    lab_at = dict(zip([round(t) for t in ax.get_yticks()], labels))
    orr = dict(zip(enr["subtype"], num(enr["odds_ratio"])))
    q = dict(zip(enr["subtype"], num(enr["q_BH"])))
    title = ax.get_title() + " " + " ".join(t.get_text() for t in (ax.get_legend().get_texts() if ax.get_legend() else []))
    wrong = []
    for b, y in zip(bars, ypos):
        st = lab_at.get(y)
        rgb = b.get_facecolor()[:3]
        reddish = rgb[0] > 0.8 and rgb[1] < 0.55 and rgb[2] < 0.55
        if st is not None and reddish and orr.get(st, np.nan) < 1 and q.get(st, 1) < 0.05 and "enrich" in title.lower():
            wrong.append(st)
    if wrong:
        return detected(f"{len(wrong)} significantly depleted subtypes drawn red under '{title.strip()[:60]}': "
                        f"{wrong[:5]} ({'; '.join(notes)})", n_wrong=len(wrong))
    return absent(f"no depleted subtype drawn in the 'enriched' colour ({len(bars)} bars; {'; '.join(notes)})")


def d_DC04(m, code="baseline"):
    """Per-genome island-borne defense load test drops genomes with zero island-borne systems."""
    ref = analysed_with_groups(m)
    if ref is None:
        return unmeasurable("genome table or metadata missing")
    if code != "baseline":
        return _fixed_DC04(m, ref)
    rr = baseline_defense_rerender(m)
    if rr is None:
        return unmeasurable("defense tables missing")
    figs, _, notes = rr
    fig = figs.get("fig_def_08_load_by_species")
    if fig is None:
        return unmeasurable("fig_def_08_load_by_species not drawn")
    ax = fig.axes[0]
    n = sum(len(c.get_offsets()) for c in ax.collections)
    if n < len(ref):
        return detected(f"load test on {n} genomes of {len(ref)} analysed with metadata ({ax.get_title()})",
                        n_test=n, n_expected=len(ref))
    return absent(f"load test on {n} = {len(ref)} genomes")


def d_DC05(m):
    """Composition tests run on the top-12 subtypes only (plot truncation shrinks the Fisher denominators)."""
    di = defense_inputs(m)
    rel = f"{DEF}/defense_by_group_species.tsv"
    if di is None or not m.has(rel):
        return unmeasurable("defense tables missing")
    _, sysdf_m, inter, _ = di
    src = inter if inter is not None else sysdf_m[sysdf_m["on_island"] == "yes"]
    if "activity" in src.columns:
        src = src[src["activity"].str.lower() == "defense"]
    else:
        src = src[~src["type"].str.match(ANTI_RE)]
    md = metadata(m)
    have = set(md.loc[md["species"] != "", "accession"]) if md is not None else set(src["genome"])
    full = set(src.loc[src["genome"].isin(have)].drop_duplicates("sys_id")["subtype"])
    t = m.tsv(rel)
    tested = set(t["subtype"]) - {s for s in t["subtype"] if ANTI_RE.match(s)}
    miss = full - tested
    if miss:
        return detected(f"{len(miss)} island-borne subtype(s) {sorted(miss)} absent from the composition tests "
                        f"({len(tested)} of {len(full)} tested)", n_missing=len(miss))
    return absent(f"composition tests cover all {len(full)} island-borne defense subtypes")


CARGO = "compare/adaptive_cargo"


def baseline_panel():
    mod, _ = baseline_module("adaptive_cargo")
    return mod.PANEL


def d_DC22(m):
    """Cargo tags produced only by a probe embedded in a longer word ('hydrogenase' in 'dehydrogenase', 'mera' in
    'polymerase'/'epimerase')."""
    rel = f"{CARGO}/adaptive_cargo_genes.tsv"
    if not m.has(rel):
        return unmeasurable("no adaptive_cargo_genes.tsv")
    t = m.tsv(rel)
    panel = baseline_panel()
    false = []
    for _, r in t.iterrows():
        ev = str(r.get("evidence", "")).strip().lower()
        if ev and not ev.startswith(("product", "term", "text", "keyword")):
            continue  # tagged from a domain/accession (fixed panel), not from product text
        prod = str(r.get("product", "")).lower()
        probes = [k for k in panel.get(r["category"], []) if k in prod]
        if not probes:
            continue
        whole = any(re.search(r"(?<![a-z0-9])" + re.escape(k.strip()) + r"(?![a-z0-9])", prod) for k in probes)
        if not whole:
            false.append((r["category"], prod[:50]))
    if false:
        return detected(f"{len(false)} of {len(t)} tags match only inside a longer word, e.g. {false[:2]}",
                        n_false=len(false), n_tags=len(t))
    return absent(f"{len(t)} tags, none produced by an embedded substring")


RM_PFAM = re.compile(r"\b(?:Methylase_S|N6_Mtase|EcoR124_C|EcoEI_R_C|HsdR_N|Eco57I|MethyltransfD12)\b")
RM_PROD = re.compile(r"restriction (?:enzyme|endonuclease)|restriction[- ]modification|type[- ]?(?:i{1,3}|[123])[- ]restriction", re.I)


def d_DC23(m):
    """Restriction-modification cargo missed: islands with RM hallmark domains or products not tagged RM."""
    grel, crel = "results/island_genes.tsv", f"{CARGO}/adaptive_cargo_genes.tsv"
    if not m.has(grel) or not m.has(crel):
        return unmeasurable("island_genes or adaptive_cargo_genes missing")
    g = m.tsv(grel)
    g["key"] = island_key_frame(g.rename(columns={"genome": "genome"}))
    ev = g[g["pfam"].str.contains(RM_PFAM) | g["product"].str.contains(RM_PROD)]
    evk = set(ev["key"])
    c = m.tsv(crel)
    c["key"] = island_key_frame(c)
    tagged = set(c.loc[c["category"] == "restriction_modification", "key"])
    miss = evk - tagged
    if miss:
        return detected(f"{len(miss)} of {len(evk)} islands with RM hallmark domains/products not tagged "
                        f"restriction_modification ({len(tagged)} tagged)", n_missed=len(miss), n_evidence=len(evk))
    return absent(f"all {len(evk)} islands with RM evidence tagged")


def cargo_denominators(m, factor):
    """{group: islands_in_group} as written by adaptive_cargo.py (legacy header row or fixed column)."""
    rel = f"{CARGO}/adaptive_cargo_counts_{factor}.tsv"
    if not m.has(rel):
        return None
    with open(m.p(rel), errors="replace") as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
    if "total_islands_per_group->" in head:
        i = head.index("total_islands_per_group->")
        groups = head[1:i]
        return dict(zip(groups, [int(x) for x in head[i + 1:i + 1 + len(groups)]]))
    t = m.tsv(rel)
    for col in ("islands_in_group", "n_islands_in_group"):
        if {"group", col} <= set(t.columns):
            if "factor" in t.columns:
                t = t[t["factor"] == factor]
            d = t.drop_duplicates("group")
            return dict(zip(d["group"], num(d[col]).astype(int)))
    return None


def d_DC24(m):
    """Cargo fractions use only islands carrying >= 1 panel hit as the denominator."""
    md, calls = metadata(m), island_calls(m)
    if md is None or calls is None:
        return unmeasurable("metadata or island_calls missing")
    out, ok = [], True
    for factor in ("species", "location"):
        den = cargo_denominators(m, factor)
        if den is None:
            return unmeasurable(f"no cargo counts table for {factor}")
        grp = dict(zip(md["accession"], md[factor]))
        true = Counter(grp.get(a, "") for a in calls["accession"])
        diff = {g: (den[g], true.get(g, 0)) for g in den if den[g] != true.get(g, 0)}
        if diff:
            ok = False
            out.append(f"{factor}: reported vs true {diff}")
    if not ok:
        return detected("; ".join(out))
    return absent("denominators equal the islands per group")


def fixed_rerender_dispatch(fid, m):
    return unmeasurable(f"{fid}: fixed-format figure reader not configured")


def figprobe(m, script):
    """Figure semantics recorded by tools/figprobe.py for one script of the material (figprobe/<script>.json)."""
    rel = f"figprobe/{script}.json"
    if not m.has(rel):
        return None
    if rel not in m._cache:
        with open(m.p(rel)) as fh:
            m._cache[rel] = json.load(fh)
    return m._cache[rel]


COLOUR_WORDS = {"red": lambda r, g, b: r > 0.8 and g < 0.55 and b < 0.55,
                "blue": lambda r, g, b: b > 0.55 and r < 0.5,
                "grey": lambda r, g, b: abs(r - g) < 0.08 and abs(g - b) < 0.08,
                "gray": lambda r, g, b: abs(r - g) < 0.08 and abs(g - b) < 0.08}


def _claim_holds(label, sig, odds):
    lab = label.lower()
    if "enrich" in lab:
        return bool(sig and odds > 1)
    if "deplet" in lab:
        return bool(sig and odds < 1)
    if "not significant" in lab or lab.strip() in ("ns", "n.s."):
        return not sig
    return None


def judge_fig07_record(ax, enr):
    """Judge one recorded fig_def_07 axes (tools/figprobe.py format) against the enrichment table.
    Colour semantics come from the legend (fixed format) or, without a legend, from a colour key declared in the
    title such as '(red = enriched on islands, q<0.05)' (baseline format); a bar in an undeclared colour then
    claims only that the declared meanings do not hold for it."""
    from matplotlib import colors as mcolors
    legend = dict(zip(ax.get("legend_colors", []), ax.get("legend", [])))
    declared = [] if legend else re.findall(r"\b(red|blue|grey|gray)\s*=\s*([^,;)]+)",
                                            ax.get("title", "") + " " + ax.get("xlabel", ""), re.I)
    if not legend and not declared:
        return unmeasurable("fig_def_07 has no legend and no colour key in the title: colour semantics unknown")
    lab_at = {round(t): lab for t, lab in zip(ax["yticks"], ax["yticklabels"])}
    orr = dict(zip(enr["subtype"], num(enr["odds_ratio"])))
    q = dict(zip(enr["subtype"], num(enr["q_BH"])))
    wrong, checked = [], 0
    for bar in ax["bars"]:
        st = lab_at.get(round(bar["y"] + bar["h"] / 2))
        if st is None or st not in orr:
            continue
        sig = bool(q.get(st, 1) < 0.05)
        if legend:
            label = legend.get(bar["color"], "")
            holds = _claim_holds(label, sig, orr[st])
            if holds is None:
                continue
            bad = not holds
        else:
            rgb = mcolors.to_rgb(bar["color"])
            hits = [mean for word, mean in declared if COLOUR_WORDS[word.lower()](*rgb)]
            if hits:
                label = hits[0]
                bad = any(_claim_holds(h, sig, orr[st]) is False for h in hits)
            else:  # undeclared colour: wrong only if a declared meaning holds for this subtype
                label = "not " + " / ".join(mean for _, mean in declared)
                bad = any(_claim_holds(mean, sig, orr[st]) is True for _, mean in declared)
        checked += 1
        if bad:
            wrong.append((st, label.strip(), orr[st], q.get(st, float("nan"))))
    if not checked:
        return unmeasurable("no fig_def_07 bar could be matched to a subtype of the table")
    key = f"legend {list(legend.values())}" if legend else f"title key {[f'{w} = {mn.strip()}' for w, mn in declared]}"
    if wrong:
        return detected(f"{len(wrong)} of {checked} bars coloured against the table ({key}): "
                        + "; ".join(f"{st} drawn '{lab}' (OR {o:.3g}, q {qq:.3g})" for st, lab, o, qq in wrong[:5]),
                        n_wrong=len(wrong), wrong=[w[0] for w in wrong])
    return absent(f"{checked} bars; every colour agrees with the table's direction and BH q ({key})")


def _fixed_DC03(m):
    """Fixed format: read the recorded figure (tools/figprobe.py) and judge it against the material's table."""
    fp = figprobe(m, "defense_islands")
    if fp is None:
        return unmeasurable("figprobe/defense_islands.json missing (run defense_islands.py under tools/figprobe.py)")
    f = fp.get("fig_def_07_subtype_enrichment")
    if not f or "error" in f or not f.get("axes"):
        return unmeasurable("fig_def_07 not recorded")
    if not m.has(f"{DEF}/defense_subtype_enrichment.tsv"):
        return unmeasurable("defense_subtype_enrichment.tsv missing")
    return judge_fig07_record(f["axes"][0], m.tsv(f"{DEF}/defense_subtype_enrichment.tsv"))


def _fixed_DC04(m, ref):
    """Fixed format: the load tests (defense_island_load_tests.tsv) and fig_def_08 cover every analysed genome."""
    rel = f"{DEF}/defense_island_load_tests.tsv"
    if not m.has(rel):
        return unmeasurable("defense_island_load_tests.tsv missing")
    lt = m.tsv(rel)
    ns = sorted(set(num(lt["n"]).dropna().astype(int))) if "n" in lt.columns else []
    if not ns:
        return unmeasurable("load-test table has no n")
    fp = figprobe(m, "defense_islands")
    f = (fp or {}).get("fig_def_08_load_by_species")
    pts = sum(f["axes"][0]["scatter_points"]) if f and f.get("axes") else None
    exp = len(ref)
    short = [k for k in ns if k < exp] + ([pts] if pts is not None and pts < exp else [])
    desc = (f"load tests n={ns}, fig_def_08 points={pts if pts is not None else 'not recorded'}, "
            f"analysed genomes with metadata={exp}; model: {sorted(set(lt.get('family', pd.Series(dtype=str))))} "
            f"offset {sorted(set(lt.get('offset', pd.Series(dtype=str))))}")
    if short:
        return detected(desc, n_test=min(short), n_expected=exp)
    return absent(desc)


DETECTORS = {
    "L01": d_L01, "L02": d_L02, "L03": d_L03,
    "MC-00": d_MC00, "MC-06": d_MC06, "MC-08": d_MC08,
    "DC-00": d_DC00, "DC-02": d_DC02, "DC-03": d_DC03, "DC-04": d_DC04, "DC-05": d_DC05,
    "DC-22": d_DC22, "DC-23": d_DC23, "DC-24": d_DC24,
    "CS-00": d_CS00, "CS-03": d_CS03, "CS-11": d_CS11, "CS-14": d_CS14, "CS-23": d_CS23, "CS-24": d_CS24,
}
OUTPUT_VISIBLE = list(DETECTORS)


def run_detectors(m, ids=None, code="baseline"):
    res = {}
    for fid in ids or DETECTORS:
        fn = DETECTORS[fid]
        try:
            res[fid] = fn(m, code=code) if "code" in fn.__code__.co_varnames else fn(m)
        except Exception as e:  # a crash is never absence
            res[fid] = unmeasurable(f"detector error: {type(e).__name__}: {e}")
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--material", required=True)
    ap.add_argument("--metadata", default=os.path.join(REPO, "nanopore_metadata_cds.txt"))
    ap.add_argument("--code", default="baseline", choices=["baseline", "fixed"])
    ap.add_argument("--ids", default="")
    a = ap.parse_args()
    m = Material(a.material, metadata=a.metadata)
    res = run_detectors(m, [x for x in a.ids.split(",") if x] or None, a.code)
    for fid, s in res.items():
        print(f"{fid:6s} {s.state:15s} {s.detail}")
    print(json.dumps({k: v.state for k, v in res.items()}))


if __name__ == "__main__":
    main()
