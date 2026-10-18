#!/usr/bin/env python3
"""Detectors for the latent extra-analysis findings EA-00, EA-01, EA-02, EA-06, EA-12, EA-13, EA-14, EA-15.

The June run did not run the extra analyses, so these findings left no output to inspect; they are measured on
probe runs (tools/offline_regression.py). An EA material is one implementation run on one input set, laid out as
    <root>/steps.json            [{"step": <script>, "rc", "stdout", "stderr"}] for the three scripts
    <root>/figprobe/<script>.json  figure semantics (tools/figprobe.py)
    <root>/bin/<script>.py       the sources that ran
    <root>/inputs/               per_genome_class_counts.tsv and island_mge_classification.tsv given to the scripts
    <root>/ids.tsv               genome -> accession as given to the scripts (pseudo-GCA probes)
    <root>/<EA_OUT[script]>/     the outputs
Truth for genome sizes comes from the assembly attributes (--attributes; June: tests/fixtures/june/derived).
Each detector reads both output formats (baseline and fixed) and returns DETECTED, ABSENT or NOT_MEASURABLE.

    python tools/ea_signatures.py --material DIR [--ids EA-00,EA-13] [--attributes TSV]
"""
import argparse
import ast
import json
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import signatures as S  # noqa: E402

REPO = S.REPO
ATTR = os.path.join(REPO, "tests", "fixtures", "june", "derived", "june_genome_attributes.tsv")
EA_SCRIPTS = ("island_mge_cooccurrence", "island_genome_ecology", "island_marker_sensitivity")
EA_OUT = {"island_mge_cooccurrence": "mge_cooccurrence", "island_genome_ecology": "genome_ecology",
          "island_marker_sensitivity": "marker_sensitivity"}
NON_CLASS = {"accession", "accession_x", "accession_y", "genome", "status", "n_islands", "islands", "nkey", "total"}
CLAIM_RE = re.compile(r"\b(?:rises?|rising|increases?|decreases?|falls?|declines?|concentrat\w*|do(?:es)? not imply|"
                      r"impl(?:y|ies)|predicts?|drives?|explains?|controls? for|confound\w*|holding [\w ]+ constant)\b"
                      r"|omitted, n\s*=\s*\d+", re.I)
CONCLUSION_RE = re.compile(r"^\s*(?:FINDING|CONCLUSION|INTERPRETATION)\b")


class EAMaterial:
    def __init__(self, root, attributes=ATTR, label=""):
        self.root, self.label = root, label or os.path.basename(root.rstrip("/"))
        with open(os.path.join(root, "steps.json")) as fh:
            self.steps = {s["step"]: s for s in json.load(fh)}
        idp = os.path.join(root, "ids.tsv")
        ids = S.read_tsv(idp) if os.path.exists(idp) else None
        self.acc_of = dict(zip(ids["genome"], ids["accession"])) if ids is not None else {}
        self.genome_of = {a: g for g, a in self.acc_of.items()}
        at = S.read_tsv(attributes)
        self.size_of_genome = dict(zip(at["accession"], S.num(at["genome_size"])))
        self._cache = {}

    def p(self, script, f):
        return os.path.join(self.root, EA_OUT[script], f)

    def has(self, script, f):
        return os.path.exists(self.p(script, f))

    def tsv(self, script, f):
        key = (script, f)
        if key not in self._cache:
            self._cache[key] = S.read_tsv(self.p(script, f))
        return self._cache[key].copy()

    def step(self, script):
        return self.steps.get(script)

    def fig(self, script):
        fp = os.path.join(self.root, "figprobe", f"{script}.json")
        if not os.path.exists(fp):
            return None
        with open(fp) as fh:
            return json.load(fh)

    def source(self, script):
        with open(os.path.join(self.root, "bin", f"{script}.py")) as fh:
            return fh.read()

    def inputs(self, name):
        path = os.path.join(self.root, "inputs", name)
        if not os.path.exists(path):
            raise FileNotFoundError(f"EA material input missing: inputs/{name}")
        return S.read_tsv(path)

    def status(self, script):
        if not self.has(script, "analysis_status.tsv"):
            return {}
        t = self.tsv(script, "analysis_status.tsv")
        return dict(zip(t["key"], t["value"]))

    def genome(self, acc):
        return self.genome_of.get(acc, acc)

    def true_size(self, acc):
        return self.size_of_genome.get(self.genome(acc), np.nan)


def literals(src):
    """Every string constant of a Python source (f-string literal parts included)."""
    return [n.value for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def _norm(s):
    return re.sub(r"\s+", " ", s).strip()


def is_literal(line, lits):
    """True when the whole line is text of one string constant (so it cannot depend on the data)."""
    ln = _norm(line)
    return len(ln.split()) >= 3 and any(ln in _norm(c) for c in lits)


def _out(st):
    return (st.get("stdout") or "") + "\n" + (st.get("stderr") or "")


def _last_error(st):
    lines = [x for x in (st.get("stderr") or "").splitlines() if x.strip()]
    return lines[-1][:160] if lines else ""


def _truthy(s):
    return s.astype(str).str.strip().str.lower().isin({"1", "1.0", "true", "yes"})


def class_columns(counts):
    return [c for c in counts.columns if c not in NON_CLASS and S.num(counts[c]).notna().all()]


def bh(p):
    p = np.asarray(p, float)
    m = len(p)
    if not m:
        return p
    order = np.argsort(p)
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1)
    return out


# --------------------------------------------------------------------------------------------- EA-00
def d_EA00(e):
    """Marker-detection outcome must not be implied by how the analysed islands were selected."""
    sc = "island_marker_sensitivity"
    st = e.step(sc)
    if st is None:
        return S.unmeasurable("marker sensitivity not run")
    if e.has(sc, "reference_islands.tsv"):
        ref = e.tsv(sc, "reference_islands.tsv")
        thr = S.num(pd.Series([e.status(sc).get("score_threshold", "")])).iloc[0]
        if pd.isna(thr):
            return S.unmeasurable("fixed format without score_threshold in analysis_status.tsv")
        score = S.num(ref["genomad_plasmid_score"])
        inset = _truthy(ref["in_reference_set"])
        by_score = score >= thr
        off = int((inset != by_score).sum())
        if off:
            return S.detected(f"reference set is not the score-selected set: {off} island(s) differ from "
                              f"geNomad plasmid score >= {thr:g}")
        sub = ref[inset]
        rate = int(_truthy(sub["reppar"]).sum())
        classes = sub["mge_class"].value_counts().to_dict()
        return S.absent(f"reference set = {len(sub)} island(s) selected by geNomad plasmid score >= {thr:g} alone "
                        f"(classes {classes}); Rep/Par measured on it: {rate}/{len(sub)}")
    cls = e.inputs("island_mge_classification.tsv")
    pl = cls[cls["mge_class"] == "plasmid"].copy()
    if not len(pl):
        return S.unmeasurable("no plasmid-class islands in the classification given to the script")
    hall = S.num(pl["plasmid_hallmark"]).fillna(0) > 0
    reppar = _truthy(pl["rep_gene"]) | _truthy(pl["par_gene"])
    pl["maint"] = (reppar | hall).astype(int)
    tab = pl.groupby("decision_rule")["maint"].agg(["size", "sum"])
    det = all(s in (0, n) for n, s in zip(tab["size"], tab["sum"]))
    desc = "; ".join(f"{r} -> maint={1 if s else 0} for {s if s else n}/{n}" for r, (n, s) in tab.iterrows())
    m = re.search(r"other archaea ([\d.]+|nan)% \(n=(\d+)\)", _out(st))
    printed = f"; script prints 'other archaea {m.group(1)}% (n={m.group(2)})'" if m else ""
    share = pl["maint"].mean()
    if det and len(tab) >= 2:
        return S.detected(f"analysed = plasmid-class islands (selected by the classifier's rules); the outcome is "
                          f"a function of the decision rule: {desc} (identity; maint share {share:.1%}){printed}")
    return S.absent(f"outcome not determined by the decision rule among plasmid-class islands: {desc}")


# --------------------------------------------------------------------------------------------- EA-01
def d_EA01(e):
    """No conclusion line that is fixed text in the source (printed regardless of the data)."""
    sc = "island_marker_sensitivity"
    st = e.step(sc)
    if st is None:
        return S.unmeasurable("marker sensitivity not run")
    lits = literals(e.source(sc))
    printed = [x for x in (st.get("stdout") or "").splitlines() if CONCLUSION_RE.match(x)]
    hard = [x for x in printed if is_literal(x, lits)]
    static = [c for c in lits if CONCLUSION_RE.match(c)]
    m = re.search(r"source clades ([\d.]+|nan)% \(n=(\d+)\) vs other archaea ([\d.]+|nan)% \(n=(\d+)\)", _out(st))
    data = f"; data line: source {m.group(1)}% (n={m.group(2)}) vs other {m.group(3)}% (n={m.group(4)})" if m else ""
    if hard:
        return S.detected(f"printed conclusion is source text: '{_norm(hard[0])[:110]}...'{data}")
    if static:
        return S.detected(f"source holds a fixed conclusion string (not printed on this input, rc={st['rc']}): "
                          f"'{_norm(static[0])[:100]}'")
    if st["rc"] not in (0, 3):
        return S.unmeasurable(f"script failed (rc={st['rc']}) before its conclusions: {_last_error(st)}")
    return S.absent(f"no conclusion line printed ({len(printed)} FINDING/CONCLUSION line(s)) and none fixed in the "
                    f"source; rc={st['rc']}")


# --------------------------------------------------------------------------------------------- EA-02
def d_EA02(e):
    """Hosts that fail the metadata join are reported as unmapped (never 'other'); zero matches do not crash."""
    sc = "island_marker_sensitivity"
    st = e.step(sc)
    if st is None:
        return S.unmeasurable("marker sensitivity not run")
    txt = _out(st)
    j = re.search(r"\[join\] (\d+)/(\d+)", txt)
    if st["rc"] not in (0, 3):
        if j and int(j.group(1)) < int(j.group(2)):
            return S.detected(f"join {j.group(1)}/{j.group(2)} hosts mapped, then exit {st['rc']}: {_last_error(st)}")
        return S.unmeasurable(f"script failed (rc={st['rc']}) without a join report: {_last_error(st)}")
    if e.has(sc, "reference_islands.tsv"):
        ref = e.tsv(sc, "reference_islands.tsv")
        inset = ref[_truthy(ref["in_reference_set"])]
        unm = inset[~_truthy(inset["host_mapped"])]
        wrong = int((unm["is_source"].astype(str).str.strip().isin({"0", "0.0", "False", "false"})).sum())
        sv = e.tsv(sc, "detection_source_vs_divergent.tsv") if e.has(sc, "detection_source_vs_divergent.tsv") else None
        bad_tot = []
        if sv is not None and len(sv):
            for _, r in sv.iterrows():
                tot = sum(int(S.num(pd.Series([r[c]])).fillna(0).iloc[0])
                          for c in ("source_n_islands", "other_n_islands", "unmapped_n_islands"))
                if tot != len(inset) or int(float(r["unmapped_n_islands"])) != len(unm):
                    bad_tot.append(r["marker"])
        if wrong or bad_tot:
            return S.detected(f"{wrong} unmapped island(s) given is_source=0; totals inconsistent for {bad_tot}")
        why = next((x for x in txt.splitlines() if "NOT_APPLICABLE" in x), "")
        return S.absent(f"{len(unm)}/{len(inset)} reference island(s) with unmapped hosts kept apart (is_source empty, "
                        f"counted as unmapped); rc={st['rc']}{' (' + why.strip()[:90] + ')' if why else ''}")
    m = re.search(r"host-mapped: (\d+)", txt)
    o = re.search(r"other archaea [\d.nan]+% \(n=(\d+)\)", txt)
    if j and m and o and int(m.group(1)) < int(o.group(1)):
        return S.detected(f"host-mapped {m.group(1)} but 'other archaea' n={o.group(1)}: unmapped hosts counted as other")
    if j:
        return S.absent(f"join {j.group(1)}/{j.group(2)}; rc={st['rc']}") if j.group(1) == j.group(2) else \
            S.unmeasurable(f"partial join {j.group(1)}/{j.group(2)} without a per-island table")
    return S.unmeasurable("no join report and no per-island table")


# --------------------------------------------------------------------------------------------- EA-06
def d_EA06(e):
    """Per-genome traits carry each genome's own assembly size."""
    sc = "island_genome_ecology"
    if not e.has(sc, "per_genome_traits.tsv"):
        st = e.step(sc)
        return S.unmeasurable(f"per_genome_traits.tsv not written (rc={st['rc'] if st else 'not run'})")
    t = e.tsv(sc, "per_genome_traits.tsv")
    acc = next((c for c in ("accession", "accession_x") if c in t.columns), None)
    col = next((c for c in ("genome_size_bp", "genome_size_raw", "genome_size") if c in t.columns
                and S.num(t[c]).median() > 1e5), None)
    if acc is None or col is None:
        return S.unmeasurable("no accession or raw genome-size column")
    v = S.num(t[col])
    truth = t[acc].map(e.true_size)
    mism = int(((v - truth).abs() > 0.5).sum())
    if len(t) >= 2 and v.nunique() == 1:
        return S.detected(f"all {len(t)} genomes carry {col} {v.iloc[0]:,.0f} (the value of "
                          f"{e.genome(t.loc[(truth - v).abs().idxmin(), acc])}); {mism}/{len(t)} differ from the assemblies")
    if mism:
        return S.detected(f"{mism}/{len(t)} genomes' {col} differ from their assemblies")
    return S.absent(f"{len(t)} genomes; {col} equals each assembly's size ({v.nunique()} distinct values)")


# --------------------------------------------------------------------------------------------- EA-12 / 13 / 14
def _cooc(e):
    sc = "island_mge_cooccurrence"
    if not e.has(sc, "cooccurrence_observed_expected.tsv"):
        return None
    oe = e.tsv(sc, "cooccurrence_observed_expected.tsv")
    pcol = "p_two_sided" if "p_two_sided" in oe.columns else "p_perm"
    qcol = "q_BH" if "q_BH" in oe.columns else "q_perm"
    oe["_p"], oe["_q"] = S.num(oe[pcol]), S.num(oe[qcol])
    oe["_obs"], oe["_exp"] = S.num(oe["observed"]), S.num(oe["expected"])
    return oe, pcol, qcol


def d_EA12(e):
    """The co-occurrence null is actually permuted (not degenerate)."""
    c = _cooc(e)
    if c is None:
        return S.unmeasurable("cooccurrence_observed_expected.tsv missing")
    oe, pcol, _ = c
    t = oe[oe["_p"].notna()]
    if not len(t):
        return S.unmeasurable("no tested pair")
    spread = None
    if {"null_q025", "null_q975"} <= set(t.columns):
        spread = int((S.num(t["null_q975"]) > S.num(t["null_q025"])).sum())
    degenerate = bool(((t["_obs"] - t["_exp"]).abs() < 1e-9).all() and (t["_p"] >= 1 - 1e-12).all())
    if spread == 0 or degenerate:
        return S.detected(f"all {len(t)} tested pairs: observed == expected and {pcol} = 1 (null never permuted)")
    strata = ""
    if e.has("island_mge_cooccurrence", "strata.tsv"):
        s = e.tsv("island_mge_cooccurrence", "strata.tsv")
        strata = f"; {int((s['informative'] == 'yes').sum())} informative strata"
    return S.absent(f"{len(t)} tested pairs; null spread in {spread if spread is not None else 'n/a'} pair(s), "
                    f"observed != expected in {int(((t['_obs'] - t['_exp']).abs() > 1e-9).sum())}{strata}")


def _tested_genomes(e, counts):
    """(genome accessions tested, stratum per genome, description) as the script defined them."""
    sc = "island_mge_cooccurrence"
    if e.has(sc, "genome_inputs.tsv"):
        gi = e.tsv(sc, "genome_inputs.tsv")
        gi = gi[gi["used"].astype(str).str.strip().str.lower().isin({"yes", "true", "1"})]
        return list(gi["accession"]), dict(zip(gi["accession"], gi["stratum"])), "script's genome_inputs.tsv strata"
    # baseline: every counts genome with a genome size; strata = size deciles exactly as the baseline computes them
    g = counts.copy()
    g["genome_size"] = g["accession"].map(e.true_size)
    g = g.dropna(subset=["genome_size"]).reset_index(drop=True)
    try:
        dec = pd.qcut(g["genome_size"], 10, labels=False, duplicates="drop")
    except ValueError:
        dec = pd.qcut(g["genome_size"].rank(method="first"), 10, labels=False)
    return list(g["accession"]), dict(zip(g["accession"], dec.astype(str))), "baseline genome-size deciles"


def count_preserving_null(counts, genomes, stratum, classes, pairs, reps=5000, seed=7):
    """Expected genomes carrying both classes of each pair when island class labels are shuffled within strata and
    every genome keeps its number of classified islands. Returns {pair: (mean, se)}."""
    rng = np.random.default_rng(seed)
    c = counts.set_index("accession").loc[genomes, classes].apply(S.num).fillna(0).astype(int)
    ci = {k: i for i, k in enumerate(classes)}
    tot = {p: np.zeros(reps) for p in pairs}
    for s in sorted(set(stratum[g] for g in genomes)):
        gs = [g for g in genomes if stratum[g] == s]
        sub = c.loc[gs]
        labels = np.repeat(np.arange(len(classes)), sub.sum(axis=0).values)
        owner = np.repeat(np.arange(len(gs)), sub.sum(axis=1).values)
        if len(labels) == 0:
            continue
        for r in range(reps):
            perm = rng.permutation(labels)
            pres = np.zeros((len(gs), len(classes)), bool)
            pres[owner, perm] = True
            for a, b in pairs:
                tot[(a, b)][r] += np.sum(pres[:, ci[a]] & pres[:, ci[b]])
    return {p: (v.mean(), v.std(ddof=1) / np.sqrt(reps)) for p, v in tot.items()}


def d_EA13(e, reps=5000):
    """The reported expectation equals the island-count-preserving null (within the script's own strata)."""
    c = _cooc(e)
    if c is None:
        return S.unmeasurable("cooccurrence_observed_expected.tsv missing")
    oe = c[0]
    t = oe[oe["_p"].notna()]
    if not len(t):
        return S.unmeasurable("no tested pair")
    counts = e.inputs("per_genome_class_counts.tsv")
    classes = class_columns(counts)
    genomes, stratum, how = _tested_genomes(e, counts)
    if e.has("island_mge_cooccurrence", "genome_inputs.tsv"):  # labels = the classified islands the script used
        gi = e.tsv("island_mge_cooccurrence", "genome_inputs.tsv").set_index("accession")
        cl = [k for k in classes if k != "unclassified"]
        sums = counts.set_index("accession").loc[genomes, cl].apply(S.num).sum(axis=1)
        if not np.allclose(sums.values, S.num(gi.loc[genomes, "n_classified"]).values):
            return S.unmeasurable("class counts do not reproduce the script's n_classified")
        classes = cl
    pairs = [(a, b) for a, b in zip(t["class_a"], t["class_b"])]
    absent_cls = sorted({k for p in pairs for k in p} - set(classes))
    for k in absent_cls:  # a class with no column was carried by no genome of the input
        counts[k] = 0
    classes = classes + absent_cls
    ref = count_preserving_null(counts, genomes, stratum, classes, pairs, reps=reps)
    rows, worst = [], 0.0
    for (a, b), exp in zip(pairs, t["_exp"]):
        m, se = ref[(a, b)]
        d = abs(exp - m)
        tol = max(0.1, 4 * se + 0.005)
        worst = max(worst, d / tol)
        rows.append(f"{a}-{b} {exp:.2f} vs {m:.2f}")
    detail = (f"{len(genomes)} tested genomes, {how}; reported vs island-count-preserving null ({reps} reps): "
              + "; ".join(rows) + (f" (classes with no carrier in the input: {absent_cls})" if absent_cls else ""))
    return S.detected(detail) if worst > 1 else S.absent(detail)


def d_EA14(e):
    """q-values are Benjamini-Hochberg over the tests performed."""
    c = _cooc(e)
    if c is None:
        return S.unmeasurable("cooccurrence_observed_expected.tsv missing")
    oe, pcol, qcol = c
    t = oe[oe["_p"].notna()]
    if not len(t):
        return S.unmeasurable("no tested pair")
    ref = bh(t["_p"].values)
    d = np.abs(t["_q"].values - ref)
    bad = [f"{a}-{b} q {q:.4g} vs BH {r:.4g}" for a, b, q, r, x in zip(t["class_a"], t["class_b"], t["_q"], ref, d)
           if not (x <= 1e-6 * max(1, r))]
    if bad:
        return S.detected(f"{len(bad)}/{len(t)} {qcol} differ from BH({pcol}): {bad[:3]}")
    return S.absent(f"{qcol} = BH({pcol}) for all {len(t)} tested pairs")


# --------------------------------------------------------------------------------------------- EA-15
def _title_lines(fig):
    out = []
    for name, f in (fig or {}).items():
        if "error" in f:
            continue
        for t in [f.get("suptitle", "")] + [ax.get("title", "") for ax in f.get("axes", [])]:
            out += [(name, x) for x in t.split("\n") if x.strip()]
    return out


def _carriers(counts, genomes, cls):
    if cls not in counts.columns:
        return 0
    c = counts.set_index("accession")
    return int((S.num(c.loc[[g for g in genomes if g in c.index], cls]).fillna(0) > 0).sum())


def d_EA15(e):
    """Figure titles state no fixed (data-independent) claims, and every checkable claim agrees with the data."""
    lines = []
    for sc in EA_SCRIPTS:
        f = e.fig(sc)
        if f is None:
            continue
        lits = literals(e.source(sc))
        lines += [(sc, n, x, is_literal(x, lits)) for n, x in _title_lines(f)]
    if not lines:
        return S.unmeasurable("no figure titles recorded")
    counts = e.inputs("per_genome_class_counts.tsv")
    gen_tested, _, _ = _tested_genomes(e, counts)
    gen_all = list(counts["accession"])
    sizes = counts["accession"].map(e.true_size)
    fixed, false = [], []
    for sc, name, x, lit in lines:
        if lit and CLAIM_RE.search(x):
            fixed.append(f"{name}: '{_norm(x)[:80]}'")
        for cls, n in re.findall(r"(\w+) omitted, n\s*=\s*(\d+)", x):
            k = _carriers(counts, gen_all, cls)
            if k != int(n):
                false.append(f"{name}: says {cls} n={n}, data {k} genomes")
        mo = re.search(r"omitted: (.*)", x)
        if mo:
            for cls, n in re.findall(r"(\w+) \(n=(\d+)\)", mo.group(1)):
                k = _carriers(counts, gen_tested, cls)
                if k != int(n):
                    false.append(f"{name}: says {cls} n={n}, data {k} tested genomes")
        md = re.search(r"prevalence (rises|increases|falls|decreases|declines) with genome size", x, re.I)
        if md and sizes.notna().sum() >= 5:
            sign = 1 if md.group(1).lower() in ("rises", "increases") else -1
            rhos = {}
            for cls in class_columns(counts):
                pres = (S.num(counts[cls]).fillna(0) > 0).astype(float)
                if 3 <= pres.sum() <= len(pres) - 3:
                    rhos[cls] = pd.Series(sizes.values).corr(pd.Series(pres.values), method="spearman")
            agree = sum(1 for r in rhos.values() if np.sign(r) == sign)
            if rhos and agree <= len(rhos) / 2:
                false.append(f"{name}: says prevalence {md.group(1)} with size; Spearman rho "
                             + ", ".join(f"{k} {v:+.2f}" for k, v in rhos.items()))
    if fixed or false:
        return S.detected(f"{len(fixed)} fixed claim(s) in titles {fixed[:3]}; {len(false)} contradicted by the data "
                          f"{false[:3]}", n_fixed=len(fixed), n_false=len(false))
    return S.absent(f"{len(lines)} title lines: no fixed claim; every count claim matches the data")


DETECTORS = {"EA-00": d_EA00, "EA-01": d_EA01, "EA-02": d_EA02, "EA-06": d_EA06,
             "EA-12": d_EA12, "EA-13": d_EA13, "EA-14": d_EA14, "EA-15": d_EA15}


def run_detectors(e, ids=None):
    res = {}
    for fid in ids or DETECTORS:
        try:
            res[fid] = DETECTORS[fid](e)
        except Exception as ex:  # a crash is never absence
            res[fid] = S.unmeasurable(f"detector error: {type(ex).__name__}: {ex}")
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--material", required=True)
    ap.add_argument("--ids", default="")
    ap.add_argument("--attributes", default=ATTR)
    a = ap.parse_args()
    res = run_detectors(EAMaterial(a.material, attributes=a.attributes), [x for x in a.ids.split(",") if x] or None)
    for fid, s in res.items():
        print(f"{fid:6s} {s.state:15s} {s.detail}")
    print(json.dumps({k: v.state for k, v in res.items()}))


if __name__ == "__main__":
    main()
