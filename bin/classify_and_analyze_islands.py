#!/usr/bin/env python3
"""
classify_and_analyze_islands.py
===============================

A standalone companion to collect_islands.py. It classifies every island SEQUENCE as

    plasmid | virus | phage_plasmid | ICE | other

using geNomad as the primary, calibrated classifier (the defensible method), then runs
exploratory, summary and group-comparative analyses, writing publication-ready PNG +
editable-text SVG figures and TSV summaries.

Why geNomad (not annotation keywords)
-------------------------------------
A defensible MGE call has to come from a calibrated model run on the island sequence,
not from string-matching gene-product names. geNomad (Camargo et al., Nat Biotechnol
2024) scores each sequence as chromosome/plasmid/virus from ~227k marker profiles and
reports hallmark, conjugation (conjscan) and replication genes; it is the classifier
used to build IMG/PR and the primary classifier in this project's plasmid-set MGE work.
This script therefore runs geNomad on `island_sequences.fna` (or ingests a geNomad run
you already did) and applies the same identity-module decision tree as the pipeline,
with CheckV and VirSorter2 as optional corroboration:

  virion morphogenesis module = capsid AND (large terminase OR portal) [+ tail]
  plasmid module              = replication (Rep) and/or partition (Par) / plasmid hallmark
  conjugation module          = T4SS/VirB (+ relaxase) / geNomad conjscan

  -> virus          complete virion module (no plasmid module); CheckV/VS2/geNomad corroborate
  -> phage_plasmid  virion module AND plasmid module
  -> ICE            conjugation machinery (every island already carries an integrase)
  -> plasmid        plasmid module, no virion module, no full T4SS
  -> other          integrase-bearing cargo island with no clear MGE signature

Each call carries a confidence (strong | provisional) and the evidence; because
geNomad/CheckV/VS2 are bacteria/phage-trained and under-call divergent archaeal elements,
calls lacking a complete module are flagged provisional, never silently upgraded, and
TIGER's own phage/ICE typing is reported alongside (never overwritten).

geNomad is REQUIRED for a defensible run. The old annotation/keyword heuristic is kept
only behind --annotation-fallback (explicit opt-in); without geNomad and without that
flag the script stops with guidance rather than producing a weak classification.

Inputs
------
  --island-sequences  island_sequences.fna from collect_islands.py --fasta   (for geNomad)
  --island-calls      island_calls.tsv from collect_islands.py                (required)
  geNomad (one of):
     --genomad-db DIR    run geNomad end-to-end (or set $GENOMAD_DB)
     --genomad-dir DIR   ingest an existing geNomad output directory
  --checkv FILE / --checkv-db DIR        CheckV quality_summary (ingest) or run
  --virsorter FILE                       VirSorter2 final-viral-score.tsv (ingest)
  --island-genes / --island-summary / --replicon-summary   (for analyses, optional)
  --metadata / --group-cols              (for group comparisons, optional)
  --annotation-fallback                  classify from cargo annotations + TIGER typing
                                         ONLY if geNomad is unavailable (weaker; opt-in)

Outputs (--outdir): island_mge_classification.tsv (+ decision_rule per island),
classification_criteria.md, *_summary.tsv, and fig_*.{png,svg}. With --island-sequences
it also writes sequences/islands_<class>.fna (incl. the plasmid FASTA). A dedicated
plasmid-island block adds plasmid_islands_summary.tsv, plasmid_cargo_enrichment.tsv and
fig_plasmid_*.{png,svg} (mobility typing, Rep-family composition, plasmid-specific cargo
+ enrichment, size/amelioration, geNomad scores, integration sites, load by group, an
evidence tally, and diversity/distribution). A parallel ICE-island block adds
ice_islands_summary.tsv, ice_cargo_enrichment.tsv and fig_ice_*.{png,svg} (conjugation-
system completeness, conjugation components, ICE cargo + enrichment, size/amelioration,
geNomad scores, integration sites, load by group, evidence tally, and diversity).

Self-test:  python3 classify_and_analyze_islands.py --selftest
"""

import argparse
import csv
import glob
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from scipy import stats as ss
except Exception:
    ss = None

# ------------------------------------------------------------- lexicons (geNomad gene annotation_description)
CAPSID = ("capsid", "major capsid", "mcp", "head protein", "prohead", "head-tail")
TERM = ("terminase large", "large terminase", "terminase, large", "terminase subunit", "terminase")
PORTAL = ("portal protein", "portal vertex", "portal")
TAIL = ("tail", "baseplate", "tail fiber", "tail tube", "tail sheath", "neck", "prohead protease",
        "major tail", "phage")
REP = ("replication initiation", "rep protein", "repa", "replication protein", "replicase",
       "rep_1", "rep_2", "rep_3", "plasmid replication", "replication-associated", "dnaa-like")
PAR = ("partition", "para", "parb", "parm", "stba", "soj", "chromosome partition", "plasmid segregation")
RELAX = ("relaxase", "mobilization", "moba", "mobc", "mobl", "nickase", "trwc", "trai", "mobilisation")
T4SS = ("type iv secretion", "t4ss", "virb", "virb4", "virb11", "trag", "tcpa", "conjugal transfer",
        "conjugative transfer", "mating pair", "coupling protein", "vird4", "trad", "type-iv secretion")

CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "plasmid", "other"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733",
             "plasmid": "#4477AA", "other": "#BBBBBB"}
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "teal": "#009988", "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"], COL["orange"]]


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": COL["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figures)
except Exception:
    px = None


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


def write_tsv(df, outdir, name):
    df.to_csv(os.path.join(outdir, name + ".tsv"), sep="\t", index=False)
    print("  table: %s" % name)


def numc(df, col):
    return pd.to_numeric(df[col], errors="coerce") if col in df.columns else pd.Series([np.nan] * len(df))


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


def read_tsv_rows(path):
    if not path or not os.path.isfile(path):
        return [], []
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd), (rd.fieldnames or [])


def colpick(fields, *cands):
    low = {f.lower(): f for f in fields}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def has(text, kws):
    return any(k in text for k in kws)


# ============================================================= geNomad: run + parse
def fasta_island_keys(path):
    """island_sequences.fna headers '>{accession}__{island_id}'. Returns {header_id:(acc,isl)}."""
    keys = {}
    if not path or not os.path.isfile(path):
        return keys
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                hid = line[1:].split()[0]
                acc, _, isl = hid.partition("__")
                keys[hid] = (acc, isl if isl else hid)
    return keys


def run_genomad(fasta, outdir, db, threads, gbin):
    """Rename headers to safe ids (avoid geNomad mangling) + map, run end-to-end."""
    work = os.path.join(outdir, "genomad")
    os.makedirs(work, exist_ok=True)
    ren = os.path.join(work, "islands.renamed.fna")
    mp = {}
    n = 0
    with open(fasta) as fi, open(ren, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                n += 1
                nid = "isl%06d" % n
                hid = line[1:].split()[0]
                acc, _, isl = hid.partition("__")
                mp[nid] = (acc, isl if isl else hid)
                fo.write(">%s\n" % nid)
            else:
                fo.write(line)
    with open(os.path.join(work, "island_seq_map.tsv"), "w") as mf:   # persist for re-ingest
        mf.write("new_id\taccession\tisland_id\n")
        for nid, (acc, isl) in mp.items():
            mf.write("%s\t%s\t%s\n" % (nid, acc, isl))
    cmd = [gbin, "end-to-end", "--cleanup", "--threads", str(threads), ren, work, db]
    sys.stderr.write("  running geNomad: %s\n" % " ".join(cmd))
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stdout[-2000:] + "\n")
        raise RuntimeError("geNomad failed (rc=%d); see output above" % p.returncode)
    return work, mp


def reconstruct_map(renamed_fa, orig_fa):
    """Rebuild new_id->(accession,island_id) by pairing the renamed FASTA with the original
    island_sequences.fna in order (geNomad numbered them in input order)."""
    if not (renamed_fa and orig_fa and os.path.isfile(renamed_fa) and os.path.isfile(orig_fa)):
        return {}
    ren = [ln[1:].split()[0] for ln in open(renamed_fa) if ln.startswith(">")]
    orig = [ln[1:].split()[0] for ln in open(orig_fa) if ln.startswith(">")]
    mp = {}
    if ren and len(ren) == len(orig):
        for nid, hid in zip(ren, orig):
            acc, _, isl = hid.partition("__")
            mp[nid] = (acc, isl if isl else hid)
    return mp


def run_checkv(renamed, outdir, db, threads, cbin="checkv"):
    out = os.path.join(outdir, "checkv")
    cmd = [cbin, "end_to_end", renamed, out, "-t", str(threads)] + (["-d", db] if db else [])
    sys.stderr.write("  running CheckV: %s\n" % " ".join(cmd))
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    qs = os.path.join(out, "quality_summary.tsv")
    if p.returncode != 0 or not os.path.isfile(qs):
        sys.stderr.write("  WARNING: CheckV failed (rc=%d); tail:\n%s\n" % (p.returncode, p.stdout[-1200:]))
        return None
    return qs


def run_virsorter(renamed, outdir, db, threads, vbin="virsorter", minlen=1500):
    out = os.path.join(outdir, "vs2")
    cmd = [vbin, "run", "-w", out, "-i", renamed, "-j", str(threads), "--min-length", str(minlen)]
    if db:
        cmd += ["--db-dir", db]
    cmd += ["all"]
    sys.stderr.write("  running VirSorter2: %s\n" % " ".join(cmd))
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    fv = os.path.join(out, "final-viral-score.tsv")
    if p.returncode != 0 or not os.path.isfile(fv):
        sys.stderr.write("  WARNING: VirSorter2 failed (rc=%d); tail:\n%s\n" % (p.returncode, p.stdout[-1200:]))
        return None
    return fv


def find_one(d, *patterns):
    for pat in patterns:
        hits = sorted(glob.glob(os.path.join(d, "**", pat), recursive=True))
        if hits:
            return hits[0]
    return None


def load_map_file(path):
    mp = {}
    if path and os.path.isfile(path):
        for ln in open(path):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0].lower() not in ("new_id", "seq_id"):
                mp[f[0]] = (f[1], f[2])
    return mp


def aggregate_genomad(genes_path, class_path):
    """per geNomad seq_name -> evidence dict."""
    ev = {}
    rows, fields = read_tsv_rows(genes_path)
    if rows:
        gcol = colpick(fields, "gene")
        desc = colpick(fields, "annotation_description", "description")
        conj = colpick(fields, "annotation_conjscan", "conjscan")
        ph = colpick(fields, "plasmid_hallmark")
        vh = colpick(fields, "virus_hallmark")
        usc = colpick(fields, "uscg")
        for r in rows:
            c = re.sub(r"_\d+$", "", r.get(gcol, "")) if gcol else ""
            if not c:
                continue
            e = ev.setdefault(c, dict(n_genes=0, capsid=False, terminase=False, portal=False,
                                      tail=False, rep=False, par=False, relaxase=False, t4ss=False,
                                      conjscan=0, vhall=0, phall=0, uscg=0))
            e["n_genes"] += 1
            d = (r.get(desc, "") or "").lower()
            if has(d, CAPSID): e["capsid"] = True
            if has(d, TERM): e["terminase"] = True
            if has(d, PORTAL): e["portal"] = True
            if has(d, TAIL): e["tail"] = True
            if has(d, REP): e["rep"] = True
            if has(d, PAR): e["par"] = True
            if has(d, RELAX): e["relaxase"] = True
            if has(d, T4SS): e["t4ss"] = True
            if conj and (r.get(conj) or "").strip() not in ("", "NA", "na"): e["conjscan"] += 1
            if ph and (r.get(ph) or "").strip() in ("1", "True", "true"): e["phall"] += 1
            if vh and (r.get(vh) or "").strip() in ("1", "True", "true"): e["vhall"] += 1
            if usc and (r.get(usc) or "").strip() in ("1", "True", "true"): e["uscg"] += 1
    rows, fields = read_tsv_rows(class_path)
    if rows:
        sc = colpick(fields, "seq_name", "contig", "seq")
        vc = colpick(fields, "virus_score"); pc = colpick(fields, "plasmid_score"); cc = colpick(fields, "chromosome_score")
        for r in rows:
            e = ev.setdefault(r.get(sc, ""), dict(n_genes=0, capsid=False, terminase=False, portal=False,
                                                  tail=False, rep=False, par=False, relaxase=False,
                                                  t4ss=False, conjscan=0, vhall=0, phall=0, uscg=0))
            for k, cn in (("virus_score", vc), ("plasmid_score", pc), ("chromosome_score", cc)):
                try:
                    e[k] = float(r.get(cn)) if cn else float("nan")
                except (TypeError, ValueError):
                    e[k] = float("nan")
    return ev


def load_checkv(path):
    rows, fields = read_tsv_rows(path)
    out = {}
    if not rows:
        return out
    cid = colpick(fields, "contig_id", "contig")
    vg = colpick(fields, "viral_genes"); hg = colpick(fields, "host_genes"); comp = colpick(fields, "completeness")
    for r in rows:
        def num(c):
            try:
                return float(r.get(c))
            except (TypeError, ValueError):
                return float("nan")
        out[r.get(cid, "")] = dict(viral_genes=num(vg), host_genes=num(hg), completeness=num(comp))
    return out


def load_vs2(path):
    rows, fields = read_tsv_rows(path)
    out = {}
    if not rows:
        return out
    sn = colpick(fields, "seqname", "seq_name", "contig")
    ms = colpick(fields, "max_score", "max_score_group")
    for r in rows:
        c = (r.get(sn) or "").split("||")[0]
        try:
            out[c] = float(r.get(ms))
        except (TypeError, ValueError):
            out[c] = float("nan")
    return out


def gfloat(e, k):
    v = e.get(k, float("nan"))
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


DEFAULT_THR = {"genomad_min_score": 0.7, "vs2_min_score": 0.5,
               "min_virus_hallmark": 1, "min_plasmid_hallmark": 1}

# Decision rules in priority order, written into classification_criteria.md so the
# output documents exactly how every call was made. {gms} etc. are filled with the
# threshold values actually used in the run.
RULE_TEXT = [
    ("R1 virus / phage_plasmid",
     "complete virion module (capsid AND (large-terminase OR portal)). If the island ALSO "
     "has a plasmid module (Rep/Par or geNomad plasmid hallmark) -> phage_plasmid, else virus. "
     "STRONG if the module is complete (incl. tail) or corroborated by CheckV (viral>host genes), "
     "VirSorter2 (max_score >= {vms}), or geNomad virus-dominant at score >= {gms}; else provisional."),
    ("R2 ICE",
     "conjugation module (T4SS/VirB or geNomad conjscan gene) with the island's integrase. "
     "STRONG if a relaxase/coupling protein is also present; else provisional."),
    ("R3 plasmid",
     "plasmid module (Rep and/or Par, or geNomad plasmid hallmark) with no virion module and no "
     "full T4SS. STRONG if geNomad is confidently plasmid-dominant (score >= {gms}); else provisional."),
    ("R4 virus (divergent/partial)",
     "no complete virion module, but geNomad is confidently virus-dominant (score >= {gms}) with "
     ">= {mvh} virus hallmark gene(s), OR >=2 of {{CheckV viral>host, VS2>= {vms}, geNomad-virus}} agree. "
     "Always provisional (archaeal viruses are under-modelled)."),
    ("R5 ICE (mobilizable)",
     "no virion/plasmid/T4SS module but a relaxase is present with the integrase. provisional."),
    ("R6 plasmid (geNomad-only)",
     "no gene module detected, but geNomad confidently plasmid-dominant (score >= {gms}). provisional."),
    ("R7 other",
     "integrase-bearing cargo island with no virion, plasmid or conjugation signature. "
     "STRONG if any genes were predicted; provisional if none. TIGER's phage/ICE typing, if any, "
     "is noted but does not override (it is not gene-content evidence)."),
]


def genomad_call(e, cutoff):
    """geNomad's own calibrated call: argmax class if its score >= cutoff, else unclassified."""
    vsc, psc, csc = gfloat(e, "virus_score"), gfloat(e, "plasmid_score"), gfloat(e, "chromosome_score")
    vals = {"virus": vsc, "plasmid": psc, "chromosome": csc}
    vals = {k: v for k, v in vals.items() if v == v}
    if not vals:
        return "", False
    top = max(vals, key=vals.get)
    return top, (vals[top] >= cutoff)


def classify_genomad(e, checkv, vs2, tiger_type, thr=None):
    """Defensible decision tree (geNomad primary). Returns (class, confidence, rule, notes).
    `rule` names the exact criterion fired (see RULE_TEXT / classification_criteria.md)."""
    thr = thr or DEFAULT_THR
    notes = []
    virion = e.get("capsid") and (e.get("terminase") or e.get("portal"))
    virion_full = virion and e.get("tail")
    plasmid_mod = e.get("rep") or e.get("par") or e.get("phall", 0) >= thr["min_plasmid_hallmark"]
    conj_full = e.get("t4ss") or e.get("conjscan", 0) >= 1
    conj_mob = e.get("relaxase")
    vhall = e.get("vhall", 0)
    call, confident = genomad_call(e, thr["genomad_min_score"])
    gen_virus = call == "virus"
    gen_plasmid = call == "plasmid"
    cv = checkv or {}
    cv_viral = (cv.get("viral_genes", 0) or 0) > (cv.get("host_genes", 0) or 0) and (cv.get("viral_genes", 0) or 0) > 0
    vs2_viral = (vs2 == vs2) and (vs2 is not None) and (vs2 >= thr["vs2_min_score"])
    corrob = sum(bool(x) for x in (cv_viral, vs2_viral, (gen_virus and confident)))
    if virion:
        if plasmid_mod:
            conf = "strong" if (virion_full and (e.get("rep") or (gen_plasmid and confident))) else "provisional"
            return "phage_plasmid", conf, "R1 virion_module+plasmid_module", notes
        conf = "strong" if (virion_full or corrob >= 1) else "provisional"
        if not corrob:
            notes.append("virion module but no CheckV/VS2/geNomad corroboration")
        return "virus", conf, "R1 virion_module", notes
    if conj_full:
        return "ICE", ("strong" if (conj_mob or e.get("t4ss")) else "provisional"), "R2 conjugation_module", notes
    if plasmid_mod:
        conf = "strong" if (gen_plasmid and confident and (e.get("rep") or e.get("par"))) else "provisional"
        if not (gen_plasmid and confident):
            notes.append("plasmid genes; geNomad not confidently plasmid-dominant (score < %.2f)" % thr["genomad_min_score"])
        return "plasmid", conf, "R3 plasmid_module", notes
    if (gen_virus and confident and vhall >= thr["min_virus_hallmark"]) or corrob >= 2:
        notes.append("viral signal without complete virion module (divergent/partial)")
        return "virus", "provisional", "R4 genomad_virus_no_module", notes
    if conj_mob:
        notes.append("relaxase + integrase only; partial conjugation")
        return "ICE", "provisional", "R5 relaxase_only_mobilizable", notes
    if gen_plasmid and confident:
        notes.append("geNomad confidently plasmid-dominant but no plasmid gene module detected by keyword")
        return "plasmid", "provisional", "R6 genomad_plasmid_no_module", notes
    if (tiger_type or "").lower() in ("phage", "ice"):
        notes.append("no geNomad MGE module; TIGER typed %s (not overriding)" % tiger_type)
    return "other", ("strong" if e.get("n_genes", 0) >= 1 else "provisional"), "R7 no_mge_module", notes


# ============================================================= annotation fallback (opt-in only)
def classify_annotation(tiger_type, gene_texts, functional_tags=""):
    text = (" ; ".join(gene_texts) + " ; " + (functional_tags or "")).lower()
    capsid, term, portal, tail = has(text, CAPSID), has(text, TERM), has(text, PORTAL), has(text, TAIL)
    rep, par, relax, t4ss = has(text, REP), has(text, PAR), has(text, RELAX), has(text, T4SS)
    tiger = (tiger_type or "").lower()
    virion = capsid and (term or portal)
    if virion:
        if rep or par:
            return "phage_plasmid", "provisional", []
        return "virus", "provisional", ["annotation-based (no geNomad)"]
    if t4ss:
        return "ICE", "provisional", ["annotation-based"]
    if rep or par:
        return "plasmid", "provisional", ["annotation-based"]
    if relax:
        return "ICE", "provisional", ["annotation-based; relaxase only"]
    if tiger == "phage":
        return "virus", "provisional", ["TIGER typing only"]
    if tiger == "ice":
        return "ICE", "provisional", ["TIGER typing only"]
    return "other", "provisional", ["annotation-based"]


# ============================================================= build classification
def build_classification(calls, genomad_ev, key_of, checkv, vs2, genes, fallback, thr):
    """genomad_ev: {seq_name: evidence}; key_of: seq_name -> (acc, island). If genomad_ev
    empty and fallback, use annotation heuristic from island_genes cargo text."""
    # invert key_of so we can fetch evidence by (acc, island)
    ev_by_key = {}
    for sn, e in genomad_ev.items():
        k = key_of.get(sn)
        if k is None and "__" in sn:
            a, _, i = sn.partition("__")
            k = (a, i)
        if k:
            ev_by_key[k] = (sn, e)
    # cargo text per island for fallback / supplementary
    gtext = {}
    if genes is not None:
        cols = [c for c in ("product", "pfam", "annot", "category") if c in genes.columns]
        for _, r in genes.iterrows():
            k = (str(r.get("accession", "")), str(r.get("island_id", "")))
            gtext.setdefault(k, []).append(" ".join(str(r.get(c, "")) for c in cols))
    method = "geNomad" if genomad_ev else ("annotation_fallback" if fallback else "none")
    rows = []
    for _, r in calls.iterrows():
        k = (str(r.get("accession", "")), str(r.get("island_id", "")))
        tiger = r.get("type_class", r.get("type", ""))
        sn, e = ev_by_key.get(k, (None, None))
        if e is not None:
            klass, conf, rule, notes = classify_genomad(e, checkv.get(sn), vs2.get(sn), tiger, thr)
            mth = "geNomad"
        elif genomad_ev and not fallback:
            klass, conf, rule, notes, mth = ("other", "provisional", "R0 no_genomad_result",
                                             ["island sequence absent from the geNomad run"], "geNomad(no-result)")
            e = {}
        elif fallback:
            klass, conf, notes = classify_annotation(tiger, gtext.get(k, []), str(r.get("functional_tags", "")))
            rule, mth, e = "annotation_fallback", "annotation_fallback", {}
        else:
            klass, conf, rule, notes, mth = "unclassified", "", "none", ["no geNomad evidence"], "none"
            e = {}
        gcall, gconf = genomad_call(e, thr["genomad_min_score"]) if e else ("", False)
        rows.append({
            "accession": r.get("accession", ""), "island_id": r.get("island_id", ""),
            "genome": r.get("genome", ""), "replicon": r.get("replicon", ""),
            "length_bp": r.get("length_bp", ""), "mge_class": klass, "mge_confidence": conf,
            "decision_rule": rule, "classification_method": mth, "tiger_type": tiger,
            "genomad_call": gcall, "genomad_confident": (int(gconf) if e else ""),
            "source_class": r.get("source_class", r.get("source", "")),
            "site_class": r.get("site_class", ""), "site": r.get("site", ""),
            "virion_module": int(bool(e.get("capsid") and (e.get("terminase") or e.get("portal")))),
            "plasmid_module": int(bool(e.get("rep") or e.get("par") or e.get("phall", 0))),
            "conjugation": int(bool(e.get("t4ss") or e.get("conjscan", 0) or e.get("relaxase"))),
            "rep_gene": int(bool(e.get("rep"))), "par_gene": int(bool(e.get("par"))),
            "relaxase": int(bool(e.get("relaxase"))), "t4ss": int(bool(e.get("t4ss"))),
            "conjscan": e.get("conjscan", ""),
            "has_integrase": 1 if str(r.get("integrase", "")).strip() not in ("", "0", "nan", "NA")
            else (1 if str(r.get("n_integrase", "")).strip() not in ("", "0", "0.0", "nan", "NA") else 0),
            "n_genes": r.get("n_genes", ""), "n_cds": r.get("n_cds", ""),
            "virus_hallmark": e.get("vhall", ""), "plasmid_hallmark": e.get("phall", ""),
            "genomad_virus_score": _fmt(gfloat(e, "virus_score")) if e else "",
            "genomad_plasmid_score": _fmt(gfloat(e, "plasmid_score")) if e else "",
            "genomad_chromosome_score": _fmt(gfloat(e, "chromosome_score")) if e else "",
            "checkv_viral_genes": _fmt((checkv.get(sn) or {}).get("viral_genes")) if sn else "",
            "checkv_host_genes": _fmt((checkv.get(sn) or {}).get("host_genes")) if sn else "",
            "vs2_max_score": _fmt(vs2.get(sn)) if sn else "",
            "delta_GC": r.get("delta_GC", ""), "foreign": r.get("foreign", ""),
            "dinuc": r.get("dinuc", ""), "phage_score": r.get("phage_score", ""),
            "ice_score": r.get("ice_score", ""), "notes": "; ".join(notes),
        })
    return pd.DataFrame(rows), method


def _fmt(x):
    try:
        if x is None or x != x:
            return ""
        return ("%.4f" % float(x)).rstrip("0").rstrip(".")
    except (TypeError, ValueError):
        return ""


# ============================================================= analysis plots
def plot_class_composition(df, outdir):
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    classes = [c for c in CLASS_ORDER if c in set(df["mge_class"])] + \
              [c for c in df["mge_class"].unique() if c not in CLASS_ORDER]
    strong = [((df["mge_class"] == c) & (df["mge_confidence"] == "strong")).sum() for c in classes]
    prov = [((df["mge_class"] == c) & (df["mge_confidence"] != "strong")).sum() for c in classes]
    cols = [CLASS_COL.get(c, COL["grey"]) for c in classes]
    ax.bar(classes, strong, color=cols, label="strong")
    ax.bar(classes, prov, bottom=strong, color=cols, alpha=0.45, label="provisional")
    for i, c in enumerate(classes):
        ax.text(i, strong[i] + prov[i] + 0.3, str(strong[i] + prov[i]), ha="center", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Island MGE-class composition (geNomad)")
    ax.legend(); plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
    save(fig, outdir, "fig_01_class_composition")


def plot_genomad_scores(df, outdir):
    sc = df.copy()
    for c in ("genomad_virus_score", "genomad_plasmid_score", "genomad_chromosome_score"):
        sc[c] = pd.to_numeric(sc[c], errors="coerce")
    if sc[["genomad_virus_score", "genomad_plasmid_score", "genomad_chromosome_score"]].notna().sum().sum() < 3:
        return
    classes = [c for c in CLASS_ORDER if (sc["mge_class"] == c).any()]
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    for c in classes:
        sub = sc[sc["mge_class"] == c]
        ax.scatter(sub["genomad_plasmid_score"], sub["genomad_virus_score"], s=26,
                   color=CLASS_COL.get(c, COL["grey"]), edgecolor=COL["dark"], linewidth=0.3, label=c, alpha=0.8)
    ax.set_xlabel("geNomad plasmid score"); ax.set_ylabel("geNomad virus score")
    ax.set_title("geNomad calibrated scores by assigned class")
    ax.plot([0, 1], [0, 1], color=COL["grey"], lw=0.5, ls="--")
    ax.legend(fontsize=7)
    save(fig, outdir, "fig_02_genomad_scores")


def plot_size_ecdf_by_class(df, outdir):
    """ECDF of island length per MGE class — the full size distribution behind the box plot,
    so class size differences are visible across the whole range, not just at the median."""
    if px is None or "length_bp" not in df.columns:
        return
    L = pd.to_numeric(df["length_bp"], errors="coerce")
    classes = [c for c in CLASS_ORDER if (df["mge_class"] == c).any()]
    series = [L[df["mge_class"] == c].dropna().values for c in classes]
    if sum(len(s) for s in series) < 3:
        return
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    px.ecdf(ax, series, labels=classes, colors=[CLASS_COL.get(c, COL["grey"]) for c in classes])
    ax.set_xlabel("island length (bp)")
    ax.set_title("Island size distribution by MGE class (ECDF)")
    save(fig, outdir, "fig_16_size_ecdf_by_class")


def plot_score_decision_space(df, outdir):
    """geNomad plasmid vs virus score with the calibrated 0.7 cutoffs drawn, points coloured by
    assigned class and sized by length. Makes the MGE call visibly defensible: one can see which
    islands clear the virus/plasmid threshold versus sit in the chromosome-like corner."""
    if px is None:
        return
    sc = df.copy()
    for c in ("genomad_virus_score", "genomad_plasmid_score"):
        if c not in sc.columns:
            return
        sc[c] = pd.to_numeric(sc[c], errors="coerce")
    L = pd.to_numeric(sc["length_bp"], errors="coerce") if "length_bp" in sc.columns else pd.Series(index=sc.index, dtype=float)
    m = sc["genomad_virus_score"].notna() & sc["genomad_plasmid_score"].notna()
    if m.sum() < 3:
        return
    thr = 0.7
    rankpct = L.rank(pct=True).fillna(0.5)
    fig, ax = plt.subplots(figsize=(5.9, 4.5))
    ax.axhspan(thr, 1.02, color=CLASS_COL["virus"], alpha=0.05)
    ax.axvspan(thr, 1.02, color=CLASS_COL["plasmid"], alpha=0.05)
    for c in [c for c in CLASS_ORDER if (sc.loc[m, "mge_class"] == c).any()]:
        sel = m & (sc["mge_class"] == c)
        ax.scatter(sc.loc[sel, "genomad_plasmid_score"], sc.loc[sel, "genomad_virus_score"],
                   s=20 + 80 * rankpct[sel], color=CLASS_COL.get(c, COL["grey"]),
                   edgecolor=COL["dark"], linewidth=0.3, alpha=0.82, label="%s (n=%d)" % (c, int(sel.sum())))
    ax.axhline(thr, color=COL["dark"], ls="--", lw=0.8)
    ax.axvline(thr, color=COL["dark"], ls="--", lw=0.8)
    ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.02)
    ax.set_xlabel("geNomad plasmid score"); ax.set_ylabel("geNomad virus score")
    ax.set_title("MGE decision space (calibrated 0.7 cutoffs)\npoint size ∝ island length")
    ax.legend(fontsize=7, loc="upper right")
    save(fig, outdir, "fig_17_score_decision_space")


def plot_class_vs_tiger(df, outdir):
    if "tiger_type" not in df.columns:
        return
    ct = pd.crosstab(df["mge_class"], df["tiger_type"].replace("", "NA"))
    if ct.empty:
        return
    fig, ax = plt.subplots(figsize=(1.1 * ct.shape[1] + 2.5, 0.5 * ct.shape[0] + 2))
    im = ax.imshow(ct.values, aspect="auto", cmap="Blues")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index)
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            ax.text(j, i, int(ct.values[i, j]), ha="center", va="center",
                    color="white" if ct.values[i, j] > ct.values.max() / 2 else "black", fontsize=8)
    ax.set_xlabel("TIGER type"); ax.set_ylabel("geNomad MGE class")
    ax.set_title("geNomad class vs TIGER typing")
    save(fig, outdir, "fig_03_class_vs_tiger_type")


def grouped_box(ax, df, value, group, order, ylab, title):
    data = [pd.to_numeric(df.loc[df[group] == g, value], errors="coerce").dropna().values for g in order]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order, rotation=20, ha="right")
    for i, (patch, d) in enumerate(zip(bp["boxes"], data)):
        patch.set_facecolor(CLASS_COL.get(order[i], CYCLE[i % len(CYCLE)])); patch.set_alpha(0.6)
        if len(d):
            ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(d)), d, s=7, color=COL["dark"], alpha=0.5)
    for m in bp["medians"]:
        m.set_color(COL["dark"])
    ax.set_ylabel(ylab); ax.set_title(title)


def plot_size_by_class(df, outdir):
    df = df.copy(); df["length_bp"] = pd.to_numeric(df["length_bp"], errors="coerce")
    classes = [c for c in CLASS_ORDER if (df["mge_class"] == c).any()]
    if not classes or df["length_bp"].notna().sum() < 3:
        return
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    grouped_box(ax, df, "length_bp", "mge_class", classes, "island length (bp)", "Island size by MGE class")
    ax.set_yscale("log")
    save(fig, outdir, "fig_04_size_by_class")


def plot_cargo_by_class(cls, genes, outdir):
    if genes is None or "category" not in genes.columns:
        return
    g = genes.merge(cls[["accession", "island_id", "mge_class"]], on=["accession", "island_id"], how="inner")
    g = g[~g["category"].isin(["", "hypothetical", "other"])]
    if g.empty:
        return
    isl_class = cls.set_index(["accession", "island_id"])["mge_class"].to_dict()
    pres = {}
    for (acc, isl), sub in g.groupby(["accession", "island_id"]):
        c = isl_class.get((acc, isl))
        for cat in sub["category"].unique():
            pres.setdefault(cat, {}).setdefault(c, set()).add((acc, isl))
    classes = [c for c in CLASS_ORDER if (cls["mge_class"] == c).any()]
    csize = {c: max((cls["mge_class"] == c).sum(), 1) for c in classes}
    cats = sorted(pres)
    M = np.array([[len(pres[cat].get(c, set())) / csize[c] for c in classes] for cat in cats])
    if M.size == 0:
        return
    fig, ax = plt.subplots(figsize=(1.1 * len(classes) + 3, 0.34 * len(cats) + 1.8))
    im = ax.imshow(M, aspect="auto", cmap="magma", vmin=0)
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=20, ha="right")
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats, fontsize=7)
    fig.colorbar(im, ax=ax, label="fraction of islands")
    ax.set_title("Cargo functional categories by MGE class")
    save(fig, outdir, "fig_05_cargo_by_class")


def plot_integration_sites(df, outdir):
    if "site_class" in df.columns and df["site_class"].astype(str).str.len().gt(0).any():
        ct = pd.crosstab(df["mge_class"], df["site_class"].replace("", "NA"))
        prop = ct.div(ct.sum(axis=1), axis=0)
        fig, ax = plt.subplots(figsize=(5.2, 3.4))
        bottom = np.zeros(len(prop))
        for j, sc in enumerate(prop.columns):
            ax.bar(prop.index, prop[sc], bottom=bottom, label=str(sc), color=CYCLE[j % len(CYCLE)])
            bottom += prop[sc].values
        ax.set_ylabel("fraction"); ax.set_title("Integration-site type by MGE class")
        ax.legend(fontsize=7); plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
        save(fig, outdir, "fig_06a_site_type_by_class")
    sites = df.loc[df.get("site_class", "") == "tRNA/tmRNA", "site"] if "site_class" in df.columns else df.get("site")
    if sites is not None:
        vc = sites.replace("", np.nan).dropna().value_counts().head(15)
        if len(vc):
            fig, ax = plt.subplots(figsize=(5.5, 3.4))
            ax.barh(range(len(vc))[::-1], vc.values, color=COL["teal"])
            ax.set_yticks(range(len(vc))[::-1]); ax.set_yticklabels(vc.index, fontsize=7)
            ax.set_xlabel("islands"); ax.set_title("Top integration sites (att / tRNA)")
            save(fig, outdir, "fig_06b_integration_hotspots")


def plot_load_per_genome(cls, summary, outdir):
    n_per = cls.groupby("accession").size()
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.hist(n_per.values, bins=range(1, int(n_per.max()) + 2), align="left", color=COL["blue"], edgecolor=COL["dark"])
    ax.set_xlabel("islands per genome"); ax.set_ylabel("genomes"); ax.set_title("Island load per genome")
    save(fig, outdir, "fig_07a_load_per_genome")
    if summary is not None and "islands_per_Mb" in summary.columns:
        v = pd.to_numeric(summary["islands_per_Mb"], errors="coerce").dropna()
        if len(v) >= 3:
            fig, ax = plt.subplots(figsize=(5, 3.4))
            ax.hist(v.values, bins=12, color=COL["green"], edgecolor=COL["dark"])
            ax.set_xlabel("islands per Mb"); ax.set_ylabel("genomes"); ax.set_title("Island density (per Mb)")
            save(fig, outdir, "fig_07b_load_per_Mb")


def plot_replicon_context(cls, repl, outdir):
    if repl is None or "replicon_type" not in repl.columns:
        return
    rmap = repl.set_index(["accession", "replicon"])["replicon_type"].to_dict()
    cls = cls.copy()
    cls["replicon_type"] = [rmap.get((a, r), "NA") for a, r in zip(cls["accession"], cls["replicon"])]
    ct = pd.crosstab(cls["mge_class"], cls["replicon_type"])
    if ct.shape[1] < 1:
        return
    prop = ct.div(ct.sum(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    bottom = np.zeros(len(prop))
    for j, rt in enumerate(prop.columns):
        ax.bar(prop.index, prop[rt], bottom=bottom, label=str(rt), color=CYCLE[j % len(CYCLE)])
        bottom += prop[rt].values
    ax.set_ylabel("fraction"); ax.set_title("Replicon context (chromosome vs plasmid) by class")
    ax.legend(fontsize=7); plt.setp(ax.get_xticklabels(), rotation=15, ha="right")
    save(fig, outdir, "fig_08_replicon_context_by_class")


def plot_amelioration(df, outdir):
    cols = [c for c in ("delta_GC", "foreign", "dinuc") if c in df.columns and numc(df, c).notna().sum() >= 3]
    if not cols:
        return
    classes = [c for c in CLASS_ORDER if (df["mge_class"] == c).any()]
    fig, axes = plt.subplots(1, len(cols), figsize=(3.6 * len(cols), 3.4))
    for ax, c in zip(np.atleast_1d(axes), cols):
        grouped_box(ax, df, c, "mge_class", classes, c, c)
    fig.suptitle("Acquired-DNA signal (amelioration) by MGE class", fontweight="bold")
    save(fig, outdir, "fig_09_amelioration_by_class")


def plot_class_per_genome(cls, outdir, max_g=40):
    ct = pd.crosstab(cls["accession"], cls["mge_class"])
    classes = [c for c in CLASS_ORDER if c in ct.columns]
    ct = ct[classes] if classes else ct
    if len(ct) > max_g:
        ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index[:max_g]]
    fig, ax = plt.subplots(figsize=(max(5, 0.22 * len(ct) + 2), 3.8))
    bottom = np.zeros(len(ct))
    for c in (classes or ct.columns):
        ax.bar(range(len(ct)), ct[c].values, bottom=bottom, color=CLASS_COL.get(c, COL["grey"]), label=c)
        bottom += ct[c].values
    ax.set_xticks(range(len(ct))); ax.set_xticklabels(ct.index, rotation=90, fontsize=5)
    ax.set_ylabel("islands"); ax.set_title("MGE-class composition per genome%s" %
                                           (" (top %d)" % max_g if len(ct) == max_g else ""))
    ax.legend(fontsize=7, ncol=max(1, len(classes)))
    save(fig, outdir, "fig_10_class_per_genome")


def comparative(cls, meta, group_cols, outdir):
    cm = cls.merge(meta, on="accession", how="inner")
    if cm.empty:
        sys.stderr.write("  (no metadata overlap; skipping comparative)\n")
        return
    for factor in group_cols:
        if factor not in cm.columns or cm[factor].nunique() < 2:
            continue
        ct = pd.crosstab(cm["mge_class"], cm[factor])
        prop = ct.div(ct.sum(axis=0), axis=1)
        fig, ax = plt.subplots(figsize=(1.3 * ct.shape[1] + 2, 3.8))
        bottom = np.zeros(ct.shape[1])
        for c in [c for c in CLASS_ORDER if c in ct.index]:
            ax.bar(prop.columns, prop.loc[c], bottom=bottom, color=CLASS_COL[c], label=c)
            bottom += prop.loc[c].values
        ax.set_ylabel("proportion"); ax.set_title("MGE-class composition by %s" % factor)
        ax.legend(fontsize=7); plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
        save(fig, outdir, "fig_cmp_class_by_%s" % factor)
        if ss is not None:
            rows, pv = [], []
            for c in ct.index:
                for g in ct.columns:
                    a = ct.loc[c, g]; b = ct.loc[c].sum() - a
                    cc = ct[g].sum() - a; dd = ct.values.sum() - a - b - cc
                    try:
                        orr, p = ss.fisher_exact([[a, b], [cc, dd]])
                    except Exception:
                        orr, p = np.nan, np.nan
                    rows.append({"factor": factor, "mge_class": c, "group": g, "n_in_group": int(a),
                                 "odds_ratio": round(orr, 3) if orr == orr else "", "p": p}); pv.append(p)
            q = bh_fdr([x for x in pv if x == x]); qi = 0
            for r in rows:
                if r["p"] == r["p"]:
                    r["q_BH"] = q[qi]; qi += 1
            write_tsv(pd.DataFrame(rows), outdir, "cmp_class_enrichment_by_%s" % factor)
        per = cls.groupby("accession").size().rename("n_islands").reset_index().merge(meta, on="accession", how="inner")
        if factor in per.columns and per[factor].nunique() >= 2:
            order = sorted(per[factor].dropna().unique())
            fig, ax = plt.subplots(figsize=(1.1 * len(order) + 2, 3.4))
            grouped_box(ax, per, "n_islands", factor, order, "islands per genome", "Island load by %s" % factor)
            if ss is not None:
                groups = [per.loc[per[factor] == g, "n_islands"].values for g in order if (per[factor] == g).sum() >= 1]
                try:
                    kp = ss.kruskal(*groups).pvalue if len(groups) >= 2 else np.nan
                    ax.set_title("Island load by %s (KW p=%.3g)" % (factor, kp))
                except Exception:
                    pass
            save(fig, outdir, "fig_cmp_load_by_%s" % factor)


# ============================================================= FASTA export
def read_island_seqs(path):
    """island_sequences.fna -> {(accession, island_id): sequence}."""
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    a, _, i = name.partition("__")
                    seqs[(a, i if i else name)] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        a, _, i = name.partition("__")
        seqs[(a, i if i else name)] = "".join(buf)
    return seqs


def export_class_fasta(cls, seqs, outdir):
    sub = os.path.join(outdir, "sequences")
    os.makedirs(sub, exist_ok=True)
    by_class = {}
    for _, r in cls.iterrows():
        by_class.setdefault(r["mge_class"], []).append((r["accession"], r["island_id"]))
    for klass, keys in by_class.items():
        path = os.path.join(sub, "islands_%s.fna" % klass)
        n = 0
        with open(path, "w") as fh:
            for (acc, isl) in keys:
                s = seqs.get((acc, isl))
                if s:
                    fh.write(">%s__%s mge_class=%s\n%s\n" % (acc, isl, klass, s))
                    n += 1
        tag = "  <- requested" if klass == "plasmid" else ""
        print("  fasta: sequences/islands_%s.fna (%d seqs)%s" % (klass, n, tag))


# ============================================================= Rep-family typing (plasmid islands)
# word-boundary patterns so short Rep names don't match substrings of "replication"/"repeat"
REP_FAMILIES = [
    ("Rep_1 (PF01446)", [r"rep_1", r"pf01446"]),
    ("Rep_2 (PF01719)", [r"rep_2", r"pf01719"]),
    ("Rep_3 (PF01051)", [r"rep_3", r"pf01051"]),
    ("RepA", [r"\brepa\b"]),
    ("RepB", [r"\brepb\b"]),
    ("RepC", [r"\brepc\b"]),
    ("RepE", [r"\brepe\b"]),
    ("RCR replicase (Rep_trans)", [r"rep_trans", r"rolling.circle", r"replication-associated"]),
    ("Replication initiator", [r"replication initiat", r"initiator rep"]),
    ("Primase/Replicase", [r"\bprimase\b", r"\breplicase\b"]),
    ("DnaA-like (theta)", [r"dnaa-like", r"\bdnaa\b"]),
]


def rep_family(text):
    t = (text or "").lower()
    for name, pats in REP_FAMILIES:
        if any(re.search(p, t) for p in pats):
            return name
    if re.search(r"\brep\b", t) and ("plasmid" in t or "replicat" in t):
        return "other Rep"
    return None


def mobility_class(relaxase, t4ss):
    if relaxase and t4ss:
        return "conjugative (relaxase+T4SS)"
    if relaxase:
        return "mobilizable (relaxase only)"
    return "non-mobilizable"


# Independent layers of evidence supporting a plasmid call (tallied into plasmid_evidence).
# genomad_plasmid and replication are partially correlated (geNomad's plasmid score is
# itself partly driven by Rep/hallmark genes) — documented in classification_criteria.md.
def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def _truthy(x):
    return str(x) in ("1", "1.0", "True", "true") or x is True or x == 1


def plasmid_evidence_layers(row, ame_dgc):
    """Return (score, [layer names], tier) for one plasmid island row."""
    flags = []
    if str(row.get("genomad_call", "")) == "plasmid" and _truthy(row.get("genomad_confident", "")):
        flags.append("genomad_plasmid_score")
    ph = _num(row.get("plasmid_hallmark", ""))
    if _truthy(row.get("rep_gene", "")) or (ph == ph and ph > 0):
        flags.append("replication_gene")
    if _truthy(row.get("par_gene", "")):
        flags.append("partition_gene")
    if _truthy(row.get("relaxase", "")):
        flags.append("mobilization_relaxase")
    # Host-chromosome GC offset (|delta_GC|) is deliberately NOT counted as plasmid evidence:
    # plasmids generally track their host's GC, so a GC offset does not indicate plasmid identity
    # (if anything it signals recent foreign origin). ame_dgc is kept for signature/CLI
    # compatibility but is unused.
    score = len(flags)
    tier = ("strong (>=3 layers)" if score >= 3 else "moderate (2)" if score == 2
            else "weak (1)" if score == 1 else "minimal (0)")
    return score, flags, tier


def add_plasmid_evidence(cls, ame_dgc):
    scores, lists, tiers = [], [], []
    for _, row in cls.iterrows():
        if row.get("mge_class") == "plasmid":
            s, f, t = plasmid_evidence_layers(row, ame_dgc)
            scores.append(s); lists.append(";".join(f)); tiers.append(t)
        else:
            scores.append(""); lists.append(""); tiers.append("")
    cls = cls.copy()
    cls["plasmid_evidence_score"] = scores
    cls["plasmid_evidence"] = lists
    cls["plasmid_evidence_tier"] = tiers
    return cls


def ice_completeness(has_integrase, t4ss, relaxase):
    if t4ss and relaxase:
        return "complete ICE (integrase+T4SS+relaxase)"
    if t4ss and not relaxase:
        return "MPF-only (T4SS, no relaxase)"
    if relaxase and not t4ss:
        return "mobilizable-like (relaxase, no T4SS)"
    return "integrase-only / uncertain"


def ice_evidence_layers(row, ame_dgc):
    """Return (score, [layer names], tier) for one ICE island row."""
    flags = []
    if _truthy(row.get("t4ss", "")):
        flags.append("conjugation_T4SS")
    if _truthy(row.get("relaxase", "")):
        flags.append("relaxase_MOB")
    cj = _num(row.get("conjscan", ""))
    if cj == cj and cj > 0:
        flags.append("conjscan_system")
    if _truthy(row.get("has_integrase", "")):
        flags.append("integrase")
    # GC offset is not counted as ICE evidence either (same rationale as for plasmids:
    # integrated elements track host GC, so a GC offset is not evidence of element identity).
    score = len(flags)
    tier = ("strong (>=3 layers)" if score >= 3 else "moderate (2)" if score == 2
            else "weak (1)" if score == 1 else "minimal (0)")
    return score, flags, tier


def add_ice_evidence(cls, ame_dgc):
    scores, lists, tiers, comp = [], [], [], []
    for _, row in cls.iterrows():
        if row.get("mge_class") == "ICE":
            s, f, t = ice_evidence_layers(row, ame_dgc)
            scores.append(s); lists.append(";".join(f)); tiers.append(t)
            comp.append(ice_completeness(_truthy(row.get("has_integrase", "")),
                                         _truthy(row.get("t4ss", "")), _truthy(row.get("relaxase", ""))))
        else:
            scores.append(""); lists.append(""); tiers.append(""); comp.append("")
    cls = cls.copy()
    cls["ice_evidence_score"] = scores
    cls["ice_evidence"] = lists
    cls["ice_evidence_tier"] = tiers
    cls["ice_completeness"] = comp
    return cls


# ============================================================= general insight plots
def _island_cargo_sets(cls, genes):
    """{(acc,island): set(categories)} for islands present in cls, from island_genes."""
    keep = set(zip(cls["accession"], cls["island_id"]))
    out = {}
    if genes is None or "category" not in genes.columns:
        return out
    for _, r in genes.iterrows():
        k = (str(r.get("accession", "")), str(r.get("island_id", "")))
        if k in keep:
            cat = str(r.get("category", ""))
            if cat and cat not in ("hypothetical", "other", "nan"):
                out.setdefault(k, set()).add(cat)
    return out


def plot_cargo_enrichment(cls, genes, outdir):
    cargo = _island_cargo_sets(cls, genes)
    if not cargo:
        return
    isl_class = cls.set_index(["accession", "island_id"])["mge_class"].to_dict()
    classes = [c for c in CLASS_ORDER if (cls["mge_class"] == c).any()]
    cats = sorted({c for s in cargo.values() for c in s})
    cats = [c for c in cats if sum(1 for s in cargo.values() if c in s) >= 3]
    if not cats or len(classes) < 2 or ss is None:
        return
    allkeys = list(isl_class)
    OR = np.full((len(cats), len(classes)), np.nan)
    pv = []
    idx = []
    for ci, cat in enumerate(cats):
        for kj, klass in enumerate(classes):
            a = sum(1 for k in allkeys if isl_class[k] == klass and cat in cargo.get(k, set()))
            b = sum(1 for k in allkeys if isl_class[k] == klass) - a
            c = sum(1 for k in allkeys if isl_class[k] != klass and cat in cargo.get(k, set()))
            d = sum(1 for k in allkeys if isl_class[k] != klass) - c
            try:
                orr, p = ss.fisher_exact([[a, b], [c, d]])
            except Exception:
                orr, p = np.nan, np.nan
            OR[ci, kj] = np.log2(orr) if (orr and orr == orr and orr > 0) else (np.nan if orr != orr else -3)
            pv.append(p); idx.append((ci, kj))
    q = bh_fdr([x for x in pv if x == x])
    qmat = np.full((len(cats), len(classes)), np.nan); qi = 0
    for (ci, kj), p in zip(idx, pv):
        if p == p:
            qmat[ci, kj] = q[qi]; qi += 1
    fig, ax = plt.subplots(figsize=(1.2 * len(classes) + 3, 0.36 * len(cats) + 2))
    vmax = np.nanmax(np.abs(OR)) if np.isfinite(OR).any() else 1
    im = ax.imshow(OR, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=20, ha="right")
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats, fontsize=7)
    for ci in range(len(cats)):
        for kj in range(len(classes)):
            if qmat[ci, kj] == qmat[ci, kj] and qmat[ci, kj] < 0.05:
                ax.text(kj, ci, "*", ha="center", va="center", fontsize=11, color="black")
    fig.colorbar(im, ax=ax, label="log2 odds ratio (enriched →)")
    ax.set_title("Cargo enrichment by MGE class (Fisher, * = q<0.05)")
    save(fig, outdir, "fig_11_cargo_enrichment_by_class")


def plot_length_spectrum(cls, outdir):
    d = cls.copy(); d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")
    d = d.dropna(subset=["length_bp"])
    if len(d) < 5:
        return
    classes = [c for c in CLASS_ORDER if (d["mge_class"] == c).any()]
    bins = np.logspace(np.log10(max(d["length_bp"].min(), 100)), np.log10(d["length_bp"].max() + 1), 25)
    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    for c in classes:
        v = d.loc[d["mge_class"] == c, "length_bp"]
        ax.hist(v, bins=bins, histtype="step", linewidth=1.6, color=CLASS_COL.get(c, COL["grey"]), label=c)
    ax.set_xscale("log"); ax.set_xlabel("island length (bp)"); ax.set_ylabel("islands")
    ax.set_title("Island length spectrum by MGE class"); ax.legend(fontsize=7)
    save(fig, outdir, "fig_12_length_spectrum")


def plot_coding_density(cls, outdir):
    d = cls.copy()
    d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")
    d["n_cds"] = pd.to_numeric(d.get("n_cds", np.nan), errors="coerce")
    if d["n_cds"].isna().all():
        d["n_cds"] = pd.to_numeric(d.get("n_genes", np.nan), errors="coerce")
    d = d.dropna(subset=["length_bp", "n_cds"])
    if len(d) < 5:
        return
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    for c in [c for c in CLASS_ORDER if (d["mge_class"] == c).any()]:
        sub = d[d["mge_class"] == c]
        ax.scatter(sub["length_bp"] / 1000, sub["n_cds"], s=22, color=CLASS_COL.get(c, COL["grey"]),
                   edgecolor=COL["dark"], linewidth=0.3, alpha=0.8, label=c)
    ax.set_xlabel("island length (kb)"); ax.set_ylabel("predicted genes (CDS)")
    ax.set_title("Coding content vs island size"); ax.legend(fontsize=7)
    save(fig, outdir, "fig_13_coding_density")


def plot_site_class_heatmap(cls, outdir):
    if "site_class" not in cls.columns or "site" not in cls.columns:
        return
    d = cls[cls["site_class"].astype(str) == "tRNA/tmRNA"]
    if d.empty:
        return
    top = d["site"].replace("", np.nan).dropna().value_counts().head(15).index
    d = d[d["site"].isin(top)]
    ct = pd.crosstab(d["site"], d["mge_class"])
    classes = [c for c in CLASS_ORDER if c in ct.columns]
    ct = ct[classes] if classes else ct
    if ct.empty:
        return
    fig, ax = plt.subplots(figsize=(1.2 * ct.shape[1] + 2.5, 0.32 * ct.shape[0] + 1.8))
    im = ax.imshow(ct.values, aspect="auto", cmap="viridis")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index, fontsize=7)
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            if ct.values[i, j]:
                ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=7,
                        color="white" if ct.values[i, j] < ct.values.max() / 2 else "black")
    fig.colorbar(im, ax=ax, label="islands")
    ax.set_title("tRNA integration-site usage by class")
    save(fig, outdir, "fig_14_trna_site_by_class")


def plot_cargo_cooccurrence(cls, genes, outdir):
    cargo = _island_cargo_sets(cls, genes)
    if not cargo:
        return
    from collections import Counter
    freq = Counter(c for s in cargo.values() for c in s)
    cats = [c for c, _n in freq.most_common(12)]
    if len(cats) < 3:
        return
    M = np.zeros((len(cats), len(cats)))
    for s in cargo.values():
        present = [c for c in cats if c in s]
        for i in range(len(present)):
            for j in range(len(present)):
                M[cats.index(present[i]), cats.index(present[j])] += 1
    fig, ax = plt.subplots(figsize=(0.5 * len(cats) + 3, 0.5 * len(cats) + 2.5))
    im = ax.imshow(M, cmap="magma")
    ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats, fontsize=7)
    fig.colorbar(im, ax=ax, label="islands carrying both")
    ax.set_title("Cargo category co-occurrence within islands")
    save(fig, outdir, "fig_15_cargo_cooccurrence")


# ============================================================= plasmid-island analyses
def plasmid_analyses(cls, genes, meta, gcols, outdir):
    pls = cls[cls["mge_class"] == "plasmid"].copy()
    if pls.empty:
        sys.stderr.write("  (no plasmid-class islands; skipping plasmid analyses)\n")
        return
    keys = set(zip(pls["accession"], pls["island_id"]))
    # cargo text + categories per plasmid island
    rep_of = {}
    cats_of = {}
    if genes is not None:
        tcols = [c for c in ("product", "pfam", "annot") if c in genes.columns]
        for _, r in genes.iterrows():
            k = (str(r.get("accession", "")), str(r.get("island_id", "")))
            if k not in keys:
                continue
            txt = " ".join(str(r.get(c, "")) for c in tcols)
            fam = rep_family(txt)
            if fam and k not in rep_of:
                rep_of[k] = fam
            cat = str(r.get("category", ""))
            if cat and cat not in ("hypothetical", "other", "nan"):
                cats_of.setdefault(k, set()).add(cat)
    pls["mobility"] = [mobility_class(int(r), int(t)) for r, t in zip(pls["relaxase"], pls["t4ss"])]
    pls["rep_family"] = [rep_of.get((a, i), "no Rep gene detected") for a, i in zip(pls["accession"], pls["island_id"])]
    pls["cargo_categories"] = [";".join(sorted(cats_of.get((a, i), []))) for a, i in zip(pls["accession"], pls["island_id"])]
    cols = ["accession", "island_id", "length_bp", "mge_confidence",
            "plasmid_evidence_score", "plasmid_evidence_tier", "plasmid_evidence",
            "mobility", "rep_family", "genomad_plasmid_score", "genomad_chromosome_score",
            "delta_GC", "foreign", "cargo_categories"]
    write_tsv(pls[[c for c in cols if c in pls.columns]], outdir, "plasmid_islands_summary")
    print("  plasmid islands: %d" % len(pls))

    # 1. mobility
    mc = pls["mobility"].value_counts()
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    order = ["conjugative (relaxase+T4SS)", "mobilizable (relaxase only)", "non-mobilizable"]
    order = [o for o in order if o in mc.index] + [o for o in mc.index if o not in order]
    ax.bar(range(len(order)), [mc[o] for o in order],
           color=[COL["orange"], COL["yellow"], COL["grey"]][:len(order)], edgecolor=COL["dark"])
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=18, ha="right", fontsize=8)
    ax.set_ylabel("plasmid islands"); ax.set_title("Mobility of plasmid islands")
    for i, o in enumerate(order):
        ax.text(i, mc[o] + 0.1, str(mc[o]), ha="center", fontsize=8)
    save(fig, outdir, "fig_plasmid_01_mobility")

    # 2. Rep families
    rf = pls["rep_family"].value_counts()
    if len(rf):
        fig, ax = plt.subplots(figsize=(5.6, 0.35 * len(rf) + 1.6))
        ax.barh(range(len(rf))[::-1], rf.values, color=COL["blue"], edgecolor=COL["dark"])
        ax.set_yticks(range(len(rf))[::-1]); ax.set_yticklabels(rf.index, fontsize=7)
        ax.set_xlabel("plasmid islands"); ax.set_title("Replication (Rep) family composition")
        save(fig, outdir, "fig_plasmid_02_rep_families")

    # 3. plasmid cargo + enrichment vs non-plasmid (Fisher + FDR)
    cargo_all = _island_cargo_sets(cls, genes)
    if cargo_all and ss is not None:
        plkeys = keys
        nonkeys = [k for k in cargo_all if k not in plkeys]
        cats = sorted({c for s in cargo_all.values() for c in s})
        rows, pv = [], []
        for cat in cats:
            a = sum(1 for k in plkeys if cat in cargo_all.get(k, set()))
            b = len(plkeys) - a
            c = sum(1 for k in nonkeys if cat in cargo_all.get(k, set()))
            d = len(nonkeys) - c
            if a + c < 3:
                continue
            try:
                orr, p = ss.fisher_exact([[a, b], [c, d]])
            except Exception:
                orr, p = np.nan, np.nan
            rows.append({"category": cat, "plasmid_islands_with": a, "plasmid_islands_total": len(plkeys),
                         "other_islands_with": c, "odds_ratio": round(orr, 3) if orr == orr else "", "p": p})
            pv.append(p)
        if rows:
            q = bh_fdr(pv)
            for r, qq in zip(rows, q):
                r["q_BH"] = qq
            er = pd.DataFrame(rows).sort_values("p")
            write_tsv(er, outdir, "plasmid_cargo_enrichment")
            top = er.head(12)
            fig, ax = plt.subplots(figsize=(5.6, 0.4 * len(top) + 1.6))
            frac = top["plasmid_islands_with"] / max(len(plkeys), 1)
            cols_b = [COL["red"] if (qq == qq and qq < 0.05) else COL["blue"] for qq in top["q_BH"]]
            ax.barh(range(len(top))[::-1], frac.values, color=cols_b, edgecolor=COL["dark"])
            ax.set_yticks(range(len(top))[::-1]); ax.set_yticklabels(top["category"], fontsize=7)
            ax.set_xlabel("fraction of plasmid islands"); ax.set_title("Plasmid-island cargo (red = enriched vs other islands, q<0.05)")
            save(fig, outdir, "fig_plasmid_03_cargo")

    # 4. size + amelioration
    pls["length_bp"] = pd.to_numeric(pls["length_bp"], errors="coerce")
    pls["delta_GC"] = pd.to_numeric(pls.get("delta_GC", np.nan), errors="coerce")
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    axes[0].hist(pls["length_bp"].dropna() / 1000, bins=15, color=COL["blue"], edgecolor=COL["dark"])
    axes[0].set_xlabel("plasmid-island length (kb)"); axes[0].set_ylabel("islands"); axes[0].set_title("Size distribution")
    if pls["delta_GC"].notna().sum() >= 3:
        m = pls["length_bp"].notna() & pls["delta_GC"].notna()
        axes[1].scatter(pls.loc[m, "length_bp"] / 1000, pls.loc[m, "delta_GC"], s=20, color=COL["purple"], edgecolor=COL["dark"], linewidth=0.3)
        axes[1].axhline(0, color=COL["grey"], lw=0.6)
        axes[1].set_xlabel("length (kb)"); axes[1].set_ylabel("ΔGC (island − host)"); axes[1].set_title("Amelioration vs size")
    else:
        axes[1].axis("off")
    fig.suptitle("Plasmid-island size and acquired-DNA signal", fontweight="bold")
    save(fig, outdir, "fig_plasmid_04_size_amelioration")

    # 5. geNomad plasmid vs chromosome score
    pv_ = pd.to_numeric(pls.get("genomad_plasmid_score", np.nan), errors="coerce")
    cv_ = pd.to_numeric(pls.get("genomad_chromosome_score", np.nan), errors="coerce")
    if pv_.notna().sum() >= 3:
        fig, ax = plt.subplots(figsize=(4.6, 3.6))
        ax.scatter(pv_, cv_, s=24, color=COL["blue"], edgecolor=COL["dark"], linewidth=0.3)
        ax.plot([0, 1], [0, 1], color=COL["grey"], lw=0.6, ls="--")
        ax.set_xlabel("geNomad plasmid score"); ax.set_ylabel("geNomad chromosome score")
        ax.set_title("Plasmid islands: plasmid vs chromosome score")
        save(fig, outdir, "fig_plasmid_05_genomad_score")

    # 6. integration sites of plasmid islands
    psite = pls.loc[pls.get("site_class", "") == "tRNA/tmRNA", "site"] if "site_class" in pls.columns else None
    if psite is not None:
        vc = psite.replace("", np.nan).dropna().value_counts().head(12)
        if len(vc):
            fig, ax = plt.subplots(figsize=(5.2, 0.34 * len(vc) + 1.6))
            ax.barh(range(len(vc))[::-1], vc.values, color=COL["teal"], edgecolor=COL["dark"])
            ax.set_yticks(range(len(vc))[::-1]); ax.set_yticklabels(vc.index, fontsize=7)
            ax.set_xlabel("plasmid islands"); ax.set_title("Integration sites used by plasmid islands")
            save(fig, outdir, "fig_plasmid_06_integration_sites")

    # 7. plasmid-island load by group
    if meta is not None and gcols:
        per_all = cls.groupby("accession").size().rename("n_islands")
        per_pl = pls.groupby("accession").size().rename("n_plasmid_islands")
        pm = pd.concat([per_all, per_pl], axis=1).fillna(0).reset_index().merge(meta, on="accession", how="inner")
        for factor in gcols:
            if factor not in pm.columns or pm[factor].nunique() < 2:
                continue
            order = sorted(pm[factor].dropna().unique())
            fig, ax = plt.subplots(figsize=(1.1 * len(order) + 2, 3.4))
            grouped_box(ax, pm, "n_plasmid_islands", factor, order, "plasmid islands / genome",
                        "Plasmid-island load by %s" % factor)
            if ss is not None:
                grps = [pm.loc[pm[factor] == g, "n_plasmid_islands"].values for g in order if (pm[factor] == g).sum() >= 1]
                try:
                    kp = ss.kruskal(*grps).pvalue if len(grps) >= 2 else np.nan
                    ax.set_title("Plasmid-island load by %s (KW p=%.3g)" % (factor, kp))
                except Exception:
                    pass
            save(fig, outdir, "fig_plasmid_07_load_by_%s" % factor)
    _plasmid_diversity_plots(pls, cls, meta, gcols, outdir)


def _plasmid_diversity_plots(pls, cls, meta, gcols, outdir):
    """Diversity + distribution figures for plasmid islands (incl. the evidence tally)."""
    from collections import Counter
    # 8. evidence depth + per-layer support (visualizes the plasmid_evidence column)
    try:
        sc = pd.to_numeric(pls.get("plasmid_evidence_score", pd.Series(dtype=float)), errors="coerce").dropna().astype(int)
        if len(sc):
            counts = Counter(sc); xs = list(range(0, max(counts) + 1))
            tcol = {0: "#DDDDDD", 1: COL["grey"], 2: COL["yellow"], 3: COL["green"], 4: COL["teal"], 5: COL["blue"]}
            fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
            axes[0].bar(xs, [counts.get(x, 0) for x in xs], color=[tcol.get(x, COL["blue"]) for x in xs], edgecolor=COL["dark"])
            for x in xs:
                axes[0].text(x, counts.get(x, 0) + 0.05, str(counts.get(x, 0)), ha="center", fontsize=8)
            axes[0].set_xticks(xs); axes[0].set_xlabel("supporting evidence layers")
            axes[0].set_ylabel("plasmid islands"); axes[0].set_title("Evidence depth per plasmid island")
            lc = Counter()
            for s in pls.get("plasmid_evidence", pd.Series(dtype=str)).fillna(""):
                for lay in str(s).split(";"):
                    if lay:
                        lc[lay] += 1
            if lc:
                labs = sorted(lc, key=lambda k: -lc[k]); vals = [lc[k] for k in labs]
                axes[1].barh(range(len(labs))[::-1], vals, color=COL["blue"], edgecolor=COL["dark"])
                axes[1].set_yticks(range(len(labs))[::-1]); axes[1].set_yticklabels(labs, fontsize=7)
                axes[1].set_xlabel("plasmid islands"); axes[1].set_title("Support by evidence layer")
            else:
                axes[1].axis("off")
            fig.suptitle("Plasmid-island classification evidence", fontweight="bold")
            save(fig, outdir, "fig_plasmid_08_evidence")
    except Exception as ex:
        sys.stderr.write("  plasmid fig_08 skipped: %s\n" % ex)
    # 9. rep family x mobility (replication+mobility diversity)
    try:
        ct = pd.crosstab(pls["rep_family"], pls["mobility"])
        if ct.size:
            fig, ax = plt.subplots(figsize=(1.5 * ct.shape[1] + 2.5, 0.42 * ct.shape[0] + 2))
            im = ax.imshow(ct.values, aspect="auto", cmap="Blues")
            ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=18, ha="right", fontsize=7)
            ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index, fontsize=7)
            for i in range(ct.shape[0]):
                for j in range(ct.shape[1]):
                    if ct.values[i, j]:
                        ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=7,
                                color="white" if ct.values[i, j] > ct.values.max() / 2 else "black")
            fig.colorbar(im, ax=ax, label="plasmid islands")
            ax.set_title("Plasmid replication family × mobility")
            save(fig, outdir, "fig_plasmid_09_repfamily_mobility")
    except Exception as ex:
        sys.stderr.write("  plasmid fig_09 skipped: %s\n" % ex)
    # 10. prevalence across genomes
    try:
        per = pls.groupby("accession").size()
        total = cls["accession"].nunique(); carrying = int((per > 0).sum())
        fig, ax = plt.subplots(figsize=(5, 3.4))
        mx = int(per.max())
        ax.hist(per.values, bins=range(1, mx + 2), align="left", color=COL["blue"], edgecolor=COL["dark"])
        ax.set_xlabel("plasmid islands per carrying genome"); ax.set_ylabel("genomes")
        ax.set_title("Prevalence: %d/%d genomes carry >=1 plasmid island (%.0f%%)"
                     % (carrying, total, 100 * carrying / max(total, 1)))
        save(fig, outdir, "fig_plasmid_10_prevalence")
    except Exception as ex:
        sys.stderr.write("  plasmid fig_10 skipped: %s\n" % ex)
    # 11. mobility composition by group
    if meta is not None and gcols:
        try:
            pm = pls.merge(meta, on="accession", how="inner")
            for factor in gcols:
                if factor not in pm.columns or pm[factor].nunique() < 2:
                    continue
                ct = pd.crosstab(pm["mobility"], pm[factor]); prop = ct.div(ct.sum(axis=0), axis=1)
                fig, ax = plt.subplots(figsize=(1.3 * ct.shape[1] + 2, 3.6))
                bottom = np.zeros(ct.shape[1])
                for k, mob in enumerate(prop.index):
                    ax.bar(prop.columns, prop.loc[mob], bottom=bottom, label=str(mob), color=CYCLE[k % len(CYCLE)])
                    bottom += prop.loc[mob].values
                ax.set_ylabel("proportion"); ax.set_title("Plasmid mobility by %s" % factor); ax.legend(fontsize=7)
                plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
                save(fig, outdir, "fig_plasmid_11_mobility_by_%s" % factor)
        except Exception as ex:
            sys.stderr.write("  plasmid fig_11 skipped: %s\n" % ex)
    # 12. cargo functional richness per plasmid island
    try:
        rich = [len([x for x in str(c).split(";") if x]) for c in pls.get("cargo_categories", pd.Series(dtype=str)).fillna("")]
        if any(rich):
            fig, ax = plt.subplots(figsize=(5, 3.4))
            ax.hist(rich, bins=range(0, max(rich) + 2), align="left", color=COL["purple"], edgecolor=COL["dark"])
            ax.set_xlabel("distinct cargo categories per plasmid island"); ax.set_ylabel("plasmid islands")
            ax.set_title("Cargo functional diversity of plasmid islands")
            save(fig, outdir, "fig_plasmid_12_cargo_richness")
    except Exception as ex:
        sys.stderr.write("  plasmid fig_12 skipped: %s\n" % ex)


# ============================================================= ICE-island analyses
def ice_analyses(cls, genes, meta, gcols, outdir):
    ice = cls[cls["mge_class"] == "ICE"].copy()
    if ice.empty:
        sys.stderr.write("  (no ICE-class islands; skipping ICE analyses)\n")
        return
    keys = set(zip(ice["accession"], ice["island_id"]))
    cats_of = {}
    if genes is not None and "category" in genes.columns:
        for _, r in genes.iterrows():
            k = (str(r.get("accession", "")), str(r.get("island_id", "")))
            if k in keys:
                cat = str(r.get("category", ""))
                if cat and cat not in ("hypothetical", "other", "nan"):
                    cats_of.setdefault(k, set()).add(cat)
    ice["cargo_categories"] = [";".join(sorted(cats_of.get((a, i), []))) for a, i in zip(ice["accession"], ice["island_id"])]
    cols = ["accession", "island_id", "length_bp", "mge_confidence", "ice_evidence_score",
            "ice_evidence_tier", "ice_evidence", "ice_completeness", "conjscan",
            "genomad_chromosome_score", "genomad_plasmid_score", "delta_GC", "foreign", "cargo_categories"]
    write_tsv(ice[[c for c in cols if c in ice.columns]], outdir, "ice_islands_summary")
    print("  ICE islands: %d" % len(ice))

    # 1. conjugation-system completeness
    comp = ice["ice_completeness"].value_counts()
    order = ["complete ICE (integrase+T4SS+relaxase)", "MPF-only (T4SS, no relaxase)",
             "mobilizable-like (relaxase, no T4SS)", "integrase-only / uncertain"]
    order = [o for o in order if o in comp.index] + [o for o in comp.index if o not in order]
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.bar(range(len(order)), [comp[o] for o in order],
           color=[COL["orange"], COL["yellow"], COL["cyan"], COL["grey"]][:len(order)], edgecolor=COL["dark"])
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=18, ha="right", fontsize=7)
    ax.set_ylabel("ICE islands"); ax.set_title("ICE conjugation-system completeness")
    for i, o in enumerate(order):
        ax.text(i, comp[o] + 0.05, str(comp[o]), ha="center", fontsize=8)
    save(fig, outdir, "fig_ice_01_completeness")

    # 2. conjugation components present
    fracs = {}
    for lab, col in (("integrase", "has_integrase"), ("T4SS/MPF", "t4ss"), ("relaxase/MOB", "relaxase"), ("geNomad conjscan", "conjscan")):
        fracs[lab] = float((pd.to_numeric(ice[col], errors="coerce").fillna(0) > 0).mean()) if col in ice.columns else 0.0
    fig, ax = plt.subplots(figsize=(5, 3.4))
    labs = list(fracs)
    ax.bar(range(len(labs)), [fracs[l] for l in labs], color=COL["blue"], edgecolor=COL["dark"])
    ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=20, ha="right", fontsize=8)
    ax.set_ylim(0, 1); ax.set_ylabel("fraction of ICE islands"); ax.set_title("ICE conjugation components")
    save(fig, outdir, "fig_ice_02_conjugation_components")

    # 3. ICE cargo + enrichment vs other islands (Fisher + FDR)
    cargo_all = _island_cargo_sets(cls, genes)
    if cargo_all and ss is not None:
        nonkeys = [k for k in cargo_all if k not in keys]
        cats = sorted({c for s in cargo_all.values() for c in s})
        rows, pv = [], []
        for cat in cats:
            a = sum(1 for k in keys if cat in cargo_all.get(k, set())); b = len(keys) - a
            c = sum(1 for k in nonkeys if cat in cargo_all.get(k, set())); d = len(nonkeys) - c
            if a + c < 3:
                continue
            try:
                orr, p = ss.fisher_exact([[a, b], [c, d]])
            except Exception:
                orr, p = np.nan, np.nan
            rows.append({"category": cat, "ice_islands_with": a, "ice_islands_total": len(keys),
                         "other_islands_with": c, "odds_ratio": round(orr, 3) if orr == orr else "", "p": p})
            pv.append(p)
        if rows:
            q = bh_fdr(pv)
            for r, qq in zip(rows, q):
                r["q_BH"] = qq
            er = pd.DataFrame(rows).sort_values("p")
            write_tsv(er, outdir, "ice_cargo_enrichment")
            top = er.head(12)
            fig, ax = plt.subplots(figsize=(5.6, 0.4 * len(top) + 1.6))
            frac = top["ice_islands_with"] / max(len(keys), 1)
            colsb = [COL["red"] if (qq == qq and qq < 0.05) else COL["orange"] for qq in top["q_BH"]]
            ax.barh(range(len(top))[::-1], frac.values, color=colsb, edgecolor=COL["dark"])
            ax.set_yticks(range(len(top))[::-1]); ax.set_yticklabels(top["category"], fontsize=7)
            ax.set_xlabel("fraction of ICE islands"); ax.set_title("ICE cargo (red = enriched vs other islands, q<0.05)")
            save(fig, outdir, "fig_ice_03_cargo")

    # 4. size + amelioration
    ice["length_bp"] = pd.to_numeric(ice["length_bp"], errors="coerce")
    ice["delta_GC"] = pd.to_numeric(ice.get("delta_GC", np.nan), errors="coerce")
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    axes[0].hist(ice["length_bp"].dropna() / 1000, bins=15, color=COL["orange"], edgecolor=COL["dark"])
    axes[0].set_xlabel("ICE length (kb)"); axes[0].set_ylabel("islands"); axes[0].set_title("Size distribution")
    if ice["delta_GC"].notna().sum() >= 3:
        m = ice["length_bp"].notna() & ice["delta_GC"].notna()
        axes[1].scatter(ice.loc[m, "length_bp"] / 1000, ice.loc[m, "delta_GC"], s=20, color=COL["purple"], edgecolor=COL["dark"], linewidth=0.3)
        axes[1].axhline(0, color=COL["grey"], lw=0.6); axes[1].set_xlabel("length (kb)"); axes[1].set_ylabel("ΔGC (island − host)"); axes[1].set_title("Amelioration vs size")
    else:
        axes[1].axis("off")
    fig.suptitle("ICE size and acquired-DNA signal", fontweight="bold")
    save(fig, outdir, "fig_ice_04_size_amelioration")

    # 5. geNomad scores — ICEs are integrated and have no geNomad class, so expect chromosome-dominant
    cs = pd.to_numeric(ice.get("genomad_chromosome_score", np.nan), errors="coerce").dropna()
    if len(cs) >= 3:
        fig, ax = plt.subplots(figsize=(4.8, 3.4))
        ax.hist(cs, bins=12, color=COL["grey"], edgecolor=COL["dark"])
        ax.set_xlabel("geNomad chromosome score"); ax.set_ylabel("ICE islands")
        ax.set_title("ICE geNomad scores (chromosome-leaning:\nno geNomad ICE class — conjugation module drives the call)")
        save(fig, outdir, "fig_ice_05_genomad_chromosome")

    # 6. integration sites used by ICEs
    isite = ice.loc[ice.get("site_class", "") == "tRNA/tmRNA", "site"] if "site_class" in ice.columns else None
    if isite is not None:
        vc = isite.replace("", np.nan).dropna().value_counts().head(12)
        if len(vc):
            fig, ax = plt.subplots(figsize=(5.2, 0.34 * len(vc) + 1.6))
            ax.barh(range(len(vc))[::-1], vc.values, color=COL["teal"], edgecolor=COL["dark"])
            ax.set_yticks(range(len(vc))[::-1]); ax.set_yticklabels(vc.index, fontsize=7)
            ax.set_xlabel("ICE islands"); ax.set_title("Integration sites used by ICEs")
            save(fig, outdir, "fig_ice_06_integration_sites")

    # 7. ICE load by group
    if meta is not None and gcols:
        per_ice = ice.groupby("accession").size().rename("n_ice_islands")
        pm = per_ice.reset_index().merge(meta, on="accession", how="inner")
        for factor in gcols:
            if factor not in pm.columns or pm[factor].nunique() < 2:
                continue
            order = sorted(pm[factor].dropna().unique())
            fig, ax = plt.subplots(figsize=(1.1 * len(order) + 2, 3.4))
            grouped_box(ax, pm, "n_ice_islands", factor, order, "ICE islands / genome", "ICE load by %s" % factor)
            if ss is not None:
                grps = [pm.loc[pm[factor] == g, "n_ice_islands"].values for g in order if (pm[factor] == g).sum() >= 1]
                try:
                    kp = ss.kruskal(*grps).pvalue if len(grps) >= 2 else np.nan
                    ax.set_title("ICE load by %s (KW p=%.3g)" % (factor, kp))
                except Exception:
                    pass
            save(fig, outdir, "fig_ice_07_load_by_%s" % factor)

    _ice_diversity_plots(ice, cls, meta, gcols, outdir)


def _ice_diversity_plots(ice, cls, meta, gcols, outdir):
    from collections import Counter
    # 8. evidence depth + per-layer support
    try:
        sc = pd.to_numeric(ice.get("ice_evidence_score", pd.Series(dtype=float)), errors="coerce").dropna().astype(int)
        if len(sc):
            counts = Counter(sc); xs = list(range(0, max(counts) + 1))
            tcol = {0: "#DDDDDD", 1: COL["grey"], 2: COL["yellow"], 3: COL["green"], 4: COL["teal"], 5: COL["orange"]}
            fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
            axes[0].bar(xs, [counts.get(x, 0) for x in xs], color=[tcol.get(x, COL["orange"]) for x in xs], edgecolor=COL["dark"])
            for x in xs:
                axes[0].text(x, counts.get(x, 0) + 0.05, str(counts.get(x, 0)), ha="center", fontsize=8)
            axes[0].set_xticks(xs); axes[0].set_xlabel("supporting evidence layers")
            axes[0].set_ylabel("ICE islands"); axes[0].set_title("Evidence depth per ICE island")
            lc = Counter()
            for s in ice.get("ice_evidence", pd.Series(dtype=str)).fillna(""):
                for lay in str(s).split(";"):
                    if lay:
                        lc[lay] += 1
            if lc:
                labs = sorted(lc, key=lambda k: -lc[k]); vals = [lc[k] for k in labs]
                axes[1].barh(range(len(labs))[::-1], vals, color=COL["orange"], edgecolor=COL["dark"])
                axes[1].set_yticks(range(len(labs))[::-1]); axes[1].set_yticklabels(labs, fontsize=7)
                axes[1].set_xlabel("ICE islands"); axes[1].set_title("Support by evidence layer")
            else:
                axes[1].axis("off")
            fig.suptitle("ICE classification evidence", fontweight="bold")
            save(fig, outdir, "fig_ice_08_evidence")
    except Exception as ex:
        sys.stderr.write("  ICE fig_08 skipped: %s\n" % ex)
    # 9. completeness composition by group
    if meta is not None and gcols:
        try:
            im = ice.merge(meta, on="accession", how="inner")
            for factor in gcols:
                if factor not in im.columns or im[factor].nunique() < 2:
                    continue
                ct = pd.crosstab(im["ice_completeness"], im[factor]); prop = ct.div(ct.sum(axis=0), axis=1)
                fig, ax = plt.subplots(figsize=(1.3 * ct.shape[1] + 2, 3.6))
                bottom = np.zeros(ct.shape[1])
                for k, cc in enumerate(prop.index):
                    ax.bar(prop.columns, prop.loc[cc], bottom=bottom, label=str(cc), color=CYCLE[k % len(CYCLE)])
                    bottom += prop.loc[cc].values
                ax.set_ylabel("proportion"); ax.set_title("ICE completeness by %s" % factor); ax.legend(fontsize=6)
                plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
                save(fig, outdir, "fig_ice_09_completeness_by_%s" % factor)
        except Exception as ex:
            sys.stderr.write("  ICE fig_09 skipped: %s\n" % ex)
    # 10. prevalence across genomes
    try:
        per = ice.groupby("accession").size(); total = cls["accession"].nunique(); carrying = int((per > 0).sum())
        fig, ax = plt.subplots(figsize=(5, 3.4)); mx = int(per.max())
        ax.hist(per.values, bins=range(1, mx + 2), align="left", color=COL["orange"], edgecolor=COL["dark"])
        ax.set_xlabel("ICE islands per carrying genome"); ax.set_ylabel("genomes")
        ax.set_title("Prevalence: %d/%d genomes carry >=1 ICE (%.0f%%)" % (carrying, total, 100 * carrying / max(total, 1)))
        save(fig, outdir, "fig_ice_10_prevalence")
    except Exception as ex:
        sys.stderr.write("  ICE fig_10 skipped: %s\n" % ex)
    # 11. cargo functional richness per ICE
    try:
        rich = [len([x for x in str(c).split(";") if x]) for c in ice.get("cargo_categories", pd.Series(dtype=str)).fillna("")]
        if any(rich):
            fig, ax = plt.subplots(figsize=(5, 3.4))
            ax.hist(rich, bins=range(0, max(rich) + 2), align="left", color=COL["teal"], edgecolor=COL["dark"])
            ax.set_xlabel("distinct cargo categories per ICE"); ax.set_ylabel("ICE islands")
            ax.set_title("Cargo functional diversity of ICEs")
            save(fig, outdir, "fig_ice_11_cargo_richness")
    except Exception as ex:
        sys.stderr.write("  ICE fig_11 skipped: %s\n" % ex)


def write_criteria_doc(outdir, thr, method, ame_dgc=0.05):
    """Write a methods-ready document of the exact rules + thresholds used this run."""
    L = ["# Island MGE classification — criteria used in this run", "",
         "Classification method: **%s**" % method, "",
         "Primary signal is the identity gene-content MODULE on the island sequence; geNomad's "
         "calibrated plasmid/virus/chromosome scores corroborate and resolve module-negative "
         "cases; CheckV and VirSorter2 corroborate viral calls; TIGER's phage/ICE typing is "
         "reported as an independent cross-check and never overrides. Calls without a complete "
         "module are flagged `provisional`.", "",
         "## Thresholds used", "", "| parameter | value | meaning |", "|---|---|---|",
         "| genomad_min_score | %.2f | min geNomad class score to count as a *confident* geNomad call (bare argmax is not enough) |" % thr["genomad_min_score"],
         "| vs2_min_score | %.2f | min VirSorter2 max_score to count as viral corroboration |" % thr["vs2_min_score"],
         "| min_virus_hallmark | %d | min geNomad virus-hallmark genes for the module-negative virus rule |" % thr["min_virus_hallmark"],
         "| min_plasmid_hallmark | %d | min geNomad plasmid-hallmark genes to count as a plasmid module |" % thr["min_plasmid_hallmark"],
         "", "## Decision rules (applied in priority order; first match wins)", ""]
    for i, (name, txt) in enumerate(RULE_TEXT, 1):
        L.append("%d. **%s** — %s" % (i, name, txt.format(
            gms=thr["genomad_min_score"], vms=thr["vs2_min_score"],
            mvh=thr["min_virus_hallmark"], mph=thr["min_plasmid_hallmark"])))
    L += ["", "## Plasmid-island evidence layers (`plasmid_evidence` column)", "",
          "For islands classed `plasmid`, `plasmid_evidence_score` counts the independent support "
          "layers, `plasmid_evidence` lists which fired, and `plasmid_evidence_tier` bins the score "
          "(strong >=3, moderate 2, weak 1, minimal 0):",
          "1. `genomad_plasmid_score` — geNomad confidently plasmid-dominant (score >= %.2f)." % thr["genomad_min_score"],
          "2. `replication_gene` — a Rep replication gene or geNomad plasmid hallmark.",
          "3. `partition_gene` — a Par partition gene.",
          "4. `mobilization_relaxase` — a relaxase / MOB gene (mobilizable element).",
          "(Host-chromosome GC offset is intentionally NOT an evidence layer: plasmids generally "
          "track host GC, so an island-host GC difference does not indicate plasmid identity.)",
          "Layers 1 and 2 are partially correlated (geNomad's plasmid score is itself partly driven "
          "by Rep/hallmark genes); relaxase and partition are more nearly independent.",
          "", "## ICE-island evidence layers (`ice_evidence` column)", "",
          "For islands classed `ICE`, `ice_evidence_score` counts support layers, `ice_evidence` lists "
          "which fired, `ice_evidence_tier` bins the score, and `ice_completeness` types the conjugation "
          "system (complete = integrase+T4SS+relaxase / MPF-only / mobilizable-like / uncertain):",
          "1. `conjugation_T4SS` — T4SS / VirB / mating-pair-formation genes.",
          "2. `relaxase_MOB` — a relaxase / MOB gene.",
          "3. `conjscan_system` — geNomad conjscan (CONJscan / MacSyFinder) marker gene(s).",
          "4. `integrase` — integrase present (the I in ICE; near-universal for islands).",
          "(GC offset is not counted as ICE evidence either, for the same reason.)",
          "T4SS and conjscan are partially correlated; a complete ICE needs the integrase plus a T4SS "
          "and a relaxase. geNomad has no ICE class, so ICE calls come from the conjugation gene module, "
          "not a geNomad score — the integrate-and-conjugate gene content is the evidence.",
          "", "## Per-island provenance", "",
          "`island_mge_classification.tsv` records for every island: `mge_class`, `mge_confidence`, "
          "the `decision_rule` that fired, `genomad_call`/`genomad_confident`, the module flags "
          "(`virion_module`, `plasmid_module`, `conjugation`), hallmark counts, the geNomad / CheckV / "
          "VirSorter2 values, `tiger_type`, and free-text `notes`. Each call is reproducible from the "
          "recorded evidence plus these thresholds.", "",
          "## Caveats", "",
          "- geNomad / CheckV / VirSorter2 are bacteria/phage-trained and under-call divergent archaeal "
          "viruses and plasmids; module-negative calls stay provisional.",
          "- Islands are integrated, so one may carry a complete prophage/plasmid module yet score "
          "'chromosome' on geNomad's whole-sequence model — hence the module-first logic.",
          "- Record the geNomad / CheckV / VirSorter2 tool and database versions alongside this file."]
    with open(os.path.join(outdir, "classification_criteria.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("  doc: classification_criteria.md")


def merge_into_calls(calls_path, cls):
    """Merge the key classification columns back into island_calls.tsv (in place) so that
    downstream tools (e.g. compare_groups.py) can contrast by mge_class."""
    add_cols = ["mge_class", "mge_confidence", "decision_rule", "genomad_call", "genomad_confident",
                "plasmid_evidence_score", "plasmid_evidence_tier", "ice_evidence_score",
                "ice_evidence_tier", "ice_completeness"]
    key2 = {(str(r["accession"]), str(r["island_id"])): r for _, r in cls.iterrows()}
    rows, fields = read_tsv_rows(calls_path)
    if not rows:
        sys.stderr.write("  --update-calls: %s unreadable; skipped\n" % calls_path)
        return
    newf = list(fields) + [c for c in add_cols if c not in fields]
    for r in rows:
        hit = key2.get((str(r.get("accession", "")), str(r.get("island_id", ""))))
        for c in add_cols:
            r[c] = "" if hit is None else str(hit.get(c, ""))
    import csv as _csv
    with open(calls_path, "w", newline="") as fh:
        w = _csv.DictWriter(fh, fieldnames=newf, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("  merged %d classification columns into %s" % (len(add_cols), os.path.basename(calls_path)))


def write_summaries(cls, method, outdir):
    write_tsv(cls.groupby(["mge_class", "mge_confidence"]).size().rename("n").reset_index(), outdir, "mge_class_summary")
    write_tsv(pd.crosstab(cls["accession"], cls["mge_class"]).reset_index(), outdir, "per_genome_class_counts")
    if "tiger_type" in cls.columns:
        write_tsv(pd.crosstab(cls["mge_class"], cls["tiger_type"]).reset_index(), outdir, "class_vs_tiger_type")


# ============================================================= run / main
def resolve_genomad(args, outdir):
    """Return (genomad_ev, key_of, checkv, vs2). Raises if geNomad unavailable & no fallback.
    CheckV/VirSorter2 (if requested) are run on the SAME renamed FASTA geNomad used, so their
    contig IDs match the geNomad seq_names and tie back to islands via the rename map."""
    import shutil
    genes_path = class_path = renamed = None
    key_of = {}
    if args.genomad_dir:
        genes_path = find_one(args.genomad_dir, "*_genes.tsv", "genes.tsv")
        class_path = find_one(args.genomad_dir, "*_aggregated_classification.tsv", "*aggregated_classification*.tsv")
        key_of = load_map_file(find_one(args.genomad_dir, "island_seq_map.tsv") or "")
        renamed = find_one(args.genomad_dir, "*.renamed.fna", "islands.renamed.fna")
        if not genes_path:
            raise RuntimeError("--genomad-dir given but no *_genes.tsv found inside it")
        if not key_of and renamed and args.island_sequences:
            key_of = reconstruct_map(renamed, args.island_sequences)
            if key_of:
                sys.stderr.write("  reconstructed %d-island rename map (renamed FASTA + --island-sequences order)\n" % len(key_of))
        if not key_of:
            sys.stderr.write("  WARNING: no rename map found and could not reconstruct; pass --island-sequences "
                             "(the original FASTA geNomad was run on) so results can be tied to islands.\n")
    elif args.island_sequences and (args.genomad_db or os.environ.get("GENOMAD_DB")):
        if shutil.which(args.genomad_bin) is None:
            raise RuntimeError("geNomad ('%s') not on PATH" % args.genomad_bin)
        work, key_of = run_genomad(args.island_sequences, outdir,
                                   args.genomad_db or os.environ["GENOMAD_DB"], args.threads, args.genomad_bin)
        genes_path = find_one(work, "*_genes.tsv")
        class_path = find_one(work, "*_aggregated_classification.tsv")
        renamed = os.path.join(work, "islands.renamed.fna")
    else:
        return {}, {}, {}, {}      # caller decides fallback vs error
    ev = aggregate_genomad(genes_path, class_path)

    # optionally RUN CheckV / VirSorter2 on the renamed FASTA (IDs == geNomad seq_names)
    if args.checkv_db and renamed and os.path.isfile(renamed):
        if shutil.which(args.checkv_bin) is None:
            sys.stderr.write("  WARNING: --checkv-db set but '%s' not on PATH; skipping CheckV.\n" % args.checkv_bin)
        else:
            qs = run_checkv(renamed, outdir, args.checkv_db, args.threads, args.checkv_bin)
            if qs:
                args.checkv = qs
    if args.run_virsorter and renamed and os.path.isfile(renamed):
        if shutil.which(args.virsorter_bin) is None:
            sys.stderr.write("  WARNING: --run-virsorter set but '%s' not on PATH; skipping VirSorter2.\n" % args.virsorter_bin)
        else:
            fv = run_virsorter(renamed, outdir, args.virsorter_db, args.threads, args.virsorter_bin)
            if fv:
                args.virsorter = fv

    checkv = load_checkv(args.checkv) if args.checkv else {}
    vs2 = load_vs2(args.virsorter) if args.virsorter else {}
    if checkv:
        print("  CheckV ingested: %d contigs" % len(checkv))
    if vs2:
        print("  VirSorter2 ingested: %d contigs" % len(vs2))
    return ev, key_of, checkv, vs2


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    rd = dict(sep="\t", dtype=str, keep_default_na=False)   # empty cells -> "" (not NaN)
    calls = pd.read_csv(args.island_calls, **rd)
    if "qc_pass" in calls.columns and not args.keep_rejected:
        calls = calls[~calls["qc_pass"].astype(str).str.lower().isin(("0", "false", "no", "fail", "reject", "rejected"))]
    genes = pd.read_csv(args.island_genes, **rd) if (args.island_genes and os.path.isfile(args.island_genes)) else None
    summary = pd.read_csv(args.island_summary, **rd) if (args.island_summary and os.path.isfile(args.island_summary)) else None
    repl = pd.read_csv(args.replicon_summary, **rd) if (args.replicon_summary and os.path.isfile(args.replicon_summary)) else None

    genomad_ev, key_of, checkv, vs2 = resolve_genomad(args, args.outdir)
    if not genomad_ev:
        if args.annotation_fallback:
            sys.stderr.write("  WARNING: geNomad unavailable — using --annotation-fallback (weaker, "
                             "not for publication-grade calls).\n")
        else:
            sys.exit(
                "ERROR: no geNomad classification available.\n"
                "  This script requires geNomad for a defensible classification of the island sequences.\n"
                "  Provide ONE of:\n"
                "    --genomad-db DIR  (+ --island-sequences island_sequences.fna)   to run geNomad, or\n"
                "    --genomad-dir DIR                                                to ingest a geNomad run.\n"
                "  Install: `mamba install -c conda-forge -c bioconda genomad` and `genomad download-database <dir>`.\n"
                "  To classify from cargo annotations instead (NOT recommended), pass --annotation-fallback.")

    thr = {"genomad_min_score": args.genomad_min_score, "vs2_min_score": args.vs2_min_score,
           "min_virus_hallmark": args.min_virus_hallmark, "min_plasmid_hallmark": args.min_plasmid_hallmark}
    cls, method = build_classification(calls, genomad_ev, key_of, checkv, vs2, genes, args.annotation_fallback, thr)
    cls = add_plasmid_evidence(cls, args.amelioration_dgc)
    cls = add_ice_evidence(cls, args.amelioration_dgc)
    write_tsv(cls, args.outdir, "island_mge_classification")
    write_criteria_doc(args.outdir, thr, method, args.amelioration_dgc)
    if args.update_calls and args.island_calls and os.path.isfile(args.island_calls):
        merge_into_calls(args.island_calls, cls)
    tally = cls["mge_class"].value_counts()
    print("classification method: %s" % method)
    print("classified %d islands: %s" % (len(cls), ", ".join("%s=%d" % (k, tally[k]) for k in tally.index)))
    write_summaries(cls, method, args.outdir)

    # metadata (loaded once; used by comparative + plasmid-by-group)
    meta, gcols = None, []
    if args.metadata and os.path.isfile(args.metadata):
        meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
        if "accession" not in meta.columns:
            meta = meta.rename(columns={meta.columns[0]: "accession"})
        if args.group_cols:
            gcols = [c.strip() for c in args.group_cols.split(",") if c.strip()]
        else:
            for c in meta.columns:
                if c == "accession":
                    continue
                vals = meta[c].dropna()
                num_frac = pd.to_numeric(vals, errors="coerce").notna().mean() if len(vals) else 1.0
                if num_frac < 0.5 and 2 <= vals.nunique() <= 20:
                    gcols.append(c)

    # FASTA export per class (incl. the requested plasmid FASTA)
    if args.island_sequences and os.path.isfile(args.island_sequences):
        try:
            export_class_fasta(cls, read_island_seqs(args.island_sequences), args.outdir)
        except Exception as ex:
            sys.stderr.write("  FASTA export skipped: %s\n" % ex)
    else:
        print("  (per-class FASTA export skipped: pass --island-sequences to enable)")

    blocks = [
        ("composition", lambda: plot_class_composition(cls, args.outdir)),
        ("genomad_scores", lambda: plot_genomad_scores(cls, args.outdir)),
        ("class_vs_tiger", lambda: plot_class_vs_tiger(cls, args.outdir)),
        ("size", lambda: plot_size_by_class(cls, args.outdir)),
        ("cargo", lambda: plot_cargo_by_class(cls, genes, args.outdir)),
        ("cargo_enrichment", lambda: plot_cargo_enrichment(cls, genes, args.outdir)),
        ("length_spectrum", lambda: plot_length_spectrum(cls, args.outdir)),
        ("coding_density", lambda: plot_coding_density(cls, args.outdir)),
        ("size_ecdf_by_class", lambda: plot_size_ecdf_by_class(cls, args.outdir)),
        ("score_decision_space", lambda: plot_score_decision_space(cls, args.outdir)),
        ("sites", lambda: plot_integration_sites(cls, args.outdir)),
        ("trna_site_by_class", lambda: plot_site_class_heatmap(cls, args.outdir)),
        ("cargo_cooccurrence", lambda: plot_cargo_cooccurrence(cls, genes, args.outdir)),
        ("load", lambda: plot_load_per_genome(cls, summary, args.outdir)),
        ("replicon", lambda: plot_replicon_context(cls, repl, args.outdir)),
        ("amelioration", lambda: plot_amelioration(cls, args.outdir)),
        ("per_genome", lambda: plot_class_per_genome(cls, args.outdir)),
        ("plasmid_analyses", lambda: plasmid_analyses(cls, genes, meta, gcols, args.outdir)),
        ("ice_analyses", lambda: ice_analyses(cls, genes, meta, gcols, args.outdir)),
    ]
    for label, fn in blocks:
        try:
            fn()
        except Exception as ex:
            sys.stderr.write("  block '%s' skipped: %s\n" % (label, ex))

    if meta is not None:
        try:
            comparative(cls, meta, gcols, args.outdir)
        except Exception as ex:
            sys.stderr.write("  comparative skipped: %s\n" % ex)
    print("done. classification + figures + summaries in %s" % args.outdir)
    return 0


def selftest():
    # decision tree (geNomad evidence)
    assert classify_genomad(dict(capsid=True, terminase=True, tail=True, vhall=4, n_genes=20,
                                 virus_score=0.9, plasmid_score=0.05, chromosome_score=0.05), None, None, "")[0] == "virus"
    assert classify_genomad(dict(capsid=True, portal=True, rep=True, phall=1, n_genes=25), None, None, "")[0] == "phage_plasmid"
    assert classify_genomad(dict(t4ss=True, relaxase=True, n_genes=15), None, None, "")[0] == "ICE"
    assert classify_genomad(dict(rep=True, par=True, plasmid_score=0.9, virus_score=0.05,
                                 chromosome_score=0.05, n_genes=10), None, None, "")[0] == "plasmid"
    assert classify_genomad(dict(n_genes=5), None, None, "")[0] == "other"
    k, c, _r, _ = classify_genomad(dict(virus_score=0.8, plasmid_score=0.1, chromosome_score=0.1, vhall=1, n_genes=4), None, None, "")
    assert k == "virus" and c == "provisional", (k, c)
    # end-to-end via build_classification with synthetic geNomad evidence
    calls = pd.DataFrame([{"accession": "A", "island_id": "i1", "type_class": "phage", "length_bp": "9000"},
                          {"accession": "A", "island_id": "i2", "type_class": "other", "length_bp": "8000"}])
    ev = {"isl1": dict(capsid=True, terminase=True, tail=True, vhall=3, n_genes=20,
                       virus_score=0.9, plasmid_score=0.05, chromosome_score=0.05),
          "isl2": dict(rep=True, par=True, plasmid_score=0.9, virus_score=0.05, chromosome_score=0.05, n_genes=8)}
    key_of = {"isl1": ("A", "i1"), "isl2": ("A", "i2")}
    cl, method = build_classification(calls, ev, key_of, {}, {}, None, False, DEFAULT_THR)
    assert method == "geNomad" and set(cl["mge_class"]) == {"virus", "plasmid"}, cl["mge_class"].tolist()
    assert "decision_rule" in cl.columns and cl["decision_rule"].str.startswith("R").all(), cl["decision_rule"].tolist()
    # calibrated cutoff: a weak argmax (0.34) must NOT be a confident geNomad call
    assert genomad_call(dict(virus_score=0.34, plasmid_score=0.33, chromosome_score=0.33), 0.7) == ("virus", False)
    assert genomad_call(dict(virus_score=0.9, plasmid_score=0.05, chromosome_score=0.05), 0.7) == ("virus", True)
    # weak-argmax island with no module -> NOT called virus (stays other)
    k, c, rule, _ = classify_genomad(dict(virus_score=0.34, plasmid_score=0.33, chromosome_score=0.33, vhall=1, n_genes=3), None, None, "")
    assert k == "other", (k, rule)
    # annotation fallback path
    cl2, m2 = build_classification(calls, {}, {}, {}, {}, None, True, DEFAULT_THR)
    assert m2 == "annotation_fallback"
    # plasmid helpers
    assert rep_family("RepA plasmid replication protein") == "RepA"
    assert rep_family("replication initiation protein") == "Replication initiator"
    assert rep_family("hypothetical protein") is None
    assert mobility_class(1, 0) == "mobilizable (relaxase only)"
    assert mobility_class(0, 0) == "non-mobilizable"
    assert mobility_class(1, 1).startswith("conjugative")
    # plasmid evidence tally
    s4, f4, t4 = plasmid_evidence_layers(
        {"genomad_call": "plasmid", "genomad_confident": 1, "rep_gene": 1, "par_gene": 0,
         "relaxase": 1, "plasmid_hallmark": "", "delta_GC": "-0.08"}, 0.05)
    assert s4 == 3 and "genomad_plasmid_score" in f4 and "amelioration_GC" not in f4 and t4.startswith("strong"), (s4, f4, t4)
    s1, _f, t1 = plasmid_evidence_layers(
        {"genomad_call": "plasmid", "genomad_confident": 1, "rep_gene": 0, "par_gene": 0,
         "relaxase": 0, "plasmid_hallmark": "", "delta_GC": ""}, 0.05)
    assert s1 == 1 and t1.startswith("weak"), (s1, t1)
    # ICE evidence + completeness
    si, fi, ti = ice_evidence_layers(
        {"t4ss": 1, "relaxase": 1, "conjscan": 2, "has_integrase": 1, "delta_GC": "-0.06"}, 0.05)
    assert si == 4 and "conjugation_T4SS" in fi and "conjscan_system" in fi and "amelioration_GC" not in fi and ti.startswith("strong"), (si, fi, ti)
    assert ice_completeness(1, 1, 1).startswith("complete")
    assert ice_completeness(1, 0, 1).startswith("mobilizable-like")
    assert ice_completeness(1, 1, 0).startswith("MPF-only")
    print("SELFTEST PASS (geNomad tree + cutoff + decision_rule + Rep/mobility + plasmid&ICE evidence + fallback)")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--island-calls", help="island_calls.tsv from collect_islands.py")
    ap.add_argument("--island-sequences", default="", help="island_sequences.fna (to run geNomad)")
    ap.add_argument("--genomad-db", default="", help="geNomad database dir (or set GENOMAD_DB) to RUN geNomad")
    ap.add_argument("--genomad-dir", default="", help="existing geNomad output dir to INGEST")
    ap.add_argument("--genomad-bin", default="genomad")
    ap.add_argument("--checkv", default="", help="ingest an existing CheckV quality_summary.tsv")
    ap.add_argument("--checkv-db", default="", help="CheckV database dir -> RUN CheckV on the island sequences")
    ap.add_argument("--checkv-bin", default="checkv")
    ap.add_argument("--virsorter", default="", help="ingest an existing VirSorter2 final-viral-score.tsv")
    ap.add_argument("--run-virsorter", action="store_true", help="RUN VirSorter2 on the island sequences")
    ap.add_argument("--virsorter-db", default="", help="VirSorter2 db dir (--db-dir); else uses the configured one")
    ap.add_argument("--virsorter-bin", default="virsorter")
    ap.add_argument("--island-genes", default="")
    ap.add_argument("--island-summary", default="")
    ap.add_argument("--replicon-summary", default="")
    ap.add_argument("--metadata", default="")
    ap.add_argument("--group-cols", default="")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--genomad-min-score", type=float, default=0.7,
                    help="min geNomad class score to count as a confident geNomad call (default 0.7)")
    ap.add_argument("--vs2-min-score", type=float, default=0.5, help="min VirSorter2 max_score for viral corroboration")
    ap.add_argument("--min-virus-hallmark", type=int, default=1, help="min geNomad virus hallmark genes (module-negative virus rule)")
    ap.add_argument("--min-plasmid-hallmark", type=int, default=1, help="min geNomad plasmid hallmark genes to count as plasmid module")
    ap.add_argument("--amelioration-dgc", type=float, default=0.05, help="(deprecated; ignored) GC offset is no longer counted as plasmid/ICE evidence")
    ap.add_argument("--annotation-fallback", action="store_true",
                    help="classify from cargo annotations + TIGER typing ONLY if geNomad is unavailable (weaker)")
    ap.add_argument("--outdir", default="island_mge_analysis")
    ap.add_argument("--keep-rejected", action="store_true")
    ap.add_argument("--update-calls", action="store_true",
                    help="merge mge_class/decision_rule/evidence columns back into --island-calls (for downstream compare_groups)")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.island_calls:
        ap.error("--island-calls is required (or use --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
