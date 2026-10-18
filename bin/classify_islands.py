#!/usr/bin/env python3
"""
classify_islands.py
===================

Classify each detected genomic island as one of:

    virus  |  phage_plasmid  |  ICE  |  plasmid  |  other

from gene content + topology, using geNomad as the primary classifier and (optionally)
CheckV and VirSorter2 as corroboration. Designed to run on the *extracted island
sequences* (results/island_sequences.fna) so the tools score the element itself, not
its chromosomal context.

Defensible by construction:
  * The call is driven by *identity modules*, not stray genes:
      - virion morphogenesis module  = capsid AND (large terminase OR portal)
      - plasmid module               = replication initiation (Rep) and/or partition (Par)
      - conjugation module           = T4SS/VirB (+ relaxase/coupling)  [ICE vs mobilizable]
    plus geNomad calibrated plasmid/virus/chromosome scores and hallmark counts.
  * Every island carries an integrase (that's what makes it an island), so integrase
    presence is *context*, not evidence for a class.
  * A `confidence` flag (strong | provisional) records how well-supported the call is.
    geNomad / CheckV / VirSorter2 are bacteria/phage-trained and under-call archaeal
    MGEs, so archaeal calls lacking a complete module are flagged provisional, never
    silently upgraded. Evidence columns are reported so a reviewer can see *why*.
  * TIGER's own phage/ICE typing is reported alongside (tiger_type) as an independent
    cross-check; this script never overwrites it.

The tools are run by run_mge_screen.sh (which renames island headers to safe ids and
records a map). This script consumes those outputs + the rename map and writes:
    island_mge_classification.tsv   (one row per island, class + confidence + evidence)
and (with --update-calls) adds mge_class / mge_confidence columns to island_calls.tsv.

Self-test:  python3 classify_islands.py --selftest
"""

import argparse
import glob
import os
import re
import sys
import csv

# ----- keyword lexicons (lower-cased substring match on gene annotation text) -----
CAPSID = ("capsid", "major capsid", "mcp", "head protein", "head-tail", "prohead")
TERMINASE = ("terminase large", "large terminase", "terminase, large", "terminase subunit",
             "terminase")
PORTAL = ("portal protein", "portal vertex", "portal")
TAIL = ("tail", "baseplate", "tail fiber", "tail tube", "tail sheath", "neck")
OTHER_VIRION = ("prohead protease", "scaffold", "major tail", "phage")
REP = ("replication initiation", "rep protein", "repa", "replication protein",
       "initiator rep", "repb", "replicase", "dnaa-like", "rep_3", "rep_1", "rep_2",
       "replication-associated protein")
PAR = ("partition", "para", "parb", "parm", "stbA", "chromosome partition",
       "plasmid partition", "soj", "stage 0 sporulation j")
RELAXASE = ("relaxase", "mobilization", "mob protein", "mobilization protein", "moba",
            "mobc", "mobl", "nickase", "trwc", "nikb", "trai")
T4SS = ("type iv secretion", "t4ss", "virb", "virb4", "virb11", "virb6", "trab", "traG".lower(),
        "conjugal transfer", "conjugative transfer", "mating pair", "mpf", "tcpa",
        "type-iv secretion", "coupling protein", "vird4", "trad", "ftsk/spoiiie")


def has_any(text, kws):
    t = (text or "").lower()
    return any(k in t for k in kws)


# ------------------------------------------------------------------ I/O helpers
def read_tsv_rows(path):
    if not path or not os.path.isfile(path):
        return [], []
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = list(rd)
        return rows, (rd.fieldnames or [])


def find_one(d, *patterns):
    """First file under dir d matching any glob pattern (recursive)."""
    if not d:
        return None
    for pat in patterns:
        hits = sorted(glob.glob(os.path.join(d, "**", pat), recursive=True))
        if hits:
            return hits[0]
    return None


def col(fields, *cands):
    low = {f.lower(): f for f in fields}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def contig_of(gene_id):
    """geNomad gene id '<contig>_<n>' -> contig."""
    return re.sub(r"_\d+$", "", gene_id) if gene_id else gene_id


# ------------------------------------------------------------------ load map
def load_map(path):
    """rename map: new_id <TAB> accession <TAB> island_id  (header optional)."""
    m = {}
    if not path or not os.path.isfile(path):
        return m
    with open(path) as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 3 or p[0].lower() in ("new_id", "seq_id"):
                continue
            m[p[0]] = (p[1], p[2])
    return m


# ------------------------------------------------------------------ aggregate evidence
def aggregate_genomad(genes_path, class_path):
    """Return per-contig evidence dict from geNomad genes.tsv + aggregated_classification."""
    ev = {}
    rows, fields = read_tsv_rows(genes_path)
    if rows:
        gcol = col(fields, "gene")
        desc = col(fields, "annotation_description", "description")
        conj = col(fields, "annotation_conjscan", "conjscan")
        amr = col(fields, "annotation_amr", "amr")
        ph = col(fields, "plasmid_hallmark")
        vh = col(fields, "virus_hallmark")
        usc = col(fields, "uscg")
        for r in rows:
            c = contig_of(r.get(gcol, ""))
            if not c:
                continue
            e = ev.setdefault(c, dict(n_genes=0, capsid=False, terminase=False, portal=False,
                                      tail=False, rep=False, par=False, relaxase=False,
                                      t4ss=False, conjscan=0, amr=0, vhall=0, phall=0, uscg=0))
            e["n_genes"] += 1
            d = r.get(desc, "")
            if has_any(d, CAPSID): e["capsid"] = True
            if has_any(d, TERMINASE): e["terminase"] = True
            if has_any(d, PORTAL): e["portal"] = True
            if has_any(d, TAIL) or has_any(d, OTHER_VIRION): e["tail"] = True
            if has_any(d, REP): e["rep"] = True
            if has_any(d, PAR): e["par"] = True
            if has_any(d, RELAXASE): e["relaxase"] = True
            if has_any(d, T4SS): e["t4ss"] = True
            if conj and (r.get(conj) or "").strip() not in ("", "NA", "na"): e["conjscan"] += 1
            if amr and (r.get(amr) or "").strip() not in ("", "NA", "na"): e["amr"] += 1
            if ph and (r.get(ph) or "").strip() in ("1", "True", "true"): e["phall"] += 1
            if vh and (r.get(vh) or "").strip() in ("1", "True", "true"): e["vhall"] += 1
            if usc and (r.get(usc) or "").strip() in ("1", "True", "true"): e["uscg"] += 1
    rows, fields = read_tsv_rows(class_path)
    if rows:
        scol = col(fields, "seq_name", "contig", "seq")
        vc = col(fields, "virus_score"); pc = col(fields, "plasmid_score"); cc = col(fields, "chromosome_score")
        for r in rows:
            c = r.get(scol, "")
            e = ev.setdefault(c, dict(n_genes=0, capsid=False, terminase=False, portal=False,
                                      tail=False, rep=False, par=False, relaxase=False,
                                      t4ss=False, conjscan=0, amr=0, vhall=0, phall=0, uscg=0))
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
    cid = col(fields, "contig_id", "contig")
    vg = col(fields, "viral_genes"); hg = col(fields, "host_genes")
    comp = col(fields, "completeness"); qual = col(fields, "checkv_quality")
    for r in rows:
        def num(c):
            try:
                return float(r.get(c))
            except (TypeError, ValueError):
                return float("nan")
        out[r.get(cid, "")] = dict(viral_genes=num(vg), host_genes=num(hg),
                                   completeness=num(comp), quality=(r.get(qual) or ""))
    return out


def load_vs2(path):
    rows, fields = read_tsv_rows(path)
    out = {}
    if not rows:
        return out
    sn = col(fields, "seqname", "seq_name", "contig")
    ms = col(fields, "max_score", "max_score_group")
    for r in rows:
        c = (r.get(sn) or "").split("||")[0]
        try:
            out[c] = float(r.get(ms))
        except (TypeError, ValueError):
            out[c] = float("nan")
    return out


# ------------------------------------------------------------------ the decision
def gfloat(e, k):
    v = e.get(k, float("nan"))
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def classify(e, checkv, vs2, tiger_type):
    """e = geNomad evidence dict for the island; returns (mge_class, confidence, notes)."""
    notes = []
    virion = e.get("capsid") and (e.get("terminase") or e.get("portal"))
    virion_full = virion and e.get("tail")
    plasmid_mod = e.get("rep") or e.get("par") or e.get("phall", 0) >= 1
    conj_full = e.get("t4ss") or e.get("conjscan", 0) >= 1
    conj_mob = e.get("relaxase")
    vhall = e.get("vhall", 0)
    vsc, psc, csc = gfloat(e, "virus_score"), gfloat(e, "plasmid_score"), gfloat(e, "chromosome_score")
    scored = not (vsc != vsc and psc != psc and csc != csc)
    genomad_virus = scored and vsc == max(x for x in (vsc, psc, csc) if x == x)
    genomad_plasmid = scored and psc == max(x for x in (vsc, psc, csc) if x == x)

    cv = checkv or {}
    cv_viral = (cv.get("viral_genes", 0) or 0) > (cv.get("host_genes", 0) or 0) and (cv.get("viral_genes", 0) or 0) > 0
    vs2_viral = (vs2 == vs2) and (vs2 is not None) and (vs2 >= 0.5)
    viral_corrob = sum(bool(x) for x in (cv_viral, vs2_viral, genomad_virus))

    # 1) virion module present -> virus / phage-plasmid
    if virion:
        if plasmid_mod:
            conf = "strong" if (virion_full and (e.get("rep") or genomad_plasmid)) else "provisional"
            if conf == "provisional":
                notes.append("phage+plasmid genes both present but one module incomplete")
            return "phage_plasmid", conf, notes
        conf = "strong" if (virion_full or viral_corrob >= 1) else "provisional"
        if not viral_corrob:
            notes.append("virion module but no CheckV/VS2/geNomad corroboration")
        return "virus", conf, notes

    # 2) conjugation T4SS + (integrase implicit) -> ICE
    if conj_full:
        conf = "strong" if (conj_mob or e.get("t4ss")) else "provisional"
        if not conj_mob:
            notes.append("T4SS without identified relaxase")
        return "ICE", conf, notes

    # 3) plasmid replication/partition, no virion, no full conjugation -> plasmid-like
    if plasmid_mod:
        conf = "strong" if (genomad_plasmid and (e.get("rep") or e.get("par"))) else "provisional"
        if conj_mob:
            notes.append("relaxase present (mobilizable)")
        if not genomad_plasmid:
            notes.append("plasmid genes but geNomad did not score plasmid-dominant")
        return "plasmid", conf, notes

    # 4) geNomad/viral hallmark suggests virus but no assembled module (archaeal-divergent)
    if (genomad_virus and vhall >= 1) or (viral_corrob >= 2):
        notes.append("viral signal without complete virion module — possible divergent/archaeal virus or partial prophage")
        return "virus", "provisional", notes

    # 5) relaxase + integrase only -> partial ICE/mobilizable
    if conj_mob:
        notes.append("relaxase + integrase only; partial conjugation signal")
        return "ICE", "provisional", notes

    # 6) cargo island
    if (tiger_type or "").lower() in ("phage", "ice"):
        notes.append("no geNomad MGE module; TIGER typed it %s" % tiger_type)
    return "other", ("strong" if e.get("n_genes", 0) >= 1 else "provisional"), notes


# ------------------------------------------------------------------ main
def run(args):
    m = load_map(args.map)
    genes_path = args.genomad_genes or find_one(args.genomad_dir, "*_genes.tsv", "genes.tsv")
    class_path = args.genomad_class or find_one(args.genomad_dir,
                                                "*_aggregated_classification.tsv",
                                                "*aggregated_classification*.tsv")
    if not genes_path:
        sys.stderr.write("ERROR: no geNomad genes.tsv found (looked in --genomad-dir / --genomad-genes).\n"
                         "       run_mge_screen.sh must run first, or pass --genomad-genes.\n")
        return 2
    ev = aggregate_genomad(genes_path, class_path)
    checkv = load_checkv(args.checkv) if args.checkv else {}
    vs2 = load_vs2(args.virsorter) if args.virsorter else {}

    # TIGER type per (accession, island_id)
    tiger = {}
    crows, cfields = read_tsv_rows(args.island_calls) if args.island_calls else ([], [])
    if crows:
        ac = col(cfields, "accession"); ic = col(cfields, "island_id", "id"); tc = col(cfields, "type", "type_class")
        for r in crows:
            tiger[(r.get(ac, ""), r.get(ic, ""))] = r.get(tc, "") if tc else ""

    # keys: use map if present, else parse the contig id as accession__island_id
    seqids = set(ev) | set(checkv) | set(vs2)
    out_rows = []
    for sid in sorted(seqids):
        if sid in m:
            acc, isl = m[sid]
        elif "__" in sid:
            acc, _, isl = sid.partition("__")
        else:
            acc, isl = "", sid
        e = ev.get(sid, dict(n_genes=0))
        cv = checkv.get(sid); v = vs2.get(sid)
        ttype = tiger.get((acc, isl), "")
        klass, conf, notes = classify(e, cv, v, ttype)
        out_rows.append(dict(
            accession=acc, island_id=isl, mge_class=klass, mge_confidence=conf,
            tiger_type=ttype,
            virion_module=int(bool(e.get("capsid") and (e.get("terminase") or e.get("portal")))),
            has_capsid=int(bool(e.get("capsid"))), has_terminase=int(bool(e.get("terminase"))),
            has_portal=int(bool(e.get("portal"))), has_tail=int(bool(e.get("tail"))),
            plasmid_rep=int(bool(e.get("rep"))), plasmid_par=int(bool(e.get("par"))),
            relaxase=int(bool(e.get("relaxase"))), t4ss=int(bool(e.get("t4ss"))),
            conjscan_genes=e.get("conjscan", 0), amr_genes=e.get("amr", 0),
            virus_hallmark=e.get("vhall", 0), plasmid_hallmark=e.get("phall", 0),
            genomad_virus_score=_fmt(gfloat(e, "virus_score")),
            genomad_plasmid_score=_fmt(gfloat(e, "plasmid_score")),
            genomad_chromosome_score=_fmt(gfloat(e, "chromosome_score")),
            checkv_viral_genes=_fmt((cv or {}).get("viral_genes")),
            checkv_host_genes=_fmt((cv or {}).get("host_genes")),
            checkv_completeness=_fmt((cv or {}).get("completeness")),
            vs2_max_score=_fmt(v),
            notes="; ".join(notes),
        ))

    cols = ["accession", "island_id", "mge_class", "mge_confidence", "tiger_type",
            "virion_module", "has_capsid", "has_terminase", "has_portal", "has_tail",
            "plasmid_rep", "plasmid_par", "relaxase", "t4ss", "conjscan_genes", "amr_genes",
            "virus_hallmark", "plasmid_hallmark", "genomad_virus_score", "genomad_plasmid_score",
            "genomad_chromosome_score", "checkv_viral_genes", "checkv_host_genes",
            "checkv_completeness", "vs2_max_score", "notes"]
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print("wrote %s (%d islands)" % (args.out, len(out_rows)))
    # class tally
    from collections import Counter
    tally = Counter((r["mge_class"], r["mge_confidence"]) for r in out_rows)
    for (k, c), n in sorted(tally.items()):
        print("  %-14s %-11s %d" % (k, c, n))

    if args.update_calls and args.island_calls and os.path.isfile(args.island_calls):
        merge_into_calls(args.island_calls, out_rows)
    return 0


def _fmt(x):
    try:
        if x is None or x != x:
            return ""
        return ("%.4f" % float(x)).rstrip("0").rstrip(".") if isinstance(x, float) else str(x)
    except (TypeError, ValueError):
        return ""


def merge_into_calls(path, out_rows):
    key2 = {(r["accession"], r["island_id"]): r for r in out_rows}
    rows, fields = read_tsv_rows(path)
    if not rows:
        return
    ac = col(fields, "accession"); ic = col(fields, "island_id", "id")
    add = ["mge_class", "mge_confidence", "virion_module", "plasmid_rep", "t4ss"]
    newf = list(fields) + [a for a in add if a not in fields]
    for r in rows:
        hit = key2.get((r.get(ac, ""), r.get(ic, "")))
        for a in add:
            r[a] = hit.get(a, "") if hit else ""
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=newf, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("  merged mge_class/mge_confidence + evidence into %s" % os.path.basename(path))


def selftest():
    cases = [
        (dict(capsid=True, terminase=True, tail=True, vhall=4, n_genes=20), None, 0.9, "", "virus"),
        (dict(capsid=True, portal=True, rep=True, phall=1, n_genes=25), None, None, "", "phage_plasmid"),
        (dict(t4ss=True, relaxase=True, n_genes=15), None, None, "", "ICE"),
        (dict(rep=True, par=True, plasmid_score=0.9, virus_score=0.05, chromosome_score=0.05, n_genes=10), None, None, "", "plasmid"),
        (dict(relaxase=True, n_genes=8), None, None, "", "ICE"),
        (dict(n_genes=5), None, None, "other", "other"),
        (dict(virus_score=0.8, plasmid_score=0.1, chromosome_score=0.1, vhall=2, n_genes=6), None, None, "", "virus"),
    ]
    ok = True
    for e, cv, v, tt, expect in cases:
        k, conf, notes = classify(e, cv, v, tt)
        flag = "ok" if k == expect else "FAIL"
        if k != expect:
            ok = False
        print("  [%s] expect=%-13s got=%-13s (%s)  %s" % (flag, expect, k, conf, "; ".join(notes)))
    # provisional flagging: viral signal w/o module
    k, conf, _ = classify(dict(virus_score=0.7, plasmid_score=0.2, chromosome_score=0.1, vhall=1, n_genes=4), None, None, "")
    assert k == "virus" and conf == "provisional", (k, conf)
    print("SELFTEST", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genomad-dir", help="geNomad output dir (auto-finds *_genes.tsv + *_aggregated_classification.tsv)")
    ap.add_argument("--genomad-genes", help="geNomad genes.tsv (overrides --genomad-dir)")
    ap.add_argument("--genomad-class", help="geNomad *_aggregated_classification.tsv (overrides --genomad-dir)")
    ap.add_argument("--checkv", help="CheckV quality_summary.tsv (optional)")
    ap.add_argument("--virsorter", help="VirSorter2 final-viral-score.tsv (optional)")
    ap.add_argument("--map", help="rename map new_id<TAB>accession<TAB>island_id (from run_mge_screen.sh)")
    ap.add_argument("--island-calls", help="island_calls.tsv (for tiger_type + --update-calls)")
    ap.add_argument("--out", default="island_mge_classification.tsv")
    ap.add_argument("--update-calls", action="store_true", help="add mge_class/mge_confidence columns to island_calls.tsv")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
