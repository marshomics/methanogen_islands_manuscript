#!/usr/bin/env python3
"""
archrep_calibrate.py
====================

Calibration of bin/archaeal_replication.py: acceptance thresholds, family classes and the paralog margin, measured
on archaeal data with the screen's own functions (ar.search, ar.best_accepted, ar.profile_scores). Run on morty in
an SGE job:

  python tools/archrep_calibrate.py run --db <archaea_plasmids final_db> --methanogens <run dir> --ecoli <run dir> \\
      --work <scratch dir> --out tests/tiers/evidence --cpus <slots>
  python tools/archrep_calibrate.py select --work <scratch dir> --out tests/tiers/evidence   (re-evaluates saved hits)

Data sets
  L  positives: the 45 literature references searched as targets (Z = Z_DEFAULT); the reference itself and references
     >= LOO_IDENTITY identical to it are excluded (leave-one-out); recall = best accepted reference in its own family,
     over the families with >= 2 literature members.
  P  positives: the proteins of the 799 representative plasmids (representative_plasmids.faa) with Z = the protein
     count of the plasmid's host assembly; references made from the same plasmid and references >= LOO_IDENTITY
     identical are excluded. Paralog-prone hits are judged against the host copies on the host assembly's
     chromosome-labelled contigs, as the screen judges an island copy against its genome's non-island copies.
  H  negatives: proteins on chromosome-labelled contigs (NCBI description with 'chromosome' or 'complete genome' and
     without 'plasmid') of the plasmid host assemblies; genes called with prodigal -c -m -g 11 -p single (as Prokka
     does) on hosts/*.fna; Z = the assembly's protein count.
  M  negatives: the methanogen genomes of a reference run, Prokka proteins outside every island (island_genes.tsv).
  E  out-of-domain: the E. coli controls of a reference run (all Prokka proteins); descriptive only.

Pre-specified grid and selection rule (fixed before the data were seen)
  * thresholds theta = (evalue, ref_cov, target_cov) over GRID_*; dom_evalue = DOM_EVALUE;
  * family classes at theta: paralog_prone if the prior class is paralog_prone (Orc1/Cdc6, MCM) or the family's
    prevalence (genomes with >= 1 accepted protein) exceeds MAX_PREVALENCE in H or in M; else plasmid_specific;
  * paralog rule (REVISED 2026-10-21, see below): a chromosomal copy (H and M genomes with >= 2 accepted copies of a
    paralog-prone family; each copy judged as if it were on an island, the others as host copies) or a plasmid copy
    is credited when its identity to its best reference is >= the family cutoff tau_f AND it scores higher against
    the family's references than against every host copy (margin MARGIN bits); tau_f is the smallest of TAU_GRID
    at which <= MAX_FALSE_CREDIT of the family's chromosomal copies are credited (families with < N_MIN_NULL tested
    copies use the cutoff selected on the pooled copies of all paralog-prone families; NEVER when no cutoff
    qualifies);
  * plasmid detection D: a plasmid is detected when >= 1 of its proteins is credited (plasmid-specific family, or
    paralog-prone family with an extra-copy credit against the host chromosome); D_macro = mean of the detection
    rates of the GTDB classes with >= MIN_CLASS_PLASMIDS plasmids (the database is dominated by Halobacteria);
  * selection: among feasible theta with D_macro >= max D_macro - D_TOLERANCE, the highest literature LOO recall R,
    then the lowest background B (H and M genomes with >= 1 accepted plasmid-specific protein), then the smallest
    evalue, the largest ref_cov, the largest target_cov.

Revision (2026-10-21, after the first run): the pre-specified paralog rule (closer to the references than to every
host copy by a margin of MARGINS = 0-40 bits, no identity requirement; commit daa8d3c, morty job c040a65f) was
infeasible at every grid point: 83% of the plasmid-host chromosomal Orc1/Cdc6 copies and 100% of the methanogen
copies were closer to some plasmid reference than to their genome's other copy, because the 341 plasmid Orc1/Cdc6
references span the family. Its grid is kept as archrep_calibration_prespecified_grid.tsv (made from the same raw
hits by the daa8d3c code). The identity cutoff above is the only change; thresholds, family classes, grid and the
selection order are as pre-specified.

Outputs (--out): archrep_calibration_{manifest,grid,families,paralog,strata,loo,selected}.tsv; raw hits and
paralog scores go to --work (records.jsonl.gz, pairs.jsonl.gz, meta.json; checksums in the manifest).
"""
import argparse
import collections
import datetime
import gzip
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "bin"))
import archaeal_replication as ar  # noqa: E402
from mi_common import io as mio  # noqa: E402

GRID_EVALUE = (1e-3, 1e-5, 1e-10, 1e-20)
GRID_REF_COV = (0.3, 0.5, 0.7)
GRID_TARGET_COV = (0.2, 0.3, 0.5)
DOM_EVALUE = 1e-3
MARGIN = 0.0
TAU_GRID = (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95)
NEVER = 1.01                  # identity cutoff that no protein reaches (the family is never credited)
N_MIN_NULL = 20
MAX_PREVALENCE = 0.05
MAX_FALSE_CREDIT = 0.05
D_TOLERANCE = 0.01
MIN_CLASS_PLASMIDS = 5
LOO_IDENTITY = 0.95
Z_DEFAULT = 3000
TOP_HITS = 60
META_TSV = "plasmids_clusters_d0.01.representatives.gcf_filled.seqfilled.withpath.mge.filtered.final.tsv"
CONSTANTS = dict(GRID_EVALUE=GRID_EVALUE, GRID_REF_COV=GRID_REF_COV, GRID_TARGET_COV=GRID_TARGET_COV,
                 DOM_EVALUE=DOM_EVALUE, MARGIN=MARGIN, TAU_GRID=TAU_GRID, N_MIN_NULL=N_MIN_NULL,
                 MAX_PREVALENCE=MAX_PREVALENCE,
                 MAX_FALSE_CREDIT=MAX_FALSE_CREDIT, D_TOLERANCE=D_TOLERANCE, MIN_CLASS_PLASMIDS=MIN_CLASS_PLASMIDS,
                 LOO_IDENTITY=LOO_IDENTITY, Z_DEFAULT=Z_DEFAULT, TOP_HITS=TOP_HITS)
NEG = float("-inf")


# ================================================================================ small helpers
def sha256(path):
    return ar.sha256_file(path)


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p, den = k / n, 1 + z * z / n
    centre, half = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    lo = 0.0 if k == 0 else max(0.0, centre - half)          # exact bounds at the extremes (no rounding residue)
    hi = 1.0 if k == n else min(1.0, centre + half)
    return (lo, hi)


def contig_class(description):
    d = description.lower()
    if "plasmid" in d:
        return "plasmid"
    if "chromosome" in d or "complete genome" in d:
        return "chromosome"
    return "unlabelled"


def hit_identity(h):
    cols = sum(d[6] for d in h["domains"])
    return sum(d[5] for d in h["domains"]) / cols if cols else 0.0


def select_row(rows):
    """The pre-specified selection over grid rows (dicts with feasible, D_macro, R, B, evalue, ref_cov, target_cov)."""
    feas = [r for r in rows if r["feasible"]]
    if not feas:
        raise ValueError("no feasible threshold combination")
    dmax = max(r["D_macro"] for r in feas)
    cand = [r for r in feas if r["D_macro"] >= dmax - D_TOLERANCE - 1e-12]
    return sorted(cand, key=lambda r: (-r["R"], r["B"], r["evalue"], -r["ref_cov"], -r["target_cov"]))[0]


# ================================================================================ workers
_W = {}


def _init_worker():
    refs = ar.load_refs()
    _W.update(refs=refs, profiles=ar.build_profiles(refs))


def _search_task(task):
    """task = (set, Z, {target: seq}, {target: unit}) -> records of targets with >= 1 reported hit."""
    s, Z, seqs, unit_of = task
    out = []
    for t, hs in ar.search(_W["profiles"], seqs, Z, cpus=1).items():
        hs = sorted(hs, key=lambda h: (-h["bits"], h["ref"]))[:TOP_HITS]
        out.append({"set": s, "unit": unit_of[t], "target": t, "Z": Z, "length": len(seqs[t]), "seq": seqs[t],
                    "hits": hs})
    return s, len(seqs), out


def _pair_task(task):
    key, qseq, targets = task
    return key, ar.profile_scores(qseq, targets, cpus=1)


def _pool_map(fn, tasks, cpus, chunksize=1):
    """Results of fn over tasks in input order: worker processes when cpus > 1, in-process otherwise."""
    if cpus <= 1:
        if not _W:
            _init_worker()
        return [fn(t) for t in tasks]
    with ProcessPoolExecutor(cpus, initializer=_init_worker) as ex:
        return list(ex.map(fn, tasks, chunksize=chunksize))


def _prodigal(args):
    prodigal, fna, faa = args
    if not os.path.isfile(faa):
        tmp = faa + ".tmp"
        subprocess.run([prodigal, "-i", fna, "-a", tmp, "-c", "-m", "-g", "11", "-p", "single", "-q", "-o",
                        os.devnull], check=True, capture_output=True)
        os.replace(tmp, faa)
    return faa


# ================================================================================ inputs
def fasta_with_desc(path):
    out, name, desc = {}, None, None
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                parts = ln[1:].rstrip("\n").split(None, 1)
                name, desc = parts[0], (parts[1] if len(parts) > 1 else "")
                out[name] = desc
    return out


def prepare(a, work):
    """Gene calls, data sets and metadata -> (tasks, meta)."""
    db = a.db
    meta_tsv = os.path.join(db, META_TSV)
    pm = mio.read_tsv(meta_tsv)
    hosts_dir = os.path.join(db, "hosts")
    host_files = {"_".join(f.split("_")[:2]): f for f in sorted(os.listdir(hosts_dir)) if f.endswith(".fna")}
    needed = sorted(set(pm["host_assembly"]))
    missing_hosts = [h for h in needed if h not in host_files]
    gdir = os.path.join(work, "host_genes")
    os.makedirs(gdir, exist_ok=True)
    jobs = [(a.prodigal, os.path.join(hosts_dir, host_files[h]), os.path.join(gdir, h + ".faa"))
            for h in needed if h in host_files]
    t0 = time.time()
    with ThreadPoolExecutor(a.cpus) as ex:
        list(ex.map(_prodigal, jobs))
    print(f"[prepare] prodigal on {len(jobs)} host assemblies: {time.time() - t0:.0f} s", flush=True)
    tasks, meta = [], {"H_units": [], "host_Z": {}, "host_chrom_contigs": {}, "plasmids": {}, "M_units": [],
                       "E_units": [], "missing_hosts": missing_hosts, "n_proteins": collections.Counter()}
    for h in needed:
        if h not in host_files:
            continue
        cls = {k: contig_class(v) for k, v in fasta_with_desc(os.path.join(hosts_dir, host_files[h])).items()}
        prot = ar.load_proteome(os.path.join(gdir, h + ".faa"))
        meta["host_Z"][h] = len(prot)
        chrom = {k: s for k, s in prot.items() if cls.get(k.rsplit("_", 1)[0]) == "chromosome"}
        meta["host_chrom_contigs"][h] = sorted(c for c, v in cls.items() if v == "chromosome")
        if chrom:
            meta["H_units"].append(h)
            meta["n_proteins"]["H"] += len(chrom)
            tasks.append(("H", len(prot), chrom, {k: h for k in chrom}))
    # P: plasmid proteins grouped by host assembly (one Z per host)
    pp = ar.load_proteome(os.path.join(db, "representative_plasmids.faa"))
    by_plasmid = collections.defaultdict(dict)
    for k, s in pp.items():
        by_plasmid[k.rsplit("_", 1)[0]][k] = s
    groups = collections.defaultdict(dict)
    for r in pm.itertuples(index=False):
        meta["plasmids"][r.archplas_id] = {"host": r.host_assembly, "host_source": r.host_assembly_source,
                                           "phylum": r.gtdb_phylum, "class": r.gtdb_class, "order": r.gtdb_order,
                                           "genus": r.gtdb_genus, "mge_class": r.mge_class,
                                           "n_proteins": len(by_plasmid.get(r.archplas_id, {}))}
        groups[r.host_assembly].update(by_plasmid.get(r.archplas_id, {}))
    for h, seqs in sorted(groups.items()):
        meta["n_proteins"]["P"] += len(seqs)
        tasks.append(("P", meta["host_Z"].get(h, Z_DEFAULT), seqs, {k: k.rsplit("_", 1)[0] for k in seqs}))
    # M: methanogen proteins outside islands; E: E. coli proteins
    for s, run in (("M", a.methanogens), ("E", a.ecoli)):
        genes = ar.load_island_genes(os.path.join(run, "results", "island_genes.tsv"))
        isl = genes.groupby("accession")["gene_id"].apply(set).to_dict()
        pg = os.path.join(run, "per_genome")
        for g in sorted(os.listdir(pg)):
            faa = os.path.join(pg, g, "protein", "protein.faa")
            if not os.path.isfile(faa):
                continue
            prot = ar.load_proteome(faa)
            keep = {k: v for k, v in prot.items() if s == "E" or k not in isl.get(g, set())}
            meta[f"{s}_units"].append(g)
            meta["n_proteins"][s] += len(keep)
            tasks.append((s, len(prot), keep, {k: g for k in keep}))
    lit = {r["id"]: r["seq"] for r in ar.load_refs() if not r["id"].startswith("ArchPlas")}
    meta["n_proteins"]["L"] = len(lit)
    tasks.append(("L", Z_DEFAULT, lit, {k: k for k in lit}))
    meta["inputs"] = {"db": db, "meta_tsv_sha256": sha256(meta_tsv),
                      "plasmid_faa_sha256": sha256(os.path.join(db, "representative_plasmids.faa")),
                      "n_host_fna": len(host_files), "methanogens": a.methanogens, "ecoli": a.ecoli,
                      "methanogen_island_genes_sha256": sha256(os.path.join(a.methanogens, "results", "island_genes.tsv")),
                      "methanogen_run_info": open(os.path.join(a.methanogens, "logs", "run_info.tsv")).read()
                      if os.path.isfile(os.path.join(a.methanogens, "logs", "run_info.tsv")) else ""}
    return tasks, meta


# ================================================================================ data model for evaluation
class Data:
    def __init__(self, records, pairs, meta):
        self.refs = ar.load_refs()
        self.info = {r["id"]: r for r in self.refs}
        fam = ar.read_table(os.path.join(ar.REFS_DIR, "families.tsv")).set_index("protein_id")
        self.refs_of_origin = collections.defaultdict(set)
        for pid, o in fam["origin"].items():
            self.refs_of_origin[o].add(pid)
        self.prior = {}
        for pid, r in fam.iterrows():
            self.prior[r["cluster"]] = "paralog_prone" if (r["prior_class"] == "paralog_prone" or
                                                          self.prior.get(r["cluster"]) == "paralog_prone") \
                else "plasmid_specific"
        self.clusters = sorted(self.prior)
        self.fam_refs = collections.defaultdict(list)
        for r in self.refs:
            self.fam_refs[r["cluster"]].append(r["id"])
        self.meta = meta
        self.records = {}
        for rec in records:
            key = (rec["set"], rec["unit"], rec["target"])
            rec["excl"] = self.exclusions(rec)
            self.records[key] = rec
        self.pairs = {tuple(k): v for k, v in pairs}
        self.lit_cluster = {r["id"]: r["cluster"] for r in self.refs if not r["id"].startswith("ArchPlas")}
        n_lit = collections.Counter(self.lit_cluster.values())
        self.loo_eligible = sorted(t for t, c in self.lit_cluster.items() if n_lit[c] >= 2)

    def exclusions(self, rec):
        if rec["set"] == "L":
            ex = {rec["target"]}
        elif rec["set"] == "P":
            ex = set(self.refs_of_origin.get(rec["unit"], ()))
        else:
            return frozenset()
        ex |= {h["ref"] for h in rec["hits"] if hit_identity(h) >= LOO_IDENTITY}
        return frozenset(ex)


def accepted_at(data, theta):
    thr = {"evalue": theta[0], "dom_evalue": DOM_EVALUE, "ref_cov": theta[1], "target_cov": theta[2],
           "margin_bits": 0.0}
    acc = {}
    for key, rec in data.records.items():
        b = ar.best_accepted(rec["hits"], rec["length"], data.info, rec["Z"], thr, exclude=rec["excl"])
        if b and b["accepted"]:
            acc[key] = b
    return acc


def ref_best(data, scores, family, exclude):
    vals = [scores[f"ref::{r}"][0] for r in data.fam_refs[family] if r not in exclude and f"ref::{r}" in scores]
    return max(vals) if vals else NEG


def pair_exclusions(data, key, scores):
    rec = data.records[key]
    ex = set(rec["excl"])
    if rec["set"] in ("P", "L"):
        ex |= {k[5:] for k, v in scores.items() if k.startswith("ref::") and v[1] >= LOO_IDENTITY}
    return ex


def evaluate(data, theta, detail=False):
    acc = accepted_at(data, theta)
    units = {"H": data.meta["H_units"], "M": data.meta["M_units"], "E": data.meta["E_units"]}
    has = {s: collections.defaultdict(set) for s in "HMEP"}
    for (s, u, t), b in acc.items():
        if s in has:
            has[s][b["cluster"]].add(u)
    prev = {s: {f: len(has[s][f]) / max(len(units[s]), 1) for f in data.clusters} for s in "HME"}
    classes = {f: "paralog_prone" if data.prior[f] == "paralog_prone" or max(prev["H"][f], prev["M"][f]) >
               MAX_PREVALENCE else "plasmid_specific" for f in data.clusters}
    # paralog rule on chromosomal copies (null): identity cutoff per family + closer to the references
    copies = collections.defaultdict(list)
    for (s, u, t), b in acc.items():
        if s in ("H", "M"):
            copies[(s, u, b["cluster"])].append(t)
    null_rows = []
    for (s, u, f), ts in sorted(copies.items()):
        if classes[f] != "paralog_prone" or len(ts) < 2:
            continue
        for t in ts:
            sc = data.pairs.get((s, u, t), {})
            rb = ref_best(data, sc, f, frozenset())
            hb = max((sc.get(f"copy::{d}", (NEG,))[0] for d in ts if d != t), default=NEG)
            null_rows.append((s, u, t, f, rb, hb, acc[(s, u, t)]["identity"]))

    def credit(rb, hb, ident, tau):
        return ident >= tau and rb > hb + MARGIN
    pp_fams = [f for f in data.clusters if classes[f] == "paralog_prone"]
    rate = {}
    for f in pp_fams + ["pooled"]:
        rows = [r for r in null_rows if f == "pooled" or r[3] == f]
        rate[f] = {tau: (len(rows), sum(credit(r[4], r[5], r[6], tau) for r in rows)) for tau in TAU_GRID + (NEVER,)}

    def pick(f):
        n = rate[f][TAU_GRID[0]][0]
        ok = [tau for tau in TAU_GRID if (rate[f][tau][1] / n if n else 0.0) <= MAX_FALSE_CREDIT]
        return ok[0] if ok else NEVER
    tau_pooled = pick("pooled")
    tau = {f: (pick(f) if rate[f][TAU_GRID[0]][0] >= N_MIN_NULL else tau_pooled) for f in pp_fams}
    n_null = len(null_rows)
    n_null_cred = sum(credit(r[4], r[5], r[6], tau[r[3]]) for r in null_rows)
    fam_ok = all((rate[f][tau[f]][1] / rate[f][tau[f]][0] if rate[f][tau[f]][0] else 0.0) <= MAX_FALSE_CREDIT
                 for f in pp_fams if rate[f][TAU_GRID[0]][0] >= N_MIN_NULL)
    feasible = fam_ok and (n_null_cred / n_null if n_null else 0.0) <= MAX_FALSE_CREDIT
    # plasmids
    host_copies = collections.defaultdict(list)
    for (s, u, t), b in acc.items():
        if s == "H":
            host_copies[(u, b["cluster"])].append(t)
    H = set(data.meta["H_units"])
    credited = collections.defaultdict(list)
    true_rows = []
    states = collections.Counter()
    for (s, u, t), b in acc.items():
        if s != "P":
            continue
        f = b["cluster"]
        if classes[f] == "plasmid_specific":
            credited[u].append((t, f, "plasmid-specific family"))
            continue
        host = data.meta["plasmids"][u]["host"]
        if host not in H:
            states["host chromosome not labelled"] += 1
            continue
        hc = host_copies.get((host, f), [])
        if not hc:
            states["sole copy (no host chromosome copy)"] += 1
            continue
        sc = data.pairs.get((s, u, t), {})
        rb = ref_best(data, sc, f, pair_exclusions(data, (s, u, t), sc))
        hb = max((sc.get(f"copy::{d}", (NEG,))[0] for d in hc), default=NEG)
        true_rows.append((u, t, f, rb, hb, b["identity"]))
        if credit(rb, hb, b["identity"], tau[f]):
            credited[u].append((t, f, "extra copy closer to plasmid references"))
            states["credited extra copy"] += 1
        elif b["identity"] < tau[f]:
            states["extra copy below the identity cutoff"] += 1
        else:
            states["closer to the host copy"] += 1
    true_rate = {}
    for f in pp_fams + ["pooled"]:
        rows = [r for r in true_rows if f == "pooled" or r[2] == f]
        true_rate[f] = {tt: (len(rows), sum(credit(r[3], r[4], r[5], tt) for r in rows)) for tt in TAU_GRID + (NEVER,)}
    n_true = len(true_rows)
    n_true_cred = sum(credit(r[3], r[4], r[5], tau[r[2]]) for r in true_rows)
    plas = data.meta["plasmids"]
    det = {p: int(bool(credited.get(p))) for p in plas}
    by_class = collections.defaultdict(list)
    for p, v in det.items():
        by_class[plas[p]["class"]].append(v)
    macro = [sum(v) / len(v) for c, v in by_class.items() if len(v) >= MIN_CLASS_PLASMIDS]
    D = sum(det.values()) / max(len(det), 1)
    D_macro = sum(macro) / len(macro) if macro else 0.0
    # literature leave-one-out recall
    loo = {}
    for t in data.lit_cluster:
        b = acc.get(("L", t, t))
        loo[t] = b
    R = sum(1 for t in data.loo_eligible if loo[t] is not None and loo[t]["cluster"] == data.lit_cluster[t]) / \
        max(len(data.loo_eligible), 1)
    # background of plasmid-specific families on chromosomes
    bg_units = set()
    for (s, u, t), b in acc.items():
        if s in ("H", "M") and classes[b["cluster"]] == "plasmid_specific":
            bg_units.add((s, u))
    B = len(bg_units) / max(len(units["H"]) + len(units["M"]), 1)
    row = {"evalue": theta[0], "ref_cov": theta[1], "target_cov": theta[2], "dom_evalue": DOM_EVALUE,
           "feasible": feasible, "margin_bits": MARGIN,
           "paralog_identity": ";".join("%s:%s" % (f, tau[f]) for f in pp_fams),
           "null_tested": n_null, "null_credited": n_null_cred,
           "null_rate": round(n_null_cred / n_null, 4) if n_null else 0.0,
           "plasmid_paralog_tested": n_true, "plasmid_paralog_credited": n_true_cred,
           "D_macro": round(D_macro, 4), "D": round(D, 4), "n_plasmids_detected": sum(det.values()),
           "R": round(R, 4), "B": round(B, 4),
           "paralog_prone_families": ";".join(f for f in data.clusters if classes[f] == "paralog_prone")}
    if not detail:
        return row
    return row, {"acc": acc, "prev": prev, "classes": classes, "rate": rate, "true_rate": true_rate, "tau": tau,
                 "tau_pooled": tau_pooled, "det": det, "credited": credited, "states": states, "loo": loo,
                 "null_rows": null_rows, "true_rows": true_rows, "by_class": by_class, "has": has}


# ================================================================================ outputs
def write_outputs(data, out, extra_manifest):
    os.makedirs(out, exist_ok=True)
    grid = [(e, rc, tc) for e in GRID_EVALUE for rc in GRID_REF_COV for tc in GRID_TARGET_COV]
    rows = [evaluate(data, th) for th in grid]
    sel = select_row(rows)
    for r in rows:
        r["selected"] = int(r is sel)
    mio.write_tsv_atomic(pd.DataFrame(rows), os.path.join(out, "archrep_calibration_grid.tsv"))
    theta = (sel["evalue"], sel["ref_cov"], sel["target_cov"])
    _, d = evaluate(data, theta, detail=True)
    n_lit = collections.Counter(data.lit_cluster.values())
    fam_rows = []
    for f in data.clusters:
        name = next(data.info[r]["family"] for r in data.fam_refs[f])
        el = [t for t in data.loo_eligible if data.lit_cluster[t] == f]
        rec = sum(1 for t in el if d["loo"][t] is not None and d["loo"][t]["cluster"] == f)
        fam_rows.append({"cluster": f, "family": name, "prior_class": data.prior[f], "class": d["classes"][f],
                         "n_references": len(data.fam_refs[f]), "n_literature": n_lit.get(f, 0),
                         "loo_eligible": len(el), "loo_recalled": rec,
                         "prev_H": round(d["prev"]["H"][f], 4), "n_H": len(d["has"]["H"][f]),
                         "prev_M": round(d["prev"]["M"][f], 4), "n_M": len(d["has"]["M"][f]),
                         "prev_E": round(d["prev"]["E"][f], 4), "n_E": len(d["has"]["E"][f]),
                         "n_plasmids_with_hit": len(d["has"]["P"][f])})
    mio.write_tsv_atomic(pd.DataFrame(fam_rows), os.path.join(out, "archrep_calibration_families.tsv"))
    par = []
    for f in sorted(d["rate"]):
        for tt in TAU_GRID + (NEVER,):
            nt, nc = d["rate"][f][tt]
            pt, pc = d["true_rate"][f][tt]
            lo, hi = wilson(nc, nt)
            tlo, thi = wilson(pc, pt)
            par.append({"family": f, "identity_cutoff": tt, "chromosomal_tested": nt, "chromosomal_credited": nc,
                        "false_credit_rate": round(nc / nt, 4) if nt else "", "false_ci_low": round(lo, 4) if nt else "",
                        "false_ci_high": round(hi, 4) if nt else "", "plasmid_tested": pt, "plasmid_credited": pc,
                        "true_credit_rate": round(pc / pt, 4) if pt else "", "true_ci_low": round(tlo, 4) if pt else "",
                        "true_ci_high": round(thi, 4) if pt else "",
                        "selected": int(f != "pooled" and d["tau"].get(f) == tt) if f != "pooled" else
                        int(d["tau_pooled"] == tt)})
    mio.write_tsv_atomic(pd.DataFrame(par), os.path.join(out, "archrep_calibration_paralog.tsv"))
    plas = data.meta["plasmids"]
    st = []
    for level in ("phylum", "class", "order", "mge_class", "host_source"):
        g = collections.defaultdict(list)
        for p, v in d["det"].items():
            g[plas[p][level]].append(v)
        for k, v in sorted(g.items(), key=lambda x: (-len(x[1]), x[0])):
            lo, hi = wilson(sum(v), len(v))
            st.append({"level": level, "stratum": k, "n_plasmids": len(v), "n_detected": sum(v),
                       "detection_rate": round(sum(v) / len(v), 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4),
                       "in_macro_average": int(level == "class" and len(v) >= MIN_CLASS_PLASMIDS)})
    st.append({"level": "state", "stratum": "paralog-prone plasmid proteins", "n_plasmids": "", "n_detected": "",
               "detection_rate": "", "ci_low": "", "ci_high": "", "in_macro_average": 0})
    for k, v in sorted(d["states"].items()):
        st.append({"level": "paralog_state", "stratum": k, "n_plasmids": v, "n_detected": "", "detection_rate": "",
                   "ci_low": "", "ci_high": "", "in_macro_average": 0})
    mio.write_tsv_atomic(pd.DataFrame(st), os.path.join(out, "archrep_calibration_strata.tsv"))
    loo_rows = []
    for t, f in sorted(data.lit_cluster.items()):
        b = d["loo"][t]
        rec = data.records.get(("L", t, t))
        ranked = sorted((h for h in rec["hits"] if h["ref"] not in rec["excl"]), key=lambda h: (-h["bits"], h["ref"])) \
            if rec else []
        top = ranked[0] if ranked else None
        loo_rows.append({"reference": t, "cluster": f, "eligible": int(t in data.loo_eligible),
                         "n_excluded": len(rec["excl"]) if rec else 0,
                         "best_other_ref": top["ref"] if top else "", "best_other_cluster":
                         data.info[top["ref"]]["cluster"] if top else "", "bitscore": round(top["bits"], 1) if top else "",
                         "accepted": int(b is not None), "same_family": int(b is not None and b["cluster"] == f),
                         "evalue": f"{b['evalue']:.3g}" if b else "", "ref_cov": b["ref_cov"] if b else "",
                         "target_cov": b["target_cov"] if b else "", "identity": b["identity"] if b else ""})
    mio.write_tsv_atomic(pd.DataFrame(loo_rows), os.path.join(out, "archrep_calibration_loo.tsv"))
    selrows = [("threshold", "evalue", sel["evalue"]), ("threshold", "dom_evalue", DOM_EVALUE),
               ("threshold", "ref_cov", sel["ref_cov"]), ("threshold", "target_cov", sel["target_cov"]),
               ("threshold", "margin_bits", MARGIN)] + [("family", f, d["classes"][f]) for f in data.clusters] + \
        [("paralog_identity", f, d["tau"][f]) for f in data.clusters if f in d["tau"]]
    mio.write_tsv_atomic(pd.DataFrame(selrows, columns=["section", "key", "value"]),
                         os.path.join(out, "archrep_calibration_selected.tsv"))
    man = dict(extra_manifest)
    man.update({f"const_{k}": json.dumps(v) for k, v in CONSTANTS.items()})
    man.update({"selected_evalue": sel["evalue"], "selected_ref_cov": sel["ref_cov"],
                "selected_target_cov": sel["target_cov"], "selected_margin_bits": MARGIN,
                "selected_paralog_identity": sel["paralog_identity"], "selected_null_rate": sel["null_rate"],
                "revision": "2026-10-21 r2: identity cutoff added to the paralog rule after the pre-specified rule "
                            "(commit daa8d3c, morty job c040a65f) was infeasible at every grid point",
                "selected_D_macro": sel["D_macro"], "selected_D": sel["D"], "selected_R": sel["R"],
                "selected_B": sel["B"], "n_grid_rows": len(rows), "n_feasible": sum(1 for r in rows if r["feasible"]),
                "n_L": len(data.lit_cluster), "n_L_eligible": len(data.loo_eligible),
                "n_P_plasmids": len(plas), "n_H_assemblies": len(data.meta["H_units"]),
                "n_M_genomes": len(data.meta["M_units"]), "n_E_genomes": len(data.meta["E_units"]),
                "n_records": len(data.records), "n_pairs": len(data.pairs)})
    for s, n in sorted(data.meta.get("n_proteins", {}).items()):
        man[f"n_proteins_{s}"] = n
    mio.write_tsv_atomic(pd.DataFrame(sorted(man.items()), columns=["key", "value"]),
                         os.path.join(out, "archrep_calibration_manifest.tsv"))
    return sel, d


def load_work(work):
    with gzip.open(os.path.join(work, "records.jsonl.gz"), "rt") as fh:
        records = [json.loads(ln) for ln in fh]
    with gzip.open(os.path.join(work, "pairs.jsonl.gz"), "rt") as fh:
        pairs = [json.loads(ln) for ln in fh]
    for k, v in pairs:
        for kk in list(v):
            v[kk] = tuple(v[kk])
    meta = json.load(open(os.path.join(work, "meta.json")))
    return records, pairs, meta


def code_manifest():
    def git(*args):
        try:
            return subprocess.run(["git", "-C", REPO, *args], capture_output=True, text=True, check=True).stdout.strip()
        except Exception:
            return ""
    return {"code_commit": os.environ.get("MI_CODE_COMMIT") or git("rev-parse", "HEAD") or "unknown",
            "sha256_bin/archaeal_replication.py": sha256(os.path.join(REPO, "bin", "archaeal_replication.py")),
            "sha256_tools/archrep_calibrate.py": sha256(os.path.abspath(__file__)),
            "sha256_refs/archaeal_replication/refs.faa": sha256(os.path.join(ar.REFS_DIR, "refs.faa")),
            "sha256_refs/archaeal_replication/families.tsv": sha256(os.path.join(ar.REFS_DIR, "families.tsv")),
            "python": platform.python_version()}


def cmd_run(a):
    import pyhmmer
    t0 = time.time()
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    os.makedirs(a.work, exist_ok=True)
    tasks, meta = prepare(a, a.work)
    print(f"[run] {len(tasks)} search tasks; proteins {dict(meta['n_proteins'])}", flush=True)
    records = []
    for s, n, out in _pool_map(_search_task, sorted(tasks, key=lambda t: -len(t[2])), a.cpus):
        records += out
    records.sort(key=lambda r: (r["set"], r["unit"], r["target"]))
    print(f"[run] search done: {len(records)} targets with hits, {time.time() - t0:.0f} s", flush=True)
    data = Data([dict(r) for r in records], [], meta)
    loose = (max(GRID_EVALUE), min(GRID_REF_COV), min(GRID_TARGET_COV))
    acc = accepted_at(data, loose)
    cand = collections.defaultdict(list)
    for (s, u, t), b in acc.items():
        cand[(s, u, b["cluster"])].append(t)
    ptasks = []
    for (s, u, t), b in sorted(acc.items()):
        f = b["cluster"]
        if s in ("H", "M"):
            others = [d for d in cand[(s, u, f)] if d != t]
            if not others:
                continue
            seqs = {d: data.records[(s, u, d)]["seq"] for d in others}
        elif s == "P":
            host = meta["plasmids"][u]["host"]
            others = cand.get(("H", host, f), [])
            if not others:
                continue
            seqs = {d: data.records[("H", host, d)]["seq"] for d in others}
        else:
            continue
        targets = {f"ref::{r}": data.info[r]["seq"] for r in data.fam_refs[f]}
        targets.update({f"copy::{d}": sq for d, sq in seqs.items()})
        ptasks.append(([s, u, t], data.records[(s, u, t)]["seq"], targets))
    pairs = []
    for key, sc in _pool_map(_pair_task, ptasks, a.cpus, chunksize=4):
        pairs.append((key, {k: [round(v[0], 3), round(v[1], 4)] for k, v in sc.items()}))
    print(f"[run] paralog scores for {len(pairs)} candidate copies, {time.time() - t0:.0f} s", flush=True)
    with gzip.open(os.path.join(a.work, "records.jsonl.gz"), "wt") as fh:
        for r in records:
            fh.write(json.dumps(r, separators=(",", ":")) + "\n")
    with gzip.open(os.path.join(a.work, "pairs.jsonl.gz"), "wt") as fh:
        for p in pairs:
            fh.write(json.dumps(p, separators=(",", ":")) + "\n")
    meta["n_proteins"] = dict(meta["n_proteins"])
    json.dump(meta, open(os.path.join(a.work, "meta.json"), "w"), indent=1, sort_keys=True)
    try:
        pv = subprocess.run([a.prodigal, "-v"], capture_output=True, text=True).stderr.strip().splitlines()[-1]
    except Exception:
        pv = "unknown"
    extra = code_manifest()
    extra.update({"pyhmmer_version": pyhmmer.__version__, "prodigal": a.prodigal, "prodigal_version": pv,
                  "hostname": socket.gethostname(), "sge_job_id": os.environ.get("JOB_ID", ""),
                  "nslots": os.environ.get("NSLOTS", ""), "cpus": a.cpus, "started_utc": started,
                  "search_wall_s": round(time.time() - t0, 1), "db": a.db, "methanogens": a.methanogens,
                  "ecoli": a.ecoli, "missing_hosts": ";".join(meta["missing_hosts"])})
    for k, v in meta["inputs"].items():
        extra[f"input_{k}"] = v
    for f in ("records.jsonl.gz", "pairs.jsonl.gz", "meta.json"):
        extra[f"sha256_work/{f}"] = sha256(os.path.join(a.work, f))
    json.dump(extra, open(os.path.join(a.work, "run_manifest.json"), "w"), indent=1, sort_keys=True)
    sel, _ = write_outputs(Data(*load_work(a.work)), a.out, extra)
    print(f"[run] selected {sel}; total {time.time() - t0:.0f} s", flush=True)
    return 0


def cmd_select(a):
    extra = json.load(open(os.path.join(a.work, "run_manifest.json")))
    sel, _ = write_outputs(Data(*load_work(a.work)), a.out, extra)
    print(f"[select] selected {sel}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--db", required=True)
    r.add_argument("--methanogens", required=True)
    r.add_argument("--ecoli", required=True)
    r.add_argument("--work", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--cpus", type=int, default=1)
    r.add_argument("--prodigal", default="prodigal")
    s = sub.add_parser("select")
    s.add_argument("--work", required=True)
    s.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_select(a)


if __name__ == "__main__":
    sys.exit(main())
