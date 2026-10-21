#!/usr/bin/env python3
"""
tier_validation.py
==================

Category-level validation of the MGE tiers (bin/classify_and_analyze_islands.py) on archaeal decoys and positives,
through the pipeline's own steps at the frozen code (leaf-T4 of .unlazy/tiers).

  select    (morty)  fix the validation sets BEFORE any scoring: tests/tiers/validation_sets/{decoys,plasmids,
                     viruses}.tsv and selection_manifest.tsv (commit them before 'classify')
  build     (morty)  pipeline inputs under --work: island_sequences.fna, island_calls.tsv, island_genes.tsv,
                     per_genome/<genome>/protein/protein.faa, genome_table.tsv
  classify  (morty, inside an SGE job)  run_mge_screen.sh, archaeal_replication.py, island_replication_arcogs.py (the
                     pre-classification search) and classify_and_analyze_islands.py, as run_pipeline.sh runs them for -t A
  score     (anywhere)  results, rates and gates -> tests/tiers/evidence/validation_{results,summary,gates,manifest}.tsv

Validation sets (rules fixed before scoring; seed SEED)
  decoys    N_DECOYS windows of the methanogen chromosomes of the reference run (runs_4bf6ac4/output_v2): lengths
            drawn from its QC-passing island lengths, genomes in proportion to their length, contigs in proportion to
            the start positions they allow; no overlap with any island call (QC-passing or not) extended by FLANK bp,
            nor with another decoy. Genes and TIGER Pfam names from the genome's own genome.gff (collect_islands.py
            functions), proteome = the genome's Prokka proteome.
  plasmids  held-out archaeal plasmids: no reference of refs/archaeal_replication was made from the plasmid and no
            plasmid protein hits a reference at >= HELDOUT_IDENTITY identity (calibration raw hits), size between
            MIN_LEN and MAX_PLASMID bp; at most PER_CLASS per GTDB class. Pseudo-genome = the host assembly's
            chromosome-labelled proteins (calibration gene calls) + the plasmid's proteins; island = the plasmid.
  viruses   RefSeq archaeal viruses: Virus-Host DB (genome.jp) rows whose host lineage is Archaea and whose refseq id
            is one NC_ accession (single segment), length >= MIN_LEN; at most PER_FAMILY per virus family.
            Pseudo-genome = a methanogen proteome of the reference run (the i-th genome in sorted order for the i-th
            virus, cycling) + the virus proteins (prodigal -p meta); island = the virus genome.
  Confirmation set (select --confirm-of DIR --sets DIR/confirm; seed SEED + CONFIRM_SEED_OFFSET): chosen by the same
  rules but disjoint from the sets in DIR - decoy windows also FLANK bp away from DIR's windows (ids VC....), held-out
  plasmids and viruses not in DIR (the Virus-Host DB download of DIR's selection reused) - to confirm a rule revised
  after a gate result on data that played no part in the revision (score --tag confirm).
  Every element is given element evidence (source TIGER), so decoys and positives are scored alike; for decoys
  this is conservative (Tier 1 rules that need element evidence can fire). Plasmids and viruses have no TIGER Pfam
  annotation (no TIGER run on them).

Gates (pre-specified)
  V1  decoys at Tier 1 or 2 in any category <= 5%; decoys at Tier 1 <= 1%.
  V2  every selected element has a classification row; held-out plasmids get integrated_plasmid or phage_plasmid at
      >= 10 x max(decoy rate of those categories, 1/N_decoys); archaeal viruses get provirus or phage_plasmid at
      >= 10 x max(decoy rate of those categories, 1/N_decoys). Recall per category and tier is tabulated.
"""
import argparse
import collections
import datetime
import gzip
import hashlib
import json
import os
import random
import re
import shutil
import socket
import subprocess
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "bin"))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402

SETS = os.path.join(REPO, "tests", "tiers", "validation_sets")
EVID = os.path.join(REPO, "tests", "tiers", "evidence")
SEED = 20261021
N_DECOYS = 200
FLANK = 5000
HELDOUT_IDENTITY = 0.95
MIN_LEN = 2000
MAX_PLASMID = 200000
PER_CLASS = 15
PER_FAMILY = 10
CONFIRM_SEED_OFFSET = 100   # seed of a confirmation set (select --confirm-of)
VHDB_URL = "https://www.genome.jp/ftp/db/virushostdb/virushostdb.tsv"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CAT_PLASMID = {"integrated_plasmid", "phage_plasmid"}
CAT_VIRUS = {"provirus", "phage_plasmid"}
META_TSV = "plasmids_clusters_d0.01.representatives.gcf_filled.seqfilled.withpath.mge.filtered.final.tsv"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(path):
    out, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for k, s in recs:
            fh.write(">%s\n" % k)
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")


def wilson(k, n, z=1.959963984540054):
    import math
    if n == 0:
        return (float("nan"), float("nan"))
    p, den = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (0.0 if k == 0 else max(0.0, c - h), 1.0 if k == n else min(1.0, c + h))


# ================================================================================ select
def _segments(row):
    coord = str(row.get("coord", "") or "")
    segs = []
    for s in coord.split("+") if coord else []:
        m = re.match(r"^(.+)/(\d+)-(\d+)$", s.strip())
        if m:
            a, b = int(m.group(2)), int(m.group(3))
            segs.append((m.group(1), min(a, b), max(a, b)))
    if not segs:
        segs = [(row["replicon"], int(float(row["start"])), int(float(row["end"])))]
    return segs


def select_decoys(run, rng, avoid=None, prefix="VD"):
    calls = mio.read_tsv(os.path.join(run, "results", "island_calls.tsv"))
    ok = calls[~calls.get("qc_pass", pd.Series(["1"] * len(calls))).str.lower().isin(("0", "false", "no"))]
    lengths = sorted(int(float(x)) for x in ok["length_bp"])
    excl = collections.defaultdict(list)
    for r in calls.to_dict("records"):
        for c, a, b in _segments(r):
            excl[(r["accession"], c)].append((a - FLANK, b + FLANK))
    pg = os.path.join(run, "per_genome")
    genomes = sorted(g for g in os.listdir(pg) if os.path.isfile(os.path.join(pg, g, "genome.fa")))
    contigs = {g: {k: len(v) for k, v in read_fasta(os.path.join(pg, g, "genome.fa")).items()} for g in genomes}
    glen = [sum(contigs[g].values()) for g in genomes]
    out, taken = [], collections.defaultdict(list)
    for r in (avoid.to_dict("records") if avoid is not None else []):    # windows of an earlier set, +- FLANK
        taken[(r["genome"], r["contig"])].append((int(r["start"]) - FLANK, int(r["end"]) + FLANK))
    while len(out) < N_DECOYS:
        L = rng.choice(lengths)
        for _attempt in range(1000):
            g = rng.choices(genomes, weights=glen)[0]
            cands = [(c, n - L + 1) for c, n in sorted(contigs[g].items()) if n >= L]
            if not cands:
                continue
            c = rng.choices([x[0] for x in cands], weights=[x[1] for x in cands])[0]
            s = rng.randint(1, contigs[g][c] - L + 1)
            e = s + L - 1
            if any(not (e < a or s > b) for a, b in excl[(g, c)] + taken[(g, c)]):
                continue
            taken[(g, c)].append((s - FLANK, e + FLANK))
            out.append({"element": "%s%04d" % (prefix, len(out) + 1), "genome": g, "contig": c, "start": s, "end": e,
                        "length_bp": L})
            break
    return pd.DataFrame(out), {"n_island_lengths": len(lengths), "n_genomes": len(genomes),
                               "island_calls_sha256": sha256(os.path.join(run, "results", "island_calls.tsv"))}


def select_plasmids(db, calwork, rng, exclude=frozenset()):
    sys.path.insert(0, os.path.join(REPO, "bin"))
    import archaeal_replication as ar
    pm = mio.read_tsv(os.path.join(db, META_TSV))
    fam = ar.read_table(os.path.join(ar.REFS_DIR, "families.tsv"))
    origin = set(fam["origin"])
    near = set()
    with gzip.open(os.path.join(calwork, "records.jsonl.gz"), "rt") as fh:
        for ln in fh:
            r = json.loads(ln)
            if r["set"] != "P":
                continue
            for h in r["hits"]:
                cols = sum(d[6] for d in h["domains"])
                if cols and sum(d[5] for d in h["domains"]) / cols >= HELDOUT_IDENTITY:
                    near.add(r["unit"])
                    break
    pool = []
    for r in pm.to_dict("records"):
        size = int(float(r["size_bp"]))
        if r["archplas_id"] in origin or r["archplas_id"] in near or not MIN_LEN <= size <= MAX_PLASMID:
            continue
        pool.append(r)
    n_pool = len(pool)
    pool = [r for r in pool if r["archplas_id"] not in exclude]
    by_class = collections.defaultdict(list)
    for r in sorted(pool, key=lambda x: x["archplas_id"]):
        by_class[r["gtdb_class"]].append(r)
    out = []
    for cl in sorted(by_class):
        rows = by_class[cl]
        pick = rows if len(rows) <= PER_CLASS else rng.sample(rows, PER_CLASS)
        for r in sorted(pick, key=lambda x: x["archplas_id"]):
            out.append({"element": r["archplas_id"], "host": r["host_assembly"], "gtdb_phylum": r["gtdb_phylum"],
                        "gtdb_class": cl, "gtdb_genus": r["gtdb_genus"], "size_bp": int(float(r["size_bp"])),
                        "mge_class": r["mge_class"]})
    info = {"n_plasmids": len(pm), "n_with_reference": len(set(pm["archplas_id"]) & origin),
            "n_near_reference": len(near), "n_pool": n_pool, "n_pool_after_exclusion": len(pool),
            "meta_sha256": sha256(os.path.join(db, META_TSV)),
            "calibration_records_sha256": sha256(os.path.join(calwork, "records.jsonl.gz"))}
    return pd.DataFrame(out), info


def select_viruses(work, rng, exclude=frozenset(), vhdb=""):
    p = os.path.join(work, "virushostdb.tsv")
    if vhdb:
        shutil.copyfile(vhdb, p)            # the earlier set's download: the same database release for both sets
    else:
        subprocess.run(["curl", "-s", "-f", "-m", "300", "-o", p, VHDB_URL], check=True)
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for r in t.to_dict("records"):
        hl = [x.strip() for x in r["host lineage"].split(";")]
        if len(hl) < 2 or hl[1] != "Archaea":
            continue
        ids = [x.strip() for x in r["refseq id"].split(",") if x.strip()]
        if len(ids) != 1 or not re.fullmatch(r"NC_\d+", ids[0]):
            continue
        vl = [x.strip() for x in r["virus lineage"].split(";")]
        famv = next((x for x in vl if x.endswith("viridae")), "unclassified " + (vl[-2] if len(vl) > 2 else "virus"))
        rows.append({"element": ids[0], "virus_name": r["virus name"], "virus_family": famv,
                     "host_name": r["host name"], "host_phylum": hl[2] if len(hl) > 2 else "",
                     "host_class": hl[3] if len(hl) > 3 else ""})
    seen, uniq = set(), []
    for r in sorted(rows, key=lambda x: (x["virus_family"], x["element"])):
        if r["element"] not in seen:
            seen.add(r["element"])
            uniq.append(r)
    by_fam = collections.defaultdict(list)
    for r in uniq:
        if r["element"] not in exclude:
            by_fam[r["virus_family"]].append(r)
    out = []
    for f in sorted(by_fam):
        rr = by_fam[f]
        out += sorted(rr if len(rr) <= PER_FAMILY else rng.sample(rr, PER_FAMILY), key=lambda x: x["element"])
    return pd.DataFrame(out), {"virushostdb_sha256": sha256(p), "virushostdb_rows": len(t),
                               "n_archaeal_single_refseq": len(uniq), "n_excluded": len(exclude),
                               "downloaded_utc": _now() if not vhdb else "reused " + vhdb}


def fetch_viruses(acc, dest):
    """RefSeq nucleotide FASTA via E-utilities efetch (batches of 100, <= 3 requests/s)."""
    recs = {}
    for i in range(0, len(acc), 100):
        q = ",".join(acc[i:i + 100])
        tmp = dest + ".part"
        subprocess.run(["curl", "-s", "-f", "-m", "300", "-o", tmp, "%s?db=nuccore&id=%s&rettype=fasta&retmode=text"
                        % (EFETCH, q)], check=True)
        for k, s in read_fasta(tmp).items():
            recs[k.split(".")[0]] = (k, s.upper())
        os.remove(tmp)
        time.sleep(0.5)
    return recs


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def cmd_select(a):
    sets = a.sets
    os.makedirs(sets, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)
    seed = SEED + (CONFIRM_SEED_OFFSET if a.confirm_of else 0)
    info = {"seed": seed, "selected_utc": _now(), "host": socket.gethostname(), "methanogen_run": a.methanogens,
            "db": a.db, "calibration_work": a.calwork}
    prev = {}
    if a.confirm_of:
        # a confirmation set: disjoint from the earlier set (decoy windows apart by FLANK, other plasmids and viruses)
        prev = {n: mio.read_tsv(os.path.join(a.confirm_of, n + ".tsv")) for n in ("decoys", "plasmids", "viruses")}
        info.update(confirm_of=os.path.relpath(a.confirm_of, REPO), **{
            "confirm_of_sha256_%s.tsv" % n: sha256(os.path.join(a.confirm_of, n + ".tsv")) for n in prev})
    dec, i1 = select_decoys(a.methanogens, random.Random(seed), prev.get("decoys"), "VC" if a.confirm_of else "VD")
    pla, i2 = select_plasmids(a.db, a.calwork, random.Random(seed + 1),
                              frozenset(prev["plasmids"]["element"]) if prev else frozenset())
    vir, i3 = select_viruses(a.work, random.Random(seed + 2),
                             frozenset(prev["viruses"]["element"]) if prev else frozenset(), a.virushostdb)
    seqs = fetch_viruses(list(vir["element"]), os.path.join(a.work, "viruses.fna"))
    vir["refseq_version"] = [seqs.get(x, ("", ""))[0] for x in vir["element"]]
    vir["length_bp"] = [len(seqs.get(x, ("", ""))[1]) for x in vir["element"]]
    vir["sha256"] = [hashlib.sha256(seqs[x][1].encode()).hexdigest() if x in seqs else "" for x in vir["element"]]
    missing = [x for x in vir["element"] if x not in seqs]
    short = list(vir.loc[vir["length_bp"] < MIN_LEN, "element"])
    vir = vir[(vir["length_bp"] >= MIN_LEN)].reset_index(drop=True)
    write_fasta(os.path.join(a.work, "viruses.fna"), [(seqs[x][0], seqs[x][1]) for x in vir["element"]])
    for name, df in (("decoys", dec), ("plasmids", pla), ("viruses", vir)):
        mio.write_tsv_atomic(df, os.path.join(sets, name + ".tsv"))
    info.update({f"decoys_{k}": v for k, v in i1.items()})
    info.update({f"plasmids_{k}": v for k, v in i2.items()})
    info.update({f"viruses_{k}": v for k, v in i3.items()})
    info.update(n_decoys=len(dec), n_plasmids=len(pla), n_viruses=len(vir), viruses_missing=";".join(missing),
                viruses_below_min_len=";".join(short),
                rules=json.dumps(dict(N_DECOYS=N_DECOYS, FLANK=FLANK, HELDOUT_IDENTITY=HELDOUT_IDENTITY,
                                      MIN_LEN=MIN_LEN, MAX_PLASMID=MAX_PLASMID, PER_CLASS=PER_CLASS,
                                      PER_FAMILY=PER_FAMILY)))
    for name in ("decoys", "plasmids", "viruses"):
        info[f"sha256_{name}.tsv"] = sha256(os.path.join(sets, name + ".tsv"))
    mio.write_tsv_atomic(pd.DataFrame(sorted(info.items()), columns=["key", "value"]),
                         os.path.join(sets, "selection_manifest.tsv"))
    print(f"[select] decoys {len(dec)}, plasmids {len(pla)} ({pla['gtdb_class'].nunique()} classes), viruses "
          f"{len(vir)} ({vir['virus_family'].nunique()} families); missing {len(missing)}, short {len(short)}")
    return 0


# ================================================================================ build
CALL_COLS = ["genome", "accession", "island_uid", "island_id", "tiger_island_id", "replicon", "start", "end", "strand",
             "length_bp", "source", "source_class", "type", "type_class", "site", "site_class", "integrase_type",
             "integrase", "coord", "qc_pass", "seq_in_fasta", "validation_set"]


def _call(acc, iid, rep, s, e, site_class, vset):
    return {"genome": acc, "accession": acc, "island_uid": keys.island_uid(acc, iid), "island_id": iid,
            "tiger_island_id": iid, "replicon": rep, "start": s, "end": e, "strand": "+", "length_bp": e - s + 1,
            "source": "TIGER", "source_class": "TIGER", "type": "other", "type_class": "other", "site": "",
            "site_class": site_class, "integrase_type": "", "integrase": "", "coord": "%s/%d-%d" % (rep, s, e),
            "qc_pass": "1", "seq_in_fasta": "1", "validation_set": vset}


def _gene(acc, iid, rep, gid, s, e, strand, src):
    return {"genome": acc, "accession": acc, "island_uid": keys.island_uid(acc, iid), "island_id": iid,
            "island_type": "other", "island_source": src, "replicon": rep, "gene_id": gid, "gene_type": "CDS",
            "gene_start": s, "gene_end": e, "gene_strand": strand, "category": "", "category_evidence": "",
            "product": "", "pfam": "", "pfam_all": "", "cog": "", "annot": ""}


def _faa_coords(path):
    """{protein id: (start, end, strand)} from prodigal headers ('>id # start # end # strand # ...')."""
    out = {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                p = [x.strip() for x in ln[1:].split("#")]
                if len(p) >= 4:
                    out[p[0].split()[0]] = (int(p[1]), int(p[2]), "+" if p[3] == "1" else "-")
    return out


def cmd_build(a):
    import collect_islands as ci
    w = a.work
    pg_out = os.path.join(w, "per_genome")
    if os.path.isdir(pg_out):
        shutil.rmtree(pg_out)
    os.makedirs(pg_out)
    calls, genes, seqs, gt = [], [], [], {}
    dec = mio.read_tsv(os.path.join(a.sets, "decoys.tsv"))
    run = a.methanogens
    for g, sub in dec.groupby("genome"):
        gdir = os.path.join(run, "per_genome", g)
        os.makedirs(os.path.join(pg_out, g, "protein"))
        shutil.copyfile(os.path.join(gdir, "protein", "protein.faa"), os.path.join(pg_out, g, "protein", "protein.faa"))
        fa = read_fasta(os.path.join(gdir, "genome.fa"))
        by_rep = ci.read_genome_gff(os.path.join(gdir, "genome.gff"))
        gt[g] = sum(len(v) for v in fa.values())
        for r in sub.to_dict("records"):
            s, e = int(r["start"]), int(r["end"])
            calls.append(_call(g, r["element"], r["contig"], s, e, "decoy", "decoy"))
            seqs.append((keys.island_uid(g, r["element"]), fa[r["contig"]][s - 1:e]))
            feats = []
            for c, gene in ci.genes_in_intervals([(r["contig"], s, e)], by_rep):
                cat, ev = ci.classify_feature(gene["type"], gene["annot"], gene["product"], gene["pfams"])
                feats.append(dict(gene, replicon=c, category=cat, evidence=ev))
            ci.apply_ta_pairing(feats)
            for f in feats:
                row = _gene(g, r["element"], f["replicon"], f["id"], f["L"], f["R"], f["strand"], "TIGER")
                row.update(gene_type=f["type"], category=f["category"], category_evidence=f["evidence"],
                           product=f["product"], pfam=f["pfam"], pfam_all=",".join(f["pfams"]), cog=f["cog"],
                           annot=f["annot"])
                genes.append(row)
    # plasmids: host chromosome proteins + plasmid proteins
    pla = mio.read_tsv(os.path.join(a.sets, "plasmids.tsv"))
    pfa = read_fasta(os.path.join(a.db, "representative_plasmids.fasta"))
    pfaa = os.path.join(a.db, "representative_plasmids.faa")
    pprot = read_fasta(pfaa)
    pcoord = _faa_coords(pfaa)
    hosts_dir = os.path.join(a.db, "hosts")
    host_files = {"_".join(f.split("_")[:2]): f for f in os.listdir(hosts_dir) if f.endswith(".fna")}
    for r in pla.to_dict("records"):
        pid, acc = r["element"], "VP_" + r["element"]
        hfaa = os.path.join(a.calwork, "host_genes", r["host"] + ".faa")
        labels = {}
        if r["host"] in host_files:
            with open(os.path.join(hosts_dir, host_files[r["host"]])) as fh:
                for ln in fh:
                    if ln.startswith(">"):
                        parts = ln[1:].rstrip().split(None, 1)
                        d = (parts[1] if len(parts) > 1 else "").lower()
                        labels[parts[0]] = "plasmid" if "plasmid" in d else (
                            "chromosome" if ("chromosome" in d or "complete genome" in d) else "unlabelled")
        hp = read_fasta(hfaa) if os.path.isfile(hfaa) else {}
        chrom = {k: v for k, v in hp.items() if labels.get(k.rsplit("_", 1)[0]) == "chromosome"} or \
            {k: v for k, v in hp.items() if labels.get(k.rsplit("_", 1)[0]) == "unlabelled"}
        mine = {k: v for k, v in pprot.items() if k.rsplit("_", 1)[0] == pid}
        os.makedirs(os.path.join(pg_out, acc, "protein"))
        write_fasta(os.path.join(pg_out, acc, "protein", "protein.faa"), list(chrom.items()) + list(mine.items()))
        L = len(pfa[pid])
        gt[acc] = L
        calls.append(_call(acc, pid, pid, 1, L, "plasmid", "plasmid"))
        seqs.append((keys.island_uid(acc, pid), pfa[pid]))
        for k in sorted(mine, key=lambda x: int(x.rsplit("_", 1)[1])):
            s, e, st = pcoord[k]
            genes.append(_gene(acc, pid, pid, k, s, e, st, "TIGER"))
    # viruses: methanogen background proteome + virus proteins
    vir = mio.read_tsv(os.path.join(a.sets, "viruses.tsv"))
    vfa = {k.split(".")[0]: (k, s) for k, s in read_fasta(os.path.join(w, "viruses.fna")).items()}
    bg = sorted(g for g in os.listdir(os.path.join(run, "per_genome"))
                if os.path.isfile(os.path.join(run, "per_genome", g, "protein", "protein.faa")))
    backgrounds = []
    vdir = os.path.join(w, "virus_genes")
    os.makedirs(vdir, exist_ok=True)
    for i, r in enumerate(vir.to_dict("records")):
        accn = r["element"]
        acc = "VV_" + accn
        name, s = vfa[accn]
        fna, faa = os.path.join(vdir, accn + ".fna"), os.path.join(vdir, accn + ".faa")
        write_fasta(fna, [(accn, s)])
        subprocess.run([a.prodigal, "-i", fna, "-a", faa, "-p", "meta", "-g", "11", "-q", "-o", os.devnull], check=True)
        vp = {("%s_%s" % (acc, k.rsplit("_", 1)[1])): v.rstrip("*") for k, v in read_fasta(faa).items()}
        vc = {("%s_%s" % (acc, k.rsplit("_", 1)[1])): c for k, c in _faa_coords(faa).items()}
        back = bg[i % len(bg)]
        bprot = read_fasta(os.path.join(run, "per_genome", back, "protein", "protein.faa"))
        os.makedirs(os.path.join(pg_out, acc, "protein"))
        write_fasta(os.path.join(pg_out, acc, "protein", "protein.faa"), list(bprot.items()) + list(vp.items()))
        gt[acc] = len(s)
        calls.append(_call(acc, accn, accn, 1, len(s), "virus", "virus"))
        seqs.append((keys.island_uid(acc, accn), s))
        for k in sorted(vp, key=lambda x: int(x.rsplit("_", 1)[1])):
            gs, ge, st = vc[k]
            genes.append(_gene(acc, accn, accn, k, gs, ge, st, "TIGER"))
        backgrounds.append({"element": accn, "pseudo_genome": acc, "background_genome": back})
    mio.write_tsv_atomic(pd.DataFrame(backgrounds), os.path.join(w, "virus_backgrounds.tsv"))
    mio.write_tsv_atomic(pd.DataFrame(calls, columns=CALL_COLS), os.path.join(w, "island_calls.tsv"))
    mio.write_tsv_atomic(pd.DataFrame(genes), os.path.join(w, "island_genes.tsv"))
    write_fasta(os.path.join(w, "island_sequences.fna"), seqs)
    n_isl = collections.Counter(c["accession"] for c in calls)
    gtab = [{"genome": g, "accession": g, "status": "ok", "n_islands": n_isl[g], "genome_length_bp": gt[g],
             "n_contigs": 1, "n50_bp": gt[g], "tiger_mode": "validation"} for g in sorted(gt)]
    mio.write_tsv_atomic(pd.DataFrame(gtab), os.path.join(w, "genome_table.tsv"))
    print(f"[build] {len(calls)} elements, {len(genes)} genes, {len(gt)} genomes -> {w}")
    return 0


# ================================================================================ classify
CODE_DIGESTS = ["bin/run_mge_screen.sh", "bin/archaeal_replication.py", "bin/island_replication_arcogs.py",
               "refs/archaeal_replication/refs.faa", "refs/archaeal_replication/families.tsv",
               "refs/archaeal_replication/screen_config.tsv", "hmms/arcog_replication.tsv",
               "bin/classify_and_analyze_islands.py"]


STEP_OUT = {"mge_screen": "mge", "archaeal_replication": "archaeal_replication",
            "replication_arcogs_search": "replication_arcogs_search"}
STEP_NEED = {"mge_screen": "mge/mge_screen_manifest.tsv", "archaeal_replication": "archaeal_replication/archrep_manifest.tsv",
             "replication_arcogs_search": "replication_arcogs_search/replication_arcog_hits.tsv"}
RERUN_COMPARISON = "rerun_comparison.tsv"


def plan_searches(w, names, reuse, rerun):
    """(steps to run, manifest entries of the kept steps, {re-run step: origin of its earlier outputs}).

    Without `reuse` every search runs. With `reuse` (a commit) the searches of the earlier classify run in `w` are kept
    when they come from that commit (followed back through earlier reuses); the steps named in `rerun` run again at
    the current code (their code changed since), the others must exist and come from `reuse`."""
    rerun = [s for s in rerun if s]
    if rerun and not reuse:
        raise SystemExit("--rerun-steps needs --reuse-searches (the searches not named are reused)")
    unknown = sorted(set(rerun) - set(names))
    if unknown:
        raise SystemExit("--rerun-steps: unknown step(s) %s; the searches are %s" % (unknown, list(names)))
    if not reuse:
        return list(names), [], {}
    mf = os.path.join(w, "classify_manifest.tsv")
    old = dict(mio.read_tsv(mf).values) if os.path.isfile(mf) else {}
    origin = {}
    for name in names:                    # follow an earlier reuse back to the run that produced the outputs
        v = str(old.get("step_" + name, ""))
        m = re.fullmatch(r"reused from code ([0-9a-f]{40}): (.*)", v)
        origin[name] = (m.group(1), m.group(2)) if m else (old.get("code_commit", ""), v)
    keep = [n for n in names if n not in rerun]
    miss = [STEP_NEED[n] for n in keep if not os.path.isfile(os.path.join(w, STEP_NEED[n]))]
    bad = {n: origin[n][0] for n in keep if origin[n][0] != reuse}
    if miss or bad:
        raise SystemExit("--reuse-searches %s: missing %s; outputs from other code: %s" % (reuse, miss, bad))
    reused = [("step_%s" % n, "reused from code %s: %s" % origin[n]) for n in keep]
    return [n for n in names if n in rerun], reused, {n: origin[n] for n in rerun}


def set_aside(w, name, origin_commit):
    """Move the earlier outputs of a re-run step to <dir>.from_<commit7> (kept for the comparison); a directory set
    aside by an interrupted earlier attempt is kept and the partial outputs are removed."""
    d = os.path.join(w, STEP_OUT[name])
    keep = "%s.from_%s" % (d, (origin_commit or "unknown")[:7])
    if os.path.isdir(keep):
        shutil.rmtree(d, ignore_errors=True)
    elif os.path.isdir(d):
        os.rename(d, keep)
    return keep


def _kv(path):
    try:
        df = mio.read_tsv(path)
    except Exception:  # noqa: BLE001 - not a table
        return None
    return dict(zip(df["key"].astype(str), df["value"].astype(str))) if list(df.columns) == ["key", "value"] else None


def compare_outputs(step, before, after):
    """Rows comparing the files of a re-run step with its earlier outputs: identical (sha256), or what differs
    (the keys of a key/value manifest, else the number of lines only in one of them)."""
    def files(d):
        out = {}
        for root, _dirs, fs in os.walk(d):
            for f in fs:
                out[os.path.relpath(os.path.join(root, f), d)] = os.path.join(root, f)
        return out
    fb, fa = (files(before) if os.path.isdir(before) else {}), files(after)
    rows = []
    for rel in sorted(set(fb) | set(fa)):
        if rel not in fa or rel not in fb:
            rows.append({"step": step, "file": rel, "status": "only_before" if rel in fb else "only_after", "detail": ""})
            continue
        if sha256(fb[rel]) == sha256(fa[rel]):
            rows.append({"step": step, "file": rel, "status": "identical", "detail": ""})
            continue
        kb, ka = _kv(fb[rel]), _kv(fa[rel])
        if kb is not None and ka is not None:
            keys_ = sorted(k for k in set(kb) | set(ka) if kb.get(k) != ka.get(k))
            detail = "keys " + ",".join(keys_)
        else:
            lb = collections.Counter(open(fb[rel], "rb").read().splitlines())
            la = collections.Counter(open(fa[rel], "rb").read().splitlines())
            detail = "lines only before %d, only after %d" % (sum((lb - la).values()), sum((la - lb).values()))
        rows.append({"step": step, "file": rel, "status": "differs", "detail": detail})
    return rows


def cmd_classify(a):
    w, B, t = a.work, os.path.join(REPO, "bin"), str(a.cpus)
    steps = [
        ("mge_screen", ["bash", os.path.join(B, "run_mge_screen.sh"), "-f", os.path.join(w, "island_sequences.fna"),
                        "-o", os.path.join(w, "mge"), "-t", t, "--genomad-db", a.genomad_db, "--checkv-db", a.checkv_db,
                        "--vs2-db", a.vs2_db, "--conjscan-profiles", a.conjscan]),
        ("archaeal_replication", [sys.executable, os.path.join(B, "archaeal_replication.py"), "--island-genes",
                                  os.path.join(w, "island_genes.tsv"), "--outbase", os.path.join(w, "per_genome"),
                                  "--outdir", os.path.join(w, "archaeal_replication"), "--domain", "A", "--cpus", t]),
        ("replication_arcogs_search", [sys.executable, os.path.join(B, "island_replication_arcogs.py"),
                                       "--island-calls", os.path.join(w, "island_calls.tsv"), "--island-genes",
                                       os.path.join(w, "island_genes.tsv"), "--outbase", os.path.join(w, "per_genome"),
                                       "--hmm-db", a.hmm_db, "--arcog-table", os.path.join(REPO, "hmms",
                                                                                         "arcog_replication.tsv"),
                                       "--outdir", os.path.join(w, "replication_arcogs_search"), "--cpus", t,
                                       "--genome-table", os.path.join(w, "genome_table.tsv"), "--domain", "A"]),
    ]
    # the searches' outputs of an earlier classify run may be kept (--reuse-searches; their code must be unchanged,
    # which check_tiers verifies with git per step): only the classifier and the --rerun-steps searches run again
    log = []
    run_names, reused, rerun_origin = plan_searches(w, [n for n, _c in steps], a.reuse_searches,
                                                    a.rerun_steps.split(","))
    for k, v in reused:
        print(f"[classify] {k[5:]}: {v}", flush=True)
    cmp_path = os.path.join(w, RERUN_COMPARISON)
    if os.path.exists(cmp_path):
        os.remove(cmp_path)
    before = {n: set_aside(w, n, o[0]) for n, o in rerun_origin.items()}
    steps = [(n, c) for n, c in steps if n in run_names]
    for name, cmd in steps:
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        open(os.path.join(w, name + ".log"), "w").write(p.stdout + "\n" + p.stderr)
        log.append((name, p.returncode, round(time.time() - t0, 1)))
        print(f"[classify] {name}: rc {p.returncode} ({log[-1][2]} s)", flush=True)
        if p.returncode not in (0,):
            raise SystemExit(f"{name} failed (rc {p.returncode}); see {name}.log")
    if before:
        rows = [r for n in sorted(before) for r in compare_outputs(n, before[n], os.path.join(w, STEP_OUT[n]))]
        for r in rows:
            r["earlier_code"] = rerun_origin[r["step"]][0]
        mio.write_tsv_atomic(pd.DataFrame(rows, columns=["step", "file", "status", "detail", "earlier_code"]), cmp_path)
        print("[classify] re-run outputs vs earlier: %s" % dict(collections.Counter(r["status"] for r in rows)),
              flush=True)
    M = os.path.join(w, "mge")
    cls = [sys.executable, os.path.join(B, "classify_and_analyze_islands.py"), "--island-calls",
           os.path.join(w, "island_calls.tsv"), "--genomad-dir", M, "--island-genes", os.path.join(w, "island_genes.tsv"),
           "--island-sequences", os.path.join(w, "island_sequences.fna"), "--genome-table",
           os.path.join(w, "genome_table.tsv"), "--domain", "A", "--archrep-dir", os.path.join(w, "archaeal_replication"),
           "--outdir", os.path.join(w, "classification"), "--no-figures", "--permutations", "999"]
    for opt, rel in (("--checkv", "checkv/quality_summary.tsv"), ("--virsorter", "vs2/final-viral-score.tsv")):
        if os.path.isfile(os.path.join(M, rel)) and os.path.getsize(os.path.join(M, rel)):
            cls += [opt, os.path.join(M, rel)]
    hits = os.path.join(w, "replication_arcogs_search", "replication_arcog_hits.tsv")
    if os.path.isfile(hits):
        cls += ["--arcog-hits", hits]
    t0 = time.time()
    p = subprocess.run(cls, capture_output=True, text=True)
    open(os.path.join(w, "classify_mge.log"), "w").write(p.stdout + "\n" + p.stderr)
    log.append(("classify_mge", p.returncode, round(time.time() - t0, 1)))
    print(f"[classify] classify_mge: rc {p.returncode}", flush=True)
    commit = os.environ.get("MI_CODE_COMMIT", "unknown")
    man = [("code_commit", commit), ("hostname", socket.gethostname()), ("sge_job_id", os.environ.get("JOB_ID", "")),
           ("nslots", os.environ.get("NSLOTS", "")), ("finished_utc", _now())] + \
          reused + [("step_%s" % n, "rc=%s seconds=%s" % (rc, s)) for n, rc, s in log] + \
          [("sha256_code/%s" % f, sha256(os.path.join(REPO, f))) for f in CODE_DIGESTS] + \
          [("sha256_validation_sets/%s" % os.path.relpath(os.path.join(a.sets, f), SETS), sha256(os.path.join(a.sets, f)))
           for f in sorted(os.listdir(a.sets)) if os.path.isfile(os.path.join(a.sets, f))]
    mio.write_tsv_atomic(pd.DataFrame(man, columns=["key", "value"]), os.path.join(w, "classify_manifest.tsv"))
    return p.returncode


# ================================================================================ score
def cmd_score(a):
    w = a.work
    cls = mio.read_tsv(os.path.join(w, "classification", "island_mge_classification.tsv"))
    calls = mio.read_tsv(os.path.join(w, "island_calls.tsv"))
    vset = dict(zip(calls["island_uid"], calls["validation_set"]))
    by = {r["island_uid"]: r for r in cls.to_dict("records")}
    sel = {"decoy": mio.read_tsv(os.path.join(a.sets, "decoys.tsv")),
           "plasmid": mio.read_tsv(os.path.join(a.sets, "plasmids.tsv")),
           "virus": mio.read_tsv(os.path.join(a.sets, "viruses.tsv"))}
    ev = lambda name: os.path.join(EVID, "validation%s_%s.tsv" % ("_" + a.tag if a.tag else "", name))
    rows, missing = [], []
    for s, df in sel.items():
        for r in df.to_dict("records"):
            acc = r["genome"] if s == "decoy" else ("VP_" if s == "plasmid" else "VV_") + r["element"]
            uid = keys.island_uid(acc, r["element"])
            c = by.get(uid)
            if c is None:
                missing.append(uid)
                continue
            rows.append({"set": s, "element": r["element"], "island_uid": uid,
                         "stratum": r.get("gtdb_class") or r.get("virus_family") or r.get("genome"),
                         "mge_category": c["mge_category"], "mge_tier": c["mge_tier"], "mge_tier_rule": c["mge_tier_rule"],
                         "mge_secondary_modules": c["mge_secondary_modules"], "mge_flags": c["mge_flags"],
                         "mge_evidence_lines": c["mge_evidence_lines"], "mge_class": c["mge_class"],
                         "archrep_credited_genes": c["archrep_credited_genes"],
                         "arcog_replication_genes": c["arcog_replication_genes"]})
    res = pd.DataFrame(rows)
    os.makedirs(EVID, exist_ok=True)
    mio.write_tsv_atomic(res, ev("results"))
    summ = []
    for s, g in res.groupby("set"):
        n = len(g)
        for (cat, tier), gg in g.groupby(["mge_category", "mge_tier"]):
            lo, hi = wilson(len(gg), n)
            summ.append({"set": s, "mge_category": cat, "mge_tier": tier, "n": len(gg), "of": n,
                         "rate": round(len(gg) / n, 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4)})
    mio.write_tsv_atomic(pd.DataFrame(summ), ev("summary"))
    d = res[res["set"] == "decoy"]
    nd = len(d)
    t12 = int(d["mge_tier"].isin(["1", "2"]).sum())
    t1 = int((d["mge_tier"] == "1").sum())
    floor = 1.0 / nd if nd else 1.0
    dp = d["mge_category"].isin(CAT_PLASMID).mean() if nd else 0.0
    dv = d["mge_category"].isin(CAT_VIRUS).mean() if nd else 0.0
    p = res[res["set"] == "plasmid"]
    v = res[res["set"] == "virus"]
    pr = p["mge_category"].isin(CAT_PLASMID).mean() if len(p) else 0.0
    vr = v["mge_category"].isin(CAT_VIRUS).mean() if len(v) else 0.0
    gates = [("n_decoys", nd, ""), ("n_plasmids", len(p), ""), ("n_viruses", len(v), ""),
             ("missing_rows", len(missing), "0"),
             ("decoy_tier12_rate", round(t12 / nd, 4) if nd else "", "<= 0.05"),
             ("decoy_tier1_rate", round(t1 / nd, 4) if nd else "", "<= 0.01"),
             ("decoy_plasmid_category_rate", round(dp, 4), ""), ("decoy_virus_category_rate", round(dv, 4), ""),
             ("plasmid_category_rate_heldout_plasmids", round(pr, 4), ">= %.4f" % (10 * max(dp, floor))),
             ("virus_category_rate_archaeal_viruses", round(vr, 4), ">= %.4f" % (10 * max(dv, floor)))]
    ok = {"missing_rows": len(missing) == 0, "decoy_tier12_rate": nd and t12 / nd <= 0.05,
          "decoy_tier1_rate": nd and t1 / nd <= 0.01,
          "plasmid_category_rate_heldout_plasmids": pr >= 10 * max(dp, floor),
          "virus_category_rate_archaeal_viruses": vr >= 10 * max(dv, floor)}
    mio.write_tsv_atomic(pd.DataFrame([{"gate": k, "value": v_, "criterion": c, "pass": int(ok[k]) if k in ok else ""}
                                       for k, v_, c in gates]), ev("gates"))
    man = dict(mio.read_tsv(os.path.join(w, "classify_manifest.tsv")).values)
    man.update(missing=";".join(missing[:20]), scored_utc=_now())
    if os.path.isfile(os.path.join(w, RERUN_COMPARISON)):      # searches re-run at this code: their outputs compared
        shutil.copyfile(os.path.join(w, RERUN_COMPARISON), ev("rerun"))
    elif os.path.exists(ev("rerun")):
        os.remove(ev("rerun"))
    mio.write_tsv_atomic(pd.DataFrame(sorted(man.items()), columns=["key", "value"]),
                         ev("manifest"))
    for k, v_, c in gates:
        print(f"  {k}: {v_} {c} {'PASS' if ok.get(k) else ('FAIL' if k in ok else '')}")
    return 0 if all(ok.values()) else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("select", "build", "classify", "score"):
        p = sub.add_parser(name)
        p.add_argument("--work", required=True)
        p.add_argument("--sets", default=SETS, help="validation-set directory (default tests/tiers/validation_sets)")
        if name in ("select", "build"):
            p.add_argument("--methanogens", required=True)
            p.add_argument("--db", required=True)
            p.add_argument("--calwork", required=True, help="calibration work dir (records.jsonl.gz, host_genes/)")
        if name == "select":
            p.add_argument("--confirm-of", default="", metavar="DIR",
                           help="select a confirmation set disjoint from the sets in DIR (seed SEED + %d)"
                                % CONFIRM_SEED_OFFSET)
            p.add_argument("--virushostdb", default="", help="reuse this Virus-Host DB download")
        if name == "score":
            p.add_argument("--tag", default="", help="evidence files validation_<tag>_*.tsv (default validation_*.tsv)")
        if name == "build":
            p.add_argument("--prodigal", default="prodigal")
        if name == "classify":
            for o in ("--genomad-db", "--checkv-db", "--vs2-db", "--conjscan", "--hmm-db"):
                p.add_argument(o, required=True)
            p.add_argument("--cpus", type=int, default=1)
            p.add_argument("--reuse-searches", default="", metavar="COMMIT",
                           help="keep the MGE screen, archaeal screen and arCOG search outputs of the classify run at "
                                "COMMIT (its classify_manifest.tsv) and re-run the classifier only")
            p.add_argument("--rerun-steps", default="", metavar="STEP[,STEP]",
                           help="with --reuse-searches: run these searches again at the current code (their earlier "
                                "outputs are moved to <dir>.from_<commit> and compared, rerun_comparison.tsv); "
                                "steps: " + ", ".join(STEP_OUT))
    a = ap.parse_args(argv)
    return {"select": cmd_select, "build": cmd_build, "classify": cmd_classify, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
