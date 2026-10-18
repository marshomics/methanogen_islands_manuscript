"""Helpers for the Aggregation leaf tests (collect_islands, island_reblast, plot_islands, plot_extras).

The scripts are taken from bin/ unless MI_AGG_IMPL_DIR points at another directory; the baseline check
(tests/aggregation/baseline_check.py) uses that to run the same tests against the base-commit scripts. In that
mode run_script() drops command-line options the script does not define (noted at the top of stderr), so a
baseline failure reflects behaviour rather than an unknown option.
"""
import importlib.util
import json
import os
import re
import stat
import subprocess
import sys


HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin")
IMPL = os.environ.get("MI_AGG_IMPL_DIR") or BIN
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
DATA = os.path.join(HERE, "data")


def script(name):
    return os.path.join(IMPL, name)


_OPTS = {}


def _defined_options(name):
    """Long options listed by `<script> --help` (cached per script)."""
    if name not in _OPTS:
        p = subprocess.run([sys.executable, script(name), "--help"], capture_output=True, text=True,
                           env=dict(os.environ, MPLBACKEND="Agg"))
        _OPTS[name] = set(re.findall(r"(?<![\w-])(--[A-Za-z][\w-]*)", p.stdout + p.stderr))
    return _OPTS[name]


def _drop_undefined(name, args):
    """Baseline runs only (MI_AGG_IMPL_DIR set): drop the options the script does not define, with their value,
    so the baseline script runs with its own defaults and the test compares behaviour, not argument parsing."""
    ok = _defined_options(name)
    out, dropped, i = [], [], 0
    while i < len(args):
        a = args[i]
        if a.startswith("--") and a.split("=", 1)[0] not in ok:
            dropped.append(a)
            i += 1
            if "=" not in a and i < len(args) and not args[i].startswith("--"):
                i += 1
            continue
        out.append(a)
        i += 1
    return out, dropped


def run_script(name, *args, cwd=None, check=False):
    env = dict(os.environ, MPLBACKEND="Agg")
    args = [str(a) for a in args]
    dropped = []
    if IMPL != BIN:
        args, dropped = _drop_undefined(name, args)
    p = subprocess.run([sys.executable, script(name)] + args, capture_output=True, text=True, cwd=cwd, env=env)
    if dropped:
        p.stderr = "[baseline run: options not defined by %s dropped: %s]\n" % (name, " ".join(dropped)) + p.stderr
    if check and p.returncode != 0:
        raise AssertionError("%s exited %d:\n%s\n%s" % (name, p.returncode, p.stdout[-3000:], p.stderr[-3000:]))
    return p


_MODS = {}


def load_module(name):
    """Import <IMPL>/<name>.py (cached per name); IMPL goes first on sys.path so sibling imports match."""
    if name in _MODS:
        return _MODS[name]
    if IMPL not in sys.path:
        sys.path.insert(0, IMPL)
    elif sys.path[0] != IMPL:
        sys.path.remove(IMPL)
        sys.path.insert(0, IMPL)
    path = os.path.join(IMPL, name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    _MODS[name] = mod
    return mod


def read_table(path):
    import pandas as pd
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)




# ------------------------------------------------------------------ synthetic per-genome directories
def write_fasta(path, contigs):
    with open(path, "w") as fh:
        for name, seq in contigs.items():
            fh.write(">%s\n" % name)
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")


def isles_line(contig, start, end, iid, strand="+", typeok="other", supp=5, pct="100.00", length=None, ints="Y-Int.1:1-2",
               gnmok="NoNick", idok=None, source="TIGER", coord=None, crossover=12):
    length = length or (end - start + 1)
    idok = idok if idok is not None else iid.split(".", 1)[1].replace("|", "_") if "." in iid else iid
    coord = coord or "%s/%d-%d" % (contig, start, end) if strand == "+" else coord or "%s/%d-%d" % (contig, end, start)
    attrs = ("ID=%s;supp=%s;compose=simple;coord=%s;crossover=%d;type=%s;source=%s;gnm=REF_c1;ints=%s;len=%d;"
             "foreign=1.5;delta_GC=-0.01;idok=%s;typeok=%s;gnmok=%s;db=/nonexistent/loo_db;" %
             (iid, supp, coord, crossover, typeok, source, ints, length, idok, typeok, gnmok))
    return "\t".join([contig, source, "island", str(start), str(end), "1.0", strand, pct, attrs])


def gff_line(contig, start, end, gid, ftype="CDS", strand="+", product="hypothetical protein", pfams=(), annot=""):
    a = "ID=%s;product=%s;" % (gid, product)
    for i, p in enumerate(pfams, 1):
        a += "pfam%d=%s;score%d=50;" % (i, p, i)
    if annot:
        a += "annot=%s;" % annot
    return "\t".join([contig, "Prodigal:002006", ftype, str(start), str(end), ".", strand, "0", a])


DONE_LOG = ("=== {gid}  start Fri Jun 19 07:34:49 AM CEST 2026  refdb=/x/loo_db ===\n--- islander ---\n"
            "Called \"/x/TIGER/bin/tiger.pl -verbose -tax A -cpu 1 -db /x/loo_db -fasta genome.fa\" on Fri\n{extra}"
            "=== {gid}  done Fri Jun 19 07:43:50 AM CEST 2026  (rc islander={i} tiger={t} resolve={r} typing={y}) ===\n")


def make_genome(outbase, gid, contigs=None, isles=None, gff=None, stats=True, marker=None, log=None):
    """Create <outbase>/<gid>/ with genome.fa (contigs), islesFinal.gff (list of lines or None = absent),
    genome.gff (lines), genome.stats, status.tsv (dict or None) and run.log (text or None)."""
    d = os.path.join(outbase, gid)
    os.makedirs(d, exist_ok=True)
    if contigs is not None:
        write_fasta(os.path.join(d, "genome.fa"), contigs)
        if stats:
            with open(os.path.join(d, "genome.stats"), "w") as fh:
                for c, s in contigs.items():
                    fh.write("%s\t%d\tCir\tScf\t10\n" % (c, len(s)))
                fh.write("all\t%d\tCir\tNA\t10\n" % sum(len(s) for s in contigs.values()))
    if isles is not None:
        with open(os.path.join(d, "islesFinal.gff"), "w") as fh:
            fh.write("".join(l + "\n" for l in isles))
    if gff is not None:
        with open(os.path.join(d, "genome.gff"), "w") as fh:
            fh.write("".join(l + "\n" for l in gff))
    if marker is not None:
        keys = ["gid", "input", "tax", "nickname", "tiger_mode", "rc_islander", "rc_tiger", "rc_resolve", "rc_typing",
                "n_islands", "outcome", "finished_at", "pipeline_commit"]
        m = {"gid": gid, "input": "/data/%s.fna" % gid, "tax": "A", "nickname": gid.replace(".", "_"),
             "tiger_mode": "intact", "rc_islander": "0", "rc_tiger": "0", "rc_resolve": "0", "rc_typing": "0",
             "n_islands": str(len(isles or [])), "outcome": "ok" if isles else "no_islands",
             "finished_at": "2026-10-18T12:00:00", "pipeline_commit": "unknown"}
        m.update(marker)
        with open(os.path.join(d, "status.tsv"), "w") as fh:
            fh.write("key\tvalue\n" + "".join("%s\t%s\n" % (k, m[k]) for k in keys if k in m))
    if log is not None:
        with open(os.path.join(d, "run.log"), "w") as fh:
            fh.write(log)
    return d


def done_log(gid, rc=(0, 0, 0, 0), extra=""):
    i, t, r, y = rc
    return DONE_LOG.format(gid=gid, i=i, t=t, r=r, y=y, extra=extra)


def rand_seq(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def collect(outbase, outdir, *extra, genome_list=None, check=True):
    """Run collect_islands.py with all outputs in outdir; returns (CompletedProcess, dict of output paths)."""
    paths = {k: os.path.join(outdir, v) for k, v in (("table", "island_calls.tsv"),
             ("summary", "island_summary_per_genome.tsv"), ("genes", "island_genes.tsv"),
             ("replicons", "replicon_summary.tsv"), ("missing", "genomes_without_islesFinal.txt"),
             ("fasta", "island_sequences.fna"))}
    args = ["--outbase", outbase, "--out-table", paths["table"], "--out-summary", paths["summary"],
            "--out-genes", paths["genes"], "--out-replicons", paths["replicons"], "--out-missing", paths["missing"],
            "--fasta", paths["fasta"]]
    if genome_list:
        args += ["--genome-list", genome_list]
    p = run_script("collect_islands.py", *(args + list(extra)), check=check)
    return p, paths


# ------------------------------------------------------------------ stub BLAST+ tools
FAKE_BLASTN = r'''#!{python}
"""Stub blastn: prints canned outfmt-6 hits from <db>.hits.json (keyed by query id; '<i>__L' ids of the
baseline script are mapped through the 'order' list). <db>.fail -> error exit, <db>.sleep -> sleep."""
import json, os, sys, time
a = sys.argv[1:]
opt = lambda k: a[a.index(k) + 1] if k in a else None
db, q = opt("-db"), opt("-query")
open(os.path.join(os.path.dirname(db) or ".", "blastn_calls.log"), "a").write(" ".join(a) + "\n")
if not any(os.path.exists(db + e) for e in (".nal", ".nsq", ".ndb")):
    sys.stderr.write("BLAST Database error: No alias or index file found for nucleotide database [%s]\n" % db)
    sys.exit(2)
if os.path.exists(db + ".fail"):
    sys.stderr.write(open(db + ".fail").read())
    sys.exit(3)
if os.path.exists(db + ".sleep"):
    time.sleep(float(open(db + ".sleep").read()))
spec = json.load(open(db + ".hits.json")) if os.path.exists(db + ".hits.json") else {"hits": {}}
order = spec.get("order", [])
qlen, name = {}, None
for line in open(q):
    if line.startswith(">"):
        name = line[1:].split()[0]
        qlen[name] = 0
    else:
        qlen[name] += len(line.strip())
for qid in qlen:
    key = qid
    base, _, side = qid.rpartition("__")
    if base.isdigit() and int(base) < len(order):
        key = order[int(base)] + "__" + side
    for h in spec["hits"].get(key, []):
        subj, pid, qs, qe, ss, se, slen, bit = h
        print("\t".join(map(str, [qid, subj, pid, abs(qe - qs) + 1, qlen[qid], qs, qe, ss, se, slen, bit])))
'''
FAKE_BLASTDBCMD = r'''#!{python}
import os, sys
a = sys.argv[1:]
db = a[a.index("-db") + 1]
if not os.path.exists(db + ".members"):
    sys.exit(1)
sys.stdout.write(open(db + ".members").read())
'''




def make_db(dbdir, name="loo_db", hits=None, order=None, members=None, fail=None, sleep=None):
    """A stub BLAST DB: <dbdir>/<name>.nsq plus canned hits for the stub blastn."""
    os.makedirs(dbdir, exist_ok=True)
    db = os.path.join(dbdir, name)
    open(db + ".nsq", "w").close()
    json.dump({"hits": hits or {}, "order": order or []}, open(db + ".hits.json", "w"))
    if members is not None:
        open(db + ".members", "w").write("".join(m + "\n" for m in members))
    if fail is not None:
        open(db + ".fail", "w").write(fail)
    if sleep is not None:
        open(db + ".sleep", "w").write(str(sleep))
    return db


def blast_bin():
    """Directory with real BLAST+ (MI_BLAST_BIN or blastn on PATH), else None."""
    import shutil
    d = os.environ.get("MI_BLAST_BIN")
    if d and os.path.exists(os.path.join(d, "blastn")):
        return d
    p = shutil.which("blastn")
    return os.path.dirname(p) if p else None
