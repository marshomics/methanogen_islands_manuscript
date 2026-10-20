#!/usr/bin/env python3
"""Hash-seed experiment for TIGER calling (follow-up leaf F1; gates leaf-F1:T4 and node-F4:N7).

Re-runs bin/run_one_genome.sh of a pipeline checkout (the code under test) on genomes of an earlier run, with that
run's recorded parameters and reference DB, once per Perl hash seed, and hashes the calling outputs. If Perl's hash
order can change TIGER's calls, different seeds give different outputs; if the calls are independent of hash order,
every seed gives the same output.

    seed_experiment.py tasks   --run-dir DIR [--run-dir DIR ...] --genomes ID[,ID...]|ALL --seeds 0,1,...
                               --code CHECKOUT --out ROOT --label LABEL  > tasks.tsv
    seed_experiment.py tasks   --run-dir DIR [...] --genomes ID[,ID...]|ALL --existing --label LABEL > tasks.tsv
    seed_experiment.py run     --tasks tasks.tsv [--index N]   (default: $SGE_TASK_ID; 1-based)
    seed_experiment.py collect --tasks tasks.tsv               > evidence rows (TSV, with header)

tasks    one row per (genome, seed). Parameters come from DIR/per_genome/<gid>/params.tsv (input, tax, tiger_mode,
         resolve_logic) and reference_db.tsv (db_prefix): the run's own reference DB is reused, with leave-one-out.
         ID matches a per-genome directory name exactly or as its prefix up to '_' (GCF_000008865.2 ->
         GCF_000008865.2_ASM886v2); ALL = every genome of the run directories. With --existing the rows describe
         the run's own per-genome outputs (one row per genome, seed = the perl_hash_seed its params.tsv records,
         'unset' before patch 13), so collect hashes a finished run the same way as the experiment's runs.
run      sets the environment run_pipeline.sh exports for one genome (OUTBASE, TAX, CPU=1, LEAVE_ONE_OUT=1,
         TIGER_MODE, RESOLVE_LOGIC, ASSEMBLY_INFO='', TIGER_BIN, MI_PIPELINE_COMMIT, TIGER_DB, GENOME_TO_DB='') plus
         PERL_HASH_SEED=<seed> and PERL_PERTURB_KEYS (0 for seed 0, 2 = DETERMINISTIC otherwise: Perl's own default
         for a given seed, set explicitly so every checkout sees the same hash behaviour) and runs
         <code>/bin/run_one_genome.sh <input>.
collect  sha256 of each calling output after replacing the task's own paths (OUTBASE, code checkout, reference DB)
         by placeholders; 'MISSING' when absent. Extra rows: __input__ ('match' when the new run's params.tsv
         input_sha256, the digest of the staged genome, equals the recorded run's), __outcome__ (status.tsv outcome
         and n_islands),
         __islands__ (islesFinal.gff ID:contig:start-end list), __uninterrupteds__ (all per-integrase
         tigercore outputs, concatenated in path order) and __tree__ (every file of the genome's output tree,
         as <files>:<digest> over sorted relative paths; logs, params.tsv, status.tsv, BLAST and HMMER binary
         indexes and the BLAST seqid list loo.bsl, which embeds its creation time, are left out, and '#' lines,
         where HMMER and Infernal tables record date and command line, are dropped before hashing).
Standard library only (runs with the cluster environment's python3).
"""
import argparse
import csv
import glob
import hashlib
import os
import subprocess
import sys

FILES = ["islesFinal.gff", "resolve3.gff", "genome.island.gff", "genome.island.merge.gff",
         "genome.island.nonoverlap.gff", "genome.ISartifact.gff", "genome.ISartifact.nonoverlap.gff",
         "islander/islander.gff", "genome.gff", "genome.stats", "Isles/ICE.txt", "Isles/phage.txt"]
TASK_COLS = ["task", "label", "gid", "input", "input_sha256", "tax", "tiger_mode", "resolve_logic", "tiger_db",
             "seed", "code", "outbase"]
EVIDENCE_COLS = ["label", "commit", "gid", "seed", "file", "digest"]


def read_kv(path):
    out = {}
    with open(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 2 and row[0] != "key":
                out[row[0]] = row[1]
    return out


def gid_of(path):
    b = os.path.basename(path)
    if b.endswith(".gz"):
        b = b[:-3]
    for ext in (".fna", ".fa", ".fasta", ".fas"):
        if b.endswith(ext):
            return b[: -len(ext)]
    return b


def git_head(code):
    r = subprocess.run(["git", "-C", code, "rev-parse", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else "unknown"


def cmd_tasks(a):
    seeds = [s.strip() for s in (a.seeds or "").split(",") if s.strip()]
    if not a.existing and not (seeds and a.code and a.out):
        sys.exit("tasks: --seeds, --code and --out are required unless --existing")
    for s in seeds:
        int(s, 16)  # PERL_HASH_SEED is hexadecimal
    wanted = [g.strip() for g in a.genomes.split(",") if g.strip()]
    if wanted == ["ALL"]:
        wanted = [os.path.basename(os.path.dirname(p)) for d in a.run_dir
                  for p in sorted(glob.glob(os.path.join(d, "per_genome", "*", "params.tsv")))]
    found = {}
    for d in a.run_dir:
        for p in sorted(glob.glob(os.path.join(d, "per_genome", "*", "params.tsv"))):
            name = os.path.basename(os.path.dirname(p))
            for w in wanted:
                if name == w or name.startswith(w + "_"):
                    if w in found:
                        sys.exit(f"genome id {w} matches more than one run directory ({found[w]}, {p})")
                    found[w] = p
    missing = [w for w in wanted if w not in found]
    if missing:
        sys.exit(f"no per-genome params.tsv for: {', '.join(missing)}")
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(TASK_COLS)
    n = 0
    for g in wanted:
        pdir = os.path.dirname(found[g])
        par = read_kv(found[g])
        ref = read_kv(os.path.join(pdir, "reference_db.tsv"))
        if par.get("leave_one_out") != "1":
            sys.exit(f"{g}: the recorded run did not use leave-one-out")
        if a.existing:
            n += 1
            w.writerow([n, a.label, gid_of(par["input"]), par["input"], par.get("input_sha256", ""), par["tax"],
                        par["tiger_mode"], par["resolve_logic"], ref["db_prefix"], par.get("perl_hash_seed", "unset"),
                        os.path.abspath(a.code) if a.code else "", os.path.dirname(pdir)])
            continue
        for s in seeds:
            n += 1
            out = os.path.join(a.out, a.label, f"seed_{s}")
            w.writerow([n, a.label, gid_of(par["input"]), par["input"], par.get("input_sha256", ""), par["tax"],
                        par["tiger_mode"], par["resolve_logic"], ref["db_prefix"], s, os.path.abspath(a.code), out])
            os.makedirs(out, exist_ok=True)  # here, once: concurrent makedirs of a new parent raced on NFS


def load_tasks(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cmd_run(a):
    idx = a.index or int(os.environ.get("SGE_TASK_ID", "0"))
    tasks = load_tasks(a.tasks)
    if not 1 <= idx <= len(tasks):
        sys.exit(f"task index {idx} outside 1..{len(tasks)}")
    t = tasks[idx - 1]
    os.makedirs(t["outbase"], exist_ok=True)
    env = dict(os.environ)
    env.update(OUTBASE=t["outbase"], TAX=t["tax"], CPU="1", LEAVE_ONE_OUT="1", TIGER_MODE=t["tiger_mode"],
               RESOLVE_LOGIC=t["resolve_logic"], ASSEMBLY_INFO="", TIGER_BIN=os.path.join(t["code"], "TIGER", "bin"),
               MI_PIPELINE_COMMIT=git_head(t["code"]), TIGER_DB=t["tiger_db"], GENOME_TO_DB="",
               PERL_HASH_SEED=t["seed"], PERL_PERTURB_KEYS="0" if int(t["seed"], 16) == 0 else "2")
    print(f"task {idx}: {t['label']} {t['gid']} seed {t['seed']} -> {t['outbase']}", flush=True)
    r = subprocess.run(["bash", os.path.join(t["code"], "bin", "run_one_genome.sh"), t["input"]], env=env)
    sys.exit(r.returncode)


TREE_SKIP_NAMES = {"run.log", "params.tsv", "status.tsv", "loo.bsl"}
TREE_SKIP_EXT = (".log", ".err", ".out", ".nin", ".nhr", ".nsq", ".njs", ".nog", ".nsd", ".nsi", ".ndb", ".nto", ".ntf",
                 ".not", ".nos", ".pin", ".phr", ".psq", ".pjs", ".pog", ".psd", ".psi", ".pdb", ".pto", ".ptf", ".pot",
                 ".pos", ".ssi", ".h3f", ".h3i", ".h3m", ".h3p")


def tree_digest(gdir, subs):
    h, n = hashlib.sha256(), 0
    entries = []
    for dp, dn, fn in os.walk(gdir):
        for f in fn:
            p = os.path.join(dp, f)
            if f in TREE_SKIP_NAMES or f.endswith(TREE_SKIP_EXT) or os.path.islink(p) or not os.path.isfile(p):
                continue
            entries.append(os.path.relpath(p, gdir))
    for rel in sorted(entries):
        with open(os.path.join(gdir, rel), "rb") as fh:
            data = fh.read()
        for old, new in subs:
            data = data.replace(old.encode(), new.encode())
        data = b"\n".join(l for l in data.split(b"\n") if not l.startswith(b"#"))
        h.update(rel.encode() + b"\0" + hashlib.sha256(data).hexdigest().encode() + b"\n")
        n += 1
    return f"{n}:{h.hexdigest()}" if n else "MISSING"


def normalised_digest(path, subs):
    with open(path, "rb") as fh:
        data = fh.read()
    for old, new in subs:
        data = data.replace(old.encode(), new.encode())
    return hashlib.sha256(data).hexdigest()


def cmd_collect(a):
    tasks = load_tasks(a.tasks)
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(EVIDENCE_COLS)
    commits = {}
    for t in tasks:
        code = t["code"]
        if code not in commits:
            commits[code] = git_head(code) if code else "unknown"
        if not code:  # an existing run: the commit its status.tsv records
            st0 = os.path.join(t["outbase"], t["gid"], "status.tsv")
            commits[code] = read_kv(st0).get("pipeline_commit", "unknown") if os.path.isfile(st0) else "unknown"
        gdir = os.path.join(t["outbase"], t["gid"])
        cand = {(os.path.realpath(t["outbase"]), "<OUTBASE>"), (t["outbase"], "<OUTBASE>"), (t["tiger_db"], "<REFDB>")}
        if code:
            cand |= {(os.path.realpath(code), "<CODE>"), (code, "<CODE>")}
        # never an empty or root-like string: bytes.replace(b"", x) would insert x between every byte
        subs = sorted((o, n) for o, n in cand if o and len(o.strip("/")) > 1)
        subs.sort(key=lambda x: -len(x[0]))
        base = [t["label"], commits[code], t["gid"], t["seed"]]
        for f in FILES:
            p = os.path.join(gdir, f)
            w.writerow(base + [f, normalised_digest(p, subs) if os.path.isfile(p) else "MISSING"])
        unint = sorted(glob.glob(os.path.join(gdir, "*", "uninterrupteds.txt")))
        h = hashlib.sha256()
        for p in unint:
            h.update(os.path.relpath(p, gdir).encode() + b"\0")
            h.update(normalised_digest(p, subs).encode())
        w.writerow(base + ["__uninterrupteds__", f"{len(unint)}:{h.hexdigest()}" if unint else "MISSING"])
        pp = os.path.join(gdir, "params.tsv")
        got = read_kv(pp).get("input_sha256", "") if os.path.isfile(pp) else ""
        w.writerow(base + ["__input__", "match" if got and got == t["input_sha256"]
                           else f"MISMATCH:{got or 'none'}!={t['input_sha256'] or 'none'}"])
        st = os.path.join(gdir, "status.tsv")
        kv = read_kv(st) if os.path.isfile(st) else {}
        w.writerow(base + ["__outcome__", f"{kv.get('outcome', 'MISSING')}|{kv.get('n_islands', '')}"])
        isl = []
        p = os.path.join(gdir, "islesFinal.gff")
        if os.path.isfile(p):
            with open(p) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 9 and not line.startswith("#"):
                        ident = next((x[3:] for x in f[8].split(";") if x.startswith("ID=")), "?")
                        isl.append(f"{ident}:{f[0]}:{f[3]}-{f[4]}")
        w.writerow(base + ["__islands__", ",".join(isl) if isl else ("none" if os.path.isfile(p) else "MISSING")])
        w.writerow(base + ["__tree__", tree_digest(gdir, subs) if os.path.isdir(gdir) else "MISSING"])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tasks")
    t.add_argument("--run-dir", action="append", required=True)
    t.add_argument("--genomes", required=True)
    t.add_argument("--seeds")
    t.add_argument("--code")
    t.add_argument("--out")
    t.add_argument("--label", required=True)
    t.add_argument("--existing", action="store_true")
    r = sub.add_parser("run")
    r.add_argument("--tasks", required=True)
    r.add_argument("--index", type=int, default=0)
    c = sub.add_parser("collect")
    c.add_argument("--tasks", required=True)
    a = ap.parse_args()
    {"tasks": cmd_tasks, "run": cmd_run, "collect": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    main()
