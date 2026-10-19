#!/usr/bin/env python3
"""Calling-leaf scenarios S01-S14 and the CC-35 resolve-logic comparison on morty (real TIGER, Islander, prokka,
BLAST+), written as tests/calling/evidence/<scenario>.tsv for tools/check_calling_evidence.py.

    python3 tests/calling/morty/scenarios.py all --work DIR [--repo REPO] [--slots 4]

'all' prepares the inputs, runs S04 (preflight only) in place, submits the other runs as SGE jobs (never more
than --slots slots at a time), waits for them, evaluates every scenario and writes the evidence files into
REPO/tests/calling/evidence/. Sub-commands: prepare, run NAME (inside an SGE job), schedule, evaluate, cc35.

Inputs (override with the environment variables of the same name):
  MI_ENV       the tiger_islander conda environment
  MI_OCT_JOB   the October 2026 test job (genomes_arch/, genomes_bact/: H. salinarum and E. coli assemblies)
  MI_JUNE_IN   the June assemblies (fna_combined/), MI_JUNE_OUT the June run (per_genome/, refdb/)
Downstream scripts that predate contract rev 1 are run with MI_ALLOW_SCRIPT_SKEW=1 (pre-merge evidence only);
after the merge, 'all --no-skew' runs every scenario with the merged scripts and no skew allowance.

    python3 tests/calling/morty/scenarios.py merged --work DIR2 --repo MERGED_REPO --from DIR

'merged' (supplementary) restarts copies of DIR's A1 and B1 output directories with MERGED_REPO's run_pipeline.sh
(no skew): the genomes must be reused and collect/reblast must run with the merged scripts (DIR2/merged_check.tsv).
"""
import argparse
import glob
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_DEFAULT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
ENV = os.environ.get("MI_ENV", "/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander")
OCT = os.environ.get("MI_OCT_JOB", "/ebio/abt3_scratch/jmarsh/software/science/.claude-science/jobs/"
                                   "74229608-29b5-42d6-ae04-e4ff08d5ae9b")
JUNE_IN = os.environ.get("MI_JUNE_IN", "/ebio/abt3_projects2/methanogen_defense/data/fna_combined")
JUNE_OUT = os.environ.get("MI_JUNE_OUT", "/ebio/abt3_scratch/jmarsh/software/meth_islands/output")
BASE_COMMIT = "7e09a8fce30f3c93fe83c0a128ad20897509ed32"

NRC1 = "GCF_000006805.1_ASM680v1"
MG1655 = "GCF_000005845.2_ASM584v2"
CHR = "NC_002607.1"
REF_ISLAND = (CHR, 748843, 755584)          # Islander+TIGER island of the October run (output_guide example)
CUT = 751700                                 # intergenic, inside the reference island, integrase (754459-755481) intact
MG_SITES = {"thrW": 262905, "argU": 564758, "ydfJ": 1632282, "argW": 2466372, "eutA": 2558698}
MG_SITE_END = {"thrW": 297212, "argU": 586059, "ydfJ": 1652752, "argW": 2476586, "eutA": 2565492}

# run name -> (slots, depends on)
RUNS = {"A3": (3, []), "S06": (1, []), "A1": (3, ["A3"]), "S08i": (1, []), "S08a": (1, []), "S09i": (1, []),
        "S09a": (1, []), "S10": (1, []), "S14": (1, ["A1"]), "A2": (3, []), "CC35": (2, []), "B1": (4, [])}


def sh(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def commit(repo):
    return sh(["git", "-C", repo, "rev-parse", "HEAD"]).stdout.strip() or "unknown"


# ----------------------------------------------------------------------------- FASTA helpers
def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    recs, name, seq, desc = [], None, [], ""
    with op(path, "rt") as fh:
        for ln in fh:
            ln = ln.rstrip("\r\n")
            if ln.startswith(">"):
                if name:
                    recs.append((name, desc, "".join(seq)))
                parts = ln[1:].split(None, 1)
                name, desc, seq = parts[0], parts[1] if len(parts) > 1 else "", []
            elif ln.strip():
                seq.append(ln.strip())
    if name:
        recs.append((name, desc, "".join(seq)))
    return recs


def write_fasta(path, recs, gz=False):
    op = gzip.open if gz else open
    with op(path, "wt") as fh:
        for name, desc, s in recs:
            fh.write(">%s%s\n" % (name, (" " + desc) if desc else ""))
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def staged_sha256(path):
    """sha256 exactly as run_one_genome.sh computes input_sha256 (normalised lines joined by newlines)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as fh:
        text = fh.read().decode("latin-1").replace("\r\n", "\n").replace("\r", "\n")
    lines = [(l.rstrip() if l.startswith(">") else l.strip()) for l in text.split("\n") if l.strip()]
    return hashlib.sha256("\n".join(lines).encode("latin-1")).hexdigest()


def gid_of(path):
    b = os.path.basename(path)
    b = b[:-3] if b.endswith(".gz") else b
    return re.sub(r"\.(fna|fa|fasta|fas)$", "", b)


def info_rows(path, gid=None, override=None):
    """assembly-info rows: every replicon of a complete assembly is circular; 'plasmid' in the header -> plasmid."""
    gid = gid or gid_of(path)
    rows = []
    for name, desc, _ in read_fasta(path):
        t = "plasmid" if "plasmid" in desc.lower() else "chromosome"
        if override and name in override:
            t = override[name]
        rows.append((gid, name, "Y", t))
    return rows


def write_info(path, rows):
    with open(path, "w") as fh:
        fh.write("accession\tcontig\tcircular\treplicon_type\n" + "".join("\t".join(r) + "\n" for r in rows))


# ----------------------------------------------------------------------------- prepare
def prepare(work, repo):
    os.makedirs(work, exist_ok=True)
    for d in ("arch", "arch_gz", "bact", "variants", "refRH", "shim", "runs", "jobs"):
        os.makedirs(os.path.join(work, d), exist_ok=True)
    arch = sorted(glob.glob(os.path.join(OCT, "genomes_arch", "*.fna")))
    bact = sorted(glob.glob(os.path.join(OCT, "genomes_bact", "*.fna")))
    assert len(arch) == 3 and len(bact) == 4, (arch, bact)
    rows = []
    for p in arch:
        shutil.copy(p, os.path.join(work, "arch", os.path.basename(p)))
        with open(p, "rb") as src, gzip.open(os.path.join(work, "arch_gz", os.path.basename(p) + ".gz"), "wb") as dst:
            shutil.copyfileobj(src, dst)
        rows += info_rows(p)
    write_info(os.path.join(work, "arch_info.tsv"), rows)
    rows = []
    for p in bact:
        shutil.copy(p, os.path.join(work, "bact", os.path.basename(p)))
        rows += info_rows(p)
    write_info(os.path.join(work, "bact_info.tsv"), rows)
    # NRC-1 variants: rotated (origin inside the reference island) and split into two contigs inside it
    nrc = [p for p in arch if os.path.basename(p).startswith(NRC1)][0]
    recs = read_fasta(nrc)
    chrom = [r for r in recs if r[0] == CHR][0]
    others = [r for r in recs if r[0] != CHR]
    s = chrom[2]
    rot = [(CHR, "rotated at %d (meth_islands test S08)" % CUT, s[CUT:] + s[:CUT])] + others
    split = [(CHR + "_p1", "1-%d (meth_islands test S09)" % CUT, s[:CUT]),
             (CHR + "_p2", "%d-%d (meth_islands test S09)" % (CUT + 1, len(s)), s[CUT:])] + others
    write_fasta(os.path.join(work, "variants", "NRC1_rot.fna"), rot)
    write_fasta(os.path.join(work, "variants", "NRC1_split.fna"), split)
    write_info(os.path.join(work, "rot_info.tsv"), [("NRC1_rot", n, "Y", "plasmid" if "plasmid" in d.lower() else "chromosome")
                                                     for n, d, _ in rot])
    write_info(os.path.join(work, "plm_info.tsv"), info_rows(nrc, override={CHR: "plasmid"}))
    json.dump({"chrom_len": len(s), "cut": CUT}, open(os.path.join(work, "variants", "variants.json"), "w"))
    # reference DB for the NRC-1 variants: the other two H. salinarum genomes, contigs <gid>__<contig>
    refs = [p for p in arch if p != nrc]
    fa = os.path.join(work, "refRH", "refRH.fna")
    man = ["accession\tsource_file\tsha256\tn_contigs"]
    with open(fa, "w") as out:
        for p in refs:
            g = gid_of(p)
            rr = read_fasta(p)
            for name, _, sq in rr:
                out.write(">%s__%s\n%s\n" % (g, name, sq))
            man.append("%s\t%s\t%s\t%d" % (g, p, staged_sha256(p), len(rr)))
    r = sh([os.path.join(ENV, "bin", "makeblastdb"), "-in", fa, "-dbtype", "nucl", "-parse_seqids", "-out",
            os.path.join(work, "refRH", "refRH"), "-title", "refRH"])
    assert r.returncode == 0, r.stderr
    os.remove(fa)
    with open(os.path.join(work, "refRH", "refRH.members.tsv"), "w") as fh:
        fh.write("\n".join(man) + "\n")
    # prokka shim: fails only inside Islander's working directory (scenario S05)
    shim = os.path.join(work, "shim", "prokka")
    with open(shim, "w") as fh:
        fh.write('#!/bin/bash\n# meth_islands test S05: an annotation failure inside islander.pl\n'
                 'case "$PWD" in */islander|*/islander/*) echo "prokka (test shim): simulated failure in $PWD" >&2; exit 1;; esac\n'
                 'exec %s/bin/prokka "$@"\n' % ENV)
    os.chmod(shim, 0o755)
    # the base commit's TIGER/bin (counterfactual resolve3.pl in S10)
    base = os.path.join(work, "baseline_TIGER")
    if not os.path.isdir(os.path.join(base, "bin")):
        os.makedirs(base)
        tar = subprocess.run(["git", "-C", repo, "archive", "--format=tar", BASE_COMMIT, "TIGER/bin"], capture_output=True)
        assert tar.returncode == 0, tar.stderr
        subprocess.run(["tar", "-x", "-C", base, "--strip-components=1"], input=tar.stdout, check=True)
        os.symlink(os.path.realpath(os.path.join(repo, "TIGER", "db")), os.path.join(base, "db"))
    print("prepared", work)


# ----------------------------------------------------------------------------- runs (inside SGE jobs)
SKEW = True  # pre-merge: downstream scripts predate contract rev 1 (MI_ALLOW_SCRIPT_SKEW=1); 'all --no-skew' after merge


def set_mode(work, no_skew=None):
    """Record (all/prepare) or read (run/evaluate/schedule) the skew mode in WORK/mode.json."""
    global SKEW
    p = os.path.join(work, "mode.json")
    if no_skew is not None:
        os.makedirs(work, exist_ok=True)
        with open(p, "w") as fh:
            json.dump({"skew": not no_skew}, fh)
    if os.path.exists(p):
        with open(p) as fh:
            SKEW = bool(json.load(fh).get("skew", True))


def base_env(work, skew=False, extra=None):
    e = dict(os.environ)
    e["PATH"] = os.path.join(ENV, "bin") + os.pathsep + e.get("PATH", "/usr/bin:/bin")
    e.setdefault("TMPDIR", os.path.join(work, "tmp"))
    os.makedirs(e["TMPDIR"], exist_ok=True)
    for k in ("OUTBASE", "TIGER_DB", "GENOME_TO_DB", "ASSEMBLY_INFO", "TIGER_MODE", "LEAVE_ONE_OUT", "PERL5LIB",
              "MI_ALLOW_SCRIPT_SKEW", "MI_PIPELINE_COMMIT"):
        e.pop(k, None)
    if skew and SKEW:
        e["MI_ALLOW_SCRIPT_SKEW"] = "1"
    e.update(extra or {})
    return e


def logged(work, name, cmd, env, cwd=None):
    t0 = time.time()
    with open(os.path.join(work, "runs", name + ".log"), "w") as log:
        log.write("$ %s\n(cwd %s)\n" % (" ".join(cmd), cwd or work))
        log.flush()
        rc = subprocess.run(cmd, env=env, cwd=cwd or work, stdout=log, stderr=subprocess.STDOUT).returncode
    with open(os.path.join(work, "runs", name + ".rc"), "w") as fh:
        fh.write("%d\t%d\n" % (rc, round(time.time() - t0)))
    return rc


def runner(work, repo, name, genome, outbase, db, mode="auto", info=None, loo="1"):
    env = base_env(work, extra={"OUTBASE": outbase, "TAX": "A", "CPU": "1", "TIGER_DB": db, "LEAVE_ONE_OUT": loo,
                                "TIGER_MODE": mode})
    if info:
        env["ASSEMBLY_INFO"] = info
    return logged(work, name, ["bash", os.path.join(repo, "bin", "run_one_genome.sh"), genome], env)


def run(name, work, repo):
    W, R = work, repo
    drv = os.path.join(R, "run_pipeline.sh")
    v = os.path.join(W, "variants")
    if name == "A3":         # S05: a failure inside islander.pl (prokka shim); OUTDIR re-used by A1 (S11)
        env = base_env(W, skew=True)
        env["PATH"] = os.path.join(W, "shim") + os.pathsep + env["PATH"]
        rc = logged(W, name, ["bash", drv, "-i", os.path.join(W, "arch"), "-o", os.path.join(W, "A1"), "-j", "3", "-c",
                              "1", "-t", "A", "--assembly-info", os.path.join(W, "arch_info.tsv"), "--no-plots",
                              "--reblast"], env)
        snap = os.path.join(W, "A3_snapshot")
        shutil.rmtree(snap, ignore_errors=True)
        os.makedirs(snap)
        for f in ("logs/failed.list", "logs/steps.tsv", "per_genome/%s/status.tsv" % NRC1):
            p = os.path.join(W, "A1", f)
            if os.path.exists(p):
                shutil.copy(p, os.path.join(snap, f.replace("/", "_")))
        return rc
    if name == "A1":         # S01, S11, S12, S13
        return logged(W, name, ["bash", drv, "-i", os.path.join(W, "arch"), "-o", os.path.join(W, "A1"), "-j", "3", "-c",
                                "1", "-t", "A", "--assembly-info", os.path.join(W, "arch_info.tsv"), "--no-plots",
                                "--reblast"], base_env(W, skew=True))
    if name == "A2":         # S03 (relative -i/-o) and S07 (gzipped inputs)
        return logged(W, name, ["bash", drv, "-i", "arch_gz", "-o", "A2_rel", "-j", "3", "-c", "1", "-t", "A",
                                "--assembly-info", "arch_info.tsv", "--no-plots"], base_env(W, skew=True), cwd=W)
    if name == "B1":         # S02
        return logged(W, name, ["bash", drv, "-i", os.path.join(W, "bact"), "-o", os.path.join(W, "B1"), "-j", "4", "-c",
                                "1", "-t", "B", "--assembly-info", os.path.join(W, "bact_info.tsv"), "--no-plots"],
                      base_env(W, skew=True))
    if name == "S06":        # zero-island genome, June reference DB (raw contig ids), restart
        g = os.path.join(JUNE_IN, "G0010_i1.fna")
        db = os.path.join(JUNE_OUT, "refdb", "all_genomes")
        rc = runner(W, R, name, g, os.path.join(W, "S06", "per_genome"), db)
        runner(W, R, "S06_restart", g, os.path.join(W, "S06", "per_genome"), db)
        return rc
    db = os.path.join(W, "refRH", "refRH")
    if name == "S08i":
        return runner(W, R, name, os.path.join(v, "NRC1_rot.fna"), os.path.join(W, name, "per_genome"), db, mode="intact")
    if name == "S08a":
        return runner(W, R, name, os.path.join(v, "NRC1_rot.fna"), os.path.join(W, name, "per_genome"), db,
                      info=os.path.join(W, "rot_info.tsv"))
    if name == "S09i":
        return runner(W, R, name, os.path.join(v, "NRC1_split.fna"), os.path.join(W, name, "per_genome"), db,
                      mode="intact")
    if name == "S09a":
        return runner(W, R, name, os.path.join(v, "NRC1_split.fna"), os.path.join(W, name, "per_genome"), db)
    if name == "S10":        # NRC-1's chromosome typed 'plasmid' through --assembly-info (counterfactual typing)
        rc = runner(W, R, name, os.path.join(W, "arch", NRC1 + ".fna"), os.path.join(W, "S10", "per_genome"), db,
                    info=os.path.join(W, "plm_info.tsv"))
        cf = os.path.join(W, "S10", "baseline_resolve3")
        shutil.rmtree(cf, ignore_errors=True)
        wd = os.path.join(W, "S10", "per_genome", NRC1)
        os.makedirs(os.path.join(cf, "trna"))
        for f in ("genome.fa", "genome.gff", "genome.stats", "genome.island.merge.gff"):
            if os.path.exists(os.path.join(wd, f)):
                shutil.copy(os.path.join(wd, f), cf)
        shutil.copy(os.path.join(wd, "islander", "islander.gff"), os.path.join(cf, "islander.gff"))
        shutil.copy(os.path.join(wd, "trna", "ttm.gff"), os.path.join(cf, "trna", "ttm.gff"))
        logged(W, "S10_baseline_resolve3", ["perl", os.path.join(W, "baseline_TIGER", "bin", "resolve3.pl"), "mixed",
                                            "lenient", "genome", "genome.island.merge.gff", "islander.gff"],
               base_env(W), cwd=cf)
        return rc
    if name == "CC35":
        return cc35(W, R)
    raise SystemExit("unknown run " + name)


# ----------------------------------------------------------------------------- SGE scheduling
def job_script(work, repo, name, slots):
    p = os.path.join(work, "jobs", name + ".sh")
    with open(p, "w") as fh:
        fh.write("#!/bin/bash\n#$ -N mi_%s\n#$ -pe parallel %d\n#$ -l h_vmem=8G\n#$ -l h_rt=20:00:00\n#$ -cwd\n#$ -j y\n"
                 "#$ -o %s\n" % (name, slots, os.path.join(work, "jobs", name + ".out")))
        fh.write('export PATH="%s/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1\n' % ENV)
        fh.write('export TMPDIR=/tmp/${USER}/mi_calling_${JOB_ID}; mkdir -p "$TMPDIR"\n')
        fh.write('echo "host $(hostname) slots $NSLOTS job $JOB_ID"\n')
        fh.write("python3 %s run %s --work %s --repo %s\necho \"exit $?\"\nrm -rf \"$TMPDIR\"\n"
                 % (os.path.abspath(__file__), name, work, repo))
    return p


def s14_script(work, repo):
    """Generate the SGE batch job with cluster/make_tiger_batches.py (needs A1's reference DB)."""
    d = os.path.join(work, "S14")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(d, "genomes.list"), "w") as fh:
        fh.write(os.path.join(work, "arch", NRC1 + ".fna") + "\n")
    act = 'export PATH="%s/bin:$PATH" TMPDIR=/tmp/${USER}/mi_s14_${JOB_ID}; mkdir -p "$TMPDIR"' % ENV
    r = sh(["python3", os.path.join(repo, "cluster", "make_tiger_batches.py"), "--genome-list", os.path.join(d, "genomes.list"),
            "--jobdir", os.path.join(d, "jobs"), "--outbase", os.path.join(d, "per_genome"), "--tiger-db",
            os.path.join(work, "A1", "refdb", "all_genomes"), "--leave-one-out", "--tax", "A", "--assembly-info",
            os.path.join(work, "arch_info.tsv"), "--batch-size", "1", "--genomes-per-job", "1", "--cpu", "1", "--pe",
            "parallel", "--h-vmem", "8G", "--h-rt", "20:00:00", "--activate", act, "--name", "mi_S14"],
           env=base_env(work))
    with open(os.path.join(d, "make_tiger_batches.log"), "w") as fh:
        fh.write(r.stdout + r.stderr)
    assert r.returncode == 0, r.stderr
    return os.path.join(d, "jobs", "submit", "tiger_b001.sh")


def qsub(script):
    r = sh(["qsub", "-terse", script])
    assert r.returncode == 0, r.stderr
    return r.stdout.strip().split(".")[0]


def running_ids():
    import getpass
    r = sh(["qstat", "-u", os.environ.get("USER") or getpass.getuser()])
    if r.returncode != 0:
        return None
    return {ln.split()[0] for ln in r.stdout.splitlines()[2:] if ln.strip()}


def schedule(work, repo, slots, only=None):
    todo = [n for n in RUNS if not only or n in only]
    done, live = set(n for n in RUNS if n not in todo), {}
    log = open(os.path.join(work, "jobs", "schedule.log"), "a")
    while todo or live:
        ids = running_ids()
        if ids is not None:
            for n, jid in list(live.items()):
                if jid not in ids:
                    done.add(n)
                    del live[n]
                    log.write("%s done %s (job %s)\n" % (time.strftime("%H:%M:%S"), n, jid))
                    log.flush()
        used = sum(RUNS[n][0] for n in live)
        for n in list(todo):
            need, deps = RUNS[n]
            if all(d in done for d in deps) and used + need <= slots:
                script = s14_script(work, repo) if n == "S14" else job_script(work, repo, n, need)
                live[n] = qsub(script)
                used += need
                todo.remove(n)
                log.write("%s submit %s (%d slots, job %s)\n" % (time.strftime("%H:%M:%S"), n, need, live[n]))
                log.flush()
        if todo or live:
            time.sleep(30)


# ----------------------------------------------------------------------------- island geometry
def fasta_lengths(path):
    return {n: len(s) for n, _, s in read_fasta(path)}


def gff_islands(path, lengths=None):
    out = []
    if not os.path.exists(path):
        return out
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if ln.startswith("#") or len(f) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        segs = []
        for seg in (a.get("coord") or "").split("+"):
            m = re.match(r"^(.+)/(\d+)-(\d+)$", seg)
            if m:
                x, y = int(m.group(2)), int(m.group(3))
                segs.append((m.group(1), min(x, y), max(x, y)))
        if not segs:
            L, R = int(f[3]), int(f[4])
            if L <= R:
                segs = [(f[0], L, R)]
            elif lengths and f[0] in lengths:
                segs = [(f[0], L, lengths[f[0]]), (f[0], 1, R)]
        out.append({"contig": f[0], "L": int(f[3]), "R": int(f[4]), "strand": f[6], "source": f[1], "attrs": a,
                    "segs": segs})
    return out


def seglen(segs):
    return sum(b - a + 1 for _, a, b in segs)


def overlap(s1, s2):
    return sum(max(0, min(b1, b2) - max(a1, a2) + 1) for c1, a1, b1 in s1 for c2, a2, b2 in s2 if c1 == c2)


def recip(s1, s2, frac=0.8):
    if not s1 or not s2:
        return False
    o = overlap(s1, s2)
    return o >= frac * seglen(s1) and o >= frac * seglen(s2)


def best_match(islands, ref):
    for i in islands:
        if recip(i["segs"], ref):
            return i
    return None


def describe(i):
    return "+".join("%s:%d-%d" % s for s in i["segs"]) + "(%s,%s)" % (i["source"], i["attrs"].get("typeok", ""))


# ----------------------------------------------------------------------------- evaluation
def kv_file(path):
    d = {}
    if os.path.exists(path):
        for ln in open(path):
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] != "key":
                d[p[0]] = p[1]
    return d


def tsv(path):
    if not os.path.exists(path):
        return []
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def rc_of(work, name):
    p = os.path.join(work, "runs", name + ".rc")
    if not os.path.exists(p):
        return None, None
    a = open(p).read().split()
    return int(a[0]), int(a[1])


def write_evidence(evdir, scenario, sha, keys, ok, notes):
    lines = ["key\tvalue", "scenario\t" + scenario, "pipeline_commit\t" + sha, "result\t" + ("PASS" if ok else "FAIL")]
    lines += ["%s\t%s" % (k, str(v).replace("\t", " ").replace("\n", " ")) for k, v in keys.items()]
    lines += ["note\t" + n.replace("\t", " ") for n in notes]
    with open(os.path.join(evdir, scenario + ".tsv"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("%-36s %s  %s" % (scenario, "PASS" if ok else "FAIL", json.dumps(keys)[:300]))


def found_in(outbase, gid, ref, fasta):
    st = kv_file(os.path.join(outbase, gid, "status.tsv"))
    isl = gff_islands(os.path.join(outbase, gid, "islesFinal.gff"), fasta_lengths(fasta))
    m = best_match(isl, ref)
    return st, isl, m


def evaluate(work, repo):
    W, R = work, repo
    sha = commit(R)
    evdir = os.path.join(R, "tests", "calling", "evidence")
    os.makedirs(evdir, exist_ok=True)
    skew = ("downstream scripts that predate contract rev 1 ran with MI_ALLOW_SCRIPT_SKEW=1 (pre-merge evidence)" if SKEW
            else "run_pipeline.sh ran without MI_ALLOW_SCRIPT_SKEW (merged scripts, --no-skew)")
    snap = os.path.join(W, "A3_snapshot")
    # S01 -------------------------------------------------------------------
    try:
        st, isl, m = found_in(os.path.join(W, "A1", "per_genome"), NRC1, [REF_ISLAND], os.path.join(W, "arch", NRC1 + ".fna"))
        keys = {"status": st.get("outcome", "none"), "reference_island_found": "yes" if m else "no",
                "called_coords": describe(m) if m else "", "tiger_mode": st.get("tiger_mode", ""),
                "n_islands": st.get("n_islands", ""), "reference": "%s:%d-%d" % REF_ISLAND, "run": "A1"}
        write_evidence(evdir, "S01_nrc1_reference_island", sha, keys, keys["status"] == "ok" and bool(m),
                       ["run_pipeline.sh -t A -j 3 --assembly-info (complete, circular) on the 3 H. salinarum assemblies",
                        "found = an islesFinal.gff island with >= 80% reciprocal overlap", skew])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S01_nrc1_reference_island', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S02 -------------------------------------------------------------------
    try:
        ob = os.path.join(W, "B1", "per_genome")
        isl = gff_islands(os.path.join(ob, MG1655, "islesFinal.gff"), fasta_lengths(os.path.join(W, "bact", MG1655 + ".fna")))
        hits = {s: best_match(isl, [("NC_000913.3", MG_SITES[s], MG_SITE_END[s])]) for s in MG_SITES}
        k = sum(1 for v in hits.values() if v)
        st2 = kv_file(os.path.join(ob, MG1655, "status.tsv"))
        keys = {"expected_sites_found": "%d/%d" % (k, len(MG_SITES)),
                "sites": "; ".join("%s=%s" % (s, describe(v) if v else "missing") for s, v in hits.items()),
                "status": st2.get("outcome", "none"), "tiger_mode": st2.get("tiger_mode", ""), "n_islands": len(isl),
                "run": "B1"}
        write_evidence(evdir, "S02_ecoli_mg1655_sites", sha, keys, k == len(MG_SITES),
                       ["run_pipeline.sh -t B -j 4 --assembly-info on 4 E. coli assemblies; sites of the October test", skew])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S02_ecoli_mg1655_sites', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S03 + S07 -------------------------------------------------------------
    try:
        rc2, sec2 = rc_of(W, "A2")
        same, n_rel, diffs = True, 0, []
        for p in sorted(glob.glob(os.path.join(W, "arch", "*.fna"))):
            g = gid_of(p)
            a = sorted((i["contig"], i["L"], i["R"], i["strand"]) for i in
                       gff_islands(os.path.join(W, "A1", "per_genome", g, "islesFinal.gff")))
            b = sorted((i["contig"], i["L"], i["R"], i["strand"]) for i in
                       gff_islands(os.path.join(W, "A2_rel", "per_genome", g, "islesFinal.gff")))
            n_rel += len(b)
            if a != b:
                same = False
                diffs.append("%s: abs %s rel %s" % (g, a, b))
        compared = len(glob.glob(os.path.join(W, "arch", "*.fna")))
        same = same and compared > 0
        keys = {"run_rc": rc2, "n_islands_relative": n_rel, "same_as_absolute": "yes" if same else "no", "seconds": sec2,
                "command": "cd WORK; run_pipeline.sh -i arch_gz -o A2_rel -j 3 -t A --assembly-info arch_info.tsv",
                "differences": "; ".join(diffs)}
        write_evidence(evdir, "S03_relative_output_dir", sha, keys, rc2 == 0 and n_rel > 0 and same,
                       ["relative -i/-o (and relative --assembly-info); compared per genome with the absolute run A1",
                        "the inputs of this run are the gzipped copies (also scenario S07)", skew])
        excl, per = True, []
        n_members = len(tsv(os.path.join(W, "A2_rel", "refdb", "refdb_genomes.tsv")))
        for p in sorted(glob.glob(os.path.join(W, "arch_gz", "*.fna.gz"))):
            g = gid_of(p)
            wd = os.path.join(W, "A2_rel", "per_genome", g)
            ref = kv_file(os.path.join(wd, "reference_db.tsv"))
            n_contigs = len(read_fasta(p))
            loo = sh([os.path.join(ENV, "bin", "blastdbcmd"), "-db", os.path.join(wd, "loo_db"), "-entry", "all", "-outfmt", "%a"])
            own = [x for x in loo.stdout.split() if x.startswith(g + "__")]
            ok = loo.returncode == 0 and not own and ref.get("n_loo_removed") == str(n_contigs) and \
                ref.get("refdb_used", "").endswith("/loo_db")
            excl = excl and ok
            per.append("%s: removed %s of %s, alias %d seqs, own %d" % (g, ref.get("n_loo_removed"), n_contigs,
                                                                         len(loo.stdout.split()), len(own)))
        excl = excl and len(per) > 0
        keys = {"query_excluded_from_db": "yes" if excl else "no", "n_db_members": n_members, "per_genome": "; ".join(per),
                "inputs": "*.fna.gz"}
        write_evidence(evdir, "S07_gz_input_leave_one_out", sha, keys, excl and n_members > 0,
                       ["gzipped inputs (run A2); leave-one-out alias checked with blastdbcmd", skew])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S03_relative_output_dir', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
        write_evidence(evdir, 'S07_gz_input_leave_one_out', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S04 -------------------------------------------------------------------
    try:
        rc4, _ = rc_of(W, "S04")
        st4 = {r["step"]: r for r in tsv(os.path.join(W, "S04", "logs", "steps.tsv"))}
        reason = st4.get("preflight", {}).get("reason", "")
        keys = {"preflight_rc": rc4, "message_names_module": "yes" if "IPC::Run3" in reason else "no",
                "preflight_status": st4.get("preflight", {}).get("status", ""), "reason": reason[:250],
                "genomes_started": len(glob.glob(os.path.join(W, "S04", "per_genome", "*", "run.log")))}
        write_evidence(evdir, "S04_missing_perl_module", sha, keys, rc4 not in (None, 0) and
                       keys["message_names_module"] == "yes" and keys["genomes_started"] == 0,
                       ["PERL5LIB=tests/calling/stubs/perl_hide shadows IPC::Run3 so it cannot be loaded"])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S04_missing_perl_module', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S05 -------------------------------------------------------------------
    try:
        st5 = kv_file(os.path.join(snap, "per_genome_%s_status.tsv" % NRC1))
        rc5, _ = rc_of(W, "A3")
        rci = st5.get("rc_islander", "")
        keys = {"rc_islander": rci, "outcome": st5.get("outcome", "none"), "run_rc": rc5, "rc_tiger": st5.get("rc_tiger", ""),
                "failed_list_rows": len(tsv(os.path.join(snap, "logs_failed.list")))}
        write_evidence(evdir, "S05_islander_failure_propagates", sha, keys,
                       rci not in ("", "0", "NA") and keys["outcome"] == "failed" and rc5 not in (None, 0),
                       ["prokka shim fails inside per_genome/<gid>/islander/ only (Islander's tater.pl annotation step)", skew])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S05_islander_failure_propagates', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S06 -------------------------------------------------------------------
    try:
        wd = os.path.join(W, "S06", "per_genome", "G0010_i1")
        st6 = kv_file(os.path.join(wd, "status.tsv"))
        n6 = len(gff_islands(os.path.join(wd, "islesFinal.gff"))) if os.path.exists(os.path.join(wd, "islesFinal.gff")) else "missing"
        rl = os.path.join(W, "runs", "S06_restart.log")
        restart = open(rl).read() if os.path.exists(rl) else ""
        keys = {"outcome": st6.get("outcome", "none"), "islesFinal_rows": n6,
                "restart_skipped": "yes" if "[skip] G0010_i1" in restart else "no",
                "rc": "/".join(st6.get(k, "") for k in ("rc_islander", "rc_tiger", "rc_resolve", "rc_typing")),
                "tiger_mode": st6.get("tiger_mode", ""), "reference_db": os.path.join(JUNE_OUT, "refdb", "all_genomes")}
        write_evidence(evdir, "S06_zero_island_genome", sha, keys, keys["outcome"] == "no_islands" and n6 == 0 and
                       keys["restart_skipped"] == "yes",
                       ["G0010_i1 (June: no islands), run_one_genome.sh, leave-one-out on the June DB"])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S06_zero_island_genome', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S08 / S09 -------------------------------------------------------------
    try:
        var = json.load(open(os.path.join(W, "variants", "variants.json")))
        L, X = var["chrom_len"], var["cut"]
        a, b = REF_ISLAND[1], REF_ISLAND[2]
        rot_ref = [(CHR, a + L - X, L), (CHR, 1, b - X)]
        split_ref = [(CHR + "_p1", a, X), (CHR + "_p2", 1, b - X)]
        for scen, ref, ri, ra, fa, gid, want in (
                ("S08_origin_spanning_island", rot_ref, "S08i", "S08a", "NRC1_rot.fna", "NRC1_rot", "circleOrigin"),
                ("S09_contig_split_island", split_ref, "S09i", "S09a", "NRC1_split.fna", "NRC1_split", "cross")):
            fasta = os.path.join(W, "variants", fa)
            sti, _, mi = found_in(os.path.join(W, ri, "per_genome"), gid, ref, fasta)
            sta, _, ma = found_in(os.path.join(W, ra, "per_genome"), gid, ref, fasta)
            k2 = "circleOrigin_found" if want == "circleOrigin" else "cross_found"
            keys = {"intact_found": "yes" if mi else "no", k2: "yes" if ma else "no", "auto_mode": sta.get("tiger_mode", ""),
                    "intact_status": sti.get("outcome", "none"), "auto_status": sta.get("outcome", "none"),
                    "intact_mode": sti.get("tiger_mode", ""), "auto_coords": describe(ma) if ma else "",
                    "intact_coords": describe(mi) if mi else "", "reference_mapped": "+".join("%s:%d-%d" % s for s in ref)}
            ok = keys["intact_found"] == "no" and keys[k2] == "yes" and keys["auto_mode"] == want and \
                sti.get("outcome") in ("ok", "no_islands") and sta.get("outcome") in ("ok", "no_islands")
            write_evidence(evdir, scen, sha, keys, ok, ["NRC-1 cut at %d inside the reference island (integrase intact); "
                                                        "references: the other two H. salinarum genomes" % X])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S08_origin_spanning_island', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
        write_evidence(evdir, 'S09_contig_split_island', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S10 -------------------------------------------------------------------
    try:
        wd = os.path.join(W, "S10", "per_genome", NRC1)
        isl = gff_islands(os.path.join(wd, "islesFinal.gff"))
        on_chr = [i for i in isl if i["contig"] == CHR]
        mg = os.path.join(wd, "genome.island.merge.gff")
        tig_in = open(mg).readlines() if os.path.exists(mg) else []
        plm_lines = sum(1 for l in tig_in if l.startswith(CHR) and "replicon=Plm" in l)
        stats_type = ""
        gs = os.path.join(wd, "genome.stats")
        for ln in (open(gs) if os.path.exists(gs) else []):
            f = ln.split("\t")
            if f[0] == CHR and len(f) > 3:
                stats_type = f[3]
        cf = gff_islands(os.path.join(W, "S10", "baseline_resolve3", "resolve3.gff"))
        res = gff_islands(os.path.join(wd, "resolve3.gff"))
        keys = {"plm_island_kept": "yes" if on_chr and plm_lines > 0 else "no",
                "replicon_type_recorded": "yes" if stats_type == "Plm" else "no",
                "islands_on_plm_replicon": len(on_chr), "tiger_input_lines_with_replicon_Plm": plm_lines,
                "genome_stats_type": stats_type, "resolve3_rows_patched": len(res), "resolve3_rows_upstream_logic": len(cf),
                "status": kv_file(os.path.join(wd, "status.tsv")).get("outcome", "none"),
                "coords": "; ".join(describe(i) for i in on_chr)}
        write_evidence(evdir, "S10_plasmid_replicon_islands_kept", sha, keys,
                       keys["plm_island_kept"] == "yes" and keys["replicon_type_recorded"] == "yes",
                       ["--assembly-info types NC_002607.1 as 'plasmid' (counterfactual: it is the chromosome), so its islands "
                        "sit on a Plm replicon; resolve3_rows_upstream_logic = the base commit's resolve3.pl on the same "
                        "intermediates"])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S10_plasmid_replicon_islands_kept', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S11 -------------------------------------------------------------------
    try:
        before = tsv(os.path.join(snap, "logs_failed.list"))
        after = tsv(os.path.join(W, "A1", "logs", "failed.list"))
        stale = [r for r in after if kv_file(os.path.join(W, "A1", "per_genome", r.get("gid", ""), "status.tsv")).get(
            "outcome") in ("ok", "no_islands")]
        keys = {"stale_entries_after_rerun": len(stale), "failed_before_rerun": len(before), "failed_after_rerun": len(after),
                "rerun_rc": rc_of(W, "A1")[0]}
        write_evidence(evdir, "S11_failed_list_reset", sha, keys, len(stale) == 0 and len(before) > 0,
                       ["run A3 (prokka shim: every genome failed) then A1 in the same output directory", skew])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S11_failed_list_reset', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S12 + S13 -------------------------------------------------------------
    try:
        st1 = {r["step"]: r for r in tsv(os.path.join(W, "A1", "logs", "steps.tsv"))}
        rb = st1.get("reblast", {})
        keys = {"reblast_rc": rb.get("rc", "missing"), "jobs": 3, "seconds": rb.get("seconds", ""),
                "reblast_status": rb.get("status", ""), "reblast_threads": "1 (default)"}
        try:
            secs = int(rb.get("seconds") or 10 ** 9)
        except ValueError:
            secs = 10 ** 9
        write_evidence(evdir, "S12_reblast_threads", sha, keys, rb.get("rc") == "0" and rb.get("status") == "OK" and
                       secs < 1800, ["run A1: -j 3 --reblast", skew])
        ver = tsv(os.path.join(W, "A1", "logs", "versions.tsv"))
        missing = [r["component"] for r in ver if r.get("version") in ("MISSING", "does not run")]
        keys = {"missing_tools": ",".join(missing) or "none", "versions_rows": len(ver),
                "preflight_status": st1.get("preflight", {}).get("status", ""),
                "tiger_state": next((r["version"] for r in ver if r["component"] == "TIGER"), ""),
                "tiger_db": next((r["version"] for r in ver if r["component"] == "TIGER_db"), ""),
                "blastn": next((r["version"] for r in ver if r["component"] == "blastn"), "")}
        write_evidence(evdir, "S13_preflight_versions", sha, keys,
                       not missing and len(ver) >= 10 and keys["preflight_status"] == "OK", ["logs/versions.tsv of run A1"])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S12_reblast_threads', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
        write_evidence(evdir, 'S13_preflight_versions', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])
    # S14 -------------------------------------------------------------------
    try:
        d = os.path.join(W, "S14")
        script = os.path.join(d, "jobs", "submit", "tiger_b001.sh")
        text = open(script).read() if os.path.exists(script) else ""
        wd = os.path.join(d, "per_genome", NRC1)
        st14 = kv_file(os.path.join(wd, "status.tsv"))
        isl = gff_islands(os.path.join(wd, "islesFinal.gff"))
        uses = bool(re.search(r"^RUNNER=.*/bin/run_one_genome\.sh$", text, re.M)) and os.path.exists(os.path.join(wd, "params.tsv"))
        lp = os.path.join(d, "jobs", "failed", "batch_001.exit_codes.tsv")
        ledger = open(lp).read().strip() if os.path.exists(lp) else ""
        keys = {"uses_run_one_genome": "yes" if uses else "no", "outcome": st14.get("outcome", "none"),
                "tiger_calls_kept": "yes" if any("TIGER" in i["source"] for i in isl) else "no", "n_islands": len(isl),
                "batch_ledger": ledger.replace("\t", ":"), "sge_stdout": os.path.join(d, "jobs", "stdout", "mi_S14_b001.out")}
        write_evidence(evdir, "S14_sge_batch_runner", sha, keys, uses and keys["outcome"] in ("ok", "no_islands") and
                       keys["tiger_calls_kept"] == "yes", ["qsub of the batch script generated by cluster/make_tiger_batches.py "
                                                           "(NRC-1, A1's combined DB, leave-one-out)"])
    except Exception as e:  # noqa: BLE001 - a broken run must not hide the other scenarios
        write_evidence(evdir, 'S14_sge_batch_runner', sha, {"error": repr(e)[:300]}, False, ["evaluation failed"])


# ----------------------------------------------------------------------------- CC-35: strict vs lenient
def typing_pass(i):
    a = i["attrs"]
    size = seglen(i["segs"]) if i["segs"] else abs(i["R"] - i["L"]) + 1
    try:
        cross = float(a.get("crossover") or 0)
    except ValueError:
        cross = 0.0
    return size >= 5000 and cross < 300 and bool(re.search(r"Y-Int|S-Int|S-Core_IS607", a.get("ints", "")))


def cc35_one(args):
    gid, work, repo = args
    src = os.path.join(JUNE_OUT, "per_genome", gid)
    out = {"gid": gid}
    for logic in ("lenient", "strict"):
        d = os.path.join(work, "CC35", gid, logic)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        for f in ("genome.fa", "genome.gff", "genome.stats", "genome.island.merge.gff", "islander.gff", "genome.tax"):
            if os.path.exists(os.path.join(src, f)):
                os.symlink(os.path.join(src, f), os.path.join(d, f))
        os.symlink(os.path.join(src, "trna"), os.path.join(d, "trna"))
        merge = "genome.island.merge.gff" if os.path.exists(os.path.join(d, "genome.island.merge.gff")) else "none.gff"
        if merge == "none.gff":
            open(os.path.join(d, merge), "w").close()
        r = subprocess.run(["perl", os.path.join(repo, "TIGER", "bin", "resolve3.pl"), "mixed", logic, "genome", merge,
                            "islander.gff"], cwd=d, capture_output=True, text=True)
        out["rc_" + logic] = r.returncode
        out[logic] = gff_islands(os.path.join(d, "resolve3.gff"))
    out["june"] = gff_islands(os.path.join(src, "resolve3.gff"))
    return out


def cc35(work, repo):
    from multiprocessing import Pool
    sha = commit(repo)
    gids = sorted(os.path.basename(os.path.dirname(p)) for p in
                  glob.glob(os.path.join(JUNE_OUT, "per_genome", "*", "islesFinal.gff")) if os.path.getsize(p) > 0)
    with Pool(int(os.environ.get("NSLOTS", "2"))) as pool:
        res = pool.map(cc35_one, [(g, work, repo) for g in gids])
    rows = []
    tot = {"lenient": 0, "strict": 0, "june": 0, "pass_lenient": 0, "pass_strict": 0, "matched": 0, "same_bounds": 0,
           "lenient_only": 0, "strict_only": 0, "lenient_eq_june": 0, "rc_fail": 0}
    for r in res:
        le, st, ju = r["lenient"], r["strict"], r["june"]
        matched = [(a, next((b for b in st if recip(a["segs"], b["segs"])), None)) for a in le]
        n_m = sum(1 for a, b in matched if b)
        same = sum(1 for a, b in matched if b and (a["L"], a["R"]) == (b["L"], b["R"]))
        eq_june = sorted((i["contig"], i["L"], i["R"]) for i in le) == sorted((i["contig"], i["L"], i["R"]) for i in ju)
        row = {"gid": r["gid"], "n_lenient": len(le), "n_strict": len(st), "n_june_resolve3": len(ju),
               "typing_pass_lenient": sum(map(typing_pass, le)), "typing_pass_strict": sum(map(typing_pass, st)),
               "matched": n_m, "same_boundaries": same, "lenient_only": len(le) - n_m,
               "strict_only": len(st) - sum(1 for b in st if any(recip(a["segs"], b["segs"]) for a in le)),
               "lenient_equals_june": "yes" if eq_june else "no", "rc": "%s/%s" % (r["rc_lenient"], r["rc_strict"])}
        rows.append(row)
        for k, rk in (("lenient", "n_lenient"), ("strict", "n_strict"), ("june", "n_june_resolve3"),
                      ("pass_lenient", "typing_pass_lenient"), ("pass_strict", "typing_pass_strict"),
                      ("matched", "matched"), ("same_bounds", "same_boundaries"), ("lenient_only", "lenient_only"),
                      ("strict_only", "strict_only")):
            tot[k] += row[rk]
        tot["lenient_eq_june"] += eq_june
        tot["rc_fail"] += (r["rc_lenient"] != 0) + (r["rc_strict"] != 0)
    evdir = os.path.join(repo, "tests", "calling", "evidence")
    os.makedirs(evdir, exist_ok=True)
    cols = list(rows[0]) if rows else []
    with open(os.path.join(evdir, "CC35_resolve_logic_per_genome.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in rows))
    summ = {"genomes": len(rows), "resolve3_calls_lenient": tot["lenient"], "resolve3_calls_strict": tot["strict"],
            "june_resolve3_calls": tot["june"], "typing_rule_pass_lenient": tot["pass_lenient"],
            "typing_rule_pass_strict": tot["pass_strict"], "matched_80pct_reciprocal": tot["matched"],
            "identical_boundaries": tot["same_bounds"], "lenient_only": tot["lenient_only"],
            "strict_only": tot["strict_only"], "genomes_lenient_equals_june": tot["lenient_eq_june"],
            "resolve3_failures": tot["rc_fail"]}
    with open(os.path.join(evdir, "CC35_resolve_logic.tsv"), "w") as fh:
        fh.write("key\tvalue\nscenario\tCC35_resolve_logic\npipeline_commit\t%s\n" % sha)
        fh.write("".join("%s\t%s\n" % kv for kv in summ.items()))
        fh.write("note\tpatched resolve3.pl, mixed mode, on the June TIGER/Islander intermediates of every genome with "
                 "islands; typing_rule_pass = size >= 5 kb, crossover < 300 and a Y-/S-integrase (typing.pl's Reject "
                 "rules)\n")
    print(json.dumps(summ))
    return 0 if tot["rc_fail"] == 0 else 1


# ----------------------------------------------------------------------------- merged tree (supplementary)
MERGED_RUNS = (("A1", "arch", "arch_info.tsv", "A", ["--reblast"]), ("B1", "bact", "bact_info.tsv", "B", []))


def same(a, b):
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


def merged(work, repo, src):
    """Supplementary check of run_pipeline.sh against the merged scripts of all leaves: copies of the leaf run's A1
    and B1 output directories (SRC = WORK of 'all') are restarted with REPO's run_pipeline.sh without
    MI_ALLOW_SCRIPT_SKEW. Every genome must be reused ('[skip]': identical params.tsv), no step may fail, and the
    genome table and island_calls.tsv must agree with per_genome/<gid>/status.tsv (status, tiger_mode; n_islands +
    n_rejected = the islesFinal.gff rows, island_calls.tsv rows = n_islands). Writes WORK/merged_check.tsv."""
    os.makedirs(os.path.join(work, "runs"), exist_ok=True)
    sha, out, all_ok = commit(repo), [], True
    for name, ind, info, tax, extra in MERGED_RUNS:
        dst = os.path.join(work, name)
        keys, ok = {}, False
        try:
            shutil.rmtree(dst, ignore_errors=True)
            shutil.copytree(os.path.join(src, name), dst, symlinks=True)
            cmd = ["nice", "bash", os.path.join(repo, "run_pipeline.sh"), "-i", os.path.join(src, ind), "-o", dst,
                   "-j", "1", "-c", "1", "-t", tax, "--assembly-info", os.path.join(src, info), "--no-plots"] + extra
            rc = logged(work, "merged_" + name, cmd, base_env(work))
            pg = os.path.join(dst, "per_genome")
            st = {g: kv_file(os.path.join(pg, g, "status.tsv")) for g in sorted(os.listdir(pg))
                  if os.path.isfile(os.path.join(pg, g, "status.tsv"))}
            calling = open(os.path.join(dst, "logs", "steps", "calling.log")).read()
            reused = [g for g in st if "[skip] %s:" % g in calling]
            steps = tsv(os.path.join(dst, "logs", "steps.tsv"))
            bad = [r.get("step", "?") for r in steps if r.get("status") not in ("OK", "SKIPPED", "NOT_APPLICABLE")]
            gtab = tsv(os.path.join(dst, "results", "island_summary_per_genome.tsv"))
            gt = {r.get("genome") or r.get("accession", ""): r for r in gtab}
            per = {}
            for r in tsv(os.path.join(dst, "results", "island_calls.tsv")):
                g = r.get("genome") or r.get("island_uid", "").split("__")[0]
                per[g] = per.get(g, 0) + 1
            mism = []
            for g, s in st.items():
                row = gt.get(g)
                if row is None:
                    mism.append("%s missing from the genome table" % g)
                    continue
                for k, sk in (("status", "outcome"), ("tiger_mode", "tiger_mode")):
                    if not same(row.get(k, ""), s.get(sk, "")):
                        mism.append("%s %s=%s (status.tsv %s)" % (g, k, row.get(k, ""), s.get(sk, "")))
                # collect_islands.py leaves rejected islands out of island_calls.tsv (n_rejected) unless
                # --include-rejects; together they are the islesFinal.gff rows that status.tsv counts
                try:
                    n_tab, n_rej = int(float(row.get("n_islands") or 0)), int(float(row.get("n_rejected") or 0))
                except ValueError:
                    n_tab, n_rej = -1, 0
                if not same(n_tab + n_rej, s.get("n_islands") or 0):
                    mism.append("%s n_islands %s + n_rejected %s (status.tsv n_islands %s)" % (
                        g, row.get("n_islands"), row.get("n_rejected", 0), s.get("n_islands")))
                if per.get(g, 0) != n_tab:
                    mism.append("%s island_calls rows %d (genome table n_islands %s)" % (g, per.get(g, 0),
                                                                                       row.get("n_islands")))
            cols = [c for c in ("n_contigs", "n50_bp", "tiger_mode") if gtab and c in gtab[0]]
            keys = {"rc": rc, "genomes": len(st), "reused": len(reused), "failed_steps": ",".join(bad) or "none",
                    "steps": ",".join("%s:%s" % (r.get("step", "?"), r.get("status", "?")) for r in steps),
                    "island_calls": sum(per.values()), "genome_table_rows": len(gt),
                    "genome_table_new_columns": ",".join(cols), "mismatches": "; ".join(mism) or "none"}
            ok = rc == 0 and len(st) > 0 and len(reused) == len(st) and not bad and not mism and len(gt) == len(st) \
                and len(cols) == 3
        except Exception as e:  # noqa: BLE001 - report, do not hide the other run
            keys["error"] = repr(e)[:300]
        all_ok = all_ok and ok
        out.append((name, ok, keys))
    with open(os.path.join(work, "merged_check.tsv"), "w") as fh:
        fh.write("run\tkey\tvalue\n")
        fh.write("all\tmerged_commit\t%s\nall\tleaf_runs\t%s\nall\tresult\t%s\n" % (sha, src, "PASS" if all_ok else "FAIL"))
        for name, ok, keys in out:
            fh.write("%s\tresult\t%s\n" % (name, "PASS" if ok else "FAIL"))
            for k, v in keys.items():
                fh.write("%s\t%s\t%s\n" % (name, k, str(v).replace("\t", " ").replace("\n", " ")))
    print("merged check", "PASS" if all_ok else "FAIL", json.dumps([(n, o, k) for n, o, k in out])[:2000])
    return 0 if all_ok else 1


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["all", "prepare", "run", "evaluate", "cc35", "schedule", "merged"])
    ap.add_argument("name", nargs="?")
    ap.add_argument("--work", required=True)
    ap.add_argument("--repo", default=REPO_DEFAULT)
    ap.add_argument("--slots", type=int, default=4)
    ap.add_argument("--only", default="", help="comma-separated runs for 'schedule'")
    ap.add_argument("--no-skew", action="store_true",
                    help="all/prepare: run_pipeline.sh without MI_ALLOW_SCRIPT_SKEW (scripts of the merged leaves)")
    ap.add_argument("--from", dest="src", default="", help="merged: WORK of an earlier 'all' run of the leaf commit")
    a = ap.parse_args()
    W, R = os.path.abspath(a.work), os.path.abspath(a.repo)
    set_mode(W, a.no_skew if a.cmd in ("all", "prepare") else None)
    if a.cmd == "merged":
        if not a.src:
            ap.error("merged needs --from WORK_OF_THE_LEAF_RUN")
        sys.exit(merged(W, R, os.path.abspath(a.src)))
    if a.cmd == "prepare":
        prepare(W, R)
    elif a.cmd == "run":
        sys.exit(run(a.name, W, R))
    elif a.cmd == "evaluate":
        evaluate(W, R)
    elif a.cmd == "cc35":
        sys.exit(cc35(W, R))
    elif a.cmd == "schedule":
        schedule(W, R, a.slots, [x for x in a.only.split(",") if x] or None)
    else:
        prepare(W, R)
        env = base_env(W)
        env["PERL5LIB"] = os.path.join(R, "tests", "calling", "stubs", "perl_hide")
        logged(W, "S04", ["bash", os.path.join(R, "run_pipeline.sh"), "-i", os.path.join(W, "arch"), "-o",
                          os.path.join(W, "S04"), "-t", "A", "--no-plots"], env)
        schedule(W, R, a.slots)
        evaluate(W, R)


if __name__ == "__main__":
    main()
