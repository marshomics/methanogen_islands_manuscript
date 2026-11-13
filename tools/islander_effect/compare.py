#!/usr/bin/env python3
"""Effect of an island_finder.pl change on a finished run, measured without touching it (used for TIGER patch 23).

compare.py PER_GENOME OLD_TIGER_BIN NEW_TIGER_BIN OUTDIR TASK NTASK

For every genome directory (every NTASK-th one, offset TASK-1) and every contig of it whose tRNA search left at least
two island candidates (in.islander.log; a contig without that log line is run too), island_finder.pl's inputs are
copied to a temporary directory and run with
  old   the island_finder.pl the run used   -> must equal the run's own in.island.gff
  new   the changed island_finder.pl        -> compared with the run's in.island.gff
A contig with fewer than two candidates has no tandem group to tile and is not run. For a genome with any changed
contig, islander.gff is assembled the way islander.pl's PrintFinal does (checked against the run's islander.gff) and
the new resolve3.pl is run on copies of its inputs with the run's and with the new islander.gff.
Rows go to OUTDIR/contigs/task_<TASK>.tsv (contigs run) and OUTDIR/genomes/task_<TASK>.tsv (all genomes); outputs of
changed contigs and genomes go to OUTDIR/diff/<gid>/. Nothing is written outside OUTDIR and the temporary directory.
"""
import os, re, shutil, subprocess, sys, tempfile

pg, old_bin, new_bin, outdir, task, ntask = sys.argv[1:7]
task, ntask = int(task), int(ntask)
for d in ("contigs", "genomes", "diff"):
    os.makedirs(os.path.join(outdir, d), exist_ok=True)
gids = sorted(d for d in os.listdir(pg) if not d.startswith(".") and os.path.isdir(os.path.join(pg, d, "islander")))
mine = gids[task - 1::ntask]
env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0")
TAXONOMY = "division=;phylum=;class=;order=;family=;genus=;species=;org=;taxid=gencode=11;"
CCOLS = ["gid", "contig", "candidates", "rc_old", "rc_new", "delivered_present", "old_eq_delivered", "new_eq_delivered",
         "n_delivered", "n_new", "n_delivered_no_integrase", "n_new_no_integrase"]
GCOLS = ["gid", "status_outcome", "contigs", "contigs_with_trna_hits", "contigs_run", "contigs_old_ne_delivered",
         "contigs_new_ne_delivered", "assembled_eq_delivered", "islander_rows_delivered", "islander_rows_new",
         "resolve3_rows_base", "resolve3_rows_new", "resolve3_changed", "note"]


def read(p):
    return open(p, errors="replace").read() if os.path.isfile(p) else None


def rows(t):
    return [l.split("\t") for l in (t or "").splitlines() if l.count("\t") >= 8]


def no_int(t):
    return sum(1 for r in rows(t) if re.search(r"(?:^|;)intList=;", r[8]))


def finder(bindir, work, nick, tag):
    for f in ("in.island.gff", "in.islandOverlapped.gff", "test.fa"):
        if os.path.exists(os.path.join(work, f)):
            os.remove(os.path.join(work, f))
    p = subprocess.run(["perl", os.path.join(bindir, "island_finder.pl"), "in", "genome", "-nickname", nick, "-verbose",
                        "-criterion", "score"], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, errors="replace")
    open(os.path.join(work, tag + ".log"), "w").write(p.stdout)
    out = read(os.path.join(work, "in.island.gff"))
    if out is not None:
        shutil.copy(os.path.join(work, "in.island.gff"), os.path.join(work, tag + ".gff"))
    return p.returncode, out


def assemble(per_contig):
    """islander.pl PrintFinal: contigs in sorted order, ID = name (+ serial from the second use of a name)."""
    serials, out = {}, []
    for contig in sorted(per_contig):
        for line in (per_contig[contig] or "").splitlines():
            m = re.search(r";name=([^;]+)", line)
            if not m:
                continue
            name = m.group(1)
            serials[name] = serials.get(name, 0) + 1
            if serials[name] > 1:
                name += str(serials[name])
            line = re.sub(r"ID=[^;]+", lambda _m: "ID=" + name, line, count=1)
            line = re.sub(r";name=([^;]+)", "", line, count=1)
            out.append(line + TAXONOMY + "\n")
    return "".join(out)


def resolve(bindir, src, islander_text, work):
    calls = "tiger_no_integrases.gff" if os.path.isfile(os.path.join(src, "tiger_no_integrases.gff")) else "genome.island.merge.gff"
    os.makedirs(os.path.join(work, "trna")); os.makedirs(os.path.join(work, "islander"))
    for f in ("genome.fa", "genome.gff", "genome.stats", "genome.tax", calls, "trna/ttm.gff"):
        s = os.path.join(src, f)
        if os.path.isfile(s):
            shutil.copyfile(s, os.path.join(work, f))
        elif f != "genome.tax":
            return None, "missing " + f
    open(os.path.join(work, "islander/islander.gff"), "w").write(islander_text)
    p = subprocess.run(["perl", os.path.join(bindir, "resolve3.pl"), "mixed", "lenient", "genome", calls, "islander/islander.gff"],
                       cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
    out = read(os.path.join(work, "resolve3.gff"))
    return out, ("" if p.returncode == 0 else "resolve3 exit %d" % p.returncode)


cpath = os.path.join(outdir, "contigs", "task_%d.tsv" % task)
gpath = os.path.join(outdir, "genomes", "task_%d.tsv" % task)
done = set()
if os.path.isfile(gpath):     # resume: keep finished genomes, drop contig rows of a genome that was cut off
    glines = [l for l in open(gpath) if l.endswith("\n")]
    done = {l.split("\t")[0] for l in glines[1:]}
    clines = [l for l in open(cpath) if l.endswith("\n")] if os.path.isfile(cpath) else []
    open(gpath, "w").writelines(glines)
    open(cpath, "w").writelines(l for i, l in enumerate(clines) if i == 0 or l.split("\t")[0] in done)
    cf, gf = open(cpath, "a"), open(gpath, "a")
else:
    cf, gf = open(cpath, "w"), open(gpath, "w")
    cf.write("\t".join(CCOLS) + "\n"); gf.write("\t".join(GCOLS) + "\n")
for gid in mine:
    if gid in done:
        continue
    src = os.path.join(pg, gid); isl = os.path.join(src, "islander")
    nick = gid.replace(".", "_")
    note = []
    st = read(os.path.join(src, "status.tsv")) or ""
    m = re.search(r"^outcome\t(\S+)", st, re.M)
    outcome = m.group(1) if m else "none"
    stats = read(os.path.join(isl, "genome.stats"))
    if stats is None:
        gf.write("\t".join([gid, outcome] + ["NA"] * (len(GCOLS) - 3) + ["no islander/genome.stats"]) + "\n"); gf.flush()
        continue
    contigs = sorted(l.split("\t")[0] for l in stats.splitlines() if l.strip() and l.split("\t")[0] != "all")
    n_hits = n_run = n_old_ne = n_new_ne = 0
    new_by_contig = {}
    # islander.pl logs every contig's number of tRNA-fragment blast hits (run.log); a contig with fewer than two
    # cannot have two candidates, so its directory is not even opened. Without those lines every contig is looked at.
    blast_hits = dict(re.findall(r"^Islander contig (\S+): (\d+) candidate\(s\) from tRNA fragment hits", read(os.path.join(src, "run.log")) or "", re.M))
    try:
        for contig in contigs:
            d = os.path.join(isl, contig)
            if contig in blast_hits:
                if int(blast_hits[contig]) > 0:
                    n_hits += 1
                if int(blast_hits[contig]) < 2:
                    continue
            else:
                tb = os.path.join(d, "in.trnablast")
                if not os.path.isfile(tb) or os.path.getsize(tb) == 0:
                    continue
                n_hits += 1
            log = read(os.path.join(d, "in.islander.log")) or ""
            m = re.search(r"^(\d+) candidate islands \(including too-longs", log, re.M)
            cand = int(m.group(1)) if m else -1          # -1: island_finder.pl did not get that far
            if 0 <= cand < 2:
                continue
            n_run += 1
            work = tempfile.mkdtemp(prefix="ifcmp.")
            try:
                for f in ("in.stats", "in.domains.gff", "in.gff", "in.fa", "in.trnablast"):
                    shutil.copyfile(os.path.join(d, f), os.path.join(work, f))
                delivered = read(os.path.join(d, "in.island.gff")) if cand >= 0 else None
                rc_old, old = finder(old_bin, work, nick, "old")
                rc_new, new = finder(new_bin, work, nick, "new")
                oe = int(old == delivered) if delivered is not None else "NA"
                ne = int(new == delivered) if delivered is not None else 0
                n_old_ne += (oe == 0)
                n_new_ne += (ne == 0)
                cf.write("\t".join(str(x) for x in [gid, contig, cand, rc_old, rc_new, int(delivered is not None), oe, ne,
                                                    len(rows(delivered)), len(rows(new)), no_int(delivered), no_int(new)]) + "\n")
                cf.flush()
                if ne == 0 or oe == 0 or rc_new != 0:
                    new_by_contig[contig] = new
                    dd = os.path.join(outdir, "diff", gid, contig)
                    os.makedirs(dd, exist_ok=True)
                    for f in ("old.gff", "new.gff", "old.log", "new.log"):
                        if os.path.isfile(os.path.join(work, f)):
                            shutil.copyfile(os.path.join(work, f), os.path.join(dd, f))
                    if delivered is not None:
                        open(os.path.join(dd, "delivered.gff"), "w").write(delivered)
            finally:
                shutil.rmtree(work, ignore_errors=True)
        rec = [gid, outcome, len(contigs), n_hits, n_run, n_old_ne, n_new_ne]
        if n_new_ne:
            per_del = {c: read(os.path.join(isl, c, "in.island.gff")) for c in contigs}
            per_new = dict(per_del); per_new.update(new_by_contig)
            a_del, a_new = assemble(per_del), assemble(per_new)
            delivered_gff = read(os.path.join(isl, "islander.gff"))
            dd = os.path.join(outdir, "diff", gid)
            open(os.path.join(dd, "islander.new.gff"), "w").write(a_new)
            if delivered_gff is not None:
                open(os.path.join(dd, "islander.delivered.gff"), "w").write(delivered_gff)
            aeq = int(a_del == delivered_gff) if delivered_gff is not None else "NA"
            base = new = None
            if delivered_gff is not None and os.path.isfile(os.path.join(src, "resolve3.gff")):
                w1, w2 = tempfile.mkdtemp(prefix="r3base."), tempfile.mkdtemp(prefix="r3new.")
                try:
                    base, n1 = resolve(new_bin, src, delivered_gff, w1)
                    new, n2 = resolve(new_bin, src, a_new, w2)
                    note += [x for x in (n1, n2) if x]
                finally:
                    shutil.rmtree(w1, ignore_errors=True); shutil.rmtree(w2, ignore_errors=True)
                for nm, t in (("resolve3.base.gff", base), ("resolve3.new.gff", new)):
                    if t is not None:
                        open(os.path.join(dd, nm), "w").write(t)
            else:
                note.append("no delivered islander.gff or resolve3.gff: resolve3 not compared")
            rec += [aeq, len(rows(delivered_gff)), len(rows(a_new)), len(rows(base)) if base is not None else "NA",
                    len(rows(new)) if new is not None else "NA", int(base != new) if base is not None and new is not None else "NA"]
        else:
            rec += ["NA"] * 6
        rec.append("; ".join(note))
    except Exception as e:   # keep going; the row says what happened
        rec = [gid, outcome] + ["NA"] * (len(GCOLS) - 3) + ["error: %r" % (e,)]
    gf.write("\t".join(str(x) for x in rec) + "\n"); gf.flush()
cf.close(); gf.close()
print("task %d of %d: %d genomes" % (task, ntask, len(mine)))
