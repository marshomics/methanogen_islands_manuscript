#!/usr/bin/env python3
"""Effect of a resolve3.pl change on a finished run, measured without touching it (used for TIGER patches 20/21).

compare.py PER_GENOME OLD_TIGER_BIN NEW_TIGER_BIN OUTDIR TASK NTASK

For every genome directory with a resolve3.gff (every NTASK-th one, offset TASK-1): copy resolve3.pl's inputs to a
temporary directory and run
  old   the resolve3.pl the run used            -> must equal the run's own resolve3.pl output
                                                   (resolve3.raw.gff when the runner's patch 16/17 steps changed it)
  new   the patched resolve3.pl                 -> compared with the run's final resolve3.gff
  new2  the patched resolve3.pl a second time, with the prevScores.gff the first run left behind
One row per genome goes to OUTDIR/rows/task_<TASK>.tsv; outputs of every genome with any difference go to
OUTDIR/diff/<gid>/. Nothing is written outside OUTDIR and the temporary directory.
"""
import os, shutil, subprocess, sys, tempfile, time

pg, old_bin, new_bin, outdir, task, ntask = sys.argv[1:7]
task, ntask = int(task), int(ntask)
os.makedirs(os.path.join(outdir, "rows"), exist_ok=True)
os.makedirs(os.path.join(outdir, "diff"), exist_ok=True)
gids = sorted(d for d in os.listdir(pg) if not d.startswith(".") and os.path.isfile(os.path.join(pg, d, "resolve3.gff")))
mine = gids[task - 1::ntask]
env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0")
COLS = ["gid", "calls_file", "n_tiger_calls", "n_islander_calls", "n_delivered_raw", "n_delivered_final", "rc_old",
        "rc_new", "rc_new2", "n_old", "n_new", "old_eq_raw", "new_eq_final", "new_eq_raw", "new2_eq_new",
        "new_nameless_rows", "new_repeated_ids", "old_nameless_rows", "old_repeated_ids", "seconds", "note"]


def rows(text):
    return [l.split("\t") for l in text.splitlines() if l.count("\t") >= 8]


def ids(text):
    out = []
    for r in rows(text):
        for kv in r[8].split(";"):
            if kv.startswith("ID="):
                out.append(kv[3:])
    return out


def read(path):
    return open(path, errors="replace").read() if os.path.isfile(path) else None


def resolve(bindir, work, calls, tag):
    for f in ("resolve3.gff", "test.fa"):
        if os.path.exists(os.path.join(work, f)):
            os.remove(os.path.join(work, f))
    p = subprocess.run(["perl", os.path.join(bindir, "resolve3.pl"), "mixed", "lenient", "genome", calls,
                        "islander/islander.gff"], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, errors="replace")
    with open(os.path.join(work, tag + ".log"), "w") as fh:
        fh.write(p.stdout)
    out = read(os.path.join(work, "resolve3.gff"))
    if out is not None:
        shutil.copy(os.path.join(work, "resolve3.gff"), os.path.join(work, tag + ".gff"))
    return p.returncode, out


rowfile = os.path.join(outdir, "rows", "task_%d.tsv" % task)
done = set()
if os.path.exists(rowfile):
    done = {l.split("\t")[0] for l in open(rowfile)}
with open(rowfile, "a") as fh:
    if not done:
        fh.write("\t".join(COLS) + "\n")
    for gid in mine:
        if gid in done:
            continue
        t0 = time.time()
        src = os.path.join(pg, gid)
        calls = "tiger_no_integrases.gff" if os.path.isfile(os.path.join(src, "tiger_no_integrases.gff")) else "genome.island.merge.gff"
        note = []
        work = tempfile.mkdtemp(prefix="r3cmp.")
        try:
            os.makedirs(os.path.join(work, "trna")); os.makedirs(os.path.join(work, "islander"))
            for f in ("genome.fa", "genome.gff", "genome.stats", "genome.tax", calls, "trna/ttm.gff", "islander/islander.gff"):
                s = os.path.join(src, f)
                if os.path.isfile(s):
                    shutil.copyfile(s, os.path.join(work, f))   # copyfile follows links: islander/genome.fa etc. stay untouched
                elif f != "genome.tax":
                    note.append("missing " + f)
            raw = read(os.path.join(src, "resolve3.raw.gff"))
            final = read(os.path.join(src, "resolve3.gff"))
            if raw is None:
                raw = final
            rc_old, old = resolve(old_bin, work, calls, "old")
            if os.path.exists(os.path.join(work, "prevScores.gff")):
                os.rename(os.path.join(work, "prevScores.gff"), os.path.join(work, "old.prevScores.gff"))
            rc_new, new = resolve(new_bin, work, calls, "new")
            rc_new2, new2 = resolve(new_bin, work, calls, "new2")
            nameless = lambda t: sum(1 for r in rows(t or "") if r[0] == "")
            repeated = lambda t: len(ids(t or "")) - len(set(ids(t or "")))
            rec = [gid, calls, len(rows(read(os.path.join(src, calls)) or "")),
                   len(rows(read(os.path.join(src, "islander/islander.gff")) or "")), len(rows(raw)), len(rows(final)),
                   rc_old, rc_new, rc_new2, len(rows(old or "")), len(rows(new or "")), int(old == raw), int(new == final),
                   int(new == raw), int(new2 == new), nameless(new), repeated(new), nameless(old), repeated(old)]
            if not (old == raw and new == final and new2 == new and rc_old == 0 and rc_new == 0 and rc_new2 == 0) or note:
                d = os.path.join(outdir, "diff", gid)
                os.makedirs(d, exist_ok=True)
                for f in ("old.gff", "new.gff", "new2.gff", "old.log", "new.log", "new2.log", calls):
                    if os.path.isfile(os.path.join(work, f)):
                        shutil.copyfile(os.path.join(work, f), os.path.join(d, f))
                open(os.path.join(d, "delivered.raw.gff"), "w").write(raw)
                open(os.path.join(d, "delivered.final.gff"), "w").write(final)
            rec += ["%.1f" % (time.time() - t0), "; ".join(note)]
        except Exception as e:   # keep going; the row says what happened
            rec = [gid, calls] + ["NA"] * (len(COLS) - 3) + ["error: %r" % (e,)]
        finally:
            shutil.rmtree(work, ignore_errors=True)
        fh.write("\t".join(str(x) for x in rec) + "\n")
        fh.flush()
print("task %d of %d: %d genomes" % (task, ntask, len(mine)))
