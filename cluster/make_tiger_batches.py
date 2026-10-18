#!/usr/bin/env python3
"""
make_tiger_batches.py
=====================

Generate SGE batch-submission scripts that run Islander + TIGER2
(https://github.com/sandialabs/TIGER) over a directory of GTDB archaeal
assemblies, split into batches of N genomes.

Reference DBs (one of):
  --genome-to-db FILE  per-genome reference DB from build_tiger_dbs.py
                       (genome_to_db.tsv). Each query uses its species DB.
  --tiger-db PREFIX    a single reference DB (fallback if no per-genome lookup).

Leave-one-out:
  --leave-one-out      exclude each query genome's own sequences from its
                       reference DB (alias via blastdb_aliastool, no rebuild),
                       so a genome is never its own reference.

For each batch it writes:
  <jobdir>/batches/batch_<NNN>.list   - the genome paths in the batch
  <jobdir>/submit/tiger_b<NNN>.sh      - an SGE script (qsub-ready)
Plus once: <jobdir>/run_tiger_islander.sh and <jobdir>/submit_all.sh.

Usage
-----
  python3 make_tiger_batches.py \
      --assemblies-dir .../gtdb_archaea/seqs \
      --jobdir .../gtdb_archaea/tiger_jobs \
      --outbase .../gtdb_archaea/tiger_out \
      --tiger-bin .../TIGER/bin \
      --genome-to-db .../gtdb_archaea/tiger_dbs/genome_to_db.tsv \
      --leave-one-out
  bash <jobdir>/submit_all.sh
"""

import argparse
import glob
import math
import os
import stat

RUNNER = r"""#!/bin/bash
# Islander + TIGER2 (+ resolve + typing) for ONE genome, with per-genome
# reference-DB selection and optional leave-one-out.
# Env: OUTBASE (req), TAX (def A), CPU (def 1), GENOME_TO_DB, TIGER_DB, LEAVE_ONE_OUT
set -uo pipefail
fna="${1:?usage: run_tiger_islander.sh <genome.fna>}"
: "${OUTBASE:?set OUTBASE}"
TAX="${TAX:-A}"; CPU="${CPU:-1}"; LOO="${LEAVE_ONE_OUT:-0}"

gid="$(basename "$fna")"; gid="${gid%.gz}"; gid="${gid%.fna}"; gid="${gid%.fa}"
acc="$(printf '%s' "$gid" | grep -oE 'GC[AF]_[0-9]+\.[0-9]+' | head -1)"; acc="${acc:-$gid}"
wd="$OUTBASE/$gid"
[ -s "$wd/islesFinal.gff" ] && { echo "[skip] $gid"; exit 0; }   # already finished
rm -rf "$wd"; mkdir -p "$wd"; log="$wd/run.log"                   # fresh start: TIGER skips steps whose output exists, so reuse of stale partials must be prevented

# resolve the reference DB (genome_to_db.tsv col5 = db_prefix), else TIGER_DB
db=""
if [ -n "${GENOME_TO_DB:-}" ] && [ -f "${GENOME_TO_DB:-/dev/null}" ]; then
  db="$(awk -F'\t' -v a="$acc" '$1==a{print $5; exit}' "$GENOME_TO_DB")"
fi
[ -z "$db" ] && db="${TIGER_DB:-}"
if [ -z "$db" ]; then echo "[$gid] ERROR: no reference DB for $acc" >>"$log"; exit 1; fi

# stage genome as a REAL file named exactly 'genome.fa' (TIGER hardcodes this
# name in tfind.pl/resolve/typing; any other name -> "genome.fa: No such file").
fa="$wd/genome.fa"
case "$fna" in
  *.gz) zcat -- "$fna" > "$fa" ;;
  *)    cp -f -- "$fna" "$fa" ;;
esac
if [ ! -s "$fa" ]; then echo "[$gid] ERROR: staged genome empty ($fna)" >>"$log"; exit 1; fi

# leave-one-out: alias the reference DB to drop THIS genome's own sequence IDs
refdb="$db"
if [ "$LOO" = "1" ]; then
  grep '^>' "$fna" | sed 's/^>//; s/[[:space:]].*//' | sort -u > "$wd/query.sids"
  if blastdbcmd -db "$db" -entry all -outfmt '%a' 2>/dev/null | sort -u > "$wd/db.sids"; then
    comm -23 "$wd/db.sids" "$wd/query.sids" > "$wd/loo.sids"
    if [ -s "$wd/loo.sids" ] && [ "$(wc -l < "$wd/loo.sids")" -lt "$(wc -l < "$wd/db.sids")" ]; then
      if blastdb_aliastool -seqid_file_in "$wd/loo.sids" -seqid_file_out "$wd/loo.bsl" >>"$log" 2>&1 \
         && blastdb_aliastool -db "$db" -dbtype nucl -seqidlist "$wd/loo.bsl" \
              -out "$wd/loo_db" -title "loo_$gid" >>"$log" 2>&1; then
        refdb="$wd/loo_db"
      fi
    elif [ ! -s "$wd/loo.sids" ]; then
      echo "[$gid] WARN: leave-one-out would empty the DB; using full DB" >>"$log"
    fi
  fi
  [ "$refdb" = "$db" ] && echo "[$gid] NOTE: using full DB (alias not built)" >>"$log"
fi

cd "$wd" || exit 1
{
  echo "=== $gid  start $(date)  refdb=$refdb ==="
  echo "--- islander ---"; islander.pl -verbose -tax "$TAX" -cpu "$CPU" genome.fa
  echo "--- tiger ---";    tiger.pl   -verbose -tax "$TAX" -cpu "$CPU" -db "$refdb" -fasta genome.fa
  merge="$(ls *island.merge.gff 2>/dev/null | head -1)"
  if [ -n "$merge" ] && [ -s islander.gff ]; then
    echo "--- resolve + typing ---"
    resolve3.pl mixed lenient genome "$merge" islander.gff
    typing.pl resolve3.gff
  else
    echo "WARN: missing TIGER merge ('$merge') or islander.gff; skipped resolve/typing"
  fi
  echo "=== $gid  done $(date) ==="
} >>"$log" 2>&1
"""

SUBMIT = """#!/bin/bash
#$ -N tiger_b@@NNN@@
#$ -pe parallel @@CORES@@
#$ -o @@LOGDIR@@/tiger_b@@NNN@@.out
#$ -j y
#$ -cwd
#$ -l h_rt=@@HRT@@
#$ -l h_vmem=@@HVMEM@@
#$ -m eab
#$ -e @@LOGDIR@@/tiger_b@@NNN@@.err
#$ -M @@EMAIL@@

# First, source ~/.bashrc (assuming that conda has already been setup)
. ~/.bashrc

# Next, activate the conda environment
mamba activate @@ENV@@

# Make the TIGER/Islander executables available and set the pipeline env
export PATH="@@TIGERBIN@@:$PATH"
export OUTBASE="@@OUTBASE@@"
export TIGER_DB="@@TIGERDB@@"
export GENOME_TO_DB="@@GENOME_TO_DB@@"
export LEAVE_ONE_OUT="@@LOO@@"
export TAX="@@TAX@@"
export CPU=1

mkdir -p "$OUTBASE"
# run @@CORES@@ genomes at once (one cpu each) to fill the 20-slot job
xargs -a "@@JOBDIR@@/batches/batch_@@NNN@@.list" -P @@CORES@@ -I GENOME \\
    bash "@@JOBDIR@@/run_tiger_islander.sh" GENOME
"""


def chmodx(path):
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assemblies-dir", default="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/gtdb_archaea/seqs")
    ap.add_argument("--pattern", default="*.fna")
    ap.add_argument("--jobdir", default="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/gtdb_archaea/tiger_jobs")
    ap.add_argument("--outbase", default="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/gtdb_archaea/tiger_out")
    ap.add_argument("--tiger-bin", default="/ebio/abt3_scratch/jmarsh/bin/TIGER/bin")
    ap.add_argument("--tiger-db", default="", help="single reference DB (fallback if --genome-to-db unset)")
    ap.add_argument("--genome-to-db", default="", help="genome_to_db.tsv from build_tiger_dbs.py (per-genome DB)")
    ap.add_argument("--leave-one-out", action="store_true", help="exclude each query from its own reference DB")
    ap.add_argument("--batch-size", type=int, default=250)
    ap.add_argument("--cores", type=int, default=20)
    ap.add_argument("--tax", default="A")
    ap.add_argument("--env", default="tiger")
    ap.add_argument("--logdir", default="")
    ap.add_argument("--email", default="james.marsh@tuebingen.mpg.de")
    ap.add_argument("--h-rt", default="400:0:0")
    ap.add_argument("--h-vmem", default="20G")
    args = ap.parse_args()

    logdir = args.logdir or os.path.join(args.jobdir, "stdout")
    for d in (args.jobdir, os.path.join(args.jobdir, "batches"),
              os.path.join(args.jobdir, "submit"), logdir):
        os.makedirs(d, exist_ok=True)

    genomes = sorted(glob.glob(os.path.join(args.assemblies_dir, args.pattern)))
    if not genomes:
        raise SystemExit("no files matching %s in %s" % (args.pattern, args.assemblies_dir))
    n_batches = math.ceil(len(genomes) / args.batch_size)
    width = max(3, len(str(n_batches)))

    runner_path = os.path.join(args.jobdir, "run_tiger_islander.sh")
    with open(runner_path, "w") as f:
        f.write(RUNNER)
    chmodx(runner_path)

    loo = "1" if args.leave_one_out else "0"
    submit_paths = []
    for i in range(n_batches):
        nnn = str(i + 1).zfill(width)
        batch = genomes[i * args.batch_size:(i + 1) * args.batch_size]
        with open(os.path.join(args.jobdir, "batches", "batch_%s.list" % nnn), "w") as f:
            f.write("\n".join(batch) + "\n")
        script = (SUBMIT
                  .replace("@@NNN@@", nnn).replace("@@CORES@@", str(args.cores))
                  .replace("@@LOGDIR@@", logdir).replace("@@HRT@@", args.h_rt)
                  .replace("@@HVMEM@@", args.h_vmem).replace("@@EMAIL@@", args.email)
                  .replace("@@ENV@@", args.env).replace("@@TIGERBIN@@", args.tiger_bin)
                  .replace("@@OUTBASE@@", args.outbase).replace("@@TIGERDB@@", args.tiger_db)
                  .replace("@@GENOME_TO_DB@@", args.genome_to_db).replace("@@LOO@@", loo)
                  .replace("@@TAX@@", args.tax).replace("@@JOBDIR@@", args.jobdir))
        sp = os.path.join(args.jobdir, "submit", "tiger_b%s.sh" % nnn)
        with open(sp, "w") as f:
            f.write(script)
        chmodx(sp)
        submit_paths.append(sp)

    all_path = os.path.join(args.jobdir, "submit_all.sh")
    with open(all_path, "w") as f:
        f.write("#!/bin/bash\n# qsub every batch\nset -e\n")
        for sp in submit_paths:
            f.write('qsub "%s"\n' % sp)
    chmodx(all_path)

    print("genomes: %d | batch size: %d | batches: %d" % (len(genomes), args.batch_size, n_batches))
    print("leave-one-out: %s | per-genome DB: %s" % (loo == "1", bool(args.genome_to_db)))
    print("run all: bash %s" % all_path)
    if not args.genome_to_db and not args.tiger_db:
        print("\n!! set --genome-to-db (from build_tiger_dbs.py) or --tiger-db, or TIGER will have no reference DB.")


if __name__ == "__main__":
    main()
