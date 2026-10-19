#!/usr/bin/env bash
# L10, CC-08 and CC-26 evidence for gate I3 (tools/check_signatures.py section C). Each signature is reproduced as a
# matched pair: the same trigger, inputs and database on both sides; only the code differs.
#   before  the original pipeline: commit BASE (ff68960, the import of the June tree) checked out from this
#           repository's history into <work>/base_tree, every file's mode copied from the original tree ORIG and its
#           content compared with ORIG file by file (info.tsv); TIGER/db links this checkout's TIGER/db
#   after   this checkout (HEAD)
# Run on morty inside one SGE job, then download <dest> to tests/integration/runs/latent_calling/:
#   qsub -b y -pe parallel N -l h_vmem=10G ... bash <repo>/tests/integration/latent_calling.sh <work> <dest>
# At most N (NSLOTS) runs at a time: phase 1 = L10-before and the four CC runs, phase 2 = L10-after.
# Signatures and triggers (J = min(3, N), the same on both sides):
#   L10    run_pipeline.sh -i arch -o rel -j J -c 1 -t A --no-plots, started inside <work>/L10/<side>/ (relative -i/-o),
#          on the three H. salinarum control genomes
#   CC-08  bin/run_one_genome.sh on NRC-1 with OUTBASE, TAX=A, CPU=1, LEAVE_ONE_OUT=1 and TIGER_DB = one raw-id BLAST DB
#          of the three H. salinarum genomes (built as the original driver builds its combined DB); a prokka shim first
#          on PATH fails when islander.pl is an ancestor process (the annotation step inside Islander, via tater.pl)
#          and runs the real prokka otherwise; every call is logged to shim_calls.tsv
#   CC-26  the cluster path's per-genome runner on V107_i2 (June: no Islander call, 2 TIGER islands) with the June
#          reference DB and leave-one-out. before: <jobdir>/run_tiger_islander.sh written by the original
#          cluster/make_tiger_batches.py, run with bash and the exports of the original SGE wrapper (its '. ~/.bashrc'
#          and 'mamba activate' are replaced by an explicit PATH; the wrapper is harvested, not run). after: the batch job
#          submit/tiger_b001.sh written by the current cluster/make_tiger_batches.py, run with bash
# Harvested per side: the command, exit status, logs, a listing of every output file (files.tsv) and the small caller
# outputs (run.log, status.tsv, islander.gff, genome.island.merge.gff, islesFinal.gff, failed lists, ledgers).
# No verdict is computed here; tools/check_signatures.py judges both sides with the same rules.
set -u
work=$1; dest=$2
REPO=${MI_REPO:-$(cd "$(dirname "$0")/../.." && pwd -P)}
[ -f "$REPO/run_pipeline.sh" ] || { echo "not a pipeline checkout: $REPO (set MI_REPO)" >&2; exit 2; }
S=/ebio/abt3_scratch/jmarsh/software/science
ENV=${MI_ENV:-$S/env/tiger_islander}
ORIG=${ORIG:-/ebio/abt3_scratch/jmarsh/software/meth_islands}
BASE=${BASE:-ff6896083f8d3c8c87743e119aa4513664061481}
ARCH=${ARCH:-$S/.claude-science/jobs/74229608-29b5-42d6-ae04-e4ff08d5ae9b/genomes_arch}
NRC1=GCF_000006805.1_ASM680v1
G26=${G26:-V107_i2}
JUNE_FNA=${JUNE_FNA:-/ebio/abt3_projects2/methanogen_defense/data/fna_combined}
JUNE_DB=${JUNE_DB:-$ORIG/output/refdb/all_genomes}
P0="$ENV/bin:/usr/bin:/bin"
N=${NSLOTS:-4}; J=$(( N < 3 ? N : 3 ))
unset MI_ALLOW_SCRIPT_SKEW MI_PIPELINE_COMMIT OUTBASE TIGER_DB GENOME_TO_DB ASSEMBLY_INFO TIGER_MODE LEAVE_ONE_OUT PERL5LIB
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
export TMPDIR=/tmp/${USER}/mi_latent_${JOB_ID:-$$}; mkdir -p "$TMPDIR"
for x in "$ARCH/$NRC1.fna" "$JUNE_FNA/$G26.fna" "$JUNE_DB.nal" "$REPO/TIGER/db"; do
  [ -e "$x" ] || [ -e "${x%.nal}.nsq" ] || { echo "missing input: $x" >&2; exit 2; }
done
rm -rf "$work" "$dest" && mkdir -p "$work" "$dest" || exit 2
work=$(cd "$work" && pwd -P); dest=$(cd "$dest" && pwd -P)

# ------------------------------------------------------------------ the original tree at BASE, modes from ORIG
BT=$work/base_tree
git clone -q --no-hardlinks "$REPO" "$BT" && git -C "$BT" checkout -q "$BASE" || { echo "cannot check out $BASE" >&2; exit 2; }
n_same=0; n_diff=0; n_new=0
: > "$dest/base_tree_differs.txt"; : > "$dest/base_tree_not_in_original.txt"
while IFS= read -r f; do
  if [ -f "$ORIG/$f" ]; then
    if cmp -s "$ORIG/$f" "$BT/$f"; then n_same=$((n_same + 1)); else n_diff=$((n_diff + 1)); echo "$f" >> "$dest/base_tree_differs.txt"; fi
    chmod --reference="$ORIG/$f" "$BT/$f"
  else
    n_new=$((n_new + 1)); echo "$f" >> "$dest/base_tree_not_in_original.txt"
  fi
done < <(git -C "$BT" ls-files)
ln -s "$REPO/TIGER/db" "$BT/TIGER/db"

# ------------------------------------------------------------------ shared inputs
mkdir -p "$work/refdb_arch" "$work/shim"
cat "$ARCH"/*.fna > "$work/refdb_arch/arch.fna"
"$ENV/bin/makeblastdb" -in "$work/refdb_arch/arch.fna" -dbtype nucl -parse_seqids -out "$work/refdb_arch/arch" \
  -title arch > "$work/refdb_arch/makeblastdb.log" 2>&1 || { echo "makeblastdb failed" >&2; exit 2; }
cat > "$work/shim/prokka" <<'SHIM'
#!/bin/bash
# test shim (gate I3, CC-08): fails when islander.pl is an ancestor process, otherwise runs the real prokka
p=$PPID; under=no
while [ -n "$p" ] && [ "$p" -gt 1 ]; do
  case "$(ps -o args= -p "$p" 2>/dev/null)" in *islander.pl*) under=yes; break;; esac
  p=$(ps -o ppid= -p "$p" 2>/dev/null | tr -d ' ')
done
if [ "$under" = yes ]; then
  printf '%s\tfail\t%s\n' "$(date +%s)" "$PWD" >> "$SHIM_LOG"
  echo "prokka (test shim): simulated failure under islander.pl" >&2
  exit 1
fi
printf '%s\treal\t%s\n' "$(date +%s)" "$PWD" >> "$SHIM_LOG"
exec "$PROKKA_REAL" "$@"
SHIM
chmod +x "$work/shim/prokka"

{
  printf 'key\tvalue\n'
  printf 'pipeline_commit\t%s\n' "$(git -C "$REPO" rev-parse HEAD)"
  printf 'tracked_changes\t%s\n' "$(git -C "$REPO" status --porcelain --untracked-files=no | wc -l)"
  printf 'baseline_commit\t%s\n' "$BASE"
  printf 'original_tree\t%s\n' "$ORIG"
  printf 'base_tree_files_identical_to_original\t%s\n' "$n_same"
  printf 'base_tree_files_differing_from_original\t%s\n' "$n_diff"
  printf 'base_tree_files_not_in_original\t%s\n' "$n_new"
  printf 'tiger_db\t%s\n' "$(readlink -f "$REPO/TIGER/db")"
  printf 'environment\t%s\n' "$ENV"
  printf 'prokka\t%s\n' "$("$ENV/bin/prokka" --version 2>&1 | tail -1)"
  printf 'genomes_L10\t%s\n' "$(ls "$ARCH" | grep -c '\.fna$') H. salinarum control genomes ($ARCH)"
  printf 'genome_CC08\t%s\n' "$NRC1"
  printf 'genome_CC26\t%s\n' "$G26"
  printf 'db_CC08\tmakeblastdb -dbtype nucl -parse_seqids of the 3 H. salinarum genomes (refdb_arch)\n'
  printf 'db_CC26\t%s\n' "$JUNE_DB"
  printf 'host\t%s\n' "$(hostname -s)"
  printf 'sge_job\t%s\n' "${JOB_ID:-none}"
  printf 'slots\t%s\n' "${NSLOTS:-none}"
  printf 'started\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$dest/info.tsv"

# ------------------------------------------------------------------ the runs (each writes cmd.txt, rc.txt, a log)
run_l10() {   # run_l10 SIDE TREE
  local d=$work/L10/$1 t=$2; mkdir -p "$d/arch"; cp "$ARCH"/*.fna "$d/arch/"
  ls "$d/arch" | sed 's/\.fna$//' > "$d/genomes.txt"
  echo "cd L10/$1 && bash $t/run_pipeline.sh -i arch -o rel -j $J -c 1 -t A --no-plots" > "$d/cmd.txt"
  ( cd "$d" && export PATH="$P0" && bash "$t/run_pipeline.sh" -i arch -o rel -j "$J" -c 1 -t A --no-plots ) > "$d/driver.log" 2>&1
  echo $? > "$d/rc.txt"; rm -rf "$d/arch"
}
run_cc08() {  # run_cc08 SIDE RUNNER [TIGER_BIN-on-PATH]
  local d=$work/CC-08/$1 r=$2 tb=${3:-}; mkdir -p "$d"; echo "$NRC1" > "$d/genomes.txt"; : > "$d/shim_calls.tsv"
  echo "PATH=shim:${tb:+$tb:}env OUTBASE=per_genome TAX=A CPU=1 TIGER_DB=refdb_arch/arch LEAVE_ONE_OUT=1 bash $r $NRC1.fna" > "$d/cmd.txt"
  ( export PATH="$work/shim:${tb:+$tb:}$P0" SHIM_LOG="$d/shim_calls.tsv" PROKKA_REAL="$ENV/bin/prokka" \
      OUTBASE="$d/per_genome" TAX=A CPU=1 TIGER_DB="$work/refdb_arch/arch" LEAVE_ONE_OUT=1
    bash "$r" "$ARCH/$NRC1.fna" ) > "$d/runner.log" 2>&1
  echo $? > "$d/rc.txt"
}
run_cc26_before() {
  local d=$work/CC-26/before; mkdir -p "$d/in"; echo "$G26" > "$d/genomes.txt"; ln -s "$JUNE_FNA/$G26.fna" "$d/in/$G26.fna"
  ( export PATH="$P0"; python3 "$BT/cluster/make_tiger_batches.py" --assemblies-dir "$d/in" --pattern '*.fna' \
      --jobdir "$d/jobs" --outbase "$d/per_genome" --tiger-bin "$BT/TIGER/bin" --tiger-db "$JUNE_DB" --leave-one-out \
      --batch-size 1 --cores 1 --tax A --env none --logdir "$d/jobs/logs" --email "" ) > "$d/generator.log" 2>&1
  # the generated SGE wrapper submit/tiger_b001.sh (environment activation; --email "" so no mail) is kept, not run
  echo "PATH=TIGER/bin:env OUTBASE=per_genome TIGER_DB=June GENOME_TO_DB= LEAVE_ONE_OUT=1 TAX=A CPU=1 bash jobs/run_tiger_islander.sh $G26.fna" > "$d/cmd.txt"
  ( export PATH="$BT/TIGER/bin:$P0" OUTBASE="$d/per_genome" TIGER_DB="$JUNE_DB" GENOME_TO_DB="" LEAVE_ONE_OUT=1 TAX=A CPU=1
    bash "$d/jobs/run_tiger_islander.sh" "$d/in/$G26.fna" ) > "$d/runner.log" 2>&1
  echo $? > "$d/rc.txt"
}
run_cc26_after() {
  local d=$work/CC-26/after; mkdir -p "$d"; echo "$G26" > "$d/genomes.txt"; echo "$JUNE_FNA/$G26.fna" > "$d/genomes.list"
  ( export PATH="$P0"; python3 "$REPO/cluster/make_tiger_batches.py" --genome-list "$d/genomes.list" --jobdir "$d/jobs" \
      --outbase "$d/per_genome" --tiger-db "$JUNE_DB" --leave-one-out --tax A --batch-size 1 --genomes-per-job 1 --cpu 1 \
      --activate "export PATH=\"$P0\"" --name mi_lc26 ) > "$d/generator.log" 2>&1
  echo "bash jobs/submit/tiger_b001.sh   (written by cluster/make_tiger_batches.py --leave-one-out --tax A --batch-size 1)" > "$d/cmd.txt"
  ( bash "$d/jobs/submit/tiger_b001.sh" ) > "$d/runner.log" 2>&1
  echo $? > "$d/rc.txt"
}

task() {
  case $1 in
    L10b) run_l10 before "$BT";;
    CC08b) run_cc08 before "$BT/bin/run_one_genome.sh" "$BT/TIGER/bin";;
    CC08a) run_cc08 after "$REPO/bin/run_one_genome.sh";;
    CC26b) run_cc26_before;;
    CC26a) run_cc26_after;;
  esac
}
for t in CC08b CC08a CC26b CC26a L10b; do       # phase 1, at most N at a time
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 10; done
  task "$t" &
done
wait
run_l10 after "$REPO"                          # phase 2, -j J
printf 'slots_used\t%s (L10 -j %s)\n' "$N" "$J" >> "$dest/info.tsv"
printf 'finished\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$dest/info.tsv"

# ------------------------------------------------------------------ harvest
harvest() {   # harvest SRC DST: listing of every file, copies of the small text artefacts
  local s=$1 o=$2; mkdir -p "$o"
  ( cd "$s" && find . \( -type f -o -type l \) -printf '%P\t%s\n' | LC_ALL=C sort ) > "$o/files.tsv"
  ( cd "$s" && find . -type f -size -2M \( -name cmd.txt -o -name rc.txt -o -name genomes.txt -o -name shim_calls.tsv \
      -o -name driver.log -o -name runner.log -o -name generator.log -o -name run.log -o -name status.tsv \
      -o -name params.tsv -o -name islesFinal.gff -o -name genome.island.merge.gff -o -name islander.gff \
      -o -name failed.list -o -name 'batch_*.exit_codes.tsv' -o -name 'batch_*.failed' -o -name steps.tsv \
      -o -name island_summary_per_genome.tsv -o -name run_tiger_islander.sh -o -name 'tiger_b*.sh' \) -printf '%P\n' ) |
    while IFS= read -r f; do mkdir -p "$o/$(dirname "$f")"; cp -p "$s/$f" "$o/$f"; done
}
for sig in L10 CC-08 CC-26; do for side in before after; do harvest "$work/$sig/$side" "$dest/$sig/$side"; done; done
cd "$dest" && find . -type f ! -name MANIFEST.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.sha256
rm -rf "$TMPDIR"
echo "latent calling evidence in $dest: $(wc -l < MANIFEST.sha256) files"
