#!/usr/bin/env bash
# DC-27 evidence for gate I3 (tools/check_signatures.py section D). The baseline and the fixed annotate_cargo.sh
# annotate the same island sequences (a control run's results/island_sequences.fna) with DefenseFinder only.
# Run on morty, then download <dest> to tests/integration/runs/latent_cargo/:
#   tests/integration/latent_cargo.sh <control run outdir> <dest>
# Environment (recorded in <dest>/environment.tsv): DefenseFinder + prodigal from DF_ENV; models from the private
# directory DF_MODELS (defense-finder-models + CASFinder 3.1.0; the user's ~/.macsyfinder holds CasFinder 3.1.1 and
# CASFinder 3.1.0 side by side, which DefenseFinder refuses). The baseline script has no models option, so it runs
# with HOME=<dest>/home whose .macsyfinder/models links DF_MODELS; only DF_ENV/bin, /usr/bin and /bin are on PATH, so
# neither script finds AMRFinderPlus or ISEScan. Both use prodigal proteins (the fixed script without --island-genes),
# so the two sides differ only in how DefenseFinder is run and parsed.
# Before side only: tests/integration/shims/defense-finder is first on PATH. The baseline calls DefenseFinder with its
# default -w 0 (a worker per core of the node) and discards the call's output; in the SGE job (5c09ae3 evidence) that
# call wrote no tables, so the baseline parser was never exercised (NOT_MEASURABLE). The shim adds -w NSLOTS to a 'run'
# call without a worker count (a resource setting: -w 0 and -w 4 wrote byte-identical genes, systems and hmmer tables on
# 181 proteins of six control islands) and records each call (before_defense_finder_calls.tsv) and DefenseFinder's
# own output (before_defense_finder.log).
set -u
src=$1; dest=$2
REPO=$(cd "$(dirname "$0")/../.." && pwd -P)
DF_ENV=${DF_ENV:-/tmp/global2/jmarsh/code/conda_envs/macsyfinder}
DF_MODELS=${DF_MODELS:-/ebio/abt3_scratch/jmarsh/software/science/integration/df_models}
BASE=${BASE:-ff6896083f8d3c8c87743e119aa4513664061481}
fa=$src/results/island_sequences.fna
[ -s "$fa" ] || { echo "no island sequences at $fa" >&2; exit 2; }
rm -rf "$dest" && mkdir -p "$dest/bin" "$dest/home/.macsyfinder" "$dest/shim" || exit 2
dest=$(cd "$dest" && pwd -P)
cp "$REPO/tests/integration/shims/defense-finder" "$dest/shim/defense-finder" && chmod +x "$dest/shim/defense-finder" || exit 2
ln -s "$DF_MODELS" "$dest/home/.macsyfinder/models"
git -C "$REPO" show "$BASE:bin/annotate_cargo.sh" > "$dest/bin/annotate_cargo.baseline.sh" || exit 2
grep '^>' "$fa" | sed 's/^>//; s/[[:space:]].*//' > "$dest/island_ids.txt"
P="$DF_ENV/bin:/usr/bin:/bin"
{
  printf 'key\tvalue\n'
  printf 'source_run\t%s\n' "$src"
  printf 'island_fasta_sha256\t%s\n' "$(sha256sum "$fa" | cut -d' ' -f1)"
  printf 'pipeline_commit\t%s\n' "$(git -C "$REPO" rev-parse HEAD)"
  printf 'baseline_commit\t%s\n' "$BASE"
  printf 'defense_finder\t%s\n' "$(PATH=$P defense-finder version 2>&1 | tail -1)"
  printf 'models\t%s\n' "$(ls -l "$DF_MODELS" | awk 'NR>1{print $9"->"$11}' | tr '\n' ' ')"
  printf 'host\t%s\n' "$(hostname -s)"
  printf 'before_shim\t%s\n' "defense-finder shim first on the before side's PATH: adds -w ${NSLOTS:-4} to a run call without a worker count; calls in before_defense_finder_calls.tsv"
} > "$dest/environment.tsv"
( export PATH="$dest/shim:$P" HOME="$dest/home" DF_REAL="$DF_ENV/bin/defense-finder" DF_SHIM_WORKERS="${NSLOTS:-4}" \
         DF_SHIM_LOG="$dest/before_defense_finder_calls.tsv" DF_SHIM_OUT="$dest/before_defense_finder.log"
  bash "$dest/bin/annotate_cargo.baseline.sh" -f "$fa" -o "$dest/before" -t "${NSLOTS:-4}" ) \
  > "$dest/before.log" 2>&1; echo "rc=$?" >> "$dest/before.log"
( export PATH="$P"; bash "$REPO/bin/annotate_cargo.sh" -f "$fa" -o "$dest/after" -t "${NSLOTS:-4}" --tools defensefinder \
    --defensefinder-models "$DF_MODELS" ) > "$dest/after.log" 2>&1; echo "rc=$?" >> "$dest/after.log"
# keep the tables and logs only (proteins and DefenseFinder scratch are large)
find "$dest/before" "$dest/after" -type f ! -name '*.tsv' ! -name '*.log' -delete 2>/dev/null
find "$dest" -type d -empty -delete 2>/dev/null
rm -rf "$dest/home"
cd "$dest" && find . -type f ! -name MANIFEST.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.sha256
echo "latent cargo evidence in $dest: $(wc -l < MANIFEST.sha256) files"
