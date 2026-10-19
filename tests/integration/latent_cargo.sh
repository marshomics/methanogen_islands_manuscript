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
set -u
src=$1; dest=$2
REPO=$(cd "$(dirname "$0")/../.." && pwd -P)
DF_ENV=${DF_ENV:-/tmp/global2/jmarsh/code/conda_envs/macsyfinder}
DF_MODELS=${DF_MODELS:-/ebio/abt3_scratch/jmarsh/software/science/integration/df_models}
BASE=${BASE:-ff6896083f8d3c8c87743e119aa4513664061481}
fa=$src/results/island_sequences.fna
[ -s "$fa" ] || { echo "no island sequences at $fa" >&2; exit 2; }
rm -rf "$dest" && mkdir -p "$dest/bin" "$dest/home/.macsyfinder" || exit 2
dest=$(cd "$dest" && pwd -P)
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
} > "$dest/environment.tsv"
( export PATH="$P" HOME="$dest/home"; bash "$dest/bin/annotate_cargo.baseline.sh" -f "$fa" -o "$dest/before" -t "${NSLOTS:-4}" ) \
  > "$dest/before.log" 2>&1; echo "rc=$?" >> "$dest/before.log"
( export PATH="$P"; bash "$REPO/bin/annotate_cargo.sh" -f "$fa" -o "$dest/after" -t "${NSLOTS:-4}" --tools defensefinder \
    --defensefinder-models "$DF_MODELS" ) > "$dest/after.log" 2>&1; echo "rc=$?" >> "$dest/after.log"
# keep the tables and logs only (proteins and DefenseFinder scratch are large)
find "$dest/before" "$dest/after" -type f ! -name '*.tsv' ! -name '*.log' -delete 2>/dev/null
find "$dest" -type d -empty -delete 2>/dev/null
rm -rf "$dest/home"
cd "$dest" && find . -type f ! -name MANIFEST.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.sha256
echo "latent cargo evidence in $dest: $(wc -l < MANIFEST.sha256) files"
