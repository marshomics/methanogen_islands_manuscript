#!/usr/bin/env bash
# Copy the evidence subset of a pipeline output directory and checksum it, for tools/check_run.py and
# tools/check_signatures.py.  Run on morty; then download <dest> to tests/integration/runs/<run>/.
#   tools/harvest_run.sh <outdir> <dest>
# Copies: logs/{run_info,steps,versions}.tsv, logs/genomes.list, logs/failed.list (if any),
# per_genome/*/status.tsv, every *.tsv / *.txt / *.md / *.json under results/ and compare/ smaller than
# 20 MB (sequence files, figures and tool scratch excluded), results/mge/conjscan/conjscan.domtblout (the CONJScan
# hits the classifier reads, so that the classification can be re-derived from a harvest), then writes
# MANIFEST.sha256 (sha256sum format, paths relative to <dest>) over everything copied.
set -u
src=$(cd "$1" && pwd -P) || { echo "no such outdir: $1" >&2; exit 2; }
dest=$2
rm -rf "$dest" && mkdir -p "$dest" || exit 2
dest=$(cd "$dest" && pwd -P)
cd "$src" || exit 2
{
  for f in logs/run_info.tsv logs/steps.tsv logs/versions.tsv logs/genomes.list logs/failed.list; do
    [ -f "$f" ] && echo "$f"
  done
  ls per_genome/*/status.tsv 2>/dev/null
  [ -f results/mge/conjscan/conjscan.domtblout ] && echo results/mge/conjscan/conjscan.domtblout
  find results compare -type f \( -name '*.tsv' -o -name '*.txt' -o -name '*.md' -o -name '*.json' \) -size -20M \
       -not -path '*/tmp/*' -not -path '*/iter-0/*' -not -path '*_annotate/*mmseqs2*' 2>/dev/null
} | sort -u > "$dest/.list"
rsync -a --files-from="$dest/.list" "$src/" "$dest/" || exit 1
rm -f "$dest/.list"
cd "$dest" && find . -type f ! -name MANIFEST.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.sha256
echo "harvested $(wc -l < MANIFEST.sha256) files into $dest"
