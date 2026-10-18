#!/usr/bin/env bash
# =============================================================================
# run_crispr.sh  —  detect host CRISPR spacers (minced) and BLAST them against the
# island sequences, then call crispr_match.py to link islands/prophages to host
# immune memory.
#
# minced is light (in environment-mge.yml or environment-annotation.yml); blastn is in
# the core env. Missing minced -> skipped cleanly. Spacers are renamed 'SP::<acc>::<n>'
# so crispr_match.py can recover which genome each spacer came from.
#
# Usage:
#   bash run_crispr.sh -g GENOME_DIR -i results/island_sequences.fna -o results/crispr -t 8 \
#        [--island-families results/families/island_families.tsv] [--metadata meta.tsv]
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

GDIR=""; ISL=""; OUT=""; THREADS=4; FAMS=""; META=""
while [ $# -gt 0 ]; do
  case "$1" in
    -g) GDIR="$2"; shift 2;;
    -i) ISL="$2"; shift 2;;
    -o) OUT="$2"; shift 2;;
    -t) THREADS="$2"; shift 2;;
    --island-families) FAMS="$2"; shift 2;;
    --metadata) META="$2"; shift 2;;
    *) echo "unknown arg: $1"; exit 1;;
  esac
done
[ -n "$GDIR" ] && [ -n "$ISL" ] && [ -n "$OUT" ] || { echo "usage: run_crispr.sh -g GENOME_DIR -i island_sequences.fna -o OUTDIR -t N"; exit 1; }
[ -s "$ISL" ] || { echo "NOTE: $ISL empty/missing; nothing to match."; exit 0; }
mkdir -p "$OUT/minced"

if ! command -v minced >/dev/null 2>&1; then
  echo "  SKIP CRISPR: 'minced' not on PATH (install via environment-mge.yml / environment-annotation.yml)"
  exit 0
fi
command -v blastn >/dev/null 2>&1 || { echo "  SKIP CRISPR: blastn not on PATH"; exit 0; }

acc_of() { basename "$1" | grep -oE 'GC[AF]_[0-9]+\.[0-9]+' | head -1 || true; }

SPALL="$OUT/all_spacers.fa"; : > "$SPALL"
shopt -s nullglob
n_g=0; n_sp=0
for g in "$GDIR"/*.fna "$GDIR"/*.fa "$GDIR"/*.fasta "$GDIR"/*.fna.gz "$GDIR"/*.fa.gz "$GDIR"/*.fasta.gz; do
  [ -e "$g" ] || continue
  acc="$(acc_of "$g")"; [ -n "$acc" ] || acc="$(basename "$g" | sed -E 's/\.(fna|fa|fasta)(\.gz)?$//')"
  inp="$g"
  case "$g" in *.gz) inp="$OUT/minced/${acc}.fa"; zcat "$g" > "$inp";; esac
  minced -spacers "$inp" "$OUT/minced/${acc}.crisprs" "$OUT/minced/${acc}.gff" >/dev/null 2>&1 || true
  spf="$(find "$OUT/minced" -name "${acc}*spacers*.fa" 2>/dev/null | head -1)"
  if [ -s "${spf:-}" ]; then
    # relabel every spacer header to SP::<acc>::<k>
    awk -v acc="$acc" 'BEGIN{k=0} /^>/{k++; print ">SP::" acc "::" k; next} {print}' "$spf" >> "$SPALL"
    n_sp=$((n_sp + $(grep -c '^>' "$spf")))
  fi
  [ "$inp" != "$g" ] && rm -f "$inp"
  n_g=$((n_g + 1))
done
echo "  CRISPR: scanned $n_g genomes, $n_sp spacers -> $SPALL"
if [ ! -s "$SPALL" ]; then
  echo "  no spacers found; nothing to match."
  exit 0
fi

# blast spacers vs islands (short-read settings for ~30 bp queries)
makeblastdb -in "$ISL" -dbtype nucl -out "$OUT/island_db" >/dev/null 2>&1 || { echo "  makeblastdb failed"; exit 0; }
blastn -task blastn-short -query "$SPALL" -db "$OUT/island_db" \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send bitscore" \
  -evalue 1 -dust no -num_threads "$THREADS" -max_target_seqs 100000 > "$OUT/spacer_island_blast.tsv" 2>/dev/null || true
echo "  blast hits: $(wc -l < "$OUT/spacer_island_blast.tsv")"

CM_OPT=()
[ -n "$FAMS" ] && CM_OPT+=(--island-families "$FAMS")
[ -n "$META" ] && CM_OPT+=(--metadata "$META")
python3 "$HERE/crispr_match.py" --blast "$OUT/spacer_island_blast.tsv" --outdir "$OUT" "${CM_OPT[@]}" || true
