#!/usr/bin/env bash
# run_presence_absence.sh
# ---------------------------------------------------------------------------
# Collect and aggregate everything needed to answer: how many (plasmid) islands are
# present in one strain and ABSENT (empty integration site) in another, across the
# 22,000-genome TIGER/Islander run.
#
# Chain:
#   1. collect_islands.py   walk <tiger-out>/<genome>/islesFinal.gff -> island_calls.tsv
#                           (carries example_ref = TIGER's single island-absent genome, and
#                            ref_db = the per-genome leave-one-out DB)
#   2. island_reblast.py    for each island, blastn its flanks vs the ref DB -> the FULL set of
#                           reference genomes lacking the island (island_absent) [sharded, parallel]
#   3. aggregate_island_presence_absence.py
#                           merge + join GTDB taxonomy of host and every island-absent comparator
#                           -> per-island present/absence + same-species occurrence counts + figures
#
# Needs: python3 (pandas, matplotlib), and for step 2 BLAST+ `blastn` plus the per-genome
# genome.fa and reference DBs that TIGER produced. Use --no-reblast to get the fast,
# example_ref-only lower bound without BLAST.
#
# Usage:
#   ./run_presence_absence.sh --tiger-out OUT --meta ar53_metadata_r232.tsv \
#       --classification island_mge_classification.tsv --outdir presence_absence \
#       --threads 32 --shards 64
# ---------------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$HERE"

TIGER_OUT="/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/tiger_islander/out"
META="data/metadata/ar53_metadata_r232.tsv"
CLASS=""
OUTDIR="island_analysis/island_plasmid_comparison/presence_absence"
THREADS=16
SHARDS=0            # 0 -> default to THREADS
DO_REBLAST=1
DO_MAP=1
WITH_SEQS=0
GENOME_MAP=""
GENOME_NAME="genome.fa"
ISLES_NAME="islesFinal.gff"
LOO_NAME="loo_db"

while [ $# -gt 0 ]; do
  case "$1" in
    --tiger-out) TIGER_OUT="$2"; shift 2;;
    --meta) META="$2"; shift 2;;
    --classification) CLASS="$2"; shift 2;;
    --outdir) OUTDIR="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --shards) SHARDS="$2"; shift 2;;
    --no-reblast) DO_REBLAST=0; shift;;
    --no-map) DO_MAP=0; shift;;
    --with-seqs) WITH_SEQS=1; shift;;
    --genome-map) GENOME_MAP="$2"; shift 2;;
    --genome-name) GENOME_NAME="$2"; shift 2;;
    --isles-name) ISLES_NAME="$2"; shift 2;;
    --loo-name) LOO_NAME="$2"; shift 2;;
    --bin) BIN="$2"; shift 2;;
    -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0;;
    *) echo "unknown option: $1" >&2; exit 1;;
  esac
done
[ "$SHARDS" -eq 0 ] && SHARDS="$THREADS"
mkdir -p "$OUTDIR"
CALLS="$OUTDIR/island_calls.tsv"

# ---- 1. collect islesFinal.gff across all genomes -------------------------
echo "==> [1/3] collect_islands.py  (islesFinal.gff -> $CALLS)"
WS=(); [ "$WITH_SEQS" -eq 1 ] && WS=(--with-seqs)
python3 "$BIN/collect_islands.py" --outbase "$TIGER_OUT" --isles-name "$ISLES_NAME" \
  --out-table "$CALLS" \
  --out-summary "$OUTDIR/island_summary_per_genome.tsv" \
  --out-missing "$OUTDIR/genomes_without_islesFinal.txt" \
  --no-genes --no-stats "${WS[@]}"
n_isl=$(($(wc -l < "$CALLS") - 1)); echo "    islands collected: $n_isl"

STATUS_ARG=()
# ---- 2. full empty-site search via island_reblast.py (sharded, parallel) --
if [ "$DO_REBLAST" -eq 1 ]; then
  echo "==> [2/3] island_reblast.py  (flank re-BLAST vs ref DBs; $SHARDS shards x $THREADS-way)"
  SH="$OUTDIR/shards"; rm -rf "$SH"; mkdir -p "$SH"
  # round-robin split of island_calls.tsv (each island is independent), header in every shard
  awk -v FS='\t' -v N="$SHARDS" -v dir="$SH" '
    NR==1{ for(i=0;i<N;i++) print > (dir"/shard."i".tsv"); next }
    { print > (dir"/shard."((NR-2)%N)".tsv") }' "$CALLS"
  # run shards in parallel; each island_reblast call is itself light on threads
  ls "$SH"/shard.*.tsv | xargs -P "$THREADS" -I{} sh -c '
    s=$(basename "{}" .tsv)
    python3 "'"$BIN"'/island_reblast.py" --islands "{}" --outbase "'"$TIGER_OUT"'" \
      --loo-name "'"$LOO_NAME"'" --threads 2 \
      --out-status "'"$SH"'/$s.status.tsv" --out-summary "'"$SH"'/$s.summary.tsv" \
      >> "'"$OUTDIR"'/reblast.log" 2>&1 || echo "shard $s failed (see reblast.log)" >&2
  '
  # concatenate shard outputs (keep one header)
  ST="$OUTDIR/island_reference_status.tsv"; SM="$OUTDIR/island_reblast_summary.tsv"
  awk 'FNR==1 && NR!=1{next} {print}' "$SH"/shard.*.status.tsv > "$ST"
  awk 'FNR==1 && NR!=1{next} {print}' "$SH"/shard.*.summary.tsv > "$SM"
  echo "    reblast status rows: $(($(wc -l < "$ST") - 1))"
  STATUS_ARG=(--reblast-status "$ST")
else
  echo "==> [2/3] SKIPPED island_reblast (--no-reblast): using TIGER's single example_ref per island"
fi

# ---- 2.5 nuccore -> assembly map (lets the same-species columns resolve) --
if [ -z "$GENOME_MAP" ] && [ "$DO_MAP" -eq 1 ]; then
  echo "==> [2.5] build_nuccore_assembly_map.py  (contig accession -> assembly from $GENOME_NAME)"
  python3 "$BIN/build_nuccore_assembly_map.py" --tiger-outbase "$TIGER_OUT" \
    --genome-name "$GENOME_NAME" --meta "$META" --out "$OUTDIR/nuccore_assembly_map.tsv"
  GENOME_MAP="$OUTDIR/nuccore_assembly_map.tsv"
fi

# ---- 3. aggregate + answer ------------------------------------------------
echo "==> [3/3] aggregate_island_presence_absence.py"
CL=(); [ -n "$CLASS" ] && CL=(--classification "$CLASS")
GM=(); [ -n "$GENOME_MAP" ] && GM=(--genome-map "$GENOME_MAP")
python3 "$BIN/aggregate_island_presence_absence.py" \
  --islands "$CALLS" "${STATUS_ARG[@]}" "${CL[@]}" --meta "$META" "${GM[@]}" \
  --outdir "$OUTDIR/answer"

echo ""
echo "==================== done ===================="
echo "answer:    $OUTDIR/answer/presence_absence_summary.tsv"
echo "per island: $OUTDIR/answer/island_presence_absence.tsv"
echo "figures:   $OUTDIR/answer/fig_pa_01_*  fig_pa_02_*"
