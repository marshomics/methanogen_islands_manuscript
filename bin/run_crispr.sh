#!/usr/bin/env bash
# =============================================================================
# run_crispr.sh  —  detect host CRISPR spacers (minced), BLAST them against the island sequences and call
# crispr_match.py to link islands to the spacers of the host population.
#
# Every genome is scanned in its own directory and its spacers are read from the exact file minced writes
# for that output prefix (<dir>/<gid>_spacers.fa), so one genome's spacers can never be taken for another's
# (CS-18). Genome ids follow contract section 2.3 (file name minus .gz and .fna/.fa/.fasta/.fas). Outputs
# of an earlier run are removed first. A minced, makeblastdb, blastn or crispr_match.py failure stops the run
# with exit 1; per-genome minced status is in crispr_genome_status.tsv (CS-18, CS-19). BLAST is ungapped,
# one HSP per spacer-island pair (-max_hsps 1), and reports nident for the full-spacer difference count
# (CS-15, CS-19). minced is also run on the island sequences; its array coordinates let crispr_match.py drop
# matches to CRISPR arrays carried by the islands themselves (CS-17).
#
# Exit codes: 0 ok; 1 a tool or step failed; 2 usage; 3 not applicable (no island sequences).
#
# Usage:
#   bash run_crispr.sh -g GENOME_DIR -i results/island_sequences.fna -o compare/crispr -t 8 \
#        [--families results/families/island_families.tsv] [--metadata meta.tsv] \
#        [--genome-list logs/genomes.list] [--allow-missing-metadata] [--max-differences 2]
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() { echo "usage: run_crispr.sh -g GENOME_DIR -i island_sequences.fna -o OUTDIR [-t N] [--families F] [--metadata M] [--genome-list L] [--allow-missing-metadata] [--max-differences N]" >&2; exit 2; }

GDIR=""; ISL=""; OUT=""; THREADS=4; FAMS=""; META=""; GLIST=""; ALLOW_MISSING=0; MAXDIFF=""
while [ $# -gt 0 ]; do
  case "$1" in
    -g) GDIR="${2:-}"; shift 2;;
    -i) ISL="${2:-}"; shift 2;;
    -o) OUT="${2:-}"; shift 2;;
    -t) THREADS="${2:-}"; shift 2;;
    --families) FAMS="${2:-}"; shift 2;;
    --island-families) echo "WARNING: --island-families is deprecated; use --families" >&2; FAMS="${2:-}"; shift 2;;
    --metadata) META="${2:-}"; shift 2;;
    --genome-list) GLIST="${2:-}"; shift 2;;
    --allow-missing-metadata) ALLOW_MISSING=1; shift;;
    --max-differences) MAXDIFF="${2:-}"; shift 2;;
    -h|--help) usage;;
    *) echo "ERROR: unknown argument: $1" >&2; usage;;
  esac
done
[ -n "$GDIR" ] && [ -n "$ISL" ] && [ -n "$OUT" ] || usage
[ -d "$GDIR" ] || { echo "ERROR: genome directory not found: $GDIR" >&2; exit 1; }
if [ ! -s "$ISL" ]; then
  echo "NOT_APPLICABLE: no island sequences in $ISL; nothing to match" >&2
  exit 3
fi
for tool in minced blastn makeblastdb python3; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: '$tool' not on PATH (minced: environment-mge.yml; BLAST: environment.yml)" >&2; exit 1; }
done
[ -z "$FAMS" ] || [ -s "$FAMS" ] || { echo "ERROR: families table not found or empty: $FAMS" >&2; exit 1; }
[ -z "$META" ] || [ -s "$META" ] || { echo "ERROR: metadata table not found or empty: $META" >&2; exit 1; }

mkdir -p "$OUT"
# outputs of an earlier run must not survive (contract section 6)
rm -rf "$OUT/minced" "$OUT/island_arrays"
rm -f "$OUT/all_spacers.fa" "$OUT/spacer_index.tsv" "$OUT/spacer_island_blast.tsv" "$OUT/crispr_genome_status.tsv" \
      "$OUT"/island_db.* "$OUT"/crispr_*.tsv "$OUT"/cmp_crispr_targeting*.png "$OUT"/cmp_crispr_targeting*.svg
mkdir -p "$OUT/minced" "$OUT/island_arrays"

# genome list: path <TAB> gid (contract 2.3, via mi_common.io.norm_acc) <TAB> accession (the id every result table
# uses: collect_islands.genome_accession, the GCA_/GCF_ accession inside the gid, else the gid). Spacer ids carry the
# accession, as crispr_match.py and the metadata expect; duplicate ids or accessions are an error.
GENOMES="$OUT/minced/genomes.tsv"
python3 - "$HERE" "$GDIR" "$GLIST" > "$GENOMES" <<'PY'
import glob, os, sys
sys.path.insert(0, sys.argv[1])
from mi_common.io import norm_acc
from collect_islands import genome_accession
gdir, glist = sys.argv[2], sys.argv[3]
exts = (".fna", ".fa", ".fasta", ".fas")
if glist:
    paths = [l.strip() for l in open(glist) if l.strip() and not l.startswith("#")]
    paths = [p if os.path.isabs(p) or os.path.exists(p) else os.path.join(gdir, os.path.basename(p)) for p in paths]
else:
    paths = sorted(p for p in glob.glob(os.path.join(gdir, "*"))
                   if os.path.isfile(p) and (p.lower().endswith(exts) or p.lower().endswith(tuple(e + ".gz" for e in exts))))
seen, acc_of = {}, {}
for p in paths:
    if not os.path.isfile(p):
        sys.exit(f"ERROR: genome file not found: {p}")
    g = norm_acc(p)
    if g in seen:
        sys.exit(f"ERROR: two genome files give the id {g!r}: {seen[g]} and {p}")
    a = genome_accession(g)
    if a in acc_of:
        sys.exit(f"ERROR: genome ids {acc_of[a]!r} and {g!r} give the same accession {a!r}")
    seen[g], acc_of[a] = p, g
    print(f"{p}\t{g}\t{a}")
if not seen:
    sys.exit(f"ERROR: no genome FASTA files in {gdir}")
PY

SPALL="$OUT/all_spacers.fa"; : > "$SPALL"
INDEX="$OUT/spacer_index.tsv"; printf 'spacer_id\taccession\tminced_spacer_header\tgenome_id\n' > "$INDEX"
STATUS="$OUT/crispr_genome_status.tsv"
printf 'accession\tgenome_file\tminced_rc\tn_arrays\tn_spacers\tstatus\tgenome_id\n' > "$STATUS"
n_g=0; n_sp=0; n_fail=0
while IFS=$'\t' read -r g gid acc; do
  d="$OUT/minced/$gid"; mkdir -p "$d"
  inp="$g"
  case "$g" in *.gz) inp="$d/genome.fna"; gzip -dc "$g" > "$inp" < /dev/null;; esac
  rc=0
  minced -spacers "$inp" "$d/$gid.crisprs" "$d/$gid.gff" < /dev/null > "$d/minced.log" 2>&1 || rc=$?
  spf="$d/${gid}_spacers.fa"                  # the exact file minced writes for this output prefix
  [ "$inp" != "$g" ] && rm -f "$inp"
  if [ "$rc" -ne 0 ] || [ ! -e "$spf" ] || [ ! -e "$d/$gid.gff" ]; then
    printf '%s\t%s\t%s\tNA\tNA\tfailed\t%s\n' "$acc" "$g" "$rc" "$gid" >> "$STATUS"
    echo "ERROR: minced failed on $g (exit $rc); see $d/minced.log" >&2
    n_fail=$((n_fail + 1)); n_g=$((n_g + 1)); continue
  fi
  na=$(awk -F'\t' '!/^#/ && $3=="repeat_region"{n++} END{print n+0}' "$d/$gid.gff")
  ns=$(awk '/^>/{n++} END{print n+0}' "$spf")
  if [ "$ns" -gt 0 ]; then
    awk -v acc="$acc" 'BEGIN{k=0} /^>/{k++; print ">SP::" acc "::" k; next} {print}' "$spf" >> "$SPALL"
    awk -v acc="$acc" -v gid="$gid" -v OFS='\t' 'BEGIN{k=0} /^>/{k++; h=substr($0,2); print "SP::" acc "::" k, acc, h, gid}' \
      "$spf" >> "$INDEX"
  fi
  printf '%s\t%s\t0\t%s\t%s\tok\t%s\n' "$acc" "$g" "$na" "$ns" "$gid" >> "$STATUS"
  n_sp=$((n_sp + ns)); n_g=$((n_g + 1))
done < "$GENOMES"
echo "  CRISPR: scanned $n_g genomes, $n_sp spacers -> $SPALL (per-genome status: $STATUS)"
if [ "$n_fail" -gt 0 ]; then
  echo "ERROR: minced failed on $n_fail of $n_g genome(s); no spacer matching on a partial spacer set" >&2
  exit 1
fi

# CRISPR arrays carried by the islands themselves (CS-17)
rc=0
minced -spacers "$ISL" "$OUT/island_arrays/islands.crisprs" "$OUT/island_arrays/islands.gff" < /dev/null > "$OUT/island_arrays/minced.log" 2>&1 || rc=$?
if [ "$rc" -ne 0 ] || [ ! -e "$OUT/island_arrays/islands.gff" ]; then
  echo "ERROR: minced failed on the island sequences (exit $rc); see $OUT/island_arrays/minced.log" >&2
  exit 1
fi
echo "  CRISPR arrays inside islands: $(awk -F'\t' '!/^#/ && $3=="repeat_region"{n++} END{print n+0}' "$OUT/island_arrays/islands.gff")"

BLAST_OUT="$OUT/spacer_island_blast.tsv"
if [ "$n_sp" -gt 0 ]; then
  makeblastdb -in "$ISL" -dbtype nucl -out "$OUT/island_db" > "$OUT/island_db.log" 2>&1 || {
    echo "ERROR: makeblastdb failed; see $OUT/island_db.log" >&2; exit 1; }
  # short-query settings; ungapped, one HSP per spacer-island pair; nident for full-spacer differences
  blastn -task blastn-short -query "$SPALL" -db "$OUT/island_db" -ungapped -max_hsps 1 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send bitscore nident" \
    -evalue 1 -dust no -num_threads "$THREADS" -max_target_seqs 100000 > "$BLAST_OUT.tmp" 2> "$OUT/blastn.log" || {
    echo "ERROR: blastn failed; see $OUT/blastn.log" >&2; rm -f "$BLAST_OUT.tmp"; exit 1; }
  mv "$BLAST_OUT.tmp" "$BLAST_OUT"
else
  echo "  no spacers in any genome: writing empty match tables"
  : > "$BLAST_OUT"
fi
echo "  blast HSPs: $(awk 'END{print NR+0}' "$BLAST_OUT")"

CM_OPT=(--island-arrays "$OUT/island_arrays/islands.gff")
[ -n "$FAMS" ] && CM_OPT+=(--families "$FAMS")
[ -n "$META" ] && CM_OPT+=(--metadata "$META")
[ "$ALLOW_MISSING" = 1 ] && CM_OPT+=(--allow-missing-metadata)
[ -n "$MAXDIFF" ] && CM_OPT+=(--max-differences "$MAXDIFF")
python3 "$HERE/crispr_match.py" --blast "$BLAST_OUT" --outdir "$OUT" "${CM_OPT[@]}"
