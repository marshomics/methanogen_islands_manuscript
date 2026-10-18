#!/bin/bash
# Islander + TIGER2 (+ resolve + typing) for ONE genome, with per-genome
# reference-DB selection and optional leave-one-out.
#
# Env:
#   OUTBASE        (required) output base dir
#   TAX            taxonomy flag, default A (archaea)
#   CPU            cpus per genome, default 1
#   GENOME_TO_DB   build_tiger_dbs.py genome_to_db.tsv (per-genome ref DB lookup)
#   TIGER_DB       single reference DB (used only if GENOME_TO_DB is unset/unmatched)
#   LEAVE_ONE_OUT  1 = exclude this genome's own sequences from its reference DB
set -uo pipefail
fna="${1:?usage: run_tiger_islander.sh <genome.fna>}"
: "${OUTBASE:?set OUTBASE}"
TAX="${TAX:-A}"; CPU="${CPU:-1}"; LOO="${LEAVE_ONE_OUT:-0}"

gid="$(basename "$fna")"; gid="${gid%.gz}"; gid="${gid%.fna}"; gid="${gid%.fa}"
acc="$(printf '%s' "$gid" | grep -oE 'GC[AF]_[0-9]+\.[0-9]+' | head -1)"; acc="${acc:-$gid}"
wd="$OUTBASE/$gid"
[ -s "$wd/islesFinal.gff" ] && { echo "[skip] $gid"; exit 0; }   # already finished
rm -rf "$wd"; mkdir -p "$wd"; log="$wd/run.log"                   # fresh start: TIGER skips steps whose output exists, so reuse of stale partials must be prevented

# resolve the reference DB for this genome (genome_to_db.tsv col5 = db_prefix)
db=""
if [ -n "${GENOME_TO_DB:-}" ] && [ -f "${GENOME_TO_DB:-/dev/null}" ]; then
  db="$(awk -F'\t' -v a="$acc" '$1==a{print $5; exit}' "$GENOME_TO_DB")"
fi
[ -z "$db" ] && db="${TIGER_DB:-}"
if [ -z "$db" ]; then echo "[$gid] ERROR: no reference DB resolved for $acc" >>"$log"; exit 1; fi

# Stage the genome as a REAL file named exactly 'genome.fa'. TIGER hardcodes this
# name: tater.pl -> tfind.pl runs tRNAscan/ARAGORN/cmscan on 'genome.fa', and
# resolve/typing expect 'genome.*'. Any other filename leaves the tRNA steps with
# no input ("genome.fa: No such file"). Decompress a .gz source; require non-empty.
fa="$wd/genome.fa"
case "$fna" in
  *.gz) zcat -- "$fna" > "$fa" ;;
  *)    cp -f -- "$fna" "$fa" ;;
esac
if [ ! -s "$fa" ]; then
  echo "[$gid] ERROR: staged genome is empty/missing (source: $fna)" >>"$log"; exit 1
fi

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
  [ "$refdb" = "$db" ] && echo "[$gid] NOTE: using full DB (no query seqs removed / alias not built)" >>"$log"
fi

cd "$wd" || exit 1
isl_rc=0; tig_rc=0; res_rc=0; typ_rc=0
{
  echo "=== $gid  start $(date)  refdb=$refdb ==="
  echo "--- islander ---"; islander.pl -verbose -tax "$TAX" -cpu "$CPU" genome.fa; isl_rc=$?
  echo "--- tiger ---";    tiger.pl   -verbose -tax "$TAX" -cpu "$CPU" -db "$refdb" -fasta genome.fa; tig_rc=$?
  merge="$(ls *island.merge.gff 2>/dev/null | head -1)"
  # Run resolve+typing when EITHER caller produced islands. Islander legitimately
  # returns an empty islander.gff on genomes with no valid tRNA-anchored island, so
  # the old "&& [ -s islander.gff ]" gate silently discarded every TIGER call too
  # (and produced no islesFinal.gff anywhere). Require a real merge OR a real
  # islander file; resolve3 'mixed' tolerates an empty islander.gff (no islander rows).
  if { [ -n "$merge" ] && [ -s "$merge" ]; } || [ -s islander.gff ]; then
    [ -n "$merge" ] || merge="genome.island.merge.gff"   # name for resolve3 even if islander-only
    echo "--- resolve + typing ---"
    resolve3.pl mixed lenient genome "$merge" islander.gff; res_rc=$?
    typing.pl resolve3.gff; typ_rc=$?
  else
    echo "NOTE: no islands from either caller (empty '$merge' and islander.gff); no islesFinal.gff"
  fi
  echo "=== $gid  done $(date)  (rc islander=$isl_rc tiger=$tig_rc resolve=$res_rc typing=$typ_rc) ==="
} >>"$log" 2>&1
# Surface GENUINE tool failures (non-zero exit) so run_pipeline.sh logs them in failed.list.
# A clean run that simply found no islands is NOT a failure and must exit 0.
if [ "$isl_rc" -ne 0 ] || [ "$tig_rc" -ne 0 ] || [ "$res_rc" -ne 0 ] || [ "$typ_rc" -ne 0 ]; then
  echo "[FAIL] $gid: tool error (islander=$isl_rc tiger=$tig_rc resolve=$res_rc typing=$typ_rc); see $log" >&2
  exit 1
fi
exit 0
