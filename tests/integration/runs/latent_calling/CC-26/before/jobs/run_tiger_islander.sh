#!/bin/bash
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
