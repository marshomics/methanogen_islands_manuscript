#!/usr/bin/env bash
# =============================================================================
# run_mge_screen.sh  —  run geNomad (primary) + optional CheckV & VirSorter2 on
# the extracted island sequences, for MGE classification by classify_islands.py.
#
# Island FASTA headers ('<accession>__<island_id>') are first renamed to safe ids
# (isl000001 ...) so the tools cannot mangle them; the map is written for mapping back.
#
# geNomad needs its database (~1.5 GB): set GENOMAD_DB or pass --genomad-db; install it
# with `genomad download-database <dir>`. CheckV needs CHECKVDB / --checkv-db. These
# tools are heavy and live in environment-mge.yml, NOT the core env. Missing tools are
# skipped cleanly so the rest of the pipeline still runs.
#
# Usage:
#   bash run_mge_screen.sh -f results/island_sequences.fna -o results/mge -t 8 \
#        [--genomad-db DIR] [--checkv-db DIR] [--skip-checkv] [--skip-vs2] [--min-len 1500]
# =============================================================================
set -uo pipefail

FASTA=""; OUT=""; THREADS=4; GDB="${GENOMAD_DB:-}"; CVDB="${CHECKVDB:-}"
SKIP_CHECKV=0; SKIP_VS2=0; MINLEN=1500; VS2DB="${VIRSORTER_DB:-}"
while [ $# -gt 0 ]; do
  case "$1" in
    -f) FASTA="$2"; shift 2;;
    -o) OUT="$2"; shift 2;;
    -t) THREADS="$2"; shift 2;;
    --genomad-db) GDB="$2"; shift 2;;
    --checkv-db) CVDB="$2"; shift 2;;
    --vs2-db) VS2DB="$2"; shift 2;;
    --skip-checkv) SKIP_CHECKV=1; shift;;
    --skip-vs2) SKIP_VS2=1; shift;;
    --min-len) MINLEN="$2"; shift 2;;
    *) echo "unknown arg: $1"; exit 1;;
  esac
done
[ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "usage: run_mge_screen.sh -f island_sequences.fna -o OUTDIR -t N [--genomad-db DIR]"; exit 1; }
[ -s "$FASTA" ] || { echo "NOTE: $FASTA empty/missing; nothing to screen."; exit 0; }
mkdir -p "$OUT"

# ---- 1. rename headers to safe ids + write map -----------------------------
REN="$OUT/island_seqs.renamed.fna"; MAP="$OUT/island_seq_map.tsv"
python3 - "$FASTA" "$REN" "$MAP" <<'PY'
import sys
src,ren,mp=sys.argv[1:4]
n=0
with open(src) as fi, open(ren,"w") as fo, open(mp,"w") as fm:
    fm.write("new_id\taccession\tisland_id\n")
    for line in fi:
        if line.startswith(">"):
            n+=1; nid="isl%06d"%n
            hid=line[1:].split()[0]; acc,_,isl=hid.partition("__")
            fm.write("%s\t%s\t%s\n"%(nid,acc,isl or hid))
            fo.write(">%s\n"%nid)
        else:
            fo.write(line)
print("  renamed %d island sequences"%n)
PY

# ---- 2. geNomad (primary classifier) ---------------------------------------
if command -v genomad >/dev/null 2>&1; then
  if [ -n "$GDB" ] && [ -d "$GDB" ]; then
    echo "  running geNomad end-to-end"
    genomad end-to-end --cleanup --threads "$THREADS" "$REN" "$OUT/genomad" "$GDB" >"$OUT/genomad.log" 2>&1 \
      || echo "  WARNING: geNomad exited non-zero; see $OUT/genomad.log"
  else
    echo "  SKIP geNomad: database not found (set GENOMAD_DB or --genomad-db; 'genomad download-database')"
  fi
else
  echo "  SKIP geNomad: 'genomad' not on PATH (install via environment-mge.yml)"
fi

# ---- 3. CheckV (optional corroboration) ------------------------------------
if [ "$SKIP_CHECKV" = 0 ] && command -v checkv >/dev/null 2>&1; then
  if [ -n "$CVDB" ] && [ -d "$CVDB" ]; then
    echo "  running CheckV end_to_end"
    checkv end_to_end "$REN" "$OUT/checkv" -t "$THREADS" -d "$CVDB" >"$OUT/checkv.log" 2>&1 \
      || echo "  WARNING: CheckV exited non-zero; see $OUT/checkv.log"
  else
    echo "  SKIP CheckV: database not found (set CHECKVDB or --checkv-db; 'checkv download_database')"
  fi
elif [ "$SKIP_CHECKV" = 0 ]; then
  echo "  SKIP CheckV: 'checkv' not on PATH"
fi

# ---- 4. VirSorter2 (optional corroboration) --------------------------------
if [ "$SKIP_VS2" = 0 ] && command -v virsorter >/dev/null 2>&1; then
  if [ -n "$VS2DB" ] && [ -d "$VS2DB" ]; then
    echo "  running VirSorter2"
    virsorter run --db-dir "$VS2DB" -w "$OUT/vs2" -i "$REN" -j "$THREADS" --min-length "$MINLEN" all >"$OUT/vs2.log" 2>&1 \
      || echo "  WARNING: VirSorter2 exited non-zero; see $OUT/vs2.log"
  else
    # VS2 needs an initialised DB; without one 'virsorter run' aborts (template-config not set).
    # Skip cleanly instead, consistent with the geNomad/CheckV DB gates. geNomad is the primary
    # classifier, so VS2 is optional corroboration only.
    echo "  SKIP VirSorter2: database not set (set VIRSORTER_DB or --vs2-db; one-time 'virsorter setup -d <dir>')"
  fi
elif [ "$SKIP_VS2" = 0 ]; then
  echo "  SKIP VirSorter2: 'virsorter' not on PATH"
fi

echo "  MGE screen outputs in $OUT/  (genomad/ checkv/ vs2/ as available)"
