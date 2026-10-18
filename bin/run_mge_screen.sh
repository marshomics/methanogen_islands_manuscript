#!/usr/bin/env bash
# =============================================================================
# run_mge_screen.sh  —  run geNomad (required) + optional CheckV, VirSorter2 and a CONJscan HMM search on the
# extracted island sequences. The outputs are consumed by classify_and_analyze_islands.py --genomad-dir OUTDIR
# (classify_islands.py, the older standalone classifier, reads the same files).
#
# Island FASTA headers ('<accession>__<island_id>', contract section 1) are renamed to safe ids (isl000001 ...);
# island_seq_map.tsv maps them back. Every run first deletes the previous run's tool outputs, then writes
# mge_screen_manifest.tsv (checksums of the input FASTA, renamed FASTA and map; status, exit code, version and
# reason per tool). The classifier refuses outputs that do not match the manifest, so a skipped or failed tool can
# never leave stale results behind.
#
# Exit codes: 0 every requested tool succeeded; 1 a requested tool failed (geNomad is always requested: a missing
# geNomad binary or database is a failure, not "no hits"); 2 usage error; 3 nothing to screen (empty FASTA).
#
# geNomad scores are geNomad's raw aggregated scores. --genomad-calibrate passes --enable-score-calibration only when
# >= 1,000 sequences are screened (with fewer, geNomad would substitute a preset sample composition); the manifest
# records whether calibration ran.
#
# Usage:
#   bash run_mge_screen.sh -f results/island_sequences.fna -o results/mge -t 8 [--genomad-db DIR]
#        [--checkv-db DIR] [--vs2-db DIR] [--skip-checkv] [--skip-vs2] [--min-len 1500] [--genomad-calibrate]
#        [--conjscan-profiles DIR] [--skip-conjscan] [--legacy-island-ids]
# Databases may also come from GENOMAD_DB, CHECKVDB, VIRSORTER_DB and CONJSCAN_PROFILES.
#
# Keys: FASTA headers are island_uid (<accession>__<island_id>, as collect_islands.py writes them). geNomad, CheckV,
# VirSorter2 and the CONJscan search see positional ids isl000001 ...; island_seq_map.tsv maps each to its
# island_uid and length, and every classifier output is keyed by island_uid. --legacy-island-ids accepts headers
# written before collect_islands.py's safe ids (June 2026): the island_id part is rewritten with its safe_island_id
# rule ('|' and whitespace runs -> '_', '__' -> '_').
# =============================================================================
set -euo pipefail

usage() { echo "usage: run_mge_screen.sh -f island_sequences.fna -o OUTDIR [-t N] [--genomad-db DIR] [--checkv-db DIR]" \
               "[--vs2-db DIR] [--skip-checkv] [--skip-vs2] [--min-len N] [--genomad-calibrate]" \
               "[--conjscan-profiles DIR] [--skip-conjscan] [--legacy-island-ids]" >&2; }

FASTA=""; OUT=""; THREADS=4; GDB="${GENOMAD_DB:-}"; CVDB="${CHECKVDB:-}"; VS2DB="${VIRSORTER_DB:-}"
CJDIR="${CONJSCAN_PROFILES:-}"; SKIP_CHECKV=0; SKIP_VS2=0; SKIP_CJ=0; MINLEN=1500; CALIBRATE=0; LEGACY_IDS=0
while [ $# -gt 0 ]; do
  case "$1" in
    -f) FASTA="${2:-}"; shift 2;;
    -o) OUT="${2:-}"; shift 2;;
    -t) THREADS="${2:-}"; shift 2;;
    --genomad-db) GDB="${2:-}"; shift 2;;
    --checkv-db) CVDB="${2:-}"; shift 2;;
    --vs2-db) VS2DB="${2:-}"; shift 2;;
    --conjscan-profiles) CJDIR="${2:-}"; shift 2;;
    --skip-checkv) SKIP_CHECKV=1; shift;;
    --skip-vs2) SKIP_VS2=1; shift;;
    --skip-conjscan) SKIP_CJ=1; shift;;
    --min-len) MINLEN="${2:-}"; shift 2;;
    --genomad-calibrate) CALIBRATE=1; shift;;
    --legacy-island-ids) LEGACY_IDS=1; shift;;
    -h|--help) usage; exit 0;;
    *) echo "ERROR: unknown argument: $1" >&2; usage; exit 2;;
  esac
done
[ -n "$FASTA" ] && [ -n "$OUT" ] || { usage; exit 2; }
case "$THREADS" in ''|*[!0-9]*) echo "ERROR: -t must be a positive integer" >&2; exit 2;; esac
if [ ! -s "$FASTA" ] || ! grep -q '^>' "$FASTA"; then
  echo "NOT_APPLICABLE: no island sequences to screen in $FASTA" >&2
  exit 3
fi
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
FASTA_ABS=$(cd "$(dirname "$FASTA")" && pwd)/$(basename "$FASTA")
PREFIX=island_seqs.renamed
REN="$OUT/$PREFIX.fna"; MAP="$OUT/island_seq_map.tsv"; MAN="$OUT/mge_screen_manifest.tsv"

# ---- 0. remove the previous run's outputs (MC-23): nothing stale can survive a skipped or failed tool --------
for p in genomad checkv vs2 conjscan genomad.log checkv.log vs2.log conjscan.log "$PREFIX.fna" island_seq_map.tsv \
         mge_screen_manifest.tsv; do
  if [ -e "$OUT/$p" ] || [ -L "$OUT/$p" ]; then rm -rf "${OUT:?}/$p"; echo "  removed previous output $OUT/$p"; fi
done

# per-tool status in plain variables (bash 3.2 compatible: no associative arrays)
record() { printf -v "ST_$1" '%s' "$2"; printf -v "RC_$1" '%s' "$3"; printf -v "RS_$1" '%s' "$4"; }
get() { local v="$1_$2"; printf '%s' "${!v:-}"; }
VER_genomad=""; VER_checkv=""; VER_vs2=""; VER_conjscan=""
FAILED=0

# ---- 1. rename headers to safe ids + map (island_uid checked) ------------------------------------------------
python3 - "$FASTA" "$REN" "$MAP" "$LEGACY_IDS" <<'PY'
import re, sys
src, ren, mp, legacy = sys.argv[1:5]
def safe_island_id(s):   # collect_islands.py rule, for headers written before it (--legacy-island-ids)
    s = re.sub(r"\s+", "_", s.replace("|", "_"))
    while "__" in s:
        s = s.replace("__", "_")
    return s
seen, rows, n, name, ln = set(), [], 0, None, 0
def done():
    if name is not None:
        rows[-1][4] = str(ln)
with open(src) as fi, open(ren, "w") as fo:
    for line in fi:
        if line.startswith(">"):
            done()
            hid = line[1:].split()[0] if line[1:].split() else ""
            acc, sep, isl = hid.partition("__")
            if legacy == "1" and sep:
                isl = safe_island_id(isl)
                hid = acc + "__" + isl
            if not sep or not acc or not isl or "__" in isl or "|" in hid:
                sys.exit("ERROR: FASTA header %r is not an island key <accession>__<island_id> (no '|', one '__')" % hid)
            if hid in seen:
                sys.exit("ERROR: duplicated FASTA header %r" % hid)
            seen.add(hid); n += 1; name = "isl%06d" % n; ln = 0
            rows.append([name, acc, isl, hid, "0"])
            fo.write(">%s\n" % name)
        else:
            ln += len(line.strip()); fo.write(line)
    done()
with open(mp, "w") as fm:
    fm.write("new_id\taccession\tisland_id\tisland_uid\tlength_bp\n")
    for r in rows:
        fm.write("\t".join(r) + "\n")
print("  renamed %d island sequences" % n)
PY
NSEQ=$(grep -c '^>' "$REN")
sha() { python3 -c 'import hashlib,sys; h=hashlib.sha256(); h.update(open(sys.argv[1],"rb").read()); print(h.hexdigest())' "$1"; }

# ---- 2. geNomad (required) -------------------------------------------------------------------------------------
GDIR="$OUT/genomad"; CALIB="not requested (raw aggregated scores)"
if ! command -v genomad >/dev/null 2>&1; then
  record genomad FAILED NA "'genomad' not on PATH (install via environment-mge.yml)"; FAILED=1
elif [ -z "$GDB" ] || [ ! -d "$GDB" ]; then
  record genomad FAILED NA "geNomad database not found (set GENOMAD_DB or --genomad-db; 'genomad download-database')"; FAILED=1
else
  VER_genomad=$(genomad --version 2>&1 | head -1 || true)
  GOPT=()
  if [ "$CALIBRATE" = 1 ]; then
    if [ "$NSEQ" -ge 1000 ]; then GOPT+=(--enable-score-calibration); CALIB="enabled (n=$NSEQ sequences)"
    else CALIB="requested but not run: n=$NSEQ < 1000 sequences (geNomad would substitute a preset composition)"
         echo "  WARNING: --genomad-calibrate ignored: $CALIB" >&2; fi
  fi
  echo "  running geNomad end-to-end ($VER_genomad)"
  set +e
  genomad end-to-end --cleanup --threads "$THREADS" ${GOPT[@]+"${GOPT[@]}"} "$REN" "$GDIR" "$GDB" >"$OUT/genomad.log" 2>&1
  rc=$?
  set -e
  AGG="$GDIR/${PREFIX}_aggregated_classification/${PREFIX}_aggregated_classification.tsv"
  GEN="$GDIR/${PREFIX}_annotate/${PREFIX}_genes.tsv"
  if [ "$rc" -ne 0 ] || [ ! -s "$AGG" ] || [ ! -s "$GEN" ]; then
    record genomad FAILED "$rc" "geNomad exit $rc or missing aggregated/genes table; see $OUT/genomad.log"; FAILED=1
    rm -rf "$GDIR"
  else
    record genomad OK "$rc" ""
  fi
fi

# ---- 3. CheckV (optional corroboration) ----------------------------------------------------------------------
if [ "$SKIP_CHECKV" = 1 ]; then record checkv SKIPPED NA "--skip-checkv"
elif [ -z "$CVDB" ]; then record checkv SKIPPED NA "no CheckV database configured (CHECKVDB / --checkv-db)"
elif ! command -v checkv >/dev/null 2>&1; then record checkv FAILED NA "'checkv' not on PATH"; FAILED=1
elif [ ! -d "$CVDB" ]; then record checkv FAILED NA "CheckV database $CVDB not found"; FAILED=1
else
  VER_checkv=$( (checkv --version 2>/dev/null || true) | head -1 || true)          # CheckV >= 1.1
  [ -n "$VER_checkv" ] || VER_checkv=$( (checkv -h 2>&1 || true) | grep -o -m1 'CheckV v[0-9.]*' || true)
  echo "  running CheckV end_to_end"
  set +e; checkv end_to_end "$REN" "$OUT/checkv" -t "$THREADS" -d "$CVDB" >"$OUT/checkv.log" 2>&1; rc=$?; set -e
  if [ "$rc" -ne 0 ] || [ ! -s "$OUT/checkv/quality_summary.tsv" ]; then
    record checkv FAILED "$rc" "CheckV exit $rc or no quality_summary.tsv; see $OUT/checkv.log"; FAILED=1; rm -rf "$OUT/checkv"
  else record checkv OK "$rc" ""; fi
fi

# ---- 4. VirSorter2 (optional corroboration) --------------------------------------------------------------------
if [ "$SKIP_VS2" = 1 ]; then record vs2 SKIPPED NA "--skip-vs2"
elif [ -z "$VS2DB" ]; then record vs2 SKIPPED NA "no VirSorter2 database configured (VIRSORTER_DB / --vs2-db)"
elif ! command -v virsorter >/dev/null 2>&1; then record vs2 FAILED NA "'virsorter' not on PATH"; FAILED=1
elif [ ! -d "$VS2DB" ]; then record vs2 FAILED NA "VirSorter2 database $VS2DB not found"; FAILED=1
else
  VER_vs2=$( (virsorter --version 2>&1 || true) | head -1)
  echo "  running VirSorter2"
  set +e
  virsorter run --db-dir "$VS2DB" -w "$OUT/vs2" -i "$REN" -j "$THREADS" --min-length "$MINLEN" all >"$OUT/vs2.log" 2>&1
  rc=$?; set -e
  if [ "$rc" -ne 0 ] || [ ! -f "$OUT/vs2/final-viral-score.tsv" ]; then
    record vs2 FAILED "$rc" "VirSorter2 exit $rc or no final-viral-score.tsv; see $OUT/vs2.log"; FAILED=1; rm -rf "$OUT/vs2"
  else record vs2 OK "$rc" ""; fi
fi

# ---- 5. CONJscan HMM search on geNomad's island proteins (optional; MOB / T4CP / MPF profiles) -------------------
PROT="$GDIR/${PREFIX}_annotate/${PREFIX}_proteins.faa"; CJHITS=""; NPROF=0
if [ "$SKIP_CJ" = 1 ]; then record conjscan SKIPPED NA "--skip-conjscan"
elif [ -z "$CJDIR" ]; then record conjscan SKIPPED NA "no CONJscan profile directory (CONJSCAN_PROFILES / --conjscan-profiles)"
elif ! command -v hmmsearch >/dev/null 2>&1; then record conjscan FAILED NA "'hmmsearch' not on PATH"; FAILED=1
elif [ ! -d "$CJDIR" ]; then record conjscan FAILED NA "CONJscan profile directory $CJDIR not found"; FAILED=1
elif [ ! -s "$PROT" ]; then record conjscan FAILED NA "no geNomad protein FASTA (geNomad failed?)"; FAILED=1
else
  VER_conjscan=$( (hmmsearch -h 2>&1 || true) | grep -m1 -o 'HMMER [0-9.a-z]*' || true)
  mkdir -p "$OUT/conjscan"
  find "$CJDIR" -name '*.hmm' -type f | LC_ALL=C sort > "$OUT/conjscan/profiles.list"
  NPROF=$(wc -l < "$OUT/conjscan/profiles.list" | tr -d ' ')
  if [ "$NPROF" -eq 0 ]; then
    record conjscan FAILED NA "no *.hmm profiles under $CJDIR"; FAILED=1; rm -rf "$OUT/conjscan"
  else
    # one search per profile: HMMER picks its parser from the first record of a file, so concatenating profiles
    # written by different HMMER3 versions ('bad file format') fails; per-profile searches do not
    echo "  running hmmsearch with $NPROF CONJscan profiles (gathering thresholds, one search per profile)"
    : > "$OUT/conjscan/conjscan.domtblout"; : > "$OUT/conjscan.log"; rc=0
    while IFS= read -r f; do
      set +e
      hmmsearch --cut_ga --cpu "$THREADS" -o /dev/null --domtblout "$OUT/conjscan/one.domtblout" "$f" "$PROT" \
        >>"$OUT/conjscan.log" 2>&1
      r=$?; set -e
      if [ "$r" -ne 0 ]; then rc=$r; echo "hmmsearch failed (exit $r) on $f" >>"$OUT/conjscan.log"; break; fi
      cat "$OUT/conjscan/one.domtblout" >> "$OUT/conjscan/conjscan.domtblout"
    done < "$OUT/conjscan/profiles.list"
    rm -f "$OUT/conjscan/one.domtblout"
    if [ "$rc" -ne 0 ] || [ ! -f "$OUT/conjscan/conjscan.domtblout" ]; then
      record conjscan FAILED "$rc" "hmmsearch exit $rc; see $OUT/conjscan.log"; FAILED=1; rm -rf "$OUT/conjscan"
    else record conjscan OK "$rc" ""; CJHITS="conjscan/conjscan.domtblout"; fi
  fi
fi

# ---- 6. manifest (atomic) -----------------------------------------------------------------------------------------
COMMIT=$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse HEAD 2>/dev/null || echo unknown)
TMP=$(mktemp "$OUT/.manifest.XXXXXX")
{
  printf 'key\tvalue\n'
  printf 'input_fasta\t%s\ninput_sha256\t%s\nn_sequences\t%s\n' "$FASTA_ABS" "$(sha "$FASTA")" "$NSEQ"
  printf 'renamed_fasta\t%s\nrenamed_sha256\t%s\nmap\t%s\nmap_sha256\t%s\n' "$PREFIX.fna" "$(sha "$REN")" \
         island_seq_map.tsv "$(sha "$MAP")"
  for t in genomad checkv vs2 conjscan; do
    printf '%s_status\t%s\n%s_rc\t%s\n%s_reason\t%s\n%s_version\t%s\n' "$t" "$(get ST "$t")" "$t" "$(get RC "$t")" \
           "$t" "$(get RS "$t")" "$t" "$(get VER "$t")"
  done
  printf 'genomad_db\t%s\ngenomad_calibration\t%s\nlegacy_island_ids\t%s\n' "$GDB" "$CALIB" "$LEGACY_IDS"
  printf 'conjscan_profiles\t%s\nconjscan_n_profiles\t%s\nconjscan_hits\t%s\n' "$CJDIR" "$NPROF" "$CJHITS"
  printf 'finished_at\t%s\npipeline_commit\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$COMMIT"
} > "$TMP"
mv -f "$TMP" "$MAN"

echo "  MGE screen: genomad=$ST_genomad checkv=$ST_checkv vs2=$ST_vs2 conjscan=$ST_conjscan (manifest $MAN)"
for t in genomad checkv vs2 conjscan; do
  if [ "$(get ST "$t")" = FAILED ]; then echo "ERROR: $t failed: $(get RS "$t")" >&2; fi
done
exit "$FAILED"
