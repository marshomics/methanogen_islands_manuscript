#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh -- end-to-end TIGER2 + Islander genomic-island pipeline.
#
#   input directory of genome assemblies
#     -> preflight (every tool, Perl module and script the requested steps need; logs/versions.tsv)
#     -> reference BLAST DB (contigs named <genome>__<contig>; rebuilt when the genome set changes)
#     -> Islander + TIGER2 + resolve3 + typing per genome (leave-one-out)      [-j genomes in parallel]
#     -> collect_islands.py (tables, cargo, replicon stats, island FASTA, genome table)
#     -> optional analyses (re-BLAST, families, MGE classes, defense, comparisons, ...)
#     -> plot_islands.py
#
# Every step is recorded in logs/steps.tsv (OK / FAILED / SKIPPED / NOT_APPLICABLE) and the table is printed
# at the end. The exit status is 1 when any requested step failed (including any genome), 2 for a usage
# error, 0 otherwise. Restartable: genomes whose done marker (per_genome/<genome>/status.tsv) records ok or
# no_islands with unchanged inputs are skipped; everything else is recomputed.
# Run after `conda activate tiger_islander` (see setup.sh).
# =============================================================================
# No 'set -u': bash < 4.4 treats an empty array as unset under -u, and the optional option arrays below are
# often empty. No 'set -e': every step's status is checked and recorded explicitly.
set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Thread pools (CC-26): OpenBLAS (numpy, imported by the Python steps) and the JVM (prokka runs minced) size their
# pools by the node's cores, which does not fit SGE's per-slot h_vmem address-space limit (8G by default): in 1-slot
# jobs on morty numpy stopped with "OpenBLAS error: Memory allocation still failed" and minced's JVM with
# "pthread_create failed (EAGAIN)", a warning prokka then read as GFF. Defaults only; values set by the caller win.
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
       MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-4}" JAVA_TOOL_OPTIONS="${JAVA_TOOL_OPTIONS:--XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g}"
BIN="$HERE/bin"

INPUT=""; OUTDIR=""; JOBS=4; TAX="A"; CPU=1; REF_META=""; GTDB_META=""; TAXONOMY=""
REBLAST=0; REBLAST_THREADS=1; PLOTS=1; PATTERN=""; TIGER_BIN="${TIGER_BIN:-$HERE/TIGER/bin}"
COMPARE=""; CLUSTER=0; TREE=0; ANNOT=0; GROUP_COLS="species,location"; ALLOW_MISSING_META=0
CLASSIFY_MGE=0; GENOMAD_DB="${GENOMAD_DB:-}"; CHECKV_DB="${CHECKVDB:-}"; VIRSORTER_DB="${VIRSORTER_DB:-}"
CONJSCAN_PROFILES="${CONJSCAN_PROFILES:-}"
RDA=0; RDA_ENV_COLS=""; BETADIV=0; PHYLO_TREE=""; CRISPR=0; EXTRA=0; USE_CALLED=0
DEFENSEFINDER=""; GFF_DIR=""; ASSEMBLY_INFO=""; TIGER_MODE="auto"; RESOLVE_LOGIC="lenient"
DF_MODELS="${DEFENSEFINDER_MODELS:-}"; AMR_DB="${AMRFINDER_DB:-}"
REPL_ARCOG=0; HMM_DB="${HMM_DB:-$HERE/hmms/hmm/arCOGs_combined.h3m}"; ARCOG_TABLE="${ARCOG_TABLE:-$HERE/hmms/arcog_replication.tsv}"

usage() {
  cat <<EOF
Usage: run_pipeline.sh -i INPUT_DIR -o OUTDIR [options]

Required:
  -i DIR       directory of genome assemblies (.fna/.fa/.fasta/.fas, optionally .gz)
  -o DIR       output directory (relative paths are made absolute)

Calling:
  -j N         genomes processed in parallel (default 4)
  -c N         CPUs per genome (default 1)
  -t A|B|M|G   domain / genetic code: A archaea (default), B bacteria, M code 4, G code 25; passed on as --domain
  --tiger-mode auto|intact|circleOrigin|cross
               TIGER2 mode (default auto: circleOrigin when every contig of a genome is circular per
               --assembly-info, cross for multi-contig drafts, intact otherwise)
  --assembly-info FILE
               per-contig table: accession, contig, circular (Y/N)[, replicon_type]; drives the TIGER mode,
               TIGER's -circle file and replicon types (chromosome / plasmid / virus / contig)
  --resolve-logic lenient|strict
               resolve3.pl logic (default lenient: 2-kb minimum and any annotated mobility gene can split a
               tandem; strict: 5 kb and only Y-/S-integrases and transposases). typing.pl then rejects islands
               under 5 kb or without a Y-/S-integrase in either case.
  --ref-meta FILE
               GTDB metadata (or a GTDB-Tk summary) -> per-species reference DBs (build_tiger_dbs.py).
               Default: one combined DB of all input genomes.
  -m FILE      deprecated alias of --ref-meta (it no longer feeds --extra-analyses; use --gtdb-meta)
  --pattern P  file-name glob selecting the inputs (default: *.fna *.fa *.fasta *.fas, each optionally .gz)
  --tiger-bin DIR   TIGER/bin to use (default: $HERE/TIGER/bin)
  --use-called-genomes
               do not call: use OUTDIR/per_genome as it is and run only the steps after calling. No genome is
               called, recomputed or compared with the current parameters, and no reference DB is built; every
               input genome needs a done marker with outcome ok or no_islands (others are listed in
               logs/failed.list and fail the calling step). For re-running the downstream steps on genomes called
               elsewhere (a cluster run, or a pipeline version whose calls for these genomes are the same).

Optional analyses:
  --reblast           island presence/absence across references (island_reblast.py)
  --reblast-threads N threads per blastn in the re-BLAST (default 1; -j keeps meaning genomes in parallel)
  --taxonomy FILE     accession -> taxonomy table for the basic load-by-taxon plot
  --no-plots          skip plot_islands.py
  --compare FILE      sample metadata (accession, species, location[, ...]) -> compare_groups.py and
                      adaptive_cargo.py; also the --design of the extra analyses
  --group-cols LIST   grouping factors for the comparative scripts (default species,location)
  --allow-missing-metadata
                      continue (with a warning and a join report) when analysed genomes lack metadata
  --cluster-islands   cluster island sequences into families (skani); with --reblast also per-family occupancy
  --tree              Mash genome distances + dendrogram (genome_distance.py)
  --annotate-cargo    curated cargo annotation (DefenseFinder/AMRFinder/ISEScan; annotate_cargo.sh)
  --defensefinder-models DIR
                      DefenseFinder models (defense-finder update --models-dir DIR; or DEFENSEFINDER_MODELS),
                      needed where ~/.macsyfinder holds two Cas model packages
  --amrfinder-db DIR  AMRFinderPlus database (or AMRFINDER_DB)
  --classify-mge      classify islands as plasmid/virus/ICE/... (geNomad +/- CheckV/VS2; environment-mge.yml)
  --genomad-db DIR    geNomad database (or GENOMAD_DB)
  --checkv-db DIR     CheckV database (or CHECKVDB)
  --virsorter-db DIR  VirSorter2 database (or VIRSORTER_DB)
  --conjscan-profiles DIR
                      CONJScan HMM profiles for run_mge_screen.sh (or CONJSCAN_PROFILES)
  --rda               db-RDA + variance partitioning (needs --cluster-islands and --compare)
  --rda-env-cols LIST environment columns for the db-RDA; without it no environment fraction is fitted
  --betadiv           beta-diversity, endemism, co-occurrence (needs --cluster-islands and --compare)
  --phylo TREE        host phylogeny (Newick): gain/loss and codivergence (needs --cluster-islands)
  --crispr            CRISPR spacer-island matching (minced + blastn)
  --defensefinder F   DefenseFinder systems table  ) both -> islands vs defense systems
  --gff-dir DIR       per-assembly GFF directory   )    (defense_islands.py)
  --replication-arcogs  island ORFs vs the DNA-replication arCOG HMMs (island_replication_arcogs.py); with -t A and
                        --classify-mge also run before classification as evidence for the MGE tiers
  --hmm-db FILE / --arcog-table FILE   inputs of --replication-arcogs
  --extra-analyses    marker sensitivity, genome ecology, MGE co-occurrence (+ phylogenetic signal with --phylo);
                      needs --classify-mge; the --compare table is their --design
  --gtdb-meta FILE    GTDB metadata (--meta) for the marker-sensitivity and genome-ecology analyses; without it
                      the marker-sensitivity survey is skipped
  -h, --help          this help

Outputs: OUTDIR/results (tables), OUTDIR/plots, OUTDIR/compare, OUTDIR/per_genome/<genome>/ (status.tsv done
marker), OUTDIR/logs (steps.tsv, versions.tsv, genomes.list, genome_check.tsv, failed.list, steps/*.log).
EOF
}

usage_error() { echo "run_pipeline.sh: $*" >&2; echo "(run_pipeline.sh -h for help)" >&2; exit 2; }
need_arg() { [ $# -ge 2 ] && [ -n "$2" ] || usage_error "option $1 needs a value"; }

# ----------------------------------------------------------------- parse args
while [ $# -gt 0 ]; do
  case "$1" in
    -i) need_arg "$@"; INPUT="$2"; shift 2;;
    -o) need_arg "$@"; OUTDIR="$2"; shift 2;;
    -j) need_arg "$@"; JOBS="$2"; shift 2;;
    -c) need_arg "$@"; CPU="$2"; shift 2;;
    -t) need_arg "$@"; TAX="$2"; shift 2;;
    -m) need_arg "$@"; REF_META="$2"; shift 2
        echo "WARNING: -m is deprecated; use --ref-meta (per-species reference DBs). -m no longer feeds --extra-analyses; use --gtdb-meta for that." >&2;;
    --ref-meta) need_arg "$@"; REF_META="$2"; shift 2;;
    --gtdb-meta) need_arg "$@"; GTDB_META="$2"; shift 2;;
    --assembly-info) need_arg "$@"; ASSEMBLY_INFO="$2"; shift 2;;
    --tiger-mode) need_arg "$@"; TIGER_MODE="$2"; shift 2;;
    --resolve-logic) need_arg "$@"; RESOLVE_LOGIC="$2"; shift 2;;
    --reblast) REBLAST=1; shift;;
    --reblast-threads) need_arg "$@"; REBLAST_THREADS="$2"; shift 2;;
    --taxonomy) need_arg "$@"; TAXONOMY="$2"; shift 2;;
    --no-plots) PLOTS=0; shift;;
    --compare) need_arg "$@"; COMPARE="$2"; shift 2;;
    --group-cols) need_arg "$@"; GROUP_COLS="$2"; shift 2;;
    --allow-missing-metadata) ALLOW_MISSING_META=1; shift;;
    --cluster-islands) CLUSTER=1; shift;;
    --tree) TREE=1; shift;;
    --annotate-cargo) ANNOT=1; shift;;
    --classify-mge) CLASSIFY_MGE=1; shift;;
    --genomad-db) need_arg "$@"; GENOMAD_DB="$2"; shift 2;;
    --checkv-db) need_arg "$@"; CHECKV_DB="$2"; shift 2;;
    --virsorter-db) need_arg "$@"; VIRSORTER_DB="$2"; shift 2;;
    --conjscan-profiles) need_arg "$@"; CONJSCAN_PROFILES="$2"; shift 2;;
    --rda) RDA=1; shift;;
    --rda-env-cols) need_arg "$@"; RDA_ENV_COLS="$2"; shift 2;;
    --betadiv) BETADIV=1; shift;;
    --phylo) need_arg "$@"; PHYLO_TREE="$2"; shift 2;;
    --crispr) CRISPR=1; shift;;
    --defensefinder) need_arg "$@"; DEFENSEFINDER="$2"; shift 2;;
    --defensefinder-models) need_arg "$@"; DF_MODELS="$2"; shift 2;;
    --amrfinder-db) need_arg "$@"; AMR_DB="$2"; shift 2;;
    --gff-dir) need_arg "$@"; GFF_DIR="$2"; shift 2;;
    --replication-arcogs) REPL_ARCOG=1; shift;;
    --hmm-db) need_arg "$@"; HMM_DB="$2"; shift 2;;
    --arcog-table) need_arg "$@"; ARCOG_TABLE="$2"; shift 2;;
    --extra-analyses) EXTRA=1; shift;;
    --pattern) need_arg "$@"; PATTERN="$2"; shift 2;;
    --tiger-bin) need_arg "$@"; TIGER_BIN="$2"; shift 2;;
    --use-called-genomes) USE_CALLED=1; shift;;
    -h|--help) usage; exit 0;;
    *) usage_error "unknown option: $1";;
  esac
done

# ----------------------------------------------------------------- validate the request (usage errors: exit 2)
[ -n "$INPUT" ] && [ -n "$OUTDIR" ] || usage_error "-i INPUT_DIR and -o OUTDIR are required"
[ -d "$INPUT" ] || usage_error "input directory not found: $INPUT"
is_posint() { [[ "$1" =~ ^[1-9][0-9]*$ ]]; }
is_posint "$JOBS" || usage_error "-j must be a positive integer (got '$JOBS')"
is_posint "$CPU" || usage_error "-c must be a positive integer (got '$CPU')"
is_posint "$REBLAST_THREADS" || usage_error "--reblast-threads must be a positive integer (got '$REBLAST_THREADS')"
case "$TAX" in A|B|M|G) ;; *) usage_error "-t must be A, B, M or G (got '$TAX')";; esac
case "$TIGER_MODE" in auto|intact|circleOrigin|cross) ;; *) usage_error "--tiger-mode must be auto, intact, circleOrigin or cross";; esac
case "$RESOLVE_LOGIC" in lenient|strict) ;; *) usage_error "--resolve-logic must be lenient or strict";; esac
[[ "$GROUP_COLS" =~ ^[A-Za-z0-9_.-]+(,[A-Za-z0-9_.-]+)*$ ]] || usage_error "--group-cols must be a comma-separated list of column names"
[ -z "$RDA_ENV_COLS" ] || [[ "$RDA_ENV_COLS" =~ ^[A-Za-z0-9_.-]+(,[A-Za-z0-9_.-]+)*$ ]] || usage_error "--rda-env-cols must be a comma-separated list of column names"
for pair in "--ref-meta:$REF_META" "--gtdb-meta:$GTDB_META" "--assembly-info:$ASSEMBLY_INFO" "--taxonomy:$TAXONOMY" \
            "--compare:$COMPARE" "--defensefinder:$DEFENSEFINDER" "--phylo:$PHYLO_TREE"; do
  opt="${pair%%:*}"; f="${pair#*:}"
  [ -z "$f" ] || [ -s "$f" ] || usage_error "$opt file not found or empty: $f"
done
[ -z "$GFF_DIR" ] || [ -d "$GFF_DIR" ] || usage_error "--gff-dir directory not found: $GFF_DIR"
if [ "$ANNOT" = 1 ]; then
  [ -z "$DF_MODELS" ] || [ -d "$DF_MODELS" ] || usage_error "--defensefinder-models (or DEFENSEFINDER_MODELS) not found: $DF_MODELS"
  [ -z "$AMR_DB" ] || [ -e "$AMR_DB" ] || usage_error "--amrfinder-db (or AMRFINDER_DB) not found: $AMR_DB"
fi
[ "$CLASSIFY_MGE" = 0 ] || [ -z "$CONJSCAN_PROFILES" ] || [ -e "$CONJSCAN_PROFILES" ] \
  || usage_error "--conjscan-profiles (or CONJSCAN_PROFILES) not found: $CONJSCAN_PROFILES"
{ [ -n "$DEFENSEFINDER" ] && [ -z "$GFF_DIR" ]; } || { [ -z "$DEFENSEFINDER" ] && [ -n "$GFF_DIR" ]; } \
  && usage_error "--defensefinder and --gff-dir must be given together"
[ "$RDA" = 0 ] || { [ "$CLUSTER" = 1 ] && [ -n "$COMPARE" ]; } || usage_error "--rda needs --cluster-islands and --compare"
[ "$BETADIV" = 0 ] || { [ "$CLUSTER" = 1 ] && [ -n "$COMPARE" ]; } || usage_error "--betadiv needs --cluster-islands and --compare"
[ -z "$PHYLO_TREE" ] || [ "$CLUSTER" = 1 ] || [ "$EXTRA" = 1 ] || usage_error "--phylo needs --cluster-islands (or --extra-analyses for the phylogenetic signal)"
[ -z "$RDA_ENV_COLS" ] || [ "$RDA" = 1 ] || usage_error "--rda-env-cols needs --rda"
[ "$EXTRA" = 0 ] || [ "$CLASSIFY_MGE" = 1 ] || usage_error "--extra-analyses needs --classify-mge in the same run"
[ "$REPL_ARCOG" = 0 ] || { [ -s "$HMM_DB" ] && [ -s "$ARCOG_TABLE" ]; } || usage_error "--replication-arcogs needs --hmm-db ($HMM_DB) and --arcog-table ($ARCOG_TABLE)"
[ -d "$TIGER_BIN" ] || usage_error "TIGER/bin not found: $TIGER_BIN (run setup.sh, or pass --tiger-bin)"

# ----------------------------------------------------------------- absolute paths (L10)
abspath() {  # absolute path of an existing file or directory (directories: physical-free 'cd && pwd')
  if [ -d "$1" ]; then (cd "$1" && pwd); else printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"; fi
}
mkdir -p "$OUTDIR" || { echo "ERROR: cannot create $OUTDIR" >&2; exit 1; }
OUTDIR="$(abspath "$OUTDIR")"; INPUT="$(abspath "$INPUT")"; TIGER_BIN="$(abspath "$TIGER_BIN")"
for v in REF_META GTDB_META ASSEMBLY_INFO TAXONOMY COMPARE DEFENSEFINDER GFF_DIR PHYLO_TREE HMM_DB ARCOG_TABLE \
         GENOMAD_DB CHECKV_DB VIRSORTER_DB CONJSCAN_PROFILES DF_MODELS AMR_DB; do
  eval "val=\${$v}"
  if [ -n "$val" ] && [ -e "$val" ]; then printf -v "$v" '%s' "$(abspath "$val")"; fi
done
SAFE_PATH_RE='^[A-Za-z0-9_./+@%,:=~-]+$'   # TIGER builds unquoted shell commands from these paths
for p in "$OUTDIR" "$TIGER_BIN"; do
  [[ "$p" =~ $SAFE_PATH_RE ]] || usage_error "path must not contain whitespace or shell metacharacters: $p"
done

LOGS="$OUTDIR/logs"; RESULTS="$OUTDIR/results"; OUTBASE="$OUTDIR/per_genome"
mkdir -p "$LOGS/steps" "$LOGS/help" "$OUTDIR/refdb" "$OUTBASE" "$RESULTS" "$OUTDIR/plots" || { echo "ERROR: cannot create the output layout in $OUTDIR" >&2; exit 1; }
GENOME_LIST="$LOGS/genomes.list"; GENOME_TABLE="$RESULTS/island_summary_per_genome.tsv"
STEPS_TSV="$LOGS/steps.tsv"; VERSIONS_TSV="$LOGS/versions.tsv"; FAILED_LIST="$LOGS/failed.list"
FAMDIR="$RESULTS/families"
# This run's records start empty (CC-00: failed.list is not cumulative).
printf 'step\tstatus\trc\treason\tseconds\n' > "$STEPS_TSV"
printf 'gid\tinput\toutcome\tlog\n' > "$FAILED_LIST"
rm -f "$LOGS"/steps/*.log "$LOGS"/help/*.txt "$LOGS"/help/*.rc
ANY_FAILED=0

# ----------------------------------------------------------------- step bookkeeping (contract section 6)
clean_field() { printf '%s' "$1" | tr '\t\r\n' '   ' | cut -c1-300; }
record_step() {  # record_step NAME STATUS RC REASON SECONDS
  printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$(clean_field "$4")" "$5" >> "$STEPS_TSV"
  [ "$2" = FAILED ] && ANY_FAILED=1
  case "$2" in FAILED|SKIPPED|NOT_APPLICABLE) echo "    [$1] $2: $4" >&2;; esac
  return 0
}
step_status() { awk -F'\t' -v s="$1" '$1==s{st=$2} END{print st}' "$STEPS_TSV"; }
step_ok() { [ "$(step_status "$1")" = OK ]; }
skip_step() { record_step "$1" SKIPPED NA "$2" 0; }
na_step() { record_step "$1" NOT_APPLICABLE NA "$2" 0; }
run_step() {  # run_step NAME CMD... : output to the terminal and logs/steps/NAME.log; exit 3 -> NOT_APPLICABLE
  local name="$1"; shift
  local slog="$LOGS/steps/$name.log" t0=$SECONDS rc reason
  echo "==> [$name] $(basename "$1") ${2:+$(basename "$2")}"
  "$@" 2>&1 | tee "$slog"
  rc=${PIPESTATUS[0]}
  if [ "$rc" -eq 0 ]; then
    record_step "$name" OK 0 "${STEP_NOTE:-}" $((SECONDS - t0))
  elif [ "$rc" -eq 3 ]; then
    reason="$(grep -m1 'NOT_APPLICABLE:' "$slog" | sed 's/.*NOT_APPLICABLE:[[:space:]]*//')"
    record_step "$name" NOT_APPLICABLE 3 "${reason:-exit 3 without a reason}" $((SECONDS - t0))
  else
    reason="$(grep -v '^[[:space:]]*$' "$slog" | tail -n 1)"
    record_step "$name" FAILED "$rc" "exit $rc; see logs/steps/$name.log: $reason" $((SECONDS - t0))
  fi
  STEP_NOTE=""
  return 0
}

# Contract section 7 options a script may not implement yet (scripts are updated per leaf). By default every
# option is passed and a script that rejects one fails its step. MI_ALLOW_SCRIPT_SKEW=1 (pre-merge testing
# only) drops the options a script's --help does not list, with a warning recorded in the step's reason.
CONTRACT_OPTS=" --genome-table:1 --domain:1 --families:1 --group-cols:1 --allow-missing-metadata:0 --genome-list:1 --assembly-info:1 --design:1 --env-cols:1 --jobs:1 --metadata:1 --species-col:1 --island-calls:1 --island-classification:1 --curated-cargo:1 --defense-islands-dir:1 "
script_help() {  # script_help SCRIPT -> cached --help text in logs/help/; returns the --help exit status
  local help="$LOGS/help/$(basename "$1").txt"
  if [ ! -f "$help" ]; then python3 "$1" --help > "$help" 2>&1; echo $? > "$help.rc"; fi
  return "$(cat "$help.rc")"
}
script_accepts() {  # script_accepts SCRIPT OPTION
  script_help "$1" && grep -Eq -- "(^|[^A-Za-z0-9_-])$2([^A-Za-z0-9_-]|\$)" "$LOGS/help/$(basename "$1").txt"
}
py_step() {  # py_step NAME SCRIPT ARGS...
  local name="$1" script="$2"; shift 2
  local args=() dropped="" a arity
  while [ $# -gt 0 ]; do
    a="$1"; shift
    case "$CONTRACT_OPTS" in
      *" $a:"*)
        arity="${CONTRACT_OPTS#* $a:}"; arity="${arity%% *}"
        if [ "${MI_ALLOW_SCRIPT_SKEW:-0}" = 1 ] && ! script_accepts "$script" "$a"; then
          dropped="$dropped $a"; [ "$arity" = 1 ] && shift; continue
        fi;;
    esac
    args+=("$a")
  done
  if [ -n "$dropped" ]; then
    echo "WARNING: $(basename "$script") does not accept$dropped; running without (MI_ALLOW_SCRIPT_SKEW=1)" >&2
    STEP_NOTE="ran without$dropped (script predates contract rev 1; MI_ALLOW_SCRIPT_SKEW=1)"
  fi
  run_step "$name" python3 "$script" "${args[@]}"
}

print_summary() {
  echo ""
  echo "==================== step summary (logs/steps.tsv) ===================="
  awk -F'\t' 'NR==1{next} {printf "  %-22s %-15s rc=%-4s %6ss  %s\n", $1, $2, $3, $5, $4}' "$STEPS_TSV"
  echo "======================================================================="
}
die_preflight() { record_step preflight FAILED 1 "$1" $((SECONDS - T_PRE)); print_summary; echo "ERROR: $1" >&2; exit 1; }

# ----------------------------------------------------------------- preflight (L12, CC-03)
T_PRE=$SECONDS
echo "==> preflight: tools, Perl modules, TIGER tree and script interfaces"
printf 'component\tversion\tpath\tneeded_by\n' > "$VERSIONS_TSV"
MISSING=""
ver() {  # ver NAME NEEDED_BY VERSION-COMMAND... : record the tool's version (first non-empty output line)
  local name="$1" needed="$2"; shift 2
  local path v
  path="$(command -v "$name" 2>/dev/null || true)"
  [ -n "$path" ] || case "$name" in /*) [ -x "$name" ] && path="$name";; esac
  if [ -z "$path" ]; then MISSING="$MISSING $name($needed)"; printf '%s\tMISSING\t-\t%s\n' "$name" "$needed" >> "$VERSIONS_TSV"; return 1; fi
  v="$("$@" </dev/null 2>&1 | grep -v '^[[:space:]]*$' | head -n 1 | tr '\t' ' ')"
  printf '%s\t%s\t%s\t%s\n' "$(basename "$name")" "${v:-unknown}" "$path" "$needed" >> "$VERSIONS_TSV"
}
have() { command -v "$1" >/dev/null 2>&1; }
ver perl calling perl -e 'printf "perl %vd\n", $^V'
ver python3 all python3 --version
ver prokka calling prokka --version
ver tRNAscan-SE calling sh -c 'tRNAscan-SE -h 2>&1 | grep -m1 -i "tRNAscan-SE [0-9]"'
ver cmscan calling sh -c 'cmscan -h | grep -m1 INFERNAL'
ver cmsearch calling sh -c 'cmsearch -h | grep -m1 INFERNAL'
ver barrnap "calling(prokka rRNA)" barrnap --version
ver hmmsearch "replication-arcogs,typing" sh -c 'hmmsearch -h | grep -m1 HMMER'
ver pfscan "calling(Xer filter)" sh -c 'pfscan -h 2>&1 | grep -m1 -i "pfscan\|pftools"; true'
if have prokka; then   # every tool prokka itself declares compulsory (prokka --depends)
  for d in $(prokka --depends </dev/null 2>&1 | awk '/compulsory/ {print $1}'); do
    case "$d" in egrep|find|grep|sed) have "$d" || MISSING="$MISSING $d(prokka)"; continue;; esac
    ver "$d" "calling(prokka)" sh -c "$d --version 2>&1 || $d -v 2>&1 || $d -h 2>&1; true" || true
  done
fi
ver bedtools calling bedtools --version
ver intersectBed calling sh -c 'intersectBed -h 2>&1 | grep -m1 -i version; true'
ver blastn "calling,reblast" blastn -version
ver makeblastdb refdb makeblastdb -version
ver blastdbcmd calling blastdbcmd -version
ver blastdb_aliastool "calling(leave-one-out)" blastdb_aliastool -version
for b in hmmsearch aragorn1.1 aragorn1.2.40; do   # TIGER calls its bundled binaries by absolute path
  if [ -x "$TIGER_BIN/$b" ]; then
    case "$b" in hmmsearch) v="$("$TIGER_BIN/$b" -h 2>&1 | grep -m1 HMMER)";; *) v="$("$TIGER_BIN/$b" -h 2>&1 | grep -m1 -i 'aragorn')";; esac
    [ -n "$v" ] || MISSING="$MISSING TIGER/bin/$b(does not run)"
    printf 'TIGER/bin/%s\t%s\t%s\tcalling\n' "$b" "${v:-does not run}" "$TIGER_BIN/$b" >> "$VERSIONS_TSV"
  else
    MISSING="$MISSING TIGER/bin/$b"; printf 'TIGER/bin/%s\tMISSING\t-\tcalling\n' "$b" >> "$VERSIONS_TSV"
  fi
done
# Perl modules: TIGER's own (IPC::Run3 in rfind.pl/rfam.pl, List::MoreUtils in phage.pl) and the BioPerl
# modules prokka loads (read from the prokka script itself, so the check follows the installed prokka).
PERL_MODS="IPC::Run3 List::MoreUtils List::Util Getopt::Long File::Spec POSIX Cwd"
if have prokka; then
  PERL_MODS="$PERL_MODS $(sed -n 's/^use \(Bio::[A-Za-z0-9:]*\).*/\1/p' "$(command -v prokka)" | sort -u | tr '\n' ' ')"
fi
for m in $PERL_MODS; do
  if have perl && perl -M"$m" -e 1 2>/dev/null; then
    v="$(perl -M"$m" -e 'my $m = shift; no strict "refs"; my $v = ${"${m}::VERSION"}; print defined $v ? $v : "present"' "$m" 2>/dev/null)"
    printf 'perl:%s\t%s\tperl -M%s\tcalling\n' "$m" "$v" "$m" >> "$VERSIONS_TSV"
  else
    MISSING="$MISSING perl-module:$m"; printf 'perl:%s\tMISSING\t-\tcalling\n' "$m" >> "$VERSIONS_TSV"
  fi
done
python3 -c 'import pandas, numpy, matplotlib' 2>/dev/null || MISSING="$MISSING python:pandas/numpy/matplotlib"
python3 - "$BIN" >> "$VERSIONS_TSV" 2>/dev/null <<'PY' || true
import importlib, sys
for m in ("pandas", "numpy", "scipy", "statsmodels", "matplotlib", "sklearn", "networkx", "dendropy", "Bio", "pyhmmer"):
    try:
        mod = importlib.import_module(m)
        print("python:%s\t%s\t%s\tanalyses" % (m, getattr(mod, "__version__", "present"), getattr(mod, "__file__", "-")))
    except Exception:
        print("python:%s\tnot installed\t-\toptional" % m)
PY
# tools of the requested optional steps
[ "$CLUSTER" = 1 ] && { ver skani --cluster-islands skani --version || true; }
[ "$TREE" = 1 ] && { ver mash --tree mash --version || true; }
[ "$CRISPR" = 1 ] && { ver minced --crispr minced --version || true; ver java "--crispr(minced)" java -version || true; }
if [ "$CLASSIFY_MGE" = 1 ]; then
  ver genomad --classify-mge genomad --version || true
  [ -n "$CHECKV_DB" ] && { ver checkv --checkv-db checkv -h || true; }
  [ -n "$VIRSORTER_DB" ] && { ver virsorter --virsorter-db virsorter --version || true; }
  [ -n "$GENOMAD_DB" ] && [ ! -d "$GENOMAD_DB" ] && MISSING="$MISSING genomad-db:$GENOMAD_DB"
fi
if [ "$ANNOT" = 1 ]; then
  ver prodigal --annotate-cargo prodigal -v || true
  if ! have defense-finder && ! have amrfinder && ! have isescan.py && ! have isescan; then
    MISSING="$MISSING annotator(--annotate-cargo needs defense-finder, amrfinder or isescan)"
  fi
fi
[ "$REPL_ARCOG" = 1 ] && { python3 -c 'import pyhmmer' 2>/dev/null || MISSING="$MISSING python:pyhmmer(--replication-arcogs)"; }
if [ "$CLASSIFY_MGE" = 1 ] && [ "$TAX" = A ]; then   # archaeal replication screen for the MGE tiers (archaea only)
  python3 -c 'import pyhmmer' 2>/dev/null || MISSING="$MISSING python:pyhmmer(-t A --classify-mge: archaeal_replication.py)"
  for f in refs.faa families.tsv screen_config.tsv; do
    [ -s "$HERE/refs/archaeal_replication/$f" ] || MISSING="$MISSING refs/archaeal_replication/$f"
  done
fi
# TIGER tree: pinned upstream commit + patch series (CC-03); a custom --tiger-bin is recorded, not verified
TIGER_DIR="$(dirname "$TIGER_BIN")"
TSTATE="$(bash "$HERE/setup.sh" --tiger-state "$TIGER_DIR" 2>&1 | tail -n 1)"
printf 'TIGER\t%s\t%s\tcalling\n' "$TSTATE" "$TIGER_DIR" >> "$VERSIONS_TSV"
printf 'TIGER_upstream\t%s\t%s\tcalling\n' "$(awk -F'\t' '$1=="commit"{print $2}' "$HERE/patches/tiger/UPSTREAM.tsv" 2>/dev/null)" \
  "$HERE/patches/tiger/UPSTREAM.tsv" >> "$VERSIONS_TSV"
for s in resolve3.pl typing.pl tiger.pl islander.pl; do
  [ -f "$TIGER_BIN/$s" ] && printf 'TIGER/bin/%s\tsha256:%s\t%s\tcalling\n' "$s" \
    "$(python3 -c 'import hashlib,sys; print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$TIGER_BIN/$s")" "$TIGER_BIN/$s" >> "$VERSIONS_TSV"
done
DSTATE="$(bash "$HERE/setup.sh" --db-state "$TIGER_DIR" 2>&1 | tail -n 1)"   # every upstream db/ file + Pfam-A.hmm
printf 'TIGER_db\t%s\t%s\tcalling\n' "$DSTATE" "$TIGER_DIR/db" >> "$VERSIONS_TSV"
if [ "$TIGER_DIR" = "$HERE/TIGER" ]; then
  case "$TSTATE" in "patched"*) ;; *) MISSING="$MISSING TIGER-tree($TSTATE; run 'bash setup.sh')";; esac
  [ "$DSTATE" = ok ] || MISSING="$MISSING TIGER-db($DSTATE; run 'bash setup.sh')"
elif [ "$DSTATE" != ok ]; then
  echo "WARNING: --tiger-bin $TIGER_BIN: its db/ does not match the pinned upstream commit: $DSTATE" >&2
fi
MI_PIPELINE_COMMIT="$(git -C "$HERE" rev-parse HEAD 2>/dev/null || echo unknown)"
dirty="$(git -C "$HERE" status --porcelain --untracked-files=no 2>/dev/null | head -n 1)"
printf 'pipeline\t%s%s\t%s\tall\n' "$MI_PIPELINE_COMMIT" "${dirty:+ (uncommitted changes)}" "$HERE" >> "$VERSIONS_TSV"
export MI_PIPELINE_COMMIT
if [ -n "$MISSING" ]; then
  die_preflight "missing or unusable:$MISSING (see logs/versions.tsv; activate the environment from setup.sh)"
fi

# script interfaces (contract section 7): scripts of the requested steps must accept the options they get
want=""
add_want() { want="$want $1:$2"; }
add_want collect_islands.py --genome-list; [ -n "$ASSEMBLY_INFO" ] && add_want collect_islands.py --assembly-info
if [ "$PLOTS" = 1 ]; then
  add_want plot_islands.py --genome-table; add_want plot_islands.py --domain
  [ "$ALLOW_MISSING_META" = 1 ] && add_want plot_islands.py --allow-missing-metadata
  [ "$CLUSTER" = 1 ] && add_want plot_islands.py --families
fi
if [ "$REBLAST" = 1 ]; then
  for o in --threads --jobs --genome-table; do add_want island_reblast.py "$o"; done
  [ -n "$ASSEMBLY_INFO" ] && add_want island_reblast.py --assembly-info
  if [ -n "$COMPARE" ]; then add_want island_reblast.py --metadata; add_want island_reblast.py --species-col; fi
  [ "$ALLOW_MISSING_META" = 1 ] && [ -n "$COMPARE" ] && add_want island_reblast.py --allow-missing-metadata
fi
if [ -n "$COMPARE" ]; then
  for o in --genome-table --group-cols; do add_want compare_groups.py "$o"; done
  [ "$CLUSTER" = 1 ] && add_want compare_groups.py --families
  [ "$ALLOW_MISSING_META" = 1 ] && add_want compare_groups.py --allow-missing-metadata
  for o in --genome-table --domain --group-cols --island-calls; do add_want adaptive_cargo.py "$o"; done
  [ "$CLUSTER" = 1 ] && add_want adaptive_cargo.py --families
  [ "$ANNOT" = 1 ] && add_want adaptive_cargo.py --curated-cargo
  [ -n "$DEFENSEFINDER" ] && add_want adaptive_cargo.py --defense-islands-dir
  [ "$ALLOW_MISSING_META" = 1 ] && add_want adaptive_cargo.py --allow-missing-metadata
fi
if [ "$CLASSIFY_MGE" = 1 ]; then
  for o in --genome-table --domain --group-cols --island-sequences; do add_want classify_and_analyze_islands.py "$o"; done
  [ "$TAX" = A ] && add_want archaeal_replication.py --domain
  [ "$CLUSTER" = 1 ] && add_want classify_and_analyze_islands.py --families
  [ -n "$COMPARE" ] && add_want classify_and_analyze_islands.py --metadata
  [ -n "$COMPARE" ] && [ "$ALLOW_MISSING_META" = 1 ] && add_want classify_and_analyze_islands.py --allow-missing-metadata
fi
if [ -n "$DEFENSEFINDER" ]; then
  for o in --genome-table --group-cols --genome-list; do add_want defense_islands.py "$o"; done
  [ "$CLUSTER" = 1 ] && add_want defense_islands.py --families
  [ "$ALLOW_MISSING_META" = 1 ] && add_want defense_islands.py --allow-missing-metadata
fi
if [ "$REPL_ARCOG" = 1 ]; then
  for o in --genome-table --domain; do add_want island_replication_arcogs.py "$o"; done
  [ "$CLUSTER" = 1 ] && add_want island_replication_arcogs.py --families
  [ "$CLASSIFY_MGE" = 1 ] && add_want island_replication_arcogs.py --island-classification
fi
[ "$CLUSTER" = 1 ] && add_want cluster_islands.py --island-calls
if [ "$CLUSTER" = 1 ] && [ "$REBLAST" = 1 ]; then
  add_want family_occupancy.py --genome-table; add_want family_occupancy.py --island-calls
  [ "$ALLOW_MISSING_META" = 1 ] && add_want family_occupancy.py --allow-missing-metadata
fi
if [ "$RDA" = 1 ]; then add_want island_rda.py --genome-table; add_want island_rda.py --group-cols; [ -n "$RDA_ENV_COLS" ] && add_want island_rda.py --env-cols; fi
if [ "$BETADIV" = 1 ]; then add_want island_betadiv.py --genome-table; add_want island_betadiv.py --group-cols; fi
if [ "$ALLOW_MISSING_META" = 1 ]; then
  [ "$RDA" = 1 ] && add_want island_rda.py --allow-missing-metadata
  [ "$BETADIV" = 1 ] && add_want island_betadiv.py --allow-missing-metadata
  [ "$TREE" = 1 ] && add_want genome_distance.py --allow-missing-metadata
fi
[ -n "$PHYLO_TREE" ] && [ "$CLUSTER" = 1 ] && add_want island_phylo.py --genome-table
if [ "$EXTRA" = 1 ]; then
  EX_SCRIPTS="island_genome_ecology.py island_mge_cooccurrence.py"
  [ -n "$GTDB_META" ] && EX_SCRIPTS="island_marker_sensitivity.py $EX_SCRIPTS"
  [ -n "$PHYLO_TREE" ] && EX_SCRIPTS="$EX_SCRIPTS island_phylo_signal.py"
  for s in $EX_SCRIPTS; do
    add_want "$s" --genome-table; add_want "$s" --domain; add_want "$s" --group-cols
    [ -n "$COMPARE" ] && add_want "$s" --design
    [ "$ALLOW_MISSING_META" = 1 ] && add_want "$s" --allow-missing-metadata
  done
fi
SKEW=""; HELPFAIL=""
for w in $want; do
  s="${w%%:*}"; o="${w#*:}"
  if ! script_help "$BIN/$s"; then
    case " $HELPFAIL " in *" $s "*) ;; *) HELPFAIL="$HELPFAIL $s";; esac; continue
  fi
  script_accepts "$BIN/$s" "$o" || SKEW="$SKEW $s:$o"
done
[ -z "$HELPFAIL" ] || die_preflight "'--help' fails for:$HELPFAIL (missing Python dependency? see logs/help/)"
if [ -n "$SKEW" ]; then
  if [ "${MI_ALLOW_SCRIPT_SKEW:-0}" = 1 ]; then
    echo "WARNING: scripts that do not accept their contract options (dropped, MI_ALLOW_SCRIPT_SKEW=1):$SKEW" >&2
    printf 'script_interfaces\tskew allowed:%s\t%s\tall\n' "$SKEW" "$BIN" >> "$VERSIONS_TSV"
  else
    die_preflight "scripts do not accept the options of contract section 7:$SKEW (the checkout is older than this driver)"
  fi
fi

# ----------------------------------------------------------------- input genomes
GTMP="$LOGS/.genomes.tmp"
if [ -n "$PATTERN" ]; then
  find -L "$INPUT" -maxdepth 1 -type f -name "$PATTERN" > "$GTMP"
else
  find -L "$INPUT" -maxdepth 1 -type f \( -iname '*.fna' -o -iname '*.fa' -o -iname '*.fasta' -o -iname '*.fas' \
    -o -iname '*.fna.gz' -o -iname '*.fa.gz' -o -iname '*.fasta.gz' -o -iname '*.fas.gz' \) > "$GTMP"
fi
LC_ALL=C sort "$GTMP" > "$GENOME_LIST"; rm -f "$GTMP"
NG=$(wc -l < "$GENOME_LIST" | tr -d ' ')
[ "$NG" -gt 0 ] || die_preflight "no genome files in $INPUT (pattern: ${PATTERN:-*.fna *.fa *.fasta *.fas [.gz]})"
echo "==> $NG genome assemblies found (logs/genomes.list)"
# per-genome validation and TIGER mode (same code path as the per-genome run); failures stop the run here
export TAX CPU TIGER_MODE RESOLVE_LOGIC ASSEMBLY_INFO TIGER_BIN
CHECK_TSV="$LOGS/genome_check.tsv"
tr '\n' '\0' < "$GENOME_LIST" | xargs -0 -n 16 -P "$JOBS" bash "$BIN/run_one_genome.sh" --check > "$CHECK_TSV.tmp" 2>/dev/null
{ head -n 1 "$CHECK_TSV.tmp"; grep -v '^input	' "$CHECK_TSV.tmp" | LC_ALL=C sort; } > "$CHECK_TSV"; rm -f "$CHECK_TSV.tmp"
NCHK=$(($(wc -l < "$CHECK_TSV") - 1))
BAD=$(awk -F'\t' 'NR>1 && $10 != ""' "$CHECK_TSV" | wc -l | tr -d ' ')
[ "$NCHK" -eq "$NG" ] || die_preflight "genome validation returned $NCHK rows for $NG genomes (see logs/genome_check.tsv)"
[ "$BAD" -eq 0 ] || die_preflight "$BAD genome(s) failed validation (logs/genome_check.tsv): $(awk -F'\t' 'NR>1 && $10 != "" {e = $10; if (index(e, $1 ": ") == 1) e = substr(e, length($1) + 3); printf "%s: %s; ", ($2 != "" ? $2 : $1), e}' "$CHECK_TSV")"
DUP=$(awk -F'\t' 'NR>1{print $2}' "$CHECK_TSV" | LC_ALL=C sort | uniq -d | tr '\n' ' ')
[ -z "$DUP" ] || die_preflight "several input files map to the same genome id: $DUP (contract 2.3: name minus .gz and extension)"
if [ -n "$ASSEMBLY_INFO" ]; then
  python3 - "$ASSEMBLY_INFO" "$CHECK_TSV" "$BIN" <<'PY' || die_preflight "--assembly-info is not usable (see the message above)"
import sys
sys.path.insert(0, sys.argv[3])
from mi_common import io as mio
info = mio.read_tsv(sys.argv[1]); chk = mio.read_tsv(sys.argv[2])
for col in ("accession", "contig", "circular"):
    if col not in info.columns:
        sys.exit("--assembly-info lacks column %r" % col)
info["accession"] = info["accession"].map(mio.norm_acc)
dup = info[info.duplicated(["accession", "contig"], keep=False)]
if len(dup):
    sys.exit("--assembly-info has duplicated (accession, contig) rows, e.g. %s" % dup.iloc[0].to_dict())
bad = sorted(set(info["circular"].str.upper()) - {"Y", "N"})
if bad:
    sys.exit("--assembly-info: circular must be Y or N; found %s" % bad)
gids = set(chk["gid"]); have = set(info["accession"])
missing = sorted(gids - have); extra = sorted(have - gids)
if missing:
    print("WARNING: --assembly-info has no rows for %d of %d input genome(s) (mode from contiguity): %s"
          % (len(missing), len(gids), ", ".join(missing[:20])), file=sys.stderr)
if extra:
    print("WARNING: --assembly-info lists %d genome(s) that are not inputs: %s" % (len(extra), ", ".join(extra[:20])),
          file=sys.stderr)
PY
fi
record_step preflight OK 0 "$NG genomes; versions in logs/versions.tsv" $((SECONDS - T_PRE))

# ----------------------------------------------------------------- 1. reference database
if [ "$USE_CALLED" = 1 ]; then   # patch 24: nothing is called, so no reference DB is needed
  skip_step refdb "--use-called-genomes: per_genome is used as it is"
elif [ -n "$REF_META" ]; then
  echo "==> per-species reference DBs (build_tiger_dbs.py)"
  run_step refdb python3 "$BIN/build_tiger_dbs.py" --metadata "$REF_META" --genome-list "$GENOME_LIST" \
    --outdir "$OUTDIR/tiger_dbs" --threads "$JOBS"
  GENOME_TO_DB="$OUTDIR/tiger_dbs/genome_to_db.tsv"; TIGER_DB=""
  if step_ok refdb; then
    nodb="$(python3 - "$GENOME_TO_DB" "$CHECK_TSV" "$BIN" <<'PY'
import sys
sys.path.insert(0, sys.argv[3])
from mi_common import io as mio
g = set(mio.read_tsv(sys.argv[1])["accession"].map(mio.norm_acc)); c = mio.read_tsv(sys.argv[2])
print(" ".join(sorted(set(c["gid"]) - g)))
PY
)"
    [ -z "$nodb" ] || record_step refdb_coverage FAILED 1 "no reference DB for: $nodb (not in --ref-meta or no taxon with enough references)" 0
  fi
else
  REFDB="$OUTDIR/refdb/all_genomes"; GENOME_TO_DB=""; TIGER_DB="$REFDB"
  T0=$SECONDS
  echo "==> combined reference DB (contigs named <genome>__<contig>; logs/steps/refdb.log)"
  python3 - "$GENOME_LIST" "$OUTDIR/refdb" "$BIN" > "$LOGS/steps/refdb.log" 2>&1 <<'PY'
# CC-02: rebuild whenever the genome set or any genome changed; contigs renamed <gid>__<contig>; every file is
# normalised (CRLF, missing final newline) so files are never merged; the manifest is written last.
import gzip, hashlib, os, shutil, subprocess, sys
sys.path.insert(0, sys.argv[3])
from mi_common import io as mio
genome_list, refdir = sys.argv[1], sys.argv[2]
prefix = os.path.join(refdir, "all_genomes")
manifest = os.path.join(refdir, "refdb_genomes.tsv")

def records(path):
    """(header_or_sequence_line, is_header) of one assembly, normalised like run_one_genome.sh stages it."""
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rb") as fh:
        text = fh.read().decode("latin-1").replace("\r\n", "\n").replace("\r", "\n")
    for ln in text.split("\n"):
        if ln.strip():
            yield (ln.rstrip(), True) if ln.startswith(">") else (ln.strip(), False)

paths = [l.rstrip("\n") for l in open(genome_list) if l.strip()]
rows = []
for path in paths:          # pass 1: manifest (same sha256 as run_one_genome.sh's input_sha256)
    h, n, first = hashlib.sha256(), 0, True
    for ln, is_header in records(path):
        h.update((ln if first else "\n" + ln).encode("latin-1")); first = False
        n += is_header
    rows.append((mio.norm_acc(path), path, h.hexdigest(), n))
new = "accession\tsource_file\tsha256\tn_contigs\n" + "".join("%s\t%s\t%s\t%d\n" % r for r in rows)
dbfiles = [f for f in os.listdir(refdir) if f.startswith("all_genomes.")]
if os.path.exists(manifest) and open(manifest).read() == new:
    chk = subprocess.run(["blastdbcmd", "-db", prefix, "-info"], capture_output=True, text=True)
    if chk.returncode == 0:
        print("reference DB unchanged (%d genomes, manifest identical); reusing %s" % (len(rows), prefix))
        sys.exit(0)
    print("reference DB manifest identical but the DB does not open (%s); rebuilding" % chk.stderr.strip()[-200:])
elif os.path.exists(manifest):
    print("reference DB genome set or content changed; rebuilding")
if os.path.exists(manifest):
    os.remove(manifest)
for f in dbfiles:
    os.remove(os.path.join(refdir, f))
build = os.path.join(refdir, ".build")
shutil.rmtree(build, ignore_errors=True)
os.makedirs(build)
fasta = os.path.join(build, "all_genomes.fna")
with open(fasta, "w", encoding="latin-1") as out:   # pass 2: renamed concatenation
    for (gid, path, _, _) in rows:
        for ln, is_header in records(path):
            out.write(">%s__%s\n" % (gid, ln[1:].split(None, 1)[0]) if is_header else ln + "\n")
r = subprocess.run(["makeblastdb", "-in", fasta, "-dbtype", "nucl", "-parse_seqids", "-out",
                    os.path.join(build, "all_genomes"), "-title", "all_genomes"], capture_output=True, text=True)
print(r.stdout[-2000:], r.stderr[-2000:])
if r.returncode != 0:
    sys.exit("makeblastdb failed with exit %d" % r.returncode)
os.remove(fasta)
for f in os.listdir(build):
    os.replace(os.path.join(build, f), os.path.join(refdir, f))
shutil.rmtree(build)
mio.write_text_atomic(new, manifest)
print("built %s: %d genomes, %d sequences" % (prefix, len(rows), sum(r[3] for r in rows)))
PY
  rc=$?
  cat "$LOGS/steps/refdb.log"
  if [ "$rc" -eq 0 ]; then record_step refdb OK 0 "$(tail -n 1 "$LOGS/steps/refdb.log")" $((SECONDS - T0))
  else record_step refdb FAILED "$rc" "$(tail -n 1 "$LOGS/steps/refdb.log")" $((SECONDS - T0)); fi
fi

# ----------------------------------------------------------------- 2-3. Islander + TIGER per genome (parallel)
NOK=0; NNO=0; NFAIL=0
if [ "$USE_CALLED" = 1 ]; then
  # patch 24 (--use-called-genomes): the genomes in per_genome are taken as they are. Their done markers decide the
  # calling step; bin/run_one_genome.sh is not run, so no genome is recomputed and no params.tsv is compared.
  echo "==> --use-called-genomes: using the $NG genomes in $OUTBASE as they are (none is called or recomputed)"
  T0=$SECONDS
  while IFS=$'\t' read -r input gid _rest; do
    [ "$input" = input ] && continue
    st="$OUTBASE/$gid/status.tsv"
    oc="$( [ -f "$st" ] && awk -F'\t' '$1=="outcome"{print $2}' "$st" )"
    if [ "$oc" = ok ]; then NOK=$((NOK + 1))
    elif [ "$oc" = no_islands ]; then NNO=$((NNO + 1))
    else
      NFAIL=$((NFAIL + 1))
      printf '%s\t%s\t%s\t%s\n' "$gid" "$input" "not called (--use-called-genomes; marker outcome '${oc:-none}')" "$OUTBASE/$gid/run.log" >> "$FAILED_LIST"
    fi
  done < "$CHECK_TSV"
  msg="$NOK with islands, $NNO without islands, $NFAIL without a finished call (logs/failed.list); --use-called-genomes: none called or recomputed"
  if [ "$NFAIL" -gt 0 ]; then record_step calling FAILED 1 "$msg" $((SECONDS - T0))
  else record_step calling OK 0 "$msg" $((SECONDS - T0)); fi
elif step_ok refdb && ! [ "$(awk -F'\t' '$1=="refdb_coverage"{print $2}' "$STEPS_TSV")" = FAILED ]; then
  echo "==> Islander + TIGER2 + resolve3 + typing on $NG genomes ($JOBS in parallel, leave-one-out)"
  export OUTBASE TAX CPU LEAVE_ONE_OUT=1 TIGER_MODE RESOLVE_LOGIC ASSEMBLY_INFO TIGER_BIN MI_PIPELINE_COMMIT \
         TIGER_DB GENOME_TO_DB
  T0=$SECONDS
  LEDGER="$LOGS/calling_exit_codes.tsv"; : > "$LEDGER"
  tr '\n' '\0' < "$GENOME_LIST" | xargs -0 -n 1 -P "$JOBS" bash -c \
    'bash "$1" "$3"; printf "%s\t%s\n" "$?" "$3" >> "$2"' _ "$BIN/run_one_genome.sh" "$LEDGER" 2>&1 | tee "$LOGS/steps/calling.log"
  # outcome of every listed genome: its exit status in THIS run and its done marker (contract 2.1)
  while IFS=$'\t' read -r input gid _rest; do
    [ "$input" = input ] && continue
    xrc="$(awk -F'\t' -v g="$input" '$2==g{rc=$1} END{print rc}' "$LEDGER")"
    st="$OUTBASE/$gid/status.tsv"
    oc="$( [ -f "$st" ] && awk -F'\t' '$1=="outcome"{print $2}' "$st" )"
    if [ "$xrc" = 0 ] && { [ "$oc" = ok ] || [ "$oc" = no_islands ]; }; then
      if [ "$oc" = ok ]; then NOK=$((NOK + 1)); else NNO=$((NNO + 1)); fi
    else
      case "$xrc" in
        "") why="not run";; 0) why="exit 0 but marker outcome '${oc:-none}'";; 1) why="failed (outcome ${oc:-none})";;
        2) why="configuration error (exit 2)";; *) why="exit $xrc";;
      esac
      NFAIL=$((NFAIL + 1)); printf '%s\t%s\t%s\t%s\n' "$gid" "$input" "$why" "$OUTBASE/$gid/run.log" >> "$FAILED_LIST"
    fi
  done < "$CHECK_TSV"
  msg="$NOK with islands, $NNO without islands, $NFAIL failed (logs/failed.list)"
  if [ "$NFAIL" -gt 0 ]; then record_step calling FAILED 1 "$msg" $((SECONDS - T0))
  else record_step calling OK 0 "$msg" $((SECONDS - T0)); fi
else
  skip_step calling "reference DB step failed"
fi

# ----------------------------------------------------------------- 4. aggregate (collect_islands.py)
CL_OPT=(--genome-list "$GENOME_LIST")
[ -n "$ASSEMBLY_INFO" ] && CL_OPT+=(--assembly-info "$ASSEMBLY_INFO")
fresh_outputs() { local p; for p in "$@"; do rm -rf -- "$p"; done; }   # stale outputs never survive a step (contract 6)
if [ "$(awk -F'\t' '$1=="calling"{print $2}' "$STEPS_TSV")" != SKIPPED ]; then
  fresh_outputs "$RESULTS/island_calls.tsv" "$GENOME_TABLE" "$RESULTS/island_genes.tsv" "$RESULTS/replicon_summary.tsv" \
    "$RESULTS/genomes_without_islesFinal.txt" "$RESULTS/island_sequences.fna"
  py_step collect "$BIN/collect_islands.py" --outbase "$OUTBASE" \
    --out-table     "$RESULTS/island_calls.tsv" \
    --out-summary   "$GENOME_TABLE" \
    --out-genes     "$RESULTS/island_genes.tsv" \
    --out-replicons "$RESULTS/replicon_summary.tsv" \
    --out-missing   "$RESULTS/genomes_without_islesFinal.txt" \
    --fasta         "$RESULTS/island_sequences.fna" "${CL_OPT[@]}"
else
  skip_step collect "input missing: calling did not run"
fi
N_ISL=0
if step_ok collect && [ -s "$RESULTS/island_calls.tsv" ]; then N_ISL=$(($(wc -l < "$RESULTS/island_calls.tsv") - 1)); fi
ISLANDS_READY=0; WHY_NOT=""
if ! step_ok collect; then WHY_NOT="collect did not succeed"
elif [ "$N_ISL" -le 0 ]; then WHY_NOT="no islands were called in any analysed genome"
else ISLANDS_READY=1; fi
island_step_gate() {  # island_step_gate NAME : 0 when island inputs exist, else records the step and returns 1
  if [ "$ISLANDS_READY" = 1 ]; then return 0; fi
  if step_ok collect; then na_step "$1" "$WHY_NOT"; else skip_step "$1" "input missing: $WHY_NOT"; fi
  return 1
}

# shared contract options (section 7)
GT_OPT=(--genome-table "$GENOME_TABLE")
DOM_OPT=(--domain "$TAX")
GRP_OPT=(--group-cols "$GROUP_COLS")
AMM_OPT=(); [ "$ALLOW_MISSING_META" = 1 ] && AMM_OPT=(--allow-missing-metadata)
DESIGN_OPT=(); [ -n "$COMPARE" ] && DESIGN_OPT=(--design "$COMPARE")
FAM_OPT=(); FAM_MATRIX=""; WANI=""; GDIST=""; CURATED=""
fam_missing() {  # fam_missing NAME : a family-based step without a family matrix
  if [ "$(step_status cluster)" = NOT_APPLICABLE ]; then na_step "$1" "island clustering not applicable"
  else skip_step "$1" "input missing: no family matrix (cluster did not succeed)"; fi
}

# ----------------------------------------------------------------- 5. presence/absence re-BLAST (L13)
if [ "$REBLAST" = 1 ] && island_step_gate reblast; then
  fresh_outputs "$RESULTS/island_reference_status.tsv" "$RESULTS/island_presence_absence.tsv"
  RB_OPT=(--jobs "$JOBS" "${GT_OPT[@]}")
  [ -n "$ASSEMBLY_INFO" ] && RB_OPT+=(--assembly-info "$ASSEMBLY_INFO")
  [ -n "$COMPARE" ] && RB_OPT+=(--metadata "$COMPARE" --species-col species "${AMM_OPT[@]}")
  py_step reblast "$BIN/island_reblast.py" \
    --islands "$RESULTS/island_calls.tsv" --outbase "$OUTBASE" --threads "$REBLAST_THREADS" \
    --out-status  "$RESULTS/island_reference_status.tsv" \
    --out-summary "$RESULTS/island_presence_absence.tsv" "${RB_OPT[@]}"
fi

# ----------------------------------------------------------------- 5a. island families (before every consumer of --families)
if [ "$CLUSTER" = 1 ] && island_step_gate cluster; then
  fresh_outputs "$FAMDIR"
  py_step cluster "$BIN/cluster_islands.py" --fasta "$RESULTS/island_sequences.fna" --island-calls "$RESULTS/island_calls.tsv" \
    --outdir "$FAMDIR" --threads "$JOBS"
  if step_ok cluster; then
    if [ -s "$FAMDIR/island_families.tsv" ] && [ -s "$FAMDIR/family_presence_absence.tsv" ]; then
      FAM_OPT=(--families "$FAMDIR/island_families.tsv")
      FAM_MATRIX="$FAMDIR/family_presence_absence.tsv"
      [ -s "$FAMDIR/within_family_ani.tsv" ] && WANI="$FAMDIR/within_family_ani.tsv"
    else
      record_step cluster_outputs FAILED 1 "cluster_islands.py exited 0 without island_families.tsv and family_presence_absence.tsv" 0
    fi
  fi
fi
if [ "$CLUSTER" = 1 ] && [ "$REBLAST" = 1 ] && island_step_gate family_occupancy; then
  if [ ${#FAM_OPT[@]} -gt 0 ] && step_ok reblast; then
    FO_OPT=(); [ -n "$COMPARE" ] && FO_OPT=(--metadata "$COMPARE")
    fresh_outputs "$RESULTS/family_occupancy"
    py_step family_occupancy "$BIN/family_occupancy.py" "${FAM_OPT[@]}" \
      --status "$RESULTS/island_reference_status.tsv" --island-calls "$RESULTS/island_calls.tsv" \
      --outdir "$RESULTS/family_occupancy" "${FO_OPT[@]}" "${GT_OPT[@]}" "${AMM_OPT[@]}"
  elif [ "$(step_status cluster)" = NOT_APPLICABLE ] || [ "$(step_status reblast)" = NOT_APPLICABLE ]; then
    na_step family_occupancy "island clustering or re-BLAST not applicable"
  else
    skip_step family_occupancy "input missing: cluster or reblast did not succeed"
  fi
fi

# ----------------------------------------------------------------- 5b. MGE classification
MGEDIR="$RESULTS/island_mge_analysis"
ARCHREP_DIR="$RESULTS/archaeal_replication"; ARCOG_PRE="$RESULTS/replication_arcogs_search"
archaeal_steps_not_run() {  # archaeal_steps_not_run STATUS REASON : the archaea-only tier steps when they do not run
  if [ "$TAX" != A ]; then
    na_step archaeal_replication "archaeal input only; -t $TAX uses the existing plasmid-gene searches"
    [ "$REPL_ARCOG" = 1 ] && na_step replication_arcogs_search "archaeal input only; -t $TAX"
  elif [ "$1" = NOT_APPLICABLE ]; then
    na_step archaeal_replication "$2"; [ "$REPL_ARCOG" = 1 ] && na_step replication_arcogs_search "$2"
  else
    skip_step archaeal_replication "$2"; [ "$REPL_ARCOG" = 1 ] && skip_step replication_arcogs_search "$2"
  fi
  return 0
}
if [ "$CLASSIFY_MGE" = 1 ] && island_step_gate mge_screen; then
  MS_OPT=(); [ -n "$GENOMAD_DB" ] && MS_OPT+=(--genomad-db "$GENOMAD_DB"); [ -n "$CHECKV_DB" ] && MS_OPT+=(--checkv-db "$CHECKV_DB"); [ -n "$VIRSORTER_DB" ] && MS_OPT+=(--vs2-db "$VIRSORTER_DB")
  [ -n "$CONJSCAN_PROFILES" ] && MS_OPT+=(--conjscan-profiles "$CONJSCAN_PROFILES")
  fresh_outputs "$RESULTS/mge" "$MGEDIR"
  run_step mge_screen bash "$BIN/run_mge_screen.sh" -f "$RESULTS/island_sequences.fna" -o "$RESULTS/mge" -t "$JOBS" "${MS_OPT[@]}"
  if step_ok mge_screen && find "$RESULTS/mge/genomad" -name '*_genes.tsv' 2>/dev/null | grep -q .; then
    CA_OPT=(--island-calls "$RESULTS/island_calls.tsv" --genomad-dir "$RESULTS/mge"
            --island-sequences "$RESULTS/island_sequences.fna" --update-calls --outdir "$MGEDIR")
    [ -s "$RESULTS/island_genes.tsv" ] && CA_OPT+=(--island-genes "$RESULTS/island_genes.tsv")
    [ -s "$GENOME_TABLE" ] && CA_OPT+=(--island-summary "$GENOME_TABLE")
    [ -s "$RESULTS/replicon_summary.tsv" ] && CA_OPT+=(--replicon-summary "$RESULTS/replicon_summary.tsv")
    [ -s "$RESULTS/mge/checkv/quality_summary.tsv" ] && CA_OPT+=(--checkv "$RESULTS/mge/checkv/quality_summary.tsv")
    [ -s "$RESULTS/mge/vs2/final-viral-score.tsv" ] && CA_OPT+=(--virsorter "$RESULTS/mge/vs2/final-viral-score.tsv")
    CA_META=(); [ -n "$COMPARE" ] && CA_META=(--metadata "$COMPARE")
    # archaea only: replication evidence for the MGE tiers, before classification (bacteria: the existing
    # plasmid-gene searches of geNomad, CONJScan and TIGER/Islander only)
    fresh_outputs "$ARCHREP_DIR" "$ARCOG_PRE"
    if [ "$TAX" != A ]; then
      archaeal_steps_not_run NOT_APPLICABLE "archaeal input only; -t $TAX uses the existing plasmid-gene searches"
    elif [ ! -s "$RESULTS/island_genes.tsv" ]; then
      archaeal_steps_not_run SKIPPED "input missing: results/island_genes.tsv"
    else
      py_step archaeal_replication "$BIN/archaeal_replication.py" --island-genes "$RESULTS/island_genes.tsv" \
        --outbase "$OUTBASE" --outdir "$ARCHREP_DIR" --domain "$TAX" --cpus "$JOBS"
      step_ok archaeal_replication && CA_OPT+=(--archrep-dir "$ARCHREP_DIR")
      if [ "$REPL_ARCOG" = 1 ]; then
        py_step replication_arcogs_search "$BIN/island_replication_arcogs.py" \
          --island-calls "$RESULTS/island_calls.tsv" --island-genes "$RESULTS/island_genes.tsv" \
          --outbase "$OUTBASE" --hmm-db "$HMM_DB" --arcog-table "$ARCOG_TABLE" \
          --outdir "$ARCOG_PRE" --cpus "$JOBS" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${FAM_OPT[@]}"
        step_ok replication_arcogs_search && [ -s "$ARCOG_PRE/replication_arcog_hits.tsv" ] && \
          CA_OPT+=(--arcog-hits "$ARCOG_PRE/replication_arcog_hits.tsv")
      fi
    fi
    py_step classify_mge "$BIN/classify_and_analyze_islands.py" "${CA_OPT[@]}" "${CA_META[@]}" \
      "${GT_OPT[@]}" "${DOM_OPT[@]}" "${GRP_OPT[@]}" "${FAM_OPT[@]}" "${AMM_OPT[@]}"
  elif step_ok mge_screen; then
    archaeal_steps_not_run SKIPPED "input missing: no geNomad gene table"
    record_step classify_mge FAILED 1 "run_mge_screen.sh exited 0 without results/mge/genomad/*_genes.tsv (geNomad or its DB missing?)" 0
  elif [ "$(step_status mge_screen)" = NOT_APPLICABLE ]; then
    archaeal_steps_not_run NOT_APPLICABLE "mge_screen not applicable"
    na_step classify_mge "mge_screen not applicable"
  else
    archaeal_steps_not_run SKIPPED "input missing: mge_screen failed"
    skip_step classify_mge "input missing: mge_screen failed"
  fi
fi
if [ "$REPL_ARCOG" = 1 ] && [ "$CLASSIFY_MGE" != 1 ]; then
  na_step replication_arcogs_search "the pre-classification arCOG search feeds classify_mge (--classify-mge not requested)"
fi

# ----------------------------------------------------------------- 5c. defense systems, replication arCOGs, cargo, genome distances
if [ -n "$DEFENSEFINDER" ]; then
  if step_ok collect; then
    DI_OPT=(--defensefinder "$DEFENSEFINDER" --gff-dir "$GFF_DIR" --island-calls "$RESULTS/island_calls.tsv"
            --replicon-summary "$RESULTS/replicon_summary.tsv" --outdir "$RESULTS/defense_islands"
            --genome-list "$GENOME_LIST")
    step_ok classify_mge && [ -s "$MGEDIR/island_mge_classification.tsv" ] && DI_OPT+=(--island-classification "$MGEDIR/island_mge_classification.tsv")
    DI_META=(); [ -n "$COMPARE" ] && DI_META=(--metadata "$COMPARE")
    fresh_outputs "$RESULTS/defense_islands"
    py_step defense "$BIN/defense_islands.py" "${DI_OPT[@]}" "${DI_META[@]}" \
      "${GT_OPT[@]}" "${GRP_OPT[@]}" "${FAM_OPT[@]}" "${AMM_OPT[@]}"
  else
    skip_step defense "input missing: collect did not succeed"
  fi
fi
if [ "$REPL_ARCOG" = 1 ] && island_step_gate replication_arcogs; then
  RA_OPT=(); step_ok classify_mge && [ -s "$MGEDIR/island_mge_classification.tsv" ] && RA_OPT=(--island-classification "$MGEDIR/island_mge_classification.tsv")
  fresh_outputs "$RESULTS/replication_arcogs"
  py_step replication_arcogs "$BIN/island_replication_arcogs.py" \
    --island-calls "$RESULTS/island_calls.tsv" --island-genes "$RESULTS/island_genes.tsv" \
    --outbase "$OUTBASE" --hmm-db "$HMM_DB" --arcog-table "$ARCOG_TABLE" \
    --outdir "$RESULTS/replication_arcogs" --cpus "$JOBS" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${FAM_OPT[@]}" "${RA_OPT[@]}"
fi
if [ "$ANNOT" = 1 ] && island_step_gate annotate_cargo; then
  fresh_outputs "$RESULTS/curated_cargo.tsv"
  AN_OPT=(--island-genes "$RESULTS/island_genes.tsv" --outbase "$OUTBASE" --domain "$TAX")
  step_ok defense && [ -d "$RESULTS/defense_islands" ] && AN_OPT+=(--defense-islands-dir "$RESULTS/defense_islands")
  [ -n "$DF_MODELS" ] && AN_OPT+=(--defensefinder-models "$DF_MODELS")
  [ -n "$AMR_DB" ] && AN_OPT+=(--amrfinder-db "$AMR_DB")
  run_step annotate_cargo bash "$BIN/annotate_cargo.sh" -f "$RESULTS/island_sequences.fna" -o "$RESULTS" -t "$JOBS" "${AN_OPT[@]}"
  step_ok annotate_cargo && [ -s "$RESULTS/curated_cargo.tsv" ] && CURATED="$RESULTS/curated_cargo.tsv"
fi
if [ "$TREE" = 1 ]; then
  GD_OPT=(); [ -n "$FAM_MATRIX" ] && GD_OPT+=(--family-matrix "$FAM_MATRIX")
  GD_META=(); [ -n "$COMPARE" ] && GD_META=(--metadata "$COMPARE")
  GD_META+=("${AMM_OPT[@]}")
  fresh_outputs "$RESULTS/genome_distances.tsv"
  py_step tree "$BIN/genome_distance.py" --input-dir "$INPUT" --outdir "$RESULTS" --threads "$JOBS" "${GD_OPT[@]}" "${GD_META[@]}"
  step_ok tree && [ -s "$RESULTS/genome_distances.tsv" ] && GDIST="$RESULTS/genome_distances.tsv"
fi

# ----------------------------------------------------------------- 5d. comparative analyses (outputs under compare/ are this run's)
if [ -n "$COMPARE" ] || [ "$CRISPR" = 1 ]; then fresh_outputs "$OUTDIR/compare"; fi
if [ -n "$COMPARE" ]; then
  if step_ok collect; then
    CG_OPT=()
    [ -n "$FAM_MATRIX" ] && CG_OPT+=(--family-matrix "$FAM_MATRIX")
    [ -n "$WANI" ]       && CG_OPT+=(--within-family-ani "$WANI")
    [ -n "$GDIST" ]      && CG_OPT+=(--genome-distances "$GDIST")
    [ -n "$CURATED" ]    && CG_OPT+=(--curated-cargo "$CURATED")
    CG_OPT+=("${FAM_OPT[@]}")
    py_step compare "$BIN/compare_groups.py" --results "$RESULTS" --metadata "$COMPARE" \
      --outdir "$OUTDIR/compare" "${CG_OPT[@]}" "${GT_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
  else
    skip_step compare "input missing: collect did not succeed"
  fi
  if island_step_gate adaptive_cargo; then
    AC_OPT=(--island-calls "$RESULTS/island_calls.tsv")
    [ -n "$CURATED" ] && AC_OPT+=(--curated-cargo "$CURATED")
    step_ok defense && [ -d "$RESULTS/defense_islands" ] && AC_OPT+=(--defense-islands-dir "$RESULTS/defense_islands")
    py_step adaptive_cargo "$BIN/adaptive_cargo.py" --genes "$RESULTS/island_genes.tsv" --metadata "$COMPARE" \
      --outdir "$OUTDIR/compare/adaptive_cargo" "${AC_OPT[@]}" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${GRP_OPT[@]}" \
      "${FAM_OPT[@]}" "${AMM_OPT[@]}"
  fi
fi
if [ "$RDA" = 1 ] && island_step_gate rda; then
  if [ -n "$FAM_MATRIX" ]; then
    RDA_OPT=(); [ -n "$RDA_ENV_COLS" ] && RDA_OPT=(--env-cols "$RDA_ENV_COLS")
    py_step rda "$BIN/island_rda.py" --family-matrix "$FAM_MATRIX" --metadata "$COMPARE" \
      --outdir "$OUTDIR/compare/rda" "${GT_OPT[@]}" "${GRP_OPT[@]}" "${RDA_OPT[@]}" "${AMM_OPT[@]}"
  else
    fam_missing rda
  fi
fi
if [ "$BETADIV" = 1 ] && island_step_gate betadiv; then
  if [ -n "$FAM_MATRIX" ]; then
    py_step betadiv "$BIN/island_betadiv.py" --family-matrix "$FAM_MATRIX" --metadata "$COMPARE" \
      --outdir "$OUTDIR/compare/betadiv" "${GT_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
  else
    fam_missing betadiv
  fi
fi
if [ -n "$PHYLO_TREE" ] && [ "$CLUSTER" = 1 ] && island_step_gate phylo; then
  if [ -n "$FAM_MATRIX" ]; then
    PH_OPT=(); [ -n "$WANI" ] && PH_OPT+=(--within-family-ani "$WANI")
    py_step phylo "$BIN/island_phylo.py" --tree "$PHYLO_TREE" --family-matrix "$FAM_MATRIX" \
      --outdir "$OUTDIR/compare/phylo" "${PH_OPT[@]}" "${GT_OPT[@]}"
  else
    fam_missing phylo
  fi
fi
if [ "$CRISPR" = 1 ] && island_step_gate crispr; then
  CR_OPT=()
  [ ${#FAM_OPT[@]} -gt 0 ] && CR_OPT+=(--families "$FAMDIR/island_families.tsv")
  [ -n "$COMPARE" ] && CR_OPT+=(--metadata "$COMPARE")
  CR_OPT+=("${AMM_OPT[@]}")
  run_step crispr bash "$BIN/run_crispr.sh" -g "$INPUT" -i "$RESULTS/island_sequences.fna" \
    -o "$OUTDIR/compare/crispr" -t "$JOBS" "${CR_OPT[@]}"
fi

# ----------------------------------------------------------------- 5e. extra analyses (EA-23, EA-24)
if [ "$EXTRA" = 1 ]; then
  CLS="$MGEDIR/island_mge_classification.tsv"; PGCC="$MGEDIR/per_genome_class_counts.tsv"
  EX="$RESULTS/extra_analyses"
  fresh_outputs "$EX"
  # contract 7: genome table, domain, design, grouping and metadata options for all four; GTDB metadata (--meta)
  # only for the marker-sensitivity survey (required) and genome ecology (optional); never --legacy-island-ids
  # (the component arrays are expanded at each call, not nested, so tools/check_interfaces.py can see them)
  GE_META=(); [ -n "$GTDB_META" ] && GE_META=(--meta "$GTDB_META")
  if step_ok classify_mge && [ -s "$CLS" ]; then
    if [ -n "$GTDB_META" ]; then
      py_step marker_sensitivity "$BIN/island_marker_sensitivity.py" --class-tsv "$CLS" --meta "$GTDB_META" \
        --outdir "$EX/marker_sensitivity" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${DESIGN_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
    else
      skip_step marker_sensitivity "input missing: --gtdb-meta not given (GTDB metadata of the marker-sensitivity survey)"
    fi
    if [ -s "$PGCC" ]; then
      py_step genome_ecology "$BIN/island_genome_ecology.py" --counts "$PGCC" "${GE_META[@]}" \
        --outdir "$EX/genome_ecology" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${DESIGN_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
      py_step mge_cooccurrence "$BIN/island_mge_cooccurrence.py" --counts "$PGCC" \
        --outdir "$EX/mge_cooccurrence" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${DESIGN_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
      if [ -n "$PHYLO_TREE" ]; then
        py_step phylo_signal "$BIN/island_phylo_signal.py" --tree "$PHYLO_TREE" --counts "$PGCC" \
          --outdir "$EX/phylo_signal" "${GT_OPT[@]}" "${DOM_OPT[@]}" "${DESIGN_OPT[@]}" "${GRP_OPT[@]}" "${AMM_OPT[@]}"
      fi
    else
      for an in genome_ecology mge_cooccurrence; do skip_step "$an" "input missing: classify_mge wrote no per_genome_class_counts.tsv"; done
      [ -n "$PHYLO_TREE" ] && skip_step phylo_signal "input missing: classify_mge wrote no per_genome_class_counts.tsv"
    fi
  elif [ "$(step_status classify_mge)" = NOT_APPLICABLE ] || [ "$(step_status mge_screen)" = NOT_APPLICABLE ]; then
    for an in marker_sensitivity genome_ecology mge_cooccurrence; do na_step "$an" "MGE classification not applicable in this run"; done
    [ -n "$PHYLO_TREE" ] && na_step phylo_signal "MGE classification not applicable in this run"
  else
    for an in marker_sensitivity genome_ecology mge_cooccurrence; do skip_step "$an" "input missing: --classify-mge did not succeed in this run"; done
    [ -n "$PHYLO_TREE" ] && skip_step phylo_signal "input missing: --classify-mge did not succeed in this run"
  fi
  echo "    Not run by this pipeline: candidate triage (island_candidate_triage.py) needs --besthits, a table of"
  echo "    island best hits against a known-plasmid database (besthits_with_confidence.tsv) that no script here"
  echo "    produces; defense synthesis (island_defense_synthesis.py) needs the --defensefinder systems and --crispr"
  echo "    hit tables; Rep/backbone phylogeny writes its own heavy-input pipeline (rep_backbone_phylo.py --prepare)."
fi

# ----------------------------------------------------------------- 6. plots
if [ "$PLOTS" = 1 ]; then
  if step_ok collect; then
    TAXOPT=(); [ -n "$TAXONOMY" ] && TAXOPT=(--taxonomy "$TAXONOMY")
    fresh_outputs "$OUTDIR/plots"; mkdir -p "$OUTDIR/plots"
    py_step plots "$BIN/plot_islands.py" --results "$RESULTS" --outdir "$OUTDIR/plots" "${TAXOPT[@]}" "${GT_OPT[@]}" \
      "${DOM_OPT[@]}" "${AMM_OPT[@]}" "${FAM_OPT[@]}"
  else
    skip_step plots "input missing: collect did not succeed"
  fi
fi

# ----------------------------------------------------------------- summary
print_summary
echo "genomes: $NG input; $NOK with islands, $NNO without islands, $NFAIL failed (logs/failed.list)"
echo "islands: $N_ISL in results/island_calls.tsv"
echo "outputs: $RESULTS/   per-genome: $OUTBASE/<genome>/   logs: $LOGS/"
if [ "$ANY_FAILED" = 1 ]; then
  echo "RESULT: FAILED (at least one requested step failed; see logs/steps.tsv)" >&2
  exit 1
fi
echo "RESULT: OK"
exit 0
