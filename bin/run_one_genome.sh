#!/usr/bin/env bash
# =============================================================================
# run_one_genome.sh -- Islander + TIGER2 (+ resolve3 + typing) for ONE genome.
#
#   run_one_genome.sh GENOME.{fna,fa,fasta,fas}[.gz]     run (or skip if finished)
#   run_one_genome.sh --check GENOME...                    validate only, print one TSV row per genome
#
# Environment
#   OUTBASE        (required for a run) per-genome output base; made absolute
#   TAX            A|B|M|G (default A)
#   CPU            CPUs per caller (default 1)
#   TIGER_DB       reference BLAST DB prefix (run_pipeline.sh builds one with contigs named <gid>__<contig>)
#   GENOME_TO_DB   genome_to_db.tsv from build_tiger_dbs.py; the row whose 'accession' is this gid wins
#   LEAVE_ONE_OUT  1 = remove this genome's own sequences from its reference DB (default 0)
#   TIGER_MODE     auto|intact|circleOrigin|cross (default auto: circleOrigin when every contig is circular per
#                  ASSEMBLY_INFO, cross for multi-contig drafts, intact otherwise)
#   ASSEMBLY_INFO  per-contig table: accession, contig, circular (Y/N)[, replicon_type]
#   RESOLVE_LOGIC  lenient|strict, passed to resolve3.pl (default lenient)
#   TIGER_BIN      TIGER/bin (default <repo>/TIGER/bin); its scripts run under the perl on PATH (the one
#                  run_pipeline.sh checks for IPC::Run3 etc.), not their #!/usr/bin/perl line
#   MI_PIPELINE_COMMIT  recorded in status.tsv (default: git rev-parse HEAD of the repository, or 'unknown')
#   OPENBLAS_NUM_THREADS, MKL_NUM_THREADS (default 1), MALLOC_ARENA_MAX (default 4), JAVA_TOOL_OPTIONS (default
#                  -XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g): thread-pool caps for SGE memory limits
#   PERL_HASH_SEED, PERL_PERTURB_KEYS (default 0 and 0): Perl hash seed and key-order perturbation of every step;
#                  recorded in params.tsv (a changed value makes a restart re-run the genome)
#   PARALLEL_HOME  directory for GNU parallel's own files (prokka calls GNU parallel); default: a temporary
#                  directory OUTBASE/.parallel.XXXXXX, removed on exit, instead of $HOME/.parallel
#
# Layout of OUTBASE/<gid>/ (gid = file name minus .gz and the sequence extension, contract 2.3)
#   genome.fa                staged, decompressed input (TIGER requires this name)
#   islander/                Islander's own working directory; genome.fa is a link to ../genome.fa (CC-06)
#   genome.*, protein/, ...  TIGER's working files; resolve3.gff, Isles/, islesFinal.gff
#   loo_db.*                 leave-one-out alias of the reference DB (LEAVE_ONE_OUT=1)
#   genome.circle            per-contig circularity (from ASSEMBLY_INFO) for islander.pl and tiger.pl -circle
#   genome.replicons         per-contig replicon types for dnaStats.pl (from ASSEMBLY_INFO replicon_type)
#   reference_db.tsv         which reference DB was used (source, level, taxon, members, LOO counts)
#   params.tsv               inputs that determine the result; a restart re-runs the genome when they change
#   run.log                  all tool output
#   status.tsv               done marker (contract 2.1), written atomically as the LAST action
#
# Exit status: 0 finished (outcome ok or no_islands, or skipped because it already finished with the same
# parameters); 1 failed (status.tsv records outcome=failed when the genome id is known); 2 usage error.
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Thread pools (CC-26): OpenBLAS (numpy, imported by the Python steps) and the JVM (prokka runs minced) size their
# pools by the node's cores, which does not fit SGE's per-slot h_vmem address-space limit (8G by default): in 1-slot
# jobs on morty numpy stopped with "OpenBLAS error: Memory allocation still failed" and minced's JVM with
# "pthread_create failed (EAGAIN)", a warning prokka then read as GFF. Defaults only; values set by the caller win.
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
       MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-4}" JAVA_TOOL_OPTIONS="${JAVA_TOOL_OPTIONS:--XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g}"
# Perl hash order (follow-up to the 2026 audit; TIGER patch 13): Perl randomises hash order per process, and TIGER
# broke ties between equally supported calls in that order, so identical runs could differ by 1-3 bp. Patch 13 gives
# every output-affecting TIGER decision a total order; the seed is pinned as well, so that any order dependence left
# in code no test covered (prokka, untested TIGER paths) is at least reproducible. PERL_HASH_SEED=0 is Perl's fixed,
# unrandomised seed and PERL_PERTURB_KEYS=0 turns off key-order perturbation. Defaults only; values set by the caller
# win (tools/seed_experiment.py varies them to show that the calls do not depend on them).
export PERL_HASH_SEED="${PERL_HASH_SEED:-0}" PERL_PERTURB_KEYS="${PERL_PERTURB_KEYS:-0}"
REPO="$(dirname "$HERE")"

usage_error() { echo "run_one_genome.sh: $*" >&2; exit 2; }

# ------------------------------------------------------------------ prepare (shared by --check and runs)
# prepare INPUT PREPDIR CHECK_ONLY -> writes PREPDIR/prep.env (key=value), and unless CHECK_ONLY the staged
# genome.fa, query.sids, genome.circle, genome.replicons, params.tsv and reference_db.tsv.
prepare() {
  python3 - "$1" "$2" "$3" "$HERE" <<'PY'
import gzip, hashlib, os, re, sys
fna, prep, check_only, bindir = sys.argv[1], sys.argv[2], sys.argv[3] == "1", sys.argv[4]
sys.path.insert(0, bindir)
env = {}

def emit():
    with open(os.path.join(prep, "prep.env"), "w") as fh:
        for k, v in env.items():
            fh.write("%s=%s\n" % (k, str(v).replace("\n", " ")))

def fail(msg, code=1):
    """code 1: this genome's input is unusable (recorded as outcome=failed); code 2: configuration error
    (nothing in OUTBASE is touched)."""
    env["error"] = msg
    emit()
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(code)

try:
    from mi_common import io as mio, keys
except Exception as e:  # noqa: BLE001
    fail("cannot import mi_common from %s: %s" % (bindir, e), 2)

# genome id (contract 2.3) and nickname (contract 1)
gid = mio.norm_acc(fna)
if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+-]*", gid or "") or "__" in gid:
    fail("genome id %r (from %s) must match [A-Za-z0-9][A-Za-z0-9._+-]* and must not contain '__'; rename the file"
         % (gid, os.path.basename(fna)))
env["gid"] = gid
env["nickname"] = keys.sanitize_nickname(gid)

# read the assembly (gzip-aware), validate contig identifiers
try:
    opener = gzip.open if fna.lower().endswith(".gz") else open
    with opener(fna, "rb") as fh:
        raw = fh.read()
except (OSError, EOFError) as e:
    fail("cannot read %s: %s" % (fna, e))
text = raw.decode("latin-1").replace("\r\n", "\n").replace("\r", "\n")
contigs, order, cur, seq_chars = {}, [], None, 0
out_lines = []
for ln in text.split("\n"):
    if not ln.strip():
        continue
    if ln.startswith(">"):
        cid = ln[1:].split(None, 1)[0] if ln[1:].strip() else ""
        if not cid:
            fail("%s: FASTA header without an identifier" % fna)
        if cid in contigs:
            fail("%s: duplicate contig identifier %r" % (fna, cid))
        contigs[cid] = 0
        order.append(cid)
        cur = cid
        out_lines.append(ln.rstrip())
    else:
        if cur is None:
            fail("%s: sequence data before the first FASTA header (not a FASTA file?)" % fna)
        s = ln.strip()
        contigs[cur] += len(s)
        out_lines.append(s)
if not order:
    fail("%s contains no sequences" % fna)
for cid in order:
    if contigs[cid] == 0:
        fail("%s: contig %r has an empty sequence" % (fna, cid))
    if "|" in cid or "__" in cid:
        fail("%s: contig identifier %r contains '|' or '__' (reserved: BLAST parses '|', '__' joins accession and "
             "contig in the reference DB)" % (fna, cid))
    if len(gid) + 2 + len(cid) > 50:
        fail("%s: reference-DB identifier %s__%s is %d characters; makeblastdb -parse_seqids allows 50. Shorten the "
             "file name or the contig identifiers" % (fna, gid, cid, len(gid) + 2 + len(cid)))
lens = sorted(contigs.values(), reverse=True)
total, acc, n50 = sum(lens), 0, 0
for L in lens:
    acc += L
    if acc * 2 >= total:
        n50 = L
        break
env.update(n_contigs=len(order), total_bp=total, n50_bp=n50,
           input_sha256=hashlib.sha256("\n".join(out_lines).encode("latin-1")).hexdigest())

# assembly evidence: circularity and replicon types for this genome
REPLICON_TYPES = {"chromosome": "Chr", "chr": "Chr", "plasmid": "Plm", "plm": "Plm", "virus": "Vir", "phage": "Vir",
                  "vir": "Vir", "scaffold": "Scf", "contig": "Scf", "scf": "Scf", "unknown": "Scf"}
info_path = os.environ.get("ASSEMBLY_INFO", "")
circ, rtype = {}, {}
if info_path:
    try:
        tab = mio.read_tsv(info_path)
    except Exception as e:  # noqa: BLE001
        fail("cannot read --assembly-info %s: %s" % (info_path, e), 2)
    for col in ("accession", "contig", "circular"):
        if col not in tab.columns:
            fail("--assembly-info %s lacks column %r (needs accession, contig, circular[, replicon_type])"
                 % (info_path, col), 2)
    tab["accession"] = tab["accession"].map(mio.norm_acc)
    mine = tab[tab["accession"] == gid]
    for _, r in mine.iterrows():
        c = r["contig"]
        if c in circ:
            fail("--assembly-info lists contig %s of %s twice" % (c, gid))
        flag = str(r["circular"]).strip().upper()
        if flag not in ("Y", "N"):
            fail("--assembly-info: circular must be Y or N, got %r for %s %s" % (r["circular"], gid, c))
        circ[c] = flag == "Y"
        t = str(r.get("replicon_type", "") or "").strip()
        if t:
            if t.lower() not in REPLICON_TYPES:
                fail("--assembly-info: unknown replicon_type %r for %s %s (use chromosome, plasmid, virus/phage or "
                     "contig/scaffold/unknown)" % (t, gid, c))
            rtype[c] = REPLICON_TYPES[t.lower()]
    if circ:
        extra = sorted(set(circ) - set(order))
        missing = [c for c in order if c not in circ]
        if extra:
            fail("--assembly-info lists contig(s) of %s that are not in %s: %s" % (gid, fna, ", ".join(extra[:10])))
        if missing:
            fail("--assembly-info lists %s but not its contig(s) %s" % (gid, ", ".join(missing[:10])))
env["info_rows"] = len(circ)
complete = bool(circ) and all(circ.values())
env["complete"] = 1 if complete else 0

# TIGER mode (L06): requested, or auto from assembly evidence and contiguity
req = os.environ.get("TIGER_MODE", "auto") or "auto"
if req not in ("auto", "intact", "circleOrigin", "cross"):
    fail("TIGER_MODE must be auto, intact, circleOrigin or cross (got %r)" % req, 2)
if req != "auto":
    mode, why = req, "requested"
    if req == "circleOrigin" and circ and not complete:
        sys.stderr.write("WARNING: %s: circleOrigin requested although --assembly-info marks some contigs linear\n"
                         % gid)
elif complete:
    mode, why = "circleOrigin", "all %d contig(s) circular per --assembly-info" % len(order)
elif len(order) > 1:
    mode, why = "cross", "%d contigs (draft assembly)" % len(order)
else:
    mode, why = "intact", ("single linear contig per --assembly-info" if circ else
                           "single contig, circularity unknown (no --assembly-info row)")
env["tiger_mode"], env["mode_reason"] = mode, why

if check_only:
    emit()
    sys.exit(0)

# staged genome, LOO query identifiers, circularity and replicon-type files
with open(os.path.join(prep, "genome.fa"), "w", encoding="latin-1", newline="\n") as fh:
    fh.write("\n".join(out_lines) + "\n")
with open(os.path.join(prep, "query.sids"), "w") as fh:
    for c in order:
        fh.write("%s__%s\n" % (gid, c))
with open(os.path.join(prep, "query.raw.sids"), "w") as fh:
    for c in order:
        fh.write(c + "\n")
env["circle_file"] = ""
if circ:
    with open(os.path.join(prep, "genome.circle"), "w") as fh:
        for c in order:
            fh.write("%s\t%s\n" % (c, "circular" if circ[c] else "linear"))
    env["circle_file"] = "genome.circle"
env["replicons_file"] = ""
if rtype:
    with open(os.path.join(prep, "genome.replicons"), "w") as fh:
        for c in order:
            if c in rtype:
                fh.write("%s\t%s\n" % (c, rtype[c]))
    env["replicons_file"] = "genome.replicons"
info_digest = hashlib.sha256("".join("%s\t%s\t%s\n" % (c, circ.get(c, ""), rtype.get(c, ""))
                                     for c in order).encode()).hexdigest() if circ else "none"

# reference DB: genome_to_db.tsv row for this gid, else TIGER_DB
db, db_source, level, taxon, n_refs = "", "", "", "", ""
g2d = os.environ.get("GENOME_TO_DB", "")
if g2d:
    try:
        t = mio.read_tsv(g2d)
    except Exception as e:  # noqa: BLE001
        fail("cannot read GENOME_TO_DB %s: %s" % (g2d, e), 2)
    if "accession" not in t.columns or "db_prefix" not in t.columns:
        fail("GENOME_TO_DB %s lacks the accession/db_prefix columns of build_tiger_dbs.py" % g2d, 2)
    hit = t[t["accession"].map(mio.norm_acc) == gid]
    if len(hit) > 1:
        fail("GENOME_TO_DB %s lists %s %d times" % (g2d, gid, len(hit)), 2)
    if len(hit) == 1:
        r = hit.iloc[0]
        db, db_source = r["db_prefix"], "per_taxon"
        level, taxon, n_refs = r.get("db_level", ""), r.get("db_taxon", ""), r.get("n_refs", "")
if not db and os.environ.get("TIGER_DB", ""):
    db, db_source = os.environ["TIGER_DB"], "combined"
    level, taxon = "all_inputs", "all"
if not db:
    fail("no reference DB for %s: TIGER_DB is unset and GENOME_TO_DB has no row for it" % gid, 2)
db = os.path.abspath(db)
if not any(os.path.exists(db + ext) for ext in (".nal", ".nsq", ".00.nsq", ".nin")):
    fail("reference DB %s does not exist (no .nal/.nsq/.nin)" % db, 2)
manifest = ""
for cand in (db + ".members.tsv", os.path.join(os.path.dirname(db), "refdb_genomes.tsv")):
    if os.path.isfile(cand):
        manifest = cand
        break
in_db, digest = "unknown", "external:" + db
if manifest:
    with open(manifest, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    members = mio.read_tsv(manifest)
    if "accession" not in members.columns:
        fail("reference DB manifest %s lacks an accession column" % manifest, 2)
    accs = set(members["accession"].map(mio.norm_acc))
    in_db = "yes" if gid in accs else "no"
    if n_refs == "":
        n_refs = len(accs - {gid})
env.update(db=db, db_source=db_source, db_manifest=manifest, db_digest=digest, in_db=in_db)

tiger_bin = os.environ.get("TIGER_BIN_RESOLVED", "")
tmanifest = os.path.join(os.path.dirname(bindir), "patches", "tiger", "MANIFEST.tsv")
tiger_code = "custom:" + tiger_bin
if os.path.realpath(tiger_bin) == os.path.realpath(os.path.join(os.path.dirname(bindir), "TIGER", "bin")) \
        and os.path.isfile(tmanifest):
    with open(tmanifest, "rb") as fh:
        tiger_code = "manifest:" + hashlib.sha256(fh.read()).hexdigest()

params = [("input", os.path.abspath(fna)), ("input_sha256", env["input_sha256"]),
          ("tax", os.environ.get("TAX", "A")), ("nickname", env["nickname"]), ("tiger_mode", mode),
          ("resolve_logic", os.environ.get("RESOLVE_LOGIC", "lenient")),
          ("leave_one_out", os.environ.get("LEAVE_ONE_OUT", "0")), ("refdb_digest", digest),
          ("assembly_info_digest", info_digest), ("tiger_code", tiger_code),
          ("perl_hash_seed", os.environ.get("PERL_HASH_SEED", "")),
          ("perl_perturb_keys", os.environ.get("PERL_PERTURB_KEYS", ""))]
with open(os.path.join(prep, "params.tsv"), "w") as fh:
    fh.write("key\tvalue\n" + "".join("%s\t%s\n" % kv for kv in params))
with open(os.path.join(prep, "reference_db.tsv"), "w") as fh:
    fh.write("key\tvalue\n")
    for k, v in (("db_source", db_source), ("db_prefix", db), ("db_level", level), ("db_taxon", taxon),
                 ("n_ref_genomes", n_refs), ("db_manifest", manifest or "none"), ("query_in_db", in_db)):
        fh.write("%s\t%s\n" % (k, v))
emit()
PY
}

# read prep.env into P_* variables (no eval)
read_prep_env() {
  local k v
  P_gid=""; P_nickname=""; P_error=""; P_tiger_mode=""; P_mode_reason=""; P_complete=0; P_circle_file=""
  P_replicons_file=""; P_db=""; P_db_source=""; P_in_db="unknown"; P_n_contigs=""; P_total_bp=""; P_n50_bp=""
  P_info_rows=0; P_db_manifest=""
  [ -f "$1" ] || return 0
  while IFS='=' read -r k v; do
    case "$k" in
      gid|nickname|error|tiger_mode|mode_reason|complete|circle_file|replicons_file|db|db_source|in_db|n_contigs|\
total_bp|n50_bp|info_rows|db_manifest) printf -v "P_$k" '%s' "$v" ;;
    esac
  done < "$1"
}

# ------------------------------------------------------------------ --check mode
if [ "${1:-}" = "--check" ]; then
  shift
  [ $# -ge 1 ] || usage_error "--check needs at least one genome file"
  rc_all=0
  printf 'input\tgid\tn_contigs\ttotal_bp\tn50_bp\ttiger_mode\tmode_reason\tcomplete\tinfo_rows\terror\n'
  for g in "$@"; do
    tmpd="$(mktemp -d "${TMPDIR:-/tmp}/mi_check.XXXXXX")" || exit 1
    prepare "$g" "$tmpd" 1 2>/dev/null; prc=$?
    read_prep_env "$tmpd/prep.env"
    [ "$prc" -eq 0 ] || { rc_all=1; [ -n "$P_error" ] || P_error="validation failed (exit $prc)"; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$g" "$P_gid" "$P_n_contigs" "$P_total_bp" "$P_n50_bp" \
      "$P_tiger_mode" "$P_mode_reason" "$P_complete" "$P_info_rows" "$P_error"
    rm -rf -- "$tmpd"
  done
  exit "$rc_all"
fi

# ------------------------------------------------------------------ arguments and environment
[ $# -eq 1 ] || usage_error "usage: run_one_genome.sh GENOME.fna[.gz]   or   run_one_genome.sh --check GENOME..."
fna_in="$1"
[ -n "${OUTBASE:-}" ] || usage_error "OUTBASE is not set"
[ -f "$fna_in" ] && [ -r "$fna_in" ] || usage_error "genome file not found or unreadable: $fna_in"
mkdir -p "$OUTBASE" || { echo "run_one_genome.sh: cannot create OUTBASE $OUTBASE" >&2; exit 1; }
OUTBASE="$(cd "$OUTBASE" && pwd)"                                        # L10: absolute paths only
fna="$(cd "$(dirname "$fna_in")" && pwd)/$(basename "$fna_in")"
TAX="${TAX:-A}";      case "$TAX" in A|B|M|G) ;; *) usage_error "TAX must be A, B, M or G (got '$TAX')";; esac
CPU="${CPU:-1}";      [[ "$CPU" =~ ^[1-9][0-9]*$ ]] || usage_error "CPU must be a positive integer (got '$CPU')"
LOO="${LEAVE_ONE_OUT:-0}"; case "$LOO" in 0|1) ;; *) usage_error "LEAVE_ONE_OUT must be 0 or 1";; esac
TIGER_MODE="${TIGER_MODE:-auto}"
case "$TIGER_MODE" in auto|intact|circleOrigin|cross) ;; *) usage_error "TIGER_MODE must be auto|intact|circleOrigin|cross";; esac
RESOLVE_LOGIC="${RESOLVE_LOGIC:-lenient}"
case "$RESOLVE_LOGIC" in lenient|strict) ;; *) usage_error "RESOLVE_LOGIC must be lenient or strict";; esac
abspath() { case "$1" in /*) printf '%s' "$1";; *) printf '%s/%s' "$(pwd)" "$1";; esac; }
if [ -n "${ASSEMBLY_INFO:-}" ]; then
  [ -f "$ASSEMBLY_INFO" ] || usage_error "ASSEMBLY_INFO not found: $ASSEMBLY_INFO"
  ASSEMBLY_INFO="$(abspath "$ASSEMBLY_INFO")"
fi
[ -n "${GENOME_TO_DB:-}" ] && GENOME_TO_DB="$(abspath "$GENOME_TO_DB")"
[ -n "${TIGER_DB:-}" ] && TIGER_DB="$(abspath "$TIGER_DB")"
TIGER_BIN="${TIGER_BIN:-$REPO/TIGER/bin}"
for f in islander.pl tiger.pl resolve3.pl typing.pl; do
  [ -f "$TIGER_BIN/$f" ] || usage_error "TIGER not found in $TIGER_BIN (no $f; set TIGER_BIN)"
done
TIGER_BIN="$(cd "$TIGER_BIN" && pwd)"
export PATH="$TIGER_BIN:$PATH" TAX LEAVE_ONE_OUT="$LOO" TIGER_MODE RESOLVE_LOGIC ASSEMBLY_INFO="${ASSEMBLY_INFO:-}" \
       GENOME_TO_DB="${GENOME_TO_DB:-}" TIGER_DB="${TIGER_DB:-}" TIGER_BIN_RESOLVED="$TIGER_BIN"
commit="${MI_PIPELINE_COMMIT:-}"
[ -n "$commit" ] || commit="$(git -C "$REPO" rev-parse HEAD 2>/dev/null || true)"
[ -n "$commit" ] || commit=unknown

# per-genome state (contract 2.1); NA = not run, which never counts as success (L10)
rc_islander=NA; rc_tiger=NA; rc_resolve=NA; rc_typing=NA; n_islands=NA; outcome=failed; reason=""

prep="$(mktemp -d "$OUTBASE/.prep.XXXXXX")" || { echo "run_one_genome.sh: cannot create a temporary directory in $OUTBASE" >&2; exit 1; }
cleanup() {
  if [ -n "${prep:-}" ] && [ -d "$prep" ]; then rm -rf -- "$prep"; fi
  if [ -n "${par_tmp:-}" ] && [ -d "$par_tmp" ]; then rm -rf -- "$par_tmp"; fi
}
trap cleanup EXIT
# GNU parallel's files (meth_islands patch 22): prokka, which TIGER's tater.pl runs in the islander, tiger and typing
# steps, calls GNU parallel, and GNU parallel keeps per-host files under $HOME/.parallel unless PARALLEL_HOME names
# another directory. That is a write outside OUTBASE, into a home directory that on morty was at its file-count quota
# during the GTDB r232 archaea run (a file under ~/.parallel changed during that run). Default: a temporary directory
# of this run under OUTBASE (.parallel.XXXXXX), removed on exit, so genomes that run at the same time share nothing.
# A PARALLEL_HOME set by the caller wins and is left in place.
par_tmp=""
if [ -z "${PARALLEL_HOME:-}" ]; then
  par_tmp="$(mktemp -d "$OUTBASE/.parallel.XXXXXX")" || { echo "run_one_genome.sh: cannot create a temporary directory in $OUTBASE" >&2; exit 1; }
  PARALLEL_HOME="$par_tmp"
fi
export PARALLEL_HOME
prepare "$fna" "$prep" 0; prep_rc=$?
read_prep_env "$prep/prep.env"
if [ "$prep_rc" -eq 2 ]; then   # configuration error: leave OUTBASE untouched
  echo "run_one_genome.sh: configuration error for $fna: ${P_error:-prepare step failed}" >&2
  exit 2
fi
if [ -z "$P_gid" ]; then
  echo "[FAIL] $fna: cannot derive a genome id: ${P_error:-prepare step failed}" >&2
  exit 1
fi
gid="$P_gid"; wd="$OUTBASE/$gid"; log="$wd/run.log"

write_status() {   # contract 2.1: written atomically, last
  local tmp="$wd/.status.tsv.tmp"
  {
    printf 'key\tvalue\n'
    printf 'gid\t%s\n' "$gid"
    printf 'input\t%s\n' "$fna"
    printf 'tax\t%s\n' "$TAX"
    printf 'nickname\t%s\n' "$P_nickname"
    printf 'tiger_mode\t%s\n' "${P_tiger_mode:-NA}"
    printf 'rc_islander\t%s\n' "$rc_islander"
    printf 'rc_tiger\t%s\n' "$rc_tiger"
    printf 'rc_resolve\t%s\n' "$rc_resolve"
    printf 'rc_typing\t%s\n' "$rc_typing"
    printf 'n_islands\t%s\n' "$n_islands"
    printf 'outcome\t%s\n' "$outcome"
    printf 'finished_at\t%s\n' "$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
    printf 'pipeline_commit\t%s\n' "$commit"
  } > "$tmp" && mv -f -- "$tmp" "$wd/status.tsv"
}
log() { printf '%s\n' "$*" >> "$log"; }
finish() {   # finish -> status.tsv, summary line, exit status
  log "=== $gid  done $(date)  (rc islander=$rc_islander tiger=$rc_tiger resolve=$rc_resolve typing=$rc_typing) outcome=$outcome${reason:+ ($reason)} ==="
  write_status || { echo "[FAIL] $gid: cannot write $wd/status.tsv" >&2; exit 1; }
  if [ "$outcome" = ok ] || [ "$outcome" = no_islands ]; then
    echo "[done] $gid: $outcome (n_islands=$n_islands, tiger_mode=$P_tiger_mode)"
    exit 0
  fi
  echo "[FAIL] $gid: ${reason:-tool error} (islander=$rc_islander tiger=$rc_tiger resolve=$rc_resolve typing=$rc_typing); see $log" >&2
  exit 1
}
fail() { reason="$*"; outcome=failed; finish; }
rows() { [ -f "$1" ] && awk -F'\t' 'NF >= 9 && $0 !~ /^#/' "$1" | wc -l | tr -d ' ' || echo 0; }

# ------------------------------------------------------------------ restart: skip only a finished, identical run
if [ "$prep_rc" -eq 0 ] && [ -f "$wd/status.tsv" ]; then
  prev="$(awk -F'\t' '$1=="outcome"{print $2}' "$wd/status.tsv")"
  if [ "$prev" = ok ] || [ "$prev" = no_islands ]; then
    if [ -f "$wd/params.tsv" ] && cmp -s "$wd/params.tsv" "$prep/params.tsv"; then
      echo "[skip] $gid: finished earlier (outcome $prev)"
      exit 0
    fi
    echo "[rerun] $gid: finished earlier ($prev) with different inputs or parameters:" >&2
    diff "$wd/params.tsv" "$prep/params.tsv" 2>/dev/null | sed -n 's/^[<>] /    /p' >&2
  fi
fi

# ------------------------------------------------------------------ fresh working directory
# TIGER skips any step whose product exists, so partial results of an earlier run must never be reused.
if [ -e "$wd" ] || [ -L "$wd" ]; then rm -rf -- "$wd" || { echo "[FAIL] $gid: cannot remove old $wd" >&2; exit 1; }; fi
mv -- "$prep" "$wd" || { echo "[FAIL] $gid: cannot create $wd" >&2; exit 1; }
prep=""
cd "$wd" || exit 1
: > "$log" || { echo "[FAIL] $gid: cannot write $log" >&2; exit 1; }
log "=== $gid  start $(date)  input=$fna  tax=$TAX  tiger_mode=$P_tiger_mode ($P_mode_reason)  resolve=$RESOLVE_LOGIC ==="
[ "$prep_rc" -eq 0 ] || fail "input validation: ${P_error:-prepare step failed}"
[ "${P_info_rows:-0}" -gt 0 ] || [ -z "${ASSEMBLY_INFO:-}" ] || log "NOTE: --assembly-info has no rows for $gid; mode chosen from contiguity"

# ------------------------------------------------------------------ reference DB and leave-one-out (L04)
refdb="$P_db"
log "reference DB: $P_db ($P_db_source; manifest ${P_db_manifest:-none}; query member: $P_in_db)"
if [ "$LOO" = 1 ]; then
  blastdbcmd -db "$P_db" -entry all -outfmt '%a' > db.sids 2>> "$log" || fail "blastdbcmd cannot list $P_db"
  if [ -n "$P_db_manifest" ]; then qfile=query.sids; else qfile=query.raw.sids; fi   # pipeline DBs: <gid>__<contig>
  LC_ALL=C sort -u db.sids -o db.sids && LC_ALL=C sort -u "$qfile" -o "$qfile" || fail "sort failed"
  LC_ALL=C comm -12 db.sids "$qfile" > loo.removed
  LC_ALL=C comm -23 db.sids "$qfile" > loo.sids
  n_db=$(wc -l < db.sids | tr -d ' '); n_rm=$(wc -l < loo.removed | tr -d ' '); n_keep=$(wc -l < loo.sids | tr -d ' ')
  if [ "$n_rm" -eq 0 ]; then
    if [ "$P_in_db" = no ]; then
      log "leave-one-out: $gid is not a member of $P_db (manifest); nothing to remove"
    else
      fail "leave-one-out requested but none of the $P_n_contigs sequences of $gid is in $P_db (set LEAVE_ONE_OUT=0 if this DB does not contain the genome)"
    fi
  elif [ "$n_rm" -ne "$P_n_contigs" ]; then
    fail "leave-one-out: only $n_rm of the $P_n_contigs sequences of $gid are in $P_db (DB built from another version of the genome?)"
  elif [ "$n_keep" -eq 0 ]; then
    fail "leave-one-out would leave $P_db empty (it contains only $gid)"
  else
    { blastdb_aliastool -seqid_file_in loo.sids -seqid_file_out loo.bsl &&
      blastdb_aliastool -db "$P_db" -dbtype nucl -seqidlist loo.bsl -out "$wd/loo_db" -title "loo_$gid"; } >> "$log" 2>&1 \
      || fail "blastdb_aliastool could not build the leave-one-out alias of $P_db"
    blastdbcmd -db "$wd/loo_db" -entry all -outfmt '%a' 2>> "$log" | LC_ALL=C sort -u > loo.check
    n_alias=$(wc -l < loo.check | tr -d ' ')
    n_self=$(LC_ALL=C comm -12 loo.check loo.removed | wc -l | tr -d ' ')
    [ "$n_alias" -eq "$n_keep" ] && [ "$n_self" -eq 0 ] \
      || fail "leave-one-out alias has $n_alias sequences (expected $n_keep) and $n_self of $gid's own"
    refdb="$wd/loo_db"
    log "leave-one-out: removed $n_rm of $n_db reference sequences; $n_keep remain"
  fi
  printf 'n_db_sequences\t%s\nn_loo_removed\t%s\nrefdb_used\t%s\n' "$n_db" "$n_rm" "$refdb" >> reference_db.tsv
else
  printf 'n_db_sequences\tNA\nn_loo_removed\t0\nrefdb_used\t%s\n' "$refdb" >> reference_db.tsv
fi

# ------------------------------------------------------------------ Islander (own directory, CC-06)
mkdir -p islander && ln -s ../genome.fa islander/genome.fa || fail "cannot set up islander/"
[ -n "$P_replicons_file" ] && { cp genome.replicons islander/genome.replicons || fail "cannot copy genome.replicons"; }
# circularity for both callers (L06, CC-06): the per-contig file when known, linear contigs for a multi-contig
# assembly without evidence (island_finder.pl crosses the ends of circular sequences only), else circular
if [ -n "$P_circle_file" ]; then
  cp genome.circle islander/genome.circle || fail "cannot copy genome.circle"; circle=genome.circle
elif [ "${P_n_contigs:-1}" -gt 1 ]; then circle=L
else circle=C; fi
isl_opts=(-verbose -tax "$TAX" -cpu "$CPU" -nickname "$P_nickname" -circle "$circle")
[ "$P_complete" = 1 ] && isl_opts+=(-complete)
log "--- islander --- (in islander/) islander.pl ${isl_opts[*]} genome.fa"
( cd islander && perl "$TIGER_BIN/islander.pl" "${isl_opts[@]}" genome.fa ) >> "$log" 2>&1
rc_islander=$?
[ "$rc_islander" -eq 0 ] || fail "islander.pl exited $rc_islander"
[ -f islander/islander.gff ] || fail "islander.pl exited 0 but wrote no islander/islander.gff"

# ------------------------------------------------------------------ TIGER (genome directory)
tig_opts=(-verbose -tax "$TAX" -cpu "$CPU" -nickname "$P_nickname" -db "$refdb" -fasta genome.fa -cross "$P_tiger_mode")
[ "$P_tiger_mode" = intact ] && tig_opts+=(-circle "$circle")   # cross forces linear, circleOrigin circular
[ "$P_complete" = 1 ] && tig_opts+=(-complete)
log "--- tiger --- tiger.pl ${tig_opts[*]}"
perl "$TIGER_BIN/tiger.pl" "${tig_opts[@]}" > tiger.log 2>&1
rc_tiger=$?
cat tiger.log >> "$log"
[ "$rc_tiger" -eq 0 ] || fail "tiger.pl exited $rc_tiger"
if [ -f genome.island.merge.gff ]; then
  tiger_calls=genome.island.merge.gff
elif grep -q '^No integrases found in genome' tiger.log; then
  : > tiger_no_integrases.gff; tiger_calls=tiger_no_integrases.gff
  log "TIGER: no integrases found in the genome, so no TIGER calls"
else
  fail "tiger.pl exited 0 but wrote no genome.island.merge.gff"
fi
log "calls: Islander $(rows islander/islander.gff), TIGER $(rows "$tiger_calls")"

# ------------------------------------------------------------------ resolve3 + typing (always, also for 0 calls)
log "--- resolve3 --- resolve3.pl mixed $RESOLVE_LOGIC genome $tiger_calls islander/islander.gff"
perl "$TIGER_BIN/resolve3.pl" mixed "$RESOLVE_LOGIC" genome "$tiger_calls" islander/islander.gff >> "$log" 2>&1
rc_resolve=$?
[ "$rc_resolve" -eq 0 ] || fail "resolve3.pl exited $rc_resolve"
[ -f resolve3.gff ] || fail "resolve3.pl exited 0 but wrote no resolve3.gff"
# meth_islands patch 17: resolve3.pl can write an island without a sequence name (GCA_030607735.1); it cannot be
# extracted or typed, so such rows (only) are removed before typing and listed in resolve3_dropped.tsv.
python3 "$HERE/drop_unplaced_islands.py" resolve3.gff >> "$log" 2>&1 \
  || fail "drop_unplaced_islands.py failed on resolve3.gff"
# meth_islands patch 16: resolve3.pl rebuilds island IDs from TIGER's short name, so two non-overlapping calls that
# TIGER named X and X.2 both leave it as X and typing.pl cannot match their phage/ICE results (GCA_003151535.1).
# Only repeated IDs are renamed (to the ID of the TIGER call with the same coord, else X.K); resolve3.raw.gff keeps
# resolve3.pl's output and resolve3_renamed.tsv lists the renames. A genome without repeated IDs runs as before.
python3 "$HERE/dedup_island_ids.py" resolve3.gff "$tiger_calls" >> "$log" 2>&1 \
  || fail "dedup_island_ids.py failed on resolve3.gff"
log "--- typing --- typing.pl resolve3.gff"
perl "$TIGER_BIN/typing.pl" resolve3.gff >> "$log" 2>&1
rc_typing=$?
[ "$rc_typing" -eq 0 ] || fail "typing.pl exited $rc_typing"
[ -f islesFinal.gff ] || fail "typing.pl exited 0 but wrote no islesFinal.gff"
n_res="$(rows resolve3.gff)"; n_islands="$(rows islesFinal.gff)"
[ "$n_res" -eq "$n_islands" ] || { n_islands=NA; fail "islesFinal.gff has $(rows islesFinal.gff) rows but resolve3.gff has $n_res (CC-37)"; }
if [ "$n_islands" -gt 0 ]; then outcome=ok; else outcome=no_islands; fi
finish
