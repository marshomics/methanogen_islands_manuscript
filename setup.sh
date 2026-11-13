#!/usr/bin/env bash
# =============================================================================
# setup.sh -- installer and verifier for the TIGER2/Islander island pipeline.
#
#   bash setup.sh                     create/update the conda env, install + patch TIGER, fetch TIGER db and
#                                     Pfam-A, patch prokka's BioPerl check, verify tools and Perl scripts
#   bash setup.sh --check             verify an existing installation only (no installs, no downloads)
#   bash setup.sh --tiger-state DIR   print the state of the TIGER tree in DIR (last line):
#                                     patched | release4 | release3 | release2 | release1 | baseline | pristine |
#                                     unknown (...) | absent
#   bash setup.sh --patch-tiger DIR   bring a pristine, baseline or release1..release4 TIGER tree in DIR
#                                     to the patched state
#   bash setup.sh --db-state DIR      'ok' when DIR/db has every upstream db/ file (sizes per DB_MANIFEST.tsv)
#                                     and an HMMER3 Pfam-A.hmm, else the problems (last line)
#
# TIGER is pinned to upstream commit patches/tiger/UPSTREAM.tsv:commit (CC-03). The pipeline's TIGER is that
# commit plus the ordered patch series patches/tiger/NN-*.patch (resolve3.pl is restored by patch 01 from the
# last upstream commit that had it). Tree states are recognised by git blob hashes (patches/tiger/MANIFEST.tsv):
#   pristine  upstream commit as cloned          -> all patches are applied
#   baseline  upstream + patches 01-04 (the tree the pre-October setup.sh produced) -> patches 05.. are applied
#   release1  upstream + patches 01-12 (the tracked tree of the release before the follow-up patches, 7e7c0d2)
#             -> patches 13.. are applied
#   release2  upstream + patches 01-14 (the tracked tree of 7b9737f, before patch 15) -> patches 15.. are applied
#   release3  upstream + patches 01-15 (the tracked tree of 979de01 to 3bb3b5e, the GTDB r232 archaea run)
#             -> patches 19.. are applied (numbers 16-18 are pipeline patches outside TIGER)
#   release4  upstream + patches 01-21 (the tracked tree of 5c04581 to 06a51ee) -> patches 23.. are applied
#             (number 22 is a pipeline patch outside TIGER)
#   patched   upstream + all patches (the tracked TIGER/ tree) -> nothing to do
# Anything else is refused: a patch is never applied to an unrecognised tree. Idempotent.
# Env (optional): ENV_NAME (tiger_islander), TIGER_DIR (<repo>/TIGER), PFAM_VER (25.0), TIGER_URL.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PDIR="$HERE/patches/tiger"
ENV_NAME="${ENV_NAME:-tiger_islander}"
TIGER_DIR="${TIGER_DIR:-$HERE/TIGER}"
upstream_value() { awk -F'\t' -v k="$1" '$1==k{print $2}' "$PDIR/UPSTREAM.tsv"; }
TIGER_URL="${TIGER_URL:-$(upstream_value url)}"
TIGER_COMMIT="$(upstream_value commit)"
BASELINE_LAST="$(upstream_value baseline_last_patch)"
RELEASE1_LAST="$(upstream_value release1_last_patch)"
RELEASE2_LAST="$(upstream_value release2_last_patch)"
RELEASE3_LAST="$(upstream_value release3_last_patch)"
RELEASE4_LAST="$(upstream_value release4_last_patch)"
PFAM_VER="${PFAM_VER:-$(upstream_value pfam_release)}"

say() { printf '\n==> %s\n' "$*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

# ----------------------------------------------------------------- TIGER tree state (git blob hashes)
tiger_state() {  # tiger_state DIR -> prints one line
  local dir="$1"
  [ -d "$dir/bin" ] || { echo "absent"; return 0; }
  python3 - "$dir" "$PDIR/MANIFEST.tsv" <<'PY'
import hashlib, os, sys
d, manifest = sys.argv[1], sys.argv[2]
rows = [l.rstrip("\n").split("\t") for l in open(manifest)][1:]
def blob(p):
    if not os.path.isfile(p):
        return "-"
    b = open(p, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()
have = {r[0]: blob(os.path.join(d, r[0])) for r in rows}
for name, col in (("patched", 3), ("release4", 8), ("release3", 7), ("release2", 6), ("release1", 5), ("baseline", 2),
                  ("pristine", 1)):
    if all(len(r) > col and have[r[0]] == r[col] for r in rows):
        print(name)
        sys.exit(0)
diff = [r[0] for r in rows if have[r[0]] not in (r[1], r[2], r[3]) + tuple(r[5:9])]
mixed = [r[0] for r in rows if r[0] not in diff]
print("unknown (%d file(s) match no known state: %s; %d match some state)"
      % (len(diff), ", ".join(diff[:6]) + (" ..." if len(diff) > 6 else ""), len(mixed)))
PY
}

patch_tiger() {  # patch_tiger DIR : pristine/baseline/release1..release4 -> patched, refuse anything else
  local dir="$1" state first p n
  command -v patch >/dev/null 2>&1 || die "'patch' is not on PATH"
  state="$(tiger_state "$dir")"
  case "$state" in
    patched)  echo "    TIGER in $dir is already patched (upstream ${TIGER_COMMIT:0:7} + all patches)"; chmod_tiger "$dir"; return 0;;
    release4) first=$((10#$RELEASE4_LAST + 1));;
    release3) first=$((10#$RELEASE3_LAST + 1));;
    release2) first=$((10#$RELEASE2_LAST + 1));;
    release1) first=$((10#$RELEASE1_LAST + 1));;
    baseline) first=$((10#$BASELINE_LAST + 1));;
    pristine) first=1;;
    *) die "TIGER in $dir is $state; refusing to patch an unrecognised tree (expected upstream ${TIGER_COMMIT:0:7})";;
  esac
  echo "    TIGER in $dir is $state; applying patches from $(printf '%02d' "$first")"
  for p in "$PDIR"/[0-9][0-9]-*.patch; do
    n=$((10#$(basename "$p" | cut -c1-2)))
    [ "$n" -ge "$first" ] || continue
    patch -d "$dir" -p1 -F 0 -s -f --dry-run < "$p" >/dev/null 2>&1 \
      || die "patch $(basename "$p") does not apply cleanly to $dir (it was $state before patching started)"
    patch -d "$dir" -p1 -F 0 -s -f < "$p" || die "patch $(basename "$p") failed on $dir"
    echo "    applied $(basename "$p")"
  done
  ! ls "$dir"/bin/*.rej >/dev/null 2>&1 || die "patch left rejected hunks in $dir/bin (*.rej)"
  state="$(tiger_state "$dir")"
  [ "$state" = patched ] || die "after patching, TIGER in $dir is '$state' instead of 'patched'"
  chmod_tiger "$dir"
  echo "    TIGER in $dir is now patched"
}
chmod_tiger() { chmod +x "$1"/bin/*.pl "$1"/bin/hmmsearch "$1"/bin/aragorn1.1 "$1"/bin/aragorn1.2.40 2>/dev/null || true; }

fetch_upstream() {  # fetch_upstream DEST : clone the pinned commit (DEST/.git kept as provenance)
  command -v git >/dev/null 2>&1 || die "git is needed to fetch TIGER"
  git clone --quiet "$TIGER_URL" "$1" || die "cannot clone $TIGER_URL"
  git -C "$1" checkout --quiet "$TIGER_COMMIT" || die "cannot check out TIGER commit $TIGER_COMMIT"
  [ "$(git -C "$1" rev-parse HEAD)" = "$TIGER_COMMIT" ] || die "TIGER clone is not at $TIGER_COMMIT"
}

db_state() {  # db_state DIR [full] -> 'ok' or problems; checks the upstream db/ files (+ hashes with 'full')
  python3 - "$1/db" "$PDIR/DB_MANIFEST.tsv" "${2:-quick}" <<'PY'
import hashlib, os, sys
d, manifest, mode = sys.argv[1], sys.argv[2], sys.argv[3]
bad = []
for path, blob, size in (l.rstrip("\n").split("\t") for l in list(open(manifest))[1:]):
    p = os.path.join(d, path[len("db/"):])
    if not os.path.isfile(p):
        bad.append("missing " + path); continue
    if os.path.getsize(p) != int(size):
        bad.append("size differs " + path); continue
    if mode == "full":
        h = hashlib.sha1(b"blob %d\0" % os.path.getsize(p))
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != blob:
            bad.append("content differs " + path)
print("ok" if not bad else "; ".join(bad[:8]) + (" ..." if len(bad) > 8 else ""))
PY
}
pfam_state() {  # pfam_state DIR -> ok | problem
  local f="$1/db/Pfam-A.hmm"
  if [ ! -s "$f" ]; then echo "missing db/Pfam-A.hmm"; elif head -c 6 "$f" | grep -q '^HMMER3'; then echo ok
  else echo "db/Pfam-A.hmm is not an HMMER3 file"; fi
}

# ----------------------------------------------------------------- verification (tools, modules, scripts)
TIGER_SCRIPTS="islander.pl tiger.pl tater.pl tfind.pl trna.pl tmrna.pl rfind.pl rfam.pl introns.pl integrase_finder.pl
 dom_to_gff.pl dnaStats.pl island_finder.pl tigercore.pl merge.pl resolve3.pl typing.pl gff2fa.pl makejobs.pl phage.pl
 ice.pl collectSeq.pl relAbun.pl splitFa.pl"
verify_install() {  # runs inside the environment
  local miss="" t m d
  for t in perl python3 prokka tRNAscan-SE cmscan cmsearch bedtools intersectBed blastn makeblastdb blastdbcmd \
           blastdb_aliastool pfscan barrnap patch; do
    command -v "$t" >/dev/null 2>&1 || miss="$miss $t"
  done
  if command -v prokka >/dev/null 2>&1; then
    for d in $(prokka --depends </dev/null 2>&1 | awk '/compulsory/ {print $1}'); do
      command -v "$d" >/dev/null 2>&1 || miss="$miss $d(prokka)"
    done
    for m in $(sed -n 's/^use \(Bio::[A-Za-z0-9:]*\).*/\1/p' "$(command -v prokka)" | sort -u); do
      perl -M"$m" -e 1 2>/dev/null || miss="$miss perl:$m"
    done
    prokka --version >/dev/null 2>&1 || miss="$miss prokka(does-not-start)"
  fi
  for m in IPC::Run3 List::MoreUtils List::Util Getopt::Long File::Spec POSIX Cwd; do
    perl -M"$m" -e 1 2>/dev/null || miss="$miss perl:$m"
  done
  python3 -c 'import pandas, numpy, scipy, statsmodels, matplotlib' 2>/dev/null || miss="$miss python:pandas/numpy/scipy/statsmodels/matplotlib"
  for t in hmmsearch aragorn1.1 aragorn1.2.40; do [ -x "$TIGER_DIR/bin/$t" ] || miss="$miss TIGER/bin/$t"; done
  "$TIGER_DIR/bin/hmmsearch" -h 2>&1 </dev/null | grep -q HMMER || miss="$miss TIGER/bin/hmmsearch(does-not-run)"
  "$TIGER_DIR/bin/aragorn1.2.40" -h 2>&1 </dev/null | grep -qi aragorn || miss="$miss TIGER/bin/aragorn1.2.40(does-not-run)"
  for s in $TIGER_SCRIPTS; do      # CC-04: compile-check every TIGER script the pipeline runs
    perl -c "$TIGER_DIR/bin/$s" >/dev/null 2>&1 || miss="$miss perl-compile:$s"
  done
  [ -z "$miss" ] || die "missing or broken:$miss"
  echo "    prokka:      $(prokka --version 2>&1 | tail -n 1)"
  echo "    tRNAscan-SE: $(tRNAscan-SE -h 2>&1 | grep -m1 -i 'tRNAscan-SE [0-9]' || true)"
  echo "    BLAST+:      $(blastn -version 2>&1 | head -n 1)"
  echo "    pfscan:      $(pfscan -h 2>&1 </dev/null | grep -m1 -i pfscan || true)"
  echo "    TIGER hmmsearch: $("$TIGER_DIR/bin/hmmsearch" -h 2>&1 | grep -m1 HMMER)"
  echo "    TIGER:       $(tiger_state "$TIGER_DIR") (upstream $TIGER_COMMIT); db: $(db_state "$TIGER_DIR"); Pfam: $(pfam_state "$TIGER_DIR")"
  echo "    all $(echo $TIGER_SCRIPTS | wc -w | tr -d ' ') TIGER scripts compile; perl modules IPC::Run3, List::MoreUtils and prokka's BioPerl modules load"
}

# ----------------------------------------------------------------- sub-commands
case "${1:-}" in
  --tiger-state) [ -n "${2:-}" ] || die "--tiger-state DIR"; tiger_state "$2"; exit 0;;
  --patch-tiger) [ -n "${2:-}" ] || die "--patch-tiger DIR"; patch_tiger "$2"; exit 0;;
  --db-state)    [ -n "${2:-}" ] || die "--db-state DIR"
                 d="$(db_state "$2")"; f="$(pfam_state "$2")"
                 if [ "$d" = ok ] && [ "$f" = ok ]; then echo ok; else echo "$( [ "$d" = ok ] || echo "$d; ")$( [ "$f" = ok ] || echo "$f")"; fi
                 exit 0;;
  --check)
    s="$(tiger_state "$TIGER_DIR")"; [ "$s" = patched ] || die "TIGER in $TIGER_DIR is $s (run bash setup.sh)"
    d="$(db_state "$TIGER_DIR")"; [ "$d" = ok ] || die "TIGER db: $d (run bash setup.sh)"
    d="$(pfam_state "$TIGER_DIR")"; [ "$d" = ok ] || die "TIGER db: $d (run bash setup.sh)"
    verify_install; echo "SETUP_CHECK_OK"; exit 0;;
  "") ;;
  -h|--help) sed -n '2,24p' "$0"; exit 0;;
  *) die "unknown option $1 (see bash setup.sh --help)";;
esac

# ----------------------------------------------------------------- full install
if command -v mamba >/dev/null 2>&1; then SOLVER=mamba; elif command -v conda >/dev/null 2>&1; then SOLVER=conda; else die "need conda or mamba on PATH"; fi
say "1/6  conda env '$ENV_NAME' from environment.yml (channels conda-forge + bioconda only)"
if "$SOLVER" env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  "$SOLVER" env update -n "$ENV_NAME" -f "$HERE/environment.yml"
else
  "$SOLVER" env create -n "$ENV_NAME" -f "$HERE/environment.yml"
fi
run() { conda run --no-capture-output -n "$ENV_NAME" "$@"; }

say "2/6  TIGER code: upstream $TIGER_COMMIT + patches/tiger"
if [ ! -f "$TIGER_DIR/bin/tiger.pl" ]; then
  tmp="$(mktemp -d "${TMPDIR:-/tmp}/tiger_clone.XXXXXX")"
  fetch_upstream "$tmp/TIGER"
  mkdir -p "$TIGER_DIR"
  (cd "$tmp/TIGER" && tar cf - --exclude=.git .) | (cd "$TIGER_DIR" && tar xf -)
  mv "$tmp/TIGER/.git" "$TIGER_DIR/.git_upstream"
  rm -rf "$tmp"
fi
patch_tiger "$TIGER_DIR"

say "3/6  TIGER reference data (db/) of the pinned commit"
if [ "$(db_state "$TIGER_DIR")" != ok ]; then
  tmp="$(mktemp -d "${TMPDIR:-/tmp}/tiger_db.XXXXXX")"
  fetch_upstream "$tmp/TIGER"
  mkdir -p "$TIGER_DIR/db"
  (cd "$tmp/TIGER/db" && tar cf - .) | (cd "$TIGER_DIR/db" && tar xf -)
  rm -rf "$tmp"
fi

say "4/6  Pfam-A v$PFAM_VER -> $TIGER_DIR/db/Pfam-A.hmm"
if [ ! -s "$TIGER_DIR/db/Pfam-A.hmm" ]; then
  run wget -q -O "$TIGER_DIR/db/Pfam-A.hmm.gz" "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam${PFAM_VER}/Pfam-A.hmm.gz" \
    || die "Pfam download failed"
  gunzip -f "$TIGER_DIR/db/Pfam-A.hmm.gz"
fi
d="$(db_state "$TIGER_DIR" full)"; [ "$d" = ok ] || die "TIGER db after setup: $d"
d="$(pfam_state "$TIGER_DIR")"; [ "$d" = ok ] || die "TIGER db after setup: $d"
echo "    db/ matches the pinned upstream commit (blob hashes verified); Pfam-A.hmm is an HMMER3 file"

say "5/6  prokka BioPerl version check (string '1.7.8' is not numeric; comment out the comparison)"
PROKKA_PATH="$(run bash -c 'command -v prokka' 2>/dev/null | tr -d '\r' || true)"
if [ -n "$PROKKA_PATH" ] && [ -f "$PROKKA_PATH" ]; then
  run perl -i -pe 's/^(\s*)(err\(.*\$bpver\s*<\s*\$minbpver.*)$/$1#$2/' "$PROKKA_PATH"
  grep -q '^[[:space:]]*err(.*\$bpver[[:space:]]*<[[:space:]]*\$minbpver' "$PROKKA_PATH" && die "could not patch $PROKKA_PATH"
  echo "    $PROKKA_PATH: BioPerl version comparison disabled"
fi

say "6/6  verifying tools, Perl modules and every TIGER script"
run env TIGER_DIR="$TIGER_DIR" bash "$0" --check

cat <<EOF

  Conda env : $ENV_NAME
  TIGER     : $TIGER_DIR (upstream $TIGER_COMMIT + patches/tiger)

  Next:
    conda activate $ENV_NAME
    bash run_pipeline.sh -i /path/to/genome_assemblies -o /path/to/output
EOF
