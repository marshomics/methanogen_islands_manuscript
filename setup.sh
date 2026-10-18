#!/usr/bin/env bash
# =============================================================================
# setup.sh  —  one-shot installer for the TIGER2/Islander island pipeline.
#
# Creates the conda env, clones TIGER (sandialabs/TIGER), downloads Pfam-A v25,
# and applies every patch needed to make it run without error on a modern
# system (dash /bin/sh, modern Perl, missing rnammer, the unfinished resolve4).
# Idempotent: safe to re-run.
#
# Usage:   bash setup.sh
# Env vars (optional): ENV_NAME (default tiger_islander), TIGER_DIR, PFAM_VER.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_NAME="${ENV_NAME:-tiger_islander}"
TIGER_DIR="${TIGER_DIR:-$HERE/TIGER}"
PFAM_VER="${PFAM_VER:-25.0}"

say() { printf '\n==> %s\n' "$*"; }

# ---------------------------------------------------------------- conda solver
if command -v mamba >/dev/null 2>&1; then SOLVER=mamba; else SOLVER=conda; fi
command -v "$SOLVER" >/dev/null 2>&1 || { echo "ERROR: need conda or mamba on PATH"; exit 1; }

say "1/6  Creating conda env '$ENV_NAME' (this can take a while)"
if "$SOLVER" env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  echo "    env exists; updating from environment.yml"
  "$SOLVER" env update -n "$ENV_NAME" -f "$HERE/environment.yml"
else
  "$SOLVER" env create -n "$ENV_NAME" -f "$HERE/environment.yml"
fi
# run a command inside the env
run() { conda run --no-capture-output -n "$ENV_NAME" "$@"; }

say "2/6  Cloning TIGER (sandialabs/TIGER)"
if [ ! -d "$TIGER_DIR/.git" ]; then
  run git clone https://github.com/sandialabs/TIGER.git "$TIGER_DIR"
else
  echo "    $TIGER_DIR already present"
fi
chmod +x "$TIGER_DIR"/bin/* 2>/dev/null || true

say "3/6  Pfam-A v$PFAM_VER  ->  $TIGER_DIR/db/Pfam-A.hmm"
if [ ! -s "$TIGER_DIR/db/Pfam-A.hmm" ]; then
  run wget -q -O "$TIGER_DIR/db/Pfam-A.hmm.gz" \
    "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam${PFAM_VER}/Pfam-A.hmm.gz"
  gunzip -f "$TIGER_DIR/db/Pfam-A.hmm.gz"
else
  echo "    Pfam-A.hmm already present"
fi

say "4/6  Patching TIGER (portability + modern Perl/dash; idempotent)"
# (a) dash-safe redirects: Perl system() uses /bin/sh; on dash, 'cmd &> file'
#     backgrounds cmd and truncates file. Rewrite to POSIX '> file 2>&1'.
sed -i -E 's#&>[[:space:]]*([A-Za-z0-9_./$-]+)#> \1 2>\&1#g' "$TIGER_DIR"/bin/*.pl
# (b) prokka BioPerl version-check bug: comment the broken numeric comparison.
PROKKA_PATH="$(run bash -lc 'command -v prokka' 2>/dev/null | tr -d "\r" || true)"
if [ -n "${PROKKA_PATH:-}" ] && [ -f "$PROKKA_PATH" ]; then
  sed -i -E '/\$bpver[[:space:]]*<[[:space:]]*\$minbpver/ s/^([[:space:]]*[^#[:space:]])/#\1/' "$PROKKA_PATH" || true
fi
# (c) remove prokka --rnammer (use bundled barrnap; drops non-redistributable dep).
sed -i 's/ --rnammer//g' "$TIGER_DIR/bin/tater.pl"
# (d) recover resolve3.pl: the repo ships an unfinished resolve4.pl that exits
#     before writing output. Restore the last committed resolve3.pl from history.
if [ ! -s "$TIGER_DIR/bin/resolve3.pl" ]; then
  for c in $(git -C "$TIGER_DIR" log --all --format=%H -- bin/resolve3.pl 2>/dev/null); do
    if git -C "$TIGER_DIR" cat-file -e "$c:bin/resolve3.pl" 2>/dev/null; then
      git -C "$TIGER_DIR" show "$c:bin/resolve3.pl" > "$TIGER_DIR/bin/resolve3.pl"
      break
    fi
  done
  chmod +x "$TIGER_DIR/bin/resolve3.pl" 2>/dev/null || true
fi
# (e) modern-Perl fix: keys/values/each on a hash-element scalar needs %{ } (removed
#     as auto-deref in Perl >= 5.24). Apply to resolve3.pl (and re-run is harmless).
if [ -s "$TIGER_DIR/bin/resolve3.pl" ]; then
  perl -i -pe 's/\b(keys|values|each)\s+(\$\$?\w+(?:\{[^{}]*\})+)/$1 \%\{$2\}/g' "$TIGER_DIR/bin/resolve3.pl"
fi

say "5/6  Verifying tools and that the Perl scripts compile"
run bash -lc '
  set -e
  miss=0
  for t in prokka tRNAscan-SE blastn makeblastdb blastdbcmd blastdb_aliastool bedtools cmscan cmsearch hmmsearch barrnap; do
    if ! command -v "$t" >/dev/null 2>&1; then echo "  MISSING: $t"; miss=1; fi
  done
  [ "$miss" = 0 ] || { echo "ERROR: missing tools above"; exit 1; }
  echo -n "  prokka: ";      prokka --version 2>&1 | head -1
  echo -n "  tRNAscan-SE: "; tRNAscan-SE -h 2>&1 | grep -m1 -i version || true
  for s in resolve3.pl islander.pl tiger.pl tater.pl tfind.pl trna.pl; do
    perl -c "'"$TIGER_DIR"'/bin/$s" || { echo "ERROR: $s did not compile"; exit 1; }
  done
'

say "6/6  Done."
cat <<EOF

  Conda env : $ENV_NAME
  TIGER bin : $TIGER_DIR/bin

  Next:
    conda activate $ENV_NAME
    bash run_pipeline.sh -i /path/to/genome_assemblies -o /path/to/output

  (run_pipeline.sh auto-detects TIGER at $TIGER_DIR/bin; override with --tiger-bin)
EOF
