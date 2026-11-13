#!/bin/bash
# Salvage step: run resolve3 + typing on per_genome/ working dirs that already have
# TIGER/Islander output but no islesFinal.gff (e.g. runs made before the gate fix in
# run_one_genome.sh). Avoids re-running TIGER. Idempotent: dirs that already have a
# non-empty islesFinal.gff are skipped, so re-running run_pipeline.sh afterwards will
# resume straight into collect_islands.py + downstream.
#
# Usage:
#   conda activate tiger_islander           # or your env
#   bash finish_resolve_typing.sh <output/per_genome> [TIGER/bin]
set -uo pipefail
PG="${1:?usage: finish_resolve_typing.sh <output/per_genome> [TIGER/bin]}"
TIGER_BIN="${2:-}"
[ -n "$TIGER_BIN" ] && export PATH="$TIGER_BIN:$PATH"
command -v resolve3.pl >/dev/null 2>&1 || { echo "ERROR: resolve3.pl not on PATH — activate the env or pass TIGER/bin"; exit 1; }
command -v typing.pl   >/dev/null 2>&1 || { echo "ERROR: typing.pl not on PATH";   exit 1; }
# meth_islands patch 22: typing.pl runs prokka, which calls GNU parallel; keep GNU parallel's own files out of
# $HOME/.parallel (see bin/run_one_genome.sh). A PARALLEL_HOME set by the caller wins and is left in place.
if [ -z "${PARALLEL_HOME:-}" ]; then
  PARALLEL_HOME="$(mktemp -d "$PG/.parallel.XXXXXX")" || { echo "ERROR: cannot create a temporary directory in $PG"; exit 1; }
  mi_parallel_tmp="$PARALLEL_HOME"
  trap 'rm -rf -- "$mi_parallel_tmp"' EXIT
fi
export PARALLEL_HOME

done=0; made=0; empty=0; fail=0
for wd in "$PG"/*/; do
  [ -d "$wd" ] || continue
  gid="$(basename "$wd")"
  if [ -s "$wd/islesFinal.gff" ]; then done=$((done+1)); continue; fi
  merge="genome.island.merge.gff"
  if [ ! -s "$wd/$merge" ] && [ ! -s "$wd/islander.gff" ]; then
    empty=$((empty+1)); continue          # no islands from either caller -> nothing to do
  fi
  ( cd "$wd" \
      && resolve3.pl mixed lenient genome "$merge" islander.gff >> run.log 2>&1 \
      && typing.pl   resolve3.gff                               >> run.log 2>&1 )
  if [ -s "$wd/islesFinal.gff" ]; then made=$((made+1)); else echo "[fail] $gid (see $wd/run.log)"; fail=$((fail+1)); fi
done
echo "----"
echo "already had islesFinal.gff : $done"
echo "newly produced             : $made"
echo "no islands (skipped)       : $empty"
echo "failed resolve/typing      : $fail"
