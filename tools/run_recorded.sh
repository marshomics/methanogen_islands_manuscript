#!/usr/bin/env bash
# Run the pipeline driver and record what ran, for tools/check_run.py (gates I1/I2).
#   tools/run_recorded.sh <run-name> <outdir> [run_pipeline.sh arguments, without -o]
# Writes <outdir>/logs/run_info.tsv (key<TAB>value) atomically after the driver exits; exit status = driver's.
set -u
run=$1; outdir=$2; shift 2
repo=$(cd "$(dirname "$0")/.." && pwd -P)
mkdir -p "$outdir/logs" || exit 2
outabs=$(cd "$outdir" && pwd -P)
commit=$(git -C "$repo" rev-parse HEAD 2>/dev/null || echo unknown)
dirty=$(git -C "$repo" status --porcelain --untracked-files=no 2>/dev/null | grep -c . || true)
started=$(date -u +%Y-%m-%dT%H:%M:%SZ)
cmd=$(printf '%q ' bash "$repo/run_pipeline.sh" -o "$outabs" "$@")
bash "$repo/run_pipeline.sh" -o "$outabs" "$@"   # as documented (README: bash run_pipeline.sh ...)
rc=$?
finished=$(date -u +%Y-%m-%dT%H:%M:%SZ)
{
  printf 'key\tvalue\n'
  printf 'run\t%s\n' "$run"
  printf 'pipeline_commit\t%s\n' "$commit"
  printf 'tracked_changes\t%s\n' "$dirty"
  printf 'command\t%s\n' "$cmd"
  printf 'exit_code\t%s\n' "$rc"
  printf 'outdir\t%s\n' "$outabs"
  printf 'started_at\t%s\n' "$started"
  printf 'finished_at\t%s\n' "$finished"
  printf 'host\t%s\n' "$(hostname -s 2>/dev/null || echo NA)"
} > "$outabs/logs/run_info.tsv.tmp" && mv "$outabs/logs/run_info.tsv.tmp" "$outabs/logs/run_info.tsv"
exit $rc
