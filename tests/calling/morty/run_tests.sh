#!/usr/bin/env bash
# Run the Calling tests on morty, where the tests marked 'morty' (real resolve3.pl on TIGER/db and the October
# NRC-1 intermediates) are not skipped, and the morty-marked tests once more against the base commit
# (MI_CALLING_BASELINE=1, expected to fail). Writes tests/calling/evidence/morty_pytest.txt and
# morty_pytest_baseline.txt. Run inside the tiger_islander environment (python3 with pytest).
set -uo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
EV="$REPO/tests/calling/evidence"
mkdir -p "$EV"
sha="$(git -C "$REPO" rev-parse HEAD)"
cd "$REPO" || exit 1
export PYTHONDONTWRITEBYTECODE=1
# Thread pools vs h_vmem (as bin/run_one_genome.sh, CC-26): on an SGE node, numpy's OpenBLAS sizes its thread pool
# by the core count when it loads (tests/common imports numpy during collection). Under the job's virtual-memory
# limit OpenBLAS cannot allocate its buffers ('OpenBLAS error: Memory allocation still failed after 10 retries,
# giving up', exit 1; job 07735cc9, 128-core node, h_vmem=10G), and because pytest still captures stderr then, the
# run ends with status 1 and no output at all. Caller values win.
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" \
       MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-4}" MPLBACKEND="${MPLBACKEND:-Agg}"
# pytest's own result line ('N passed, M failed ... in Xs'); a run without one ended before reporting.
summary() {
  if grep -qE '^=+ .* in [0-9.]+s( \([0-9:]+\))? =+$' "$1"; then
    printf 'pytest_summary\tpresent\n'
  else
    printf 'pytest_summary\tmissing (pytest ended before reporting; the exit status is not a test result)\n'
  fi
}
# -o addopts= drops pytest.ini's -q: one line per test with its outcome (-v), pytest's result line, and the reasons
# for failures, errors and skips (-ra). The full log is kept in the evidence file.
FLAGS=(-o addopts= -v -p no:cacheprovider -ra)
log="$EV/.pytest_log.$$"   # next to the evidence (TMPDIR may not exist on every host); removed on exit
trap 'rm -f "$log"' EXIT
: > "$log" || { echo "cannot write $log" >&2; exit 1; }
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_ON_MORTY=1 python3 -m pytest %s tests/calling tests/common\n' \
    "$sha" "$(hostname)" "${FLAGS[*]}"
  printf 'thread_caps\tOPENBLAS_NUM_THREADS=%s OMP_NUM_THREADS=%s MKL_NUM_THREADS=%s MALLOC_ARENA_MAX=%s\n' \
    "$OPENBLAS_NUM_THREADS" "$OMP_NUM_THREADS" "$MKL_NUM_THREADS" "$MALLOC_ARENA_MAX"
  MI_ON_MORTY=1 python3 -m pytest "${FLAGS[@]}" tests/calling tests/common > "$log" 2>&1
  rc=$?
  cat "$log"
  summary "$log"
  printf 'exit_status\t%s\n' "$rc"
} > "$EV/morty_pytest.txt"
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest %s tests/calling/test_calling_morty.py\n' \
    "$sha" "$(hostname)" "${FLAGS[*]}"
  MI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest "${FLAGS[@]}" tests/calling/test_calling_morty.py > "$log" 2>&1
  rc=$?
  cat "$log"
  summary "$log"
  printf 'exit_status\t%s\n' "$rc"
} > "$EV/morty_pytest_baseline.txt"
rm -f "$log"
grep -E '^(exit_status|[0-9]+ (passed|failed))|passed|failed' "$EV/morty_pytest.txt" | tail -n 3
grep -E 'exit_status|passed|failed' "$EV/morty_pytest_baseline.txt" | tail -n 3
