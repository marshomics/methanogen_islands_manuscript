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
# Thread pools vs h_vmem (as bin/run_one_genome.sh, CC-26): on an SGE node, OpenBLAS starts one thread per core
# when numpy loads (tests/common imports it during collection); under the job's virtual-memory limit
# pthread_create fails and OpenBLAS calls exit(1) while pytest still captures stderr, so the run ends with
# status 1 and no output at all. Caller values win.
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" \
       MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-4}" MPLBACKEND="${MPLBACKEND:-Agg}"
# pytest's own result line ('N passed, M failed ... in Xs'); a run without one ended before reporting.
summary() {
  if grep -qE '(passed|failed|error|no tests ran).* in [0-9.]+s' "$1"; then
    printf 'pytest_summary\tpresent\n'
  else
    printf 'pytest_summary\tmissing (pytest ended before reporting; the exit status is not a test result)\n'
  fi
}
log="$(mktemp)"
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_ON_MORTY=1 python3 -m pytest -p no:cacheprovider -rA tests/calling tests/common\n' \
    "$sha" "$(hostname)"
  printf 'thread_caps\tOPENBLAS_NUM_THREADS=%s OMP_NUM_THREADS=%s MKL_NUM_THREADS=%s MALLOC_ARENA_MAX=%s\n' \
    "$OPENBLAS_NUM_THREADS" "$OMP_NUM_THREADS" "$MKL_NUM_THREADS" "$MALLOC_ARENA_MAX"
  MI_ON_MORTY=1 python3 -m pytest -q -p no:cacheprovider -rA tests/calling tests/common > "$log" 2>&1
  rc=$?
  tail -n 150 "$log"
  summary "$log"
  printf 'exit_status\t%s\n' "$rc"
} > "$EV/morty_pytest.txt"
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest -p no:cacheprovider -rA tests/calling/test_calling_morty.py\n' \
    "$sha" "$(hostname)"
  MI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest -q -p no:cacheprovider -rA tests/calling/test_calling_morty.py > "$log" 2>&1
  rc=$?
  tail -n 60 "$log"
  summary "$log"
  printf 'exit_status\t%s\n' "$rc"
} > "$EV/morty_pytest_baseline.txt"
rm -f "$log"
grep -E '^(exit_status|[0-9]+ (passed|failed))|passed|failed' "$EV/morty_pytest.txt" | tail -n 3
grep -E 'exit_status|passed|failed' "$EV/morty_pytest_baseline.txt" | tail -n 3
