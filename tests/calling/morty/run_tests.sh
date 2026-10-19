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
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_ON_MORTY=1 python3 -m pytest -p no:cacheprovider -rA tests/calling tests/common\n' \
    "$sha" "$(hostname)"
  MI_ON_MORTY=1 python3 -m pytest -q -p no:cacheprovider -rA tests/calling tests/common 2>&1 | tail -n 150
  printf 'exit_status\t%s\n' "${PIPESTATUS[0]}"
} > "$EV/morty_pytest.txt"
{
  printf 'pipeline_commit\t%s\nhost\t%s\ncommand\tMI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest -p no:cacheprovider -rA tests/calling/test_calling_morty.py\n' \
    "$sha" "$(hostname)"
  MI_CALLING_BASELINE=1 MI_ON_MORTY=1 python3 -m pytest -q -p no:cacheprovider -rA tests/calling/test_calling_morty.py 2>&1 | tail -n 60
  printf 'exit_status\t%s\n' "${PIPESTATUS[0]}"
} > "$EV/morty_pytest_baseline.txt"
grep -E '^(exit_status|[0-9]+ (passed|failed))|passed|failed' "$EV/morty_pytest.txt" | tail -n 3
grep -E 'exit_status|passed|failed' "$EV/morty_pytest_baseline.txt" | tail -n 3
