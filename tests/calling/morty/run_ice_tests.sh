#!/usr/bin/env bash
# Run tests/calling/test_calling_ice.py on morty, once on the checkout and once against the release before patch 14
# (MI_CALLING_BASELINE=1 MI_CALLING_BASE=7e7c0d2..., both tests are expected to fail there), and write
# tests/calling/evidence/ice_morty_tests.tsv (mode, commit, base, test, outcome, reason: pytest's one-line reason
# for a failure) for tools/check_ice_validation.py.
# Run inside the tiger_islander environment (python3 with pytest, prokka, HMMER) on a compute node.
set -uo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
EV="$REPO/tests/calling/evidence"; mkdir -p "$EV"
BASE=7e7c0d2a0ddb8a1cd87e4899f77d6c57f565f24c
sha="$(git -C "$REPO" rev-parse HEAD)"
cd "$REPO" || exit 1
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-4}"
out="$EV/ice_morty_tests.tsv"; tmp="$EV/.ice_tests.$$"; trap 'rm -f "$tmp".*' EXIT
{
  printf '# pipeline_commit\t%s\n# host\t%s\n# date\t%s\n' "$sha" "$(hostname)" "$(date -u +%FT%TZ)"
  printf '# command\tMI_ON_MORTY=1 python3 -m pytest -o addopts= -v -ra -p no:cacheprovider tests/calling/test_calling_ice.py (normal; baseline adds MI_CALLING_BASELINE=1 MI_CALLING_BASE=%s)\n' "$BASE"
  printf 'mode\tcommit\tbase\ttest\toutcome\treason\n'
  for mode in normal baseline; do
    if [ "$mode" = normal ]; then env_extra=(); base=-; else env_extra=(MI_CALLING_BASELINE=1 MI_CALLING_BASE="$BASE"); base=$BASE; fi
    env MI_ON_MORTY=1 "${env_extra[@]}" python3 -m pytest -o addopts= -v -ra -p no:cacheprovider tests/calling/test_calling_ice.py > "$tmp.$mode" 2>&1
    grep -E '^tests/calling/test_calling_ice.py::\S+ (PASSED|FAILED|ERROR|SKIPPED)' "$tmp.$mode" \
      | sed -E "s#^tests/calling/test_calling_ice.py::(\\S+) (PASSED|FAILED|ERROR|SKIPPED).*#\\1\t\\2#" \
      | while IFS=$'\t' read -r t o; do
          why=$(grep -E "^(FAILED|ERROR) tests/calling/test_calling_ice.py::$t( |$)" "$tmp.$mode" | head -1 | sed -E 's/^[A-Z]+ [^ ]+( - )?//' | tr '\t' ' ' | cut -c1-300)
          printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$mode" "$sha" "$base" "$t" "$o" "${why:--}"
        done
    printf '# %s pytest summary\t%s\n' "$mode" "$(grep -E '^=+ .* in [0-9.]+s' "$tmp.$mode" | tail -1)"
  done
} > "$out"
cat "$out"
