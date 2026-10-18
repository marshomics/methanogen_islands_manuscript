#!/usr/bin/env bash
# Write the morty-side state record read by tools/check_sync.py (gate H2).
#   tools/morty_sync_record.sh <working-copy> <out.tsv>
# Run on morty (as a job), harvest <out.tsv> to .unlazy/fixes/evidence/morty_sync.tsv in the local repo.
set -u
wc_dir=$(cd "$1" && pwd -P) || { echo "no such working copy: $1" >&2; exit 2; }
out=$2
cd "$wc_dir" || exit 2
head=$(git rev-parse HEAD 2>/dev/null || echo NA)
branch=$(git rev-parse --abbrev-ref HEAD 2>/dev/null || echo NA)
porcelain=$(git status --porcelain --untracked-files=normal 2>/dev/null)
rc_status=$?
n=$(printf '%s' "$porcelain" | grep -c . || true)
# tracked files whose content differs from HEAD (belt and braces; status covers it)
ndiff=$(git diff --name-only HEAD 2>/dev/null | grep -c . || true)
{
  printf 'key\tvalue\n'
  printf 'path\t%s\n' "$wc_dir"
  printf 'head\t%s\n' "$head"
  printf 'branch\t%s\n' "$branch"
  printf 'status_rc\t%s\n' "$rc_status"
  printf 'porcelain_count\t%s\n' "$n"
  printf 'diff_count\t%s\n' "$ndiff"
  printf 'porcelain_head\t%s\n' "$(printf '%s' "$porcelain" | head -20 | tr '\n' ';' | tr '\t' ' ')"
  printf 'git_version\t%s\n' "$(git --version 2>/dev/null)"
  printf 'host\t%s\n' "$(hostname -s 2>/dev/null || echo NA)"
  printf 'recorded_at\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$out.tmp" && mv "$out.tmp" "$out"
