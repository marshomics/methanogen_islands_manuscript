#!/usr/bin/env bash
# Test stub of a shell step (run_mge_screen.sh, annotate_cargo.sh, run_crispr.sh) for tests/calling: records
# its call in $STUB_LOG; run_mge_screen.sh creates <-o>/genomad/stub_genes.tsv, annotate_cargo.sh
# <-o>/curated_cargo.tsv. STUB_RC_<name> sets the status (3: NOT_APPLICABLE).
name="$(basename "$0")"; key="${name%.sh}"; key="${key//-/_}"
[ -n "${STUB_LOG:-}" ] && printf '%s\t%s\t%s\n' "$name" "$PWD" "$(IFS=$'\037'; echo "$*")" >> "$STUB_LOG"
rcvar="STUB_RC_$key"; rc="${!rcvar:-0}"
[ "$rc" = 3 ] && { echo "NOT_APPLICABLE: stub $name has nothing to do"; exit 3; }
[ "$rc" = 0 ] || { echo "stub $name failed on purpose"; exit "$rc"; }
out=""; while [ $# -gt 0 ]; do [ "$1" = -o ] && out="$2"; shift; done
if [ "$name" = run_mge_screen.sh ] && [ -n "$out" ]; then mkdir -p "$out/genomad"; echo "gene" > "$out/genomad/stub_genes.tsv"; fi
if [ "$name" = annotate_cargo.sh ] && [ -n "$out" ]; then mkdir -p "$out"; printf 'island_uid\tsystem\n' > "$out/curated_cargo.tsv"; fi
echo "stub $name done"
