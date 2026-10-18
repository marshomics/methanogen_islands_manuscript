# Baseline copies (read-only test fixtures)

Verbatim copies of `bin/island_marker_sensitivity.py`, `bin/island_genome_ecology.py`,
`bin/island_mge_cooccurrence.py` and `bin/island_phylo_signal.py` at commit
`7e09a8fce30f3c93fe83c0a128ad20897509ed32` (identical to the audited baseline `ff6896083f8d`).

The tests named `test_*_baseline_*` in `tests/extra/` run these copies on the same inputs as the fixed scripts and
assert that the audit's symptom is present, i.e. that the check applied to the fixed script fails on the baseline
code. Do not edit or import them; they are executed as standalone scripts.
