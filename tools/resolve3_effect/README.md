# resolve3_effect: what a resolve3.pl change does to a finished run

Used for TIGER patches 20 and 21 (CHANGELOG 2026-11-13). Nothing here writes into the run.

    # 1. per genome: the run's resolve3.pl and the changed one on copies of resolve3.pl's inputs (array job, K of N)
    python3 tools/resolve3_effect/compare.py RUN/per_genome OLD_TIGER/bin NEW_TIGER/bin OUT K N
    # 2. genome- and island-level differences between the run's resolve3.gff and the new output
    python3 tools/resolve3_effect/summarise.py OUT OUT/summary
    # 3. size of the coordinate changes; whether the new coordinates are TIGER calls
    python3 tools/resolve3_effect/shifts.py OUT OUT/summary RUN/per_genome
    # 4. which changed islands are final islands of the run (results/island_calls.tsv)
    python3 tools/resolve3_effect/final_islands.py OUT/summary RUN/results/island_calls.tsv

`compare.py` also runs the changed resolve3.pl a second time in the same directory (with the prevScores.gff the
first run left) and records whether the run's own resolve3.pl reproduces the delivered output (`old_eq_raw`), which
is the check that the copied inputs are complete. The tables of the GTDB r232 archaea run are in
tests/calling/evidence/patch20_*.tsv.
