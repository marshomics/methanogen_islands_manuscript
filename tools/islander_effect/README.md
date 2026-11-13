# islander_effect: what an island_finder.pl change does to a finished run

Used for TIGER patch 23 (CHANGELOG 2026-11-13). Nothing here writes into the run.

    # 1. per genome (array job, K of N): the run's island_finder.pl and the changed one on copies of the inputs of
    #    every contig with two or more island candidates; for a genome with a changed contig, islander.gff is
    #    assembled as islander.pl does and the new resolve3.pl is run with the run's and with the new islander.gff
    python3 tools/islander_effect/compare.py RUN/per_genome OLD_TIGER/bin NEW_TIGER/bin OUT K N
    # 2. contig-, genome- and island-level differences; with island_calls.tsv, which changed islands are final ones
    python3 tools/islander_effect/summarise.py OUT OUT/summary RUN/results/island_calls.tsv

`old_eq_delivered` (the run's own script reproduces the run's in.island.gff) and `assembled_eq_delivered` (the
assembled islander.gff equals the run's) are the checks that the copied inputs and the assembly are complete. The
tables of the GTDB r232 archaea run are in tests/calling/evidence/patch23_*.tsv.
