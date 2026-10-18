"""Shared helpers for the meth_islands pipeline (contract section 8).

Modules:
    keys    unique island identifiers (accession__island_id) and nickname sanitising
    io      CRLF-safe table reading, accession normalisation, genome table, metadata joins, atomic writes
    stats   multiple testing, exact/stratified tests, count GLMs, PERMANOVA/PERMDISP/Mantel, resampling
    match   accession- and word-boundary-based annotation matching (no substring matching)
    status  exit codes, NotApplicable, run_main(), domain guard

Every statistic in ``stats`` is checked against R (stats, MASS, vegan) in ``tests/common``.
"""

__all__ = ["keys", "io", "stats", "match", "status"]
CONTRACT_REVISION = 1
