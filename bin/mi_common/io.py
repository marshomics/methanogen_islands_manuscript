"""Tables, accessions, the genome universe and metadata joins (contract sections 2 and 3)."""
from __future__ import annotations

import os
import re
import sys
import tempfile
from dataclasses import dataclass, field

import pandas as pd

GENOME_STATUSES = ("ok", "no_islands", "failed", "not_run")
ANALYSED_STATUSES = ("ok", "no_islands")
_EXT_RE = re.compile(r"\.(fna|fa|fasta|fas|ffn|faa|gff|gff3|gbk|gbff)$", re.I)


class MetadataJoinError(ValueError):
    """A metadata table cannot be joined safely (missing genomes, duplicate or empty keys)."""


def norm_acc(x) -> str:
    """Genome id from a path, file name or table cell (contract 2.3).

    Strips directories, whitespace and CR, a trailing '.gz', then one sequence/annotation extension.
    Version suffixes such as 'GCF_000005845.2' are kept.
    """
    s = "" if x is None else str(x).strip().replace("\r", "")
    s = os.path.basename(s)
    if s.lower().endswith(".gz"):
        s = s[:-3]
    return _EXT_RE.sub("", s)


def read_tsv(path, **kw) -> pd.DataFrame:
    """Read a TSV as strings; strip CR and surrounding whitespace from headers and values."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[], **kw)
    df.columns = [str(c).strip().replace("\r", "") for c in df.columns]
    for c in df.columns:
        df[c] = df[c].astype(str).str.replace("\r", "", regex=False).str.strip()
    return df


def numeric_columns(df: pd.DataFrame) -> list[str]:
    """Columns whose non-empty values all parse as numbers (covariates, never grouping factors)."""
    out = []
    for c in df.columns:
        vals = df[c][df[c].astype(str).str.len() > 0]
        if len(vals) and pd.to_numeric(vals, errors="coerce").notna().all():
            out.append(c)
    return out


def load_genome_table(path) -> pd.DataFrame:
    """Load results/island_summary_per_genome.tsv and validate its status column (contract 2.2)."""
    df = read_tsv(path)
    for col in ("accession", "status", "n_islands"):
        if col not in df.columns:
            raise ValueError(f"{path}: genome table lacks column {col!r}")
    bad = sorted(set(df["status"]) - set(GENOME_STATUSES))
    if bad:
        raise ValueError(f"{path}: unknown status value(s) {bad}; expected {list(GENOME_STATUSES)}. "
                         "Re-run collect_islands.py from this pipeline version to regenerate the table.")
    df["accession"] = df["accession"].map(norm_acc)
    from .keys import assert_unique
    assert_unique(df["accession"], "genome accession in genome table")
    df["n_islands"] = pd.to_numeric(df["n_islands"], errors="coerce").fillna(0).astype(int)
    return df


def analysed_genomes(df: pd.DataFrame) -> pd.DataFrame:
    """Genomes that completed (with or without islands); report the excluded ones on stderr."""
    keep = df["status"].isin(ANALYSED_STATUSES)
    if (~keep).any():
        counts = df.loc[~keep, "status"].value_counts().to_dict()
        print(f"WARNING: {int((~keep).sum())} genome(s) excluded from analysis by status {counts}",
              file=sys.stderr, flush=True)
    return df[keep].copy()


@dataclass
class JoinReport:
    matched: list = field(default_factory=list)
    missing: list = field(default_factory=list)   # in universe, not in metadata
    extra: list = field(default_factory=list)     # in metadata, not in universe

    def summary(self) -> str:
        return (f"metadata join: {len(self.matched)} matched, {len(self.missing)} analysed genome(s) without "
                f"metadata, {len(self.extra)} metadata row(s) not in the analysed set")


def load_metadata(path, universe=None, key: str = "accession", required=(), allow_missing: bool = False,
                  report_path=None):
    """Load a metadata/taxonomy table and join it to the analysed universe (contract section 3).

    Returns (df, JoinReport). ``df`` is restricted to the universe when one is given. Empty or duplicated
    keys, missing required columns, and (unless ``allow_missing``) analysed genomes without metadata raise
    MetadataJoinError. Every join writes ``report_path`` when given.
    """
    df = read_tsv(path)
    if key not in df.columns:
        raise MetadataJoinError(f"{path}: no key column {key!r}; columns are {list(df.columns)}")
    df[key] = df[key].map(norm_acc)
    empty = int((df[key] == "").sum())
    if empty:
        raise MetadataJoinError(f"{path}: {empty} row(s) have an empty {key!r}")
    dups = sorted(df.loc[df[key].duplicated(keep=False), key].unique())
    if dups:
        raise MetadataJoinError(f"{path}: duplicated {key!r} value(s): {dups[:10]}")
    miss_cols = [c for c in required if c not in df.columns]
    if miss_cols:
        raise MetadataJoinError(f"{path}: missing required column(s) {miss_cols}")
    rep = JoinReport()
    if universe is not None:
        uni = [norm_acc(u) for u in universe]
        have = set(df[key])
        rep.matched = sorted(u for u in set(uni) if u in have)
        rep.missing = sorted(u for u in set(uni) if u not in have)
        rep.extra = sorted(have - set(uni))
        if report_path:
            rows = ([(a, "yes", "yes", "yes") for a in rep.matched] + [(a, "yes", "no", "no") for a in rep.missing]
                    + [(a, "no", "yes", "no") for a in rep.extra])
            write_tsv_atomic(pd.DataFrame(rows, columns=["accession", "in_universe", "in_metadata", "used"]),
                             report_path)
        if rep.missing:
            msg = (f"{len(rep.missing)} analysed genome(s) lack metadata in {path}: "
                   + ", ".join(rep.missing[:20]) + (" ..." if len(rep.missing) > 20 else ""))
            if not allow_missing:
                raise MetadataJoinError(msg + " (pass --allow-missing-metadata to continue without them)")
            print(f"WARNING: {msg}; continuing without them (--allow-missing-metadata)", file=sys.stderr, flush=True)
        df = df[df[key].isin(set(uni))].copy()
    print(rep.summary() if universe is not None else f"metadata: {len(df)} row(s) from {path}",
          file=sys.stderr, flush=True)
    return df, rep


def _atomic_write(path, write_fn) -> None:
    path = os.fspath(path)
    d = os.path.dirname(path) or "."
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".tmp_", dir=d)
    try:
        with os.fdopen(fd, "w", newline="") as fh:
            write_fn(fh)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def write_tsv_atomic(df: pd.DataFrame, path, **kw) -> None:
    """Write a TSV via a temporary file and rename, so a crash never leaves a partial table."""
    _atomic_write(path, lambda fh: df.to_csv(fh, sep="\t", index=False, lineterminator="\n", **kw))


def write_text_atomic(text: str, path) -> None:
    _atomic_write(path, lambda fh: fh.write(text))
