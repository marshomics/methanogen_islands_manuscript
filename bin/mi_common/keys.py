"""Island identity (contract section 1).

TIGER island_id values are only unique within a genome (every genome is nicknamed 'NoNick' unless
-nickname is passed). The unique key is (accession, island_id), written as ``accession__island_id``.
"""
from __future__ import annotations

import re
from collections import Counter
from typing import Iterable

SEP = "__"
_NICK_RE = re.compile(r"[^A-Za-z0-9_]")


class DuplicateKeyError(ValueError):
    """Raised when identifiers that must be unique are not."""


def _clean(x) -> str:
    return "" if x is None else str(x).strip().replace("\r", "")


def safe_island_id(tiger_id) -> str:
    """The pipeline's island_id for a TIGER island ID (canonical form of collect_islands.safe_island_id).

    '|' (a BLAST seq-id separator, rejected by island_uid) becomes '_', as in TIGER's own idok attribute;
    whitespace runs become '_'; runs of '_' collapse to one, so the result never contains the '__' separator.
    Use it to key legacy tables (e.g. the June 2026 run) whose island_id still contains '|'.
    """
    s = _clean(tiger_id).replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    return re.sub(r"_{2,}", "_", s)


def island_uid(accession, island_id) -> str:
    """Return the unique island key ``accession__island_id``.

    Raises ValueError for empty parts or parts that already contain the separator, so a key can always
    be split back unambiguously.
    """
    acc, iid = _clean(accession), _clean(island_id)
    if not acc or not iid:
        raise ValueError(f"empty accession or island_id: accession={accession!r} island_id={island_id!r}")
    if SEP in acc or SEP in iid:
        raise ValueError(f"accession or island_id contains the separator {SEP!r}: {acc!r}, {iid!r}")
    if "|" in acc or "|" in iid:
        raise ValueError(f"'|' is not allowed in identifiers (BLAST parses it): {acc!r}, {iid!r}")
    return f"{acc}{SEP}{iid}"


def split_uid(uid) -> tuple[str, str]:
    """Inverse of island_uid()."""
    s = _clean(uid)
    if SEP not in s:
        raise ValueError(f"not an island_uid (no {SEP!r}): {uid!r}")
    acc, iid = s.split(SEP, 1)
    if not acc or not iid or SEP in iid:
        raise ValueError(f"malformed island_uid: {uid!r}")
    return acc, iid


def add_uid(df, acc_col: str = "accession", id_col: str = "island_id", col: str = "island_uid"):
    """Return a copy of ``df`` with an ``island_uid`` column built from accession and island_id.

    If the column already exists, it is checked against the parts and a mismatch raises ValueError.
    """
    for c in (acc_col, id_col):
        if c not in df.columns:
            raise ValueError(f"table lacks column {c!r} needed to build {col!r}; columns: {list(df.columns)}")
    out = df.copy()
    built = [island_uid(a, i) for a, i in zip(out[acc_col], out[id_col])]
    if col in out.columns and (out[col].astype(str).str.len() > 0).any():
        bad = [(o, b) for o, b in zip(out[col].astype(str), built) if o and o != b]
        if bad:
            raise ValueError(f"{len(bad)} {col} values disagree with {acc_col}/{id_col}, e.g. {bad[:3]}")
    out[col] = built
    return out


def assert_unique(values: Iterable, what: str = "key") -> None:
    """Raise DuplicateKeyError listing duplicated values (at most 10 shown)."""
    counts = Counter(values)
    dups = sorted(k for k, n in counts.items() if n > 1)
    if dups:
        shown = ", ".join(map(str, dups[:10])) + (" ..." if len(dups) > 10 else "")
        raise DuplicateKeyError(f"{len(dups)} duplicated {what} value(s): {shown}")


def sanitize_nickname(gid) -> str:
    """Nickname for islander.pl/tiger.pl: [A-Za-z0-9_] only (resolve3 truncates at the first dot).

    Must match the shell form used in run_one_genome.sh: ``${gid//[^A-Za-z0-9_]/_}``.
    """
    s = _NICK_RE.sub("_", _clean(gid))
    if not s:
        raise ValueError(f"cannot derive a nickname from {gid!r}")
    return s
