"""Exit codes and failure conventions (contract section 6)."""
from __future__ import annotations

import sys

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_USAGE = 2
EXIT_NOT_APPLICABLE = 3

DOMAINS = {
    "A": "archaea",
    "B": "bacteria",
    "M": "bacteria (genetic code 4)",
    "G": "bacteria (genetic code 25)",
}


class NotApplicable(Exception):
    """The requested analysis does not apply to this input (exit code 3, reason on stderr)."""


def warn(msg: str) -> None:
    print(f"WARNING: {msg}", file=sys.stderr, flush=True)


def domain_name(domain: str) -> str:
    d = (domain or "").strip().upper()
    if d not in DOMAINS:
        raise ValueError(f"unknown domain {domain!r}; expected one of {sorted(DOMAINS)}")
    return DOMAINS[d]


def require_domain(domain: str, allowed, what: str) -> None:
    """Raise NotApplicable unless ``domain`` is in ``allowed`` (e.g. allowed=('A',))."""
    d = (domain or "").strip().upper()
    domain_name(d)  # validates
    if d not in tuple(allowed):
        allowed_txt = ", ".join(f"{a} ({DOMAINS[a]})" for a in allowed)
        raise NotApplicable(f"{what} is defined for {allowed_txt}; this run is {d} ({DOMAINS[d]})")


def run_main(main, argv=None) -> None:
    """Run ``main`` and exit with the contract's exit codes.

    NotApplicable -> 3 with 'NOT_APPLICABLE: <reason>'; metadata join and duplicate-key errors -> 1 with
    'ERROR: <message>'; any other exception propagates (traceback, exit 1); main's return value (None/0/int)
    becomes the exit code.
    """
    from .io import MetadataJoinError  # local import avoids a cycle
    from .keys import DuplicateKeyError

    try:
        rc = main(argv) if argv is not None else main()
    except NotApplicable as e:
        print(f"NOT_APPLICABLE: {e}", file=sys.stderr, flush=True)
        sys.exit(EXIT_NOT_APPLICABLE)
    except (MetadataJoinError, DuplicateKeyError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(EXIT_ERROR)
    sys.exit(int(rc or 0))
