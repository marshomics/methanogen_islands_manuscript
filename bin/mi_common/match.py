"""Annotation matching without substring false positives (contract section 0 and findings MC-00, MC-01,
MC-02, CC-12, DC-22, DC-23).

Rules:
* Prefer profile accessions (Pfam, COG, TIGRFAM, KEGG KO, NCBIfam, CDD, arCOG) over product text.
* Text rules match whole tokens: a term never matches inside a longer word ('repa' does not match
  'repair', 'hydrogenase' does not match 'dehydrogenase' when 'dehydrogenase' is excluded).
* Whitespace, '-', '_' and '/' inside a term are interchangeable separators.
* Exclusion terms veto text hits only; accession hits stand.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterable

_ACC_RE = re.compile(
    r"(?<![A-Za-z0-9])(PF\d{5}|COG\d{4}|TIGR\d{5}|K\d{5}|NF\d{6}|cd\d{5}|arCOG\d{5})(?:\.\d+)?(?![A-Za-z0-9])")
_SEP = r"[\s\-_/]+"


def accessions(text) -> frozenset:
    """Profile accessions found in ``text`` (version suffixes removed). Accepts any separator."""
    if text is None:
        return frozenset()
    return frozenset(m.group(1) for m in _ACC_RE.finditer(str(text)))


def _term_pattern(term: str) -> str:
    toks = [t for t in re.split(r"[\s\-_/]+", term.strip()) if t]
    if not toks:
        raise ValueError(f"empty term {term!r}")
    return _SEP.join(re.escape(t) for t in toks)


def term_regex(terms: Iterable[str], flags=re.IGNORECASE):
    """Compile terms into one token-boundary regex, or return None for an empty list."""
    terms = [t for t in terms if t and t.strip()]
    if not terms:
        return None
    alt = "|".join(sorted({_term_pattern(t) for t in terms}, key=len, reverse=True))
    return re.compile(rf"(?<![A-Za-z0-9])(?:{alt})(?![A-Za-z0-9])", flags)


@dataclass
class Category:
    name: str
    accessions: frozenset = frozenset()
    terms: tuple = ()
    exclude: tuple = ()
    source: str = ""
    _rx: object = field(default=None, repr=False)
    _ex: object = field(default=None, repr=False)

    def __post_init__(self):
        self.accessions = frozenset(a.split(".")[0] for a in self.accessions)
        self._rx = term_regex(self.terms)
        self._ex = term_regex(self.exclude)

    def explain(self, texts: Iterable[str], accs: frozenset):
        """Return a short reason string if the category matches, else None."""
        hit = sorted(self.accessions & accs)
        if hit:
            return "accession:" + ",".join(hit)
        if self._rx is None:
            return None
        for t in texts:
            if not t:
                continue
            m = self._rx.search(t)
            if m and not (self._ex is not None and self._ex.search(t)):
                return f"term:{m.group(0)}"
        return None


class Panel:
    """A set of named categories, each defined by accessions, terms and exclusion terms.

    ``Panel({"rep": {"accessions": [...], "terms": [...], "exclude": [...], "source": "..."}, ...})``
    """

    def __init__(self, spec: dict):
        self.categories = {name: Category(name=name, accessions=frozenset(d.get("accessions", ())),
                                          terms=tuple(d.get("terms", ())), exclude=tuple(d.get("exclude", ())),
                                          source=d.get("source", ""))
                           for name, d in spec.items()}

    def explain(self, *texts, accession_text: str = "") -> dict:
        accs = accessions(accession_text) | frozenset().union(*(accessions(t) for t in texts if t))
        out = {}
        for name, cat in self.categories.items():
            why = cat.explain([t for t in texts if t], accs)
            if why:
                out[name] = why
        return out

    def tag(self, *texts, accession_text: str = "") -> set:
        """Categories matched by any of ``texts`` (product, Pfam names, ...) or by ``accession_text``."""
        return set(self.explain(*texts, accession_text=accession_text))


def check_controls(panel: Panel, must_match: dict | None = None, must_not_match: dict | None = None) -> list:
    """Negative/positive control helper for self-tests: returns a list of failure messages.

    ``must_match`` / ``must_not_match`` map a category to example strings.
    """
    errs = []
    for cat, examples in (must_match or {}).items():
        for ex in examples:
            if cat not in panel.tag(ex):
                errs.append(f"{cat!r} should match {ex!r}")
    for cat, examples in (must_not_match or {}).items():
        for ex in examples:
            if cat in panel.tag(ex):
                errs.append(f"{cat!r} must not match {ex!r} (matched {panel.explain(ex).get(cat)})")
    return errs
