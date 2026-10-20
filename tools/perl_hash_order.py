#!/usr/bin/env python3
"""Static check for Perl hash-order dependence in the TIGER scripts the pipeline runs (TIGER patch 13).

    perl_hash_order.py [--bin TIGER/bin] [--entry islander.pl,tiger.pl,resolve3.pl,typing.pl] [--list]

The scripts checked are the entry points run_one_genome.sh calls and every script they call, transitively (a call
is a NAME.pl mentioned on a non-comment line). In each script every `keys`, `values` or `each` applied to a hash is
classified:
  sorted      inside the argument list of a sort (sort keys ..., sort {...} keys ..., (sort keys ...)[0])
  count       a scalar use whose value does not depend on order: scalar(keys ...), keys ... compared with a number,
              keys ... as a boolean (if/unless/and/or/!/?), assigned to a scalar, die/warn messages
  ITERATION   anything else (for/foreach lists, map, grep, join, list slices, return, each-loops): reported
Every sort whose list is the keys of a hash is also checked for a total order: the comparator must end with a
comparison of the keys themselves ($a cmp $b, $a <=> $b, or that comparison reversed), or be a plain numeric or
string comparison of the keys. Otherwise: COMPARATOR (ties fall back to hash order).
A site may be exempted in ALLOW below, with its reason. Exit status 0 when nothing is reported.
"""
import argparse
import os
import re
import sys

ENTRY = ["islander.pl", "tiger.pl", "resolve3.pl", "typing.pl"]
# (script, regex the line must match, reason): sites that are reviewed and need no total order
ALLOW = [
    ("resolve3.pl", r"mode eq 'random'.*shuffle", "TandemDeoverlap('random') is a deliberate shuffle; resolve3.pl "
     "runs TandemDeoverlap('multi') only"),
    ("resolve3.pl", r"mode eq 'FPformula'", "TandemDeoverlap('FPformula') is not called by resolve3.pl"),
    ("island_finder.pl", r"sort \{\$\$oldtiling\{isles\}\{\$a\} <=> \$\$oldtiling\{isles\}\{\$b\}\}",
     "the values are a tiling's serial numbers 1..n, all distinct"),
]
TOKEN = re.compile(r"\b(keys|values|each)\b(?=\s*\(?\s*%)")


def strip_comments(text):
    """Blank out comments and string contents conservatively: a # starts a comment unless it is inside quotes,
    a regex delimiter or $#; POD blocks are removed. Line structure is kept."""
    out, in_pod = [], False
    for line in text.split("\n"):
        if re.match(r"^=(head|pod|over|item|begin|for|encoding|cut)", line):
            in_pod = not line.startswith("=cut") if not in_pod else not line.startswith("=cut")
            out.append(""); continue
        if in_pod:
            out.append(""); continue
        res, q, i = [], None, 0
        while i < len(line):
            ch = line[i]
            if q:
                if ch == "\\":
                    res.append("  "); i += 2; continue
                if ch == q:
                    q = None; res.append(ch)
                else:
                    res.append(" ")
                i += 1; continue
            if ch in "'\"":
                q = ch; res.append(ch); i += 1; continue
            if ch == "#" and not (i and line[i - 1] == "$") and not re.search(r"(=~|!~)\s*(s|m|tr|y)?\S*$", "".join(res)):
                break
            res.append(ch); i += 1
        out.append("".join(res))
    return "\n".join(out)


def calls(path):
    found = set()
    for line in open(path, encoding="latin-1"):
        s = line.strip()
        if s.startswith("#"):
            continue
        for m in re.findall(r"([A-Za-z0-9_]+\.pl)\b", s.split(" #")[0]):
            found.add(m)
    found.discard(os.path.basename(path))
    return found


def closure(bindir, entry):
    seen, todo = set(), list(entry)
    while todo:
        f = todo.pop()
        if f in seen or not os.path.isfile(os.path.join(bindir, f)):
            continue
        seen.add(f)
        todo += sorted(calls(os.path.join(bindir, f)) - seen)
    return sorted(seen)


def match_back_brace(code, close_idx):
    depth = 0
    for j in range(close_idx, -1, -1):
        if code[j] == "}":
            depth += 1
        elif code[j] == "{":
            depth -= 1
            if depth == 0:
                return j
    return -1


def classify(code, idx):
    """Classify the keys/values/each token at code[idx]."""
    before = code[max(0, idx - 400):idx]
    b = before.rstrip()
    if re.search(r"\bsort\s*\(?\s*$", b):
        return "sorted", None
    if b.endswith("}"):
        j = match_back_brace(code, idx - (len(before) - len(b)) - 1)
        if j >= 0 and re.search(r"\bsort\s*$", code[max(0, j - 20):j]):
            return "sorted", code[j:idx]
    line_start = code.rfind("\n", 0, idx) + 1
    line_end = code.find("\n", idx); line_end = len(code) if line_end < 0 else line_end
    line = code[line_start:line_end]
    stmt_start = max(code.rfind(";", 0, idx), code.rfind("{", 0, idx), code.rfind("}", 0, idx)) + 1
    stmt = code[stmt_start:idx]
    if re.search(r"\b(die|warn)\b", stmt) or re.search(r"\bprint\s+STDERR\b", stmt):
        return "count", None
    if re.search(r"\bscalar\s*\(?\s*$", b) or re.search(r"(\bif|\bunless|\band|\bor|&&|\|\||!|\?)\s*\(?\s*$", b):
        return "count", None
    if re.search(r"(<=>|==|!=|<=|>=|<|>|\+|-|\*|/)\s*\(?\s*$", b):  # operand of a numeric operator
        return "count", None
    after = code[idx:idx + 200]
    m = re.match(r"(keys|values)\s*(\(\s*%[^)]*\)|%\{(?:[^{}]|\{[^{}]*\})*\}|%\$?[\w:]+)\s*(<=>|[=!<>]=?|[<>])\s*[\d$k(]", after)
    if m and not re.match(r"=[~>]", after[m.end(2):].lstrip()):
        return "count", None
    if re.search(r"(=|\+=|-=)\s*$", b) and not re.search(r"(@\w+|\(.*\))\s*=\s*$", b) and re.search(r"\$\w+(\{[^}]*\})*\s*(=|\+=|-=)\s*$", b):
        return "count", None
    if re.search(r"\b(keys|values)\s*\(?\s*%[^;]*\)\s*(==|!=|>=|<=|>|<)", line[idx - line_start:]):
        return "count", None
    return "ITERATION", None


def comparator_total(block):
    """block: the '{...}' comparator text. Total if it ends with a comparison of the keys themselves."""
    body = block.strip()[1:-1].strip() if block.strip().startswith("{") else block
    if re.fullmatch(r"\$[ab]\s*(<=>|cmp)\s*\$[ab]", body):
        return True
    last = re.split(r"\|\||\bor\b", body)[-1].strip()
    return bool(re.fullmatch(r"\(?\s*\$[ab]\s*(<=>|cmp)\s*\$[ab]\s*\)?", last))


def scan(bindir, scripts):
    report = []
    for f in scripts:
        raw = open(os.path.join(bindir, f), encoding="latin-1").read()
        code = strip_comments(raw)
        lines = raw.split("\n")
        for m in TOKEN.finditer(code):
            kind, block = classify(code, m.start())
            lineno = code.count("\n", 0, m.start()) + 1
            col = m.start() - (code.rfind("\n", 0, m.start()) + 1)
            src = lines[lineno - 1].strip()
            allowed = next((r for s, p, r in ALLOW if s == f and re.search(p, src)), None)
            if kind == "ITERATION" and not allowed:
                report.append((f, lineno, "ITERATION", src, col))
            if kind == "sorted" and block is not None and m.group(1) == "keys" and not comparator_total(block) and not allowed:
                report.append((f, lineno, "COMPARATOR", src, col))
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bin", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "TIGER", "bin"))
    ap.add_argument("--entry", default=",".join(ENTRY))
    ap.add_argument("--list", action="store_true", help="print the scripts checked")
    ap.add_argument("--json", action="store_true", help="print the sites as JSON (script, line, kind, column)")
    a = ap.parse_args()
    scripts = closure(a.bin, a.entry.split(","))
    if a.list:
        print("\n".join(scripts))
    rep = scan(a.bin, scripts)
    if a.json:
        import json
        print(json.dumps([{"script": f, "line": n, "kind": k, "col": c} for f, n, k, _, c in rep]))
        sys.exit(1 if rep else 0)
    for f, n, kind, src, _ in rep:
        print(f"{kind}\t{f}:{n}\t{src[:160]}")
    print(f"{len(scripts)} scripts, {len(rep)} site(s) reported" + ("" if rep else "; PERL_HASH_ORDER_OK"))
    sys.exit(1 if rep else 0)


if __name__ == "__main__":
    main()
