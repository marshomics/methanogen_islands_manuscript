#!/usr/bin/env python3
"""N8: the effects of the follow-up patches on the integration runs, every difference attributed.

    python tests/integration/followup_effects.py [--old-ref 7e7c0d2] [--rules tests/integration/followup_rules.tsv]
        [--out docs/reports/followup_effects.md] [--tsv docs/reports/followup_effects.tsv]
    python tests/integration/followup_effects.py --check        FOLLOWUP_EFFECTS_OK

old  the harvests of the 2026-10-19 release (tests/integration/runs/<run> at --old-ref: the 7234c7c runs)
new  the harvests in the working tree (the runs of the follow-up release)
Every file of every run is compared. A file is 'identical', 'metadata' (identical once the run's own commit, times,
host, run root and run times are removed: logs/run_info.tsv, logs/steps.tsv seconds, status.tsv finished_at and
pipeline_commit, paths under the run root), or 'changed'. MANIFEST.sha256 and the latent runs' files.tsv
restate other files (digests, sizes) and are 'derived' when every changed entry is explained by that file's own row. A
changed file is attributed by the first rule of --rules whose file pattern matches and whose condition holds on the
measured difference; the rules name the patch and the evidence. A changed file no rule explains is UNATTRIBUTED. --check regenerates the report in memory and passes when
it equals the committed one and nothing is UNATTRIBUTED.
"""
import argparse
import csv
import fnmatch
import io
import json
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUNS = ["methanogens", "controls_bact", "controls_arch", "latent_calling", "latent_cargo"]
OUT_MD = os.path.join(REPO, "docs", "reports", "followup_effects.md")
OUT_TSV = os.path.join(REPO, "docs", "reports", "followup_effects.tsv")
RULES = os.path.join(REPO, "tests", "integration", "followup_rules.tsv")
CODE_RE = re.compile(rb"/ebio/abt3_scratch/jmarsh/software/(?:meth_islands_fixed|science/integration/repo_[A-Za-z0-9_]+)")
ROOT_RE = re.compile(rb"/ebio/abt3_scratch/jmarsh/software/science/integration/(?:runs|latent|latent_calling|latent_cargo)_[0-9a-f]{7,40}(?:_dest)?")
JOB_RE = re.compile(rb"/ebio/abt3_scratch/jmarsh/software/science/\.claude-science/jobs/[0-9a-f-]{36}")
TIME_RES = [re.compile(rb"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}(?:[.,]\d+)?(?:Z|[+-]\d{2}:?\d{2})?"),  # ISO 8601
            re.compile(rb"\b(?:Mon|Tue|Wed|Thu|Fri|Sat|Sun) [A-Z][a-z]{2} +\d{1,2} \d{2}:\d{2}:\d{2}(?: [A-Z]{3,4})?(?: \d{4})?")]
VOLATILE_KEYS = {b"host", b"sge_job", b"started", b"finished", b"started_at", b"finished_at"}
RUN_COMMITS = set()      # the runs' own pipeline commits (old and new), filled by compare()


def git(*args, text=False):
    r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=text)
    return r


OLD_ROOT = [None]      # a directory holding the old harvests; when None they are read from git at --old-ref


def read_tree(base):
    out = {}
    if os.path.isdir(base):
        for dp, dn, fn in os.walk(base):
            for f in fn:
                p = os.path.join(dp, f)
                out[os.path.relpath(p, base)] = open(p, "rb").read()
    return out


def old_files(ref, run):
    if OLD_ROOT[0]:
        return read_tree(os.path.join(OLD_ROOT[0], run))
    base = f"tests/integration/runs/{run}/"
    r = git("ls-tree", "-r", "--name-only", ref, "--", base, text=True)
    out = {}
    for f in r.stdout.split():
        b = git("show", f"{ref}:{f}")
        if b.returncode == 0:
            out[f[len(base):]] = b.stdout
    return out


NEW_ROOT = [os.path.join(REPO, "tests", "integration", "runs")]


def new_files(run):
    return read_tree(os.path.join(NEW_ROOT[0], run))


def normalise(rel, data):
    """Remove what differs between two runs of the same code: the run's own commit, the code checkout's location, the
    run roots, driver job directories, wall-clock times, the host, the SGE job and step durations. Other digests and
    commits (a baseline commit, TIGER's upstream commit, an input's sha256) are content and are kept."""
    d = CODE_RE.sub(b"<CODE>", data)
    d = ROOT_RE.sub(b"<RUNROOT>", d)
    d = JOB_RE.sub(b"<JOBDIR>", d)
    for t in TIME_RES:
        d = t.sub(b"<TIME>", d)
    for c in RUN_COMMITS:
        d = re.sub(rb"\b" + c.encode() + rb"\b", b"<COMMIT>", d)
        d = re.sub(rb"\b" + c[:7].encode() + rb"[0-9a-f]{0,5}\b", b"<COMMIT>", d)
    name = os.path.basename(rel)
    lines = d.split(b"\n")
    if name in ("run_info.tsv", "info.tsv", "environment.tsv", "status.tsv"):
        lines = [l for l in lines if l.split(b"\t")[0] not in VOLATILE_KEYS]
    if name == "steps.tsv" and lines and lines[0].split(b"\t")[-1] == b"seconds":
        lines = [b"\t".join(l.split(b"\t")[:-1]) for l in lines]
    return b"\n".join(lines)


def run_commits(ref):
    """The pipeline_commit values recorded by the old (git ref) and new (working tree) harvests."""
    out = set()
    for run in RUNS:
        for name in ("logs/run_info.tsv", "info.tsv", "environment.tsv"):
            newp = os.path.join(NEW_ROOT[0], run, name)
            oldp = os.path.join(OLD_ROOT[0], run, name) if OLD_ROOT[0] else None
            olddata = (open(oldp, "rb").read() if os.path.isfile(oldp) else b"") if oldp else \
                git("show", f"{ref}:tests/integration/runs/{run}/{name}").stdout
            for data in (olddata,
                         open(newp, "rb").read() if os.path.isfile(newp) else b""):
                for l in data.split(b"\n"):
                    f = l.split(b"\t")
                    if len(f) >= 2 and f[0] == b"pipeline_commit" and re.fullmatch(rb"[0-9a-f]{40}", f[1].strip()):
                        out.add(f[1].strip().decode())
    return out


def tsv_rows(data):
    text = data.decode("utf-8", "replace")
    return [r for r in csv.reader(io.StringIO(text), delimiter="\t")]


KEY_COLUMNS = ("island_uid", "island", "family_id", "genome", "gid", "component", "key", "step")


def table_diff(old, new):
    """Rows added/removed (as whole rows); rows are keyed by the first of KEY_COLUMNS the header has (else column 1),
    and for a key present on both sides the columns that changed are listed."""
    a, b = tsv_rows(old), tsv_rows(new)
    if not a or not b or a[0] != b[0]:
        return {"header_changed": bool(a and b and a[0] != b[0]), "rows_old": len(a) - 1, "rows_new": len(b) - 1}
    head = a[0]
    ki = next((head.index(k) for k in KEY_COLUMNS if k in head), 0)
    sa, sb = {tuple(r) for r in a[1:]}, {tuple(r) for r in b[1:]}
    gone, added = sa - sb, sb - sa
    key = lambda r: r[ki] if ki < len(r) else ""
    cols = set()
    ka = {}
    for r in gone:
        ka.setdefault(key(r), []).append(r)
    for r in added:
        for o in ka.get(key(r), [])[:1]:
            cols |= {head[i] for i in range(min(len(o), len(r))) if o[i] != r[i]}
    keys = sorted({key(r) for r in gone} | {key(r) for r in added})
    return {"rows_old": len(a) - 1, "rows_new": len(b) - 1, "removed": len(gone), "added": len(added),
            "key_column": head[ki], "changed_columns": sorted(cols), "changed_keys": keys, "header": head}


def load_rules(path):
    if not os.path.isfile(path):
        return []
    with open(path) as fh:
        return [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]


PANEL_CACHE = {}


def panel_draws(paths):
    """{gid: set of island keys called in any old draw (label old or recorded)} from seed_experiment collect output."""
    key = tuple(paths)
    if key not in PANEL_CACHE:
        out = {}
        for p in paths:
            fp = p if os.path.isabs(p) else os.path.join(REPO, p)
            with open(fp) as fh:
                for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
                    if r["label"] in ("old", "recorded") and r["file"] == "__islands__" and r["digest"] not in ("none", "MISSING"):
                        out.setdefault(r["gid"], set()).update(r["digest"].split(","))
        PANEL_CACHE[key] = out
    return PANEL_CACHE[key]


def one_condition(cond, diff, old, new, ctx, rel):
    if cond == "any":
        return True
    if cond.startswith("columns_subset:"):
        allowed = set(cond.split(":", 1)[1].split(","))
        return not diff.get("header_changed") and set(diff.get("changed_columns", [])) <= allowed \
            and diff.get("rows_old") == diff.get("rows_new") and diff.get("removed") == diff.get("added")
    if cond.startswith("keys_subset:"):
        allowed = set(cond.split(":", 1)[1].split(","))
        return not diff.get("header_changed") and bool(diff.get("changed_keys")) and set(diff["changed_keys"]) <= allowed
    if cond == "permuted":
        return old is not None and new is not None and sorted(old.split(b"\n")) == sorted(new.split(b"\n"))
    if cond.startswith("mask:"):
        pat, _, repl = cond[5:].partition("=")
        return old is not None and new is not None and \
            re.sub(pat.encode(), repl.encode(), old) == re.sub(pat.encode(), repl.encode(), new)
    if cond.startswith("keys_in:"):
        # every changed row belongs to an island whose call changed (key island_uid) or to its genome (key genome)
        what, _, mask = cond[8:].partition(":")
        o2, n2 = old, new
        if mask:
            pat, _, repl = mask.partition("=")
            o2, n2 = re.sub(pat.encode(), repl.encode(), old), re.sub(pat.encode(), repl.encode(), new)
        if o2 == n2:
            return False     # nothing left once masked: the mask's own rule explains it, not the changed calls
        d = table_diff(o2, n2) if rel.endswith(".tsv") else {}
        keys = set(d.get("changed_keys", []))
        if not keys or d.get("header_changed"):
            return False
        if what == "genomes":
            return d.get("key_column") in ("genome", "accession") and bool(ctx["genomes"]) and keys <= ctx["genomes"]
        if what == "families":
            fam = ctx["fam_members"]
            return d.get("key_column") == "family_id" and all(fam.get(k, set()) & ctx["islands"] for k in keys)
        if d.get("key_column") == "island_uid":
            return bool(ctx["islands"]) and keys <= ctx["islands"]
        # renamed sequence IDs of the MGE screen (isl000038, isl000038||full, isl000038_12), mapped back to islands
        mapped = set()
        for k in keys:
            m = ISL_RE.match(k)
            if not m or m.group(1) not in ctx["isl_map"]:
                return False
            mapped.add(ctx["isl_map"][m.group(1)])
        return bool(ctx["islands"]) and mapped <= ctx["islands"]
    if cond == "calls_changed":
        return bool(ctx["islands"])
    if cond.startswith("calls_in_draws:"):
        # every changed call: the genome was run under several hash seeds with the old code, and both its old and its
        # new call are among those draws (the new code's call is one of the old code's hash-order outcomes)
        draws = panel_draws(cond.split(":", 1)[1].split(","))
        if not ctx["changes"]:
            return False
        for uid, (q, r) in ctx["changes"].items():
            g = (r or q)["genome"]
            if g not in draws:
                return False
            if any(x is not None and island_key(x) not in draws[g] for x in (q, r)):
                return False
        return True
    return False


def rule_holds(rule, diff, old=None, new=None, ctx=None, rel=""):
    """A rule's condition, tested on the measured difference; conditions joined by ' & ' must all hold.
       any                         the file pattern alone
       columns_subset:a,b          same rows and header; only columns a, b changed
       keys_subset:k1,k2           only the rows keyed k1, k2 changed (key: the table's first KEY_COLUMNS column)
       permuted                    the same lines in a different order (an ordering change only)
       mask:REGEX=REPL             identical once REGEX is replaced by REPL on both sides
       keys_in:islands[:RE=REPL]   (after the optional mask) rows differ, and only rows of islands whose call changed
                                   (key island_uid, or the MGE screen's renamed IDs via results/mge/island_seq_map.tsv)
       keys_in:families            only rows of families (key family_id) that have an island whose call changed
       keys_in:genomes[:RE=REPL]   (after the optional mask) rows differ, and only rows of genomes with a changed call
       calls_changed               the run has at least one changed call (for tables aggregated over all islands)
       calls_in_draws:TSV[,TSV]    every changed call's old and new island are among the old-code draws of its
                                   genome in the seed-experiment evidence (tools/seed_experiment.py collect)"""
    ctx = ctx or {"islands": set(), "genomes": set(), "changes": {}}
    return all(one_condition(c.strip(), diff, old, new, ctx, rel) for c in rule.get("condition", "any").split(" & "))


def manifest_lines(data):
    out = {}
    for l in data.decode("utf-8", "replace").splitlines():
        f = l.split(None, 1)
        if len(f) == 2:
            q = f[1].strip().lstrip("*")
            out[q[2:] if q.startswith("./") else q] = f[0]
    return out


def derived_check(rel, o, n, status_of):
    """MANIFEST.sha256 and files.tsv (name, size) restate other harvested files: each of their changed entries must be
    explained by that file's own comparison (it differs, or - for a size - it is identical once times are removed)."""
    name, d = os.path.basename(rel), os.path.dirname(rel)
    if name == "MANIFEST.sha256":
        a, b = manifest_lines(o), manifest_lines(n)
        bad = [p for p in set(a) | set(b) if a.get(p) != b.get(p) and status_of(p) == "identical"]
        return ("derived", "digests of the files listed (each compared on its own row)") if not bad else \
            ("changed", f"UNATTRIBUTED: manifest digest changed but the file is identical: {sorted(bad)[:3]}")
    if name == "files.tsv":
        a = dict(r[:2] for r in tsv_rows(o) if len(r) >= 2)
        b = dict(r[:2] for r in tsv_rows(n) if len(r) >= 2)
        changed = [p for p in set(a) | set(b) if a.get(p) != b.get(p)]
        unexplained = [p for p in changed if status_of(os.path.join(d, p)) in ("identical", None)]
        if not unexplained:
            return ("derived", "sizes of the files listed (each compared on its own row)")
        return None
    return None


def call_changes(o, n):
    """Islands of results/island_calls.tsv that differ between the runs (row changed, added or removed; run metadata
    normalised), as {island_uid: (old row dict | None, new row dict | None)}."""
    rel = "results/island_calls.tsv"
    if rel not in o or rel not in n:
        return {}
    a = {r["island_uid"]: r for r in tsv_dicts(normalise(rel, o[rel]))}
    b = {r["island_uid"]: r for r in tsv_dicts(normalise(rel, n[rel]))}
    return {k: (a.get(k), b.get(k)) for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)}


ISL_RE = re.compile(r"^(isl\d{6})(?![0-9])")


def id_map(o, n, rel, k, v):
    """{k: v} from a mapping table of both runs (old first, new wins)."""
    out = {}
    for side in (o, n):
        if rel in side:
            for r in tsv_dicts(side[rel]):
                if r.get(k) and r.get(v):
                    out[r[k]] = r[v]
    return out


def members(o, n):
    """{family_id: set of island_uid} from results/families/island_families.tsv of both runs."""
    out = {}
    for side in (o, n):
        rel = "results/families/island_families.tsv"
        if rel in side:
            for r in tsv_dicts(side[rel]):
                out.setdefault(r.get("family_id", ""), set()).add(r.get("island_uid", ""))
    return out


def tsv_dicts(data):
    rows = tsv_rows(data)
    if not rows:
        return []
    return [dict(zip(rows[0], r)) for r in rows[1:] if r]


def island_key(r):
    """ID:contig:start-end, the form of seed_experiment.py's __islands__ rows."""
    return f"{r['island_id']}:{r['replicon']}:{r['start']}-{r['end']}"


def compare(ref, rules):
    RUN_COMMITS.clear(); RUN_COMMITS.update(run_commits(ref))
    rows = []
    for run in RUNS:
        o, n = old_files(ref, run), new_files(run)
        changes = call_changes(o, n)
        ctx = {"islands": set(changes), "changes": changes,
               "genomes": {(r or q)["genome"] for q, r in changes.values()},
               "isl_map": id_map(o, n, "results/mge/island_seq_map.tsv", "new_id", "island_uid"),
               "fam_members": members(o, n)}
        status = {}
        diffs = {}
        no, nn = {}, {}
        for rel in sorted(set(o) | set(n)):
            if rel in o and rel in n and o[rel] != n[rel]:
                no[rel], nn[rel] = normalise(rel, o[rel]), normalise(rel, n[rel])
            if rel not in o or rel not in n:
                status[rel] = "added" if rel not in o else "removed"
            elif o[rel] == n[rel]:
                status[rel] = "identical"
            elif no[rel] == nn[rel]:
                status[rel] = "metadata"
            else:
                status[rel] = "changed"
                diffs[rel] = table_diff(no[rel], nn[rel]) if rel.endswith(".tsv") else {}
        def status_of(p, _s=status):
            return _s.get(p)
        for rel in sorted(status):
            st, diff = status[rel], diffs.get(rel, {})
            attribution, evidence = "", ""
            if st == "changed" and os.path.basename(rel) in ("MANIFEST.sha256", "files.tsv"):
                got = derived_check(rel, o[rel], n[rel], status_of)
                if got:
                    st, attribution = got[0], got[1]
            if attribution:
                pass
            elif st in ("changed", "added", "removed"):
                for rule in rules:
                    if rule["run"] in (run, "*") and fnmatch.fnmatch(rel, rule["file"]) and rule_holds(rule, diff, no.get(rel), nn.get(rel), ctx, rel):
                        attribution, evidence = rule["attribution"], rule.get("evidence", "")
                        break
                else:
                    attribution = "UNATTRIBUTED"
            elif st == "metadata":
                attribution = "none (run metadata only: commit, code location, run root, times, host)"
            else:
                attribution = "none"
            rows.append({"run": run, "file": rel, "status": st, "attribution": attribution, "evidence": evidence,
                         "detail": json.dumps({k: v for k, v in diff.items() if k != "header"}, sort_keys=True) if diff else ""})
    return rows


def render(rows, ref):
    tsv = io.StringIO()
    w = csv.DictWriter(tsv, fieldnames=["run", "file", "status", "attribution", "evidence", "detail"], delimiter="\t",
                       lineterminator="\n")
    w.writeheader(); w.writerows(rows)
    L = ["# Follow-up effects: the 2026-10-19 runs (7234c7c) vs the follow-up runs\n",
         f"Generated by `tests/integration/followup_effects.py` from the harvests at `{ref}` (old) and in the working "
         "tree (new). Every harvested file is compared; changed files are attributed by "
         "`tests/integration/followup_rules.tsv`.\n"]
    counts = {}
    for r in rows:
        counts.setdefault(r["run"], {}).setdefault(r["status"], 0)
        counts[r["run"]][r["status"]] += 1
    L.append("| run | identical | metadata only | derived | changed | added | removed |\n|---|---|---|---|---|---|---|")
    for run in RUNS:
        c = counts.get(run, {})
        L.append(f"| {run} | {c.get('identical', 0)} | {c.get('metadata', 0)} | {c.get('derived', 0)} | {c.get('changed', 0)} | "
                 f"{c.get('added', 0)} | {c.get('removed', 0)} |")
    L.append("\n## Changed, added and removed files\n")
    L.append("| run | file | status | attribution | evidence |\n|---|---|---|---|---|")
    for r in rows:
        if r["status"] in ("changed", "added", "removed"):
            L.append(f"| {r['run']} | `{r['file']}` | {r['status']} | {r['attribution']} | {r['evidence']} |")
    bad = [r for r in rows if r["attribution"].startswith("UNATTRIBUTED")]
    L.append(f"\n{len(bad)} unattributed file(s).\n")
    return "\n".join(L) + "\n", tsv.getvalue(), bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--old-ref", default="7e7c0d2")
    ap.add_argument("--rules", default=RULES)
    ap.add_argument("--out", default=OUT_MD)
    ap.add_argument("--tsv", default=OUT_TSV)
    ap.add_argument("--new-root", default=NEW_ROOT[0], help="directory holding the new harvests (default: the working tree's)")
    ap.add_argument("--old-root", help="directory holding the old harvests instead of git at --old-ref (tests)")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    NEW_ROOT[0] = os.path.abspath(a.new_root)
    OLD_ROOT[0] = os.path.abspath(a.old_root) if a.old_root else None
    rows = compare(a.old_ref, load_rules(a.rules))
    md, tsv, bad = render(rows, a.old_ref)
    if a.check:
        errs = []
        for path, text in ((a.out, md), (a.tsv, tsv)):
            if not os.path.isfile(path) or open(path).read() != text:
                errs.append(f"{os.path.relpath(path, REPO)} is not current (regenerate)")
        errs += [f"UNATTRIBUTED: {r['run']} {r['file']}" for r in bad]
        print("\n".join(errs[:40]) if errs else "FOLLOWUP_EFFECTS_OK")
        return 1 if errs else 0
    open(a.out, "w").write(md); open(a.tsv, "w").write(tsv)
    print(f"wrote {os.path.relpath(a.out, REPO)}, {os.path.relpath(a.tsv, REPO)}; {len(bad)} unattributed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
