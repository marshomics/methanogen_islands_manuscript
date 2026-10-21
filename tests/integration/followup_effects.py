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
import collections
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
ROOT_RE = re.compile(rb"/ebio/abt3_scratch/jmarsh/software/science/integration/(?:runs|latent|latent_calling|latent_cargo)_[0-9a-f]{7,40}(?:_dest|/work(?=/))?")
# (the 2026-10-19 latent calling run worked in latent_<sha>/work; the follow-up's in latent_calling_<sha> itself)
JOB_RE = re.compile(rb"/ebio/abt3_scratch/jmarsh/software/science/\.claude-science/jobs/[0-9a-f-]{36}")
TIME_RES = [re.compile(rb"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}(?::\d{2}(?:[.,]\d+)?)?(?:Z|[+-]\d{2}:?\d{2})?"),  # ISO 8601
            re.compile(rb"\b(?:Mon|Tue|Wed|Thu|Fri|Sat|Sun) [A-Z][a-z]{2} +\d{1,2} \d{2}:\d{2}:\d{2}(?: [A-Z]{3,4})?(?: \d{4})?"),
            re.compile(rb"\d{4}-\d{2}-\d{2}/\d{2}:\d{2}:\d{2}"),                                 # TIGER 'Called on'
            re.compile(rb"\b\d{2}/\d{2}/\d{4} \d{2}:\d{2}:\d{2}"),                                # makeblastdb
            re.compile(rb"(?<=in )\d+(?:\.\d+)? seconds"),                                         # makeblastdb
            re.compile(rb"(?<=Dates changed from 01-JAN-2019 to )\d{2}-[A-Z]{3}-\d{4}")]          # tbl2asn-forever
JOBTMP_RE = re.compile(rb"/tmp/[A-Za-z0-9_.-]+/mi_integ_\d+/")       # the SGE job's own temporary directory
SKANI_TMP_RE = re.compile(rb"island_seqs_[A-Za-z0-9_]+/(\d+\.fa)")
VOLATILE_KEYS = {b"host", b"sge_job", b"started", b"finished", b"started_at", b"finished_at"}
FIELD_CAP = 300          # run_pipeline.sh clean_field() keeps the first 300 characters of a logged field
CAP_KEEP = 200           # of a capped field, the part both runs contain whatever the checkout path's length
RUN_COMMITS = set()      # the runs' own pipeline commits (old and new), filled by compare()
RUN_COMMIT_PAIR = {}     # run -> (old pipeline commit, new pipeline commit), from logs/run_info.tsv
MORTY_CHECKS = os.path.join(REPO, "tests", "integration", "followup_morty_checks.tsv")
# figure-only edits a derived table's script may carry between the two runs (follow-up figure fixes)
FIGURE_ONLY = [re.compile(r',\s*layout="constrained"')]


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
    if os.path.basename(rel) == "steps.tsv":
        data = cap_fields(data)
    d = CODE_RE.sub(b"<CODE>", data)
    d = JOBTMP_RE.sub(b"<JOBTMP>/", d)
    d = SKANI_TMP_RE.sub(rb"island_seqs_<TMP>/\1", d)      # mkdtemp's random name; the file ordinal is kept
    d = ROOT_RE.sub(b"<RUNROOT>", d)
    d = JOB_RE.sub(b"<JOBDIR>", d)
    for t in TIME_RES:
        d = t.sub(b"<TIME>", d)
    for c in RUN_COMMITS:
        d = re.sub(rb"\b" + c.encode() + rb"\b", b"<COMMIT>", d)
        d = re.sub(rb"\b" + c[:7].encode() + rb"[0-9a-f]{0,5}\b", b"<COMMIT>", d)
    name = os.path.basename(rel)
    lines = d.split(b"\n")
    if name == "shim_calls.tsv":      # first column: the call's time (epoch seconds)
        lines = [re.sub(rb"^\d{9,11}\t", b"<EPOCH>\t", l) for l in lines]
    if name == "driver.log":          # step table: rc, then the step's wall-clock seconds
        lines = [re.sub(rb"(rc=\d+\s+)\d+s(\s)", rb"\1<SECONDS>\2", l) for l in lines]
    if name.endswith(".log") and any(re.match(rb"^tool\s+version\s+status\s+rc\s+seconds\s", l) for l in lines):
        # tools table printed by annotate_cargo.sh: tool, version, status, rc, seconds, n_records, command
        lines = [re.sub(rb"^(\S+\s+\S+\s+\S+\s+-?\d+\s+)\d+(\s+\d+\s)", rb"\1<SECONDS>\2", l) for l in lines]
    if name in ("run_info.tsv", "info.tsv", "environment.tsv", "status.tsv"):
        lines = [l for l in lines if l.split(b"\t")[0] not in VOLATILE_KEYS]
    if rel.endswith(".tsv") and lines and b"seconds" in lines[0].split(b"\t"):
        k = lines[0].split(b"\t").index(b"seconds")      # wall-clock seconds of a step or tool: run metadata
        lines = [b"\t".join(f[:k] + f[k + 1:]) if len(f) > k else l for l, f in ((l, l.split(b"\t")) for l in lines)]
    return b"\n".join(lines)


def cap_fields(data):
    """A logged field cut at FIELD_CAP characters ends earlier when the checkout path in it is longer: keep the first
    CAP_KEEP characters after path normalisation, marked, so that the two runs compare what both contain."""
    out = []
    for line in data.split(b"\n"):
        f = line.split(b"\t")
        for i, x in enumerate(f):
            if len(x) == FIELD_CAP:
                y = CODE_RE.sub(b"<CODE>", ROOT_RE.sub(b"<RUNROOT>", x))
                f[i] = y[:CAP_KEEP] + b"<CAPPED>"
        out.append(b"\t".join(f))
    return b"\n".join(out)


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


def run_commit_pair(ref, run):
    """(old, new) pipeline_commit of one run, from its harvests' run metadata (logs/run_info.tsv, info.tsv or
    environment.tsv)."""
    got = []
    for side in ("old", "new"):
        val = None
        for name in ("logs/run_info.tsv", "info.tsv", "environment.tsv"):
            if side == "new":
                pth = os.path.join(NEW_ROOT[0], run, name)
                data = open(pth, "rb").read() if os.path.isfile(pth) else b""
            elif OLD_ROOT[0]:
                pth = os.path.join(OLD_ROOT[0], run, name)
                data = open(pth, "rb").read() if os.path.isfile(pth) else b""
            else:
                data = git("show", f"{ref}:tests/integration/runs/{run}/{name}").stdout
            for l in data.split(b"\n"):
                f = l.split(b"\t")
                if len(f) >= 2 and f[0] == b"pipeline_commit" and re.fullmatch(rb"[0-9a-f]{40}", f[1].strip()):
                    val = f[1].strip().decode()
            if val:
                break
        got.append(val)
    return tuple(got)


def uid_tiger_map(o, n):
    """{island_uid: genome|TIGER island ID} from both runs' results/island_calls.tsv."""
    out = {}
    for files in (o, n):
        data = files.get("results/island_calls.tsv")
        if data:
            for r in csv.DictReader(io.StringIO(data.decode("utf-8", "replace")), delimiter="\t"):
                if r.get("island_uid") and r.get("genome") and r.get("tiger_island_id"):
                    out[r["island_uid"]] = f"{r['genome']}|{r['tiger_island_id']}"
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


TMP_FA = re.compile(rb"(?:/tmp/[A-Za-z0-9_.-]+/mi_integ_\d+/|<JOBTMP>/)island_seqs_(?:<TMP>|[A-Za-z0-9_]+)/\d+\.fa")    # mkdtemp(prefix='island_seqs_')
ISL_ANY = re.compile(rb"isl(\d{6})")
PRODIGAL_ID = re.compile(rb"\bID=(\d+)_(\d+)")
INT_LIST = re.compile(rb"(?:[A-Za-z0-9_-]+\.\d+:\d+-\d+)(?:,[A-Za-z0-9_-]+\.\d+:\d+-\d+)+")
TNP_SERIAL = re.compile(rb"Tnp_(\w+)\.\d+")
FASTA_DIGESTS = [re.compile(rb'("input_md5": ")[0-9a-f]{32}(")'),
                 re.compile(rb"(^|\n)((?:input|map|renamed)_sha256\t)[0-9a-f]{64}"),
                 re.compile(rb"(- (?:input|map|renamed)_sha256: |island_fasta_sha256\t)[0-9a-f]{64}")]


def t_renamed(data, side, ctx):
    m = ctx["isl_old" if side == "old" else "isl_new"]
    data = ISL_ANY.sub(lambda x: ("<" + m.get("isl" + x.group(1).decode(), "isl" + x.group(1).decode()) + ">").encode(),
                       data)
    return PRODIGAL_ID.sub(lambda x: ("ID=<" + m.get("isl%06d" % int(x.group(1)), x.group(1).decode()) + ">_"
                                      ).encode() + x.group(2), data)


def t_drop_changed(data, side, ctx):
    bad = [u.encode() for u in ctx["islands"]]
    return b"\n".join(l for l in data.split(b"\n") if not any(u in l for u in bad))


TRANSFORMS = {
    # the skani work files: a temporary directory per job, files numbered in the island FASTA's order
    "tmpfa": lambda d, side, ctx: TMP_FA.sub(b"<ISLAND_FASTA>", d),
    # the MGE screen's sequence IDs (isl000038, isl000038||full, isl000038_12, prodigal's ID=38_12), mapped back to
    # the islands through each run's own results/mge/island_seq_map.tsv
    "renamed": t_renamed,
    # a TIGER integrase list (type.serial:start-end,...) in sorted order
    "intorder": lambda d, side, ctx: INT_LIST.sub(lambda x: b",".join(sorted(x.group(0).split(b","))), d),
    # transposase serials (tater.pl)
    "tnp": lambda d, side, ctx: TNP_SERIAL.sub(rb"Tnp_\1.N", d),
    # digests of the island FASTA and its renamed copy, whose record order follows the island order
    "fasta_digests": lambda d, side, ctx: FASTA_DIGESTS[2].sub(rb"\1<DIGEST>", FASTA_DIGESTS[1].sub(
        rb"\1\2<DIGEST>", FASTA_DIGESTS[0].sub(rb"\1<DIGEST>\2", d))),
    # rows that mention an island whose call changed (they are attributed to that change by its own rule)
    "drop_changed": t_drop_changed,
    "sort_lines": lambda d, side, ctx: b"\n".join(sorted(d.split(b"\n"))),
    # Perl warnings cite the script's line and the input line (both moved: patch 13 edited the scripts, the input
    # rows are in another order)
    "perl_lines": lambda d, side, ctx: re.sub(rb"(\.pl line |<\w+> line )\d+", rb"\1<N>", d),
    # TIGER's reference genome of a call (gnm=): only with the gnm_in_draws condition
    "mask_gnm": lambda d, side, ctx: re.sub(rb"gnm=[^;\t\n]+", b"gnm=<REF>", d),
    # DefenseFinder numbers systems across all replicons in input order (sys_id = replicon_model_<n>)
    "df_serials": lambda d, side, ctx: re.sub(rb"((?:^|\t)[^\t\n]+?_[A-Za-z0-9.]+)_\d+(?=\t|\n|$)", rb"\1_<N>", d,
                                            flags=re.M),
    # DefenseFinder: hit_pos is a protein's position in the input, sys_id ends in a serial over all replicons in input
    # order (both follow the island order)
    "df_cols": lambda d, side, ctx: t_df_cols(d),
    # skani reports a pair in the order of its input files: one orientation per pair (names sorted), the two
    # alignment fractions swapped with it
    "skani_pairs": lambda d, side, ctx: t_skani_pairs(d),
}


def t_df_cols(data):
    lines = data.split(b"\n")
    if not lines:
        return data
    h = lines[0].split(b"\t")
    ip = h.index(b"hit_pos") if b"hit_pos" in h else None
    isys = h.index(b"sys_id") if b"sys_id" in h else None
    if ip is None and isys is None:
        return data
    out = [lines[0]]
    for l in lines[1:]:
        f = l.split(b"\t")
        if ip is not None and len(f) > ip:
            f[ip] = b"<POS>"
        if isys is not None and len(f) > isys:
            f[isys] = re.sub(rb"_\d+$", b"_<N>", f[isys])
        out.append(b"\t".join(f))
    return b"\n".join(out)


def t_skani_pairs(data):
    lines = data.split(b"\n")
    if not lines or not lines[0].startswith(b"Ref_file\t"):
        return data
    h = lines[0].split(b"\t")
    ix = {c: h.index(c) for c in (b"Ref_file", b"Query_file", b"Align_fraction_ref", b"Align_fraction_query",
                                  b"Ref_name", b"Query_name")}
    out = [lines[0]]
    for l in lines[1:]:
        f = l.split(b"\t")
        if len(f) == len(h) and f[ix[b"Ref_name"]] > f[ix[b"Query_name"]]:
            for a, b in ((b"Ref_file", b"Query_file"), (b"Align_fraction_ref", b"Align_fraction_query"),
                         (b"Ref_name", b"Query_name")):
                f[ix[a]], f[ix[b]] = f[ix[b]], f[ix[a]]
        out.append(b"\t".join(f))
    return b"\n".join(out)


def transformed(spec, old, new, ctx):
    names = [t for t in spec.split("+") if t]
    for t in names:
        if t not in TRANSFORMS:
            raise SystemExit(f"followup_rules: unknown transform {t!r}")
        old, new = TRANSFORMS[t](old, "old", ctx), TRANSFORMS[t](new, "new", ctx)
    return old, new


def close_tables(a, b, rtol):
    """Cell by cell: equal strings, or numbers within rtol (relative) of each other."""
    ra, rb = a.split(b"\n"), b.split(b"\n")
    if len(ra) != len(rb):
        return False
    for la, lb in zip(ra, rb):
        fa, fb = la.split(b"\t"), lb.split(b"\t")
        if len(fa) != len(fb):
            return False
        for x, y in zip(fa, fb):
            if x == y:
                continue
            try:
                u, v = float(x), float(y)
            except ValueError:
                return False
            if abs(u - v) > rtol * max(abs(u), abs(v)):
                return False
    return True


def one_condition(cond, diff, old, new, ctx, rel):
    if cond == "any":
        return True
    if cond.startswith("equal_after:"):
        if old is None or new is None:
            return False
        a, b = transformed(cond.split(":", 1)[1], old, new, ctx)
        return a == b
    if cond.startswith("close_after:"):
        # close_after:RTOL:T1+T2  (the transforms, then numbers within RTOL)
        _, rtol, spec = cond.split(":", 2)
        if old is None or new is None:
            return False
        a, b = transformed(spec, old, new, ctx)
        return close_tables(a, b, float(rtol))
    if cond == "no_changed_calls":
        return not ctx["islands"]
    if cond.startswith("morty_check:"):
        # a check run on morty and recorded in an evidence table (check, run, key, result, detail): result ok
        _, name, path = cond.split(":", 2)
        rows = evidence_rows(path)
        hit = [r for r in rows if r["check"] == name and r["run"] == ctx["run"]]
        return bool(hit) and all(r["result"] == "ok" for r in hit)
    if cond.startswith("lines_added:"):
        # lines_added:NAME:T1+T2 - after the transforms every old line is still there (as a multiset) and every extra
        # line is one of the messages ADDED_LINES[NAME]
        _, name, spec = cond.split(":", 2)
        if old is None or new is None:
            return False
        a, b = transformed(spec, old, new, ctx)
        ca, cb = collections.Counter(a.split(b"\n")), collections.Counter(b.split(b"\n"))
        if ca - cb:
            return False
        extra = cb - ca
        return bool(extra) and all(ADDED_LINES[name].match(l) for l in extra)
    if cond.startswith("attr_draws:"):
        # a TIGER GFF (islesFinal.gff, genome.island.merge.gff): the same islands, and every attribute that differs
        # for an island has both values among the old code's draws of that island (tools/attr_draws.py evidence).
        # A reference hit (REF_DERIVED) outside the draws only where the island's reference genome changed between
        # two of the drawn references and tools/candidate_support.py found the same candidate selected from the same
        # candidates (this run, key <directory>|<suffix>): the same hit, in the other reference's coordinates.
        rows = evidence_rows(cond.split(":", 1)[1])
        ev = {r["key"]: set(r["detail"].split(";")) for r in rows if r["check"] == "attr_draws"}
        same_cand = {r["key"] for r in rows if r["check"] == "candidate_support" and r["run"] == ctx.get("run")
                     and r["result"] == "ok"}
        fname = os.path.basename(rel)
        gid = next((x for x in rel.split("/")[::-1] if x in GENOME_DIRS(ctx) or
                    x.startswith(("GCF_", "GCA_")) or re.match(r"^[GTV]\d+_i\d+$", x)), "")
        A, B = gff_islands(old or b""), gff_islands(new or b"")
        if set(A) != set(B) or not A:
            return False
        differs = False
        for sfx in A:
            ga, gb = A[sfx].get("gnm", ""), B[sfx].get("gnm", "")
            ref_tie = (ga != gb and not {ga, gb} - ev.get(f"{fname}|{gid}|{sfx}|gnm", set())
                       and f"{os.path.dirname(rel)}|{sfx}" in same_cand)
            for k in set(A[sfx]) | set(B[sfx]):
                x, y = A[sfx].get(k, ""), B[sfx].get(k, "")        # an absent attribute is '' (tools/attr_draws.py)
                if x != y:
                    differs = True
                    if {x, y} - ev.get(f"{fname}|{gid}|{sfx}|{k}", set()) and not (k in REF_DERIVED and ref_tie):
                        return False
        # the rest of the file (headers, non-island rows) in any order
        rest = lambda d: sorted(l for l in d.split(b"\n") if b"\tisland\t" not in l)
        return differs and rest(old) == rest(new)
    if cond.startswith("gnm_in_draws:"):
        # every island of this GFF whose reference genome (gnm=) differs: both references are among the old code's
        # hash-seed draws of that island (evidence rows check=gnm_draws, key=<gid>|<island ID>, detail=refs;...)
        rows = {r["key"]: set(r["detail"].split(";")) for r in evidence_rows(cond.split(":", 1)[1])
                if r["check"] == "gnm_draws"}
        gid = next((x for x in rel.split("/") if x.startswith(("GCF_", "GCA_")) or re.match(r"^[GTV]\d+_i\d+", x)), "")
        a, b = gff_refs(old or b""), gff_refs(new or b"")
        changed = [k for k in set(a) | set(b) if a.get(k) != b.get(k)]
        if not changed:
            return False
        return all(f"{gid}|{k}" in rows and {a.get(k), b.get(k)} <= rows[f"{gid}|{k}"] for k in changed)
    if cond.startswith("fasta_records:"):
        # tools/fasta_record_check.py evidence: the run's island FASTAs hold the same records as before, apart from
        # the records of islands whose call changed (their order may differ)
        path = cond.split(":", 1)[1]
        fp = path if os.path.isabs(path) else os.path.join(REPO, path)
        if not os.path.isfile(fp):
            return False
        with open(fp) as fh:
            ev = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")
                  if r["run"] == ctx["run"]]
        if len(ev) < 2:
            return False
        for r in ev:
            if r["same_set"] == "yes":
                continue
            diff = {x for x in (r["only_old"] + "," + r["only_new"]).split(",") if x}
            if not diff or not diff <= ctx["islands"]:
                return False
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
        if what == "record_genomes":
            rg = ctx.get("record_genomes", set())
            return d.get("key_column") in ("genome", "accession") and bool(rg) and keys <= rg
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
    if cond.startswith("records_in:"):
        # records_in:TSV:COLS[:T1+T2]  rows of a per-island table (column island_uid) that differ after the transforms
        # differ only in COLS, and only for islands whose TIGER record change tools/island_change_check.py explains
        # (check island_change, this run, result ok; key genome|TIGER island ID, mapped through island_calls.tsv)
        _, path, cols, *spec = cond.split(":", 3)
        if old is None or new is None:
            return False
        head, head_new = (tsv_rows(old) or [[]])[0], (tsv_rows(new) or [[]])[0]
        if head != head_new or "island_uid" not in head:
            return False
        a, b = transformed(spec[0], old, new, ctx) if spec else (old, new)
        hl = "\t".join(head)
        # the transforms may reorder lines (sort_lines): the header is found by content, not position
        body = lambda d: [l.split("\t") for l in d.decode("utf-8", "replace").split("\n") if l and l != hl]
        cols = set(cols.split(","))
        if not cols <= set(head):
            return False
        ca, cb = collections.Counter(map(tuple, body(a))), collections.Counter(map(tuple, body(b)))
        da, db = ca - cb, cb - ca
        if not da and not db:
            return False
        mask = lambda rows: collections.Counter(tuple("*" if h in cols else v for h, v in zip(head, r)) for r in rows.elements())
        if mask(da) != mask(db):
            return False
        ok = {r["key"] for r in evidence_rows(path) if r["check"] == "island_change" and r["run"] == ctx.get("run")
              and r["result"] == "ok"}
        ui = head.index("island_uid")
        uids = {r[ui] for r in list(da) + list(db)}
        return all(ctx.get("uid_tiger", {}).get(u) in ok for u in uids)
    if cond.startswith("derived:"):
        # derived:S1[+S2]  a table the run computes from other harvested tables with S1 (S2 ...; repository paths): the scripts are
        # the same in both runs' commits (apart from FIGURE_ONLY edits), and every other file of this run that no
        # rule explains is itself derived this way (decided in compare()'s second pass, ctx['derived_ok'])
        if not ctx.get("second_pass"):
            return False
        return all(script_unchanged(ctx["run"], s) for s in cond.split(":", 1)[1].split("+")) and ctx["derived_ok"]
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


def script_unchanged(run, script):
    """The script (a repository path such as bin/compare_groups.py or run_pipeline.sh) is the same at the run's old
    and new pipeline commits, apart from comment lines and FIGURE_ONLY edits (a changed line equal to its
    counterpart once those are removed)."""
    old_c, new_c = RUN_COMMIT_PAIR.get(run, (None, None))
    if not old_c or not new_c:
        return False
    texts = []
    for c in (old_c, new_c):
        r = git("show", f"{c}:{script}", text=True)
        if r.returncode != 0:
            return False
        lines = [l for l in r.stdout.split("\n") if not l.strip().startswith("#")]
        for pat in FIGURE_ONLY:
            lines = [pat.sub("", l) for l in lines]
        texts.append([l.split("  #")[0].rstrip() for l in lines])
    return texts[0] == texts[1]


def evidence_rows(path):
    fp = path if os.path.isabs(path) else os.path.join(REPO, path)
    if not os.path.isfile(fp):
        return []
    with open(fp) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def GENOME_DIRS(ctx):
    return ctx.get("genome_dirs", set())


# attributes of a TIGER island that restate its reference hit in the reference genome's coordinates
# (tools/candidate_support.py sets these and gnm aside)
REF_DERIVED = ("OU", "q1", "q2")


def gff_islands(data):
    """{island suffix: attributes incl. start/end and the GFF columns _source/_score/_strand/_phase} of a TIGER GFF (as
    tools/attr_draws.py reads it)."""
    out = {}
    for l in data.decode("utf-8", "replace").splitlines():
        f = l.split("\t")
        if len(f) > 8 and f[2] == "island":
            kv = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            kv["start"], kv["end"] = f[3], f[4]
            kv["_source"], kv["_score"], kv["_strand"], kv["_phase"] = f[1], f[5], f[6], f[7]
            iid = kv.get("ID", "")
            out[iid.split(".", 1)[1] if "." in iid else iid] = kv
    return out


def gff_refs(data):
    """{island ID: gnm} of a TIGER GFF."""
    out = {}
    for l in data.decode("utf-8", "replace").splitlines():
        f = l.split("\t")
        if len(f) > 8 and f[2] == "island":
            kv = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            out[kv.get("ID", "")] = kv.get("gnm", "")
    return out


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
       no_changed_calls            the run has no changed call
       equal_after:T1+T2           identical once the named transforms (TRANSFORMS) are applied to both sides
       close_after:RTOL:T1+T2      as equal_after, numbers compared within relative tolerance RTOL
       morty_check:NAME:TSV        an evidence row (check NAME, this run) with result ok
       lines_added:NAME:T1+T2      after the transforms the old lines are all there and every extra line is one of
                                   the messages ADDED_LINES[NAME] (a patched step's own output)
       attr_draws:TSV              a TIGER GFF with the same islands, every changed attribute (coordinates included)
                                   among the old code's draws of that island (tools/attr_draws.py)
                                   or a reference hit (REF_DERIVED) whose island changed between two drawn
                                   references, the same candidate selected (tools/candidate_support.py)
       gnm_in_draws:TSV            every changed reference genome (gnm=) of a TIGER GFF: old and new reference are
                                   among the old code's draws of that island (evidence rows check=gnm_draws)
       fasta_records:TSV           tools/fasta_record_check.py evidence: the run's island FASTAs hold the same records
                                   as before, apart from those of islands with a changed call
       records_in:TSV:COLS[:T1+T2] after the transforms, rows of a per-island table differ only in columns COLS and
                                   only for islands whose TIGER record change tools/island_change_check.py explains
       keys_in:record_genomes      only rows of genomes with a changed call or an explained record change
       derived:S1[+S2]             a table computed from other harvested tables by S1 (S2 ...; repository paths), unchanged between
                                   the runs' commits apart from FIGURE_ONLY edits, when every other unexplained file
                                   of the run is derived this way too (second pass)
       calls_in_draws:TSV[,TSV]    every changed call's old and new island are among the old-code draws of its
                                   genome in the seed-experiment evidence (tools/seed_experiment.py collect)"""
    ctx = ctx or {"islands": set(), "genomes": set(), "changes": {}}
    return all(one_condition(c.strip(), diff, old, new, ctx, rel) for c in rule.get("condition", "any").split(" & "))


LOG_LIKE = (".log", ".err", ".out", ".domtbl", ".tbl", ".sh", ".list", "cmd.txt")

# messages a patched step adds to a log
ADDED_LINES = {
    # patch 14: ice.pl annotates the island (integrase_finder.pl, tater.pl) before searching ICE.hmm
    "ice_annotation": re.compile(
        rb"^(?:Command 'perl <CODE>/TIGER/bin/integrase_finder\.pl .*' succeeded|"
        rb"Running command: perl <CODE>/TIGER/bin/integrase_finder\.pl .*|\d+ gff lines|\d+ gffs|"
        rb"\d+ integrases after removal of \d+ xers|"
        rb"\d+ phage integrases after removal of \d+ integrons and \d+ with better non-int Pfam calls|"
        rb"\d+ reference Int-associated domains|\d+ tyrosine recombinase family members|112: \S+)$"),
}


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
        if any(status_of(os.path.join(d, p)) == "identical" for p in changed):
            return None      # a listed size changed although the harvested file did not
        unharvested = sorted(p for p in changed if status_of(os.path.join(d, p)) is None)
        note = "sizes of the files listed; a harvested file is compared on its own row"
        if unharvested:
            note += (f"; {len(unharvested)} listed file(s) are not harvested and were not compared (logs, BLAST "
                     f"aliases, job files and TIGER intermediates, which embed paths and follow the calling's order): "
                     + ", ".join(unharvested[:4]) + (" ..." if len(unharvested) > 4 else ""))
        return ("derived", note)
    return None


def call_changes(o, n):
    """Islands of results/island_calls.tsv whose call differs between the runs (CALL_COLUMNS changed, or the island is
    only in one run), as {island_uid: (old row dict | None, new row dict | None)}."""
    rel = "results/island_calls.tsv"
    if rel not in o or rel not in n:
        return {}
    a = {r["island_uid"]: r for r in tsv_dicts(normalise(rel, o[rel]))}
    b = {r["island_uid"]: r for r in tsv_dicts(normalise(rel, n[rel]))}
    call = lambda r: None if r is None else tuple(r.get(c) for c in CALL_COLUMNS)
    return {k: (a.get(k), b.get(k)) for k in sorted(set(a) | set(b)) if call(a.get(k)) != call(b.get(k))}


CALL_COLUMNS = ("island_id", "replicon", "start", "end")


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
        ctx = {"run": run, "islands": set(changes), "changes": changes,
               "genomes": {(r or q)["genome"] for q, r in changes.values()},
               "isl_map": id_map(o, n, "results/mge/island_seq_map.tsv", "new_id", "island_uid"),
               "isl_old": id_map(o, {}, "results/mge/island_seq_map.tsv", "new_id", "island_uid"),
               "isl_new": id_map({}, n, "results/mge/island_seq_map.tsv", "new_id", "island_uid"),
               "fam_members": members(o, n), "uid_tiger": uid_tiger_map(o, n)}
        RUN_COMMIT_PAIR[run] = run_commit_pair(ref, run)
        ctx["record_genomes"] = ctx["genomes"] | {r["key"].split("|")[0] for r in evidence_rows(MORTY_CHECKS)
                                                  if r["check"] == "island_change" and r["run"] == run and
                                                  r["result"] in ("ok", "call")}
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
        def attribute(rel):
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
            return {"run": run, "file": rel, "status": st, "attribution": attribution, "evidence": evidence,
                    "detail": json.dumps({k: v for k, v in diff.items() if k != "header"}, sort_keys=True) if diff else ""}
        got = {rel: attribute(rel) for rel in sorted(status)}
        # second pass: a derived table is explained when its scripts are unchanged and every file still unexplained
        # is such a table (an unexplained input leaves all of them unexplained)
        left = [rel for rel, r in got.items() if r["attribution"] == "UNATTRIBUTED"]
        def derived_scripts_ok(rel):
            for rule in rules:
                c = rule.get("condition", "")
                if rule["run"] in (run, "*") and fnmatch.fnmatch(rel, rule["file"]) and "derived:" in c:
                    spec = next(x.strip() for x in c.split(" & ") if x.strip().startswith("derived:"))
                    if all(script_unchanged(run, sc) for sc in spec.split(":", 1)[1].split("+")):
                        return True
            return False
        if left:
            ctx["second_pass"], ctx["derived_ok"] = True, all(derived_scripts_ok(rel) for rel in left)
            for rel in left:
                got[rel] = attribute(rel)
            ctx["second_pass"] = False
        rows.extend(got[rel] for rel in sorted(got))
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
