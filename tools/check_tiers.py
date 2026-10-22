#!/usr/bin/env python3
"""Gate oracle of the tiered MGE classification (scope `tiers`; ledgers .unlazy/tiers/).

    python tools/check_tiers.py --part bundle        TIERS_BUNDLE_OK       (leaf-T1:A1)
    python tools/check_tiers.py --part calibration   TIERS_CALIBRATION_OK  (leaf-T1:A3)
    python tools/check_tiers.py --part columns       TIERS_COLUMNS_OK      (leaf-T2:C2)
    python tools/check_tiers.py --part legacy        TIERS_LEGACY_OK       (leaf-T2:C3)
    python tools/check_tiers.py --part criteria      TIERS_CRITERIA_OK     (leaf-T2:C4)
    python tools/check_tiers.py --part decoys        TIERS_DECOYS_OK       (leaf-T4:V1)
    python tools/check_tiers.py --part positives     TIERS_POSITIVES_OK    (leaf-T4:V2)
    python tools/check_tiers.py --part runs          TIERS_RUNS_OK         (node-T5:N4)
    python tools/check_tiers.py --part docs          TIERS_DOCS_OK         (node-T5:N9)
    python tools/check_tiers.py --part effects       TIERS_EFFECTS_OK      (node-T5:N10)

bundle: refs/archaeal_replication/refs.faa is the attached reference file (sha256 below, measured on 2026-10-21 from
artifact 63613746), every record parses with a unique id and its declared length, families.tsv has one row per
protein with a cluster C01-C16, the family label of its header and a known protein type and class, and
provenance.tsv's counts and checksums equal the files. Prints the token and exits 0 only when every check passes.
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import collections
import csv
import hashlib
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REFS = os.path.join(REPO, "refs", "archaeal_replication")
ATTACHMENT_SHA256 = "86879935eb58b9f2f9225dc9c97dd96e09513b39e52b8c66e5e8a40acf1271de"
FAMILY_COLUMNS = ["protein_id", "source", "cluster", "family", "protein_type", "length_aa", "origin", "arcog",
                  "prior_class"]
PROTEIN_TYPES = {"rolling-circle Rep (HUH endonuclease)", "Rep", "RepH", "SF1 helicase", "primase-polymerase",
                 "MCM helicase", "Orc1/Cdc6"}
CLASSES = {"plasmid_specific", "paralog_prone"}
AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZUO*]+$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(path):
    recs, cur = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = [line[1:], []]
                recs.append(cur)
            elif cur is not None:
                cur[1].append(line.strip())
    return [(h, "".join(s)) for h, s in recs]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def part_bundle():
    errs = []
    faa, fam, prov = (os.path.join(REFS, f) for f in ("refs.faa", "families.tsv", "provenance.tsv"))
    for p in (faa, fam, prov):
        if not os.path.isfile(p):
            return [f"missing {os.path.relpath(p, REPO)}"]
    got = sha256(faa)
    if got != ATTACHMENT_SHA256:
        errs.append(f"refs.faa sha256 {got[:12]} != attachment {ATTACHMENT_SHA256[:12]}")
    recs = read_fasta(faa)
    ids = [h.split()[0] for h, _ in recs]
    if len(set(ids)) != len(ids):
        errs.append("duplicate protein ids in refs.faa")
    label = {}
    for h, s in recs:
        pid = h.split()[0]
        if not s or not AA.match(s):
            errs.append(f"{pid}: empty or non-amino-acid sequence")
        m = re.search(r"\baa=(\d+)\b", h)
        if not m or int(m.group(1)) != len(s):
            errs.append(f"{pid}: declared length {m.group(1) if m else 'absent'} != {len(s)}")
        lm = re.search(r"cluster=(C\d+) \(([^)]*)\)", h)
        dm = re.search(r"\((C\d+), 80% id\)", h)
        label[pid] = (lm.group(1), lm.group(2)) if lm else ((dm.group(1), "pFZ1-type Orc1/Cdc6") if dm else (None, None))
    rows = read_tsv(fam)
    if rows and list(rows[0].keys()) != FAMILY_COLUMNS:
        errs.append(f"families.tsv columns {list(rows[0].keys())} != {FAMILY_COLUMNS}")
    fam_ids = [r["protein_id"] for r in rows]
    if sorted(fam_ids) != sorted(ids):
        errs.append(f"families.tsv ids differ from refs.faa: {len(set(ids) - set(fam_ids))} missing, "
                    f"{len(set(fam_ids) - set(ids))} extra, {len(fam_ids) - len(set(fam_ids))} duplicated")
    lengths = {h.split()[0]: len(s) for h, s in recs}
    for r in rows:
        pid = r["protein_id"]
        cl, lab = label.get(pid, (None, None))
        if not re.fullmatch(r"C(0[1-9]|1[0-6])", r["cluster"] or ""):
            errs.append(f"{pid}: cluster {r['cluster']!r} not in C01-C16")
        if (r["cluster"], r["family"]) != (cl, lab):
            errs.append(f"{pid}: family {r['cluster']}/{r['family']!r} != header {cl}/{lab!r}")
        if r["protein_type"] not in PROTEIN_TYPES:
            errs.append(f"{pid}: protein_type {r['protein_type']!r}")
        if r["prior_class"] not in CLASSES:
            errs.append(f"{pid}: prior_class {r['prior_class']!r}")
        if str(lengths.get(pid)) != r["length_aa"]:
            errs.append(f"{pid}: length_aa {r['length_aa']} != {lengths.get(pid)}")
    kv = {r["key"]: r["value"] for r in read_tsv(prov)}
    want = {"refs_faa_sha256": got, "families_tsv_sha256": sha256(fam), "n_proteins": str(len(recs)),
            "n_literature": str(sum(r["source"] == "literature" for r in rows)),
            "n_database": str(sum(r["source"] == "database" for r in rows)),
            "n_clusters": str(len({r["cluster"] for r in rows})), "refs_faa_bytes": str(os.path.getsize(faa))}
    for k, v in want.items():
        if kv.get(k) != v:
            errs.append(f"provenance.tsv {k}={kv.get(k)!r} != measured {v!r}")
    for k in ("source", "artifact_version"):
        if not kv.get(k):
            errs.append(f"provenance.tsv lacks {k}")
    if not errs:
        print(f"{len(recs)} proteins, {want['n_clusters']} clusters, {want['n_literature']} literature + "
              f"{want['n_database']} database; families and provenance consistent")
    return errs


# ================================================================================ classifier parts (leaf-T2)
BASE_COMMIT = "a2cf2da9595ae21fcce3935079d822c6f691f58e"     # the release before the tier work (legacy reference)
CLASSIFIER = os.path.join(REPO, "bin", "classify_and_analyze_islands.py")
HARVESTS = {"controls_arch": "A", "controls_bact": "B", "methanogens": "A"}
CALLS_NEW = ["mge_category", "mge_tier"]


def _module(path, name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _caa():
    sys.path.insert(0, os.path.join(REPO, "bin"))
    import classify_and_analyze_islands as caa
    return caa


def _harvest_args(run_dir, calls, outdir, domain):
    R = os.path.join(run_dir, "results")
    args = ["--island-calls", calls, "--genomad-dir", os.path.join(R, "mge"), "--update-calls", "--outdir", outdir,
            "--domain", domain, "--no-figures", "--permutations", "999"]
    for opt, rel in (("--island-genes", "island_genes.tsv"), ("--genome-table", "island_summary_per_genome.tsv"),
                     ("--replicon-summary", "replicon_summary.tsv"), ("--checkv", "mge/checkv/quality_summary.tsv"),
                     ("--virsorter", "mge/vs2/final-viral-score.tsv"), ("--families", "families/island_families.tsv"),
                     ("--island-sequences", "island_sequences.fna")):
        p = os.path.join(R, rel)
        if os.path.isfile(p) and os.path.getsize(p) > 0:
            args += [opt, p]
    return args


def _run(script, args, cwd):
    import subprocess
    p = subprocess.run([sys.executable, script] + args, capture_output=True, text=True, cwd=cwd)
    return p


def _lines(path):
    with open(path, newline="") as fh:
        return fh.read().split("\n")


def _strip_columns(src, dst, drop):
    """Copy a TSV without the named columns. A harvested island_calls.tsv already carries the tier columns its run's
    classifier wrote; both classifiers of the legacy comparison start from the table without them (the calls table as
    a pre-tier run left it), so that the old classifier cannot pass the run's tier values through."""
    with open(src) as fh:
        lines = fh.read().split("\n")
    keep = [i for i, c in enumerate(lines[0].split("\t")) if c not in drop]
    with open(dst, "w") as fh:
        fh.write("\n".join("\t".join(f[i] for i in keep if i < len(f)) if l else l
                            for l, f in ((l, l.split("\t")) for l in lines)))


def _archaeal_args(run_dir):
    """The archaeal search outputs of a -t A harvest, as the pipeline passes them to classify_mge."""
    R = os.path.join(run_dir, "results")
    args = []
    if os.path.isfile(os.path.join(R, "archaeal_replication", "archrep_manifest.tsv")):
        args += ["--archrep-dir", os.path.join(R, "archaeal_replication")]
    hits = os.path.join(R, "replication_arcogs_search", "replication_arcog_hits.tsv")
    if os.path.isfile(hits):
        args += ["--arcog-hits", hits]
    return args


def _prefix_identical(old, new, extra_expected, what):
    """Every line of ``old`` equals the first fields of the same line of ``new``; the extra header fields of
    ``new`` are exactly ``extra_expected``."""
    errs = []
    a, b = _lines(old), _lines(new)
    if len(a) != len(b):
        return [f"{what}: {len(a)} lines before vs {len(b)} after"]
    k = len(a[0].split("\t"))
    extra = b[0].split("\t")[k:]
    if extra != list(extra_expected):
        errs.append(f"{what}: added columns {extra} != {list(extra_expected)}")
    bad = [i for i, (x, y) in enumerate(zip(a, b))
           if not ((x == "" and y == "") or (x != "" and y.split("\t")[:k] == x.split("\t")))]
    if bad:
        errs.append(f"{what}: {len(bad)} line(s) differ in the legacy columns, first at line {bad[0] + 1}")
    return errs


def _compare_outputs(old_out, new_out, what, caa):
    errs, n_same = [], 0
    for root, _d, files in os.walk(old_out):
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), old_out)
            if rel.endswith((".png", ".svg")):
                continue
            nf = os.path.join(new_out, rel)
            if not os.path.isfile(nf):
                errs.append(f"{what}: {rel} not written by the new classifier")
                continue
            if rel == "island_mge_classification.tsv":
                errs += _prefix_identical(os.path.join(root, f), nf, caa.TIER_COLUMNS, f"{what} {rel}")
            elif open(os.path.join(root, f), "rb").read() != open(nf, "rb").read():
                errs.append(f"{what}: {rel} differs")
            else:
                n_same += 1
    added = sorted(set(os.listdir(new_out)) - set(os.listdir(old_out)))
    if added != ["mge_category_summary.tsv", "mge_tier_criteria.md"]:
        errs.append(f"{what}: unexpected new top-level outputs {added}")
    return errs, n_same


def part_legacy():
    """C3: the a2cf2da classifier and the current one, same inputs -> legacy columns and files byte-identical (the
    harvested calls table without the tier columns for both; the new classifier with the archaeal searches too)."""
    import shutil
    import subprocess
    import tempfile
    caa = _caa()
    tmp = tempfile.mkdtemp(prefix="tiers_legacy_")
    old_tree = os.path.join(tmp, "old")
    os.makedirs(old_tree)
    arch = subprocess.run(["git", "archive", BASE_COMMIT, "bin"], capture_output=True, cwd=REPO, check=True).stdout
    subprocess.run(["tar", "-x", "-C", old_tree], input=arch, check=True)
    old_script = os.path.join(old_tree, "bin", "classify_and_analyze_islands.py")
    errs, report = [], []
    cf = _module(os.path.join(REPO, "tests", "mge", "conftest.py"), "mge_conftest_legacy")
    outs = {}
    for tag, script in (("old", old_script), ("new", CLASSIFIER)):
        ws = cf.build_june_workspace(os.path.join(tmp, "june_ws_" + tag))
        out = os.path.join(tmp, "june_" + tag)
        p = cf.run_classifier(ws, out, ["--permutations", "999"], script=script, check=False)
        if p.returncode != 0:
            errs.append(f"June {tag} classifier failed rc={p.returncode}: {p.stderr[-400:]}")
        outs[tag] = out
    if not errs:
        e, n = _compare_outputs(outs["old"], outs["new"], "June", caa)
        errs += e
        report.append(f"June: {n} legacy files byte-identical + legacy columns of island_mge_classification.tsv")
    for run, dom in HARVESTS.items():
        rd = os.path.join(REPO, "tests", "integration", "runs", run)
        res = {}
        for tag, script in (("old", old_script), ("new", CLASSIFIER)):
            calls = os.path.join(tmp, f"{run}_{tag}_island_calls.tsv")
            _strip_columns(os.path.join(rd, "results", "island_calls.tsv"), calls, CALLS_NEW)
            out = os.path.join(tmp, f"{run}_{tag}")
            # the new classifier also gets the archaeal search outputs (-t A): its legacy columns must not move
            extra = _archaeal_args(rd) if tag == "new" and dom == "A" else []
            p = _run(script, _harvest_args(rd, calls, out, dom) + extra, REPO)
            if p.returncode != 0:
                errs.append(f"{run} {tag} classifier failed rc={p.returncode}: {p.stderr[-400:]}")
            res[tag] = (calls, out)
        if len(res) == 2 and not any(e.startswith(run) for e in errs):
            e, n = _compare_outputs(res["old"][1], res["new"][1], run, caa)
            errs += e
            errs += _prefix_identical(res["old"][0], res["new"][0], CALLS_NEW, f"{run} island_calls.tsv")
            report.append(f"{run} (-t {dom}): {n} legacy files byte-identical + legacy columns of the classification "
                          "table and island_calls.tsv")
    for r in report:
        print(r)
    if not errs:
        shutil.rmtree(tmp, ignore_errors=True)
    return errs


TIER_FLAGS = frozenset({"plasmid_score_only", "multi_module", "plasmid_score_below_chromosome", "boundaries_inferred",
                        "archaeal_virus_reference_gap", "archaeal_conjugation_reference_gap", "annotation_fallback"})


def _check_tier_table(cls, caa, what):
    errs = []
    rule = {rid: (cat, str(t)) for rid, cat, t, _x in caa.TIER_RULES}
    miss = [c for c in caa.TIER_COLUMNS if c not in cls[0]] if cls else ["<empty table>"]
    if miss:
        return [f"{what}: missing tier columns {miss}"]
    flags_ok = TIER_FLAGS
    sec_rx = re.compile(r"^(%s):T([123])\((\w+)\)$" % "|".join(caa.TIER_CATEGORIES))
    for r in cls:
        u = r["island_uid"]
        cat, tier, rid = r["mge_category"], r["mge_tier"], r["mge_tier_rule"]
        if cat not in caa.TIER_CATEGORIES:
            errs.append(f"{what} {u}: category {cat!r}")
        if rule.get(rid) != (cat, tier):
            errs.append(f"{what} {u}: rule {rid} vs ({cat}, {tier})")
        want_label = caa.TIER_LABEL.get(int(tier)) if tier else {"unclassified": "no MGE module",
                                                                 "not_screened": "not screened"}.get(cat)
        if r["mge_tier_label"] != want_label:
            errs.append(f"{what} {u}: label {r['mge_tier_label']!r}")
        for s in filter(None, r["mge_secondary_modules"].split(";")):
            m = sec_rx.match(s)
            if not m or rule.get(m.group(3)) != (m.group(1), m.group(2)) or m.group(1) == cat:
                errs.append(f"{what} {u}: secondary {s!r}")
            elif (int(m.group(2)), caa.TIER_PRECEDENCE.index(m.group(3))) < (int(tier), caa.TIER_PRECEDENCE.index(rid)):
                errs.append(f"{what} {u}: secondary {s} outranks the category")
        bad = set(filter(None, r["mge_flags"].split(";"))) - flags_ok
        if bad:
            errs.append(f"{what} {u}: flags {sorted(bad)}")
        if bool(r["provirus_state"]) != (cat in ("provirus", "phage_plasmid")):
            errs.append(f"{what} {u}: provirus_state {r['provirus_state']!r} for {cat}")
        for c in ("element_evidence", "archaeal_searches", "tiger_typing_support", "mge_evidence_lines"):
            if not r[c]:
                errs.append(f"{what} {u}: empty {c}")
    return errs


def part_columns():
    """C2: tier columns with values from their vocabulary on the June fixture and the integration harvests;
    island_calls.tsv of the harvests carries mge_category and mge_tier (June tables predate safe island ids, so
    --update-calls cannot run on them, with the old classifier as with the new)."""
    import shutil
    import tempfile
    caa = _caa()
    tmp = tempfile.mkdtemp(prefix="tiers_cols_")
    cf = _module(os.path.join(REPO, "tests", "mge", "conftest.py"), "mge_conftest_cols")
    ws = cf.build_june_workspace(os.path.join(tmp, "ws"))
    out = os.path.join(tmp, "june")
    p = cf.run_classifier(ws, out, ["--permutations", "999"], check=False)
    if p.returncode != 0:
        return [f"June classifier failed rc={p.returncode}: {p.stderr[-400:]}"]
    cls = read_tsv(os.path.join(out, "island_mge_classification.tsv"))
    errs = _check_tier_table(cls, caa, "June")
    print(f"June: {len(cls)} islands, categories {sorted(collections.Counter(r['mge_category'] for r in cls).items())}")
    for run, dom in HARVESTS.items():
        rd = os.path.join(REPO, "tests", "integration", "runs", run)
        calls = os.path.join(tmp, f"{run}_island_calls.tsv")
        shutil.copyfile(os.path.join(rd, "results", "island_calls.tsv"), calls)
        o = os.path.join(tmp, run)
        p = _run(CLASSIFIER, _harvest_args(rd, calls, o, dom), REPO)
        if p.returncode != 0:
            errs.append(f"{run} classifier failed rc={p.returncode}: {p.stderr[-400:]}")
            continue
        t = read_tsv(os.path.join(o, "island_mge_classification.tsv"))
        errs += _check_tier_table(t, caa, run)
        by = {r["island_uid"]: r for r in t}
        ct = read_tsv(calls)
        sys.path.insert(0, os.path.join(REPO, "bin"))
        from mi_common import keys
        n_ok = 0
        for r in ct:
            if not all(c in r for c in CALLS_NEW):
                errs.append(f"{run}: island_calls.tsv lacks {CALLS_NEW}")
                break
            u = keys.island_uid(r["accession"], r["island_id"])
            if u in by:
                if (r["mge_category"], r["mge_tier"]) != (by[u]["mge_category"], by[u]["mge_tier"]):
                    errs.append(f"{run} {u}: island_calls category/tier differ from the classification")
                n_ok += 1
            elif r["mge_category"] or r["mge_tier"]:
                errs.append(f"{run} {u}: unclassified island has a category in island_calls")
        if n_ok != len(t):
            errs.append(f"{run}: {n_ok} of {len(t)} classified islands matched in island_calls.tsv")
        if dom != "A" and any(not r["archaeal_searches"].startswith("not applicable") for r in t):
            errs.append(f"{run}: bacterial run reports archaeal searches")
        print(f"{run} (-t {dom}): {len(t)} islands, categories "
              f"{sorted(collections.Counter(r['mge_category'] for r in t).items())}; island_calls carries {CALLS_NEW}")
    if not errs:
        shutil.rmtree(tmp, ignore_errors=True)
    return errs


def part_criteria():
    """C4: docs/mge_tier_criteria.md equals --print-tier-criteria."""
    p = _run(CLASSIFIER, ["--print-tier-criteria"], REPO)
    doc = os.path.join(REPO, "docs", "mge_tier_criteria.md")
    if p.returncode != 0:
        return [f"--print-tier-criteria failed: {p.stderr[-300:]}"]
    if not os.path.isfile(doc):
        return ["docs/mge_tier_criteria.md missing"]
    if open(doc).read() != p.stdout:
        return ["docs/mge_tier_criteria.md differs from the generated document (regenerate with --print-tier-criteria)"]
    print(f"docs/mge_tier_criteria.md = generated document ({len(p.stdout.splitlines())} lines)")
    return []


# ================================================================================ calibration part (leaf-T1:A3)
EVID = os.path.join(REPO, "tests", "tiers", "evidence")
CAL_FILES = ["manifest", "grid", "families", "paralog", "strata", "loo", "selected"]
CAL_PINNED = ["bin/archaeal_replication.py", "tools/archrep_calibrate.py", "refs/archaeal_replication/refs.faa",
              "refs/archaeal_replication/families.tsv"]
# a reproduction of the calibration at later pinned code (tools/calibration_reproduction.py): run stamps and resources
# may differ, and the digests of pinned files changed between the two commits; the gzip files' bytes carry a time
# stamp (their decompressed content is compared as raw rows)
CAL_REPRO_MANIFEST = "archrep_calibration_reproduction_manifest.tsv"
CAL_REPRO_TABLE = "archrep_calibration_reproduction.tsv"
CAL_STAMP_KEYS = {"code_commit", "hostname", "sge_job_id", "started_utc", "search_wall_s", "nslots", "cpus",
                  "sha256_work/records.jsonl.gz", "sha256_work/pairs.jsonl.gz"}
CAL_RAW = ["records.jsonl.gz", "pairs.jsonl.gz", "meta.json", "host_genes/"]


def _calibration_reproduction(man, commit, changed):
    """Pinned calibration code changed after the calibration of record (`changed`): accepted only with a reproduction
    at a commit whose pinned code is the current one, on the same inputs and constants, that wrote byte-identical
    evidence tables and identical raw search records (compared on morty with the record's outputs)."""
    rp, rt = os.path.join(EVID, CAL_REPRO_MANIFEST), os.path.join(EVID, CAL_REPRO_TABLE)
    if not (os.path.isfile(rp) and os.path.isfile(rt)):
        return [f"{rel} changed since the calibration commit {commit[:10]} (no reproduction at the current code)"
                for rel in changed]
    errs = []
    rm = {r["key"]: r["value"] for r in read_tsv(rp)}
    rc = rm.get("code_commit", "")
    if not re.fullmatch(r"[0-9a-f]{40}", rc) or not _git_ok("merge-base", "--is-ancestor", rc, "HEAD"):
        return [f"reproduction code_commit {rc[:10]!r} is not an ancestor of HEAD"]
    if not _git_ok("merge-base", "--is-ancestor", commit, rc):
        errs.append(f"reproduction commit {rc[:10]} does not descend from the calibration commit {commit[:10]}")
    for rel in CAL_PINNED:
        if not _git_ok("diff", "--quiet", rc, "--", rel):
            errs.append(f"{rel} changed since the reproduction commit {rc[:10]}")
        if rm.get(f"sha256_{rel}") != sha256(os.path.join(REPO, rel)):
            errs.append(f"{rel}: sha256 differs from the reproduction manifest")
    if not rm.get("sge_job_id") or not re.fullmatch(r"node\d+.*|morty.*", rm.get("hostname", "")) or \
            not rm.get("nslots", "").isdigit() or int(rm["nslots"]) > 12:
        errs.append(f"reproduction not an SGE job on morty within 12 slots: {rm.get('hostname')}, "
                    f"{rm.get('sge_job_id')}, {rm.get('nslots')}")
    allowed = CAL_STAMP_KEYS | {f"sha256_{rel}" for rel in CAL_PINNED
                                if not _git_ok("diff", "--quiet", commit, rc, "--", rel)}
    diff = sorted(k for k in set(man) | set(rm) if man.get(k) != rm.get(k) and k not in allowed)
    if diff:
        errs.append(f"reproduction manifest differs from the record in {diff[:8]}")
    rows = read_tsv(rt)
    got = {r["file"]: r for r in rows}
    want = {f"archrep_calibration_{k}.tsv" for k in CAL_FILES if k != "manifest"}
    miss = sorted((want | set(CAL_RAW)) - set(got))
    if miss:
        errs.append(f"reproduction comparison lacks {miss}")
    bad = [f"{r['file']} {r['status']}" for r in rows if r["status"] != "identical"]
    if bad:
        errs.append(f"reproduction differs from the record: {bad[:6]}")
    for f in sorted(want & set(got)):
        if got[f]["sha256_record"] != sha256(os.path.join(EVID, f)):
            errs.append(f"{f}: compared with a record table other than the committed one")
    return errs


def _git_ok(*args):
    import subprocess
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True).returncode == 0


def part_calibration():
    """A3: calibration evidence made on morty (SGE) by the committed screen code and references, unchanged since its
    commit or, where pinned code changed later, reproduced byte-identically at the current pinned code on the same
    inputs (archrep_calibration_reproduction*.tsv); coverage of the specified data sets; the selection rule reproduces the selected row; screen_config.tsv
    equals the selection; the paralog rule credits <= 5% of chromosomal Orc1/Cdc6 and MCM copies."""
    errs = []
    paths = {k: os.path.join(EVID, f"archrep_calibration_{k}.tsv") for k in CAL_FILES}
    miss = [os.path.relpath(p, REPO) for p in paths.values() if not os.path.isfile(p)]
    if miss:
        return [f"missing evidence {miss}"]
    man = {r["key"]: r["value"] for r in read_tsv(paths["manifest"])}
    commit = man.get("code_commit", "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        return [f"manifest code_commit {commit!r} is not a full commit id"]
    if not _git_ok("merge-base", "--is-ancestor", commit, "HEAD"):
        errs.append(f"code_commit {commit[:10]} is not an ancestor of HEAD")
    changed = [rel for rel in CAL_PINNED if not _git_ok("diff", "--quiet", commit, "--", rel) or
               man.get(f"sha256_{rel}") != sha256(os.path.join(REPO, rel))]
    if changed:            # e.g. a fix outside the code the calibration executes: a byte-identical reproduction
        errs += _calibration_reproduction(man, commit, changed)
    if not man.get("sge_job_id") or not re.fullmatch(r"node\d+.*|morty.*", man.get("hostname", "")):
        errs.append(f"not an SGE job on morty: host {man.get('hostname')!r}, job {man.get('sge_job_id')!r}")
    if not man.get("nslots", "").isdigit() or int(man["nslots"]) > 12:
        errs.append(f"nslots {man.get('nslots')!r} (at most 12)")
    want_n = {"n_L": 45, "n_L_eligible": 42, "n_P_plasmids": 799, "n_M_genomes": 73, "n_E_genomes": 4}
    for k, v in want_n.items():
        if man.get(k) != str(v):
            errs.append(f"manifest {k}={man.get(k)} (expected {v})")
    if int(man.get("n_H_assemblies", "0")) < 200:
        errs.append(f"only {man.get('n_H_assemblies')} plasmid-host assemblies with labelled chromosomes")
    if "4bf6ac48e73087206c463830ecf90b60d9c370cc" not in man.get("input_methanogen_run_info", ""):
        errs.append("methanogen negatives are not the 4bf6ac4 reference run")
    # selection reproduces
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import archrep_calibrate as cal
    grid = read_tsv(paths["grid"])
    rows = [dict(r, feasible=r["feasible"] == "True", D_macro=float(r["D_macro"]), R=float(r["R"]), B=float(r["B"]),
                 evalue=float(r["evalue"]), ref_cov=float(r["ref_cov"]), target_cov=float(r["target_cov"]))
            for r in grid]
    if len(rows) != len(cal.GRID_EVALUE) * len(cal.GRID_REF_COV) * len(cal.GRID_TARGET_COV):
        errs.append(f"grid has {len(rows)} rows")
    sel = cal.select_row(rows)
    marked = [r for r in rows if r["selected"] == "1"]
    if marked != [sel]:
        errs.append("the selection rule does not reproduce the selected grid row")
    for k in ("evalue", "ref_cov", "target_cov"):
        if float(man.get(f"selected_{k}", "nan")) != sel[k]:
            errs.append(f"manifest selected_{k} differs from the grid")
    # screen_config equals the selection
    selected = {(r["section"], r["key"]): r["value"] for r in read_tsv(paths["selected"])}
    cfg = read_tsv(os.path.join(REFS, "screen_config.tsv"))
    got = {(r["section"], r["key"]): r["value"] for r in cfg}
    if set(got) != set(selected):
        errs.append(f"screen_config keys differ from the selection: {sorted(set(got) ^ set(selected))[:6]}")
    for k, v in selected.items():
        if k in got and (float(got[k]) != float(v) if k[0] != "family" else got[k] != v):
            errs.append(f"screen_config {k} = {got[k]} but the calibration selected {v}")
    bad_basis = [r["key"] for r in cfg if not r["basis"].startswith("calibration " + commit[:7])]
    if bad_basis:
        errs.append(f"screen_config rows without basis 'calibration {commit[:7]}': {bad_basis[:5]}")
    # paralog gate at the selected cutoffs
    par = read_tsv(paths["paralog"])
    cut = {r["key"]: float(r["value"]) for r in read_tsv(paths["selected"]) if r["section"] == "paralog_identity"}
    for fam in ("C16", "C08"):
        r = [x for x in par if x["family"] == fam and x["selected"] == "1"]
        if len(r) != 1 or float(r[0]["identity_cutoff"]) != cut.get(fam):
            errs.append(f"{fam}: selected paralog row missing or not at the configured cutoff")
        elif r[0]["false_credit_rate"] and float(r[0]["false_credit_rate"]) > 0.05:
            errs.append(f"{fam}: {r[0]['chromosomal_credited']}/{r[0]['chromosomal_tested']} chromosomal copies credited")
    if float(sel.get("null_rate", "1")) > 0.05:
        errs.append(f"pooled chromosomal credit rate {sel.get('null_rate')} > 0.05")
    pre = [r for r in read_tsv(os.path.join(EVID, "archrep_calibration_prespecified_grid.tsv"))]
    if not pre or any(r["feasible"] == "True" for r in pre):
        errs.append("pre-specified grid missing or not entirely infeasible (the revision would be unjustified)")
    if not errs and changed:
        rm = {r["key"]: r["value"] for r in read_tsv(os.path.join(EVID, CAL_REPRO_MANIFEST))}
        print(f"pinned code changed since {commit[:7]} ({', '.join(changed)}): reproduced at {rm['code_commit'][:7]} "
              f"on {rm['hostname']} (SGE {rm['sge_job_id']}, {rm['nslots']} slots), "
              f"{len(read_tsv(os.path.join(EVID, CAL_REPRO_TABLE)))} compared files identical")
    if not errs:
        c16 = [x for x in par if x["family"] == "C16" and x["selected"] == "1"][0]
        c08 = [x for x in par if x["family"] == "C08" and x["selected"] == "1"][0]
        print(f"calibration {commit[:7]} on {man['hostname']} (SGE {man['sge_job_id']}, {man['nslots']} slots): "
              f"E <= {sel['evalue']}, ref_cov >= {sel['ref_cov']}, target_cov >= {sel['target_cov']}; "
              f"Orc1/Cdc6 cutoff {c16['identity_cutoff']} ({c16['chromosomal_credited']}/{c16['chromosomal_tested']} "
              f"chromosomal credited), MCM cutoff {c08['identity_cutoff']} ({c08['chromosomal_credited']}/"
              f"{c08['chromosomal_tested']}); D_macro {sel['D_macro']}, R {sel['R']}")
    return errs


# ================================================================================ validation parts (leaf-T4)
VSETS = os.path.join(REPO, "tests", "tiers", "validation_sets")
FROZEN = ["bin", "refs", "run_pipeline.sh", "hmms/arcog_replication.tsv"]


SEARCH_CODE = ["bin/run_mge_screen.sh", "bin/archaeal_replication.py", "bin/island_replication_arcogs.py", "bin/mi_common",
               "refs/archaeal_replication", "hmms/arcog_replication.tsv"]
# the code (and conda environment) of each search step: a step kept from an earlier run needs its own code unchanged
# since; a step not listed here needs all of SEARCH_CODE unchanged
STEP_CODE = {"mge_screen": ["bin/run_mge_screen.sh", "environment-mge.yml"],
             "archaeal_replication": ["bin/archaeal_replication.py", "bin/mi_common", "refs/archaeal_replication",
                                      "environment.yml"],
             "replication_arcogs_search": ["bin/island_replication_arcogs.py", "bin/mi_common",
                                           "hmms/arcog_replication.tsv", "environment.yml"]}
# the validation of record: set A re-scored after the IP2 revision, and the confirmation set B selected afterwards;
# the pre-revision scoring of set A is kept (validation_prerevision_*) and reported, not gated
VALIDATION_SETS = [("set A (revision-informed)", "", VSETS), ("set B (confirmation)", "confirm",
                                                              os.path.join(VSETS, "confirm"))]


def _evid(tag, name):
    return os.path.join(EVID, "validation%s_%s.tsv" % ("_" + tag if tag else "", name))


def _validation_common(tag="", vsets=VSETS):
    errs = []
    need = [_evid(tag, k) for k in ("results", "summary", "gates", "manifest")] + \
        [os.path.join(vsets, f) for f in ("decoys.tsv", "plasmids.tsv", "viruses.tsv", "selection_manifest.tsv")]
    miss = [os.path.relpath(p, REPO) for p in need if not os.path.isfile(p)]
    if miss:
        return None, None, [f"missing {miss}"]
    man = {r["key"]: r["value"] for r in read_tsv(_evid(tag, "manifest"))}
    commit = man.get("code_commit", "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        return None, None, [f"validation code_commit {commit!r}"]
    if not _git_ok("merge-base", "--is-ancestor", commit, "HEAD"):
        errs.append(f"validation commit {commit[:10]} is not an ancestor of HEAD")
    for rel in FROZEN:
        if not _git_ok("diff", "--quiet", commit, "--", rel):
            errs.append(f"{rel} changed since the validation commit {commit[:10]} (not the frozen code)")
    prefix = os.path.relpath(vsets, VSETS)
    key = (lambda f: f"sha256_validation_sets/{f}") if prefix == "." else (lambda f: f"sha256_validation_sets/{prefix}/{f}")
    for f in sorted(os.listdir(vsets)):
        want = man.get(key(f))
        if want and os.path.isfile(os.path.join(vsets, f)) and want != sha256(os.path.join(vsets, f)):
            errs.append(f"{os.path.relpath(os.path.join(vsets, f), REPO)} changed after the classification run")
    if not all(man.get(key(f)) for f in ("decoys.tsv", "plasmids.tsv", "viruses.tsv")):
        errs.append("classification manifest lacks the selection checksums")
    if not man.get("sge_job_id") or not re.fullmatch(r"node\d+.*", man.get("hostname", "")) or \
            not man.get("nslots", "").isdigit() or int(man["nslots"]) > 12:
        errs.append(f"not an SGE job on morty within 12 slots: {man.get('hostname')}, {man.get('sge_job_id')}, "
                    f"{man.get('nslots')}")
    for k, v in man.items():
        if not k.startswith("step_"):
            continue
        m = re.fullmatch(r"reused from code ([0-9a-f]{40}): (rc=\d+ .*)", v)
        if m:      # a search step kept from an earlier run: rc 0 there, and the search code unchanged since
            if not m.group(2).startswith("rc=0"):
                errs.append(f"{k}: {v}")
            if not _git_ok("diff", "--quiet", m.group(1), commit, "--", *STEP_CODE.get(k[5:], SEARCH_CODE)):
                errs.append(f"{k}: its search code changed between {m.group(1)[:10]} and {commit[:10]}")
        elif not v.startswith("rc=0"):
            errs.append(f"{k}: {v}")
    res = read_tsv(_evid(tag, "results"))
    return man, res, errs


def _decoy_gate(res, vsets, what):
    errs = []
    n_sel = len(read_tsv(os.path.join(vsets, "decoys.tsv")))
    d = [r for r in res if r["set"] == "decoy"]
    if len(d) != n_sel or n_sel < 100:
        errs.append(f"{what}: {len(d)} decoy results for {n_sel} selected decoys")
    t12 = sum(r["mge_tier"] in ("1", "2") for r in d)
    t1 = sum(r["mge_tier"] == "1" for r in d)
    if d and t12 / len(d) > 0.05:
        errs.append(f"{what}: {t12}/{len(d)} decoys at Tier 1-2 (> 5%)")
    if d and t1 / len(d) > 0.01:
        errs.append(f"{what}: {t1}/{len(d)} decoys at Tier 1 (> 1%)")
    cats = collections.Counter((r["mge_category"], r["mge_tier"]) for r in d)
    return errs, f"{what}: decoys {len(d)}, Tier 1-2 {t12} ({t12 / max(len(d), 1):.3f}), Tier 1 {t1}; " \
                 f"categories {sorted(cats.items())}"


def _positive_gate(res, vsets, what):
    errs = []
    n = {s: len(read_tsv(os.path.join(vsets, f))) for s, f in (("decoy", "decoys.tsv"), ("plasmid", "plasmids.tsv"),
                                                              ("virus", "viruses.tsv"))}
    got = collections.Counter(r["set"] for r in res)
    for s in n:
        if got[s] != n[s]:
            errs.append(f"{what}: {s}: {got[s]} result rows for {n[s]} selected elements")
    d = [r for r in res if r["set"] == "decoy"]
    floor = 1.0 / len(d) if d else 1.0
    out = []
    for s, cats in (("plasmid", {"integrated_plasmid", "phage_plasmid"}), ("virus", {"provirus", "phage_plasmid"})):
        dr = sum(r["mge_category"] in cats for r in d) / len(d) if d else 0.0
        pos = [r for r in res if r["set"] == s]
        pr = sum(r["mge_category"] in cats for r in pos) / len(pos) if pos else 0.0
        if pr < 10 * max(dr, floor):
            errs.append(f"{what}: {s}: rate {pr:.3f} < 10 x max(decoy {dr:.3f}, 1/{len(d)})")
        out.append(f"{s} {pr:.3f} vs decoy {dr:.3f}")
    return errs, f"{what}: " + "; ".join(out)


def _prerevision_note(gate):
    p = _evid("prerevision", "results")
    if not os.path.isfile(p):
        return
    res = read_tsv(p)
    man = {r["key"]: r["value"] for r in read_tsv(_evid("prerevision", "manifest"))}
    errs, line = gate(res, VSETS, "set A before the IP2 revision (code %s; not gated)" % man.get("code_commit", "?")[:7])
    print(line + ("; failed then: " + "; ".join(errs) if errs else ""))


def _validation_part(gate):
    errs, lines = [], []
    for what, tag, vsets in VALIDATION_SETS:
        man, res, e = _validation_common(tag, vsets)
        errs += [f"{what}: {x}" for x in e]
        if res is None:
            continue
        e2, line = gate(res, vsets, what)
        errs += e2
        lines.append(line)
    if not errs:
        _prerevision_note(gate)
        for l in lines:
            print(l)
    return errs


def part_decoys():
    """V1: decoys at Tier 1 or 2 in any category <= 5%, at Tier 1 <= 1% (recomputed from the per-element results), in
    the revision-informed set A and in the confirmation set B."""
    return _validation_part(_decoy_gate)


def part_positives():
    """V2: a result row per selected element; plasmid categories on held-out plasmids and provirus/phage_plasmid on
    archaeal viruses at >= 10 x max(decoy rate, 1/N decoys), in set A and in the confirmation set B."""
    errs = _validation_part(_positive_gate)
    for _what, tag, _v in VALIDATION_SETS:
        if os.path.isfile(_evid(tag, "summary")) and not os.path.getsize(_evid(tag, "summary")):
            errs.append(f"{os.path.relpath(_evid(tag, 'summary'), REPO)} empty")
    return errs


# ================================================================================ docs part (node-T5:N9)
ARCHREP_OUTPUTS = ["archrep_hits.tsv", "archrep_host_copies.tsv", "archrep_islands.tsv", "archrep_manifest.tsv"]


def _section(text, heading):
    """Text of the markdown section starting at the line `heading` up to the next heading of the same or higher
    level; '' when absent."""
    lines = text.splitlines()
    level = len(heading) - len(heading.lstrip("#"))
    for i, l in enumerate(lines):
        if l.strip() == heading:
            out = []
            for m in lines[i + 1:]:
                h = len(m) - len(m.lstrip("#"))
                if m.startswith("#") and 0 < h <= level:
                    break
                out.append(m)
            return "\n".join(out)
    return ""


def part_docs():
    """N9: output_guide documents every tier column, category, rule, flag, step and output; README and CHANGELOG
    describe categories, tiers and the archaeal searches (archaea only); docs/mge_tier_criteria.md is present and
    equals the generated document."""
    caa = _caa()
    errs = []
    rd = lambda *p: open(os.path.join(REPO, *p)).read()
    guide = rd("docs", "output_guide.md")
    sec = _section(guide, "## MGE categories and evidence tiers (`--classify-mge`)")
    if not sec:
        return ["docs/output_guide.md: section '## MGE categories and evidence tiers (`--classify-mge`)' missing"]
    table_cols = set()
    for l in sec.splitlines():
        if l.startswith("| `"):
            table_cols |= set(re.findall(r"`([a-z_]+)`", l.split("|")[1]))
    for c in caa.TIER_COLUMNS:
        if c not in table_cols:
            errs.append(f"output_guide: tier column {c} not in the column table")
    for c in sorted(table_cols - set(caa.TIER_COLUMNS)):
        errs.append(f"output_guide: column table lists {c}, not a tier column")
    for v in caa.TIER_CATEGORIES:
        if f"`{v}`" not in sec:
            errs.append(f"output_guide: category {v} not documented")
    rules = [rid for rid, _c, _t, _x in caa.TIER_RULES]
    rule_txt = re.sub(r"`([A-Z]+)(\d)`-`\1(\d)`", lambda m: " ".join(
        f"`{m.group(1)}{k}`" for k in range(int(m.group(2)), int(m.group(3)) + 1)), sec)
    for rid in rules:
        if f"`{rid}`" not in rule_txt:
            errs.append(f"output_guide: rule {rid} not documented")
    for f in sorted(TIER_FLAGS):
        if f"`{f}`" not in sec:
            errs.append(f"output_guide: flag {f} not documented")
    for o in ["mge_category_summary.tsv", "mge_tier_criteria.md", "results/archaeal_replication/",
              "results/replication_arcogs_search/", "(mge_tier_criteria.md)", "(archaeal_replication_calibration.md)",
              "(tier_validation.md)"] \
            + ARCHREP_OUTPUTS:
        if o not in sec:
            errs.append(f"output_guide: {o} not mentioned in the tier section")
    if not re.search(r"`island_calls\.tsv` gets `mge_category` and `mge_tier`", sec):
        errs.append("output_guide: island_calls.tsv columns mge_category/mge_tier not documented")
    for st in ("archaeal_replication", "replication_arcogs_search"):
        row = [l for l in guide.splitlines() if l.startswith(f"| `{st}` |")]
        if not row:
            errs.append(f"output_guide: step {st} not in the step table")
        elif "NOT_APPLICABLE" not in row[0] or "-t B/M/G" not in row[0]:
            errs.append(f"output_guide: step {st} row does not say it is NOT_APPLICABLE for -t B/M/G")
    if not any(l.startswith("| `results/archaeal_replication/`, `results/replication_arcogs_search/` |")
               for l in guide.splitlines()):
        errs.append("output_guide: the archaeal result directories are not in 'Other result directories'")
    readme = rd("README.md")
    rsec = _section(readme, "### Categories and evidence tiers")
    if not rsec:
        errs.append("README: section '### Categories and evidence tiers' missing")
    else:
        for v in caa.TIER_CATEGORIES:
            if f"`{v}`" not in rsec:
                errs.append(f"README: category {v} not named")
        for t in ["`mge_tier`", "`mge_tier_rule`", "`-t A`", "386", "refs/archaeal_replication/",
                  "bin/archaeal_replication.py", "--replication-arcogs", "Bacterial inputs use neither",
                  "docs/mge_tier_criteria.md", "docs/archaeal_replication_calibration.md", "docs/tier_validation.md",
                  "TIGER's own Pfam"]:
            if t not in rsec:
                errs.append(f"README: tier section lacks {t!r}")
    if "[Categories and evidence tiers](#categories-and-evidence-tiers)" not in readme:
        errs.append("README: options table does not link the tier section")
    ch = rd("CHANGELOG.md")
    first = ch.split("\n## ", 2)
    top = first[1] if len(first) > 1 else ""
    if not top.startswith("2026-10-21 — MGE categories with evidence tiers"):
        errs.append("CHANGELOG: the top entry is not the tier release")
    for t in ["`mge_category`", "`mge_tier`", "bin/archaeal_replication.py", "`-t A` only", "replication_arcogs_search",
              "NOT_APPLICABLE", "TIGER Pfam typing (every input domain)", "Rule revision", "docs/mge_tier_criteria.md",
              "docs/archaeal_replication_calibration.md", "docs/tier_validation.md", "rule revision after a validation gate"]:
        if t not in top:
            errs.append(f"CHANGELOG: top entry lacks {t!r}")
    errs += part_criteria()
    if not errs:
        print(f"output_guide: {len(caa.TIER_COLUMNS)} tier columns, {len(caa.TIER_CATEGORIES)} categories, "
              f"{len(rules)} rules, {len(TIER_FLAGS)} flags, 2 steps, {len(ARCHREP_OUTPUTS)} screen outputs documented; "
              "README and CHANGELOG describe categories, tiers and the archaeal-only searches")
    return errs


# ================================================================================ runs and effects parts (node-T5)
RUNS_ROOT = os.path.join(REPO, "tests", "integration", "runs")
ARCHAEAL_STEPS = ("archaeal_replication", "replication_arcogs_search")


def _kv(path):
    with open(path) as fh:
        return dict(l.rstrip("\n").split("\t", 1) for l in fh if "\t" in l)


def part_runs():
    """N4: in the final runs every island has a category and tier from the vocabulary; the -t A runs record the
    archaeal searches (both steps OK, the screen outputs with the bundle's checksums, every island naming both
    searches, every island's proteome found by the screen and by the replication-arCOG analysis) and the -t B run none (both steps NOT_APPLICABLE, no outputs, every island 'not applicable'); every run
    is fresh (check_run's freshness test); legacy columns equal the 4bf6ac4 harvests island by island and every other
    harvested file equals them apart from the new files (tier_effects.py's comparison: nothing UNATTRIBUTED)."""
    caa = _caa()
    errs = []
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import check_run
    bundle = {k: sha256(os.path.join(REFS, f)) for k, f in (("refs_faa_sha256", "refs.faa"),
                                                            ("families_tsv_sha256", "families.tsv"),
                                                            ("screen_config_sha256", "screen_config.tsv"))}
    report = []
    for run, dom in HARVESTS.items():
        rd = os.path.join(RUNS_ROOT, run)
        info = _kv(os.path.join(rd, "logs", "run_info.tsv"))
        errs += [f"{run}: {e}" for e in check_run.check_fresh(info)]
        cls = read_tsv(os.path.join(rd, "results", "island_mge_analysis", "island_mge_classification.tsv"))
        t_errs = _check_tier_table(cls, caa, run)
        errs += t_errs
        if any("missing tier columns" in e for e in t_errs):
            continue
        steps = {r["step"]: r for r in read_tsv(os.path.join(rd, "logs", "steps.tsv"))}
        A = os.path.join(rd, "results", "archaeal_replication")
        S = os.path.join(rd, "results", "replication_arcogs_search")
        if dom == "A":
            for st in ARCHAEAL_STEPS:
                if steps.get(st, {}).get("status") != "OK":
                    errs.append(f"{run}: step {st} is {steps.get(st, {}).get('status')!r}, not OK")
            miss = [f for f in ARCHREP_OUTPUTS if not os.path.isfile(os.path.join(A, f))]
            if miss:
                errs.append(f"{run}: archaeal screen outputs missing: {miss}")
            else:
                man = _kv(os.path.join(A, "archrep_manifest.tsv"))
                for k, v in bundle.items():
                    if man.get(k) != v:
                        errs.append(f"{run}: archrep_manifest {k} {man.get(k)} != bundle {v}")
                if man.get("pipeline_commit") != info.get("pipeline_commit"):
                    errs.append(f"{run}: archrep_manifest pipeline_commit differs from the run's")
            if not os.path.isfile(os.path.join(S, "replication_arcog_hits.tsv")):
                errs.append(f"{run}: results/replication_arcogs_search/replication_arcog_hits.tsv missing")
            bad = [r["island_uid"] for r in cls if not (r["archaeal_searches"].startswith(
                "attached-reference replication screen (") and r["archaeal_searches"].endswith(
                "replication arCOGs (pre-classification search)"))]
            if bad:
                errs.append(f"{run}: {len(bad)} island(s) do not record both archaeal searches, e.g. {bad[0]}")
            # every genome of a -t A run has a Prokka proteome: an island without one means the per-genome
            # directory was not found (the proteome-lookup defect fixed in cb6571b)
            nop = [r["island_uid"] for r in cls if r["archrep_status"] == "no proteome"]
            if nop:
                errs.append(f"{run}: {len(nop)} island(s) whose proteome the screen did not find, e.g. {nop[0]}")
            ri = os.path.join(rd, "results", "replication_arcogs", "replication_arcog_islands.tsv")
            n_ri = None
            if steps.get("replication_arcogs", {}).get("status") == "OK":
                if not os.path.isfile(ri):
                    errs.append(f"{run}: step replication_arcogs OK but {os.path.relpath(ri, rd)} missing")
                else:
                    ri_rows = read_tsv(ri)
                    n_ri = len(ri_rows)
                    nop = [r["island_uid"] for r in ri_rows if r["proteome_found"] != "yes"]
                    if nop:
                        errs.append(f"{run}: {len(nop)} island(s) without a proteome in the replication-arCOG "
                                    f"analysis, e.g. {nop[0]}")
            n_s = sum(1 for r in cls if r["archrep_status"] == "searched")
            report.append(f"{run} (-t A): {len(cls)} islands, both archaeal steps OK, {n_s} islands searched by the "
                          f"screen, every island's proteome found" +
                          (f" (screen and replication-arCOG analysis, {n_ri} islands)" if n_ri is not None else "") +
                          ", bundle checksums recorded")
        else:
            for st in ARCHAEAL_STEPS:
                if steps.get(st, {}).get("status") != "NOT_APPLICABLE":
                    errs.append(f"{run}: step {st} is {steps.get(st, {}).get('status')!r}, not NOT_APPLICABLE")
            for d in (A, S):
                if os.path.exists(d):
                    errs.append(f"{run}: {os.path.relpath(d, rd)} exists in a -t {dom} run")
            bad = [r["island_uid"] for r in cls if r["archaeal_searches"] != "not applicable (bacterial input)"
                   or r["archrep_status"] != "not applicable (bacterial input)"]
            if bad:
                errs.append(f"{run}: {len(bad)} island(s) record archaeal searches, e.g. {bad[0]}")
            report.append(f"{run} (-t {dom}): {len(cls)} islands, both archaeal steps NOT_APPLICABLE, no archaeal "
                          "outputs")
        cats = collections.Counter((r["mge_category"], r["mge_tier"]) for r in cls)
        report.append("  categories: " + ", ".join(f"{c}{' T' + t if t else ''} {n}" for (c, t), n in sorted(cats.items())))
    te = _module(os.path.join(REPO, "tests", "integration", "tier_effects.py"), "tier_effects_runs")
    rows = te.compare(te.OLD_REF)
    for r in rows:
        if r["attribution"] == "UNATTRIBUTED":
            errs.append(f"{r['run']} {r['status']} {r['file']}: UNATTRIBUTED (vs the 4bf6ac4 harvest)")
    st = collections.Counter((r["run"], r["status"]) for r in rows)
    for run in HARVESTS:
        report.append(f"{run} vs 4bf6ac4: " + ", ".join(f"{k} {st[(run, k)]}" for k in
                                                         ("identical", "metadata", "derived", "changed", "added",
                                                          "removed")))
    if not errs:
        for l in report:
            print(l)
    return errs


def part_effects():
    """N10: docs/reports/tier_effects.{md,tsv} regenerated from the final runs equal the committed files."""
    import subprocess
    p = subprocess.run([sys.executable, os.path.join(REPO, "tests", "integration", "tier_effects.py"), "--check"],
                       cwd=REPO, capture_output=True, text=True)
    print(p.stdout.strip()[-2000:])
    if p.returncode != 0 or "TIER_EFFECTS_OK" not in p.stdout:
        return [f"tier_effects.py --check rc={p.returncode}: {p.stderr.strip()[-400:]}"]
    return []


PARTS = {"bundle": (part_bundle, "TIERS_BUNDLE_OK"), "calibration": (part_calibration, "TIERS_CALIBRATION_OK"),
         "decoys": (part_decoys, "TIERS_DECOYS_OK"), "positives": (part_positives, "TIERS_POSITIVES_OK"),
         "columns": (part_columns, "TIERS_COLUMNS_OK"),
         "legacy": (part_legacy, "TIERS_LEGACY_OK"), "criteria": (part_criteria, "TIERS_CRITERIA_OK"),
         "docs": (part_docs, "TIERS_DOCS_OK"), "runs": (part_runs, "TIERS_RUNS_OK"),
         "effects": (part_effects, "TIERS_EFFECTS_OK")}
ALL_PARTS = ["bundle", "calibration", "columns", "legacy", "criteria", "decoys", "positives", "runs", "docs", "effects"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", required=True, choices=ALL_PARTS)
    a = ap.parse_args()
    if a.part not in PARTS:
        print(f"TIERS: part {a.part} not implemented yet")
        return 1
    fn, token = PARTS[a.part]
    errs = fn()
    if errs:
        print(f"TIERS_{a.part.upper()}: {len(errs)} problem(s)")
        for e in errs[:40]:
            print(" - " + e)
        return 1
    print(token)
    return 0


if __name__ == "__main__":
    sys.exit(main())
