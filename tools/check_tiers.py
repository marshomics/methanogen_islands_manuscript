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
    """C3: the a2cf2da classifier and the current one, same inputs -> legacy columns and files byte-identical."""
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
            shutil.copyfile(os.path.join(rd, "results", "island_calls.tsv"), calls)
            out = os.path.join(tmp, f"{run}_{tag}")
            p = _run(script, _harvest_args(rd, calls, out, dom), REPO)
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


def _check_tier_table(cls, caa, what):
    errs = []
    rule = {rid: (cat, str(t)) for rid, cat, t, _x in caa.TIER_RULES}
    miss = [c for c in caa.TIER_COLUMNS if c not in cls[0]] if cls else ["<empty table>"]
    if miss:
        return [f"{what}: missing tier columns {miss}"]
    flags_ok = {"plasmid_score_only", "multi_module", "plasmid_score_below_chromosome", "boundaries_inferred",
                "archaeal_virus_reference_gap", "archaeal_conjugation_reference_gap", "annotation_fallback"}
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


PARTS = {"bundle": (part_bundle, "TIERS_BUNDLE_OK"), "columns": (part_columns, "TIERS_COLUMNS_OK"),
         "legacy": (part_legacy, "TIERS_LEGACY_OK"), "criteria": (part_criteria, "TIERS_CRITERIA_OK")}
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
