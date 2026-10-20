#!/usr/bin/env python3
"""Gate oracle for the hash-seed experiment (leaf-F1:T4) and the full-dataset replicate (node-F4:N7).

    python tools/check_determinism.py --panel tests/calling/evidence/hash_seed_panel.tsv       DETERMINISM_PANEL_OK
    python tools/check_determinism.py --replicate tests/integration/hash_seed_replicate.tsv     DETERMINISM_REPLICATE_OK

Both files are tools/seed_experiment.py collect output (label, commit, gid, seed, file, digest; '#' lines are
provenance). Every task must have __input__ 'match' (the staged genome equals the recorded run's) and an outcome
ok or no_islands.

--panel   labels 'old' (commit RELEASE1, the release before patch 13), 'new', and optionally 'recorded' (the
          earlier runs' own outputs, seed unknown; their commit must have RELEASE1's calling files, so they are
          further draws of the old code); the same genomes and the same 6+ seeds under old and new. An old draw
          of a genome is its island set (__islands__: ID:contig:start-end per island) under one old seed or in the
          recorded run; the old variants are the distinct draws. Passes when
            positive control  V115_i2 or V287_i2 has 2+ old variants
            determinism       the new code gives one digest per genome and file across all seeds, the whole
                              output tree included (__tree__)
            no new calls      every island present in all old draws is called by the new code, and every island
                              the new code calls is present in at least one old draw. Independent ties combine:
                              a genome with k of them has up to 2^k old island sets, which 7 seeds need not
                              cover, so the new set may be a combination no seed produced (reported, allowed);
                              a genome with one old variant must keep it exactly
            fresh             the new commit is an ancestor of HEAD and TIGER/, patches/tiger/ and
                              bin/run_one_genome.sh are unchanged since it
--replicate  labels 'production' (the final runs as harvested on morty; seed recorded in params.tsv) and
          'replicate' (calling only, another seed); passes when both cover the same genomes, the production
          runs used seed 0, the replicate another seed, both name the same commit (fresh as above), and every
          file of every genome has the same digest under both (__tree__ excepted: production directories also
          hold the files of later pipeline steps).
Git: honours GIT_DIR/GIT_WORK_TREE.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RELEASE1 = "7e7c0d2a0ddb8a1cd87e4899f77d6c57f565f24c"
TIE_GENOMES = ("V115_i2", "V287_i2")
CALLING = ["TIGER", os.path.join("patches", "tiger"), os.path.join("bin", "run_one_genome.sh")]
META_FILES = ("__input__", "__outcome__", "__islands__", "__tree__")
ISLAND = __import__("re").compile(r"^.+:[^:]+:\d+-\d+$")


def island_set(value, where, errs):
    """__islands__ value -> frozenset of 'ID:contig:start-end'; 'none' -> empty; problems go to errs."""
    if value in (None, "MISSING"):
        errs.append(f"{where}: __islands__ {value or 'absent'}")
        return None
    if value == "none":
        return frozenset()
    items = value.split(",")
    bad = [x for x in items if not ISLAND.match(x)]
    if bad:
        errs.append(f"{where}: unparseable island entries {bad[:3]} (an ID with a comma?)")
    return frozenset(items)


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
    need = {"label", "commit", "gid", "seed", "file", "digest"}
    if not rows or not need <= set(rows[0]):
        sys.exit(f"{path}: not seed_experiment.py collect output")
    return rows


def fresh(commit):
    errs = []
    if git("merge-base", "--is-ancestor", commit, "HEAD").returncode != 0:
        return [f"commit {commit[:12]} is not an ancestor of HEAD"]
    changed = git("diff", "--name-only", commit, "HEAD", "--", *CALLING).stdout.split()
    if changed:
        errs.append(f"calling files changed since {commit[:12]} (stale; re-run): {changed[:6]}")
    return errs


def index(rows):
    """{label: {gid: {seed: {file: digest}}}} and {label: commits}."""
    d = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(dict)))
    commits = collections.defaultdict(set)
    for r in rows:
        d[r["label"]][r["gid"]][r["seed"]][r["file"]] = r["digest"]
        commits[r["label"]].add(r["commit"])
    return d, commits


def task_errors(d):
    errs = []
    for label, genomes in d.items():
        for gid, seeds in genomes.items():
            for seed, files in seeds.items():
                if files.get("__input__") != "match":
                    errs.append(f"{label} {gid} seed {seed}: input {files.get('__input__')}")
                if files.get("__outcome__", "").split("|")[0] not in ("ok", "no_islands"):
                    errs.append(f"{label} {gid} seed {seed}: outcome {files.get('__outcome__')}")
    return errs


def panel(path):
    rows = load(path)
    d, commits = index(rows)
    errs = []
    if set(d) not in ({"old", "new"}, {"old", "new", "recorded"}):
        return [f"labels {sorted(d)}, expected old, new and optionally recorded"], ""
    if commits["old"] != {RELEASE1}:
        errs.append(f"old rows name {sorted(commits['old'])}, expected {RELEASE1[:12]}")
    for c in commits.get("recorded", ()):
        if git("diff", "--quiet", c, RELEASE1, "--", *CALLING).returncode != 0:
            errs.append(f"recorded rows name {c[:12]}, whose calling files differ from {RELEASE1[:7]}")
    if len(commits["new"]) != 1:
        return errs + [f"new rows name {len(commits['new'])} commits"], ""
    new_commit = next(iter(commits["new"]))
    errs += fresh(new_commit)
    errs += task_errors(d)
    if set(d["old"]) != set(d["new"]):
        errs.append(f"genomes differ: old-only {sorted(set(d['old']) - set(d['new']))}, "
                    f"new-only {sorted(set(d['new']) - set(d['old']))}")
    report, varied, combos = [], [], []
    for gid in sorted(set(d["old"]) & set(d["new"])):
        so, sn = d["old"][gid], d["new"][gid]
        if set(so) != set(sn) or len(sn) < 6:
            errs.append(f"{gid}: seeds old {sorted(so)} new {sorted(sn)} (need the same 6+)")
            continue
        draws = {s: island_set(so[s].get("__islands__"), f"old {gid} seed {s}", errs) for s in so}
        rec = d["recorded"].get(gid, {}) if "recorded" in d else {}
        draws.update({f"recorded:{s}": island_set(rec[s].get("__islands__"), f"recorded {gid}", errs) for s in rec})
        new_calls = {s: island_set(sn[s].get("__islands__"), f"new {gid} seed {s}", errs) for s in sn}
        files = sorted({f for s in sn for f in sn[s]})
        nondet = [f for f in files if len({sn[s].get(f) for s in sn}) > 1]
        if nondet:
            errs.append(f"{gid}: new code gives different {nondet[:4]} across seeds")
        ov = {v for v in draws.values() if v is not None}
        nv = {v for v in new_calls.values() if v is not None}
        if not ov or not nv:
            continue
        stable, union = frozenset.intersection(*ov), frozenset.union(*ov)
        if len(ov) > 1:
            varied.append(gid)
        for ns in nv:
            lost, novel = sorted(stable - ns), sorted(ns - union)
            if lost:
                errs.append(f"{gid}: island(s) present in every old draw are not called by the new code: {lost[:3]}")
            if novel:
                errs.append(f"{gid}: the new code calls island(s) no old draw has: {novel[:3]}")
            if ns not in ov and not lost and not novel:
                combos.append(f"{gid}: the new island set is a combination of old islands that no old draw had")
        old_files_varied = [f for f in files if f not in META_FILES and len({so[s].get(f) for s in so}) > 1]
        report.append(f"  {gid:28s} seeds {len(sn)}  old (+recorded): {len(ov)} call variant(s), "
                      f"{len(old_files_varied)} file(s) varying across old seeds  new: {len(nv)} call variant, "
                      f"{len(nondet)} file(s) varying")
    if not any(g in varied for g in TIE_GENOMES):
        errs.append(f"positive control failed: one old variant for each of {TIE_GENOMES}")
    head = (f"panel: {len(d['new'])} genomes; old {RELEASE1[:7]} vs new {new_commit[:7]}; "
            f"old call sets vary for {varied}")
    return errs, head + "\n" + "\n".join(report + [f"  note: {c}" for c in combos])


def replicate(path):
    rows = load(path)
    d, commits = index(rows)
    errs = []
    if set(d) != {"production", "replicate"}:
        return [f"labels {sorted(d)}, expected production and replicate"], ""
    if len(commits["production"]) != 1 or commits["production"] != commits["replicate"]:
        errs.append(f"commits: production {sorted(commits['production'])}, replicate {sorted(commits['replicate'])}")
    else:
        errs += fresh(next(iter(commits["production"])))
    errs += task_errors(d)
    gp, gr = set(d["production"]), set(d["replicate"])
    if gp != gr:
        errs.append(f"genomes differ: production-only {sorted(gp - gr)[:5]}, replicate-only {sorted(gr - gp)[:5]}")
    n_same = n_files = 0
    seeds_r = set()
    for gid in sorted(gp & gr):
        sp, sr = d["production"][gid], d["replicate"][gid]
        if list(sp) != ["0"]:
            errs.append(f"{gid}: production seed {sorted(sp)}, expected 0")
        if len(sr) != 1 or "0" in sr:
            errs.append(f"{gid}: replicate seeds {sorted(sr)}, expected one seed other than 0")
        if not sp or not sr:
            continue
        fp, fr = next(iter(sp.values())), next(iter(sr.values()))
        seeds_r |= set(sr)
        for f in sorted((set(fp) | set(fr)) - {"__tree__"}):
            n_files += 1
            if fp.get(f) == fr.get(f):
                n_same += 1
            else:
                errs.append(f"{gid} {f}: production {fp.get(f, 'absent')[:12]} != replicate {fr.get(f, 'absent')[:12]}")
    head = (f"replicate: {len(gp & gr)} genomes, replicate seed(s) {sorted(seeds_r)}; {n_same} of {n_files} "
            f"genome-files identical")
    return errs, head


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--panel")
    g.add_argument("--replicate")
    a = ap.parse_args()
    errs, info = panel(a.panel) if a.panel else replicate(a.replicate)
    print(info)
    if errs:
        print("\n".join(errs[:40]) + (f"\n... {len(errs) - 40} more" if len(errs) > 40 else ""))
        sys.exit(1)
    print("DETERMINISM_PANEL_OK" if a.panel else "DETERMINISM_REPLICATE_OK")


if __name__ == "__main__":
    main()
