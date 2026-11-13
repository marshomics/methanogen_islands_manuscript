#!/usr/bin/env python3
"""Regenerate or check patches/tiger/MANIFEST.tsv from the tracked TIGER/ tree and the patch series.

    python tools/tiger_manifest.py --check     prints TIGER_MANIFEST_OK when the committed file equals the regenerated one
    python tools/tiger_manifest.py --write     rewrites patches/tiger/MANIFEST.tsv

MANIFEST.tsv has one row per tracked TIGER file (paths relative to TIGER/) and the git blob of that file in each tree
state setup.sh recognises (setup.sh reads the columns by position, so new columns go at the end):
    upstream_blob   pinned upstream commit (patches/tiger/UPSTREAM.tsv:commit); '-' = absent (resolve3.pl)
    baseline_blob   upstream + patches 01..baseline_last_patch (the tree the pre-October setup.sh produced)
    patched_blob    upstream + all patches = the tracked TIGER/ tree
    patches         the patches that change the file
    release1_blob   upstream + patches 01..release1_last_patch (the tracked tree of the release before the
                    follow-up patches, 7e7c0d2)
    release2_blob   upstream + patches 01..release2_last_patch (the tracked tree of 7b9737f, before patch 15)
    release3_blob   upstream + patches 01..release3_last_patch (the tracked tree of 979de01..3bb3b5e, before
                    patches 19-21; numbers 16-18 are pipeline patches outside TIGER, so the series has a gap)
    release4_blob   upstream + patches 01..release4_last_patch (the tracked tree of 5c04581..06a51ee, before
                    patch 23; number 22 is a pipeline patch outside TIGER)
States are rebuilt by reverse-applying the series (patch -R -p1 -F 0) to a copy of the working tree, the way
tests/calling/test_calling_tiger.py does; the rebuilt upstream blobs must equal the recorded upstream column, which
cannot be regenerated without the upstream clone and is kept as it is.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDIR = os.path.join(REPO, "patches", "tiger")
COLS = ["path", "upstream_blob", "baseline_blob", "patched_blob", "patches", "release1_blob", "release2_blob",
        "release3_blob", "release4_blob"]


def blob(path):
    if not os.path.isfile(path):
        return "-"
    data = open(path, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def read_rows(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path)]
    return [dict(zip(lines[0], r)) for r in lines[1:]]


def upstream_value(key):
    for line in open(os.path.join(PDIR, "UPSTREAM.tsv")):
        k, _, v = line.rstrip("\n").partition("\t")
        if k == key:
            return v
    sys.exit(f"UPSTREAM.tsv has no {key}")


def series():
    return sorted(f for f in os.listdir(PDIR) if re.match(r"\d\d-.*\.patch$", f))


def touched(patch):
    out = set()
    for line in open(os.path.join(PDIR, patch), errors="replace"):
        m = re.match(r"\+\+\+ b/(\S+)", line)
        if m:
            out.add(m.group(1))
        m = re.match(r"--- a/(\S+)", line)
        if m:
            out.add(m.group(1))
    return out


def reverse(tree, patch):
    r = subprocess.run(["patch", "-d", tree, "-p1", "-F", "0", "-s", "-f", "-R"],
                       stdin=open(os.path.join(PDIR, patch)), capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"reverse-applying {patch} failed: {r.stdout}{r.stderr}")
    for dp, _, fs in os.walk(tree):  # BSD patch leaves an empty file where a created file was removed
        for f in fs:
            p = os.path.join(dp, f)
            if os.path.isfile(p) and (f.endswith((".orig", ".rej")) or os.path.getsize(p) == 0):
                os.remove(p)


def regenerate():
    old = read_rows(os.path.join(PDIR, "MANIFEST.tsv"))
    paths = [r["path"] for r in old]
    base_last, rel_last = int(upstream_value("baseline_last_patch")), int(upstream_value("release1_last_patch"))
    rel2_last = int(upstream_value("release2_last_patch"))
    rel3_last = int(upstream_value("release3_last_patch"))
    rel4_last = int(upstream_value("release4_last_patch"))
    tmp = tempfile.mkdtemp(prefix="tiger_manifest_", dir=os.path.join(REPO, "..") if os.access(
        os.path.join(REPO, ".."), os.W_OK) else None)
    try:
        tree = os.path.join(tmp, "TIGER")
        for p in paths:
            src = os.path.join(REPO, "TIGER", p)
            if os.path.isfile(src):
                os.makedirs(os.path.dirname(os.path.join(tree, p)), exist_ok=True)
                shutil.copy2(src, os.path.join(tree, p))
        state = {"patched_blob": {p: blob(os.path.join(tree, p)) for p in paths}}
        names = series()
        numbers = [int(x[:2]) for x in names]
        lasts = {"release4_blob": rel4_last, "release3_blob": rel3_last, "release2_blob": rel2_last,
                 "release1_blob": rel_last,
                 "baseline_blob": base_last}
        for i in range(len(names) - 1, -1, -1):
            reverse(tree, names[i])
            below = numbers[i - 1] if i else 0   # the highest patch number still applied
            # a state is reached when every patch above its last patch is reversed and none at or below it is
            # (the series may have gaps: patch numbers are shared with pipeline patches outside TIGER)
            for col, last in lasts.items():
                if numbers[i] > last >= below:
                    state[col] = {p: blob(os.path.join(tree, p)) for p in paths}
        for col in lasts:  # no patch after the state's last patch: the state is the patched state
            if col not in state:
                state[col] = dict(state["patched_blob"])
        upstream = {p: blob(os.path.join(tree, p)) for p in paths}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    bad = [r["path"] for r in old if upstream[r["path"]] != r["upstream_blob"]]
    if bad:
        sys.exit(f"reverse-applying the series does not give the recorded upstream blobs: {bad[:6]}")
    by_path = {p: [] for p in paths}
    for patch in names:
        for p in touched(patch):
            if p in by_path:
                by_path[p].append(patch[:2])
    rows = []
    for r in old:
        p = r["path"]
        rows.append([p, r["upstream_blob"], state["baseline_blob"][p], state["patched_blob"][p],
                     ",".join(by_path[p]) or "-", state["release1_blob"][p], state["release2_blob"][p],
                     state["release3_blob"][p], state["release4_blob"][p]])
    return "\t".join(COLS) + "\n" + "".join("\t".join(r) + "\n" for r in rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    a = ap.parse_args()
    text = regenerate()
    path = os.path.join(PDIR, "MANIFEST.tsv")
    if a.write:
        with open(path, "w") as fh:
            fh.write(text)
        print(f"wrote {path} ({text.count(chr(10)) - 1} files)")
        return
    if open(path).read() != text:
        old = open(path).read().splitlines()
        new = text.splitlines()
        diff = [f"  committed: {o}\n  regenerated: {n}" for o, n in zip(old, new) if o != n][:5]
        print("MANIFEST.tsv differs from the regenerated manifest:\n" + "\n".join(diff))
        sys.exit(1)
    print("TIGER_MANIFEST_OK")


if __name__ == "__main__":
    main()
