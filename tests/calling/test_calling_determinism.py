"""TIGER calls must not depend on Perl's hash order (follow-up to the audit; TIGER patch 13).

The fixtures are TIGER's real candidate files (genome.island.gff, the input of merge.pl) of V115_i2 and V287_i2 from
the 7234c7c methanogen run, together with that run's merged outputs. In both genomes the left- and right-side
queries of the integrase of the 9-kb '.9.CMD' element have equal support (27 and 27), and merge.pl chose between them
in Perl's hash order, so identical runs called the element 1-3 bp differently (tests/integration/tiger_replicates.tsv).
The calling scripts of the whole genome are covered end to end on morty by the seed experiment
(tools/seed_experiment.py, tests/calling/evidence/hash_seed_panel.tsv).
"""
import csv
import os
import re
import subprocess

import pytest

from calling_helpers import REPO, export, git

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(HERE, "fixtures", "tie")
SEEDS = [str(s) for s in range(1, 17)]   # the patched merge.pl: one output under each of these hash seeds
# The unpatched merge.pl chooses between the tied calls in its per-process hash order, which a fixed PERL_HASH_SEED
# (PERL_PERTURB_KEYS=2) does not pin down completely: on morty on 2026-10-22 the same seeds gave a 4/4 split of the
# two V287_i2 outputs on the login node and 5/3 on node527, and 8 runs of V115_i2 once all gave the same output (the
# chance of that is about 2^-7 for an even split). Its runs are therefore sampled until both alternatives have appeared.
MAX_OLD_RUNS = 64


def release1_merge_pl(dest):
    """merge.pl as it was before patch 13 (the release1 blob recorded in patches/tiger/MANIFEST.tsv)."""
    rows = {r["path"]: r for r in csv.DictReader(open(os.path.join(REPO, "patches", "tiger", "MANIFEST.tsv")),
                                                  delimiter="\t")}
    data = git("cat-file", "blob", rows["bin/merge.pl"]["release1_blob"], text=False)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    with open(dest, "wb") as fh:
        fh.write(data)
    return dest


def run_merge(script, gid, seed, wd):
    os.makedirs(wd, exist_ok=True)
    env = dict(os.environ, PERL_HASH_SEED=seed, PERL_PERTURB_KEYS="2")
    r = subprocess.run(["perl", script, os.path.join(FIX, f"{gid}.genome.island.gff"), "island", "genome", gid],
                       cwd=wd, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-800:]
    assert "uninitialized" not in r.stderr, r.stderr[-800:]
    return tuple(open(os.path.join(wd, f"genome.island.{k}.gff"), "rb").read() for k in ("merge", "nonoverlap"))


@pytest.mark.parametrize("gid", ["V115_i2", "V287_i2"])
def test_merge_ties_do_not_depend_on_perl_hash_order(tmp_path, gid):
    """Follow-up (patch 13): merge.pl's output on a real candidate file with a support tie is byte-identical under 16
    hash seeds; the tie goes to the call with the higher bit-score sum (the right-side query, crossover 7) and the
    output is one that the unpatched merge.pl also produces, so the patch picks an existing alternative. The unpatched
    merge.pl is run (at most MAX_OLD_RUNS times, one seed each) until it has given more than one output and the
    patched output among them."""
    script = export(os.path.join("TIGER", "bin", "merge.pl"), str(tmp_path / "code"))
    outs = {s: run_merge(script, gid, s, str(tmp_path / f"new_{s}")) for s in SEEDS}
    assert len(set(outs.values())) == 1, f"{len(set(outs.values()))} distinct outputs across {len(SEEDS)} seeds"
    merge_gff = outs[SEEDS[0]][0].decode()
    rows = [l.split("\t") for l in merge_gff.splitlines() if ".9.CMD;" in l]
    assert len(rows) == 1, rows
    attrs = dict(kv.split("=", 1) for kv in rows[0][8].split(";") if "=" in kv)
    assert (rows[0][5], attrs["side"], attrs["crossover"]) == ("27", "R90", "7"), (rows[0][5], attrs)
    old = release1_merge_pl(str(tmp_path / "old" / "merge.pl"))
    olds = set()
    for i in range(MAX_OLD_RUNS):
        olds.add(run_merge(old, gid, str(i + 1), str(tmp_path / f"old_{i + 1}")))
        if len(olds) > 1 and outs[SEEDS[0]] in olds:
            break
    assert len(olds) > 1, ("the fixture no longer exercises a hash-order tie in the unpatched merge.pl (%d runs)"
                           % MAX_OLD_RUNS)
    assert outs[SEEDS[0]] in olds


def test_calling_scripts_visit_hash_keys_in_sorted_order(tmp_path):
    """Follow-up (patch 13): no TIGER script the pipeline runs (islander.pl, tiger.pl, resolve3.pl, typing.pl and
    every script they call) iterates hash keys in Perl's hash order, and every sort of hash keys ends with the key
    itself (tools/perl_hash_order.py). In the release-1 tree (7e7c0d2) the check reports 102 sites, among them resolve3.pl's
    'Choose one at random' tandem choice and tater.pl's transposase serial numbers."""
    import sys
    bindir = export(os.path.join("TIGER", "bin"), str(tmp_path / "code"))
    r = subprocess.run([sys.executable, os.path.join(REPO, "tools", "perl_hash_order.py"), "--bin", bindir],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-1000:]
    scripts = int(re.search(r"(\d+) scripts", r.stdout).group(1))
    assert scripts >= 24, f"only {scripts} scripts found from the entry points: the call graph was not followed"
