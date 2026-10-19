"""resolve3.pl on real TIGER/Islander intermediates (morty only: needs TIGER/db and the October 2026 test run).

The inputs are copied from the October H. salinarum NRC-1 run (two islands on NC_002607.1: an Islander+TIGER
call at 748843-755584 and a TIGER call at 174976-184992). Run on morty with
    MI_ON_MORTY=1 python -m pytest tests/calling -m morty
and in baseline mode (MI_CALLING_BASELINE=1) to see the upstream behaviour.
"""
import os
import shutil
import subprocess

import pytest

from calling_helpers import BASELINE, REPO, export, gff_rows

pytestmark = pytest.mark.morty

OCT = ("/ebio/abt3_scratch/jmarsh/software/science/.claude-science/jobs/74229608-29b5-42d6-ae04-e4ff08d5ae9b/"
       "out_arch/per_genome/GCF_000006805.1_ASM680v1")
DB = os.path.join(REPO, "TIGER", "db")


def require_morty_inputs():
    """Skip (as pytest.ini declares for the 'morty' marker) before anything reads the morty-only inputs."""
    if not os.path.isfile(os.path.join(DB, "housekeep_enrich.txt")) or not os.path.isdir(OCT):
        pytest.skip("needs TIGER/db and the October NRC-1 run (morty)")


def tiger_bin(tmp):
    """TIGER/bin under test with the installed db/ next to it (baseline: the base commit's TIGER/bin)."""
    require_morty_inputs()
    if not BASELINE:
        return os.path.join(REPO, "TIGER", "bin")
    root = os.path.join(str(tmp), "base")
    export("TIGER/bin", root)
    os.symlink(os.path.realpath(DB), os.path.join(root, "TIGER", "db"))
    return os.path.join(root, "TIGER", "bin")


def stage(tmp):
    require_morty_inputs()
    work = os.path.join(str(tmp), "work")
    os.makedirs(os.path.join(work, "trna"))
    for f in ("genome.fa", "genome.gff", "genome.stats", "genome.island.merge.gff", "islander.gff"):
        shutil.copy(os.path.join(OCT, f), os.path.join(work, f))
    shutil.copy(os.path.join(OCT, "trna", "ttm.gff"), os.path.join(work, "trna", "ttm.gff"))
    return work


def resolve3(tmp, work, tiger_file, islander_file):
    b = tiger_bin(tmp)
    r = subprocess.run(["perl", os.path.join(b, "resolve3.pl"), "mixed", "lenient", "genome", tiger_file, islander_file],
                       cwd=work, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stderr[-2000:]
    return [l.rstrip("\n").split("\t") for l in open(os.path.join(work, "resolve3.gff"))
            if not l.startswith("#") and len(l.split("\t")) >= 9]


def test_resolve3_keeps_islands_on_plasmid_replicons(tmp_path):
    """CC-34: islands whose TIGER or Islander line says replicon=Plm (a replicon typed as plasmid from assembly
    evidence) are kept by resolve3.pl; upstream skipped them silently, so plasmid island load was zero by
    construction."""
    work = stage(tmp_path)
    for f in ("genome.island.merge.gff", "islander.gff"):
        p = os.path.join(work, f)
        lines = []
        for ln in open(p):
            if ln.startswith("#") or len(ln.split("\t")) < 9:
                lines.append(ln)
                continue
            ln = ln.rstrip("\n")
            ln = ln.replace("replicon=Scf", "replicon=Plm") if "replicon=" in ln else ln.rstrip(";") + ";replicon=Plm;"
            lines.append(ln + "\n")
        open(p, "w").write("".join(lines))
    assert all("replicon=Plm" in l for l in open(os.path.join(work, "genome.island.merge.gff")))
    rows = resolve3(tmp_path, work, "genome.island.merge.gff", "islander.gff")
    spans = sorted((int(r[3]), int(r[4])) for r in rows)
    assert spans == [(174976, 184992), (748843, 755584)]


def test_resolve3_writes_zero_valued_attributes(tmp_path):
    """CC-36: an Islander-only island has supp=0, and resolve3.pl now writes 'supp=0' (and every other defined
    zero) instead of dropping the attribute, so true zeros do not reach the tables as blanks."""
    work = stage(tmp_path)
    open(os.path.join(work, "no_tiger.gff"), "w").close()
    rows = resolve3(tmp_path, work, "no_tiger.gff", "islander.gff")
    assert len(rows) == 1 and (int(rows[0][3]), int(rows[0][4])) == (748843, 755584)
    attrs = dict(kv.split("=", 1) for kv in rows[0][8].split(";") if "=" in kv)
    assert attrs.get("supp") == "0"
    assert gff_rows(os.path.join(work, "resolve3.gff")) == 1
