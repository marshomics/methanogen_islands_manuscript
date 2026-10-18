"""Fixtures for the Aggregation leaf tests; helpers live in agg_helpers.py."""
import os
import stat
import sys
import tarfile

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from agg_helpers import DATA, FAKE_BLASTDBCMD, FAKE_BLASTN  # noqa: E402


@pytest.fixture(scope="session")
def june_pergenome(tmp_path_factory):
    """Four real per-genome directories of the June run (genome.fa, genome.gff, genome.stats, islesFinal.gff,
    run.log): G0038_i2 and G0055_i1 (2 islands each), G0075_i4 (one Reject island only), G0010_i1 (no islands,
    no islesFinal.gff; genome.fa/genome.stats/run.log only)."""
    d = tmp_path_factory.mktemp("june_pergenome")
    with tarfile.open(os.path.join(DATA, "june_pergenome.tar.xz")) as t:
        t.extractall(d, filter="data")
    return str(d)


@pytest.fixture(scope="session")
def fake_blast(tmp_path_factory):
    """Stub blastn / blastdbcmd executables (see agg_helpers.make_db)."""
    d = tmp_path_factory.mktemp("fakeblast")
    out = {}
    for name, body in (("blastn", FAKE_BLASTN), ("blastdbcmd", FAKE_BLASTDBCMD)):
        p = d / name
        p.write_text(body.replace("{python}", sys.executable))
        p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        out[name] = str(p)
    return out
