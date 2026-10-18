"""Tests for bin/genome_distance.py (CS-30)."""
import glob
import os
import shutil
import sys

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()


def mash_table(path, rows):
    with open(path, "w") as fh:
        for a, b, d in rows:
            fh.write("%s\t%s\t%s\t0\t900/1000\n" % (a, b, d))


def matrix(path):
    m = pd.read_csv(path, sep="\t", index_col=0)
    return m


@pytest.mark.parametrize("impl", IMPL)
def test_one_directional_pair_keeps_its_value(impl, tmp_path):
    """CS-30: a pair reported in one direction only keeps its distance (the baseline halved it by averaging
    with a 0)."""
    mash_table(tmp_path / "d.tsv", [("a.fna", "b.fna", 0.01), ("b.fna", "a.fna", 0.01), ("a.fna", "c.fna", 0.02),
                                    ("b.fna", "c.fna", 0.03), ("c.fna", "b.fna", 0.03)])
    script = J.script_for(impl, "genome_distance.py", tmp_path)
    p = J.run(script, ["--dist-in", tmp_path / "d.tsv", "--outdir", tmp_path / "out"])
    assert p.returncode == 0, p.stderr
    m = matrix(tmp_path / "out" / "genome_distances.tsv")
    assert m.loc["a", "c"] == pytest.approx(0.02) and m.loc["c", "a"] == pytest.approx(0.02)


@pytest.mark.parametrize("impl", IMPL)
def test_missing_pair_is_an_error_not_zero(impl, tmp_path):
    """CS-30: a pair without any Mash value stops the run instead of becoming distance 0 (identical genomes),
    and no matrix is written."""
    mash_table(tmp_path / "d.tsv", [("a.fna", "b.fna", 0.01), ("b.fna", "c.fna", 0.03), ("c.fna", "d.fna", 0.02)])
    script = J.script_for(impl, "genome_distance.py", tmp_path)
    p = J.run(script, ["--dist-in", tmp_path / "d.tsv", "--outdir", tmp_path / "out"])
    assert p.returncode == 1
    assert not (tmp_path / "out" / "genome_distances.tsv").exists()


def test_genome_ids_follow_contract_and_asymmetry_is_checked(tmp_path):
    """CS-30: ids are the contract genome ids (file name minus .gz and the FASTA extension, the ids the island
    tables use), and a pair whose two directions disagree is an error."""
    mash_table(tmp_path / "d.tsv", [("/x/GCF_000005845.2_ASM584v2_genomic.fna.gz", "/x/G2.fasta", 0.01),
                                    ("/x/G2.fasta", "/x/G3.fa", 0.02), ("/x/GCF_000005845.2_ASM584v2_genomic.fna.gz",
                                                                        "/x/G3.fa", 0.03)])
    p = J.run(os.path.join(J.BIN, "genome_distance.py"), ["--dist-in", tmp_path / "d.tsv", "--outdir", tmp_path / "o"])
    assert p.returncode == 0, p.stderr
    m = matrix(tmp_path / "o" / "genome_distances.tsv")
    assert sorted(m.index) == ["G2", "G3", "GCF_000005845.2_ASM584v2_genomic"] and m.index.name == "accession"
    mash_table(tmp_path / "bad.tsv", [("a", "b", 0.01), ("b", "a", 0.05), ("a", "c", 0.02), ("b", "c", 0.03)])
    p = J.run(os.path.join(J.BIN, "genome_distance.py"), ["--dist-in", tmp_path / "bad.tsv", "--outdir", tmp_path / "o2"])
    assert p.returncode == 1 and "differs between directions" in p.stderr


def _mash():
    w = shutil.which("mash")
    if w:
        return w
    envs = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(sys.executable))))
    hits = sorted(glob.glob(os.path.join(envs, "*", "bin", "mash")))
    return hits[0] if hits else None


@pytest.mark.skipif(_mash() is None, reason="mash not available")
def test_real_mash_matrix_is_complete_and_symmetric(tmp_path):
    """CS-30: with real Mash every pair has a value, the matrix is symmetric with a zero diagonal, and a missing
    mash binary is an error (exit 1), not a silent skip."""
    rng = np.random.default_rng(9)
    base = rng.choice(list("ACGT"), 120000)
    g = tmp_path / "g"
    g.mkdir()
    for k, r in enumerate((0.0, 0.01, 0.03, 0.05)):
        s = base.copy()
        m = rng.random(len(s)) < r
        s[m] = rng.choice(list("ACGT"), int(m.sum()))
        (g / ("G%d.fna" % k)).write_text(">c\n" + "".join(s) + "\n")
    p = J.run(os.path.join(J.BIN, "genome_distance.py"), ["--input-dir", g, "--outdir", tmp_path / "o", "--mash",
                                                          _mash(), "--threads", 1])
    assert p.returncode == 0, p.stderr
    m = matrix(tmp_path / "o" / "genome_distances.tsv").values
    assert np.allclose(m, m.T) and np.all(np.diag(m) == 0) and np.all(m[~np.eye(4, dtype=bool)] > 0)
    p = J.run(os.path.join(J.BIN, "genome_distance.py"), ["--input-dir", g, "--outdir", tmp_path / "o3", "--mash",
                                                          "/nonexistent/mash"])
    assert p.returncode == 1
