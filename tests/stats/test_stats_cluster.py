"""Tests for bin/cluster_islands.py (CS-00, CS-01, CS-02) and its family-table readers."""
import glob
import os
import shutil
import stat

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()


def find_tool(name):
    """A tool on PATH, from $MI_<NAME>, or from a sibling conda environment (local development)."""
    env = os.environ.get("MI_" + name.upper())
    if env and os.path.exists(env):
        return env
    w = shutil.which(name)
    if w:
        return w
    import sys
    envs = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(sys.executable))))
    hits = sorted(glob.glob(os.path.join(envs, "*", "bin", name)))
    return hits[0] if hits else None


SKANI = find_tool("skani")


def rand_seq(rng, n):
    return "".join(rng.choice(list("ACGT"), n))


def mutate(rng, s, rate):
    a = np.array(list(s))
    m = rng.random(len(a)) < rate
    a[m] = [rng.choice([c for c in "ACGT" if c != x]) for x in a[m]]
    return "".join(a)


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for h, s in recs:
            fh.write(">%s\n%s\n" % (h, s))


EDGE_HEADER = "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"


def edges_file(path, rows):
    with open(path, "w") as fh:
        fh.write(EDGE_HEADER)
        for a, b, ani, afa, afb in rows:
            fh.write("x/%s.fa\tx/%s.fa\t%s\t%s\t%s\t%s\t%s\n" % (a, b, ani, afa, afb, a, b))


@pytest.mark.parametrize("impl", IMPL)
def test_same_island_id_in_several_genomes_stays_separate(impl, tmp_path):
    """CS-00: islands are keyed by island_uid: four genomes sharing the TIGER id 'NoNick.9.CMD' keep four rows
    with their own accessions, and every genome with islands carries a family in the presence matrix (the
    baseline credited all four to the alphabetically last genome and zeroed the others)."""
    rng = np.random.default_rng(1)
    recs = [("G%d__NoNick.9.CMD" % i, rand_seq(rng, 300)) for i in range(1, 5)] + [("G5__NoNick.5.X", rand_seq(rng, 300))]
    write_fasta(tmp_path / "isl.fna", recs)
    (tmp_path / "edges.tsv").write_text(EDGE_HEADER)
    script = J.script_for(impl, "cluster_islands.py", tmp_path)
    p = J.run(script, ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "out", "--edges-in",
                       tmp_path / "edges.tsv"])
    assert p.returncode == 0, p.stderr
    fam = pd.read_csv(tmp_path / "out" / "island_families.tsv", sep="\t", dtype=str)
    pairs = set(zip(fam["accession"], fam["island_id"]))
    assert pairs == {("G1", "NoNick.9.CMD"), ("G2", "NoNick.9.CMD"), ("G3", "NoNick.9.CMD"), ("G4", "NoNick.9.CMD"),
                     ("G5", "NoNick.5.X")}
    pa = pd.read_csv(tmp_path / "out" / "family_presence_absence.tsv", sep="\t").set_index("family_id")
    assert (pa.sum(axis=0) >= 1).all() and pa.shape[1] == 5


def test_uid_keys_are_validated(tmp_path):
    """CS-00: duplicated island_uid headers and headers without '<accession>__' stop the run (exit 1)."""
    write_fasta(tmp_path / "dup.fna", [("G1__a", "ACGT" * 50), ("G1__a", "ACGT" * 50)])
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "dup.fna", "--outdir", tmp_path / "o",
                                                          "--edges-in", tmp_path / "dup.fna"])
    assert p.returncode == 1 and "duplicated island_uid" in p.stderr
    write_fasta(tmp_path / "bare.fna", [("NoNick.9.CMD", "ACGT" * 50)])
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "bare.fna", "--outdir", tmp_path / "o"])
    assert p.returncode == 1 and "not an island_uid" in p.stderr


def test_edges_keyed_by_bare_island_id_are_rejected(tmp_path):
    """CS-00: a skani table whose names are bare island ids (the June _skani_edges.tsv) is ambiguous and refused."""
    write_fasta(tmp_path / "isl.fna", [("G1__NoNick.10.CMD", "ACGT" * 50), ("G2__NoNick.19.CMD", "ACGT" * 50)])
    shutil.copyfile(os.path.join(J.RESULTS, "families", "_skani_edges.tsv"), tmp_path / "june_edges.tsv")
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "o",
                                                          "--edges-in", tmp_path / "june_edges.tsv"])
    assert p.returncode == 1 and "not island_uids" in p.stderr


def test_calls_cross_check(tmp_path):
    """CS-00: with --island-calls every called island must have exactly one sequence."""
    write_fasta(tmp_path / "isl.fna", [("G1__i1", "ACGT" * 50)])
    pd.DataFrame({"accession": ["G1", "G2"], "island_id": ["i1", "i1"]}).to_csv(tmp_path / "calls.tsv", sep="\t",
                                                                               index=False)
    (tmp_path / "e.tsv").write_text(EDGE_HEADER)
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "o",
                                                          "--edges-in", tmp_path / "e.tsv", "--island-calls",
                                                          tmp_path / "calls.tsv"])
    assert p.returncode == 1 and "G2__i1" in p.stderr


def test_family_matrix_reader_rejects_the_june_cs00_matrix(tmp_path):
    """CS-00, CS-04: a matrix in which genomes with islands carry no family (29 June columns) is rejected."""
    import cluster_islands as ci
    from mi_common import io as mio
    gt = mio.load_genome_table(J.genome_table(str(tmp_path)))
    P = ci.read_family_matrix(J.bundled_family_matrix())
    with pytest.raises(ValueError, match="have islands but no island family"):
        ci.family_matrix_for(P, gt, sorted(mio.analysed_genomes(gt)["accession"]))
    assert int((P.sum(axis=1) == 0).sum()) == 29


@pytest.mark.parametrize("impl", IMPL)
def test_one_sided_aligned_fraction_does_not_chain(impl, tmp_path):
    """CS-01: an edge needs the aligned fraction on BOTH islands, and complete linkage keeps families free of
    chains. Edges: A-B (AF 99/98%), C-D, D-E, E-F (95-97%) and B-C with AF 51.78/28.40 (the June link that joined
    the two halves of fam_00003). Expected: B-C is no edge, and the path C-D-E-F (C-E, C-F, D-F not similar)
    does not become one family."""
    rng = np.random.default_rng(2)
    names = ["G%d__i%d" % (k, k) for k in range(1, 7)]
    write_fasta(tmp_path / "isl.fna", [(n, rand_seq(rng, 200)) for n in names])
    ids = names if impl == "fixed" else [n.split("__")[1] for n in names]   # baseline: names by bare island id
    A, B, Cc, D, E, F = ids
    edges_file(tmp_path / "edges.tsv", [(A, B, 99.0, 99, 98), (Cc, D, 97.0, 97, 96), (B, Cc, 93.5, 51.78, 28.40),
                                        (D, E, 98.0, 95, 94), (E, F, 98.0, 95, 94)])
    script = J.script_for(impl, "cluster_islands.py", tmp_path)
    p = J.run(script, ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "out", "--edges-in",
                       tmp_path / "edges.tsv"])
    assert p.returncode == 0, p.stderr
    fam = pd.read_csv(tmp_path / "out" / "island_families.tsv", sep="\t", dtype=str)
    key = "island_uid" if impl == "fixed" else "island_id"
    of = dict(zip(fam[key], fam["family_id"]))
    assert of[A] == of[B]                                        # a two-sided edge links
    assert of[A] != of[Cc]                                       # one-sided AF (B-C) is not an edge
    assert fam.groupby("family_id").size().max() == 2            # C-D-E-F: complete linkage keeps cliques only


def test_family_summary_reports_diameter_and_min_ani(tmp_path):
    """CS-01: per-family minimum ANI, diameter and edge density are reported; --linkage single (comparison only)
    reproduces the chain."""
    names = ["G%d__i" % k for k in range(1, 4)]
    write_fasta(tmp_path / "isl.fna", [(n, "ACGT" * 60) for n in names])
    edges_file(tmp_path / "edges.tsv", [(names[0], names[1], 99.0, 99, 98), (names[1], names[2], 96.0, 90, 92)])
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "o",
                                                          "--edges-in", tmp_path / "edges.tsv", "--linkage", "single"])
    assert p.returncode == 0, p.stderr
    s = pd.read_csv(tmp_path / "o" / "family_summary.tsv", sep="\t").iloc[0]
    assert s["n_islands"] == 3 and s["min_ani"] == 96.0 and s["n_pairs_without_ani"] == 1
    assert s["edge_density"] == pytest.approx(2 / 3, abs=1e-4)
    w = pd.read_csv(tmp_path / "o" / "within_family_ani.tsv", sep="\t")
    assert len(w) == 3 and (w["skani_reported"] == "no").sum() == 1        # every within-family pair listed
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "o2",
                                                          "--edges-in", tmp_path / "edges.tsv"])
    s2 = pd.read_csv(tmp_path / "o2" / "family_summary.tsv", sep="\t")
    assert s2["n_islands"].max() == 2


@pytest.mark.skipif(SKANI is None, reason="skani not available")
def test_real_skani_clusters_homologous_islands_with_shared_ids(tmp_path):
    """CS-00, CS-01: real skani run: four 9-kb copies (98% pairwise identity) sharing one island_id form one
    family in four genomes; an island contained in a longer one (AF 26% on the longer) is not linked."""
    rng = np.random.default_rng(3)
    a, b = rand_seq(rng, 9000), rand_seq(rng, 15000)
    recs = [("G%d__NoNick.9.CMD" % k, mutate(rng, a, 0.01)) for k in range(1, 5)]
    recs += [("G1__NoNick.15.HYP", mutate(rng, b, 0.005)), ("G6__NoNick.15.HYP", mutate(rng, b, 0.005)),
             ("G5__NoNick.4.HYP", mutate(rng, b[3000:7000], 0.005)), ("G7__NoNick.12.X", rand_seq(rng, 12000))]
    write_fasta(tmp_path / "isl.fna", recs)
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir", tmp_path / "o",
                                                          "--skani", SKANI, "--threads", 2])
    assert p.returncode == 0, p.stderr
    fam = pd.read_csv(tmp_path / "o" / "island_families.tsv", sep="\t")
    f9 = fam[fam["island_id"] == "NoNick.9.CMD"]
    assert f9["family_id"].nunique() == 1 and set(f9["accession"]) == {"G1", "G2", "G3", "G4"}
    of = dict(zip(fam["island_uid"], fam["family_id"]))
    assert of["G5__NoNick.4.HYP"] != of["G1__NoNick.15.HYP"] and of["G1__NoNick.15.HYP"] == of["G6__NoNick.15.HYP"]
    info = dict(pd.read_csv(tmp_path / "o" / "clustering_info.tsv", sep="\t").values)
    assert info["skani_preset"] == "small" and "-c 30 -m 200" in info["skani_command"]


@pytest.mark.skipif(SKANI is None, reason="skani not available")
def test_small_genome_preset_recall(tmp_path):
    """CS-01: recall for short islands (5-8 kb at ~97% identity): the small-genome preset finds every true pair;
    the result is compared with skani's genome-sized defaults."""
    rng = np.random.default_rng(4)
    recs, truth = [], set()
    for f in range(6):
        base = rand_seq(rng, int(rng.integers(5000, 8000)))
        mem = ["G%d__f%d" % (g, f) for g in range(3)]
        recs += [(m, mutate(rng, base, 0.015)) for m in mem]
        truth |= {tuple(sorted((mem[i], mem[j]))) for i in range(3) for j in range(i + 1, 3)}
    write_fasta(tmp_path / "isl.fna", recs)
    found = {}
    for preset in ("small", "default"):
        p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "isl.fna", "--outdir",
                                                              tmp_path / preset, "--skani", SKANI, "--skani-preset",
                                                              preset, "--threads", 2])
        assert p.returncode == 0, p.stderr
        w = pd.read_csv(tmp_path / preset / "within_family_ani.tsv", sep="\t")
        found[preset] = {tuple(sorted(x)) for x in zip(w["island_uid_a"], w["island_uid_b"])} & truth
    assert found["small"] == truth
    assert len(found["small"]) >= len(found["default"])


def _fake_skani(tmp_path, rc):
    p = tmp_path / "skani_fake"
    p.write_text("#!/bin/sh\necho 'fake skani failure' >&2\nexit %d\n" % rc)
    p.chmod(p.stat().st_mode | stat.S_IEXEC)
    return str(p)


@pytest.mark.parametrize("impl", IMPL)
def test_missing_or_failing_skani_is_an_error(impl, tmp_path):
    """CS-02: no skani, or a failing skani, exits non-zero and leaves no family tables (not even stale ones from
    an earlier run), so downstream family analyses cannot run on singleton placeholders."""
    write_fasta(tmp_path / "isl.fna", [("G1__a", "ACGT" * 60), ("G2__a", "ACGT" * 60)])
    script = J.script_for(impl, "cluster_islands.py", tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    (out / "family_presence_absence.tsv").write_text("family_id\tOLD\nfam_00001\t1\n")   # stale earlier run
    for sk in ("/nonexistent/skani", _fake_skani(tmp_path, 3)):
        p = J.run(script, ["--fasta", tmp_path / "isl.fna", "--outdir", out, "--skani", sk])
        assert p.returncode != 0
        assert not (out / "family_presence_absence.tsv").exists() and not (out / "island_families.tsv").exists()


def test_no_island_sequences_is_not_applicable(tmp_path):
    """CS-02: an empty island FASTA (no islands called anywhere) is 'nothing to analyse' (exit 3, NOT_APPLICABLE),
    not an empty family result; stale family tables of an earlier run are removed. One island gives one
    singleton family."""
    (tmp_path / "empty.fna").write_text("")
    out = tmp_path / "out"
    out.mkdir()
    (out / "island_families.tsv").write_text("island_uid\tfamily_id\nOLD__x\tfam_00001\n")
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "empty.fna", "--outdir", out])
    assert p.returncode == 3 and p.stderr.strip().splitlines()[-1].startswith("NOT_APPLICABLE:")
    assert not (out / "island_families.tsv").exists()
    if SKANI is None:
        pytest.skip("skani not available for the one-island case")
    write_fasta(tmp_path / "one.fna", [("G1__i1", rand_seq(np.random.default_rng(1), 6000))])
    p = J.run(os.path.join(J.BIN, "cluster_islands.py"), ["--fasta", tmp_path / "one.fna", "--outdir", out,
                                                          "--skani", SKANI])
    assert p.returncode == 0, p.stderr[-2000:]
    fam = pd.read_csv(out / "island_families.tsv", sep="\t")
    assert list(fam["island_uid"]) == ["G1__i1"] and list(fam["family_size"]) == [1]
