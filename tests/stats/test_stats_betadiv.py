"""Tests for bin/island_betadiv.py (CS-23, CS-24, CS-25, CS-26)."""
import math
import os

import numpy as np
import pandas as pd
import pytest
from scipy import stats as ss

import stats_june_inputs as J

IMPL = J.impl_params()


def tsv(p):
    return pd.read_csv(p, sep="\t")


@pytest.fixture(scope="module")
def june_fixed(tmp_path_factory):
    d = tmp_path_factory.mktemp("bd_fixed")
    res = J.results_dir(str(d / "results"))
    _fam, mat = J.corrected_families(str(d / "fam"))
    p = J.run(os.path.join(J.BIN, "island_betadiv.py"),
              ["--family-matrix", mat, "--metadata", J.METADATA, "--genome-table",
               os.path.join(res, "island_summary_per_genome.tsv"), "--allow-missing-metadata", "--outdir", d / "out",
               "--perm", 999])
    assert p.returncode == 0, p.stderr[-3000:]
    return {"out": str(d / "out"), "mat": mat, "res": res, "stderr": p.stderr}


def _null_dataset(rng, nA=18, nB=6, common=20, priv=8):
    """Group labels unrelated to content; genomes differ in how much they draw from a shared pool."""
    n = nA + nB
    p_i = rng.beta(0.7, 0.7, n)
    rows = []
    for i in range(n):
        shared = rng.random(common) < 0.6 * p_i[i] + 0.02
        own = np.zeros(n * priv, bool)
        own[i * priv:(i + 1) * priv] = rng.random(priv) < (1 - p_i[i])
        rows.append(np.r_[shared, own])
    P = np.array(rows)
    P[P.sum(1) == 0, 0] = True
    return P, rng.permutation(np.array(["A"] * nA + ["B"] * nB))


@pytest.mark.parametrize("impl", IMPL)
def test_turnover_test_keeps_its_size_under_the_null(impl, tmp_path):
    """CS-23: genome pairs are not independent (each genome is in n-1 pairs). Under a null with an unbalanced
    design (18 vs 6 genomes) and heterogeneous genomes, a test of within- vs between-group turnover must reject
    at about the nominal 5%. The baseline's Mann-Whitney over pairs rejects in about 30% of datasets; the
    genome-label permutation test keeps the level."""
    mod = J.import_script(impl, "island_betadiv.py", tmp_path)
    rng = np.random.default_rng(7)
    n_sim, rej = 200, 0
    for r in range(n_sim):
        P, lab = _null_dataset(rng)
        if impl == "fixed":
            M = mod.baselga_matrices(P)["sim"]
            p = mod.turnover_test(M, lab, None, permutations=199, seed=r)["p"]
        else:
            _rows, _w, _b, p = mod.betadiv_by_group(P.astype(bool), lab, "g")
        rej += p < 0.05
    assert rej / n_sim <= 0.09, rej / n_sim


@pytest.mark.parametrize("impl", IMPL)
def test_june_turnover_test_is_genome_level_and_stratified(impl, request, tmp_path):
    """CS-23: on the corrected June matrix the within- vs between-species turnover test permutes genome labels
    within location strata and reports the effect with a CI (corrected species turnover: within 0.757,
    between 0.875; the pairwise MWU p of 4.3e-9 treated 1596 pairs as independent)."""
    if impl == "fixed":
        out = request.getfixturevalue("june_fixed")["out"]
    else:
        script = J.script_for(impl, "island_betadiv.py", tmp_path)
        _fam, mat = J.corrected_families(str(tmp_path / "fam"))
        p = J.run(script, ["--family-matrix", mat, "--metadata", J.METADATA, "--outdir", tmp_path / "out"])
        assert p.returncode == 0, p.stderr[-2000:]
        out = str(tmp_path / "out")
    t = tsv(os.path.join(out, "betadiversity_tests.tsv")).set_index(["factor", "component"])
    r = t.loc[("species", "turnover_sim")]
    assert r["strata"] == "location" and r["unit"].startswith("genome labels permuted")
    assert r["mean_within"] == pytest.approx(0.757, abs=0.001) and r["mean_between"] == pytest.approx(0.875, abs=0.001)
    assert r["jackknife_ci_low"] < r["estimate"] < r["jackknife_ci_high"] and r["p"] <= 0.01


@pytest.mark.parametrize("impl", IMPL)
def test_empty_genome_pairs_are_undefined_not_nestedness(impl, tmp_path):
    """CS-24: a pair with an empty genome is not 'pure nestedness' and an empty-empty pair is not 'identical':
    the partition is undefined (NaN) for genomes without families."""
    mod = J.import_script(impl, "island_betadiv.py", tmp_path)
    x = np.array([1, 1, 0, 0], bool)
    e = np.zeros(4, bool)
    assert all(math.isnan(v) for v in mod.baselga_pair(x, e))
    assert all(math.isnan(v) for v in mod.baselga_pair(e, e))


def test_june_partition_excludes_island_free_genomes(june_fixed):
    """CS-24: the 15 genomes without island families are excluded and counted; with them gone the June
    within-species partition is turnover-dominated (beta_sim 0.757, beta_sne 0.049; the bundled run reported
    0.229 / 0.511, driven by 812 one-empty and 406 empty-empty pairs)."""
    b = tsv(os.path.join(june_fixed["out"], "betadiversity_by_group.tsv")).set_index(["factor", "component"])
    assert b.loc[("species", "turnover_sim"), "mean_within"] == pytest.approx(0.757, abs=0.001)
    assert b.loc[("species", "nestedness_sne"), "mean_within"] == pytest.approx(0.049, abs=0.001)
    assert b.loc[("location", "turnover_sim"), "mean_within"] == pytest.approx(0.719, abs=0.001)
    assert b.loc[("location", "nestedness_sne"), "mean_within"] == pytest.approx(0.064, abs=0.001)
    assert (b["n_excluded_no_family"] == 15).all() and (b["n_genomes"] == 57).all()
    notes = tsv(os.path.join(june_fixed["out"], "betadiv_notes.tsv"))
    assert notes["note"].str.contains("15 of 72 genomes carry no island family").any()


def test_partition_values_match_formulae():
    """CS-24: matrix form of the Baselga partition equals the pairwise formula on non-empty genomes."""
    import island_betadiv as bd
    rng = np.random.default_rng(0)
    P = rng.random((9, 12)) < 0.35
    P[P.sum(1) == 0, 0] = True
    M = bd.baselga_matrices(P)
    for i in range(9):
        for j in range(9):
            if i != j:
                sor, sim, sne = bd.baselga_pair(P[i], P[j])
                assert M["sor"][i, j] == pytest.approx(sor) and M["sim"][i, j] == pytest.approx(sim)
    with pytest.raises(ValueError):
        bd.baselga_matrices(np.vstack([P, np.zeros(12, bool)]))


@pytest.mark.parametrize("impl", IMPL)
def test_endemism_flags_singletons_and_has_a_null(impl, request, tmp_path):
    """CS-25: single-genome families are not 'private'; per-site private counts come with a site-label
    permutation null and a rarefied count (corrected June matrix: 6 private non-singleton families, 6 singletons)."""
    if impl == "fixed":
        out = request.getfixturevalue("june_fixed")["out"]
    else:
        script = J.script_for(impl, "island_betadiv.py", tmp_path)
        _fam, mat = J.corrected_families(str(tmp_path / "fam"))
        p = J.run(script, ["--family-matrix", mat, "--metadata", J.METADATA, "--outdir", tmp_path / "out"])
        assert p.returncode == 0
        out = str(tmp_path / "out")
    e = tsv(os.path.join(out, "family_endemism.tsv"))
    assert (e["category"] == "private").sum() == 6 and (e["category"] == "singleton (1 genome)").sum() == 6
    s = tsv(os.path.join(out, "endemism_by_site.tsv")).set_index("site")
    assert s["n_private_nonsingleton"].sum() == 6
    assert {"null_mean_private", "p_more_private_than_null", "rarefied_private_mean", "q_BH"}.issubset(s.columns)
    assert (s["rarefied_to_genomes"] == s["n_genomes"].min()).all()
    assert s.loc["gabon", "strata"] == "species"


@pytest.mark.parametrize("impl", IMPL)
def test_empty_cooccurrence_window_writes_table_and_note(impl, tmp_path):
    """CS-26: when no family falls in the prevalence window, an empty family_cooccurrence.tsv is written and the
    reason is reported (the bundled June run wrote nothing and said nothing)."""
    script = J.script_for(impl, "island_betadiv.py", tmp_path)
    _fam, mat = J.corrected_families(str(tmp_path / "fam"))
    args = ["--family-matrix", mat, "--metadata", J.METADATA, "--outdir", tmp_path / "out", "--min-prev", "0.45"]
    if impl == "fixed":
        res = J.results_dir(str(tmp_path / "results"))
        args += ["--genome-table", os.path.join(res, "island_summary_per_genome.tsv"), "--allow-missing-metadata",
                 "--perm", 199]
    p = J.run(script, args)
    assert p.returncode == 0, p.stderr[-2000:]
    c = tsv(tmp_path / "out" / "family_cooccurrence.tsv")
    assert len(c) == 0 and "association" in c.columns
    assert "nothing to test" in p.stderr


def test_cooccurrence_null_preserves_structure_and_labels_none(tmp_path):
    """CS-26: co-occurrence is tested with one family's presence permuted within species x location strata, and an
    odds ratio of 1 or undefined is labelled 'none'. Two families each confined to one species look exclusive
    across genomes but are not associated within strata."""
    accs = ["c%02d" % i for i in range(40)]
    sp = ["s1"] * 20 + ["s2"] * 20
    loc = (["l1"] * 10 + ["l2"] * 10) * 2
    fa = [1 if i < 15 else 0 for i in range(40)]                         # family A only in s1
    fb = [1 if 20 <= i < 35 else 0 for i in range(40)]                   # family B only in s2
    fc = [1] * 40
    pa = pd.DataFrame({"family_id": ["fA", "fB", "fC"], **{a: [fa[i], fb[i], fc[i]] for i, a in enumerate(accs)}})
    pa.to_csv(tmp_path / "pa.tsv", sep="\t", index=False)
    pd.DataFrame({"accession": accs, "status": "ok", "n_islands": 2, "genome_length_bp": 2e6}).to_csv(
        tmp_path / "gt.tsv", sep="\t", index=False)
    pd.DataFrame({"accession": accs, "species": sp, "location": loc}).to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    p = J.run(os.path.join(J.BIN, "island_betadiv.py"), ["--family-matrix", tmp_path / "pa.tsv", "--metadata",
                                                         tmp_path / "meta.tsv", "--genome-table", tmp_path / "gt.tsv",
                                                         "--outdir", tmp_path / "out", "--min-prev", "0.2",
                                                         "--perm", 499])
    assert p.returncode == 0, p.stderr[-2000:]
    c = tsv(tmp_path / "out" / "family_cooccurrence.tsv").set_index(["family_a", "family_b"])
    r = c.loc[("fA", "fB")]
    assert r["strata"] == "species+location" and r["association"] == "none" and r["n_strata_informative"] == 0
    assert math.isnan(r["p"]) and "not testable within strata" in r["note"]
    assert ss.fisher_exact([[0, 15], [15, 10]]).pvalue < 1e-3        # the unstratified test calls it 'exclusion'
