"""Tests for bin/island_rda.py (L07, CS-20, CS-21, CS-22).

Reference values for the partial db-RDA tests come from vegan 2.7.5 (tests/stats/r/make_rda_reference.R on the
seeded fixture tests/stats/fixtures/rda_*.tsv; tests/stats/r/make_rda_fixture.py).
"""
import math
import os

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()
FIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures")


def tsv(p):
    return pd.read_csv(p, sep="\t")


def mc_tol(p, n):
    """Tolerance for two independent permutation p-values with n permutations each (as in tests/common)."""
    return 4 * math.sqrt(max(p * (1 - p), 1.0 / n) / n) * math.sqrt(2) + 2.0 / n


def june_run(tmp_path, impl, extra=()):
    script = J.script_for(impl, "island_rda.py", tmp_path)
    _fam, mat = J.corrected_families(str(tmp_path / "fam"))
    args = ["--family-matrix", mat, "--metadata", J.METADATA, "--outdir", tmp_path / "out", "--perm", 199]
    if impl == "fixed":
        res = J.results_dir(str(tmp_path / "results"))
        args += ["--genome-table", os.path.join(res, "island_summary_per_genome.tsv"), "--allow-missing-metadata"]
    p = J.run(script, args + list(extra))
    assert p.returncode == 0, p.stderr[-2000:]
    return tmp_path / "out", p


@pytest.mark.parametrize("impl", IMPL)
def test_environment_needs_explicit_env_cols(impl, tmp_path):
    """L07: without --env-cols no environment fraction is fitted (the baseline silently used every numeric
    metadata column: gc;cds); with --env-cols each fraction is labelled with the variables it uses."""
    out, _p = june_run(tmp_path, impl)
    t = tsv(out / "rda_tests.tsv")
    assert not t["predictor_set"].astype(str).str.contains("environment").any()
    if impl == "fixed":
        out2, _ = june_run(tmp_path / "with_env", impl, ["--env-cols", "gc"])
        t2 = tsv(out2 / "rda_tests.tsv")
        env = t2[(t2["predictor_set"] == "environment") & (t2["test_type"] == "marginal")].iloc[0]
        assert env["variables"] == "gc"
        v = tsv(out2 / "rda_variance_partition.tsv")
        assert v["fraction"].str.contains(r"unique environment \(gc\)").any()


def test_partial_dbrda_matches_vegan():
    """CS-20: marginal, conditional (unique-fraction) and full db-RDA pseudo-F equal vegan::anova(dbrda(), by =
    'margin'); permutation p-values agree within Monte Carlo error (residuals of the conditioning model are
    permuted, as vegan's reduced model does)."""
    import island_rda as rda
    from mi_common import stats
    P = pd.read_csv(os.path.join(FIX, "rda_presence.tsv"), sep="\t", index_col=0)
    d = pd.read_csv(os.path.join(FIX, "rda_design.tsv"), sep="\t", dtype=str).set_index("genome").loc[P.index]
    G = rda.gower(np.sqrt(stats.jaccard(P.values)))
    S, _ = rda.dummies(d["species"].rename("species"))
    L, _ = rda.dummies(d["location"].rename("location"))
    ref = tsv(os.path.join(FIX, "r_dbrda_tests.tsv")).set_index("test")
    n = int(ref["permutations"].iloc[0])
    cases = {"conditional_species": (S, L), "conditional_location": (L, S), "full": (np.hstack([S, L]), None),
             "marginal_species": (S, None), "marginal_location": (L, None)}
    for k, (X, W) in cases.items():
        r = rda.pseudo_f_test(G, X, W, permutations=n, seed=11)
        assert r["df"] == ref.loc[k, "df"]
        assert r["F"] == pytest.approx(ref.loc[k, "F"], rel=1e-9), k
        assert abs(r["p"] - ref.loc[k, "p"]) <= mc_tol(ref.loc[k, "p"], n), (k, r["p"], ref.loc[k, "p"])


def test_varpart_matches_vegan():
    """CS-20: unique and shared adjusted-R^2 fractions equal vegan::varpart (two tables)."""
    import island_rda as rda
    from mi_common import stats
    P = pd.read_csv(os.path.join(FIX, "rda_presence.tsv"), sep="\t", index_col=0)
    d = pd.read_csv(os.path.join(FIX, "rda_design.tsv"), sep="\t", dtype=str).set_index("genome").loc[P.index]
    G = rda.gower(np.sqrt(stats.jaccard(P.values)))
    S, _ = rda.dummies(d["species"].rename("species"))
    L, _ = rda.dummies(d["location"].rename("location"))
    vp = rda.varpart(G, {"species": (S, []), "location": (L, [])}, len(P))
    ref = tsv(os.path.join(FIX, "r_dbrda_varpart.tsv")).set_index("fraction")["adj_R2"]
    assert vp["unique"]["species"] == pytest.approx(ref["unique_species"], abs=1e-10)
    assert vp["unique"]["location"] == pytest.approx(ref["unique_location"], abs=1e-10)
    assert vp["shared"] == pytest.approx(ref["shared"], abs=1e-10)
    assert vp["total"] == pytest.approx(ref["total"], abs=1e-10)


@pytest.mark.parametrize("impl", IMPL)
def test_unique_fractions_are_tested(impl, tmp_path):
    """CS-20: rda_tests.tsv holds a conditional (partial db-RDA) test for each unique fraction, not only marginal
    per-set and full-model tests; the marginal rows are labelled as confounded."""
    out, _p = june_run(tmp_path, impl)
    t = tsv(out / "rda_tests.tsv")
    cond = t[t["test_type"] == "conditional"].set_index("predictor_set")
    assert set(cond.index) == {"species", "location"}
    assert cond.loc["location", "conditioned_on"].startswith("species")
    assert "residuals" in cond.loc["species", "permutation"]
    assert (t[t["test_type"] == "marginal"]["note"].str.contains("confounded")).all()
    assert "q_BH" in t.columns


@pytest.mark.parametrize("impl", IMPL)
def test_negative_fractions_are_drawn_not_clipped(impl, tmp_path):
    """CS-21: a negative adjusted fraction (June with --env-cols gc,cds: unique species -0.008) is plotted below
    zero, so the bars sum to the reported total; sqrt(Jaccard) gives a Gower matrix without negative eigenvalues
    (plain Jaccard: 1.3% negative mass)."""
    if impl == "fixed":
        out, p = june_run(tmp_path, impl, ["--env-cols", "gc,cds"])
        v = tsv(out / "rda_variance_partition.tsv")
        assert v["negative_eigenvalue_fraction"].iloc[0] < 1e-10
        assert "plain Jaccard 1.26%" in p.stdout
    else:
        out, p = june_run(tmp_path, impl)
    texts = J.svg_texts(out / "cmp_rda_varpart.svg")
    assert any(t.strip().startswith("-0.0") for t in texts), texts


def test_varpart_bar_values_keep_sign():
    """CS-21: the bar values are the estimated fractions, negative ones included."""
    import island_rda as rda
    vp = {"names": ["species", "location"], "unique": {"species": -0.01, "location": 0.02}, "shared": 0.03,
          "residual": 0.96}
    _labels, vals, _cols = rda.varpart_bar_values(vp)
    assert vals == [-0.01, 0.02, 0.03, 0.96] and abs(sum(vals) - 1.0) < 1e-12


@pytest.mark.parametrize("impl", IMPL)
def test_missing_covariates_excluded_not_imputed(impl, tmp_path):
    """CS-22: a genome with a missing environmental value is excluded and counted, not mean-imputed."""
    meta = pd.read_csv(J.METADATA, sep="\t", dtype=str)
    meta.columns = [c.strip() for c in meta.columns]
    meta = meta.apply(lambda c: c.str.strip())
    _fam, mat = J.corrected_families(str(tmp_path / "fam"))
    carriers = pd.read_csv(mat, sep="\t").columns[1:]
    victim = sorted(carriers)[0]
    meta.loc[meta["accession"] == victim, "gc"] = ""
    meta.to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    script = J.script_for(impl, "island_rda.py", tmp_path)
    args = ["--family-matrix", mat, "--metadata", tmp_path / "meta.tsv", "--outdir", tmp_path / "out", "--perm", 99,
            "--env-cols", "gc"]
    if impl == "fixed":
        res = J.results_dir(str(tmp_path / "results"))
        args += ["--genome-table", os.path.join(res, "island_summary_per_genome.tsv"), "--allow-missing-metadata"]
    p = J.run(script, args)
    assert p.returncode == 0, p.stderr[-2000:]
    g = tsv(tmp_path / "out" / "rda_genomes.tsv").set_index("accession")
    assert g.loc[victim, "used"] == "no" and "gc" in g.loc[victim, "reason_excluded"]
    t = tsv(tmp_path / "out" / "rda_tests.tsv")
    assert (t["n_genomes"] == 56).all()
