"""Cross-validation of bin/mi_common/stats.py against R (stats, MASS, vegan).

Reference values: tests/fixtures/r_reference/r_*.tsv from tests/common/r/make_reference.R
(R 4.5.3, MASS 7.3-66, vegan 2.7.5; see r_versions.tsv).
"""
import math
import os

import numpy as np
import pandas as pd
import pytest

from mi_common import stats

REF = os.path.join(os.path.dirname(__file__), "..", "fixtures", "r_reference")


def rd(name):
    return pd.read_csv(os.path.join(REF, name), sep="\t")


def mc_tol(p, n):
    """Monte Carlo tolerance for comparing two permutation p-values estimated with n permutations each."""
    return 4 * math.sqrt(max(p * (1 - p), 1.0 / n) / n) * math.sqrt(2) + 2.0 / n


def _matrix(name, order):
    m = pd.read_csv(os.path.join(REF, name), sep="\t", index_col=0)
    return m.loc[order, order].values.astype(float)


@pytest.fixture(scope="module")
def presence():
    P = pd.read_csv(os.path.join(REF, "presence.tsv"), sep="\t", index_col=0)
    design = pd.read_csv(os.path.join(REF, "design.tsv"), sep="\t", dtype=str).set_index("genome").loc[P.index]
    return P, design.reset_index()


def test_bh_matches_p_adjust():
    """EA-14: BH must apply the step-up minimum and give ties equal q (R p.adjust 'BH')."""
    r = rd("r_bh.tsv")
    q = stats.bh(r["p"].values)
    exp = r["q"].values
    assert np.array_equal(np.isnan(q), np.isnan(exp))
    assert np.allclose(q[~np.isnan(q)], exp[~np.isnan(exp)], rtol=0, atol=1e-12)


def _r_uniroot_close(got, exp, tol=3e-4):
    """R's fisher.test solves limits/MLE with uniroot (tol ~1.2e-4) on t for values <= 1 and on 1/t above 1."""
    if np.isinf(exp) or exp == 0:
        return got == exp or (np.isinf(exp) and np.isinf(got))
    return abs(got - exp) <= tol if exp <= 1 else abs(1 / got - 1 / exp) <= tol


def _exact_conditional_ci(a, b, c, d, level=0.95):
    """Independent high-precision exact CI: solve Fisher's noncentral hypergeometric tail equations."""
    from scipy.optimize import brentq
    from scipy.stats import nchypergeom_fisher as nh
    M, n, N = a + b + c + d, a + b, a + c  # population, successes (row 1), draws (column 1)
    lo_x, hi_x = max(0, N - (M - n)), min(n, N)
    al = (1 - level) / 2
    def upper(x):
        return np.inf if x == hi_x else brentq(lambda lt: nh.cdf(x, M, n, N, np.exp(lt)) - al, -30, 30, xtol=1e-13)
    def lower(x):
        return -np.inf if x == lo_x else brentq(lambda lt: nh.sf(x - 1, M, n, N, np.exp(lt)) - al, -30, 30, xtol=1e-13)
    return np.exp(lower(a)), np.exp(upper(a))


def test_fisher_conditional_mle_and_exact_ci():
    """DC-20: odds ratio, CI and p come from the same conditional (exact) distribution."""
    r = rd("r_fisher.tsv")
    for _, row in r.iterrows():
        f = stats.fisher_2x2(row.a, row.b, row.c, row.d)
        assert f["p"] == pytest.approx(row.p, rel=1e-7, abs=1e-12)
        for got, exp in ((f["odds_ratio"], row.estimate), (f["ci_low"], row.conf_low), (f["ci_high"], row.conf_high)):
            assert _r_uniroot_close(got, exp), (row.a, row.b, row.c, row.d, got, exp)
        lo, hi = _exact_conditional_ci(int(row.a), int(row.b), int(row.c), int(row.d))
        for got, exp in ((f["ci_low"], lo), (f["ci_high"], hi)):
            assert (np.isinf(exp) and np.isinf(got)) or (exp == 0 and got == 0) or got == pytest.approx(exp, rel=1e-6)


def test_cmh_matches_mantelhaen():
    r = rd("r_cmh.tsv").iloc[0]
    t = rd("cmh.tsv")
    res = stats.cmh_2x2xk([[[x.a, x.b], [x.c, x.d]] for x in t.itertuples()])
    assert res["statistic"] == pytest.approx(r.statistic, rel=1e-9)
    assert res["p"] == pytest.approx(r.p, rel=1e-9)
    assert res["or_mh"] == pytest.approx(r.estimate, rel=1e-9)
    assert res["ci_low"] == pytest.approx(r.conf_low, rel=1e-6)
    assert res["ci_high"] == pytest.approx(r.conf_high, rel=1e-6)


def test_wilson_matches_prop_test_without_correction():
    """CC-32: Wilson CI equals R; an empty group gives NaN, not a 0% estimate."""
    for row in rd("r_wilson.tsv").itertuples():
        est, lo, hi = stats.wilson(row.k, row.n)
        assert lo == pytest.approx(row.low, abs=1e-10)
        assert hi == pytest.approx(row.high, abs=1e-10)
    assert all(math.isnan(x) for x in stats.wilson(0, 0))


def _r_term(t):
    return t.replace("C(Q(\"species\"))[T.", "species").replace("C(Q(\"location\"))[T.", "location").rstrip("]") \
        .replace("Intercept", "(Intercept)")


def test_poisson_glm_with_offset_matches_r():
    """L03/CS-05: Poisson GLM with log genome-size offset: coefficients, SEs, drop-one LR tests, dispersion."""
    ct = pd.read_csv(os.path.join(REF, "counts.tsv"), sep="\t", dtype={"species": str, "location": str})
    res = stats.count_glm(ct, "y_pois", ["species", "location"], offset="genome_mb", family="poisson")
    co = res["coefficients"].assign(term=lambda d: d["term"].map(_r_term)).set_index("term")
    rc = rd("r_glm_pois_coef.tsv").set_index("term")
    for t in rc.index:
        # R's IRLS stops at a relative deviance change of 1e-8; differences at ~1e-6 are R's convergence error
        assert co.loc[t, "estimate"] == pytest.approx(rc.loc[t, "estimate"], rel=1e-5, abs=1e-8)
        assert co.loc[t, "se"] == pytest.approx(rc.loc[t, "se"], rel=1e-5)
    lr = res["lr_tests"].set_index("term")
    for row in rd("r_glm_pois_drop1.tsv").itertuples():
        assert lr.loc[row.term, "lr_chi2"] == pytest.approx(row.lrt, rel=1e-6)
        assert lr.loc[row.term, "df"] == row.df
        assert lr.loc[row.term, "p"] == pytest.approx(row.p, rel=1e-6)
    assert res["pearson_dispersion_poisson"] == pytest.approx(rd("r_glm_pois_disp.tsv").iloc[0, 0], rel=1e-6)


def test_negative_binomial_glm_matches_glm_nb():
    """CS-05: dispersion is estimated (theta from MASS::glm.nb), not fixed at alpha=1; auto picks NB here."""
    ct = pd.read_csv(os.path.join(REF, "counts.tsv"), sep="\t", dtype={"species": str, "location": str})
    res = stats.count_glm(ct, "y_nb", ["species", "location"], offset="genome_mb", family="auto")
    th = rd("r_glm_nb_theta.tsv").iloc[0]
    assert res["family"] == "negbin"
    assert res["theta"] == pytest.approx(th.theta, rel=2e-3)
    assert res["nb_vs_poisson_lr"] == pytest.approx(2 * (th.loglik_nb - th.loglik_pois), rel=1e-4)
    co = res["coefficients"].assign(term=lambda d: d["term"].map(_r_term)).set_index("term")
    rc = rd("r_glm_nb_coef.tsv").set_index("term")
    for t in rc.index:
        assert co.loc[t, "estimate"] == pytest.approx(rc.loc[t, "estimate"], rel=2e-3, abs=2e-4)
        assert co.loc[t, "se"] == pytest.approx(rc.loc[t, "se"], rel=2e-3)
    lr = res["lr_tests"].set_index("term")
    for row in rd("r_glm_nb_drop1.tsv").itertuples():
        assert lr.loc[row.term, "lr_chi2"] == pytest.approx(row.lrt, rel=5e-3)


def test_auto_family_keeps_poisson_without_overdispersion():
    ct = pd.read_csv(os.path.join(REF, "counts.tsv"), sep="\t", dtype={"species": str, "location": str})
    res = stats.count_glm(ct, "y_pois", ["species", "location"], offset="genome_mb", family="auto")
    assert res["family"] == "poisson"
    assert res["n"] == len(ct)


def test_count_glm_rejects_bad_offset_and_reports_dropped_rows():
    """CS-05: missing genome lengths are not silently ignored."""
    ct = pd.read_csv(os.path.join(REF, "counts.tsv"), sep="\t", dtype=str)
    bad = ct.copy()
    bad.loc[0, "genome_mb"] = "0"
    with pytest.raises(ValueError):
        stats.count_glm(bad, "y_pois", ["species"], offset="genome_mb")
    miss = ct.copy()
    miss.loc[[1, 2], "genome_mb"] = ""
    res = stats.count_glm(miss, "y_pois", ["species", "location"], offset="genome_mb", family="poisson")
    assert res["dropped"] == 2 and res["n"] == len(ct) - 2 and any("dropped" in n for n in res["notes"])


def test_jaccard_matches_vegdist_and_empty_pairs_are_nan(presence):
    """CS-04: two empty genomes are not 'identical' (distance NaN, not 0)."""
    P, _ = presence
    D = stats.jaccard(P.values)
    R = _matrix("r_jaccard.tsv", list(P.index))
    assert np.allclose(D, R, atol=1e-12)
    E = stats.jaccard(np.array([[0, 0, 0], [0, 0, 0], [1, 0, 1]]))
    assert np.isnan(E[0, 1]) and E[0, 0] == 0 and E[2, 0] == 1.0


def test_permanova_margin_statistics_match_adonis2(presence):
    """CS-03: species and location fitted jointly with marginal SS (adonis2 by='margin')."""
    P, design = presence
    D = stats.jaccard(P.values)
    res = stats.permanova(D, design, ["species", "location"], permutations=0).set_index("term")
    ref = rd("r_adonis_margin_stats.tsv").set_index("term")
    for t in ("species", "location", "Residual", "Total"):
        assert res.loc[t, "Df"] == ref.loc[t, "Df"]
        assert res.loc[t, "SumOfSqs"] == pytest.approx(ref.loc[t, "SumOfSqs"], rel=1e-9)
        assert res.loc[t, "R2"] == pytest.approx(ref.loc[t, "R2"], rel=1e-9)
    for t in ("species", "location"):
        assert res.loc[t, "F"] == pytest.approx(ref.loc[t, "F"], rel=1e-9)


@pytest.mark.slow
def test_permanova_restricted_permutation_p_matches_vegan_blocks(presence):
    """CS-03: each term permuted within strata of the other factor (vegan how(blocks=...))."""
    P, design = presence
    D = stats.jaccard(P.values)
    n = 9999
    res = stats.permanova(D, design, ["species", "location"], permutations=n, seed=7).set_index("term")
    ref = rd("r_adonis_margin_p.tsv").set_index("term")
    assert res.loc["species", "strata"] == "location" and res.loc["location", "strata"] == "species"
    for t in ("species", "location"):
        assert abs(res.loc[t, "p"] - ref.loc[t, "p"]) <= mc_tol(ref.loc[t, "p"], n)


@pytest.mark.slow
def test_permdisp_matches_betadisper(presence):
    P, design = presence
    D = stats.jaccard(P.values)
    res = stats.permdisp(D, design["species"].values, permutations=9999, seed=3)
    ref = rd("r_betadisper.tsv").iloc[0]
    dist = rd("r_betadisper_distances.tsv")
    assert np.allclose(res["distances"], dist["distance"].values, atol=1e-10)
    assert res["F"] == pytest.approx(ref.F, rel=1e-9)
    assert abs(res["p"] - ref.p) <= mc_tol(ref.p, 9999)


@pytest.mark.slow
def test_mantel_and_partial_mantel_match_vegan(presence):
    P, _ = presence
    order = list(P.index)
    D1 = stats.jaccard(P.values)
    D2 = _matrix("dist2.tsv", order)
    D3 = _matrix("dist3.tsv", order)
    ref = rd("r_mantel.tsv").set_index("test")
    n = 9999
    for test, kw in (("pearson", {"method": "pearson"}), ("spearman", {"method": "spearman"}),
                     ("partial_pearson", {"method": "pearson", "partial": D3})):
        res = stats.mantel(D1, D2, permutations=n, seed=11, **kw)
        assert res["r"] == pytest.approx(ref.loc[test, "r"], rel=1e-9, abs=1e-12)
        assert abs(res["p"] - ref.loc[test, "p"]) <= mc_tol(ref.loc[test, "p"], n)


def test_permanova_untestable_term_gets_nan_p():
    """A term that never varies within strata of the other factor cannot be tested by restricted permutation."""
    rng = np.random.default_rng(0)
    P = (rng.random((12, 8)) > 0.5).astype(int)
    P[P.sum(1) == 0, 0] = 1
    design = pd.DataFrame({"a": ["x"] * 6 + ["y"] * 6, "b": ["u"] * 6 + ["v"] * 6})  # a and b identical
    res = stats.permanova(stats.jaccard(P), design, ["a", "b"], permutations=99).set_index("term")
    assert math.isnan(res.loc["a", "p"]) and res.loc["a", "n_strata_informative"] == 0


def test_genome_permutation_keeps_units_of_a_genome_together():
    """CS-06/DC-01: labels are permuted among genomes, not among islands/genes."""
    units = pd.DataFrame({"genome": ["g1"] * 5 + ["g2"] * 5 + ["g3", "g4"],
                          "grp": ["A"] * 5 + ["B"] * 5 + ["A", "B"],
                          "y": [1] * 5 + [0] * 5 + [1, 0]})

    def stat(u):
        return u.loc[u.grp == "A", "y"].mean() - u.loc[u.grp == "B", "y"].mean()

    res = stats.genome_permutation_test(units, "genome", "grp", stat, permutations=2000, seed=1)
    # only 4 genomes: 6 distinct label assignments, so p cannot be small
    assert res["n_genomes"] == 4 and res["p"] > 0.2


def test_cluster_bootstrap_ci_resamples_clusters():
    units = pd.DataFrame({"fam": np.repeat(np.arange(10), 3), "x": np.repeat(np.arange(10, dtype=float), 3)})
    res = stats.cluster_bootstrap_ci(units, "fam", lambda u: u["x"].mean(), B=500, seed=2)
    assert res["n_clusters"] == 10 and res["ci_low"] < 4.5 < res["ci_high"]
