"""Exact statistics shared by the defense, cargo and replication modules (DC-01, DC-06, DC-07, DC-20)."""
import itertools
import math
import os

import numpy as np
import pandas as pd
import pytest
from scipy import stats as ss

import defense_islands as di
from mi_common import stats

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = {
    "k3": [(3, 1, 1, 3), (2, 2, 1, 4), (4, 0, 2, 2)],
    "sparse": [(1, 0, 0, 5), (0, 1, 1, 4), (1, 0, 0, 3), (0, 2, 1, 6), (1, 1, 0, 4), (0, 0, 1, 7), (2, 0, 1, 3)],
    "upper": [(2, 0, 0, 3), (1, 0, 0, 4)],
    "lower": [(0, 3, 2, 0), (0, 1, 1, 2)],
    "single": [(5, 2, 1, 9)],
    "big": [(15, 5, 6, 13), (3, 0, 5, 3), (1, 0, 2, 19)],
    "degenerate_stratum": [(3, 1, 1, 3), (0, 0, 2, 2), (2, 2, 1, 4)],
}


def _uniroot_close(got, exp, tol=3e-4):
    """R solves the MLE and the limits with uniroot (tol ~1.2e-4) on t for t <= 1 and on 1/t above 1."""
    if math.isinf(exp) or exp == 0:
        return got == exp
    return abs(got - exp) <= tol if exp <= 1 else abs(1 / got - 1 / exp) <= tol


def test_exact_stratified_test_matches_r_mantelhaen_exact():
    """DC-06, DC-07: exact_cmh reproduces R mantelhaen.test(exact=TRUE) / fisher.test (tests/defense/r/)."""
    ref = pd.read_csv(os.path.join(HERE, "data", "r_exact_cmh_reference.tsv"), sep="\t").set_index("case")
    assert set(ref.index) == set(CASES)
    for case, tabs in CASES.items():
        r = ref.loc[case]
        got = di.exact_cmh(tabs)
        for k_py, k_r in (("p", "p"), ("p_greater", "pg"), ("p_less", "pl")):
            assert got[k_py] == pytest.approx(float(r[k_r]), rel=1e-9, abs=1e-15), (case, k_py)
        for k_py, k_r in (("odds_ratio", "est"), ("ci_low", "lo"), ("ci_high", "hi")):
            assert _uniroot_close(got[k_py], float(r[k_r])), (case, k_py, got[k_py], r[k_r])


def _brute(tabs):
    """Joint conditional distribution of S = sum a_k by explicit enumeration of every stratum's support."""
    supports = []
    for a, b, c, d in tabs:
        m, n, t = a + b, c + d, a + c
        xs = range(max(0, t - n), min(m, t) + 1)
        supports.append([(x, math.comb(m, x) * math.comb(n, t - x)) for x in xs])
    joint = {}
    for combo in itertools.product(*supports):
        s = sum(x for x, _w in combo)
        joint[s] = joint.get(s, 0) + math.prod(w for _x, w in combo)
    return joint


def test_exact_stratified_test_matches_enumeration():
    """DC-06: p-values and the conditional MLE equal those from explicit enumeration of random stratified tables."""
    rng = np.random.default_rng(11)
    for _ in range(40):
        tabs = [tuple(int(x) for x in rng.integers(0, 5, 4)) for _k in range(int(rng.integers(1, 5)))]
        tabs = [t for t in tabs if sum(t) >= 2]
        if not tabs:
            continue
        got = di.exact_cmh(tabs)
        joint = _brute(tabs)
        tot = sum(joint.values())
        s_obs = sum(t[0] for t in tabs)
        if len(joint) == 1:
            assert got["p"] == 1.0
            continue
        pobs = joint[s_obs]
        p2 = sum(w for w in joint.values() if w <= pobs * (1 + 1e-7)) / tot
        assert got["p"] == pytest.approx(min(1.0, p2), rel=1e-9)
        assert got["p_greater"] == pytest.approx(sum(w for s, w in joint.items() if s >= s_obs) / tot, rel=1e-9)
        lo, hi = min(joint), max(joint)
        if lo < s_obs < hi:
            def mean(psi):
                ws = {s: w * psi ** s for s, w in joint.items()}
                return sum(s * w for s, w in ws.items()) / sum(ws.values())
            from scipy.optimize import brentq
            mle = math.exp(brentq(lambda lt: mean(math.exp(lt)) - s_obs, -40, 40, xtol=1e-13))
            assert got["odds_ratio"] == pytest.approx(mle, rel=1e-6)
        else:
            assert got["odds_ratio"] == (0.0 if s_obs == lo else math.inf)


def test_single_stratum_equals_contract_fisher():
    """DC-20: with one stratum the test is Fisher's exact test with the conditional-MLE odds ratio
    (identical to mi_common.stats.fisher_2x2); an empty cell gives 0/inf, never a Haldane estimate."""
    for t in [(5, 2, 1, 9), (2, 15, 0, 59), (0, 4, 6, 1), (3, 3, 3, 3)]:
        a = di.exact_cmh([t])
        b = stats.fisher_2x2(*t)
        assert a["p"] == pytest.approx(b["p"], rel=1e-9)
        assert _uniroot_close(a["odds_ratio"], b["odds_ratio"]) or a["odds_ratio"] == pytest.approx(b["odds_ratio"], rel=1e-6)
    assert di.exact_cmh([(2, 15, 0, 59)])["odds_ratio"] == math.inf


def test_uninformative_strata_do_not_change_the_test():
    """DC-06: strata with one observation or a single possible table leave p and the estimate unchanged."""
    base = [(3, 1, 1, 3), (2, 2, 1, 4)]
    a = di.exact_cmh(base)
    b = di.exact_cmh(base + [(1, 0, 0, 0), (0, 0, 2, 2), (3, 0, 0, 0)])
    assert a["p"] == pytest.approx(b["p"], rel=1e-12) and a["odds_ratio"] == pytest.approx(b["odds_ratio"], rel=1e-9)
    assert b["n_strata_informative"] == 2


def test_poisson_binomial_test_matches_enumeration():
    """DC-01: the exact Poisson-binomial p of the system-level placement null equals enumeration of 2^n outcomes."""
    rng = np.random.default_rng(5)
    for _ in range(20):
        n = int(rng.integers(1, 10))
        pr = rng.uniform(0, 0.6, n)
        pmf = np.zeros(n + 1)
        for bits in itertools.product((0, 1), repeat=n):
            pmf[sum(bits)] += np.prod([p if x else 1 - p for p, x in zip(pr, bits)])
        k = int(rng.integers(0, n + 1))
        p2, pg, pl = di.poisson_binomial_test(k, pr)
        assert p2 == pytest.approx(min(1.0, pmf[pmf <= pmf[k] * (1 + 1e-7)].sum()), rel=1e-9)
        assert pg == pytest.approx(pmf[k:].sum(), rel=1e-9) and pl == pytest.approx(pmf[:k + 1].sum(), rel=1e-9)
    with pytest.raises(ValueError):
        di.poisson_binomial_test(3, [0.5, 0.5])


def test_poisson_binomial_reduces_to_binomial():
    """DC-01: with equal probabilities the null is binomial (cross-check against scipy.stats.binomtest)."""
    p2, pg, pl = di.poisson_binomial_test(7, [0.2] * 15)
    assert p2 == pytest.approx(ss.binomtest(7, 15, 0.2).pvalue, rel=1e-9)
    assert pg == pytest.approx(ss.binom.sf(6, 15, 0.2), rel=1e-9)
