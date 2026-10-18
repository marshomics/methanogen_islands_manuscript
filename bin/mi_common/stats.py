"""Shared statistics (contract section 5).

Each function names the R implementation it reproduces; tests/common compares the two on fixtures.

Conventions: the genome is the unit of analysis; species and location are tested conditionally on each
other; counts use a log-length offset with estimated dispersion; distances use marginal PERMANOVA with
restricted permutations; BH step-up adjustment.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd
from scipy import stats as _ss

# --------------------------------------------------------------------------------------------- testing

def bh(p) -> np.ndarray:
    """Benjamini-Hochberg step-up q-values (R: p.adjust(p, 'BH')).

    NaN/inf inputs stay NaN and do not count towards m. Ties receive equal q.
    """
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    po = p[ok]
    order = np.argsort(po, kind="mergesort")
    adj = po[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(adj, 0.0, 1.0)
    q[ok] = out
    return q


def wilson(k, n, z: float = 1.959963984540054):
    """Wilson score interval without continuity correction (R: prop.test(k, n, correct=FALSE)$conf.int).

    Returns (estimate, low, high); all NaN when n == 0 (an empty group has no estimate; CC-32).
    """
    k, n = float(k), float(n)
    if n <= 0:
        return (math.nan, math.nan, math.nan)
    ph = k / n
    den = 1.0 + z * z / n
    cen = (ph + z * z / (2 * n)) / den
    half = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return (ph, max(0.0, cen - half), min(1.0, cen + half))


def fisher_2x2(a, b, c, d, alternative: str = "two-sided", conf_level: float = 0.95) -> dict:
    """Fisher exact test with conditional-MLE odds ratio and exact CI (R: fisher.test).

    Table [[a, b], [c, d]]. Estimate and CI come from the same conditional distribution as the p-value
    (no Haldane correction mixed with an exact p; DC-20).
    """
    tab = np.array([[a, b], [c, d]], dtype=int)
    res = _ss.fisher_exact(tab, alternative=alternative)
    orr = _ss.contingency.odds_ratio(tab, kind="conditional")
    try:
        ci = orr.confidence_interval(confidence_level=conf_level, alternative=alternative)
        lo, hi = float(ci.low), float(ci.high)
    except Exception:  # degenerate tables (e.g. a zero margin)
        lo, hi = math.nan, math.nan
    return {"a": int(a), "b": int(b), "c": int(c), "d": int(d), "odds_ratio": float(orr.statistic),
            "ci_low": lo, "ci_high": hi, "p": float(res.pvalue)}


def cmh_2x2xk(tables, correction: bool = True) -> dict:
    """Cochran-Mantel-Haenszel test for K stratified 2x2 tables (R: mantelhaen.test(correct=TRUE)).

    Strata with fewer than 2 observations are dropped (R refuses them); n_strata reports how many remain.
    Also returns the Mantel-Haenszel common odds ratio with its CI and the Breslow-Day homogeneity p.
    """
    from statsmodels.stats.contingency_tables import StratifiedTable

    tabs = [np.asarray(t, dtype=float) for t in tables]
    tabs = [t for t in tabs if t.shape == (2, 2) and t.sum() >= 2]
    if not tabs:
        return {"statistic": math.nan, "p": math.nan, "or_mh": math.nan, "ci_low": math.nan,
                "ci_high": math.nan, "breslow_day_p": math.nan, "n_strata": 0}
    st = StratifiedTable(tabs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        t = st.test_null_odds(correction=correction)
        try:
            lo, hi = st.oddsratio_pooled_confint()
        except Exception:
            lo, hi = math.nan, math.nan
        try:
            bd = st.test_equal_odds().pvalue if len(tabs) > 1 else math.nan
        except Exception:
            bd = math.nan
    return {"statistic": float(t.statistic), "p": float(t.pvalue), "or_mh": float(st.oddsratio_pooled),
            "ci_low": float(lo), "ci_high": float(hi), "breslow_day_p": float(bd), "n_strata": len(tabs)}


# ------------------------------------------------------------------------------------------ count GLM

def _rhs(terms, categorical):
    parts = []
    for t in terms:
        q = f'Q("{t}")'
        parts.append(f"C({q})" if t in categorical else q)
    return " + ".join(parts) if parts else "1"


def count_glm(df: pd.DataFrame, response: str, terms, offset: str | None = None, family: str = "auto",
              alpha_level: float = 0.05) -> dict:
    """Count model with log offset and estimated dispersion (R: glm(..., poisson) / MASS::glm.nb).

    * Poisson log-link GLM with ``offset = log(df[offset])`` when ``offset`` is given (values must be > 0).
    * family='auto': fit NB2 by maximum likelihood; use it only if the boundary-corrected LR test of
      NB vs Poisson has p < alpha_level; otherwise Poisson (under-dispersion leaves Poisson SEs
      conservative). family='poisson' or 'negbin' forces the choice.
    * NB coefficients and drop-one LR tests use alpha fixed at its ML estimate, as MASS::glm.nb reports.
    * Rows with missing values in the response, terms or offset are dropped and counted.

    Returns a dict with family, alpha/theta, Pearson dispersion of the Poisson fit, the NB-vs-Poisson LR
    test, n, dropped rows, notes, a coefficient table (estimate, se, z, p, rate ratio with 95% CI) and a
    drop-one LR table per term (R: drop1(fit, test='LRT')).
    """
    import statsmodels.api as sm
    import statsmodels.formula.api as smf

    terms = list(terms)
    cols = [response] + terms + ([offset] if offset else [])
    missing_cols = [c for c in cols if c not in df.columns]
    if missing_cols:
        raise ValueError(f"count_glm: columns not found: {missing_cols}")
    d = df[cols].copy()
    d = d.replace("", np.nan)
    n_in = len(d)
    d = d.dropna()
    notes = []
    dropped = n_in - len(d)
    if dropped:
        notes.append(f"{dropped} row(s) dropped for missing values")
    d[response] = pd.to_numeric(d[response], errors="raise").astype(float)
    if (d[response] < 0).any() or not np.allclose(d[response], np.round(d[response])):
        raise ValueError("count_glm: response must be non-negative integers")
    off = None
    if offset:
        ov = pd.to_numeric(d[offset], errors="raise").astype(float)
        if (ov <= 0).any():
            raise ValueError(f"count_glm: offset column {offset!r} has non-positive values")
        off = np.log(ov.values)
    categorical, kept = set(), []
    for t in terms:
        num = pd.to_numeric(d[t], errors="coerce")
        if num.notna().all():
            d[t] = num.astype(float)
        else:
            categorical.add(t)
        if d[t].nunique() < 2:
            notes.append(f"term {t!r} has a single level after filtering and was not estimated")
            continue
        kept.append(t)
    formula = f'Q("{response}") ~ ' + _rhs(kept, categorical)

    def fit_glm(form, fam):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return smf.glm(form, data=d, family=fam, offset=off).fit(tol=1e-12, maxiter=500)

    pois = fit_glm(formula, sm.families.Poisson())
    phi = float(pois.pearson_chi2 / pois.df_resid) if pois.df_resid > 0 else math.nan

    alpha = math.nan
    lr_nb = math.nan
    p_nb = math.nan
    if family in ("auto", "negbin"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                nbm = smf.negativebinomial(formula, data=d, offset=off, loglike_method="nb2")
                nbr = nbm.fit(disp=0, maxiter=500, method="bfgs")
            alpha = float(nbr.params["alpha"])
            lr_nb = max(0.0, 2.0 * (float(nbr.llf) - float(pois.llf)))
            p_nb = 0.5 * float(_ss.chi2.sf(lr_nb, 1)) if lr_nb > 0 else 1.0
        except Exception as e:  # pragma: no cover - reported, not hidden
            notes.append(f"negative binomial fit failed: {e}")
    use_nb = (family == "negbin") or (family == "auto" and np.isfinite(p_nb) and p_nb < alpha_level
                                       and np.isfinite(alpha) and alpha > 1e-8)
    if family == "negbin" and not np.isfinite(alpha):
        raise RuntimeError("count_glm: negative binomial requested but could not be fitted")
    fam = sm.families.NegativeBinomial(alpha=alpha) if use_nb else sm.families.Poisson()
    fit = fit_glm(formula, fam) if use_nb else pois
    if not getattr(fit, "converged", True):
        notes.append("IRLS did not converge")

    z = _ss.norm.ppf(0.975)
    coef = pd.DataFrame({"term": fit.params.index, "estimate": fit.params.values, "se": fit.bse.values,
                         "z": fit.tvalues.values, "p": fit.pvalues.values})
    coef["rate_ratio"] = np.exp(coef["estimate"])
    coef["rr_ci_low"] = np.exp(coef["estimate"] - z * coef["se"])
    coef["rr_ci_high"] = np.exp(coef["estimate"] + z * coef["se"])
    big = coef[(coef["term"] != "Intercept") & ((coef["estimate"].abs() > 15) | (coef["se"] > 1e3))]
    if len(big):
        notes.append("possible separation (a level with zero counts): " + ", ".join(big["term"]))

    lr_rows = []
    for t in kept:
        red_terms = [x for x in kept if x != t]
        red = fit_glm(f'Q("{response}") ~ ' + _rhs(red_terms, categorical), fam)
        dfree = int(len(fit.params) - len(red.params))
        stat = max(0.0, 2.0 * (float(fit.llf) - float(red.llf)))
        lr_rows.append({"term": t, "df": dfree, "lr_chi2": stat,
                        "p": float(_ss.chi2.sf(stat, dfree)) if dfree > 0 else math.nan})
    return {"family": "negbin" if use_nb else "poisson", "alpha": alpha if use_nb else 0.0,
            "theta": (1.0 / alpha) if use_nb and alpha > 0 else math.inf,
            "alpha_ml": alpha, "nb_vs_poisson_lr": lr_nb, "nb_vs_poisson_p": p_nb,
            "pearson_dispersion_poisson": phi, "n": int(len(d)), "dropped": int(dropped),
            "offset": offset or "", "formula": formula, "aic": float(fit.aic), "llf": float(fit.llf),
            "converged": bool(getattr(fit, "converged", True)), "notes": notes,
            "coefficients": coef, "lr_tests": pd.DataFrame(lr_rows, columns=["term", "df", "lr_chi2", "p"])}


# ------------------------------------------------------------------------------------------ distances

def jaccard(P) -> np.ndarray:
    """Binary Jaccard distance between rows of a presence matrix (R: vegdist(binary=TRUE, 'jaccard')).

    Pairs of empty rows are undefined and returned as NaN, never 0 (CS-04); callers must drop or report
    empty genomes before distance-based tests.
    """
    X = (np.asarray(P, dtype=float) > 0).astype(float)
    inter = X @ X.T
    s = X.sum(axis=1)
    union = s[:, None] + s[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        D = 1.0 - inter / union
    D[union == 0] = np.nan
    np.fill_diagonal(D, 0.0)
    return D


def _check_dist(D) -> np.ndarray:
    D = np.asarray(D, dtype=float)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError("distance matrix must be square")
    if not np.all(np.isfinite(D)):
        raise ValueError("distance matrix has NaN/inf (e.g. empty genomes); remove them first")
    if not np.allclose(D, D.T, atol=1e-10):
        raise ValueError("distance matrix is not symmetric")
    return D


def _gower(D) -> np.ndarray:
    n = D.shape[0]
    A = -0.5 * D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    return J @ A @ J


def pcoa(D, k: int | None = None):
    """Classical PCoA. Returns (coords for positive axes, eigenvalues (all), proportion per positive axis)."""
    D = _check_dist(D)
    G = _gower(D)
    w, V = np.linalg.eigh(G)
    o = np.argsort(w)[::-1]
    w, V = w[o], V[:, o]
    pos = w > max(abs(w[0]), 1e-12) * 1e-7
    coords = V[:, pos] * np.sqrt(w[pos])
    prop = w[pos] / w[pos].sum() if pos.any() else np.array([])
    if k is not None:
        coords, prop = coords[:, :k], prop[:k]
    return coords, w, prop


def _proj(X):
    U, s, _ = np.linalg.svd(X, full_matrices=False)
    r = int((s > s[0] * 1e-10).sum()) if len(s) else 0
    U = U[:, :r]
    return U @ U.T, r


def _blocks(design: pd.DataFrame, terms):
    blocks, cats = {}, []
    for t in terms:
        v = design[t]
        num = pd.to_numeric(v, errors="coerce")
        if num.notna().all() and v.astype(str).str.len().gt(0).all() and not v.dtype == object:
            blocks[t] = (num.values.astype(float) - num.values.mean())[:, None]
        else:
            lv = sorted(v.astype(str).unique())
            cats.append(t)
            blocks[t] = np.column_stack([(v.astype(str).values == L).astype(float) for L in lv[1:]]) \
                if len(lv) > 1 else np.zeros((len(v), 0))
    return blocks, cats


def _perm_within(rng, strata_codes):
    idx = np.arange(len(strata_codes))
    out = idx.copy()
    for s in np.unique(strata_codes):
        m = idx[strata_codes == s]
        out[m] = rng.permutation(m)
    return out


def permanova(D, design: pd.DataFrame, terms, strata="other", permutations: int = 999, seed: int = 0):
    """PERMANOVA with marginal (drop-one) sums of squares (R: vegan::adonis2(by='margin')).

    strata='other' (default): each term is tested with permutations restricted within the levels of the
    other categorical terms (R: permutations=how(blocks=<other factor>)), so a term is tested conditional on
    the others in a confounded design. strata=None: unrestricted. strata='<column>': that column for all.
    A term with no within-stratum variation cannot be tested and gets p = NaN.
    Returns a table: term, Df, SumOfSqs, R2, F, p, permutations, strata, n_strata_informative.
    """
    D = _check_dist(D)
    n = D.shape[0]
    design = design.reset_index(drop=True)
    if len(design) != n:
        raise ValueError("design rows must match the distance matrix")
    terms = list(terms)
    G = _gower(D)
    sst = float(np.trace(G))
    blocks, cats = _blocks(design, terms)
    one = np.ones((n, 1))
    Xf = np.hstack([one] + [blocks[t] for t in terms])
    Hf, rf = _proj(Xf)
    R = np.eye(n) - Hf
    df_res = n - rf
    ss_res = float(np.sum(R * G))
    rng = np.random.default_rng(seed)
    rows = []
    for t in terms:
        Xr = np.hstack([one] + [blocks[u] for u in terms if u != t])
        Hr, rr = _proj(Xr)
        dlt = Hf - Hr
        dft = rf - rr
        sst_t = float(np.sum(dlt * G))
        Fobs = (sst_t / dft) / (ss_res / df_res) if dft > 0 and df_res > 0 and ss_res > 0 else math.nan
        if strata == "other":
            others = [u for u in cats if u != t]
            strat_desc = "+".join(others) if others else "none"
            codes = (design[others].astype(str).agg("|".join, axis=1).values if others
                     else np.zeros(n, dtype=int))
        elif strata is None:
            strat_desc, codes = "none", np.zeros(n, dtype=int)
        else:
            strat_desc, codes = str(strata), design[strata].astype(str).values
        tv = design[t].astype(str).values
        informative = sum(len(set(tv[codes == s])) > 1 for s in np.unique(codes))
        p = math.nan
        if np.isfinite(Fobs) and informative > 0 and permutations > 0:
            ge = 0
            for _ in range(permutations):
                pi = _perm_within(rng, codes)
                Gp = G[np.ix_(pi, pi)]
                num = float(np.sum(dlt * Gp)) / dft
                den = float(np.sum(R * Gp)) / df_res
                if den > 0 and num / den >= Fobs - 1e-12:
                    ge += 1
            p = (ge + 1) / (permutations + 1)
        rows.append({"term": t, "Df": dft, "SumOfSqs": sst_t, "R2": sst_t / sst if sst > 0 else math.nan,
                     "F": Fobs, "p": p, "permutations": permutations, "strata": strat_desc,
                     "n_strata_informative": int(informative)})
    rows.append({"term": "Residual", "Df": df_res, "SumOfSqs": ss_res, "R2": ss_res / sst if sst > 0 else math.nan,
                 "F": math.nan, "p": math.nan, "permutations": permutations, "strata": "", "n_strata_informative": 0})
    rows.append({"term": "Total", "Df": n - 1, "SumOfSqs": sst, "R2": 1.0, "F": math.nan, "p": math.nan,
                 "permutations": permutations, "strata": "", "n_strata_informative": 0})
    return pd.DataFrame(rows)


def _anova_f(y, g):
    lv, codes = np.unique(g, return_inverse=True)
    k, n = len(lv), len(y)
    means = np.array([y[codes == i].mean() for i in range(k)])
    ssb = float(sum((codes == i).sum() * (means[i] - y.mean()) ** 2 for i in range(k)))
    ssw = float(sum(((y[codes == i] - means[i]) ** 2).sum() for i in range(k)))
    if k < 2 or n - k <= 0 or ssw <= 0:
        return math.nan
    return (ssb / (k - 1)) / (ssw / (n - k))


def permdisp(D, groups, permutations: int = 999, seed: int = 0) -> dict:
    """Homogeneity of multivariate dispersion (R: vegan::betadisper(type='centroid') + permutest).

    Distances to group centroids in the full PCoA space (negative eigenvalues handled as in vegan), ANOVA F,
    permutation p by permuting residuals of the group-means model.
    """
    D = _check_dist(D)
    g = np.asarray(groups).astype(str)
    G = _gower(D)
    w, V = np.linalg.eigh(G)
    o = np.argsort(w)[::-1]
    w, V = w[o], V[:, o]
    keep = np.abs(w / w[0]) > 1e-7
    w, V = w[keep], V[:, keep]
    X = V * np.sqrt(np.abs(w))
    pos = w > 0
    lv, codes = np.unique(g, return_inverse=True)
    cent = np.vstack([X[codes == i].mean(axis=0) for i in range(len(lv))])
    diff = X - cent[codes]
    dpos = (diff[:, pos] ** 2).sum(axis=1)
    dneg = (diff[:, ~pos] ** 2).sum(axis=1) if (~pos).any() else 0.0
    z = np.sqrt(np.abs(dpos - dneg))
    Fobs = _anova_f(z, g)
    means = np.array([z[codes == i].mean() for i in range(len(lv))])
    resid = z - means[codes]
    rng = np.random.default_rng(seed)
    ge = 0
    if np.isfinite(Fobs):
        for _ in range(permutations):
            Fp = _anova_f(resid[rng.permutation(len(z))], g)
            if np.isfinite(Fp) and Fp >= Fobs - 1e-12:
                ge += 1
    p = (ge + 1) / (permutations + 1) if np.isfinite(Fobs) else math.nan
    return {"F": Fobs, "p": p, "permutations": permutations, "groups": list(lv),
            "mean_distance_to_centroid": dict(zip(lv, means)), "distances": z}


def _lower(D):
    i, j = np.tril_indices(D.shape[0], -1)
    return D[i, j]


def _corr(x, y, method):
    if method == "spearman":
        x, y = _ss.rankdata(x), _ss.rankdata(y)
    return float(np.corrcoef(x, y)[0, 1])


def mantel(D1, D2, permutations: int = 999, method: str = "pearson", alternative: str = "greater",
           partial=None, seed: int = 0) -> dict:
    """Mantel test (R: vegan::mantel / mantel.partial), permuting rows and columns of D1.

    alternative='greater' (default) tests a positive association: p = (#{r_perm >= r} + 1)/(perm + 1).
    """
    D1, D2 = _check_dist(D1), _check_dist(D2)
    D3 = _check_dist(partial) if partial is not None else None
    y = _lower(D2)
    z = _lower(D3) if D3 is not None else None

    def stat(x):
        if z is None:
            return _corr(x, y, method)
        rxy, rxz, ryz = _corr(x, y, method), _corr(x, z, method), _corr(y, z, method)
        return (rxy - rxz * ryz) / math.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))

    r = stat(_lower(D1))
    rng = np.random.default_rng(seed)
    perm = np.empty(permutations)
    for b in range(permutations):
        pi = rng.permutation(D1.shape[0])
        perm[b] = stat(_lower(D1[np.ix_(pi, pi)]))
    if alternative == "greater":
        p = (np.sum(perm >= r - 1e-12) + 1) / (permutations + 1)
    elif alternative == "less":
        p = (np.sum(perm <= r + 1e-12) + 1) / (permutations + 1)
    else:
        p = (np.sum(np.abs(perm) >= abs(r) - 1e-12) + 1) / (permutations + 1)
    return {"r": r, "p": float(p), "permutations": permutations, "method": method,
            "alternative": alternative, "partial": D3 is not None}


# ------------------------------------------------------------------------------------------ resampling

def genome_permutation_test(units: pd.DataFrame, genome_col: str, label_col: str, statistic,
                            strata_col: str | None = None, permutations: int = 9999, seed: int = 0,
                            alternative: str = "two-sided") -> dict:
    """Permutation test with labels permuted among genomes (all units of a genome move together).

    ``units`` has one row per unit (island, system, gene) with its genome and the genome's label (and
    optionally a genome-level stratum, e.g. location when testing species). ``statistic(units)`` returns a
    float computed with the current labels. For alternative='two-sided' the statistic must be centred at 0
    under the null (e.g. a difference or log odds ratio).
    """
    g = units[[genome_col, label_col] + ([strata_col] if strata_col else [])].drop_duplicates(genome_col)
    if g[genome_col].duplicated().any():
        raise ValueError("labels must be constant within a genome")
    chk = units.groupby(genome_col)[label_col].nunique()
    if (chk > 1).any():
        raise ValueError(f"{label_col!r} varies within genome(s): {list(chk[chk > 1].index)[:5]}")
    genomes = g[genome_col].values
    labels = g[label_col].values
    codes = g[strata_col].astype(str).values if strata_col else np.zeros(len(g), dtype=int)
    obs = float(statistic(units))
    rng = np.random.default_rng(seed)
    perm = np.empty(permutations)
    u = units.copy()
    gpos = {gg: i for i, gg in enumerate(genomes)}
    idx = u[genome_col].map(gpos).values
    for b in range(permutations):
        lab = labels[_perm_within(rng, codes)]
        u[label_col] = lab[idx]
        perm[b] = statistic(u)
    perm = perm[np.isfinite(perm)]
    if alternative == "greater":
        p = (np.sum(perm >= obs - 1e-12) + 1) / (len(perm) + 1)
    elif alternative == "less":
        p = (np.sum(perm <= obs + 1e-12) + 1) / (len(perm) + 1)
    else:
        p = (np.sum(np.abs(perm) >= abs(obs) - 1e-12) + 1) / (len(perm) + 1)
    return {"statistic": obs, "p": float(p), "permutations": int(len(perm)), "n_genomes": int(len(g)),
            "strata": strata_col or "none"}


def cluster_bootstrap_ci(units: pd.DataFrame, cluster_col: str, statistic, B: int = 2000, seed: int = 0,
                         level: float = 0.95) -> dict:
    """Percentile CI from resampling whole clusters (genomes or island families) with replacement."""
    groups = {k: v for k, v in units.groupby(cluster_col, sort=False)}
    keys = list(groups)
    rng = np.random.default_rng(seed)
    est = float(statistic(units))
    vals = []
    for _ in range(B):
        pick = rng.integers(0, len(keys), len(keys))
        s = statistic(pd.concat([groups[keys[i]] for i in pick], ignore_index=True))
        if np.isfinite(s):
            vals.append(s)
    a = (1 - level) / 2
    lo, hi = (np.quantile(vals, [a, 1 - a]) if vals else (math.nan, math.nan))
    return {"estimate": est, "ci_low": float(lo), "ci_high": float(hi), "B": len(vals),
            "n_clusters": len(keys)}
