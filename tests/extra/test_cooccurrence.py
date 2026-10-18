"""Tests for bin/island_mge_cooccurrence.py (findings EA-12 to EA-17).

Tests named *_baseline_* run the verbatim baseline copy (tests/extra/baseline_scripts) on equivalent inputs and assert
that the audit's symptom is present there, i.e. that the corresponding check fails on the baseline code.
"""
import os

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm

from extra_testlib import (JUNE_COUNTS, JUNE_DESIGN, gtdb_meta_local, june_genome_table, read_tsv, run_script,
                           sim_class_counts, svg_text, write_tsv)
from mi_common import stats

import island_mge_cooccurrence as co

SCRIPT = "island_mge_cooccurrence.py"


def _june_run(tmp_path, *extra, nperm=999):
    tmp_path.mkdir(parents=True, exist_ok=True)
    gt = june_genome_table(tmp_path / "gt.tsv")
    out = tmp_path / "out"
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--genome-table", gt, "--design", JUNE_DESIGN, "--domain", "A",
                            "--outdir", out, "--nperm", nperm, "--allow-missing-metadata", *extra])   # G0315_i2: no row
    return p, out


# ------------------------------------------------------------------------------------------------ EA-12
def _null_never_permuted(oe, obs="observed", exp="expected"):
    """EA-12 symptom: every pair has observed == expected (the null equals the observation)."""
    return bool(len(oe)) and bool((oe[obs] == oe[exp]).all())


def test_ea12_june_ids_join_on_genome_table_and_null_varies(tmp_path):
    """EA-12: local genome ids (G0023_i2, ...) are joined through the genome table, no genome inherits another
    genome's metadata, the strata cover every tested genome, and the null distribution is actually permuted."""
    p, out = _june_run(tmp_path)
    assert p.returncode == 0, p.stderr
    gi = read_tsv(out / "genome_inputs.tsv")
    assert len(gi) == 73 and gi["accession"].is_unique                     # 73 analysed genomes, one row each
    assert gi.set_index("accession").loc["G0315_i2", "used"] == "no"       # no design row (--allow-missing-metadata)
    used = gi[gi["used"] == "yes"]
    assert len(used) == 14 and used["stratum"].notna().all()               # 14 genomes with >= 2 islands
    oe = read_tsv(out / "cooccurrence_observed_expected.tsv")
    assert not _null_never_permuted(oe)
    assert (oe["null_q975"] > oe["null_q025"]).all()
    assert oe["p_two_sided"].notna().all()


def test_ea12_meta_is_ignored_with_deprecation_warning(tmp_path):
    """EA-12: --meta (GTDB genome sizes) no longer feeds the null; passing it only prints a deprecation warning and
    the results are identical."""
    p1, out1 = _june_run(tmp_path / "a")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    gt = june_genome_table(tmp_path / "gt2.tsv")
    out2 = tmp_path / "b"
    p2 = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--genome-table", gt, "--design", JUNE_DESIGN, "--meta", meta,
                             "--outdir", out2, "--nperm", 999, "--allow-missing-metadata"])
    assert p1.returncode == 0 and p2.returncode == 0
    assert "--meta is deprecated" in p2.stderr
    pd.testing.assert_frame_equal(read_tsv(out1 / "cooccurrence_observed_expected.tsv"),
                                  read_tsv(out2 / "cooccurrence_observed_expected.tsv"))


def test_ea12_missing_design_rows_stop_the_run_unless_allowed(tmp_path):
    """EA-12: an analysed genome without design metadata stops the run (exit 1, genome listed); with
    --allow-missing-metadata it is reported and excluded, never silently assigned a stratum."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    d = pd.read_csv(JUNE_DESIGN, sep="\t", dtype=str)
    d.columns = [c.strip() for c in d.columns]
    d = d[d["accession"].str.strip() != "G0038_i2"]
    des = write_tsv(d, tmp_path / "design.tsv")
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--genome-table", gt, "--design", des, "--outdir",
                            tmp_path / "o1", "--nperm", 199])
    assert p.returncode == 1 and "G0038_i2" in p.stderr
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--genome-table", gt, "--design", des, "--outdir",
                            tmp_path / "o2", "--nperm", 199, "--allow-missing-metadata"])
    assert p.returncode == 0, p.stderr
    gi = read_tsv(tmp_path / "o2" / "genome_inputs.tsv").set_index("accession")
    assert gi.loc["G0038_i2", "used"] == "no" and "no stratum" in gi.loc["G0038_i2", "why_not_used"]
    rep = read_tsv(tmp_path / "o2" / "metadata_join_report.tsv").set_index("accession")
    assert rep.loc["G0038_i2", "in_metadata"] == "no"


def test_ea12_baseline_null_never_permuted(tmp_path):
    """EA-12 (baseline): with GTDB-format metadata keyed by the run's ids, every genome inherits one genome size,
    the size strata are NaN and the null is never permuted (observed == expected for all pairs, exit 0)."""
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--meta", meta, "--outdir", tmp_path / "b", "--nperm", 200],
                   baseline=True)
    assert p.returncode == 0
    assert "57 genomes with size" in p.stderr
    oe = read_tsv(tmp_path / "b" / "cooccurrence_observed_expected.tsv")
    assert _null_never_permuted(oe)


# ------------------------------------------------------------------------------------------------ EA-13
def _spurious_exclusion(oe, q="q_BH", obs="observed", exp="expected", alpha=0.05):
    """Number of pairs reported as significant exclusion."""
    return int(((oe[q] < alpha) & (oe[obs] < oe[exp])).sum())


@pytest.fixture(scope="module")
def null_data(tmp_path_factory):
    """600 genomes, 70% with a single island, class labels drawn independently for every island."""
    d = tmp_path_factory.mktemp("null")
    ct, gt, de = sim_class_counts(n_genomes=600, seed=1)
    meta = pd.DataFrame({"accession": ["GB_" + a for a in gt["accession"]], "genome_size": gt["genome_length_bp"]})
    return {"counts": write_tsv(ct, d / "c.tsv"), "gt": write_tsv(gt, d / "gt.tsv"),
            "design": write_tsv(de, d / "de.tsv"), "meta": write_tsv(meta, d / "meta.tsv"), "dir": d}


def test_ea13_no_spurious_exclusion_under_independent_labels(null_data, tmp_path):
    """EA-13: when class labels are independent of each other, the island-count-preserving null reports no
    exclusion and its expected values match the observed co-occurrence."""
    p = run_script(SCRIPT, ["--counts", null_data["counts"], "--genome-table", null_data["gt"], "--outdir",
                            tmp_path / "f", "--nperm", 999])
    assert p.returncode == 0, p.stderr
    oe = read_tsv(tmp_path / "f" / "cooccurrence_observed_expected.tsv")
    assert _spurious_exclusion(oe) == 0
    assert (abs(oe["observed"] - oe["expected"]) <= (oe["null_q975"] - oe["null_q025"])).all()


def test_ea13_baseline_size_null_manufactures_exclusion(null_data, tmp_path):
    """EA-13 (baseline): on the same independent labels the size-decile null inflates the expected co-occurrence
    (single-island genomes cannot hold pairs) and reports significant exclusion."""
    p = run_script(SCRIPT, ["--counts", null_data["counts"], "--meta", null_data["meta"], "--outdir", tmp_path / "b",
                            "--nperm", 999], baseline=True)
    assert p.returncode == 0
    oe = read_tsv(tmp_path / "b" / "cooccurrence_observed_expected.tsv")
    assert _spurious_exclusion(oe, q="q_perm") >= 3


def test_ea13_reproduces_audit_count_null_on_june(tmp_path):
    """EA-13: with --min-islands 1 and no strata, the null is the audit's 'class labels shuffled across the 76
    islands' null; its expected values reproduce the audit (plasmid-virus 2.84, plasmid-phage_plasmid 2.09,
    plasmid-other 3.73, virus-phage_plasmid 1.52, virus-other 2.74, phage_plasmid-other 2.00)."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--genome-table", gt, "--outdir", tmp_path / "o", "--nperm",
                            4999, "--min-islands", 1, "--seed", 3])
    assert p.returncode == 0, p.stderr
    oe = read_tsv(tmp_path / "o" / "cooccurrence_observed_expected.tsv")
    e = {frozenset((r.class_a, r.class_b)): r.expected for r in oe.itertuples()}
    o = {frozenset((r.class_a, r.class_b)): r.observed for r in oe.itertuples()}
    audit = {("plasmid", "virus"): (2.84, 4), ("plasmid", "phage_plasmid"): (2.09, 4), ("plasmid", "other"): (3.73, 6),
             ("virus", "phage_plasmid"): (1.52, 2), ("virus", "other"): (2.74, 6), ("phage_plasmid", "other"): (2.00, 4)}
    for pair, (exp, obs) in audit.items():
        assert o[frozenset(pair)] == obs
        assert abs(e[frozenset(pair)] - exp) < 0.08, (pair, e[frozenset(pair)], exp)


def test_ea13_default_june_run_reports_no_exclusion(tmp_path):
    """EA-13: on the June data (tested genomes with >= 2 islands, species x location strata) no pair is called
    'exclude'; the baseline's negative z-scores for 4/6 pairs came from the size-decile null."""
    p, out = _june_run(tmp_path)
    assert p.returncode == 0, p.stderr
    oe = read_tsv(out / "cooccurrence_observed_expected.tsv")
    assert len(oe) == 6
    assert not (oe["direction"] == "exclude").any()
    assert (oe["observed"] >= oe["expected"]).all()


def test_ea13_shuffle_keeps_island_counts_and_stratum_composition():
    """EA-13, EA-16: one null draw permutes labels only among islands of the same stratum; island positions (hence
    per-genome island counts) and each stratum's label multiset are unchanged."""
    rng = np.random.default_rng(0)
    labels = rng.integers(0, 4, 200)
    strata = np.repeat([0, 1, 2], [80, 70, 50])
    groups = co.stratum_groups(strata)
    for _ in range(20):
        lab = co.shuffle_within(labels, groups, rng)
        assert len(lab) == len(labels)
        for s in (0, 1, 2):
            assert sorted(lab[strata == s]) == sorted(labels[strata == s])
    assert not np.array_equal(co.shuffle_within(labels, groups, rng), labels)


# ------------------------------------------------------------------------------------------------ EA-14
def _bh_violations(oe, p="p_two_sided", q="q_BH"):
    """EA-14 symptom: q differs from the Benjamini-Hochberg step-up values of p."""
    ok = oe[p].notna()
    return int((~np.isclose(oe.loc[ok, q].values, stats.bh(oe.loc[ok, p].values), atol=1e-12)).sum())


def test_ea14_q_values_are_bh_step_up(null_data, tmp_path):
    """EA-14: q_BH equals mi_common.stats.bh (R p.adjust 'BH') of the two-sided P; tied P values share one q and q is
    monotone in P."""
    ct, gt, de = sim_class_counts(n_genomes=500, seed=4, strata={"A": [0.6, 0.1, 0.1, 0.2],
                                                                  "B": [0.1, 0.6, 0.1, 0.2]})
    c = write_tsv(ct, tmp_path / "c.tsv")
    g = write_tsv(gt, tmp_path / "g.tsv")
    p = run_script(SCRIPT, ["--counts", c, "--genome-table", g, "--outdir", tmp_path / "o", "--nperm", 199])
    assert p.returncode == 0, p.stderr
    oe = read_tsv(tmp_path / "o" / "cooccurrence_observed_expected.tsv")
    assert _bh_violations(oe) == 0
    ties = oe.groupby("p_two_sided")["q_BH"].nunique()
    assert (ties == 1).all()
    s = oe.sort_values("p_two_sided")
    assert (np.diff(s["q_BH"].values) >= -1e-12).all()


def test_ea14_baseline_q_not_bh(null_data, tmp_path):
    """EA-14 (baseline): 'BH-FDR' q = p*m/rank without the step-up minimum; tied p get different q."""
    p = run_script(SCRIPT, ["--counts", null_data["counts"], "--meta", null_data["meta"], "--outdir", tmp_path / "b",
                            "--nperm", 999], baseline=True)
    assert p.returncode == 0
    oe = read_tsv(tmp_path / "b" / "cooccurrence_observed_expected.tsv")
    assert _bh_violations(oe, p="p_perm", q="q_perm") > 0
    assert (oe.groupby("p_perm")["q_perm"].nunique() > 1).any()


# ------------------------------------------------------------------------------------------------ EA-15
def test_ea15_titles_are_built_from_the_data(tmp_path):
    """EA-15: the heatmap title lists the classes actually omitted with their n and states the threshold; no
    title asserts a trend with genome size."""
    p, out = _june_run(tmp_path, "--min-class-genomes", 7)
    assert p.returncode == 0, p.stderr
    t1 = svg_text(out / "fig_co_01_obs_exp_heatmap.svg")
    assert "omitted: phage_plasmid (n=6)" in t1 and "threshold: >= 7 tested genomes" in t1
    assert "n=8" not in t1
    prev = read_tsv(out / "class_prevalence.tsv").set_index("class")
    assert prev.loc["phage_plasmid", "tested"] == "no" and prev.loc["phage_plasmid", "genomes_present_tested"] == 6
    for f in ("fig_co_02_obs_vs_null.svg", "fig_co_03_prevalence.svg"):
        assert "rises with genome size" not in svg_text(out / f)
    p2, out2 = _june_run(tmp_path / "default")
    assert "omitted classes: none" in svg_text(out2 / "fig_co_01_obs_exp_heatmap.svg")


def test_ea15_baseline_titles_hardcoded(tmp_path):
    """EA-15 (baseline): with the join forced to work (pseudo-GCA ids), the heatmap title still says
    'phage_plasmid omitted, n=8' (phage_plasmid is in 12 genomes and no class reaches 30) and fig_co_03 claims that
    prevalence rises with genome size."""
    ct = read_tsv(JUNE_COUNTS)
    d = pd.read_csv(JUNE_DESIGN, sep="\t", dtype=str)
    d.columns = [c.strip() for c in d.columns]
    d = d.apply(lambda s: s.str.strip())
    pseudo = {a: f"GCA_{i:09d}.1" for i, a in enumerate(d["accession"])}
    ct["accession"] = ct["accession"].map(pseudo)
    meta = pd.DataFrame({"accession": ["GB_" + pseudo[a] for a in d["accession"]], "genome_size": d["genome_size"]})
    p = run_script(SCRIPT, ["--counts", write_tsv(ct, tmp_path / "c.tsv"), "--meta",
                            write_tsv(meta, tmp_path / "m.tsv"), "--outdir", tmp_path / "b", "--nperm", 200],
                   baseline=True)
    assert p.returncode == 0
    prev = read_tsv(tmp_path / "b" / "class_prevalence.tsv").set_index("class")
    assert prev.loc["phage_plasmid", "n_present"] == 12 and prev["n_present"].max() < 30
    assert "phage_plasmid omitted, n=8" in svg_text(tmp_path / "b" / "fig_co_01_obs_exp_heatmap.svg")
    assert "rises with genome size" in svg_text(tmp_path / "b" / "fig_co_03_prevalence_by_size.svg")


# ------------------------------------------------------------------------------------------------ EA-16
def test_ea16_population_structure_is_not_called_exclusion(tmp_path):
    """EA-16: two populations with different class mixes and no within-population association: unstratified, the
    plasmid-virus pair looks excluded; permuting within species x location strata removes the artefact, and the
    genomes per stratum are reported."""
    ct, gt, de = sim_class_counts(n_genomes=800, seed=2, strata={"A": [0.6, 0.1, 0.1, 0.2],
                                                                  "B": [0.1, 0.6, 0.1, 0.2]})
    c, g, d = (write_tsv(x, tmp_path / f"{n}.tsv") for x, n in ((ct, "c"), (gt, "g"), (de, "d")))
    p = run_script(SCRIPT, ["--counts", c, "--genome-table", g, "--outdir", tmp_path / "u", "--nperm", 999])
    assert p.returncode == 0 and "NOT controlled" in p.stderr
    u = read_tsv(tmp_path / "u" / "cooccurrence_observed_expected.tsv").set_index(["class_a", "class_b"])
    assert u.loc[("plasmid", "virus"), "direction"] == "exclude"
    p = run_script(SCRIPT, ["--counts", c, "--genome-table", g, "--design", d, "--outdir", tmp_path / "s", "--nperm",
                            999])
    assert p.returncode == 0, p.stderr
    s = read_tsv(tmp_path / "s" / "cooccurrence_observed_expected.tsv")
    assert not (s["direction"] == "exclude").any()
    assert set(s["strata"]) == {"species x location"}
    st = read_tsv(tmp_path / "s" / "strata.tsv")
    assert len(st) == 2 and st["genomes_analysed"].sum() == 800 and (st["genomes_tested"] > 0).all()


def test_ea16_june_strata_reported(tmp_path):
    """EA-16: the June run is stratified by species x location; strata.tsv lists the six cells with their genome
    counts (e.g. intestini/Gabon 20 analysed genomes, zero-island genomes included) and which strata can exchange
    labels."""
    p, out = _june_run(tmp_path)
    assert p.returncode == 0
    st = read_tsv(out / "strata.tsv").set_index("stratum")
    assert len(st) == 6 and st["genomes_analysed"].sum() == 72        # 73 analysed, G0315_i2 has no design row
    assert st.loc["species=intestini|location=gabon", "genomes_analysed"] == 20
    assert (st["informative"] == "yes").sum() == 3


# ------------------------------------------------------------------------------------------------ EA-17
def test_ea17_absent_and_rare_classes_never_enter_pairs(tmp_path):
    """EA-17: a class absent from the data (ICE, all zero) or below --min-class-genomes is listed as omitted with
    its count and never appears in a pair; the old logistic table (OR = 1 rows for absent classes) is gone and a
    stale copy from an earlier run is removed."""
    ct, gt, de = sim_class_counts(n_genomes=400, seed=5)
    ct["ICE"] = 0
    out = tmp_path / "o"
    out.mkdir()
    (out / "pairwise_logistic_OR.tsv").write_text("stale\n")
    p = run_script(SCRIPT, ["--counts", write_tsv(ct, tmp_path / "c.tsv"), "--genome-table",
                            write_tsv(gt, tmp_path / "g.tsv"), "--outdir", out, "--nperm", 199])
    assert p.returncode == 0, p.stderr
    oe = read_tsv(out / "cooccurrence_observed_expected.tsv")
    assert "ICE" not in set(oe["class_a"]) | set(oe["class_b"])
    prev = read_tsv(out / "class_prevalence.tsv").set_index("class")
    assert prev.loc["ICE", "tested"] == "no" and prev.loc["ICE", "genomes_present_tested"] == 0
    assert not (out / "pairwise_logistic_OR.tsv").exists()
    t2 = svg_text(out / "fig_co_02_obs_vs_null.svg")
    assert "null 95% interval" in t2


def test_ea17_effect_intervals_and_bh_are_saved(tmp_path):
    """EA-17: every tested pair carries an interval (central 95% of the null), one- and two-sided P and BH q."""
    p, out = _june_run(tmp_path)
    oe = read_tsv(out / "cooccurrence_observed_expected.tsv")
    for c in ("null_q025", "null_q975", "p_greater", "p_less", "p_two_sided", "q_BH", "log2_obs_exp_pc"):
        assert c in oe.columns and oe[c].notna().all(), c


def test_ea13_ea17_logistic_with_island_count_covariate_is_biased():
    """EA-13, EA-17 (rationale): the finding's alternative 'logistic model with island count as a covariate' is
    still biased towards exclusion when labels are assigned at random, because a class occupying one of a genome's
    few island slots lowers the chance of another class; the permutation null is used instead."""
    rng = np.random.default_rng(0)
    n = 4000
    k = rng.choice([2, 3, 4], size=n, p=[0.6, 0.3, 0.1])
    A = np.zeros(n)
    B = np.zeros(n)
    for i in range(n):
        lab = rng.choice(3, size=k[i], p=[1 / 3, 1 / 3, 1 / 3])
        A[i], B[i] = float((lab == 0).any()), float((lab == 1).any())
    X = sm.add_constant(np.column_stack([B, np.log(k)]))
    fit = sm.GLM(A, X, family=sm.families.Binomial()).fit()
    odds_ratio, p = np.exp(fit.params[1]), fit.pvalues[1]
    assert odds_ratio < 0.6 and p < 1e-10


# ------------------------------------------------------------------------------------------------ gates
def test_ea12_ea16_not_applicable_exit_code(tmp_path):
    """EA-12, EA-16: too few multi-island genomes is NOT_APPLICABLE (exit 3, reason on stderr), and
    analysis_status.tsv records why."""
    ct, gt, de = sim_class_counts(n_genomes=40, seed=6, p_counts=(0.2, 0.8, 0.0, 0.0, 0.0))
    p = run_script(SCRIPT, ["--counts", write_tsv(ct, tmp_path / "c.tsv"), "--genome-table",
                            write_tsv(gt, tmp_path / "g.tsv"), "--outdir", tmp_path / "o", "--nperm", 199])
    assert p.returncode == 3
    assert "NOT_APPLICABLE:" in p.stderr and "carry >= 2 classified islands" in p.stderr
    st = read_tsv(tmp_path / "o" / "analysis_status.tsv").set_index("key")["value"]
    assert st["status"] == "not_applicable"


def test_ea13_selftest_passes():
    """EA-13, EA-16: the built-in self-test detects an injected positive pairing and reports no exclusion for
    population structure alone."""
    p = run_script(SCRIPT, ["--selftest"])
    assert p.returncode == 0 and "SELFTEST PASS" in p.stdout, p.stderr[-2000:]
    assert "island counts fixed; strata: species x location" in p.stdout and "size-controlled" not in p.stdout
