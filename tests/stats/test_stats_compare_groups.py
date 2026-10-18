"""Tests for bin/compare_groups.py (findings L02, L03, L08, CS-03..CS-10).

Each behavioural test runs on the June 2026 tables. The 'fixed' run uses contract-format inputs derived from them
(stats_june_inputs: zero-island genomes as status no_islands, families corrected as in the audit); the 'baseline'
run gives the commit-7e09a8f script its native June inputs and is a strict xfail: it must show the defect.
"""
import math
import os
import re

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()


def tsv(path):
    return pd.read_csv(path, sep="\t")


@pytest.fixture(scope="module")
def fixed_run(tmp_path_factory):
    d = tmp_path_factory.mktemp("cg_fixed")
    res = J.results_dir(str(d / "results"))
    fam, mat = J.corrected_families(str(d / "fam"))
    p = J.run(os.path.join(J.BIN, "compare_groups.py"),
              ["--results", res, "--metadata", J.METADATA, "--outdir", d / "out", "--family-matrix", mat,
               "--families", fam, "--allow-missing-metadata", "--perm", 999])
    assert p.returncode == 0, p.stderr[-3000:]
    return {"out": str(d / "out"), "stderr": p.stderr, "results": res, "fam": fam, "mat": mat}


@pytest.fixture(scope="module")
def baseline_run(tmp_path_factory):
    d = tmp_path_factory.mktemp("cg_base")
    script = J.baseline_script("compare_groups.py", str(d))
    if script is None:
        pytest.skip("baseline not reachable")
    _fam, mat = J.corrected_families(str(d / "fam"))          # the matrix format is unchanged (family x genome)
    p = J.run(script, ["--results", J.RESULTS, "--metadata", J.METADATA, "--outdir", d / "out",
                       "--family-matrix", mat, "--perm", 99])
    assert p.returncode == 0, p.stderr[-3000:]
    return {"out": str(d / "out"), "stderr": p.stderr}


def outputs(impl, fixed_run, baseline_run):
    return fixed_run if impl == "fixed" else baseline_run


# ------------------------------------------------------------------------------------------------ load
@pytest.mark.parametrize("impl", IMPL)
def test_load_tests_include_zero_island_genomes(impl, request):
    """L02: every analysed genome with metadata enters the load test, zero-island genomes as n_islands = 0
    (72 genomes, 15 of them without islands; the baseline used 60)."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    lt = tsv(os.path.join(run["out"], "stats", "load_tests.tsv"))
    sp = lt[lt["factor"] == "species"].iloc[0]
    if "n_genomes" in lt.columns:
        n = int(sp["n_genomes"])
        nz = int(sp["n_zero_island_genomes"])
    else:  # baseline layout: 'n' holds per-group counts such as '38;22'
        n = sum(int(x) for x in str(lt[(lt["factor"] == "species")]["n"].dropna().iloc[0]).split(";"))
        nz = -1
    assert n == 72 and nz == 15
    if impl == "fixed":
        de = tsv(os.path.join(run["out"], "stats", "load_descriptive.tsv")).set_index(["factor", "level"])
        assert de.loc[("species", "smithii"), "n_genomes"] == 48 and de.loc[("species", "intestini"), "n_genomes"] == 24
        assert de.loc[("species", "smithii"), "mean_islands_per_genome"] == pytest.approx(47 / 48)
        assert de.loc[("species", "intestini"), "mean_islands_per_genome"] == pytest.approx(29 / 24)


@pytest.mark.parametrize("impl", IMPL)
def test_load_primary_test_is_count_glm_with_offset(impl, request):
    """L03, CS-05: the primary load test is a count GLM with log(genome length) offset and estimated
    dispersion, reported as rate ratios with 95% CIs and LR tests; no rank test on islands per Mb.
    June data: smithii vs intestini RR 0.96 [0.57, 1.61], p = 0.874 (audit refit), Poisson chosen
    (under-dispersed counts)."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    lt = tsv(os.path.join(run["out"], "stats", "load_tests.tsv"))
    assert not lt.get("metric", pd.Series(dtype=str)).astype(str).eq("islands_per_Mb").any()
    assert "lr_chi2" in lt.columns and "rate_ratios_95CI" in lt.columns
    sp = lt[lt["factor"] == "species"].iloc[0]
    m = re.search(r"smithii vs intestini: ([\d.]+) \[([\d.]+), ([\d.]+)\]", sp["rate_ratios_95CI"])
    assert m and float(m.group(1)) == pytest.approx(0.96, abs=0.005)
    assert float(m.group(2)) == pytest.approx(0.57, abs=0.005) and float(m.group(3)) == pytest.approx(1.61, abs=0.005)
    assert sp["p"] == pytest.approx(0.874, abs=0.001)
    assert sp["family"] == "poisson" and sp["pearson_dispersion_poisson"] < 1 and sp["offset"] == "log(genome_length_bp)"
    co = tsv(os.path.join(run["out"], "stats", "load_count_glm.tsv"))
    assert {"se", "rate_ratio", "rr_ci_low", "rr_ci_high", "alpha", "family", "n"}.issubset(co.columns)


def _tiny_design(tmp_path, n_per=12, lengths=True, overdispersed=False, seed=3):
    rng = np.random.default_rng(seed)
    acc = ["g%02d" % i for i in range(2 * n_per)]
    sp = ["a"] * n_per + ["b"] * n_per
    loc = (["x", "y"] * n_per)[: 2 * n_per]
    if overdispersed:
        lam = rng.gamma(0.6, 3.0 / 0.6, len(acc))
        n_isl = rng.poisson(lam)
    else:
        n_isl = rng.poisson(1.2, len(acc))
    glen = rng.integers(1_700_000, 2_100_000, len(acc))
    gt = pd.DataFrame({"accession": acc, "status": ["ok" if k else "no_islands" for k in n_isl], "n_islands": n_isl,
                       "genome_length_bp": [str(x) if lengths else "" for x in glen]})
    if not lengths:
        gt.loc[1:, "genome_length_bp"] = [str(x) for x in glen[1:]]
    res = tmp_path / "results"
    res.mkdir()
    gt.to_csv(res / "island_summary_per_genome.tsv", sep="\t", index=False)
    meta = pd.DataFrame({"accession": acc, "species": sp, "location": loc})
    meta.to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    return str(res), str(tmp_path / "meta.tsv"), gt


def test_missing_genome_length_stops_the_load_model(tmp_path):
    """CS-05: a missing genome length is an error, not a silently dropped offset."""
    res, meta, _gt = _tiny_design(tmp_path, lengths=False)
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", res, "--metadata", meta, "--outdir",
                                                         tmp_path / "out"])
    assert p.returncode == 1 and "genome length unknown" in p.stderr


def test_baseline_drops_offset_silently(tmp_path):
    """CS-05: baseline evidence: with one genome length missing the old NB GLM is fitted without any offset and
    the table does not say so (the fixed script stops instead; test_missing_genome_length_stops_the_load_model)."""
    script = J.script_for("baseline", "compare_groups.py", tmp_path)
    res, meta, gt = _tiny_design(tmp_path, lengths=False)
    glen = pd.to_numeric(gt["genome_length_bp"], errors="coerce")
    gt = gt.assign(status="completed", islands_per_Mb=gt["n_islands"] / (glen / 1e6), pct_genome_in_islands=0.0)
    gt.to_csv(os.path.join(res, "island_summary_per_genome.tsv"), sep="\t", index=False)
    p = J.run(script, ["--results", res, "--metadata", meta, "--outdir", tmp_path / "out", "--perm", 99])
    assert p.returncode == 0
    gl = tsv(tmp_path / "out" / "stats" / "load_negbinom_glm.tsv")
    assert list(gl.columns) == ["term", "coef", "p"]          # no SE, alpha, offset flag or n


def test_overdispersed_counts_get_estimated_negative_binomial(tmp_path):
    """CS-05: dispersion is estimated; NB is used only when the LR test supports it, with alpha reported."""
    res, meta, _gt = _tiny_design(tmp_path, n_per=40, overdispersed=True, seed=11)
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", res, "--metadata", meta, "--outdir",
                                                         tmp_path / "out"])
    assert p.returncode == 0, p.stderr[-2000:]
    lt = tsv(tmp_path / "out" / "stats" / "load_tests.tsv")
    assert (lt["family"] == "negbin").all() and (lt["alpha"] > 0.05).all() and (lt["alpha"] != 1.0).all()
    assert (lt["nb_vs_poisson_p"] < 0.05).all()


@pytest.mark.parametrize("impl", IMPL)
def test_genomes_without_metadata_stop_the_run_unless_allowed(impl, tmp_path):
    """L08: an input genome missing from the metadata (G0315_i2) stops the run unless
    --allow-missing-metadata, and metadata_join_report.tsv records every accession."""
    script = J.script_for(impl, "compare_groups.py", tmp_path)
    res = J.results_dir(str(tmp_path / "results")) if impl == "fixed" else J.RESULTS
    p = J.run(script, ["--results", res, "--metadata", J.METADATA, "--outdir", tmp_path / "out", "--perm", 99])
    assert p.returncode == 1 and "G0315_i2" in p.stderr
    rep = tsv(tmp_path / "out" / "metadata_join_report.tsv").set_index("accession")
    assert rep.loc["G0315_i2", "in_universe"] == "yes" and rep.loc["G0315_i2", "in_metadata"] == "no"
    assert len(rep) == 73


# ------------------------------------------------------------------------------------------------ families
@pytest.mark.parametrize("impl", IMPL)
def test_permanova_is_joint_marginal_restricted_with_permdisp(impl, request):
    """CS-03: species and location in one model with marginal SS and permutations within strata of the other
    factor, plus PERMDISP per factor (corrected June matrix: species|location F = 5.06; PERMDISP species
    F = 18.05, distance to centroid smithii 0.648 vs intestini 0.467)."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    pm = tsv(os.path.join(run["out"], "stats", "family_permanova.tsv"))
    assert "strata" in pm.columns
    t = pm.set_index("term")
    assert t.loc["species", "strata"] == "location" and t.loc["location", "strata"] == "species"
    assert t.loc["species", "F"] == pytest.approx(5.0557, abs=1e-3) and t.loc["species", "p"] <= 0.01
    assert "smithii" in t.loc["location", "note"] and "intestini" in t.loc["location", "note"]
    pdp = tsv(os.path.join(run["out"], "stats", "family_permdisp.tsv")).set_index("factor")
    assert pdp.loc["species", "F"] == pytest.approx(18.05, abs=0.01)
    assert "smithii: 0.648" in pdp.loc["species", "mean_distance_to_centroid"]


def test_permanova_matches_shared_implementation(fixed_run):
    """CS-03: the table is mi_common.stats.permanova on Jaccard distances of the 57 family-carrying genomes."""
    import cluster_islands as ci
    from mi_common import stats
    P = ci.read_family_matrix(fixed_run["mat"])
    meta = pd.read_csv(J.METADATA, sep="\t", dtype=str)
    meta.columns = [c.strip() for c in meta.columns]
    meta = meta.apply(lambda c: c.str.strip()).set_index("accession")
    accs = sorted(P.index)
    D = stats.jaccard(P.loc[accs].values)
    ref = stats.permanova(D, meta.loc[accs, ["species", "location"]].reset_index(drop=True), ["species", "location"],
                          permutations=0).set_index("term")
    pm = tsv(os.path.join(fixed_run["out"], "stats", "family_permanova.tsv")).set_index("term")
    for t in ("species", "location", "Residual"):
        assert pm.loc[t, "SumOfSqs"] == pytest.approx(ref.loc[t, "SumOfSqs"], rel=1e-9)


@pytest.mark.parametrize("impl", IMPL)
def test_island_free_genomes_are_reported_not_jaccard_zero(impl, request):
    """CS-04: genomes without island families are excluded from Jaccard-based tests (0/0 is undefined) and
    reported: 15 of the 72 design genomes, listed in analysis_universe.tsv; n behind every test."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    pm = tsv(os.path.join(run["out"], "stats", "family_permanova.tsv"))
    assert int(pm["n_genomes"].iloc[0]) == 57 and int(pm["n_excluded_no_family"].iloc[0]) == 15
    uni = tsv(os.path.join(run["out"], "stats", "analysis_universe.tsv"))
    assert (uni["family_distance_tests"] == "no (no families)").sum() == 15
    assert (uni["load_model"] == "yes").sum() == 72


@pytest.mark.parametrize("impl", IMPL)
def test_baseline_jaccard_of_two_empty_genomes(impl, tmp_path):
    """CS-04: the Jaccard distance between two family-less genomes is undefined (NaN), never 0 (identical)."""
    if impl == "fixed":
        from mi_common import stats
        D = stats.jaccard(np.array([[0, 0, 0], [0, 0, 0], [1, 0, 1]]))
    else:
        D = J.import_script(impl, "compare_groups.py", tmp_path).jaccard_matrix(np.array([[0, 0, 0], [0, 0, 0],
                                                                                          [1, 0, 1]]))
    assert math.isnan(D[0, 1])


@pytest.mark.parametrize("impl", IMPL)
def test_composition_tests_are_genome_level_conditional_one_row(impl, request):
    """CS-06: MGE-class enrichment is tested at genome level (carriage among island-carrying genomes) with
    labels permuted within location strata, one row per class for the two-level species factor (not mirrored),
    with a Mantel-Haenszel OR and CI."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    e = tsv(os.path.join(run["out"], "stats", "mge_class_enrichment_by_species.tsv"))
    assert len(e) == 4 and e["mge_class"].is_unique
    assert (e["strata"] == "location").all() and e["unit"].str.startswith("genome").all()
    pl = e.set_index("mge_class").loc["plasmid"]
    assert pl["carriers_level"] == 6 and pl["carriers_reference"] == 18
    assert pl["or_mh"] < 1 and pl["or_mh_ci_high"] < 1 and pl["p"] <= 0.01


@pytest.mark.parametrize("impl", IMPL)
def test_single_category_column_is_not_tested(impl, request):
    """CS-07: source_class holds only 'TIGER': no enrichment rows are written, a note says why."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    assert not os.path.exists(os.path.join(run["out"], "stats", "source_enrichment_by_species.tsv"))
    assert not os.path.exists(os.path.join(run["out"], "stats", "source_enrichment_by_location.tsv"))
    notes = tsv(os.path.join(run["out"], "stats", "notes.tsv"))
    assert notes["note"].str.contains("single category").any()


@pytest.mark.parametrize("impl", IMPL)
def test_family_sharing_has_ids_singletons_and_null(impl, request):
    """CS-08: family_sharing_classification carries family_id, singletons are their own class (6 corrected),
    and cross-group sharing is compared with a genome-label permutation null."""
    run = outputs(impl, request.getfixturevalue("fixed_run"), request.getfixturevalue("baseline_run")
                  if impl == "baseline" else None)
    c = tsv(os.path.join(run["out"], "stats", "family_sharing_classification.tsv"))
    assert "family_id" in c.columns and c["family_id"].is_unique
    assert (c["scope_species"] == "singleton (1 genome)").sum() == 6
    assert (c["scope_species"] == "cross-species").sum() == 5
    nl = tsv(os.path.join(run["out"], "stats", "family_sharing_null.tsv")).set_index("factor")
    assert nl.loc["species", "observed_cross"] == 5 and nl.loc["species", "n_multi_genome_families"] == 13
    assert 0 < nl.loc["species", "p_two_sided"] <= 1 and nl.loc["species", "null_mean_cross"] > 5


# ------------------------------------------------------------------------------------ island vs genome distance
def _hgt_inputs(tmp_path, confounded=True, seed=0):
    """Two families: within each, island distance is unrelated to genome distance; family A lives in distant
    genomes with low ANI, family B in close genomes with high ANI (a between-family confound)."""
    rng = np.random.default_rng(seed)
    accs = ["h%02d" % i for i in range(16)]
    fam = {"famA": accs[:8], "famB": accs[8:]}
    pos = np.r_[rng.uniform(0, 1, 8) * 10, rng.uniform(0, 1, 8)]
    gd = np.abs(pos[:, None] - pos[None, :]) / 100 + 0.001
    np.fill_diagonal(gd, 0)
    rows = []
    for f, mem in fam.items():
        base = 90 if f == "famA" else 99
        for i in range(len(mem)):
            for j in range(i + 1, len(mem)):
                rows.append({"island_uid_a": mem[i] + "__x." + f, "island_uid_b": mem[j] + "__x." + f,
                             "accession_a": mem[i], "accession_b": mem[j], "island_id_a": "x." + f,
                             "island_id_b": "x." + f, "ANI": base + rng.uniform(-0.5, 0.5), "af_a": 90, "af_b": 90,
                             "align_frac": 90, "skani_reported": "yes", "passes_edge_rule": "yes", "family_id": f})
    w = pd.DataFrame(rows)
    w.to_csv(tmp_path / "wani.tsv", sep="\t", index=False)
    pd.DataFrame(gd, index=pd.Index(accs, name="accession"), columns=accs).reset_index().to_csv(
        tmp_path / "gdist.tsv", sep="\t", index=False)
    gt = pd.DataFrame({"accession": accs, "status": "ok", "n_islands": 1, "genome_length_bp": 2_000_000})
    (tmp_path / "results").mkdir()
    gt.to_csv(tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t", index=False)
    pd.DataFrame({"accession": accs, "species": ["s1", "s2"] * 8, "location": ["l1"] * 8 + ["l2"] * 8}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    pa = pd.DataFrame({"family_id": ["famA", "famB"], **{a: [int(a in fam["famA"]), int(a in fam["famB"])] for a in accs}})
    pa.to_csv(tmp_path / "pa.tsv", sep="\t", index=False)
    return gd, w


@pytest.mark.parametrize("impl", IMPL)
def test_island_ani_vs_genome_distance_is_tested_within_families(impl, tmp_path):
    """CS-09: pairs share genomes and families; the association is tested by permuting genomes within
    families (pooled within-family r, one-sided) instead of Spearman over pooled pairs, and the figure makes no
    'HGT' claim. Here the only association is between families, so the test must not be significant."""
    _hgt_inputs(tmp_path)
    script = J.script_for(impl, "compare_groups.py", tmp_path)
    args = ["--results", tmp_path / "results", "--metadata", tmp_path / "meta.tsv", "--outdir", tmp_path / "out",
            "--within-family-ani", tmp_path / "wani.tsv", "--genome-distances", tmp_path / "gdist.tsv",
            "--family-matrix", tmp_path / "pa.tsv", "--perm", 499]
    if impl == "baseline":
        gt = pd.read_csv(tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t").assign(status="completed")
        gt.to_csv(tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t", index=False)
        args = args[:-2] + ["--perm", 99]
    p = J.run(script, args)
    assert p.returncode == 0, p.stderr[-2000:]
    svg = os.path.join(tmp_path, "out", "cmp_island_ani_vs_genome_distance.svg")
    assert not any("HGT" in t for t in J.svg_texts(svg))
    tab = tsv(tmp_path / "out" / "stats" / "island_vs_genome_distance.tsv").set_index("family_id")
    pooled = tab.loc["ALL (pooled within-family)"]
    assert pooled["p"] > 0.05
    assert (tab.drop(index="ALL (pooled within-family)")["test"].str.contains("one-sided")).all()


def test_pooled_spearman_would_be_significant_here(tmp_path):
    """CS-09: on the same data, Spearman over pooled pairs (the baseline method) is highly significant, which is
    the artefact the within-family test removes."""
    from scipy import stats as ss
    gd, w = _hgt_inputs(tmp_path)
    ix = {a: i for i, a in enumerate(["h%02d" % i for i in range(16)])}
    x = [gd[ix[a], ix[b]] for a, b in zip(w.accession_a, w.accession_b)]
    assert ss.spearmanr(x, w["ANI"]).pvalue < 1e-6


def _decay_inputs(tmp_path, n_sites):
    rng = np.random.default_rng(5)
    accs = ["d%02d" % i for i in range(6 * n_sites)]
    site = np.repeat(np.arange(n_sites), 6)
    lat = site * 2.0
    nf = 18
    P = np.zeros((len(accs), nf), int)
    for i, s in enumerate(site):
        k = i % 6                                  # genomes of one site carry disjoint families, genomes of the
        P[i, 3 * k + np.arange(3)] = 1             # same rank at other sites share them: similarity does not
        if rng.random() < 0.3:                     # decrease with distance (negative Mantel r)
            P[i, rng.integers(0, nf)] = 1
    (tmp_path / "results").mkdir(exist_ok=True)
    pd.DataFrame({"accession": accs, "status": "ok", "n_islands": P.sum(1), "genome_length_bp": 2_000_000}).to_csv(
        tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t", index=False)
    pd.DataFrame({"accession": accs, "species": ["s1", "s2", "s3"] * (2 * n_sites), "location": ["L%d" % s for s in site],
                  "lat": lat, "lon": 0.0}).to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    pa = pd.DataFrame(P.T, columns=accs)
    pa.insert(0, "family_id", ["f%02d" % k for k in range(nf)])
    pa = pa[pa.drop(columns="family_id").sum(axis=1) > 0]
    pa.to_csv(tmp_path / "pa.tsv", sep="\t", index=False)


@pytest.mark.parametrize("impl", IMPL)
def test_distance_decay_mantel_is_one_sided(impl, tmp_path):
    """CS-10: distance-decay is a one-sided hypothesis (similarity decreases with distance); a negative
    association must not come out significant, as it does with the baseline's two-sided |r| rule."""
    _decay_inputs(tmp_path, 6)
    script = J.script_for(impl, "compare_groups.py", tmp_path)
    if impl == "baseline":
        gt = pd.read_csv(tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t").assign(status="completed")
        gt.to_csv(tmp_path / "results" / "island_summary_per_genome.tsv", sep="\t", index=False)
    p = J.run(script, ["--results", tmp_path / "results", "--metadata", tmp_path / "meta.tsv", "--outdir",
                       tmp_path / "out", "--family-matrix", tmp_path / "pa.tsv", "--perm", 199])
    assert p.returncode == 0, p.stderr[-2000:]
    t = tsv(tmp_path / "out" / "stats" / "distance_decay_mantel.tsv")
    assert t["r"].iloc[0] < 0
    assert t["p"].iloc[0] > 0.5


def test_distance_decay_needs_more_than_three_sites(tmp_path):
    """CS-10: with 3 sites the geographic matrix has 3 distinct values: no Mantel, a note instead; a skipped
    partial Mantel is reported."""
    _decay_inputs(tmp_path, 3)
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", tmp_path / "results", "--metadata",
                                                         tmp_path / "meta.tsv", "--outdir", tmp_path / "out",
                                                         "--family-matrix", tmp_path / "pa.tsv", "--perm", 99])
    assert p.returncode == 0, p.stderr[-2000:]
    assert not os.path.exists(tmp_path / "out" / "stats" / "distance_decay_mantel.tsv")
    notes = tsv(tmp_path / "out" / "stats" / "notes.tsv")
    assert notes["note"].str.contains("only 3 distinct sampling sites").any()
    six = tmp_path / "six"
    six.mkdir()
    _decay_inputs(six, 6)
    accs = pd.read_csv(tmp_path / "six" / "meta.tsv", sep="\t")["accession"].tolist()
    g = pd.DataFrame(0.01, index=pd.Index(accs[:-1], name="accession"), columns=accs[:-1])
    g.reset_index().to_csv(tmp_path / "six" / "gdist.tsv", sep="\t", index=False)
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", tmp_path / "six" / "results", "--metadata",
                                                         tmp_path / "six" / "meta.tsv", "--outdir", tmp_path / "out6",
                                                         "--family-matrix", tmp_path / "six" / "pa.tsv",
                                                         "--genome-distances", tmp_path / "six" / "gdist.tsv",
                                                         "--perm", 99])
    assert p.returncode == 0, p.stderr[-2000:]
    notes = tsv(tmp_path / "out6" / "stats" / "notes.tsv")
    assert notes["note"].str.contains("partial Mantel skipped").any()


def test_stale_outputs_are_removed(tmp_path, fixed_run):
    """L02: outputs of the old load tests (load_negbinom_glm.tsv) cannot survive a re-run in the same outdir."""
    out = tmp_path / "out"
    (out / "stats").mkdir(parents=True)
    (out / "stats" / "load_negbinom_glm.tsv").write_text("term\tcoef\tp\n")
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", fixed_run["results"], "--metadata", J.METADATA,
                                                         "--outdir", out, "--allow-missing-metadata", "--perm", 99])
    assert p.returncode == 0, p.stderr[-2000:]
    assert not (out / "stats" / "load_negbinom_glm.tsv").exists()


def test_distance_decay_without_coordinates_is_reported(fixed_run):
    """CS-10: the June metadata has no lat/lon; the distance-decay Mantel is not run and notes.tsv says so (the
    location effect is tested by the PERMANOVA term) instead of the block disappearing without a word."""
    n = pd.read_csv(os.path.join(fixed_run["out"], "stats", "notes.tsv"), sep="\t", dtype=str)
    dd = n[n["block"] == "distance_decay"]
    assert len(dd) == 1 and "no lat/lon" in dd["note"].iloc[0]


def test_mge_classes_come_from_the_uid_keyed_classification(fixed_run, tmp_path):
    """CS-06: MGE classes are read from the MGE leaf's island_mge_classification.tsv keyed by island_uid (it
    overrides the island_calls column). plasmid_score_only (geNomad plasmid score without hallmark or module
    support) is tested as its own class flagged provisional, never merged into plasmid; unclassified islands are
    drawn but not tested. Without the table (the June run) the legacy calls column is used and notes.tsv says so."""
    res = J.results_dir(str(tmp_path / "results"))
    calls = pd.read_csv(os.path.join(res, "island_calls.tsv"), sep="\t", dtype=str, keep_default_na=False)
    new = calls["mge_class"].copy()
    plas = calls.index[(calls["mge_class"] == "plasmid") & (calls["accession"] != "G0315_i2")]
    new[calls.index[(calls["mge_class"] == "plasmid") & (calls.index != plas[0])]] = "plasmid_score_only"
    new[calls["mge_class"] == "phage_plasmid"] = "unclassified"
    os.makedirs(os.path.join(res, "island_mge_analysis"))
    pd.DataFrame({"island_uid": calls["island_uid"], "mge_class": new}).to_csv(
        os.path.join(res, "island_mge_analysis", "island_mge_classification.tsv"), sep="\t", index=False)
    p = J.run(os.path.join(J.BIN, "compare_groups.py"), ["--results", res, "--metadata", J.METADATA, "--outdir",
                                                         tmp_path / "out", "--allow-missing-metadata", "--perm", 99])
    assert p.returncode == 0, p.stderr[-3000:]
    t = pd.read_csv(tmp_path / "out" / "stats" / "mge_class_enrichment_by_species.tsv", sep="\t", dtype=str,
                    keep_default_na=False)
    assert set(t["mge_class"]) == {"virus", "other", "plasmid", "plasmid_score_only"}
    assert set(t.loc[t["mge_class"] == "plasmid_score_only", "provisional"]) == {"yes"}
    assert set(t.loc[t["mge_class"] != "plasmid_score_only", "provisional"]) == {"no"}
    pl = t[t["mge_class"] == "plasmid"].iloc[0]
    assert int(pl["carriers_level"]) + int(pl["carriers_reference"]) == 1
    n = pd.read_csv(tmp_path / "out" / "stats" / "notes.tsv", sep="\t", dtype=str)
    txt = " ".join(n.loc[n["block"] == "mge_class", "note"])
    assert "keyed by island_uid" in txt and "'unclassified'" in txt and "provisional class" in txt
    n0 = pd.read_csv(os.path.join(fixed_run["out"], "stats", "notes.tsv"), sep="\t", dtype=str)
    assert n0.loc[n0["block"] == "mge_class", "note"].str.contains("pre-contract run").any()
