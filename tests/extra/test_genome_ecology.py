"""Tests for bin/island_genome_ecology.py (findings EA-06 to EA-11).

Tests named *_baseline_* run the verbatim baseline copy (tests/extra/baseline_scripts) and assert that the audit's
symptom is present there.
"""
import numpy as np
import pandas as pd
import pytest

from extra_testlib import (JUNE_COUNTS, JUNE_DESIGN, gtdb_meta_local, june_design, june_genome_table, read_tsv,
                           run_script, write_tsv)
from mi_common import stats

import island_genome_ecology as ge

SCRIPT = "island_genome_ecology.py"


@pytest.fixture(scope="module")
def june_run(tmp_path_factory):
    """One June run with GTDB-format metadata keyed by the run's ids and the species/location design."""
    d = tmp_path_factory.mktemp("ge_june")
    gt = june_genome_table(d / "gt.tsv")
    meta = gtdb_meta_local(d / "meta.tsv")
    out = d / "out"
    p = run_script(SCRIPT, ["--genome-table", gt, "--counts", JUNE_COUNTS, "--meta", meta, "--design", JUNE_DESIGN,
                            "--domain", "A", "--outdir", out, "--allow-missing-metadata"])   # G0315_i2: no metadata
    return {"p": p, "out": out, "meta": meta, "gt": gt, "dir": d}


# ------------------------------------------------------------------------------------------------ EA-06
def test_ea06_each_genome_gets_its_own_metadata_row(june_run):
    """EA-06: with metadata keyed by local genome ids, every genome receives the trait values of its own row
    (the baseline gave all 57 genomes G0010_i1's genome size 1,859,729 and GC 31.1)."""
    p, out = june_run["p"], june_run["out"]
    assert p.returncode == 0, p.stderr
    tr = read_tsv(out / "per_genome_traits.tsv").set_index("accession")
    meta = read_tsv(june_run["meta"]).set_index("accession")
    assert len(tr) == 73 and tr.index.is_unique                 # every analysed genome, one row each
    common = tr.index.intersection(meta.index)
    assert len(common) == 72 and "G0315_i2" not in meta.index   # G0315_i2: no metadata row (reported, not imputed)
    assert np.allclose(tr.loc[common, "gc_percentage_raw"], meta.loc[common, "gc_percentage"])
    assert np.allclose(tr.loc[common, "coding_density_raw"], meta.loc[common, "coding_density"])
    assert tr["gc_percentage_raw"].nunique() > 1 and tr["genome_size_raw"].nunique() > 50
    m = read_tsv(out / "meta_id_matches.tsv")
    assert set(m["match_method"]) == {"exact"}


def test_ea06_baseline_metadata_collapses_onto_one_row(tmp_path):
    """EA-06 (baseline): rows without a GCA/GCF key collapse to one metadata row that pandas merges onto every
    genome: 57 rows, one genome size (1,859,729 = G0010_i1) and one GC value, then a crash (exit 1)."""
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    p = run_script(SCRIPT, ["--counts", JUNE_COUNTS, "--meta", meta, "--outdir", tmp_path / "b"], baseline=True)
    assert p.returncode == 1 and "57 island-bearing genomes with traits" in p.stderr
    tr = read_tsv(tmp_path / "b" / "per_genome_traits.tsv")
    assert len(tr) == 57 and tr["genome_size"].nunique() == 1 and int(tr["genome_size"].iloc[0]) == 1859729
    assert tr["gc_percentage"].nunique() == 1


def test_ea06_gtdb_and_assembly_accessions_resolve(tmp_path):
    """EA-06: metadata keyed by GTDB accessions (RS_/GB_ prefix) or by the GCA/GCF twin of the genome's assembly
    accession joins on the pipeline genome id; the match method is reported per genome."""
    gt, meta, design = ge.simulate(n=40, seed=3)
    gt.loc[:19, "accession"] = gt.loc[:19, "accession"].str.replace("GCA_", "GCF_") + "_ASM1v1_genomic"
    gt["genome"] = gt["accession"]
    meta.loc[:19, "accession"] = meta.loc[:19, "accession"].str.replace("GB_GCA_", "RS_GCA_")
    design["accession"] = gt["accession"]
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                            write_tsv(meta, tmp_path / "m.tsv"), "--design", write_tsv(design, tmp_path / "d.tsv"),
                            "--outdir", out, "--min-genomes", 10])
    assert p.returncode == 0, p.stderr
    m = read_tsv(out / "meta_id_matches.tsv").set_index("accession")
    assert len(m) == 40
    assert set(m.loc[gt["accession"][:20], "match_method"]) == {"assembly_accession"}
    assert set(m.loc[gt["accession"][20:], "match_method"]) == {"gtdb_prefix"}


def test_ea06_ea11_unmatched_or_missing_metadata_fails_loudly(tmp_path):
    """EA-06, EA-11: metadata that matches no genome stops the run with 'only 0 of N' (exit 1, no traceback);
    metadata missing some genomes stops the run listing them unless --allow-missing-metadata is given."""
    gt, meta, design = ge.simulate(n=40, seed=4)
    g = write_tsv(gt, tmp_path / "g.tsv")
    bad = meta.assign(accession=[f"XX_{i}" for i in range(len(meta))])
    p = run_script(SCRIPT, ["--genome-table", g, "--meta", write_tsv(bad, tmp_path / "bad.tsv"), "--outdir",
                            tmp_path / "o1", "--allow-missing-metadata"])
    assert p.returncode == 1 and "only 0 of 40 analysed genome(s)" in p.stderr and "Traceback" not in p.stderr
    part = write_tsv(meta.iloc[5:], tmp_path / "part.tsv")
    p = run_script(SCRIPT, ["--genome-table", g, "--meta", part, "--outdir", tmp_path / "o2"])
    assert p.returncode == 1 and "lack metadata" in p.stderr and gt["accession"][0] in p.stderr
    p = run_script(SCRIPT, ["--genome-table", g, "--meta", part, "--outdir", tmp_path / "o3",
                            "--allow-missing-metadata"])
    assert p.returncode == 0, p.stderr
    rep = read_tsv(tmp_path / "o3" / "metadata_join_report_meta.tsv")
    assert (rep["in_metadata"] == "no").sum() == 5


# ------------------------------------------------------------------------------------------------ EA-07
def test_ea07_all_analysed_genomes_including_zeros(june_run):
    """EA-07: the universe is every analysed genome of the genome table (73 = 57 carriers + 16 zero-island genomes),
    not the carriers-only class-count table; the model uses the 72 with metadata (G0315_i2 has none and is counted as
    excluded) and estimates dispersion (Poisson chosen because the NB-vs-Poisson LR test does not support NB), with
    no 1e-3 alpha floor."""
    out = june_run["out"]
    tr = read_tsv(out / "per_genome_traits.tsv")
    assert len(tr) == 73 and int((tr["n_islands"] == 0).sum()) == 16
    fits = read_tsv(out / "count_glm_fits.tsv").set_index("response")
    f = fits.loc["n_islands"]
    assert f["status"] == "fitted" and int(f["n"]) == 72 and int(f["excluded_missing"]) == 1
    assert f["family"] == "poisson" and f["nb_vs_poisson_p"] > 0.05
    assert float(f["alpha"]) == 0.0 and f["pearson_dispersion_poisson"] < 1
    assert f["offset"] == "log(genome_size_bp)"


# ------------------------------------------------------------------------------------------------ EA-08
def test_ea08_species_markers_refused_and_design_adjusted(june_run):
    """EA-08: genome size and GC are species markers in this design (multiple correlation with species 0.90 and
    0.96 > 0.8): they are not fitted, with the reason reported; species and location enter the model and are
    tested by likelihood-ratio tests."""
    out = june_run["out"]
    scr = read_tsv(out / "trait_screen.tsv").set_index("trait")
    for t, r in (("genome_size", 0.90), ("gc_percentage", 0.96)):
        assert scr.loc[t, "decision"] == "dropped" and "collinear with species" in scr.loc[t, "reason"]
        assert abs(scr.loc[t, "r_with_taxon"] - r) < 0.01
    lr = read_tsv(out / "count_glm_lr_tests.tsv")
    main = set(lr.loc[lr["response"] == "n_islands", "term"])
    assert {"species", "location"} <= main
    assert "genome_size_z" not in main and "gc_percentage_z" not in main


def test_ea06_join_report_lists_unused_metadata_rows(june_run, tmp_path):
    """EA-06: the --meta join report covers the whole metadata table (contract section 3): analysed genomes matched
    (June: 72) or without metadata (G0315_i2), and metadata rows of genomes outside the analysed set listed as unused,
    as on stderr."""
    rep = read_tsv(june_run["out"] / "metadata_join_report_meta.tsv")
    cnt = rep.groupby(["in_universe", "in_metadata", "used"]).size().to_dict()
    assert cnt == {("yes", "yes", "yes"): 72, ("yes", "no", "no"): 1}
    assert rep.set_index("accession").loc["G0315_i2", "in_metadata"] == "no"
    m = read_tsv(june_run["meta"])
    extra = m.head(12).assign(accession=[f"OTHER{i:02d}_i1" for i in range(12)])
    meta2 = write_tsv(pd.concat([m, extra], ignore_index=True), tmp_path / "meta2.tsv")
    p = run_script(SCRIPT, ["--genome-table", june_run["gt"], "--counts", JUNE_COUNTS, "--meta", meta2, "--design",
                            JUNE_DESIGN, "--outdir", tmp_path / "o", "--allow-missing-metadata"])
    assert p.returncode == 0, p.stderr
    cnt = read_tsv(tmp_path / "o" / "metadata_join_report_meta.tsv").groupby(
        ["in_universe", "in_metadata", "used"]).size().to_dict()
    assert cnt == {("yes", "yes", "yes"): 72, ("yes", "no", "no"): 1, ("no", "yes", "no"): 12}
    assert "72 matched, 1 analysed genome(s) without metadata, 12 metadata row(s) not in the analysed set" in p.stderr


def test_ea08_most_frequent_level_is_the_reference(june_run):
    """EA-08: design covariates use their most frequent level as reference (June: smithii, 38 genomes; Gabon, 36), so a
    rare level cannot make every contrast degenerate; the forest plot shows the traits and names the adjustment."""
    out = june_run["out"]
    cov = read_tsv(out / "design_covariates.tsv").set_index("covariate")
    assert cov.loc["species", "reference_level"] == "smithii" and cov.loc["location", "reference_level"] == "gabon"
    cf = read_tsv(out / "count_glm_coefficients.tsv")
    main = cf[cf["response"] == "n_islands"]
    assert set(main.loc[main["variable"] == "species", "level"]) == {"intestini"}
    assert set(main.loc[main["variable"] == "location", "level"]) == {"germany", "vietnam"}
    from extra_testlib import svg_text
    t = svg_text(out / "fig_ge_03_count_glm.svg")
    assert "adjusted for: species (2 levels), location (3 levels)" in t and "vs reference" not in t


def test_ea08_without_design_species_is_flagged(tmp_path):
    """EA-08: without --design the run warns that species/location are not adjusted for and no trait can be screened
    for collinearity with taxon."""
    gt, meta, design = ge.simulate(n=60, seed=5)
    p = run_script(SCRIPT, ["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                            write_tsv(meta, tmp_path / "m.tsv"), "--outdir", tmp_path / "o"])
    assert p.returncode == 0, p.stderr
    assert "species and location are not adjusted for" in p.stderr


# ------------------------------------------------------------------------------------------------ EA-09
def test_ea09_spearman_bh_and_no_ratio_against_denominator(june_run):
    """EA-09: Spearman correlations are BH-adjusted across the table, labelled marginal, and islands per Mb is not
    correlated with genome size (its own denominator); density is modelled with a log genome-size offset."""
    cr = read_tsv(june_run["out"] / "spearman_correlations.tsv")
    ok = cr["p"].notna()
    assert np.allclose(cr.loc[ok, "q_BH"], stats.bh(cr.loc[ok, "p"].values))
    assert "islands_per_Mb" not in set(cr["response"])
    assert cr.loc[ok, "note"].str.contains("marginal").all()


# ------------------------------------------------------------------------------------------------ EA-10
def test_ea10_ea11_zero_variance_predictor_is_dropped(tmp_path):
    """EA-10, EA-11: a constant predictor (checkm2_completeness = 100, as for closed genomes) is dropped with a
    warning instead of crashing the main fit; the model is fitted and the run exits 0."""
    gt, meta, design = ge.simulate(n=80, seed=6)
    meta["checkm2_completeness"] = 100.0
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                            write_tsv(meta, tmp_path / "m.tsv"), "--design", write_tsv(design, tmp_path / "d.tsv"),
                            "--outdir", out])
    assert p.returncode == 0, p.stderr
    scr = read_tsv(out / "trait_screen.tsv").set_index("trait")
    assert scr.loc["completeness", "decision"] == "dropped" and "zero variance" in scr.loc["completeness", "reason"]
    assert "completeness has zero variance" in p.stderr
    assert read_tsv(out / "count_glm_fits.tsv").set_index("response").loc["n_islands", "status"] == "fitted"
    assert (out / "fig_ge_03_count_glm.svg").exists()


def test_ea10_baseline_constant_predictor_crashes(tmp_path):
    """EA-10 (baseline): checkm2_completeness = 100 for every genome raises MissingDataError in the unguarded main
    fit and the figures are never written."""
    meta = pd.read_csv(gtdb_meta_local(tmp_path / "meta.tsv"), sep="\t")
    d = june_design()
    pseudo = {a: f"GCA_{i:09d}.1" for i, a in enumerate(d["accession"])}
    meta["accession"] = ["GB_" + pseudo[a] for a in meta["accession"]]
    meta["checkm2_completeness"] = 100.0
    ct = read_tsv(JUNE_COUNTS)
    ct["accession"] = ct["accession"].map(pseudo)
    p = run_script(SCRIPT, ["--counts", write_tsv(ct, tmp_path / "c.tsv"), "--meta", write_tsv(meta, tmp_path / "m.tsv"),
                            "--outdir", tmp_path / "b"], baseline=True)
    assert p.returncode == 1 and "MissingDataError" in p.stderr
    assert not (tmp_path / "b" / "fig_ge_03_nb_coefficients.svg").exists()


def test_ea10_failed_fit_is_reported_and_exits_1(tmp_path, monkeypatch):
    """EA-10: a failure of the main count model is reported (fits table, analysis_status 'failed') and turns into
    exit 1 after the descriptive outputs are written, instead of being swallowed or killing every figure."""
    gt, meta, design = ge.simulate(n=60, seed=7)
    args = ge.build_parser().parse_args(["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                                         write_tsv(meta, tmp_path / "m.tsv"), "--outdir", str(tmp_path / "o")])

    def boom(*a, **k):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(ge.stats, "count_glm", boom)
    with pytest.raises(SystemExit) as ei:
        ge.run(args)
    assert "count model fit failed" in str(ei.value)
    st = read_tsv(tmp_path / "o" / "analysis_status.tsv").set_index("key")["value"]
    assert st["status"] == "failed"
    assert "failed: RuntimeError" in read_tsv(tmp_path / "o" / "count_glm_fits.tsv").iloc[0]["status"]
    assert (tmp_path / "o" / "fig_ge_01_islands_vs_genomesize.svg").exists()


# ------------------------------------------------------------------------------------------------ EA-11
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_ea11_simulated_effects_are_recovered(tmp_path, seed):
    """EA-11: the simulation behind the self-test has a detectable effect (no clipping of the mean, no added noise
    counts): the 95% CIs of the genome-size and fragmentation rate ratios exclude 1 for several seeds."""
    gt, meta, design = ge.simulate(seed=seed)
    args = ge.build_parser().parse_args(["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                                         write_tsv(meta, tmp_path / "m.tsv"), "--design",
                                         write_tsv(design, tmp_path / "d.tsv"), "--outdir", str(tmp_path / "o")])
    res = ge.run(args)
    cf = res["coefficients"]
    main = cf[cf["response"] == "n_islands"].set_index("variable")
    assert main.loc["genome_size_z", "rr_ci_low"] > 1 and main.loc["contig_count_z", "rr_ci_low"] > 1


def test_ea11_selftest_passes():
    """EA-11: --selftest asserts that the CIs exclude 1 (not only that point estimates exceed 1)."""
    p = run_script(SCRIPT, ["--selftest"])
    assert p.returncode == 0 and "SELFTEST PASS" in p.stdout, p.stderr[-2000:]
    import re
    for term in ("genome_size_z", "contig_count_z"):     # the simulated effects are detected, not only signed
        m = re.search(rf"LR test {term}\s+chi2=\S+ df=1 P=(\S+)", p.stdout)
        assert m and float(m.group(1)) < 1e-3, p.stdout[-2000:]


def test_ea08_saturated_design_factor_not_used_as_fixed_effect(tmp_path):
    """EA-08: a design column with about one level per genome (e.g. GTDB species in a survey of representatives)
    cannot be a fixed effect; it is reported in design_covariates.tsv and left out with a warning, while the other
    design columns are still adjusted for."""
    gt, meta, design = ge.simulate(n=120, seed=2)
    design["species"] = [f"sp{i}" for i in range(120)]
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--meta",
                            write_tsv(meta, tmp_path / "m.tsv"), "--design", write_tsv(design, tmp_path / "d.tsv"),
                            "--outdir", out])
    assert p.returncode == 0, p.stderr
    cov = read_tsv(out / "design_covariates.tsv").set_index("covariate")
    assert cov.loc["species", "used"] == "no" and cov.loc["location", "used"] == "yes"
    lr = read_tsv(out / "count_glm_lr_tests.tsv")
    terms = set(lr.loc[lr["response"] == "n_islands", "term"])
    assert "location" in terms and "species" not in terms


def test_ea08_not_applicable_when_no_trait_is_estimable(tmp_path):
    """EA-08: when every trait is a species marker, constant or unavailable, the run is NOT_APPLICABLE (exit 3)
    with the per-trait reasons, rather than reporting a species contrast as a genome-trait effect."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    p = run_script(SCRIPT, ["--genome-table", gt, "--counts", JUNE_COUNTS, "--design", JUNE_DESIGN, "--traits",
                            "genome_size,gc_percentage,coding_density", "--outdir", tmp_path / "o",
                            "--allow-missing-metadata"])
    assert p.returncode == 3, p.stderr
    assert "NOT_APPLICABLE:" in p.stderr and "collinear with species" in p.stderr
