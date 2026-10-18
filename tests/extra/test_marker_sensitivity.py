"""Tests for bin/island_marker_sensitivity.py (findings EA-00 to EA-05).

Tests named *_baseline_* run the verbatim baseline copy (tests/extra/baseline_scripts) on equivalent inputs and assert
that the audit's symptom is present there.
"""
import os
import random

import dendropy
import numpy as np
import pandas as pd
import pytest

from extra_testlib import JUNE_CLASS, R_REF, gtdb_meta_local, june_genome_table, read_tsv, run_script, svg_text, write_tsv

import island_marker_sensitivity as ms

SCRIPT = "island_marker_sensitivity.py"
HALO = "d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;f__Haloarculaceae;g__Haloarcula;s__Haloarcula sp{}"
METHANO = "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__F;g__Methanobrevibacter;s__M sp{}"


def _isl(i, rule, rep, score, cls=None):
    acc = f"GCA_{i:09d}.1"
    plasmid = rule.startswith("R3") or rule.startswith("R6")
    return {"accession": acc, "island_id": f"NoNick.{i}.X", "mge_class": cls or ("plasmid" if plasmid else "other"),
            "decision_rule": rule, "rep_gene": rep, "par_gene": 0, "relaxase": 0, "plasmid_hallmark": 0,
            "genomad_plasmid_score": score, "length_bp": 20000, "has_integrase": 1}


@pytest.fixture(scope="module")
def circular(tmp_path_factory):
    """Classifier-consistent islands (one per genome): 20 R3 with markers and low geNomad score, 20 R6 without
    markers and score 0.9, 10 R3 with markers and score 0.9, 10 R7 'other'. Hosts alternate between a
    marker-source clade (Halobacteria) and Methanobacteria."""
    d = tmp_path_factory.mktemp("ms_circ")
    rows, i = [], 0
    for rule, rep, score, n in (("R3 plasmid_module", 1, 0.10, 20), ("R6 genomad_plasmid_no_module", 0, 0.90, 20),
                                ("R3 plasmid_module", 1, 0.90, 10), ("R7 no_mge_module", 0, 0.30, 10)):
        for _ in range(n):
            rows.append(_isl(i, rule, rep, score))
            i += 1
    cls = pd.DataFrame(rows)
    accs = list(cls["accession"])
    tax = [HALO.format(k % 7) if k % 2 == 0 else METHANO.format(k % 9) for k in range(len(accs))]
    meta = pd.DataFrame({"accession": ["GB_" + a for a in accs], "gtdb_taxonomy": tax, "gc_percentage": 50.0})
    gt = pd.DataFrame({"genome": accs, "accession": accs, "status": "ok", "n_islands": 1})
    return {"cls": write_tsv(cls, d / "cls.tsv"), "meta": write_tsv(meta, d / "meta.tsv"),
            "gt": write_tsv(gt, d / "gt.tsv"), "dir": d, "meta_df": meta, "cls_df": cls}


def _fixed(data, out, *extra):
    return run_script(SCRIPT, ["--class-tsv", data["cls"], "--genome-table", data["gt"], "--meta", data["meta"],
                               "--outdir", out, "--nperm", 499, "--nboot", 200, *extra])


# ------------------------------------------------------------------------------------------------ EA-00
def test_ea00_reference_set_is_defined_without_the_markers(circular, tmp_path):
    """EA-00: the reference set is every island with geNomad plasmid score >= 0.7 whatever its class or rule, so
    marker-positive islands with a low score (R3, score 0.1) are not counted as detections; the detection rate is
    10/30, not the R3 share of plasmid calls (30/50). The R3/R6 split is reported as classifier composition."""
    p = _fixed(circular, tmp_path / "o")
    assert p.returncode == 0, p.stderr
    ri = read_tsv(tmp_path / "o" / "reference_islands.tsv")
    assert (ri["in_reference_set"] == (ri["genomad_plasmid_score"] >= 0.7).astype(int)).all()
    ref = ri[ri["in_reference_set"] == 1]
    assert len(ref) == 30 and int(ref["reppar"].sum()) == 10
    assert set(ref["decision_rule"]) == {"R3 plasmid_module", "R6 genomad_plasmid_no_module"}
    assert "Rep/Par gene detected: 10/30" in p.stdout
    comp = read_tsv(tmp_path / "o" / "plasmid_call_composition.tsv").set_index("decision_rule")
    assert comp.loc["R3 plasmid_module", "n_islands"] == 30 and comp.loc["R3 plasmid_module", "in_reference_set"] == 10
    assert comp.loc["R6 genomad_plasmid_no_module", "with_reppar"] == 0
    assert comp["note"].str.contains("not a marker-sensitivity estimate").all()


def test_ea00_baseline_rate_is_the_r3_share(circular, tmp_path):
    """EA-00 (baseline): selecting mge_class == 'plasmid' makes the 'detection rate' the R3 share of plasmid calls
    (30/50 = 60% in both host groups)."""
    p = run_script(SCRIPT, ["--class-tsv", circular["cls"], "--meta", circular["meta"], "--outdir", tmp_path / "b"],
                   baseline=True)
    assert p.returncode == 0
    sv = read_tsv(tmp_path / "b" / "detection_source_vs_divergent.tsv")
    rp = sv[sv["marker"] == "Rep/Par gene"]
    assert (rp["rate"] == 0.6).all() and rp["n"].sum() == 50


def test_ea00_june_reference_set_and_composition(tmp_path):
    """EA-00: on the June classification the score-defined reference set is the 23 score-only plasmid calls
    (R6, geNomad 0.72-0.95), none of which carries a Rep/Par/hallmark marker; the single R3 call (score 0.069) is
    not in it, and the composition table reports the split explicitly."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--class-tsv", JUNE_CLASS, "--legacy-island-ids", "--genome-table", gt, "--meta", meta,
                            "--domain", "A",
                            "--outdir", out])
    assert p.returncode == 3, p.stderr                      # no source-clade host, no tree: not applicable
    ri = read_tsv(out / "reference_islands.tsv")
    ref = ri[ri["in_reference_set"] == 1]
    assert len(ref) == 23 and set(ref["decision_rule"]) == {"R6 genomad_plasmid_no_module"}
    assert ref["genomad_plasmid_score"].between(0.72, 0.955).all() and ref["maint"].sum() == 0
    comp = read_tsv(out / "plasmid_call_composition.tsv").set_index("decision_rule")
    assert comp.loc["R3 plasmid_module", "in_reference_set"] == 0
    assert comp.loc["R6 genomad_plasmid_no_module", "in_reference_set"] == 23


# ------------------------------------------------------------------------------------------------ EA-01
def test_ea01_no_hardcoded_finding_and_titles_report_estimates(tmp_path):
    """EA-01, EA-04: nothing is concluded unless computed: no fixed 'FINDING' line; the console reports the rates, the
    difference with its genome-bootstrap CI and the genome-permutation P; the contrast figure title carries the
    estimates and P instead of a direction word; each group reports islands, genomes and host species."""
    cls, gt, meta = ms.simulate(seed=2)
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--class-tsv", write_tsv(cls, tmp_path / "c.tsv"), "--genome-table",
                            write_tsv(gt, tmp_path / "g.tsv"), "--meta", write_tsv(meta, tmp_path / "m.tsv"),
                            "--outdir", out, "--nperm", 999, "--nboot", 300])
    assert p.returncode == 0, p.stderr
    assert "FINDING" not in p.stdout
    sv = read_tsv(out / "detection_source_vs_divergent.tsv").set_index("outcome")
    r = sv.loc["reppar"]
    assert r["source_n_species"] >= 1 and r["other_n_species"] >= 1        # EA-04: species next to islands/genomes
    line = next(ln for ln in p.stdout.splitlines() if ln.strip().startswith("source vs other, Rep/Par gene:"))
    assert f"{r['source_rate']:.1%}" in line and f"{r['other_rate']:.1%}" in line
    assert "genome-permutation P" in line and f"{r['difference_source_minus_other']:+.3f}" in line
    t = svg_text(out / "fig_ms_03_source_vs_divergent.svg")
    assert "diff" in t and "P=" in t and "falls" not in t and "rises" not in t


def test_ea01_baseline_prints_fixed_finding(circular, tmp_path):
    """EA-01 (baseline): the FINDING line is printed whatever the data (here the two groups have identical rates)."""
    p = run_script(SCRIPT, ["--class-tsv", circular["cls"], "--meta", circular["meta"], "--outdir", tmp_path / "b"],
                   baseline=True)
    assert p.returncode == 0
    assert "source clades 60.0% (n=25) vs other archaea 60.0% (n=25)" in p.stdout
    assert "FINDING: gene-less plasmid calls concentrate in the high-geNomad-score source" in p.stdout


# ------------------------------------------------------------------------------------------------ EA-02
def test_ea02_unmapped_hosts_are_reported_never_other(circular, tmp_path):
    """EA-02: hosts missing from the metadata stop the run (exit 1, listed) unless --allow-missing-metadata; then they
    are reported as unmapped in every table and never counted as 'other' hosts."""
    half = circular["meta_df"].iloc[::2]                      # keeps only the Halobacteria hosts
    m = write_tsv(half, tmp_path / "half.tsv")
    base = ["--class-tsv", circular["cls"], "--genome-table", circular["gt"], "--meta", m, "--nperm", 199,
            "--nboot", 100]
    p = run_script(SCRIPT, base + ["--outdir", tmp_path / "o1"])
    assert p.returncode == 1 and "lack metadata" in p.stderr
    p = run_script(SCRIPT, base + ["--outdir", tmp_path / "o2", "--allow-missing-metadata"])
    assert p.returncode == 3, p.stderr                         # all mapped hosts are source clade: no 'other' group
    sv = read_tsv(tmp_path / "o2" / "detection_source_vs_divergent.tsv")
    assert (sv["other_n_islands"] == 0).all() and (sv["unmapped_n_islands"] == 15).all()
    byph = read_tsv(tmp_path / "o2" / "detection_by_phylum.tsv")
    assert set(byph["source_status"]) == {"source clade", "unmapped"}
    assert (byph["reference_islands_host_unmapped"] == 15).all()
    ri = read_tsv(tmp_path / "o2" / "reference_islands.tsv")
    assert ri.loc[ri["host_mapped"] == 0, "is_source"].isna().all()


def test_ea02_zero_coverage_is_a_clear_error(circular, tmp_path):
    """EA-02: metadata that matches no host ends with a clear message (exit 1), not an AttributeError."""
    none = circular["meta_df"].assign(accession=[f"XX_{k}" for k in range(len(circular["meta_df"]))])
    p = run_script(SCRIPT, ["--class-tsv", circular["cls"], "--genome-table", circular["gt"], "--meta",
                            write_tsv(none, tmp_path / "none.tsv"), "--outdir", tmp_path / "o",
                            "--allow-missing-metadata"])
    assert p.returncode == 1 and "only 0 of 60 host genome(s)" in p.stderr and "Traceback" not in p.stderr


def test_ea02_baseline_unmapped_counted_as_other_and_crash(circular, tmp_path):
    """EA-02 (baseline): unmapped hosts get is_source = 0 and enter 'other archaea' (n = 25 although no mapped host is
    outside the source clade); with no host mapped the script crashes with AttributeError."""
    half = write_tsv(circular["meta_df"].iloc[::2], tmp_path / "half.tsv")
    p = run_script(SCRIPT, ["--class-tsv", circular["cls"], "--meta", half, "--outdir", tmp_path / "b1"],
                   baseline=True)
    assert p.returncode == 0 and "host-mapped: 25" in p.stdout and "other archaea 60.0% (n=25)" in p.stdout
    none = circular["meta_df"].assign(accession=[f"XX_{k}" for k in range(len(circular["meta_df"]))])
    p = run_script(SCRIPT, ["--class-tsv", circular["cls"], "--meta", write_tsv(none, tmp_path / "none.tsv"),
                            "--outdir", tmp_path / "b2"], baseline=True)
    assert p.returncode == 1 and "AttributeError" in p.stderr


# ------------------------------------------------------------------------------------------------ EA-03
def test_ea03_source_clades_are_a_parameter_and_domain_guarded(circular, tmp_path):
    """EA-03: source clades come from --source-clades (validated GTDB rank tokens) with a documented archaeal
    default; bacterial domains have no default and are NOT_APPLICABLE (exit 3) without the option; host GC is no
    longer used as a divergence proxy."""
    p = _fixed(circular, tmp_path / "o1", "--domain", "B")
    assert p.returncode == 3 and "no default marker-source clades for domain B" in p.stderr
    p = _fixed(circular, tmp_path / "o2", "--source-clades", "c__Methanobacteria")
    assert p.returncode == 0, p.stderr
    ri = read_tsv(tmp_path / "o2" / "reference_islands.tsv")
    assert (ri.loc[ri["host_class"] == "Methanobacteria", "is_source"] == 1).all()
    assert (ri.loc[ri["host_class"] == "Halobacteria", "is_source"] == 0).all()
    st = read_tsv(tmp_path / "o2" / "analysis_status.tsv").set_index("key")["value"]
    assert st["source_clades_from"] == "--source-clades"
    assert not (tmp_path / "o2" / "fig_ms_02_detection_vs_hostGC.svg").exists()
    p = _fixed(circular, tmp_path / "o3", "--source-clades", "Halobacteria")
    assert p.returncode == 1 and "GTDB rank tokens" in p.stderr


def test_ea03_june_is_not_applicable_with_reason(tmp_path):
    """EA-03: in the 73-genome Methanobrevibacter set no host is in a source clade and no tree is given, so the
    analysis is NOT_APPLICABLE (exit 3) and says why."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    p = run_script(SCRIPT, ["--class-tsv", JUNE_CLASS, "--legacy-island-ids", "--genome-table", gt, "--meta", meta,
                            "--outdir",
                            tmp_path / "o"])
    assert p.returncode == 3
    assert "NOT_APPLICABLE:" in p.stderr and "0 source-clade" in p.stderr and "no --tree" in p.stderr


# ------------------------------------------------------------------------------------------------ EA-04
def _divergence_data(tmp_path, n_species=24, per_species=3, slope=-1.6, seed=0):
    """Tree with a source clade (Halobacteria, 12 tips) and host species at increasing distance from it; detection
    probability falls with divergence."""
    rng = np.random.default_rng(seed)
    src = [f"GCA_9{i:08d}.1" for i in range(12)]
    hosts = [f"GCA_{i:09d}.1" for i in range(n_species * per_species)]
    taxa = dendropy.TaxonNamespace(src + hosts)
    tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.2, taxon_namespace=taxa,
                                                      num_extant_tips=len(taxa), rng=random.Random(seed))
    for e in tree.edges():
        if e.length is None:
            e.length = 0.0
    tp = tmp_path / "tree.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    A = ms.tree_arrays(tree)
    mark = np.array([lab in set(src) for lab in A["labels"]])
    dist = dict(zip(A["labels"], ms.nearest_marked_distance(A, mark)))
    dz = np.array([dist[h] for h in hosts])
    dz = (dz - dz.mean()) / dz.std()
    rows = []
    for k, h in enumerate(hosts):
        for j in range(2):
            det = rng.random() < 1 / (1 + np.exp(-(0.2 + slope * dz[k])))
            rows.append({"accession": h, "island_id": f"NoNick.{j}.X", "mge_class": "plasmid",
                         "decision_rule": "R6 genomad_plasmid_no_module", "rep_gene": int(det), "par_gene": 0,
                         "relaxase": 0, "plasmid_hallmark": 0, "genomad_plasmid_score": 0.9,
                         "length_bp": int(rng.uniform(8e3, 6e4))})
    meta = pd.DataFrame({"accession": ["GB_" + a for a in src + hosts],
                         "gtdb_taxonomy": [HALO.format(i) for i in range(len(src))]
                         + [METHANO.format(k // per_species) for k in range(len(hosts))]})
    gt = pd.DataFrame({"genome": hosts, "accession": hosts, "status": "ok", "n_islands": 2})
    return {"cls": write_tsv(pd.DataFrame(rows), tmp_path / "c.tsv"), "meta": write_tsv(meta, tmp_path / "m.tsv"),
            "gt": write_tsv(gt, tmp_path / "g.tsv"), "tree": str(tp)}


def test_ea04_divergence_model_is_cluster_robust_and_reports_n(tmp_path):
    """EA-04: the divergence model uses cluster-robust SEs by host species with a t(G - 1) reference and reports
    n islands, n genomes and n clusters; a true decline of detection with divergence is detected."""
    d = _divergence_data(tmp_path)
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--class-tsv", d["cls"], "--genome-table", d["gt"], "--meta", d["meta"], "--tree",
                            d["tree"], "--outdir", out, "--nperm", 199, "--nboot", 100])
    assert p.returncode == 0, p.stderr
    lf = read_tsv(out / "logistic_fit.tsv").set_index("outcome")
    r = lf.loc["reppar"]
    assert int(r["n_islands"]) == 144 and int(r["n_genomes"]) == 72 and int(r["n_clusters"]) == 24
    assert r["cluster_level"] == "GTDB species" and "t(23)" in r["note"]
    assert r["OR_per_SD_divergence"] < 1 and r["OR_ci_high"] < 1 and r["p_cluster_robust"] < 0.05
    t = svg_text(out / "fig_ms_02_detection_vs_divergence.svg")
    assert "OR per SD" in t and "24 GTDB species clusters" in t


def test_ea04_too_few_clusters_not_tested(tmp_path):
    """EA-04: with fewer host species than --min-clusters the divergence model is not tested and says why."""
    d = _divergence_data(tmp_path, n_species=6, per_species=4)
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--class-tsv", d["cls"], "--genome-table", d["gt"], "--meta", d["meta"], "--tree",
                            d["tree"], "--outdir", out, "--nperm", 199, "--nboot", 100])
    assert p.returncode == 3
    assert "6 host GTDB species cluster(s)" in p.stderr and "need >= 10" in p.stderr


def test_ea04_cluster_robust_se_matches_sandwich():
    """EA-04: the cluster-robust logistic SEs equal R sandwich::vcovCL(type = 'HC1', cadjust = TRUE)."""
    ref = pd.read_csv(os.path.join(R_REF, "reference.tsv"), sep="\t").set_index(["case", "quantity"])["value"]
    d = pd.read_csv(os.path.join(R_REF, "clustered_logit.tsv"), sep="\t")
    r = ms.cluster_logit(d, "y", ["x1", "x2"], "g")
    assert r["G"] == int(ref[("clustered_logit", "n_clusters")])
    for j, nm in enumerate(("intercept", "x1", "x2")):
        assert abs(r["beta"][j] - ref[("clustered_logit", f"coef_{nm}")]) < 1e-6
        assert abs(r["se"][j] / ref[("clustered_logit", f"se_HC1_{nm}")] - 1) < 1e-5


def test_ea04_nearest_source_distance():
    """EA-04: patristic distance to the nearest marked tip equals the brute-force minimum over the covariance matrix."""
    import island_phylo_signal as ps
    tree = ps.read_tree(os.path.join(R_REF, "tree2.nwk"))
    A = ms.tree_arrays(tree)
    C = ps.vcv(ps.tree_arrays(tree))
    mark = np.zeros(len(A["tips"]), dtype=bool)
    mark[[3, 17, 40]] = True
    d = ms.nearest_marked_distance(A, mark)
    diag = np.diag(C)
    P = diag[:, None] + diag[None, :] - 2 * C
    assert np.allclose(d, P[:, mark].min(axis=1), atol=1e-12)


# ------------------------------------------------------------------------------------------------ EA-05
def _mixed_phylum(order):
    rows, tax = [], []
    for i in range(40):
        rows.append(_isl(i, "R6 genomad_plasmid_no_module", int(i % 4 == 0), 0.9))
        tax.append(HALO.format(i) if i < 20 else
                   "d__Archaea;p__Halobacteriota;c__Methanosarcinia;o__Methanosarcinales;f__F;g__G;s__S%d" % i)
    cls = pd.DataFrame(rows)
    meta = pd.DataFrame({"accession": ["GB_" + a for a in cls["accession"]], "gtdb_taxonomy": tax, "gc_percentage": 50})
    if order == "reversed":
        cls, meta = cls.iloc[::-1], meta.iloc[::-1]
    return cls, meta


@pytest.mark.parametrize("order", ["forward", "reversed"])
def test_ea05_mixed_phylum_split_by_source_status(tmp_path, order):
    """EA-05: a phylum holding source-clade (Halobacteria) and other (Methanosarcinia) hosts is reported as two rows
    (phylum x source status), whatever the row order of the input."""
    cls, meta = _mixed_phylum(order)
    gt = pd.DataFrame({"genome": cls["accession"], "accession": cls["accession"], "status": "ok", "n_islands": 1})
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--class-tsv", write_tsv(cls, tmp_path / "c.tsv"), "--genome-table",
                            write_tsv(gt, tmp_path / "g.tsv"), "--meta", write_tsv(meta, tmp_path / "m.tsv"),
                            "--outdir", out, "--nperm", 199, "--nboot", 100])
    assert p.returncode == 0, p.stderr
    b = read_tsv(out / "detection_by_phylum.tsv")
    b = b[b["marker"] == "Rep/Par gene"].set_index("source_status")
    assert set(b["phylum"]) == {"Halobacteriota"}
    assert b.loc["source clade", "n_islands"] == 20 and b.loc["other", "n_islands"] == 20
    assert b.loc["source clade", "k"] == 5 and b.loc["other", "k"] == 5


def test_ea05_baseline_flag_depends_on_row_order(tmp_path):
    """EA-05 (baseline): the per-phylum source flag is taken from the first island, so the same data give
    is_source = 1 or 0 depending on row order."""
    flags = []
    for order in ("forward", "reversed"):
        cls, meta = _mixed_phylum(order)
        out = tmp_path / order
        p = run_script(SCRIPT, ["--class-tsv", write_tsv(cls, tmp_path / f"c_{order}.tsv"), "--meta",
                                write_tsv(meta, tmp_path / f"m_{order}.tsv"), "--outdir", out], baseline=True)
        assert p.returncode == 0
        b = read_tsv(out / "detection_by_phylum.tsv")
        flags.append(int(b.loc[b["metric"] == "maint", "is_source"].iloc[0]))
    assert flags == [1, 0]


def test_ea00_ea01_selftest_passes():
    """EA-00, EA-01: the self-test recovers a simulated detection gap between source-clade and other hosts, with a
    reference set that ignores the classifier's decision rule."""
    p = run_script(SCRIPT, ["--selftest"])
    assert p.returncode == 0 and "SELFTEST PASS" in p.stdout, p.stderr[-2000:]
    assert "reference set:" in p.stdout and "(any class)" in p.stdout and "FINDING" not in p.stdout
