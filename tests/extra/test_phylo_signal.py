"""Tests for bin/island_phylo_signal.py (findings EA-18 to EA-22) and validation of its statistics against R
(phytools::phylosig, caper::phylo.d, ape::vcv; reference values from tests/extra/r/make_reference.R)."""
import importlib.util
import os
import random

import dendropy
import numpy as np
import pandas as pd
import pytest
from scipy import stats as ss

from extra_testlib import (BASELINE, JUNE_COUNTS, R_REF, june_genome_table, read_tsv, run_script, write_tsv)
from mi_common import stats

import island_phylo_signal as ps

SCRIPT = "island_phylo_signal.py"


def _random_tree(labels, seed):
    taxa = dendropy.TaxonNamespace(list(labels))
    tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.3, taxon_namespace=taxa,
                                                      num_extant_tips=len(labels), rng=random.Random(seed))
    for e in tree.edges():
        if e.length is None:
            e.length = 0.0
    return tree


@pytest.fixture(scope="module")
def june_tree(tmp_path_factory):
    """A 73-tip tree labelled with the June genome ids (simulated topology, as in the audit)."""
    d = tmp_path_factory.mktemp("ps_june")
    gt = june_genome_table(d / "gt.tsv")
    tree = _random_tree(read_tsv(gt)["accession"], seed=3)
    tp = d / "tree.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    return {"gt": gt, "tree": str(tp), "dir": d}


@pytest.fixture(scope="module")
def june_run(june_tree):
    out = june_tree["dir"] / "out"
    p = run_script(SCRIPT, ["--tree", june_tree["tree"], "--genome-table", june_tree["gt"], "--counts", JUNE_COUNTS,
                            "--domain", "A", "--outdir", out, "--nperm", 499, "--nsim", 499])
    return {"p": p, "out": out}


def _baseline_module():
    spec = importlib.util.spec_from_file_location("baseline_phylo_signal",
                                                  os.path.join(BASELINE, "island_phylo_signal.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------------------------------------ EA-18
def test_ea18_tips_matched_by_genome_id(june_run):
    """EA-18: a host tree whose tips are the pipeline genome ids matches every analysed genome exactly, and the
    statistics are computed (the baseline matched 0 genomes and wrote an empty table with exit 0)."""
    p, out = june_run["p"], june_run["out"]
    assert p.returncode == 0, p.stderr
    rep = read_tsv(out / "tip_match_report.tsv")
    assert len(rep) == 73 and (rep["match_method"] == "exact").all()
    stt = read_tsv(out / "phylo_signal_stats.tsv")
    assert stt["p"].notna().sum() >= 3
    assert "73 of 73 analysed genomes matched a tip" in p.stderr


def test_ea18_baseline_matches_no_tip(june_tree, tmp_path):
    """EA-18 (baseline): tips are matched only through a GCA/GCF digit key, so the genome-id tree matches 0 genomes,
    'no traits with variance' is printed and phylo_signal_stats.tsv is empty, with exit 0."""
    p = run_script(SCRIPT, ["--tree", june_tree["tree"], "--counts", JUNE_COUNTS, "--outdir", tmp_path / "b"],
                   baseline=True)
    assert p.returncode == 0
    assert "matched island genomes 0" in p.stderr and "no traits with variance" in p.stdout
    assert os.path.getsize(tmp_path / "b" / "phylo_signal_stats.tsv") <= 1


def test_ea18_gtdb_and_assembly_accession_tips(tmp_path):
    """EA-18: tips labelled with GTDB accessions (RS_/GB_ prefix) or with the GCA/GCF twin of a genome's assembly
    accession are matched, and the method is reported per genome."""
    tree, gt, counts = ps.simulate(n=40, seed=2)
    names = {f"G{i:04d}": (f"GCF_{i:09d}.1" if i < 20 else f"GCA_{i:09d}.2_ASM_genomic") for i in range(40)}
    tips = {f"G{i:04d}": (f"RS_GCF_{i:09d}.1" if i < 20 else f"GB_GCF_{i:09d}.2") for i in range(40)}
    for lf in tree.leaf_node_iter():
        lf.taxon.label = tips[lf.taxon.label]
    gt["accession"] = gt["accession"].map(names)
    gt["genome"] = gt["accession"]
    counts["accession"] = counts["accession"].map(names)
    tp = tmp_path / "t.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--tree", tp, "--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--counts",
                            write_tsv(counts, tmp_path / "c.tsv"), "--outdir", out, "--nperm", 99, "--nsim", 99])
    assert p.returncode == 0, p.stderr
    rep = read_tsv(out / "tip_match_report.tsv").set_index("accession")
    assert (rep.loc[[names[f"G{i:04d}"] for i in range(20)], "match_method"] == "gtdb_prefix").all()
    assert (rep.loc[[names[f"G{i:04d}"] for i in range(20, 40)], "match_method"] == "assembly_accession").all()


def test_ea18_too_few_matches_is_an_error(june_tree, tmp_path):
    """EA-18: when fewer than --min-tip-match of the analysed genomes are in the tree the run stops with
    'N of M analysed genomes matched' and the unmatched ids (exit 1); a lower threshold proceeds with a warning."""
    gt = read_tsv(june_tree["gt"])
    ana = gt[gt["status"].isin(["ok", "no_islands"])]["accession"].tolist()
    tree = _random_tree(ana[:30], seed=4)
    tp = tmp_path / "t.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    p = run_script(SCRIPT, ["--tree", tp, "--genome-table", june_tree["gt"], "--outdir", tmp_path / "o1"])
    assert p.returncode == 1 and "30 of 73 analysed genomes matched" in p.stderr and ana[45] in p.stderr
    p = run_script(SCRIPT, ["--tree", tp, "--genome-table", june_tree["gt"], "--outdir", tmp_path / "o2",
                            "--min-tip-match", 0.4, "--nperm", 99, "--nsim", 99])
    assert p.returncode == 0, p.stderr
    assert "43 analysed genome(s) are not in the tree" in p.stderr      # 73 analysed, 30 tips


# ------------------------------------------------------------------------------------------------ EA-19
def test_ea19_zero_island_genomes_and_binary_traits(june_run):
    """EA-19: all analysed genomes enter (the 16 zero-island genomes included); carriage traits are tested with a
    binary-trait statistic (Fritz & Purvis D) and q_BH is the BH adjustment over every test in the table."""
    out = june_run["out"]
    tt = read_tsv(out / "per_tip_traits.tsv")
    assert len(tt) == 73 and int((tt["n_islands"] == 0).sum()) == 16
    stt = read_tsv(out / "phylo_signal_stats.tsv")
    d = stt[stt["statistic"] == "fritz_purvis_D"].set_index("trait")
    assert {"carries_any_island", "carries_plasmid", "carries_virus", "carries_other",
            "carries_phage_plasmid"} <= set(d.index)
    assert d.loc["carries_any_island", "n_present"] == 57 and d.loc["carries_any_island", "n_genomes"] == 73
    assert (d["trait_type"] == "binary").all()
    ok = stt["p"].notna()
    assert np.allclose(stt.loc[ok, "q_BH"], stats.bh(stt.loc[ok, "p"].values))


def test_ea19_d_separates_clade_and_random_traits():
    """EA-19: D is near 0 for a clade-structured carriage trait (significant against random permutations) and near
    1 for an independent one."""
    tree, gt, counts = ps.simulate(n=120, seed=8)
    A = ps.tree_arrays(tree)
    lab = A["labels"]
    c = counts.set_index("accession").loc[lab]
    clade = ps.fritz_purvis_d(A, c["plasmid"].to_numpy(float), nsim=999, rng=np.random.default_rng(1))
    rand = ps.fritz_purvis_d(A, c["virus"].to_numpy(float), nsim=999, rng=np.random.default_rng(2))
    assert clade["D"] < 0.5 and clade["p_random"] < 0.01
    assert rand["D"] > 0.6 and rand["p_random"] > 0.05


# ------------------------------------------------------------------------------------------------ EA-20
def _zero_length_pairs_tree():
    pairs = [f"(P{k}a:0.0,P{k}b:0.0):{0.2 + 0.05 * k}" for k in range(8)]
    nwk = (f"((({pairs[0]},{pairs[1]}):0.3,({pairs[2]},{pairs[3]}):0.25):0.5,"
           f"(({pairs[4]},{pairs[5]}):0.3,({pairs[6]},{pairs[7]}):0.35):0.5);")
    tree = dendropy.Tree.get(data=nwk, schema="newick", preserve_underscores=True)
    n_isl = {f"P{k}{s}": (1 if k < 4 else 0) + (1 if (s == "a" and k % 2 == 0) else 0) for k in range(8) for s in "ab"}
    return tree, n_isl


def test_ea20_identical_genomes_merged_k_not_set_by_ridge(tmp_path):
    """EA-20: on a 16-tip tree of zero-length sister pairs with a clade-level trait, identical genomes are merged
    (8 tips, mean trait) before K is computed without any ridge: K is the same for collapse tolerances from 1e-9 to
    1e-4, matches K of the explicitly collapsed tree, and is reported with lambda and the condition number."""
    tree, n_isl = _zero_length_pairs_tree()
    tp = tmp_path / "t.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    gt = pd.DataFrame({"genome": list(n_isl), "accession": list(n_isl), "n_islands": list(n_isl.values())})
    gt["status"] = np.where(gt["n_islands"] > 0, "ok", "no_islands")
    g = write_tsv(gt, tmp_path / "g.tsv")
    ks = []
    for tol in ("1e-9", "1e-6", "1e-4"):
        out = tmp_path / f"o{tol}"
        p = run_script(SCRIPT, ["--tree", tp, "--genome-table", g, "--outdir", out, "--min-tips", 8,
                                "--collapse-tol", tol, "--nperm", 99, "--nsim", 99])
        assert p.returncode == 0, p.stderr
        stt = read_tsv(out / "phylo_signal_stats.tsv").set_index("statistic")
        assert int(stt.loc["blomberg_K", "n_tips"]) == 8 and int(stt.loc["blomberg_K", "n_genomes"]) == 16
        assert np.isfinite(stt.loc["pagel_lambda", "estimate"])
        assert stt.loc["blomberg_K", "condition_number"] < 1e3
        ks.append(stt.loc["blomberg_K", "estimate"])
    assert max(ks) - min(ks) < 1e-12
    # explicit collapse: one tip per pair carrying the pair mean
    A = ps.tree_arrays(tree)
    C = ps.vcv(A)
    lab = A["labels"]
    reps = [i for i, l in enumerate(lab) if l.endswith("a")]
    Cc = C[np.ix_(reps, reps)]
    Cc = Cc - Cc[~np.eye(len(reps), dtype=bool)].min()
    xm = np.array([(np.log1p(n_isl[lab[i]]) + np.log1p(n_isl[lab[i][:-1] + "b"])) / 2 for i in reps])
    K, _ = ps.blomberg_k(Cc, xm, nperm=9)
    assert abs(K - ks[0]) < 1e-10 and K > 1.0


def test_ea20_baseline_k_set_by_ridge():
    """EA-20 (baseline): the same tree and trait give K ~ 5e-6, an amount set by the 1e-6 ridge, not by the data."""
    tree, n_isl = _zero_length_pairs_tree()
    base = _baseline_module()
    C, labels = base.vcv_from_tree(tree)
    x = np.log1p(np.array([n_isl[l] for l in labels], float))
    K, _ = base.blombergK(C, x, nperm=9)
    assert K < 1e-4


# ------------------------------------------------------------------------------------------------ EA-21
def test_ea21_tree_pruned_before_covariance(tmp_path, monkeypatch):
    """EA-21: on a 3000-tip tree with 40 analysed genomes, the covariance matrix is built for the 40 matched tips of
    the pruned tree only."""
    labels = [f"T{i:05d}" for i in range(3000)]
    tree = _random_tree(labels, seed=5)
    keep = labels[::75]
    gt = pd.DataFrame({"genome": keep, "accession": keep, "status": "ok",
                       "n_islands": np.random.default_rng(0).integers(0, 4, len(keep))})
    gt.loc[gt["n_islands"] == 0, "status"] = "no_islands"
    tp = tmp_path / "t.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    seen = []
    real = ps.vcv

    def spy(A):
        seen.append(len(A["tips"]))
        return real(A)

    monkeypatch.setattr(ps, "vcv", spy)
    args = ps.build_parser().parse_args(["--tree", str(tp), "--genome-table", write_tsv(gt, tmp_path / "g.tsv"),
                                         "--outdir", str(tmp_path / "o"), "--nperm", "99", "--nsim", "99"])
    ps.run(args)
    assert seen == [40]


def test_ea21_pruned_covariance_matches_ape():
    """EA-21: the covariance matrix of a pruned tree equals ape::vcv(drop.tip(tree, ...)), i.e. depths are measured
    from the root of the pruned tree (the stem above it is ignored)."""
    tree = ps.read_tree(os.path.join(R_REF, "tree1.nwk"))
    drop = set(open(os.path.join(R_REF, "tree1_dropped_tips.txt")).read().split())
    tree.retain_taxa_with_labels({lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label not in drop})
    A = ps.tree_arrays(tree)
    C = ps.vcv(A)
    Cr = pd.read_csv(os.path.join(R_REF, "vcv_tree1_pruned.tsv"), sep="\t").set_index("tip")
    assert np.allclose(C, Cr.loc[A["labels"], A["labels"]].to_numpy(), atol=1e-12)


# ------------------------------------------------------------------------------------------------ EA-22
def test_ea22_lambda_boundary_mixture_and_meta_deprecated(june_tree, tmp_path):
    """EA-22: the lambda LR test refers the statistic to the 50:50 mixture of chi2(0) and chi2(1)
    (P = 0.5 * P(chi2_1 >= LR)); --meta, never read by the analysis, is accepted with a deprecation warning."""
    meta = write_tsv(pd.DataFrame({"accession": ["x"], "genome_size": [1]}), tmp_path / "m.tsv")
    out = tmp_path / "o"
    p = run_script(SCRIPT, ["--tree", june_tree["tree"], "--genome-table", june_tree["gt"], "--counts", JUNE_COUNTS,
                            "--meta", meta, "--outdir", out, "--nperm", 99, "--nsim", 99])
    assert p.returncode == 0, p.stderr
    assert "--meta is deprecated" in p.stderr
    tree, gt, counts = ps.simulate(n=60, seed=1)
    A = ps.tree_arrays(tree)
    C = ps.vcv(A)
    y = np.log1p(gt.set_index("accession").loc[A["labels"], "n_islands"].to_numpy(float))
    lam, ll1, ll0, lr, pl = ps.pagel_lambda(C, y)
    assert lr > 0 and abs(pl - 0.5 * ss.chi2.sf(lr, 1)) < 1e-15


# ------------------------------------------------------------------------------------------------ R validation
REF = None


def _ref():
    global REF
    if REF is None:
        REF = pd.read_csv(os.path.join(R_REF, "reference.tsv"), sep="\t").set_index(["case", "quantity"])["value"]
    return REF


def _tree_and_traits(k):
    tree = ps.read_tree(os.path.join(R_REF, f"tree{k}.nwk"))
    A = ps.tree_arrays(tree)
    tr = pd.read_csv(os.path.join(R_REF, f"traits{k}.tsv"), sep="\t").set_index("tip").loc[A["labels"]]
    return A, tr


@pytest.mark.parametrize("k", [1, 2, 3])
def test_ea20_ea22_k_and_lambda_match_phytools(k):
    """EA-20, EA-22: Blomberg's K equals phytools::phylosig(method='K'); Pagel's lambda reaches at least phytools'
    maximum likelihood (lambda within 1e-3; phytools' optimiser can stop short of the boundary lambda = 1), logL at
    lambda = 0 is identical, and the mixture P is exactly half phytools' chi2(1) P (trees 1-3, tree 3 with
    polytomies)."""
    A, tr = _tree_and_traits(k)
    C = ps.vcv(A)
    x = tr["x"].to_numpy()
    case = f"tree{k}"
    K, _ = ps.blomberg_k(C, x, nperm=9)
    assert abs(K - _ref()[(case, "blomberg_K")]) < 1e-9
    lam, ll1, ll0, lr, p = ps.pagel_lambda(C, x)
    assert abs(lam - _ref()[(case, "pagel_lambda")]) < 1e-3
    assert ll1 >= _ref()[(case, "pagel_logL")] - 1e-6
    assert abs(ll0 - _ref()[(case, "pagel_logL0")]) < 1e-8
    p_r = ss.chi2.sf(2 * (_ref()[(case, "pagel_logL")] - _ref()[(case, "pagel_logL0")]), 1)
    assert abs(p_r - _ref()[(case, "pagel_P_chi2_1")]) < 1e-9
    if k != 2:   # tree 2: phytools stops at lambda 0.99993 (lower logL), so the statistics differ slightly
        assert abs(2 * p - _ref()[(case, "pagel_P_chi2_1")]) < 1e-6


@pytest.mark.parametrize("k", [1, 2, 3])
@pytest.mark.parametrize("trait", ["b1", "b2"])
def test_ea19_fritz_purvis_d_matches_caper(k, trait):
    """EA-19: the observed sum of sister-clade differences equals caper::phylo.d exactly (including polytomies,
    tree 3); the random/Brownian means and D agree within Monte Carlo error (20000 replicates in R, 4000 here)."""
    A, tr = _tree_and_traits(k)
    r = ps.fritz_purvis_d(A, tr[trait].to_numpy(float), nsim=4000, rng=np.random.default_rng(k))
    case = f"tree{k}"
    assert abs(r["obs"] - _ref()[(case, f"D_{trait}_obs")]) < 1e-8
    for q, tol in (("mean_random", 0.03), ("mean_brownian", 0.03)):
        ref = _ref()[(case, f"D_{trait}_{q}")]
        assert abs(r[q] - ref) / ref < tol, (q, r[q], ref)
    assert abs(r["D"] - _ref()[(case, f"D_{trait}")]) < 0.08


# ------------------------------------------------------------------------------------------------ gates
def test_ea18_not_applicable_below_min_tips(tmp_path):
    """EA-18: fewer matched genomes than --min-tips is NOT_APPLICABLE (exit 3) with the reason on stderr."""
    tree, gt, counts = ps.simulate(n=8, seed=0)
    tp = tmp_path / "t.nwk"
    tree.write(path=str(tp), schema="newick", suppress_rooting=True)
    p = run_script(SCRIPT, ["--tree", tp, "--genome-table", write_tsv(gt, tmp_path / "g.tsv"), "--outdir",
                            tmp_path / "o"])
    assert p.returncode == 3 and "NOT_APPLICABLE:" in p.stderr


def test_ea19_selftest_passes():
    """EA-19, EA-22: the self-test detects signal in a clade trait and a Brownian count, and none in an i.i.d.
    trait."""
    p = run_script(SCRIPT, ["--selftest"])
    assert p.returncode == 0 and "SELFTEST PASS" in p.stdout, p.stderr[-2000:]
    import re
    assert re.search(r"analysed genomes in the tree \((\d+) without islands\)", p.stdout)   # zeros included
    for trait in ("carries_any_island", "carries_plasmid", "carries_virus"):              # binary traits: D
        assert re.search(rf"{trait}\s+fritz_purvis_D\s", p.stdout), p.stdout[-2000:]
