"""Tests for bin/island_phylo.py (CS-27, CS-28, CS-29)."""
import os

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()


def tsv(p):
    return pd.read_csv(p, sep="\t")


def write_inputs(tmp_path, newick, fam_rows, accs, wani=None):
    (tmp_path / "tree.nwk").write_text(newick)
    pa = pd.DataFrame({"family_id": list(fam_rows), **{a: [fam_rows[f][i] for f in fam_rows] for i, a in enumerate(accs)}})
    pa.to_csv(tmp_path / "fam.tsv", sep="\t", index=False)
    if wani is not None:
        wani.to_csv(tmp_path / "wani.tsv", sep="\t", index=False)


def run_phylo(impl, tmp_path, extra=()):
    script = J.script_for(impl, "island_phylo.py", tmp_path)
    args = ["--tree", tmp_path / "tree.nwk", "--family-matrix", tmp_path / "fam.tsv", "--outdir", tmp_path / "out"]
    if (tmp_path / "wani.tsv").exists():
        args += ["--within-family-ani", tmp_path / "wani.tsv"]
    p = J.run(script, args + list(extra))
    assert p.returncode == 0, p.stderr[-2000:]
    return tsv(tmp_path / "out" / "family_gain_loss.tsv"), p


@pytest.mark.parametrize("impl", IMPL)
def test_polytomy_change_counts_are_consistent(impl, tmp_path):
    """CS-28: on the star tree (A,B,C,D) with A and B carrying the family, the minimum number of changes is 2 and
    the reconstruction has gains + losses = 2 (the baseline: fitch_min_changes 1 but 2 gains)."""
    write_inputs(tmp_path, "(A:1,B:1,C:1,D:1);", {"fam_1": [1, 1, 0, 0]}, ["A", "B", "C", "D"])
    gl, _p = run_phylo(impl, tmp_path)
    r = gl.iloc[0]
    gains = r["gains"] if "gains" in gl.columns else r["fitch_gains"]
    losses = r["losses"] if "losses" in gl.columns else r["fitch_losses"]
    changes = r["min_changes"] if "min_changes" in gl.columns else r["fitch_min_changes"]
    assert changes == 2 and gains + losses == changes


def test_sankoff_matches_brute_force_on_random_trees():
    """CS-28: Sankoff parsimony equals the exhaustive minimum over internal-node states on random multifurcating
    trees, for both root-state modes."""
    import itertools
    import island_phylo as ip
    rng = np.random.default_rng(0)
    for rep in range(30):
        tips = ["t%d" % i for i in range(6)]
        rng.shuffle(tips)
        # random multifurcating topology: group tips into clades of random size
        k = int(rng.integers(2, 4))
        cuts = sorted(rng.choice(range(1, 6), k - 1, replace=False))
        parts = np.split(np.array(tips), cuts)
        nwk = "(" + ",".join("(" + ",".join(p) + ")" if len(p) > 1 else p[0] for p in parts) + ");"
        tree = ip.read_tree(nwk, is_text=True)
        states = {t: int(rng.random() < 0.5) for t in tips}
        internals = [n for n in tree.preorder_node_iter() if not n.is_leaf()]
        best = {"free": 99, "absent": 99}
        for assign in itertools.product([0, 1], repeat=len(internals)):
            st = {id(n): a for n, a in zip(internals, assign)}
            for lf in tree.leaf_node_iter():
                st[id(lf)] = states[lf.taxon.label]
            c = sum(st[id(n)] != st[id(n.parent_node)] for n in tree.preorder_node_iter() if n.parent_node is not None)
            best["free"] = min(best["free"], c)
            best["absent"] = min(best["absent"], c + st[id(tree.seed_node)])
        for mode in ("free", "absent"):
            r = ip.sankoff(tree, states, mode)
            assert r["min_changes"] == best[mode], (nwk, states, mode, r, best)
            assert r["gains"] + r["losses"] == r["min_changes"]


def test_root_is_reported_and_can_be_set(tmp_path):
    """CS-28: a basal polytomy (unrooted ML tree) is reported; --root midpoint / outgroup:<tip> root explicitly
    and phylo_info.tsv records the root used."""
    write_inputs(tmp_path, "((A:1,B:1):1,C:3,(D:1,E:1):1);", {"fam_1": [1, 1, 0, 1, 0]}, list("ABCDE"))
    _gl, p = run_phylo("fixed", tmp_path)
    assert "basal polytomy" in p.stderr
    info = dict(tsv(tmp_path / "out" / "phylo_info.tsv").drop_duplicates("key").values)
    assert info["root"] == "as given" and int(info["root_children"]) == 3
    _gl, p = run_phylo("fixed", tmp_path, ["--root", "outgroup:C"])
    info = dict(tsv(tmp_path / "out" / "phylo_info.tsv").drop_duplicates("key").values)
    assert info["root"] == "outgroup C" and int(info["root_children"]) == 2 and "basal polytomy" not in p.stderr
    _gl, _p = run_phylo("fixed", tmp_path, ["--root", "midpoint"])
    info = dict(tsv(tmp_path / "out" / "phylo_info.tsv").drop_duplicates("key").values)
    assert info["root"] == "midpoint"


@pytest.mark.parametrize("impl", IMPL)
def test_singletons_and_zero_gain_families_are_not_vertical(impl, tmp_path):
    """CS-27: a one-genome family is a terminal (strain-specific) acquisition, not a 'single vertical
    acquisition'; vertical/horizontal labels need >= 2 carriers."""
    write_inputs(tmp_path, "((A:1,B:1):1,(C:1,(D:1,E:1):1):1);", {"fam_1": [0, 0, 1, 0, 0], "fam_2": [1, 1, 0, 0, 0]},
                 list("ABCDE"))
    gl, _p = run_phylo(impl, tmp_path)
    lab = dict(zip(gl["family_id"], gl["interpretation"]))
    assert lab["fam_1"].startswith("singleton") and "vertical" not in lab["fam_1"]
    assert lab["fam_2"] == "single gain, carriers form a clade"


def test_root_state_is_enforced_or_free_and_zero_gains_are_counted(tmp_path):
    """CS-27: with --root-state absent a family in every genome costs one stem gain; with --root-state free it is
    'ancestral' with 0 gains, and the gains histogram includes 0."""
    import island_phylo as ip
    write_inputs(tmp_path, "((A:1,B:1):1,(C:1,(D:1,E:1):1):1);", {"fam_1": [1, 1, 1, 1, 1]}, list("ABCDE"))
    gl, _p = run_phylo("fixed", tmp_path)
    r = gl.iloc[0]
    assert (r["gains"], r["losses"], r["stem_gain"], r["root_state_mode"]) == (1, 0, "yes", "absent")
    gl, _p = run_phylo("fixed", tmp_path, ["--root-state", "free"])
    r = gl.iloc[0]
    assert r["gains"] == 0 and r["interpretation"].startswith("ancestral")
    edges = ip.gains_hist_bins(pd.Series([0, 0, 2]))
    assert edges[0] < 0 < edges[1] and len(edges) == 4


def _wani(fam, members, ani):
    rows = []
    for (a, b), v in ani.items():
        rows.append({"island_uid_a": a + "__i", "island_uid_b": b + "__i", "accession_a": a, "accession_b": b,
                     "island_id_a": "i", "island_id_b": "i", "ANI": v, "af_a": 90, "af_b": 90, "align_frac": 90,
                     "skani_reported": "yes" if v == v else "no", "passes_edge_rule": "yes", "family_id": fam,
                     # legacy columns so the baseline can read the same table
                     "island_a": "i", "island_b": "i"})
    return pd.DataFrame(rows)


@pytest.mark.parametrize("impl", IMPL)
def test_codivergence_does_not_impute_and_is_one_sided(impl, tmp_path):
    """CS-29: a family with a carrier pair lacking an ANI is not tested (no imputation with the maximum); the
    test is one-sided and a non-significant result is 'inconclusive', never 'horizontal'."""
    accs = list("ABCDEF")
    nwk = "(((A:1,B:1):1,C:2):1,((D:1,E:1):1,F:2):1);"
    full = {}
    for i in range(6):
        for j in range(i + 1, 6):
            full[(accs[i], accs[j])] = 98.0 + 0.1 * ((i * 7 + j * 3) % 5)
    gap = dict(full)
    gap[("A", "F")] = float("nan")
    w = pd.concat([_wani("fam_1", accs, full), _wani("fam_2", accs, gap)])
    write_inputs(tmp_path, nwk, {"fam_1": [1] * 6, "fam_2": [1] * 6}, accs, w)
    _gl, _p = run_phylo(impl, tmp_path)
    cd = tsv(tmp_path / "out" / "cophylogeny_codivergence.tsv").set_index("family_id")
    assert "fam_2" in cd.index and "not imputed" in cd.loc["fam_2", "interpretation"]
    assert cd.loc["fam_1", "alternative"].startswith("greater")
    assert not cd["interpretation"].str.contains("horizontal").any()
    assert cd.loc["fam_1", "min_attainable_p"] == pytest.approx(1 / 720, rel=1e-6) or cd.loc["fam_1", "permutations"] < 720


def test_small_families_are_labelled_underpowered(tmp_path):
    """CS-29: with 4 carriers there are only 24 permutations (p >= 0.042): a non-significant family is labelled
    inconclusive with its minimum attainable p."""
    accs = list("ABCD")
    ani = {("A", "B"): 99.0, ("A", "C"): 97.0, ("A", "D"): 96.0, ("B", "C"): 97.5, ("B", "D"): 96.5, ("C", "D"): 98.0}
    write_inputs(tmp_path, "((A:1,B:1):1,(C:1,D:1):1);", {"fam_1": [1, 1, 1, 1]}, accs, _wani("fam_1", accs, ani))
    _gl, _p = run_phylo("fixed", tmp_path, ["--alpha", "0.01"])
    cd = tsv(tmp_path / "out" / "cophylogeny_codivergence.tsv").iloc[0]
    assert cd["min_attainable_p"] == pytest.approx(1 / 24) and "underpowered" in cd["interpretation"]


def test_unanalysed_tips_are_pruned_and_island_free_genomes_kept(tmp_path):
    """CS-27: tips that are not analysed genomes are pruned; analysed genomes without islands are absences."""
    write_inputs(tmp_path, "((A:1,B:1):1,(C:1,(D:1,X:1):1):1);", {"fam_1": [1, 1, 0]}, list("ABC"))
    pd.DataFrame({"accession": list("ABCD"), "status": ["ok", "ok", "ok", "no_islands"], "n_islands": [1, 1, 1, 0]}).to_csv(
        tmp_path / "gt.tsv", sep="\t", index=False)
    gl, p = run_phylo("fixed", tmp_path, ["--genome-table", tmp_path / "gt.tsv"])
    assert int(gl.iloc[0]["n_tips"]) == 4 and "pruned" in p.stderr and "X" in p.stderr
