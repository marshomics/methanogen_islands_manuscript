"""Realistic GTDB ar53 run of the four extra analyses (needs the GTDB files on morty; skipped elsewhere).

Run on morty with:  MI_ON_MORTY=1 python -m pytest tests/extra/test_gtdb_realistic.py
(or point MI_GTDB_META / MI_GTDB_TREE at copies of ar53_metadata.tsv and ar53.tree).
"""
import os

import pytest

from gtdb_realistic import realistic

GTDB_DIR = "/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db"
META = os.environ.get("MI_GTDB_META", os.path.join(GTDB_DIR, "ar53_metadata.tsv"))
TREE = os.environ.get("MI_GTDB_TREE", os.path.join(GTDB_DIR, "ar53.tree"))


@pytest.mark.morty
@pytest.mark.slow
@pytest.mark.skipif(not (os.path.exists(META) and os.path.exists(TREE)), reason="GTDB ar53 metadata/tree not found")
def test_ea02_ea03_ea04_ea06_ea18_ea21_gtdb_ar53_end_to_end(tmp_path):
    """EA-02, EA-03, EA-04, EA-06, EA-18, EA-21: on the real GTDB ar53 metadata (CRLF) and tree (10,122 tips, quoted
    taxonomy labels), 300 sampled hosts are joined by GTDB prefix and by assembly-accession twin, the tree is pruned
    before any matrix is built, the source-clade contrast and the cluster-robust divergence model recover the
    simulated detection decline, and every script exits 0."""
    res = realistic(META, TREE, str(tmp_path))
    for k in ("island_marker_sensitivity", "island_phylo_signal", "island_genome_ecology", "island_mge_cooccurrence"):
        assert res[k]["exit"] == 0, (k, res[k]["stderr_tail"])
    ms = res["island_marker_sensitivity"]
    assert set(ms["meta_match_methods"]) == {"gtdb_prefix", "assembly_accession"}
    assert ms["source_vs_other_reppar"]["p_perm_genomes"] < 0.05
    assert ms["divergence_reppar"]["OR_ci_high"] < 1 and ms["divergence_reppar"]["n_clusters"] >= 10
    ps = res["island_phylo_signal"]
    assert ps["tip_match_methods"] == {"gtdb_prefix": 200, "assembly_accession": 100}
    assert all(s["n_tips"] <= 300 for s in ps["stats"])
