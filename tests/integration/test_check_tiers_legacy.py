"""check_tiers' legacy comparison starts both classifiers from the harvested calls table without the tier columns a
tiered run wrote into it (otherwise the old classifier passes the run's tier values through)."""
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_tiers as ct  # noqa: E402


def test_strip_columns_drops_the_tier_columns_by_name(tmp_path):
    src, dst = tmp_path / "calls.tsv", tmp_path / "stripped.tsv"
    src.write_text("island_uid\tmge_class\tmge_category\tlength_bp\tmge_tier\nA|1\tvirus\tprovirus\t10\t1\n"
                   "B|2\tother\tunclassified\t20\t\n")
    ct._strip_columns(str(src), str(dst), ct.CALLS_NEW)
    assert dst.read_text() == "island_uid\tmge_class\tlength_bp\nA|1\tvirus\t10\nB|2\tother\t20\n"
    src.write_text("island_uid\tmge_class\nA|1\tvirus\n")                  # a pre-tier table is copied unchanged
    ct._strip_columns(str(src), str(dst), ct.CALLS_NEW)
    assert dst.read_text() == src.read_text()


def test_archaeal_args_follow_the_harvest(tmp_path):
    assert ct._archaeal_args(str(tmp_path)) == []
    a = tmp_path / "results" / "archaeal_replication"
    s = tmp_path / "results" / "replication_arcogs_search"
    a.mkdir(parents=True); s.mkdir(parents=True)
    (a / "archrep_manifest.tsv").write_text("key\tvalue\n")
    (s / "replication_arcog_hits.tsv").write_text("gene_id\n")
    assert ct._archaeal_args(str(tmp_path)) == ["--archrep-dir", str(a), "--arcog-hits",
                                                str(s / "replication_arcog_hits.tsv")]
