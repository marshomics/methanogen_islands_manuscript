"""tools/tier_validation.py selection of a confirmation set: disjoint from the earlier set (decoy windows FLANK bp
apart from its windows and from every island call; viruses of the earlier set excluded, the same Virus-Host DB
download reused)."""
import os
import random
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import tier_validation as tv  # noqa: E402


def run_dir(tmp_path):
    rd = tmp_path / "run"
    for g in ("G1", "G2"):
        d = rd / "per_genome" / g
        d.mkdir(parents=True)
        (d / "genome.fa").write_text(">%s_c1\n%s\n" % (g, "ACGT" * 50000))      # 200 kb contig
    (rd / "results").mkdir()
    pd.DataFrame([dict(accession="G1", replicon="G1_c1", start=50000, end=60000, length_bp=10001, qc_pass="1",
                       coord="G1_c1/50000-60000"),
                  dict(accession="G2", replicon="G2_c1", start=10000, end=13000, length_bp=3001, qc_pass="1",
                       coord="G2_c1/10000-13000")]).to_csv(rd / "results" / "island_calls.tsv", sep="\t", index=False)
    return str(rd)


def apart(a, b, flank):
    return a["genome"] != b["genome"] or a["end"] + flank < b["start"] or b["end"] + flank < a["start"]


def test_confirmation_decoys_are_disjoint(tmp_path, monkeypatch):
    monkeypatch.setattr(tv, "N_DECOYS", 12)
    rd = run_dir(tmp_path)
    first, _ = tv.select_decoys(rd, random.Random(1))
    second, _ = tv.select_decoys(rd, random.Random(1 + tv.CONFIRM_SEED_OFFSET), first, "VC")
    assert len(second) == 12 and all(e.startswith("VC") for e in second["element"])
    island = [dict(genome="G1", start=50000, end=60000), dict(genome="G2", start=10000, end=13000)]
    for b in second.to_dict("records"):
        assert all(apart(a, b, tv.FLANK) for a in first.to_dict("records"))
        assert all(apart(i, b, tv.FLANK) for i in island)


def test_confirmation_viruses_exclude_the_first_set_and_reuse_the_download(tmp_path):
    rows = []
    for i in range(14):
        rows.append({"virus name": "v%d" % i, "refseq id": "NC_%06d" % i, "host name": "h",
                     "virus lineage": "Viruses; Duplodnaviria; Fam%sviridae" % ("A" if i < 12 else "B"),
                     "host lineage": "cellular organisms; Archaea; Methanobacteriota; Methanobacteria"})
    vh = tmp_path / "vhdb.tsv"
    pd.DataFrame(rows).to_csv(vh, sep="\t", index=False)
    w1, w2 = tmp_path / "w1", tmp_path / "w2"
    w1.mkdir(); w2.mkdir()
    first, i1 = tv.select_viruses(str(w1), random.Random(3), vhdb=str(vh))
    assert len(first) == 10 + 2                                         # PER_FAMILY 10 of FamA, both FamB
    second, i2 = tv.select_viruses(str(w2), random.Random(3 + 2 + tv.CONFIRM_SEED_OFFSET),
                                   frozenset(first["element"]), str(vh))
    assert set(second["element"]).isdisjoint(first["element"]) and len(second) == 2
    assert i2["virushostdb_sha256"] == i1["virushostdb_sha256"] and i2["downloaded_utc"].startswith("reused")
