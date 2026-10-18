"""Unit tests for bin/mi_common keys, io, match and status (contract sections 1-4 and 6)."""
import os
import subprocess
import sys

import pandas as pd
import pytest

from mi_common import io as mio
from mi_common import keys, match, status


# ----------------------------------------------------------------------------------------- keys

def test_island_uid_roundtrip_and_validation():
    """CS-00: the island key includes the genome; malformed parts are rejected."""
    uid = keys.island_uid("G0010_i1", "NoNick.7.K")
    assert uid == "G0010_i1__NoNick.7.K"
    assert keys.split_uid(uid) == ("G0010_i1", "NoNick.7.K")
    for acc, iid in (("", "x"), ("a__b", "x"), ("a", "x__y"), ("a|b", "x")):
        with pytest.raises(ValueError):
            keys.island_uid(acc, iid)


def test_same_island_id_in_two_genomes_gives_two_keys():
    """CS-00: NoNick.23.S in CFT073 and in 536 are different islands."""
    df = pd.DataFrame({"accession": ["CFT073", "E536"], "island_id": ["NoNick.23.S", "NoNick.23.S"]})
    out = keys.add_uid(df)
    keys.assert_unique(out["island_uid"], "island_uid")
    with pytest.raises(keys.DuplicateKeyError):
        keys.assert_unique(out["island_id"], "island_id")


def test_add_uid_detects_inconsistent_existing_column():
    df = pd.DataFrame({"accession": ["A"], "island_id": ["i1"], "island_uid": ["B__i1"]})
    with pytest.raises(ValueError):
        keys.add_uid(df)


def test_sanitize_nickname_matches_shell_rule():
    """CC-05: no dots in nicknames (resolve3 truncates at the first dot); same rule as the shell form."""
    gid = "GCF_000005845.2_ASM584v2"
    assert keys.sanitize_nickname(gid) == "GCF_000005845_2_ASM584v2"
    shell = subprocess.run(["bash", "-c", 'gid="$1"; echo "${gid//[^A-Za-z0-9_]/_}"', "_", gid],
                           capture_output=True, text=True).stdout.strip()
    assert shell == keys.sanitize_nickname(gid)


# ----------------------------------------------------------------------------------------- io

@pytest.mark.parametrize("raw,exp", [
    ("/data/x/G0010_i1.fna", "G0010_i1"), ("G0010_i1.fasta.gz", "G0010_i1"), ("G0010_i1.fasta", "G0010_i1"),
    ("GCF_000005845.2_ASM584v2.fna.gz", "GCF_000005845.2_ASM584v2"), (" G0023_i2\r", "G0023_i2"),
    ("G0262_i1b.gff", "G0262_i1b"), ("GCF_000005845.2", "GCF_000005845.2")])
def test_norm_acc(raw, exp):
    """CC-09: '.fasta' (and .gz) suffixes are removed like '.fna'; version suffixes are kept."""
    assert mio.norm_acc(raw) == exp


def test_read_tsv_strips_crlf(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_bytes(b"accession\tspecies\r\nG1\tsmithii\r\nG2\tintestini\r\n")
    df = mio.read_tsv(p)
    assert list(df.columns) == ["accession", "species"] and list(df["species"]) == ["smithii", "intestini"]


def _meta(tmp_path, rows, header="accession\tspecies\tlocation"):
    p = tmp_path / "meta.tsv"
    p.write_text(header + "\n" + "\n".join(rows) + "\n")
    return p


def test_load_metadata_fails_on_missing_genomes_unless_allowed(tmp_path):
    """L08: genomes missing from the metadata are reported and stop the run unless explicitly allowed."""
    p = _meta(tmp_path, ["G1\tsmithii\tgabon", "G2\tintestini\tgabon", "G9\tsmithii\tvietnam"])
    with pytest.raises(mio.MetadataJoinError, match="G3"):
        mio.load_metadata(p, universe=["G1", "G2", "G3"])
    rep_path = tmp_path / "join.tsv"
    df, rep = mio.load_metadata(p, universe=["G1", "G2", "G3"], allow_missing=True, report_path=rep_path)
    assert sorted(df["accession"]) == ["G1", "G2"] and rep.missing == ["G3"] and rep.extra == ["G9"]
    jr = mio.read_tsv(rep_path)
    assert set(jr.loc[jr.used == "no", "accession"]) == {"G3", "G9"}


def test_load_metadata_rejects_empty_and_duplicate_keys(tmp_path):
    """EA-06/EA-12: rows without a key must not collapse into one row that pandas joins onto everything."""
    with pytest.raises(mio.MetadataJoinError, match="empty"):
        mio.load_metadata(_meta(tmp_path, ["\tsmithii\tgabon", "G2\tsmithii\tgabon"]))
    with pytest.raises(mio.MetadataJoinError, match="duplicated"):
        mio.load_metadata(_meta(tmp_path, ["G1\tsmithii\tgabon", "G1.fna\tsmithii\tgabon"]))


def test_numeric_columns_are_not_grouping_factors(tmp_path):
    """DC-08: genome_size, gc and cds are covariates."""
    df = pd.DataFrame({"accession": ["a", "b"], "species": ["x", "y"], "genome_size": ["1859729", "2001000"],
                       "gc": ["31.1", "30.9"], "cds": ["1735", ""]})
    assert set(mio.numeric_columns(df)) == {"genome_size", "gc", "cds"}


def test_genome_table_statuses_and_universe(tmp_path):
    """L01/L02: zero-island genomes are analysed (status no_islands); failed/not_run are excluded and reported."""
    p = tmp_path / "summary.tsv"
    p.write_text("genome\taccession\tstatus\tn_islands\n"
                 "a\tG1\tok\t3\nb\tG2\tno_islands\t0\nc\tG3\tfailed\t0\nd\tG4\tnot_run\t0\n")
    df = mio.load_genome_table(p)
    uni = mio.analysed_genomes(df)
    assert list(uni["accession"]) == ["G1", "G2"] and list(uni["n_islands"]) == [3, 0]
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text("genome\taccession\tstatus\tn_islands\na\tG1\tMISSING_islesFinal\t0\n")
    with pytest.raises(ValueError, match="MISSING_islesFinal"):
        mio.load_genome_table(legacy)


def test_write_tsv_atomic_leaves_no_partial_file(tmp_path):
    p = tmp_path / "out.tsv"
    mio.write_tsv_atomic(pd.DataFrame({"a": [1, 2]}), p)
    assert p.read_text() == "a\n1\n2\n"
    assert not [f for f in os.listdir(tmp_path) if f.startswith(".tmp_")]


# ----------------------------------------------------------------------------------------- match

PANEL = match.Panel({
    "rep": {"accessions": ["PF01446", "PF01719", "PF01051", "PF02486", "PF06970"],
            "terms": ["repA", "replication initiator protein", "plasmid replication protein"],
            "exclude": ["repair", "replication factor A"]},
    "par": {"accessions": ["PF03796"], "terms": ["ParA", "ParM"], "exclude": ["chromosome partition"]},
    "hydrogenase": {"terms": ["hydrogenase", "[NiFe] hydrogenase"], "exclude": ["dehydrogenase"]},
})


def test_no_substring_matches_negative_controls():
    """MC-00/DC-22/CC-12: Rad3 helicase, RPA, dehydrogenases and SMC must not be tagged."""
    errs = match.check_controls(
        PANEL,
        must_match={"rep": ["RepA replication protein", "Replication initiator protein A", "Rep_3 (PF01051.22)"],
                    "hydrogenase": ["[NiFe] hydrogenase large subunit", "Ech hydrogenase subunit A"]},
        must_not_match={"rep": ["DNA repair helicase (rad3)", "Replication factor A (RPA)", "repair protein RadA"],
                        "hydrogenase": ["UDP-glucose 6-dehydrogenase AglM", "L-rhamnose 1-dehydrogenase"],
                        "par": ["Chromosome partition protein Smc", "Paraquat-inducible protein"]})
    assert errs == []


def test_accessions_extraction_strips_versions():
    assert match.accessions("PF10923;COG1474;TIGR02928;K04800") == {"PF10923", "COG1474", "TIGR02928", "K04800"}
    assert match.accessions("Pfam:PF01051.22 arCOG00467") == {"PF01051", "arCOG00467"}
    assert match.accessions("PF0105 xPF01051") == set()


def test_accession_hits_are_not_vetoed_by_exclusion_terms():
    assert "rep" in PANEL.tag("DNA repair-like protein", accession_text="PF01051")
    assert PANEL.explain("x", accession_text="PF01051.22")["rep"] == "accession:PF01051"


def test_separators_are_interchangeable_in_terms():
    p = match.Panel({"ta": {"terms": ["toxin antitoxin"]}})
    assert p.tag("Type II toxin-antitoxin system") == {"ta"} and p.tag("toxin/antitoxin") == {"ta"}


# ----------------------------------------------------------------------------------------- status

def _run(code):
    prog = ("import sys; sys.path.insert(0, %r); from mi_common import status\n" % os.path.join(
        os.path.dirname(__file__), "..", "..", "bin")) + code
    return subprocess.run([sys.executable, "-c", prog], capture_output=True, text=True)


def test_run_main_exit_codes():
    r = _run("def m():\n raise status.NotApplicable('archaeal panel on bacteria')\nstatus.run_main(m)")
    assert r.returncode == 3 and r.stderr.startswith("NOT_APPLICABLE: archaeal panel")
    r = _run("from mi_common.io import MetadataJoinError\n"
             "def m():\n raise MetadataJoinError('2 genomes lack metadata')\nstatus.run_main(m)")
    assert r.returncode == 1 and "ERROR: 2 genomes lack metadata" in r.stderr
    r = _run("def m():\n return 0\nstatus.run_main(m)")
    assert r.returncode == 0


def test_require_domain():
    status.require_domain("A", ("A",), "arCOG replication panel")
    with pytest.raises(status.NotApplicable, match="bacteria"):
        status.require_domain("B", ("A",), "arCOG replication panel")
    with pytest.raises(ValueError):
        status.require_domain("X", ("A",), "anything")
