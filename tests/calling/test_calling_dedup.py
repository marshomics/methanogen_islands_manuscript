"""bin/dedup_island_ids.py (patch 16): duplicated resolve3 island IDs get unique names before typing.pl.

resolve3.pl rebuilds every island ID from TIGER's short name, so two non-overlapping TIGER calls named X and X.2
both leave it as X; typing.pl then gives them one Isles/ name, finds no phage/ICE result for the renamed second
island and stops the genome (GTDB r232 archaea run at 979de01: GCA_003151535.1). The rows of RESOLVE3 and TIGER are
that genome's (sequence and database attributes left out). In baseline mode the script does not exist, so every
test fails there.
"""
import os

from calling_helpers import export, run

N = "GCA_003151535_1"


def script(tmp_path):
    """The script as it is under test (None at the base commit, where it does not exist)."""
    p = export("bin/dedup_island_ids.py", str(tmp_path / "base"))
    assert p is not None, "bin/dedup_island_ids.py does not exist in this version"
    return p


def row(contig, start, end, score, strand, iid, coord, compose, source="TIGER", extra="target=FMN_red;"):
    return "\t".join([contig, source, "island", str(start), str(end), score, strand, "50.00",
                      "ID=%s;%scoord=%s;compose=%s;crossover=12;" % (iid, extra, coord, compose)]) + "\n"


RESOLVE3 = [
    row("PLXT01000067.1", 1, 6765, "8.692", "+", N + ".31.CMD|Complex1_24kDa",
        "PLXT01000067.1/6765-1+PLXT01000016.1/1-24245", "cross", extra="target=CMD|Complex1_24kDa;"),
    row("PLXT01000120.1", 1, 17487, "-7.225", "-", N + ".25.Grp1_Fun34_YaaH",
        "PLXT01000120.1/17487-1+PLXT01000015.1/8056-483", "cross", extra="target=Grp1_Fun34_YaaH;"),
    row("PLXT01000042.1", 43978, 63682, "3.245", "+", N + ".20.FMN_red", "PLXT01000042.1/43978-63682", "simple"),
    row("PLXT01000077.1", 1, 13560, "-9.381", "-", N + ".20.FMN_red",
        "PLXT01000077.1/13560-1+PLXT01000062.1/18300-12304", "cross"),
]
TIGER = [
    row("PLXT01000042.1", 43978, 63682, "4", "+", N + ".20.FMN_red", "PLXT01000042.1/43978-63682", "simple"),
    row("PLXT01000077.1", 1, 13560, "1", "-", N + ".20.FMN_red.2",
        "PLXT01000077.1/13560-1+PLXT01000062.1/18300-12304", "cross"),
]


def ids(path):
    return [l.split("\t")[8].split(";")[0][3:] for l in open(path) if l.count("\t") >= 8]


def dedup(tmp_path, resolve_rows, tiger_rows):
    r3, tg = tmp_path / "resolve3.gff", tmp_path / "genome.island.merge.gff"
    r3.write_text("".join(resolve_rows))
    tg.write_text("".join(tiger_rows))
    r = run(["python3", script(tmp_path), str(r3), str(tg)], dict(os.environ), cwd=str(tmp_path))
    return r, r3


def test_duplicated_resolve3_ids_take_the_tiger_id_of_their_call(tmp_path):
    """GCA_003151535.1: the cross-contig FMN_red island gets TIGER's own ID N.20.FMN_red.2; nothing else changes."""
    r, r3 = dedup(tmp_path, RESOLVE3, TIGER)
    assert r.returncode == 0, r.stdout + r.stderr
    assert ids(str(r3)) == [N + ".31.CMD|Complex1_24kDa", N + ".25.Grp1_Fun34_YaaH", N + ".20.FMN_red", N + ".20.FMN_red.2"]
    assert (tmp_path / "resolve3.raw.gff").read_text() == "".join(RESOLVE3)
    strip = lambda t: [l.split("\t")[:8] + [l.split("\t")[8].split(";", 1)[1]] for l in t.splitlines()]
    assert strip(r3.read_text()) == strip("".join(RESOLVE3))
    tsv = [l.split("\t") for l in (tmp_path / "resolve3_renamed.tsv").read_text().splitlines()]
    assert tsv[0] == ["row", "old_id", "new_id", "coord", "how"]
    assert tsv[1:] == [["4", N + ".20.FMN_red", N + ".20.FMN_red.2", "PLXT01000077.1/13560-1+PLXT01000062.1/18300-12304", "tiger_id"]]


def test_resolve3_without_duplicated_ids_is_left_untouched(tmp_path):
    """A genome without a repeated ID is processed exactly as before: same bytes, same mtime, no extra files."""
    r3, tg = tmp_path / "resolve3.gff", tmp_path / "genome.island.merge.gff"
    r3.write_text("".join(RESOLVE3[:3])); tg.write_text("".join(TIGER))
    before = (r3.read_bytes(), os.stat(str(r3)).st_mtime_ns)
    s = script(tmp_path)
    r = run(["python3", s, str(r3), str(tg)], dict(os.environ), cwd=str(tmp_path))
    assert r.returncode == 0 and "none duplicated" in r.stdout, r.stdout + r.stderr
    assert (r3.read_bytes(), os.stat(str(r3)).st_mtime_ns) == before
    assert sorted(f for f in os.listdir(str(tmp_path)) if f != "base") == ["genome.island.merge.gff", "resolve3.gff"]


def test_duplicates_without_a_matching_tiger_call_get_the_smallest_unused_suffix(tmp_path):
    """No TIGER call with the same coord: the first occurrence keeps X, the others take X.K with K >= 2 unused in
    either file (X.2 is taken by another island here)."""
    rows = [row("c1", 100, 9000, "1", "+", "G.1.X", "c1/100-9000", "simple"),
            row("c2", 100, 9000, "1", "+", "G.1.X.2", "c2/100-9000", "simple"),
            row("c3", 100, 9000, "1", "+", "G.1.X", "c3/100-9000", "simple"),
            row("c4", 100, 9000, "1", "+", "G.1.X", "c4/100-9000", "simple")]
    tiger = [row("c9", 1, 9000, "1", "+", "G.1.X.3", "c9/1-9000", "simple")]
    r, r3 = dedup(tmp_path, rows, tiger)
    assert r.returncode == 0, r.stdout + r.stderr
    assert ids(str(r3)) == ["G.1.X", "G.1.X.2", "G.1.X.4", "G.1.X.5"]
    assert [l.split("\t")[4] for l in (tmp_path / "resolve3_renamed.tsv").read_text().splitlines()[1:]] == ["suffix", "suffix"]


def test_the_occurrence_whose_tiger_call_has_the_id_keeps_it(tmp_path):
    """The keeper is chosen by TIGER's naming, not by file order: listed first, the cross-contig call still gets X.2."""
    r, r3 = dedup(tmp_path, [RESOLVE3[3], RESOLVE3[2]], TIGER)
    assert r.returncode == 0, r.stdout + r.stderr
    assert ids(str(r3)) == [N + ".20.FMN_red.2", N + ".20.FMN_red"]


def test_a_row_without_id_is_an_error_and_changes_nothing(tmp_path):
    bad = RESOLVE3[:3] + [RESOLVE3[3].replace("ID=", "Name=")]
    r, r3 = dedup(tmp_path, bad, TIGER)
    assert r.returncode == 1 and "no ID" in r.stderr, r.stdout + r.stderr
    assert r3.read_text() == "".join(bad)
    assert not (tmp_path / "resolve3.raw.gff").exists()
