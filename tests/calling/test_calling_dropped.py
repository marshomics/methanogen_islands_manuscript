"""bin/drop_unplaced_islands.py (patch 17): resolve3 rows without a sequence name are removed before typing.

resolve3.pl wrote GCA_030607735.1's 'Inferred' island N.2.? (1,750 bp, cut from a tandem array) with an empty first
column (coord=/8283-6534), so gff2fa.pl could not extract it and typing.pl stopped the genome (GTDB r232 archaea run at
979de01). The rows below are that genome's (most attributes left out). In baseline mode the script does not exist,
so every test fails there.
"""
import os

from calling_helpers import export, run

N = "GCA_030607735_1"
PLACED = "\t".join(["JAUWJK010000103.1", "TIGER", "island", "1", "5558", "1.0", "+", "50.00",
                    "ID=%s.3.HYP;target=HYP;coord=JAUWJK010000103.1/4019-5558+JAUWJK010000087.1/6674-4959;compose=cross;" % N]) + "\n"
UNPLACED = "\t".join(["", "Inferred", "island", "6534", "8283", "0.427", "-", "0",
                      "ID=%s.2.?;target=?;coord=/8283-6534;compose=simple;len=1750;tandem=C6534-8283(3);" % N]) + "\n"


def script(tmp_path, name):
    """The script as it is under test (None at the base commit, where it does not exist)."""
    p = export("bin/" + name, str(tmp_path / "base"))
    assert p is not None, "bin/%s does not exist in this version" % name
    return p


def test_rows_without_sequence_name_are_removed_and_listed(tmp_path):
    r3 = tmp_path / "resolve3.gff"
    r3.write_text(PLACED + UNPLACED)
    r = run(["python3", script(tmp_path, "drop_unplaced_islands.py"), str(r3)], dict(os.environ), cwd=str(tmp_path))
    assert r.returncode == 0, r.stdout + r.stderr
    assert r3.read_text() == PLACED
    assert (tmp_path / "resolve3.raw.gff").read_text() == PLACED + UNPLACED
    rows = [l.split("\t") for l in (tmp_path / "resolve3_dropped.tsv").read_text().splitlines()]
    assert rows[0] == ["row", "id", "source", "start", "end", "coord", "reason"]
    assert rows[1:] == [["2", N + ".2.?", "Inferred", "6534", "8283", "/8283-6534", "no sequence name"]]


def test_placed_rows_only_leave_the_file_untouched(tmp_path):
    r3 = tmp_path / "resolve3.gff"
    r3.write_text(PLACED)
    before = (r3.read_bytes(), os.stat(str(r3)).st_mtime_ns)
    r = run(["python3", script(tmp_path, "drop_unplaced_islands.py"), str(r3)], dict(os.environ), cwd=str(tmp_path))
    assert r.returncode == 0 and "unchanged" in r.stdout, r.stdout + r.stderr
    assert (r3.read_bytes(), os.stat(str(r3)).st_mtime_ns) == before
    assert sorted(f for f in os.listdir(str(tmp_path)) if f != "base") == ["resolve3.gff"]


def test_raw_copy_keeps_resolve3_output_when_both_steps_act(tmp_path):
    """Both pre-typing steps act (an unplaced row and a repeated ID): resolve3.raw.gff is resolve3.pl's own output."""
    dup = PLACED.replace("\t1\t5558\t", "\t9000\t19000\t").replace(
        "coord=JAUWJK010000103.1/4019-5558+JAUWJK010000087.1/6674-4959", "coord=JAUWJK010000050.1/9000-19000")
    original = PLACED + UNPLACED + dup
    r3, tg = tmp_path / "resolve3.gff", tmp_path / "genome.island.merge.gff"
    r3.write_text(original)
    tg.write_text("")
    for cmd in (["python3", script(tmp_path, "drop_unplaced_islands.py"), str(r3)],
                ["python3", script(tmp_path, "dedup_island_ids.py"), str(r3), str(tg)]):
        r = run(cmd, dict(os.environ), cwd=str(tmp_path))
        assert r.returncode == 0, r.stdout + r.stderr
    assert (tmp_path / "resolve3.raw.gff").read_text() == original
    assert [l.split("\t")[8].split(";")[0] for l in r3.read_text().splitlines()] == ["ID=%s.3.HYP" % N, "ID=%s.3.HYP.2" % N]
