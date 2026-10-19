"""tools/check_signatures.py section D (DC-27) judge: DefenseFinder 3.0.0 prints some system lines twice, so the
'one curated row per DefenseFinder system' rule counts distinct system lines; a parser that writes a repeated line
twice is still caught."""
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_signatures as C  # noqa: E402
import signatures as S  # noqa: E402

SYS_HEAD = "sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname_of_profiles_in_sys\n"
SYS_LINE = "A__I1_RM_1\tRM\tRM_Type_IIG\tDefense\tA__I1_1\tA__I1_1\tA__I1_1\t1\tp\n"


def side(tmp, n_sys_lines, n_curated):
    d = str(tmp)
    raw = os.path.join(d, "cargo_raw", "defensefinder")
    os.makedirs(raw)
    with open(os.path.join(raw, "x_defense_finder_systems.tsv"), "w") as fh:
        fh.write(SYS_HEAD + SYS_LINE * n_sys_lines)
    with open(os.path.join(raw, "x_defense_finder_genes.tsv"), "w") as fh:
        fh.write("replicon\thit_id\tsys_id\nA__I1\tA__I1_1\tA__I1_RM_1\n")
    with open(os.path.join(d, "curated_cargo.tsv"), "w") as fh:
        fh.write("island_uid\ttool\tsystem\n" + "A__I1\tDefenseFinder\tRM_Type_IIG\n" * n_curated)
    return d


def test_repeated_defensefinder_line_with_one_curated_row_is_absent(tmp_path):
    r = C.judge_cargo(side(tmp_path, n_sys_lines=2, n_curated=1), {"A__I1"}, fixed=True)
    assert r.state == S.ABSENT, r.detail


def test_a_repeated_line_written_twice_is_detected(tmp_path):
    r = C.judge_cargo(side(tmp_path, n_sys_lines=2, n_curated=2), {"A__I1"}, fixed=True)
    assert r.state == S.DETECTED and "one row per system" in r.detail
