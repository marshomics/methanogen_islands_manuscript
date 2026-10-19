"""tools/check_signatures.py re-renders: regenerated tables equal the harvested ones when headers, row counts and
text cells are identical and numeric cells agree within RTOL/ATOL (floating-point differences between hosts), and
the extra analyses are re-rendered with the GTDB table the run's driver was given (from logs/run_info.tsv)."""
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tools"))


def _tables(tmp_path, regenerated, harvested, name="t.tsv"):
    a, b = tmp_path / "re" / "sub", tmp_path / "run" / "sub"
    a.mkdir(parents=True, exist_ok=True)
    b.mkdir(parents=True, exist_ok=True)
    (a / name).write_text(regenerated)
    (b / name).write_text(harvested)
    return str(a), str(b)


def test_floating_point_noise_is_equal_but_reported(tmp_path):
    import check_signatures as C
    C.WITHIN_TOLERANCE.clear()
    a, b = _tables(tmp_path, "x\tp\tq\nA\t0.1\tnan\n", "x\tp\tq\nA\t0.10000000000000002\tnan\n")
    assert C._identical(a, b) == []
    assert C.WITHIN_TOLERANCE == [os.path.join("sub", "t.tsv")]
    C.WITHIN_TOLERANCE.clear()
    a, b = _tables(tmp_path, "x\tp\nA\t0.25\n", "x\tp\nA\t0.25\n", name="same.tsv")
    assert C._identical(a, b, ["same.tsv"]) == [] and C.WITHIN_TOLERANCE == []


@pytest.mark.parametrize("regenerated,harvested,why", [
    ("x\tp\nA\t0.1001\n", "x\tp\nA\t0.1\n", "column p"),          # a real numeric change
    ("x\tp\nB\t0.1\n", "x\tp\nA\t0.1\n", "column x"),             # a text cell
    ("x\tp\nA\t0.1\nB\t0.2\n", "x\tp\nA\t0.1\n", "rows"),          # an extra row
    ("x\tq\nA\t0.1\n", "x\tp\nA\t0.1\n", "header"),               # a renamed column
    ("x\tp\nA\tnan\n", "x\tp\nA\t0\n", "column p"),               # NaN is not a number
])
def test_real_differences_fail(tmp_path, regenerated, harvested, why):
    import check_signatures as C
    a, b = _tables(tmp_path, regenerated, harvested)
    d = C._identical(a, b)
    assert len(d) == 1 and why in d[0], d


def _run_info(tmp_path, command, commit="0" * 40):
    run = tmp_path / "run"
    (run / "logs").mkdir(parents=True, exist_ok=True)
    (run / "logs" / "run_info.tsv").write_text(f"key\tvalue\npipeline_commit\t{commit}\ncommand\t{command}\n")
    return str(run)


def test_recorded_inputs_come_from_the_runs_own_command(tmp_path):
    import check_signatures as C
    run = _run_info(tmp_path, "bash /x/checkout/run_pipeline.sh -o /x/out -t A")
    assert C.recorded_repo_file(run, "--gtdb-meta") == (None, [])           # option not given: nothing to pass
    run = _run_info(tmp_path, "bash /x/checkout/run_pipeline.sh --gtdb-meta /elsewhere/meta.tsv")
    path, problems = C.recorded_repo_file(run, "--gtdb-meta")
    assert path is None and "outside the run's checkout" in problems[0]
    run = _run_info(tmp_path, "bash /x/checkout/run_pipeline.sh --gtdb-meta /x/checkout/not/tracked.tsv")
    path, problems = C.recorded_repo_file(run, "--gtdb-meta")
    assert path is None and "not a tracked file" in problems[0]


def test_recorded_tracked_file_maps_to_this_checkout(tmp_path):
    import check_signatures as C
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True)
    rel = os.path.join("tests", "integration", "methanogens_gtdb_format.tsv")
    if head.returncode != 0 or not os.path.isfile(os.path.join(REPO, rel)):
        pytest.skip("needs the repository's git history")
    run = _run_info(tmp_path, f"bash /x/checkout/run_pipeline.sh --gtdb-meta /x/checkout/{rel}", head.stdout.strip())
    assert C.recorded_repo_file(run, "--gtdb-meta") == (os.path.join(REPO, rel), [])


@pytest.mark.parametrize("col,regenerated,harvested,equal", [
    ("nb_vs_poisson_lr", "1.352712530433564e-06", "4.63715326759484e-06", True),   # both zero within optimiser tol
    ("nb_vs_poisson_p", "0.49990946776732836", "0.4984129825817961", True),         # both boundary p-values
    ("nb_vs_poisson_lr", "0.5", "4.63715326759484e-06", False),                     # one off the boundary
    ("nb_vs_poisson_p", "0.30", "0.4984129825817961", False),
    ("p", "0.49990946776732836", "0.4984129825817961", False),                      # any other column: RTOL only
])
def test_boundary_statistics_match_only_when_both_are_at_the_boundary(col, regenerated, harvested, equal):
    import check_signatures as C
    assert C._cell_equal(regenerated, harvested, col) is equal
