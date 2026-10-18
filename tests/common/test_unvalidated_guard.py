"""Standalone helpers outside run_pipeline.sh refuse to run unless --unvalidated is given (node 1.2 N6)."""
import os
import subprocess
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "bin"))
from mi_common import unvalidated  # noqa: E402

HELPERS = ["aggregate_island_presence_absence.py", "plot_presence_absence_evolution.py", "make_main_figures.py",
           "island_defense_synthesis.py"]


def _run(script, *args, cwd):
    return subprocess.run([sys.executable, os.path.join(REPO, "bin", script), *args], capture_output=True, text=True,
                          cwd=cwd, env=dict(os.environ, MPLBACKEND="Agg"), timeout=300)


@pytest.mark.parametrize("script", HELPERS)
def test_helper_refuses_without_flag_and_names_its_issues(script, tmp_path):
    r = _run(script, cwd=tmp_path)
    assert r.returncode == unvalidated.EXIT_REFUSED, r.stderr
    assert "refusing to run" in r.stderr and "Known issues:" in r.stderr and "  - " in r.stderr
    assert not any(tmp_path.iterdir()), "a refused helper must not write anything"


@pytest.mark.parametrize("script", HELPERS)
def test_helper_help_is_available(script, tmp_path):
    r = _run(script, "--help", cwd=tmp_path)
    assert r.returncode == 0, r.stderr


def test_flag_is_consumed_and_the_helper_runs_with_a_warning(tmp_path):
    r = _run("aggregate_island_presence_absence.py", "--unvalidated", "--islands", str(tmp_path / "missing.tsv"),
             "--outdir", str(tmp_path / "out"), cwd=tmp_path)
    assert "UNVALIDATED" in r.stderr
    assert "unrecognized arguments" not in r.stderr  # argparse never sees the flag
    assert r.returncode != unvalidated.EXIT_REFUSED


def test_guard_unit():
    argv = ["x.py", "--unvalidated", "--k", "v"]
    unvalidated.guard("x.py", ["issue"], argv=argv)
    assert argv == ["x.py", "--k", "v"]
    with pytest.raises(SystemExit) as e:
        unvalidated.guard("x.py", ["issue"], argv=["x.py", "--k"])
    assert e.value.code == unvalidated.EXIT_REFUSED
    unvalidated.guard("x.py", ["issue"], argv=["x.py", "--help"])  # help never refused
