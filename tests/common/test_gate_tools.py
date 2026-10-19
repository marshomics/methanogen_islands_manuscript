"""Non-vacuity of tools/check_leaf.py: it must fail on each defect it claims to detect and pass on a valid leaf."""
import json
import os
import shutil
import subprocess
import sys
import textwrap

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _git(env, *args):
    r = subprocess.run(["git", *args], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


@pytest.fixture()
def leafrepo(tmp_path):
    tree, gdir = tmp_path / "tree", tmp_path / "gitdir"
    (tree / "tools").mkdir(parents=True)
    (tree / "bin").mkdir()
    (tree / "tests" / "extra").mkdir(parents=True)
    (tree / "tests" / "common").mkdir(parents=True)
    (tree / "resolutions").mkdir()
    shutil.copy(os.path.join(REPO, "tools", "check_leaf.py"), tree / "tools" / "check_leaf.py")
    (tree / "tools" / "finding_owners.tsv").write_text(
        "id\towner\tseverity\taffects_june_run\tfile\tline\ttitle\n"
        "EA-14\textra\tmust-fix\tno\tbin/island_mge_cooccurrence.py\t143\tBH\n"
        "EA-15\textra\tmust-fix\tno\tbin/island_mge_cooccurrence.py\t189\ttitles\n")
    (tree / "bin" / "island_mge_cooccurrence.py").write_text("x = 1\n")
    (tree / "tests" / "common" / "test_dummy.py").write_text("def test_ok():\n    assert True\n")
    env = dict(os.environ, GIT_DIR=str(gdir), GIT_WORK_TREE=str(tree))
    _git(env, "init", "-q")
    _git(env, "-c", "user.name=t", "-c", "user.email=t@l", "add", "-A")
    _git(env, "-c", "user.name=t", "-c", "user.email=t@l", "commit", "-q", "-m", "base")
    base = _git(env, "rev-parse", "HEAD")
    return tree, env, base


def _write_valid(tree):
    (tree / "bin" / "island_mge_cooccurrence.py").write_text("x = 2\n")
    (tree / "tests" / "extra" / "test_fix.py").write_text(textwrap.dedent('''
        def test_bh_step_up():
            """EA-14: q-values are monotone."""
            assert True

        def test_titles_from_data():
            """EA-15: titles are computed."""
            assert True
    '''))
    recs = [{"id": "EA-14", "status": "fixed", "summary": "s", "files": ["bin/island_mge_cooccurrence.py"],
             "tests": ["tests/extra/test_fix.py::test_bh_step_up"], "verification": "v"},
            {"id": "EA-15", "status": "fixed", "summary": "s", "files": ["bin/island_mge_cooccurrence.py"],
             "tests": ["tests/extra/test_fix.py::test_titles_from_data"], "verification": "v"}]
    (tree / "resolutions" / "extra.json").write_text(json.dumps({"leaf": "extra", "contract_revision": 1, "records": recs}))
    return recs


def _run(tree, env, base, check="all"):
    r = subprocess.run([sys.executable, str(tree / "tools" / "check_leaf.py"), "--leaf", "extra", "--base", base,
                        "--check", check], cwd=tree, env=env, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def test_valid_leaf_passes(leafrepo):
    tree, env, base = leafrepo
    _write_valid(tree)
    rc, out = _run(tree, env, base)
    assert rc == 0 and "LEAF_EXTRA_ALL_OK" in out, out


def test_missing_record_fails(leafrepo):
    tree, env, base = leafrepo
    recs = _write_valid(tree)
    (tree / "resolutions" / "extra.json").write_text(json.dumps({"leaf": "extra", "contract_revision": 1, "records": recs[:1]}))
    rc, out = _run(tree, env, base, "records")
    assert rc == 1 and "without a record" in out and "EA-15" in out


def test_docstring_without_id_fails(leafrepo):
    tree, env, base = leafrepo
    _write_valid(tree)
    p = tree / "tests" / "extra" / "test_fix.py"
    p.write_text(p.read_text().replace('"""EA-15: titles are computed."""', '"""titles are computed."""'))
    rc, out = _run(tree, env, base, "tests")
    assert rc == 1 and "does not name EA-15" in out


def test_failing_test_fails(leafrepo):
    tree, env, base = leafrepo
    _write_valid(tree)
    p = tree / "tests" / "extra" / "test_fix.py"
    p.write_text(p.read_text().replace("assert True\n\ndef test_titles", "assert False\n\ndef test_titles", 1))
    rc, out = _run(tree, env, base, "tests")
    assert rc == 1 and "pytest failed" in out


def test_unowned_change_fails(leafrepo):
    tree, env, base = leafrepo
    _write_valid(tree)
    (tree / "bin" / "compare_groups.py").write_text("y = 1\n")
    rc, out = _run(tree, env, base, "ownership")
    assert rc == 1 and "not owned by extra: bin/compare_groups.py" in out


def test_stale_evidence_fails(leafrepo):
    tree, env, base = leafrepo
    recs = _write_valid(tree)
    (tree / "tests" / "extra" / "evidence").mkdir()
    (tree / "tests" / "extra" / "evidence" / "run.tsv").write_text(f"pipeline_commit\t{base}\n")
    recs[0]["evidence"] = ["tests/extra/evidence/run.tsv"]
    (tree / "resolutions" / "extra.json").write_text(json.dumps({"leaf": "extra", "contract_revision": 1, "records": recs}))
    _git(env, "-c", "user.name=t", "-c", "user.email=t@l", "add", "-A")
    _git(env, "-c", "user.name=t", "-c", "user.email=t@l", "commit", "-q", "-m", "fix")
    rc, out = _run(tree, env, base, "evidence")
    assert rc == 1 and "stale" in out  # owned bin/ file changed after the evidence commit
    head = _git(env, "rev-parse", "HEAD")
    (tree / "tests" / "extra" / "evidence" / "run.tsv").write_text(f"pipeline_commit\t{head}\n")
    rc, out = _run(tree, env, base, "evidence")
    assert rc == 0, out


def test_superseded_needs_fixed_target(leafrepo):
    tree, env, base = leafrepo
    recs = _write_valid(tree)
    recs[1] = {"id": "EA-15", "status": "superseded", "summary": "s", "by": "EA-14"}
    recs[0]["status"] = "documented"
    (tree / "resolutions" / "extra.json").write_text(json.dumps({"leaf": "extra", "contract_revision": 1, "records": recs}))
    rc, out = _run(tree, env, base, "records")
    assert rc == 1 and "superseded by EA-14, which is not fixed" in out


def test_calling_evidence_seconds_zero_is_a_measurement():
    """G6 oracle: a measured 0 s (sub-second re-BLAST) satisfies '< 1800'; a missing or non-numeric value does not."""
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import check_calling_evidence as cce
    cond = {k: f for k, _, f in cce.SCENARIOS["S12_reblast_threads"][2]}["seconds"]
    assert cond("0") and cond("1799")
    assert not cond("1800") and not cond("") and not cond("NA") and not cond("-1")


def test_check_run_step_map_matches_driver():
    """check_run.FLAG_STEPS / CORE_STEPS / CONDITIONAL_STEPS name exactly the steps run_pipeline.sh records."""
    import re
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import check_run as cr
    drv = open(os.path.join(REPO, "run_pipeline.sh")).read()
    recorded = set(re.findall(r'\b(?:run_step|py_step|record_step|skip_step|na_step|island_step_gate|fam_missing)'
                              r'\s+"?([a-z_]+)"?', drv))
    recorded |= {x for loop in re.findall(r'for an in ([a-z_ ]+); do', drv) for x in loop.split()}
    recorded -= {"name"}
    mapped = set(cr.CORE_STEPS) | set(cr.CONDITIONAL_STEPS) | {s for v in cr.FLAG_STEPS.values() for s in v}
    assert mapped == recorded, (sorted(mapped - recorded), sorted(recorded - mapped))
    # every mapped flag is an option of the driver
    opts = set(re.findall(r'^\s+(--[a-z0-9-]+)\)', drv, re.M))
    assert set(cr.FLAG_STEPS) <= opts, sorted(set(cr.FLAG_STEPS) - opts)


def _steps_run(tmp_path, rows, versions=""):
    d = tmp_path / "run"
    (d / "logs").mkdir(parents=True)
    (d / "logs" / "steps.tsv").write_text("step\tstatus\trc\treason\tseconds\n" +
                                          "".join(f"{s}\t{st}\t0\t{why}\t1\n" for s, st, why in rows))
    (d / "logs" / "versions.tsv").write_text("tool\tversion\tpath\tneeded_by\n" + versions)
    return str(d)


def test_check_run_optional_steps_and_skew(tmp_path):
    """I2: core and June-module steps must be OK; steps of modules beyond the June set may be NOT_APPLICABLE; a run
    with dropped contract options (MI_ALLOW_SCRIPT_SKEW) never passes."""
    sys.path.insert(0, os.path.join(REPO, "tools"))
    import check_run as cr
    spec = cr.RUNS["methanogens"][0]
    flags = sorted(set(spec["flags"]) | {"--extra-analyses"})
    mods = [f for f in flags if f in cr.FLAG_STEPS]
    base = [(s, "OK", "") for s in cr.CORE_STEPS] + [(s, "OK", "") for f in spec["flags"] for s in cr.FLAG_STEPS.get(f, [])]
    extra = [("marker_sensitivity", "NOT_APPLICABLE", "no source-clade hosts"), ("genome_ecology", "OK", ""),
             ("mge_cooccurrence", "OK", "")]
    assert cr.check_steps(spec, _steps_run(tmp_path / "a", base + extra), mods) == []
    bad = [r if r[0] != "defense" else ("defense", "NOT_APPLICABLE", "x") for r in base]
    assert any("defense" in e for e in cr.check_steps(spec, _steps_run(tmp_path / "b", bad + extra), mods))
    skipped = [("marker_sensitivity", "SKIPPED", "input missing")] + extra[1:]
    assert any("marker_sensitivity" in e for e in cr.check_steps(spec, _steps_run(tmp_path / "c", base + skipped), mods))
    assert any("skew" in e for e in cr.check_steps(spec, _steps_run(
        tmp_path / "d", base + extra, "script_interfaces\tskew allowed: x.py:--y\tbin\tall\n"), mods))
    noted = base[:-1] + [(base[-1][0], "OK", "ran without --y (MI_ALLOW_SCRIPT_SKEW=1)")]
    assert any("dropped contract options" in e for e in cr.check_steps(spec, _steps_run(tmp_path / "e", noted + extra), mods))
