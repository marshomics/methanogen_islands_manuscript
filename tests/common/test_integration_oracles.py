"""Non-vacuity of the integration oracles (tools/signatures.py, check_sync.py, make/check_resolution_table.py,
check_revert_sensitivity.py): each must detect the defect it certifies the absence of, and pass a valid input."""
import json
import os
import shutil
import subprocess
import sys
import textwrap

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
META = os.path.join(REPO, "nanopore_metadata_cds.txt")
sys.path.insert(0, os.path.join(REPO, "tools"))


def _git(env, *args):
    r = subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@l", *args], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def _repo(tmp_path, files):
    tree, gdir = tmp_path / "tree", tmp_path / "gitdir"
    for rel, content in files.items():
        p = tree / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(content, bytes):
            p.write_bytes(content)
        else:
            p.write_text(content)
    env = dict(os.environ, GIT_DIR=str(gdir), GIT_WORK_TREE=str(tree))
    _git(env, "init", "-q")
    _git(env, "add", "-A")
    _git(env, "commit", "-q", "-m", "base")
    return tree, env


def _run(tree, env, *args):
    return subprocess.run([sys.executable, *args], cwd=tree, env=env, capture_output=True, text=True)


# ------------------------------------------------------------------------------------------------ signatures
@pytest.fixture(scope="module")
def june_sigs():
    import signatures as S
    sandbox_gitdir = os.path.join(REPO, "..", "mi_gitdir")  # local layout; on morty the repo has its own .git
    if "GIT_DIR" not in os.environ and os.path.isdir(sandbox_gitdir):
        os.environ["GIT_DIR"] = sandbox_gitdir
        os.environ["GIT_WORK_TREE"] = REPO
    # the baseline detectors re-render baseline scripts read with 'git show <BASELINE>': a git-archive copy of the
    # repository (no history, e.g. the Aggregation leaf's morty validation job) cannot run them
    import subprocess
    probe = subprocess.run(["git", "cat-file", "-e", S.BASELINE + "^{commit}"], cwd=REPO, capture_output=True)
    if probe.returncode != 0:
        pytest.skip(f"baseline commit {S.BASELINE[:10]} is not available here (no git history): the signature "
                    "oracles need it")
    return S.run_detectors(S.Material(JUNE, metadata=META))


def test_signatures_detect_every_output_visible_finding_on_june(june_sigs):
    """L01 L02 L03 MC-00 MC-06 MC-08 DC-00 DC-02 DC-03 DC-04 DC-05 DC-22 DC-23 DC-24 CS-00 CS-03 CS-11 CS-14
    CS-23 CS-24: every detector reports DETECTED on the audited June outputs."""
    states = {k: v.state for k, v in june_sigs.items()}
    assert set(states) == {"L01", "L02", "L03", "MC-00", "MC-06", "MC-08", "DC-00", "DC-02", "DC-03", "DC-04",
                           "DC-05", "DC-22", "DC-23", "DC-24", "CS-00", "CS-03", "CS-11", "CS-14", "CS-23", "CS-24"}
    assert all(s == "DETECTED" for s in states.values()), {k: str(v) for k, v in june_sigs.items() if v.state != "DETECTED"}


def test_signatures_reproduce_audit_measurements(june_sigs):
    """L02 DC-00 DC-03 DC-04 MC-06 CS-11 CS-14 DC-22: the detectors measure the audit's own numbers on June."""
    n = {k: v.numbers for k, v in june_sigs.items()}
    assert (n["L02"]["n_test"], n["L02"]["n_expected"]) == (60, 72)
    assert (n["DC-00"]["reported"], n["DC-00"]["lower_bound"]) == (788, 1294)
    assert n["DC-03"]["n_wrong"] == 5
    assert (n["DC-04"]["n_test"], n["DC-04"]["n_expected"]) == (46, 72)
    assert (n["MC-06"]["n_score_only"], n["MC-06"]["n_plasmid"]) == (23, 24)
    assert (n["CS-11"]["n_wrong"], n["CS-11"]["n_pairs"]) == (41, 76)
    assert (n["CS-14"]["n_lost"], n["CS-14"]["n_hits"], n["CS-14"]["n_pipe"]) == (1087, 2479, 14)
    assert (n["DC-22"]["n_false"], n["DC-22"]["n_tags"]) == (8, 20)


def test_signatures_never_report_absent_without_inputs(tmp_path):
    """Detectors given no material report NOT_MEASURABLE, never ABSENT (a missing table is not a fix)."""
    import signatures as S
    res = S.run_detectors(S.Material(str(tmp_path), metadata=META))
    assert {v.state for v in res.values()} == {"NOT_MEASURABLE"}, {k: str(v) for k, v in res.items()}


def test_signature_absent_when_property_holds(tmp_path):
    """L01 CS-24: hand-made fixed-style tables satisfy the property and are reported ABSENT (not merely 'not
    detected'), and the same detector flags a single violating row."""
    import signatures as S
    d = tmp_path / "out" / "results"
    d.mkdir(parents=True)
    (d / "island_summary_per_genome.tsv").write_text("genome\tstatus\nA\tok\nB\tno_islands\n")
    # without done markers a 'no_islands' genome cannot be told from a lost one: not measurable, never absent
    assert S.d_L01(S.Material(str(tmp_path / "out"))).state == "NOT_MEASURABLE"
    for g, outcome in (("A", "ok"), ("B", "no_islands")):
        mk = tmp_path / "out" / "per_genome" / g
        mk.mkdir(parents=True)
        (mk / "status.tsv").write_text(f"key\tvalue\noutcome\t{outcome}\n")
    assert S.d_L01(S.Material(str(tmp_path / "out"))).state == "ABSENT"
    (tmp_path / "out" / "per_genome" / "B" / "status.tsv").write_text("key\tvalue\noutcome\tfailed\n")
    assert S.d_L01(S.Material(str(tmp_path / "out"))).state == "DETECTED"  # table says no_islands, marker failed
    (d / "island_summary_per_genome.tsv").write_text("genome\tstatus\nA\tok\nB\tMISSING_islesFinal\n")
    assert S.d_L01(S.Material(str(tmp_path / "out"))).state == "DETECTED"


def test_l01_accepts_only_the_documented_reject_only_case(tmp_path):
    """L01: the done marker counts islesFinal.gff rows (rejected calls included) and the genome table counts
    QC-passing islands (docs/output_guide.md), so a genome whose only call is a reject is marker 'ok' and table
    'no_islands' with n_rejected = the marker's n_islands: consistent (3 such genomes in the October methanogen run).
    Every other disagreement is still detected."""
    import signatures as S
    out = tmp_path / "out"
    d = out / "results"
    d.mkdir(parents=True)

    def table(rows):
        (d / "island_summary_per_genome.tsv").write_text(
            "genome\tstatus\tn_islands\tn_rejected\n" + "".join("\t".join(r) + "\n" for r in rows))

    def marker(g, outcome, n):
        mk = out / "per_genome" / g
        mk.mkdir(parents=True, exist_ok=True)
        (mk / "status.tsv").write_text(f"key\tvalue\nn_islands\t{n}\noutcome\t{outcome}\n")

    marker("A", "ok", 2)
    marker("R", "ok", 1)
    table([("A", "ok", "2", "0"), ("R", "no_islands", "0", "1")])
    s = S.d_L01(S.Material(str(out)))
    assert s.state == "ABSENT" and "1 reject-only" in s.detail, s.detail
    table([("A", "ok", "2", "0"), ("R", "no_islands", "0", "0")])   # the marker's row is not a counted reject
    assert S.d_L01(S.Material(str(out))).state == "DETECTED"
    table([("A", "ok", "2", "0"), ("R", "no_islands", "1", "1")])   # a no_islands genome with an island
    assert S.d_L01(S.Material(str(out))).state == "DETECTED"
    marker("R", "no_islands", 0)
    table([("A", "ok", "2", "0"), ("R", "ok", "1", "0")])           # an island the marker never had
    assert S.d_L01(S.Material(str(out))).state == "DETECTED"


# ------------------------------------------------------------------------------------------------ check_sync
def _sync_repo(tmp_path):
    tree, env = _repo(tmp_path, {"tools/check_sync.py": open(os.path.join(REPO, "tools", "check_sync.py")).read(),
                                 "x.txt": "1\n"})
    head = _git(env, "rev-parse", "HEAD")
    return tree, env, head


def _record(tree, **kv):
    base = dict(path="/w", head="0" * 40, branch="main", status_rc="0", porcelain_count="0", diff_count="0",
                porcelain_head="", git_version="git 2", host="morty", recorded_at="2099-01-01T00:00:00Z")
    base.update(kv)
    p = tree / "rec.tsv"
    p.write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in base.items()))
    return str(p)


def test_check_sync_passes_matching_clean_record(tmp_path):
    """H2 oracle: a record of a clean working copy at the local HEAD passes."""
    tree, env, head = _sync_repo(tmp_path)
    r = _run(tree, env, "tools/check_sync.py", "--record", _record(tree, head=head), "--path", "/w")
    assert r.returncode == 0 and "SYNC_OK" in r.stdout, r.stdout


@pytest.mark.parametrize("bad", [dict(head="1" * 40), dict(porcelain_count="2"), dict(status_rc="128"),
                                 dict(recorded_at="2000-01-01T00:00:00Z"), dict(path="/elsewhere")])
def test_check_sync_rejects_wrong_dirty_or_stale_record(tmp_path, bad):
    """H2 oracle: wrong HEAD, dirty tree, failed status, a record older than HEAD, or another path all fail."""
    tree, env, head = _sync_repo(tmp_path)
    kv = dict(head=head)
    kv.update(bad)
    r = _run(tree, env, "tools/check_sync.py", "--record", _record(tree, **kv), "--path", "/w")
    assert r.returncode == 1 and "SYNC_OK" not in r.stdout


# ------------------------------------------------------------------------------------------ resolution table
def _res_repo(tmp_path, with_commit=True):
    findings = {"findings": [
        {"id": "EA-14", "severity": "must-fix", "title": "BH | step-up", "script": "bin/a.py"},
        {"id": "EA-15", "severity": "minor", "title": "titles", "script": "bin/a.py"}]}
    files = {"tools/make_resolution_table.py": open(os.path.join(REPO, "tools", "make_resolution_table.py")).read(),
             "tools/check_resolution_table.py": open(os.path.join(REPO, "tools", "check_resolution_table.py")).read(),
             "tools/finding_owners.tsv": "id\towner\nEA-14\textra\nEA-15\textra\n",
             "audit/findings.json": json.dumps(findings), "bin/a.py": "x = 1\n"}
    for leaf in ["calling", "aggregation", "mge", "defense", "stats"]:
        files[f"resolutions/{leaf}.json"] = json.dumps({"leaf": leaf, "contract_revision": 1, "records": []})
    files["resolutions/extra.json"] = json.dumps({"leaf": "extra", "contract_revision": 1, "records": [
        {"id": "EA-14", "status": "fixed", "summary": "use BH", "files": ["bin/a.py"], "tests": ["tests/t.py::t"]},
        {"id": "EA-15", "status": "documented", "summary": "doc", "docs": ["bin/a.py"], "rationale": "r"}]})
    tree, env = _repo(tmp_path, files)
    if with_commit:
        (tree / "bin" / "a.py").write_text("x = 2\n")
        _git(env, "add", "-A")
        _git(env, "commit", "-q", "-m", "FIX(EA-14): BH step-up")
    return tree, env


def test_resolution_table_roundtrip(tmp_path):
    """H1 oracle: the generated table passes; the FIX commit hash and the escaped title appear in it."""
    tree, env = _res_repo(tmp_path)
    assert _run(tree, env, "tools/make_resolution_table.py").returncode == 0
    r = _run(tree, env, "tools/check_resolution_table.py", "--expect", "2")
    assert r.returncode == 0 and "RESOLUTION_TABLE_OK" in r.stdout, r.stdout
    text = (tree / "resolutions" / "RESOLUTIONS.md").read_text()
    assert "BH \\| step-up" in text and _git(env, "rev-parse", "HEAD")[:10] in text


def test_resolution_table_detects_hand_edit_and_missing_fix_commit(tmp_path):
    """H1 oracle: a hand-edited table fails; a 'fixed' record without a FIX(<ID>) commit fails."""
    tree, env = _res_repo(tmp_path)
    _run(tree, env, "tools/make_resolution_table.py")
    p = tree / "resolutions" / "RESOLUTIONS.md"
    p.write_text(p.read_text().replace("use BH", "use Bonferroni"))
    assert _run(tree, env, "tools/check_resolution_table.py", "--expect", "2").returncode == 1
    tree2, env2 = _res_repo(tmp_path / "b", with_commit=False)
    _run(tree2, env2, "tools/make_resolution_table.py")
    r = _run(tree2, env2, "tools/check_resolution_table.py", "--expect", "2")
    assert r.returncode == 1 and "no FIX(EA-14) commit" in r.stdout


# --------------------------------------------------------------------------------------- revert sensitivity
def _rev_repo(tmp_path, sensitive):
    test_body = "assert a.f() == 2" if sensitive else "assert True"
    files = {"tools/check_revert_sensitivity.py": open(os.path.join(REPO, "tools", "check_revert_sensitivity.py")).read(),
             "audit/findings.json": json.dumps({"findings": [{"id": "EA-14", "severity": "must-fix"}]}),
             "pytest.ini": "[pytest]\nmarkers =\n    morty: m\n",
             "bin/a.py": "def f():\n    return 1\n"}
    tree, env = _repo(tmp_path, files)
    base = _git(env, "rev-parse", "HEAD")
    (tree / "bin" / "a.py").write_text("def f():\n    return 2\n")
    (tree / "tests").mkdir()
    (tree / "tests" / "test_a.py").write_text(textwrap.dedent(f'''
        import os, sys
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin"))
        import a
        def test_fix():
            """EA-14"""
            {test_body}
    '''))
    (tree / "resolutions").mkdir()
    (tree / "resolutions" / "extra.json").write_text(json.dumps({"leaf": "extra", "contract_revision": 1, "records": [
        {"id": "EA-14", "status": "fixed", "files": ["bin/a.py"], "tests": ["tests/test_a.py::test_fix"]}]}))
    _git(env, "add", "-A")
    _git(env, "commit", "-q", "-m", "FIX(EA-14): f")
    return tree, env, base


def test_revert_sensitivity_accepts_sensitive_test(tmp_path):
    """N7 oracle: a test that fails once the fix is reverted passes the check."""
    tree, env, base = _rev_repo(tmp_path, sensitive=True)
    r = _run(tree, env, "tools/check_revert_sensitivity.py", "--base", base, "--jobs", "1")
    assert r.returncode == 0 and "REVERT_SENSITIVITY_OK" in r.stdout, r.stdout + r.stderr


def test_revert_sensitivity_flags_insensitive_test(tmp_path):
    """N7 oracle: a test that still passes with the fix reverted is reported INSENSITIVE and fails the check."""
    tree, env, base = _rev_repo(tmp_path, sensitive=False)
    r = _run(tree, env, "tools/check_revert_sensitivity.py", "--base", base, "--jobs", "1")
    assert r.returncode == 1 and "INSENSITIVE" in r.stdout, r.stdout + r.stderr
