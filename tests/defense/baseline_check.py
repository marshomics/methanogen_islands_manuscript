#!/usr/bin/env python3
"""Show that the defense leaf's must-fix tests fail on the audited scripts and pass on the fixed ones.

    python tests/defense/baseline_check.py [--base 7e09a8fce30f3c93fe83c0a128ad20897509ed32] [--out FILE]

Run from the repository root (git honours GIT_DIR/GIT_WORK_TREE). The audited bin/ is exported with
'git archive <base> bin' into a temporary directory and MI_DEFENSE_IMPL_BIN points the command-line tests at it
(tests/defense/defense_testlib.py); the same tests are then run on the working tree. Exit 0 when every test
fails on the baseline and passes on the fix. With --out the report (including pipeline_commit) is written there.
"""
import argparse
import io
import os
import subprocess
import sys
import tarfile
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
# finding -> command-line tests that only use options the audited scripts already had
TESTS = [
    ("DC-00", "test_defense_islands.py::test_every_alias_of_a_cds_is_matched"),
    ("DC-02", "test_defense_islands.py::test_antidefense_systems_are_not_defense"),
    ("DC-03", "test_defense_islands.py::test_fig07_colours_follow_the_direction_of_the_effect"),
    ("DC-04", "test_defense_islands.py::test_load_comparison_includes_zero_load_genomes"),
    ("DC-05", "test_defense_islands.py::test_group_composition_uses_the_full_table"),
    ("DC-22", "test_defense_adaptive_cargo.py::test_panel_terms_match_whole_words_only"),
    ("DC-23", "test_defense_adaptive_cargo.py::test_restriction_modification_found_from_pfam_and_type1_names"),
    ("DC-24", "test_defense_adaptive_cargo.py::test_denominators_are_all_islands_of_the_group"),
    ("DC-26", "test_defense_adaptive_cargo.py::test_counts_table_is_rectangular_with_lf_and_mcr_is_core"),
    ("DC-27", "test_defense_annotate_cargo.py::test_defensefinder_hits_keep_their_island_accession"),
    ("DC-28", "test_defense_annotate_cargo.py::test_defensefinder_runs_one_replicon_per_island"),
    ("DC-29", "test_defense_annotate_cargo.py::test_amrfinder_runs_with_plus_and_records_the_class"),
]


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, check=True).stdout


def pytest_node(node, env):
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", os.path.join("tests", "defense", node)],
                       cwd=REPO, env=env, capture_output=True, text=True)
    lines = [ln for ln in (p.stdout + p.stderr).splitlines() if ln.strip()]
    why = next((ln.strip() for ln in lines if ln.lstrip().startswith("E ")), lines[-1] if lines else "")
    return p.returncode, why[:160]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default="7e09a8fce30f3c93fe83c0a128ad20897509ed32")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    head = git("rev-parse", "HEAD").decode().strip()
    dirty = git("status", "--porcelain", "--", "bin", "hmms", "tests/defense").decode().strip()
    with tempfile.TemporaryDirectory() as tmp:
        tarfile.open(fileobj=io.BytesIO(git("archive", a.base, "bin")), mode="r:").extractall(tmp, filter="data")
        base_env = dict(os.environ, MI_DEFENSE_IMPL_BIN=os.path.join(tmp, "bin"))
        fixed_env = {k: v for k, v in os.environ.items() if k != "MI_DEFENSE_IMPL_BIN"}
        rows, ok = [], True
        for fid, node in TESTS:
            rc_b, why_b = pytest_node(node, base_env)
            rc_f, why_f = pytest_node(node, fixed_env)
            good = rc_b != 0 and rc_f == 0
            ok &= good
            rows.append((fid, node, "FAIL" if rc_b else "pass", "pass" if rc_f == 0 else "FAIL", why_b if rc_b else why_f))
    out = [f"pipeline_commit: {head}", f"baseline_commit: {a.base}",
           f"working_tree_changes_in_bin_hmms_tests: {'yes' if dirty else 'no'}",
           "finding\ttest\tbaseline\tfixed\tbaseline failure (first assertion line)"]
    out += ["\t".join(r) for r in rows]
    out.append(f"RESULT: {'all listed tests fail on the baseline and pass on the fix' if ok else 'MISMATCH'}")
    text = "\n".join(out) + "\n"
    print(text, end="")
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
