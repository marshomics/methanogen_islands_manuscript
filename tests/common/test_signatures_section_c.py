"""tools/check_signatures.py section C (L10, CC-08, CC-26): the judges on synthetic evidence in the layouts written
by tests/integration/latent_calling.sh -- the original runner (islander.gff in the genome directory, rc only in the
run.log done line, 'FAILED: path' failed list) and the current one (islander/, status.tsv, headed failed.list, batch
ledger). Each judge must report DETECTED / ABSENT on the matching side, NOT_MEASURABLE when its trigger did not occur,
and catch a regression in the current layout.
"""
import hashlib
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import check_signatures as C  # noqa: E402
import signatures as S  # noqa: E402

GFF_ROW = "c1\t{src}\tisland\t{L}\t{R}\t7.5\t+\t.\tID=i{L};coord=c1/{L}-{R}\n"
G3 = ["gA", "gB", "gC"]


def put(base, rel, text=""):
    p = os.path.join(base, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as fh:
        fh.write(text)
    return p


def gff(*spans, src="TIGER"):
    return "##gff-version 3\n" + "".join(GFF_ROW.format(src=src, L=L, R=R) for L, R in spans)


def listing(side, extra=()):
    """files.tsv as the harness writes it: every file under the side directory, plus listed-only paths."""
    rels = sorted({os.path.relpath(os.path.join(r, f), side) for r, _, fs in os.walk(side) for f in fs} | set(extra))
    put(side, "files.tsv", "".join(f"{x}\t1\n" for x in rels if x != "files.tsv"))


# ----------------------------------------------------------------------------- L10
def l10_side(tmp, ran, failed=(), rc=0, islands=2, shell_msgs=0):
    side = str(tmp)
    put(side, "genomes.txt", "\n".join(G3) + "\n")
    put(side, "rc.txt", f"{rc}\n")
    put(side, "driver.log", "rel/per_genome/gA/run.log: No such file or directory\n" * shell_msgs)
    extra = []
    for g in G3:
        extra.append(f"rel/per_genome/{g}/genome.fa")
        if g in ran:
            extra += [f"rel/per_genome/{g}/genome.island.merge.gff", f"rel/per_genome/{g}/islander/islander.gff"]
            put(side, f"rel/per_genome/{g}/islesFinal.gff", gff(*[(100 * k, 100 * k + 50) for k in range(1, islands + 1)]))
    if failed:
        put(side, "rel/logs/failed.list", "gid\tinput\toutcome\tlog\n" + "".join(f"{g}\tx\tfailed\ty\n" for g in failed))
    listing(side, extra)
    return side


def test_l10_detected_when_no_caller_ran_and_nothing_failed(tmp_path):
    r = C.judge_l10(l10_side(tmp_path, ran=(), shell_msgs=3))
    assert r.state == S.DETECTED and "3 'No such file or directory'" in r.detail


def test_l10_absent_when_callers_ran_everywhere(tmp_path):
    r = C.judge_l10(l10_side(tmp_path, ran=G3))
    assert r.state == S.ABSENT and r.numbers["n_islands"] == 6


@pytest.mark.parametrize("kw", [dict(ran=("gA",)), dict(ran=G3, failed=("gB",)), dict(ran=G3, rc=1),
                                dict(ran=(), failed=("gA",))])
def test_l10_mixed_or_loud_outcomes_are_not_measurable(tmp_path, kw):
    assert C.judge_l10(l10_side(tmp_path, **kw)).state == S.NOT_MEASURABLE


def test_l10_needs_every_genome_staged(tmp_path):
    side = l10_side(tmp_path, ran=())
    put(side, "files.tsv", "rel/per_genome/gA/genome.fa\t1\n")
    assert C.judge_l10(side).state == S.NOT_MEASURABLE


# ----------------------------------------------------------------------------- CC-08
def cc08_side(tmp, layout, rc_isl, rc, outcome=None, fired=True):
    side = str(tmp)
    put(side, "genomes.txt", "NRC\n")
    put(side, "rc.txt", f"{rc}\n")
    put(side, "shim_calls.tsv", ("1\tfail\t/w/islander\n" if fired else "") + "2\treal\t/w\n")
    msg = "Command 'tater.pl genome.fa' failed with error message\n"
    if layout == "original":
        put(side, "per_genome/NRC/run.log", msg + f"=== NRC  done now  (rc islander={rc_isl} tiger=0 resolve=0 typing=0) ===\n")
    else:
        put(side, "per_genome/NRC/run.log", msg + f"=== NRC  done now  (rc islander={rc_isl} tiger=NA resolve=NA typing=NA) "
                                                  f"outcome={outcome} ===\n")
        put(side, "per_genome/NRC/status.tsv", f"key\tvalue\nrc_islander\t{rc_isl}\noutcome\t{outcome}\n")
    listing(side)
    return side


def test_cc08_detected_on_the_original_runner(tmp_path):
    r = C.judge_cc08(cc08_side(tmp_path, "original", rc_isl="0", rc=0))
    assert r.state == S.DETECTED and "1 'failed with error message'" in r.detail


def test_cc08_absent_when_the_failure_reaches_the_runner(tmp_path):
    r = C.judge_cc08(cc08_side(tmp_path, "current", rc_isl="1", rc=1, outcome="failed"))
    assert r.state == S.ABSENT and "rc islander=1" in r.detail


def test_cc08_catches_a_regression_in_the_current_layout(tmp_path):
    assert C.judge_cc08(cc08_side(tmp_path, "current", rc_isl="0", rc=0, outcome="ok")).state == S.DETECTED


def test_cc08_not_measurable_without_the_trigger(tmp_path):
    r = C.judge_cc08(cc08_side(tmp_path, "original", rc_isl="0", rc=0, fired=False))
    assert r.state == S.NOT_MEASURABLE and "never failed" in r.detail


def test_cc08_not_measurable_when_unrecorded(tmp_path):
    side = cc08_side(tmp_path, "original", rc_isl="0", rc=0)
    put(side, "per_genome/NRC/run.log", "no done line\n")
    assert C.judge_cc08(side).state == S.NOT_MEASURABLE


# ----------------------------------------------------------------------------- CC-26
def cc26_side(tmp, layout, islander=(), tiger=((10, 90), (200, 300)), final=None, rc=0, ledger="0"):
    side = str(tmp)
    g = "V107"
    put(side, "genomes.txt", g + "\n")
    put(side, "rc.txt", f"{rc}\n")
    isl = "islander.gff" if layout == "original" else "islander/islander.gff"
    put(side, f"per_genome/{g}/{isl}", gff(*islander, src="Islander"))
    put(side, f"per_genome/{g}/genome.island.merge.gff", gff(*tiger))
    if final is not None:
        put(side, f"per_genome/{g}/islesFinal.gff", gff(*final))
    if layout == "original":
        put(side, "jobs/run_tiger_islander.sh", "#!/bin/bash\n")
    else:
        put(side, "jobs/submit/tiger_b001.sh", "#!/bin/bash\nRUNNER=/r/bin/run_one_genome.sh\n")
        put(side, "jobs/failed/batch_001.exit_codes.tsv", f"{ledger}\t/in/{g}.fna\n")
    listing(side)
    return side


def test_cc26_detected_when_tiger_calls_are_dropped_silently(tmp_path):
    r = C.judge_cc26(cc26_side(tmp_path, "original"))
    assert r.state == S.DETECTED and "not written" in r.detail and "run_tiger_islander.sh" in r.detail


def test_cc26_absent_when_tiger_calls_reach_islesfinal(tmp_path):
    r = C.judge_cc26(cc26_side(tmp_path, "current", final=((10, 90), (200, 300))))
    assert r.state == S.ABSENT and r.numbers["n_kept"] == 2 and "bin/run_one_genome.sh" in r.detail


def test_cc26_catches_a_regression_in_the_current_layout(tmp_path):
    assert C.judge_cc26(cc26_side(tmp_path, "current", final=())).state == S.DETECTED


@pytest.mark.parametrize("kw", [dict(islander=((5, 50),)), dict(tiger=()), dict(rc=1), dict(ledger="1", layout="current")])
def test_cc26_not_measurable_without_trigger_or_with_a_recorded_failure(tmp_path, kw):
    layout = kw.pop("layout", "original")
    assert C.judge_cc26(cc26_side(tmp_path, layout, **kw)).state == S.NOT_MEASURABLE


def test_cc26_not_measurable_when_a_caller_wrote_nothing(tmp_path):
    side = cc26_side(tmp_path, "original")
    os.remove(os.path.join(side, "per_genome", "V107", "islander.gff"))
    listing(side)
    assert C.judge_cc26(side).state == S.NOT_MEASURABLE


# ----------------------------------------------------------------------------- section C provenance
def evidence(root, info_over=None):
    ev = os.path.join(str(root), "latent_calling")
    l10_side(os.path.join(ev, "L10", "before"), ran=())
    l10_side(os.path.join(ev, "L10", "after"), ran=G3)
    cc08_side(os.path.join(ev, "CC-08", "before"), "original", rc_isl="0", rc=0)
    cc08_side(os.path.join(ev, "CC-08", "after"), "current", rc_isl="1", rc=1, outcome="failed")
    cc26_side(os.path.join(ev, "CC-26", "before"), "original")
    cc26_side(os.path.join(ev, "CC-26", "after"), "current", final=((10, 90),))
    info = {"pipeline_commit": "a" * 40, "tracked_changes": "0", "baseline_commit": S.BASELINE,
            "base_tree_files_differing_from_original": "0"}
    info.update(info_over or {})
    put(ev, "info.tsv", "key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in info.items()))
    rels = sorted(os.path.relpath(os.path.join(r, f), ev) for r, _, fs in os.walk(ev) for f in fs)
    put(ev, "MANIFEST.sha256", "".join(f"{hashlib.sha256(open(os.path.join(ev, x), 'rb').read()).hexdigest()}  {x}\n"
                                       for x in rels))
    return ev


def test_section_c_passes_matched_pairs(tmp_path, monkeypatch):
    monkeypatch.setattr(C.R, "check_fresh", lambda info: [])
    evidence(tmp_path)
    rows, problems = C.section_C(str(tmp_path))
    assert problems == [] and [r["verdict"] for r in rows] == ["PASS"] * 3


@pytest.mark.parametrize("over,needle", [({"baseline_commit": "b" * 40}, "baseline_commit"),
                                         ({"base_tree_files_differing_from_original": "2"}, "differs from the original")])
def test_section_c_rejects_a_before_tree_that_is_not_the_original(tmp_path, monkeypatch, over, needle):
    monkeypatch.setattr(C.R, "check_fresh", lambda info: [])
    evidence(tmp_path, over)
    _, problems = C.section_C(str(tmp_path))
    assert any(needle in p for p in problems)


def test_section_c_rejects_edited_evidence_and_stale_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(C.R, "check_fresh", lambda info: ["pipeline files changed since the run commit (stale; re-run)"])
    ev = evidence(tmp_path)
    put(ev, "CC-08/before/rc.txt", "1\n")
    rows, problems = C.section_C(str(tmp_path))
    assert any("checksum mismatch" in p for p in problems) and any("stale" in p for p in problems)
    assert [r["verdict"] for r in rows if r["id"] == "CC-08"] == ["FAIL"]
