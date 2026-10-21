"""tools/tier_validation.py: selection of a confirmation set disjoint from the earlier set (decoy windows FLANK bp
apart from its windows and from every island call; viruses of the earlier set excluded, the same Virus-Host DB
download reused); reuse of earlier searches with some steps re-run (--rerun-steps: kept steps must come from the named
commit, re-run steps' earlier outputs set aside and compared); check_tiers' per-step check of a kept step's code."""
import hashlib
import os
import random
import sys

import pytest

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import tier_validation as tv  # noqa: E402


def run_dir(tmp_path):
    rd = tmp_path / "run"
    for g in ("G1", "G2"):
        d = rd / "per_genome" / g
        d.mkdir(parents=True)
        (d / "genome.fa").write_text(">%s_c1\n%s\n" % (g, "ACGT" * 50000))      # 200 kb contig
    (rd / "results").mkdir()
    pd.DataFrame([dict(accession="G1", replicon="G1_c1", start=50000, end=60000, length_bp=10001, qc_pass="1",
                       coord="G1_c1/50000-60000"),
                  dict(accession="G2", replicon="G2_c1", start=10000, end=13000, length_bp=3001, qc_pass="1",
                       coord="G2_c1/10000-13000")]).to_csv(rd / "results" / "island_calls.tsv", sep="\t", index=False)
    return str(rd)


def apart(a, b, flank):
    return a["genome"] != b["genome"] or a["end"] + flank < b["start"] or b["end"] + flank < a["start"]


def test_confirmation_decoys_are_disjoint(tmp_path, monkeypatch):
    monkeypatch.setattr(tv, "N_DECOYS", 12)
    rd = run_dir(tmp_path)
    first, _ = tv.select_decoys(rd, random.Random(1))
    second, _ = tv.select_decoys(rd, random.Random(1 + tv.CONFIRM_SEED_OFFSET), first, "VC")
    assert len(second) == 12 and all(e.startswith("VC") for e in second["element"])
    island = [dict(genome="G1", start=50000, end=60000), dict(genome="G2", start=10000, end=13000)]
    for b in second.to_dict("records"):
        assert all(apart(a, b, tv.FLANK) for a in first.to_dict("records"))
        assert all(apart(i, b, tv.FLANK) for i in island)


def test_confirmation_viruses_exclude_the_first_set_and_reuse_the_download(tmp_path):
    rows = []
    for i in range(14):
        rows.append({"virus name": "v%d" % i, "refseq id": "NC_%06d" % i, "host name": "h",
                     "virus lineage": "Viruses; Duplodnaviria; Fam%sviridae" % ("A" if i < 12 else "B"),
                     "host lineage": "cellular organisms; Archaea; Methanobacteriota; Methanobacteria"})
    vh = tmp_path / "vhdb.tsv"
    pd.DataFrame(rows).to_csv(vh, sep="\t", index=False)
    w1, w2 = tmp_path / "w1", tmp_path / "w2"
    w1.mkdir(); w2.mkdir()
    first, i1 = tv.select_viruses(str(w1), random.Random(3), vhdb=str(vh))
    assert len(first) == 10 + 2                                         # PER_FAMILY 10 of FamA, both FamB
    second, i2 = tv.select_viruses(str(w2), random.Random(3 + 2 + tv.CONFIRM_SEED_OFFSET),
                                   frozenset(first["element"]), str(vh))
    assert set(second["element"]).isdisjoint(first["element"]) and len(second) == 2
    assert i2["virushostdb_sha256"] == i1["virushostdb_sha256"] and i2["downloaded_utc"].startswith("reused")


C0, C1, C2 = "0" * 40, "1" * 40, "2" * 40
NAMES = ["mge_screen", "archaeal_replication", "replication_arcogs_search"]


def work_with_manifest(tmp_path, steps, commit=C1):
    w = tmp_path / "w"
    for n in NAMES:
        f = w / tv.STEP_NEED[n]
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("key\tvalue\nx\t1\n")
    rows = [("code_commit", commit)] + [("step_" + n, v) for n, v in steps.items()]
    pd.DataFrame(rows, columns=["key", "value"]).to_csv(w / "classify_manifest.tsv", sep="\t", index=False)
    return str(w)


def test_plan_searches_reruns_named_steps_and_keeps_the_others(tmp_path):
    w = work_with_manifest(tmp_path, {"mge_screen": "reused from code %s: rc=0 seconds=6538.7" % C0,
                                      "archaeal_replication": "reused from code %s: rc=0 seconds=396.9" % C0,
                                      "replication_arcogs_search": "rc=0 seconds=148.3"}, commit=C1)
    run, reused, origin = tv.plan_searches(w, NAMES, C0, ["archaeal_replication", "replication_arcogs_search"])
    assert run == ["archaeal_replication", "replication_arcogs_search"]
    assert reused == [("step_mge_screen", "reused from code %s: rc=0 seconds=6538.7" % C0)]
    assert origin == {"archaeal_replication": (C0, "rc=0 seconds=396.9"),
                      "replication_arcogs_search": (C1, "rc=0 seconds=148.3")}
    assert tv.plan_searches(w, NAMES, "", [""]) == (NAMES, [], {})          # no reuse: every search runs
    with pytest.raises(SystemExit, match="outputs from other code"):         # a kept step from another commit
        tv.plan_searches(w, NAMES, C0, ["archaeal_replication"])
    with pytest.raises(SystemExit, match="needs --reuse-searches"):
        tv.plan_searches(w, NAMES, "", ["archaeal_replication"])
    with pytest.raises(SystemExit, match="unknown step"):
        tv.plan_searches(w, NAMES, C0, ["archaeal_replicaton"])
    os.remove(os.path.join(w, tv.STEP_NEED["mge_screen"]))
    with pytest.raises(SystemExit, match="missing"):                         # a kept step needs its outputs
        tv.plan_searches(w, NAMES, C0, ["archaeal_replication", "replication_arcogs_search"])


def test_set_aside_and_compare_rerun_outputs(tmp_path):
    w = tmp_path / "w"
    d = w / "archaeal_replication"
    d.mkdir(parents=True)
    (d / "archrep_manifest.tsv").write_text("key\tvalue\nfinished_utc\tT0\nn_hits\t5\n")
    (d / "hits.tsv").write_text("a\tb\n1\t2\n")
    (d / "old_only.tsv").write_text("x\n")
    keep = tv.set_aside(str(w), "archaeal_replication", C0)
    assert keep.endswith("archaeal_replication.from_0000000") and not d.exists()
    d.mkdir()
    (d / "archrep_manifest.tsv").write_text("key\tvalue\nfinished_utc\tT1\nn_hits\t5\n")
    (d / "hits.tsv").write_text("a\tb\n1\t2\n")
    (d / "partial.tsv").write_text("y\n")
    assert tv.set_aside(str(w), "archaeal_replication", C0) == keep           # interrupted attempt: kept, partial gone
    assert not d.exists() and os.path.isfile(os.path.join(keep, "old_only.tsv"))
    d.mkdir()
    (d / "archrep_manifest.tsv").write_text("key\tvalue\nfinished_utc\tT1\nn_hits\t5\n")
    (d / "hits.tsv").write_text("a\tb\n1\t2\n2\t3\n")
    (d / "new_only.tsv").write_text("z\n")
    rows = {r["file"]: (r["status"], r["detail"]) for r in tv.compare_outputs("archaeal_replication", keep, str(d))}
    assert rows == {"archrep_manifest.tsv": ("differs", "keys finished_utc"),
                    "hits.tsv": ("differs", "lines only before 0, only after 1"),
                    "new_only.tsv": ("only_after", ""), "old_only.tsv": ("only_before", "")}


def test_check_tiers_checks_a_kept_step_against_its_own_code(tmp_path, monkeypatch):
    import check_tiers as ct
    vs, ev = tmp_path / "sets", tmp_path / "evidence"
    vs.mkdir(); ev.mkdir()
    for f in ("decoys.tsv", "plasmids.tsv", "viruses.tsv", "selection_manifest.tsv"):
        (vs / f).write_text("element\n")
    for k in ("results", "summary", "gates"):
        (ev / ("validation_%s.tsv" % k)).write_text("set\tmge_category\tmge_tier\n")
    monkeypatch.setattr(ct, "EVID", str(ev))
    monkeypatch.setattr(ct, "VSETS", str(vs))
    changed = {"bin/archaeal_replication.py"}                                 # changed between C0 and C2

    def git_ok(*args):
        return not (args[0] == "diff" and C0 in args and changed & set(args))
    monkeypatch.setattr(ct, "_git_ok", git_ok)

    def errors(steps):
        man = [("code_commit", C2), ("hostname", "node527"), ("sge_job_id", "1"), ("nslots", "8")] + \
            [("sha256_validation_sets/%s" % f, hashlib.sha256((vs / f).read_bytes()).hexdigest())
             for f in ("decoys.tsv", "plasmids.tsv", "viruses.tsv", "selection_manifest.tsv")] + \
            [("step_" + n, v) for n, v in steps.items()]
        pd.DataFrame(man, columns=["key", "value"]).to_csv(ev / "validation_manifest.tsv", sep="\t", index=False)
        return ct._validation_common("", str(vs))[2]
    kept = "reused from code %s: rc=0 seconds=1" % C0
    assert errors({"mge_screen": kept, "archaeal_replication": "rc=0 seconds=2",
                   "replication_arcogs_search": "rc=0 seconds=3", "classify_mge": "rc=0 seconds=4"}) == []
    e = errors({"mge_screen": kept, "archaeal_replication": kept, "replication_arcogs_search": "rc=0 seconds=3"})
    assert e == ["step_archaeal_replication: its search code changed between %s and %s" % (C0[:10], C2[:10])]
    assert ct.STEP_CODE["mge_screen"] == ["bin/run_mge_screen.sh", "environment-mge.yml"]
