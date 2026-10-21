"""tools/calibration_reproduction.py and check_tiers' acceptance of a reproduction of the calibration of record after
pinned calibration code changed: evidence tables byte-identical, raw search records identical after decompression
(gzip time stamps ignored), manifests equal except run stamps and the digests of the code that changed."""
import gzip
import hashlib
import os
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools"))
import calibration_reproduction as cr  # noqa: E402
import check_tiers as ct  # noqa: E402

REC, REP = "a" * 40, "b" * 40


def outputs(root, mtime, grid="evalue\tD\n1e-05\t0.23\n"):
    out, work = root / "evidence", root / "work"
    (work / "host_genes").mkdir(parents=True)
    out.mkdir()
    for k in ct.CAL_FILES:
        (out / f"archrep_calibration_{k}.tsv").write_text(grid if k == "grid" else f"{k}\n1\n")
    for f in ("records.jsonl.gz", "pairs.jsonl.gz"):
        with open(work / f, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", mtime=mtime) as gz:
            gz.write(b'{"set":"P","target":"x"}\n')
    (work / "meta.json").write_text('{"n": 1}')
    (work / "host_genes" / "H1.faa").write_text(">a\nMK\n")
    return str(out), str(work)


def test_compare_ignores_gzip_stamps_and_finds_a_changed_table(tmp_path):
    ro, rw = outputs(tmp_path / "rec", 1)
    po, pw = outputs(tmp_path / "rep", 2)
    assert open(os.path.join(rw, "pairs.jsonl.gz"), "rb").read() != open(os.path.join(pw, "pairs.jsonl.gz"), "rb").read()
    df = cr.compare(ro, rw, po, pw)
    assert set(df["status"]) == {"identical"}
    assert set(df["file"]) == {f"archrep_calibration_{k}.tsv" for k in ct.CAL_FILES if k != "manifest"} | \
        set(ct.CAL_RAW)
    with open(os.path.join(po, "archrep_calibration_grid.tsv"), "a") as fh:
        fh.write("1e-10\t0.20\n")
    os.remove(os.path.join(pw, "meta.json"))
    st = dict(zip(*[cr.compare(ro, rw, po, pw)[c] for c in ("file", "status")]))
    assert st["archrep_calibration_grid.tsv"] == "differs" and st["meta.json"] == "only_record"
    assert cr.main(["--record-out", ro, "--record-work", rw, "--repro-out", po, "--repro-work", pw,
                    "--out", str(tmp_path / "c.tsv")]) == 1


def test_check_accepts_only_a_faithful_reproduction(tmp_path, monkeypatch):
    ev = tmp_path / "ev"
    ro, rw = outputs(tmp_path / "rec", 1)
    po, pw = outputs(tmp_path / "rep", 2)
    ev.mkdir()
    for k in ct.CAL_FILES:
        if k != "manifest":
            (ev / f"archrep_calibration_{k}.tsv").write_bytes(open(os.path.join(ro, f"archrep_calibration_{k}.tsv"),
                                                                   "rb").read())
    monkeypatch.setattr(ct, "EVID", str(ev))
    fixed = "bin/archaeal_replication.py"

    def git_ok(*args):            # the fix changed one pinned file between the record and the reproduction
        if args[0] == "diff" and fixed in args and REC in args:
            return False
        return True
    monkeypatch.setattr(ct, "_git_ok", git_ok)
    cur = {rel: hashlib.sha256(open(os.path.join(REPO, rel), "rb").read()).hexdigest() for rel in ct.CAL_PINNED}
    rec = {"code_commit": REC, "hostname": "node606", "sge_job_id": "1", "nslots": "12", "cpus": "12",
           "input_db": "/db", "const_MARGIN": "0.0", "n_records": "24109", "started_utc": "T0",
           "sha256_work/pairs.jsonl.gz": "p0", **{f"sha256_{r}": v for r, v in cur.items()}}
    rec[f"sha256_{fixed}"] = "old"

    def check(rep_changes=None, table=None):
        rep = dict(rec, code_commit=REP, hostname="node527", sge_job_id="2", nslots="4", cpus="4", started_utc="T1",
                   **{"sha256_work/pairs.jsonl.gz": "p1", f"sha256_{fixed}": cur[fixed]})
        rep.update(rep_changes or {})
        pd.DataFrame(sorted(rep.items()), columns=["key", "value"]).to_csv(ev / ct.CAL_REPRO_MANIFEST, sep="\t",
                                                                           index=False)
        df = table if table is not None else cr.compare(ro, rw, po, pw)
        df.to_csv(ev / ct.CAL_REPRO_TABLE, sep="\t", index=False)
        return ct._calibration_reproduction(rec, REC, [fixed])
    assert check() == []
    assert check({"input_db": "/other"}) == ["reproduction manifest differs from the record in ['input_db']"]
    assert any("sha256 differs from the reproduction manifest" in e for e in check({f"sha256_{fixed}": "x"}))
    t = cr.compare(ro, rw, po, pw)
    t.loc[t["file"] == "meta.json", "status"] = "differs"
    assert check(table=t) == ["reproduction differs from the record: ['meta.json differs']"]
    with open(ev / "archrep_calibration_grid.tsv", "a") as fh:          # compared with another record table
        fh.write("x\n")
    assert check() == ["archrep_calibration_grid.tsv: compared with a record table other than the committed one"]
    os.remove(ev / ct.CAL_REPRO_MANIFEST)
    assert "no reproduction" in ct._calibration_reproduction(rec, REC, [fixed])[0]


def test_review_reports_the_reproduction(tmp_path, monkeypatch):
    import make_calibration_review as mcr
    monkeypatch.setattr(mcr, "E", str(tmp_path))
    assert mcr.reproduction({}) == []                                       # no reproduction: no section
    man = {"code_commit": REC, "sha256_bin/archaeal_replication.py": "old", "sha256_tools/archrep_calibrate.py": "t",
           "sha256_work/pairs.jsonl.gz": "p0"}
    rep = dict(man, code_commit=REP, sge_job_id="7", hostname="node527", nslots="4",
               **{"sha256_bin/archaeal_replication.py": "new", "sha256_work/pairs.jsonl.gz": "p1"})
    pd.DataFrame(sorted(rep.items()), columns=["key", "value"]).to_csv(tmp_path / ct.CAL_REPRO_MANIFEST, sep="\t",
                                                                       index=False)
    rows = [{"kind": "table", "file": "archrep_calibration_grid.tsv", "sha256_record": "a", "sha256_reproduction": "a",
             "status": "identical"},
            {"kind": "raw", "file": "meta.json", "sha256_record": "b", "sha256_reproduction": "b", "status": "identical"}]
    pd.DataFrame(rows).to_csv(tmp_path / ct.CAL_REPRO_TABLE, sep="\t", index=False)
    txt = "\n".join(mcr.reproduction(man))
    assert "## Reproduction at later code" in txt and "(`bin/archaeal_replication.py`)" in txt
    assert "commit bbbbbbb (morty SGE job 7 on node527, 4 slots)" in txt and "2 of 2 files identical - the 1 evidence" in txt
