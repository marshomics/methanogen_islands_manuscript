"""cluster/make_tiger_batches.py: SGE batches call bin/run_one_genome.sh, record failures and aggregate.

The generated job scripts are run with bash (SGE directives are comments) in a repository copy with stub tools;
submit_all.sh is run against a stand-in qsub that records its arguments.
"""
import os
import re

import pytest

from calling_helpers import (BASELINE, REPO, base_env, calls, chmod_x, export, gff_rows, make_repo_copy,
                             make_tigerbin, make_toolbin, read_kv, read_tsv, run, seq, stub_db, write_fasta,
                             THREAD_CAPS, env_seen, export_precedes_python)


class Batches:
    def __init__(self, tmp, n=3):
        self.tmp = str(tmp)
        self.repo = make_repo_copy(self.tmp)
        self.toolbin = make_toolbin(self.tmp)
        self.tigerbin = make_tigerbin(self.tmp)
        self.indir = os.path.join(self.tmp, "in")
        self.gids = ["G000%d_i1" % (i + 1) for i in range(n)]
        for i, g in enumerate(self.gids):
            write_fasta(os.path.join(self.indir, g + ".fna"), [("c1", seq(20000, i))])
        self.db = stub_db(self.tmp, "all_genomes", [g + "__c1" for g in self.gids] + ["X__c1"],
                          manifest_rows=self.gids + ["X"])
        self.jobdir = os.path.join(self.tmp, "jobs")
        self.outbase = os.path.join(self.tmp, "out", "per_genome")
        self.env = base_env(self.tmp, self.toolbin)

    def generate(self, *extra):
        cmd = ["python3", os.path.join(self.repo, "cluster", "make_tiger_batches.py"), "--assemblies-dir", self.indir,
               "--jobdir", self.jobdir, "--outbase", self.outbase, "--tiger-db", self.db, "--tiger-bin", self.tigerbin,
               "--leave-one-out", "--batch-size", "2", "--genomes-per-job", "2"] + list(extra)
        return run(cmd, self.env, cwd=self.tmp)

    def script(self, name):
        return os.path.join(self.jobdir, "submit", name)


@pytest.fixture
def bat(tmp_path):
    return Batches(tmp_path)


def test_batch_jobs_run_the_pipeline_runner(bat):
    """CC-26: each SGE batch job runs bin/run_one_genome.sh (no embedded stale copy): every genome gets the done
    marker, and TIGER calls are kept although Islander found nothing (the old copy's islander gate discarded
    them)."""
    r = bat.generate()
    assert r.returncode == 0, r.stderr
    text = open(bat.script("tiger_b001.sh")).read()
    assert re.search(r"^RUNNER=.*/bin/run_one_genome\.sh$", text, re.M)
    assert "islander.pl" not in text and "resolve3.pl" not in text and "typing.pl" not in text
    for b in ("tiger_b001.sh", "tiger_b002.sh"):
        rr = run(["bash", bat.script(b)], bat.env, cwd=bat.tmp)
        assert rr.returncode == 0, rr.stdout + rr.stderr
    for g in bat.gids:
        st = read_kv(os.path.join(bat.outbase, g, "status.tsv"))
        assert st["outcome"] == "ok" and st["rc_islander"] == "0"
        assert gff_rows(os.path.join(bat.outbase, g, "islesFinal.gff")) == 1
        assert open(os.path.join(bat.outbase, g, "loo_db.ids")).read().split().count(g + "__c1") == 0
    ledger = [l.split("\t") for l in open(os.path.join(bat.jobdir, "failed", "batch_001.exit_codes.tsv"))]
    assert sorted(x[0] for x in ledger) == ["0", "0"]


def test_batch_failures_are_recorded_and_fail_the_job(bat):
    """CC-26: a failing genome is listed in failed/batch_NNN.list, the batch job exits 1, and the aggregation job
    (collect.sh) writes failed.list, runs collect_islands.py on exactly the submitted genomes and exits 1."""
    assert bat.generate().returncode == 0
    env = dict(bat.env, STUB_FAIL_ISLANDER="G0002_i1")
    r1 = run(["bash", bat.script("tiger_b001.sh")], env, cwd=bat.tmp)
    r2 = run(["bash", bat.script("tiger_b002.sh")], env, cwd=bat.tmp)
    assert r1.returncode == 1 and r2.returncode == 0
    failed = open(os.path.join(bat.jobdir, "failed", "batch_001.list")).read().split()
    assert failed == [os.path.join(bat.indir, "G0002_i1.fna")]
    rc = run(["bash", bat.script("collect.sh")], env, cwd=bat.tmp)
    assert rc.returncode == 1
    fl = read_tsv(os.path.join(bat.jobdir, "failed.list"))
    assert [f["genome_file"] for f in fl] == failed and fl[0]["exit_status"] == "1"
    col = calls(env, "collect_islands.py")
    assert len(col) == 1
    args = col[0]["args"]
    glist = args[args.index("--genome-list") + 1]
    assert sorted(open(glist).read().split()) == sorted(os.path.join(bat.indir, g + ".fna") for g in bat.gids)


def test_submit_all_holds_the_collect_job(bat):
    """CC-26: submit_all.sh submits every batch and then the aggregation job with -hold_jid on all batch ids."""
    assert bat.generate().returncode == 0
    qlog = os.path.join(bat.tmp, "qsub.log")
    q = os.path.join(bat.toolbin, "qsub")
    with open(q, "w") as fh:
        fh.write('#!/bin/sh\necho "$*" >> %s\nn=$(wc -l < %s | tr -d " ")\necho "10$n"\n' % (qlog, qlog))
    chmod_x(q)
    r = run(["bash", os.path.join(bat.jobdir, "submit_all.sh")], bat.env, cwd=bat.tmp)
    assert r.returncode == 0, r.stderr
    lines = open(qlog).read().splitlines()
    assert len(lines) == 3 and lines[0].endswith("tiger_b001.sh") and lines[1].endswith("tiger_b002.sh")
    assert "-hold_jid 101,102" in lines[2] and lines[2].endswith("collect.sh")


def test_no_personal_or_site_defaults(bat, tmp_path):
    """CC-27: no e-mail is sent unless --email is given (no -m/-M directives), paths are required arguments, and the
    script carries no personal address or site-specific default paths."""
    src_path = export("cluster/make_tiger_batches.py", str(tmp_path / "src")) if BASELINE else \
        os.path.join(REPO, "cluster", "make_tiger_batches.py")
    src = open(src_path).read()
    assert "/ebio/" not in src
    assert not re.search(r"[A-Za-z0-9._-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}", src)
    assert bat.generate().returncode == 0
    text = open(bat.script("tiger_b001.sh")).read()
    assert "#$ -M" not in text and "#$ -m" not in text
    assert "bashrc" not in text and "mamba activate" not in text
    assert bat.generate("--email", "someone@example.org").returncode == 0
    text = open(bat.script("tiger_b001.sh")).read()
    assert "#$ -M someone@example.org" in text and "#$ -m eab" in text
    r = run(["python3", os.path.join(bat.repo, "cluster", "make_tiger_batches.py"), "--assemblies-dir", bat.indir,
             "--tiger-db", bat.db], bat.env)
    assert r.returncode == 2 and "--jobdir" in r.stderr


def test_genome_ids_follow_the_contract(bat):
    """CC-09: batches use the contract genome id (X.fasta -> X) and refuse two files with the same id."""
    write_fasta(os.path.join(bat.indir, "G0001_i1.fasta"), [("c1", seq(1000))])
    r = bat.generate()
    assert r.returncode == 1 and "more than one file" in r.stderr
    os.remove(os.path.join(bat.indir, "G0001_i1.fna"))
    assert bat.generate().returncode == 0
    rr = run(["bash", bat.script("tiger_b001.sh")], bat.env, cwd=bat.tmp)
    assert rr.returncode == 0, rr.stdout + rr.stderr
    assert read_kv(os.path.join(bat.outbase, "G0001_i1", "status.tsv"))["gid"] == "G0001_i1"


def test_batch_and_collect_jobs_cap_thread_pools(bat):
    """CC-26: the generated batch and collect jobs export the thread-pool caps (OpenBLAS, MKL, malloc arenas) before
    any Python runs: under the default --h-vmem 8G a 1-slot job otherwise fails as soon as numpy starts OpenBLAS's
    per-core threads (seen on morty). The runner and collect_islands.py see them; the submitting environment wins."""
    assert bat.generate().returncode == 0
    for name in ("tiger_b001.sh", "tiger_b002.sh", "collect.sh"):
        assert export_precedes_python(bat.script(name)), name
        text = open(bat.script(name)).read()
        assert text.index("export OPENBLAS_NUM_THREADS=") < (text.index("RUNNER=") if "RUNNER=" in text else len(text))
    log = os.path.join(bat.tmp, "env.log")
    env = {k: v for k, v in bat.env.items() if k not in THREAD_CAPS}
    env.update(STUB_ENV_LOG=log, STUB_ENV_KEYS=",".join(sorted(THREAD_CAPS)))
    for b in ("tiger_b001.sh", "tiger_b002.sh"):
        rr = run(["bash", bat.script(b)], env, cwd=bat.tmp)
        assert rr.returncode == 0, rr.stdout + rr.stderr
    rr = run(["bash", bat.script("collect.sh")], dict(env, OPENBLAS_NUM_THREADS="2"), cwd=bat.tmp)
    assert rr.returncode == 0, rr.stdout + rr.stderr
    seen = env_seen(log)
    runner_steps = [d for n, d in seen if n in ("islander.pl", "tiger.pl")]
    collect = [d for n, d in seen if n == "collect_islands.py"]
    assert len(runner_steps) == 2 * len(bat.gids) and all(d == THREAD_CAPS for d in runner_steps), seen
    assert collect and all(d["OPENBLAS_NUM_THREADS"] == "2" and d["MKL_NUM_THREADS"] == "1" and
                           d["MALLOC_ARENA_MAX"] == "4" for d in collect), collect
