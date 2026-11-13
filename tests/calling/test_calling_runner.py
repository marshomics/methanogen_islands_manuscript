"""bin/run_one_genome.sh: done marker, restart semantics, paths, leave-one-out, TIGER mode, replicon evidence,
working directories and failure propagation (contract section 2).

The runner is exercised with the TIGER stubs of tests/calling/stubs/tiger and the BLAST stubs (sequence ids
instead of databases). In baseline mode (MI_CALLING_BASELINE=1) the base commit's runner is used.
"""
import os

import pytest

from calling_helpers import (BASELINE, REPO, base_env, calls, export, gff_rows, make_tigerbin, make_toolbin,
                             opt_value, read_kv, read_tsv, run, seq, stub_db, write_fasta, THREAD_CAPS, env_seen,
                             export_precedes_python)

STATUS_KEYS = ["gid", "input", "tax", "nickname", "tiger_mode", "rc_islander", "rc_tiger", "rc_resolve", "rc_typing",
               "n_islands", "outcome", "finished_at", "pipeline_commit"]


class Rig:
    """One temporary installation: stub tools, stub TIGER, a reference DB and an output base."""

    def __init__(self, tmp, db_ids=None, manifest=None):
        self.tmp = str(tmp)
        self.toolbin = make_toolbin(self.tmp)
        self.tigerbin = make_tigerbin(self.tmp)
        self.runner = (export("bin/run_one_genome.sh", os.path.join(self.tmp, "base")) if BASELINE
                       else os.path.join(REPO, "bin", "run_one_genome.sh"))
        self.outbase = os.path.join(self.tmp, "out", "per_genome")
        ids = db_ids if db_ids is not None else ["other__c1", "other__c2"]
        self.db = stub_db(self.tmp, "ref", ids, manifest)
        self.env = base_env(self.tmp, self.toolbin, self.tigerbin, OUTBASE=self.outbase, TIGER_DB=self.db,
                            TIGER_BIN=self.tigerbin, LEAVE_ONE_OUT="0", MI_PIPELINE_COMMIT="0123456789abcdef")

    def genome(self, name, contigs=1, gz=False, size=30000):
        recs = [("c%d" % (i + 1), seq(size, i)) for i in range(contigs)]
        return write_fasta(os.path.join(self.tmp, "in", name), recs, gz=gz)

    def run(self, genome, cwd=None, **env):
        e = dict(self.env)
        e.update({k: str(v) for k, v in env.items()})
        return run(["bash", self.runner, genome], e, cwd=cwd or self.tmp)

    def wd(self, gid):
        return os.path.join(self.outbase, gid)

    def status(self, gid):
        p = os.path.join(self.wd(gid), "status.tsv")
        assert os.path.exists(p), "no done marker %s" % p
        return read_kv(p)

    def calls(self, name=None):
        return calls(self.env, name)


@pytest.fixture
def rig(tmp_path):
    return Rig(tmp_path)


@pytest.mark.parametrize("tiger_case", ["empty_merge", "no_integrases"])
def test_zero_island_genome_is_finished_and_skipped(rig, tiger_case):
    """L01: a genome where both callers finish cleanly without calls gets a done marker (outcome no_islands,
    n_islands 0, every rc 0) and an empty islesFinal.gff, and a restart skips it instead of recomputing it."""
    g = rig.genome("G0010_i1.fna")
    env = {"STUB_TIGER_ROWS": 0} if tiger_case == "empty_merge" else {"STUB_TIGER_NOINT": "G0010_i1"}
    r = rig.run(g, **env)
    assert r.returncode == 0, r.stderr
    st = rig.status("G0010_i1")
    assert st["outcome"] == "no_islands" and st["n_islands"] == "0"
    assert [st[k] for k in ("rc_islander", "rc_tiger", "rc_resolve", "rc_typing")] == ["0", "0", "0", "0"]
    assert gff_rows(os.path.join(rig.wd("G0010_i1"), "islesFinal.gff")) == 0
    r2 = rig.run(g, **env)
    assert r2.returncode == 0 and "[skip]" in r2.stdout
    assert len(rig.calls("islander.pl")) == 1 and len(rig.calls("tiger.pl")) == 1


def test_status_marker_follows_contract(rig):
    """L01: status.tsv has exactly the contract 2.1 keys in order, is the last file written, and records an
    island-bearing genome as ok with its island count."""
    g = rig.genome("G0023_i2.fna")
    r = rig.run(g, STUB_TIGER_ROWS=2, STUB_ISLANDER_ROWS=1)
    assert r.returncode == 0, r.stderr
    lines = [l.rstrip("\n").split("\t") for l in open(os.path.join(rig.wd("G0023_i2"), "status.tsv"))]
    assert lines[0] == ["key", "value"] and [l[0] for l in lines[1:]] == STATUS_KEYS
    st = rig.status("G0023_i2")
    assert st["outcome"] == "ok" and st["n_islands"] == "3" and st["pipeline_commit"] == "0123456789abcdef"
    assert st["input"] == g and st["finished_at"].endswith("Z")
    wd = rig.wd("G0023_i2")
    marker = os.stat(os.path.join(wd, "status.tsv")).st_mtime_ns     # no file is newer (equal stamps allowed)
    assert all(os.stat(os.path.join(wd, f)).st_mtime_ns <= marker for f in os.listdir(wd))
    assert not os.path.exists(os.path.join(wd, ".status.tsv.tmp"))


def test_relative_paths_still_run_the_callers(rig):
    """L10: with a relative OUTBASE and reference DB the callers run and the islands are called; upstream's
    relative log path made the whole caller block a no-op that still 'succeeded' with zero islands."""
    g = rig.genome("G0115_i2.fna")
    rel_out = os.path.relpath(rig.outbase, rig.tmp)
    rel_db = os.path.relpath(rig.db, rig.tmp)
    r = rig.run(os.path.relpath(g, rig.tmp), OUTBASE=rel_out, TIGER_DB=rel_db, STUB_TIGER_ROWS=1)
    assert r.returncode == 0, r.stderr
    st = rig.status("G0115_i2")
    assert st["outcome"] == "ok" and st["n_islands"] == "1" and os.path.isabs(st["input"])
    assert os.path.isfile(os.path.join(rig.wd("G0115_i2"), "run.log"))
    tig = rig.calls("tiger.pl")
    assert len(tig) == 1 and os.path.isabs(opt_value(tig[0]["args"], "-db"))


def test_islander_failure_marks_genome_failed(rig):
    """CC-08, L10: an Islander failure (patched islander.pl exits 1) makes the genome 'failed' with rc_islander 1;
    callers that did not run are NA (not 0); the failed genome is re-run on restart."""
    g = rig.genome("G0315_i2.fna")
    r = rig.run(g, STUB_FAIL_ISLANDER="G0315_i2")
    assert r.returncode == 1
    st = rig.status("G0315_i2")
    assert st["outcome"] == "failed" and st["rc_islander"] == "1"
    assert st["rc_tiger"] == "NA" and st["rc_resolve"] == "NA" and st["n_islands"] == "NA"
    assert not os.path.exists(os.path.join(rig.wd("G0315_i2"), "islesFinal.gff"))
    r2 = rig.run(g)
    assert r2.returncode == 0 and "[skip]" not in r2.stdout
    assert rig.status("G0315_i2")["outcome"] == "ok"


@pytest.mark.parametrize("case,env", [
    ("islander_no_gff", {"STUB_ISLANDER_NOGFF": "1"}),
    ("tiger_no_output", {"STUB_TIGER_NOGFF": "1"}),
    ("tiger_fails", {"STUB_FAIL_TIGER": "G0001_i1"}),
    ("resolve_fails", {"STUB_FAIL_RESOLVE": "1"}),
    ("typing_fails", {"STUB_FAIL_TYPING": "1"}),
    ("typing_drops_rows", {"STUB_TYPING_DROP": "1", "STUB_TIGER_ROWS": "2"}),
])
def test_missing_products_and_failures_are_failures(rig, case, env):
    """CC-08, CC-37, L10: a caller that exits 0 without its product, any non-zero exit, and an islesFinal.gff whose
    row count differs from resolve3.gff are failures (outcome failed, exit 1), never 'no islands'."""
    g = rig.genome("G0001_i1.fna")
    r = rig.run(g, **env)
    assert r.returncode == 1, (case, r.stdout, r.stderr)
    st = rig.status("G0001_i1")
    assert st["outcome"] == "failed", case
    log = open(os.path.join(rig.wd("G0001_i1"), "run.log")).read()
    assert "outcome=failed" in log


def test_islander_and_tiger_use_separate_directories(rig):
    """CC-06: Islander runs in per_genome/<gid>/islander/ and TIGER in per_genome/<gid>/, so TIGER computes its own
    annotation and statistics; both get the same -nickname, and Islander's calls are read from islander/."""
    g = rig.genome("G0042_i1.fna")
    r = rig.run(g, STUB_ISLANDER_ROWS=1, STUB_TIGER_ROWS=1)
    assert r.returncode == 0, r.stderr
    wd = os.path.realpath(rig.wd("G0042_i1"))
    isl, tig = rig.calls("islander.pl")[0], rig.calls("tiger.pl")[0]
    assert os.path.realpath(isl["cwd"]) == os.path.join(wd, "islander")
    assert os.path.realpath(tig["cwd"]) == wd
    assert opt_value(isl["args"], "-nickname") == opt_value(tig["args"], "-nickname") == "G0042_i1"
    res = rig.calls("resolve3.pl")[0]["args"]
    assert res[:3] == ["mixed", "lenient", "genome"] and res[4] == "islander/islander.gff"
    assert os.path.islink(os.path.join(wd, "islander", "genome.fa"))


@pytest.mark.parametrize("fname,gid", [("MyGenome.fasta", "MyGenome"), ("Other.fas.gz", "Other"),
                                       ("GCF_000005845.2_ASM584v2.fa", "GCF_000005845.2_ASM584v2")])
def test_genome_id_strips_every_accepted_extension(rig, fname, gid):
    """CC-09: the genome id is the file name minus .gz and .fna/.fa/.fasta/.fas (contract 2.3), so X.fasta runs
    in per_genome/X/ and is recorded as gid X."""
    g = rig.genome(fname, gz=fname.endswith(".gz"))
    r = rig.run(g)
    assert r.returncode == 0, r.stderr
    assert os.path.isdir(rig.wd(gid)) and rig.status(gid)["gid"] == gid


def test_gzipped_input_is_left_out_of_its_reference_db(tmp_path):
    """L04: with a gzipped input and LEAVE_ONE_OUT=1 the genome's own contigs are removed from the reference DB
    (ids read from the staged, decompressed genome); upstream read the .gz bytes, removed nothing and used the
    full DB."""
    rig = Rig(tmp_path, db_ids=["c1", "c2", "x1", "x2", "x3"])
    g = rig.genome("G0007_i1.fna.gz", contigs=2, gz=True)
    r = rig.run(g, LEAVE_ONE_OUT=1)
    assert r.returncode == 0, r.stderr
    wd = rig.wd("G0007_i1")
    db_used = opt_value(rig.calls("tiger.pl")[0]["args"], "-db")
    assert db_used == os.path.join(wd, "loo_db")
    kept = open(db_used + ".ids").read().split()
    assert kept == ["x1", "x2", "x3"]
    ref = read_kv(os.path.join(wd, "reference_db.tsv"))
    assert ref["n_loo_removed"] == "2" and ref["n_db_sequences"] == "5" and ref["refdb_used"] == db_used


def test_leave_one_out_with_renamed_reference_contigs(tmp_path):
    """L04: pipeline-built DBs name contigs <gid>__<contig> (contract 1); leave-one-out removes exactly this
    genome's contigs, and fails loudly when the DB holds only some of them (another version of the genome)."""
    rig = Rig(tmp_path, db_ids=["G0008_i1__c1", "G0008_i1__c2", "G0009_i1__c1"],
              manifest=["G0008_i1", "G0009_i1"])
    g = rig.genome("G0008_i1.fna", contigs=2)
    r = rig.run(g, LEAVE_ONE_OUT=1)
    assert r.returncode == 0, r.stderr
    assert open(os.path.join(rig.wd("G0008_i1"), "loo_db.ids")).read().split() == ["G0009_i1__c1"]
    g3 = rig.genome("G0009_i1.fna", contigs=2)       # the DB has c1 of this genome but not c2
    r = rig.run(g3, LEAVE_ONE_OUT=1)
    assert r.returncode == 1 and rig.status("G0009_i1")["outcome"] == "failed"
    assert "only 1 of the 2 sequences" in open(os.path.join(rig.wd("G0009_i1"), "run.log")).read()


def test_leave_one_out_fails_when_nothing_is_removed(tmp_path):
    """L04: leave-one-out requested but none of the genome's sequences is in the DB (and no manifest says it is not
    a member) is a failure, not a NOTE followed by a run against the full DB."""
    rig = Rig(tmp_path, db_ids=["x1", "x2"])
    g = rig.genome("G0011_i1.fna")
    r = rig.run(g, LEAVE_ONE_OUT=1)
    assert r.returncode == 1
    assert rig.status("G0011_i1")["outcome"] == "failed"
    assert not rig.calls("tiger.pl")


def info_file(rig, rows):
    p = os.path.join(rig.tmp, "assembly_info.tsv")
    with open(p, "w") as fh:
        fh.write("accession\tcontig\tcircular\treplicon_type\n" + "".join("\t".join(r) + "\n" for r in rows))
    return p


@pytest.mark.parametrize("case", ["draft", "complete_circular", "single_unknown", "single_linear", "requested",
                                  "intact_draft"])
def test_tiger_mode_follows_assembly_evidence(rig, case):
    """L06, CC-06: TIGER runs circleOrigin for genomes whose contigs are all circular (--assembly-info), cross for
    drafts and intact otherwise (upstream: always intact); both callers get the same circularity: the per-contig file
    when it is known, linear for a multi-contig assembly without evidence (upstream declared every draft contig
    circular for Islander), circular for a single sequence."""
    env = {}
    if case in ("draft", "intact_draft"):
        g = rig.genome("G0050_i1.fna", contigs=3)
        if case == "draft":
            want, tcircle, icircle, complete = "cross", None, "L", False
        else:
            env["TIGER_MODE"] = "intact"
            want, tcircle, icircle, complete = "intact", "L", "L", False
    elif case == "complete_circular":
        g = rig.genome("G0050_i1.fna")
        env["ASSEMBLY_INFO"] = info_file(rig, [("G0050_i1", "c1", "Y", "chromosome")])
        want, tcircle, icircle, complete = "circleOrigin", None, "genome.circle", True
    elif case == "single_unknown":
        g = rig.genome("G0050_i1.fna")
        want, tcircle, icircle, complete = "intact", "C", "C", False
    elif case == "single_linear":
        g = rig.genome("G0050_i1.fna")
        env["ASSEMBLY_INFO"] = info_file(rig, [("G0050_i1", "c1", "N", "")])
        want, tcircle, icircle, complete = "intact", "genome.circle", "genome.circle", False
    else:
        g = rig.genome("G0050_i1.fna")
        env["TIGER_MODE"] = "cross"
        want, tcircle, icircle, complete = "cross", None, "C", False
    r = rig.run(g, **env)
    assert r.returncode == 0, r.stderr
    args, iargs = rig.calls("tiger.pl")[0]["args"], rig.calls("islander.pl")[0]["args"]
    assert opt_value(args, "-cross") == want
    assert opt_value(args, "-circle") == tcircle and opt_value(iargs, "-circle") == icircle
    assert ("-complete" in args) == complete and ("-complete" in iargs) == complete
    assert rig.status("G0050_i1")["tiger_mode"] == want
    wd = rig.wd("G0050_i1")
    if icircle == "genome.circle":
        assert open(os.path.join(wd, "genome.circle")).read() == open(os.path.join(wd, "islander", "genome.circle")).read()
    if case == "single_linear":
        assert open(os.path.join(wd, "genome.circle")).read() == "c1\tlinear\n"


def test_replicon_types_come_from_assembly_info(rig):
    """L05, CC-34: replicon types given in --assembly-info (replicon_type) reach both callers as genome.replicons
    (dnaStats.pl reads it), and a complete genome is passed -complete so replicons are categorised."""
    g = rig.genome("G0060_i1.fna", contigs=2)
    info = info_file(rig, [("G0060_i1", "c1", "Y", "chromosome"), ("G0060_i1", "c2", "Y", "plasmid")])
    r = rig.run(g, ASSEMBLY_INFO=info)
    assert r.returncode == 0, r.stderr
    wd = rig.wd("G0060_i1")
    for d in (wd, os.path.join(wd, "islander")):
        assert open(os.path.join(d, "genome.replicons")).read() == "c1\tChr\nc2\tPlm\n"
    assert "-complete" in rig.calls("islander.pl")[0]["args"] and "-complete" in rig.calls("tiger.pl")[0]["args"]


def test_assembly_info_errors_are_reported(rig):
    """L05, L06: --assembly-info rows that do not match the genome (unknown contig, bad flag, unknown type) fail
    the genome with the reason instead of being ignored."""
    g = rig.genome("G0061_i1.fna", contigs=2)
    for rows, msg in ((([("G0061_i1", "c1", "Y", ""), ("G0061_i1", "c9", "Y", "")]), "not in"),
                      (([("G0061_i1", "c1", "yes", ""), ("G0061_i1", "c2", "Y", "")]), "Y or N"),
                      (([("G0061_i1", "c1", "Y", "megaplasmid"), ("G0061_i1", "c2", "Y", "")]), "replicon_type")):
        r = rig.run(g, ASSEMBLY_INFO=info_file(rig, rows))
        assert r.returncode == 1 and msg in r.stderr, (rows, r.stderr)


def test_resolve_logic_is_configurable(rig):
    """CC-35: resolve3.pl's logic is a parameter (RESOLVE_LOGIC / --resolve-logic), lenient by default."""
    g = rig.genome("G0070_i1.fna")
    assert rig.run(g).returncode == 0
    g2 = rig.genome("G0071_i1.fna")
    assert rig.run(g2, RESOLVE_LOGIC="strict").returncode == 0
    logic = [c["args"][1] for c in rig.calls("resolve3.pl")]
    assert logic == ["lenient", "strict"]
    assert rig.run(g2, RESOLVE_LOGIC="relaxed").returncode == 2


def test_changed_parameters_trigger_a_rerun(rig):
    """L01: a finished genome is skipped only when its inputs and parameters are unchanged (params.tsv); a
    different resolve logic, TIGER mode or input content re-runs it."""
    g = rig.genome("G0080_i1.fna")
    assert rig.run(g).returncode == 0
    r = rig.run(g)
    assert "[skip]" in r.stdout
    r = rig.run(g, RESOLVE_LOGIC="strict")
    assert r.returncode == 0 and "[rerun]" in r.stderr and "resolve_logic" in r.stderr
    write_fasta(g, [("c1", seq(30000, 99))])
    r = rig.run(g, RESOLVE_LOGIC="strict")
    assert "[rerun]" in r.stderr and "input_sha256" in r.stderr
    assert len(rig.calls("tiger.pl")) == 3


def test_configuration_errors_leave_no_partial_output(rig):
    """L10: a configuration error (missing reference DB, bad option value) exits 2 before anything is written for
    the genome, so it can never be mistaken for a finished or zero-island genome."""
    g = rig.genome("G0090_i1.fna")
    r = rig.run(g, TIGER_DB=os.path.join(rig.tmp, "db", "missing"))
    assert r.returncode == 2 and "does not exist" in r.stderr
    assert not os.path.exists(rig.wd("G0090_i1"))
    r = rig.run(g, TAX="X")
    assert r.returncode == 2 and not os.path.exists(rig.wd("G0090_i1"))


def test_check_mode_validates_inputs(rig):
    """CC-09, L06: --check prints one row per genome (gid, contigs, N50, TIGER mode and why) and reports unusable
    inputs (duplicate or reserved contig identifiers, ids too long for makeblastdb -parse_seqids)."""
    good = rig.genome("G0100_i1.fasta", contigs=2)
    dup = write_fasta(os.path.join(rig.tmp, "in", "dup.fna"), [("c1", "ACGT" * 10), ("c1", "ACGT" * 10)])
    bar = write_fasta(os.path.join(rig.tmp, "in", "bar.fna"), [("gi|123|c1", "ACGT" * 10)])
    longid = write_fasta(os.path.join(rig.tmp, "in", "G" * 30 + ".fna"), [("contig_" + "9" * 20, "ACGT" * 10)])
    r = run(["bash", rig.runner, "--check", good, dup, bar, longid], rig.env)
    assert r.returncode == 1
    rows = {row["input"]: row for row in read_tsv_text(r.stdout)}
    assert rows[good]["gid"] == "G0100_i1" and rows[good]["tiger_mode"] == "cross" and rows[good]["error"] == ""
    assert rows[good]["n_contigs"] == "2" and rows[good]["n50_bp"] == "30000"
    assert "duplicate" in rows[dup]["error"]
    assert "'|'" in rows[bar]["error"]
    assert "50" in rows[longid]["error"]


PERL_SEED_KEYS = ("PERL_HASH_SEED", "PERL_PERTURB_KEYS")


def test_perl_hash_seed_is_pinned_unless_the_caller_sets_it(rig):
    """Follow-up to the audit (TIGER patch 13): Perl randomises hash order per process and TIGER broke ties between
    equally supported calls in that order. The runner runs every calling step with PERL_HASH_SEED=0 and
    PERL_PERTURB_KEYS=0 (Perl's fixed seed, no key-order perturbation) unless the caller sets them, and records the
    values used in params.tsv, so a restart with another seed re-runs the genome."""
    log = os.path.join(rig.tmp, "env_seed.log")
    env = {k: v for k, v in rig.env.items() if k not in PERL_SEED_KEYS}
    env.update(STUB_ENV_LOG=log, STUB_ENV_KEYS=",".join(PERL_SEED_KEYS))
    r = run(["bash", rig.runner, rig.genome("G0073_i1.fna")], env, cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert {"islander.pl", "tiger.pl", "resolve3.pl", "typing.pl"} <= {n for n, _ in seen}
    assert all(d == {"PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0"} for _, d in seen), seen
    par = read_kv(os.path.join(rig.wd("G0073_i1"), "params.tsv"))
    assert (par["perl_hash_seed"], par["perl_perturb_keys"]) == ("0", "0")
    os.remove(log)
    own = dict(env, PERL_HASH_SEED="5", PERL_PERTURB_KEYS="2")
    r = run(["bash", rig.runner, rig.genome("G0074_i1.fna")], own, cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert seen and all(d == {"PERL_HASH_SEED": "5", "PERL_PERTURB_KEYS": "2"} for _, d in seen), seen
    par = read_kv(os.path.join(rig.wd("G0074_i1"), "params.tsv"))
    assert (par["perl_hash_seed"], par["perl_perturb_keys"]) == ("5", "2")


def read_tsv_text(text):
    lines = [l.split("\t") for l in text.splitlines() if l.strip()]
    return [dict(zip(lines[0], r)) for r in lines[1:]]


def test_thread_pools_are_capped_for_sge_memory_limits(rig):
    """CC-26: SGE's per-slot h_vmem is an address-space limit (8G by default); OpenBLAS (numpy in the prepare step)
    and the JVM of prokka's minced size their thread pools by the node's cores and fail under it (seen in 1-slot jobs
    on morty). The runner exports caps before its first Python step, every step it starts sees them, and values set
    by the caller win."""
    assert export_precedes_python(rig.runner)
    log = os.path.join(rig.tmp, "env.log")
    env = {k: v for k, v in rig.env.items() if k not in THREAD_CAPS}
    env.update(STUB_ENV_LOG=log, STUB_ENV_KEYS=",".join(sorted(THREAD_CAPS)))
    r = run(["bash", rig.runner, rig.genome("G0071_i1.fna")], env, cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert {"islander.pl", "tiger.pl", "resolve3.pl", "typing.pl"} <= {n for n, _ in seen}
    assert all(d == THREAD_CAPS for _, d in seen), seen
    os.remove(log)
    own = dict(env, OPENBLAS_NUM_THREADS="3", JAVA_TOOL_OPTIONS="-Xmx2g")
    r = run(["bash", rig.runner, rig.genome("G0072_i1.fna")], own, cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    want = dict(THREAD_CAPS, OPENBLAS_NUM_THREADS="3", JAVA_TOOL_OPTIONS="-Xmx2g")
    seen = env_seen(log)
    assert seen and all(d == want for _, d in seen), seen


def test_gnu_parallel_files_stay_out_of_home(rig):
    """Patch 22: prokka (run by TIGER's tater.pl) calls GNU parallel, which keeps per-host files under
    $HOME/.parallel unless PARALLEL_HOME is set; during the GTDB r232 archaea run a file there changed in a home
    directory at its file-count quota. Every calling step now sees a PARALLEL_HOME that exists, is a temporary
    directory of the run under OUTBASE and is removed on exit; nothing is written to HOME; and a PARALLEL_HOME set
    by the caller is passed on unchanged and left in place."""
    log = os.path.join(rig.tmp, "env_parallel.log")
    home = os.path.join(rig.tmp, "home")
    os.makedirs(home)
    env = {k: v for k, v in rig.env.items() if k != "PARALLEL_HOME"}
    env.update(HOME=home, STUB_ENV_LOG=log, STUB_ENV_KEYS="PARALLEL_HOME", STUB_ENV_ISDIR="PARALLEL_HOME")
    r = run(["bash", rig.runner, rig.genome("G0075_i1.fna")], env, cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert {"islander.pl", "tiger.pl", "resolve3.pl", "typing.pl"} <= {n for n, _ in seen}
    dirs = {d["PARALLEL_HOME"] for _, d in seen}
    assert len(dirs) == 1 and all(d["PARALLEL_HOME.isdir"] == "1" for _, d in seen), seen
    used = dirs.pop()
    outbase = os.path.realpath(rig.outbase)
    assert os.path.isabs(used) and os.path.realpath(os.path.dirname(used)) == outbase, used
    assert os.path.basename(used).startswith(".parallel.")
    assert not os.path.exists(used) and os.listdir(rig.outbase) == ["G0075_i1"]
    assert os.listdir(home) == []
    os.remove(log)
    own_dir = os.path.join(rig.tmp, "own_parallel")
    os.makedirs(own_dir)
    r = run(["bash", rig.runner, rig.genome("G0076_i1.fna")], dict(env, PARALLEL_HOME=own_dir), cwd=rig.tmp)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert seen and all(d["PARALLEL_HOME"] == own_dir and d["PARALLEL_HOME.isdir"] == "1" for _, d in seen), seen
    assert os.path.isdir(own_dir) and os.listdir(home) == []


def test_duplicated_resolve3_ids_are_made_unique_before_typing(rig):
    """Patch 16: resolve3.pl rebuilds island IDs from TIGER's short name, so two non-overlapping TIGER calls named
    TIGER_1 and TIGER_1.2 both reach typing.pl as TIGER_1 (GCA_003151535.1, GTDB r232 archaea run at 979de01) and
    typing.pl cannot match their phage/ICE results. The runner gives the repeated ID TIGER's own ID before typing and
    keeps resolve3.pl's output as resolve3.raw.gff."""
    g = rig.genome("G0023_i2.fna")
    r = rig.run(g, STUB_TIGER_ROWS=2, STUB_ISLANDER_ROWS=0, STUB_TIGER_SUFFIX_IDS=1, STUB_RESOLVE_STRIP_SUFFIX=1)
    assert r.returncode == 0, r.stderr
    wd = rig.wd("G0023_i2")
    ids = lambda f: [l.split("\t")[8].split(";")[0] for l in open(os.path.join(wd, f)) if l.count("\t") >= 8]
    assert ids("resolve3.raw.gff") == ["ID=TIGER_1", "ID=TIGER_1"]
    assert ids("resolve3.gff") == ids("islesFinal.gff") == ["ID=TIGER_1", "ID=TIGER_1.2"]
    st = rig.status("G0023_i2")
    assert st["outcome"] == "ok" and st["n_islands"] == "2"


def test_genomes_without_duplicated_ids_get_no_rename_files(rig):
    """Patch 16 acts only on repeated IDs: an ordinary genome has no resolve3.raw.gff or resolve3_renamed.tsv."""
    g = rig.genome("G0023_i2.fna")
    r = rig.run(g, STUB_TIGER_ROWS=2, STUB_ISLANDER_ROWS=1)
    assert r.returncode == 0, r.stderr
    wd = rig.wd("G0023_i2")
    assert not os.path.exists(os.path.join(wd, "resolve3.raw.gff"))
    assert not os.path.exists(os.path.join(wd, "resolve3_renamed.tsv"))


def test_islands_without_sequence_name_are_dropped_before_typing(rig):
    """Patch 17: resolve3.pl wrote GCA_030607735.1's inferred island without a sequence name (GTDB r232 archaea run at
    979de01); it cannot be extracted or typed, so the runner removes it before typing (resolve3_dropped.tsv) and the
    genome's other islands are typed."""
    g = rig.genome("G0023_i2.fna")
    r = rig.run(g, STUB_TIGER_ROWS=1, STUB_ISLANDER_ROWS=0, STUB_RESOLVE_UNPLACED=1)
    assert r.returncode == 0, r.stderr
    wd = rig.wd("G0023_i2")
    rows = lambda f: [l.split("\t") for l in open(os.path.join(wd, f)) if l.count("\t") >= 8]
    assert [x[0] for x in rows("resolve3.raw.gff")] == ["c1", ""]
    assert [x[0] for x in rows("resolve3.gff")] == [x[0] for x in rows("islesFinal.gff")] == ["c1"]
    assert open(os.path.join(wd, "resolve3_dropped.tsv")).read().splitlines()[1].split("\t")[6] == "no sequence name"
    st = rig.status("G0023_i2")
    assert st["outcome"] == "ok" and st["n_islands"] == "1"
