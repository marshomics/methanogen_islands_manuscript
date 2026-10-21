"""run_pipeline.sh wiring of the archaea-only tier evidence (leaf-T3 W1), on the calling leaf's stub harness.

-t A with --classify-mge: archaeal_replication and (with --replication-arcogs) replication_arcogs_search run before
classify_mge, which gets their outputs; -t B/M/G: both NOT_APPLICABLE, the classifier gets no archaeal input; the
arCOG enrichment step after classify_mge keeps the a2cf2da driver's arguments.
"""
import os
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tests", "calling"))
import calling_helpers as ch  # noqa: E402

BASE_DRIVER = "a2cf2da9595ae21fcce3935079d822c6f691f58e"
FLAGS = ("--classify-mge", "--replication-arcogs", "--no-plots")


class Pipe:
    def __init__(self, tmp, driver_rev=None):
        self.tmp = str(tmp)
        os.makedirs(self.tmp, exist_ok=True)
        self.repo = ch.make_repo_copy(self.tmp)
        if driver_rev:
            with open(os.path.join(self.repo, "run_pipeline.sh"), "w") as fh:
                fh.write(ch.git("show", "%s:run_pipeline.sh" % driver_rev))
        self.toolbin = ch.make_toolbin(self.tmp)
        self.tigerbin = ch.make_tigerbin(self.tmp)
        self.indir, self.out = os.path.join(self.tmp, "in"), os.path.join(self.tmp, "out")
        os.makedirs(self.indir, exist_ok=True)
        self.env = ch.base_env(self.tmp, self.toolbin)
        for i in (1, 2):
            ch.write_fasta(os.path.join(self.indir, "G000%d_i1.fna" % i), [("c1", ch.seq(20000, 10 * i))])
        self.hmm, self.tab = os.path.join(self.tmp, "arcogs.h3m"), os.path.join(self.tmp, "arcog_replication.tsv")
        for f in (self.hmm, self.tab):            # stand-ins: the arCOG script is a stub here
            with open(f, "w") as fh:
                fh.write("stub\n")

    def run(self, *opts):
        if "--replication-arcogs" in opts:
            opts = tuple(opts) + ("--hmm-db", self.hmm, "--arcog-table", self.tab)
        cmd = ["bash", os.path.join(self.repo, "run_pipeline.sh"), "-i", self.indir, "-o", self.out,
               "--tiger-bin", self.tigerbin]
        return ch.run(cmd + list(opts), dict(self.env), cwd=self.tmp, timeout=600)

    def steps(self):
        return ch.read_tsv(os.path.join(self.out, "logs", "steps.tsv"))

    def status(self):
        return {r["step"]: r["status"] for r in self.steps()}

    def calls(self, name=None):
        return ch.calls(self.env, name)


def opt(args, key):
    return args[args.index(key) + 1] if key in args else None


def ok(r):
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]


def test_archaeal_input_runs_both_steps_before_classification(tmp_path):
    p = Pipe(tmp_path)
    ok(p.run("-t", "A", *FLAGS))
    st = p.status()
    assert st["archaeal_replication"] == "OK" and st["replication_arcogs_search"] == "OK"
    assert st["classify_mge"] == "OK" and st["replication_arcogs"] == "OK"
    order = [r["step"] for r in p.steps()]
    assert order.index("archaeal_replication") < order.index("replication_arcogs_search") < \
        order.index("classify_mge") < order.index("replication_arcogs")
    names = [c["name"] for c in p.calls()]
    i_cls = names.index("classify_and_analyze_islands.py")
    arc = [i for i, n in enumerate(names) if n == "island_replication_arcogs.py"]
    assert names.index("archaeal_replication.py") < i_cls and len(arc) == 2 and arc[0] < i_cls < arc[1]
    R = os.path.join(p.out, "results")
    a = p.calls("archaeal_replication.py")[0]["args"]
    assert (opt(a, "--island-genes"), opt(a, "--outdir"), opt(a, "--domain")) == (
        os.path.join(R, "island_genes.tsv"), os.path.join(R, "archaeal_replication"), "A")
    assert opt(a, "--outbase") == os.path.join(p.out, "per_genome")
    pre, post = p.calls("island_replication_arcogs.py")
    assert opt(pre["args"], "--outdir") == os.path.join(R, "replication_arcogs_search")
    assert "--island-classification" not in pre["args"]
    assert opt(post["args"], "--outdir") == os.path.join(R, "replication_arcogs")
    assert opt(post["args"], "--island-classification") == os.path.join(R, "island_mge_analysis",
                                                                       "island_mge_classification.tsv")
    c = p.calls("classify_and_analyze_islands.py")[0]["args"]
    assert opt(c, "--archrep-dir") == os.path.join(R, "archaeal_replication")
    assert opt(c, "--arcog-hits") == os.path.join(R, "replication_arcogs_search", "replication_arcog_hits.tsv")


@pytest.mark.parametrize("tax", ["B", "M", "G"])
def test_bacterial_input_gets_only_the_existing_searches(tmp_path, tax):
    p = Pipe(tmp_path)
    ok(p.run("-t", tax, *FLAGS))
    st = {r["step"]: r for r in p.steps()}
    for s in ("archaeal_replication", "replication_arcogs_search"):
        assert st[s]["status"] == "NOT_APPLICABLE" and "archaeal input only" in st[s]["reason"]
    assert st["classify_mge"]["status"] == "OK"
    names = [c["name"] for c in p.calls()]
    assert "archaeal_replication.py" not in names and names.count("island_replication_arcogs.py") == 1
    c = p.calls("classify_and_analyze_islands.py")[0]["args"]
    assert "--archrep-dir" not in c and "--arcog-hits" not in c and opt(c, "--domain") == tax


def _norm(args, root):
    return [a.replace(root, "<ROOT>") for a in args]


def test_classifier_and_enrichment_arguments_unchanged_apart_from_the_archaeal_inputs(tmp_path):
    new, old = Pipe(tmp_path / "new"), Pipe(tmp_path / "old", driver_rev=BASE_DRIVER)
    ok(new.run("-t", "A", *FLAGS))
    ok(old.run("-t", "A", *FLAGS))
    n_post = new.calls("island_replication_arcogs.py")[-1]["args"]
    o_post = old.calls("island_replication_arcogs.py")[-1]["args"]
    assert len(old.calls("island_replication_arcogs.py")) == 1
    assert _norm(n_post, new.tmp) == _norm(o_post, old.tmp)
    n_cls = _norm(new.calls("classify_and_analyze_islands.py")[0]["args"], new.tmp)
    o_cls = _norm(old.calls("classify_and_analyze_islands.py")[0]["args"], old.tmp)
    stripped = []
    skip = False
    for a in n_cls:
        if skip:
            skip = False
            continue
        if a in ("--archrep-dir", "--arcog-hits"):
            skip = True
            continue
        stripped.append(a)
    assert stripped == o_cls and len(n_cls) == len(o_cls) + 4


def test_search_step_without_classification_is_not_applicable(tmp_path):
    p = Pipe(tmp_path)
    ok(p.run("-t", "A", "--replication-arcogs", "--no-plots"))
    st = {r["step"]: r for r in p.steps()}
    assert st["replication_arcogs_search"]["status"] == "NOT_APPLICABLE"
    assert "archaeal_replication" not in st and st["replication_arcogs"]["status"] == "OK"
    assert [c["name"] for c in p.calls()].count("island_replication_arcogs.py") == 1


def test_preflight_requires_the_reference_bundle_for_archaea_only(tmp_path):
    p = Pipe(tmp_path)
    os.remove(os.path.join(p.repo, "refs", "archaeal_replication", "screen_config.tsv"))
    r = p.run("-t", "A", *FLAGS)
    assert r.returncode != 0 and "refs/archaeal_replication/screen_config.tsv" in r.stderr
    assert p.status()["preflight"] == "FAILED"
    shutil.rmtree(p.out)
    ok(p.run("-t", "B", *FLAGS))
