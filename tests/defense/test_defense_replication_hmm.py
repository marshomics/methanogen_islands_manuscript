"""HMMER-backed tests of bin/island_replication_arcogs.py (DC-15, DC-16, DC-17, DC-21) on synthetic profile
families built with pyhmmer: 'arCOG00001' (panel) and its paralog family 'arCOG90001' (not in the panel).
pyhmmer is a run-environment dependency (environment.yml); the tests are skipped where it is not installed."""
import os
import random

import pytest

import defense_testlib as T

pyhmmer = pytest.importorskip("pyhmmer")
AA = "ACDEFGHIKLMNPQRSTVWY"
SCRIPT = "island_replication_arcogs.py"


def _mutate(rng, s, rate):
    return "".join(c if rng.random() > rate else rng.choice(AA) for c in s)


def _name(x):
    try:
        pyhmmer.easel.TextSequence(name="t", sequence="M")
        return x
    except TypeError:                                   # pyhmmer < 0.11 takes bytes
        return x.encode()


def _build(path, families):
    alph = pyhmmer.easel.Alphabet.amino()
    bg = pyhmmer.plan7.Background(alph)
    with open(path, "wb") as fh:
        for acc, members in families.items():
            msa = pyhmmer.easel.TextMSA(name=_name(acc), sequences=[
                pyhmmer.easel.TextSequence(name=_name(f"{acc}_{i}"), sequence=s) for i, s in enumerate(members)])
            hmm, _p, _t = pyhmmer.plan7.Builder(alph).build_msa(msa.digitize(alph), bg)
            hmm.accession = _name(acc)
            hmm.write(fh)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = str(tmp_path_factory.mktemp("repl_hmm"))
    rng = random.Random(7)
    cons_a = "".join(rng.choice(AA) for _ in range(150))
    cons_b = _mutate(rng, cons_a, 0.4)                  # paralog family
    _build(os.path.join(tmp, "db.hmm"), {"arCOG00001": [_mutate(rng, cons_a, 0.15) for _ in range(15)],
                                         "arCOG90001": [_mutate(rng, cons_b, 0.15) for _ in range(15)]})
    prot = {"H0": {"H0_00001": _mutate(rng, cons_a, 0.2)}, "H1": {"H1_00001": _mutate(rng, cons_b, 0.2)},
            "H2": {}}
    for g in prot:
        for i in range(2, 3001):
            prot[g][f"{g}_{i:05d}"] = "".join(rng.choice(AA) for _ in range(rng.randint(80, 300)))
        d = os.path.join(tmp, "pg", g, "protein")
        os.makedirs(d)
        with open(os.path.join(d, "protein.faa"), "w") as fh:
            for k, s in prot[g].items():
                fh.write(f">{k} protein\n{s}\n")
    panel = T.write_tsv(os.path.join(tmp, "panel.tsv"), ["subsystem", "tier", "arCOG", "category", "gene", "annotation"],
                        [("Initiation (Orc1/Cdc6)", "core", "arCOG00001", "L", "orc1", "Orc1"),
                         ("PCNA", "core", "arCOG00002", "L", "pcna", "PCNA")])
    calls = T.island_calls(os.path.join(tmp, "calls.tsv"), [(g, "I1", f"{g}_c1", 1, 9000, c) for g, c in
                                                          (("H0", "virus"), ("H1", "plasmid"), ("H2", "plasmid"))])
    gt = T.genome_table(os.path.join(tmp, "gt.tsv"), [(g, "ok", 1, 3000000) for g in prot])

    def genes(n_h2):
        rows = [("H0", "I1", "H0_00001", "CDS"), ("H0", "I1", "H0_00002", "CDS"), ("H1", "I1", "H1_00001", "CDS")]
        rows += [("H2", "I1", f"H2_{i:05d}", "CDS") for i in range(2, 2 + n_h2)]
        return T.write_tsv(os.path.join(tmp, f"genes_{n_h2}.tsv"), ["accession", "island_id", "gene_id", "gene_type"], rows)

    def run(name, n_h2=2, extra=()):
        out = os.path.join(tmp, name)
        p = T.run_script(SCRIPT, ["--island-calls", calls, "--island-genes", genes(n_h2), "--genome-table", gt,
                                  "--outbase", os.path.join(tmp, "pg"), "--hmm-db", os.path.join(tmp, "db.hmm"),
                                  "--arcog-table", panel, "--min-carriers", "1", "--cpus", "1", "--outdir", out]
                         + list(extra), check=True)
        return lambda f: T.read(os.path.join(out, f)), p
    return run


def test_paralog_is_outscored_in_full_database_search(world):
    """DC-15: with every profile of the database competing (default), the paralog protein of H1 is assigned to
    its own family arCOG90001 and only listed as an outscored arCOG00001 candidate; the true member is kept."""
    rd, _p = world("all")
    hits = rd("replication_arcog_hits.tsv")
    assert list(zip(hits["accession"], hits["profile_id"])) == [("H0", "arCOG00001")]
    assert hits.iloc[0]["runner_up_profile"] == "arCOG90001" and float(hits.iloc[0]["score_margin"]) > 0
    cand = rd("replication_arcog_candidates.tsv")
    assert list(cand["accession"]) == ["H1"] and cand.iloc[0]["reason"].startswith("outscored by arCOG90001")


def test_panel_only_search_reproduces_the_paralog_false_positive(world):
    """DC-15: --competition panel (the audited behaviour: panel HMMs only) accepts the paralog as arCOG00001."""
    rd, _p = world("panel", extra=["--competition", "panel"])
    hits = rd("replication_arcog_hits.tsv")
    assert sorted(hits["accession"]) == ["H0", "H1"] and set(hits["competition"]) == {"panel"}


def test_evalues_do_not_depend_on_the_searched_set(world):
    """DC-16, DC-17: E-values use Z = proteome size (3000), so searching 2 or 2000 extra island proteins gives the
    same E-value and coverage for H0's hit."""
    rd1, _p = world("small", n_h2=2)
    rd2, _p = world("large", n_h2=2000)
    h1, h2 = rd1("replication_arcog_hits.tsv").iloc[0], rd2("replication_arcog_hits.tsv").iloc[0]
    assert h1["Z"] == h2["Z"] == "3000"
    assert float(h1["evalue"]) == pytest.approx(float(h2["evalue"]), rel=1e-9)
    assert float(h1["coverage"]) == float(h2["coverage"]) >= 0.5


def test_missing_panel_hmms_are_listed(world):
    """DC-21: panel profiles absent from --hmm-db are listed (replication_arcog_missing_hmms.tsv)."""
    rd, p = world("missing")
    assert list(rd("replication_arcog_missing_hmms.tsv")["profile_id"]) == ["arCOG00002"]
    assert "not in" in p.stderr
