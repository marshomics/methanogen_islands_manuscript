"""Cross-script checks for the four extra analyses: identical copies of the shared id-resolution, metadata-join and
tree helpers, the contract interface (section 7), genome-table handling (section 2), exit codes (section 6) and
removal of stale outputs."""
import importlib.util
import inspect
import os

import numpy as np
import pandas as pd
import pytest

from extra_testlib import (JUNE_CLASS, JUNE_COUNTS, JUNE_DESIGN, JUNE_GT, REPO, gtdb_meta_local, june_genome_table,
                           run_script)

import island_genome_ecology as ge
import island_marker_sensitivity as ms
import island_mge_cooccurrence as co
import island_phylo_signal as ps

SCRIPTS = ["island_marker_sensitivity.py", "island_genome_ecology.py", "island_mge_cooccurrence.py",
           "island_phylo_signal.py"]


def test_ea06_ea18_resolve_ids_copies_identical_and_correct():
    """EA-06, EA-12, EA-18: the genome-id resolution used for metadata keys and tree tips is the same code in every
    script; exact ids win over GTDB prefixes and assembly twins, and ambiguous matches are errors."""
    srcs = {m.__name__: inspect.getsource(m.resolve_ids) + inspect.getsource(m.asm_key) for m in (ge, ms, ps)}
    assert len(set(srcs.values())) == 1, list(srcs)
    for mod in (ge, ms, ps):
        r = mod.resolve_ids(["G0010_i1", "GCF_000005845.2", "GCA_000008085.1_ASM808v1_genomic", "nothing"],
                            ["G0010_i1", "RS_GCF_000005845.2", "GB_GCA_000008085.1", "GB_GCA_000099999.1"])
        assert r == {"G0010_i1": ("G0010_i1", "exact"), "GCF_000005845.2": ("RS_GCF_000005845.2", "gtdb_prefix"),
                     "GCA_000008085.1_ASM808v1_genomic": ("GB_GCA_000008085.1", "assembly_accession")}
        assert mod.resolve_ids(["GCF_000000001.1"], ["GCF_000000001.1", "RS_GCF_000000001.1"]) == {
            "GCF_000000001.1": ("GCF_000000001.1", "exact")}
        with pytest.raises(ValueError):          # one genome, two assembly twins
            mod.resolve_ids(["GCA_000000002.1_x"], ["GB_GCA_000000002.1", "RS_GCF_000000002.1"])
        with pytest.raises(ValueError):          # one metadata row claimed by two genomes
            mod.resolve_ids(["GCA_000000003.1_a", "GCF_000000003.1_b"], ["GB_GCA_000000003.1"])
        assert mod.resolve_ids(["G0001"], ["G00010", "XG0001"]) == {}   # no substring matching


def test_ea06_ea02_meta_join_and_tree_helpers_identical():
    """EA-02, EA-06, EA-18, EA-21: the metadata join (genome id first, contract join rules) and the tree helpers
    are identical where duplicated."""
    assert inspect.getsource(ge.load_meta_resolved) == inspect.getsource(ms.load_meta_resolved)
    for f in ("read_tree", "tree_arrays"):
        assert inspect.getsource(getattr(ms, f)) == inspect.getsource(getattr(ps, f)), f


def test_ea12_ea17_class_columns_skip_ids_and_totals():
    """EA-12, EA-17, EA-19: class columns are the numeric count columns; ids, non-numeric columns and a column that
    equals the row sum of the others (a total such as 'n_classified') are never treated as MGE classes; the helper is
    identical in the three scripts that read class counts."""
    srcs = {inspect.getsource(m.class_columns) for m in (co, ge, ps)}
    assert len(srcs) == 1
    ct = pd.DataFrame({"accession": ["a", "b", "c"], "plasmid": ["1", "0", "2"], "virus": ["0", "1", "1"],
                       "other": ["1", "0", "0"], "n_classified": ["2", "1", "3"], "note": ["x", "y", "z"]})
    for mod in (co, ge, ps):
        assert mod.class_columns(ct, "t.tsv") == ["plasmid", "virus", "other"]
    zero = pd.DataFrame({"accession": ["a"], "plasmid": ["0"], "virus": ["0"], "other": ["0"]})
    assert co.class_columns(zero, "z.tsv") == ["plasmid", "virus", "other"]


def test_ea02_island_uid_built_per_row_and_checked():
    """EA-02: per-island keys are island_uid = accession__island_id built with keys.island_uid; an existing
    island_uid that disagrees with accession/island_id is an error, duplicates are errors, and raw TIGER ids ('|') are
    refused unless --legacy-island-ids converts them with collect_islands' safe_island_id rule (raw id kept)."""
    df = pd.DataFrame({"accession": ["G1", "G1", "G2"], "island_id": ["i.1", "i.2_X", "i.1"]})
    assert list(ms.ensure_uid(df, "t")["island_uid"]) == ["G1__i.1", "G1__i.2_X", "G2__i.1"]
    bad = df.assign(island_uid=["G1__i.1", "G1__i.9", "G2__i.1"])
    with pytest.raises(SystemExit):
        ms.ensure_uid(bad, "t")
    with pytest.raises(Exception):
        ms.ensure_uid(pd.DataFrame({"accession": ["G1", "G1"], "island_id": ["i.1", "i.1"]}), "t")
    raw = pd.DataFrame({"accession": ["G1", "G1"], "island_id": ["NoNick.56.HYP|DUF11", "NoNick.12.tRNA"]})
    with pytest.raises(SystemExit, match="--legacy-island-ids"):
        ms.ensure_uid(raw, "t")
    out = ms.ensure_uid(raw, "t", legacy=True)
    assert list(out["island_id"]) == ["NoNick.56.HYP_DUF11", "NoNick.12.tRNA"]
    assert list(out["tiger_island_id"]) == ["NoNick.56.HYP|DUF11", "NoNick.12.tRNA"]
    assert list(out["island_uid"]) == ["G1__NoNick.56.HYP_DUF11", "G1__NoNick.12.tRNA"]
    clash = pd.DataFrame({"accession": ["G1", "G1"], "island_id": ["a|b", "a_b"]})   # same key after conversion
    with pytest.raises(Exception):
        ms.ensure_uid(clash, "t", legacy=True)


SAFE_ID_CASES = {"NoNick.56.HYP|DUF11": "NoNick.56.HYP_DUF11", "a||b": "a_b", "a | b": "a_b", " x|y ": "x_y",
                 "a___b": "a_b", "NoNick.12.tRNA": "NoNick.12.tRNA", "G1.3.HYP|DUF4 |x": "G1.3.HYP_DUF4_x"}


def test_ea02_safe_island_id_is_collect_islands_rule():
    """EA-02: legacy ids are converted with exactly the fixed collect_islands.py rule ('|' -> '_', whitespace runs ->
    '_', runs of '_' -> '_'); after the merge with the Aggregation fix the two implementations are compared directly."""
    for raw, want in SAFE_ID_CASES.items():
        assert ms.safe_island_id(raw) == want, raw
    path = os.path.join(REPO, "bin", "collect_islands.py")
    src = open(path).read() if os.path.exists(path) else ""
    if "def safe_island_id" not in src:
        pytest.skip("bin/collect_islands.py without safe_island_id (Aggregation fix not merged yet)")
    spec = importlib.util.spec_from_file_location("collect_islands_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    june = pd.read_csv(JUNE_CLASS, sep="\t", dtype=str)["island_id"].tolist()
    for raw in list(SAFE_ID_CASES) + june:
        assert ms.safe_island_id(raw) == mod.safe_island_id(raw), raw


def test_ea02_june_legacy_ids_need_the_explicit_flag(tmp_path):
    """EA-02: the June classification table (raw TIGER ids, 28 of 76 with '|') stops the run with a clear message
    unless --legacy-island-ids is given; with it every island has island_uid = accession__safe_island_id and the raw
    id is kept in tiger_island_id."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    p = run_script("island_marker_sensitivity.py", ["--class-tsv", JUNE_CLASS, "--genome-table", gt, "--meta", meta,
                                                    "--outdir", tmp_path / "o1"])
    assert p.returncode == 1 and "--legacy-island-ids" in p.stderr and "Traceback" not in p.stderr
    p = run_script("island_marker_sensitivity.py", ["--class-tsv", JUNE_CLASS, "--legacy-island-ids", "--genome-table",
                                                    gt, "--meta", meta, "--outdir", tmp_path / "o2"])
    assert p.returncode == 3, p.stderr          # June: not applicable (no source-clade host, no tree)
    assert "28 legacy island id(s) converted" in p.stderr
    ri = pd.read_csv(tmp_path / "o2" / "reference_islands.tsv", sep="\t", dtype=str)
    assert len(ri) == 76 and ri["island_uid"].is_unique
    assert (ri["island_uid"] == ri["accession"] + "__" + ri["island_id"]).all()
    assert not ri["island_id"].str.contains("|", regex=False).any()
    assert int((ri["tiger_island_id"] != ri["island_id"]).sum()) == 28
    row = ri[ri["tiger_island_id"] == "NoNick.56.HYP|DUF11"]
    assert len(row) >= 1 and (row["island_id"] == "NoNick.56.HYP_DUF11").all()


@pytest.mark.parametrize("script", SCRIPTS)
def test_ea02_ea06_ea12_ea18_contract_options_in_help(script):
    """EA-02, EA-06, EA-12, EA-18: every extra analysis accepts the contract options --genome-table, --domain,
    --design and --allow-missing-metadata (section 7), exits 0 on --help, and keeps its old input options."""
    p = run_script(script, ["--help"])
    assert p.returncode == 0
    for o in ("--genome-table", "--domain", "--design", "--allow-missing-metadata", "--meta", "--outdir",
              "--selftest"):
        assert o in p.stdout, (script, o)


@pytest.mark.parametrize("script", SCRIPTS)
def test_ea07_ea19_baseline_genome_table_is_refused_cleanly(script, tmp_path):
    """EA-07, EA-19: a genome table with pre-contract statuses ('completed', 'MISSING_islesFinal') is refused with a
    one-line ERROR (exit 1, no traceback) telling the user to regenerate it; a missing --genome-table is a usage
    error (exit 2)."""
    args = {"island_marker_sensitivity.py": ["--class-tsv", JUNE_CLASS],
            "island_genome_ecology.py": ["--counts", JUNE_COUNTS],
            "island_mge_cooccurrence.py": ["--counts", JUNE_COUNTS],
            "island_phylo_signal.py": ["--tree", "x.nwk", "--counts", JUNE_COUNTS]}[script]
    p = run_script(script, args + ["--genome-table", JUNE_GT, "--outdir", tmp_path / "o"])
    assert p.returncode == 1 and "ERROR: --genome-table" in p.stderr and "Traceback" not in p.stderr
    assert "unknown status value" in p.stderr
    p = run_script(script, args + ["--outdir", tmp_path / "o2"])
    assert p.returncode == 2 and "--genome-table" in p.stderr


def test_ea03_ea15_stale_outputs_removed_on_not_applicable(tmp_path):
    """EA-03, EA-15: outputs of an earlier run (including the old GC figure and logistic table names) are removed
    before a run, so a NOT_APPLICABLE run (exit 3) cannot leave stale figures that look current."""
    gt = june_genome_table(tmp_path / "gt.tsv")
    meta = gtdb_meta_local(tmp_path / "meta.tsv")
    out = tmp_path / "ms"
    out.mkdir()
    stale = ["fig_ms_02_detection_vs_hostGC.png", "logistic_fit.tsv", "fig_ms_03_source_vs_divergent.svg"]
    for f in stale:
        (out / f).write_text("stale")
    p = run_script("island_marker_sensitivity.py", ["--class-tsv", JUNE_CLASS, "--legacy-island-ids", "--genome-table",
                                                    gt, "--meta", meta, "--outdir", out])
    assert p.returncode == 3
    assert not (out / "fig_ms_02_detection_vs_hostGC.png").exists()
    assert (out / "logistic_fit.tsv").read_text() != "stale"
    st = pd.read_csv(out / "analysis_status.tsv", sep="\t").set_index("key")["value"]
    assert st["status"] == "not_applicable" and st["reason"]


@pytest.mark.parametrize("script", SCRIPTS)
def test_ea15_titles_name_the_domain(script):
    """EA-15: figure text is derived from --domain (archaeal/bacterial), not hard-coded."""
    mod = {"island_marker_sensitivity.py": ms, "island_genome_ecology.py": ge, "island_mge_cooccurrence.py": co,
           "island_phylo_signal.py": ps}[script]
    assert mod.DOMAIN_ADJ["A"] == "archaeal" and mod.DOMAIN_ADJ["B"] == "bacterial"
    src = inspect.getsource(mod)
    for phrase in ("across the archaeal tree", "other archaea", "other archaeal phyla"):   # baseline title texts
        assert phrase not in src, phrase
