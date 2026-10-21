"""Ingest checks of the classifier and the MGE screen (run_mge_screen.sh) with stub geNomad/CheckV (leaf 'mge').

The stub tools are small stdlib-Python executables written into a temporary bin directory; they write geNomad- and
CheckV-shaped tables for whatever sequences they are given, so the screen script, its manifest and the classifier's
cross-checks run end to end without the real tools.
"""
import os
import shutil
import subprocess
import sys

import pandas as pd
import pytest

import classify_and_analyze_islands as caa
from conftest import BIN, REPO, build_june_workspace, run_classifier

SCREEN = os.path.join(BIN, "run_mge_screen.sh")
CLASSIFIER = os.path.join(BIN, "classify_and_analyze_islands.py")

GENOMAD_STUB = r'''#!/usr/bin/env python3
import os, sys
if "--version" in sys.argv:
    print("geNomad, version 1.13.0 (test stub)"); sys.exit(0)
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("genomad " + " ".join(sys.argv[1:]) + "\n")
rc = int(os.environ.get("STUB_GENOMAD_RC", "0"))
fa, out, db = sys.argv[-3:]
pre = os.path.basename(fa).rsplit(".", 1)[0]
seqs, name = {}, None
for ln in open(fa):
    if ln.startswith(">"):
        name = ln[1:].split()[0]; seqs[name] = 0
    else:
        seqs[name] += len(ln.strip())
def w(sub, fname, header, rows):
    d = os.path.join(out, pre + "_" + sub); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, pre + "_" + fname), "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
fdr = "0.01" if "--enable-score-calibration" in sys.argv else "NA"
names = sorted(seqs)
genes = [("%s_%d" % (s, k), a, b) for s in names for k, (a, b) in enumerate(((1, 900), (1001, 1900), (2001, 2900)), 1)
         if b <= seqs[s]]
w("annotate", "genes.tsv", ["gene", "start", "end", "length", "strand", "gc_content", "genetic_code", "rbs_motif",
  "marker", "evalue", "bitscore", "uscg", "plasmid_hallmark", "virus_hallmark", "taxid", "taxname",
  "annotation_conjscan", "annotation_amr", "annotation_accessions", "annotation_description"],
  [[g, a, b, b - a + 1, 1, 0.3, 11, "None", "NA", "NA", "NA", 0, 0, 0, 1, "NA", "NA", "NA", "NA", "NA"]
   for g, a, b in genes])
open(os.path.join(out, pre + "_annotate", pre + "_proteins.faa"), "w").write(
    "".join(">%s\nM%s\n" % (g, "A" * 299) for g, _a, _b in genes))
if rc:
    sys.exit(rc)   # crashed after annotation: no aggregated table
w("aggregated_classification", "aggregated_classification.tsv",
  ["seq_name", "chromosome_score", "plasmid_score", "virus_score"], [[s, 0.9, 0.05, 0.05] for s in names])
w("summary", "plasmid_summary.tsv", ["seq_name", "length", "topology", "genetic_code", "plasmid_score", "fdr",
  "n_hallmarks", "marker_enrichment", "conjugation_genes", "amr_genes"], [])
w("summary", "virus_summary.tsv", ["seq_name", "length", "topology", "coordinates", "n_genes", "genetic_code",
  "virus_score", "fdr", "n_hallmarks", "marker_enrichment", "taxonomy"],
  [[s, seqs[s], "No terminal repeats", "NA", 1, 11, 0.05, fdr, 0, 0.1, "Unclassified"] for s in names[:1]])
'''

CHECKV_STUB = r'''#!/usr/bin/env python3
import os, sys
if sys.argv[1:2] == ["--version"]:
    print("CheckV, version 1.1.1 (test stub)"); sys.exit(0)
if sys.argv[1:2] in (["-h"], ["--help"]):
    print("CheckV v1.0.3 (test stub)"); sys.exit(0)
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("checkv " + " ".join(sys.argv[1:]) + "\n")
fa, out = sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
seqs, name = {}, None
for ln in open(fa):
    if ln.startswith(">"):
        name = ln[1:].split()[0]; seqs[name] = 0
    else:
        seqs[name] += len(ln.strip())
with open(os.path.join(out, "quality_summary.tsv"), "w") as fh:
    fh.write("contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\t"
             "checkv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\n")
    for s, n in sorted(seqs.items()):
        fh.write("%s\t%d\tNo\tNA\t1\t0\t1\tNot-determined\tNot-determined\tNA\tNA\t0\t1\tno viral genes detected\n" % (s, n))
sys.exit(int(os.environ.get("STUB_CHECKV_RC", "0")))
'''


HMMSEARCH_STUB = r'''#!/usr/bin/env python3
import os, sys
if sys.argv[1:2] == ["-h"]:
    print("# HMMER 3.4 (test stub)"); sys.exit(0)
a = sys.argv[1:]
dom, hmm = a[a.index("--domtblout") + 1], a[-2]
versions = {ln.split()[0] for ln in open(hmm) if ln.startswith("HMMER3/")}
names = [ln.split()[1] for ln in open(hmm) if ln.startswith("NAME")]
if len(versions) > 1:             # as HMMER: the parser is chosen from the first record of the file
    print("Error: bad file format in HMM file %s" % hmm, file=sys.stderr); sys.exit(1)
with open(dom, "w") as fh:
    fh.write("# target name  accession  tlen  query name ... (test stub)\n")
    for hit in [x for x in os.environ.get("STUB_CJ_HITS", "").split(",") if x]:
        prot, prof = hit.split(":")
        if prof in names:
            fh.write("%s - 300 %s - 200 1e-30 100.0 0.1 1 1 1e-31 1e-31 99.0 0.1 1 190 5 195 3 197 0.95 stub\n"
                     % (prot, prof))
'''


def _tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture
def screen_env(tmp_path):
    """Temporary stub bin dir + databases + a 2-island FASTA (headers are island keys)."""
    sb = tmp_path / "stubbin"
    sb.mkdir()
    for name, body in (("genomad", GENOMAD_STUB), ("checkv", CHECKV_STUB), ("hmmsearch", HMMSEARCH_STUB)):
        p = sb / name
        p.write_text(body)
        p.chmod(0o755)
    for d in ("gdb", "cvdb"):
        (tmp_path / d).mkdir()
    fa = tmp_path / "island_sequences.fna"
    fa.write_text(">GA__i1\n" + "ACGT" * 750 + "\n>GB__i1\n" + "ACGT" * 500 + "\n")
    env = dict(os.environ, PATH=os.pathsep.join([str(sb), os.path.dirname(sys.executable), "/usr/bin", "/bin"]),
               STUB_LOG=str(tmp_path / "stub.log"))
    env.pop("GENOMAD_DB", None); env.pop("CHECKVDB", None); env.pop("VIRSORTER_DB", None)
    env.pop("CONJSCAN_PROFILES", None)
    return {"tmp": tmp_path, "bin": sb, "fa": fa, "env": env, "out": tmp_path / "mge", "gdb": tmp_path / "gdb",
            "cvdb": tmp_path / "cvdb"}


def screen(se, *extra, env=None, fa=None):
    args = ["bash", SCREEN, "-f", str(fa or se["fa"]), "-o", str(se["out"]), "-t", "1", "--genomad-db", str(se["gdb"]),
            "--checkv-db", str(se["cvdb"]), "--skip-vs2", "--skip-conjscan"] + list(extra)
    return subprocess.run(args, capture_output=True, text=True, env=dict(se["env"], **(env or {})))


def manifest(se):
    m = _tsv(os.path.join(se["out"], "mge_screen_manifest.tsv"))
    return dict(zip(m["key"], m["value"]))


def synthetic_calls(se):
    calls = pd.DataFrame({"accession": ["GA", "GB"], "island_id": ["i1", "i1"], "replicon": ["c1", "c1"],
                          "start": ["1", "5001"], "end": ["3000", "7000"], "strand": ["+", "+"],
                          "length_bp": ["3000", "2000"], "coord": ["c1:1-3000", "c1:5001-7000"], "qc_pass": ["1", "1"],
                          "integrase": ["intA:1-900", "intB:5001-5900"]})
    genes = pd.DataFrame({"accession": ["GA", "GB"], "island_id": ["i1", "i1"], "gene_id": ["intA", "intB"],
                          "replicon": ["c1", "c1"], "gene_start": ["1", "5001"], "gene_end": ["900", "5900"],
                          "category": ["integrase", "integrase"], "product": ["tyrosine recombinase"] * 2})
    cp, gp = se["tmp"] / "island_calls.tsv", se["tmp"] / "island_genes.tsv"
    calls.to_csv(cp, sep="\t", index=False)
    genes.to_csv(gp, sep="\t", index=False)
    return str(cp), str(gp)


def classify(se, *extra):
    cp, gp = synthetic_calls(se)
    args = [sys.executable, CLASSIFIER, "--island-calls", cp, "--island-genes", gp, "--genomad-dir", str(se["out"]),
            "--outdir", str(se["tmp"] / "cls"), "--no-figures", "--domain", "A"] + list(extra)
    return subprocess.run(args, capture_output=True, text=True, cwd=REPO, env=se["env"])


def test_screen_end_to_end_manifest_is_accepted(screen_env):
    """MC-23, MC-19: a complete screen writes a manifest (checksums, per-tool status/version); the classifier checks
    it and the map/length consistency, and classifies the screened islands."""
    p = screen(screen_env)
    assert p.returncode == 0, p.stderr
    m = manifest(screen_env)
    assert (m["genomad_status"], m["checkv_status"], m["vs2_status"], m["conjscan_status"]) == ("OK", "OK", "SKIPPED",
                                                                                              "SKIPPED")
    assert m["n_sequences"] == "2" and len(m["input_sha256"]) == 64 and "stub" in m["genomad_version"]
    assert m["checkv_version"] == "CheckV, version 1.1.1 (test stub)"
    mp = _tsv(os.path.join(screen_env["out"], "island_seq_map.tsv"))
    assert list(mp["island_uid"]) == ["GA__i1", "GB__i1"] and list(mp["length_bp"]) == ["3000", "2000"]
    c = classify(screen_env, "--checkv", str(screen_env["out"] / "checkv" / "quality_summary.tsv"))
    assert c.returncode == 0, c.stderr[-3000:]
    assert "no mge_screen_manifest.tsv" not in c.stderr
    cls = _tsv(screen_env["tmp"] / "cls" / "island_mge_classification.tsv")
    assert list(cls["island_uid"]) == ["GA__i1", "GB__i1"] and set(cls["mge_class"]) == {"other"}


def test_screen_removes_stale_outputs(screen_env):
    """MC-23: outputs of a previous run never survive: a skipped CheckV removes the old checkv/ directory, and a
    classifier given that old CheckV table refuses it as stale."""
    assert screen(screen_env).returncode == 0
    keep = screen_env["tmp"] / "old_checkv.tsv"
    shutil.copy(screen_env["out"] / "checkv" / "quality_summary.tsv", keep)
    p = screen(screen_env, "--skip-checkv")
    assert p.returncode == 0, p.stderr
    assert not (screen_env["out"] / "checkv").exists() and "removed previous output" in p.stdout
    assert manifest(screen_env)["checkv_status"] == "SKIPPED"
    c = classify(screen_env, "--checkv", str(keep))
    assert c.returncode == 1 and "stale output" in c.stderr, c.stderr[-2000:]


def test_screen_genomad_failure_is_fatal(screen_env):
    """MC-23, MC-19: a failed geNomad run exits 1, leaves no partial geNomad directory, and the classifier then
    refuses to run instead of classifying from NaN scores."""
    assert screen(screen_env).returncode == 0
    p = screen(screen_env, env={"STUB_GENOMAD_RC": "1"})
    assert p.returncode == 1 and "genomad failed" in p.stderr
    assert not (screen_env["out"] / "genomad").exists()
    assert manifest(screen_env)["genomad_status"] == "FAILED"
    c = classify(screen_env)
    assert c.returncode == 1 and "aggregated_classification" in c.stderr, c.stderr[-2000:]
    env = dict(screen_env["env"], PATH=os.pathsep.join([os.path.dirname(sys.executable), "/usr/bin", "/bin"]))
    q = subprocess.run(["bash", SCREEN, "-f", str(screen_env["fa"]), "-o", str(screen_env["out"]), "--skip-checkv",
                        "--skip-vs2", "--skip-conjscan"], capture_output=True, text=True, env=env)
    assert q.returncode == 1 and "'genomad' not on PATH" in q.stderr


def test_screen_input_validation(screen_env):
    """MC-23: an empty FASTA is 'nothing to screen' (exit 3), headers that are not island keys or contain '|' are
    refused (exit 1), and usage errors exit 2."""
    empty = screen_env["tmp"] / "empty.fna"
    empty.write_text("")
    assert screen(screen_env, fa=empty).returncode == 3
    bad = screen_env["tmp"] / "bad.fna"
    bad.write_text(">GA__NoNick.56.HYP|DUF11\nACGT\n")
    p = screen(screen_env, fa=bad)
    assert p.returncode == 1 and "not an island key" in p.stderr
    dup = screen_env["tmp"] / "dup.fna"
    dup.write_text(">GA__i1\nACGT\n>GA__i1\nACGT\n")
    assert screen(screen_env, fa=dup).returncode == 1
    assert screen(screen_env, "--bogus").returncode == 2


def test_screen_calibration_guard(screen_env):
    """MC-08: --genomad-calibrate passes --enable-score-calibration only with >= 1,000 sequences, and the manifest
    records whether calibration ran; with calibration the classifier reports calibrated scores."""
    p = screen(screen_env, "--genomad-calibrate")
    assert p.returncode == 0
    log = open(screen_env["env"]["STUB_LOG"]).read()
    assert "--enable-score-calibration" not in log
    assert manifest(screen_env)["genomad_calibration"].startswith("requested but not run: n=2 < 1000")
    big = screen_env["tmp"] / "big.fna"
    big.write_text("".join(">G%04d__i1\nACGTACGTAC\n" % i for i in range(1000)))
    p = screen(screen_env, "--genomad-calibrate", "--skip-checkv", fa=big)
    assert p.returncode == 0, p.stderr
    assert "--enable-score-calibration" in open(screen_env["env"]["STUB_LOG"]).read().splitlines()[-1]
    assert manifest(screen_env)["genomad_calibration"] == "enabled (n=1000 sequences)"


def test_screen_header_names_its_consumer():
    """MC-24: the screen script's header names classify_and_analyze_islands.py as the consumer of its outputs."""
    head = "".join(open(SCREEN).readlines()[:6])
    assert "consumed by classify_and_analyze_islands.py" in head
    assert "for MGE classification by classify_islands.py" not in head


def test_classifier_refuses_changed_map(screen_env):
    """MC-23: a positional map rewritten after the screen (e.g. after island_sequences.fna changed) no longer matches
    the manifest checksum and is refused."""
    assert screen(screen_env).returncode == 0
    mp = _tsv(screen_env["out"] / "island_seq_map.tsv")
    mp.loc[:, ["accession", "island_uid", "length_bp"]] = mp.loc[::-1, ["accession", "island_uid", "length_bp"]].values
    mp.to_csv(screen_env["out"] / "island_seq_map.tsv", sep="\t", index=False)
    c = classify(screen_env)
    assert c.returncode == 1 and "island_seq_map.tsv changed after the screen run" in c.stderr, c.stderr[-2000:]


@pytest.fixture
def june_copy(tmp_path):
    return build_june_workspace(str(tmp_path / "ws"))


def _replace_genomad_with_links(ws, skip=()):
    """Replace the genomad symlink by a directory of per-subdirectory symlinks, leaving out ``skip``."""
    g = os.path.join(ws["mge"], "genomad")
    src = os.path.realpath(g)
    os.unlink(g)
    os.mkdir(g)
    for sub in os.listdir(src):
        if sub not in skip:
            os.symlink(os.path.join(src, sub), os.path.join(g, sub))
    return src


def test_missing_aggregated_table_is_an_error(june_copy, tmp_path):
    """MC-19: without geNomad's aggregated classification the classifier stops (the baseline classified from NaN
    scores, so R4/R6 could never fire and module-negative islands became 'other'/strong)."""
    _replace_genomad_with_links(june_copy, skip=("island_seqs.renamed_aggregated_classification",))
    p = run_classifier(june_copy, tmp_path / "out", check=False)
    assert p.returncode == 1 and "no geNomad *_aggregated_classification.tsv" in p.stderr, p.stderr[-2000:]


def test_two_genomad_runs_are_ambiguous(june_copy, tmp_path):
    """MC-19: two geNomad runs under --genomad-dir are refused instead of silently taking the first sorted match."""
    src = os.path.realpath(os.path.join(june_copy["mge"], "genomad"))
    os.symlink(src, os.path.join(june_copy["mge"], "genomad_previous"))
    p = run_classifier(june_copy, tmp_path / "out", check=False)
    assert p.returncode == 1 and "2 geNomad runs" in p.stderr, p.stderr[-2000:]


def test_map_and_genomad_must_match(june_copy, tmp_path):
    """MC-19: the island map and geNomad's sequence set must be identical."""
    mp = _tsv(os.path.join(june_copy["mge"], "island_seq_map.tsv"))
    mp.iloc[1:].to_csv(os.path.join(june_copy["mge"], "island_seq_map.tsv"), sep="\t", index=False)
    p = run_classifier(june_copy, tmp_path / "out", check=False)
    assert p.returncode == 1 and "not in the map" in p.stderr, p.stderr[-2000:]


def test_lengths_must_match(june_copy, tmp_path):
    """MC-19, MC-23: swapping two map entries (old evidence attached to other islands by position) is detected from
    the tool-reported lengths."""
    mp = _tsv(os.path.join(june_copy["mge"], "island_seq_map.tsv"))
    i, j = 0, 1
    mp.loc[[i, j], "new_id"] = mp.loc[[j, i], "new_id"].values
    mp.to_csv(os.path.join(june_copy["mge"], "island_seq_map.tsv"), sep="\t", index=False)
    p = run_classifier(june_copy, tmp_path / "out", check=False)
    assert p.returncode == 1 and "do not match the island map" in p.stderr and "CheckV length of" in p.stderr, \
        p.stderr[-2000:]


def test_vs2_circular_trimming_is_not_a_mismatch(tmp_path):
    """VirSorter2 2.2.4 records a circular input (terminal direct repeat) without its duplicated 3' overlap
    (scripts/circular-linear-split.py): the length check applies the same rule to the renamed FASTA, and any other
    VirSorter2 length difference is still a mismatch (found by the tier validation: 21 complete virus and plasmid
    genomes with terminal repeats)."""
    core = "ATGACCGTTAGCATTGCAGGTCAATCGGATCCTAGGCTTAAGCGTACGATCGTTGACCATG" * 20
    rep = core[:57]
    circ = core + rep                      # 57 bp terminal direct repeat
    assert caa.vs2_input_length(circ) == len(core)
    lin = "GGGGGCCCCC" + "AT" * 500       # prefix never recurs: linear
    assert caa.vs2_input_length(lin) == len(lin)
    # the last later occurrence of the 10-bp prefix decides (here its tail is not the sequence start: linear)
    tricky = "ACGTACGTAC" + "T" * 200 + "ACGTACGTAC" + "G" * 50 + "ACGTACGTAC" + "GG"
    assert caa.vs2_input_length(tricky) == len(tricky)
    fa = tmp_path / "renamed.fna"
    fa.write_text(">isl1\n%s\n>isl2\n%s\n" % (circ, lin))
    vlen = caa.fasta_vs2_lengths(str(fa))
    assert vlen == {"isl1": len(core), "isl2": len(lin)}
    fa_len = caa.fasta_lengths(str(fa))
    scores = {"isl1": {}, "isl2": {}}
    genes = pd.DataFrame({"gene": ["isl1_1", "isl2_1"]})
    ok = {"__inputs__": {"isl1": len(core), "isl2": len(lin)}}
    assert caa.check_consistency(["isl1", "isl2"], scores, genes, None, None, {}, ok, fa_len, {}, vlen)
    bad = {"__inputs__": {"isl1": len(core) - 1, "isl2": len(lin)}}
    with pytest.raises(caa.IngestError, match="VirSorter2 input length of isl1"):
        caa.check_consistency(["isl1", "isl2"], scores, genes, None, None, {}, bad, fa_len, {}, vlen)
    with pytest.raises(caa.IngestError, match="VirSorter2 input length of isl1"):   # without sequences: strict
        caa.check_consistency(["isl1", "isl2"], scores, genes, None, None, {}, ok, fa_len, {})


def test_island_ids_with_pipe_are_refused(june_ws, tmp_path):
    """MC-19: island ids with '|' (28 of the 76 June ids) are not contract island keys; without the explicit
    --legacy-island-ids path the classifier stops with an explanation instead of mis-joining them."""
    p = run_classifier(june_ws, tmp_path / "out", check=False, legacy=False)
    assert p.returncode == 1 and "cannot build island keys" in p.stderr, p.stderr[-2000:]
    assert "'|' is not allowed in identifiers" in p.stderr and "NoNick.56.HYP|DUF11" in p.stderr
    assert "--legacy-island-ids" in p.stderr


def test_legacy_island_id_rule(june_ws, tmp_path):
    """MC-19: --legacy-island-ids applies exactly collect_islands.py's safe_island_id rule ('|' and whitespace runs
    -> '_', '__' -> '_'), keeps the TIGER id in tiger_island_id, and maps the 76 June islands to 76 distinct keys."""
    from conftest import JUNE
    assert caa.legacy_island_id("NoNick.56.HYP|DUF11") == "NoNick.56.HYP_DUF11"
    assert [caa.legacy_island_id(x) for x in ("a |b", "x||y", "x\t y", "a_|b", "NoNick.8.CMD")] == \
        ["a_b", "x_y", "x_y", "a_b", "NoNick.8.CMD"]
    calls = _tsv(os.path.join(JUNE, "results", "island_calls.tsv"))
    conv = caa.apply_legacy_ids(calls, "island_calls")
    assert (conv["island_id"] != calls["island_id"]).sum() == 28
    assert list(conv["tiger_island_id"]) == list(calls["island_id"])
    assert len(set(zip(conv["accession"], conv["island_id"]))) == 76
    out = run_classifier(june_ws, tmp_path / "o")
    cls = _tsv(tmp_path / "o" / "island_mge_classification.tsv")
    assert "G0038_i2__NoNick.56.HYP_DUF11" in set(cls["island_uid"]) and not cls["island_uid"].str.contains("|", regex=False).any()
    assert cls.set_index("island_uid").at["G0038_i2__NoNick.56.HYP_DUF11", "tiger_island_id"] == "NoNick.56.HYP|DUF11"
    assert "28 island_id value(s) in island_calls.tsv rewritten" in out.stdout + out.stderr


def test_no_genomad_requires_explicit_fallback(june_ws, tmp_path):
    """MC-19, MC-09: without geNomad output the classifier stops (exit 1) unless --annotation-fallback is given;
    fallback calls are all provisional (rules F1-F6), documented as such, and the composition figure names the
    method."""
    base = [sys.executable, CLASSIFIER, "--island-calls", june_ws["calls"], "--island-genes", june_ws["genes"],
            "--domain", "A", "--legacy-island-ids"]
    p = subprocess.run(base + ["--outdir", str(tmp_path / "a"), "--no-figures"], capture_output=True, text=True, cwd=REPO)
    assert p.returncode == 1 and "no geNomad classification available" in p.stderr
    q = subprocess.run(base + ["--outdir", str(tmp_path / "b"), "--annotation-fallback"], capture_output=True,
                       text=True, cwd=REPO)
    assert q.returncode == 0, q.stderr[-2000:]
    cls = _tsv(tmp_path / "b" / "island_mge_classification.tsv")
    assert len(cls) == 76 and set(cls["mge_confidence"]) == {"provisional"}
    assert cls["decision_rule"].str.match(r"F[1-6] ").all()
    doc = open(tmp_path / "b" / "classification_criteria.md").read()
    assert "Classification method: **annotation_fallback**" in doc and "- **F1 virus**" in doc and "R1a" not in doc
    svg = open(tmp_path / "b" / "fig_01_class_composition.svg").read()
    assert "(annotation_fallback)" in svg and "(geNomad)" not in svg


def test_classifier_run_tools_here_cleans_and_fails_loudly(screen_env):
    """MC-23, MC-19: with --genomad-db and --island-sequences the classifier runs geNomad itself in
    <outdir>/mge_screen: previous screen outputs are removed first, a failing geNomad is an error (exit 1), and
    headers that are not island keys are refused."""
    cp, gp = synthetic_calls(screen_env)
    out = screen_env["tmp"] / "cls_here"
    base = [sys.executable, CLASSIFIER, "--island-calls", cp, "--island-genes", gp, "--genomad-db",
            str(screen_env["gdb"]), "--outdir", str(out), "--no-figures", "--domain", "A"]
    p = subprocess.run(base + ["--island-sequences", str(screen_env["fa"])], capture_output=True, text=True,
                       cwd=REPO, env=screen_env["env"])
    assert p.returncode == 0, p.stderr[-2000:]
    m = _tsv(out / "mge_screen" / "mge_screen_manifest.tsv")
    assert dict(zip(m["key"], m["value"]))["genomad_status"] == "OK"
    assert len(_tsv(out / "island_mge_classification.tsv")) == 2
    marker = out / "mge_screen" / "stale_marker.txt"
    marker.write_text("old")
    q = subprocess.run(base + ["--island-sequences", str(screen_env["fa"])], capture_output=True, text=True,
                       cwd=REPO, env=dict(screen_env["env"], STUB_GENOMAD_RC="1"))
    assert q.returncode == 1 and "geNomad failed" in q.stderr
    assert not marker.exists() and not (out / "mge_screen" / "mge_screen_manifest.tsv").exists()
    bad = screen_env["tmp"] / "bad.fna"
    bad.write_text(">GA__NoNick.56.HYP|DUF11\nACGT\n")
    r = subprocess.run(base + ["--island-sequences", str(bad)], capture_output=True, text=True, cwd=REPO,
                       env=screen_env["env"])
    assert r.returncode == 1 and "is not an island key" in r.stderr, r.stderr[-1500:]


def test_screen_conjscan_search_feeds_the_classifier(screen_env):
    """MC-02, MC-04, MC-16, MC-23: the CONJscan HMM search runs one profile at a time (profiles written by different
    HMMER3 versions cannot be concatenated), its hits are recorded in the manifest and picked up by the classifier:
    VirB4 + T4CP on distinct genes make a strong ICE, and the search is named in 'conjugation_search'."""
    prof = screen_env["tmp"] / "conjscan_profiles"
    prof.mkdir()
    (prof / "virb4.hmm").write_text("HMMER3/f [3.4 | Aug 2023]\nNAME  virb4\nGA    25.0 25.0\n//\n")
    (prof / "t4cp2.hmm").write_text("HMMER3/b [3.0 | March 2010]\nNAME  t4cp2\nGA    25.0 25.0\n//\n")
    p = subprocess.run(["bash", SCREEN, "-f", str(screen_env["fa"]), "-o", str(screen_env["out"]), "-t", "1",
                        "--genomad-db", str(screen_env["gdb"]), "--skip-checkv", "--skip-vs2",
                        "--conjscan-profiles", str(prof)], capture_output=True, text=True,
                       env=dict(screen_env["env"], STUB_CJ_HITS="isl000001_2:virb4,isl000001_3:t4cp2"))
    assert p.returncode == 0, p.stderr
    m = manifest(screen_env)
    assert (m["conjscan_status"], m["conjscan_n_profiles"], m["conjscan_hits"]) == ("OK", "2", "conjscan/conjscan.domtblout")
    assert m["conjscan_version"] == "HMMER 3.4"
    c = classify(screen_env)
    assert c.returncode == 0, c.stderr[-2000:]
    assert "using the CONJscan HMM hits recorded in the screen manifest" in c.stdout + c.stderr
    cls = _tsv(screen_env["tmp"] / "cls" / "island_mge_classification.tsv").set_index("island_uid")
    ga = cls.loc["GA__i1"]
    assert (ga["mge_class"], ga["mge_confidence"], ga["decision_rule"].split()[0]) == ("ICE", "strong", "R2")
    assert ga["n_mpf_components"] == "2" and ga["t4cp"] == "1" and ga["relaxase"] == "0"
    assert "CONJscan HMM search (2 proteins with hits)" in ga["conjugation_search"]
    assert ga["mobility"] == "MPF without relaxase"
    assert cls.loc["GB__i1", "mge_class"] == "other"


def test_screen_legacy_island_ids(screen_env):
    """MC-23, MC-19: run_mge_screen.sh --legacy-island-ids rewrites June-era headers with the safe_island_id rule
    (map and manifest record it); without the option such headers are refused (test_screen_input_validation)."""
    fa = screen_env["tmp"] / "june_style.fna"
    fa.write_text(">GA__NoNick.56.HYP|DUF11\n" + "ACGT" * 750 + "\n>GB__i1\n" + "ACGT" * 500 + "\n")
    p = screen(screen_env, "--legacy-island-ids", fa=fa)
    assert p.returncode == 0, p.stderr
    mp = _tsv(os.path.join(screen_env["out"], "island_seq_map.tsv"))
    assert list(mp["island_uid"]) == ["GA__NoNick.56.HYP_DUF11", "GB__i1"]
    assert manifest(screen_env)["legacy_island_ids"] == "1"


def test_category_codes_are_not_module_evidence(screen_env):
    """MC-00, MC-02, MC-06: island_genes category codes (collect_islands.py) are cargo only: REP/PAR are not plasmid
    evidence and MOB/CONJ are not relaxase/MPF evidence, in the geNomad path and in --annotation-fallback; only
    'integrase' is used, to locate the island integrase."""
    assert screen(screen_env).returncode == 0
    cp, gp = synthetic_calls(screen_env)
    g = _tsv(gp)
    extra = pd.DataFrame({"accession": ["GA"] * 4, "island_id": ["i1"] * 4, "gene_id": ["c1", "c2", "c3", "c4"],
                          "replicon": ["c1"] * 4, "gene_start": ["1001", "1501", "2001", "2501"],
                          "gene_end": ["1400", "1900", "2400", "2900"], "category": ["REP", "PAR", "MOB", "CONJ"],
                          "product": ["hypothetical protein"] * 4})
    pd.concat([g, extra]).to_csv(gp, sep="\t", index=False)
    for extra_args, rule in (([], "R7"), (["--annotation-fallback"], "F")):
        out = screen_env["tmp"] / ("codes_" + rule)
        args = [sys.executable, CLASSIFIER, "--island-calls", cp, "--island-genes", gp, "--outdir", str(out),
                "--no-figures", "--domain", "A"] + (["--genomad-dir", str(screen_env["out"])] if not extra_args else extra_args)
        p = subprocess.run(args, capture_output=True, text=True, cwd=REPO, env=screen_env["env"])
        assert p.returncode == 0, p.stderr[-2000:]
        ga = _tsv(out / "island_mge_classification.tsv").set_index("island_uid").loc["GA__i1"]
        assert (ga["rep_gene"], ga["par_gene"], ga["relaxase"], ga["n_mpf_components"]) == ("0", "0", "0", "0")
        assert ga["mge_class"] in ("other", "virus") and ga["decision_rule"].startswith(rule)
    cargo = caa.island_cargo(pd.DataFrame({"island_uid": ["GA__i1"]}), caa.uid_table(_tsv(gp), "genes"))
    assert cargo["GA__i1"] == {"REP", "PAR", "MOB", "CONJ"}
    assert caa.cargo_label("RM") == "restriction-modification (RM)"
