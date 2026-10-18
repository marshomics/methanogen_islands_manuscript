"""Fixtures for the MGE-classifier tests (leaf 'mge').

The June 2026 fixtures are never edited. ``june_ws`` builds a temporary copy of the inputs the classifier needs:

* island_calls, island_genes and island_seq_map are copied UNCHANGED: 28/76 June island ids contain '|' (e.g.
  'NoNick.56.HYP|DUF11'), which contract section 1 forbids. They are keyed through the classifier's explicit legacy
  path ``--legacy-island-ids`` (collect_islands.py's safe_island_id rule: '|' and whitespace runs -> '_', '__' ->
  '_'), which ``run_classifier`` passes whenever the script supports it (the baseline script reads them natively);
* the geNomad / CheckV / VirSorter2 directories are symlinked unchanged (they use the renamed ids isl000001...);
* a contract genome table is derived from the June island_summary_per_genome.tsv (legacy statuses): 'completed' ->
  ok / no_islands by n_islands; 'MISSING_islesFinal' -> no_islands (finding L01: all 13 such genomes finished with
  rc 0 and no islands), with genome_length_bp taken from nanopore_metadata_cds.txt where the June row is empty.

``run_classifier`` runs a classifier script (default: bin/classify_and_analyze_islands.py; override with the
environment variable MGE_CLASSIFIER, e.g. the baseline script extracted with git show, to show that a test fails
on the baseline code).
"""
import os
import re
import subprocess
import sys

import pandas as pd
import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.join(REPO, "bin")
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
META = os.path.join(REPO, "nanopore_metadata_cds.txt")
CLASSIFIER = os.environ.get("MGE_CLASSIFIER") or os.path.join(BIN, "classify_and_analyze_islands.py")
LEGACY = os.environ.get("MGE_LEGACY") or os.path.join(BIN, "classify_islands.py")
GENES = os.path.join(JUNE, "results", "mge", "genomad", "island_seqs.renamed_annotate", "island_seqs.renamed_genes.tsv")
AGG = os.path.join(JUNE, "results", "mge", "genomad", "island_seqs.renamed_aggregated_classification",
                   "island_seqs.renamed_aggregated_classification.tsv")
# plasmid-specific Rep families (Pfam 34.0 / eggNOG 5.0.2; tests/mge/data/panel_accessions_verified.tsv)
REP_ACCS = {"PF01446", "PF01719", "PF01051", "PF02486", "PF06970", "PF03090", "PF04796", "PF05732", "PF03428",
            "PF07042", "PF10134", "PF02387", "COG5527", "COG5655", "COG2946"}


def _read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def _write(df, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def build_june_workspace(root):
    res = os.path.join(JUNE, "results")
    out = os.path.join(root, "results")
    for name in ("island_calls.tsv", "island_genes.tsv"):
        _write(_read(os.path.join(res, name)), os.path.join(out, name))
    mge = os.path.join(out, "mge")
    os.makedirs(mge, exist_ok=True)
    for sub in ("genomad", "checkv", "vs2"):
        os.symlink(os.path.join(res, "mge", sub), os.path.join(mge, sub))
    _write(_read(os.path.join(res, "mge", "island_seq_map.tsv")), os.path.join(mge, "island_seq_map.tsv"))
    gs = _read(os.path.join(res, "island_summary_per_genome.tsv"))
    meta = pd.read_csv(META, sep="\t", dtype=str, keep_default_na=False)
    meta.columns = [c.strip() for c in meta.columns]
    size = dict(zip(meta["accession"].str.strip(), meta["genome_size"].str.strip()))
    n = pd.to_numeric(gs["n_islands"], errors="coerce").fillna(0).astype(int)
    gs["status"] = ["ok" if (s == "completed" and k > 0) else "no_islands" for s, k in zip(gs["status"], n)]
    gs["n_islands"] = n.astype(str)
    gs["genome_length_bp"] = [g if g else size.get(a, "") for a, g in zip(gs["accession"], gs["genome_length_bp"])]
    _write(gs, os.path.join(out, "island_summary_per_genome.tsv"))
    return {"root": root, "results": out, "calls": os.path.join(out, "island_calls.tsv"),
            "genes": os.path.join(out, "island_genes.tsv"), "mge": mge,
            "checkv": os.path.join(mge, "checkv", "quality_summary.tsv"),
            "vs2": os.path.join(mge, "vs2", "final-viral-score.tsv"),
            "genome_table": os.path.join(out, "island_summary_per_genome.tsv"), "metadata": META,
            "june_classification": os.path.join(res, "island_mge_analysis", "island_mge_classification.tsv")}


@pytest.fixture(scope="session")
def june_ws(tmp_path_factory):
    return build_june_workspace(str(tmp_path_factory.mktemp("june_ws")))


def supports(script, option):
    h = subprocess.run([sys.executable, script, "--help"], capture_output=True, text=True)
    return option in (h.stdout + h.stderr)


def run_classifier(ws, outdir, extra=(), script=None, check=True, base_args=True, legacy=True):
    """Run a classifier script on the June workspace; returns CompletedProcess. ``legacy``: pass
    --legacy-island-ids when the script has it (the June tables predate safe island ids)."""
    script = script or CLASSIFIER
    args = [sys.executable, script]
    if base_args:
        args += ["--island-calls", ws["calls"], "--genomad-dir", ws["mge"], "--island-genes", ws["genes"],
                 "--checkv", ws["checkv"], "--virsorter", ws["vs2"]]
    args += ["--outdir", str(outdir)] + list(extra)
    if supports(script, "--no-figures") and "--with-figures" not in extra:
        args.append("--no-figures")
    args = [a for a in args if a != "--with-figures"]
    if supports(script, "--domain") and "--domain" not in extra:
        args += ["--domain", "A"]
    if legacy and supports(script, "--legacy-island-ids") and "--legacy-island-ids" not in extra:
        args.append("--legacy-island-ids")
    p = subprocess.run(args, capture_output=True, text=True, cwd=REPO)
    if check and p.returncode != 0:
        raise AssertionError("classifier failed (rc=%d):\n%s\n%s" % (p.returncode, p.stdout[-3000:], p.stderr[-3000:]))
    return p


@pytest.fixture(scope="session")
def june_run(june_ws, tmp_path_factory):
    """One classifier run on the June workspace with genome table + metadata (shared by many tests)."""
    out = tmp_path_factory.mktemp("june_out")
    p = run_classifier(june_ws, out, ["--genome-table", june_ws["genome_table"], "--metadata", june_ws["metadata"],
                                      "--allow-missing-metadata", "--permutations", "999"])
    tab = pd.read_csv(os.path.join(out, "island_mge_classification.tsv"), sep="\t", dtype=str, keep_default_na=False)
    return {"out": str(out), "proc": p, "cls": tab}


@pytest.fixture(scope="session")
def gene_evidence():
    """Independent per-sequence evidence from the June geNomad gene table (not from any classifier's columns)."""
    g = _read(GENES)
    g["seq"] = g["gene"].str.replace(r"_\d+$", "", regex=True)
    out = {}
    for s, sub in g.groupby("seq"):
        accs = [set(a.split(";")) for a in sub["annotation_accessions"]]
        out[s] = {"plasmid_hallmarks": int((sub["plasmid_hallmark"] == "1").sum()),
                  "rep_genes": sum(1 for a in accs if a & REP_ACCS),
                  "rad3_or_parb": sum(1 for d in sub["annotation_description"] if re.search(r"rad3|ParB-like", d))}
    return out


def safe_island_id(island_id):
    """collect_islands.py's safe_island_id rule (the classifier's legacy_island_id), for comparing June ids."""
    t = re.sub(r"\s+", "_", str(island_id).replace("|", "_"))
    while "__" in t:
        t = t.replace("__", "_")
    return t


def june_seq_names(cls, ws):
    """geNomad sequence name of every row of a classification table, by its own column or by the June map."""
    if "genomad_seq_name" in cls.columns:
        return list(cls["genomad_seq_name"])
    mp = _read(os.path.join(ws["mge"], "island_seq_map.tsv"))
    sid = {}
    for s_, a, i in zip(mp["new_id"], mp["accession"], mp["island_id"]):
        sid[(a, i)] = sid[(a, safe_island_id(i))] = s_
    return [sid[(a, i)] for a, i in zip(cls["accession"], cls["island_id"])]
