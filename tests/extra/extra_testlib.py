"""Helpers shared by the tests in tests/extra (paths, script runner, June inputs, synthetic data)."""
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin")
BASELINE = os.path.join(HERE, "baseline_scripts")
FIX = os.path.join(HERE, "fixtures")
R_REF = os.path.join(FIX, "r_reference")
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
JUNE_COUNTS = os.path.join(JUNE, "results", "island_mge_analysis", "per_genome_class_counts.tsv")
JUNE_CLASS = os.path.join(JUNE, "results", "island_mge_analysis", "island_mge_classification.tsv")
JUNE_GT = os.path.join(JUNE, "results", "island_summary_per_genome.tsv")
JUNE_DESIGN = os.path.join(FIX, "june_design.tsv")   # byte copy of nanopore_metadata_cds.txt (CRLF, species/location)

if BIN not in sys.path:
    sys.path.insert(0, BIN)


def run_script(script, args, baseline=False, cwd=None):
    """Run bin/<script> (or the baseline copy) as a subprocess; returns CompletedProcess (text)."""
    path = os.path.join(BASELINE if baseline else BIN, script)
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONWARNINGS="ignore")
    return subprocess.run([sys.executable, path] + [str(a) for a in args], capture_output=True, text=True, cwd=cwd,
                          env=env, timeout=900)


def write_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)
    return str(path)


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def june_genome_table(path):
    """Explicit legacy path: contract-format genome table (contract 2.2) from the June run's table, written before the
    collect_islands fix with statuses 'completed' and 'MISSING_islesFinal'. Statuses follow what the fixed
    collect_islands.py assigns to the June run from its run.log completion records (Aggregation evidence
    tests/aggregation/evidence/june_validation_morty.tsv, CC-14: 57 ok, 16 no_islands): 'completed' with islands ->
    ok, 'completed' without -> no_islands, 'MISSING_islesFinal' (13 runs that completed with zero islands, L01) ->
    no_islands with n_islands = 0. Values the June table does not have (genome length and replicon count of those 13)
    stay empty; G0315_i2, one of them, has no row in the June design table."""
    gt = pd.read_csv(JUNE_GT, sep="\t", dtype=str, keep_default_na=False)
    gt.loc[gt["status"] == "MISSING_islesFinal", "n_islands"] = "0"
    n = pd.to_numeric(gt["n_islands"], errors="coerce").fillna(0)
    gt["status"] = np.where(n > 0, "ok", "no_islands")
    gt["status_source"] = "run.log"
    return write_tsv(gt, path)


def june_design():
    d = pd.read_csv(JUNE_DESIGN, sep="\t", dtype=str)
    d.columns = [c.strip() for c in d.columns]
    return d.apply(lambda s: s.str.strip())


def gtdb_meta_local(path, taxonomy="d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;"
                                    "f__Methanobacteriaceae;g__Methanobrevibacter_A;s__Methanobrevibacter_A smithii"):
    """GTDB-format metadata keyed by the June genome ids (the audit's 'GTDB-format metadata keyed by the run's IDs'),
    with distinct per-genome trait values."""
    d = june_design()
    i = np.arange(len(d))
    m = pd.DataFrame({"accession": d["accession"], "gtdb_taxonomy": taxonomy,
                      "genome_size": d["genome_size"].astype(int), "gc_percentage": d["gc"].astype(float),
                      "coding_density": (0.85 + (i % 7) * 0.005).round(3), "n50_contigs": 1_000_000 + i,
                      "contig_count": 1 + i % 5, "checkm2_completeness": (95.0 + (i % 5))})
    return write_tsv(m, path)


def svg_text(path):
    """All text of an SVG written with svg.fonttype='none' (titles stay text), whitespace-normalised."""
    raw = open(path, encoding="utf-8").read()
    txt = " ".join(re.findall(r">([^<>]+)<", raw))
    return " ".join(txt.replace("&gt;", ">").replace("&lt;", "<").replace("&amp;", "&").split())


# ------------------------------------------------------------------------------------------- synthetic data
def sim_class_counts(n_genomes=600, seed=1, p_counts=(0.0, 0.7, 0.18, 0.08, 0.04), classes=None, probs=None,
                     strata=None, gca=True):
    """Per-genome class counts with class labels drawn independently for every island (no association between
    classes). p_counts: distribution of islands per genome over 0..4. strata: optional dict stratum -> class
    probabilities (genomes split evenly), which creates population structure without within-stratum association.
    Returns (counts, genome_table, design) DataFrames."""
    rng = np.random.default_rng(seed)
    classes = classes or ["plasmid", "virus", "phage_plasmid", "other"]
    probs = np.asarray(probs if probs is not None else [0.3, 0.25, 0.15, 0.3])
    rows, gt, de = [], [], []
    names = list(strata) if strata else ["all"]
    for i in range(n_genomes):
        acc = f"GCA_{i:09d}.1" if gca else f"G{i:04d}_i1"
        st = names[i * len(names) // n_genomes]
        pr = np.asarray(strata[st]) if strata else probs
        n = int(rng.choice(len(p_counts), p=np.asarray(p_counts) / np.sum(p_counts)))
        lab = list(rng.choice(classes, size=n, p=pr / pr.sum()))
        c = {k: lab.count(k) for k in classes}
        if n:
            rows.append({"accession": acc, **c})
        gt.append({"genome": acc, "accession": acc, "status": "ok" if n else "no_islands", "n_islands": n,
                   "genome_length_bp": int(rng.uniform(1.7e6, 2.2e6))})
        de.append({"accession": acc, "species": "sp_" + st, "location": "loc_" + st})
    return pd.DataFrame(rows), pd.DataFrame(gt), pd.DataFrame(de)
