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
JUNE_MGE_FIXED = os.path.join(FIX, "june_mge_fixed_classification.tsv")   # MGE leaf evidence (fixtures/README.md)
MGE_CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "IME", "plasmid", "plasmid_score_only", "other", "unclassified"]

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


def june_fixed_class_table(path):
    """June island_mge_classification.tsv in the post-merge format: the June islands as the fixed MGE classifier calls
    them (fixtures/june_mge_fixed_classification.tsv). island_id in collect_islands' safe form with the raw TIGER id in
    tiger_island_id, island_uid = accession__island_id, mge_class / decision_rule / mge_confidence of the fixed
    classifier, rep_gene / par_gene from its typed Rep and Par genes, plasmid_hallmark = number of hallmark genes;
    geNomad score, relaxase (0 for every June island) and length_bp from the June table; 'conjugation' and 't4ss' are
    replaced by conj_full."""
    from island_marker_sensitivity import safe_island_id
    leg = pd.read_csv(JUNE_CLASS, sep="\t", dtype=str, keep_default_na=False)
    new = pd.read_csv(JUNE_MGE_FIXED, sep="\t", dtype=str, keep_default_na=False)
    leg["tiger_island_id"] = leg["island_id"]
    leg["island_id"] = leg["island_id"].map(safe_island_id)
    leg["island_uid"] = leg["accession"] + "__" + leg["island_id"]
    leg = leg.drop(columns=[c for c in ("mge_class", "decision_rule", "mge_confidence", "conjugation", "t4ss")
                            if c in leg.columns])
    m = leg.merge(new[["island_uid", "mge_class", "decision_rule", "mge_confidence", "rep_genes", "par_genes",
                       "plasmid_hallmark_annotations"]], on="island_uid", how="left", validate="one_to_one")
    assert m["mge_class"].notna().all() and len(m) == 76
    m["rep_gene"] = (m["rep_genes"] != "").astype(int)
    m["par_gene"] = (m["par_genes"] != "").astype(int)
    m["plasmid_hallmark"] = [len([x for x in str(a).split(";") if x]) for a in m["plasmid_hallmark_annotations"]]
    m["conj_full"] = 0
    m = m.drop(columns=["rep_genes", "par_genes", "plasmid_hallmark_annotations"])
    lead = ["island_uid", "accession", "island_id", "tiger_island_id"]
    return write_tsv(m[lead + [c for c in m.columns if c not in lead]], path)


def june_fixed_counts(path, genome_table_path):
    """June per_genome_class_counts.tsv in the post-merge format (classify_and_analyze_islands.per_genome_counts): one
    row per analysed genome, zero-island genomes included, with status, the fixed classifier's eight classes and
    n_islands."""
    gt = pd.read_csv(genome_table_path, sep="\t", dtype=str, keep_default_na=False)
    out = gt.loc[gt["status"].isin(["ok", "no_islands"]), ["accession", "status"]].reset_index(drop=True)
    new = pd.read_csv(JUNE_MGE_FIXED, sep="\t", dtype=str, keep_default_na=False)
    ct = pd.crosstab(new["accession"], new["mge_class"])
    for c in MGE_CLASS_ORDER:
        out[c] = out["accession"].map(ct[c]).fillna(0).astype(int) if c in ct.columns else 0
    out["n_islands"] = out[MGE_CLASS_ORDER].sum(axis=1).astype(int)
    return write_tsv(out, path)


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
