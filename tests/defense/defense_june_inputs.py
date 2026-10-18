"""Upgrade the June 2026 baseline tables (tests/fixtures/june, read-only) to contract revision 1 inputs.

The baseline run predates the contract: its genome table uses 'completed'/'MISSING_islesFinal' and 28 of 76
TIGER island_ids contain '|', which mi_common.keys.island_uid() rejects. For regression tests (and the morty
evidence runs) the tables are rewritten into a temporary directory:

* genome table: status 'completed' -> 'ok' (n_islands > 0) or 'no_islands' (0); 'MISSING_islesFinal' ->
  'no_islands' with n_islands = 0 (finding L01: all 13 such genomes ended with rc=0 and no calls);
* island_id: the rule collect_islands.py now applies (safe_island_id: '|' -> '_', whitespace runs -> '_', then
  '__' collapsed to '_'; e.g. NoNick.56.HYP|DUF11 -> NoNick.56.HYP_DUF11) in every table that carries island ids
  (island_calls, island_genes, classification); the TIGER id is kept in 'tiger_island_id' and island_uid =
  accession__island_id is added, as in the current collect_islands.py output;
* island_calls: 'pct_support' is renamed 'supp_pct_of_genome_max' (current collect_islands.py name).
This is the explicit legacy path for the June fixture; the scripts themselves never rewrite island ids.
The fixture files themselves are never modified.
"""
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "bin"))
from mi_common import keys  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
RESULTS = os.path.join(JUNE, "results")
METADATA = os.path.join(REPO, "nanopore_metadata_cds.txt")


def _read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def safe_island_id(x):
    """collect_islands.py island_id rule (driver interface notice; do not vary it)."""
    s = re.sub(r"\s+", "_", str(x).replace("|", "_"))
    while "__" in s:
        s = s.replace("__", "_")
    return s


def genome_table():
    g = _read(os.path.join(RESULTS, "island_summary_per_genome.tsv"))
    n = pd.to_numeric(g["n_islands"], errors="coerce").fillna(0).astype(int)
    g["status"] = ["ok" if (s == "completed" and k > 0) else "no_islands" for s, k in zip(g["status"], n)]
    g["n_islands"] = n.astype(str)
    return g


def island_table(name):
    t = _read(os.path.join(RESULTS, name))
    if "island_id" in t.columns:
        if "tiger_island_id" not in t.columns:
            t["tiger_island_id"] = t["island_id"]
        t["island_id"] = t["island_id"].map(safe_island_id)
        t["island_uid"] = [keys.island_uid(a, i) for a, i in zip(t["accession"], t["island_id"])]
    if "pct_support" in t.columns:
        t = t.rename(columns={"pct_support": "supp_pct_of_genome_max"})
    return t


def write_inputs(outdir, genomes=None):
    """Write contract-format June inputs into ``outdir``; returns {name: path}.

    genomes: optional accessions to keep (e.g. the six genomes of tests/defense/data/june_extract); every table
    is restricted to them so that the genome table stays the analysed universe."""
    os.makedirs(outdir, exist_ok=True)
    paths = {}
    tables = {"genome_table": genome_table(),
              "island_calls": island_table("island_calls.tsv"),
              "island_genes": island_table("island_genes.tsv"),
              "island_classification": island_table(os.path.join("island_mge_analysis",
                                                                 "island_mge_classification.tsv")),
              "replicon_summary": _read(os.path.join(RESULTS, "replicon_summary.tsv"))}
    for k, df in tables.items():
        if genomes is not None:
            col = "accession" if "accession" in df.columns else "genome"
            df = df[df[col].isin(set(genomes))]
        p = os.path.join(outdir, k + ".tsv")
        df.to_csv(p, sep="\t", index=False, lineterminator="\n")
        paths[k] = p
    paths["metadata"] = METADATA
    return paths


EXTRACT = os.path.join(HERE, "data", "june_extract")
EXTRACT_GENOMES = ("G0010_i1", "G0115_i2", "G0120_i2", "G0349_i1", "G0363_i4", "T262_i2")


def extract_inputs(outdir):
    """Contract inputs for the six-genome June extract (trimmed Prokka GFFs + their DefenseFinder systems)."""
    paths = write_inputs(outdir, EXTRACT_GENOMES)
    paths["gff_dir"] = EXTRACT
    paths["defensefinder"] = os.path.join(EXTRACT, "defense_systems_extract.tsv")
    return paths


def island_fasta(src, dst, keep=None):
    """Copy a legacy island_sequences.fna, rewriting headers '<accession>__<TIGER id>' to the island_uid of the
    current collect_islands.py (safe_island_id); returns the number of sequences written."""
    n, cur = 0, False
    with open(src) as fi, open(dst, "w") as fo:
        for ln in fi:
            if ln.startswith(">"):
                acc, iid = ln[1:].split()[0].split("__", 1)
                cur = keep is None or acc in keep
                if cur:
                    fo.write(">" + keys.island_uid(acc, safe_island_id(iid)) + "\n")
                    n += 1
            elif cur:
                fo.write(ln)
    return n


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="convert the June fixture tables (legacy path) into OUTDIR")
    ap.add_argument("outdir")
    ap.add_argument("--island-fasta", default="", help="legacy island_sequences.fna to convert as well")
    a = ap.parse_args()
    paths = write_inputs(a.outdir)
    if a.island_fasta:
        paths["island_fasta"] = os.path.join(a.outdir, "island_sequences.fna")
        print("island sequences:", island_fasta(a.island_fasta, paths["island_fasta"]))
    for k, v in paths.items():
        print(f"{k}\t{v}")
