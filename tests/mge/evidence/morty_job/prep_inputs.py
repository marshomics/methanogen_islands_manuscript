"""Genome table for the end-to-end run, derived from the June island_summary_per_genome.tsv as in
tests/mge/conftest.py (legacy statuses: 'completed' -> ok / no_islands by n_islands, 'MISSING_islesFinal' ->
no_islands). island_calls / island_genes are used unchanged through --legacy-island-ids."""
import os
import sys

import pandas as pd

O, src, dst = sys.argv[1:4]
os.makedirs(dst, exist_ok=True)


def rd(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


gs = rd(os.path.join(O, "island_summary_per_genome.tsv"))
meta = pd.read_csv(os.path.join(src, "nanopore_metadata_cds.txt"), sep="\t", dtype=str, keep_default_na=False)
meta.columns = [c.strip() for c in meta.columns]
size = dict(zip(meta["accession"].str.strip(), meta["genome_size"].str.strip()))
n = pd.to_numeric(gs["n_islands"], errors="coerce").fillna(0).astype(int)
gs["status"] = ["ok" if (s == "completed" and k > 0) else "no_islands" for s, k in zip(gs["status"], n)]
gs["n_islands"] = n.astype(str)
gs["genome_length_bp"] = [g if g else size.get(a, "") for a, g in zip(gs["accession"], gs["genome_length_bp"])]
gs.to_csv(os.path.join(dst, "genome_table.tsv"), sep="\t", index=False)
print("genome table:", len(gs), "genomes;", gs["status"].value_counts().to_dict())
