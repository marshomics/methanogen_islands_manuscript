"""Seeded synthetic presence/absence data for the db-RDA reference test (tests/stats/test_island_rda.py, CS-20).

40 genomes, 30 families; species and location confounded and unbalanced like the methanogen design
(intestini mostly from one site); weak species and location effects so that conditional p-values fall between
0.001 and 0.2 and can discriminate permutation schemes. Run from the repository root:
    python tests/stats/r/make_rda_fixture.py && Rscript tests/stats/r/make_rda_reference.R
"""
import numpy as np
import pandas as pd

SEED, SP_EFF, LOC_EFF = 7, 0.30, 0.22
rng = np.random.default_rng(SEED)
n, nf = 40, 30
species = np.array(["smithii"] * 26 + ["intestini"] * 14)
loc = np.array(["gabon"] * 8 + ["germany"] * 8 + ["vietnam"] * 10 + ["gabon"] * 11 + ["germany"] * 2 + ["vietnam"] * 1)
base = rng.uniform(0.08, 0.35, nf)
sp_eff = np.where(np.arange(nf) < 6, SP_EFF, 0.0)
loc_eff = {"gabon": np.where((np.arange(nf) >= 6) & (np.arange(nf) < 10), LOC_EFF, 0.0),
           "germany": np.zeros(nf), "vietnam": np.zeros(nf)}
P = np.zeros((n, nf), int)
for i in range(n):
    p = base + (sp_eff if species[i] == "intestini" else 0) + loc_eff[loc[i]]
    P[i] = rng.random(nf) < np.clip(p, 0, 1)
    if P[i].sum() == 0:
        P[i, rng.integers(nf)] = 1
ids = ["g%03d" % i for i in range(n)]
pd.DataFrame(P, index=pd.Index(ids, name="genome"), columns=["f%02d" % k for k in range(nf)]).to_csv(
    "tests/stats/fixtures/rda_presence.tsv", sep="\t")
pd.DataFrame({"genome": ids, "species": species, "location": loc}).to_csv(
    "tests/stats/fixtures/rda_design.tsv", sep="\t", index=False)
