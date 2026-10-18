"""Write deterministic synthetic inputs for the R cross-validation of bin/mi_common/stats.py.

Design mimics the methanogen data: two unbalanced species, three locations, species and location confounded
(one species mostly at one site), genome sizes ~1.6-2.6 Mb. Run from the repository root:
    python tests/common/r/make_fixtures.py
then
    Rscript tests/common/r/make_reference.R
"""
import os

import numpy as np

OUT = os.path.join("tests", "fixtures", "r_reference")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261018)


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


# --- counts: 60 genomes
n = 60
species = np.array(["smithii"] * 40 + ["intestini"] * 20)
loc = np.empty(n, dtype=object)
loc[:40] = rng.choice(["gabon", "vietnam", "germany"], 40, p=[0.45, 0.35, 0.20])
loc[40:] = rng.choice(["gabon", "vietnam", "germany"], 20, p=[0.80, 0.10, 0.10])
mb = np.round(rng.uniform(1.6, 2.6, n), 4)
eta = np.log(mb) + 0.3 + np.where(species == "intestini", 0.4, 0.0) + np.select(
    [loc == "vietnam", loc == "germany"], [-0.3, 0.2], 0.0)
mu = np.exp(eta)
y_pois = rng.poisson(mu)
theta = 2.0
y_nb = rng.poisson(rng.gamma(theta, mu / theta))
write("counts.tsv", ["genome", "species", "location", "genome_mb", "y_pois", "y_nb"],
      [(f"g{i:03d}", species[i], loc[i], mb[i], y_pois[i], y_nb[i]) for i in range(n)])

# --- presence matrix: 45 genomes x 25 families with group-dependent prevalence
m, F = 45, 25
sp2 = np.array(["smithii"] * 30 + ["intestini"] * 15)
lc2 = np.empty(m, dtype=object)
lc2[:30] = rng.choice(["gabon", "vietnam", "germany"], 30, p=[0.4, 0.4, 0.2])
lc2[30:] = rng.choice(["gabon", "vietnam"], 15, p=[0.85, 0.15])
base = rng.uniform(0.05, 0.5, F)
shift_sp = rng.normal(0, 1.0, F)
shift_lc = {"gabon": rng.normal(0, 0.6, F), "vietnam": rng.normal(0, 0.6, F), "germany": rng.normal(0, 0.6, F)}
P = np.zeros((m, F), dtype=int)
for i in range(m):
    lo = np.log(base / (1 - base)) + (shift_sp if sp2[i] == "intestini" else 0) + shift_lc[lc2[i]]
    P[i] = rng.random(F) < 1 / (1 + np.exp(-lo))
    if P[i].sum() == 0:
        P[i, rng.integers(F)] = 1
write("presence.tsv", ["genome"] + [f"fam{j:02d}" for j in range(F)],
      [[f"h{i:03d}"] + list(P[i]) for i in range(m)])
write("design.tsv", ["genome", "species", "location"], [(f"h{i:03d}", sp2[i], lc2[i]) for i in range(m)])
# second and third matrices for Mantel / partial Mantel (coordinates correlated with species/location)
xy = rng.normal(0, 1, (m, 2)) + np.column_stack([(sp2 == "intestini") * 1.5, (lc2 == "germany") * 1.0])
D2 = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
zz = rng.normal(0, 1, (m, 1)) + (lc2 == "gabon")[:, None] * 1.0
D3 = np.abs(zz - zz.T)
write("dist2.tsv", ["genome"] + [f"h{i:03d}" for i in range(m)], [[f"h{i:03d}"] + [f"{v:.10f}" for v in D2[i]] for i in range(m)])
write("dist3.tsv", ["genome"] + [f"h{i:03d}" for i in range(m)], [[f"h{i:03d}"] + [f"{v:.10f}" for v in D3[i]] for i in range(m)])

# --- p-values with ties and NaN
pv = [0.001, 0.01, 0.01, 0.03, 0.04, 0.04, 0.2, 0.5, 0.5, 0.9, 1.0, "NA", 0.0004, 0.049]
write("pvalues.tsv", ["p"], [(x,) for x in pv])

# --- 2x2 tables, including zeros
tabs = [(3, 1, 1, 3), (10, 2, 3, 15), (0, 5, 6, 4), (12, 0, 4, 9), (1, 9, 11, 2), (7, 7, 7, 7), (16, 8, 32, 120)]
write("tables2x2.tsv", ["a", "b", "c", "d"], tabs)

# --- 2x2x3 stratified table
strata = [(5, 7, 3, 12), (8, 4, 6, 9), (2, 6, 1, 10)]
write("cmh.tsv", ["stratum", "a", "b", "c", "d"], [(k,) + t for k, t in enumerate(strata)])

# --- Wilson cases
write("wilson.tsv", ["k", "n"], [(0, 10), (3, 10), (10, 10), (1, 2), (47, 76), (5, 46)])
print("fixtures written to", OUT)
