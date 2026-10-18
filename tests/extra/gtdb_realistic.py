#!/usr/bin/env python3
"""Realistic run of the four extra analyses on GTDB ar53 metadata and the GTDB ar53 tree (EA-02, EA-03, EA-04,
EA-06, EA-18, EA-21).

    python tests/extra/gtdb_realistic.py --meta ar53_metadata.tsv --tree ar53.tree --workdir DIR --out EVIDENCE.txt

300 GTDB species representatives are sampled from the tree (60 c__Halobacteria, 30 o__Sulfolobales, 210 from the
other classes, stratified by phylum). Two thirds get pipeline genome ids equal to the GTDB accession without its
'RS_'/'GB_' prefix, one third an assembly-file id with the GenBank/RefSeq twin accession ('GCF_..._genomic' for a
'GB_GCA_...' tip), so both fallback matching levels are exercised against the real metadata (CRLF) and tree (quoted
internal labels). Islands are simulated on top: detection of a Rep/Par gene on plasmid-like islands declines with the
host's real patristic distance to the nearest source-clade tip, island counts follow genome size, and per-class
carriage is clade-structured. The tables are in the post-merge formats: the fixed MGE classifier's classes ('plasmid'
only with a marker, score-only calls 'plasmid_score_only'), island_uid keys, and per-genome class counts for every
analysed genome with status and n_islands. The four scripts run as subprocesses; the summary (exit codes, match
methods, tree sizes, estimates, run times) is written to --out together with the pipeline commit and the input
checksums.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin")
sys.path.insert(0, BIN)

from mi_common import io as mio  # noqa: E402

import island_marker_sensitivity as ms  # noqa: E402


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(script, args):
    t = time.time()
    p = subprocess.run([sys.executable, os.path.join(BIN, script)] + [str(a) for a in args], capture_output=True,
                       text=True, env=dict(os.environ, MPLBACKEND="Agg"))
    return p, round(time.time() - t, 1)


def _num(v):
    """JSON-friendly scalar: numbers as int/float, everything else as str."""
    x = pd.to_numeric(pd.Series([v]), errors="coerce").iloc[0]
    if pd.isna(x):
        return None if pd.isna(v) else str(v)
    return int(x) if float(x).is_integer() and abs(x) < 1e15 and not isinstance(v, float) else float(x)


def pipeline_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "unknown"


MGE_CLASSES = ["virus", "phage_plasmid", "ICE", "IME", "plasmid", "plasmid_score_only", "other", "unclassified"]
RULES = {"plasmid": "R3 plasmid_replication_module", "plasmid_score_only": "R6 genomad_plasmid_score_only",
         "virus": "R4 viral_signal_no_module", "other": "R7 no_mge_module"}


def build_inputs(meta_path, tree_path, wd, seed=7, n_halo=60, n_sulfo=30, n_other=210):
    rng = np.random.default_rng(seed)
    md = mio.read_tsv(meta_path)
    tree = ms.read_tree(tree_path)
    A = ms.tree_arrays(tree)
    tips = A["labels"]
    tax = md.set_index("accession")["gtdb_taxonomy"].reindex(tips)
    cls = tax.str.extract(r"c__([^;]*)")[0]
    order = tax.str.extract(r"o__([^;]*)")[0]
    phylum = tax.str.extract(r"p__([^;]*)")[0]
    halo = list(cls[cls == "Halobacteria"].index)
    sulfo = list(order[order == "Sulfolobales"].index)
    other = phylum[(cls != "Halobacteria") & (order != "Sulfolobales")]
    pick = list(rng.choice(halo, n_halo, replace=False)) + list(rng.choice(sulfo, n_sulfo, replace=False))
    per_ph = other.groupby(other).groups
    weights = pd.Series({k: len(v) for k, v in per_ph.items()})
    alloc = np.maximum(1, np.floor(weights / weights.sum() * n_other)).astype(int)
    while alloc.sum() > n_other:
        alloc[alloc.idxmax()] -= 1
    for ph, n in alloc.items():
        pick += list(rng.choice(list(per_ph[ph]), min(n, len(per_ph[ph])), replace=False))
    # pipeline genome ids: GTDB accession without prefix (2/3) or the twin assembly accession as a file name (1/3)
    gid = {}
    for k, t in enumerate(pick):
        acc = t[3:]
        if k % 3 == 2:
            twin = acc.replace("GCA_", "GCF_") if acc.startswith("GCA_") else acc.replace("GCF_", "GCA_")
            gid[t] = twin + "_ASM1v1_genomic"
        else:
            gid[t] = acc
    src = np.array([(c == "Halobacteria") or (o == "Sulfolobales") for c, o in zip(cls, order)])
    dist = dict(zip(tips, ms.nearest_marked_distance(A, src)))
    d = np.array([dist[t] for t in pick])
    dz = (d - d.mean()) / d.std()
    size = pd.to_numeric(md.set_index("accession")["genome_size"]).reindex(pick).to_numpy(float)
    rows, gt, counts = [], [], []
    for k, t in enumerate(pick):
        n_isl = int(rng.poisson(0.6 * size[k] / 2e6))
        labels = []
        for j in range(n_isl):
            plasmid_like = rng.random() < 0.6
            score = float(rng.uniform(0.72, 0.99)) if plasmid_like else float(rng.uniform(0.0, 0.5))
            det = plasmid_like and rng.random() < 1 / (1 + np.exp(-(0.3 - 1.2 * dz[k])))
            # classes and rules of the fixed MGE classifier: 'plasmid' needs a marker, score-only calls are
            # plasmid_score_only (same random draws as before: the label adds none)
            lab = (("plasmid" if det else "plasmid_score_only") if plasmid_like
                   else ("virus" if rng.random() < 0.5 else "other"))
            labels.append(lab)
            iid = f"{gid[t].split('.')[0]}_i{j}.X"
            rows.append({"island_uid": f"{gid[t]}__{iid}", "accession": gid[t], "island_id": iid, "mge_class": lab,
                         "decision_rule": RULES[lab],
                         "rep_gene": int(det), "par_gene": 0, "relaxase": 0, "plasmid_hallmark": 0,
                         "genomad_plasmid_score": round(score, 3), "length_bp": int(rng.uniform(6e3, 8e4))})
        gt.append({"genome": gid[t], "accession": gid[t], "status": "ok" if n_isl else "no_islands",
                   "n_islands": n_isl, "genome_length_bp": int(size[k]), "n_contigs": 1 + int(rng.integers(0, 40))})
        counts.append({"accession": gid[t], "status": "ok" if n_isl else "no_islands",
                       **{c: labels.count(c) for c in MGE_CLASSES}, "n_islands": n_isl})
    paths = {
        "cls": os.path.join(wd, "island_mge_classification.tsv"),
        "gt": os.path.join(wd, "island_summary_per_genome.tsv"),
        "counts": os.path.join(wd, "per_genome_class_counts.tsv"),
        "design": os.path.join(wd, "design.tsv"),
    }
    pd.DataFrame(rows).to_csv(paths["cls"], sep="\t", index=False)
    pd.DataFrame(gt).to_csv(paths["gt"], sep="\t", index=False)
    # per_genome_class_counts.tsv as the fixed MGE classifier writes it: every analysed genome (zeros included),
    # status, the eight classes and n_islands
    pd.DataFrame(counts).to_csv(paths["counts"], sep="\t", index=False)
    pd.DataFrame({"accession": [gid[t] for t in pick], "species": [phylum[t] for t in pick],
                  "location": rng.choice(["site1", "site2", "site3"], len(pick))}).to_csv(paths["design"], sep="\t",
                                                                                        index=False)
    info = {"tree_tips": len(tips), "metadata_rows": len(md), "hosts": len(pick), "hosts_source_clade": int(sum(
        src[tips.index(t)] for t in pick)), "islands": len(rows)}
    return paths, info


def realistic(meta_path, tree_path, wd):
    os.makedirs(wd, exist_ok=True)
    paths, info = build_inputs(meta_path, tree_path, wd)
    res = {"inputs": info}
    p, s = run("island_marker_sensitivity.py", ["--class-tsv", paths["cls"], "--genome-table", paths["gt"], "--meta",
                                                meta_path, "--tree", tree_path, "--domain", "A", "--outdir",
                                                os.path.join(wd, "ms"), "--nperm", 999, "--nboot", 300])
    r = {"exit": p.returncode, "seconds": s, "stderr_tail": p.stderr.strip().splitlines()[-3:]}
    if p.returncode == 0:
        m = pd.read_csv(os.path.join(wd, "ms", "meta_id_matches.tsv"), sep="\t")
        r["meta_match_methods"] = m["match_method"].value_counts().to_dict()
        sv = pd.read_csv(os.path.join(wd, "ms", "detection_source_vs_divergent.tsv"), sep="\t").set_index("outcome")
        r["source_vs_other_reppar"] = {k: (float(sv.loc["reppar", k]) if pd.notna(sv.loc["reppar", k]) else None)
                                       for k in ("source_rate", "other_rate", "difference_source_minus_other",
                                                 "diff_ci_low", "diff_ci_high", "p_perm_genomes")}
        r["source_genomes"] = int(sv.loc["reppar", "source_n_genomes"])
        lf = pd.read_csv(os.path.join(wd, "ms", "logistic_fit.tsv"), sep="\t").set_index("outcome")
        row = lf.loc["reppar"]
        r["divergence_reppar"] = {k: _num(row[k]) for k in ("OR_per_SD_divergence", "OR_ci_low", "OR_ci_high",
                                                            "p_cluster_robust", "n_islands", "n_genomes", "n_clusters",
                                                            "cluster_level", "excluded_unmapped_host")}
    res["island_marker_sensitivity"] = r
    p, s = run("island_phylo_signal.py", ["--tree", tree_path, "--genome-table", paths["gt"], "--counts",
                                          paths["counts"], "--domain", "A", "--outdir", os.path.join(wd, "ps"),
                                          "--nperm", 499, "--nsim", 499])
    r = {"exit": p.returncode, "seconds": s, "stderr_tail": p.stderr.strip().splitlines()[-3:]}
    if p.returncode == 0:
        tm = pd.read_csv(os.path.join(wd, "ps", "tip_match_report.tsv"), sep="\t")
        r["tip_match_methods"] = tm["match_method"].value_counts().to_dict()
        st = pd.read_csv(os.path.join(wd, "ps", "phylo_signal_stats.tsv"), sep="\t")
        r["stats"] = [{k: (None if pd.isna(v) else (float(v) if isinstance(v, (np.floating, float)) else v))
                       for k, v in row.items() if k in ("trait", "statistic", "estimate", "p", "q_BH", "n_tips",
                                                        "condition_number")} for row in st.to_dict("records")]
    res["island_phylo_signal"] = r
    p, s = run("island_genome_ecology.py", ["--genome-table", paths["gt"], "--counts", paths["counts"], "--meta",
                                            meta_path, "--design", paths["design"], "--domain", "A", "--outdir",
                                            os.path.join(wd, "ge")])
    r = {"exit": p.returncode, "seconds": s, "stderr_tail": p.stderr.strip().splitlines()[-3:]}
    if p.returncode == 0:
        src_t = pd.read_csv(os.path.join(wd, "ge", "trait_sources.tsv"), sep="\t")
        r["trait_sources"] = {a: f"{b}:{c}" for a, b, c in src_t[["trait", "source", "column"]].fillna("").values}
        scr = pd.read_csv(os.path.join(wd, "ge", "trait_screen.tsv"), sep="\t")
        r["trait_decisions"] = dict(zip(scr["trait"], scr["decision"]))
        cf = pd.read_csv(os.path.join(wd, "ge", "count_glm_coefficients.tsv"), sep="\t")
        g = cf[(cf["response"] == "n_islands") & (cf["variable"] == "genome_size_z")]
        if len(g):
            r["genome_size_rate_ratio_per_SD"] = [float(g["rate_ratio"].iloc[0]), float(g["rr_ci_low"].iloc[0]),
                                                  float(g["rr_ci_high"].iloc[0])]
        fit = pd.read_csv(os.path.join(wd, "ge", "count_glm_fits.tsv"), sep="\t").set_index("response")
        r["n_islands_model"] = {"family": fit.loc["n_islands", "family"], "n": int(fit.loc["n_islands", "n"])}
    res["island_genome_ecology"] = r
    p, s = run("island_mge_cooccurrence.py", ["--counts", paths["counts"], "--genome-table", paths["gt"], "--design",
                                              paths["design"], "--domain", "A", "--outdir", os.path.join(wd, "co"),
                                              "--nperm", 1999])
    r = {"exit": p.returncode, "seconds": s, "stderr_tail": p.stderr.strip().splitlines()[-3:]}
    if p.returncode == 0:
        oe = pd.read_csv(os.path.join(wd, "co", "cooccurrence_observed_expected.tsv"), sep="\t")
        r["pairs"] = oe[["class_a", "class_b", "observed", "expected", "q_BH", "direction"]].to_dict("records")
    res["island_mge_cooccurrence"] = r
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    res = realistic(a.meta, a.tree, a.workdir)
    head = {"pipeline_commit": pipeline_commit(), "meta_sha256": sha256(a.meta), "tree_sha256": sha256(a.tree),
            "meta_source": "/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/ar53_metadata.tsv (copy)",
            "tree_source": "/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/ar53.tree (copy)",
            "python": sys.version.split()[0]}
    lines = [f"pipeline_commit: {head['pipeline_commit']}"] + [f"{k}: {v}" for k, v in head.items()
                                                               if k != "pipeline_commit"]
    lines.append(json.dumps(res, indent=1, default=str))
    with open(a.out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]))
    bad = [k for k, v in res.items() if isinstance(v, dict) and "exit" in v and v["exit"] != 0]
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
