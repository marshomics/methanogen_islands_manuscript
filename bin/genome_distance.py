#!/usr/bin/env python3
"""
genome_distance.py
=================

Whole-genome Mash distances between the input assemblies, used to (a) control for
relatedness in the biogeography analysis (partial Mantel in compare_groups.py) and
(b) draw a distance dendrogram with island-family presence/absence painted beside it.

IMPORTANT (defensibility): this is a Mash *whole-genome distance* dendrogram (UPGMA),
NOT a core-gene maximum-likelihood phylogeny. It is appropriate for capturing
population structure and as the "relatedness" covariate in distance-decay tests, and
for visual context. For a publication phylogeny, build a core-genome tree
(e.g. Panaroo + IQ-TREE) per species and supply it separately.

Outputs:
  genome_distances.tsv   square matrix (accession x accession) of Mash distances
  genome_dendrogram.{png,svg}   UPGMA dendrogram + island-family presence/absence
                                heatmap (only if --family-matrix and --metadata given)

Needs mash on PATH (conda: `mash`). If absent, exits 0 without a matrix so the
pipeline continues (partial Mantel is then simply skipped). `--dist-in FILE` reads a
precomputed `mash dist` table instead (also used for testing).

Usage:
  python3 genome_distance.py --input-dir genomes/ --outdir results/ \
      [--family-matrix results/families/family_presence_absence.tsv] \
      [--metadata metadata.tsv] [--threads 8]
"""

import argparse
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np


def acc_of(path):
    b = os.path.basename(path)
    m = re.search(r"GC[AF]_\d+\.\d+", b)
    if m:
        return m.group(0)
    for ext in (".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta"):
        if b.endswith(ext):
            return b[: -len(ext)]
    return b


def find_genomes(input_dir, pattern):
    if pattern:
        return sorted(glob.glob(os.path.join(input_dir, pattern)))
    out = []
    for ext in ("*.fna", "*.fa", "*.fasta", "*.fna.gz", "*.fa.gz", "*.fasta.gz"):
        out += glob.glob(os.path.join(input_dir, ext))
    return sorted(out)


def run_mash(files, outdir, threads, mash="mash"):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as lf:
        lf.write("\n".join(files) + "\n")
        listfile = lf.name
    sketch = os.path.join(outdir, "_mash_sketch")
    dist = os.path.join(outdir, "_mash_dist.tsv")
    try:
        subprocess.run([mash, "sketch", "-p", str(threads), "-s", "10000", "-o", sketch, "-l", listfile],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, check=True)
        with open(dist, "w") as out:
            subprocess.run([mash, "dist", "-p", str(threads), sketch + ".msh", sketch + ".msh"],
                           stdout=out, stderr=subprocess.PIPE, text=True, check=True)
    finally:
        os.remove(listfile)
    return dist


def parse_mash_dist(path):
    """mash dist columns: ref, query, distance, p, shared. Returns {(a,b): dist} by accession."""
    d = {}
    accs = set()
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            a, b = acc_of(f[0]), acc_of(f[1])
            try:
                dist = float(f[2])
            except ValueError:
                continue
            d[(a, b)] = dist
            accs.add(a); accs.add(b)
    return d, sorted(accs)


def build_matrix(pairs, accs):
    n = len(accs)
    idx = {a: i for i, a in enumerate(accs)}
    M = np.zeros((n, n))
    for (a, b), v in pairs.items():
        if a in idx and b in idx:
            M[idx[a], idx[b]] = v
    M = (M + M.T) / 2.0           # symmetrize
    np.fill_diagonal(M, 0.0)
    return M


def write_matrix(path, accs, M):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([""] + accs)
        for i, a in enumerate(accs):
            w.writerow([a] + [("%.6f" % M[i, j]) for j in range(len(accs))])


def paint_dendrogram(accs, M, family_matrix, metadata, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from scipy.cluster.hierarchy import linkage, dendrogram
        from scipy.spatial.distance import squareform
        import pandas as pd
    except Exception as ex:
        sys.stderr.write("  dendrogram skipped (need scipy+matplotlib+pandas): %s\n" % ex)
        return
    matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42,
                                "font.family": "sans-serif",
                                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
    fam = pd.read_csv(family_matrix, sep="\t")
    fam_cols = [c for c in fam.columns if c != "family_id"]
    # keep only families shared by >=2 genomes (informative) and accs in both
    shared = fam[fam[fam_cols].astype(float).sum(axis=1) >= 2]
    common = [a for a in accs if a in fam_cols]
    if len(common) < 3 or shared.empty:
        sys.stderr.write("  dendrogram skipped (need >=3 genomes and >=1 shared family)\n")
        return
    ci = [accs.index(a) for a in common]
    sub = M[np.ix_(ci, ci)]
    Z = linkage(squareform(sub, checks=False), method="average")  # UPGMA
    meta = pd.read_csv(metadata, sep="\t", dtype=str)
    acc_col = "accession" if "accession" in meta.columns else meta.columns[0]
    sp = dict(zip(meta[acc_col], meta.get("species", pd.Series(["?"] * len(meta)))))
    loc = dict(zip(meta[acc_col], meta.get("location", pd.Series(["?"] * len(meta)))))

    fig = plt.figure(figsize=(min(16, 4 + 0.25 * len(common)), 6))
    ax_d = fig.add_axes([0.05, 0.55, 0.9, 0.4])
    dn = dendrogram(Z, labels=common, ax=ax_d, color_threshold=0)
    ax_d.set_xticks([]); ax_d.set_title("Mash whole-genome distance (UPGMA) + island-family presence/absence")
    order = dn["ivl"]
    mat = shared.set_index("family_id")[order].astype(float).values
    ax_h = fig.add_axes([0.05, 0.18, 0.9, 0.34])
    ax_h.imshow(mat, aspect="auto", cmap="Greys", interpolation="nearest")
    ax_h.set_yticks([]); ax_h.set_ylabel("island families")
    ax_h.set_xticks(range(len(order)))
    ax_h.set_xticklabels(["%s | %s | %s" % (a, sp.get(a, "?"), loc.get(a, "?")) for a in order],
                         rotation=90, fontsize=6)
    fig.savefig(os.path.join(outdir, "genome_dendrogram.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "genome_dendrogram.svg"), bbox_inches="tight")
    plt.close(fig)
    sys.stderr.write("  wrote genome_dendrogram.{png,svg}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input-dir", default="")
    ap.add_argument("--pattern", default="")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--out-name", default="genome_distances.tsv")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--mash", default="mash")
    ap.add_argument("--dist-in", default="", help="precomputed `mash dist` table (skip running mash)")
    ap.add_argument("--family-matrix", default="", help="family_presence_absence.tsv (for the painted dendrogram)")
    ap.add_argument("--metadata", default="", help="sample metadata (accession,species,location)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    out_matrix = os.path.join(args.outdir, args.out_name)

    if args.dist_in:
        dist_table = args.dist_in
    else:
        if shutil.which(args.mash) is None:
            sys.stderr.write("NOTE: mash not found on PATH — genome distances skipped (partial Mantel will be omitted).\n")
            return
        files = find_genomes(args.input_dir, args.pattern)
        if len(files) < 3:
            sys.stderr.write("NOTE: <3 genomes found; genome distances skipped.\n")
            return
        try:
            dist_table = run_mash(files, args.outdir, args.threads, args.mash)
        except (subprocess.CalledProcessError, FileNotFoundError) as ex:
            sys.stderr.write("NOTE: mash failed (%s); genome distances skipped.\n" % ex)
            return

    pairs, accs = parse_mash_dist(dist_table)
    if len(accs) < 3:
        sys.stderr.write("NOTE: <3 genomes in distance table; skipped.\n")
        return
    M = build_matrix(pairs, accs)
    write_matrix(out_matrix, accs, M)
    sys.stderr.write("wrote %s (%d genomes)\n" % (out_matrix, len(accs)))

    if args.family_matrix and args.metadata and os.path.isfile(args.family_matrix) and os.path.isfile(args.metadata):
        paint_dendrogram(accs, M, args.family_matrix, args.metadata, args.outdir)


if __name__ == "__main__":
    main()
