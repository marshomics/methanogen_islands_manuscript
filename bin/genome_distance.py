#!/usr/bin/env python3
"""
genome_distance.py
==================

Whole-genome Mash distances between the input assemblies, used to (a) control for relatedness (partial Mantel
in compare_groups.py, island vs genome distance) and (b) draw a distance dendrogram with island-family
presence/absence painted beside it.

This is a Mash whole-genome distance dendrogram (UPGMA), not a core-gene maximum-likelihood phylogeny. It
captures population structure and serves as the relatedness covariate; for a publication phylogeny build a
core-genome tree (e.g. Panaroo + IQ-TREE) and pass it to island_phylo.py.

Matrix (CS-30): the matrix starts as NaN, never 0. A pair reported in both directions takes the mean (Mash is
symmetric; a disagreement above --max-asymmetry is an error), a pair reported in one direction takes that value,
and any pair without a value stops the run with the missing pairs listed, so a missing comparison can never
become a distance of 0 (identical genomes) or be halved by symmetrisation.

Genome ids follow contract section 2.3 (mi_common.io.norm_acc: file name minus .gz and .fna/.fa/.fasta/.fas),
the same ids the island tables use; two files with the same id are an error.

Outputs (--outdir):
  genome_distances.tsv          square matrix (first column 'accession'), written atomically
  genome_dendrogram.{png,svg}   UPGMA dendrogram + presence/absence of families in >= 2 genomes (with
                                --family-matrix and --metadata)

Exit codes: 0 ok; 1 mash missing or failing, or missing pairs; 3 fewer than 3 genomes.
`--dist-in FILE` reads a precomputed `mash dist` table instead of running mash (also used for testing).

Usage:
  python3 genome_distance.py --input-dir genomes/ --outdir results/ \\
      [--family-matrix results/families/family_presence_absence.tsv] [--metadata metadata.tsv] [--threads 8]
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import status as mstatus  # noqa: E402

EXTS = (".fna", ".fa", ".fasta", ".fas")


def find_genomes(input_dir, pattern):
    if pattern:
        files = sorted(glob.glob(os.path.join(input_dir, pattern)))
    else:
        files = sorted(p for p in glob.glob(os.path.join(input_dir, "*")) if os.path.isfile(p) and (
            p.lower().endswith(EXTS) or p.lower().endswith(tuple(e + ".gz" for e in EXTS))))
    seen = {}
    for f in files:
        g = mio.norm_acc(f)
        if g in seen:
            raise ValueError(f"two genome files give the id {g!r}: {seen[g]} and {f}")
        seen[g] = f
    return files


def run_mash(files, outdir, threads, mash="mash"):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as lf:
        lf.write("\n".join(files) + "\n")
        listfile = lf.name
    sketch = os.path.join(outdir, "_mash_sketch")
    dist = os.path.join(outdir, "_mash_dist.tsv")
    try:
        p = subprocess.run([mash, "sketch", "-p", str(threads), "-s", "10000", "-o", sketch, "-l", listfile],
                           stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"mash sketch exited {p.returncode}: {p.stderr.strip()[-1000:]}")
        with open(dist + ".tmp", "w") as out:
            p = subprocess.run([mash, "dist", "-p", str(threads), sketch + ".msh", sketch + ".msh"],
                               stdout=out, stderr=subprocess.PIPE, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"mash dist exited {p.returncode}: {p.stderr.strip()[-1000:]}")
        os.replace(dist + ".tmp", dist)
    finally:
        os.remove(listfile)
    return dist


def parse_mash_dist(path):
    """mash dist columns: reference, query, distance, p-value, shared-hashes -> {(a, b): [values]}, sorted ids."""
    d = {}
    accs = set()
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            f = line.rstrip("\r\n").split("\t")
            if not line.strip():
                continue
            if len(f) < 3:
                raise ValueError(f"{path}:{ln}: not a mash dist line")
            a, b = mio.norm_acc(f[0]), mio.norm_acc(f[1])
            v = float(f[2])
            if not np.isfinite(v) or v < 0:
                raise ValueError(f"{path}:{ln}: invalid distance {f[2]!r}")
            d.setdefault((a, b), []).append(v)
            accs.add(a); accs.add(b)
    return d, sorted(accs)


def build_matrix(pairs, accs, max_asym=1e-6):
    """NaN-initialised symmetric matrix; one-directional pairs keep their value; missing pairs are an error."""
    n = len(accs)
    idx = {a: i for i, a in enumerate(accs)}
    M = np.full((n, n), np.nan)
    for (a, b), vals in pairs.items():
        if a == b:
            continue
        v = float(np.mean(vals))
        i, j = idx[a], idx[b]
        prev = M[j, i]
        if np.isfinite(prev) and abs(prev - v) > max_asym:
            raise ValueError(f"mash distance {a}-{b} differs between directions: {v} vs {prev}")
        M[i, j] = v
    for i in range(n):
        for j in range(i + 1, n):
            x, y = M[i, j], M[j, i]
            v = np.nanmean([x, y]) if (np.isfinite(x) or np.isfinite(y)) else np.nan
            M[i, j] = M[j, i] = v
    np.fill_diagonal(M, 0.0)
    miss = [(accs[i], accs[j]) for i in range(n) for j in range(i + 1, n) if not np.isfinite(M[i, j])]
    if miss:
        raise ValueError(f"{len(miss)} genome pair(s) have no Mash distance, e.g. {miss[:5]}; a missing pair is "
                         "never treated as distance 0")
    return M


def write_matrix(path, accs, M):
    df = pd.DataFrame(M, index=pd.Index(accs, name="accession"), columns=accs)
    mio.write_tsv_atomic(df.reset_index(), path, float_format="%.6f")


def paint_dendrogram(accs, M, family_matrix, metadata, outdir, allow_missing=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import linkage, dendrogram
    from scipy.spatial.distance import squareform
    import cluster_islands as ci
    matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42, "font.family": "sans-serif",
                                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
    P = ci.read_family_matrix(family_matrix)
    shared = P.loc[:, P.sum(axis=0) >= 2]
    meta, _rep = mio.load_metadata(metadata, universe=accs, allow_missing=allow_missing,
                                   report_path=os.path.join(outdir, "genome_distance_metadata_join_report.tsv"))
    md = meta.set_index("accession")
    if len(accs) < 3 or shared.shape[1] == 0:
        print("NOTE: dendrogram skipped (need >= 3 genomes and >= 1 family in >= 2 genomes)", file=sys.stderr)
        return
    Z = linkage(squareform(M, checks=False), method="average")
    fig = plt.figure(figsize=(min(16, 4 + 0.25 * len(accs)), 6))
    ax_d = fig.add_axes([0.05, 0.55, 0.9, 0.4])
    dn = dendrogram(Z, labels=accs, ax=ax_d, color_threshold=0)
    ax_d.set_xticks([])
    ax_d.set_title("Mash whole-genome distance (UPGMA; not a phylogeny) + island families in >= 2 genomes")
    order = dn["ivl"]
    mat = shared.reindex(index=order, fill_value=0).values.T.astype(float)
    ax_h = fig.add_axes([0.05, 0.18, 0.9, 0.34])
    ax_h.imshow(mat, aspect="auto", cmap="Greys", interpolation="nearest")
    ax_h.set_yticks([]); ax_h.set_ylabel("island families")
    ax_h.set_xticks(range(len(order)))
    lab = [" | ".join([a] + [str(md.loc[a, c]) if a in md.index else "?" for c in ("species", "location")
                             if c in md.columns]) for a in order]
    ax_h.set_xticklabels(lab, rotation=90, fontsize=6)
    fig.savefig(os.path.join(outdir, "genome_dendrogram.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "genome_dendrogram.svg"), bbox_inches="tight")
    plt.close(fig)
    print("  wrote genome_dendrogram.{png,svg}", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input-dir", default="")
    ap.add_argument("--pattern", default="")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--out-name", default="genome_distances.tsv")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--mash", default="mash")
    ap.add_argument("--dist-in", default="", help="precomputed `mash dist` table (skip running mash)")
    ap.add_argument("--max-asymmetry", type=float, default=1e-6)
    ap.add_argument("--family-matrix", default="", help="family_presence_absence.tsv (for the painted dendrogram)")
    ap.add_argument("--metadata", default="", help="sample metadata (accession, species, location)")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    out_matrix = os.path.join(args.outdir, args.out_name)
    for f in (out_matrix, os.path.join(args.outdir, "genome_dendrogram.png"),
              os.path.join(args.outdir, "genome_dendrogram.svg")):
        if os.path.exists(f):
            os.remove(f)
    if args.dist_in:
        dist_table = args.dist_in
    else:
        if shutil.which(args.mash) is None:
            raise RuntimeError(f"mash not found ({args.mash!r}); install it (environment.yml) or pass --mash")
        files = find_genomes(args.input_dir, args.pattern)
        if len(files) < 3:
            raise mstatus.NotApplicable(f"{len(files)} genome file(s) in {args.input_dir!r}; need >= 3")
        dist_table = run_mash(files, args.outdir, args.threads, args.mash)
    pairs, accs = parse_mash_dist(dist_table)
    if len(accs) < 3:
        raise mstatus.NotApplicable(f"{len(accs)} genome(s) in the distance table; need >= 3")
    M = build_matrix(pairs, accs, args.max_asymmetry)
    write_matrix(out_matrix, accs, M)
    print("wrote %s (%d genomes)" % (out_matrix, len(accs)), file=sys.stderr)
    if args.family_matrix and args.metadata:
        paint_dendrogram(accs, M, args.family_matrix, args.metadata, args.outdir, args.allow_missing_metadata)
    return 0


def _run():
    try:
        mstatus.run_main(main)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
