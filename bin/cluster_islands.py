#!/usr/bin/env python3
"""
cluster_islands.py
==================

Group island sequences into "island families" by all-vs-all ANI (skani), so that
homologous islands shared within / between genomes can be compared. This is the
basis for the pan-island, presence/absence, ordination and HGT analyses
(downstream in compare_groups.py).

Method: each island sequence (from collect_islands.py's island_sequences.fna) is
written to its own file; skani computes sparse all-vs-all ANI + aligned fraction;
an edge is kept when ANI >= --min-ani and the aligned fraction (of the shorter
sequence) >= --min-af; connected components of that graph = island families
(single, unconnected islands form singleton families). This mirrors the standard
ANI-network / PTU approach and is robust to divergent members.

Outputs:
  island_families.tsv         island_id, accession, family_id, family_size
  family_presence_absence.tsv family_id  + one 0/1 column per accession
  family_summary.tsv          family_id, n_islands, n_genomes, mean_len_bp, example
  within_family_ani.tsv       island_a, island_b, accession_a, accession_b, ANI, align_frac
                              (edges; for the island-ANI-vs-genome-distance HGT plot)

Needs skani on PATH (conda: `skani`). If absent, writes empty outputs and exits 0
so the pipeline continues. `--edges-in FILE` skips skani and reads a precomputed
skani sparse table (also used for testing).

Usage:
  python3 cluster_islands.py --fasta island_sequences.fna --outdir results/families \
      --min-ani 80 --min-af 50 --threads 8
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile


def read_fasta_records(path):
    """yield (header_id, full_header, seq)."""
    name = full = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, full, "".join(buf)
                full = line[1:].rstrip("\n")
                name = full.split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, full, "".join(buf)


def parse_island_header(hid):
    """collect_islands FASTA id is '<accession>__<island_id>'."""
    if "__" in hid:
        acc, isl = hid.split("__", 1)
    else:
        acc, isl = "", hid
    return acc, isl


class UnionFind:
    def __init__(self, items):
        self.p = {x: x for x in items}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def run_skani(files_list, edges_out, threads, sk="skani"):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as lf:
        lf.write("\n".join(files_list) + "\n")
        listfile = lf.name
    try:
        cmd = [sk, "triangle", "--sparse", "-t", str(threads), "-l", listfile, "-o", edges_out]
        p = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr.strip() or "skani failed")
    finally:
        os.remove(listfile)


def parse_edges(path, file2isl, min_ani, min_af):
    """Read a skani sparse table; yield (islA, islB, ani, af) passing thresholds.
    Tolerant to column order via the header line."""
    edges = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}

        def col(row, *names, default=None):
            for n in names:
                if n in idx and idx[n] < len(row):
                    return row[idx[n]]
            return default

        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            rf = col(f, "Ref_file", "Ref")
            qf = col(f, "Query_file", "Query")
            try:
                ani = float(col(f, "ANI", default="nan"))
                afr = float(col(f, "Align_fraction_ref", default="0") or 0)
                afq = float(col(f, "Align_fraction_query", default="0") or 0)
            except ValueError:
                continue
            a = file2isl.get(rf) or file2isl.get(os.path.basename(rf or ""))
            b = file2isl.get(qf) or file2isl.get(os.path.basename(qf or ""))
            if not a or not b or a == b:
                continue
            af = max(afr, afq)            # aligned fraction of the better-covered sequence
            if ani >= min_ani and af >= min_af:
                edges.append((a, b, ani, af))
    return edges


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="island_sequences.fna from collect_islands.py --fasta")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-ani", type=float, default=80.0)
    ap.add_argument("--min-af", type=float, default=50.0, help="min aligned fraction (%) of the better-covered island")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--skani", default="skani")
    ap.add_argument("--edges-in", default="", help="precomputed skani sparse table (skip running skani)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    islands = []      # (island_id, accession, seq, length)
    seqs = {}
    for hid, _full, seq in read_fasta_records(args.fasta):
        acc, isl = parse_island_header(hid)
        islands.append((isl, acc, len(seq)))
        seqs[isl] = (acc, seq)
    if not islands:
        sys.exit("no island sequences in %s" % args.fasta)
    island_ids = [i[0] for i in islands]
    isl_acc = {i[0]: i[1] for i in islands}
    isl_len = {i[0]: i[2] for i in islands}
    accs = sorted({i[1] for i in islands if i[1]})

    def empty_outputs(msg):
        sys.stderr.write("NOTE: %s — each island treated as its own family.\n" % msg)
        fam = {isl: "fam_%05d" % (n + 1) for n, isl in enumerate(island_ids)}
        write_outputs(args.outdir, island_ids, isl_acc, isl_len, seqs, fam, [], accs)

    # ----- get edges -----
    edges_path = args.edges_in
    tmpdir = None
    if not edges_path:
        if shutil.which(args.skani) is None:
            empty_outputs("skani not found on PATH")
            return
        tmpdir = tempfile.mkdtemp(prefix="island_seqs_")
        files = []
        file2isl = {}
        for isl, (acc, seq) in seqs.items():
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", isl)
            fp = os.path.join(tmpdir, safe + ".fa")
            with open(fp, "w") as fh:
                fh.write(">%s\n%s\n" % (isl, seq))
            files.append(fp)
            file2isl[fp] = isl
            file2isl[os.path.basename(fp)] = isl
        edges_path = os.path.join(args.outdir, "_skani_edges.tsv")
        try:
            run_skani(files, edges_path, args.threads, args.skani)
        except (RuntimeError, FileNotFoundError) as ex:
            shutil.rmtree(tmpdir, ignore_errors=True)
            empty_outputs("skani failed (%s)" % ex)
            return
    else:
        # map by basename or island id directly
        file2isl = {isl: isl for isl in island_ids}
        for isl in island_ids:
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", isl)
            file2isl[safe + ".fa"] = isl
            file2isl[os.path.join("x", safe + ".fa")] = isl

    edges = parse_edges(edges_path, file2isl, args.min_ani, args.min_af)
    if tmpdir:
        shutil.rmtree(tmpdir, ignore_errors=True)

    # ----- union-find -----
    uf = UnionFind(island_ids)
    for a, b, _ani, _af in edges:
        if a in uf.p and b in uf.p:
            uf.union(a, b)
    comp = {}
    for isl in island_ids:
        comp.setdefault(uf.find(isl), []).append(isl)
    # stable family ids ordered by size desc
    fam_id = {}
    for n, (_root, members) in enumerate(sorted(comp.items(), key=lambda kv: (-len(kv[1]), kv[0])), 1):
        fid = "fam_%05d" % n
        for m in members:
            fam_id[m] = fid

    write_outputs(args.outdir, island_ids, isl_acc, isl_len, seqs, fam_id, edges, accs)
    nf = len(set(fam_id.values()))
    multi = sum(1 for f in set(fam_id.values()) if list(fam_id.values()).count(f) > 1)
    sys.stderr.write("islands: %d | families: %d | edges>=thresh: %d | shared(>1 island) families: %d\n"
                     % (len(island_ids), nf, len(edges), multi))
    sys.stderr.write("outputs in %s\n" % args.outdir)


def write_outputs(outdir, island_ids, isl_acc, isl_len, seqs, fam_id, edges, accs):
    fam_members = {}
    for isl in island_ids:
        fam_members.setdefault(fam_id[isl], []).append(isl)
    fam_size = {f: len(m) for f, m in fam_members.items()}

    with open(os.path.join(outdir, "island_families.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["island_id", "accession", "family_id", "family_size"])
        for isl in island_ids:
            w.writerow([isl, isl_acc[isl], fam_id[isl], fam_size[fam_id[isl]]])

    # presence/absence: family x accession (1 if >=1 island of that family in the genome)
    fam_order = sorted(fam_members, key=lambda f: (-fam_size[f], f))
    with open(os.path.join(outdir, "family_presence_absence.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family_id"] + accs)
        for f in fam_order:
            present = {isl_acc[m] for m in fam_members[f]}
            w.writerow([f] + [1 if a in present else 0 for a in accs])

    with open(os.path.join(outdir, "family_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family_id", "n_islands", "n_genomes", "mean_len_bp", "example_island"])
        for f in fam_order:
            mem = fam_members[f]
            ng = len({isl_acc[m] for m in mem})
            ml = int(round(sum(isl_len[m] for m in mem) / len(mem)))
            w.writerow([f, len(mem), ng, ml, mem[0]])

    with open(os.path.join(outdir, "within_family_ani.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["island_a", "island_b", "accession_a", "accession_b", "ANI", "align_frac", "family_id"])
        for a, b, ani, af in edges:
            if fam_id.get(a) == fam_id.get(b):
                w.writerow([a, b, isl_acc.get(a, ""), isl_acc.get(b, ""), round(ani, 3), round(af, 2), fam_id[a]])


if __name__ == "__main__":
    main()
