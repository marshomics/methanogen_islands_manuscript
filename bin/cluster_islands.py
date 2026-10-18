#!/usr/bin/env python3
"""
cluster_islands.py
==================

Group island sequences into island families by all-vs-all ANI (skani), so that homologous islands shared
within and between genomes can be compared (family matrix, sharing, ordination, occupancy, CRISPR roll-up).

Identity (contract section 1, CS-00)
    Every island is keyed by its island_uid, ``<accession>__<island_id>``: the FASTA header written by
    collect_islands.py. TIGER island_id values repeat across genomes (e.g. 'NoNick.53.HYP|DUF11' in seven
    genomes), so no structure here is keyed by island_id alone; duplicated or malformed headers stop the run.

Edges (CS-01)
    Two islands are linked when skani reports ANI >= --min-ani AND an aligned fraction >= --min-af on BOTH
    sequences (--af-rule both, default). --af-rule shorter instead requires the aligned fraction of the shorter
    sequence >= --min-af and a length ratio shorter/longer >= --min-len-ratio. A one-sided rule (the old
    max(AF_ref, AF_query)) lets a short island contained in a long one, or a partial overlap, create an edge.
    Default --min-ani is 95, the species-level ANI threshold MIUViG recommends for virus genomes (Roux et al.
    2019, Nat Biotechnol 37:29, doi:10.1038/nbt.4306), used here as a convention for islands;
    skani does not report pairs below its ~80% screen, so values below 80 have no effect.

Families (CS-01)
    --linkage complete (default): complete-linkage clustering on d = 1 - ANI/100 with non-edges at d = 1, cut at
    1 - min_ani/100. Every pair of islands in a family is an edge, so members cannot be chained through
    intermediates and the family's minimum pairwise ANI is >= --min-ani. --linkage average uses UPGMA with the
    same distances and cut; --linkage single gives connected components (chaining; for comparison only).
    family_summary.tsv reports per-family minimum ANI, diameter (100 - minimum ANI) and edge density.

skani
    ``skani triangle --sparse`` with small-genome parameters (-c 30 -m 200; --skani-preset small, default)
    because most islands are < 20 kb; --skani-preset default uses skani's genome-sized defaults (-c 125
    -m 1000). The recall difference is checked in tests/stats/test_cluster_islands.py.

Failure (CS-02)
    A missing or failing skani is an error (exit 1). Nothing is written in that case, and outputs of an earlier
    run in --outdir are removed before any work, so downstream family analyses cannot consume placeholder
    singleton families.

Outputs (--outdir)
  island_families.tsv          island_uid, accession, island_id, family_id, family_size, family_n_genomes,
                               length_bp
  family_presence_absence.tsv  family_id + one 0/1 column per genome with >= 1 island. Genomes without islands
                               are not columns: consumers add them as all-zero rows from the genome table.
  family_summary.tsv           family_id, n_islands, n_genomes, length range, min/max pairwise ANI, diameter,
                               edge density, number of member pairs without a skani value, example island
  within_family_ani.tsv        EVERY within-family island pair (not only edges): island_uid_a/b, accession_a/b,
                               island_id_a/b, ANI, af_a, af_b, align_frac (= min AF), skani_reported,
                               passes_edge_rule, family_id. ANI is empty when skani reported no value.
  _skani_edges.tsv             raw skani sparse table
  clustering_info.tsv          key/value: parameters, skani version and command, counts

Usage:
  python3 cluster_islands.py --fasta results/island_sequences.fna --outdir results/families --threads 8 \\
      [--island-calls results/island_calls.tsv] [--min-ani 95] [--min-af 50] [--linkage complete]

`--edges-in FILE` reads a precomputed skani sparse table instead of running skani (testing). Its Ref_name /
Query_name (or file stems) must be island_uids of the FASTA; anything else is an error.

The module also provides the readers used by every family consumer (compare_groups.py, island_rda.py,
island_betadiv.py, island_phylo.py, family_occupancy.py, crispr_match.py): read_island_families(),
read_family_matrix() and family_matrix_for().
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import status as mstatus  # noqa: E402

OUTPUT_FILES = ("island_families.tsv", "family_presence_absence.tsv", "family_summary.tsv",
                "within_family_ani.tsv", "_skani_edges.tsv", "clustering_info.tsv")
SKANI_PRESETS = {"small": ["-c", "30", "-m", "200"], "default": []}


# ------------------------------------------------------------------------------------------ input
def read_fasta_records(path):
    """Yield (header_id, sequence); header_id is the first whitespace-delimited token after '>'."""
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name = line[1:].split()[0] if line[1:].split() else ""
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def read_islands(fasta):
    """Island records keyed by island_uid. Malformed or duplicated headers are errors (CS-00)."""
    recs = []
    for hid, seq in read_fasta_records(fasta):
        try:
            acc, iid = keys.split_uid(hid)
        except ValueError as e:
            raise ValueError(f"{fasta}: FASTA header {hid!r} is not an island_uid '<accession>__<island_id>' "
                             f"(collect_islands.py writes these): {e}")
        if not seq:
            raise ValueError(f"{fasta}: empty sequence for {hid}")
        recs.append({"island_uid": keys.island_uid(acc, iid), "accession": acc, "island_id": iid,
                     "length_bp": len(seq), "seq": seq})
    if not recs:
        raise mstatus.NotApplicable(f"no island sequences in {fasta} (no islands were called; no families to build)")
    keys.assert_unique([r["island_uid"] for r in recs], f"island_uid in {fasta}")
    return recs


def check_against_calls(recs, calls_path):
    """Every called island must have exactly one sequence and vice versa."""
    calls = keys.add_uid(mio.read_tsv(calls_path))
    keys.assert_unique(calls["island_uid"], f"island_uid in {calls_path}")
    fa = {r["island_uid"] for r in recs}
    ca = set(calls["island_uid"])
    miss, extra = sorted(ca - fa), sorted(fa - ca)
    if miss or extra:
        raise ValueError(f"{calls_path} and the FASTA disagree: {len(miss)} called island(s) without a sequence "
                         f"{miss[:5]}, {len(extra)} sequence(s) not in the calls {extra[:5]}")


# ------------------------------------------------------------------------------------------ skani
def skani_version(sk):
    try:
        p = subprocess.run([sk, "--version"], capture_output=True, text=True)
        return (p.stdout or p.stderr).strip().splitlines()[0] if p.returncode == 0 else "unknown"
    except OSError:
        return "unknown"


def run_skani(files, edges_out, threads, sk="skani", preset="small"):
    """Run skani triangle --sparse; raise RuntimeError on any failure (never fall back to singletons)."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as lf:
        lf.write("\n".join(files) + "\n")
        listfile = lf.name
    cmd = [sk, "triangle", "--sparse", "-t", str(threads)] + SKANI_PRESETS[preset] + ["-l", listfile,
                                                                                       "-o", edges_out]
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except OSError as e:
        raise RuntimeError(f"cannot execute {sk}: {e}")
    finally:
        os.remove(listfile)
    if p.returncode != 0:
        raise RuntimeError(f"skani exited {p.returncode}: {(p.stderr or '').strip()[-2000:]}")
    if not os.path.isfile(edges_out):
        raise RuntimeError("skani finished but wrote no output table")
    return " ".join(cmd[:-4] + ["-l", "<list>", "-o", os.path.basename(edges_out)])


def parse_skani_sparse(path, file2uid, uids):
    """Read a skani sparse table. Returns {(uid_a, uid_b) sorted: (ani, af_of_a, af_of_b)}.

    Rows are resolved through the input file paths (file2uid) or, for --edges-in tables, through
    Ref_name/Query_name or file stems that are island_uids. Unresolvable rows are errors: a table keyed by
    bare island_id (the CS-00 defect) is ambiguous and cannot be used.
    """
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    need = {"ANI", "Align_fraction_ref", "Align_fraction_query"}
    if not need.issubset(t.columns):
        raise ValueError(f"{path}: not a skani sparse table (columns {list(t.columns)})")

    def resolve(file_col, name_col, row):
        f = row.get(file_col, "")
        if f in file2uid:
            return file2uid[f]
        b = os.path.basename(f)
        if b in file2uid:
            return file2uid[b]
        nm = row.get(name_col, "").split()[0] if row.get(name_col, "").split() else ""
        if nm in uids:
            return nm
        stem = b[:-3] if b.endswith(".fa") else b
        return stem if stem in uids else None

    pairs, unresolved = {}, []
    for row in t.to_dict("records"):
        a = resolve("Ref_file", "Ref_name", row)
        b = resolve("Query_file", "Query_name", row)
        if a is None or b is None:
            unresolved.append(row.get("Ref_name") if a is None else row.get("Query_name"))
            continue
        if a == b:
            continue
        ani = float(row["ANI"])
        afr, afq = float(row["Align_fraction_ref"] or 0), float(row["Align_fraction_query"] or 0)
        key, val = ((a, b), (ani, afr, afq)) if a < b else ((b, a), (ani, afq, afr))
        if key in pairs and pairs[key] != val:
            print(f"WARNING: skani reported {key} twice; keeping the higher ANI", file=sys.stderr)
            if val[0] <= pairs[key][0]:
                continue
        pairs[key] = val
    if unresolved:
        raise ValueError(f"{path}: {len(unresolved)} skani row(s) name sequences that are not island_uids of the "
                         f"FASTA, e.g. {unresolved[:3]} (a table keyed by bare island_id is ambiguous; re-run skani)")
    return pairs


# ------------------------------------------------------------------------------------------ edges + families
def passes_edge(ani, af_a, af_b, len_a, len_b, min_ani, min_af, af_rule="both", min_len_ratio=0.5):
    """CS-01 edge rule: AF on both sequences, or AF of the shorter plus a length ratio."""
    if not np.isfinite(ani) or ani < min_ani:
        return False
    if af_rule == "both":
        return min(af_a, af_b) >= min_af
    short_af = af_a if len_a <= len_b else af_b
    return short_af >= min_af and min(len_a, len_b) / max(len_a, len_b) >= min_len_ratio


def _components(n, edge_idx):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if not edge_idx:
        return np.arange(n)
    i, j = zip(*edge_idx)
    A = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    return connected_components(A, directed=False)[1]


def cluster(uids, lengths, pairs, min_ani, min_af, af_rule="both", min_len_ratio=0.5, linkage="complete"):
    """Return (family label per island index, set of passing pairs)."""
    from scipy.cluster.hierarchy import fcluster, linkage as hlinkage
    from scipy.spatial.distance import squareform

    idx = {u: k for k, u in enumerate(uids)}
    passing = set()
    for (a, b), (ani, afa, afb) in pairs.items():
        if passes_edge(ani, afa, afb, lengths[a], lengths[b], min_ani, min_af, af_rule, min_len_ratio):
            passing.add((a, b))
    comp = _components(len(uids), [(idx[a], idx[b]) for a, b in passing])
    if linkage == "single":
        return comp, passing
    labels = np.full(len(uids), -1)
    nxt = 0
    cut = 1.0 - min_ani / 100.0
    for c in np.unique(comp):
        mem = np.where(comp == c)[0]
        if len(mem) == 1:
            labels[mem[0]] = nxt
            nxt += 1
            continue
        D = np.ones((len(mem), len(mem)))
        np.fill_diagonal(D, 0.0)
        for x in range(len(mem)):
            for y in range(x + 1, len(mem)):
                a, b = sorted((uids[mem[x]], uids[mem[y]]))
                if (a, b) in passing:
                    D[x, y] = D[y, x] = 1.0 - pairs[(a, b)][0] / 100.0
        Z = hlinkage(squareform(D, checks=False), method=linkage)
        sub = fcluster(Z, t=cut + 1e-12, criterion="distance")
        for s in np.unique(sub):
            labels[mem[sub == s]] = nxt
            nxt += 1
    return labels, passing


def build_tables(recs, pairs, labels, passing, linkage):
    uids = [r["island_uid"] for r in recs]
    df = pd.DataFrame([{k: r[k] for k in ("island_uid", "accession", "island_id", "length_bp")} for r in recs])
    df["_lab"] = labels
    grp = df.groupby("_lab")
    order = sorted(grp.groups, key=lambda g: (-len(grp.groups[g]), min(df.loc[grp.groups[g], "island_uid"])))
    fam_of_lab = {g: "fam_%05d" % (n + 1) for n, g in enumerate(order)}
    df["family_id"] = df["_lab"].map(fam_of_lab)
    df["family_size"] = df.groupby("family_id")["island_uid"].transform("size")
    df["family_n_genomes"] = df.groupby("family_id")["accession"].transform("nunique")
    fams = df.drop(columns="_lab").sort_values(["family_id", "island_uid"]).reset_index(drop=True)
    fams = fams[["island_uid", "accession", "island_id", "family_id", "family_size", "family_n_genomes",
                 "length_bp"]]

    fam_order = [fam_of_lab[g] for g in order]
    accs = sorted(fams["accession"].unique())
    pa = pd.crosstab(fams["family_id"], fams["accession"]).reindex(index=fam_order, columns=accs, fill_value=0)
    pa = (pa > 0).astype(int).reset_index()

    rec_by = {r["island_uid"]: r for r in recs}
    wrows, srows = [], []
    for fid, sub in fams.groupby("family_id", sort=False):
        mem = sorted(sub["island_uid"])
        anis, n_missing, n_edge = [], 0, 0
        for x in range(len(mem)):
            for y in range(x + 1, len(mem)):
                a, b = mem[x], mem[y]
                v = pairs.get((a, b))
                ok = (a, b) in passing
                n_edge += ok
                if v is None:
                    n_missing += 1
                else:
                    anis.append(v[0])
                ra, rb = rec_by[a], rec_by[b]
                wrows.append({"island_uid_a": a, "island_uid_b": b, "accession_a": ra["accession"],
                              "accession_b": rb["accession"], "island_id_a": ra["island_id"],
                              "island_id_b": rb["island_id"],
                              "ANI": round(v[0], 3) if v else np.nan, "af_a": round(v[1], 2) if v else np.nan,
                              "af_b": round(v[2], 2) if v else np.nan,
                              "align_frac": round(min(v[1], v[2]), 2) if v else np.nan,
                              "skani_reported": "yes" if v else "no", "passes_edge_rule": "yes" if ok else "no",
                              "family_id": fid})
        npairs = len(mem) * (len(mem) - 1) // 2
        ln = sub["length_bp"]
        srows.append({"family_id": fid, "n_islands": len(mem), "n_genomes": sub["accession"].nunique(),
                      "mean_len_bp": int(round(ln.mean())), "min_len_bp": int(ln.min()), "max_len_bp": int(ln.max()),
                      "min_ani": round(min(anis), 3) if anis else np.nan,
                      "max_ani": round(max(anis), 3) if anis else np.nan,
                      "diameter_100_minus_min_ani": round(100 - min(anis), 3) if anis else np.nan,
                      "n_member_pairs": npairs, "n_pairs_edge": n_edge,
                      "edge_density": round(n_edge / npairs, 4) if npairs else np.nan,
                      "n_pairs_without_ani": n_missing, "linkage": linkage, "example_island": mem[0]})
    wcols = ["island_uid_a", "island_uid_b", "accession_a", "accession_b", "island_id_a", "island_id_b", "ANI",
             "af_a", "af_b", "align_frac", "skani_reported", "passes_edge_rule", "family_id"]
    within = pd.DataFrame(wrows, columns=wcols)
    summary = pd.DataFrame(srows).set_index("family_id").loc[fam_order].reset_index()
    return fams, pa, summary, within


# ------------------------------------------------------------------------------------------ readers (shared)
def read_island_families(path):
    """Load island_families.tsv keyed by island_uid (contract section 1).

    Baseline tables without island_uid are upgraded with keys.add_uid(); because the baseline wrote one
    accession per bare island_id (CS-00), such tables usually contain duplicated keys and are rejected.
    """
    df = mio.read_tsv(path)
    for c in ("accession", "island_id", "family_id"):
        if c not in df.columns:
            raise ValueError(f"{path}: families table lacks column {c!r}")
    df["accession"] = df["accession"].map(mio.norm_acc)
    df = keys.add_uid(df)
    keys.assert_unique(df["island_uid"], f"island_uid in {path}")
    if (df["family_id"] == "").any():
        raise ValueError(f"{path}: {int((df['family_id'] == '').sum())} island(s) without family_id")
    return df


def read_family_matrix(path):
    """family_presence_absence.tsv -> DataFrame genomes (index 'accession') x families, values 0/1."""
    fam = mio.read_tsv(path)
    if "family_id" not in fam.columns:
        raise ValueError(f"{path}: no family_id column")
    keys.assert_unique(fam["family_id"], f"family_id in {path}")
    cols = [c for c in fam.columns if c != "family_id"]
    norm = [mio.norm_acc(c) for c in cols]
    keys.assert_unique(norm, f"genome column in {path}")
    vals = fam[cols].apply(pd.to_numeric, errors="coerce")
    if vals.isna().any().any() or not vals.isin([0, 1]).all().all():
        raise ValueError(f"{path}: presence/absence values must be 0 or 1")
    P = pd.DataFrame(vals.values.T.astype(int), index=pd.Index(norm, name="accession"), columns=fam["family_id"])
    return P


def family_matrix_for(P, genome_table, design_accessions, what="family matrix"):
    """Family presence for the design genomes, with island-free genomes as explicit all-zero rows (CS-04).

    ``genome_table`` is the full table from mio.load_genome_table() (accession, status, n_islands).
    Errors: a matrix genome that is not in the genome table at all, an analysed genome with islands but no
    column (stale or partial clustering), an island-free genome with families. Matrix genomes excluded by
    status are dropped with a warning; families carried only by genomes outside the design are dropped and
    counted. Returns (DataFrame indexed by design_accessions, info dict).
    """
    gt = genome_table.set_index("accession")
    nis = pd.to_numeric(gt["n_islands"], errors="coerce").fillna(0).astype(int)
    unknown = sorted(set(P.index) - set(gt.index))
    if unknown:
        raise ValueError(f"{what}: {len(unknown)} genome column(s) are not in the genome table: {unknown[:10]}")
    excluded = set(gt.index[~gt["status"].isin(mio.ANALYSED_STATUSES)])
    dropped_status = sorted(set(P.index) & excluded)
    if dropped_status:
        print(f"WARNING: {what}: {len(dropped_status)} genome column(s) excluded by genome status: "
              f"{dropped_status[:10]}", file=sys.stderr)
    need = [a for a in design_accessions if nis.get(a, 0) > 0 and a not in P.index]
    if need:
        raise ValueError(f"{what}: {len(need)} analysed genome(s) with islands have no column (stale or partial "
                         f"clustering?): {need[:10]}")
    bad = [a for a in design_accessions if nis.get(a, 0) == 0 and a in P.index and P.loc[a].sum() > 0]
    if bad:
        raise ValueError(f"{what}: genome(s) with n_islands = 0 in the genome table carry families: {bad[:10]}")
    empty = [a for a in design_accessions if nis.get(a, 0) > 0 and a in P.index and P.loc[a].sum() == 0]
    if empty:
        raise ValueError(f"{what}: {len(empty)} genome(s) have islands but no island family, which a complete "
                         f"clustering cannot produce (every island is in a family, singletons included); the matrix "
                         f"was probably built from islands keyed by bare island_id (CS-00): {empty[:10]}")
    out = P.reindex(index=list(design_accessions), fill_value=0).astype(int)
    n_all = out.shape[1]
    out = out.loc[:, out.sum(axis=0) > 0]
    info = {"n_genomes": len(out), "n_zero_family": int((out.sum(axis=1) == 0).sum()),
            "n_families": int(out.shape[1]), "n_families_outside_design": int(n_all - out.shape[1]),
            "dropped_by_status": dropped_status}
    return out, info


# ------------------------------------------------------------------------------------------ main
def clean_outputs(outdir):
    for f in OUTPUT_FILES:
        p = os.path.join(outdir, f)
        if os.path.exists(p):
            os.remove(p)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="island_sequences.fna from collect_islands.py (headers island_uid)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--island-calls", default="", help="island_calls.tsv: check that every called island has a sequence")
    ap.add_argument("--min-ani", type=float, default=95.0, help="minimum ANI (%%) for an edge [95]")
    ap.add_argument("--min-af", type=float, default=50.0, help="minimum aligned fraction (%%) [50]")
    ap.add_argument("--af-rule", choices=["both", "shorter"], default="both",
                    help="both: AF >= --min-af on both islands; shorter: AF of the shorter island plus --min-len-ratio")
    ap.add_argument("--min-len-ratio", type=float, default=0.5, help="shorter/longer length ratio for --af-rule shorter")
    ap.add_argument("--linkage", choices=["complete", "average", "single"], default="complete")
    ap.add_argument("--skani-preset", choices=sorted(SKANI_PRESETS), default="small")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--skani", default="skani")
    ap.add_argument("--edges-in", default="", help="precomputed skani sparse table keyed by island_uid (skip skani)")
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    clean_outputs(args.outdir)                                   # CS-02: no stale families survive a failure
    recs = read_islands(args.fasta)
    if args.island_calls:
        check_against_calls(recs, args.island_calls)
    uids = [r["island_uid"] for r in recs]
    lengths = {r["island_uid"]: r["length_bp"] for r in recs}
    edges_path = os.path.join(args.outdir, "_skani_edges.tsv")
    info = {"fasta": os.path.abspath(args.fasta), "n_islands": len(recs),
            "n_genomes": len({r["accession"] for r in recs}), "min_ani": args.min_ani, "min_af": args.min_af,
            "af_rule": args.af_rule, "min_len_ratio": args.min_len_ratio, "linkage": args.linkage}
    if args.edges_in:
        shutil.copyfile(args.edges_in, edges_path + ".tmp")
        os.replace(edges_path + ".tmp", edges_path)
        file2uid = {}
        info.update({"skani_version": "precomputed", "skani_command": f"--edges-in {args.edges_in}"})
    else:
        if shutil.which(args.skani) is None:
            raise RuntimeError(f"skani not found ({args.skani!r}); install it (environment.yml) or pass --skani. "
                               "Clustering cannot fall back to singleton families.")
        tmpdir = tempfile.mkdtemp(prefix="island_seqs_")
        try:
            files, file2uid = [], {}
            for k, r in enumerate(recs):
                fp = os.path.join(tmpdir, "%06d.fa" % k)             # index names: unique whatever the uid holds
                with open(fp, "w") as fh:
                    fh.write(">%s\n%s\n" % (r["island_uid"], r["seq"]))
                files.append(fp)
                file2uid[fp] = r["island_uid"]
                file2uid[os.path.basename(fp)] = r["island_uid"]
            cmd = run_skani(files, edges_path + ".tmp", args.threads, args.skani, args.skani_preset)
            os.replace(edges_path + ".tmp", edges_path)
        finally:
            shutil.rmtree(tmpdir, ignore_errors=True)
        info.update({"skani_version": skani_version(args.skani), "skani_command": cmd,
                     "skani_preset": args.skani_preset})

    pairs = parse_skani_sparse(edges_path, file2uid, set(uids))
    labels, passing = cluster(uids, lengths, pairs, args.min_ani, args.min_af, args.af_rule, args.min_len_ratio,
                              args.linkage)
    fams, pa, summary, within = build_tables(recs, pairs, labels, passing, args.linkage)
    keys.assert_unique(fams["island_uid"], "island_uid in island_families.tsv")
    info.update({"n_skani_pairs": len(pairs), "n_edges_passing": len(passing), "n_families": len(summary),
                 "n_singleton_families": int((summary["n_islands"] == 1).sum()),
                 "n_multi_genome_families": int((summary["n_genomes"] >= 2).sum()), "status": "ok",
                 "pipeline_commit": _commit()})
    mio.write_tsv_atomic(fams, os.path.join(args.outdir, "island_families.tsv"))
    mio.write_tsv_atomic(pa, os.path.join(args.outdir, "family_presence_absence.tsv"))
    mio.write_tsv_atomic(summary, os.path.join(args.outdir, "family_summary.tsv"))
    mio.write_tsv_atomic(within, os.path.join(args.outdir, "within_family_ani.tsv"))
    mio.write_tsv_atomic(pd.DataFrame(list(info.items()), columns=["key", "value"]),
                         os.path.join(args.outdir, "clustering_info.tsv"))
    print("islands: %d in %d genomes | skani pairs: %d | edges passing (%s AF>=%g, ANI>=%g): %d | families: %d "
          "(%d singletons, %d in >=2 genomes; linkage %s)"
          % (len(recs), info["n_genomes"], len(pairs), args.af_rule, args.min_af, args.min_ani, len(passing),
             len(summary), info["n_singleton_families"], info["n_multi_genome_families"], args.linkage),
          file=sys.stderr)
    return 0


def _commit():
    try:
        p = subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "HEAD"],
                           capture_output=True, text=True)
        return p.stdout.strip() if p.returncode == 0 else "unknown"
    except OSError:
        return "unknown"


def _run():
    try:
        mstatus.run_main(main)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
