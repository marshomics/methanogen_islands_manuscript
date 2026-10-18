#!/usr/bin/env python3
"""
crispr_match.py
===============

Link the detected islands and prophages to the host population's CRISPR immune memory.

Consumes a BLAST of host CRISPR spacers (from run_crispr.sh: minced -> spacers) against
the island sequences, and reports which islands/families are targeted by spacers, from
which genomes, and whether the targeting is within the same genome (self), between
genomes of the same species, or across species. For mobile elements a spacer match is a
record that the host lineage encountered (and defended against) that element.

A hit is kept when spacer identity >= --min-pident over >= --min-cov of the spacer with
<= --max-mismatch mismatches (spacers are short, so this is the protospacer-match rule).

Inputs
------
  --blast        spacer-vs-island BLAST table, outfmt
                 '6 qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send bitscore'
                 spacer ids 'SP::<accession>::<k>'; island ids '<accession>__<island_id>'
  --island-families  (optional) island_families.tsv -> roll targeting up to families
  --metadata     (optional) accession,species[,location] -> same/cross-species targeting

Outputs (--outdir): crispr_spacer_island_hits.tsv, crispr_targeting_summary.tsv, and
  cmp_crispr_targeting.{png,svg} (islands/families targeted, self vs cross split).

Self-test:  python3 crispr_match.py --selftest
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px   # shared defensible primitives (additive figure)
except Exception:
    px = None

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "orange": "#EE7733",
       "grey": "#BBBBBB", "dark": "#333333"}


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 300, "savefig.bbox": "tight"})


def parse_spacer_host(qid):
    """'SP::<accession>::<k>' -> accession (the genome whose CRISPR carries the spacer)."""
    if qid.startswith("SP::"):
        parts = qid.split("::")
        if len(parts) >= 3:
            return parts[1]
    return ""


def parse_island(sid):
    """'<accession>__<island_id>' -> (accession, island_id)."""
    if "__" in sid:
        a, _, i = sid.partition("__")
        return a, i
    return "", sid


def parse_blast(path, min_pident, min_cov, max_mismatch):
    hits = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            q, s = f[0], f[1]
            try:
                pid = float(f[2]); length = int(f[3]); mm = int(f[4]); qlen = int(f[6])
            except ValueError:
                continue
            cov = length / qlen if qlen else 0.0
            if pid < min_pident or cov < min_cov or mm > max_mismatch:
                continue
            host = parse_spacer_host(q)
            tacc, isl = parse_island(s)
            if not host or not isl:
                continue
            hits.append({"spacer": q, "host_with_spacer": host, "target_island": isl,
                         "target_accession": tacc, "pident": pid, "aln_len": length,
                         "mismatch": mm, "spacer_cov": round(cov, 3)})
    return hits


def classify_hits(hits, fam_of, species_of):
    for h in hits:
        host, tacc = h["host_with_spacer"], h["target_accession"]
        h["family_id"] = fam_of.get((tacc, h["target_island"]), "")
        if host == tacc:
            h["targeting"] = "self"
        elif species_of and species_of.get(host) and species_of.get(host) == species_of.get(tacc):
            h["targeting"] = "cross_genome_same_species"
        elif species_of and species_of.get(host) and species_of.get(tacc):
            h["targeting"] = "cross_species"
        else:
            h["targeting"] = "cross_genome"
    return hits


def summarize(hits, by="family_id"):
    """per target (family or island): n hits, distinct host genomes, self/cross split."""
    agg = {}
    for h in hits:
        key = h.get(by) or ("%s|%s" % (h["target_accession"], h["target_island"]))
        a = agg.setdefault(key, {"n_hits": 0, "hosts": set(), "self": 0,
                                 "same_species": 0, "cross_species": 0, "cross_genome": 0})
        a["n_hits"] += 1
        a["hosts"].add(h["host_with_spacer"])
        t = h["targeting"]
        if t == "self":
            a["self"] += 1
        elif t == "cross_genome_same_species":
            a["same_species"] += 1
        elif t == "cross_species":
            a["cross_species"] += 1
        else:
            a["cross_genome"] += 1
    rows = []
    for key, a in agg.items():
        rows.append({by: key, "n_spacer_hits": a["n_hits"], "n_distinct_host_genomes": len(a["hosts"]),
                     "n_self": a["self"], "n_same_species": a["same_species"],
                     "n_cross_species": a["cross_species"], "n_cross_genome_other": a["cross_genome"]})
    rows.sort(key=lambda r: -r["n_spacer_hits"])
    return rows


def targeting_bubble(summ, by, outdir):
    """Integrated view of host immune memory: each target is one bubble at
    (host breadth = distinct genomes with a targeting spacer) x (intensity = spacer
    hits, log), sized by hit count and coloured by the fraction of targeting that is
    cross-species. Separates locally-remembered elements from broadly/cross-species
    targeted ones in a single defensible panel (vs a stacked bar of counts)."""
    if px is None or not summ:
        return
    import numpy as np
    rows = [r for r in summ if r.get("n_spacer_hits", 0) > 0]
    if len(rows) < 2:
        return
    x = np.array([r["n_distinct_host_genomes"] for r in rows], float)
    y = np.array([r["n_spacer_hits"] for r in rows], float)
    tot = np.array([max(1, r["n_self"] + r["n_same_species"] + r["n_cross_species"]
                        + r["n_cross_genome_other"]) for r in rows], float)
    crossfrac = np.array([r["n_cross_species"] for r in rows], float) / tot
    fig, ax = plt.subplots(figsize=(6.4, 4.5))
    sn = 30 + 470 * (y / y.max() if y.max() > 0 else y)
    sc = ax.scatter(x, y, s=sn, c=crossfrac, cmap="coolwarm", vmin=0, vmax=1,
                    alpha=0.8, edgecolor=COL["dark"], linewidth=0.5)
    ax.set_yscale("log")
    for r, xi, yi in sorted(zip(rows, x, y), key=lambda t: -t[2])[:6]:
        ax.annotate(str(r[by]), (xi, yi), fontsize=6.5, ha="center", va="center")
    cb = fig.colorbar(sc, ax=ax); cb.set_label("fraction cross-species targeting")
    ax.set_xlabel("host breadth (distinct genomes with a targeting spacer)")
    ax.set_ylabel("targeting intensity (spacer hits, log)")
    ax.set_title("CRISPR immune memory per %s\n(bubble size ∝ spacer hits)" % by.replace("_", " "))
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting_bubble.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting_bubble.svg"), bbox_inches="tight")
    plt.close(fig)
    print("  fig: cmp_crispr_targeting_bubble")


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    fam_of = {}
    if args.island_families and os.path.isfile(args.island_families):
        with open(args.island_families) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                fam_of[(r.get("accession", ""), r.get("island_id", ""))] = r.get("family_id", "")
    species_of = {}
    if args.metadata and os.path.isfile(args.metadata):
        with open(args.metadata) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                acc = r.get("accession") or (list(r.values())[0] if r else None)
                if acc:
                    species_of[acc] = r.get("species", "")

    hits = parse_blast(args.blast, args.min_pident, args.min_cov, args.max_mismatch)
    hits = classify_hits(hits, fam_of, species_of)
    cols = ["spacer", "host_with_spacer", "target_accession", "target_island", "family_id",
            "targeting", "pident", "spacer_cov", "aln_len", "mismatch"]
    with open(os.path.join(args.outdir, "crispr_spacer_island_hits.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for h in hits:
            w.writerow(h)
    by = "family_id" if fam_of else "target_island"
    summ = summarize(hits, by=by)
    skey = [by, "n_spacer_hits", "n_distinct_host_genomes", "n_self", "n_same_species",
            "n_cross_species", "n_cross_genome_other"]
    with open(os.path.join(args.outdir, "crispr_targeting_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=skey, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in summ:
            w.writerow(r)
    print("spacer hits: %d  targeted %s: %d" % (len(hits), by, len(summ)))

    if summ:
        top = summ[:min(15, len(summ))]
        labels = [str(r[by]) for r in top]
        self_v = [r["n_self"] for r in top]
        same_v = [r["n_same_species"] for r in top]
        cross_v = [r["n_cross_species"] + r["n_cross_genome_other"] for r in top]
        import numpy as np
        x = np.arange(len(top))
        fig, ax = plt.subplots(figsize=(max(5, 0.5 * len(top) + 2), 3.8))
        ax.bar(x, self_v, color=COL["grey"], label="self")
        ax.bar(x, same_v, bottom=self_v, color=COL["blue"], label="cross-genome, same species")
        ax.bar(x, cross_v, bottom=[s + m for s, m in zip(self_v, same_v)], color=COL["red"],
               label="cross-species / other")
        ax.set_xticks(x); ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=7)
        ax.set_ylabel("spacer hits"); ax.set_title("CRISPR spacer targeting of islands (host immune memory)")
        ax.legend(fontsize=7)
        fig.savefig(os.path.join(args.outdir, "cmp_crispr_targeting.png"), dpi=300, bbox_inches="tight")
        fig.savefig(os.path.join(args.outdir, "cmp_crispr_targeting.svg"), bbox_inches="tight")
        plt.close(fig)
        print("  fig: cmp_crispr_targeting")
    targeting_bubble(summ, by, args.outdir)
    print("done. -> %s" % args.outdir)
    return 0


def selftest():
    import tempfile
    rows = [
        # spacer from genome B targets an island in genome A (cross-genome) - same species
        "SP::GCA_B::1\tGCA_A__isl1\t100.0\t32\t0\t0\t32\t1\t32\t10\t41\t60",
        # spacer from A targets island in A (self)
        "SP::GCA_A::2\tGCA_A__isl1\t100.0\t30\t0\t0\t30\t1\t30\t5\t34\t58",
        # spacer from C (other species) targets island in A (cross-species)
        "SP::GCA_C::1\tGCA_A__isl1\t96.9\t32\t1\t0\t32\t1\t32\t1\t32\t55",
        # low identity -> dropped
        "SP::GCA_C::2\tGCA_A__isl1\t70.0\t32\t9\t0\t32\t1\t32\t1\t32\t20",
        # short coverage -> dropped
        "SP::GCA_B::3\tGCA_A__isl2\t100.0\t10\t0\t0\t32\t1\t10\t1\t10\t20",
    ]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as tf:
        tf.write("\n".join(rows) + "\n")
        bpath = tf.name
    hits = parse_blast(bpath, 90.0, 0.8, 3)
    assert len(hits) == 3, [h["spacer"] for h in hits]
    species = {"GCA_A": "sp1", "GCA_B": "sp1", "GCA_C": "sp2"}
    fam = {("GCA_A", "isl1"): "fam_00001"}
    hits = classify_hits(hits, fam, species)
    tg = {h["spacer"]: h["targeting"] for h in hits}
    assert tg["SP::GCA_A::2"] == "self", tg
    assert tg["SP::GCA_B::1"] == "cross_genome_same_species", tg
    assert tg["SP::GCA_C::1"] == "cross_species", tg
    summ = summarize(hits, by="family_id")
    assert summ[0]["family_id"] == "fam_00001" and summ[0]["n_spacer_hits"] == 3, summ
    assert summ[0]["n_self"] == 1 and summ[0]["n_same_species"] == 1 and summ[0]["n_cross_species"] == 1, summ
    os.remove(bpath)
    print("SELFTEST PASS (3 kept of 5; self/same-species/cross-species classified; family rollup)")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast", help="spacer-vs-island blast table (see header)")
    ap.add_argument("--island-families", default="")
    ap.add_argument("--metadata", default="")
    ap.add_argument("--outdir", default="results/compare/crispr")
    ap.add_argument("--min-pident", type=float, default=90.0)
    ap.add_argument("--min-cov", type=float, default=0.9)
    ap.add_argument("--max-mismatch", type=int, default=3)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.blast:
        ap.error("--blast required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
