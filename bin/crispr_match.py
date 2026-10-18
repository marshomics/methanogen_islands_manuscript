#!/usr/bin/env python3
"""
crispr_match.py
===============

Link the detected islands to the host population's CRISPR spacers: which islands and island families are
matched by spacers, from which genomes, and whether the match is within the same genome (self), between genomes
of the same species, or across species. A spacer match records that a host lineage once acquired a spacer from
an element of that sequence; it is a sequence match only (no PAM or seed check is made).

Match rule (CS-15): differences are counted over the FULL spacer, d = (qlen - identical positions) + gap columns
in the spacer, so mismatches, gaps and unaligned spacer ends all count; a hit is kept when d <= --max-differences
(default 2) and the alignment has no gap (unless --allow-gaps). Coverage is (qend - qstart + 1) / qlen.
crispr_sensitivity.tsv reports the results at 0, 1 and 2 differences.

Counting (CS-16): BLAST HSPs are collapsed to one row per spacer-island pair (best HSP); summaries report distinct
spacers and distinct host genomes per family and per island, and normalise by family copy number. Raw hit counts
track how many copies of a family exist, not how much it was targeted.

CRISPR arrays inside islands (CS-17): with --island-arrays (minced GFF of the island sequences, written by
run_crispr.sh), hits inside an array carried by the island itself are array-to-array matches, not protospacers;
they are removed and listed in crispr_masked_array_hits.tsv.

Keys (CS-14): targets are island_uids ('<accession>__<island_id>'). With --families every hit must map to a
family; unmapped targets are written to crispr_unmapped_targets.tsv and the run fails. family_id only ever holds
family ids; without --families the summary is keyed by target_island_uid.

Inputs
  --blast      spacer-vs-island BLAST, outfmt
               '6 qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send bitscore [nident]'
               (spacer ids 'SP::<accession>::<k>', subject ids island_uid)
  --families   island_families.tsv (cluster_islands.py); --island-families is the deprecated spelling
  --metadata   accession + species (--species-col) for same/cross-species classes; analysed genomes without
               metadata stop the run unless --allow-missing-metadata (then their class is cross_genome_unknown)
Outputs (--outdir): crispr_spacer_island_hits.tsv, crispr_targeting_summary.tsv, crispr_targeting_by_island.tsv,
  crispr_sensitivity.tsv, crispr_masked_array_hits.tsv, metadata_join_report.tsv, figures cmp_crispr_targeting and
  cmp_crispr_targeting_bubble.

Self-test:  python3 crispr_match.py --selftest
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import status as mstatus  # noqa: E402

COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "orange": "#EE7733",
       "grey": "#BBBBBB", "dark": "#333333", "purple": "#AA3377"}
CLASSES = ("self", "cross_genome_same_species", "cross_species", "cross_genome_unknown")
OUTPUTS = ("crispr_spacer_island_hits.tsv", "crispr_targeting_summary.tsv", "crispr_targeting_by_island.tsv",
           "crispr_sensitivity.tsv", "crispr_masked_array_hits.tsv", "crispr_unmapped_targets.tsv",
           "metadata_join_report.tsv", "cmp_crispr_targeting.png", "cmp_crispr_targeting.svg",
           "cmp_crispr_targeting_bubble.png", "cmp_crispr_targeting_bubble.svg")
HIT_COLS = ["spacer", "host_with_spacer", "target_island_uid", "target_accession", "target_island", "family_id",
            "targeting", "pident", "qlen", "aln_len", "qstart", "qend", "sstart", "send", "mismatch", "gapopen",
            "n_identical", "n_differences", "spacer_cov", "bitscore", "n_hsps"]


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 300, "savefig.bbox": "tight"})


def parse_spacer_host(qid):
    """'SP::<accession>::<k>' -> accession of the genome whose CRISPR array carries the spacer."""
    parts = qid.split("::")
    if len(parts) >= 3 and parts[0] == "SP" and parts[1]:
        return parts[1]
    raise ValueError(f"spacer id {qid!r} is not 'SP::<accession>::<k>' (written by run_crispr.sh)")


def read_blast(path):
    """All HSPs with derived identity, differences and coverage (no filtering)."""
    rows = []
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) not in (12, 13):
                raise ValueError(f"{path}:{ln}: expected 12 or 13 tab-separated fields (see --help), got {len(f)}")
            q, s = f[0], f[1]
            pid, length, mm, gaps, qlen, qs, qe = float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), \
                int(f[8])
            nident = int(f[12]) if len(f) == 13 else int(round(pid * length / 100.0))
            qspan = qe - qs + 1
            ndiff = (qlen - nident) + max(0, length - qspan)
            acc, iid = keys.split_uid(s)
            rows.append({"spacer": q, "host_with_spacer": parse_spacer_host(q),
                         "target_island_uid": keys.island_uid(acc, iid), "target_accession": acc,
                         "target_island": iid, "pident": pid, "qlen": qlen, "aln_len": length, "qstart": qs,
                         "qend": qe, "sstart": int(f[9]), "send": int(f[10]), "mismatch": mm, "gapopen": gaps,
                         "n_identical": nident, "n_differences": ndiff, "spacer_cov": round(qspan / qlen, 4),
                         "bitscore": float(f[11])})
    return pd.DataFrame(rows, columns=[c for c in HIT_COLS if c not in ("family_id", "targeting", "n_hsps")])


def filter_hits(h, max_diff, allow_gaps=False, min_pident=0.0, min_cov=0.0):
    keep = (h["n_differences"] <= max_diff) & (h["pident"] >= min_pident) & (h["spacer_cov"] >= min_cov)
    if not allow_gaps:
        keep &= h["gapopen"] == 0
    return h[keep].copy()


def collapse_hsps(h):
    """One row per spacer-island pair: the HSP with fewest differences, then highest bitscore (CS-16)."""
    if h.empty:
        return h.assign(n_hsps=pd.Series(dtype=int))
    n = h.groupby(["spacer", "target_island_uid"]).size().rename("n_hsps")
    best = h.sort_values(["n_differences", "bitscore"], ascending=[True, False]) \
        .drop_duplicates(["spacer", "target_island_uid"], keep="first")
    return best.merge(n.reset_index(), on=["spacer", "target_island_uid"])


def read_arrays(path):
    """minced GFF on island sequences -> {island_uid: [(start, end), ...]} (CS-17)."""
    arr = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 5:
                continue
            if len(f) > 2 and f[2] not in ("repeat_region", "CRISPR", "direct_repeat"):
                continue
            arr.setdefault(f[0], []).append((int(f[3]), int(f[4])))
    return arr


def mask_arrays(h, arrays):
    if not arrays or h.empty:
        return h, h.iloc[0:0].copy()
    m = []
    for uid, s, e in zip(h["target_island_uid"], h["sstart"], h["send"]):
        lo, hi = sorted((s, e))
        m.append(any(lo <= ae and hi >= as_ for as_, ae in arrays.get(uid, [])))
    m = np.array(m, bool)
    return h[~m].copy(), h[m].copy()


def classify(h, species_of):
    out = []
    for host, tacc in zip(h["host_with_spacer"], h["target_accession"]):
        if host == tacc:
            out.append("self")
        elif species_of.get(host) and species_of.get(tacc):
            out.append("cross_genome_same_species" if species_of[host] == species_of[tacc] else "cross_species")
        else:
            out.append("cross_genome_unknown")
    h = h.copy()
    h["targeting"] = out
    return h


def summarize(h, key, sizes=None):
    """Distinct spacers / hosts per target (family or island), by targeting class, normalised by copy number."""
    rows = []
    for k, g in h.groupby(key):
        r = {key: k, "n_distinct_spacers": g["spacer"].nunique(), "n_distinct_host_genomes": g["host_with_spacer"].nunique(),
             "n_spacer_island_pairs": len(g), "n_target_islands": g["target_island_uid"].nunique(),
             "n_target_genomes": g["target_accession"].nunique()}
        for c in CLASSES:
            gc = g[g["targeting"] == c]
            r["n_spacers_%s" % c] = gc["spacer"].nunique()
            r["n_hosts_%s" % c] = gc["host_with_spacer"].nunique()
        if sizes is not None:
            size, ngen = sizes.get(k, (np.nan, np.nan))
            r.update({"family_size": size, "family_n_genomes": ngen,
                      "frac_copies_targeted": r["n_target_islands"] / size if size else np.nan,
                      "spacer_island_pairs_per_copy": len(g) / size if size else np.nan})
        rows.append(r)
    out = pd.DataFrame(rows)
    return out.sort_values(["n_distinct_spacers", key], ascending=[False, True]).reset_index(drop=True) if len(out) else out


def figures(summ, key, outdir):
    if summ.empty:
        return
    top = summ.head(15)
    x = np.arange(len(top))
    fig, ax = plt.subplots(figsize=(max(5, 0.5 * len(top) + 2), 3.9))
    bottom = np.zeros(len(top))
    for c, col, lab in (("self", COL["grey"], "self"), ("cross_genome_same_species", COL["blue"], "other genome, same species"),
                        ("cross_species", COL["red"], "other species"), ("cross_genome_unknown", COL["purple"],
                                                                         "other genome, species unknown")):
        v = top["n_spacers_%s" % c].values
        ax.bar(x, v, bottom=bottom, color=col, label=lab)
        bottom += v
    ax.set_xticks(x); ax.set_xticklabels(top[key].astype(str), rotation=60, ha="right", fontsize=7)
    ax.set_ylabel("distinct spacers (a spacer can match several classes)")
    ax.set_title("CRISPR spacers matching island %s" % ("families" if key == "family_id" else "sequences"))
    ax.legend(fontsize=7)
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting.svg"), bbox_inches="tight")
    plt.close(fig)
    if len(summ) < 2:
        return
    xs = summ["n_distinct_host_genomes"].values.astype(float)
    ys = summ["n_distinct_spacers"].values.astype(float)
    size = summ["family_size"].values.astype(float) if "family_size" in summ.columns else summ["n_target_islands"].values.astype(float)
    tot = np.maximum(1, summ[["n_spacers_%s" % c for c in CLASSES]].sum(axis=1).values)
    cross = summ["n_spacers_cross_species"].values / tot
    fig, ax = plt.subplots(figsize=(6.4, 4.5))
    sc = ax.scatter(xs, ys, s=30 + 470 * size / max(size.max(), 1), c=cross, cmap="coolwarm", vmin=0, vmax=1,
                    alpha=0.8, edgecolor=COL["dark"], linewidth=0.5)
    ax.set_yscale("log")
    for r, xi, yi in list(zip(summ[key], xs, ys))[:6]:
        ax.annotate(str(r), (xi, yi), fontsize=6.5, ha="center", va="center")
    cb = fig.colorbar(sc, ax=ax); cb.set_label("fraction of spacers from another species")
    ax.set_xlabel("distinct host genomes with a matching spacer"); ax.set_ylabel("distinct matching spacers (log)")
    ax.set_title("CRISPR spacer matches per %s\n(bubble size = %s)" % (
        "island family" if key == "family_id" else "island",
        "family copies" if "family_size" in summ.columns else "islands"))
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting_bubble.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "cmp_crispr_targeting_bubble.svg"), bbox_inches="tight")
    plt.close(fig)


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    for f in OUTPUTS:
        p = os.path.join(args.outdir, f)
        if os.path.exists(p):
            os.remove(p)
    if args.island_families:
        print("WARNING: --island-families is deprecated; use --families", file=sys.stderr)
        if not args.families:
            args.families = args.island_families
    if args.max_mismatch is not None:
        print("WARNING: --max-mismatch is deprecated (it counted aligned mismatches only); its value is used as "
              "--max-differences, which also counts gaps and unaligned spacer ends", file=sys.stderr)
        if args.max_differences is None:
            args.max_differences = args.max_mismatch
    max_diff = 2 if args.max_differences is None else args.max_differences
    raw = read_blast(args.blast)
    print(f"BLAST HSPs: {len(raw)} ({raw['spacer'].nunique() if len(raw) else 0} spacers)", file=sys.stderr)
    fam_of, sizes = None, None
    if args.families:
        import cluster_islands as ci
        fams = ci.read_island_families(args.families)
        fam_of = dict(zip(fams["island_uid"], fams["family_id"]))
        g = fams.groupby("family_id")
        sizes = {k: (len(v), v["accession"].nunique()) for k, v in g}
    arrays = read_arrays(args.island_arrays) if args.island_arrays else {}
    if not args.island_arrays:
        print("NOTE: no --island-arrays: matches to CRISPR arrays carried by islands are not masked (CS-17)",
              file=sys.stderr)
    species_of = {}
    genomes = sorted(set(raw["host_with_spacer"]) | set(raw["target_accession"])) if len(raw) else []
    if args.metadata:
        meta, rep = mio.load_metadata(args.metadata, universe=genomes, required=(args.species_col,),
                                      allow_missing=args.allow_missing_metadata,
                                      report_path=os.path.join(args.outdir, "metadata_join_report.tsv"))
        species_of = {a: s for a, s in zip(meta["accession"], meta[args.species_col]) if s}

    def process(md):
        h = filter_hits(raw, md, args.allow_gaps, args.min_pident, args.min_cov)
        h = collapse_hsps(h)
        h, masked = mask_arrays(h, arrays)
        return h, masked

    sens = []
    for md in sorted({0, 1, 2, max_diff}):
        h, _m = process(md)
        sens.append({"max_differences": md, "allow_gaps": args.allow_gaps, "n_spacer_island_pairs": len(h),
                     "n_distinct_spacers": h["spacer"].nunique(), "n_target_islands": h["target_island_uid"].nunique(),
                     "n_host_genomes": h["host_with_spacer"].nunique(),
                     "n_families": h["target_island_uid"].map(fam_of).nunique() if fam_of is not None else np.nan,
                     "used": "yes" if md == max_diff else "no"})
    hits, masked = process(max_diff)
    hits = classify(hits, species_of)
    if fam_of is not None:
        hits["family_id"] = hits["target_island_uid"].map(fam_of)
        un = hits[hits["family_id"].isna()]
        if len(un):
            u = un[["target_island_uid", "target_accession", "target_island"]].drop_duplicates()
            mio.write_tsv_atomic(u, os.path.join(args.outdir, "crispr_unmapped_targets.tsv"))
            raise ValueError(f"{len(u)} matched island(s) are not in the families table {args.families} "
                             f"(e.g. {list(u['target_island_uid'][:3])}); the families and sequences are from "
                             "different runs. Listed in crispr_unmapped_targets.tsv")
    else:
        hits["family_id"] = ""
    hits = hits[HIT_COLS].sort_values(["spacer", "target_island_uid"]).reset_index(drop=True)
    mio.write_tsv_atomic(hits, os.path.join(args.outdir, "crispr_spacer_island_hits.tsv"))
    mio.write_tsv_atomic(masked, os.path.join(args.outdir, "crispr_masked_array_hits.tsv"))
    mio.write_tsv_atomic(pd.DataFrame(sens), os.path.join(args.outdir, "crispr_sensitivity.tsv"))
    by_isl = summarize(hits, "target_island_uid")
    mio.write_tsv_atomic(by_isl, os.path.join(args.outdir, "crispr_targeting_by_island.tsv"))
    key = "family_id" if fam_of is not None else "target_island_uid"
    summ = summarize(hits, key, sizes) if fam_of is not None else by_isl
    mio.write_tsv_atomic(summ, os.path.join(args.outdir, "crispr_targeting_summary.tsv"))
    n_hsp = len(filter_hits(raw, max_diff, args.allow_gaps, args.min_pident, args.min_cov))
    print("kept: %d spacer-island pairs (%d HSPs passing <= %d differences%s), %d distinct spacers, %d islands, "
          "%d masked array matches; summary by %s: %d rows"
          % (len(hits), n_hsp, max_diff, "" if args.allow_gaps else ", ungapped", hits["spacer"].nunique(),
             hits["target_island_uid"].nunique(), len(masked), key, len(summ)), file=sys.stderr)
    figures(summ, key, args.outdir)
    print("done. -> %s" % args.outdir)
    return 0


def selftest():
    import tempfile
    rows = [
        "SP::GB::1\tGA__isl1\t100.0\t32\t0\t0\t32\t1\t32\t10\t41\t60",      # exact, other genome
        "SP::GB::1\tGA__isl1\t100.0\t32\t0\t0\t32\t1\t32\t500\t531\t60",    # repeat HSP of the same pair
        "SP::GA::2\tGA__isl1\t100.0\t30\t0\t0\t30\t1\t30\t5\t34\t58",       # self
        "SP::GC::1\tGA__isl1\t96.9\t32\t1\t0\t32\t1\t32\t1\t32\t55",        # 1 mismatch, other species
        "SP::GC::2\tGA__isl1\t100.0\t29\t0\t0\t35\t4\t32\t1\t29\t50",       # 6 unaligned positions -> 6 differences
        "SP::GB::3\tGA__isl1\t94.3\t35\t1\t1\t35\t1\t34\t1\t35\t50",        # gapped -> rejected
    ]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as tf:
        tf.write("\n".join(rows) + "\n")
        bpath = tf.name
    raw = read_blast(bpath)
    os.remove(bpath)
    assert list(raw["n_differences"]) == [0, 0, 0, 1, 6, 3], list(raw["n_differences"])
    h = collapse_hsps(filter_hits(raw, 2))
    assert len(h) == 3 and int(h.loc[h.spacer == "SP::GB::1", "n_hsps"].iloc[0]) == 2, h
    h = classify(h, {"GA": "sp1", "GB": "sp1", "GC": "sp2"})
    tg = dict(zip(h["spacer"], h["targeting"]))
    assert tg == {"SP::GA::2": "self", "SP::GB::1": "cross_genome_same_species", "SP::GC::1": "cross_species"}, tg
    s = summarize(h.assign(family_id="fam_1"), "family_id", {"fam_1": (4, 3)})
    assert s.loc[0, "n_distinct_spacers"] == 3 and s.loc[0, "frac_copies_targeted"] == 0.25, s
    kept, masked = mask_arrays(h, {"GA__isl1": [(1, 40)]})
    assert len(kept) == 0 and len(masked) == 3
    print("SELFTEST PASS (full-spacer differences; HSPs collapsed; gaps rejected; self/same/cross classes; masking)")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast", help="spacer-vs-island BLAST table (see above)")
    ap.add_argument("--families", default="", help="island_families.tsv (cluster_islands.py)")
    ap.add_argument("--island-families", default="", help=argparse.SUPPRESS)
    ap.add_argument("--metadata", default="")
    ap.add_argument("--species-col", default="species")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--island-arrays", default="", help="minced GFF of CRISPR arrays in the island sequences")
    ap.add_argument("--outdir", default="results/compare/crispr")
    ap.add_argument("--max-differences", type=int, default=None,
                    help="max differences over the whole spacer (mismatches + gaps + unaligned ends) [2]")
    ap.add_argument("--allow-gaps", action="store_true", help="accept gapped alignments (default: ungapped only)")
    ap.add_argument("--min-pident", type=float, default=0.0)
    ap.add_argument("--min-cov", type=float, default=0.0, help="min (qend-qstart+1)/qlen")
    ap.add_argument("--max-mismatch", type=int, default=None, help=argparse.SUPPRESS)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.blast:
        ap.error("--blast required (or --selftest)")
    return run(args)


def _run():
    try:
        mstatus.run_main(main)
    except (ValueError, RuntimeError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
