#!/usr/bin/env python3
"""
adaptive_cargo.py
=================

Screen island cargo for gene classes that matter for methanogen niche adaptation and
defense, then test whether any are enriched at particular sites (or in either species).
This goes beyond the broad keyword categories in collect_islands.py by using a focused,
named panel and a per-group enrichment test.

Panel (substring match on the gene product/annotation text, case-insensitive):
  restriction_modification, crispr_cas, anti_crispr, toxin_antitoxin, heavy_metal_resistance,
  arsenic_resistance, nitrogen_fixation, methyltransferase_methanogenesis, hydrogenase,
  cobalamin_corrinoid, transporter, sulfur_metabolism

Inputs:  --genes island_genes.tsv (from collect_islands.py),  --metadata accession,species,location
Outputs (--outdir): adaptive_cargo_genes.tsv (gene -> categories), adaptive_cargo_counts.tsv
  (islands per category x group), adaptive_cargo_enrichment.tsv (Fisher + BH-FDR per
  category x group), cmp_adaptive_cargo_by_location/species.{png,svg}.

Caveat: keyword annotation is a screen, not a curated call; pair with annotate_cargo.sh
(DefenseFinder/AMRFinder) for publication-grade defense/resistance claims. Methyltransferase
hits are split toward methanogenesis terms but remain approximate.

Self-test:  python3 adaptive_cargo.py --selftest
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from scipy import stats as ss
except Exception:
    ss = None

PANEL = {
    "restriction_modification": ["restriction endonuclease", "restriction-modification",
                                 "restriction modification", "type i restriction", "hsdr", "hsdm",
                                 "hsds", "dna methylase", "n6-adenine", "dna methyltransferase"],
    "crispr_cas": ["crispr", "cas protein", "cas1", "cas2", "cas3", "cas9", "cas10", "csm", "cmr",
                   "argonaute"],
    "anti_crispr": ["anti-crispr", "anti crispr", "acr"],
    "toxin_antitoxin": ["toxin-antitoxin", "antitoxin", "addiction module", "vapc", "relbe",
                        "hicab", "mazef"],
    "heavy_metal_resistance": ["heavy metal", "mercuric", "mera", "merr", "cadmium", "cada",
                               "copper resistance", "copa", "cop operon", "czc", "cobalt-zinc-cadmium",
                               "nickel resistance", "lead"],
    "arsenic_resistance": ["arsenic", "arsenate", "arsenite", "arsr", "arsb", "arsc", "arsa", "acr3"],
    "nitrogen_fixation": ["nitrogenase", "nitrogen fixation", "nifh", "nifd", "nifk", "nife"],
    "methyltransferase_methanogenesis": ["methylamine methyltransferase", "trimethylamine",
                                         "monomethylamine", "dimethylamine", "methanol",
                                         "methyl-coenzyme", "mtaa", "mtab", "mtbb", "mtmb",
                                         "corrinoid methyltransferase"],
    "hydrogenase": ["hydrogenase", "hydrogenase maturation", "hyp ", "ech "],
    "cobalamin_corrinoid": ["cobalamin", "corrinoid", "cobalt", "b12", "cob(", "cbi"],
    "transporter": ["abc transporter", "permease", "transporter", "efflux"],
    "sulfur_metabolism": ["sulfite", "sulfate", "sulfur", "thiosulfate", "dsr", "apr "],
}


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 300, "savefig.bbox": "tight"})


def bh_fdr(p):
    import numpy as np
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


def tag_gene(text):
    t = (text or "").lower()
    return [cat for cat, kws in PANEL.items() if any(k in t for k in kws)]


def text_col(fields):
    for c in ("product", "annotation", "annotation_description", "function", "functional_tags", "gene_product"):
        if c in fields:
            return c
    return None


def run(args):
    set_style()
    os.makedirs(args.outdir, exist_ok=True)
    with open(args.genes, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = list(rd)
        fields = rd.fieldnames or []
    tc = text_col(fields)
    if tc is None:
        sys.exit("island_genes.tsv has no product/annotation text column; got %s" % fields)
    acc_c = "accession" if "accession" in fields else fields[0]
    isl_c = "island_id" if "island_id" in fields else None

    meta = {}
    with open(args.metadata, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = r.get("accession") or (list(r.values())[0] if r else None)
            if acc:
                meta[acc] = r

    # tag genes; collect per (island) category presence
    out_genes = []
    island_cats = {}                       # (acc, island) -> set(cats)
    for r in rows:
        cats = tag_gene(r.get(tc, ""))
        if not cats:
            continue
        acc = r.get(acc_c, "")
        isl = r.get(isl_c, "") if isl_c else ""
        for c in cats:
            out_genes.append({"accession": acc, "island_id": isl, "category": c,
                              "product": r.get(tc, "")})
        island_cats.setdefault((acc, isl), set()).update(cats)
    with open(os.path.join(args.outdir, "adaptive_cargo_genes.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "island_id", "category", "product"], delimiter="\t")
        w.writeheader()
        for g in out_genes:
            w.writerow(g)
    print("adaptive cargo genes tagged: %d  islands with adaptive cargo: %d"
          % (len(out_genes), len(island_cats)))

    cats_all = [c for c in PANEL if any(c in s for s in island_cats.values())]
    # counts + enrichment by group
    for factor in ("location", "species"):
        if not any(factor in m for m in meta.values()):
            continue
        groups = sorted({meta[a].get(factor) for (a, _i) in island_cats if a in meta and meta[a].get(factor)})
        if len(groups) < 2:
            continue
        # island-level table: per island its group + categories
        per = [(meta[a].get(factor), cs) for (a, _i), cs in island_cats.items() if a in meta and meta[a].get(factor)]
        # counts matrix cat x group
        import numpy as np
        cnt = {c: {g: 0 for g in groups} for c in cats_all}
        gtot = {g: 0 for g in groups}
        for g, cs in per:
            gtot[g] += 1
            for c in cs:
                if c in cnt:
                    cnt[c][g] += 1
        with open(os.path.join(args.outdir, "adaptive_cargo_counts_%s.tsv" % factor), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["category"] + groups + ["total_islands_per_group->"] + [gtot[g] for g in groups])
            for c in cats_all:
                w.writerow([c] + [cnt[c][g] for g in groups])
        # enrichment: per (category, group) island-carries-cat vs not, group vs rest
        rows_e, pv = [], []
        if ss is not None:
            for c in cats_all:
                tot_c = sum(cnt[c][g] for g in groups)
                for g in groups:
                    a = cnt[c][g]; b = gtot[g] - a
                    cc = tot_c - a; dd = (sum(gtot.values()) - gtot[g]) - cc
                    try:
                        orr, p = ss.fisher_exact([[a, b], [cc, dd]])
                    except Exception:
                        orr, p = float("nan"), float("nan")
                    rows_e.append({"factor": factor, "category": c, "group": g,
                                   "islands_with_cat": a, "islands_in_group": gtot[g],
                                   "odds_ratio": round(orr, 3) if orr == orr else "", "p": p})
                    pv.append(p)
            q = bh_fdr([x for x in pv if x == x])
            qi = 0
            for r in rows_e:
                if r["p"] == r["p"]:
                    r["q_BH"] = q[qi]; qi += 1
            with open(os.path.join(args.outdir, "adaptive_cargo_enrichment_%s.tsv" % factor), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=["factor", "category", "group", "islands_with_cat",
                                                   "islands_in_group", "odds_ratio", "p", "q_BH"],
                                   delimiter="\t", extrasaction="ignore")
                w.writeheader()
                for r in rows_e:
                    w.writerow(r)
            print("  stats: adaptive_cargo_enrichment_%s" % factor)
        # heatmap (proportion of islands per group carrying each category)
        if cats_all:
            M = np.array([[cnt[c][g] / gtot[g] if gtot[g] else 0 for g in groups] for c in cats_all])
            fig, ax = plt.subplots(figsize=(1.1 * len(groups) + 2.5, 0.35 * len(cats_all) + 1.5))
            im = ax.imshow(M, aspect="auto", cmap="magma", vmin=0)
            ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups, rotation=20, ha="right")
            ax.set_yticks(range(len(cats_all))); ax.set_yticklabels(cats_all, fontsize=7)
            for i in range(len(cats_all)):
                for j in range(len(groups)):
                    ax.text(j, i, "%.2f" % M[i, j], ha="center", va="center", fontsize=6,
                            color="white" if M[i, j] < M.max() * 0.6 else "black")
            fig.colorbar(im, ax=ax, label="fraction of islands")
            ax.set_title("Adaptive cargo by %s (island fraction)" % factor)
            fig.savefig(os.path.join(args.outdir, "cmp_adaptive_cargo_by_%s.png" % factor), dpi=300, bbox_inches="tight")
            fig.savefig(os.path.join(args.outdir, "cmp_adaptive_cargo_by_%s.svg" % factor), bbox_inches="tight")
            plt.close(fig)
            print("  fig: cmp_adaptive_cargo_by_%s" % factor)
    print("done. -> %s" % args.outdir)
    return 0


def selftest():
    assert "restriction_modification" in tag_gene("Type I restriction endonuclease HsdR")
    assert "arsenic_resistance" in tag_gene("arsenate reductase ArsC")
    assert "nitrogen_fixation" in tag_gene("nitrogenase iron protein NifH")
    assert "anti_crispr" in tag_gene("anti-CRISPR protein AcrIIA")
    assert tag_gene("hypothetical protein") == []
    assert "methyltransferase_methanogenesis" in tag_gene("trimethylamine methyltransferase MttB")
    print("SELFTEST PASS (panel tagging)")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", help="island_genes.tsv from collect_islands.py")
    ap.add_argument("--metadata")
    ap.add_argument("--outdir", default="results/compare/adaptive_cargo")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.genes or not args.metadata:
        ap.error("--genes and --metadata required (or --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
