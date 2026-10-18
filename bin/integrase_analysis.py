#!/usr/bin/env python3
"""
integrase_analysis.py

Uniform, geNomad-annotation-based detection of site-specific INTEGRASES (the recombinases that
mediate integration), for an apples-to-apples comparison between two sequence sets — e.g. the
plasmid-classified islands and the 799 reference archaeal plasmids. Reports the PROPORTION
carrying >=1 integrase and the DIVERSITY (tyrosine vs serine recombinase families, integrases per
element).

IMPORTANT context: the islands' `has_integrase` flag came from TIGER/Islander (every island is
integrase-flanked by construction) and was NOT a geNomad plasmid criterion. To compare islands to
free plasmids fairly, this script instead counts integrases the SAME way in both sets — from
geNomad's per-gene annotation (`*_genes.tsv`, the `annotation_description` field).

Integrase definition (inspectable below): tyrosine recombinases (phage integrase / XerC / XerD /
integron integrase / site-specific integrase) and serine recombinases (DNA invertase / resolvase /
site-specific DNA recombinase). EXCLUDED: transposases (DDE, selfish), Holliday-junction resolvases
(DNA repair), RecA/RadA (general recombination), relaxases (MOB), and metabolic look-alikes
(alkaline/neutral invertase, mitochondrial/RNA-splicing resolvases).

Two modes:
  (1) detect:   --genes geNomad_genes.tsv  [--seq-map island_seq_map.tsv] [--class cls.tsv
                --class-filter mge_class==plasmid]  --set-name NAME  --outdir DIR
                -> per_element_integrase.tsv + integrase_summary.tsv + single-set figures
  (2) compare:  --compare A_per_element.tsv B_per_element.tsv --labels "islands" "plasmids" --outdir DIR
                -> fig_int_compare_* (proportion + family composition + integrases/element)

Reference plasmids have no annotation on disk; produce it with:
  genomad annotate representative_plasmids.fasta genomad_out $GENOMAD_DB
  python3 integrase_analysis.py --genes genomad_out/representative_plasmids_annotate/representative_plasmids_genes.tsv \
        --set-name "reference plasmids" --outdir integrase/plasmids
(then --compare the two per_element tables). Self-test: python3 integrase_analysis.py --selftest
"""
import argparse, os, re, sys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
})
COL = {"island": "#D55E00", "plasmid": "#0072B2", "tyr": "#0072B2", "ser": "#E69F00",
       "both": "#009E73", "none": "#BBBBBB", "dark": "#222222", "grey": "#999999"}

TYROSINE = re.compile(r"tyrosine recombinase|\bxerc\b|\bxerd\b|phage[ _]integrase|integron integrase|"
                      r"site-specific integrase|integrase[- ]resolvase|\bint[a-z]?\b.*integrase", re.I)
SERINE = re.compile(r"dna invertase|invertase pin|serine recombinase|site-specific dna recombinase|"
                    r"\bresolvase, ?n[- ]?term|\bresolvase domain", re.I)
EXCLUDE = re.compile(r"holliday|transpos|\breca\b|\brada\b|relaxase|alkaline|neutral invertase|"
                     r"mitochondri|rna splicing|ydc2|\bmrs1\b|endonuclease|sucrose", re.I)


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0, c - h), min(1, c + h)


def classify_gene(desc):
    d = str(desc)
    if EXCLUDE.search(d):
        return None
    if TYROSINE.search(d):
        return "tyrosine"
    if SERINE.search(d):
        return "serine"
    return None


def detect(genes_path, seq_map, class_path, class_filter, set_name, outdir):
    os.makedirs(outdir, exist_ok=True)
    g = pd.read_csv(genes_path, sep="\t", dtype=str, keep_default_na=False)
    dcol = "annotation_description" if "annotation_description" in g.columns else g.columns[-1]
    g["contig"] = g["gene"].str.replace(r"_\d+$", "", regex=True)
    g["int_type"] = g[dcol].map(classify_gene)
    # element universe
    if seq_map and os.path.exists(seq_map):
        sm = pd.read_csv(seq_map, sep="\t", dtype=str, keep_default_na=False)
        m = sm.set_index("new_id")
        g["element"] = g["contig"].map(m["accession"]) + "||" + g["contig"].map(m["island_id"])
        universe = set((sm["accession"] + "||" + sm["island_id"]).tolist())
    else:
        g["element"] = g["contig"]
        universe = set(g["contig"].unique())
    if class_path and os.path.exists(class_path) and class_filter:
        cls = pd.read_csv(class_path, sep="\t", dtype=str, keep_default_na=False)
        col, val = class_filter.split("==")
        cls["element"] = cls["accession"] + "||" + cls["island_id"]
        universe = set(cls.loc[cls[col] == val, "element"])
        g = g[g["element"].isin(universe)]
    ig = g[g["int_type"].notna()].copy()
    per = ig.groupby("element").agg(n_integrase=("int_type", "size"),
                                    n_tyrosine=("int_type", lambda s: (s == "tyrosine").sum()),
                                    n_serine=("int_type", lambda s: (s == "serine").sum()))
    per = per.reindex(sorted(universe)).fillna(0).astype(int)
    fam = ig.groupby("element")[dcol].apply(lambda s: ";".join(sorted(set(s)))).reindex(per.index).fillna("")
    per["families"] = fam
    per["set"] = set_name
    per.reset_index().rename(columns={"index": "element"}).to_csv(
        os.path.join(outdir, "per_element_integrase.tsv"), sep="\t", index=False)
    n = len(per); k = int((per.n_integrase > 0).sum())
    p, lo, hi = wilson(k, n)
    summ = dict(set=set_name, n_elements=n, n_with_integrase=k, pct_with_integrase=round(100 * p, 1),
                ci_lo=round(100 * lo, 1), ci_hi=round(100 * hi, 1),
                pct_tyrosine=round(100 * (per.n_tyrosine > 0).mean(), 1),
                pct_serine=round(100 * (per.n_serine > 0).mean(), 1),
                pct_both=round(100 * ((per.n_tyrosine > 0) & (per.n_serine > 0)).mean(), 1),
                mean_integrases_when_present=round(per.loc[per.n_integrase > 0, "n_integrase"].mean(), 2)
                if k else 0)
    pd.DataFrame([summ]).to_csv(os.path.join(outdir, "integrase_summary.tsv"), sep="\t", index=False)
    # single-set family-diversity figure
    fc = ig[dcol].value_counts().head(12)
    if len(fc):
        fig, ax = plt.subplots(figsize=(7.2, max(2.4, 0.34 * len(fc) + 1)))
        cols = [COL["tyr"] if classify_gene(x) == "tyrosine" else COL["ser"] for x in fc.index]
        ax.barh(np.arange(len(fc))[::-1], fc.values, color=cols, edgecolor=COL["dark"], linewidth=0.4)
        ax.set_yticks(np.arange(len(fc))[::-1]); ax.set_yticklabels(fc.index, fontsize=7)
        ax.set_xlabel("integrase genes")
        ax.set_title(f"Integrase families in {set_name} (geNomad annotation)")
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(facecolor=COL["tyr"], label="tyrosine recombinase"),
                           Patch(facecolor=COL["ser"], label="serine recombinase")], fontsize=7, frameon=False)
        save(fig, outdir, "fig_int_families")
    print(f"== integrase detection: {set_name} ==")
    print(pd.Series(summ).to_string())
    print(f"-> {outdir}/per_element_integrase.tsv + integrase_summary.tsv")
    return per, summ


def compare(a_path, b_path, labels, outdir):
    os.makedirs(outdir, exist_ok=True)
    A = pd.read_csv(a_path, sep="\t", dtype=str, keep_default_na=False)
    B = pd.read_csv(b_path, sep="\t", dtype=str, keep_default_na=False)
    for df in (A, B):
        for c in ["n_integrase", "n_tyrosine", "n_serine"]:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0)
    sets = [(labels[0], A), (labels[1], B)]
    # fig 1: proportion carrying an integrase
    fig, ax = plt.subplots(figsize=(4.8, 4.0))
    xs = np.arange(2); ps = []; los = []; his = []; ns = []
    for i, (lab, df) in enumerate(sets):
        n = len(df); k = int((df.n_integrase > 0).sum()); p, lo, hi = wilson(k, n)
        ps.append(100 * p); los.append(100 * lo); his.append(100 * hi); ns.append(n)
    ax.bar(xs, ps, color=[COL["island"], COL["plasmid"]], edgecolor=COL["dark"], linewidth=0.4, width=0.6)
    ax.errorbar(xs, ps, yerr=[np.array(ps) - los, np.array(his) - ps], fmt="none", ecolor=COL["dark"], capsize=3)
    for x, p, n in zip(xs, ps, ns):
        ax.text(x, p, f" {p:.0f}%\n(n={n})", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(xs); ax.set_xticklabels([f"{l}" for l, _ in sets])
    ax.set_ylabel("% carrying a geNomad-annotated integrase"); ax.set_ylim(0, max(his) * 1.25 if his else 100)
    ax.set_title("Site-specific integrase carriage")
    save(fig, outdir, "fig_int_compare_proportion")
    # fig 2: family composition (tyrosine / serine / both / none)
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    cats = ["tyrosine only", "serine only", "both", "none"]
    cc = [COL["tyr"], COL["ser"], COL["both"], COL["none"]]
    for i, (lab, df) in enumerate(sets):
        n = len(df)
        t = (df.n_tyrosine > 0) & (df.n_serine == 0)
        s = (df.n_serine > 0) & (df.n_tyrosine == 0)
        b = (df.n_tyrosine > 0) & (df.n_serine > 0)
        no = df.n_integrase == 0
        vals = [100 * t.mean(), 100 * s.mean(), 100 * b.mean(), 100 * no.mean()]
        left = 0
        for v, c in zip(vals, cc):
            ax.barh(i, v, left=left, color=c, edgecolor="white", linewidth=0.6)
            left += v
    ax.set_yticks([0, 1]); ax.set_yticklabels([l for l, _ in sets])
    ax.set_xlabel("% of elements"); ax.set_xlim(0, 100)
    ax.set_title("Integrase family composition")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=c, label=k) for k, c in zip(cats, cc)],
              fontsize=7, frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    save(fig, outdir, "fig_int_compare_families")
    rows = []
    for lab, df in sets:
        n = len(df); k = int((df.n_integrase > 0).sum()); p, lo, hi = wilson(k, n)
        rows.append(dict(set=lab, n=n, pct_integrase=round(100 * p, 1), ci=f"{100*lo:.1f}-{100*hi:.1f}",
                         pct_tyrosine=round(100 * (df.n_tyrosine > 0).mean(), 1),
                         pct_serine=round(100 * (df.n_serine > 0).mean(), 1)))
    out = pd.DataFrame(rows); out.to_csv(os.path.join(outdir, "integrase_comparison.tsv"), sep="\t", index=False)
    print("== integrase comparison =="); print(out.to_string(index=False))
    print(f"-> {outdir}/fig_int_compare_* + integrase_comparison.tsv")
    return out


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    assert classify_gene("tyrosine recombinase XerD") == "tyrosine"
    assert classify_gene("Site-specific DNA recombinase related to the DNA invertase Pin") == "serine"
    assert classify_gene("Alkaline and neutral invertase") is None        # metabolic excluded
    assert classify_gene("Holliday junction resolvase, archaeal type") is None
    assert classify_gene("Transposase IS66 family") is None
    assert classify_gene("hypothetical protein") is None
    # tiny genes table: 2 plasmids; p1 has XerD, p2 has none
    g = pd.DataFrame({"gene": ["p1_1", "p1_2", "p2_1"],
                      "annotation_description": ["tyrosine recombinase XerD", "hypothetical protein", "Transposase"]})
    gp = os.path.join(d, "g.tsv"); g.to_csv(gp, sep="\t", index=False)
    per, summ = detect(gp, None, None, None, "test", os.path.join(d, "out"))
    assert summ["n_elements"] == 2 and summ["n_with_integrase"] == 1
    assert per.loc["p1", "n_tyrosine"] == 1 and per.loc["p2", "n_integrase"] == 0
    # compare
    a = os.path.join(d, "out", "per_element_integrase.tsv")
    compare(a, a, ["x", "y"], os.path.join(d, "cmp"))
    assert os.path.exists(os.path.join(d, "cmp", "fig_int_compare_proportion.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", help="geNomad *_genes.tsv")
    ap.add_argument("--seq-map", default="", help="island_seq_map.tsv (new_id,accession,island_id) for islands")
    ap.add_argument("--class", dest="cls", default="", help="island_mge_classification.tsv (to restrict the element universe)")
    ap.add_argument("--class-filter", default="", help="e.g. mge_class==plasmid")
    ap.add_argument("--set-name", default="set")
    ap.add_argument("--compare", nargs=2, help="two per_element_integrase.tsv tables to compare")
    ap.add_argument("--labels", nargs=2, default=["islands", "reference plasmids"])
    ap.add_argument("--outdir", default="island_analysis/integrase")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.compare:
        compare(a.compare[0], a.compare[1], a.labels, a.outdir)
    elif a.genes:
        detect(a.genes, a.seq_map or None, a.cls or None, a.class_filter or None, a.set_name, a.outdir)
    else:
        sys.exit("Provide --genes (detect) or --compare A B (compare), or --selftest.")
