#!/usr/bin/env python3
"""
island_replication_arcogs.py
============================

Which DNA-replication arCOGs occur on the genomic islands, and in which island
type (mge_class) are they present / enriched relative to the other island types?

The 65 replication arCOGs are defined in arcog_replication.tsv (subsystem, tier
[core / associated / plasmid-viral], category, gene, annotation). Their profile
HMMs live in the pressed arCOG database (arCOGs_combined.h3m). This script:

  1. reuses the pipeline's OWN island ORFs — for each island it pulls the protein
     sequences of its genes (island_genes.tsv -> gene_id) from the per-genome
     Prokka proteome (per_genome/<genome>/protein/protein.faa), so the gene set is
     identical to the cargo analysis (no re-prediction);
  2. searches the 65 replication HMMs against those island proteins with pyhmmer
     (hmmsearch), accepting a hit at E <= --evalue AND HMM coverage >= --cov
     (the lib_annot acceptance rule);
  3. assigns each hit to its island and the island's mge_class;
  4. reports, per arCOG, the prevalence in each island class and a per-class
     enrichment (2x2 Fisher exact of carrying-island counts, class vs the rest,
     BH-FDR across all arCOG x class tests);
  5. draws rich figures labelled with the human-readable SUBSYSTEM description
     (never the bare arCOG accession).

Inputs
------
  --island-calls   island_calls.tsv (needs mge_class; run classify --update-calls first)
  --island-genes   island_genes.tsv (island -> gene_id, from collect_islands.py)
  --outbase        per_genome dir (for <genome>/protein/protein.faa)
  --hmm-db         pressed arCOG HMM db (arCOGs_combined.h3m)
  --arcog-table    arcog_replication.tsv (the 65 replication arCOGs)

Outputs (--outdir)
------------------
  replication_arcog_hits.tsv          one row per accepted protein hit
  replication_arcog_presence.tsv      per arCOG: prevalence per island class
  replication_arcog_class_enrichment.tsv  per (arCOG x class): Fisher OR, p, q
  repl_01_arcog_class_heatmap.{png,svg}   prevalence by class (subsystem-labelled)
  repl_02_enrichment_bubble.{png,svg}     per-class enrichment (size=prevalence, colour=log2 OR)
  repl_03_island_carriage.{png,svg}       which islands carry which arCOGs (+ class strip)
  repl_04_tier_by_class.{png,svg}         replication-tier composition by island class

Self-test:  python3 island_replication_arcogs.py --selftest
"""
import argparse
import collections
import csv
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import plot_extras as px
except Exception:
    px = None
try:
    from scipy import stats as _ss
except Exception:
    _ss = None

CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "plasmid", "other"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733",
             "plasmid": "#4477AA", "other": "#BBBBBB", "island": "#4477AA"}
TIER_ORDER = ["core", "associated", "plasmid/viral"]
TIER_COL = {"core": "#33682d", "associated": "#4477AA", "plasmid/viral": "#CC6677"}
GREY = "#BBBBBB"; DARK = "#333333"


def _s(x):
    return x.decode() if isinstance(x, (bytes, bytearray)) else (x or "")


def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": DARK, "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, name + ".svg"), bbox_inches="tight")
    plt.close(fig)
    print("  fig: %s" % name)


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def fisher(a, b, c, d):
    """Return (odds_ratio, p). p is the exact Fisher p when scipy is present (else NaN).
    The OR uses a Haldane-Anscombe (+0.5) correction so it is always finite — important
    for islands where a class has zero or total carriage (avoids inf/NaN in log2-OR plots)."""
    p = np.nan
    if _ss is not None:
        try:
            _, p = _ss.fisher_exact([[a, b], [c, d]])
        except Exception:
            p = np.nan
    orr = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    return orr, p


# ----------------------------------------------------------------- inputs
def load_arcog_table(path):
    """arCOG accession -> dict(subsystem, tier, category, gene, annotation)."""
    meta = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = (r.get("arCOG") or "").strip()
            if acc:
                meta[acc] = {"subsystem": r.get("subsystem", acc), "tier": r.get("tier", ""),
                             "category": r.get("category", ""), "gene": r.get("gene", ""),
                             "annotation": r.get("annotation", "")}
    return meta


def load_island_class(island_calls):
    """(genome, island_id) -> mge_class for EVERY island (carrying or not)."""
    df = pd.read_csv(island_calls, sep="\t", dtype=str, keep_default_na=False)
    cls = {}
    for _, r in df.iterrows():
        k = (r.get("genome", ""), r.get("island_id", ""))
        c = r.get("mge_class", "") or "other"
        cls[k] = c if c else "other"
    return cls


def build_island_proteins(island_genes, outbase):
    """Reuse per-genome Prokka proteins. Returns (DigitalSequence list, pid->(genome,island_id,gene_id))."""
    from pyhmmer.easel import Alphabet, TextSequence
    alph = Alphabet.amino()
    by_genome = collections.defaultdict(dict)   # genome -> {gene_id: island_id}
    with open(island_genes, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by_genome[r["genome"]][r["gene_id"]] = r["island_id"]
    seqs, pinfo = [], {}
    for genome, want in by_genome.items():
        faa = os.path.join(outbase, genome, "protein", "protein.faa")
        if not os.path.isfile(faa):
            sys.stderr.write("  WARN: no proteome for %s (%s)\n" % (genome, faa))
            continue
        name, buf = None, []

        def flush(name, buf):
            if name and name in want:
                pid = "%s|%s|%s" % (genome, want[name], name)
                try:
                    seqs.append(TextSequence(name=pid.encode(), sequence="".join(buf)).digitize(alph))
                    pinfo[pid] = (genome, want[name], name)
                except Exception:
                    pass
        with open(faa) as fh:
            for ln in fh:
                if ln.startswith(">"):
                    flush(name, buf); name = ln[1:].split()[0]; buf = []
                else:
                    buf.append(ln.strip())
            flush(name, buf)
    return seqs, pinfo


def search(hmm_db, accs, seqs, pinfo, cls, evalue, cov, cpus):
    """hmmsearch the replication HMMs vs island proteins -> list of accepted-hit dicts."""
    import pyhmmer
    hmms, M = [], {}
    with pyhmmer.plan7.HMMFile(hmm_db) as hf:
        for h in hf:
            acc = _s(h.accession) or _s(h.name)
            if acc in accs:
                hmms.append(h); M[acc] = h.M
    rows = []
    if not hmms or not seqs:
        return rows, sorted(set(accs) - set(M))
    for h, top in zip(hmms, pyhmmer.hmmer.hmmsearch(hmms, seqs, E=evalue, cpus=cpus)):
        acc = _s(h.accession) or _s(h.name)
        for hit in top:
            if hit.evalue > evalue:
                continue
            d = hit.best_domain
            if d is None:
                continue
            c = (d.alignment.hmm_to - d.alignment.hmm_from + 1) / max(M[acc], 1)
            if c < cov:
                continue
            g, isl, gid = pinfo[_s(hit.name)]
            rows.append({"genome": g, "island_id": isl, "gene_id": gid, "mge_class": cls.get((g, isl), "other"),
                         "arCOG": acc, "evalue": hit.evalue, "coverage": round(c, 3)})
    return rows, sorted(set(accs) - set(M))


# ----------------------------------------------------------------- stats
def compute(hits_df, cls, arcmeta):
    """Return (presence_df, enrich_df). Islands universe = all islands in `cls`."""
    islands = list(cls.keys())
    cls_of = cls
    n_by_class = collections.Counter(cls.values())
    classes = [c for c in CLASS_ORDER if c in n_by_class] + \
              [c for c in sorted(n_by_class) if c not in CLASS_ORDER]
    # carriers per arcog (island-level, deduplicated)
    carr = collections.defaultdict(set)
    for _, r in hits_df.iterrows():
        carr[r["arCOG"]].add((r["genome"], r["island_id"]))
    pres_rows, enr_rows, pvals = [], [], []
    for acc, cset in carr.items():
        meta = arcmeta.get(acc, {"subsystem": acc, "tier": "", "category": ""})
        row = {"arCOG": acc, "subsystem": meta["subsystem"], "tier": meta["tier"],
               "category": meta["category"], "n_islands_carrying": len(cset)}
        for c in classes:
            in_c = [i for i in islands if cls_of[i] == c]
            a = sum(1 for i in cset if cls_of[i] == c)          # carrying & class
            n_c = len(in_c)
            row["n_" + c] = a
            row["prev_" + c] = round(a / n_c, 4) if n_c else 0.0
            b = len(cset) - a                                   # carrying & not class
            cc = n_c - a                                        # not carrying & class
            d = (len(islands) - n_c) - b                        # not carrying & not class
            orr, p = fisher(a, b, cc, d)
            enr_rows.append({"arCOG": acc, "subsystem": meta["subsystem"], "tier": meta["tier"],
                             "mge_class": c, "n_carry_in_class": a, "n_class": n_c,
                             "prevalence": row["prev_" + c],
                             "odds_ratio": orr, "p": p})
            pvals.append(p)
        pres_rows.append(row)
    enr = pd.DataFrame(enr_rows)
    if len(enr):
        valid = enr["p"].notna()
        q = np.full(len(enr), np.nan)
        if valid.any():
            q[valid.values] = bh_fdr(enr.loc[valid, "p"].values)
        enr["q_BH"] = q
    pres = pd.DataFrame(pres_rows)
    if len(pres):
        pres["__t"] = pres["tier"].map({t: i for i, t in enumerate(TIER_ORDER)}).fillna(9)
        pres = pres.sort_values(["__t", "n_islands_carrying"], ascending=[True, False]).drop(columns="__t")
    return pres, enr, classes, n_by_class


# ----------------------------------------------------------------- figures
def _ylabel_colours(ax, tiers):
    for lab, t in zip(ax.get_yticklabels(), tiers):
        lab.set_color(TIER_COL.get(t, DARK))


def fig_heatmap(pres, classes, n_by_class, outdir):
    if pres is None or pres.empty:
        return
    sub = pres["subsystem"].tolist()
    tiers = pres["tier"].tolist()
    M = np.array([[pres.iloc[i]["prev_" + c] for c in classes] for i in range(len(pres))], float)
    fig, ax = plt.subplots(figsize=(1.0 * len(classes) + 4.5, 0.46 * len(sub) + 2.2))
    im = ax.imshow(M, aspect="auto", cmap="rocket_r" if "rocket_r" in plt.colormaps() else "magma_r",
                   vmin=0, vmax=max(M.max(), 1e-9))
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(["%s\n(n=%d)" % (c, n_by_class.get(c, 0)) for c in classes], fontsize=8)
    ax.set_yticks(range(len(sub))); ax.set_yticklabels(sub, fontsize=8)
    _ylabel_colours(ax, tiers)
    for i in range(len(sub)):
        for j in range(len(classes)):
            a = int(pres.iloc[i]["n_" + classes[j]])
            if a:
                ax.text(j, i, str(a), ha="center", va="center", fontsize=7,
                        color="white" if M[i, j] > M.max() / 2 else DARK)
    cb = fig.colorbar(im, ax=ax); cb.set_label("fraction of islands carrying (prevalence)")
    ax.set_title("DNA-replication arCOGs on islands, by island type\n(cell = count; colour = within-class prevalence; label colour = tier)")
    # tier legend
    handles = [plt.Line2D([0], [0], marker="s", ls="", color=TIER_COL[t], label=t) for t in TIER_ORDER]
    ax.legend(handles=handles, title="tier", fontsize=7, title_fontsize=7,
              loc="upper left", bbox_to_anchor=(1.18, 1.0), frameon=False)
    save(fig, outdir, "repl_01_arcog_class_heatmap")


def fig_enrichment_bubble(enr, classes, outdir):
    if enr is None or enr.empty:
        return
    order = (enr.groupby("subsystem")["prevalence"].max().sort_values().index.tolist())
    yof = {s: i for i, s in enumerate(order)}
    xof = {c: i for i, c in enumerate(classes)}
    fig, ax = plt.subplots(figsize=(1.05 * len(classes) + 4, 0.46 * len(order) + 2.2))
    lor = np.log2(enr["odds_ratio"].replace(0, np.nan).astype(float))
    vlim = np.nanmax(np.abs(lor.values)) if np.isfinite(lor.values).any() else 1.0
    vlim = max(vlim, 1.0)
    for _, r in enr.iterrows():
        if r["prevalence"] <= 0:
            continue
        lo = np.log2(r["odds_ratio"]) if (r["odds_ratio"] and r["odds_ratio"] == r["odds_ratio"]) else 0.0
        sig = (r["q_BH"] == r["q_BH"]) and r["q_BH"] < 0.05
        ax.scatter(xof[r["mge_class"]], yof[r["subsystem"]],
                   s=60 + 540 * r["prevalence"],
                   c=[lo], cmap="coolwarm", vmin=-vlim, vmax=vlim,
                   edgecolor=("black" if sig else "#888888"), linewidth=(1.6 if sig else 0.5), zorder=3)
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=15, ha="right")
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=8)
    ax.set_xlim(-0.5, len(classes) - 0.5); ax.set_ylim(-0.5, len(order) - 0.5)
    sm = plt.cm.ScalarMappable(cmap="coolwarm", norm=plt.Normalize(-vlim, vlim))
    cb = fig.colorbar(sm, ax=ax); cb.set_label("log2 odds ratio (class vs rest)")
    ax.set_title("Replication-arCOG enrichment by island type\n(bubble size = prevalence; black ring = BH q<0.05)")
    save(fig, outdir, "repl_02_enrichment_bubble")


def fig_island_carriage(hits_df, cls, arcmeta, outdir):
    if hits_df is None or hits_df.empty:
        return
    hits_df = hits_df.copy()
    hits_df["island"] = hits_df["genome"] + "|" + hits_df["island_id"]
    hits_df["subsystem"] = hits_df["arCOG"].map(lambda a: arcmeta.get(a, {}).get("subsystem", a))
    subs = (hits_df.groupby("subsystem")["arCOG"].first()
            .reindex(hits_df["subsystem"].drop_duplicates()).index.tolist())
    subs = sorted(set(hits_df["subsystem"]))
    isls = sorted(set(hits_df["island"]),
                  key=lambda x: (CLASS_ORDER.index(cls.get(tuple(x.split("|", 1)), "other"))
                                 if cls.get(tuple(x.split("|", 1)), "other") in CLASS_ORDER else 9, x))
    Sidx = {s: i for i, s in enumerate(subs)}
    Iidx = {x: i for i, x in enumerate(isls)}
    fig, ax = plt.subplots(figsize=(0.5 * len(subs) + 4, 0.4 * len(isls) + 2))
    # class colour strip
    for x, i in Iidx.items():
        c = cls.get(tuple(x.split("|", 1)), "other")
        ax.add_patch(plt.Rectangle((-1.1, i - 0.5), 0.8, 1.0, color=CLASS_COL.get(c, GREY), lw=0))
    for _, r in hits_df.iterrows():
        ax.scatter(Sidx[r["subsystem"]], Iidx[r["island"]], s=120,
                   color=CLASS_COL.get(cls.get((r["genome"], r["island_id"]), "other"), GREY),
                   edgecolor=DARK, linewidth=0.4, zorder=3)
    ax.set_xticks(range(len(subs))); ax.set_xticklabels(subs, rotation=35, ha="right", fontsize=8)
    ax.set_yticks(range(len(isls))); ax.set_yticklabels(isls, fontsize=7)
    ax.set_xlim(-1.4, len(subs) - 0.5); ax.set_ylim(-0.7, len(isls) - 0.3)
    handles = [plt.Line2D([0], [0], marker="o", ls="", color=CLASS_COL[c], label=c)
               for c in CLASS_ORDER if c in {cls.get((g, i), "other") for g, i in
               zip(hits_df["genome"], hits_df["island_id"])}]
    ax.legend(handles=handles, title="island class", fontsize=7, title_fontsize=7,
              loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    ax.set_title("Which islands carry replication machinery\n(left strip + dot colour = island MGE class)")
    save(fig, outdir, "repl_03_island_carriage")


def fig_tier_by_class(hits_df, cls, arcmeta, classes, outdir):
    if hits_df is None or hits_df.empty:
        return
    h = hits_df.copy()
    h["tier"] = h["arCOG"].map(lambda a: arcmeta.get(a, {}).get("tier", ""))
    # distinct arCOGs per (tier, class)
    grid = collections.defaultdict(set)
    for _, r in h.iterrows():
        grid[(r["tier"], r["mge_class"])].add(r["arCOG"])
    tiers = [t for t in TIER_ORDER if any(t == k[0] for k in grid)]
    fig, ax = plt.subplots(figsize=(1.0 * len(classes) + 2.5, 0.8 * len(tiers) + 2))
    for ti, t in enumerate(tiers):
        for ci, c in enumerate(classes):
            n = len(grid.get((t, c), ()))
            if n:
                ax.scatter(ci, ti, s=120 + 320 * n, color=TIER_COL.get(t, GREY),
                           edgecolor=DARK, linewidth=0.5, alpha=0.85, zorder=3)
                ax.text(ci, ti, str(n), ha="center", va="center", fontsize=8, color="white", zorder=4)
    ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=15, ha="right")
    ax.set_yticks(range(len(tiers))); ax.set_yticklabels(tiers)
    ax.set_xlim(-0.5, len(classes) - 0.5); ax.set_ylim(-0.5, len(tiers) - 0.5)
    ax.set_title("Distinct replication arCOGs per island type, by functional tier\n(bubble size / label = number of arCOGs)")
    save(fig, outdir, "repl_04_tier_by_class")


def make_figures(hits_df, pres, enr, classes, n_by_class, cls, arcmeta, outdir):
    set_style()
    for fn in (lambda: fig_heatmap(pres, classes, n_by_class, outdir),
               lambda: fig_enrichment_bubble(enr, classes, outdir),
               lambda: fig_island_carriage(hits_df, cls, arcmeta, outdir),
               lambda: fig_tier_by_class(hits_df, cls, arcmeta, classes, outdir)):
        try:
            fn()
        except Exception as ex:
            sys.stderr.write("  figure skipped: %s\n" % ex)


# ----------------------------------------------------------------- run
def run(args):
    os.makedirs(args.outdir, exist_ok=True)
    arcmeta = load_arcog_table(args.arcog_table)
    accs = set(arcmeta)
    cls = load_island_class(args.island_calls)
    print("replication arCOGs defined: %d | islands: %d (%s)"
          % (len(accs), len(cls), dict(collections.Counter(cls.values()))))
    seqs, pinfo = build_island_proteins(args.island_genes, args.outbase)
    print("island proteins pulled from per-genome proteomes: %d" % len(seqs))
    hit_rows, missing = search(args.hmm_db, accs, seqs, pinfo, cls, args.evalue, args.cov, args.cpus)
    if missing:
        sys.stderr.write("  NOTE: %d replication HMMs absent from db (%s ...)\n" % (len(missing), missing[:5]))
    hits_df = pd.DataFrame(hit_rows)
    if not hits_df.empty:
        hits_df["subsystem"] = hits_df["arCOG"].map(lambda a: arcmeta.get(a, {}).get("subsystem", a))
        hits_df["tier"] = hits_df["arCOG"].map(lambda a: arcmeta.get(a, {}).get("tier", ""))
        hits_df = hits_df[["genome", "island_id", "mge_class", "gene_id", "arCOG", "subsystem",
                           "tier", "evalue", "coverage"]].sort_values(["mge_class", "subsystem"])
    hits_df.to_csv(os.path.join(args.outdir, "replication_arcog_hits.tsv"), sep="\t", index=False)
    pres, enr, classes, n_by_class = compute(hits_df, cls, arcmeta)
    pres.to_csv(os.path.join(args.outdir, "replication_arcog_presence.tsv"), sep="\t", index=False)
    enr.to_csv(os.path.join(args.outdir, "replication_arcog_class_enrichment.tsv"), sep="\t", index=False)
    n_det = 0 if hits_df.empty else hits_df["arCOG"].nunique()
    n_isl = 0 if hits_df.empty else hits_df[["genome", "island_id"]].drop_duplicates().shape[0]
    print("replication arCOGs DETECTED on islands: %d/%d  | islands carrying >=1: %d" % (n_det, len(accs), n_isl))
    make_figures(hits_df, pres, enr, classes, n_by_class, cls, arcmeta, args.outdir)
    print("done -> %s" % args.outdir)
    return 0


def selftest():
    """Exercise stats + figures with synthetic hits (no HMMER needed)."""
    import tempfile
    d = tempfile.mkdtemp()
    arcmeta = {"arCOG00467": {"subsystem": "Initiation (Orc1/Cdc6)", "tier": "core", "category": "L"},
               "arCOG00488": {"subsystem": "Sliding clamp (PCNA)", "tier": "core", "category": "L"},
               "arCOG06276": {"subsystem": "Plasmid/viral primase (PrimPol)", "tier": "plasmid/viral", "category": "X"}}
    cls = {}
    for i in range(20):
        cls[("g%d" % i, "i1")] = "virus" if i < 6 else ("plasmid" if i < 13 else "other")
    rows = []
    for i in range(5):           # Orc1/Cdc6 mostly in virus
        rows.append({"genome": "g%d" % i, "island_id": "i1", "gene_id": "x", "mge_class": "virus",
                     "arCOG": "arCOG00467", "evalue": 1e-30, "coverage": 0.9})
    for i in range(13, 17):      # PrimPol in plasmid/other
        rows.append({"genome": "g%d" % i, "island_id": "i1", "gene_id": "y", "mge_class": cls[("g%d" % i, "i1")],
                     "arCOG": "arCOG06276", "evalue": 1e-12, "coverage": 0.8})
    rows.append({"genome": "g0", "island_id": "i1", "gene_id": "z", "mge_class": "virus",
                 "arCOG": "arCOG00488", "evalue": 1e-20, "coverage": 0.7})
    hits = pd.DataFrame(rows)
    hits["subsystem"] = hits["arCOG"].map(lambda a: arcmeta[a]["subsystem"])
    hits["tier"] = hits["arCOG"].map(lambda a: arcmeta[a]["tier"])
    pres, enr, classes, n_by_class = compute(hits, cls, arcmeta)
    assert not pres.empty and "subsystem" in pres.columns
    assert (enr["mge_class"].isin(classes)).all()
    orc = enr[(enr["subsystem"] == "Initiation (Orc1/Cdc6)") & (enr["mge_class"] == "virus")]
    assert float(orc["odds_ratio"].iloc[0]) > 1, "Orc1/Cdc6 should be enriched in virus"
    make_figures(hits, pres, enr, classes, n_by_class, cls, arcmeta, d)
    for f in ("repl_01_arcog_class_heatmap", "repl_02_enrichment_bubble",
              "repl_03_island_carriage", "repl_04_tier_by_class"):
        assert os.path.isfile(os.path.join(d, f + ".png")), f
    print("SELFTEST PASS (enrichment + 4 figures) ->", d)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--island-calls")
    ap.add_argument("--island-genes")
    ap.add_argument("--outbase", help="per_genome dir (for <genome>/protein/protein.faa)")
    ap.add_argument("--hmm-db", help="pressed arCOG HMM db (arCOGs_combined.h3m)")
    ap.add_argument("--arcog-table", help="arcog_replication.tsv (65 replication arCOGs)")
    ap.add_argument("--outdir", default="results/replication_arcogs")
    ap.add_argument("--evalue", type=float, default=1e-5)
    ap.add_argument("--cov", type=float, default=0.5)
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    for req, nm in ((args.island_calls, "--island-calls"), (args.island_genes, "--island-genes"),
                    (args.outbase, "--outbase"), (args.hmm_db, "--hmm-db"), (args.arcog_table, "--arcog-table")):
        if not req:
            ap.error("%s is required (or use --selftest)" % nm)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
