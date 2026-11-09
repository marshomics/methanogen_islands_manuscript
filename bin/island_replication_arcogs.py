#!/usr/bin/env python3
"""
island_replication_arcogs.py
============================

Which DNA-replication profiles occur on the genomic islands, and in which island type (mge_class)?

The panel (default hmms/arcog_replication.tsv: 65 archaeal replication arCOGs with subsystem, tier
[core / associated / plasmid-viral], category, gene, annotation) is searched against the islands' own Prokka
proteins (island_genes.tsv gene_id -> per_genome/<genome>/protein/protein.faa).

Acceptance of a protein for a replication profile (DC-15, DC-16, DC-17)
  * competition: every profile of --hmm-db (the full arCOG database by default, --competition all) is searched;
    a protein is assigned to a panel profile only if that profile is its best-scoring profile in the database;
    one protein gets at most one profile; runner-up and score margin are recorded, and panel hits that were
    outscored are listed in replication_arcog_candidates.tsv;
  * E-values on a fixed scale: E = P x Z with Z = the size of the genome's proteome (protein.faa), or --Z, so a
    call does not depend on how many island proteins were searched; Z is written to the hits table;
  * coverage = union of the HMM intervals of the domains with i-Evalue (P x Z) <= --dom-evalue, divided by the
    model length; accept when E <= --evalue and coverage >= --cov. (The arCOG HMMs carry no GA/TC cutoffs.)

Statistics (DC-18 to DC-21)
  * universe: islands of the analysed genomes (--genome-table) with >= 1 searched protein; islands without
    searched proteins and genomes without a proteome are reported (replication_arcog_islands.tsv) and excluded;
    islands without an MGE class are 'unclassified', not merged into 'other'; missing HMMs are listed;
  * copies: carriers are collapsed into copy groups (island families with --families, otherwise identical hit
    protein sequences); a profile x class cell is tested only when the profile has >= --min-carriers copy
    groups, otherwise it is reported as not testable; the minimum attainable p is reported;
  * circularity: classes whose definition can use replication evidence (plasmid, phage_plasmid, plasmid_score_only) are not tested
    against plasmid/viral-tier profiles (flagged 'circular');
  * Fisher exact test (class vs rest) with the conditional-MLE odds ratio and exact CI (no Haldane correction),
    BH over the tested cells.

Domain: the default panel is archaeal. With --domain B/M/G the script exits with code 3 (NOT_APPLICABLE) unless
the panel table has a 'domain' column with rows for that domain (generic schema: profile_id or arCOG, subsystem,
tier, category, gene, annotation[, domain]).

Outputs (--outdir): replication_arcog_hits.tsv, replication_arcog_candidates.tsv, replication_arcog_islands.tsv,
replication_arcog_missing_hmms.tsv, replication_arcog_presence.tsv, replication_arcog_class_enrichment.tsv,
repl_01..04 figures. Outputs of a previous run are deleted first.
Self-test:  python3 island_replication_arcogs.py --selftest
"""
import argparse
import collections
import glob
import hashlib
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys, stats, status  # noqa: E402
import defense_islands as dfi  # noqa: E402  (island keys, families, class loading)

# MGE classes of classify_and_analyze_islands.py; plasmid_score_only (geNomad plasmid score without hallmark/module
# support) is a class of its own and is never merged into plasmid
CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "IME", "plasmid", "plasmid_score_only", "other", "unclassified"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733", "IME": "#CCBB44", "plasmid": "#4477AA",
             "plasmid_score_only": "#66CCEE",
             "other": "#BBBBBB", "unclassified": "#DDDDDD", "mixed": "#999999"}
# classes whose call can rest on replication genes: plasmid / phage_plasmid hallmarks, and the geNomad plasmid score
# (plasmid_score_only), which draws on plasmid marker genes including replication proteins (DC-19)
REPLICATION_CLASSES = ("plasmid", "phage_plasmid", "plasmid_score_only")
TIER_ORDER = ["core", "associated", "plasmid/viral"]
TIER_COL = {"core": "#33682d", "associated": "#4477AA", "plasmid/viral": "#CC6677"}
CIRCULAR_TIERS = ("plasmid/viral",)
REP_EVIDENCE_COLS = ("rep_gene", "rep_genes", "n_rep", "replication_module", "plasmid_module")
GREY, DARK = "#BBBBBB", "#333333"
OUTPUT_GLOBS = ("replication_arcog_*.tsv", "repl_0*.png", "repl_0*.svg")

Hit = collections.namedtuple("Hit", "profile score pvalue domains M")       # domains: [(pvalue, hmm_from, hmm_to)]


def note(msg):
    print(msg, file=sys.stderr, flush=True)


def _s(x):
    return x.decode() if isinstance(x, (bytes, bytearray)) else (x or "")


# ================================================================================ panel and inputs
def load_panel(path, domain):
    """profile id -> metadata for the run's domain (generic schema; 'arCOG' accepted as profile id)."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, comment="#")
    idc = "profile_id" if "profile_id" in df.columns else ("arCOG" if "arCOG" in df.columns else None)
    if idc is None:
        raise ValueError(f"{path}: needs a 'profile_id' (or 'arCOG') column")
    if "domain" in df.columns:
        df = df[df["domain"].map(lambda v: domain in {d.strip().upper() for d in str(v).split(",")})]
    elif domain != "A":
        df = df.iloc[0:0]
    meta = {}
    for r in df.to_dict("records"):
        acc = r[idc].strip()
        if acc:
            meta[acc] = {"subsystem": r.get("subsystem") or acc, "tier": r.get("tier", ""),
                         "category": r.get("category", ""), "gene": r.get("gene", ""), "annotation": r.get("annotation", "")}
    return meta


def replication_evidence(islands, classification):
    """island_uid -> 'yes'/'no'/'unknown': did the MGE class call use replication genes (DC-19)?"""
    src = None
    for cand in (islands, dfi.with_uid(mio.read_tsv(classification), classification) if classification else None):
        if cand is not None and any(c in cand.columns for c in REP_EVIDENCE_COLS):
            src = cand
            break
    if src is None:
        return {u: "unknown" for u in islands["island_uid"]}
    cols = [c for c in REP_EVIDENCE_COLS if c in src.columns]
    val = {}
    for r in src[["island_uid"] + cols].itertuples(index=False):
        nums = pd.to_numeric(pd.Series(list(r[1:])), errors="coerce")
        val[r[0]] = "yes" if (nums > 0).any() else "no"
    return {u: val.get(u, "unknown") for u in islands["island_uid"]}


def read_fasta(path):
    out, name, buf = {}, None, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def island_proteins(genes_path, islands, outbase):
    """Island proteins from the per-genome Prokka proteomes. Returns (records, per-island counts, Z, missing)."""
    g = dfi.with_uid(mio.read_tsv(genes_path), genes_path)
    if "gene_type" in g.columns:
        g = g[g["gene_type"].isin(["CDS", ""])]
    g = g[g["island_uid"].isin(set(islands["island_uid"]))]
    recs, n_genes, n_found = [], collections.Counter(g["island_uid"]), collections.Counter()
    Z, missing = {}, []
    for genome, gg in g.groupby("accession"):
        # the per-genome directory is named by the input file's stem (column genome, e.g. GCF_000006805.1_ASM680v1),
        # which can differ from the accession (GCF_000006805.1); a directory named by the accession is the fallback
        dirs = sorted(set(gg["genome"].astype(str))) if "genome" in gg.columns else []
        faa = next((p for p in (os.path.join(outbase, d, "protein", "protein.faa") for d in dirs + [genome] if d)
                    if os.path.isfile(p)), None)
        if faa is None:
            missing.append(genome)
            continue
        seqs = read_fasta(faa)
        Z[genome] = len(seqs)
        for r in gg.itertuples(index=False):
            s = seqs.get(r.gene_id, "")
            if s:
                recs.append({"idx": len(recs), "accession": genome, "island_uid": r.island_uid, "gene_id": r.gene_id,
                             "sequence": s.rstrip("*"), "md5": hashlib.md5(s.rstrip("*").upper().encode()).hexdigest()})
                n_found[r.island_uid] += 1
    if missing:
        status.warn(f"no proteome (protein/protein.faa) for {len(missing)} genome(s): {missing[:10]}; "
                    "their islands are excluded (not counted as non-carriers)")
    return recs, n_genes, n_found, Z, missing


# ================================================================================ search (pyhmmer adapter)
def run_hmmsearch(hmm_db, panel, recs, cpus, competition="all"):
    """Search the HMMs of ``hmm_db`` (all, or only the panel) against the island proteins.

    Returns (hits per record idx [Hit], panel profiles missing from the db, n profiles searched, failed idx)."""
    import pyhmmer
    alph = pyhmmer.easel.Alphabet.amino()
    seqs, failed = [], []
    for r in recs:
        try:
            seqs.append(pyhmmer.easel.TextSequence(name=("p%d" % r["idx"]).encode(), sequence=r["sequence"]).digitize(alph))
        except Exception as e:                                     # reported, never silently dropped
            failed.append((r["idx"], str(e)))
    if failed:
        status.warn(f"{len(failed)} island protein(s) could not be digitised and were not searched, "
                    f"e.g. {[recs[i]['gene_id'] for i, _ in failed[:3]]}")
    block = pyhmmer.easel.DigitalSequenceBlock(alph, seqs)
    found, n_prof = set(), 0

    def hmms():
        nonlocal n_prof
        with pyhmmer.plan7.HMMFile(hmm_db) as hf:
            for h in hf:
                acc = _s(h.accession) or _s(h.name)
                if competition == "panel" and acc not in panel:
                    continue
                if acc in panel:
                    found.add(acc)
                n_prof += 1
                yield h

    out = collections.defaultdict(list)
    for top in pyhmmer.hmmer.hmmsearch(hmms(), block, cpus=cpus, Z=max(len(seqs), 1), E=10.0, domE=10.0):
        q = top.query
        acc = _s(getattr(q, "accession", None)) or _s(q.name)
        M = q.M
        for hit in top:
            if not hit.reported:
                continue
            doms = [(d.pvalue, d.alignment.hmm_from, d.alignment.hmm_to) for d in hit.domains if d.reported]
            out[int(_s(hit.name)[1:])].append(Hit(acc, float(hit.score), float(hit.pvalue), doms, int(M)))
    return out, sorted(set(panel) - found), n_prof, [i for i, _ in failed]


# ================================================================================ acceptance
def union_coverage(intervals, M):
    tot = 0
    for s, e in dfi.merge_intervals([(int(a), int(b)) for a, b in intervals]):
        tot += e - s + 1
    return tot / max(int(M), 1)


def assign(hits, recs, panel, Z, evalue, dom_evalue, cov, competition):
    """Best-hit assignment with fixed-Z E-values and union coverage. Returns (accepted rows, candidate rows)."""
    acc_rows, cand_rows = [], []
    for idx, hs in hits.items():
        r = recs[idx]
        z = Z[r["accession"]]
        ranked = sorted(hs, key=lambda h: (-h.score, h.profile))
        best = ranked[0]
        tie = len(ranked) > 1 and abs(ranked[1].score - best.score) < 1e-9
        for h in ranked:
            if h.profile not in panel:
                continue
            e = h.pvalue * z
            doms = [d for d in h.domains if d[0] * z <= dom_evalue]
            c = union_coverage([(d[1], d[2]) for d in doms], h.M) if doms else 0.0
            if not (e <= evalue and doms and c >= cov):
                continue
            others = [x for x in ranked if x.profile != h.profile]
            runner = others[0] if others else None
            row = {"idx": idx, "accession": r["accession"], "island_uid": r["island_uid"], "gene_id": r["gene_id"],
                   "profile_id": h.profile, "score": round(h.score, 2), "evalue": e, "Z": z,
                   "best_domain_ievalue": min(d[0] for d in doms) * z, "coverage": round(c, 3), "n_domains": len(doms),
                   "runner_up_profile": runner.profile if runner else "",
                   "runner_up_score": round(runner.score, 2) if runner else math.nan,
                   "score_margin": round(h.score - runner.score, 2) if runner else math.nan,
                   "competition": competition, "md5": r["md5"]}
            if h.profile == best.profile and not tie:
                acc_rows.append(row)
            else:
                row["reason"] = ("tie for best score" if (h.profile == best.profile and tie) else
                                 f"outscored by {best.profile} ({best.score:.1f} vs {h.score:.1f} bits)")
                cand_rows.append(row)
    return acc_rows, cand_rows


# ================================================================================ statistics
def min_attainable_p(n_carriers, n_class, n_total):
    """Smallest two-sided Fisher p attainable with these margins (DC-18): the p of the most extreme table, i.e.
    as many carriers in the class as possible or as few as possible (the hypergeometric is unimodal)."""
    if n_carriers <= 0 or n_carriers >= n_total or n_class <= 0 or n_class >= n_total:
        return math.nan
    best = 1.0
    for a in (min(n_carriers, n_class), max(0, n_carriers - (n_total - n_class))):
        b, c = n_carriers - a, n_class - a
        best = min(best, stats.fisher_2x2(a, b, c, n_total - n_class - b)["p"])
    return float(best)


def copy_groups(island_uids, md5s):
    """Connected components of carrier islands that share an identical hit protein sequence (union-find)."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first = {}
    for u, md in zip(island_uids, md5s):
        find(u)
        if md in first:
            parent[find(u)] = find(first[md])
        else:
            first[md] = u
    comp = collections.defaultdict(set)
    for u in parent:
        comp[find(u)].add(u)
    return {f"copygroup:{min(v)}": v for v in comp.values()}


def compute(hits_df, universe, meta, families=None, min_carriers=5, rep_evidence=None):
    """Presence and class-enrichment tables on the searched island universe (DC-18, DC-19, DC-20, DC-21).

    universe: DataFrame island_uid, mge_class (searched islands only). hits_df: accepted hits with island_uid,
    profile_id, md5. families: island_uid -> family_id or None."""
    cls = dict(zip(universe["island_uid"], universe["mge_class"]))
    if families is not None:
        unit_of = {u: families.get(u, "singleton:" + u) for u in cls}
        unit_kind = "island family"
    else:
        unit_of = {u: u for u in cls}
        unit_kind = "island"
    unit_cls = {}
    for u, c in cls.items():
        unit_cls.setdefault(unit_of[u], set()).add(c)
    unit_cls = {k: (next(iter(v)) if len(v) == 1 else "mixed") for k, v in unit_cls.items()}
    n_by_class = collections.Counter(cls.values())
    classes = [c for c in CLASS_ORDER if c in n_by_class] + sorted(c for c in n_by_class if c not in CLASS_ORDER)
    units_by_class = collections.Counter(v for v in unit_cls.values() if v != "mixed")
    n_units = sum(units_by_class.values())
    pres, enr = [], []
    h = hits_df[hits_df["island_uid"].isin(cls)] if len(hits_df) else hits_df
    for acc, hd in (h.groupby("profile_id") if len(h) else []):
        m = meta.get(acc, {"subsystem": acc, "tier": "", "category": ""})
        car_isl = set(hd["island_uid"])
        if families is not None:
            groups = {unit_of[u]: {unit_of[u]} for u in car_isl}
            car_units = set(groups)
        else:                                                     # identical hit sequence = one copy group
            groups = copy_groups(hd["island_uid"], hd["md5"])
            car_units = car_isl
        grp_cls = {}
        for gname, members in groups.items():
            cs = {unit_cls[u] for u in members}                   # members are units (islands or families)
            grp_cls[gname] = next(iter(cs)) if len(cs) == 1 else "mixed"
        n_groups = len(groups)
        n_mixed = sum(v == "mixed" for v in grp_cls.values())
        row = {"profile_id": acc, "arCOG": acc, "subsystem": m["subsystem"], "tier": m["tier"], "category": m["category"],
               "n_islands_carrying": len(car_isl), "n_copy_groups": n_groups, "unit": unit_kind,
               "n_genomes_carrying": int(hd["accession"].nunique())}
        if families is not None:
            row["n_families_carrying"] = len({unit_of[u] for u in car_isl})
        for c in classes:
            k = sum(1 for u in car_isl if cls[u] == c)
            row["n_" + c] = k
            row["prev_" + c] = round(k / n_by_class[c], 4) if n_by_class[c] else math.nan
        pres.append(row)
        testable = (n_groups - n_mixed) >= min_carriers
        for c in classes:
            a = sum(1 for v in grp_cls.values() if v == c)
            b = sum(1 for v in grp_cls.values() if v not in ("mixed", c))
            if families is not None:
                noncar = [u for u in unit_cls if u not in car_units and unit_cls[u] != "mixed"]
            else:
                noncar = [u for u in cls if u not in car_units]
            cc = sum(1 for u in noncar if (unit_cls[u] if families is not None else cls[u]) == c)
            dd = len(noncar) - cc
            k_isl = sum(1 for u in car_isl if cls[u] == c)
            e = {"profile_id": acc, "arCOG": acc, "subsystem": m["subsystem"], "tier": m["tier"], "mge_class": c,
                 "n_carry_in_class": k_isl, "n_class": n_by_class[c],
                 "prevalence": round(k_isl / n_by_class[c], 4) if n_by_class[c] else math.nan,
                 "unit": unit_kind, "carrier_groups_in_class": a, "carrier_groups_other": b,
                 "noncarrier_units_in_class": cc, "noncarrier_units_other": dd, "mixed_carrier_groups": n_mixed,
                 "min_attainable_p": min_attainable_p(a + b, a + cc, a + b + cc + dd),
                 "odds_ratio": math.nan, "ci_low": math.nan, "ci_high": math.nan, "p": math.nan}
            circular = c in REPLICATION_CLASSES and m["tier"] in CIRCULAR_TIERS
            if circular:
                ev = {rep_evidence.get(u, "unknown") for u in car_isl if cls[u] == c} if rep_evidence else {"unknown"}
                e.update(test="not_tested", status="circular",
                         note=f"{c} calls can rest on replication genes (class-call replication evidence: "
                              f"{','.join(sorted(ev)) or 'none'})")
            elif not testable:
                e.update(test="not_tested", status="not_testable",
                         note=f"{n_groups - n_mixed} copy group(s) of carriers < --min-carriers {min_carriers}")
            else:
                f = stats.fisher_2x2(a, b, cc, dd)
                e.update(test="fisher_exact", status="tested", odds_ratio=f["odds_ratio"], ci_low=f["ci_low"],
                         ci_high=f["ci_high"], p=f["p"], note="")
            enr.append(e)
    enr = pd.DataFrame(enr)
    if len(enr):
        enr["q_BH"] = stats.bh(enr["p"].values)
    pres = pd.DataFrame(pres)
    if len(pres):
        pres["__t"] = pres["tier"].map({t: i for i, t in enumerate(TIER_ORDER)}).fillna(9)
        pres = pres.sort_values(["__t", "n_islands_carrying", "profile_id"], ascending=[True, False, True]).drop(columns="__t")
    return pres, enr, classes, n_by_class, units_by_class, n_units


# ================================================================================ figures
def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.titlesize": 9,
        "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight"})


MAX_ISLAND_ROWS = 150   # patch 18: figure 3 draws at most this many islands (all of them: replication_arcog_islands.tsv)
MAX_PNG_PX = 60000      # patch 18: PNG size limit, below matplotlib's 2**16 pixels per side


def save(fig, outdir, name):
    w, h = fig.get_size_inches(); dpi = 300
    if max(w, h) * dpi > MAX_PNG_PX:   # patch 18: a lower PNG resolution instead of a failed step
        dpi = max(int(MAX_PNG_PX // max(w, h)), 1)
        note(f"  fig: {name} PNG at {dpi} dpi (a {w:.0f} x {h:.0f} in figure exceeds {MAX_PNG_PX} px at 300 dpi)")
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, name + ".svg"), bbox_inches="tight")
    plt.close(fig)
    note(f"  fig: {name}")


def fig_heatmap(pres, classes, n_by_class, label, outdir):
    if pres is None or pres.empty:
        return
    M = np.array([[pres.iloc[i]["prev_" + c] for c in classes] for i in range(len(pres))], float)
    fig, ax = plt.subplots(figsize=(1.0 * len(classes) + 4.5, 0.46 * len(pres) + 2.2))
    im = ax.imshow(np.nan_to_num(M), aspect="auto", cmap="magma_r", vmin=0, vmax=max(np.nanmax(M), 1e-9))
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(["%s\n(n=%d)" % (c, n_by_class.get(c, 0)) for c in classes], fontsize=8)
    ax.set_yticks(range(len(pres)))
    ax.set_yticklabels(pres["subsystem"], fontsize=8)
    for lab, t in zip(ax.get_yticklabels(), pres["tier"]):
        lab.set_color(TIER_COL.get(t, DARK))
    for i in range(len(pres)):
        for j, c in enumerate(classes):
            a = int(pres.iloc[i]["n_" + c])
            if a:
                ax.text(j, i, str(a), ha="center", va="center", fontsize=7, color="white" if M[i, j] > np.nanmax(M) / 2 else DARK)
    fig.colorbar(im, ax=ax).set_label("fraction of searched islands carrying")
    ax.set_title(f"{label} on islands, by island type (searched islands only; label colour = tier)")
    save(fig, outdir, "repl_01_arcog_class_heatmap")


def fig_enrichment_bubble(enr, classes, label, outdir):
    if enr is None or enr.empty:
        return
    order = enr.groupby("subsystem")["prevalence"].max().sort_values(kind="mergesort").index.tolist()
    yof, xof = {s: i for i, s in enumerate(order)}, {c: i for i, c in enumerate(classes)}
    tested = enr[enr["status"] == "tested"]
    lor = np.log2(tested["odds_ratio"].replace(0, np.nan).astype(float))
    finite = lor[np.isfinite(lor)]
    vlim = max(float(np.abs(finite).max()) if len(finite) else 1.0, 1.0)
    fig, ax = plt.subplots(figsize=(1.05 * len(classes) + 4.2, 0.46 * len(order) + 2.2))
    for _, r in enr.iterrows():
        if not r["prevalence"] > 0:
            continue
        x, y, s = xof[r["mge_class"]], yof[r["subsystem"]], 60 + 540 * r["prevalence"]
        if r["status"] != "tested":
            ax.scatter(x, y, s=s, facecolor="none", edgecolor=GREY, linewidth=0.8, zorder=3)
            continue
        o = r["odds_ratio"]
        lo = vlim if o == math.inf else (-vlim if o == 0 else max(-vlim, min(vlim, math.log2(o))))
        sig = np.isfinite(r["q_BH"]) and r["q_BH"] < 0.05
        ax.scatter(x, y, s=s, c=[lo], cmap="coolwarm", vmin=-vlim, vmax=vlim, zorder=3,
                   edgecolor="black" if sig else "#888888", linewidth=1.6 if sig else 0.5)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(classes, rotation=15, ha="right")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=8)
    ax.set_xlim(-0.5, len(classes) - 0.5)
    ax.set_ylim(-0.5, len(order) - 0.5)
    sm = plt.cm.ScalarMappable(cmap="coolwarm", norm=plt.Normalize(-vlim, vlim))
    fig.colorbar(sm, ax=ax).set_label("log2 conditional-MLE odds ratio (class vs rest; 0/inf at the limits)")
    ax.set_title(f"{label} enrichment by island type\n(size = prevalence; hollow = not tested: too few copy groups "
                 "or circular; black ring = BH q<0.05)")
    save(fig, outdir, "repl_02_enrichment_bubble")


def carriage_islands(h, cls):
    """Islands drawn in figure 3, in display order (MGE class order, then island_uid): all of them when there are at
    most MAX_ISLAND_ROWS, else the MAX_ISLAND_ROWS with the most distinct replication subsystems (ties: class order,
    then island_uid). Patch 18: one 0.4-inch row per island made the full GTDB archaeal run's figure 417,600 px tall."""
    corder = lambda u: CLASS_ORDER.index(cls.get(u, "unclassified")) if cls.get(u, "unclassified") in CLASS_ORDER else 9
    nsub = h.groupby("island_uid")["subsystem"].nunique()
    keep = list(nsub.index)
    if len(keep) > MAX_ISLAND_ROWS:
        keep = sorted(keep, key=lambda u: (-nsub[u], corder(u), u))[:MAX_ISLAND_ROWS]
    return sorted(keep, key=lambda u: (corder(u), u))


def fig_island_carriage(hits_df, cls, meta, outdir):
    if hits_df is None or hits_df.empty:
        return
    h = hits_df.copy()
    h["subsystem"] = h["profile_id"].map(lambda a: meta.get(a, {}).get("subsystem", a))
    n_all = h["island_uid"].nunique()
    isls = carriage_islands(h, cls)
    h = h[h["island_uid"].isin(set(isls))]
    subs = sorted(set(h["subsystem"]))
    S, I = {s: i for i, s in enumerate(subs)}, {x: i for i, x in enumerate(isls)}
    fig, ax = plt.subplots(figsize=(0.5 * len(subs) + 4.5, 0.4 * len(isls) + 2))
    for u, i in I.items():
        ax.add_patch(plt.Rectangle((-1.1, i - 0.5), 0.8, 1.0, color=CLASS_COL.get(cls.get(u, ""), GREY), lw=0))
    for _, r in h.iterrows():
        ax.scatter(S[r["subsystem"]], I[r["island_uid"]], s=120, color=CLASS_COL.get(cls.get(r["island_uid"], ""), GREY),
                   edgecolor=DARK, linewidth=0.4, zorder=3)
    ax.set_xticks(range(len(subs)))
    ax.set_xticklabels(subs, rotation=35, ha="right", fontsize=8)
    ax.set_yticks(range(len(isls)))
    ax.set_yticklabels(isls, fontsize=7)
    ax.set_xlim(-1.4, len(subs) - 0.5)
    ax.set_ylim(-0.7, len(isls) - 0.3)
    present = {cls.get(u, "") for u in isls}
    ax.legend(handles=[plt.Line2D([0], [0], marker="o", ls="", color=CLASS_COL.get(c, GREY), label=c)
                       for c in sorted(present, key=lambda c: (CLASS_ORDER.index(c) if c in CLASS_ORDER else 99, c))],
              title="island class", fontsize=7, title_fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    title = "Which islands carry replication proteins (island_uid; strip and dot colour = MGE class)"
    if len(isls) < n_all:
        title += (f"\ntop {len(isls)} of {n_all} islands by number of replication subsystems; "
                  "all islands in replication_arcog_islands.tsv")
    ax.set_title(title)
    save(fig, outdir, "repl_03_island_carriage")


def fig_tier_by_class(hits_df, cls, meta, classes, outdir):
    if hits_df is None or hits_df.empty:
        return
    grid = collections.defaultdict(set)
    for _, r in hits_df.iterrows():
        grid[(meta.get(r["profile_id"], {}).get("tier", ""), cls.get(r["island_uid"], ""))].add(r["profile_id"])
    tiers = [t for t in TIER_ORDER if any(t == k[0] for k in grid)]
    if not tiers:
        return
    fig, ax = plt.subplots(figsize=(1.0 * len(classes) + 2.5, 0.8 * len(tiers) + 2))
    for ti, t in enumerate(tiers):
        for ci, c in enumerate(classes):
            n = len(grid.get((t, c), ()))
            if n:
                ax.scatter(ci, ti, s=120 + 320 * n, color=TIER_COL.get(t, GREY), edgecolor=DARK, linewidth=0.5, alpha=0.85, zorder=3)
                ax.text(ci, ti, str(n), ha="center", va="center", fontsize=8, color="white", zorder=4)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(classes, rotation=15, ha="right")
    ax.set_yticks(range(len(tiers)))
    ax.set_yticklabels(tiers)
    ax.set_xlim(-0.5, len(classes) - 0.5)
    ax.set_ylim(-0.5, len(tiers) - 0.5)
    ax.set_title("Distinct replication profiles per island type, by tier (descriptive)")
    save(fig, outdir, "repl_04_tier_by_class")


def make_figures(hits_df, pres, enr, classes, n_by_class, cls, meta, label, outdir):
    set_style()
    fig_heatmap(pres, classes, n_by_class, label, outdir)
    fig_enrichment_bubble(enr, classes, label, outdir)
    fig_island_carriage(hits_df, cls, meta, outdir)
    fig_tier_by_class(hits_df, cls, meta, classes, outdir)


# ================================================================================ run
def clean_outputs(outdir):
    for pat in OUTPUT_GLOBS:
        for f in glob.glob(os.path.join(outdir, pat)):
            os.remove(f)


def write_tsv(df, outdir, name):
    mio.write_tsv_atomic(df, os.path.join(outdir, name + ".tsv"))
    note(f"  table: {name}")


def run(args):
    os.makedirs(args.outdir, exist_ok=True)
    clean_outputs(args.outdir)
    domain = (args.domain or "").strip().upper()
    if not domain:
        status.warn("--domain not given; assuming A (archaea), the domain of the default arCOG panel")
        domain = "A"
    status.domain_name(domain)
    meta = load_panel(args.arcog_table, domain)
    if not meta:
        raise status.NotApplicable(
            f"the replication panel {args.arcog_table} has no profiles for domain {domain} ({status.domain_name(domain)}); "
            "the default panel is the archaeal replication arCOG set (bacterial replisome and plasmid Rep families are "
            "not represented); pass a table with a 'domain' column for other domains")
    label = "DNA-replication arCOGs" if domain == "A" else "DNA-replication profiles"
    gt = mio.load_genome_table(args.genome_table)
    an = mio.analysed_genomes(gt)
    universe_g = set(an["accession"])
    note(f"genome table: {len(gt)} genomes, {len(an)} analysed, {len(gt) - len(an)} excluded by status")
    islands = dfi.load_islands(args.island_calls, args.island_classification, universe_g)
    rep_ev = replication_evidence(islands, args.island_classification)
    families = None
    if args.families:
        families, _nm = dfi.load_families(args.families, islands)
    recs, n_genes, n_found, Z, missing_prot = island_proteins(args.island_genes, islands, args.outbase)
    if args.Z:
        Z = {g: float(args.Z) for g in Z}
    note(f"panel: {len(meta)} profiles | islands of analysed genomes: {len(islands)} | island proteins: {len(recs)}")
    hits, missing_hmm, n_prof, failed = run_hmmsearch(args.hmm_db, set(meta), recs, args.cpus, args.competition)
    failed = set(failed)
    for i in failed:
        n_found[recs[i]["island_uid"]] -= 1
    acc_rows, cand_rows = assign(hits, recs, set(meta), Z, args.evalue, args.dom_evalue if args.dom_evalue else args.evalue,
                                 args.cov, args.competition)
    isl_rows = []
    for r in islands.itertuples(index=False):
        isl_rows.append({"accession": r.accession, "island_id": r.island_id, "island_uid": r.island_uid,
                         "mge_class": r.mge_class, "n_genes": n_genes.get(r.island_uid, 0),
                         "n_proteins_searched": max(n_found.get(r.island_uid, 0), 0),
                         "proteome_found": "no" if r.accession in missing_prot else "yes",
                         "searched": "yes" if n_found.get(r.island_uid, 0) > 0 else "no",
                         "class_call_used_replication_genes": rep_ev.get(r.island_uid, "unknown"),
                         "family_id": families.get(r.island_uid, "") if families else ""})
    isl_tab = pd.DataFrame(isl_rows)
    write_tsv(isl_tab, args.outdir, "replication_arcog_islands")
    write_tsv(pd.DataFrame({"profile_id": missing_hmm}), args.outdir, "replication_arcog_missing_hmms")
    if missing_hmm:
        status.warn(f"{len(missing_hmm)} panel profile(s) are not in {args.hmm_db} (listed in replication_arcog_missing_hmms.tsv)")
    universe = isl_tab[isl_tab["searched"] == "yes"][["island_uid", "mge_class"]]
    n_excl = len(isl_tab) - len(universe)
    if n_excl:
        status.warn(f"{n_excl} island(s) without searched proteins are excluded from the statistics")
    cols = ["accession", "island_id", "island_uid", "mge_class", "gene_id", "profile_id", "arCOG", "subsystem", "tier",
            "score", "evalue", "Z", "best_domain_ievalue", "coverage", "n_domains", "runner_up_profile",
            "runner_up_score", "score_margin", "competition", "md5"]
    uid_cls = dict(zip(islands["island_uid"], islands["mge_class"]))

    def frame(rows, extra=()):
        d = pd.DataFrame(rows, columns=["idx", "accession", "island_uid", "gene_id", "profile_id", "score", "evalue", "Z",
                                        "best_domain_ievalue", "coverage", "n_domains", "runner_up_profile",
                                        "runner_up_score", "score_margin", "competition", "md5"] + list(extra))
        d["island_id"] = [keys.split_uid(u)[1] for u in d["island_uid"]]
        d["mge_class"] = d["island_uid"].map(uid_cls)
        d["arCOG"] = d["profile_id"]
        d["subsystem"] = d["profile_id"].map(lambda a: meta.get(a, {}).get("subsystem", a))
        d["tier"] = d["profile_id"].map(lambda a: meta.get(a, {}).get("tier", ""))
        return d[cols + list(extra)].sort_values(["mge_class", "subsystem", "island_uid"]).reset_index(drop=True)

    hits_df = frame(acc_rows)
    write_tsv(hits_df, args.outdir, "replication_arcog_hits")
    write_tsv(frame(cand_rows, ("reason",)), args.outdir, "replication_arcog_candidates")
    pres, enr, classes, n_by_class, _ub, _nu = compute(hits_df, universe, meta, families, args.min_carriers, rep_ev)
    write_tsv(pres, args.outdir, "replication_arcog_presence")
    write_tsv(enr, args.outdir, "replication_arcog_class_enrichment")
    note(f"{label} accepted on islands: {hits_df['profile_id'].nunique() if len(hits_df) else 0} profiles, "
         f"{len(hits_df)} proteins, {hits_df['island_uid'].nunique() if len(hits_df) else 0} islands; "
         f"{len(cand_rows)} panel hit(s) outscored by other profiles; {n_prof} profiles searched")
    make_figures(hits_df, pres, enr, classes, n_by_class, uid_cls, meta, label, args.outdir)
    return 0


def selftest():
    """Acceptance logic and statistics on synthetic hits (no HMMER needed)."""
    import tempfile
    meta = {"arCOG00467": {"subsystem": "Initiation (Orc1/Cdc6)", "tier": "core", "category": "L"},
            "arCOG06276": {"subsystem": "Plasmid/viral primase (PrimPol)", "tier": "plasmid/viral", "category": "X"}}
    recs = [{"idx": i, "accession": "g%d" % i, "island_uid": "g%d__i1" % i, "gene_id": "x", "md5": "m%d" % i,
             "sequence": "M"} for i in range(8)]
    Z = {"g%d" % i: 2000 for i in range(8)}
    hits = {i: [Hit("arCOG00467", 60.0, 1e-12, [(1e-12, 1, 180)], 200)] for i in range(6)}
    hits[6] = [Hit("arCOG00467", 30.0, 1e-9, [(1e-9, 1, 150)], 200), Hit("arCOG99999", 80.0, 1e-15, [(1e-15, 1, 90)], 100)]
    acc, cand = assign(hits, recs, set(meta), Z, 1e-5, 1e-5, 0.5, "all")
    assert len(acc) == 6 and len(cand) == 1 and "outscored" in cand[0]["reason"]
    hd = pd.DataFrame(acc)
    uni = pd.DataFrame({"island_uid": ["g%d__i1" % i for i in range(8)],
                        "mge_class": ["virus"] * 5 + ["plasmid"] * 3})
    pres, enr, classes, *_ = compute(hd, uni, meta, None, 5, None)
    v = enr[enr["mge_class"] == "virus"].iloc[0]
    assert v["status"] == "tested" and v["odds_ratio"] > 1, v
    d = tempfile.mkdtemp()
    make_figures(hd.assign(mge_class="virus"), pres, enr, classes, collections.Counter(uni["mge_class"]),
                 dict(zip(uni["island_uid"], uni["mge_class"])), meta, "DNA-replication arCOGs", d)
    print("SELFTEST PASS (competition, fixed Z, copy groups, exact OR, figures) ->", d)
    return 0


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--island-calls")
    ap.add_argument("--island-genes")
    ap.add_argument("--island-classification", default="", help="island_mge_classification.tsv (mge_class, evidence)")
    ap.add_argument("--genome-table", help="island_summary_per_genome.tsv (analysed genomes; required)")
    ap.add_argument("--outbase", help="per_genome dir (for <genome>/protein/protein.faa)")
    ap.add_argument("--hmm-db", help="HMM database containing the panel profiles (arCOGs_combined.h3m)")
    ap.add_argument("--arcog-table", help="panel table (arcog_replication.tsv; profile_id/arCOG, subsystem, tier, ...)")
    ap.add_argument("--families", default="", help="island_families.tsv (collapse copies to island families)")
    ap.add_argument("--domain", default="", help="A|B|M|G (default panel: archaea only; others exit 3)")
    ap.add_argument("--outdir", default="results/replication_arcogs")
    ap.add_argument("--evalue", type=float, default=1e-5, help="sequence E-value (P x Z) threshold")
    ap.add_argument("--dom-evalue", type=float, default=None, help="domain i-Evalue threshold (default --evalue)")
    ap.add_argument("--cov", type=float, default=0.5, help="minimum union HMM coverage of the accepted domains")
    ap.add_argument("--Z", type=float, default=None, help="fixed search-space size (default: the genome's proteome size)")
    ap.add_argument("--competition", choices=("all", "panel"), default="all",
                    help="all = every profile of --hmm-db competes (default); panel = only the panel profiles")
    ap.add_argument("--min-carriers", type=int, default=5, help="copy groups needed to test a profile (default 5)")
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--selftest", action="store_true")
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    for req, nm in ((args.island_calls, "--island-calls"), (args.island_genes, "--island-genes"),
                    (args.outbase, "--outbase"), (args.hmm_db, "--hmm-db"), (args.arcog_table, "--arcog-table"),
                    (args.genome_table, "--genome-table")):
        if not req:
            ap.error("%s is required (or use --selftest)" % nm)
    return run(args)


if __name__ == "__main__":
    status.run_main(main)
