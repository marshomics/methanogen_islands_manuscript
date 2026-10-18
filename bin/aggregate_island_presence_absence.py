#!/usr/bin/env python3
"""
aggregate_island_presence_absence.py

Answer: how many plasmid islands are present in one strain and ABSENT (empty integration
site) in another? This is the occupied-vs-empty-site polymorphism that defines a genuine
mobile element.

It merges three things produced from your 22,000-genome TIGER/Islander run:
  - island_calls.tsv               (collect_islands.py; one row per island, carries the host
                                     genome, the island_id, and TIGER's single example
                                     island-absent genome `example_ref` = the gnm field)
  - island_reblast status/summary  (island_reblast.py; the FULL set of reference genomes in
                                     which each island's locus is uninterrupted = island_absent)
  - island_mge_classification.tsv  (optional; to restrict to mge_class == plasmid)
and joins GTDB taxonomy (ar53 metadata) for BOTH the host and every island-absent comparator,
so each present/absent pair can be flagged same-species / same-genus / cross-taxon.

Comparator precedence (richest first): --reblast-status > --reblast-summary > the single
`example_ref` recorded by TIGER in island_calls. With only `example_ref` you still get a
defensible lower bound (>=1 strain lacks each island); with reblast you get the full count.

Outputs (--outdir):
  island_presence_absence.tsv   per island: host species, n island-absent strains, how many are
                                conspecific, the comparator list, evidence source
  presence_absence_summary.tsv  counts by mge_class (plasmid highlighted): polymorphic islands,
                                same-species / same-genus occurrences, total present/absent pairs
  fig_pa_01_absent_strain_spectrum.{png,svg}   how many strains lack each plasmid island
  fig_pa_02_occurrence_by_relatedness.{png,svg}

Run:        python3 aggregate_island_presence_absence.py --islands island_calls.tsv \
                 --reblast-status island_reference_status.tsv --classification island_mge_classification.tsv \
                 --meta ar53_metadata_r232.tsv --outdir presence_absence
Self-test:  python3 aggregate_island_presence_absence.py --selftest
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
COL = {"sp": "#0072B2", "gen": "#56B4E9", "fam": "#9ecae1", "none": "#D55E00",
       "bar": "#0072B2", "dark": "#222222", "grey": "#999999"}
ACC_RE = re.compile(r"GC[AF]_\d+\.\d+")
NUCC_RE = re.compile(r"^[A-Za-z]{1,6}(?:_[A-Za-z]{1,6})?\d{4,}\.\d+$")
DB_TAGS = ("gb", "emb", "dbj", "ref", "tpg", "tpe", "lcl", "gi")


def save(fig, outdir, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)


def acc_of(s):
    if not isinstance(s, str):
        return None
    m = ACC_RE.search(s)
    return m.group(0) if m else None


def nkey(s):
    if not isinstance(s, str):
        return None
    m = re.search(r"GC[AF]_(\d+\.\d+)", s)
    return m.group(1) if m else (re.search(r"(\d{6,}\.\d+)", s).group(1) if re.search(r"(\d{6,}\.\d+)", s) else None)


def tax_maps(meta):
    md = pd.read_csv(meta, sep="\t", dtype=str, keep_default_na=False, usecols=["accession", "gtdb_taxonomy"])
    md["nkey"] = md["accession"].map(nkey)
    md = md.dropna(subset=["nkey"]).drop_duplicates("nkey")

    def rank(s, pre):
        if isinstance(s, str):
            for t in s.split(";"):
                t = t.strip()
                if t.startswith(pre):
                    return t[3:]
        return ""
    sp = {k: rank(t, "s__") for k, t in zip(md["nkey"], md["gtdb_taxonomy"])}
    ge = {k: rank(t, "g__") for k, t in zip(md["nkey"], md["gtdb_taxonomy"])}
    return sp, ge


def normalize_subject(cid):
    """A BLAST subject id -> bare accession. 'gb|CP070332.2|' -> 'CP070332.2'; 'CP1.1 desc' -> 'CP1.1'."""
    if not isinstance(cid, str) or not cid.strip():
        return cid
    s = cid.strip().split()[0]
    if "|" in s:
        parts = [p for p in s.split("|") if p]
        for p in parts:
            if NUCC_RE.match(p) or ACC_RE.match(p):
                return p
        if len(parts) >= 2 and parts[0].lower() in DB_TAGS:
            return parts[1]
        return parts[-1] if parts else s
    return s


def comparator_species(comp_id, genome_map, sp_by_nkey, ge_by_nkey):
    """Map a comparator genome/subject id -> (species, genus) via assembly accession or a
    nuccore->assembly map (keyed by bare accession)."""
    sid = normalize_subject(comp_id)
    a = acc_of(sid) or acc_of(comp_id)          # subject is itself an assembly accession?
    nk = nkey(a) if a else None
    if nk is None and genome_map is not None:    # else resolve the contig accession via the map
        mapped = (genome_map.get(sid) or genome_map.get(comp_id)
                  or genome_map.get(comp_id.split()[0] if isinstance(comp_id, str) and comp_id.split() else comp_id))
        nk = nkey(mapped) if mapped else None
    if nk is None:
        return None, None
    return sp_by_nkey.get(nk, ""), ge_by_nkey.get(nk, "")


def build_comparators(islands, status, summary):
    """Return dict island_key -> {'comps':[ids], 'n_absent_total':int or None, 'source':str}."""
    out = {}
    if status is not None:
        st = status[status["status"] == "island_absent"].copy()
        st["key"] = st["accession"].astype(str) + "||" + st["island_id"].astype(str)
        for k, g in st.groupby("key"):
            out[k] = {"comps": list(g["ref_subject"].astype(str)),
                      "n_absent_total": len(g), "source": "reblast_status"}
        return out, "reblast_status"
    if summary is not None:
        sm = summary.copy()
        sm["key"] = sm["accession"].astype(str) + "||" + sm["island_id"].astype(str)
        for _, r in sm.iterrows():
            refs = [x for x in str(r.get("island_absent_refs", "")).replace("...", "").split(";") if x]
            n = pd.to_numeric(pd.Series([r.get("n_island_absent", "")]), errors="coerce").iloc[0]
            out[r["key"]] = {"comps": refs, "n_absent_total": (int(n) if pd.notna(n) else len(refs)),
                             "source": "reblast_summary"}
        return out, "reblast_summary"
    # fallback: the single TIGER example_ref (gnm)
    for _, r in islands.iterrows():
        k = str(r["accession"]) + "||" + str(r["island_id"])
        ex = str(r.get("example_ref", "") or "").strip()
        if ex.lower() in ("", "nan", "na", "none", "."):
            ex = ""
        out[k] = {"comps": [ex] if ex else [], "n_absent_total": (1 if ex else 0),
                  "source": "tiger_example_ref"}
    return out, "tiger_example_ref"


def run(islands_path, status_path, summary_path, classification, meta, genome_map_path, outdir,
        drop_rejects=True):
    os.makedirs(outdir, exist_ok=True)
    isl = pd.read_csv(islands_path, sep="\t", dtype=str, keep_default_na=False)
    if drop_rejects and "qc_pass" in isl.columns:
        isl = isl[isl["qc_pass"].astype(str) == "1"].copy()
    isl["key"] = isl["accession"].astype(str) + "||" + isl["island_id"].astype(str)
    isl["host_nkey"] = isl["accession"].map(nkey)

    # mge class
    if classification and os.path.exists(classification):
        cl = pd.read_csv(classification, sep="\t", dtype=str, keep_default_na=False)
        cl["key"] = cl["accession"].astype(str) + "||" + cl["island_id"].astype(str)
        isl = isl.merge(cl[["key", "mge_class"]], on="key", how="left")
    if "mge_class" not in isl.columns:
        isl["mge_class"] = "unknown"

    sp_nk, ge_nk = tax_maps(meta)
    isl["host_species"] = isl["host_nkey"].map(sp_nk)
    isl["host_genus"] = isl["host_nkey"].map(ge_nk)

    status = pd.read_csv(status_path, sep="\t", dtype=str, keep_default_na=False) if status_path and os.path.exists(status_path) else None
    summary = pd.read_csv(summary_path, sep="\t", dtype=str, keep_default_na=False) if summary_path and os.path.exists(summary_path) else None
    genome_map = None
    if genome_map_path and os.path.exists(genome_map_path):
        gm = pd.read_csv(genome_map_path, sep="\t", dtype=str, keep_default_na=False)
        genome_map = dict(zip(gm.iloc[:, 0], gm.iloc[:, 1]))
    comp, source = build_comparators(isl, status, summary)
    sys.stderr.write(f"[presence/absence] comparator source: {source}; islands with comparator data: {len(comp)}\n")

    rows = []
    for _, r in isl.iterrows():
        info = comp.get(r["key"], {"comps": [], "n_absent_total": 0, "source": source})
        hsp, hge = r["host_species"], r["host_genus"]
        same_sp = same_ge = mapped_comps = 0
        for c in info["comps"]:
            csp, cge = comparator_species(c, genome_map, sp_nk, ge_nk)
            if csp is None:
                continue
            mapped_comps += 1
            if hsp and csp == hsp:
                same_sp += 1
            if hge and cge == hge:
                same_ge += 1
        n_abs = info["n_absent_total"] or 0
        if same_sp > 0:
            related = "same_species"
        elif same_ge > 0:
            related = "same_genus"
        elif n_abs > 0:
            related = "cross_taxon_or_unmapped"
        else:
            related = "no_absent_comparator"
        rows.append(dict(
            key=r["key"], genome=r.get("genome", ""), accession=r["accession"],
            island_id=r["island_id"], mge_class=r.get("mge_class", ""),
            host_species=hsp, host_genus=hge, site=r.get("site", ""),
            n_island_absent=n_abs, n_comparators_mapped=mapped_comps,
            n_same_species_absent=same_sp, n_same_genus_absent=same_ge,
            polymorphic=int(n_abs > 0), strongest_relatedness=related,
            evidence_source=info["source"],
            island_absent_comparators=";".join(info["comps"][:25]))
        )
    pa = pd.DataFrame(rows)
    pa.to_csv(os.path.join(outdir, "island_presence_absence.tsv"), sep="\t", index=False)

    # summary by class
    def summarize(sub):
        n = len(sub)
        return dict(
            n_islands=n,
            polymorphic=int(sub["polymorphic"].sum()),
            pct_polymorphic=round(100 * sub["polymorphic"].mean(), 1) if n else np.nan,
            same_species_occurrences=int((sub["n_same_species_absent"] > 0).sum()),
            same_genus_occurrences=int((sub["n_same_genus_absent"] > 0).sum()),
            total_present_absent_pairs=int(sub["n_island_absent"].sum()),
            median_absent_strains=float(sub.loc[sub.polymorphic == 1, "n_island_absent"].median()
                                        if (sub.polymorphic == 1).any() else 0))
    srows = []
    for cls_name, sub in list(pa.groupby("mge_class")) + [("ALL", pa)]:
        d = summarize(sub); d = {"mge_class": cls_name, **d}; srows.append(d)
    summ = pd.DataFrame(srows).sort_values("n_islands", ascending=False)
    summ.to_csv(os.path.join(outdir, "presence_absence_summary.tsv"), sep="\t", index=False)

    pl = pa[pa["mge_class"] == "plasmid"]
    target = pl if len(pl) else pa

    # ---- fig 1: how many strains lack each (plasmid) island ----
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    v = pd.to_numeric(target.loc[target.polymorphic == 1, "n_island_absent"], errors="coerce").dropna()
    if len(v):
        mx = int(min(v.max(), 50))
        ax.hist(np.clip(v, 0, 50), bins=np.arange(0, mx + 2) - 0.5, color=COL["bar"],
                edgecolor=COL["dark"], linewidth=0.3)
        ax.axvline(v.median(), ls="--", color=COL["none"], lw=1, label=f"median = {v.median():.0f}")
        ax.legend(fontsize=8, frameon=False)
    ax.set_xlabel("strains with the empty integration site (island absent)")
    ax.set_ylabel("plasmid islands" if len(pl) else "islands")
    ax.set_title("Present/absent polymorphism: strains lacking each plasmid island")
    save(fig, outdir, "fig_pa_01_absent_strain_spectrum")

    # ---- fig 2: occurrence by relatedness of the absent strain ----
    order = ["same_species", "same_genus", "cross_taxon_or_unmapped", "no_absent_comparator"]
    cols = [COL["sp"], COL["gen"], COL["fam"], COL["none"]]
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    counts = [int((target["strongest_relatedness"] == k).sum()) for k in order]
    ax.bar(range(4), counts, color=cols, edgecolor=COL["dark"], linewidth=0.4)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["same\nspecies", "same\ngenus", "cross-taxon\nor unmapped", "no absent\ncomparator"], fontsize=8)
    for i, c in enumerate(counts):
        tot = len(target)
        ax.text(i, c, f" {c}\n({c/tot:.0%})" if tot else str(c), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("plasmid islands" if len(pl) else "islands")
    ax.set_ylim(0, max(counts) * 1.18 if counts and max(counts) else 1)
    ax.set_title("Present-in-host / absent-in-other-strain, by relatedness of the empty-site strain")
    save(fig, outdir, "fig_pa_02_occurrence_by_relatedness")

    # console
    print("== island presence/absence (occupied vs empty site) ==")
    print(f"evidence source: {source}")
    print(summ.to_string(index=False))
    if len(pl):
        poly = int(pl["polymorphic"].sum()); ss = int((pl["n_same_species_absent"] > 0).sum())
        print(f"\nPLASMID islands: {len(pl)} | polymorphic (>=1 strain lacks it): {poly} "
              f"({100*poly/len(pl):.1f}%) | with a SAME-SPECIES empty-site strain: {ss} "
              f"({100*ss/len(pl):.1f}%)")
    print(f"outputs -> {outdir}")
    return pa, summ


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    # 3 plasmid islands in 3 hosts; reblast status gives island-absent comparators
    isl = pd.DataFrame({
        "genome": ["g1", "g2", "g3"], "accession": ["GCA_000000001.1", "GCA_000000002.1", "GCA_000000003.1"],
        "island_id": ["NoNick.7.K", "NoNick.9.M", "NoNick.3.A"],
        "site": ["tRNA-Arg", "tRNA-Ser", "tRNA-Pro"], "qc_pass": ["1", "1", "1"],
        "example_ref": ["GCA_000000009.1", "", ""]})
    cls = pd.DataFrame({"accession": isl.accession, "island_id": isl.island_id, "mge_class": "plasmid"})
    # status: i1 absent in a conspecific (same sp as host1) + a cross-species; i2 absent in same-genus; i3 none
    status = pd.DataFrame([
        ["NoNick.7.K", "g1", "GCA_000000001.1", "GCA_000000010.1", "island_absent"],
        ["NoNick.7.K", "g1", "GCA_000000001.1", "GCA_000000011.1", "island_absent"],
        ["NoNick.9.M", "g2", "GCA_000000002.1", "GCA_000000020.1", "island_absent"],
        ["NoNick.9.M", "g2", "GCA_000000002.1", "GCA_000000021.1", "interrupted"],
    ], columns=["island_id", "genome", "accession", "ref_subject", "status"])
    # taxonomy: host1 + its two absent comps are same species; host2 + comp20 same genus diff species
    def tx(sp, ge="G", fa="F"):
        return f"d__Archaea;p__P;c__C;o__O;f__{fa};g__{ge};s__{sp}"
    meta = pd.DataFrame({
        "accession": ["GB_GCA_000000001.1", "GB_GCA_000000010.1", "GB_GCA_000000011.1",
                      "GB_GCA_000000002.1", "GB_GCA_000000020.1", "GB_GCA_000000003.1"],
        "gtdb_taxonomy": [tx("Halorubrum ezzemoulense", "Halorubrum"),
                          tx("Halorubrum ezzemoulense", "Halorubrum"),
                          tx("Halorubrum ezzemoulense", "Halorubrum"),
                          tx("Haloferax volcanii", "Haloferax"),
                          tx("Haloferax gibbonsii", "Haloferax"),
                          tx("Methanosarcina mazei", "Methanosarcina")]})
    ip = os.path.join(d, "i.tsv"); isl.to_csv(ip, sep="\t", index=False)
    cp = os.path.join(d, "c.tsv"); cls.to_csv(cp, sep="\t", index=False)
    sp = os.path.join(d, "s.tsv"); status.to_csv(sp, sep="\t", index=False)
    mp = os.path.join(d, "m.tsv"); meta.to_csv(mp, sep="\t", index=False)
    pa, summ = run(ip, sp, None, cp, mp, None, os.path.join(d, "out"))
    rec = pa.set_index("island_id")
    assert rec.loc["NoNick.7.K", "n_island_absent"] == 2 and rec.loc["NoNick.7.K", "n_same_species_absent"] == 2
    assert rec.loc["NoNick.7.K", "strongest_relatedness"] == "same_species"
    assert rec.loc["NoNick.9.M", "n_island_absent"] == 1 and rec.loc["NoNick.9.M", "strongest_relatedness"] == "same_genus"
    assert rec.loc["NoNick.3.A", "polymorphic"] == 0 and rec.loc["NoNick.3.A", "strongest_relatedness"] == "no_absent_comparator"
    # fallback to example_ref when no reblast: only i1 has an example_ref
    pa2, _ = run(ip, None, None, cp, mp, None, os.path.join(d, "out2"))
    r2 = pa2.set_index("island_id")
    assert r2.loc["NoNick.7.K", "polymorphic"] == 1, r2.loc["NoNick.7.K"].to_dict()
    assert r2.loc["NoNick.9.M", "polymorphic"] == 0, "empty example_ref must not count as a comparator"
    assert r2.loc["NoNick.3.A", "polymorphic"] == 0
    # comparator id normalization + nuccore->assembly map resolution
    sp_nk, ge_nk = tax_maps(mp)
    assert normalize_subject("gb|CP070332.2|") == "CP070332.2"
    assert normalize_subject("emb|AM774415.1| desc") == "AM774415.1"
    assert comparator_species("GCA_000000010.1", None, sp_nk, ge_nk)[0] == "Halorubrum ezzemoulense"
    gmap = {"CP070332.2": "GCA_000000010.1"}   # contig -> a Halorubrum ezzemoulense assembly
    assert comparator_species("gb|CP070332.2|", gmap, sp_nk, ge_nk)[0] == "Halorubrum ezzemoulense"
    assert comparator_species("gb|CP070332.2|", None, sp_nk, ge_nk) == (None, None)  # unmapped without the map
    assert os.path.exists(os.path.join(d, "out", "fig_pa_02_occurrence_by_relatedness.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from mi_common.unvalidated import guard
    guard("aggregate_island_presence_absence.py", [
        "reads the pre-fix re-BLAST vocabulary (status 'interrupted', contig-level ref_subject); the fixed island_reblast.py reports site_state and ref_accession, so interrupted/occupied counts would be silently wrong",
        'joins GTDB metadata through a numeric accession key (nkey): pipeline genome ids such as G0010_i1 yield no key (the EA-02/EA-06 defect of the extra analyses)',
        'keys islands by island_id alone (pre island_uid; TIGER ids repeat across genomes)',
        "default paths belong to another project's layout (island_analysis/...)",
    ])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--islands", default="island_calls.tsv", help="collect_islands.py output (one row per island)")
    ap.add_argument("--reblast-status", default="", help="island_reblast.py --out-status (richest; per island x reference)")
    ap.add_argument("--reblast-summary", default="", help="island_reblast.py --out-summary (per island counts)")
    ap.add_argument("--classification", default="", help="island_mge_classification.tsv (to restrict to plasmid)")
    ap.add_argument("--meta", default="data/metadata/ar53_metadata_r232.tsv", help="GTDB ar53 metadata")
    ap.add_argument("--genome-map", default="", help="optional TSV: comparator_subject_id <tab> accession")
    ap.add_argument("--outdir", default="island_analysis/island_plasmid_comparison/presence_absence")
    ap.add_argument("--keep-rejects", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        run(a.islands, a.reblast_status or None, a.reblast_summary or None,
            a.classification or None, a.meta, a.genome_map or None, a.outdir,
            drop_rejects=not a.keep_rejects)
