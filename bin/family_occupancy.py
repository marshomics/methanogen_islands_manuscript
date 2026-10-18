#!/usr/bin/env python3
"""
family_occupancy.py
===================

For each island family: which analysed genomes CARRY it, which provably LACK it (the empty cognate insertion
site is present), which have the site OCCUPIED by something else, and which could not be assessed.

Inputs
  --families     island_families.tsv (cluster_islands.py; keyed by island_uid)
  --island-calls island_calls.tsv (default: next to --status). Carriers are the genomes with a called island of
                 the family, keyed by (accession, island_id) (CS-11); the calls also locate occupants.
  --status       island_reference_status.tsv (island_reblast.py): per focal island and reference contig, the
                 flank re-BLAST outcome (island_absent, interrupted, one_flank_only(L|R), inverted, ...)
  --genome-table analysed universe (status ok/no_islands; contract section 2)
  --metadata     enables carriage tests (with --group-cols, default species,location)
  Subjects of the re-BLAST are mapped to genomes as contract section 1 specifies: a ``ref_accession`` column when
  present, else ``<accession>__<contig>`` subject ids (keys.split_uid). Legacy subject ids without the separator
  need --contig-map (contig<TAB>accession) or --genome-dir (contig headers of the assemblies); a contig id that
  occurs in two assemblies is an error, never last-file-wins (CS-13). An unresolvable subject is an error.

Site outcome per member island and target genome
  empty      island_absent: flanks collinear and adjacent (empty att site)
  same       interrupted, and a called island OF THE SAME FAMILY in the target genome overlaps the flank gap
  other      interrupted, and called island(s) of other families overlap the gap (occupant families recorded)
  unknown    interrupted, no called island overlaps the gap (uncalled insert, or no island at all)
  ambiguous  one flank only, inverted, or any other outcome
An occupant overlaps when the intersection covers >= --min-occupant-overlap (default 0.5) of the shorter of
gap and island. Every interrupted row and its verdict is listed in site_occupants.tsv.

State per (family, genome)
  present             the genome has a called island of the family
  absent_empty_site   >= 1 empty member site and no occupied member site      [defensible absence]
  occupied_by_other   only occupied member sites, all occupied by verified other families
  occupied_unknown    occupied member site(s) without a called occupant (no empty site)
  mixed               empty at some member sites, occupied at others
  ambiguous           only ambiguous outcomes
  not_assessed        no re-BLAST row links the genome to the family's member islands

Carriage tests (CS-12): per family and grouping factor, genomes 'present' vs 'absent_empty_site' only (occupied,
mixed, ambiguous and not-assessed genomes are excluded and counted per group); group labels permuted among
genomes within strata of the other factors; Mantel-Haenszel odds ratio with 95% CI; one row per test for
two-level factors; groups with fewer than 3 genomes are descriptive only. Assessability (both flanks located,
i.e. empty or occupied) among non-carriers is reported per group with a Fisher p, because flank similarity, and
so assessability, is higher within the carriers' species.

Outputs (--outdir): family_genome_occupancy_long.tsv, family_occupancy_matrix.tsv (P present, A empty-site
absent, O occupied by other family, U occupied unknown, M mixed, X ambiguous, . not assessed),
family_occupancy_summary.tsv, site_occupants.tsv, family_carriage_by_group.tsv (with --metadata),
metadata_join_report.tsv.

Self-test:  python3 family_occupancy.py --selftest
"""

import argparse
import glob
import gzip
import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import stats  # noqa: E402
from mi_common import status as mstatus  # noqa: E402
import cluster_islands as ci  # noqa: E402
import compare_groups as cg  # noqa: E402

STATE_CODE = {"present": "P", "absent_empty_site": "A", "occupied_by_other": "O", "occupied_unknown": "U",
              "mixed": "M", "ambiguous": "X", "not_assessed": "."}
STATES = list(STATE_CODE)
OUTPUTS = ("family_genome_occupancy_long.tsv", "family_occupancy_matrix.tsv", "family_occupancy_summary.tsv",
           "site_occupants.tsv", "family_carriage_by_group.tsv", "metadata_join_report.tsv")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ------------------------------------------------------------------------------ contig -> genome (CS-13)
def contig_map_from_dir(genome_dir):
    """{contig_id: accession} from the '>' lines of the assemblies; duplicated contig ids are an error."""
    files = []
    for ext in ("*.fna", "*.fa", "*.fasta", "*.fas", "*.fna.gz", "*.fa.gz", "*.fasta.gz", "*.fas.gz"):
        files += glob.glob(os.path.join(genome_dir, ext))
    if not files:
        raise ValueError(f"no assemblies in {genome_dir}")
    c2a, dups = {}, {}
    gids = {}
    for fp in sorted(files):
        acc = mio.norm_acc(fp)
        if acc in gids:
            raise ValueError(f"two assemblies give genome id {acc!r}: {gids[acc]} and {fp}")
        gids[acc] = fp
        with opener(fp) as fh:
            for line in fh:
                if line.startswith(">"):
                    cid = line[1:].split()[0] if line[1:].split() else ""
                    if cid in c2a and c2a[cid] != acc:
                        dups.setdefault(cid, {c2a[cid]}).add(acc)
                    c2a[cid] = acc
    if dups:
        ex = "; ".join("%s in %s" % (k, ",".join(sorted(v))) for k, v in list(dups.items())[:5])
        raise ValueError(f"{len(dups)} contig id(s) occur in more than one assembly ({ex}); re-BLAST subjects "
                         "cannot be assigned to a genome. Rebuild the reference DB with <accession>__<contig> ids "
                         "(contract section 1).")
    return c2a


def contig_map_from_file(path):
    t = mio.read_tsv(path)
    if t.shape[1] < 2:
        raise ValueError(f"{path}: need two columns (contig, accession)")
    c, a = t.columns[0], t.columns[1]
    t[a] = t[a].map(mio.norm_acc)
    d = t.groupby(c)[a].nunique()
    if (d > 1).any():
        raise ValueError(f"{path}: contig id(s) mapped to more than one accession: {list(d[d > 1].index)[:5]}")
    return dict(zip(t[c], t[a]))


def resolve_subjects(st, c2a):
    """Add target_accession and target_contig to the status table; unresolvable subjects are an error."""
    acc_col = next((c for c in ("ref_accession", "subject_accession") if c in st.columns), None)
    tacc, tcon, bad = [], [], []
    for subj, ra in zip(st["ref_subject"], st[acc_col] if acc_col else [""] * len(st)):
        subj = str(subj).strip()
        a = c = None
        if keys.SEP in subj:
            a, c = keys.split_uid(subj)
        elif ra:
            a, c = mio.norm_acc(ra), subj
        elif subj in c2a:
            a, c = c2a[subj], subj
        if a is None:
            bad.append(subj)
        if ra and a is not None and mio.norm_acc(ra) != a:
            raise ValueError(f"subject {subj!r}: {acc_col} {ra!r} disagrees with the subject id")
        tacc.append(a); tcon.append(c)
    if bad:
        u = sorted(set(bad))
        raise ValueError(f"{len(u)} re-BLAST subject(s) cannot be assigned to a genome, e.g. {u[:5]}: the reference "
                         "DB should name contigs <accession>__<contig>; for older runs pass --contig-map or "
                         "--genome-dir")
    out = st.copy()
    out["target_accession"] = tacc
    out["target_contig"] = tcon
    return out


# ------------------------------------------------------------------------------ occupant check (CS-11)
def flank_gap(row):
    """(start, end) of the gap between the two flank hits on the subject, or None."""
    try:
        a = sorted([int(float(row["l_sstart"])), int(float(row["l_send"]))])
        b = sorted([int(float(row["r_sstart"])), int(float(row["r_send"]))])
    except (KeyError, ValueError, TypeError):
        return None
    lo, hi = (a, b) if a[1] <= b[1] else (b, a)
    g0, g1 = lo[1] + 1, hi[0] - 1
    return (g0, g1) if g1 >= g0 else None


def occupants(gap, contig, calls_t, min_overlap):
    """Called islands of the target genome on ``contig`` overlapping the gap enough."""
    if gap is None or calls_t is None:
        return []
    g0, g1 = gap
    sub = calls_t[calls_t["replicon"] == contig]
    out = []
    for r in sub.itertuples():
        s, e = sorted((int(r.start), int(r.end)))
        ov = min(g1, e) - max(g0, s) + 1
        if ov <= 0:
            continue
        frac = ov / min(g1 - g0 + 1, e - s + 1)
        if frac >= min_overlap:
            out.append(r.island_uid)
    return out


def site_outcomes(fams, calls, st, min_overlap):
    """One row per (focal member island, target genome) re-BLAST row with the site verdict."""
    fam_of = dict(zip(fams["island_uid"], fams["family_id"]))
    calls_by = {a: g for a, g in calls.groupby("accession")}
    rows = []
    for r in st.to_dict("records"):
        focal, tgt = r["focal_uid"], r["target_accession"]
        f = fam_of[focal]
        status = r["status"]
        occ, verdict, gap, note = [], "ambiguous", None, ""
        if status == "island_absent":
            verdict = "empty"
        elif status == "interrupted":
            gap = flank_gap(r)
            rep = pd.to_numeric(r.get("gap_bp", ""), errors="coerce")
            if gap is None:
                verdict, note = "unknown", "flank coordinates missing"
            else:
                glen = gap[1] - gap[0] + 1
                if np.isfinite(rep) and abs(glen - rep) > max(50, 0.1 * rep):
                    verdict, note = "unknown", f"gap from coordinates ({glen} bp) disagrees with gap_bp ({int(rep)})"
                else:
                    occ = occupants(gap, r["target_contig"], calls_by.get(tgt), min_overlap)
                    ofam = sorted({fam_of[o] for o in occ})
                    verdict = "same" if f in ofam else ("other" if ofam else "unknown")
        rows.append({"family_id": f, "focal_island_uid": focal, "target_accession": tgt,
                     "target_contig": r["target_contig"], "reblast_status": status,
                     "gap_start": gap[0] if gap else "", "gap_end": gap[1] if gap else "",
                     "occupant_island_uids": ";".join(occ), "occupant_families": ";".join(sorted({fam_of[o] for o in occ})),
                     "verdict": verdict, "note": note})
    return pd.DataFrame(rows, columns=["family_id", "focal_island_uid", "target_accession", "target_contig",
                                       "reblast_status", "gap_start", "gap_end", "occupant_island_uids",
                                       "occupant_families", "verdict", "note"])


def resolve_states(fams, calls, sites, universe):
    """{family: {accession: dict(state, counts, occupant families, evidence)}}."""
    carriers = calls.merge(fams[["island_uid", "family_id"]], on="island_uid").groupby("family_id")["accession"] \
        .apply(set).to_dict()
    by = {k: g for k, g in sites.groupby(["family_id", "target_accession"])} if len(sites) else {}
    out = {}
    for f in sorted(fams["family_id"].unique()):
        states = {}
        for acc in universe:
            g = by.get((f, acc))
            cnt = {v: int((g["verdict"] == v).sum()) if g is not None else 0
                   for v in ("empty", "same", "other", "unknown", "ambiguous")}
            ofam = sorted({x for s in (g["occupant_families"] if g is not None else []) for x in s.split(";") if x})
            ev = ";".join(sorted("%s:%s" % (a, b) for a, b in zip(g["focal_island_uid"], g["verdict"]))) \
                if g is not None else ""
            if acc in carriers.get(f, set()):
                st = "present"
            elif cnt["same"]:
                raise RuntimeError(f"internal: {acc} has a called {f} island at a member site but is not a carrier")
            elif cnt["empty"] and (cnt["other"] or cnt["unknown"]):
                st = "mixed"
            elif cnt["empty"]:
                st = "absent_empty_site"
            elif cnt["unknown"]:
                st = "occupied_unknown"
            elif cnt["other"]:
                st = "occupied_by_other"
            elif cnt["ambiguous"]:
                st = "ambiguous"
            else:
                st = "not_assessed"
            states[acc] = {"state": st, **{"n_sites_" + k: v for k, v in cnt.items()},
                           "occupant_families": ";".join(x for x in ofam if x != f), "evidence": ev}
        out[f] = states
    return out


# ------------------------------------------------------------------------------ carriage tests (CS-12)
ASSESSED = ("absent_empty_site", "occupied_by_other", "occupied_unknown", "mixed")


def carriage_tests(occ, design, group_cols, perm=999, seed=0):
    rows = []
    d0 = design.set_index("accession")
    for factor in group_cols:
        others = [g for g in group_cols if g != factor]
        sub, _nm = cg.complete_rows(design, [factor] + others)
        for f, states in occ.items():
            st = pd.Series({a: states[a]["state"] for a in sub["accession"]})
            df = sub.assign(state=sub["accession"].map(st))
            n_present = int((df["state"] == "present").sum())
            if n_present == 0:
                continue
            test = df[df["state"].isin(["present", "absent_empty_site"])].copy()
            test["y"] = (test["state"] == "present").astype(int)
            for lv, ref in cg.tested_levels(sub[factor].unique()):
                in_lv = df[factor] == lv
                in_ref = (df[factor] != lv) if ref == "rest" else (df[factor] == ref)
                r = cg.stratified_binary_test(test, "y", factor, lv, ref, others, perm, seed)
                nc_lv = df[in_lv & (df["state"] != "present")]
                nc_ref = df[in_ref & (df["state"] != "present")]
                al, ar = int(nc_lv["state"].isin(ASSESSED).sum()), int(nc_ref["state"].isin(ASSESSED).sum())
                ap = stats.fisher_2x2(al, len(nc_lv) - al, ar, len(nc_ref) - ar)["p"] \
                    if len(nc_lv) and len(nc_ref) else math.nan
                row = {"factor": factor, "family_id": f, "group": lv, "reference": ref,
                       "present_level": r["positive_level"], "empty_site_absent_level": r["n_level"] - r["positive_level"],
                       "present_reference": r["positive_reference"],
                       "empty_site_absent_reference": r["n_reference"] - r["positive_reference"]}
                for s in ("occupied_by_other", "occupied_unknown", "mixed", "ambiguous", "not_assessed"):
                    row["excluded_%s_level" % s] = int((df[in_lv]["state"] == s).sum())
                    row["excluded_%s_reference" % s] = int((df[in_ref]["state"] == s).sum())
                row.update({"noncarriers_assessed_level": al, "noncarriers_level": len(nc_lv),
                            "noncarriers_assessed_reference": ar, "noncarriers_reference": len(nc_ref),
                            "assessability_fisher_p": ap})
                for k in ("prop_level", "prop_level_ci_low", "prop_level_ci_high", "prop_reference",
                          "prop_reference_ci_low", "prop_reference_ci_high", "or_mh", "or_mh_ci_low", "or_mh_ci_high",
                          "or_marginal", "or_marginal_ci_low", "or_marginal_ci_high", "strata",
                          "n_strata_informative", "p", "permutations", "note"):
                    row[k] = r.get(k)
                rows.append(row)
    out = pd.DataFrame(rows)
    if len(out):
        out["q_BH"] = stats.bh(out["p"].values)
        out["test"] = ("present vs empty-site absent only; group labels permuted among genomes within strata "
                       "of the other factors")
    return out


# ------------------------------------------------------------------------------ run
def load_calls(path):
    calls = mio.read_tsv(path)
    for c in ("accession", "island_id", "replicon", "start", "end"):
        if c not in calls.columns:
            raise ValueError(f"{path}: island calls lack column {c!r}")
    calls["accession"] = calls["accession"].map(mio.norm_acc)
    if "qc_pass" in calls.columns:
        fail = ~calls["qc_pass"].astype(str).str.strip().str.lower().isin(["1", "yes", "true", "y", "pass", ""])
        if fail.any():
            print(f"NOTE: {int(fail.sum())} island(s) with qc_pass != 1 left out", file=sys.stderr)
            calls = calls[~fail].copy()
    calls = keys.add_uid(calls)
    keys.assert_unique(calls["island_uid"], f"island_uid in {path}")
    return calls


def run(args):
    os.makedirs(args.outdir, exist_ok=True)
    for f in OUTPUTS:
        p = os.path.join(args.outdir, f)
        if os.path.exists(p):
            os.remove(p)
    fams = ci.read_island_families(args.families)
    calls_path = args.island_calls or os.path.join(os.path.dirname(os.path.abspath(args.status)), "island_calls.tsv")
    if not os.path.isfile(calls_path):
        raise ValueError(f"island calls not found ({calls_path}); pass --island-calls (carriers and occupants are "
                         "taken from the calls, CS-11)")
    calls = load_calls(calls_path)
    miss, extra = sorted(set(calls["island_uid"]) - set(fams["island_uid"])), \
        sorted(set(fams["island_uid"]) - set(calls["island_uid"]))
    if miss or extra:
        raise ValueError(f"families table and island calls disagree: {len(miss)} called island(s) without a family "
                         f"{miss[:5]}, {len(extra)} family member(s) not in the calls {extra[:5]}")
    st = mio.read_tsv(args.status)
    for c in ("island_id", "accession", "ref_subject", "status"):
        if c not in st.columns:
            raise ValueError(f"{args.status}: lacks column {c!r}")
    st["accession"] = st["accession"].map(mio.norm_acc)
    st = keys.add_uid(st).rename(columns={"island_uid": "focal_uid"})
    unk = sorted(set(st["focal_uid"]) - set(fams["island_uid"]))
    if unk:
        raise ValueError(f"{args.status}: {len(unk)} focal island(s) are not in the families table, e.g. {unk[:5]}")
    c2a = {}
    if args.contig_map:
        c2a = contig_map_from_file(args.contig_map)
    elif args.genome_dir and not st["ref_subject"].astype(str).str.contains(keys.SEP, regex=False).all():
        c2a = contig_map_from_dir(args.genome_dir)
    st = resolve_subjects(st, c2a)

    design = None
    group_cols = [c.strip() for c in args.group_cols.split(",") if c.strip()]
    if args.genome_table:
        gt = mio.load_genome_table(args.genome_table)
        universe = sorted(mio.analysed_genomes(gt)["accession"])
        if args.metadata:
            design, gt, _ = cg.load_design(args.genome_table, args.metadata, group_cols, args.allow_missing_metadata,
                                           os.path.join(args.outdir, "metadata_join_report.tsv"))
    else:
        print("WARNING: no --genome-table: the genome universe is the carriers plus resolved re-BLAST subjects; "
              "genomes without islands that were never a re-BLAST subject are missing", file=sys.stderr)
        universe = sorted(set(calls["accession"]) | set(st["target_accession"]))
        if args.metadata:
            tmp = os.path.join(args.outdir, ".genome_table_universe.tsv")
            n_isl = calls.groupby("accession").size()
            mio.write_tsv_atomic(pd.DataFrame({"accession": universe, "status": "ok",
                                               "n_islands": [int(n_isl.get(a, 0)) for a in universe]}), tmp)
            try:
                design, gt, _ = cg.load_design(tmp, args.metadata, group_cols, args.allow_missing_metadata,
                                               os.path.join(args.outdir, "metadata_join_report.tsv"))
            finally:
                os.remove(tmp)
    uset = set(universe)
    out_calls = sorted(set(calls["accession"]) - uset)
    if out_calls:
        print(f"WARNING: {len(out_calls)} carrier genome(s) are not in the analysed universe and are left out: "
              f"{out_calls[:5]}", file=sys.stderr)
        calls = calls[calls["accession"].isin(uset)]
        fams = fams[fams["island_uid"].isin(set(calls["island_uid"]))]
        st = st[st["focal_uid"].isin(set(fams["island_uid"]))]
    n_rows = len(st)
    outside = ~st["target_accession"].isin(uset)
    self_rows = st["target_accession"] == st["accession"]
    if outside.any():
        print(f"NOTE: {int(outside.sum())} of {n_rows} re-BLAST rows refer to genomes outside the analysed universe "
              f"({st.loc[outside, 'target_accession'].nunique()} genomes, e.g. external references); not used",
              file=sys.stderr)
    st = st[~outside & ~self_rows]
    sites = site_outcomes(fams, calls, st, args.min_occupant_overlap)
    mio.write_tsv_atomic(sites, os.path.join(args.outdir, "site_occupants.tsv"))
    occ = resolve_states(fams, calls, sites, universe)
    order = sorted(occ, key=lambda f: (-sum(1 for s in occ[f].values() if s["state"] == "present"), f))
    long_rows = []
    for f in order:
        for acc in universe:
            s = occ[f][acc]
            long_rows.append({"family_id": f, "accession": acc, **s})
    mio.write_tsv_atomic(pd.DataFrame(long_rows), os.path.join(args.outdir, "family_genome_occupancy_long.tsv"))
    mat = pd.DataFrame([[STATE_CODE[occ[f][a]["state"]] for a in universe] for f in order], columns=universe)
    mat.insert(0, "family_id", order)
    mio.write_tsv_atomic(mat, os.path.join(args.outdir, "family_occupancy_matrix.tsv"))
    summ = pd.DataFrame([{"family_id": f, "n_genomes_total": len(universe),
                          **{"n_" + s: sum(1 for v in occ[f].values() if v["state"] == s) for s in STATES}}
                         for f in order])
    mio.write_tsv_atomic(summ, os.path.join(args.outdir, "family_occupancy_summary.tsv"))
    vc = sites["verdict"].value_counts().to_dict() if len(sites) else {}
    print("families: %d  genomes: %d  re-BLAST rows used: %d  site verdicts: %s"
          % (len(occ), len(universe), len(sites), vc), file=sys.stderr)
    if design is not None:
        ct = carriage_tests(occ, design, group_cols, args.perm, args.seed)
        mio.write_tsv_atomic(ct, os.path.join(args.outdir, "family_carriage_by_group.tsv"))
        if len(ct):
            print("carriage contrasts: %d rows, %d tested, %d with q<0.05"
                  % (len(ct), int(ct["p"].notna().sum()), int((ct["q_BH"] < 0.05).sum())), file=sys.stderr)
    print("outputs in %s/  (matrix codes: P present, A empty-site absent, O occupied by another family, U occupied "
          "by an uncalled insert, M mixed, X ambiguous, . not assessed)" % args.outdir)
    return 0


def selftest():
    fams = pd.DataFrame({"island_uid": ["A__i1", "B__i1", "A__i9", "D__k1"], "accession": ["A", "B", "A", "D"],
                         "island_id": ["i1", "i1", "i9", "k1"], "family_id": ["f1", "f1", "f2", "f3"]})
    calls = pd.DataFrame({"island_uid": ["A__i1", "B__i1", "A__i9", "D__k1"], "accession": ["A", "B", "A", "D"],
                          "replicon": ["A_c1", "B_c1", "A_c1", "D_c1"], "start": [100, 200, 5000, 1000],
                          "end": [1100, 1200, 6000, 2000]})
    st = pd.DataFrame([
        {"focal_uid": "A__i1", "accession": "A", "target_accession": "C", "target_contig": "C_c1", "status": "island_absent"},
        {"focal_uid": "A__i1", "accession": "A", "target_accession": "D", "target_contig": "D_c1", "status": "interrupted",
         "l_sstart": 800, "l_send": 999, "r_sstart": 2001, "r_send": 2200, "gap_bp": 1001},
        {"focal_uid": "A__i1", "accession": "A", "target_accession": "B", "target_contig": "B_c1", "status": "interrupted",
         "l_sstart": 1, "l_send": 199, "r_sstart": 1201, "r_send": 1400, "gap_bp": 1001},
        {"focal_uid": "B__i1", "accession": "B", "target_accession": "E", "target_contig": "E_c1", "status": "interrupted",
         "l_sstart": 1, "l_send": 100, "r_sstart": 3101, "r_send": 3200, "gap_bp": 3000},
        {"focal_uid": "B__i1", "accession": "B", "target_accession": "F", "target_contig": "F_c1",
         "status": "one_flank_only(L)"}])
    sites = site_outcomes(fams, calls, st, 0.5)
    v = dict(zip(sites["target_accession"], sites["verdict"]))
    assert v == {"C": "empty", "D": "other", "B": "same", "E": "unknown", "F": "ambiguous"}, v
    occ = resolve_states(fams, calls, sites, ["A", "B", "C", "D", "E", "F", "G"])
    s1 = {a: occ["f1"][a]["state"] for a in "ABCDEFG"}
    assert s1 == {"A": "present", "B": "present", "C": "absent_empty_site", "D": "occupied_by_other",
                  "E": "occupied_unknown", "F": "ambiguous", "G": "not_assessed"}, s1
    assert occ["f1"]["D"]["occupant_families"] == "f3"
    print("SELFTEST PASS (empty/same/other/unknown/ambiguous verdicts; carriers from calls)")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", help="island_families.tsv from cluster_islands.py")
    ap.add_argument("--status", help="island_reference_status.tsv from island_reblast.py")
    ap.add_argument("--island-calls", default="", help="island_calls.tsv [next to --status]")
    ap.add_argument("--genome-table", default="")
    ap.add_argument("--genome-dir", help="input assemblies (contig ids of legacy re-BLAST subjects)")
    ap.add_argument("--contig-map", help="contig<TAB>accession table (alternative to --genome-dir)")
    ap.add_argument("--metadata", help="metadata table; enables carriage tests")
    ap.add_argument("--group-cols", default="species,location")
    ap.add_argument("--allow-missing-metadata", action="store_true")
    ap.add_argument("--min-occupant-overlap", type=float, default=0.5)
    ap.add_argument("--perm", type=int, default=999)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default="results/family_occupancy")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.families or not args.status:
        ap.error("--families and --status are required (or use --selftest)")
    return run(args)


def _run():
    try:
        mstatus.run_main(main)
    except cg.UsageError as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_USAGE)
    except (ValueError, RuntimeError) as e:
        print(f"ERROR: {e}", file=sys.stderr, flush=True)
        sys.exit(mstatus.EXIT_ERROR)


if __name__ == "__main__":
    _run()
