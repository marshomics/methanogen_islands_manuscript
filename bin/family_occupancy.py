#!/usr/bin/env python3
"""
family_occupancy.py
===================

Answer, defensibly and at genome level: for each island family, which input genomes
CARRY it, and which input genomes provably LACK it (the empty cognate insertion site is
present) versus have the site OCCUPIED by something else versus could not be assessed.

It joins two existing pipeline outputs:
  * cluster_islands.py   island_families.tsv      (which genomes share an island family)
  * island_reblast.py    island_reference_status.tsv  (per-island flank re-BLAST: at each
                          reference LOCUS, is the island absent / interrupted / inverted?)
and resolves the re-BLAST results — which are reported per reference *contig* — to genome
accessions using the input assemblies' contig headers.

Per (family, genome) state, by strongest evidence across the family's member islands:
  present            the genome carries a member island of the family
  absent_empty_site  >=1 member island maps the genome's locus as `island_absent`
                     (flanks collinear & adjacent → empty att site)  [defensible absence]
  occupied_by_other  the locus is present but `interrupted` (a different insertion there),
                     with no member island showing an empty site
  mixed              empty at some member sites, occupied at others (family members can use
                     different integration sites — reported, not hidden)
  ambiguous          only inverted/overlap/one-flank evidence
  not_assessed       no re-BLAST hit linking this genome to the family's loci

Why this is the right test: `island_absent` is a positively identified empty insertion
site (the same attB logic TIGER uses to call an island), so it distinguishes a genome that
truly lacks the island from one where the island simply was not detected. A "0" in the
family presence/absence matrix alone cannot make that distinction.

Outputs (in --outdir):
  family_genome_occupancy_long.tsv   family_id, accession, state, member-island evidence
  family_occupancy_matrix.tsv        family x genome state matrix (P/A/O/M/X/.)
  family_occupancy_summary.tsv       per family: n carrying / empty-site / occupied / ...
  family_carriage_by_group.tsv       (with --metadata) present vs confirmed-absent per
                                     species/location, Fisher exact + BH-FDR

Caveats: carriage requires the re-BLAST step (--reblast) and island clustering
(--cluster-islands); the empty-site call inherits island_reblast's flank thresholds
(identity, coverage, gap); and because family members may integrate at different sites,
the per-genome state is summarised across member islands with the counts retained.

Self-test:  python3 family_occupancy.py --selftest
"""

import argparse
import csv
import glob
import gzip
import os
import re
import sys

try:
    from scipy import stats as ss
except Exception:
    ss = None

STATE_CODE = {"present": "P", "absent_empty_site": "A", "occupied_by_other": "O",
              "mixed": "M", "ambiguous": "X", "not_assessed": "."}


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def acc_from_filename(fn):
    base = os.path.basename(fn)
    m = re.search(r"(GC[AF]_\d+\.\d+)", base)
    if m:
        return m.group(1)
    for ext in (".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta", ".gz"):
        if base.endswith(ext):
            return base[: -len(ext)]
    return base


def build_contig_map(genome_dir, pattern_exts=("*.fna", "*.fa", "*.fasta",
                                               "*.fna.gz", "*.fa.gz", "*.fasta.gz")):
    """contig header id -> genome accession, by reading only '>' lines of each assembly."""
    c2a = {}
    files = []
    for ext in pattern_exts:
        files += glob.glob(os.path.join(genome_dir, ext))
    for fp in files:
        acc = acc_from_filename(fp)
        try:
            with opener(fp) as fh:
                for line in fh:
                    if line.startswith(">"):
                        c2a[line[1:].split()[0]] = acc
        except OSError:
            continue
    return c2a


def read_tsv(path):
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd), (rd.fieldnames or [])


def bh_fdr(pvals):
    idx = [i for i, p in enumerate(pvals) if p == p]
    m = len(idx)
    q = [float("nan")] * len(pvals)
    if not m:
        return q
    order = sorted(idx, key=lambda i: pvals[i])
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1
        val = min(prev, pvals[i] * m / k)
        prev = val
        q[i] = val
    return q


def resolve_states(families, status_rows, c2a, all_accs):
    """Return {family_id: {accession: (state, n_abs, n_int, n_amb, evidence_islands)}}."""
    # member islands per family, keyed (accession, island_id)
    fam_members = {}                       # family_id -> list of (accession, island_id)
    fam_of = {}                            # (accession, island_id) -> family_id
    carriers = {}                          # family_id -> set(accession)
    for r in families:
        fid = r["family_id"]; acc = r.get("accession", ""); isl = r.get("island_id", "")
        fam_members.setdefault(fid, []).append((acc, isl))
        fam_of[(acc, isl)] = fid
        carriers.setdefault(fid, set()).add(acc)

    # index reblast status by the focal (accession, island_id)
    by_island = {}
    for r in status_rows:
        key = (r.get("accession", ""), r.get("island_id", ""))
        by_island.setdefault(key, []).append(r)

    out = {}
    for fid, members in fam_members.items():
        # collect, per other-genome accession, the per-member-island statuses
        per_acc = {}                       # acc -> dict(abs=set(isl), int=set(isl), amb=set(isl))
        for (m_acc, m_isl) in members:
            for r in by_island.get((m_acc, m_isl), []):
                subj = r.get("ref_subject", "")
                tgt = c2a.get(subj) or c2a.get(subj.split()[0]) or ""
                if not tgt or tgt == m_acc:
                    continue
                st = r.get("status", "")
                d = per_acc.setdefault(tgt, {"abs": set(), "int": set(), "amb": set()})
                if st == "island_absent":
                    d["abs"].add("%s:%s" % (m_acc, m_isl))
                elif st == "interrupted":
                    d["int"].add("%s:%s" % (m_acc, m_isl))
                else:
                    d["amb"].add("%s:%s" % (m_acc, m_isl))
        states = {}
        for acc in all_accs:
            if acc in carriers[fid]:
                states[acc] = ("present", 0, 0, 0, "")
                continue
            d = per_acc.get(acc)
            if not d:
                states[acc] = ("not_assessed", 0, 0, 0, "")
                continue
            na, ni, nm = len(d["abs"]), len(d["int"]), len(d["amb"])
            if na and ni:
                st = "mixed"
            elif na:
                st = "absent_empty_site"
            elif ni:
                st = "occupied_by_other"
            else:
                st = "ambiguous"
            ev = ";".join(sorted(d["abs"]) + ["!" + x for x in sorted(d["int"])])
            states[acc] = (st, na, ni, nm, ev)
        out[fid] = states
    return out


def carriage_tests(occ, meta, factors=("species", "location")):
    """present vs confirmed-absent (empty_site|occupied|mixed) per group; Fisher + BH."""
    rows = []
    if not meta:
        return rows
    for factor in factors:
        if not any(factor in m for m in meta.values()):
            continue
        pv = []; staged = []
        for fid, states in occ.items():
            groups = {}
            for acc, (st, *_n) in states.items():
                g = meta.get(acc, {}).get(factor)
                if g is None:
                    continue
                if st == "present":
                    cell = "present"
                elif st in ("absent_empty_site", "occupied_by_other", "mixed"):
                    cell = "absent"
                else:
                    continue                       # not_assessed/ambiguous excluded
                gg = groups.setdefault(g, {"present": 0, "absent": 0})
                gg[cell] += 1
            glist = [g for g in groups if (groups[g]["present"] + groups[g]["absent"]) > 0]
            tot_p = sum(groups[g]["present"] for g in glist)
            tot_a = sum(groups[g]["absent"] for g in glist)
            if len(glist) < 2 or tot_p < 1 or tot_a < 1:
                continue
            # 2xG table -> Fisher (2x2 collapse per group vs rest) per group, plus record
            for g in glist:
                a = groups[g]["present"]; b = groups[g]["absent"]
                c = tot_p - a; d = tot_a - b
                p = float("nan")
                if ss is not None:
                    try:
                        _or, p = ss.fisher_exact([[a, b], [c, d]])
                    except Exception:
                        p = float("nan")
                staged.append({"factor": factor, "family_id": fid, "group": g,
                               "present": a, "confirmed_absent": b,
                               "present_other": c, "absent_other": d, "p": p})
                pv.append(p)
        q = bh_fdr(pv)
        for r, qq in zip(staged, q):
            r["q_BH"] = qq
            rows.append(r)
    return rows


def write_outputs(outdir, occ, fam_summary_order, all_accs, carriage):
    os.makedirs(outdir, exist_ok=True)
    # long
    with open(os.path.join(outdir, "family_genome_occupancy_long.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family_id", "accession", "state", "n_member_islands_empty_site",
                    "n_member_islands_occupied", "n_member_islands_ambiguous", "evidence_islands"])
        for fid in fam_summary_order:
            for acc in all_accs:
                st, na, ni, nm, ev = occ[fid][acc]
                w.writerow([fid, acc, st, na, ni, nm, ev])
    # matrix
    with open(os.path.join(outdir, "family_occupancy_matrix.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family_id"] + all_accs)
        for fid in fam_summary_order:
            w.writerow([fid] + [STATE_CODE[occ[fid][acc][0]] for acc in all_accs])
    # summary
    with open(os.path.join(outdir, "family_occupancy_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family_id", "n_genomes_total", "n_present", "n_absent_empty_site",
                    "n_occupied_by_other", "n_mixed", "n_ambiguous", "n_not_assessed"])
        for fid in fam_summary_order:
            vals = [s[0] for s in occ[fid].values()]
            w.writerow([fid, len(all_accs),
                        vals.count("present"), vals.count("absent_empty_site"),
                        vals.count("occupied_by_other"), vals.count("mixed"),
                        vals.count("ambiguous"), vals.count("not_assessed")])
    # carriage stats
    if carriage:
        keys = ["factor", "family_id", "group", "present", "confirmed_absent",
                "present_other", "absent_other", "p", "q_BH"]
        with open(os.path.join(outdir, "family_carriage_by_group.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            for r in carriage:
                w.writerow(r)


def run(args):
    families, _ = read_tsv(args.families)
    status_rows, _ = read_tsv(args.status)
    if not families:
        sys.exit("no rows in %s" % args.families)
    c2a = {}
    if args.contig_map:
        for r, _ in [read_tsv(args.contig_map)]:
            for row in r:
                vals = list(row.values())
                if len(vals) >= 2:
                    c2a[vals[0]] = vals[1]
    elif args.genome_dir:
        c2a = build_contig_map(args.genome_dir)
    if not c2a:
        sys.stderr.write("WARN: no contig->accession map (pass --genome-dir or --contig-map); "
                         "re-BLAST subjects cannot be resolved to genomes — absence will be 'not_assessed'.\n")

    meta = {}
    if args.metadata:
        mrows, _ = read_tsv(args.metadata)
        for r in mrows:
            acc = r.get("accession") or (list(r.values())[0] if r else None)
            if acc:
                meta[acc] = r

    # universe of genomes: contig-map accessions ∪ family carriers ∪ metadata
    all_accs = set(c2a.values()) | {r.get("accession", "") for r in families if r.get("accession")}
    all_accs |= set(meta.keys())
    all_accs = sorted(a for a in all_accs if a)

    occ = resolve_states(families, status_rows, c2a, all_accs)
    # order families by carriage size desc
    order = sorted(occ, key=lambda f: (-sum(1 for s in occ[f].values() if s[0] == "present"), f))
    carriage = carriage_tests(occ, meta)
    write_outputs(args.outdir, occ, order, all_accs, carriage)

    # console summary
    multi = [f for f in occ if sum(1 for s in occ[f].values() if s[0] == "present") >= 2]
    with_absence = [f for f in occ if any(s[0] == "absent_empty_site" for s in occ[f].values())]
    print("families: %d  (multi-genome: %d)  genomes: %d" % (len(occ), len(multi), len(all_accs)))
    print("families with >=1 empty-site-confirmed absence: %d" % len(with_absence))
    if carriage:
        sig = [r for r in carriage if r.get("q_BH", 1) == r.get("q_BH", 1) and r["q_BH"] < 0.05]
        print("carriage contrasts tested: %d  (q<0.05: %d)" % (len(carriage), len(sig)))
    print("outputs in %s/  (matrix codes: P present, A empty-site absent, O occupied, M mixed, X ambiguous, . not assessed)" % args.outdir)
    return 0


def selftest():
    # family fam1 = islands in genomes A (iA) and B (iB); genomes C,D,E are non-members.
    families = [
        {"island_id": "iA", "accession": "A", "family_id": "fam_00001"},
        {"island_id": "iB", "accession": "B", "family_id": "fam_00001"},
        {"island_id": "iZ", "accession": "A", "family_id": "fam_00002"},
    ]
    # reblast: iA's flanks -> C empty (cA1), D interrupted (dA1); iB's flanks -> C empty (cB1), E one_flank
    status = [
        {"accession": "A", "island_id": "iA", "ref_subject": "cA1", "status": "island_absent"},
        {"accession": "A", "island_id": "iA", "ref_subject": "dA1", "status": "interrupted"},
        {"accession": "B", "island_id": "iB", "ref_subject": "cB1", "status": "island_absent"},
        {"accession": "B", "island_id": "iB", "ref_subject": "eB1", "status": "one_flank_only(L)"},
    ]
    c2a = {"cA1": "C", "dA1": "D", "cB1": "C", "eB1": "E"}
    all_accs = ["A", "B", "C", "D", "E"]
    occ = resolve_states(families, status, c2a, all_accs)
    f1 = occ["fam_00001"]
    assert f1["A"][0] == "present" and f1["B"][0] == "present", f1
    assert f1["C"][0] == "absent_empty_site", f1["C"]      # empty site from both iA and iB
    assert f1["D"][0] == "occupied_by_other", f1["D"]      # interrupted only
    assert f1["E"][0] == "ambiguous", f1["E"]              # one_flank only
    # mixed: a genome empty for one member, occupied for another
    status2 = status + [{"accession": "A", "island_id": "iA", "ref_subject": "eA9", "status": "island_absent"},
                        {"accession": "B", "island_id": "iB", "ref_subject": "eB9", "status": "interrupted"}]
    c2a2 = dict(c2a); c2a2["eA9"] = "E"; c2a2["eB9"] = "E"
    occ2 = resolve_states(families, status2, c2a2, all_accs)
    assert occ2["fam_00001"]["E"][0] == "mixed", occ2["fam_00001"]["E"]
    # carriage test wiring
    meta = {"A": {"species": "sp1", "location": "L1"}, "B": {"species": "sp1", "location": "L2"},
            "C": {"species": "sp2", "location": "L1"}, "D": {"species": "sp2", "location": "L2"},
            "E": {"species": "sp2", "location": "L1"}}
    rows = carriage_tests(occ, meta)
    assert all("p" in r and "q_BH" in r for r in rows), rows
    assert acc_from_filename("/x/GCF_000123455.2_ASM_genomic.fna.gz") == "GCF_000123455.2"
    print("SELFTEST PASS")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", help="island_families.tsv from cluster_islands.py")
    ap.add_argument("--status", help="island_reference_status.tsv from island_reblast.py")
    ap.add_argument("--genome-dir", help="input assemblies dir (to map reBLAST contigs -> accession)")
    ap.add_argument("--contig-map", help="precomputed contig<TAB>accession TSV (alternative to --genome-dir)")
    ap.add_argument("--metadata", help="accession,species,location TSV (optional; enables carriage tests)")
    ap.add_argument("--outdir", default="results/family_occupancy")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.families or not args.status:
        ap.error("--families and --status are required (or use --selftest)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
