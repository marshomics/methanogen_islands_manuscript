#!/usr/bin/env python3
"""
classify_islands.py
===================

Legacy standalone MGE classifier, superseded by classify_and_analyze_islands.py (which run_pipeline.sh uses).

It is kept for existing command lines and now shares, by import, the module detection and decision rules of
classify_and_analyze_islands.py: accession- and geNomad-hallmark-based gene typing with negative controls (no
substring keywords; MC-00), the R0-R7 rules (classes virus, phage_plasmid, ICE, IME, plasmid, plasmid_score_only,
other, unclassified) and the same ingest checks (one geNomad run, island map, lengths, screen manifest). A
deprecation note is printed on stderr. Inputs are the outputs of run_mge_screen.sh.

Output (--out): island_mge_classification.tsv with the legacy columns first (has_capsid, has_terminase, has_portal,
has_tail, plasmid_rep, plasmid_par, relaxase, t4ss, conjscan_genes, amr_genes, ...; 't4ss' now means a full MPF
module) followed by every decision variable of classify_and_analyze_islands.py.

Self-test:  python3 classify_islands.py --selftest
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import classify_and_analyze_islands as caa  # noqa: E402
from mi_common import io as mio, keys, status  # noqa: E402

LEGACY_COLUMNS = ["accession", "island_id", "mge_class", "mge_confidence", "tiger_type", "virion_module", "has_capsid",
                  "has_terminase", "has_portal", "has_tail", "plasmid_rep", "plasmid_par", "relaxase", "t4ss",
                  "conjscan_genes", "amr_genes", "virus_hallmark", "plasmid_hallmark", "genomad_virus_score",
                  "genomad_plasmid_score", "genomad_chromosome_score", "checkv_viral_genes", "checkv_host_genes",
                  "checkv_completeness", "vs2_max_score", "notes"]


def explicit_run(genes, aggregated, root):
    """A geNomad 'run' built from explicitly given tables (--genomad-genes / --genomad-class)."""
    run = caa.locate_genomad_run(root) if root else {"prefix": "explicit", "base": "", "plasmid_summary": None,
                                                     "virus_summary": None, "provirus": None, "proteins": None}
    if genes:
        run["genes"] = genes
    if aggregated:
        run["aggregated"] = aggregated
    for k in ("genes", "aggregated"):
        if not run.get(k) or not os.path.isfile(run[k]):
            raise caa.IngestError("geNomad %s table not found (pass --genomad-dir or --genomad-%s)"
                                  % (k, "genes" if k == "genes" else "class"))
    return run


def run(args):
    caa.warn("classify_islands.py is superseded by classify_and_analyze_islands.py; it uses the same module "
             "detection and decision rules (see that script's classification_criteria.md)")
    thr = dict(caa.DEFAULT_THR, domain=args.domain)
    root = args.genomad_dir or ""
    rn = explicit_run(args.genomad_genes, args.genomad_class, root) if (args.genomad_genes or args.genomad_class) \
        else caa.locate_genomad_run(root) if root else None
    if rn is None:
        raise caa.IngestError("no geNomad output: pass --genomad-dir (run_mge_screen.sh output) or --genomad-genes "
                              "and --genomad-class")
    genes, scores, psum, vsum, prov = caa.load_genomad_tables(rn)
    map_path = args.map or (caa.find_unique(root, "island_seq_map.tsv", "island map", required=False) if root else None)
    if map_path:
        map_uid = caa.load_map(map_path, legacy=args.legacy_island_ids)
    else:
        try:
            map_uid = {s: keys.island_uid(*keys.split_uid(s)) for s in scores}
        except ValueError:
            raise caa.IngestError("no --map and the geNomad sequence names are not island keys (accession__island_id)")
    if args.island_calls:
        calls = mio.read_tsv(args.island_calls)
        if args.legacy_island_ids:
            calls = caa.apply_legacy_ids(calls.drop(columns=[c for c in ("island_uid",) if c in calls.columns]),
                                         os.path.basename(args.island_calls))
        calls = caa.uid_table(calls, args.island_calls)
        if "qc_pass" in calls.columns:
            calls = calls[~calls["qc_pass"].str.lower().isin(("0", "false", "no", "fail", "reject", "rejected"))]
    else:
        rows = [dict(zip(("accession", "island_id"), keys.split_uid(u))) for u in sorted(map_uid.values())]
        calls = keys.add_uid(mio.pd.DataFrame(rows))
    if calls.empty:
        raise status.NotApplicable("no islands to classify")
    genes_df = mio.read_tsv(args.island_genes) if args.island_genes else None
    if genes_df is not None:
        if args.legacy_island_ids:
            genes_df = caa.apply_legacy_ids(genes_df.drop(columns=[c for c in ("island_uid",) if c in genes_df.columns]),
                                            os.path.basename(args.island_genes))
        genes_df = caa.uid_table(genes_df, args.island_genes)
    checkv, vs2 = caa.load_checkv(args.checkv), caa.load_vs2(args.virsorter)
    manifest = caa.read_manifest(caa.find_unique(root, "mge_screen_manifest.tsv", "MGE screen manifest",
                                                 required=False) if root else None)
    caa.check_manifest(manifest, map_path, None, "", args.checkv, args.virsorter, "")
    uid2sid = {u: s for s, u in map_uid.items()}
    uid_len = {uid2sid[r["island_uid"]]: int(caa.num(r["length_bp"])) for r in calls.to_dict("records")
               if r["island_uid"] in uid2sid and caa.num(r.get("length_bp")) == caa.num(r.get("length_bp"))
               and len(caa.island_segments(r)) == 1}
    caa.check_consistency(list(map_uid), scores, genes, psum, vsum, checkv, vs2, None, uid_len)
    gnm = {"genes": genes, "scores": scores, "psum": psum, "vsum": vsum, "prov": prov}
    tab, _gdf, _m = caa.build_classification(calls, gnm, map_uid, checkv, vs2, {}, genes_df, thr)
    tab = caa.add_layer_columns(tab)
    amr = {}
    if "annotation_amr" in genes.columns:
        for g, a in zip(genes["gene"], genes["annotation_amr"]):
            if not caa._is_na(a):
                sid = g.rsplit("_", 1)[0]
                amr[sid] = amr.get(sid, 0) + 1
    tab["has_capsid"], tab["has_terminase"], tab["has_portal"], tab["has_tail"] = (
        tab["capsid"], tab["terminase"], tab["portal"], tab["tail"])
    tab["plasmid_rep"], tab["plasmid_par"], tab["t4ss"], tab["conjscan_genes"] = (
        tab["rep_gene"], tab["par_gene"], tab["conj_full"], tab["conjscan"])
    tab["amr_genes"] = [amr.get(s, 0) for s in tab["genomad_seq_name"]]
    out = tab[LEGACY_COLUMNS + [c for c in tab.columns if c not in LEGACY_COLUMNS]]
    mio.write_tsv_atomic(out, args.out)
    print("wrote %s (%d islands)" % (args.out, len(out)))
    for (k, c), n in sorted(out.groupby(["mge_class", "mge_confidence"]).size().items()):
        print("  %-18s %-11s %d" % (k, c, n))
    if args.update_calls and args.island_calls:
        caa.merge_into_calls(args.island_calls, tab)
    return 0


def selftest():
    rc = caa.selftest()
    base = dict(has_genomad=1, genomad_virus_score=0.1, genomad_plasmid_score=0.1, genomad_chromosome_score=0.8)
    cases = [(dict(base, relaxase=1, relaxase_evidence="conjscan"), "IME"),
             (dict(base, virion_module=1, plasmid_hallmark_nonconj=0, rep_gene=0, genomad_virus_score=0.9,
                   genomad_chromosome_score=0.05), "virus")]
    ok = all(caa.decide(r, caa.DEFAULT_THR)[0] == want for r, want in cases)
    print("SELFTEST (legacy wrapper)", "PASS" if ok and rc == 0 else "FAIL")
    return 0 if ok and rc == 0 else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genomad-dir", help="run_mge_screen.sh output dir (one geNomad run, island map, manifest)")
    ap.add_argument("--genomad-genes", help="geNomad *_genes.tsv (overrides the one found in --genomad-dir)")
    ap.add_argument("--genomad-class", help="geNomad *_aggregated_classification.tsv (overrides --genomad-dir)")
    ap.add_argument("--checkv", help="CheckV quality_summary.tsv (optional)")
    ap.add_argument("--virsorter", help="VirSorter2 final-viral-score.tsv (optional)")
    ap.add_argument("--map", help="island_seq_map.tsv (new_id, accession, island_id) from run_mge_screen.sh")
    ap.add_argument("--island-calls", help="island_calls.tsv (tiger_type, coordinates; --update-calls)")
    ap.add_argument("--island-genes", help="island_genes.tsv (integrase coordinates)")
    ap.add_argument("--domain", choices=sorted(caa.DOMAIN_TEXT), default="A")
    ap.add_argument("--legacy-island-ids", action="store_true",
                    help="tables written before collect_islands.py wrote safe island ids: rewrite island_id with its "
                         "safe_island_id rule before keying (as classify_and_analyze_islands.py --legacy-island-ids)")
    ap.add_argument("--out", default="island_mge_classification.tsv")
    ap.add_argument("--update-calls", action="store_true", help="add mge_class columns to --island-calls")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    try:
        return run(args)
    except caa.IngestError as e:
        print("ERROR: %s" % e, file=sys.stderr)
        return status.EXIT_ERROR


if __name__ == "__main__":
    status.run_main(main)
