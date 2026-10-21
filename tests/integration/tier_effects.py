#!/usr/bin/env python3
"""N10: the effects of the tier release (MGE categories with evidence tiers; archaeal replication screen) on the
integration runs, every difference attributed.

    python tests/integration/tier_effects.py [--old-ref a2cf2da] [--out docs/reports/tier_effects.md]
        [--tsv docs/reports/tier_effects.tsv]
    python tests/integration/tier_effects.py --check        TIER_EFFECTS_OK

old  the harvests of the follow-up release (tests/integration/runs/<run> at --old-ref: the 4bf6ac4 runs)
new  the harvests in the working tree (the runs of the tier release)

Files. Every harvested file of the three pipeline runs is compared after followup_effects.py's normalisation (the run's
own commit, code location, run root, times, host and step seconds removed): identical, metadata (identical after the
normalisation), derived (MANIFEST.sha256: every digest that changed belongs to a file that is not identical), changed,
added or removed. Only these differences are attributed; anything else is UNATTRIBUTED:
  T1  results/island_mge_analysis/island_mge_classification.tsv: exactly the tier columns appended, the same islands,
      every legacy column identical island by island;
  T2  results/island_calls.tsv: exactly mge_category and mge_tier appended, the same islands, every legacy column
      identical island by island, both values equal to the classification table's (empty for unclassified rows);
  T3  logs/steps.tsv: exactly the rows archaeal_replication and replication_arcogs_search added (OK for -t A,
      NOT_APPLICABLE for -t B), every other row identical;
  T4  added files: results/island_mge_analysis/mge_category_summary.tsv and mge_tier_criteria.md in every run;
      results/archaeal_replication/archrep_*.tsv and results/replication_arcogs_search/replication_arcog_*.tsv in -t A
      runs only;
  T5  added results/mge/conjscan/conjscan.domtblout, when the screen manifest names it (conjscan_hits):
      tools/harvest_run.sh now keeps the CONJScan hits the classifier reads (a harvest change, not a new output);
  T6  results/replication_arcogs/* of a run in which the old replication-arCOG analysis found no proteome for any
      island (replication_arcog_islands.tsv proteome_found 'no' throughout) and the new one found it for at least one:
      the proteome-lookup fix (per_genome/<genome> for NCBI-named genomes, cb6571b);
  T7  three intermediate outputs of external tools whose code, version and input are unchanged, equal once row order,
      temporary file names, pair orientation (skani) and floating-point rounding (CheckV, relative 1e-12) are
      removed: results/families/_skani_edges.tsv, results/mge/checkv/completeness.tsv and geNomad's
      *_provirus_mmseqs2.tsv; nothing derived from them differs (every such file is compared on its own row).
No file may be removed. The latent runs are not compared here: they re-run the June code, which pins no Perl hash seed,
and are checked by tools/check_signatures.py (node-T5:N8).

Tiers. Per run, from the new harvest: islands per category and tier, rule and flag; legacy class x category; for -t A
the archaeal evidence. Effects: the classifier is re-run on the new harvest (tools/check_tiers.py's harvest arguments)
in full, which must reproduce every harvested tier column island by island, without the archaeal searches (-t A only)
and without TIGER's Pfam annotation (--tiger-pfam-map ''); every island whose category or tier changes is listed.

--check regenerates both files in memory and passes when they equal the committed ones, nothing is UNATTRIBUTED and
the full re-runs reproduce the harvests.
"""
import argparse
import collections
import csv
import fnmatch
import importlib.util
import io
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import followup_effects as fe  # noqa: E402

OLD_REF = "a2cf2da9595ae21fcce3935079d822c6f691f58e"
RUNS = {"methanogens": "A", "controls_bact": "B", "controls_arch": "A"}
OUT_MD = os.path.join(REPO, "docs", "reports", "tier_effects.md")
OUT_TSV = os.path.join(REPO, "docs", "reports", "tier_effects.tsv")
CLASS = "results/island_mge_analysis/island_mge_classification.tsv"
CALLS = "results/island_calls.tsv"
STEPS = "logs/steps.tsv"
NEW_STEPS = ("archaeal_replication", "replication_arcogs_search")
CALLS_NEW = ["mge_category", "mge_tier"]
ADDED_ALL = {"results/island_mge_analysis/mge_category_summary.tsv": "category x tier x rule counts (new output)",
             "results/island_mge_analysis/mge_tier_criteria.md": "the tier criteria of the run (new output)"}
ADDED_A = {"results/archaeal_replication/archrep_*.tsv": "archaeal replication screen (-t A only)",
           "results/replication_arcogs_search/replication_arcog_*.tsv":
               "replication-arCOG search before classification (-t A only)"}
TSV_COLUMNS = ["run", "file", "status", "rule", "attribution"]


def _module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


CT = _module(os.path.join(REPO, "tools", "check_tiers.py"), "check_tiers_for_effects")


def table(data):
    """(header, rows) of a TSV given as bytes."""
    rows = [r for r in csv.reader(io.StringIO(data.decode("utf-8", "replace")), delimiter="\t") if r]
    return (rows[0], rows[1:]) if rows else ([], [])


def calls_key(h, r):
    d = dict(zip(h, r))
    return d.get("island_uid") or "%s|%s" % (d.get("accession", ""), d.get("island_id", ""))


def appended(o, n, extra, key):
    """(islands, '') when ``n`` is ``o`` with exactly the columns ``extra`` appended and every old column identical
    island by island; (None, reason) otherwise."""
    ho, ro = table(o)
    hn, rn = table(n)
    k = len(ho)
    if hn[:k] != ho:
        return None, "the legacy header changed"
    if hn[k:] != list(extra):
        return None, "appended columns %s, expected %s" % (hn[k:], list(extra))
    ko = {key(ho, r): r for r in ro}
    kn = {key(hn, r): r[:k] for r in rn}
    if len(ko) != len(ro) or len(kn) != len(rn):
        return None, "duplicate island keys"
    if set(ko) != set(kn):
        return None, "islands differ: %d only before, %d only after" % (len(set(ko) - set(kn)), len(set(kn) - set(ko)))
    bad = sorted(x for x in ko if ko[x] != kn[x])
    if bad:
        return None, "%d island(s) differ in the legacy columns, first %s" % (len(bad), bad[0])
    return len(ko), ""


def rule_class(o, n, ctx):
    got, why = appended(o, n, ctx["tier_columns"], lambda h, r: dict(zip(h, r)).get("island_uid", ""))
    if got is None:
        return None
    return "T1", "the %d tier columns appended; legacy columns identical for all %d islands" % (
        len(ctx["tier_columns"]), got)


def rule_calls(o, n, ctx):
    got, why = appended(o, n, CALLS_NEW, calls_key)
    if got is None:
        return None
    hc, rc = table(ctx["new"][CLASS]) if CLASS in ctx["new"] else ([], [])
    cls = {dict(zip(hc, r))["island_uid"]: dict(zip(hc, r)) for r in rc}
    hn, rn = table(n)
    for r in rn:
        d = dict(zip(hn, r))
        want = cls.get(d.get("island_uid", ""))
        val = (d.get("mge_category", ""), d.get("mge_tier", ""))
        if (want is not None and val != (want["mge_category"], want["mge_tier"])) or (want is None and any(val)):
            return None
    return "T2", "mge_category and mge_tier appended (equal to the classification table); legacy columns identical " \
                 "for all %d islands" % got


def rule_steps(o, n, ctx):
    ho, ro = table(o)
    hn, rn = table(n)
    if ho != hn:
        return None
    added = [r for r in rn if r[0] in NEW_STEPS]
    rest = [r for r in rn if r[0] not in NEW_STEPS]
    want = "OK" if ctx["domain"] == "A" else "NOT_APPLICABLE"
    if rest != ro or sorted(r[0] for r in added) != sorted(NEW_STEPS) or any(r[1] != want for r in added):
        return None
    return "T3", "steps %s added (%s for -t %s); every other step identical" % (" and ".join(NEW_STEPS), want,
                                                                               ctx["domain"])


CHANGED_RULES = {CLASS: rule_class, CALLS: rule_calls, STEPS: rule_steps}
ARCOG_ISLANDS = "results/replication_arcogs/replication_arcog_islands.tsv"
VOLATILE = [
    ("results/families/_skani_edges.tsv", "tmpfa+skani_pairs+sort_lines", None,
     "skani: the same pairs (ANI, alignment fractions); temporary file names, pair orientation and order differ"),
    ("results/mge/checkv/completeness.tsv", "renamed+sort_lines", 1e-12,
     "CheckV: the same completeness estimates within a relative 1e-12 (floating-point sums)"),
    ("results/mge/genomad/*_find_proviruses/*_provirus_mmseqs2.tsv", "sort_lines", None,
     "geNomad's provirus integrase search (mmseqs2): the same hits in another order"),
]


def proteome_fix_applies(ctx):
    """T6 condition: the old replication-arCOG analysis found no proteome for any island, the new one for some."""
    if ARCOG_ISLANDS not in ctx["old"] or ARCOG_ISLANDS not in ctx["new"]:
        return False
    ho, ro = table(ctx["old"][ARCOG_ISLANDS])
    hn, rn = table(ctx["new"][ARCOG_ISLANDS])
    if "proteome_found" not in ho or "proteome_found" not in hn or not ro:
        return False
    old_found = [dict(zip(ho, r))["proteome_found"] for r in ro]
    new_found = [dict(zip(hn, r))["proteome_found"] for r in rn]
    return all(v == "no" for v in old_found) and any(v == "yes" for v in new_found)


def rule_volatile(rel, o, n, ctx):
    for pat, spec, rtol, what in VOLATILE:
        if fnmatch.fnmatch(rel, pat):
            a, b = fe.transformed(spec, o, n, ctx)
            ok = (a == b) if rtol is None else fe.close_tables(a, b, rtol)
            return ("T7", what) if ok else None
    return None


CONJSCAN_HITS = "results/mge/conjscan/conjscan.domtblout"


def screen_manifest_names(files, rel):
    """True when results/mge/mge_screen_manifest.tsv names ``rel`` as the CONJScan hits."""
    data = files.get("results/mge/mge_screen_manifest.tsv") or b""
    kv = dict(l.split("\t", 1) for l in data.decode("utf-8", "replace").splitlines() if "\t" in l)
    return kv.get("conjscan_hits") == rel[len("results/mge/"):]


def added_rule(rel, domain, files=None):
    if rel == CONJSCAN_HITS:
        if screen_manifest_names(files or {}, rel):
            return "T5", "the CONJScan hits named by the screen manifest are now harvested (tools/harvest_run.sh)"
        return None
    if rel in ADDED_ALL:
        return "T4", ADDED_ALL[rel]
    if domain == "A":
        for pat, what in ADDED_A.items():
            if fnmatch.fnmatch(rel, pat):
                return "T4", what
    return None


def compare(ref):
    caa = CT._caa()
    fe.RUN_COMMITS.clear()
    fe.RUN_COMMITS.update(fe.run_commits(ref))
    rows = []
    for run, dom in RUNS.items():
        o, n = fe.old_files(ref, run), fe.new_files(run)
        ctx = {"run": run, "domain": dom, "new": n, "old": o, "tier_columns": caa.TIER_COLUMNS,
               "isl_old": fe.id_map(o, {}, "results/mge/island_seq_map.tsv", "new_id", "island_uid"),
               "isl_new": fe.id_map({}, n, "results/mge/island_seq_map.tsv", "new_id", "island_uid")}
        fix = proteome_fix_applies(ctx)
        status, no, nn = {}, {}, {}
        for rel in sorted(set(o) | set(n)):
            if rel not in o or rel not in n:
                status[rel] = "added" if rel not in o else "removed"
            elif o[rel] == n[rel]:
                status[rel] = "identical"
            else:
                no[rel], nn[rel] = fe.normalise(rel, o[rel]), fe.normalise(rel, n[rel])
                status[rel] = "metadata" if no[rel] == nn[rel] else "changed"
        for rel in sorted(status):
            st, rule, attr = status[rel], "", ""
            if st == "identical":
                attr = "none"
            elif st == "metadata":
                attr = "none (run metadata only: commit, code location, run root, times, host)"
            elif st == "changed" and os.path.basename(rel) == "MANIFEST.sha256":
                got = fe.derived_check(rel, o[rel], n[rel], status.get)
                st, attr = got if got else ("changed", "UNATTRIBUTED")
                rule = "derived" if st == "derived" else ""
            elif st == "changed" and rel in CHANGED_RULES:
                got = CHANGED_RULES[rel](no[rel], nn[rel], ctx)
                rule, attr = got if got else ("", "UNATTRIBUTED")
            elif st == "changed" and fix and rel.startswith("results/replication_arcogs/"):
                rule, attr = "T6", ("the proteome-lookup fix (cb6571b): the old run found no proteome for these "
                                    "genomes (input file names differ from their accessions) and searched none of "
                                    "their islands")
            elif st == "changed" and any(fnmatch.fnmatch(rel, v[0]) for v in VOLATILE):
                got = rule_volatile(rel, no[rel], nn[rel], ctx)
                rule, attr = got if got else ("", "UNATTRIBUTED")
            elif st == "added":
                got = added_rule(rel, dom, n)
                rule, attr = got if got else ("", "UNATTRIBUTED")
            else:
                attr = "UNATTRIBUTED"
            rows.append({"run": run, "file": rel, "status": st, "rule": rule, "attribution": attr})
    return rows


# ================================================================================================ tiers and effects
def tier_rows(run):
    """The new harvest's classification table as dicts."""
    p = os.path.join(fe.NEW_ROOT[0], run, CLASS)
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reclassify(run, dom, variant, tmp):
    """Re-run the classifier on the new harvest: variant full | no_archaeal | no_tiger_pfam -> {uid: row}."""
    rd = os.path.join(fe.NEW_ROOT[0], run)
    R = os.path.join(rd, "results")
    calls = os.path.join(tmp, "%s_%s_island_calls.tsv" % (run, variant))
    shutil.copyfile(os.path.join(R, "island_calls.tsv"), calls)
    out = os.path.join(tmp, "%s_%s" % (run, variant))
    args = CT._harvest_args(rd, calls, out, dom)
    if dom == "A" and variant != "no_archaeal":
        ad = os.path.join(R, "archaeal_replication")
        if os.path.isfile(os.path.join(ad, "archrep_manifest.tsv")):
            args += ["--archrep-dir", ad]
        hits = os.path.join(R, "replication_arcogs_search", "replication_arcog_hits.tsv")
        if os.path.isfile(hits) and os.path.getsize(hits) > 0:
            args += ["--arcog-hits", hits]
    if variant == "no_tiger_pfam":
        args += ["--tiger-pfam-map", ""]
    p = CT._run(CT.CLASSIFIER, args, REPO)
    if p.returncode != 0:
        raise RuntimeError("%s %s: classifier rc=%d: %s" % (run, variant, p.returncode, p.stderr[-400:]))
    with open(os.path.join(out, "island_mge_classification.tsv"), newline="") as fh:
        return {r["island_uid"]: r for r in csv.DictReader(fh, delimiter="\t")}


def effects():
    """Per run: harvested rows, the re-runs, reproduction problems and the islands each variant changes."""
    caa = CT._caa()
    tmp = tempfile.mkdtemp(prefix="tier_effects_")
    out = {}
    try:
        for run, dom in RUNS.items():
            harvested = {r["island_uid"]: r for r in tier_rows(run)}
            if any(c not in r for r in harvested.values() for c in caa.TIER_COLUMNS):
                out[run] = {"domain": dom, "rows": [], "variants": {}, "n": len(harvested),
                            "problems": ["the harvest has no tier columns (not a run of the tier release)"]}
                continue
            full = reclassify(run, dom, "full", tmp)
            problems = []
            if set(full) != set(harvested):
                problems.append("re-run islands differ from the harvest")
            for u in sorted(set(full) & set(harvested)):
                bad = [c for c in caa.TIER_COLUMNS if full[u].get(c, "") != harvested[u].get(c, "")]
                if bad:
                    problems.append("%s: %s differ" % (u, ",".join(bad)))
            variants = {}
            for v in (["no_archaeal"] if dom == "A" else []) + ["no_tiger_pfam"]:
                got = reclassify(run, dom, v, tmp)
                variants[v] = [(u, full[u], got.get(u)) for u in sorted(full)
                               if got.get(u) is None or (got[u]["mge_category"], got[u]["mge_tier"]) !=
                               (full[u]["mge_category"], full[u]["mge_tier"])]
            out[run] = {"domain": dom, "rows": list(harvested.values()), "problems": problems, "variants": variants,
                        "n": len(harvested)}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out


def call_txt(r):
    if r is None:
        return "absent"
    t = r["mge_tier"]
    return "%s%s (%s)" % (r["mge_category"], " T" + t if t else "", r["mge_tier_rule"])


def split_list(v):
    return [x for x in (v or "").split(";") if x]


# ================================================================================================ rendering
def render(rows, eff, ref, new_commit):
    caa = CT._caa()
    L = ["# Effects of the tier release on the integration runs", "",
         "Generated by `tests/integration/tier_effects.py` from the harvests at `%s` (old: the follow-up release's "
         "runs) and in the working tree (new: pipeline commit `%s`). Every harvested file of the three pipeline runs "
         "is compared; differences are attributed by rules T1-T4 of the tool (anything else is UNATTRIBUTED). The "
         "tier tables are read from the new harvests; the effects re-run the classifier on them." % (ref[:7],
                                                                                                    new_commit[:7]),
         "", "## Files", "",
         "| run | identical | metadata only | derived | changed | added | removed | unattributed |",
         "|---|---|---|---|---|---|---|---|"]
    for run in RUNS:
        c = collections.Counter(r["status"] for r in rows if r["run"] == run)
        u = sum(1 for r in rows if r["run"] == run and r["attribution"] == "UNATTRIBUTED")
        L.append("| %s | %d | %d | %d | %d | %d | %d | %d |" % (run, c["identical"], c["metadata"], c["derived"],
                                                              c["changed"], c["added"], c["removed"], u))
    L += ["", "## Changed and added files", "", "| run | file | status | rule | attribution |", "|---|---|---|---|---|"]
    for r in rows:
        if r["status"] in ("changed", "added", "removed", "derived"):
            L.append("| %s | `%s` | %s | %s | %s |" % (r["run"], r["file"], r["status"], r["rule"], r["attribution"]))
    L += ["", "## Categories and tiers", ""]
    for run, e in eff.items():
        rs = e["rows"]
        L += ["### %s (-t %s, %d islands)" % (run, e["domain"], e["n"]), "",
              "| category | Tier 1 | Tier 2 | Tier 3 | no tier | total |", "|---|---|---|---|---|---|"]
        for cat in caa.TIER_CATEGORIES:
            sub = [r for r in rs if r["mge_category"] == cat]
            if sub:
                t = collections.Counter(r["mge_tier"] for r in sub)
                L.append("| %s | %d | %d | %d | %d | %d |" % (cat, t["1"], t["2"], t["3"], t[""], len(sub)))
        rules = collections.Counter(r["mge_tier_rule"] for r in rs)
        order = [rid for rid, _c, _t, _x in caa.TIER_RULES]
        L += ["", "Rules: " + ", ".join("%s %d" % (k, rules[k]) for k in order if rules[k]) + "."]
        flags = collections.Counter(f for r in rs for f in split_list(r["mge_flags"]))
        L.append("Flags: " + (", ".join("%s %d" % (k, flags[k]) for k in sorted(flags)) if flags else "none") + ".")
        cls = sorted({r["mge_class"] for r in rs})
        cats = [c for c in caa.TIER_CATEGORIES if any(r["mge_category"] == c for r in rs)]
        L += ["", "| legacy class | " + " | ".join(cats) + " |", "|---|" + "---|" * len(cats)]
        for k in cls:
            L.append("| %s | " % k + " | ".join(str(sum(1 for r in rs if r["mge_class"] == k and r["mge_category"] == c))
                                                for c in cats) + " |")
        if e["domain"] == "A":
            st = collections.Counter(r["archrep_status"] for r in rs)
            cred = collections.Counter(x.split("=", 1)[1].split("|", 1)[0] for r in rs
                                       for x in split_list(r["archrep_credited_genes"]))
            cred_isl = sum(1 for r in rs if r["archrep_credited_genes"])
            para = collections.Counter(x.split("=", 1)[1].split("|", 2)[2] for r in rs
                                       for x in split_list(r["archrep_paralog_genes"]))
            arc = collections.Counter()
            for r in rs:
                for x in split_list(r["arcog_replication_genes"]):
                    acc, tier = x.split("=", 1)[1].split("|")[:2]
                    arc["replication gene" if tier == "plasmid/viral" and acc not in caa.CASPOSON_ARCOGS
                        else "supporting only"] += 1
            L += ["", "Archaeal evidence: screen status " + ", ".join("%s %d" % kv for kv in sorted(st.items())) +
                  "; credited genes %d on %d islands%s; paralog-prone hits %s; replication arCOG genes %s." % (
                      sum(cred.values()), cred_isl,
                      (" (" + ", ".join("%s %d" % kv for kv in sorted(cred.items())) + ")") if cred else "",
                      (", ".join("%s: %d" % kv for kv in sorted(para.items()))) if para else "none",
                      (", ".join("%s %d" % kv for kv in sorted(arc.items()))) if arc else "none")]
        L.append("")
    L += ["## Effects of the archaeal searches and of TIGER's Pfam annotation", "",
          "Each island whose category or tier changes when the classifier is re-run on the harvest without the "
          "archaeal searches (`-t A` only) or without TIGER's Pfam annotation. The full re-run reproduces every tier "
          "column of every island of the harvest: " + ", ".join(
              "%s %s" % (run, "yes (%d islands)" % e["n"] if not e["problems"] else "NO (%d problems)" % len(e["problems"]))
              for run, e in eff.items()) + ".", "",
          "| run | left out | island | with | without | evidence |", "|---|---|---|---|---|---|"]
    n_eff = 0
    for run, e in eff.items():
        for v, lst in e["variants"].items():
            for u, full, got in lst:
                n_eff += 1
                ev = full["archrep_credited_genes"] or full["arcog_replication_genes"] if v == "no_archaeal" \
                    else full["tiger_pfam_components"]
                L.append("| %s | %s | `%s` | %s | %s | %s |" % (
                    run, {"no_archaeal": "archaeal searches", "no_tiger_pfam": "TIGER Pfam"}[v], u, call_txt(full),
                    call_txt(got), (ev or "").replace("|", "/")))
    if not n_eff:
        L.append("| - | - | no island changes | | | |")
    L.append("")
    tsv = io.StringIO()
    w = csv.DictWriter(tsv, fieldnames=TSV_COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow(r)
    return "\n".join(L), tsv.getvalue()


def new_pipeline_commit():
    got = set()
    for run in RUNS:
        p = os.path.join(fe.NEW_ROOT[0], run, "logs", "run_info.tsv")
        if os.path.isfile(p):
            for l in open(p):
                f = l.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0] == "pipeline_commit":
                    got.add(f[1].strip())
    return sorted(got)[0] if len(got) == 1 else ",".join(sorted(got)) or "unknown"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--old-ref", default=OLD_REF)
    ap.add_argument("--out", default=OUT_MD)
    ap.add_argument("--tsv", default=OUT_TSV)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    rows = compare(a.old_ref)
    eff = effects()
    md, tsv = render(rows, eff, a.old_ref, new_pipeline_commit())
    unattr = [r for r in rows if r["attribution"] == "UNATTRIBUTED"]
    problems = [(run, p) for run, e in eff.items() for p in e["problems"]]
    if a.check:
        errs = ["%s %s %s: UNATTRIBUTED" % (r["run"], r["status"], r["file"]) for r in unattr]
        errs += ["%s: reproduction: %s" % rp for rp in problems]
        for path, want in ((a.out, md), (a.tsv, tsv)):
            if not os.path.isfile(path):
                errs.append("%s missing" % os.path.relpath(path, REPO))
            elif open(path).read() != want:
                errs.append("%s differs from the regenerated report" % os.path.relpath(path, REPO))
        if errs:
            print("TIER_EFFECTS: %d problem(s)" % len(errs))
            for e in errs[:40]:
                print(" - " + e)
            return 1
        print("TIER_EFFECTS_OK")
        return 0
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    open(a.out, "w").write(md)
    open(a.tsv, "w").write(tsv)
    print("wrote %s and %s: %d files compared, %d unattributed, %d reproduction problem(s)" % (
        os.path.relpath(a.out, REPO), os.path.relpath(a.tsv, REPO), len(rows), len(unattr), len(problems)))
    return 1 if unattr or problems else 0


if __name__ == "__main__":
    sys.exit(main())
