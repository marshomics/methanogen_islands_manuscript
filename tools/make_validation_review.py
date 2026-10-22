#!/usr/bin/env python3
"""Write docs/tier_validation.md (leaf-T4:V3, the validation review) from tests/tiers/evidence/validation_*.tsv and
tests/tiers/validation_sets/ (every number in the document is read from those tables; the reasons for misses and
decoy hits are derived from each element's evidence columns). --check: exit 1 unless the committed document equals
the generated one."""
import collections
import csv
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
E = os.path.join(REPO, "tests", "tiers", "evidence")
SETS = os.path.join(REPO, "tests", "tiers", "validation_sets")
DOC = os.path.join(REPO, "docs", "tier_validation.md")

EXPECTED = {"plasmid": ("integrated_plasmid", "phage_plasmid"), "virus": ("provirus", "phage_plasmid")}
NONE = ("unclassified", "not_screened")


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def lines_of(r):
    return [x for x in (r["mge_evidence_lines"] or "").split(";") if x]


def has(r, prefix):
    return any(x.startswith(prefix) for x in lines_of(r))


def secondary(r, cats):
    return [s for s in (r["mge_secondary_modules"] or "").split(";") if s.split(":")[0] in cats]


def plasmid_reason(r):
    cat = r["mge_category"]
    if cat == "not_screened":
        return "no geNomad record"
    if cat not in NONE:
        sec = secondary(r, EXPECTED["plasmid"])
        return ("assigned %s; plasmid module secondary (%s)" % (cat, ",".join(sec)) if sec
                else "assigned %s; no plasmid module" % cat)
    if has(r, "rep_gene") or has(r, "plasmid_hallmark") or has(r, "archrep_extra_copy"):
        return "replication evidence without a qualifying rule"
    if "plasmid_score_only" in (r["mge_flags"] or ""):
        return "no replication gene (geNomad confidently plasmid: score only)"
    if has(r, "arcog_host_replication"):
        return "no replication gene (host-type replication arCOGs only, supporting)"
    return "no replication gene detected"


def virus_reason(r):
    cat = r["mge_category"]
    if cat == "not_screened":
        return "no geNomad record"
    if cat not in NONE:
        sec = secondary(r, EXPECTED["virus"])
        return ("assigned %s; virus module secondary (%s)" % (cat, ",".join(sec)) if sec
                else "assigned %s; no virion module or viral signal" % cat)
    tools = [x for x in lines_of(r) if x.startswith("tool_")]
    if tools:
        return "no virion module; viral signal below the PV3 criterion (%s)" % ",".join(tools)
    return "no virion module and no virus-tool support"


def pct(n, d):
    return "%d/%d (%.1f%%)" % (n, d, 100.0 * n / d) if d else "0/0"


SCORINGS = [("prerevision", "", "Set A, before the IP2 revision"), ("", "", "Set A, after the IP2 revision"),
            ("confirm", "confirm", "Set B (confirmation), after the IP2 revision")]


def ev(tag, name):
    return os.path.join(E, "validation%s_%s.tsv" % ("_" + tag if tag else "", name))


def num(v):
    """'200.0' -> '200'; other values unchanged."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return v
    return str(int(f)) if f == int(f) and "." in str(v) else str(v)


def step_text(v):
    import re
    m = re.fullmatch(r"(?:reused from code ([0-9a-f]{40}): )?rc=(\d+) seconds=([0-9.]+)", v or "")
    if not m:
        return v
    return "%s(rc %s, %s s)" % ("reused from %s " % m.group(1)[:7] if m.group(1) else "", m.group(2), m.group(3))


def rerun_text(tag):
    """Searches re-run at the validation code (tier_validation.py classify --rerun-steps): their outputs compared
    file by file with the earlier outputs they replace (validation_<tag>_rerun.tsv)."""
    p = ev(tag, "rerun")
    if not os.path.isfile(p):
        return []
    by = collections.defaultdict(list)
    for r in rd(p):
        by[r["step"]].append(r)
    parts = []
    for st in sorted(by):
        rs = by[st]
        st_of = {r["file"]: r["status"] for r in rs}
        bad = [r for r in rs if r["status"] != "identical"]
        # SVG renderings of a figure whose PNG rendering is identical: reported as such (matplotlib writes run-specific
        # element ids and a date into SVG files)
        svg = [r for r in bad if r["status"] == "differs" and r["file"].endswith(".svg")
               and st_of.get(r["file"][:-4] + ".png") == "identical"]
        other = ["%s %s%s" % (r["file"], r["status"].replace("_", " "), " (%s)" % r["detail"] if r["detail"] else "")
                 for r in bad if r not in svg]
        notes = (["the SVG renderings of %d figures differ while their PNG renderings are identical" % len(svg)]
                 if svg else []) + other
        parts.append("%s (earlier outputs from `%s`): %d of %d files identical%s" % (
            st, rs[0]["earlier_code"][:7], len(rs) - len(bad), len(rs), "; " + "; ".join(notes) if notes else ""))
    return ["Searches re-run at this code, compared file by file with the earlier outputs they replace: " +
            " / ".join(parts) + ".", ""]


def rule_texts():
    """{rule: criterion} from docs/mge_tier_criteria.md (generated from the classifier's rule table, gate C4)."""
    out = {}
    with open(os.path.join(REPO, "docs", "mge_tier_criteria.md")) as fh:
        for line in fh:
            f = [x.strip() for x in line.strip().strip("|").split("|")]
            if len(f) == 4 and f[2].isdigit():
                out[f[0]] = f[3]
    return out


def selection_text(sets_dir, label):
    import json
    selm = {r["key"]: r["value"] for r in rd(os.path.join(sets_dir, "selection_manifest.tsv"))}
    rules = json.loads(selm.get("rules", "{}") or "{}")
    t = ("%s (`tools/tier_validation.py select`%s, seed %s, %s; `%s/selection_manifest.tsv`): %s decoys from %s genomes, "
         "window lengths drawn from the %s QC-passing island lengths of the reference run, no overlap with any island "
         "call%s extended by %s bp; %s held-out plasmids from a pool of %s of the %s database plasmids after excluding "
         "%s from which an attached reference was made and %s with a protein hitting a reference at >= %s identity "
         "(size %s-%s bp), at most %s per GTDB class%s; %s viruses from the %s single-segment archaeal RefSeq viruses "
         "of the Virus-Host DB (>= %s bp), at most %s per virus family%s." % (
             label, " --confirm-of" if selm.get("confirm_of") else "", selm.get("seed"), selm.get("selected_utc"),
             os.path.relpath(sets_dir, REPO), selm.get("n_decoys"), selm.get("decoys_n_genomes"),
             selm.get("decoys_n_island_lengths"), " or set A window" if selm.get("confirm_of") else "",
             rules.get("FLANK"), selm.get("n_plasmids"),
             selm.get("plasmids_n_pool"), selm.get("plasmids_n_plasmids"), selm.get("plasmids_n_with_reference"),
             selm.get("plasmids_n_near_reference"), rules.get("HELDOUT_IDENTITY"), rules.get("MIN_LEN"),
             rules.get("MAX_PLASMID"), rules.get("PER_CLASS"),
             " (%s unused by set A)" % selm.get("plasmids_n_pool_after_exclusion") if selm.get("confirm_of") else "",
             selm.get("n_viruses"), selm.get("viruses_n_archaeal_single_refseq"), rules.get("MIN_LEN"),
             rules.get("PER_FAMILY"),
             " (the %s not in set A; the same download)" % (int(selm.get("viruses_n_archaeal_single_refseq", 0))
                                                          - int(selm.get("viruses_n_excluded", 0)))
             if selm.get("confirm_of") else ""))
    return t


def scoring_section(tag, sets_tag, title):
    res = rd(ev(tag, "results"))
    summ = rd(ev(tag, "summary"))
    gates = rd(ev(tag, "gates"))
    man = {r["key"]: r["value"] for r in rd(ev(tag, "manifest"))}
    by = collections.defaultdict(list)
    for r in res:
        by[r["set"]].append(r)
    L = ["## %s" % title, "",
         "Classifier at code `%s`, SGE job %s on %s (%s slots); searches: %s." % (
             man.get("code_commit", "?")[:7], man.get("sge_job_id"), man.get("hostname"), man.get("nslots"),
             "; ".join("%s %s" % (k[5:], step_text(v))
                       for k, v in sorted(man.items()) if k.startswith("step_") and k != "step_classify_mge")), "",
         "| gate | value | criterion | pass |", "|---|---|---|---|"]
    i = L.index("| gate | value | criterion | pass |")
    L[i:i] = rerun_text(tag)
    for g in gates:
        L.append("| %s | %s | %s | %s |" % (g["gate"], num(g["value"]) if g["gate"].startswith("n_") or
                                           g["gate"] == "missing_rows" else g["value"], g["criterion"],
                                           {"1": "yes", "0": "NO", "1.0": "yes", "0.0": "NO"}.get(g["pass"], "")))
    L += ["", "| set | category | tier | n | of | rate | 95% CI |", "|---|---|---|---|---|---|---|"]
    for st in ("decoy", "plasmid", "virus"):
        for r in sorted((x for x in summ if x["set"] == st), key=lambda x: (x["mge_category"], x["mge_tier"])):
            L.append("| %s | %s | %s | %s | %s | %s | %s-%s |" % (st, r["mge_category"], r["mge_tier"] or "-", r["n"],
                                                                r["of"], r["rate"], r["ci_low"], r["ci_high"]))
    for st, cats in EXPECTED.items():
        L += ["", "%s positives by %s:" % (st.capitalize(), "GTDB class" if st == "plasmid" else "virus family"), "",
              "| stratum | elements | expected category | Tier 1 | Tier 2 | Tier 3 |", "|---|---|---|---|---|---|"]
        strata = collections.defaultdict(list)
        for r in by[st]:
            strata[r["stratum"] or "unknown"].append(r)
        for k in sorted(strata, key=lambda k: (-len(strata[k]), k)):
            hit = [r for r in strata[k] if r["mge_category"] in cats]
            t = collections.Counter(r["mge_tier"] for r in hit)
            L.append("| %s | %d | %s | %d | %d | %d |" % (k, len(strata[k]), pct(len(hit), len(strata[k])), t["1"],
                                                          t["2"], t["3"]))
    d = by["decoy"]
    hits = [r for r in d if r["mge_category"] not in NONE]
    L += ["", "Decoy hits: %s decoys received a category (%d at Tier 1-2)." % (
        pct(len(hits), len(d)), sum(r["mge_tier"] in ("1", "2") for r in hits)), ""]
    if hits:
        L += ["| decoy | genome | category | tier | rule | evidence lines | archaeal genes |",
              "|---|---|---|---|---|---|---|"]
        for r in sorted(hits, key=lambda r: (r["mge_tier"], r["element"])):
            L.append("| %s | %s | %s | %s | %s | %s | %s |" % (
                r["element"], r["stratum"], r["mge_category"], r["mge_tier"], r["mge_tier_rule"],
                (r["mge_evidence_lines"] or "").replace(";", "; "),
                ((r["archrep_credited_genes"] or "") + " " + (r["arcog_replication_genes"] or "")).strip()
                .replace("|", "/") or "-"))
    for st, fn in (("plasmid", plasmid_reason), ("virus", virus_reason)):
        miss = [r for r in by[st] if r["mge_category"] not in EXPECTED[st]]
        reasons = collections.Counter(fn(r) for r in miss)
        L += ["", "%s misses: %s did not receive %s." % (st.capitalize(), pct(len(miss), len(by[st])),
                                                        " or ".join(EXPECTED[st]))]
        if reasons:
            L += ["", "| reason | elements |", "|---|---|"]
            for k, n in sorted(reasons.items(), key=lambda kv: (-kv[1], kv[0])):
                L.append("| %s | %d |" % (k, n))
    L.append("")
    return L


def render():
    L = ["# Validation of the MGE categories and evidence tiers", "",
         "Generated by `tools/make_validation_review.py` from `tests/tiers/evidence/validation_*.tsv` and "
         "`tests/tiers/validation_sets/`. The elements ran through the real MGE screen (geNomad, CheckV, VirSorter2, "
         "CONJScan), the archaeal replication screen, the pre-classification replication-arCOG search and the "
         "classifier with `--domain A` (`tools/tier_validation.py`); every selection was committed before it was "
         "scored. Gates (leaf-T4): at most 5% of decoys at Tier 1-2 and at most 1% at Tier 1 (V1); plasmid categories "
         "on held-out plasmids and provirus/phage_plasmid on archaeal viruses at least 10 times as often as on decoys, "
         "with 1/N decoys as the floor of the decoy rate (V2). They are gated on set A after the revision and on the "
         "confirmation set B; the scoring before the revision is kept and shown first.", "",
         "## Sets", "",
         selection_text(SETS, "Set A"), "",
         selection_text(os.path.join(SETS, "confirm"), "Set B, the confirmation set"), "",
         "Every element is given element evidence (source TIGER), so decoys and positives are scored alike. Decoys "
         "carry their genome's TIGER Pfam annotation; plasmids and viruses have none. Plasmid and virus pseudo-genomes "
         "put the element next to a host or methanogen proteome, so the archaeal screen's host-copy test sees real "
         "chromosomal copies.", ""]
    for tag, sets_tag, title in SCORINGS:
        if os.path.isfile(ev(tag, "results")):
            L += scoring_section(tag, sets_tag, title)
    L += review()
    return "\n".join(L)


def _load(tag):
    return rd(ev(tag, "results")) if os.path.isfile(ev(tag, "results")) else []


def _rate(rows, st, cats):
    sub = [r for r in rows if r["set"] == st]
    return sum(r["mge_category"] in cats for r in sub), len(sub)


def review():
    """The review proper: changes made by the validation, explanations, limitations (numbers from the tables)."""
    pre, post, conf = _load("prerevision"), _load(""), _load("confirm")
    L = ["## Changes made by the validation", ""]
    log = os.path.join(E, "validation_run1_classify_mge.log")
    if os.path.isfile(log):
        import re
        txt = open(log).read()
        m = re.search(r"\((\d+) problems\)", txt)
        n = int(m.group(1)) if m else txt.count("VirSorter2 input length of")
        L += ["1. Classifier ingest (not a rule). The first run stopped at the stale-output guard before anything was "
              "scored: VirSorter2's input lengths of %d sequences were shorter than the renamed FASTA "
              "(`validation_run1_classify_mge.log`). VirSorter2 2.2.4 treats an input whose first 10 bp recur at its "
              "3' end as circular and records it without the duplicated overlap; complete virus and plasmid genomes "
              "with terminal repeats do this, chromosome islands of the integration runs did not. The guard now "
              "applies VirSorter2's rule to the renamed FASTA and still stops on any other difference. The searches "
              "were kept and only the classifier re-run (their code is unchanged; checked by "
              "`tools/check_tiers.py`)." % n]
    pre_hits = [r for r in pre if r["set"] == "decoy" and r["mge_category"] not in NONE]
    hall_only = [r for r in pre_hits if has(r, "plasmid_hallmark") and not has(r, "rep_gene")]
    if pre:
        k0, n0 = _rate(pre, "plasmid", EXPECTED["plasmid"])
        kd0, nd0 = _rate(pre, "decoy", EXPECTED["plasmid"])
        L += ["2. IP2 (rule revision after the V2 gate). Before the revision %d of %d decoys received a plasmid "
              "category, %d of them integrated_plasmid Tier 2 on a single non-conjugative geNomad plasmid hallmark "
              "without a Rep gene, and the plasmid gate failed (%s of held-out plasmids against 10 x %.3f). Those "
              "hallmarks are a radical SAM DNA modification/repair protein that geNomad flags as a plasmid hallmark; "
              "geNomad's own scores call these windows chromosome. IP2 had taken any such hallmark for 'a replication "
              "gene' without plasmid support, while PP2 and the legacy R3 rule require plasmid score >= chromosome "
              "score. The revision applies the same requirement to hallmark-only evidence (a Rep gene needs none). It "
              "was made after seeing set A, so set A after the revision is not independent evidence; the "
              "confirmation set B was selected afterwards by the same rules and scored once."
              % (kd0, nd0, len(hall_only), pct(k0, n0), kd0 / nd0 if nd0 else 0)]
    L += ["", "No other rule, threshold or reference changed after a validation result.", "",
          "## Explanations", ""]
    if pre and post:
        a, b = {(r["set"], r["element"]): r for r in pre}, {(r["set"], r["element"]): r for r in post}
        ch = collections.Counter(k[0] for k in a if k in b and (a[k]["mge_category"], a[k]["mge_tier"]) !=
                                 (b[k]["mge_category"], b[k]["mge_tier"]))
        L.append("- Effect of the revision on set A: the category or tier changed for %d decoys, %d plasmids and %d "
                 "viruses." % (ch["decoy"], ch["plasmid"], ch["virus"]))
    for name, rows in (("set A after the revision", post), ("set B", conf)):
        if not rows:
            continue
        hits = [r for r in rows if r["set"] == "decoy" and r["mge_category"] not in NONE]
        nd = sum(r["set"] == "decoy" for r in rows)
        if not hits:
            L.append("- Decoy hits, %s: none of %d decoys received a category." % (name, nd))
            continue
        det = []
        for r in hits:
            fams = sorted({x.split("=", 1)[1].split("|", 1)[0] for x in (r["archrep_credited_genes"] or "").split(";")
                           if "=" in x})
            det.append("%s in %s, %s Tier %s (%s)%s" % (r["element"], r["stratum"], r["mge_category"], r["mge_tier"],
                                                       r["mge_tier_rule"],
                                                       ": credited attached-reference family " + ",".join(fams)
                                                       if fams else ""))
        L.append("- Decoy hits, %s: %d of %d decoys (%s). A credited plasmid-family gene in a methanogen chromosome "
                 "window outside every called island is either a chromosomal homolog of a plasmid replication family "
                 "or an integrated element TIGER and Islander did not call; the validation cannot tell them apart."
                 % (name, len(hits), nd, "; ".join(det)))
    for name, rows, sdir in (("set A", post, SETS), ("set B", conf, os.path.join(SETS, "confirm"))):
        if not rows:
            continue
        mcls = {r["element"]: r.get("mge_class", "") for r in rd(os.path.join(sdir, "plasmids.tsv"))}
        pl = [r for r in rows if r["set"] == "plasmid"]
        ice = [r for r in pl if r["mge_category"] in ("ICE", "IME")]
        ice_sec = [r for r in ice if secondary(r, EXPECTED["plasmid"])]
        pv = [r for r in pl if r["mge_category"] == "provirus"]
        pv_viral = [r for r in pv if mcls.get(r["element"], "") != "plasmid"]
        none_ = [r for r in pl if r["mge_category"] in NONE]
        no_rep = [r for r in none_ if plasmid_reason(r).startswith("no replication gene")]
        above = [r for r in none_ if has(r, "plasmid_score_gt_chromosome")]
        conf_ = [r for r in none_ if "plasmid_score_only" in (r["mge_flags"] or "")]
        L.append("- Plasmid misses, %s (%d held-out plasmids, %d with a plasmid category): %d called ICE or IME, %d of "
                 "them with the plasmid module as a secondary module (a conjugative plasmid carries a conjugation "
                 "module, and at equal tier ICE precedes integrated_plasmid); %d called provirus (a virion module without "
                 "a detected replicon; %d of them classed as plasmids with viral genes in the database); %d "
                 "unclassified, %d of them without a detected replication gene. geNomad scored %d of the unclassified "
                 "above chromosome, %d confidently plasmid (flag plasmid_score_only). By selection, no protein of a "
                 "held-out plasmid is within 95%% identity of an attached reference, so this is the recall for novel "
                 "archaeal plasmids, whose Rep genes geNomad's annotation, the attached references and the arCOG panel "
                 "mostly do not recognise." % (
                     name, len(pl), _rate(rows, "plasmid", EXPECTED["plasmid"])[0], len(ice), len(ice_sec), len(pv),
                     len(pv_viral), len(none_), len(no_rep), len(above), len(conf_)))
    named = [(name, r) for name, rows in (("set A", post), ("set B", conf)) for r in rows if r["set"] == "plasmid"]
    pos = [r for _n, r in named]
    if pos:
        ip1 = [r for r in pos if r["mge_category"] == "integrated_plasmid" and r["mge_tier"] == "1"]
        n_rm = sum(has(r, "replicon_module") for r in pos)
        L.append("- %s held-out plasmid%s reached integrated_plasmid Tier 1 (IP1 needs a replicon module: a Rep gene "
                 "plus a Par gene or another non-conjugative hallmark). Of the %d held-out plasmids of both sets, %d had "
                 "a Rep gene, %d a Par gene and %d a replicon module%s" % (
                     len(ip1) or "No", "" if len(ip1) == 1 else "s", len(pos), sum(has(r, "rep_gene") for r in pos),
                     sum(has(r, "par_gene") for r in pos), n_rm,
                     ": archaeal partition systems are not recognised by the current panels, so archaeal integrated "
                     "plasmids reach Tier 2 at best." if n_rm == 0 else "."))
        other = [(n, r) for n, r in named if r["mge_tier"] == "1" and r["mge_category"] != "integrated_plasmid"]
        if other:
            rules = rule_texts()
            L.append("- Tier 1 in another category: " + "; ".join(
                "%s (%s, %s), %s Tier 1 by %s (%s)" % (r["element"], n, r["stratum"], r["mge_category"],
                                                      r["mge_tier_rule"], rules.get(r["mge_tier_rule"], "see "
                                                                                    "docs/mge_tier_criteria.md").rstrip("."))
                for n, r in other) + ".")
    for name, rows in (("set A", post), ("set B", conf)):
        if not rows:
            continue
        vv = [r for r in rows if r["set"] == "virus"]
        pv3 = [r for r in vv if r["mge_tier_rule"] == "PV3"]
        L.append("- Viruses, %s: %d of %d were called provirus or phage_plasmid, %d of them on viral signal only "
                 "(PV3: geNomad virus with a hallmark, or two virus tools): archaeal virion genes are rarely "
                 "recognised as capsid, terminase or portal genes." % (
                     name, _rate(rows, "virus", EXPECTED["virus"])[0], len(vv), len(pv3)))
    L += ["", "## Limitations", "",
          "- Decoys come from the 73 methanogen chromosomes only; specificity on other archaeal chromosomes (for example "
          "the Halobacteria that dominate the plasmid positives) is not measured here.",
          "- Plasmid positives are complete, extracted replicons placed next to their host's chromosomal proteins, not "
          "plasmids integrated into a chromosome; element evidence is given to every element alike, so the rules' "
          "element-evidence criterion is not tested for discrimination.",
          "- Plasmids and viruses carry no TIGER Pfam annotation; TIGER Pfam typing is exercised on the decoys only.",
          "- Set B has few plasmids (%d; the per-class cap on the unused pool, almost all Halobacteria) and few viruses "
          "(%d), so its positive rates have wide intervals; its role is to confirm the decoy rates on fresh windows." % (
              len(rd(os.path.join(SETS, "confirm", "plasmids.tsv"))), len(rd(os.path.join(SETS, "confirm", "viruses.tsv")))),
          "- Tiers are ordinal evidence levels; the rates above are not calibrated probabilities for genomes unlike "
          "these sets.", ""]
    return L


def main():
    text = render()
    if "--check" in sys.argv:
        ok = os.path.isfile(DOC) and open(DOC).read() == text
        print("VALIDATION_REVIEW_OK" if ok else "docs/tier_validation.md differs from the generated document")
        return 0 if ok else 1
    open(DOC, "w").write(text)
    print("wrote %s (%d lines)" % (os.path.relpath(DOC, REPO), len(text.splitlines())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
