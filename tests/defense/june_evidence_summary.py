#!/usr/bin/env python3
"""Write the defense-leaf evidence files from a tests/defense/june_evidence.sh run.

    python tests/defense/june_evidence_summary.py RUN_DIR PIPELINE_COMMIT

Writes RUN_DIR/evidence/{june_defense_islands,june_replication_arcogs,june_annotate_cargo,june_adaptive_cargo,
june_pytest}.txt. Each starts with 'pipeline_commit: <sha>' (tools/check_leaf.py --check evidence), lists the
commands with exit codes and runtimes (RUN_DIR/steps.tsv), embeds the result tables verbatim and compares them
with the baseline June tables in tests/fixtures/june (read-only).
"""
import datetime
import os
import platform
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BASE = os.path.join(REPO, "tests", "fixtures", "june", "output")


def rd(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) if os.path.isfile(path) else None


def block(title, path, max_lines=400):
    if not os.path.isfile(path):
        return [f"== {title}: MISSING ({path})"]
    lines = open(path, errors="replace").read().rstrip("\n").split("\n")
    more = [f"... ({len(lines) - max_lines} more lines)"] if len(lines) > max_lines else []
    return [f"== {title} ({os.path.basename(path)}, {len(lines) - 1} rows)"] + lines[:max_lines] + more


def header(sha, run, steps, names):
    vers = [f"python {platform.python_version()}", f"pandas {pd.__version__}"]
    for mod in ("numpy", "scipy", "statsmodels", "matplotlib", "pyhmmer"):
        try:
            vers.append(f"{mod} {__import__(mod).__version__}")
        except Exception:
            vers.append(f"{mod} not installed")
    out = [f"pipeline_commit: {sha}", f"generated_utc: {datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d %H:%M:%S}",
           f"run_dir: {run}", "environment: " + ", ".join(vers), "== steps (rc, seconds, command)"]
    for r in steps.itertuples(index=False):
        if r.step in names:
            out.append(f"{r.step}\trc={r.rc}\t{r.seconds}s\t{r.command}")
    return out


def qc_value(path, metric):
    d = rd(path)
    if d is None:
        return "NA"
    v = d.loc[d["metric"] == metric, d.columns[1]]
    return v.iloc[0] if len(v) else "NA"


def defense(run, sha, steps):
    o = os.path.join(run, "defense_islands")
    qc = os.path.join(o, "defense_mapping_qc.tsv")
    out = header(sha, run, steps, {"convert", "defense_islands", "defense_islands_any"})
    b_it = rd(os.path.join(BASE, "results", "defense_islands", "defense_island_intersections.tsv"))
    b_cls = rd(os.path.join(BASE, "results", "defense_islands", "defense_by_island_class.tsv")).set_index("mge_class")
    b_ge = rd(os.path.join(BASE, "results", "defense_islands", "defense_enrichment.tsv")).set_index("set")
    cls = rd(os.path.join(o, "defense_by_island_class.tsv")).set_index("mge_class")
    acls = rd(os.path.join(o, "antidefense_by_island_class.tsv"))
    ge = rd(os.path.join(o, "defense_enrichment.tsv"))
    sa = rd(os.path.join(o, "defense_systems_annotated.tsv"))
    sa_any = rd(os.path.join(run, "defense_islands_any", "defense_systems_annotated.tsv"))
    out += ["== baseline (June fixture) vs fixed"]
    out.append(f"systems counted on islands: baseline {len(b_it)} (incl. {int(b_it['type'].str.startswith('Anti').sum())} "
               f"anti-CRISPR, any-gene rule) -> fixed {qc_value(qc, 'defense_systems_on_island')} defense systems "
               f"(majority rule) / {qc_value(qc, 'defense_systems_on_island_any_gene')} (any gene); anti-defense on islands "
               f"{qc_value(qc, 'antidefense_systems_on_island')} of {qc_value(qc, 'antidefense_systems_placed')} (separate tables)")
    rm_b = int((b_it["subtype"] == "RM_Type_I").sum())
    rm_f = int(((sa["subtype"] == "RM_Type_I") & (sa["on_island"] == "yes")).sum())
    rm_a = int(((sa_any["subtype"] == "RM_Type_I") & (sa_any["on_island"] == "yes")).sum()) if sa_any is not None else -1
    out.append(f"RM_Type_I island-borne: baseline {rm_b} -> fixed {rm_f} (majority) / {rm_a} (--island-rule any)")
    for c in ("phage_plasmid", "virus", "plasmid"):
        if c in b_cls.index and c in cls.index:
            out.append(f"{c} islands with a defense system: baseline {b_cls.loc[c, 'islands_with_defense']}/"
                       f"{b_cls.loc[c, 'islands_total']} -> fixed {cls.loc[c, 'islands_with_system']}/{cls.loc[c, 'islands_total']}")
    for u in ("with_islands", "all_analysed"):
        r = ge[(ge["set"] == "defense_genes") & (ge["genomes"] == u)]
        if len(r):
            out.append(f"defense genes counted ({u} genomes): {r.iloc[0]['on_island']} on + {r.iloc[0]['off_island']} off = "
                       f"{r.iloc[0]['total']} (baseline: {b_ge.loc['defense_genes', 'on_island']} + "
                       f"{b_ge.loc['defense_genes', 'off_island']}; distinct defense CDS mapped: "
                       f"{qc_value(qc, 'defense_cds_distinct_mapped' + ('' if u == 'with_islands' else '_all_analysed_genomes'))})")
    cm = rd(os.path.join(o, "defense_contig_map.tsv"))
    if cm is not None:
        out.append("contig mapping methods: " + ", ".join(f"{k} {v}" for k, v in cm["method"].value_counts().items()))
    for f in ("defense_mapping_qc.tsv", "defense_system_enrichment.tsv", "defense_enrichment.tsv", "defense_by_island_class.tsv",
              "antidefense_by_island_class.tsv", "defense_subtype_enrichment.tsv", "defense_by_group_species.tsv",
              "defense_by_group_location.tsv", "defense_island_load_tests.tsv", "defense_island_load_model.tsv",
              "defense_island_load_by_group.tsv", "defense_multisystem_islands.tsv", "antidefense_systems_annotated.tsv",
              "metadata_join_report.tsv"):
        out += block(f, os.path.join(o, f))
    out += block("--island-rule any: defense_system_enrichment.tsv",
                 os.path.join(run, "defense_islands_any", "defense_system_enrichment.tsv"))
    return out


def replication(run, sha, steps):
    out = header(sha, run, steps, {"convert", "replication_all", "replication_panel"})
    base = rd(os.path.join(BASE, "results", "replication_arcogs", "replication_arcog_hits.tsv"))
    out.append(f"== baseline (June fixture): {len(base)} accepted hits, {base['arCOG'].nunique()} arCOGs, "
               f"{base[['genome', 'island_id']].drop_duplicates().shape[0]} islands (panel HMMs only, Z = proteins searched)")
    for comp in ("all", "panel"):
        o = os.path.join(run, f"replication_{comp}")
        h, c, i = (rd(os.path.join(o, f"replication_arcog_{x}.tsv")) for x in ("hits", "candidates", "islands"))
        if h is None:
            out.append(f"== competition {comp}: no outputs")
            continue
        out.append(f"== competition {comp}: {len(h)} accepted proteins, {h['profile_id'].nunique()} profiles, "
                   f"{h['island_uid'].nunique()} islands; {0 if c is None else len(c)} outscored/tied panel candidates; "
                   f"islands searched {int((i['searched'] == 'yes').sum())}/{len(i)}, without proteome "
                   f"{int((i['proteome_found'] == 'no').sum())}, unclassified {int((i['mge_class'] == 'unclassified').sum())}")
        for f in ("hits", "candidates", "presence", "class_enrichment", "missing_hmms"):
            out += block(f"competition {comp}: {f}", os.path.join(o, f"replication_arcog_{f}.tsv"), 200)
    out += block("baseline replication_arcog_hits.tsv (June fixture)",
                 os.path.join(BASE, "results", "replication_arcogs", "replication_arcog_hits.tsv"))
    return out


def cargo(run, sha, steps):
    out = header(sha, run, steps, {"convert", "annotate_cargo", "annotate_cargo_fail", "annotate_cargo_reuse"})
    fa = os.path.join(run, "in", "island_sequences.fna")
    heads = {ln[1:].split()[0] for ln in open(fa) if ln.startswith(">")} if os.path.isfile(fa) else set()
    for r in ("cargo", "cargo_reuse"):
        cur = rd(os.path.join(run, r, "curated_cargo.tsv"))
        if cur is not None:
            ok = set(cur["island_uid"]) <= heads and (cur["accession"] + "__" + cur["island_id"] == cur["island_uid"]).all()
            out.append(f"== {r}: {len(cur)} rows in {cur['island_uid'].nunique()} islands; tools "
                       f"{cur['tool'].value_counts().to_dict()}; every island_uid is a sequence of the island FASTA "
                       f"({len(heads)} islands): {ok}")
    for r in ("cargo", "cargo_fail", "cargo_reuse"):
        out += block(f"{r}: tools_run.tsv", os.path.join(run, r, "cargo_raw", "tools_run.tsv"))
        out.append(f"{r}: curated_cargo.tsv written: {os.path.isfile(os.path.join(run, r, 'curated_cargo.tsv'))}")
    out += block("cargo: curated_cargo.tsv", os.path.join(run, "cargo", "curated_cargo.tsv"))
    out += block("cargo_reuse: curated_cargo.tsv", os.path.join(run, "cargo_reuse", "curated_cargo.tsv"))
    for lg in ("annotate_cargo_fail",):
        out += block(f"log {lg}", os.path.join(run, "logs", f"{lg}.log"), 30)
    return out


def adaptive(run, sha, steps):
    o = os.path.join(run, "adaptive_cargo")
    out = header(sha, run, steps, {"convert", "adaptive_cargo"})
    g = rd(os.path.join(o, "adaptive_cargo_genes.tsv"))
    b = rd(os.path.join(BASE, "compare", "adaptive_cargo", "adaptive_cargo_genes.tsv"))
    if g is not None and b is not None:
        out.append("== tagged genes per category: baseline (substring panel on product) -> fixed")
        bc, fc = b["category"].value_counts(), g["category"].value_counts()
        for cat in sorted(set(bc.index) | set(fc.index)):
            out.append(f"{cat}\t{int(bc.get(cat, 0))}\t->\t{int(fc.get(cat, 0))}")
        g["kind"] = g["evidence"].str.split(":").str[0]
        out.append("== fixed evidence kinds per category")
        for (cat, k), n in g.groupby(["category", "kind"]).size().items():
            out.append(f"{cat}\t{k}\t{n}")
    for f in ("adaptive_cargo_annotation_qc.tsv", "adaptive_cargo_panel_validation.tsv", "adaptive_cargo_counts_species.tsv",
              "adaptive_cargo_counts_location.tsv", "adaptive_cargo_enrichment_species.tsv",
              "adaptive_cargo_enrichment_location.tsv", "adaptive_cargo_genes.tsv"):
        out += block(f, os.path.join(o, f), 300)
    for f in ("adaptive_cargo_counts_species.tsv", "adaptive_cargo_enrichment_species.tsv"):
        out += block(f"baseline {f} (June fixture)", os.path.join(BASE, "compare", "adaptive_cargo", f), 60)
    return out


def pytest_ev(run, sha, steps):
    out = header(sha, run, steps, {"pytest"})
    out += block("pytest tests/defense (run environment)", os.path.join(run, "logs", "pytest.log"), 80)
    return out


def main():
    run, sha = sys.argv[1], sys.argv[2]
    steps = pd.read_csv(os.path.join(run, "steps.tsv"), sep="\t", dtype=str, keep_default_na=False)
    ev = os.path.join(run, "evidence")
    os.makedirs(ev, exist_ok=True)
    for name, fn in (("june_defense_islands", defense), ("june_replication_arcogs", replication),
                     ("june_annotate_cargo", cargo), ("june_adaptive_cargo", adaptive), ("june_pytest", pytest_ev)):
        try:
            lines = fn(run, sha, steps)
        except Exception as e:                       # an evidence file must say what failed, not vanish
            lines = header(sha, run, steps, set(steps["step"])) + [f"SUMMARY ERROR: {type(e).__name__}: {e}"]
        with open(os.path.join(ev, name + ".txt"), "w") as fh:
            fh.write("\n".join(lines) + "\n")
        print(name, len(lines), "lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
