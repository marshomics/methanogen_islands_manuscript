#!/usr/bin/env python3
"""I4: the June 2026 methanogen run against the fixed pipeline, every changed headline traced to its cause.

    python tests/integration/before_after.py --v2 tests/integration/runs/methanogens \\
        --fixed WORK/after --fixed-extra WORK/after_ea/design --before-extra WORK/before_ea/probeA \\
        [--aggregation DIR] [--june tests/fixtures/june/output] [--signatures-offline TSV] [--signatures-run TSV] \\
        [--out docs/reports/before_after.md] [--tsv docs/reports/before_after.tsv]

WORK is the directory of `tools/offline_regression.py --work WORK --keep`. Three trees are compared:

  June    the June run's own output tables (tests/fixtures/june/output; baseline code).
  fixed   the fixed downstream scripts on the June island calls, MGE screen and re-BLAST table (offline regression,
          contract-format June inputs: genome outcomes from the June run logs, island-id families, legacy re-BLAST
          statuses). June -> fixed isolates the downstream fixes: the islands are the same.
  v2      the fixed pipeline end to end on the same 73 assemblies (output_v2). fixed -> v2 adds everything upstream
          of the downstream scripts: island calling, the MGE screen re-run, family clustering, the fixed re-BLAST,
          replicon typing and the sequence-level analyses.

Each headline row declares the findings whose fix can change it between June and fixed (`down`) and the upstream
sources it depends on between fixed and v2 (`up`). A source counts as changed only when this script measures a
difference in it (island sets, geNomad scores of identical islands, family partitions of identical islands,
re-BLAST status vocabulary, replicon types, analyses absent from the offline tree). A row is UNATTRIBUTED when its
value changes and no declared finding (June -> fixed) or no measured upstream source (fixed -> v2) explains it.
Prints BEFORE_AFTER_ATTRIBUTED_OK when every changed row is attributed, else BEFORE_AFTER_UNATTRIBUTED and the rows.
"""
import argparse
import collections
import datetime
import math
import os
import re
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "bin"))
from collect_islands import island_intervals  # noqa: E402
from mi_common.keys import safe_island_id  # noqa: E402

JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
META = os.path.join(REPO, "nanopore_metadata_cds.txt")
NA = "n/a"


# ----------------------------------------------------------------------------------------------------------- trees
class Tree:
    def __init__(self, root, label):
        self.root, self.label, self._c = root, label, {}

    def has(self, rel):
        return bool(self.root) and os.path.isfile(os.path.join(self.root, rel))

    def t(self, rel):
        """Table as strings (CR stripped), or None when absent/empty."""
        if rel not in self._c:
            df = None
            p = os.path.join(self.root, rel) if self.root else ""
            if p and os.path.isfile(p) and os.path.getsize(p) > 0:
                try:
                    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment=None)
                    df.columns = [c.strip().strip("\r") for c in df.columns]
                    df = df.apply(lambda s: s.str.rstrip("\r"))
                except pd.errors.EmptyDataError:
                    df = None
            self._c[rel] = df
        return self._c[rel]

    def kv(self, rel):
        df = self.t(rel)
        return {} if df is None else dict(zip(df.iloc[:, 0], df.iloc[:, 1]))


def f(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def g(x, d=3):
    """Number to a short string (d significant digits)."""
    v = f(x)
    if math.isnan(v):
        return NA
    if v == int(v) and abs(v) < 1e6:
        return str(int(v))
    return f"{v:.{d}g}"


def counts(series, order=None):
    c = collections.Counter(series)
    keys = order or sorted(c)
    return ", ".join(f"{k} {c[k]}" for k in keys if c.get(k))


def meta():
    m = pd.read_csv(META, sep="\t", dtype=str, keep_default_na=False)
    m.columns = [c.strip() for c in m.columns]
    m = m.apply(lambda s: s.str.strip())
    return m.set_index("accession")


# ------------------------------------------------------------------------------------------------ island-level data
def islands(tree):
    """qc-pass islands: DataFrame with key, accession, segments, length, type, source."""
    c = tree.t("results/island_calls.tsv")
    if c is None:
        return None
    c = c[c["qc_pass"].isin(["1", "True", "true"])] if "qc_pass" in c.columns else c
    rows = []
    for _, r in c.iterrows():
        segs = island_intervals(r.get("coord", ""), r.get("replicon", ""), r.get("start", ""), r.get("end", ""))
        rows.append({"accession": r["accession"], "island_id": r["island_id"], "segments": tuple(segs),
                     "length_bp": f(r.get("length_bp")), "type": r.get("type", ""), "source": r.get("source", ""),
                     "uid": r.get("island_uid", "")})
    return pd.DataFrame(rows)


def match_islands(a, b):
    """Pair islands of two trees genome by genome by segment overlap. Returns (pairs, only_a, only_b);
    pairs = list of (row_a, row_b, kind) with kind 'identical' or 'boundary'."""
    pairs, only_a, only_b = [], [], []
    for acc in sorted(set(a.accession) | set(b.accession)):
        A = [r for _, r in a[a.accession == acc].iterrows()]
        B = [r for _, r in b[b.accession == acc].iterrows()]
        used = set()
        for ra in A:
            best, bo = None, 0
            for j, rb in enumerate(B):
                if j in used:
                    continue
                ov = sum(max(0, min(h1, h2) - max(l1, l2) + 1)
                         for c1, l1, h1 in ra.segments for c2, l2, h2 in rb.segments if c1 == c2)
                if ov > bo:
                    best, bo = j, ov
            if best is None:
                only_a.append(ra)
            else:
                used.add(best)
                rb = B[best]
                pairs.append((ra, rb, "identical" if sorted(ra.segments) == sorted(rb.segments) else "boundary"))
        only_b += [rb for j, rb in enumerate(B) if j not in used]
    return pairs, only_a, only_b


def ikey(accession, island_id):
    """(accession, island id) key; the fixed tables write safe island ids ('|' -> '_'), so both sides are mapped."""
    return f"{accession}\t{safe_island_id(island_id)}"


def mge_table(tree):
    df = tree.t("results/island_mge_analysis/island_mge_classification.tsv")
    if df is None:
        return None
    return df.set_index(pd.Index([ikey(a, i) for a, i in zip(df["accession"], df["island_id"])]))


# ------------------------------------------------------------------------------------------------------- metrics
# Each metric: fn(tree) -> str. Trees carry .fmt ('june' for the baseline tables, 'v2' for the fixed tables).
def m_genomes(t):
    p = os.path.join(t.root or "", "logs", "genomes.list")
    if t.root and os.path.isfile(p):
        with open(p) as fh:
            return str(sum(1 for line in fh if line.strip()))
    s = t.t("results/island_summary_per_genome.tsv")
    return str(len(s)) if s is not None else NA


def m_outcomes(t):
    s = t.t("results/island_summary_per_genome.tsv")
    return NA if s is None else counts(s["status"])


def m_carrying(t):
    s = t.t("results/island_summary_per_genome.tsv")
    return NA if s is None else str(int((s["n_islands"].map(f) > 0).sum()))


def m_islands(t):
    i = islands(t)
    return NA if i is None else str(len(i))


def m_caller(t):
    s = t.t("results/island_summary_per_genome.tsv")
    if s is None:
        return NA
    cols = [("TIGER only", "n_tiger_only"), ("Islander only", "n_islander_only"), ("both", "n_both")]
    if "n_inferred" in s.columns:  # islands TIGER infers across a contig break (-cross mode); fixed genome table
        cols.append(("inferred across a contig break", "n_inferred"))
    return ", ".join(f"{k} {int(s[c].map(f).sum())}" for k, c in cols)


def m_type(t):
    i = islands(t)
    return NA if i is None else counts(i["type"])


def m_length(t):
    i = islands(t)
    if i is None or not len(i):
        return NA
    L = i["length_bp"] / 1000
    return f"median {L.median():.1f} kb (range {L.min():.1f}-{L.max():.1f})"


def m_rejected(t):
    s = t.t("results/island_summary_per_genome.tsv")
    return NA if s is None else str(int(s["n_rejected"].map(f).sum()))


def m_tiger_mode(t):
    s = t.t("results/island_summary_per_genome.tsv")
    if s is None:
        return NA
    if "tiger_mode" not in s.columns:  # the June driver ran tiger.pl with its default -cross intact only (L06)
        return f"intact {len(s)}"
    return counts(s["tiger_mode"])


def m_replicons(t):
    r = t.t("results/replicon_summary.tsv")
    if r is not None and "replicon_type" in r.columns:
        return counts(r["replicon_type"])
    c = t.t("results/island_calls.tsv")
    if c is not None and "replicon_type" in c.columns:
        return "island replicons: " + counts(c["replicon_type"])
    return "not typed (no replicon table)"


def m_load_by_species(t):
    s = t.t("results/island_summary_per_genome.tsv")
    if s is None:
        return NA
    md = meta()
    s = s[s["accession"].isin(md.index)].copy()
    s["sp"] = s["accession"].map(md["species"])
    out = []
    for sp, d in s.groupby("sp"):
        n = d["n_islands"].map(f)
        miss = int(n.isna().sum())
        out.append(f"{sp} {n.mean():.3f} over {int(n.notna().sum())} genomes ({int((n == 0).sum())} with 0"
                   + (f"; {miss} without a value, not counted)" if miss else ")"))
    return "; ".join(out)


def _load_test(t, factor):
    lt = t.t("compare/stats/load_tests.tsv")
    if lt is None:
        return NA
    if "metric" in lt.columns:  # June: rank tests
        d = lt[(lt["factor"] == factor) & (lt["test"] == "Kruskal-Wallis")]
        parts = [f"KW {r.metric} p={g(r.p)}" for r in d.itertuples() if r.metric in ("islands_per_Mb", "n_islands")]
        n = d["n"].iloc[0] if len(d) else NA
        s = t.t("results/island_summary_per_genome.tsv")
        nm = int(s["accession"].isin(meta().index).sum()) if s is not None else 0
        used = sum(int(f(x)) for x in str(n).split(";") if not math.isnan(f(x)))
        return "; ".join(parts) + f" (n={n}: {used} of the {nm} genomes with metadata)"
    d = lt[lt["factor"] == factor]
    if not len(d):
        return NA
    r = d.iloc[0]
    return (f"{r['family']} GLM LR p={g(r['p'])}; {r['rate_ratios_95CI']} (n={r['n_genomes']}, "
            f"{r['n_zero_island_genomes']} with 0 islands, offset log genome length)")


def m_load_species(t):
    return _load_test(t, "species")


def m_load_location(t):
    return _load_test(t, "location")


def m_mge_classes(t):
    s = t.t("results/island_mge_analysis/mge_class_summary.tsv")
    if s is None:
        return NA
    c = collections.Counter()
    for r in s.itertuples():
        c[r.mge_class] += int(f(r.n))
    return ", ".join(f"{k} {c[k]}" for k in sorted(c))


def m_mge_confidence(t):
    s = t.t("results/island_mge_analysis/mge_class_summary.tsv")
    if s is None:
        return NA
    c = collections.Counter()
    for r in s.itertuples():
        c[r.mge_confidence] += int(f(r.n))
    return ", ".join(f"{k} {c[k]}" for k in sorted(c))


def m_score_type(t):
    df = t.t("results/island_mge_analysis/island_mge_classification.tsv")
    if df is None:
        return NA
    if "genomad_score_type" in df.columns:
        return ", ".join(sorted(set(df["genomad_score_type"])))
    p = os.path.join(t.root, "results/island_mge_analysis/classification_criteria.md")
    txt = open(p).read() if os.path.isfile(p) else ""
    return "described as 'calibrated'" if "calibrated" in txt else "not stated"


def tests_summary(df, what, labels=None):
    """'k of n <what> q<0.05', where n counts only the rows that carry a q-value (rows that were tested). Rows the
    pipeline did not test (no q; e.g. test 'not_tested', note 'fewer than 3 carrier genomes') are reported
    separately with the table's own note and are never counted as tests."""
    q = df["q_BH"].map(f)
    tested = q.notna()
    s = f"{int((q < 0.05).sum())} of {int(tested.sum())} {what} q<0.05"
    if labels:
        s += f" ({', '.join(labels)})"
    untested = df[~tested]
    if len(untested):
        notes = sorted({n for n in untested["note"] if n}) if "note" in untested.columns else []
        s += f"; {len(untested)} not tested" + (f" ({'; '.join(notes)})" if notes else "")
    return s


def m_mge_enrich(t, factor):
    rel = f"compare/stats/mge_class_enrichment_by_{factor}.tsv"
    df = t.t(rel)
    if df is None:
        return NA
    q = df["q_BH"].map(f)
    lab = [f"{r.mge_class}/{r.group}" for r in df[q < 0.05].itertuples()]
    return tests_summary(df, "tests", lab)


def m_def_systems(t):
    q = t.kv("results/defense_islands/defense_mapping_qc.tsv")
    if not q:
        return NA
    if "systems_defense" in q:
        return f"{q['systems_total']} systems: {q['systems_defense']} defense, {q['systems_antidefense']} anti-defense"
    return f"{q['systems_total']} systems, all analysed as defense"


def m_def_on_island(t):
    q = t.kv("results/defense_islands/defense_mapping_qc.tsv")
    if not q:
        return NA
    if "defense_systems_on_island" in q:
        a = t.t("results/defense_islands/antidefense_systems_annotated.tsv")
        na = 0 if a is None else int((a["on_island"].isin(["1", "True", "true", "yes"])).sum())
        return f"{q['defense_systems_on_island']} defense + {na} anti-defense systems on islands"
    return f"{q['systems_on_island']} systems on islands (defense and anti-defense together)"


def m_def_islands(t):
    d = t.t("results/defense_islands/defense_by_island_class.tsv")
    if d is None:
        return NA
    col = "islands_with_system" if "islands_with_system" in d.columns else "islands_with_defense"
    d = d[d["mge_class"].str.lower() != "all"] if "mge_class" in d.columns else d
    return f"{int(d[col].map(f).sum())} of {int(d['islands_total'].map(f).sum())} islands carry >=1 defense system"


def m_def_by_class(t):
    d = t.t("results/defense_islands/defense_by_island_class.tsv")
    if d is None:
        return NA
    col = "islands_with_system" if "islands_with_system" in d.columns else "islands_with_defense"
    return "; ".join(f"{r['mge_class']} {r[col]}/{r['islands_total']}" for _, r in d.iterrows())


def m_def_gene_enrich(t):
    d = t.t("results/defense_islands/defense_enrichment.tsv")
    if d is None:
        return NA
    if "total" not in d.columns:
        dg = d[d["set"] == "defense_genes"].iloc[0]
        fi = d[d["set"].str.startswith("Fisher")]
        return f"{int(f(dg.on_island) + f(dg.off_island))} defense genes ({dg.on_island} on islands); " + \
            (fi["frac_on_island"].iloc[0] if len(fi) else "")
    dg = d[d["set"] == "defense_genes"].copy()
    dg["_n"] = dg["n_genomes"].map(f)
    parts = [f"{r.total} defense genes ({r.on_island} on islands) in {r.n_genomes} genomes, sample OR "
             f"{g(r.sample_odds_ratio_vs_other)}" for r in dg.sort_values("_n").itertuples()]
    return "; ".join(parts) + " (descriptive, no p-value: genes are not independent)"


def m_def_system_enrich(t):
    d = t.t("results/defense_islands/defense_system_enrichment.tsv")
    if d is None:
        return "not tested"
    out = []
    for r in d.itertuples():
        out.append(f"{r.rule}: obs {g(r.observed_on_island)} vs exp {g(r.expected_on_island)} "
                   f"(O/E {g(r.obs_exp_ratio)}, p={g(r.p)})")
    return "; ".join(out[:2])


def m_def_subtypes(t):
    d = t.t("results/defense_islands/defense_subtype_enrichment.tsv")
    if d is None:
        return NA
    q, o = d["q_BH"].map(f), pd.to_numeric(d["odds_ratio"], errors="coerce")   # keeps inf (all systems on islands)
    enr, dep = d[(q < 0.05) & (o > 1)], d[(q < 0.05) & (o < 1)]
    if "direction" in d.columns:  # fixed table: the test's own call (odds ratios can be infinite)
        enr = d[(q < 0.05) & (d["direction"] == "enriched")]
        dep = d[(q < 0.05) & (d["direction"] == "depleted")]
    if "test" in d.columns:
        tested = d[d["test"] != "not_tested"]
        tests = ", ".join(sorted(set(tested["test"])))
        mq = tested["q_BH"].map(f).min() if len(tested) else float("nan")
        return (f"{len(tested)} of {len(d)} subtypes tested ({tests}); q<0.05: {len(enr)} enriched"
                + (f" ({', '.join(enr.subtype)})" if len(enr) else "") + f", {len(dep)} depleted; min q {g(mq)}")
    return (f"{len(d)} subtypes tested (Fisher, systems as units); q<0.05: {len(enr)} enriched "
            f"({', '.join(enr.subtype)}), {len(dep)} depleted")


def m_def_load(t):
    d = t.t("results/defense_islands/defense_island_load_tests.tsv")
    if d is None:
        # June wrote no table (figure only). Recomputed from its systems table as the June code did: island-borne
        # systems counted per genome over genomes with >= 1 such system (DC-04), Kruskal-Wallis across species.
        a = t.t("results/defense_islands/defense_systems_annotated.tsv")
        if a is None:
            return NA
        from scipy.stats import kruskal
        md = meta()
        per = a[a["on_island"].isin(["yes", "True", "true", "1"])].groupby("genome").size()
        per = per[per.index.isin(md.index)]
        sp = md.loc[per.index, "species"]
        grp = {k: per[sp == k] for k in sorted(set(sp))}
        desc = ", ".join(f"{k} n={len(v)} mean {v.mean():.3f}" for k, v in grp.items())
        return (f"no table (figure only); recomputed as coded: KW species p={g(kruskal(*grp.values()).pvalue)} "
                f"over the {len(per)} genomes with >=1 island-borne system ({desc})")
    out = [f"{r.term} p={g(r.p)}" for r in d.itertuples() if r.term not in ("", "Residual")]
    return f"{d['family'].iloc[0]} GLM on {d['n'].iloc[0]} genomes: " + "; ".join(out)


def m_def_rm_intestini(t):
    d = t.t("results/defense_islands/defense_by_group_species.tsv")
    if d is None:
        return NA
    if "group" in d.columns:
        r = d[(d["subtype"] == "RM_Type_I") & (d["group"] == "intestini")]
        return NA if not len(r) else f"OR {g(r.odds_ratio.iloc[0])}, p={g(r.p.iloc[0])}, q={g(r.q_BH.iloc[0])} " \
                                      f"(island-borne systems, top-12 subtypes)"
    r = d[d["subtype"] == "RM_Type_I"]
    if not len(r):
        return NA
    r = r.iloc[0]
    return (f"carriage {r['carriers_by_level']}: OR {g(r['odds_ratio'])} [{g(r['ci_low'])}, {g(r['ci_high'])}], "
            f"p={g(r['p'])}, q={g(r['q_BH'])} ({r['test']})")


def m_def_group_sig(t):
    d = t.t("results/defense_islands/defense_by_group_species.tsv")
    if d is None:
        return NA
    return tests_summary(d, "subtype x species tests")


def m_cargo_tags(t):
    d = t.t("compare/adaptive_cargo/adaptive_cargo_genes.tsv")
    if d is None:
        return NA
    return f"{len(d)} genes in {d.groupby(['accession', 'island_id']).ngroups} islands: {counts(d['category'])}"


def m_cargo_rm(t):
    d = t.t("compare/adaptive_cargo/adaptive_cargo_genes.tsv")
    if d is None:
        return NA
    r = d[d["category"] == "restriction_modification"]
    return f"{r.groupby(['accession', 'island_id']).ngroups} islands"


def m_cargo_denoms(t):
    d = t.t("compare/adaptive_cargo/adaptive_cargo_counts_species.tsv")
    if d is None:
        return NA
    if "n_islands_in_group" in d.columns:
        x = d[["group", "n_islands_in_group"]].drop_duplicates()
        return ", ".join(f"{r.group} {r.n_islands_in_group}" for r in x.itertuples())
    row = d[d["category"].str.startswith("total_islands")]
    if len(row):
        r = row.iloc[0]
        return ", ".join(f"{c} {r[c]}" for c in d.columns[1:3])
    # the June table puts the denominators in the header: category, intestini, smithii, total_islands_per_group->, 2, 6
    cols = list(d.columns)
    if "total_islands_per_group->" in cols:
        i = cols.index("total_islands_per_group->")
        return ", ".join(f"{cols[1 + k]} {cols[i + 1 + k]}" for k in range(i - 1))
    return NA


def m_cargo_sig(t):
    d = t.t("compare/adaptive_cargo/adaptive_cargo_enrichment_species.tsv")
    if d is None:
        return NA
    return tests_summary(d, "category x species tests")


def m_families(t):
    d = t.t("results/families/island_families.tsv")
    if d is None:
        return NA
    sizes = d.groupby("family_id").size()
    return (f"{len(d)} islands in {len(sizes)} families ({int((sizes == 1).sum())} singletons; "
            f"largest {int(sizes.max())})")


def m_fpa_zero(t):
    d = t.t("results/families/family_presence_absence.tsv")
    if d is None:
        return NA
    num = d.drop(columns=[d.columns[0]]).apply(lambda s: s.map(f))
    num = num[[c for c in num.columns if not num[c].isna().all()]]
    z = int((num.fillna(0).sum(axis=0) == 0).sum())
    return f"{z} of {num.shape[1]} genome columns all zero"


def m_permanova(t):
    d = t.t("compare/stats/family_permanova.tsv")
    if d is None:
        return NA
    if "pseudo_F" in d.columns:
        return "; ".join(f"{r.factor} F={g(r.pseudo_F)} p={g(r.p)} (one factor at a time)" for r in d.itertuples())
    d = d[d["term"].isin(["species", "location"])]
    return "; ".join(f"{r.term} R2={g(r.R2)} F={g(r.F)} p={g(r.p)}" for r in d.itertuples()) + \
        f" (joint model, marginal SS, n={d['n_genomes'].iloc[0]})"


def m_permdisp(t):
    d = t.t("compare/stats/family_permdisp.tsv")
    if d is None:
        return "not tested"
    return "; ".join(f"{r.factor} F={g(r.F)} p={g(r.p)}" for r in d.itertuples())


def m_occupancy(t):
    d = t.t("results/family_occupancy/family_occupancy_summary.tsv")
    if d is None:
        return NA
    cols = [c for c in d.columns if c.startswith("n_") and c != "n_genomes_total"]
    return ", ".join(f"{c[2:]} {int(d[c].map(f).sum())}" for c in cols)


def m_betadiv_test(t):
    d = t.t("compare/betadiv/betadiversity_tests.tsv")
    if d is not None:
        d = d[d["component"] == "turnover_sim"]
        return "; ".join(f"{r.factor} turnover_sim within {g(r.mean_within)} vs between {g(r.mean_between)}, "
                         f"permutation p={g(r.p)}" for r in d.itertuples())
    d = t.t("compare/betadiv/betadiversity_by_group.tsv")
    if d is None or "MWU_turnover_within_vs_between_p" not in d.columns:
        return NA
    d = d[d["MWU_turnover_within_vs_between_p"] != ""]
    return "; ".join(f"{r.comparison} MWU p={g(r.MWU_turnover_within_vs_between_p)}" for r in d.itertuples())


def m_baselga(t):
    d = t.t("compare/betadiv/betadiversity_by_group.tsv")
    if d is None:
        return NA
    if "component" in d.columns:
        d = d[d["factor"] == "species"]
        x = {r.component: r for r in d.itertuples()}
        parts = [f"{k} within {g(x[k].mean_within)}" for k in ("turnover_sim", "nestedness_sne") if k in x]
        n = d["n_genomes"].iloc[0] if len(d) else NA
        ex = d["n_excluded_no_family"].iloc[0] if len(d) else NA
        return "species: " + ", ".join(parts) + f" (n={n}; {ex} genomes without families excluded)"
    r = d[d["comparison"].str.contains("within", case=False) & d["comparison"].str.contains("species", case=False)]
    if not len(r):
        return NA
    r = r.iloc[0]
    return f"species: turnover_sim within {g(r.mean_turnover_sim)}, nestedness_sne within " \
           f"{g(r.mean_nestedness_sne)} (empty genomes included)"


def m_crispr(t):
    h = t.t("compare/crispr/crispr_spacer_island_hits.tsv")
    if h is None:
        return "not run"
    fam = h["family_id"] if "family_id" in h.columns else pd.Series(dtype=str)
    unm = int((fam == "").sum()) + int(fam.str.contains(r"\|", regex=True).sum())
    s = t.t("compare/crispr/crispr_targeting_summary.tsv")
    ks = 0 if s is None else int(s["family_id"].str.contains(r"\|", regex=True).sum())
    return f"{len(h)} spacer-island hits, {unm} without a family; {ks} summary rows keyed acc|island"


def m_rda(t):
    d = t.t("compare/rda/rda_tests.tsv")
    if d is None:
        return "not run"
    pcol = "p_perm" if "p_perm" in d.columns else ("p" if "p" in d.columns else None)
    r2 = "adj_R2" if "adj_R2" in d.columns else ("adj_r2" if "adj_r2" in d.columns else None)
    def label(r):  # fixed table: one row per test type (marginal / conditional / full) and predictor set
        return f"{r['test_type']} {r['predictor_set']}" if "test_type" in d.columns else str(r[d.columns[0]])
    return "; ".join(f"{label(r)} adjR2={g(r[r2]) if r2 else NA} p={g(r[pcol]) if pcol else NA}"
                     for _, r in d.iterrows())


def m_reblast(t):
    d = t.t("results/island_reference_status.tsv")
    if d is None:
        return NA
    return counts(d["status"])


# extra analyses (directories: before probe, fixed design run, v2 results/extra_analyses)
def _ea_ran(t, name):
    pre = getattr(t, "ea_prefix", None)
    return pre is not None and os.path.isdir(os.path.join(t.root, pre, name))


def _ea(t, name, rel):
    return t.t(os.path.join(t.ea_prefix, name, rel)) if _ea_ran(t, name) else None


def _ea_status(t, name):
    s = _ea(t, name, "analysis_status.tsv")
    if s is None:
        return None
    kv = dict(zip(s.iloc[:, 0], s.iloc[:, 1]))
    return kv.get("status", "") + (f" ({kv.get('reason', '')[:90]})" if kv.get("reason") else "")


def m_ea_marker(t):
    if not _ea_ran(t, "marker_sensitivity"):
        return "not run"
    st = _ea_status(t, "marker_sensitivity")
    d = _ea(t, "marker_sensitivity", "detection_by_phylum.tsv")
    rows = 0 if d is None else len(d)
    if st is None:
        return f"no status record; detection_by_phylum {rows} rows"
    return f"{st}; detection_by_phylum {rows} rows"


def m_ea_ecology(t):
    if not _ea_ran(t, "genome_ecology"):
        return "not run"
    st = _ea_status(t, "genome_ecology")
    tr = _ea(t, "genome_ecology", "per_genome_traits.tsv")
    gs = ""
    if tr is not None and "genome_size" in tr.columns:
        gs = f"; genome_size distinct values {tr['genome_size'].nunique()} over {len(tr)} genomes"
    lr = _ea(t, "genome_ecology", "count_glm_lr_tests.tsv")
    sp = _ea(t, "genome_ecology", "spearman_correlations.tsv")
    res = ""
    if lr is not None:
        q = lr["q_BH"].map(f)
        res = f"; count-GLM LR tests {len(lr)}, q<0.05 {int((q < 0.05).sum())}"
    elif sp is not None:
        p = sp["p"].map(f)
        res = f"; Spearman tests {len(sp)}, p<0.05 {int((p < 0.05).sum())}"
    return (st or "no status record") + gs + res


def m_ea_cooc(t):
    if not _ea_ran(t, "mge_cooccurrence"):
        return "not run"
    st = _ea_status(t, "mge_cooccurrence")
    d = _ea(t, "mge_cooccurrence", "cooccurrence_observed_expected.tsv")
    if d is None:
        return st or "not run"
    same = int((d["observed"].map(f) == d["expected"].map(f)).sum())
    pc = "q_BH" if "q_BH" in d.columns else "q_perm"
    q = d[pc].map(f)
    return (st + "; " if st else "") + f"{len(d)} class pairs, observed==expected in {same}, q<0.05 {int((q < 0.05).sum())}"


# -------------------------------------------------------------------------------------------- headline definitions
# id, section, label, fn, down (June -> fixed findings), up (fixed -> v2 sources)
UP_SOURCES = {
    "ISLANDS": "island sets (calling: L06 TIGER mode, CC-06 caller circularity, CC-38 Reject rule, CC-34/L05 replicon "
               "typing, CC-03/CC-04 pinned TIGER and patch series, CC-02/L04 reference DB; and TIGER's run-to-run choice "
               "among equally supported references, an upstream behaviour: tests/integration/tiger_replicates.tsv)",
    "MGESCREEN": "MGE screen re-run (geNomad version as measured; MC-02 CONJScan search; MC-23 clean re-runs)",
    "FAMILIES": "family clustering of all islands (CS-00; the offline tree uses provisional island-id families)",
    "REBLAST": "re-BLAST statuses from the fixed island_reblast.py (CC-17, CC-18, CC-19, CC-20, CC-22; the offline "
               "tree uses the June table through --legacy-status)",
    "REPLICONS": "replicon table: a row for every replicon of every analysed genome (CC-13) and replicon typing "
                 "(L05, CC-34)",
    "SEQUENCES": "analysis needs sequences or run directories and is absent from the offline tree",
    "TIGERMODE": "TIGER mode per genome (L06 --tiger-mode auto; CC-06 the same circularity for both callers)",
}

ROWS = [
    # A. island calls (June -> fixed: same calls; only the genome-table vocabulary and the derived counts change)
    ("A1", "Island calls", "genomes analysed", m_genomes, [], ["ISLANDS"]),
    ("A2", "Island calls", "genome outcome", m_outcomes, ["L01", "CC-14"], ["ISLANDS"]),
    ("A3", "Island calls", "genomes with >=1 island", m_carrying, [], ["ISLANDS"]),
    ("A4", "Island calls", "islands (qc pass)", m_islands, [], ["ISLANDS"]),
    ("A5", "Island calls", "islands by caller", m_caller, [], ["ISLANDS"]),
    ("A6", "Island calls", "TIGER island type", m_type, [], ["ISLANDS"]),
    ("A7", "Island calls", "island length", m_length, [], ["ISLANDS"]),
    ("A8", "Island calls", "rejected candidates", m_rejected, [], ["ISLANDS"]),
    ("A9", "Island calls", "TIGER mode", m_tiger_mode, [], ["TIGERMODE"]),
    ("A10", "Island calls", "replicons tabulated, by type", m_replicons, ["L05", "CC-13"], ["REPLICONS"]),
    ("A11", "Island calls", "mean islands per genome", m_load_by_species, ["L01", "L02", "CC-14"], ["ISLANDS"]),
    ("A12", "Island calls", "re-BLAST status (island x reference genome)", m_reblast, [], ["REBLAST", "ISLANDS"]),
    # B. island load
    ("B1", "Island load", "species", m_load_species, ["L02", "L03", "CS-05"], ["ISLANDS"]),
    ("B2", "Island load", "location", m_load_location, ["L02", "L03", "CS-05"], ["ISLANDS"]),
    # C. MGE classes
    ("C1", "MGE classes", "islands per class", m_mge_classes,
     ["MC-00", "MC-01", "MC-03", "MC-06", "MC-07", "MC-11", "MC-22"], ["ISLANDS", "MGESCREEN"]),
    ("C2", "MGE classes", "confidence", m_mge_confidence, ["MC-00", "MC-01", "MC-03", "MC-06", "MC-07"],
     ["ISLANDS", "MGESCREEN"]),
    ("C3", "MGE classes", "geNomad score type", m_score_type, ["MC-08"], ["MGESCREEN"]),
    ("C4", "MGE classes", "class x species enrichment", lambda t: m_mge_enrich(t, "species"),
     ["CS-06", "MC-00", "MC-06", "MC-12"], ["ISLANDS", "MGESCREEN", "FAMILIES"]),
    ("C5", "MGE classes", "class x location enrichment", lambda t: m_mge_enrich(t, "location"),
     ["CS-06", "MC-00", "MC-06", "MC-12"], ["ISLANDS", "MGESCREEN", "FAMILIES"]),
    # D. defense
    ("D1", "Defense", "DefenseFinder systems", m_def_systems, ["DC-02", "DC-27"], []),
    ("D2", "Defense", "systems on islands", m_def_on_island, ["DC-02", "DC-14"], ["ISLANDS"]),
    ("D3", "Defense", "islands with a defense system", m_def_islands, ["DC-02", "DC-14"], ["ISLANDS"]),
    ("D4", "Defense", "islands with a defense system, by MGE class", m_def_by_class,
     ["DC-02", "DC-14", "MC-00", "MC-06"], ["ISLANDS", "MGESCREEN"]),
    ("D5", "Defense", "gene-level table", m_def_gene_enrich, ["DC-00", "DC-01", "DC-02"], ["ISLANDS"]),
    ("D6", "Defense", "system-level enrichment", m_def_system_enrich, ["DC-01"], ["ISLANDS"]),
    ("D7", "Defense", "subtype enrichment", m_def_subtypes, ["DC-00", "DC-02", "DC-07", "DC-13"],
     ["ISLANDS", "FAMILIES"]),
    ("D8", "Defense", "island-borne defense load", m_def_load, ["DC-04", "DC-08"], ["ISLANDS"]),
    ("D9", "Defense", "RM_Type_I x species", m_def_rm_intestini, ["DC-05", "DC-06"], ["ISLANDS", "FAMILIES"]),
    ("D10", "Defense", "subtype x species tests", m_def_group_sig, ["DC-05", "DC-06"], ["ISLANDS", "FAMILIES"]),
    # E. adaptive cargo
    ("E1", "Adaptive cargo", "tagged genes", m_cargo_tags, ["DC-22", "DC-23"], ["ISLANDS"]),
    ("E2", "Adaptive cargo", "restriction-modification islands", m_cargo_rm, ["DC-23"], ["ISLANDS"]),
    ("E3", "Adaptive cargo", "islands per species (denominator)", m_cargo_denoms, ["DC-24"], ["ISLANDS"]),
    ("E4", "Adaptive cargo", "category x species tests", m_cargo_sig, ["DC-22", "DC-23", "DC-24", "DC-25"],
     ["ISLANDS", "FAMILIES"]),
    # F. families and comparative statistics
    ("F1", "Families and comparisons", "island families", m_families, ["CS-00", "CS-01", "CS-02"],
     ["ISLANDS", "FAMILIES"]),
    ("F2", "Families and comparisons", "family presence/absence", m_fpa_zero, ["CS-00", "CS-04"],
     ["ISLANDS", "FAMILIES"]),
    ("F3", "Families and comparisons", "PERMANOVA", m_permanova, ["CS-00", "CS-03", "CS-04"], ["ISLANDS", "FAMILIES"]),
    ("F4", "Families and comparisons", "PERMDISP", m_permdisp, ["CS-03"], ["ISLANDS", "FAMILIES"]),
    ("F5", "Families and comparisons", "family occupancy (family x genome)", m_occupancy,
     ["CS-00", "CS-11", "CS-12", "CS-13"], ["ISLANDS", "FAMILIES", "REBLAST"]),
    ("F6", "Families and comparisons", "within- vs between-group turnover", m_betadiv_test, ["CS-00", "CS-23"],
     ["ISLANDS", "FAMILIES"]),
    ("F7", "Families and comparisons", "Baselga partition", m_baselga, ["CS-00", "CS-24"], ["ISLANDS", "FAMILIES"]),
    ("F8", "Families and comparisons", "CRISPR spacer targeting", m_crispr,
     ["CS-00", "CS-14", "CS-15", "CS-16", "CS-17", "CS-18", "CS-19"], ["SEQUENCES", "ISLANDS", "FAMILIES"]),
    ("F9", "Families and comparisons", "db-RDA", m_rda, ["L07", "CS-20", "CS-21", "CS-22"],
     ["SEQUENCES", "ISLANDS", "FAMILIES"]),
    # G. extra analyses (June did not run them: 'June' = the baseline scripts on the June tables, probe A)
    ("G1", "Extra analyses", "marker sensitivity", m_ea_marker, ["EA-00", "EA-01", "EA-02", "EA-03", "EA-04", "EA-05"],
     ["ISLANDS", "MGESCREEN"]),
    ("G2", "Extra analyses", "genome ecology", m_ea_ecology, ["EA-06", "EA-07", "EA-08", "EA-09", "EA-10"],
     ["ISLANDS", "MGESCREEN"]),
    ("G3", "Extra analyses", "MGE co-occurrence", m_ea_cooc, ["EA-12", "EA-13", "EA-14", "EA-16", "EA-17"],
     ["ISLANDS", "MGESCREEN"]),
]


# ------------------------------------------------------------------------------------------- upstream comparisons
JUNE_VERSIONS = os.path.join(REPO, "tests", "integration", "june_tool_versions.tsv")


def tool_version_june(component):
    """Version of a June tool from tests/integration/june_tool_versions.tsv (read from the June logs)."""
    if not os.path.isfile(JUNE_VERSIONS):
        return "not recorded"
    d = pd.read_csv(JUNE_VERSIONS, sep="\t", dtype=str, comment="#", keep_default_na=False)
    v = sorted(set(d.loc[d["component"] == component, "version"]))
    return "/".join(v) if v else "not recorded"


def tool_version_run(tree, component):
    """Version of a tool from a run's logs/versions.tsv (preflight record)."""
    d = tree.t("logs/versions.tsv")
    if d is None or "component" not in d.columns:
        return "not recorded"
    v = d[d["component"].str.lower() == component.lower()]
    return v["version"].iloc[0] if len(v) else "not recorded"


def upstream(fixed, v2):
    """Which upstream sources differ between the offline tree and v2, with the evidence."""
    out = {}
    a, b = islands(fixed), islands(v2)
    pairs, oa, ob = ([], [], []) if a is None or b is None else match_islands(a, b)
    kinds = collections.Counter(k for _, _, k in pairs)
    out["ISLANDS"] = (bool(oa or ob or kinds.get("boundary")),
                      f"{kinds.get('identical', 0)} identical, {kinds.get('boundary', 0)} with changed boundaries, "
                      f"{len(oa)} only in the June calls, {len(ob)} only in v2")
    ident = [(ra, rb) for ra, rb, k in pairs if k == "identical"]
    ma, mb = mge_table(fixed), mge_table(v2)
    diffs = []
    if ma is not None and mb is not None:
        for ra, rb in ident:
            ka, kb = ikey(ra.accession, ra.island_id), ikey(rb.accession, rb.island_id)
            if ka in ma.index and kb in mb.index:
                for col in ("genomad_virus_score", "genomad_plasmid_score", "genomad_chromosome_score"):
                    x, y = f(ma.loc[ka, col]), f(mb.loc[kb, col])
                    if not (math.isnan(x) and math.isnan(y)):
                        diffs.append(abs(x - y) if not (math.isnan(x) or math.isnan(y)) else float("inf"))
    mx = max(diffs) if diffs else float("nan")
    out["MGESCREEN"] = (bool(diffs) and mx > 1e-3,
                        f"geNomad scores of {len(ident)} identical islands: max |difference| {g(mx)}; "
                        f"geNomad June {tool_version_june('genomad')} vs v2 {tool_version_run(v2, 'genomad')}")
    fa, fb = fixed.t("results/families/island_families.tsv"), v2.t("results/families/island_families.tsv")
    if fa is not None and fb is not None and ident:
        la = {ikey(a, i): fam for a, i, fam in zip(fa["accession"], fa["island_id"], fa["family_id"])}
        lb = {ikey(a, i): fam for a, i, fam in zip(fb["accession"], fb["island_id"], fb["family_id"])}
        keys = [(ikey(ra.accession, ra.island_id), ikey(rb.accession, rb.island_id)) for ra, rb in ident]
        keys = [(x, y) for x, y in keys if x in la and y in lb]
        disagree = sum(1 for i in range(len(keys)) for j in range(i + 1, len(keys))
                       if (la[keys[i][0]] == la[keys[j][0]]) != (lb[keys[i][1]] == lb[keys[j][1]]))
        out["FAMILIES"] = (disagree > 0, f"{disagree} of {len(keys) * (len(keys) - 1) // 2} pairs of identical "
                                         f"islands grouped differently")
    else:
        out["FAMILIES"] = (fa is None) != (fb is None), "family table missing in one tree"
    sa, sb = fixed.t("results/island_reference_status.tsv"), v2.t("results/island_reference_status.tsv")
    va = set(sa["status"]) if sa is not None else set()
    vb = set(sb["status"]) if sb is not None else set()
    out["REBLAST"] = (va != vb or (sa is None) != (sb is None),
                      f"status vocabulary offline {sorted(va)} vs v2 {sorted(vb)}")
    out["REPLICONS"] = (m_replicons(fixed) != m_replicons(v2), f"offline: {m_replicons(fixed)}; v2: {m_replicons(v2)}")
    out["SEQUENCES"] = (True, "CRISPR spacer matching and db-RDA are not part of the offline regression")
    out["TIGERMODE"] = (m_tiger_mode(fixed) != m_tiger_mode(v2),
                        f"offline: {m_tiger_mode(fixed)}; v2: {m_tiger_mode(v2)}")
    return out, (pairs, oa, ob)


# ---------------------------------------------------------------------------------------------------- reporting
def transition(ta, tb, pairs=None):
    """Island-level MGE class transitions between two trees (same islands, or matched pairs)."""
    ma, mb = mge_table(ta), mge_table(tb)
    if ma is None or mb is None:
        return None
    if pairs is None:
        keys = [(k, k) for k in ma.index if k in mb.index]
    else:
        keys = [(ikey(ra.accession, ra.island_id), ikey(rb.accession, rb.island_id)) for ra, rb, _ in pairs]
        keys = [(x, y) for x, y in keys if x in ma.index and y in mb.index]
    c = collections.Counter((f"{ma.loc[x, 'mge_class']} ({ma.loc[x, 'mge_confidence']})",
                             f"{mb.loc[y, 'mge_class']} ({mb.loc[y, 'mge_confidence']})") for x, y in keys)
    return c


REPLICATES = os.path.join(REPO, "tests", "integration", "tiger_replicates.tsv")


def replicate_genomes():
    """Genomes with an element whose TIGER ends differ between runs of identical calling code (evidence file)."""
    if not os.path.isfile(REPLICATES):
        return set()
    d = pd.read_csv(REPLICATES, sep="\t", dtype=str, comment="#", keep_default_na=False)
    d = d[d["run"].str.startswith("v2_")]
    out = set()
    for (gname, _), x in d.groupby(["genome", d["island"].str.split(".").str[-2:].str.join(".")]):
        if len(set(zip(x["start"], x["end"]))) > 1:
            out.add(gname)
    # the same element in another genome varies -> the evidence covers every genome listed with that element
    return set(d["genome"]) if out else set()


def per_genome_islands(a, b, pairs, oa, ob, v2):
    s = v2.t("results/island_summary_per_genome.tsv")
    info = {} if s is None else {r["accession"]: r for _, r in s.iterrows()}
    rows = collections.defaultdict(lambda: collections.Counter())
    for ra, rb, k in pairs:
        rows[ra.accession][k] += 1
    for r in oa:
        rows[r.accession]["june_only"] += 1
    for r in ob:
        rows[r.accession]["v2_only"] += 1
        rows[r.accession]["v2_only_src_" + r.source] += 1
    out = []
    for acc, c in sorted(rows.items()):
        if c.get("boundary") or c.get("june_only") or c.get("v2_only"):
            i = info.get(acc, {})
            mode = i.get("tiger_mode", NA)
            if mode == "cross":
                cause = "TIGER -cross on a draft assembly (L06)"
            elif acc in replicate_genomes():
                cause = ("intact mode as in June; this element has two equally supported end pairs "
                         "(tests/integration/tiger_replicates.tsv): June's TIGER chose between them in Perl hash order, "
                         "TIGER patch 13 (2026-10-20) chooses in sorted order")
            else:
                cause = "intact mode as in June: not explained here (review)"
            out.append({"genome": acc, "n_contigs": i.get("n_contigs", NA), "tiger_mode_v2": mode, "cause": cause,
                        "identical": c.get("identical", 0), "boundary": c.get("boundary", 0),
                        "june_only": c.get("june_only", 0), "v2_only": c.get("v2_only", 0),
                        "v2_only_sources": ", ".join(f"{k[12:]} {v}" for k, v in c.items()
                                                     if k.startswith("v2_only_src_"))})
    return pd.DataFrame(out)


def md_table(df):
    if df is None or not len(df):
        return "(none)\n"
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]).replace("|", "\\|") for c in cols) + " |")
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--v2", required=True, help="harvested output_v2 (tests/integration/runs/methanogens)")
    ap.add_argument("--fixed", required=True, help="offline regression work dir: after/")
    ap.add_argument("--fixed-extra", help="offline regression work dir: after_ea/design")
    ap.add_argument("--before-extra", help="offline regression work dir: before_ea/probeA")
    ap.add_argument("--june", default=JUNE)
    ap.add_argument("--aggregation", help="out/ of tests/aggregation/june_validation_job.sh: the fixed collect and "
                                          "re-BLAST on the June per-genome calls (optional)")
    ap.add_argument("--signatures-offline", help="tools/offline_regression.py --report TSV")
    ap.add_argument("--signatures-run", help="tools/check_signatures.py --report TSV")
    ap.add_argument("--notes", help="hand-written review of the changed rows (markdown), appended under 'Review'; "
                                    "its numbers must be quoted from the tables above")
    ap.add_argument("--out", default=os.path.join(REPO, "docs", "reports", "before_after.md"))
    ap.add_argument("--tsv", default=os.path.join(REPO, "docs", "reports", "before_after.tsv"))
    a = ap.parse_args()

    june, fixed, v2 = Tree(a.june, "June"), Tree(a.fixed, "fixed"), Tree(a.v2, "v2")
    june.ea_prefix = a.before_extra and os.path.relpath(a.before_extra, a.june)
    fixed.ea_prefix = a.fixed_extra and os.path.relpath(a.fixed_extra, a.fixed)
    v2.ea_prefix = "results/extra_analyses"
    up, (pairs, oa, ob) = upstream(fixed, v2)

    rows, bad = [], []
    for rid, sec, label, fn, down, ups in ROWS:
        vals = []
        for t in (june, fixed, v2):
            try:
                vals.append(fn(t))
            except Exception as e:  # a format the extractor does not know is reported, never hidden
                vals.append(f"ERROR {type(e).__name__}: {e}")
        vj, vf, vv = vals
        st1 = "unchanged" if vj == vf else ("attributed" if down else "UNATTRIBUTED")
        changed_up = [s for s in ups if up.get(s, (False,))[0]]
        st2 = "unchanged" if vf == vv else ("attributed" if changed_up else "UNATTRIBUTED")
        if any(v.startswith("ERROR") for v in vals):
            st1 = st2 = "ERROR"
        rows.append({"id": rid, "section": sec, "headline": label, "june": vj, "fixed_on_june_islands": vf,
                     "v2": vv, "june_to_fixed": st1, "findings": ", ".join(down) or "-",
                     "fixed_to_v2": st2, "upstream_changed": ", ".join(changed_up) or "-"})
        if "UNATTRIBUTED" in (st1, st2) or st1 == "ERROR":
            bad.append(rid)
    R = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(a.tsv), exist_ok=True)
    R.to_csv(a.tsv, sep="\t", index=False)

    ri = v2.kv("logs/run_info.tsv")
    steps = v2.t("logs/steps.tsv")
    trans_jf = transition(june, fixed)
    trans_fv = transition(fixed, v2, pairs)
    ia, ib = islands(fixed), islands(v2)
    pg = per_genome_islands(ia, ib, pairs, oa, ob, v2) if ia is not None and ib is not None else None
    sig_off = pd.read_csv(a.signatures_offline, sep="\t", dtype=str, keep_default_na=False) \
        if a.signatures_offline and os.path.isfile(a.signatures_offline) else None
    sig_run = pd.read_csv(a.signatures_run, sep="\t", dtype=str, keep_default_na=False) \
        if a.signatures_run and os.path.isfile(a.signatures_run) else None

    L = []
    L.append("# Before/after: June 2026 methanogen run vs the fixed pipeline\n")
    L.append(f"Generated by `tests/integration/before_after.py` on {datetime.date.today().isoformat()}. "
             "Every value in the tables is computed by the script from the three trees below and from "
             "`tests/integration/june_tool_versions.tsv` (June tool versions read from the June logs); "
             "method descriptions name code parameters, not results.\n")
    L.append("| tree | what | source |\n|---|---|---|")
    L.append(f"| June | the June run's output tables (baseline code, June 2026) | `{os.path.relpath(a.june, REPO)}` |")
    L.append("| fixed | fixed downstream scripts on the June island calls, MGE screen and re-BLAST table "
             f"(offline regression) | `tools/offline_regression.py --keep` (`after/`) |")
    L.append(f"| v2 | fixed pipeline end to end, commit `{ri.get('pipeline_commit', NA)[:12]}`, "
             f"{ri.get('started_at', ri.get('started', NA))} - {ri.get('finished_at', ri.get('finished', NA))} | "
             f"`{os.path.relpath(a.v2, REPO) if a.v2.startswith(REPO) else a.v2}` |\n")
    if steps is not None:
        L.append("v2 steps: " + counts(steps["status"]) + ".\n")
    L.append("**How to read.** June -> fixed changes come from the downstream fixes alone (same islands); "
             "they are attributed to the findings listed. fixed -> v2 changes come from upstream of the downstream "
             "scripts; they are attributed only to sources measured as changed (section 'Upstream sources'). "
             "Extra analyses: June did not run them; 'June' is the baseline scripts on the June tables "
             "(probe A, genome ids as keys), 'fixed' the fixed scripts on the same tables.\n")
    L.append("## Upstream sources (fixed -> v2)\n")
    L.append("| source | changed | evidence | traced to |\n|---|---|---|---|")
    for k, (chg, ev) in up.items():
        L.append(f"| {k} | {'yes' if chg else 'no'} | {ev} | {UP_SOURCES[k]} |")
    L.append("")
    for sec in dict.fromkeys(R["section"]):
        L.append(f"## {sec}\n")
        L.append(md_table(R[R["section"] == sec][["id", "headline", "june", "fixed_on_june_islands", "v2",
                                                  "june_to_fixed", "findings", "fixed_to_v2",
                                                  "upstream_changed"]]))
    L.append("## Island sets: offline (June calls) vs v2\n")
    L.append(up["ISLANDS"][1] + ".\n")
    L.append("Genomes whose islands differ:\n")
    L.append(md_table(pg))
    if a.aggregation:
        ag = Tree(a.aggregation, "aggregation")
        L.append("## Re-BLAST: the fixed island_reblast.py on the June calls\n")
        L.append("The Aggregation June validation (`tests/aggregation/june_validation_job.sh`) runs the fixed "
                 "collect_islands.py and island_reblast.py on the June per-genome calls and reference DB, so the "
                 "status change below is CC-17, CC-18, CC-19, CC-20 and CC-22 alone (same islands, same DB).\n")
        L.append(md_table(pd.DataFrame([{"tree": "June (legacy statuses)", "statuses": m_reblast(june)},
                                        {"tree": "fixed re-BLAST, June calls", "statuses": m_reblast(ag)},
                                        {"tree": "v2", "statuses": m_reblast(v2)}])))
    if trans_jf:
        L.append(f"## MGE class transitions, June -> fixed (the same {sum(trans_jf.values())} islands)\n")
        L.append(md_table(pd.DataFrame([{"June": k[0], "fixed": k[1], "islands": v}
                                        for k, v in sorted(trans_jf.items())])))
    if trans_fv:
        L.append("## MGE class transitions, fixed -> v2 (matched islands)\n")
        L.append(md_table(pd.DataFrame([{"fixed": k[0], "v2": k[1], "islands": v}
                                        for k, v in sorted(trans_fv.items())])))
    if sig_off is not None or sig_run is not None:
        L.append("## Must-fix signatures\n")
        if sig_off is not None:
            L.append("Offline regression (June tables -> fixed scripts):\n")
            L.append(md_table(sig_off[[c for c in ("id", "kind", "before_state", "after_state", "verdict")
                                       if c in sig_off.columns]]))
        if sig_run is not None:
            L.append("Regenerated run (`tools/check_signatures.py`, June outputs -> output_v2):\n")
            L.append(md_table(sig_run))
    L.append("## Attribution check\n")
    n1 = int((R["june_to_fixed"] == "attributed").sum())
    n2 = int((R["fixed_to_v2"] == "attributed").sum())
    L.append(f"{len(R)} headline rows; {n1} change June -> fixed, {n2} change fixed -> v2; "
             f"unattributed or unreadable: {', '.join(bad) if bad else 'none'}.\n")
    if a.notes:
        L.append("## Review\n")
        L.append("Written by the reviewer after reading the tables above (not generated).\n")
        L.append(open(a.notes).read().rstrip() + "\n")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("\n".join(L))
    if bad:
        print("BEFORE_AFTER_UNATTRIBUTED: " + ", ".join(bad))
        for rid in bad:
            r = R[R["id"] == rid].iloc[0]
            print(f"  {rid} {r.headline}: June [{r.june}] fixed [{r.fixed_on_june_islands}] v2 [{r.v2}]")
        return 1
    print(f"BEFORE_AFTER_ATTRIBUTED_OK: {len(R)} headlines, {n1} changed June->fixed, {n2} changed fixed->v2")
    return 0


if __name__ == "__main__":
    sys.exit(main())
