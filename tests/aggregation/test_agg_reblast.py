"""island_reblast.py: joint flank pairs and circular subjects (CC-17), insertion size classes (CC-18), threshold
grid and species strata (CC-19), per-reference-genome counts (CC-20), BLAST failures and skip reasons (CC-21),
complete reference lists (CC-22), empty island sets (L11). BLAST is a stub (agg_helpers.FAKE_BLASTN) unless
stated; test_real_blast_end_to_end runs BLAST+ when available."""
import os

import pytest

from agg_helpers import (JUNE, blast_bin, load_module, make_db, read_table, run_script, write_fasta)

CALL_COLS = ["genome", "accession", "island_id", "replicon", "start", "end", "strand", "length_bp", "coord", "compose",
             "source_class", "type", "ref_db", "example_ref", "qc_pass"]


def setup(tmp_path, islands, hits, members=None, contig_len=20000, fail=None, sleep=None, db_dir=None):
    """islands: list of dicts (genome, island_id, start, end[, strand, length_bp, replicon]); hits: {uid__L: [...]}.
    Creates outbase/<genome>/genome.fa, a stub DB at outbase/<genome>/loo_db and island_calls.tsv."""
    ob = tmp_path / "per_genome"
    rows = []
    by_g = {}
    for isl in islands:
        g = isl["genome"]
        rep = isl.get("replicon", g + "_c1")
        by_g.setdefault(g, {})[rep] = max(by_g.get(g, {}).get(rep, 0), contig_len, int(isl["end"]) + 5000, int(isl["start"]) + 5000)
    order = {}
    for isl in islands:
        g = isl["genome"]
        rep = isl.get("replicon", g + "_c1")
        strand = isl.get("strand", "+")
        a, b = (isl["start"], isl["end"]) if strand == "+" else (isl["end"], isl["start"])
        db = isl.get("ref_db") or os.path.join(str(db_dir or ob), g, "loo_db")
        rows.append([g, g, isl["island_id"], rep, isl["start"], isl["end"], strand,
                     isl.get("length_bp", int(isl["end"]) - int(isl["start"]) + 1), "%s/%s-%s" % (rep, a, b), "simple",
                     "TIGER", "other", db, "REF_c1", "1"])
        order.setdefault(g, []).append(g + "__" + isl["island_id"].replace("|", "_"))
    for g, reps in by_g.items():
        os.makedirs(ob / g, exist_ok=True)
        write_fasta(str(ob / g / "genome.fa"), {r: "A" * n for r, n in reps.items()})
        make_db(str(ob / g), hits=hits, order=order[g], members=members, fail=fail, sleep=sleep)
    calls = tmp_path / "island_calls.tsv"
    calls.write_text("\t".join(CALL_COLS) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(ob), str(calls)


def reblast(tmp_path, ob, calls, fake_blast, *extra, check=False):
    st, su = str(tmp_path / "status.tsv"), str(tmp_path / "summary.tsv")
    p = run_script("island_reblast.py", "--islands", calls, "--outbase", ob, "--blastn", fake_blast["blastn"],
                   "--out-status", st, "--out-summary", su, *extra, check=check)
    return p, st, su


def by_ref(path):
    """Status rows keyed by reference genome: ref_accession, or (baseline tables) the accession part of
    ref_subject, so a baseline run fails on its statuses rather than on the column name."""
    s = read_table(path)
    s["ref"] = s["ref_accession"] if "ref_accession" in s.columns else s["ref_subject"].str.split("__").str[0]
    return s


def H(subj, pid, ss, se, slen=10_000_000, qs=1, qe=2000, bit=None):
    return [subj, pid, qs, qe, ss, se, slen, bit if bit is not None else round((qe - qs + 1) * pid / 100 * 1.8, 1)]


UID = "Q1__Q1.10.CMD"
ISL = [{"genome": "Q1", "island_id": "Q1.10.CMD", "start": 10001, "end": 20000}]


# ------------------------------------------------------------------ CC-17
def test_origin_spanning_pair_on_circular_subject(tmp_path, fake_blast):
    """CC-17 (June case): NoNick.57.HYP of G0065_i2 and G0363_i4 against the 2,061,349-bp G0174_i2_c1: the flank hits
    sit at ~2.056 Mb and ~6-8 kb, i.e. across the origin. Baseline: 'interrupted' with a 2,047,605-bp gap. Fixed:
    with the subject circular (--assembly-info) the gap is 10,403 bp across the origin (other_insertion, 0.18x the
    island), and without circularity evidence the pair is 'rearranged' with the wrap-around gap in the notes;
    never 'interrupted'."""
    uid = "G0363_i4__NoNick.57.HYP"
    subj = "G0174_i2__G0174_i2_c1"
    hits = {uid + "__L": [H(subj, 95.4, 2056062, 2057402, slen=2061349, qs=660, qe=2000)],
            uid + "__R": [H(subj, 99.3, 6457, 8456, slen=2061349)]}
    isl = [{"genome": "G0363_i4", "island_id": "NoNick.57.HYP", "start": 1589833, "end": 1646954, "length_bp": 57122}]
    ob, calls = setup(tmp_path, isl, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast)
    s = read_table(st)
    assert "interrupted" not in set(s["status"])
    r = s.iloc[0]
    assert r["status"] == "rearranged" and "10403-bp gap across the origin" in r["notes"]
    asm = tmp_path / "asm.tsv"
    asm.write_text("accession\tcontig\tcircular\nG0174_i2\tG0174_i2_c1\tY\n")
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--assembly-info", str(asm), check=True)
    r = read_table(st).iloc[0]
    assert (r["status"], r["gap_bp"], r["gap_wraps_origin"], r["subject_circular"]) == ("other_insertion", "10403", "yes", "Y")
    assert float(r["gap_over_island_len"]) == pytest.approx(10403 / 57122, abs=1e-3)


def test_joint_pair_selection_ignores_paralogous_flank_copy(tmp_path, fake_blast):
    """CC-17: the L/R pair is chosen jointly. A paralogous copy of the left flank 500 kb away with a higher
    bitscore no longer replaces the copy adjacent to the right flank (baseline: best-bitscore hit per flank ->
    'interrupted' with a 486-kb gap); the adjacent, correctly ordered pair is an empty site."""
    hits = {UID + "__L": [H("R1__c1", 99.0, 10001, 12000, bit=3600), H("R1__c1", 99.9, 500001, 502000, bit=3800)],
            UID + "__R": [H("R1__c1", 99.0, 12011, 14010, bit=3600)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    r = read_table(st).iloc[0]
    assert (r["status"], r["gap_bp"], r["l_sstart"]) == ("island_absent", "10", "10001")


def test_flank_order_is_checked(tmp_path, fake_blast):
    """CC-17: co-oriented flanks in the order an uninterrupted locus implies are an empty site on either strand;
    the reverse order on a linear subject is 'rearranged', not a site with a positive gap."""
    hits = {UID + "__L": [H("PLUS__c1", 99, 1001, 3000), H("MINUS__c1", 99, 9000, 7001), H("WRONG__c1", 99, 9001, 11000)],
            UID + "__R": [H("PLUS__c1", 99, 3005, 5004), H("MINUS__c1", 99, 6995, 4996), H("WRONG__c1", 99, 1001, 3000)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    s = by_ref(st).set_index("ref")
    assert s.loc["PLUS", "status"] == "island_absent" and s.loc["MINUS", "status"] == "island_absent"
    assert s.loc["WRONG", "status"] == "rearranged" and s.loc["WRONG", "site_state"] == "uninformative"


# ------------------------------------------------------------------ CC-18
def test_insertions_split_by_size(tmp_path, fake_blast):
    """CC-18: a flank gap is classified by its size relative to the island: 0.8-1.25x -> interrupted_same_size
    (the only carriage-like class), other sizes -> other_insertion, > --max-isle (200 kb) -> rearranged; the ratio
    is reported (gap_over_island_len) and only same-size references are listed as carriers."""
    hits = {UID + "__L": [H(s, 99, 1001, 3000) for s in ("SAME__c1", "OTHER__c1", "FAR__c1", "ABS__c1")],
            UID + "__R": [H("SAME__c1", 99, 13001, 15000), H("OTHER__c1", 99, 6001, 8000), H("FAR__c1", 99, 303001, 305000),
                          H("ABS__c1", 99, 3011, 5010)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    s = by_ref(st).set_index("ref")
    assert s.loc["SAME", "status"] == "interrupted_same_size" and s.loc["OTHER", "status"] == "other_insertion"
    assert s.loc["SAME", "gap_over_island_len"] == "1.0"
    assert s.loc["OTHER", "status"] == "other_insertion" and s.loc["OTHER", "gap_over_island_len"] == "0.3"
    assert s.loc["FAR", "status"] == "rearranged"
    assert s.loc["SAME", "site_state"] == "occupied_same_size" and s.loc["OTHER", "site_state"] == "occupied_other"
    r = read_table(su).iloc[0]
    assert (r["n_interrupted_same_size"], r["n_other_insertion"], r["n_rearranged"], r["n_island_absent"]) == ("1", "1", "1", "1")
    assert r["same_size_insertion_refs"] == "SAME"


# ------------------------------------------------------------------ CC-20
def test_counts_are_per_reference_genome(tmp_path, fake_blast):
    """CC-20: subjects are mapped to reference genomes (<accession>__<contig>); flanks on two contigs of one
    fragmented reference are one 'split_by_contig_break' reference (baseline: two one_flank_only 'references'),
    and two contigs carrying copies of the same flank are one one_flank_only reference."""
    hits = {UID + "__L": [H("FRAG__c1", 99, 1001, 3000), H("DUP__c1", 99, 1001, 3000), H("DUP__c7", 99, 501, 2500)],
            UID + "__R": [H("FRAG__c2", 99, 11, 2010)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    s = by_ref(st)
    assert sorted(s["ref"]) == ["DUP", "FRAG"]
    assert dict(zip(s["ref"], s["status"])) == {"FRAG": "split_by_contig_break", "DUP": "one_flank_only(L)"}
    r = read_table(su).iloc[0]
    assert (r["n_one_flank_only"], r["n_split_by_contig_break"], r["n_ref_genomes_hit"]) == ("1", "1", "2")


def test_unresolvable_subject_is_an_error(tmp_path, fake_blast):
    """CC-20 (contract 1): a BLAST subject that is not '<accession>__<contig>' and not in --subject-map cannot be
    credited to a genome: the island gets status subject_unresolved and the script exits 1; with --subject-map
    the same hit is resolved."""
    hits = {UID + "__L": [H("contig_7", 99, 1001, 3000)], UID + "__R": [H("contig_7", 99, 3011, 5010)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast)
    assert p.returncode == 1 and read_table(su).iloc[0]["status"] == "subject_unresolved"
    sm = tmp_path / "subjects.tsv"
    sm.write_text("subject\taccession\ncontig_7\tREFX\n")
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--subject-map", str(sm), check=True)
    r = by_ref(st).iloc[0]
    assert (r["ref"], r["status"]) == ("REFX", "island_absent")


def test_self_hits_are_dropped_and_reported(tmp_path, fake_blast):
    """CC-20: hits on the island's own genome (leave-one-out not applied) are not counted as a reference; the
    summary reports them (n_self_hits_dropped) and stderr warns."""
    hits = {UID + "__L": [H("Q1__Q1_c1", 100, 8001, 10000), H("R1__c1", 99, 1001, 3000)],
            UID + "__R": [H("Q1__Q1_c1", 100, 20001, 22000), H("R1__c1", 99, 3011, 5010)]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    assert list(by_ref(st)["ref"]) == ["R1"]
    assert read_table(su).iloc[0]["n_self_hits_dropped"] == "1" and "own genome" in p.stderr


def test_june_hits_reaggregated_per_reference_genome():
    """CC-20, CC-17, CC-18 (measured): the June re-BLAST hits (island_reference_status.tsv rows rebuilt as BLAST
    lines, contigs '<genome>_c<N>' mapped to genomes) re-classified per reference genome: the 75 island x genome
    cases whose flanks sit on different contigs are split_by_contig_break, no island has more one_flank_only
    references than reference genomes (June: 60 islands, 97 surplus contigs), island_absent stays 2,330,
    'interrupted' no longer exists and, with G0174_i2_c1 circular, both origin-spanning pairs have a 10,403-bp
    gap instead of 2,047,605 bp."""
    rb = load_module("island_reblast")
    st = read_table(os.path.join(JUNE, "results", "island_reference_status.tsv"))
    lines, subj_map = [], {}
    for _, r in st.iterrows():
        uid = r["accession"] + "__" + r["island_id"].replace("|", "_")
        subj_map[r["ref_subject"]] = (r["ref_subject"].rsplit("_c", 1)[0], r["ref_subject"])
        slen = 2061349 if r["ref_subject"] == "G0174_i2_c1" else 10_000_000
        for side, pid, cov, ss, se in (("L", r["l_pident"], r["l_cov"], r["l_sstart"], r["l_send"]),
                                       ("R", r["r_pident"], r["r_cov"], r["r_sstart"], r["r_send"])):
            if pid:
                q = int(round(float(cov) * 2000))
                lines.append("\t".join(map(str, [uid + "__" + side, r["ref_subject"], pid, q, 2000, 1, q, ss, se, slen,
                                                 round(q * float(pid) / 100 * 1.8, 1)])))
    hits = rb.parse_blast(lines, 90.0, 0.5)
    mapper = rb.SubjectMapper(subj_map)
    lens = {r["accession"] + "__" + r["island_id"].replace("|", "_"): int(r["island_len"]) for _, r in st.iterrows()}
    p = {"gap_max": 1000, "max_overlap": 300, "max_isle": 200000, "same_lo": 0.8, "same_hi": 1.25}
    circ = lambda s: True if s == "G0174_i2_c1" else None
    calls, per_island = [], {}
    for uid, sides in hits.items():
        refs = {}
        for side in ("L", "R"):
            for subj, hs in sides[side].items():
                refs.setdefault(mapper(subj)[0], {"L": {}, "R": {}})[side][subj] = hs
        for ref, d in refs.items():
            res = rb.classify_reference(d["L"], d["R"], lens[uid], p, circ)
            calls.append((uid, ref, res["status"], res["gap"]))
            per_island.setdefault(uid, []).append(res["status"])
    statuses = [c[2] for c in calls]
    assert statuses.count("split_by_contig_break") == 75
    assert statuses.count("island_absent") == 2330
    assert "interrupted" not in statuses
    for uid, sts in per_island.items():
        assert sum(s.startswith("one_flank_only") for s in sts) <= len(sts)
    origin = [c for c in calls if c[1] == "G0174_i2" and c[0].endswith("NoNick.57.HYP")]
    assert len(origin) == 2 and all(c[3] == 10403 and c[2] == "other_insertion" for c in origin)


# ------------------------------------------------------------------ CC-19
def test_threshold_grid_and_species_strata(tmp_path, fake_blast):
    """CC-19: the classification is repeated over a threshold grid (--out-sensitivity, agreement with the
    default call per stratum), counts are split into same-species and cross-species references with --metadata,
    the flank identity distribution is reported per stratum (--out-identity), and --conspecific-only restricts the
    reference set. Here a cross-species reference at 91% identity is an empty site at the 90% default but drops
    out at 95%, while the conspecific one (99%) is stable."""
    hits = {UID + "__L": [H("S1__c1", 99.0, 1001, 3000), H("C1__c1", 91.0, 1001, 3000)],
            UID + "__R": [H("S1__c1", 99.0, 3011, 5010), H("C1__c1", 91.0, 3011, 5010)]}
    ob, calls = setup(tmp_path, ISL, hits)
    md = tmp_path / "meta.tsv"
    md.write_text("accession\tspecies\nQ1\tsmithii\nS1\tsmithii\nC1\tintestini\n")
    sens, ident = str(tmp_path / "sens.tsv"), str(tmp_path / "ident.tsv")
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--metadata", str(md), "--grid", "pident=85,90,95",
                        "--out-sensitivity", sens, "--out-identity", ident, check=True)
    r = read_table(su).iloc[0]
    assert (r["n_island_absent"], r["n_island_absent_same_species"], r["n_island_absent_cross_species"]) == ("2", "1", "1")
    assert (r["n_island_absent_grid_min"], r["n_island_absent_grid_max"]) == ("1", "2")
    s = read_table(sens)
    at95 = s[(s["min_pident"] == "95.0")].set_index("stratum")
    assert at95.loc["same_species", "n_changed_vs_default"] == "0" and at95.loc["cross_species", "n_changed_vs_default"] == "1"
    assert set(s.loc[s["is_default"] == "yes", "frac_unchanged_vs_default"]) == {"1.0"}
    idt = read_table(ident).set_index("stratum")
    assert idt.loc["same_species", "median"] == "99.0" and idt.loc["cross_species", "median"] == "91.0"
    assert by_ref(st).set_index("ref").loc["C1", "ref_same_species"] == "no"
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--metadata", str(md), "--conspecific-only", check=True)
    assert list(by_ref(st)["ref"]) == ["S1"]


# ------------------------------------------------------------------ CC-21
def test_blast_failure_is_an_error_not_zero_hits(tmp_path, fake_blast):
    """CC-21: a failing blastn is recorded as status blast_failed with blank counts (not zero references), the
    error is reported and the script exits 1 (baseline: a warning, n_subjects_both_flanks=0, exit 0)."""
    ob, calls = setup(tmp_path, ISL, {}, fail="BLAST engine error: Out of memory\n")
    p, st, su = reblast(tmp_path, ob, calls, fake_blast)
    assert p.returncode == 1 and "Out of memory" in p.stderr
    r = read_table(su).iloc[0]
    assert r["status"] == "blast_failed" and r["n_island_absent"] == "" and r["island_absent_refs"] == ""
    assert read_table(st).empty


def test_blast_timeout_is_a_failure_and_threads_default_to_one(tmp_path, fake_blast):
    """CC-21 (and the island_reblast.py side of L13): blastn runs with -num_threads 1 unless --threads is given,
    and a call exceeding --blast-timeout is killed and recorded as blast_failed (exit 1) instead of hanging."""
    ob, calls = setup(tmp_path, ISL, {}, sleep=5)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--blast-timeout", "1")
    assert p.returncode == 1 and "timed out" in p.stderr and read_table(su).iloc[0]["status"] == "blast_failed"
    log = open(os.path.join(ob, "Q1", "blastn_calls.log")).read()
    assert "-num_threads 1" in log


def test_moved_reference_db_is_resolved_under_outbase(tmp_path, fake_blast):
    """CC-21: ref_db is the absolute path TIGER recorded; when it no longer exists (moved outputs) the DB of the
    same name under --outbase/<genome> is used and noted, instead of every island silently getting zero hits."""
    hits = {UID + "__L": [H("R1__c1", 99, 1001, 3000)], UID + "__R": [H("R1__c1", 99, 3011, 5010)]}
    isl = [dict(ISL[0], ref_db="/nonexistent/cluster/path/per_genome/Q1/loo_db")]
    ob, calls = setup(tmp_path, isl, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    r = read_table(su).iloc[0]
    assert (r["n_island_absent"], r["island_absent_refs"]) == ("1", "R1")
    assert r["status"] == "ok"
    assert r["ref_db"].endswith(os.path.join("Q1", "loo_db")) and "not found" in p.stderr


def test_skip_reasons_have_their_own_column(tmp_path, fake_blast):
    """CC-21: an island that cannot be re-BLASTed (here its contig is missing from genome.fa) carries the reason in
    'status' (skipped_replicon_not_found) with blank counts, never in the reference-list column."""
    isl = [dict(ISL[0]), {"genome": "Q1", "island_id": "Q1.9.K", "replicon": "Q1_c1", "start": 30001, "end": 39000}]
    ob, calls = setup(tmp_path, isl, {})
    with open(calls) as fh:
        txt = fh.read().replace("Q1.9.K\tQ1_c1", "Q1.9.K\tQ1_missing").replace("Q1_c1/30001-39000", "Q1_missing/30001-39000")
    open(calls, "w").write(txt)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    s = read_table(su).set_index("island_id")
    assert s.loc["Q1.9.K", "island_absent_refs"] == "" and s.loc["Q1.9.K", "n_island_absent"] == ""
    assert s.loc["Q1.9.K", "status"] == "skipped_replicon_not_found"
    assert s.loc["Q1.10.CMD", "status"] == "ok"


# ------------------------------------------------------------------ CC-22, L11
def test_reference_lists_are_complete(tmp_path, fake_blast):
    """CC-22: island_absent_refs lists every island-absent reference genome (baseline: capped at 25 with '...')."""
    refs = ["R%02d" % i for i in range(30)]
    hits = {UID + "__L": [H(r + "__c1", 99, 1001, 3000) for r in refs],
            UID + "__R": [H(r + "__c1", 99, 3011, 5010) for r in refs]}
    ob, calls = setup(tmp_path, ISL, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    lst = read_table(su).iloc[0]["island_absent_refs"]
    assert "..." not in lst and lst.split(";") == refs


def test_empty_island_table_is_not_an_error(tmp_path, fake_blast):
    """L11: an island table without islands gives header-only status/summary tables and exit 3 (not applicable,
    contract 6; the driver records NOT_APPLICABLE and continues) instead of exit 1 aborting the pipeline."""
    calls = tmp_path / "island_calls.tsv"
    calls.write_text("\t".join(CALL_COLS) + "\n")
    os.makedirs(tmp_path / "per_genome", exist_ok=True)
    p, st, su = reblast(tmp_path, str(tmp_path / "per_genome"), str(calls), fake_blast)
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr
    for f in (st, su):
        with open(f) as fh:
            lines = fh.read().splitlines()
        assert len(lines) == 1 and "island_uid" in lines[0].split("\t")


def test_baseline_island_table_is_upgraded(tmp_path, fake_blast):
    """Contract 1: an island table written by the baseline collect_islands.py (no island_uid, '|' in TIGER ids) is
    keyed by island_uid with '|' replaced by '_' (collect_islands.py's island_id), so BLAST query ids are safe."""
    uid = "Q1__Q1.10.HYP_DUF1"
    hits = {uid + "__L": [H("R1__c1", 99, 1001, 3000)], uid + "__R": [H("R1__c1", 99, 3011, 5010)]}
    isl = [{"genome": "Q1", "island_id": "Q1.10.HYP|DUF1", "start": 10001, "end": 20000}]
    ob, calls = setup(tmp_path, isl, hits)
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, check=True)
    r = read_table(su).iloc[0]
    assert r["island_id"] == "Q1.10.HYP_DUF1"
    assert (r["island_uid"], r["n_island_absent"]) == (uid, "1")


def test_db_members_without_hits_are_listed(tmp_path, fake_blast):
    """CC-20, CC-22: with the DB member list (blastdbcmd), reference genomes without any flank hit are listed as
    no_hit, so every reference of the DB appears once (the complete picture)."""
    hits = {UID + "__L": [H("R1__c1", 99, 1001, 3000)], UID + "__R": [H("R1__c1", 99, 3011, 5010)]}
    ob, calls = setup(tmp_path, ISL, hits, members=["R1__c1", "R2__c1", "R2__c2", "Q1__Q1_c1"])
    p, st, su = reblast(tmp_path, ob, calls, fake_blast, "--blastdbcmd", fake_blast["blastdbcmd"], check=True)
    s = by_ref(st)
    assert dict(zip(s["ref"], s["status"])) == {"R1": "island_absent", "R2": "no_hit"}
    r = read_table(su).iloc[0]
    assert (r["n_ref_genomes_in_db"], r["n_no_hit"]) == ("2", "1")


# ------------------------------------------------------------------ real BLAST+
@pytest.mark.skipif(blast_bin() is None, reason="BLAST+ not available (set MI_BLAST_BIN or put blastn on PATH)")
def test_real_blast_end_to_end(tmp_path):
    """CC-17, CC-18, CC-20: with real BLAST+ on synthetic genomes built to contain one known site state each:
    empty site (both strands), same-size and other insertions, insertion > max-isle, a contig break, one flank only,
    wrong order on a linear contig, an origin-spanning empty site on a circular contig, opposite strands, a DB member
    without hits, and the query genome itself (dropped)."""
    import random
    import subprocess
    b = blast_bin()
    rng = random.Random(7)
    rs = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    L0, I, R0 = rs(3000), rs(10000), rs(3000)
    q = L0 + I + R0
    ob = tmp_path / "out"
    os.makedirs(ob / "Q1")
    write_fasta(str(ob / "Q1" / "genome.fa"), {"Q1_c1": q})
    refs = {"RA__c1": rs(1000) + L0 + R0 + rs(1000), "RS__c1": L0 + rs(10000) + R0, "RO__c1": L0 + rs(3000) + R0,
            "RP__c1": rs(1000) + L0, "RP__c2": R0 + rs(1000), "R1__c1": rs(500) + L0 + rs(500),
            "RV__c1": rc(rs(500) + L0 + R0 + rs(500)), "RW__c1": R0[5:] + rs(50000) + L0 + "ACGTA",
            "RR__c1": R0 + rs(5000) + L0, "RI__c1": L0 + rc(R0), "RF__c1": L0 + rs(300000) + R0,
            "RN__c1": rs(20000), "Q1__c1": q}
    write_fasta(str(tmp_path / "refs.fna"), refs)
    db = str(tmp_path / "db" / "refs")
    subprocess.run([os.path.join(b, "makeblastdb"), "-in", str(tmp_path / "refs.fna"), "-dbtype", "nucl",
                    "-parse_seqids", "-out", db], check=True, capture_output=True)
    calls = tmp_path / "calls.tsv"
    calls.write_text("\t".join(CALL_COLS) + "\n" + "\t".join(map(str, [
        "Q1", "Q1", "Q1.10.HYP|DUF1", "Q1_c1", 3001, 13000, "+", 10000, "Q1_c1/3001-13000", "simple", "TIGER",
        "other", db, "RA__c1", "1"])) + "\n")
    asm = tmp_path / "asm.tsv"
    asm.write_text("accession\tcontig\tcircular\nRW\tc1\tY\n")
    st, su = str(tmp_path / "st.tsv"), str(tmp_path / "su.tsv")
    run_script("island_reblast.py", "--islands", str(calls), "--outbase", str(ob), "--assembly-info", str(asm),
               "--blastn", os.path.join(b, "blastn"), "--blastdbcmd", os.path.join(b, "blastdbcmd"),
               "--out-status", st, "--out-summary", su, check=True)
    got = dict(zip(*[by_ref(st)[c] for c in ("ref", "status")]))
    assert got == {"RA": "island_absent", "RV": "island_absent", "RW": "island_absent", "RS": "interrupted_same_size",
                   "RO": "other_insertion", "RF": "rearranged", "RR": "rearranged", "RI": "inverted",
                   "RP": "split_by_contig_break", "R1": "one_flank_only(L)", "RN": "no_hit"}
    r = read_table(su).iloc[0]
    assert (r["n_self_hits_dropped"], r["n_ref_genomes_in_db"], r["island_absent_refs"]) == ("1", "11", "RA;RV;RW")
