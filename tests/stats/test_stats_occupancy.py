"""Tests for bin/family_occupancy.py (CS-11, CS-12, CS-13).

The fixed script reads the contract island_reference_status.tsv (one row per island and reference genome, with
ref_accession, ref_contig, site_state and gap coordinates). The June 2026 table predates it and is read through
the explicit --legacy-status path; the baseline script only understands that legacy table.
"""
import os

import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()


def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def june_fixed(tmp_path_factory):
    d = tmp_path_factory.mktemp("occ")
    res = J.results_dir(str(d / "results"))
    fam, _mat = J.corrected_families(str(d / "fam"))
    cmap = J.contig_map(str(d))
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"),
              ["--families", fam, "--status", os.path.join(res, "island_reference_status.tsv"), "--legacy-status",
               "--contig-map", cmap,
               "--genome-table", os.path.join(res, "island_summary_per_genome.tsv"), "--metadata", J.METADATA,
               "--allow-missing-metadata", "--outdir", d / "out", "--perm", 999])
    assert p.returncode == 0, p.stderr[-3000:]
    return {"out": d / "out", "fam": fam, "res": res, "cmap": cmap}


def test_june_true_carriers_are_present_and_occupants_checked(june_fixed):
    """CS-11: carriers come from the island calls keyed by (accession, island_id): all 76 true (family, genome)
    pairs are 'present' (the June output had 35). Interrupted sites are labelled by what occupies the flank gap:
    of 845 interrupted rows, 422 hold a called island of the same family, 275 one of another family and 148 none
    (audit: 422 / 281 / 142 with a looser 'inside the gap' rule)."""
    lo = tsv(june_fixed["out"] / "family_genome_occupancy_long.tsv")
    fam = tsv(june_fixed["fam"])
    truth = set(zip(fam["family_id"], fam["accession"]))
    present = set(zip(lo.loc[lo["state"] == "present", "family_id"], lo.loc[lo["state"] == "present", "accession"]))
    assert present == truth and len(truth) == 76
    s = tsv(june_fixed["out"] / "site_occupants.tsv")
    vc = s.loc[s["reblast_status"] == "interrupted", "verdict"].value_counts().to_dict()
    assert vc == {"same": 422, "other": 275, "unknown": 148}
    assert s.loc[(s["verdict"] == "other"), "occupant_families"].str.startswith("fam_").all()


def _toy(tmp_path):
    """f1 = islands A__i1 and B__i1. Genome D: site interrupted by a called f2 island (verified other family).
    Genome E: site interrupted, nothing called in the gap. Genome C: empty site."""
    fams = pd.DataFrame({"island_uid": ["A__i1", "B__i1", "D__k1"], "accession": ["A", "B", "D"],
                         "island_id": ["i1", "i1", "k1"], "family_id": ["fam_1", "fam_1", "fam_2"]})
    fams.to_csv(tmp_path / "fams.tsv", sep="\t", index=False)
    calls = pd.DataFrame({"accession": ["A", "B", "D"], "island_id": ["i1", "i1", "k1"],
                          "replicon": ["A_c1", "B_c1", "D_c1"], "start": [100, 200, 1000], "end": [1100, 1200, 2000]})
    calls.to_csv(tmp_path / "island_calls.tsv", sep="\t", index=False)
    rows = [
        ("i1", "A", "C_c1", "island_absent", "", "", "", "", ""),
        ("i1", "A", "D_c1", "interrupted", 800, 999, 2001, 2200, 1001),
        ("i1", "A", "E_c1", "interrupted", 1, 100, 3101, 3200, 3000),
        ("i1", "B", "F_c1", "one_flank_only(L)", "", "", "", "", ""),
    ]
    st = pd.DataFrame(rows, columns=["island_id", "accession", "ref_subject", "status", "l_sstart", "l_send",
                                     "r_sstart", "r_send", "gap_bp"])
    st["genome"] = st["accession"]
    st.to_csv(tmp_path / "status.tsv", sep="\t", index=False)
    pd.DataFrame({"contig": ["A_c1", "B_c1", "C_c1", "D_c1", "E_c1", "F_c1"],
                  "accession": ["A", "B", "C", "D", "E", "F"]}).to_csv(tmp_path / "cmap.tsv", sep="\t", index=False)
    legacy = fams[["island_id", "accession", "family_id"]]
    legacy.to_csv(tmp_path / "fams_legacy.tsv", sep="\t", index=False)
    contract_status(tmp_path / "status_contract.tsv", [
        ("A__i1", "C", "C_c1", "island_absent", "empty", "", ""),
        ("A__i1", "B", "B_c1", "interrupted_same_size", "occupied_same_size", 200, 1200),
        ("A__i1", "D", "D_c1", "interrupted_same_size", "occupied_same_size", 1000, 2000),
        ("A__i1", "E", "E_c1", "other_insertion", "occupied_other", 101, 3100),
        ("B__i1", "F", "F_c1", "one_flank_only(L)", "uninformative", "", "")])


def contract_status(path, rows, island_len=1001):
    """island_reference_status.tsv in the contract format (Aggregation leaf): one row per island and reference."""
    out = []
    for uid, ref, contig, status, site, g0, g1, *wrap in rows:
        acc, iid = uid.split("__", 1)
        gap = (int(g1) - int(g0) + 1) if g0 != "" else ""
        out.append({"island_uid": uid, "island_id": iid, "genome": acc, "accession": acc, "ref_accession": ref,
                    "ref_subject": f"{ref}__{contig}" if ref else contig, "ref_contig": contig, "status": status,
                    "site_state": site, "gap_bp": wrap[1] if len(wrap) > 1 else gap,
                    "gap_over_island_len": "" if gap == "" else round(int(gap) / island_len, 3),
                    "gap_wraps_origin": "yes" if wrap and wrap[0] else "no", "ref_gap_start": g0, "ref_gap_end": g1,
                    "island_len": island_len, "notes": ""})
    pd.DataFrame(out).to_csv(path, sep="\t", index=False)
    return path


@pytest.mark.parametrize("impl", IMPL)
def test_interrupted_site_without_called_occupant_is_not_confirmed_occupied(impl, tmp_path):
    """CS-11: only a verified other-family occupant makes a site 'occupied_by_other' (genome D: an insertion of
    the island's size, interrupted_same_size, that is a called fam_2 island, so not carriage); an occupied site
    with nothing called in the gap is 'occupied_unknown' (genome E), not a confirmed occupation (the baseline
    called both occupied_by_other). The fixed script reads the contract table, the baseline its legacy table."""
    _toy(tmp_path)
    script = J.script_for(impl, "family_occupancy.py", tmp_path)
    if impl == "fixed":
        args = ["--status", tmp_path / "status_contract.tsv", "--families", tmp_path / "fams.tsv"]
    else:
        args = ["--status", tmp_path / "status.tsv", "--contig-map", tmp_path / "cmap.tsv",
                "--families", tmp_path / "fams_legacy.tsv"]
    args += ["--outdir", tmp_path / "out"]
    p = J.run(script, args)
    assert p.returncode == 0, p.stderr[-2000:]
    lo = tsv(tmp_path / "out" / "family_genome_occupancy_long.tsv")
    st = dict(zip(lo.loc[lo.family_id == "fam_1", "accession"], lo.loc[lo.family_id == "fam_1", "state"]))
    assert st["A"] == "present" and st["B"] == "present" and st["C"] == "absent_empty_site"
    assert st["D"] == "occupied_by_other" and st["E"] == "occupied_unknown" and st["F"] == "ambiguous"
    occ = lo[(lo.family_id == "fam_1") & (lo.accession == "D")]["occupant_families"].iloc[0]
    assert occ == "fam_2"


@pytest.mark.parametrize("impl", IMPL)
def test_carriage_counts_only_empty_sites_and_is_stratified(impl, request, tmp_path):
    """CS-12: carriage tests compare present vs empty-site absent only (occupied, mixed and unassessed genomes are
    excluded and counted per group), test species within location strata, report assessability, and write one
    row per family for the two-level species factor. June fam_00001: intestini 15 present / 7 empty-site absent,
    smithii 4 / 27."""
    if impl == "fixed":
        out = request.getfixturevalue("june_fixed")["out"]
        c = tsv(out / "family_carriage_by_group.tsv")
    else:
        script = J.script_for(impl, "family_occupancy.py", tmp_path)
        res = J.results_dir(str(tmp_path / "results"))
        fam, _ = J.corrected_families(str(tmp_path / "fam"))
        legacy = tsv(fam)[["island_id", "accession", "family_id"]]
        legacy.to_csv(tmp_path / "legacy.tsv", sep="\t", index=False)
        p = J.run(script, ["--families", tmp_path / "legacy.tsv", "--status",
                           os.path.join(res, "island_reference_status.tsv"), "--contig-map", J.contig_map(str(tmp_path)),
                           "--metadata", J.METADATA, "--outdir", tmp_path / "out"])
        assert p.returncode == 0, p.stderr[-2000:]
        c = tsv(tmp_path / "out" / "family_carriage_by_group.tsv")
    sp = c[(c["factor"] == "species") & (c["family_id"] == "fam_00001")]
    assert len(sp) == 1
    r = sp.iloc[0]
    assert (r["group"], r["reference"]) == ("smithii", "intestini") and r["strata"] == "location"
    assert (int(r["present_level"]), int(r["empty_site_absent_level"])) == (4, 27)
    assert (int(r["present_reference"]), int(r["empty_site_absent_reference"])) == (15, 7)
    assert int(r["excluded_occupied_by_other_level"]) + int(r["excluded_occupied_unknown_level"]) > 0
    assert r["assessability_fisher_p"] != ""
    assert float(r["or_mh"]) < 1 and float(r["p"]) <= 0.1


def test_carriage_rows_follow_contract_for_small_groups(june_fixed):
    """CS-12: location levels are tested level vs rest within species strata; groups with < 3 genomes get no p."""
    c = tsv(june_fixed["out"] / "family_carriage_by_group.tsv")
    loc = c[c["factor"] == "location"]
    assert set(loc["reference"]) == {"rest"} and (loc["strata"] == "species").all()
    small = c[(c["p"] == "") & c["note"].str.contains("fewer than 3")]
    assert len(small) + int((c["p"] != "").sum()) <= len(c)
    assert (c["q_BH"][c["p"] != ""] != "").all()


@pytest.mark.parametrize("impl", IMPL)
def test_duplicate_contig_ids_across_assemblies_fail(impl, tmp_path):
    """CS-13: two assemblies that both name a contig 'contig_1' cannot be told apart; building the contig map
    fails instead of letting the last file win."""
    g = tmp_path / "genomes"
    g.mkdir()
    (g / "X.fna").write_text(">contig_1\nACGT\n>contig_2\nACGT\n")
    (g / "Y.fasta").write_text(">contig_1 len=4\nACGT\n")
    mod = J.import_script(impl, "family_occupancy.py", tmp_path)
    fn = mod.contig_map_from_dir if impl == "fixed" else mod.build_contig_map
    with pytest.raises(ValueError, match="more than one assembly"):
        fn(str(g))


def test_uid_subjects_resolve_and_unknown_subjects_fail(tmp_path):
    """CS-13: '<accession>__<contig>' subjects (contract section 1) resolve without a map; a subject that cannot
    be assigned to a genome stops the run."""
    import family_occupancy as fo
    st = pd.DataFrame({"ref_subject": ["G1__contig_1", "G2__NODE_1_length_5"], "status": ["island_absent"] * 2})
    out = fo.resolve_subjects(st, {})
    assert list(out["target_accession"]) == ["G1", "G2"] and list(out["target_contig"]) == ["contig_1",
                                                                                          "NODE_1_length_5"]
    with pytest.raises(ValueError, match="cannot be assigned to a genome"):
        fo.resolve_subjects(pd.DataFrame({"ref_subject": ["contig_9"], "status": ["island_absent"]}), {"contig_1": "G1"})


def test_contract_status_uses_ref_accession(tmp_path):
    """CS-13: the reference genome of a contract row is ref_accession. Two references that both name a contig
    'contig_1' are kept apart without any contig map, and a row without ref_accession stops the run."""
    pd.DataFrame({"island_uid": ["A__i1", "D__k1"], "accession": ["A", "D"], "island_id": ["i1", "k1"],
                  "family_id": ["fam_1", "fam_2"]}).to_csv(tmp_path / "fams.tsv", sep="\t", index=False)
    pd.DataFrame({"island_uid": ["A__i1", "D__k1"], "accession": ["A", "D"], "island_id": ["i1", "k1"],
                  "replicon": ["contig_1", "contig_1"], "start": [100, 1000], "end": [1100, 2000]}) \
        .to_csv(tmp_path / "island_calls.tsv", sep="\t", index=False)
    contract_status(tmp_path / "status.tsv", [("A__i1", "C", "contig_1", "island_absent", "empty", "", ""),
                                              ("A__i1", "D", "contig_1", "interrupted_same_size",
                                               "occupied_same_size", 1000, 2000)])
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"), ["--families", tmp_path / "fams.tsv", "--status",
                                                          tmp_path / "status.tsv", "--outdir", tmp_path / "out"])
    assert p.returncode == 0, p.stderr[-2000:]
    lo = tsv(tmp_path / "out" / "family_genome_occupancy_long.tsv")
    st = dict(zip(lo.loc[lo.family_id == "fam_1", "accession"], lo.loc[lo.family_id == "fam_1", "state"]))
    assert st == {"A": "present", "C": "absent_empty_site", "D": "occupied_by_other"}
    contract_status(tmp_path / "status2.tsv", [("A__i1", "", "contig_1", "island_absent", "empty", "", "")])
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"), ["--families", tmp_path / "fams.tsv", "--status",
                                                          tmp_path / "status2.tsv", "--outdir", tmp_path / "out2"])
    assert p.returncode == 1 and "without ref_accession" in p.stderr


def test_legacy_status_requires_explicit_flag(tmp_path):
    """CS-11, CS-13: a pre-contract re-BLAST table (status 'interrupted', contig-named subjects) is refused
    unless --legacy-status is given; a contract table with an unknown status value is refused too."""
    _toy(tmp_path)
    base = ["--families", tmp_path / "fams.tsv", "--contig-map", tmp_path / "cmap.tsv"]
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"), base + ["--status", tmp_path / "status.tsv",
                                                                  "--outdir", tmp_path / "o1"])
    assert p.returncode == 1 and "pre-contract" in p.stderr and "--legacy-status" in p.stderr
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"), base + ["--status", tmp_path / "status.tsv",
                                                                  "--legacy-status", "--outdir", tmp_path / "o2"])
    assert p.returncode == 0, p.stderr[-2000:]
    t = tsv(tmp_path / "status_contract.tsv")
    t.loc[1, "status"] = "interrupted"
    t.to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
    p = J.run(os.path.join(J.BIN, "family_occupancy.py"), ["--families", tmp_path / "fams.tsv", "--status",
                                                          tmp_path / "bad.tsv", "--outdir", tmp_path / "o3"])
    assert p.returncode == 1 and "unknown status value" in p.stderr


def test_legacy_reader_keys_june_ids_with_collect_islands_rule(tmp_path):
    """CS-11: the --legacy-status reader keys the raw June ids ('NoNick.56.HYP|DUF11') with the rule
    collect_islands.py applies ('|' -> '_', whitespace runs -> '_', '__' -> '_'), so every June focal island
    matches a contract-format island_uid of the calls and families."""
    import family_occupancy as fo
    assert fo.safe_island_id("NoNick.56.HYP|DUF11") == "NoNick.56.HYP_DUF11"
    assert fo.safe_island_id("a |\tb") == "a_b" and fo.safe_island_id("x||y") == "x_y"
    assert all(fo.safe_island_id(x) == J.sid(x) for x in ("a| b", "p|q|r", "u  v", "w__x"))
    raw = os.path.join(J.RESULTS, "island_reference_status.tsv")
    assert J.read(raw)["island_id"].str.contains("|", regex=False).any()
    st = fo.read_status(raw, legacy=True, contig_map=J.contig_map(str(tmp_path)))
    fam, _ = J.corrected_families(str(tmp_path / "fam"))
    uids = set(tsv(fam)["island_uid"])
    assert set(st["focal_uid"]) <= uids and len(set(st["focal_uid"])) == 76
    assert set(st.loc[st["reblast_status"] == "interrupted", "site_state"]) == {"occupied_same_size",
                                                                               "occupied_other"}


def test_origin_wrapping_gap_finds_occupants():
    """CS-11: a reference gap that wraps the origin of a circular contig covers [start, end of contig] and
    [1, end]; occupants on either side are found, and an island in the middle of the contig is not one."""
    import family_occupancy as fo
    calls = pd.DataFrame({"replicon": ["W_c1"] * 3, "start": [9550, 100, 5000], "end": [9990, 380, 6000],
                          "island_uid": ["w1", "w2", "w3"]})
    assert fo.occupants((9500, 400), "W_c1", calls, 0.5, wraps=True, gap_len=900) == ["w1", "w2"]
    assert fo.occupants((9500, 400), "W_c1", calls, 0.5, wraps=False) == ["w3"]
