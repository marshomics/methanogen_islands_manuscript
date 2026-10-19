"""Tests for bin/crispr_match.py and bin/run_crispr.sh (CS-14 .. CS-19)."""
import glob
import os
import shutil
import stat
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import stats_june_inputs as J

IMPL = J.impl_params()
PYBIN = os.path.dirname(os.path.realpath(sys.executable))


def tsv(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def blast_file(path, rows):
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


FAMS = pd.DataFrame({"island_uid": ["G1__NoNick.9.CMD", "G2__NoNick.9.CMD", "G3__x"], "accession": ["G1", "G2", "G3"],
                     "island_id": ["NoNick.9.CMD", "NoNick.9.CMD", "x"], "family_id": ["fam_00001", "fam_00002",
                                                                                      "fam_00002"]})


# --------------------------------------------------------------------------------------------- crispr_match.py
@pytest.mark.parametrize("impl", IMPL)
def test_unmapped_targets_are_not_rolled_into_family_ids(impl, tmp_path):
    """CS-14: with a families table, a hit whose island is not in it is reported (crispr_unmapped_targets.tsv) and
    the run fails; family_id never holds 'acc|island' keys (the June summary had 14 such rows of 22)."""
    FAMS.to_csv(tmp_path / "fams.tsv", sep="\t", index=False)
    blast_file(tmp_path / "b.tsv", [
        ("SP::G5::1", "G1__NoNick.9.CMD", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70),
        ("SP::G5::2", "G4__NoNick.7.K", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70)])
    script = J.script_for(impl, "crispr_match.py", tmp_path)
    p = J.run(script, ["--blast", tmp_path / "b.tsv", "--island-families", tmp_path / "fams.tsv", "--outdir",
                       tmp_path / "out"])
    assert p.returncode != 0
    un = tsv(tmp_path / "out" / "crispr_unmapped_targets.tsv")
    assert list(un["target_island_uid"]) == ["G4__NoNick.7.K"]
    assert not (tmp_path / "out" / "crispr_targeting_summary.tsv").exists()


def test_same_island_id_in_two_genomes_maps_to_each_family(tmp_path):
    """CS-14: families are looked up by island_uid: 'NoNick.9.CMD' of G1 and of G2 belong to different families."""
    FAMS.to_csv(tmp_path / "fams.tsv", sep="\t", index=False)
    blast_file(tmp_path / "b.tsv", [
        ("SP::G5::1", "G1__NoNick.9.CMD", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70, 35),
        ("SP::G5::2", "G2__NoNick.9.CMD", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70, 35),
        ("SP::G1::3", "G3__x", 100.0, 34, 0, 0, 34, 1, 34, 10, 43, 68, 34)])
    p = J.run(os.path.join(J.BIN, "crispr_match.py"), ["--blast", tmp_path / "b.tsv", "--families", tmp_path / "fams.tsv",
                                                       "--outdir", tmp_path / "out"])
    assert p.returncode == 0, p.stderr
    h = tsv(tmp_path / "out" / "crispr_spacer_island_hits.tsv")
    assert dict(zip(h["target_island_uid"], h["family_id"])) == {"G1__NoNick.9.CMD": "fam_00001",
                                                                "G2__NoNick.9.CMD": "fam_00002", "G3__x": "fam_00002"}
    s = tsv(tmp_path / "out" / "crispr_targeting_summary.tsv")
    assert set(s["family_id"]) == {"fam_00001", "fam_00002"}


def test_june_hits_roll_up_by_island_uid(tmp_path):
    """CS-14, CS-16: the 2479 June hits all map to a family through island_uid (1087 had lost theirs); per family,
    distinct spacers and hosts are reported: fam_00002 has 249 distinct spacers from 51 host genomes behind its
    980 hits (the June summary: 470 hits, 48 hosts)."""
    import crispr_match as cm
    h = J.read(os.path.join(J.COMPARE, "crispr", "crispr_spacer_island_hits.tsv"))
    fam, _ = J.corrected_families(str(tmp_path / "fam"))
    f = J.read(fam)
    fam_of = dict(zip(f["island_uid"], f["family_id"]))
    h["target_island_uid"] = h["target_accession"] + "__" + h["target_island"].map(J.sid)
    h["family_id"] = h["target_island_uid"].map(fam_of)
    assert len(h) == 2479 and h["family_id"].notna().all()
    s = cm.summarize(h, "family_id").set_index("family_id")
    assert s.loc["fam_00002", "n_spacer_island_pairs"] == 980
    assert s.loc["fam_00002", "n_distinct_spacers"] == 249 and s.loc["fam_00002", "n_distinct_host_genomes"] == 51


@pytest.mark.parametrize("impl", IMPL)
def test_differences_counted_over_the_whole_spacer(impl, tmp_path):
    """CS-15: differences = mismatches + gaps + unaligned spacer positions; at most 2 by default and no gaps.
    Kept: the exact 35/35 match. Rejected: 3 mismatches; 3 unaligned ends; 3 mismatches + 3 unaligned (6
    differences; accepted by the old aligned-only rule with coverage 0.91); a gapped alignment."""
    rows = [("SP::A::1", "B__i", 100.0, 35, 0, 0, 35, 1, 35, 1, 35, 70),
            ("SP::A::2", "B__i", 91.4, 35, 3, 0, 35, 1, 35, 101, 135, 50),
            ("SP::A::3", "B__i", 100.0, 32, 0, 0, 35, 2, 33, 201, 232, 64),
            ("SP::A::4", "B__i", 90.6, 32, 3, 0, 35, 2, 33, 301, 332, 50),
            ("SP::A::5", "B__i", 97.1, 35, 0, 1, 35, 1, 34, 401, 435, 60)]
    blast_file(tmp_path / "b.tsv", rows)
    mod = J.import_script(impl, "crispr_match.py", tmp_path)
    if impl == "fixed":
        raw = mod.read_blast(str(tmp_path / "b.tsv"))
        assert list(raw["n_differences"]) == [0, 3, 3, 6, 1 + 1]
        kept = set(mod.filter_hits(raw, 2)["spacer"])
    else:
        kept = {h["spacer"] for h in mod.parse_blast(str(tmp_path / "b.tsv"), 90.0, 0.9, 3)}
    assert kept == {"SP::A::1"}


def test_sensitivity_table_and_coverage_definition(tmp_path):
    """CS-15: results are reported at 0, 1 and 2 differences; coverage is (qend - qstart + 1) / qlen (<= 1)."""
    rows = [("SP::A::1", "B__i", 100.0, 35, 0, 0, 35, 1, 35, 1, 35, 70),
            ("SP::A::2", "B__i", 97.1, 35, 1, 0, 35, 1, 35, 101, 135, 60),
            ("SP::A::3", "B__i", 100.0, 33, 0, 0, 35, 2, 34, 201, 233, 64)]
    blast_file(tmp_path / "b.tsv", rows)
    p = J.run(os.path.join(J.BIN, "crispr_match.py"), ["--blast", tmp_path / "b.tsv", "--outdir", tmp_path / "out"])
    assert p.returncode == 0, p.stderr
    s = tsv(tmp_path / "out" / "crispr_sensitivity.tsv").set_index("max_differences")
    assert list(s["n_distinct_spacers"]) == [1, 2, 3] and s.loc[2, "used"] == "yes"
    h = tsv(tmp_path / "out" / "crispr_spacer_island_hits.tsv")
    assert (h["spacer_cov"] <= 1.0).all() and h.loc[h.spacer == "SP::A::3", "spacer_cov"].iloc[0] == round(33 / 35, 4)


@pytest.mark.parametrize("impl", IMPL)
def test_summary_counts_distinct_spacers_not_hsps(impl, tmp_path):
    """CS-16: HSPs are collapsed per spacer-island pair and the summary reports distinct spacers and host genomes
    per family, normalised by copy number: one spacer matching all three copies of a family (one copy twice)
    is 1 distinct spacer and 3 spacer-island pairs, not 4 'hits'."""
    fams = pd.DataFrame({"island_uid": ["G1__a", "G2__a", "G3__a"], "accession": ["G1", "G2", "G3"],
                         "island_id": ["a"] * 3, "family_id": ["fam_00001"] * 3})
    fams.to_csv(tmp_path / "fams.tsv", sep="\t", index=False)
    rows = [("SP::G9::1", "G1__a", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70),
            ("SP::G9::1", "G1__a", 100.0, 35, 0, 0, 35, 1, 35, 510, 544, 70),
            ("SP::G9::1", "G2__a", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70),
            ("SP::G9::1", "G3__a", 100.0, 35, 0, 0, 35, 1, 35, 10, 44, 70)]
    blast_file(tmp_path / "b.tsv", rows)
    script = J.script_for(impl, "crispr_match.py", tmp_path)
    p = J.run(script, ["--blast", tmp_path / "b.tsv", "--island-families", tmp_path / "fams.tsv", "--outdir",
                       tmp_path / "out"])
    assert p.returncode == 0, p.stderr
    s = tsv(tmp_path / "out" / "crispr_targeting_summary.tsv").set_index("family_id").loc["fam_00001"]
    assert s["n_distinct_spacers"] == 1 and s["n_spacer_island_pairs"] == 3 and s["n_distinct_host_genomes"] == 1
    assert s["family_size"] == 3 and s["frac_copies_targeted"] == 1.0


@pytest.mark.parametrize("impl", IMPL)
def test_matches_to_arrays_inside_islands_are_masked(impl, tmp_path):
    """CS-17: a spacer matching a CRISPR array carried by the island itself (minced GFF on the island sequences)
    is an array-to-array match: removed from the hits and listed in crispr_masked_array_hits.tsv."""
    rows = [("SP::A::1", "B__i", 100.0, 35, 0, 0, 35, 1, 35, 1210, 1244, 70),
            ("SP::A::2", "B__i", 100.0, 35, 0, 0, 35, 1, 35, 5010, 5044, 70)]
    blast_file(tmp_path / "b.tsv", rows)
    (tmp_path / "arr.gff").write_text("##gff-version 3\nB__i\tminced:0.4.2\trepeat_region\t1200\t1500\t5\t.\t.\t"
                                      "ID=CRISPR1;rpt_type=direct\n")
    script = J.script_for(impl, "crispr_match.py", tmp_path)
    p = J.run(script, ["--blast", tmp_path / "b.tsv", "--island-arrays", tmp_path / "arr.gff", "--outdir",
                       tmp_path / "out"])
    assert p.returncode == 0, p.stderr
    h = tsv(tmp_path / "out" / "crispr_spacer_island_hits.tsv")
    assert list(h["spacer"]) == ["SP::A::2"]
    m = tsv(tmp_path / "out" / "crispr_masked_array_hits.tsv")
    assert list(m["spacer"]) == ["SP::A::1"]


# --------------------------------------------------------------------------------------------- run_crispr.sh
def fake_tool(d, name, body):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write("#!/bin/sh\n" + body + "\n")
    os.chmod(p, os.stat(p).st_mode | stat.S_IEXEC)


def crispr_inputs(tmp_path):
    g = tmp_path / "genomes"
    g.mkdir()
    (g / "sample1.fna").write_text(">sample1_c1\n" + "ACGT" * 100 + "\n")
    isl = tmp_path / "islands.fna"
    isl.write_text(">B__isl1\n" + "ACGT" * 50 + "\n")
    out = tmp_path / "out"
    (out / "minced").mkdir(parents=True)
    (out / "minced" / "sample10_spacers.fa").write_text(">sample10_c1_CRISPR_1_spacer_1\n" + "GATTACA" * 5 + "\n")
    return g, isl, out


def baseline_crispr(tmp_path):
    sh = J.script_for("baseline", "run_crispr.sh", tmp_path)
    J.baseline_script("crispr_match.py", str(tmp_path / "baseline"))
    return sh


@pytest.mark.parametrize("impl", IMPL)
def test_minced_failure_stops_the_run(impl, tmp_path):
    """CS-18, CS-19: a failing minced is an error, not 'no spacers'; stale spacer files of an earlier run are
    never picked up by a prefix match (the baseline relabelled a leftover sample10_spacers.fa as sample1's)."""
    g, isl, out = crispr_inputs(tmp_path)
    fb = tmp_path / "fakebin"
    fb.mkdir()
    fake_tool(str(fb), "minced", "echo 'minced: java missing' >&2; exit 1")
    fake_tool(str(fb), "makeblastdb", "exit 0")
    fake_tool(str(fb), "blastn", "exit 0")
    sh = os.path.join(J.BIN, "run_crispr.sh") if impl == "fixed" else baseline_crispr(tmp_path)
    env = dict(os.environ, PATH="%s:%s:%s" % (fb, PYBIN, os.environ.get("PATH", "")))
    p = subprocess.run(["bash", sh, "-g", str(g), "-i", str(isl), "-o", str(out), "-t", "1"], capture_output=True,
                       text=True, env=env)
    spacers = (out / "all_spacers.fa").read_text() if (out / "all_spacers.fa").exists() else ""
    assert "GATTACA" not in spacers                       # nothing taken from another genome's (stale) file
    assert p.returncode == 1, (p.returncode, p.stdout, p.stderr)
    st = tsv(out / "crispr_genome_status.tsv")
    assert list(st["status"]) == ["failed"]


def _working_minced(fb):
    fake_tool(str(fb), "minced", 'out="$3"; gff="$4"; pre="${out%.crisprs}"; : > "$out"; '
                                 'printf "##gff-version 3\\n" > "$gff"; '
                                 'printf ">c_CRISPR_1_spacer_1\\nACGTACGTACGTACGTACGTACGTACGTACGTACG\\n" > "${pre}_spacers.fa"')


@pytest.mark.parametrize("impl", IMPL)
def test_blast_failure_stops_the_run_and_blast_is_ungapped(impl, tmp_path):
    """CS-19: blastn errors are not swallowed; the BLAST is ungapped with one HSP per spacer-island pair."""
    g, isl, out = crispr_inputs(tmp_path)
    fb = tmp_path / "fakebin"
    fb.mkdir()
    _working_minced(fb)
    fake_tool(str(fb), "makeblastdb", "exit 0")
    fake_tool(str(fb), "blastn", "echo 'BLAST Database error' >&2; exit 2")
    sh = os.path.join(J.BIN, "run_crispr.sh") if impl == "fixed" else baseline_crispr(tmp_path)
    env = dict(os.environ, PATH="%s:%s:%s" % (fb, PYBIN, os.environ.get("PATH", "")))
    p = subprocess.run(["bash", sh, "-g", str(g), "-i", str(isl), "-o", str(out), "-t", "1"], capture_output=True,
                       text=True, env=env)
    assert p.returncode == 1, (p.returncode, p.stdout, p.stderr)
    txt = open(sh).read()
    assert "-ungapped" in txt and "-max_hsps 1" in txt


def test_run_crispr_reports_not_applicable_and_usage(tmp_path):
    """CS-19: no island sequences -> exit 3 (NOT_APPLICABLE); missing arguments -> exit 2."""
    g, _isl, out = crispr_inputs(tmp_path)
    p = subprocess.run(["bash", os.path.join(J.BIN, "run_crispr.sh"), "-g", str(g), "-i", str(tmp_path / "none.fna"),
                        "-o", str(out)], capture_output=True, text=True)
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr
    p = subprocess.run(["bash", os.path.join(J.BIN, "run_crispr.sh"), "-g", str(g)], capture_output=True, text=True)
    assert p.returncode == 2


def _find(name):
    hits = [shutil.which(name)] + sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(PYBIN)), "*", "bin",
                                                                name)))
    return next((h for h in hits if h), None)


def _java_home(minced):
    if minced is None:
        return None
    jh = os.path.join(os.path.dirname(os.path.dirname(minced)), "lib", "jvm")
    return jh if os.path.exists(os.path.join(jh, "bin", "java")) else None


MINCED = _find("minced")
BLASTN = None
if MINCED and os.path.exists(os.path.join(os.path.dirname(MINCED), "blastn")):
    BLASTN = os.path.join(os.path.dirname(MINCED), "blastn")


@pytest.mark.skipif(MINCED is None or BLASTN is None, reason="minced + blastn not available in one environment")
def test_run_crispr_end_to_end_with_real_tools(tmp_path):
    """CS-17, CS-18, CS-19: real minced + BLAST: genomes 'sample1' and 'sample10' (prefix names) keep their own
    spacers (read from the exact file minced wrote), a spacer of sample1 in its own island is 'self', one in
    genome B's island is cross-genome, and matches to the array carried by island C__isl3 are masked."""
    rng = np.random.default_rng(5)

    def rs(n):
        return "".join(rng.choice(list("ACGT"), n))
    rep = "GTTTCAATCCCCTTAGAGGTATTAATAGAC"

    def array(sp):
        return rep + "".join(s + rep for s in sp)
    sp1, sp10, arr = [rs(35) for _ in range(5)], [rs(35) for _ in range(4)], [rs(34) for _ in range(4)]
    isl_b, isl_s1, isl_c = rs(3000) + sp1[0] + rs(3000), rs(2500) + sp1[1] + rs(2500), rs(2000) + array(arr) + rs(2000)
    g = tmp_path / "g"
    g.mkdir()
    (g / "sample1.fna").write_text(">sample1_c1\n" + rs(20000) + array(sp1) + isl_s1 + rs(20000) + "\n")
    (g / "sample10.fna").write_text(">sample10_c1\n" + rs(20000) + array(sp10 + arr) + rs(20000) + "\n")
    (g / "B.fna").write_text(">B_c1\n" + rs(10000) + isl_b + rs(10000) + "\n")
    (tmp_path / "isl.fna").write_text(">B__isl1\n%s\n>sample1__isl2\n%s\n>C__isl3\n%s\n" % (isl_b, isl_s1, isl_c))
    pd.DataFrame({"island_uid": ["B__isl1", "sample1__isl2", "C__isl3"], "accession": ["B", "sample1", "C"],
                  "island_id": ["isl1", "isl2", "isl3"], "family_id": ["fam_00001", "fam_00002", "fam_00003"]}).to_csv(
        tmp_path / "fams.tsv", sep="\t", index=False)
    pd.DataFrame({"accession": ["sample1", "sample10", "B", "C"], "species": ["s1", "s1", "s2", "s2"]}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    env = dict(os.environ, PATH="%s:%s:%s" % (os.path.dirname(MINCED), PYBIN, os.environ.get("PATH", "")))
    jh = _java_home(MINCED)
    if jh:
        env.update(JAVA_HOME=jh, PATH=os.path.join(jh, "bin") + ":" + env["PATH"])
    out = tmp_path / "out"
    p = subprocess.run(["bash", os.path.join(J.BIN, "run_crispr.sh"), "-g", str(g), "-i", str(tmp_path / "isl.fna"),
                        "-o", str(out), "-t", "2", "--families", str(tmp_path / "fams.tsv"), "--metadata",
                        str(tmp_path / "meta.tsv")], capture_output=True, text=True, env=env)
    assert p.returncode == 0, p.stdout + p.stderr
    idx = tsv(out / "spacer_index.tsv")
    for acc, sub in idx.groupby("accession"):
        assert sub["minced_spacer_header"].str.startswith(acc + "_c1_CRISPR").all()
    assert (idx["accession"] == "sample1").sum() == 5 and (idx["accession"] == "sample10").sum() == 8
    h = tsv(out / "crispr_spacer_island_hits.tsv")
    assert dict(zip(h["target_island_uid"], h["targeting"])) == {"B__isl1": "cross_species", "sample1__isl2": "self"}
    m = tsv(out / "crispr_masked_array_hits.tsv")
    assert set(m["target_island_uid"]) == {"C__isl3"} and len(m) == 4


def test_ncbi_named_genomes_use_their_accession_for_spacers_metadata_and_self_targeting(tmp_path):
    """Integration finding (October 2026 control run): genome files named by NCBI genome id
    (GCF_000005845.2_ASM584v2.fna) give spacer hosts under that id while island uids and the metadata use the
    accession (GCF_000005845.2), so the metadata join stopped the run and a genome's own island could not count as
    'self'. Spacer ids now carry the accession of collect_islands.genome_accession; the id stays in genome_id."""
    g = tmp_path / "g"
    g.mkdir()
    gids = {"GCF_000005845.2_ASM584v2": "GCF_000005845.2", "GCF_000008865.2_ASM886v2": "GCF_000008865.2"}
    for gid in gids:
        (g / f"{gid}.fna").write_text(f">{gid}_c1\n" + "ACGT" * 100 + "\n")
    isl = tmp_path / "isl.fna"
    isl.write_text(">GCF_000005845.2__isl1\n" + "ACGT" * 60 + "\n")
    pd.DataFrame({"accession": list(gids.values()), "species": ["Escherichia coli"] * 2}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    fb = tmp_path / "fakebin"
    fb.mkdir()
    _working_minced(fb)
    fake_tool(str(fb), "makeblastdb", "exit 0")
    # one perfect full-length HSP of every spacer to island GCF_000005845.2__isl1
    fake_tool(str(fb), "blastn", 'q=""; while [ $# -gt 0 ]; do [ "$1" = "-query" ] && q="$2"; shift; done; '
                                 "awk -v OFS='\\t' '/^>/{print substr($0,2), \"GCF_000005845.2__isl1\", 100, 35, 0, 0, "
                                 "35, 1, 35, 11, 45, 70, 35}' \"$q\"")
    out = tmp_path / "out"
    env = dict(os.environ, PATH="%s:%s:%s" % (fb, PYBIN, os.environ.get("PATH", "")))
    p = subprocess.run(["bash", os.path.join(J.BIN, "run_crispr.sh"), "-g", str(g), "-i", str(isl), "-o", str(out),
                        "-t", "1", "--metadata", str(tmp_path / "meta.tsv")], capture_output=True, text=True, env=env)
    assert p.returncode == 0, p.stdout + p.stderr
    idx = tsv(out / "spacer_index.tsv")
    assert dict(zip(idx["genome_id"], idx["accession"])) == gids
    assert all(s.startswith(f"SP::{a}::") for s, a in zip(idx["spacer_id"], idx["accession"]))
    st = tsv(out / "crispr_genome_status.tsv")
    assert set(st["accession"]) == set(gids.values()) and set(st["genome_id"]) == set(gids)
    h = tsv(out / "crispr_spacer_island_hits.tsv")
    assert dict(zip(h["host_with_spacer"], h["targeting"])) == {"GCF_000005845.2": "self",
                                                                "GCF_000008865.2": "cross_genome_same_species"}
