"""followup_effects.py classifies every harvested file and attributes each change or reports it UNATTRIBUTED."""
import csv
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import followup_effects as fe  # noqa: E402
TOOL = os.path.join(HERE, "followup_effects.py")
OLD_C, NEW_C = "7234c7c5dee7951f096cd4aa5c70262c473e0341", "abcdef0123456789abcdef0123456789abcdef01"
ROOT = "/ebio/abt3_scratch/jmarsh/software/science/integration"


def write(base, rel, text):
    p = os.path.join(base, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w").write(text)


def manifest(base):
    rows = []
    for dp, dn, fn in os.walk(base):
        for f in fn:
            if f != "MANIFEST.sha256":
                p = os.path.join(dp, f)
                rows.append(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {os.path.relpath(p, base)}")
    open(os.path.join(base, "MANIFEST.sha256"), "w").write("\n".join(sorted(rows, key=lambda r: r.split()[1])) + "\n")


def harvest(base, commit, short, t, host, order, ice, extra):
    r = os.path.join(base, "methanogens")
    write(r, "logs/run_info.tsv", f"key\tvalue\nrun\tmethanogens\npipeline_commit\t{commit}\n"
          f"outdir\t{ROOT}/runs_{short}/output_v2\nstarted_at\t{t}\nhost\t{host}\n")
    write(r, "logs/steps.tsv", f"step\tstatus\trc\treason\tseconds\ncalling\tOK\t0\t2 genomes\t{len(host) * 11}\n")
    write(r, "per_genome/G1/status.tsv", f"key\tvalue\ngid\tG1\nn_islands\t2\nfinished_at\t{t}\npipeline_commit\t{commit}\n")
    rows = ["G1\tG1.1\t100\t200\t0", "G1\tG1.2\t300\t400\t" + ice]
    write(r, "results/island_calls.tsv", "genome\tisland_uid\tstart\tend\tice_score\n" + "\n".join(rows) + "\n")
    order_rows = ["a\t1", "b\t2", "c\t3"]
    write(r, "results/order.tsv", "k\tv\n" + "\n".join(order_rows if order else order_rows[::-1]) + "\n")
    write(r, "results/summary.tsv", f"k\tv\nG1\t{2 + extra}\n")
    write(r, "logs/versions.tsv", "component\tversion\tpath\n" f"TIGER/bin/tiger.pl\tsha256:{'a' * 64 if order else 'b' * 64}"
          f"\t{ROOT}/repo_final_{short}/TIGER/bin/tiger.pl\nTIGER/bin/typing.pl\tsha256:{'c' * 64 if ice != '9' else 'd' * 64}\tx\n")
    write(r, "results/genomad.json", '{"start_time": "' + t.replace("Z", ".123456+00:00") + '", "input_md5": "x"}\n')
    stamp = t if host.startswith("node5") else "Wed Oct 21 08:01:02 UTC 2026"   # the new log uses date(1)'s format
    log = f"{stamp} start\nwork dir {ROOT}/latent_calling_{short}/L10\n{stamp} done\n"
    write(r, "L10/after/driver.log", log)
    write(r, "L10/after/files.tsv", f"driver.log\t{len(log)}\n")
    manifest(r)


def read_tsv(tmp):
    p = os.path.join(tmp, "fe.tsv")
    return list(csv.reader(open(p), delimiter="\t"))[1:] if os.path.isfile(p) else []


def run(tmp, *extra):
    old, new = os.path.join(tmp, "old"), os.path.join(tmp, "new")
    rules = os.path.join(tmp, "rules.tsv")
    open(rules, "w").write("run\tfile\tcondition\tattribution\tevidence\n"
                           "*\tresults/order.tsv\tpermuted\tpatch 13 (sorted order)\tE1\n"
                           "methanogens\tresults/island_calls.tsv\tcolumns_subset:ice_score\tpatch 14 (ICE)\tE2\n"
                           "methanogens\tlogs/versions.tsv\tkeys_subset:TIGER/bin/tiger.pl\tpatch 13 (digest)\tE3\n")
    out = subprocess.run([sys.executable, TOOL, "--old-root", old, "--new-root", new, "--rules", rules,
                          "--out", os.path.join(tmp, "fe.md"), "--tsv", os.path.join(tmp, "fe.tsv"), *extra],
                         capture_output=True, text=True)
    rows = read_tsv(tmp)
    return out, {r[1]: (r[2], r[3]) for r in rows}


def test_statuses_and_attributions(tmp_path):
    tmp = str(tmp_path)
    harvest(os.path.join(tmp, "old"), OLD_C, OLD_C[:7], "2026-10-19T15:45:18Z", "node526", True, "0", 0)
    harvest(os.path.join(tmp, "new"), NEW_C, NEW_C[:7], "2026-10-21T08:01:02Z", "node9", False, "1", 0)
    out, got = run(tmp)
    assert out.returncode == 0, out.stderr
    for f in ("logs/run_info.tsv", "logs/steps.tsv", "per_genome/G1/status.tsv", "results/genomad.json",
              "L10/after/driver.log"):
        assert got[f][0] == "metadata", (f, got[f])
    assert got["results/summary.tsv"] == ("identical", "none")
    assert got["results/order.tsv"] == ("changed", "patch 13 (sorted order)")
    assert got["logs/versions.tsv"] == ("changed", "patch 13 (digest)")
    assert got["results/island_calls.tsv"] == ("changed", "patch 14 (ICE)")
    assert got["MANIFEST.sha256"][0] == "derived"
    assert got["L10/after/files.tsv"][0] == "derived"      # size change of a log whose content differs only in times
    chk, _ = run(tmp, "--check")
    assert chk.returncode == 0 and "FOLLOWUP_EFFECTS_OK" in chk.stdout, chk.stdout


def test_unexplained_change_is_unattributed(tmp_path):
    tmp = str(tmp_path)
    harvest(os.path.join(tmp, "old"), OLD_C, OLD_C[:7], "2026-10-19T15:45:18Z", "node526", True, "0", 0)
    harvest(os.path.join(tmp, "new"), NEW_C, NEW_C[:7], "2026-10-21T08:01:02Z", "node9", True, "0", 1)
    out, got = run(tmp)
    assert got["results/summary.tsv"] == ("changed", "UNATTRIBUTED")
    chk, _ = run(tmp, "--check")
    assert chk.returncode == 1 and "UNATTRIBUTED: methanogens results/summary.tsv" in chk.stdout


def test_column_rule_does_not_cover_other_columns(tmp_path):
    tmp = str(tmp_path)
    harvest(os.path.join(tmp, "old"), OLD_C, OLD_C[:7], "2026-10-19T15:45:18Z", "node526", True, "0", 0)
    harvest(os.path.join(tmp, "new"), NEW_C, NEW_C[:7], "2026-10-21T08:01:02Z", "node9", True, "0", 0)
    p = os.path.join(tmp, "new", "methanogens", "results", "island_calls.tsv")
    open(p, "w").write(open(p).read().replace("G1.2\t300", "G1.2\t301"))
    out, got = run(tmp)
    assert got["results/island_calls.tsv"] == ("changed", "UNATTRIBUTED")


def test_key_rule_does_not_cover_other_keys(tmp_path):
    tmp = str(tmp_path)
    harvest(os.path.join(tmp, "old"), OLD_C, OLD_C[:7], "2026-10-19T15:45:18Z", "node526", True, "0", 0)
    harvest(os.path.join(tmp, "new"), NEW_C, NEW_C[:7], "2026-10-21T08:01:02Z", "node9", False, "9", 0)
    out, got = run(tmp)
    assert got["logs/versions.tsv"] == ("changed", "UNATTRIBUTED")     # typing.pl's digest changed too


def test_island_rows_keyed_by_island_uid(tmp_path):
    tmp = str(tmp_path)
    harvest(os.path.join(tmp, "old"), OLD_C, OLD_C[:7], "2026-10-19T15:45:18Z", "node526", True, "0", 0)
    harvest(os.path.join(tmp, "new"), NEW_C, NEW_C[:7], "2026-10-21T08:01:02Z", "node9", True, "1", 0)
    out, got = run(tmp)
    rows = read_tsv(tmp)
    d = json.loads(next(r[5] for r in rows if r[1] == "results/island_calls.tsv"))
    assert d["key_column"] == "island_uid" and d["changed_keys"] == ["G1.2"] and d["changed_columns"] == ["ice_score"]


# --- calls that change between the runs, and what follows from them --------------------------------------------
CALLS_HEAD = "genome\tisland_uid\tisland_id\treplicon\tstart\tend\tmge_class\n"
RULES2 = ("run\tfile\tcondition\tattribution\tevidence\n"
          "methanogens\tresults/island_calls.tsv\tcalls_in_draws:{panel}\tpatch 13 (tie)\tpanel\n"
          "methanogens\tresults/island_genes.tsv\tkeys_in:islands:Tnp_(\\w+)\\.\\d+=Tnp_\\1.N\tpatch 13 (follows the calls; serials)\tE\n"
          "methanogens\tresults/island_genes.tsv\tmask:Tnp_(\\w+)\\.\\d+=Tnp_\\1.N\tpatch 13 (serials)\tE\n"
          "methanogens\tresults/per_island.tsv\tkeys_in:islands\tfollows the changed calls\tE\n"
          "methanogens\tresults/per_genome.tsv\tkeys_in:genomes\tfollows the changed calls\tE\n"
          "methanogens\tcompare/stats.tsv\tcalls_changed\taggregate over all islands\tE\n"
          "methanogens\tresults/mge/vs2.tsv\tkeys_in:islands\tfollows the changed calls (MGE ids)\tE\n"
          "methanogens\tresults/families/within_family_ani.tsv\tkeys_in:families\tfollows the changed calls (families)\tE\n")


def harvest2(base, v115_end, other_start=500, tnp="Tnp_4.2", stat="0.5", per_island_other="x", vs2_other=0.5,
             ani_other=97.0):
    r = os.path.join(base, "methanogens")
    write(r, "logs/run_info.tsv", f"key\tvalue\npipeline_commit\t{OLD_C if v115_end == 700901 else NEW_C}\n")
    write(r, "results/island_calls.tsv", CALLS_HEAD +
          f"V115_i2\tV115_i2__V115_i2.9.CMD\tV115_i2.9.CMD\tV115_i2_c1\t691892\t{v115_end}\tother\n"
          f"G1\tG1__G1.2.X\tG1.2.X\tG1_c1\t{other_start}\t900\tvirus\n")
    write(r, "results/island_genes.tsv", "island_uid\tgene_id\tgene_end\tannot\n"      # the last gene ends at the island end
          f"V115_i2__V115_i2.9.CMD\tg1\t{v115_end}\t{tnp}\nG1__G1.2.X\tg2\t880\tTnp_3.1\n")
    write(r, "results/per_island.tsv", "island_uid\tlength\n"
          f"V115_i2__V115_i2.9.CMD\t{v115_end - 691892 + 1}\nG1__G1.2.X\t{per_island_other}\n")
    write(r, "results/per_genome.tsv", f"genome\tbp\nV115_i2\t{v115_end - 691892 + 1}\nG1\t401\n")
    write(r, "compare/stats.tsv", f"test\tp\nkw\t{stat}\n")
    write(r, "results/mge/island_seq_map.tsv", "new_id\taccession\tisland_id\tisland_uid\tlength_bp\n"
          "isl000001\tV115_i2\tV115_i2.9.CMD\tV115_i2__V115_i2.9.CMD\t9010\nisl000002\tG1\tG1.2.X\tG1__G1.2.X\t401\n")
    write(r, "results/mge/vs2.tsv", f"seqname\tmax_score\nisl000001||full\t{0.9 if v115_end == 700901 else 0.8}\n"
          f"isl000002||full\t{vs2_other}\n")
    write(r, "results/families/island_families.tsv", "island_uid\tfamily_id\n"
          "V115_i2__V115_i2.9.CMD\tfam_1\nG1__G1.2.X\tfam_2\n")
    write(r, "results/families/within_family_ani.tsv", "island_uid_a\tisland_uid_b\tANI\tfamily_id\n"
          f"V115_i2__V115_i2.9.CMD\tV287_i2__V287_i2.9.CMD\t{99.1 if v115_end == 700901 else 99.2}\tfam_1\n"
          f"G1__G1.2.X\tG2__G2.1.Y\t{ani_other}\tfam_2\n")
    manifest(r)


def panel(tmp, ends):
    p = os.path.join(tmp, "panel.tsv")
    rows = ["# provenance", "label\tcommit\tgid\tseed\tfile\tdigest"]
    for i, e in enumerate(ends):
        rows.append(f"old\t7e7c0d2\tV115_i2\t{i}\t__islands__\tV115_i2.9.CMD:V115_i2_c1:691892-{e}")
    rows.append("new\tce75e4d\tV115_i2\t0\t__islands__\tV115_i2.9.CMD:V115_i2_c1:691892-700903")
    open(p, "w").write("\n".join(rows) + "\n")
    return p


def run2(tmp):
    rules = os.path.join(tmp, "rules2.tsv")
    open(rules, "w").write(RULES2.replace("{panel}", os.path.join(tmp, "panel.tsv")))
    out = subprocess.run([sys.executable, TOOL, "--old-root", os.path.join(tmp, "old"), "--new-root",
                          os.path.join(tmp, "new"), "--rules", rules, "--out", os.path.join(tmp, "fe.md"),
                          "--tsv", os.path.join(tmp, "fe.tsv")], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    return {r[1]: r[3] for r in read_tsv(tmp)}


def test_tie_call_and_what_follows_are_attributed(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901, 700903, 700901])
    harvest2(os.path.join(tmp, "old"), 700901, tnp="Tnp_4.2", stat="0.5")
    harvest2(os.path.join(tmp, "new"), 700903, tnp="Tnp_4.7", stat="0.6")
    got = run2(tmp)
    assert got["results/island_calls.tsv"] == "patch 13 (tie)"
    assert got["results/island_genes.tsv"] == "patch 13 (follows the calls; serials)"
    assert got["results/per_island.tsv"] == "follows the changed calls"
    assert got["results/per_genome.tsv"] == "follows the changed calls"
    assert got["compare/stats.tsv"] == "aggregate over all islands"
    assert got["results/mge/vs2.tsv"] == "follows the changed calls (MGE ids)"
    assert got["results/families/within_family_ani.tsv"] == "follows the changed calls (families)"


def test_mge_and_family_rows_of_unchanged_islands_are_unattributed(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901, 700903])
    harvest2(os.path.join(tmp, "old"), 700901, vs2_other=0.5, ani_other=97.0)
    harvest2(os.path.join(tmp, "new"), 700903, vs2_other=0.6, ani_other=97.5)   # G1's rows change, its call did not
    got = run2(tmp)
    assert got["results/mge/vs2.tsv"] == "UNATTRIBUTED"
    assert got["results/families/within_family_ani.tsv"] == "UNATTRIBUTED"


def test_call_outside_the_old_draws_is_unattributed(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901, 700901, 700901])          # the old code never called 700903
    harvest2(os.path.join(tmp, "old"), 700901)
    harvest2(os.path.join(tmp, "new"), 700903)
    got = run2(tmp)
    assert got["results/island_calls.tsv"] == "UNATTRIBUTED"


def test_change_at_an_unchanged_island_is_unattributed(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901, 700903])
    harvest2(os.path.join(tmp, "old"), 700901, per_island_other="x")
    harvest2(os.path.join(tmp, "new"), 700903, per_island_other="y")   # G1's row changes, its call did not
    got = run2(tmp)
    assert got["results/per_island.tsv"] == "UNATTRIBUTED"


def test_serials_alone_need_no_changed_call(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901])
    harvest2(os.path.join(tmp, "old"), 700901, tnp="Tnp_4.2")
    harvest2(os.path.join(tmp, "new"), 700901, tnp="Tnp_4.3")
    got = run2(tmp)
    assert got["results/island_genes.tsv"] == "patch 13 (serials)"
    assert got["results/island_calls.tsv"] == "none" and got["compare/stats.tsv"] == "none"


def test_aggregate_change_without_a_changed_call_is_unattributed(tmp_path):
    tmp = str(tmp_path)
    panel(tmp, [700901])
    harvest2(os.path.join(tmp, "old"), 700901, stat="0.5")
    harvest2(os.path.join(tmp, "new"), 700901, stat="0.6")
    got = run2(tmp)
    assert got["compare/stats.tsv"] == "UNATTRIBUTED"


# --- transforms: an order change is explained, a value change is not ------------------------------------------
RULES3 = ("run\tfile\tcondition\tattribution\tevidence\n"
          "methanogens\tresults/island_calls.tsv\tno_changed_calls & equal_after:intorder+sort_lines\tORDER\tE\n"
          "methanogens\tresults/families/_skani_edges.tsv\tequal_after:tmpfa+skani_pairs+sort_lines\tORDER\tE\n"
          "methanogens\tresults/mge/checkv/completeness.tsv\tclose_after:1e-12:renamed+sort_lines\tFLOAT\tE\n"
          "methanogens\t*\tno_changed_calls & equal_after:tmpfa+renamed+fasta_digests+sort_lines\tRENAMED\tE\n")


def harvest3(base, swap, ints, ani2="95.00", vir_b="0.9", compl_b="17.25449384010498", reason_path=None):
    r = os.path.join(base, "methanogens")
    order = ["A", "B"] if not swap else ["B", "A"]           # the island order of the run
    uid = {"A": "G1__G1.1.X", "B": "G1__G1.2.Y"}
    write(r, "logs/run_info.tsv", f"key\tvalue\npipeline_commit\t{NEW_C if swap else OLD_C}\n")
    write(r, "results/island_calls.tsv", "genome\tisland_uid\tisland_id\treplicon\tstart\tend\tintegrase\n" +
          "".join(f"G1\t{uid[k]}\t{uid[k][4:]}\tc1\t{100 if k == 'A' else 300}\t{200 if k == 'A' else 400}\t"
                  f"{ints if k == 'A' else 'Y-Int.1:310-320'}\n" for k in order))
    write(r, "results/mge/island_seq_map.tsv", "new_id\taccession\tisland_id\tisland_uid\tlength_bp\n" +
          "".join(f"isl{i + 1:06d}\tG1\t{uid[k][4:]}\t{uid[k]}\t101\n" for i, k in enumerate(order)))
    vals = {"A": "0.5", "B": vir_b}
    write(r, "results/mge/vs2.tsv", "seqname\tmax_score\n" +
          "".join(f"isl{i + 1:06d}||full\t{vals[k]}\n" for i, k in enumerate(order)))
    write(r, "results/mge/genomad_genes.tsv", "gene\tannotation\n" +
          "".join(f"isl{i + 1:06d}_1 # 1 # 90 # ID={i + 1}_1;partial=00\tx{k}\n" for i, k in enumerate(order)))
    cv = {"A": "55.84503924919145", "B": compl_b}
    write(r, "results/mge/checkv/completeness.tsv", "contig_id\thmm_completeness_upper\n" +
          "".join(f"isl{i + 1:06d}\t{cv[k]}\n" for i, k in enumerate(order)))
    tmp = f"/tmp/u/mi_integ_{'2' if swap else '1'}/island_seqs__{'q' if swap else 'p'}"
    pa, pb = ((f"{tmp}/000001.fa", f"{tmp}/000002.fa") if not swap else (f"{tmp}/000001.fa", f"{tmp}/000002.fa"))
    ref, qry, afr, afq = (uid["A"], uid["B"], "40.0", "60.0") if not swap else (uid["B"], uid["A"], "60.0", "40.0")
    write(r, "results/families/_skani_edges.tsv",
          "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
          f"{pa}\t{pb}\t{ani2 if swap else '95.00'}\t{afr}\t{afq}\t{ref}\t{qry}\n")
    path = reason_path or "/ebio/abt3_scratch/jmarsh/software/meth_islands_fixed"
    reason = (f"the panel {path}/hmms/panel.tsv has no profiles for domain B; " + "x" * 400)[:300]
    write(r, "logs/steps.tsv", f"step\tstatus\trc\treason\tseconds\nrepl\tNOT_APPLICABLE\t3\t{reason}\t{7 if swap else 3}\n")
    manifest(r)


def run3(tmp):
    rules = os.path.join(tmp, "rules3.tsv")
    open(rules, "w").write(RULES3)
    out = subprocess.run([sys.executable, TOOL, "--old-root", os.path.join(tmp, "old"), "--new-root",
                          os.path.join(tmp, "new"), "--rules", rules, "--out", os.path.join(tmp, "fe.md"),
                          "--tsv", os.path.join(tmp, "fe.tsv")], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    return {r[1]: (r[2], r[3]) for r in read_tsv(tmp)}


def test_reordered_islands_are_explained(tmp_path):
    tmp = str(tmp_path)
    harvest3(os.path.join(tmp, "old"), False, "Y-Int.5:150-160,S-Core.3:120-130")
    harvest3(os.path.join(tmp, "new"), True, "S-Core.3:120-130,Y-Int.5:150-160", compl_b="17.254493840104978",
             reason_path="/ebio/abt3_scratch/jmarsh/software/science/integration/repo_final_abcdef0")
    got = run3(tmp)
    assert got["results/island_calls.tsv"] == ("changed", "ORDER")
    assert got["results/families/_skani_edges.tsv"] == ("changed", "ORDER")
    assert got["results/mge/checkv/completeness.tsv"] == ("changed", "FLOAT")
    for f in ("results/mge/island_seq_map.tsv", "results/mge/vs2.tsv", "results/mge/genomad_genes.tsv"):
        assert got[f] == ("changed", "RENAMED"), (f, got[f])
    assert got["logs/steps.tsv"][0] == "metadata"          # capped reason, longer checkout path, other seconds


def test_value_changes_under_reordering_are_not_explained(tmp_path):
    tmp = str(tmp_path)
    harvest3(os.path.join(tmp, "old"), False, "Y-Int.5:150-160,S-Core.3:120-130")
    harvest3(os.path.join(tmp, "new"), True, "S-Core.3:120-130,Y-Int.6:150-160", ani2="95.10", vir_b="0.8",
             compl_b="17.3")
    got = run3(tmp)
    assert got["results/island_calls.tsv"] == ("changed", "UNATTRIBUTED")      # another integrase
    assert got["results/families/_skani_edges.tsv"] == ("changed", "UNATTRIBUTED")   # another ANI
    assert got["results/mge/checkv/completeness.tsv"] == ("changed", "UNATTRIBUTED")  # beyond 1e-12
    assert got["results/mge/vs2.tsv"] == ("changed", "UNATTRIBUTED")              # B's score changed


def run_fasta(tmp, evidence_rows):
    ev = os.path.join(tmp, "fasta.tsv")
    if evidence_rows is None:
        if os.path.exists(ev):
            os.remove(ev)
    else:
        open(ev, "w").write("run\tfile\told_sha256\tnew_sha256\trecords_old\trecords_new\tsame_order\tsame_set\t"
                            "only_old\tonly_new\n" + "".join("\t".join(r) + "\n" for r in evidence_rows))
    rules = os.path.join(tmp, "rules4.tsv")
    open(rules, "w").write("run\tfile\tcondition\tattribution\tevidence\n"
                           f"methanogens\tresults/mge/vs2.tsv\tno_changed_calls & equal_after:renamed+sort_lines & "
                           f"fasta_records:{ev}\tRENAMED\tE\n")
    out = subprocess.run([sys.executable, TOOL, "--old-root", os.path.join(tmp, "old"), "--new-root",
                          os.path.join(tmp, "new"), "--rules", rules, "--out", os.path.join(tmp, "fe.md"),
                          "--tsv", os.path.join(tmp, "fe.tsv")], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    return {r[1]: r[3] for r in read_tsv(tmp)}["results/mge/vs2.tsv"]


def test_fasta_digest_rule_needs_record_evidence(tmp_path):
    tmp = str(tmp_path)
    harvest3(os.path.join(tmp, "old"), False, "Y-Int.5:150-160")
    harvest3(os.path.join(tmp, "new"), True, "Y-Int.5:150-160")
    same = [["methanogens", f, "a", "b", "2", "2", "no", "yes", "", ""]
            for f in ("results/island_sequences.fna", "results/mge/island_seqs.renamed.fna")]
    assert run_fasta(tmp, same) == "RENAMED"
    assert run_fasta(tmp, None) == "UNATTRIBUTED"                                      # no evidence file
    other = [same[0], ["methanogens", "results/mge/island_seqs.renamed.fna", "a", "b", "2", "2", "no", "no",
                       "G1__G1.2.Y", "G1__G1.2.Y"]]                                    # a record of an unchanged island
    assert run_fasta(tmp, other) == "UNATTRIBUTED"


def _island_gff(**kv):
    attrs = dict({"ID": "G0001_i1.3.namA", "gnm": "REF_A", "OU": "712077-712065", "bitsum": "30242"}, **kv)
    return ("##gff-version 3\nchr\tTIGER\tisland\t1043015\t1046259\t2\t+\t.\t"
            + ";".join(f"{k}={v}" for k, v in attrs.items()) + "\n").encode()


def _attr_draws(tmp_path, *extra):
    p = tmp_path / "morty_checks.tsv"
    p.write_text("\n".join(["# evidence", "check\trun\tkey\tresult\tdetail",
                            "attr_draws\t*\tislesFinal.gff|G0001_i1|3.namA|gnm\tok\tREF_A;REF_B",
                            "attr_draws\t*\tislesFinal.gff|G0001_i1|3.namA|OU\tok\t702340-702330;712077-712065",
                            "attr_draws\t*\tislesFinal.gff|G0001_i1|3.namA|bitsum\tok\t30242", *extra]) + "\n")
    return lambda new, old=_island_gff(), run="latent_calling": fe.one_condition(
        f"attr_draws:{p}", None, old, new, {"run": run, "islands": set(), "genomes": set(), "changes": {}},
        "S/after/per_genome/G0001_i1/islesFinal.gff")


SAME_CAND = "candidate_support\tlatent_calling\tS/after/per_genome/G0001_i1|3.namA\t%s\t2 candidates with equal support"


def test_attr_draws_values_among_the_draws(tmp_path):
    holds = _attr_draws(tmp_path)
    assert holds(_island_gff(gnm="REF_B", OU="702340-702330"))
    assert not holds(_island_gff())                                   # nothing differs: not this rule's change
    assert not holds(_island_gff(gnm="REF_C", OU="702340-702330"))    # a reference never drawn


def test_attr_draws_reference_hit_needs_the_same_candidate(tmp_path):
    new = _island_gff(gnm="REF_B", OU="702340-702328")                # the hit was never drawn with REF_B
    assert not _attr_draws(tmp_path)(new)
    assert _attr_draws(tmp_path, SAME_CAND % "ok")(new)
    assert not _attr_draws(tmp_path, SAME_CAND % "ok")(new, run="controls_arch")   # evidence of another run
    assert not _attr_draws(tmp_path, SAME_CAND % "fail")(new)


def test_attr_draws_reference_hit_without_a_reference_change(tmp_path):
    # the same reference genome: a new hit is not a restatement in another reference's coordinates
    assert not _attr_draws(tmp_path, SAME_CAND % "ok")(_island_gff(OU="712077-712099"))


def test_attr_draws_support_change_is_never_a_reference_restatement(tmp_path):
    assert not _attr_draws(tmp_path, SAME_CAND % "ok")(_island_gff(gnm="REF_B", OU="702340-702330", bitsum="30000"))


RECORDS_HEAD = "genome\tisland_uid\ttiger_island_id\tstart\tend\tsource\texample_ref\tmge_class\n"


def _calls(rows):
    return (RECORDS_HEAD + "".join("\t".join(r) + "\n" for r in rows)).encode()


def _records_ctx(tmp_path, ok_keys):
    p = tmp_path / "checks.tsv"
    p.write_text("check\trun\tkey\tresult\tdetail\n" + "".join(f"island_change\tmethanogens\t{k}\tok\tgnm:reference\n"
                                                               for k in ok_keys))
    ctx = {"run": "methanogens", "islands": set(), "genomes": set(), "changes": {},
           "uid_tiger": {"G1__G1.8.CMD": "G1|G1.8.CMD", "G1__G1.9.CMD": "G1|G1.9.CMD"}}
    return str(p), ctx


OLD_CALLS = [["G1", "G1__G1.8.CMD", "G1.8.CMD", "100", "900", "TIGER", "V416_i1", "other"],
             ["G1", "G1__G1.9.CMD", "G1.9.CMD", "1000", "2000", "Inferred", "", "virus"]]


def test_records_in_accepts_record_columns_of_explained_islands(tmp_path):
    path, ctx = _records_ctx(tmp_path, ["G1|G1.8.CMD", "G1|G1.9.CMD"])
    new = [list(r) for r in OLD_CALLS]
    new[0][6], new[1][5] = "T046_i1", "TIGER"
    cond = f"records_in:{path}:source,example_ref:sort_lines"
    assert fe.one_condition(cond, None, _calls(OLD_CALLS), _calls(new[::-1]), ctx, "results/island_calls.tsv")
    # a column outside the record columns (the MGE class) is not explained by a TIGER record change
    new[1][7] = "other"
    assert not fe.one_condition(cond, None, _calls(OLD_CALLS), _calls(new), ctx, "results/island_calls.tsv")


def test_records_in_needs_evidence_for_every_changed_island(tmp_path):
    path, ctx = _records_ctx(tmp_path, ["G1|G1.8.CMD"])
    new = [list(r) for r in OLD_CALLS]
    new[1][5] = "TIGER"
    assert not fe.one_condition(f"records_in:{path}:source,example_ref", None, _calls(OLD_CALLS), _calls(new), ctx,
                                "results/island_calls.tsv")


def test_keys_in_record_genomes(tmp_path):
    head = "genome\tn_islands\ttotal_island_bp\n"
    old = (head + "G1\t2\t100\nG2\t1\t50\n").encode()
    ctx = {"run": "methanogens", "islands": set(), "genomes": set(), "changes": {}, "record_genomes": {"G1"}}
    assert fe.one_condition("keys_in:record_genomes", None, old, (head + "G1\t2\t99\nG2\t1\t50\n").encode(), ctx, "x.tsv")
    assert not fe.one_condition("keys_in:record_genomes", None, old, (head + "G1\t2\t100\nG2\t1\t49\n").encode(), ctx, "x.tsv")


def test_derived_needs_the_second_pass_unchanged_scripts_and_explained_inputs():
    old_c, new_c = "7234c7c5dee7951f096cd4aa5c70262c473e0341", "4bf6ac48e73087206c463830ecf90b60d9c370cc"
    if subprocess.run(["git", "cat-file", "-e", f"{new_c}^{{commit}}"], cwd=fe.REPO, capture_output=True).returncode:
        import pytest
        pytest.skip("the release commits are not in this checkout's history")
    fe.RUN_COMMIT_PAIR["methanogens"] = (old_c, new_c)
    assert fe.script_unchanged("methanogens", "bin/compare_groups.py")        # figure layout only
    assert not fe.script_unchanged("methanogens", "bin/run_one_genome.sh")    # the hash-seed guard
    ctx = {"run": "methanogens", "islands": set(), "genomes": set(), "changes": {}}
    cond = "derived:bin/compare_groups.py"
    assert not fe.one_condition(cond, None, b"a", b"b", dict(ctx, second_pass=False), "compare/stats/x.tsv")
    assert fe.one_condition(cond, None, b"a", b"b", dict(ctx, second_pass=True, derived_ok=True), "compare/stats/x.tsv")
    assert not fe.one_condition(cond, None, b"a", b"b", dict(ctx, second_pass=True, derived_ok=False), "compare/stats/x.tsv")
    assert not fe.one_condition("derived:bin/run_one_genome.sh", None, b"a", b"b",
                                dict(ctx, second_pass=True, derived_ok=True), "x.tsv")
