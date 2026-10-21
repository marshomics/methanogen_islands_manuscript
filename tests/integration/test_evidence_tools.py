"""The morty-side evidence tools behind followup_effects.py: attr_draws.py, fasta_record_check.py, candidate_support.py."""
import csv
import io
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "tools")


def run(tool, *args):
    r = subprocess.run([sys.executable, os.path.join(TOOLS, tool), *args], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return list(csv.DictReader(io.StringIO(r.stdout), delimiter="\t"))


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def gff(rows):
    out = "##gff-version 3\n"
    for seqid, start, end, score, kv in rows:
        out += f"{seqid}\tTIGER\tisland\t{start}\t{end}\t{score}\t+\t.\t" + ";".join(f"{k}={v}" for k, v in kv.items()) + "\n"
    return out


# two candidates of one island, as TIGER lists them against reference A (old run) and reference B (new run): the same
# coordinates and support, the reference hit in each reference's coordinates (H. salinarum NRC-1 vs R1 in latent L10)
def cand(ref, side, bitsum=None):
    hit = {"A": {"L2": ("712077-712065", "698152-712077"), "R2": ("712077-712067", "698152-712067")},
           "B": {"L2": ("702340-702328", "688415-702340"), "R2": ("702340-702330", "688415-702330")}}[ref][side]
    b = bitsum or {"L2": "30242", "R2": "28337"}[side]
    return {"brief": "3.namA", "bitsum": b, "gnm": f"REF_{ref}", "OU": hit[0], "crossover": "11", "side": side,
            "flip": "1" if side == "L2" else "0", "mean": b, "q1": f"99.426:1-13925(chr:1029096-1043020)>{hit[1]}"}


def genome_dir(base, ref, pick="L2", bitsum=None, final_ou=None):
    # TIGER records each candidate's leave-one-out BLAST database by its absolute path, inside the genome's directory
    cands = [("chr", 1043015, 1046259, 2, dict(cand(ref, s, bitsum if s == "L2" else None), db=f"{base}/loo_db"))
             for s in ("L2", "R2")]
    write(os.path.join(base, "genome.island.gff"), gff(cands))
    chosen = dict(cand(ref, pick, bitsum if pick == "L2" else None), ID="G0001_i1.3.namA")
    if final_ou:
        chosen["OU"] = final_ou
    for f in ("islesFinal.gff", "genome.island.merge.gff"):
        write(os.path.join(base, f), gff([("chr", 1043015, 1046259, 2, chosen)]))
    return base


def support(tmp_path, **new):
    od = genome_dir(str(tmp_path / "old" / "G0001_i1"), "A")
    nd = genome_dir(str(tmp_path / "new" / "G0001_i1"), "B", **new)
    rows = run("candidate_support.py", "--pair", "latent_calling", "S/after/per_genome/G0001_i1", od, nd)
    assert [r["key"] for r in rows] == ["S/after/per_genome/G0001_i1|3.namA"]
    return rows[0]


def test_candidate_support_same_candidate_other_reference(tmp_path):
    r = support(tmp_path)
    assert (r["check"], r["run"], r["result"]) == ("candidate_support", "latent_calling", "ok")
    assert "2 candidates" in r["detail"] and "bitsum=30242" in r["detail"] and "REF_A -> REF_B" in r["detail"]


def test_candidate_support_other_candidate_selected(tmp_path):
    # the same candidates, the R2 one selected now: a choice among the same candidates (verdict tie, not ok)
    r = support(tmp_path, pick="R2")
    assert r["result"] == "tie" and "another of the same candidates selected" in r["detail"]


def test_candidate_support_other_database(tmp_path):
    od = genome_dir(str(tmp_path / "old" / "G0001_i1"), "A")
    nd = genome_dir(str(tmp_path / "new" / "G0001_i1"), "B")
    p = os.path.join(nd, "genome.island.gff")
    write(p, open(p).read().replace(f"db={nd}/loo_db", "db=/elsewhere/loo_db"))
    r = run("candidate_support.py", "--pair", "latent_calling", "S/after/per_genome/G0001_i1", od, nd)[0]
    assert r["result"] == "fail" and "the candidates differ" in r["detail"]


def test_candidate_support_changed_support(tmp_path):
    r = support(tmp_path, bitsum="30000")
    assert r["result"] == "fail" and "the candidates differ" in r["detail"]


def test_candidate_support_hit_of_no_candidate(tmp_path):
    r = support(tmp_path, final_ou="702340-702300")
    assert r["result"] == "fail" and "no candidate of the new run" in r["detail"]


def test_attr_draws_collects_values_per_island_attribute(tmp_path):
    dirs = []
    for seed, ou in enumerate(("712077-712065", "702340-702330")):
        d = str(tmp_path / f"seed_{seed}" / "G0001_i1")
        write(os.path.join(d, "islesFinal.gff"),
              gff([("chr", 1043015, 1046259, 2, {"ID": "NoNick.3.namA", "OU": ou, "side": "L2"})]))
        dirs += ["--draw", d]
    rows = {r["key"]: r for r in run("attr_draws.py", *dirs)}
    assert rows["islesFinal.gff|G0001_i1|3.namA|OU"]["detail"] == "702340-702330;712077-712065"
    assert rows["islesFinal.gff|G0001_i1|3.namA|side"]["detail"] == "L2"
    assert rows["islesFinal.gff|G0001_i1|3.namA|start"]["detail"] == "1043015"
    assert rows["islesFinal.gff|G0001_i1"]["check"] == "attr_draws_n" and rows["islesFinal.gff|G0001_i1"]["detail"] == "2"


def test_fasta_record_check_order_set_and_renamed_ids(tmp_path):
    recs = {"G1.1": "ACGT", "G1.2": "GGCC"}
    fa = lambda ids: "".join(f">{i} desc\n{recs.get(i, 'TTTT')}\n" for i in ids)
    for side, ids, renamed in (("old", ["G1.1", "G1.2"], ["isl01", "isl02"]), ("new", ["G1.2", "G1.1"], ["isl01", "isl02"])):
        base = str(tmp_path / side)
        write(os.path.join(base, "results/island_sequences.fna"), fa(ids))
        # the MGE screen numbers islands in FASTA order: isl01 is G1.1 in the old run and G1.2 in the new one
        write(os.path.join(base, "results/mge/island_seqs.renamed.fna"),
              "".join(f">{n}\n{recs[i]}\n" for n, i in zip(renamed, ids)))
        write(os.path.join(base, "results/mge/island_seq_map.tsv"),
              "new_id\tisland_uid\n" + "".join(f"{n}\t{i}\n" for n, i in zip(renamed, ids)))
    rows = {r["file"]: r for r in run("fasta_record_check.py", "--old", str(tmp_path / "old"), "--new",
                                      str(tmp_path / "new"), "--label", "controls")}
    for f in ("results/island_sequences.fna", "results/mge/island_seqs.renamed.fna"):
        assert (rows[f]["same_order"], rows[f]["same_set"], rows[f]["only_old"], rows[f]["only_new"]) == ("no", "yes", "", "")
    write(str(tmp_path / "new/results/island_sequences.fna"), fa(["G1.2", "G1.3"]))
    rows = {r["file"]: r for r in run("fasta_record_check.py", "--old", str(tmp_path / "old"), "--new",
                                      str(tmp_path / "new"), "--label", "controls")}
    r = rows["results/island_sequences.fna"]
    assert (r["same_set"], r["only_old"], r["only_new"]) == ("no", "G1.1", "G1.3")


def test_attr_draws_records_gff_columns_and_absent_attributes(tmp_path):
    dirs = []
    for seed, (src, strand, kv) in enumerate((("Inferred", "-", {"supp": "0"}), ("TIGER", "+", {"supp": "27", "OU": "1-9"}))):
        d = str(tmp_path / f"seed_{seed}" / "G0001_i1")
        line = f"c73\t{src}\tisland\t18092\t22476\t9.421\t{strand}\t{seed * 42.19:g}\tID=G0001_i1.13.CMD;" + ";".join(
            f"{k}={v}" for k, v in kv.items()) + "\n"
        write(os.path.join(d, "islesFinal.gff"), "##gff-version 3\n" + line)
        dirs += ["--draw", d]
    rows = {r["key"]: r["detail"] for r in run("attr_draws.py", *dirs)}
    assert rows["islesFinal.gff|G0001_i1|13.CMD|_source"] == "Inferred;TIGER"
    assert rows["islesFinal.gff|G0001_i1|13.CMD|_strand"] == "+;-"
    assert rows["islesFinal.gff|G0001_i1|13.CMD|_phase"] == "0;42.19"
    assert rows["islesFinal.gff|G0001_i1|13.CMD|OU"] == ";1-9"          # absent in one draw: ''


def isles(base, gid, rows):
    """islesFinal.gff and the candidate file with the same islands (rows: (start, end, source, strand, attr string))."""
    text = "##gff-version 3\n" + "".join(f"c1\t{src}\tisland\t{s}\t{e}\t2\t{st}\t.\tID={gid}.{a}\n" for s, e, src, st, a in rows)
    write(os.path.join(base, "islesFinal.gff"), text)
    write(os.path.join(base, "genome.island.merge.gff"), text)
    write(os.path.join(base, "genome.island.gff"), text.replace(f"ID={gid}.", "brief="))
    return base


def island_change(tmp_path, old_rows, new_rows, draws=None):
    od = isles(str(tmp_path / "old" / "G0001_i1"), "G0001_i1", old_rows)
    nd = isles(str(tmp_path / "new" / "G0001_i1"), "G0001_i1", new_rows)
    args = ["--pair", "methanogens", "G0001_i1", od, nd]
    if draws:
        p = tmp_path / "draws.tsv"
        p.write_text("check\trun\tkey\tresult\tdetail\n" + "".join(
            f"attr_draws\t*\tislesFinal.gff|G0001_i1|{k}\tok\t{v}\n" for k, v in draws.items()))
        args = ["--draws", str(p)] + args
    return {r["key"]: (r["result"], r["detail"]) for r in run("island_change_check.py", *args)}


def test_island_change_explanations(tmp_path):
    same = (100, 900, "TIGER", "+", "8.CMD;bitsum=5;gnm=A;OU=10-20")
    old = [same, (1000, 2000, "TIGER", "+", "9.CMD;gnm=A;OU=1-9;tandem=C1-5(2);C9-12(2)"),
           (3000, 4000, "Inferred", "-", "13.CMD;supp=0"), (5000, 6000, "TIGER", "+", "15.HYP;bitsum=7")]
    new = [same, (1000, 2000, "TIGER", "+", "9.CMD;gnm=B;OU=7-15;tandem=C9-12(2);C1-5(2)"),
           (3000, 4000, "TIGER", "+", "13.CMD;supp=27"), (5000, 6001, "TIGER", "+", "15.HYP;bitsum=7")]
    rows = island_change(tmp_path, old, new, draws={"13.CMD|_source": "Inferred;TIGER", "13.CMD|_strand": "+;-",
                                                    "13.CMD|supp": "0;27"})
    assert "G0001_i1|G0001_i1.8.CMD" not in rows                         # unchanged: no row
    assert rows["G0001_i1|G0001_i1.9.CMD"] == ("ok", "OU:reference; gnm:reference; tandem:order")
    assert rows["G0001_i1|G0001_i1.13.CMD"] == ("ok", "_source:draws; _strand:draws; supp:draws")
    assert rows["G0001_i1|G0001_i1.15.HYP"][0] == "call"


def test_island_change_unexplained(tmp_path):
    old = [(1000, 2000, "TIGER", "+", "9.CMD;gnm=A;bitsum=5")]
    rows = island_change(tmp_path, old, [(1000, 2000, "TIGER", "+", "9.CMD;gnm=A;bitsum=6")])
    assert rows["G0001_i1|G0001_i1.9.CMD"][0] == "fail" and "unexplained: bitsum" in rows["G0001_i1|G0001_i1.9.CMD"][1]
    # without a draw, a source change is not explained by anything
    rows = island_change(tmp_path, old, [(1000, 2000, "Inferred", "+", "9.CMD;gnm=A;bitsum=5")])
    assert rows["G0001_i1|G0001_i1.9.CMD"][0] == "fail"


def test_candidate_support_integrase_list_order(tmp_path):
    od = genome_dir(str(tmp_path / "old" / "G0001_i1"), "A")
    nd = genome_dir(str(tmp_path / "new" / "G0001_i1"), "B")
    for d, ints in ((od, "Y-Int.5,Y-Int.4"), (nd, "Y-Int.4,Y-Int.5")):
        p = os.path.join(d, "genome.island.gff")
        write(p, open(p).read().replace("brief=3.namA;", f"brief=3.namA;ints={ints};"))
    r = run("candidate_support.py", "--pair", "latent_calling", "S/after/per_genome/G0001_i1", od, nd)[0]
    assert r["result"] == "ok"


def test_attr_draws_masks_the_draw_directory(tmp_path):
    dirs = []
    for seed in (0, 1):
        d = str(tmp_path / f"seed_{seed}" / "G0001_i1")
        write(os.path.join(d, "islesFinal.gff"), f"##gff-version 3\nc1\tTIGER\tisland\t1\t9\t2\t+\t.\tID=X.13.CMD;db={d}/loo_db\n")
        dirs += ["--draw", d]
    rows = {r["key"]: r["detail"] for r in run("attr_draws.py", *dirs)}
    assert rows["islesFinal.gff|G0001_i1|13.CMD|db"] == "<DIR>/loo_db"


def test_island_change_selection_piece_and_lists(tmp_path):
    # 9.CMD: the candidates are the same, another one is selected (OU, side, flip, unintSeq follow the selection)
    od, nd = str(tmp_path / "old" / "G0001_i1"), str(tmp_path / "new" / "G0001_i1")
    cands = ("c1\tTIGER\tisland\t1000\t2000\t2\t+\t.\tbrief=9.CMD;side=L2;flip=1;bitsum=5;gnm=A;OU=1-9;unintSeq=AC\n"
             "c1\tTIGER\tisland\t1000\t2000\t2\t+\t.\tbrief=9.CMD;side=R2;flip=0;bitsum=5;gnm=A;OU=3-9;unintSeq=GT\n")
    final = {"old": "ID=G0001_i1.9.CMD;side=L2;flip=1;bitsum=5;gnm=A;OU=1-9;unintSeq=AC",
             "new": "ID=G0001_i1.9.CMD;side=R2;flip=0;bitsum=5;gnm=A;OU=3-9;unintSeq=GT"}
    cross = {"old": "ID=G0001_i1.42.HYP;coord=c1/259392-279461+c1/1-21618;tandem=C1-21618(60);ints=Y-Int.5,Y-Int.4",
             "new": "ID=G0001_i1.42.HYP;coord=c1/259392-279461+c1/1-21618;tandem=C259392-279461(60);ints=Y-Int.4,Y-Int.5"}
    for side, d in (("old", od), ("new", nd)):
        text = ("##gff-version 3\n" + f"c1\tTIGER\tisland\t1000\t2000\t2\t+\t.\t{final[side]}\n"
                + f"c1\tTIGER\tisland\t259392\t279461\t2\t+\t.\t{cross[side]}\n")
        write(os.path.join(d, "islesFinal.gff"), text)
        write(os.path.join(d, "genome.island.merge.gff"), text)
        write(os.path.join(d, "genome.island.gff"), "##gff-version 3\n" + cands)
    rows = {r["key"]: (r["result"], r["detail"]) for r in run("island_change_check.py", "--pair", "methanogens",
                                                               "G0001_i1", od, nd)}
    assert rows["G0001_i1|G0001_i1.9.CMD"][0] == "ok"
    assert set(rows["G0001_i1|G0001_i1.9.CMD"][1].split("; ")) == {"OU:selection", "flip:selection", "side:selection",
                                                                     "unintSeq:selection"}
    assert rows["G0001_i1|G0001_i1.42.HYP"] == ("ok", "ints:order; tandem:piece")
    # a tandem value that is not a piece of the island is not explained
    p = os.path.join(nd, "islesFinal.gff")
    write(p, open(p).read().replace("tandem=C259392-279461(60)", "tandem=C5-9(60)"))
    rows = {r["key"]: r["result"] for r in run("island_change_check.py", "--pair", "methanogens", "G0001_i1", od, nd)}
    assert rows["G0001_i1|G0001_i1.42.HYP"] == "fail"


def test_island_change_sees_the_support_column(tmp_path):
    # GFF column 8 holds TIGER's support as a % of the genome's best (island_calls supp_pct_of_genome_max)
    od = isles(str(tmp_path / "old" / "G0001_i1"), "G0001_i1", [(1000, 2000, "TIGER", "+", "9.CMD;gnm=A")])
    nd = isles(str(tmp_path / "new" / "G0001_i1"), "G0001_i1", [(1000, 2000, "TIGER", "+", "9.CMD;gnm=A")])
    p = os.path.join(nd, "islesFinal.gff")
    write(p, open(p).read().replace("\t2\t+\t.\t", "\t2\t+\t42.19\t"))
    rows = {r["key"]: (r["result"], r["detail"]) for r in run("island_change_check.py", "--pair", "methanogens",
                                                               "G0001_i1", od, nd)}
    assert rows["G0001_i1|G0001_i1.9.CMD"][0] == "fail" and "_phase" in rows["G0001_i1|G0001_i1.9.CMD"][1]
