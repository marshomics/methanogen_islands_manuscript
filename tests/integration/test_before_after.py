"""The I4 generator attributes a change only to a declared finding (June -> fixed) or to an upstream source it
measured as changed (fixed -> v2); anything else is reported as UNATTRIBUTED and fails."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, "before_after.py")

CALLS_COLS = ["island_uid", "genome", "accession", "replicon", "start", "end", "length_bp", "type", "source",
              "island_id", "coord", "qc_pass"]
SUMMARY_COLS = ["genome", "accession", "status", "n_islands", "n_tiger_only", "n_islander_only", "n_both",
                "n_rejected", "genome_length_bp"]
MGE_COLS = ["accession", "island_id", "mge_class", "mge_confidence", "genomad_virus_score", "genomad_plasmid_score",
            "genomad_chromosome_score"]


def write(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def tree(root, islands, mge_class="virus", plasmid_score="0.1"):
    """islands: list of (accession, island_id, start, end)."""
    calls = [{"island_uid": f"{a}__{i}", "genome": a, "accession": a, "replicon": f"{a}_c1", "start": s, "end": e,
              "length_bp": e - s + 1, "type": "other", "source": "TIGER", "island_id": i,
              "coord": f"{a}_c1/{s}-{e}", "qc_pass": 1} for a, i, s, e in islands]
    write(os.path.join(root, "results", "island_calls.tsv"), CALLS_COLS, calls)
    accs = ["G0010_i1", "G0023_i2"]
    summ = [{"genome": a, "accession": a, "status": "ok", "n_islands": sum(1 for x in islands if x[0] == a),
             "n_tiger_only": sum(1 for x in islands if x[0] == a), "n_islander_only": 0, "n_both": 0,
             "n_rejected": 0, "genome_length_bp": 1800000} for a in accs]
    write(os.path.join(root, "results", "island_summary_per_genome.tsv"), SUMMARY_COLS, summ)
    mge = [{"accession": a, "island_id": i, "mge_class": mge_class, "mge_confidence": "strong",
            "genomad_virus_score": "0.9", "genomad_plasmid_score": plasmid_score, "genomad_chromosome_score": "0.0"}
           for a, i, s, e in islands]
    write(os.path.join(root, "results", "island_mge_analysis", "island_mge_classification.tsv"), MGE_COLS, mge)
    n = len(islands)
    write(os.path.join(root, "results", "island_mge_analysis", "mge_class_summary.tsv"),
          ["mge_class", "mge_confidence", "n"], [{"mge_class": mge_class, "mge_confidence": "strong", "n": n}])
    return root


def run(tmp_path, june, fixed, v2):
    out = subprocess.run([sys.executable, GEN, "--june", june, "--fixed", fixed, "--v2", v2,
                          "--out", str(tmp_path / "r.md"), "--tsv", str(tmp_path / "r.tsv")],
                         capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


BASE = [("G0010_i1", "NoNick.1.X", 1000, 21000), ("G0023_i2", "NoNick.2.Y", 5000, 30000)]


def test_identical_trees_have_nothing_to_attribute(tmp_path):
    t = [tree(str(tmp_path / k), BASE) for k in ("j", "f", "v")]
    rc, out = run(tmp_path, *t)
    assert rc == 0, out
    assert "BEFORE_AFTER_ATTRIBUTED_OK" in out and "0 changed June->fixed, 0 changed fixed->v2" in out


def test_new_island_in_v2_is_attributed_to_the_measured_island_change(tmp_path):
    j, f = tree(str(tmp_path / "j"), BASE), tree(str(tmp_path / "f"), BASE)
    v = tree(str(tmp_path / "v"), BASE + [("G0010_i1", "NoNick.9.Z", 100000, 120000)])
    rc, out = run(tmp_path, j, f, v)
    assert rc == 0, out
    rows = open(tmp_path / "r.tsv").read()
    assert "\tattributed\tISLANDS" in rows  # A4: fixed -> v2 change explained by the measured island-set change


def test_class_change_without_any_upstream_change_is_unattributed(tmp_path):
    j, f = tree(str(tmp_path / "j"), BASE), tree(str(tmp_path / "f"), BASE)
    v = tree(str(tmp_path / "v"), BASE, mge_class="other")  # same islands, same geNomad scores, other class
    rc, out = run(tmp_path, j, f, v)
    assert rc == 1, out
    assert "BEFORE_AFTER_UNATTRIBUTED" in out and "C1" in out


def test_class_change_with_changed_genomad_scores_is_attributed_to_the_screen(tmp_path):
    j, f = tree(str(tmp_path / "j"), BASE), tree(str(tmp_path / "f"), BASE)
    v = tree(str(tmp_path / "v"), BASE, mge_class="other", plasmid_score="0.8")
    rc, out = run(tmp_path, j, f, v)
    assert rc == 0, out
    assert "MGESCREEN" in open(tmp_path / "r.tsv").read()


def test_june_to_fixed_change_in_a_row_without_findings_is_unattributed(tmp_path):
    j = tree(str(tmp_path / "j"), BASE[:1])  # the downstream scripts cannot add an island
    f, v = tree(str(tmp_path / "f"), BASE), tree(str(tmp_path / "v"), BASE)
    rc, out = run(tmp_path, j, f, v)
    assert rc == 1, out
    assert "A4" in out


def test_rows_without_a_q_value_are_not_counted_as_tests(tmp_path):
    """D10/E4 headlines: rows the pipeline did not test (no q-value; note 'fewer than 3 carrier genomes') are
    reported as not tested, never counted in the denominator of 'k of n tests q<0.05'."""
    sys.path.insert(0, HERE)
    import before_after as B
    root = tmp_path / "v"
    cols = ["category", "test", "q_BH", "note"]
    write(str(root / "compare/adaptive_cargo/adaptive_cargo_enrichment_species.tsv"), cols,
          [{"category": "restriction_modification", "test": "exact_conditional_stratified", "q_BH": "0.04"},
           {"category": "transporter", "test": "exact_conditional_stratified", "q_BH": "0.5"},
           {"category": "hydrogenase", "test": "not_tested", "q_BH": "", "note": "fewer than 3 carrier genomes"}])
    write(str(root / "results/defense_islands/defense_by_group_species.tsv"), ["subtype"] + cols[1:],
          [{"subtype": "RM_Type_I", "test": "exact_conditional_stratified", "q_BH": "0.01"}])
    t = B.Tree(str(root), "v2")
    assert B.m_cargo_sig(t) == ("1 of 2 category x species tests q<0.05; "
                                "1 not tested (fewer than 3 carrier genomes)")
    assert B.m_def_group_sig(t) == "1 of 1 subtype x species tests q<0.05"
