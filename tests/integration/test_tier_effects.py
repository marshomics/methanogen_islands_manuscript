"""tier_effects.py attributes exactly the differences of the tier release (T1-T4) and reports everything else
UNATTRIBUTED."""
import hashlib
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import followup_effects as fe  # noqa: E402
import tier_effects as te  # noqa: E402

OLD_C, NEW_C = "4bf6ac48e73087206c463830ecf90b60d9c370cc", "abcdef0123456789abcdef0123456789abcdef01"
ROOT = "/ebio/abt3_scratch/jmarsh/software/science/integration"
LEGACY = ["island_uid", "accession", "island_id", "mge_class", "mge_confidence"]
STEPS_OLD = [("mge_screen", "OK"), ("classify_mge", "OK"), ("replication_arcogs", "OK")]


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


def tier_vals(cat, tier):
    vals = {c: "" for c in te.CT._caa().TIER_COLUMNS}
    vals.update(mge_category=cat, mge_tier=tier)
    return [vals[c] for c in te.CT._caa().TIER_COLUMNS]


def harvest(base, run, dom, new, mutate=None):
    """One run's harvest; new=True adds what the tier release adds; mutate(files dict) edits it before writing."""
    commit, short = (NEW_C, "abcdef0") if new else (OLD_C, "4bf6ac4")
    files = {}
    files["logs/run_info.tsv"] = (f"key\tvalue\nrun\t{run}\npipeline_commit\t{commit}\n"
                                  f"outdir\t{ROOT}/runs_{short}/{run}\nstarted_at\t2026-10-2{1 if new else 0}T10:00:00Z\n")
    steps = list(STEPS_OLD)
    if new:
        st = "OK" if dom == "A" else "NOT_APPLICABLE"
        steps = steps[:1] + [("archaeal_replication", st), ("replication_arcogs_search", st)] + steps[1:]
    files["logs/steps.tsv"] = "step\tstatus\trc\treason\tseconds\n" + "".join(
        f"{s}\t{v}\t0\tdone\t{7 if new else 5}\n" for s, v in steps)
    isl = [("G1|i1", "G1", "i1", "virus", "strong", "provirus", "1"), ("G1|i2", "G1", "i2", "other", "provisional",
                                                                          "unclassified", "")]
    h = LEGACY + (te.CT._caa().TIER_COLUMNS if new else [])
    files[te.CLASS] = "\t".join(h) + "\n" + "".join(
        "\t".join(list(r[:5]) + (tier_vals(r[5], r[6]) if new else [])) + "\n" for r in isl)
    hc = ["island_uid", "accession", "island_id", "length_bp"] + (te.CALLS_NEW if new else [])
    files[te.CALLS] = "\t".join(hc) + "\n" + "".join(
        "\t".join([r[0], r[1], r[2], "1000"] + ([r[5], r[6]] if new else [])) + "\n" for r in isl) + \
        "G1|i3\tG1\ti3\t500" + ("\t\t" if new else "") + "\n"
    files["results/families/island_families.tsv"] = "island_uid\tfamily\nG1|i1\tF1\n"
    files["results/mge/mge_screen_manifest.tsv"] = "key\tvalue\nconjscan_status\tOK\nconjscan_hits\tconjscan/conjscan.domtblout\n"
    if new:
        files["results/mge/conjscan/conjscan.domtblout"] = "# hmmsearch domtblout\n"
        for rel in te.ADDED_ALL:
            files[rel] = "x\n"
        if dom == "A":
            files["results/archaeal_replication/archrep_hits.tsv"] = "gene_id\n"
            files["results/replication_arcogs_search/replication_arcog_hits.tsv"] = "gene_id\n"
    if mutate:
        mutate(files)
    d = os.path.join(base, run)
    for rel, text in files.items():
        write(d, rel, text)
    manifest(d)


@pytest.fixture
def trees(tmp_path, monkeypatch):
    old, new = str(tmp_path / "old"), str(tmp_path / "new")
    monkeypatch.setattr(fe, "OLD_ROOT", [old])
    monkeypatch.setattr(fe, "NEW_ROOT", [new])

    def build(mutations=None, old_mutations=None):
        import shutil
        shutil.rmtree(old, ignore_errors=True)
        shutil.rmtree(new, ignore_errors=True)
        for run, dom in te.RUNS.items():
            harvest(old, run, dom, False, (old_mutations or {}).get(run))
            harvest(new, run, dom, True, (mutations or {}).get(run))
        return {(r["run"], r["file"]): r for r in te.compare("unused")}
    return build


def test_release_differences_attributed(trees):
    got = trees()
    assert not [k for k, r in got.items() if r["attribution"] == "UNATTRIBUTED"]
    assert got[("controls_arch", te.CLASS)]["rule"] == "T1"
    assert got[("controls_arch", te.CALLS)]["rule"] == "T2"
    assert got[("controls_bact", te.STEPS)]["rule"] == "T3"
    assert got[("methanogens", "results/archaeal_replication/archrep_hits.tsv")]["rule"] == "T4"
    assert got[("methanogens", "logs/run_info.tsv")]["status"] == "metadata"
    assert got[("methanogens", "MANIFEST.sha256")]["status"] == "derived"
    assert got[("methanogens", "results/families/island_families.tsv")]["status"] == "identical"
    assert got[("controls_bact", "results/mge/conjscan/conjscan.domtblout")]["rule"] == "T5"


def test_conjscan_hits_need_the_manifest(trees):
    def m(f):
        f["results/mge/mge_screen_manifest.tsv"] = "key\tvalue\nconjscan_status\tSKIPPED\nconjscan_hits\t\n"
    got = trees({"controls_arch": m})
    assert got[("controls_arch", "results/mge/conjscan/conjscan.domtblout")]["attribution"] == "UNATTRIBUTED"


def test_legacy_column_change_unattributed(trees):
    def m(f):
        f[te.CLASS] = f[te.CLASS].replace("virus\tstrong", "virus\tprovisional")
    got = trees({"methanogens": m})
    assert got[("methanogens", te.CLASS)]["attribution"] == "UNATTRIBUTED"


def test_calls_values_must_match_classification(trees):
    def m(f):
        f[te.CALLS] = f[te.CALLS].replace("1000\tprovirus\t1", "1000\tprovirus\t2")
    got = trees({"controls_arch": m})
    assert got[("controls_arch", te.CALLS)]["attribution"] == "UNATTRIBUTED"


def test_bacterial_run_must_not_run_archaeal_steps(trees):
    def m(f):
        f["logs/steps.tsv"] = f["logs/steps.tsv"].replace("NOT_APPLICABLE", "OK")
    got = trees({"controls_bact": m})
    assert got[("controls_bact", te.STEPS)]["attribution"] == "UNATTRIBUTED"


def test_archaeal_outputs_in_bacterial_run_unattributed(trees):
    def m(f):
        f["results/archaeal_replication/archrep_hits.tsv"] = "gene_id\n"
    got = trees({"controls_bact": m})
    assert got[("controls_bact", "results/archaeal_replication/archrep_hits.tsv")]["attribution"] == "UNATTRIBUTED"


def test_volatile_tool_outputs(trees):
    """T7: skani edges equal per pair (order, orientation, temporary names), mmseqs2 hits in another order; a changed
    value is not attributed."""
    skani_old = ("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
                 "/tmp/jmarsh/mi_integ_1/island_seqs_ab12/000001.fa\t/tmp/jmarsh/mi_integ_1/island_seqs_ab12/000002.fa"
                 "\t95.1\t40.0\t30.0\tA\tB\n"
                 "/tmp/jmarsh/mi_integ_1/island_seqs_ab12/000003.fa\t/tmp/jmarsh/mi_integ_1/island_seqs_ab12/000002.fa"
                 "\t90.0\t20.0\t10.0\tC\tB\n")
    skani_new = ("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
                 "/tmp/jmarsh/mi_integ_9/island_seqs_zz99/000002.fa\t/tmp/jmarsh/mi_integ_9/island_seqs_zz99/000003.fa"
                 "\t90.0\t10.0\t20.0\tB\tC\n"
                 "/tmp/jmarsh/mi_integ_9/island_seqs_zz99/000001.fa\t/tmp/jmarsh/mi_integ_9/island_seqs_zz99/000002.fa"
                 "\t95.1\t40.0\t30.0\tA\tB\n")
    mm = "results/mge/genomad/x_find_proviruses/x_provirus_mmseqs2.tsv"
    old_m = {"methanogens": lambda f: f.update({"results/families/_skani_edges.tsv": skani_old, mm: "h1\tPF1\nh2\tPF2\n"})}
    def new_m(f):
        f.update({"results/families/_skani_edges.tsv": skani_new, mm: "h2\tPF2\nh1\tPF1\n"})
    got = trees({"methanogens": new_m}, old_m)
    assert got[("methanogens", "results/families/_skani_edges.tsv")]["rule"] == "T7"
    assert got[("methanogens", mm)]["rule"] == "T7"
    def changed(f):
        f.update({"results/families/_skani_edges.tsv": skani_new.replace("95.1", "95.2"), mm: "h2\tPF2\nh1\tPF3\n"})
    got = trees({"methanogens": changed}, old_m)
    assert got[("methanogens", "results/families/_skani_edges.tsv")]["attribution"] == "UNATTRIBUTED"
    assert got[("methanogens", mm)]["attribution"] == "UNATTRIBUTED"


def test_proteome_fix_attribution(trees):
    """T6: replication_arcogs outputs may change only in a run whose old analysis found no proteome at all."""
    isl = "results/replication_arcogs/replication_arcog_islands.tsv"
    hits = "results/replication_arcogs/replication_arcog_hits.tsv"
    old_m = {r: (lambda f: f.update({isl: "island_uid\tproteome_found\nG1|i1\tno\n", hits: "gene_id\n"}))
             for r in ("controls_arch", "methanogens")}
    def new_m(f):
        f.update({isl: "island_uid\tproteome_found\nG1|i1\tyes\n", hits: "gene_id\nG1_00001\n"})
    got = trees({"controls_arch": new_m}, old_m)
    assert got[("controls_arch", hits)]["rule"] == "T6" and got[("controls_arch", isl)]["rule"] == "T6"
    old_yes = {"methanogens": lambda f: f.update({isl: "island_uid\tproteome_found\nG1|i1\tyes\n", hits: "gene_id\n"})}
    got = trees({"methanogens": new_m}, old_yes)
    assert got[("methanogens", hits)]["attribution"] == "UNATTRIBUTED"


def test_removed_and_other_changes_unattributed(trees):
    def m(f):
        del f["results/families/island_families.tsv"]
        f[te.STEPS] = f[te.STEPS].replace("replication_arcogs\tOK\t0\tdone", "replication_arcogs\tOK\t0\tother")
    got = trees({"methanogens": m})
    assert got[("methanogens", "results/families/island_families.tsv")]["status"] == "removed"
    assert got[("methanogens", "results/families/island_families.tsv")]["attribution"] == "UNATTRIBUTED"
    assert got[("methanogens", te.STEPS)]["attribution"] == "UNATTRIBUTED"
