"""bin/archaeal_replication.py: homologs of archaeal plasmid replication proteins (archaeal inputs only).

Synthetic proteomes: random proteins with UniProt residue frequencies, references planted with a known fraction of
substitutions, shuffled references (composition kept, order destroyed) as decoys, and the paralog rule exercised
with Orc1/Cdc6 copies whose relationships are fixed by construction.
"""
import hashlib
import os
import random
import subprocess
import sys

import pandas as pd
import pytest

pytest.importorskip("pyhmmer")
import archaeal_replication as ar  # noqa: E402
from mi_common.keys import island_uid as uid  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPT = os.path.join(REPO, "bin", "archaeal_replication.py")
FREQ = {"A": 8.25, "R": 5.53, "N": 4.06, "D": 5.45, "C": 1.37, "Q": 3.93, "E": 6.75, "G": 7.07, "H": 2.27, "I": 5.96,
        "L": 9.66, "K": 5.84, "M": 2.42, "F": 3.86, "P": 4.70, "S": 6.56, "T": 5.34, "W": 1.08, "Y": 2.92, "V": 6.87}
AA, W = list(FREQ), list(FREQ.values())


def rand_prot(rng, n):
    return "M" + "".join(rng.choices(AA, weights=W, k=n - 1))


def mutate(rng, seq, frac):
    s = list(seq)
    for i in rng.sample(range(1, len(s)), int(round(frac * (len(s) - 1)))):
        s[i] = rng.choice([a for a in AA if a != s[i]])
    return "".join(s)


def shuffled(rng, seq):
    s = list(seq)
    rng.shuffle(s)
    return "".join(s)


def background(rng, n, prefix):
    return {f"{prefix}_{i:05d}": rand_prot(rng, rng.randint(100, 600)) for i in range(n)}


@pytest.fixture(scope="module")
def screen():
    refs = ar.load_refs()
    thr, classes, _ = ar.load_config()
    return refs, thr, classes, ar.build_profiles(refs)


def first(refs, cluster, source=None):
    return next(r for r in refs if r["cluster"] == cluster and (source is None or (source in r["id"])))


def by_gene(rows):
    return {r["gene_id"]: r for r in rows}


def test_reference_bundle_matches_attachment():
    h = hashlib.sha256(open(os.path.join(ar.REFS_DIR, "refs.faa"), "rb").read()).hexdigest()
    assert h == "86879935eb58b9f2f9225dc9c97dd96e09513b39e52b8c66e5e8a40acf1271de"
    refs = ar.load_refs()
    assert len(refs) == 386 and len({r["cluster"] for r in refs}) == 16


def test_planted_plasmid_specific_reference_is_found_and_credited(screen):
    refs, thr, classes, prof = screen
    rng = random.Random(1)
    ps = sorted(c for c, v in classes.items() if v == "plasmid_specific")      # as calibrated (screen_config.tsv)
    rep = next(r for r in refs if r["cluster"] in ps and not r["id"].startswith("ArchPlas"))
    prot = background(rng, 150, "G1")
    prot["G1_planted"] = mutate(rng, rep["seq"], 0.15)
    island_of = {"G1_planted": "G1|i1", "G1_00001": "G1|i1", "G1_00002": "G1|i2"}
    rows = by_gene(ar.screen_genome("G1", prot, island_of, refs, prof, classes, thr))
    assert set(rows) == {"G1_planted"}, "random proteins must not be accepted"
    r = rows["G1_planted"]
    assert r["cluster"] == rep["cluster"] and r["family_class"] == "plasmid_specific"
    assert r["credited"] == 1 and r["outcome"] == "plasmid-specific family"
    assert r["ref_cov"] >= 0.9 and r["target_cov"] >= 0.9 and 0.8 <= r["identity"] <= 0.9
    assert r["Z"] == len(prot)


def test_shuffled_references_are_not_accepted(screen):
    refs, thr, classes, prof = screen
    rng = random.Random(2)
    lit = [r for r in refs if "literature" in r.get("source", "") or not r["id"].startswith("ArchPlas")]
    db = [r for r in refs if r["id"].startswith("ArchPlas")][:60]
    prot = {f"shuf_{r['id']}": shuffled(rng, r["seq"]) for r in lit + db}
    prot.update(background(rng, 200, "bg"))
    rows = ar.screen_genome("G", prot, {}, refs, prof, classes, thr)
    assert len(lit) == 45 and rows == [], [(r["gene_id"], r["evalue"]) for r in rows]


def test_evalues_use_the_proteome_size_of_each_genome(screen):
    refs, thr, classes, prof = screen
    rng = random.Random(3)
    rep = first(refs, "C10")
    small = background(rng, 120, "G")
    small["G_rep"] = mutate(rng, rep["seq"], 0.3)
    big = dict(small)
    big.update(background(random.Random(4), 360, "H"))
    a = by_gene(ar.screen_genome("G", small, {}, refs, prof, classes, thr))["G_rep"]
    b = by_gene(ar.screen_genome("G", big, {}, refs, prof, classes, thr))["G_rep"]
    assert a["bitscore"] == b["bitscore"] and (a["Z"], b["Z"]) == (121, 481)
    assert b["evalue"] / a["evalue"] == pytest.approx(481 / 121, rel=1e-9)


def test_paralog_rule_credits_only_extra_copies_closer_to_plasmid_references(screen):
    refs, thr, classes, prof = screen
    assert classes["C16"] == "paralog_prone"
    rng = random.Random(5)
    plasmid_orc = first(refs, "C16", "ArchPlas")["seq"]
    host_orc = mutate(rng, plasmid_orc, 0.45)            # the chromosomal copy, outside every island
    near_ref = mutate(rng, plasmid_orc, 0.04)            # island copy close to a plasmid reference (identity ~0.96)
    near_host = mutate(rng, host_orc, 0.10)              # island copy derived from the host copy
    prot = background(rng, 150, "G")
    prot.update({"G_host": host_orc, "G_isl_ref": near_ref, "G_isl_host": near_host})
    rows = by_gene(ar.screen_genome("G", prot, {"G_isl_ref": "G|i1", "G_isl_host": "G|i2"}, refs, prof, classes, thr))
    assert set(rows) == {"G_host", "G_isl_ref", "G_isl_host"}
    assert rows["G_host"]["outcome"] == "not on an island" and rows["G_host"]["credited"] == ""
    ok, bad = rows["G_isl_ref"], rows["G_isl_host"]
    assert ok["outcome"] == "extra copy closer to plasmid references" and ok["credited"] == 1
    assert ok["ref_bits_competitive"] > ok["host_bits_competitive"] and ok["n_host_copies"] == 1
    assert bad["outcome"].startswith("extra copy below the identity cutoff") and bad["credited"] == 0
    # a host copy nearly identical to a plasmid reference, and an island copy derived from it: identity above the
    # cutoff, but closer to the host copy than to any reference -> not credited
    rk = random.Random(9)
    host_k = mutate(rk, plasmid_orc, 0.03)
    isl_k = mutate(rk, host_k, 0.005)
    protk = background(rk, 150, "K")
    protk.update({"K_host": host_k, "K_isl": isl_k})
    k = by_gene(ar.screen_genome("K", protk, {"K_isl": "K|i1"}, refs, prof, classes, thr))["K_isl"]
    assert k["identity"] >= thr["paralog_identity"]["C16"]
    assert k["outcome"] == "extra copy closer to a host copy" and k["credited"] == 0
    assert k["host_bits_competitive"] >= k["ref_bits_competitive"]
    # closer to the references than to the host copy, but below the family's identity cutoff: not credited
    far = mutate(random.Random(8), plasmid_orc, 0.30)
    prot2 = dict(prot, G_isl_far=far)
    rows2 = by_gene(ar.screen_genome("G", prot2, {"G_isl_far": "G|i3"}, refs, prof, classes, thr))
    assert rows2["G_isl_far"]["outcome"].startswith("extra copy below the identity cutoff")
    assert rows2["G_isl_far"]["credited"] == 0 and rows2["G_isl_far"]["identity"] < thr["paralog_identity"]["C16"]
    # the same island copy in a genome without any copy outside islands: a sole copy is not credited
    solo = background(random.Random(6), 150, "S")
    solo["S_isl_ref"] = near_ref
    srow = by_gene(ar.screen_genome("S", solo, {"S_isl_ref": "S|i1"}, refs, prof, classes, thr))["S_isl_ref"]
    assert srow["outcome"] == "sole copy (no host copy outside islands)" and srow["credited"] == 0


def _write_inputs(tmp_path, rng, rep_seq):
    outbase = tmp_path / "per_genome"
    (outbase / "G1" / "protein").mkdir(parents=True)
    prot = background(rng, 100, "G1")
    prot["G1_rep"] = mutate(rng, rep_seq, 0.2)
    with open(outbase / "G1" / "protein" / "protein.faa", "w") as fh:
        for k, s in prot.items():
            fh.write(f">{k} product\n{s}*\n")
    genes = [("G1", "i1", "G1_rep"), ("G1", "i1", "G1_00003"), ("G1", "i2", "G1_00007"), ("G1", "i3", "G1_absent"),
             ("G2", "i1", "G2_00001")]
    pd.DataFrame([{"genome": a, "accession": a, "island_id": i, "gene_id": g, "gene_type": "CDS"} for a, i, g in genes]
                 ).to_csv(tmp_path / "island_genes.tsv", sep="\t", index=False)
    return outbase


def test_cli_outputs_islands_and_manifest(tmp_path):
    rng = random.Random(7)
    refs = ar.load_refs()
    outbase = _write_inputs(tmp_path, rng, first(refs, "C05")["seq"])
    out = tmp_path / "out"
    p = subprocess.run([sys.executable, SCRIPT, "--island-genes", str(tmp_path / "island_genes.tsv"), "--outbase",
                        str(outbase), "--outdir", str(out), "--domain", "A"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert "no proteome" in p.stderr and "G2" in p.stderr
    isl = pd.read_csv(out / "archrep_islands.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("island_uid")
    i1, i2, i3, j1 = uid("G1", "i1"), uid("G1", "i2"), uid("G1", "i3"), uid("G2", "i1")
    assert list(isl.index) == [i1, i2, i3, j1]
    assert isl.loc[i1, "n_credited"] == "1" and isl.loc[i1, "credited_families"] == "C05"
    assert isl.loc[i1, "credited_genes"].startswith("G1_rep=C05|")
    assert (isl.loc[i2, "status"], isl.loc[i2, "n_credited"]) == ("searched", "0")
    assert isl.loc[i3, "status"] == "no island proteins" and isl.loc[j1, "status"] == "no proteome"
    hits0 = pd.read_csv(out / "archrep_hits.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(hits0["island_uid"]) == [i1]
    hits = pd.read_csv(out / "archrep_hits.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(hits["gene_id"]) == ["G1_rep"] and list(hits.columns) == ar.HIT_COLUMNS
    man = dict(pd.read_csv(out / "archrep_manifest.tsv", sep="\t", dtype=str, keep_default_na=False).values)
    assert man["refs_faa_sha256"] == "86879935eb58b9f2f9225dc9c97dd96e09513b39e52b8c66e5e8a40acf1271de"
    assert man["n_genomes_searched"] == "1" and man["genomes_without_proteome"] == "G2"
    assert float(man["threshold_evalue"]) == 1e-05 and man["class_C16"] == "paralog_prone"
    cen = pd.read_csv(out / "archrep_host_copies.tsv", sep="\t", dtype=str)
    assert cen[["accession", "cluster", "n_on_islands", "n_outside_islands"]].values.tolist() == [["G1", "C05", "1", "0"]]


def test_proteome_is_found_under_the_genome_directory(tmp_path):
    """The per-genome directory is named by the input file's stem (island_genes column genome), which differs from the
    accession for NCBI-style names (GCF_000006805.1_ASM680v1 vs GCF_000006805.1): the proteome is found there (found
    missing for the 3 H. salinarum controls of the integration run at 1530ea6)."""
    rng = random.Random(9)
    refs = ar.load_refs()
    gdir, acc = "GCF_000001.1_ASM1v1", "GCF_000001.1"
    outbase = tmp_path / "per_genome"
    (outbase / gdir / "protein").mkdir(parents=True)
    prot = background(rng, 80, "GCF_000001_1_ASM1v1")
    prot["GCF_000001_1_ASM1v1_rep"] = mutate(rng, first(refs, "C05")["seq"], 0.2)
    with open(outbase / gdir / "protein" / "protein.faa", "w") as fh:
        for k, s in prot.items():
            fh.write(f">{k} product\n{s}*\n")
    pd.DataFrame([{"genome": gdir, "accession": acc, "island_id": "GCF_000001_1_ASM1v1.1.X",
                   "gene_id": "GCF_000001_1_ASM1v1_rep", "gene_type": "CDS"}]).to_csv(
        tmp_path / "island_genes.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    p = subprocess.run([sys.executable, SCRIPT, "--island-genes", str(tmp_path / "island_genes.tsv"), "--outbase",
                        str(outbase), "--outdir", str(out), "--domain", "A"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    man = dict(pd.read_csv(out / "archrep_manifest.tsv", sep="\t", dtype=str, keep_default_na=False).values)
    assert man["n_genomes_searched"] == "1" and man["genomes_without_proteome"] == ""
    isl = pd.read_csv(out / "archrep_islands.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(isl["status"]) == ["searched"] and list(isl["credited_families"]) == ["C05"]
    assert ar.proteome_path(str(outbase), acc, [gdir]).endswith(gdir + "/protein/protein.faa")
    assert ar.proteome_path(str(outbase), acc, []) is None             # not under the accession


@pytest.mark.parametrize("domain", ["B", "M", "G"])
def test_bacterial_domains_are_not_applicable(tmp_path, domain):
    out = tmp_path / "out"
    p = subprocess.run([sys.executable, SCRIPT, "--island-genes", str(tmp_path / "missing.tsv"), "--outbase",
                        str(tmp_path), "--outdir", str(out), "--domain", domain], capture_output=True, text=True)
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr and "archaea" in p.stderr
    assert not out.exists()


def test_config_must_classify_every_family_with_a_known_class(tmp_path):
    src = os.path.join(ar.REFS_DIR, "screen_config.tsv")
    lines = open(src).read().splitlines(True)
    bad_class = tmp_path / "bad_class.tsv"
    bad_class.write_text("".join(ln.replace("C02\tplasmid_specific", "C02\tsometimes") for ln in lines))
    with pytest.raises(ValueError, match="sometimes"):
        ar.load_config(path=str(bad_class))
    no_cut = tmp_path / "no_cut.tsv"
    no_cut.write_text("".join(ln for ln in lines if not ln.startswith("paralog_identity\tC16")))
    with pytest.raises(ValueError, match="C16"):
        ar.load_config(path=str(no_cut))
    no_thr = tmp_path / "no_thr.tsv"
    no_thr.write_text("".join(ln for ln in lines if "\ttarget_cov\t" not in ln))
    with pytest.raises(ValueError, match="target_cov"):
        ar.load_config(path=str(no_thr))


# ================================================================================ calibration logic (tools/)
sys.path.insert(0, os.path.join(REPO, "tools"))
import archrep_calibrate as cal  # noqa: E402


def test_contig_labels_and_wilson_interval():
    assert cal.contig_class("Halobacterium sp. BOL4-2 chromosome, complete genome") == "chromosome"
    assert cal.contig_class("Methanocaldococcus jannaschii DSM 2661, complete genome") == "chromosome"
    assert cal.contig_class("Halobacterium sp. BOL4-2 plasmid pBOL4-2_105.9, complete sequence") == "plasmid"
    assert cal.contig_class("Haloferax sp. contig_12, whole genome shotgun sequence") == "unlabelled"
    lo, hi = cal.wilson(0, 50)
    assert lo == 0.0 and hi == pytest.approx(0.0713, abs=1e-4)


def test_selection_rule_prefers_detection_then_recall_then_background_then_strictness():
    base = dict(feasible=True, D_macro=0.5, R=0.8, B=0.02, evalue=1e-5, ref_cov=0.5, target_cov=0.3)
    rows = [dict(base, D_macro=0.60, feasible=False),                 # best detection but infeasible
            dict(base, D_macro=0.50, R=0.70),
            dict(base, D_macro=0.495, R=0.90, B=0.03),                # within tolerance, higher recall
            dict(base, D_macro=0.495, R=0.90, B=0.01, evalue=1e-3),   # same recall, lower background
            dict(base, D_macro=0.495, R=0.90, B=0.01, evalue=1e-10),  # same again, stricter E-value wins
            dict(base, D_macro=0.40, R=1.0)]                          # outside the tolerance
    assert cal.select_row(rows) is rows[4]
    with pytest.raises(ValueError):
        cal.select_row([dict(base, feasible=False)])


def _hit(ref, ref_len, t_len, bits, pvalue=1e-80, ident=0.5):
    n = ref_len
    return {"ref": ref, "bits": bits, "pvalue": pvalue,
            "domains": [[pvalue, 1, ref_len, 1, t_len, int(ident * n), n]]}


def test_calibration_identity_cutoff_and_plasmid_credit_on_a_constructed_case():
    refs = ar.load_refs()
    orc = first(refs, "C16", "ArchPlas")
    rep = first(refs, "C01")
    L = 400
    rec = lambda s, u, t, ref, ident=0.5: {"set": s, "unit": u, "target": t, "Z": 3000, "length": L,
                                           "hits": [_hit(ref["id"], ref["length"], L, 300.0, ident=ident)]}
    records = [rec("H", "h1", "h1_a", orc), rec("H", "h1", "h1_b", orc), rec("H", "h2", "h2_a", orc),
               rec("M", "m01", "m01_x", rep), rec("P", "ArchPlasT1", "ArchPlasT1_1", orc, ident=0.92),
               rec("P", "ArchPlasT2", "ArchPlasT2_1", rep)]
    o = f"ref::{orc['id']}"
    pairs = [[["H", "h1", "h1_a"], {o: (100.0, 0.5), "copy::h1_b": (400.0, 0.8)}],   # closer to the other copy
             [["H", "h1", "h1_b"], {o: (150.0, 0.5), "copy::h1_a": (120.0, 0.8)}],   # closer to the refs, id 0.5
             [["P", "ArchPlasT1", "ArchPlasT1_1"], {o: (600.0, 0.92), "copy::h1_a": (300.0, 0.6),
                                                    "copy::h1_b": (310.0, 0.6)}]]
    plas = {f"ArchPlasT{i}": {"host": "h1" if i == 1 else "h2", "class": "c__Test", "phylum": "p", "order": "o",
                              "genus": "g", "mge_class": "plasmid", "host_source": "x", "n_proteins": 1}
            for i in range(1, 6)}
    meta = {"H_units": ["h1", "h2"], "M_units": [f"m{i:02d}" for i in range(1, 31)], "E_units": [],
            "plasmids": plas}
    data = cal.Data(records, pairs, meta)
    row, d = cal.evaluate(data, (1e-5, 0.5, 0.3), detail=True)
    assert d["classes"]["C16"] == "paralog_prone" and d["classes"]["C01"] == "plasmid_specific"   # 1/30 = 3.3%
    # identity 0.5 copies: at the 0.5 cutoff one of two is credited (50%), from 0.6 none
    assert d["rate"]["C16"][0.5] == (2, 1) and d["rate"]["C16"][0.6] == (2, 0)
    assert d["tau_pooled"] == 0.6 and d["tau"]["C16"] == 0.6          # < N_MIN_NULL copies: the pooled cutoff
    assert row["feasible"] and row["null_tested"] == 2 and row["null_credited"] == 0
    assert row["paralog_identity"] == "C08:0.6;C16:0.6"              # C08 (no tested copies) takes the pooled cutoff
    assert d["det"] == {"ArchPlasT1": 1, "ArchPlasT2": 1, "ArchPlasT3": 0, "ArchPlasT4": 0, "ArchPlasT5": 0}
    assert row["D_macro"] == 0.4 and row["B"] == round(1 / 32, 4)
    assert d["states"]["credited extra copy"] == 1
