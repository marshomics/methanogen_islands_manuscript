"""collect_islands.py: genome universe and status (CC-14), replicon rows (CC-13), support column (CC-11),
feature counts (CC-15), site/sequence helpers (CC-16), identifiers (contract section 1)."""
import os

import pytest

from agg_helpers import (JUNE, collect, done_log, gff_line, isles_line, load_module, make_genome, rand_seq,
                         read_table, run_script)


def _list(path, gids):
    with open(path, "w") as fh:
        fh.write("".join("/data/inputs/%s.fna\n" % g for g in gids))
    return path


# ------------------------------------------------------------------ CC-14: genome universe = input list
def test_genome_table_has_one_row_per_listed_genome(tmp_path):
    """CC-14: the genome table has exactly the genomes of --genome-list, in list order; a stale directory left
    by an earlier run is not aggregated (and is warned about); a listed genome without a directory is not_run."""
    ob = tmp_path / "per_genome"
    seq = rand_seq(20000, 1)
    for g in ("GA", "GB", "STALE"):
        make_genome(str(ob), g, contigs={g + "_c1": seq}, isles=[isles_line(g + "_c1", 5001, 15000, "NoNick.10.CMD")],
                    log=done_log(g))
    gl = _list(str(tmp_path / "genomes.list"), ["GB", "GA", "GD"])
    p, out = collect(str(ob), str(tmp_path), genome_list=gl)
    s = read_table(out["summary"])
    assert list(s["genome"]) == ["GB", "GA", "GD"]
    assert dict(zip(s["genome"], s["status"])) == {"GB": "ok", "GA": "ok", "GD": "not_run"}
    assert "STALE" not in set(read_table(out["table"])["genome"])
    assert "STALE" in p.stderr
    assert open(out["missing"]).read().split() == ["GD"]


def test_genome_list_is_found_next_to_outbase(tmp_path):
    """CC-14: without --genome-list the pipeline's logs/genomes.list next to <outdir>/per_genome is used, so
    the June layout aggregates the 73 listed genomes, not the directories on disk."""
    _, out = collect(os.path.join(JUNE, "per_genome"), str(tmp_path))
    s = read_table(out["summary"])
    listed = [os.path.basename(l.strip()).rsplit(".", 1)[0] for l in open(os.path.join(JUNE, "logs", "genomes.list")) if l.strip()]
    assert list(s["genome"]) == listed and len(s) == 73


def test_marker_status_mapping(tmp_path):
    """CC-14 (contract 2.1/2.2): status.tsv decides completion: outcome ok with islands -> ok, outcome no_islands
    with a header-only islesFinal.gff -> no_islands (n_islands 0), outcome failed or non-zero exit codes ->
    failed, a marker whose n_islands disagrees with islesFinal.gff -> failed, no marker and no log -> not_run.
    status_source and the rc columns are recorded."""
    ob = tmp_path / "pg"
    seq = rand_seq(20000, 2)
    one = [isles_line("G1_c1", 5001, 15000, "G1.10.CMD", gnmok="G1")]
    make_genome(str(ob), "G1", contigs={"G1_c1": seq}, isles=one, marker={"tiger_mode": "cross"})
    make_genome(str(ob), "G2", contigs={"G2_c1": seq}, isles=[], marker={"outcome": "no_islands", "n_islands": "0"})
    make_genome(str(ob), "G3", contigs={"G3_c1": seq}, isles=[], marker={"outcome": "failed", "rc_tiger": "2"})
    make_genome(str(ob), "G4", contigs={"G4_c1": seq}, isles=one, marker={"n_islands": "3"})
    make_genome(str(ob), "G5", contigs={"G5_c1": seq})
    make_genome(str(ob), "G6", contigs={"G6_c1": seq}, isles=one, marker={"rc_islander": "1", "outcome": "ok"})
    gl = _list(str(tmp_path / "gl"), ["G1", "G2", "G3", "G4", "G5", "G6"])
    _, out = collect(str(ob), str(tmp_path), genome_list=gl)
    s = read_table(out["summary"]).set_index("genome")
    assert s.loc["G1", "status"] == "ok" and s.loc["G1", "n_islands"] == "1" and s.loc["G1", "tiger_mode"] == "cross"
    assert s.loc["G2", "status"] == "no_islands" and s.loc["G2", "n_islands"] == "0"
    assert s.loc["G3", "status"] == "failed" and s.loc["G3", "rc_tiger"] == "2"
    assert s.loc["G4", "status"] == "failed" and "n_islands=3" in s.loc["G4", "status_reason"]
    assert s.loc["G5", "status"] == "not_run" and s.loc["G5", "status_source"] == "none"
    assert s.loc["G6", "status"] == "failed"
    assert set(s.loc[["G1", "G2", "G3", "G4", "G6"], "status_source"]) == {"marker"}
    calls = read_table(out["table"])
    assert set(calls["genome"]) == {"G1"}          # failed genomes contribute no islands


def test_runlog_fallback_june_zero_island_genome(tmp_path):
    """CC-14 (L01 consumer side): the June genome G0010_i1 has no status.tsv and no islesFinal.gff, but its run.log
    ends 'rc islander=0 tiger=0 resolve=0 typing=0' after 'no islands from either caller'; it is a completed
    genome with zero islands (status no_islands, status_source run.log, tiger_mode intact), not
    MISSING_islesFinal, and it is not on the resubmit list."""
    _, out = collect(os.path.join(JUNE, "per_genome"), str(tmp_path))
    s = read_table(out["summary"]).set_index("genome")
    r = s.loc["G0010_i1"]
    assert r["status"] == "no_islands"
    assert (r["status_source"], r["tiger_mode"], r["n_islands"]) == ("run.log", "intact", "0")
    assert r["genome_length_bp"] == "1859729" and r["n_contigs"] == "1" and r["n50_bp"] == "1859729"
    assert "G0010_i1" not in open(out["missing"]).read().split()
    assert (s["status"] == "not_run").sum() == 72          # the other June genomes are not bundled


@pytest.mark.parametrize("log,expect", [
    ("=== G9  start Fri ===\n--- islander ---\n", "not_run"),                          # interrupted run
    ("[G9] ERROR: no reference DB resolved for G9\n", "failed"),                          # driver error line
    (done_log("G9", rc=(0, 1, 0, 0)), "failed"),                                         # tool exit code
    (done_log("G9"), "failed"),                                                          # rc 0 but no output
    (done_log("G9", extra="Command 'tater' failed with error message x\nNOTE: no islands from either caller\n"),
     "failed"),                                                                          # islander exit-0 failure
    (done_log("G9", extra="NOTE: no islands from either caller (empty)\n"), "no_islands"),
])
def test_runlog_fallback_never_guesses_completion(tmp_path, log, expect):
    """CC-14: without status.tsv, no_islands is inferred only from a run.log 'done' line with all exit codes 0
    and the 'no islands from either caller' note; interrupted runs are not_run, error lines, non-zero exit codes,
    Islander's exit-0 'failed with error message' and a missing islesFinal.gff are failed."""
    ob = tmp_path / "pg"
    make_genome(str(ob), "G9", contigs={"G9_c1": rand_seq(5000, 3)}, log=log)
    _, out = collect(str(ob), str(tmp_path), genome_list=_list(str(tmp_path / "gl"), ["G9"]))
    r = read_table(out["summary"]).iloc[0]
    assert r["status"] == expect, (r["status"], r.get("status_reason"))
    assert r["status_source"] == "run.log"


def test_genome_table_assembly_columns_and_load_genome_table(tmp_path):
    """CC-14 (contract 2.2): the genome table carries n_contigs, n50_bp and tiger_mode, and is readable with
    mi_common.io.load_genome_table / analysed_genomes (ok + no_islands, zeros included)."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
    from mi_common import io as mio
    ob = tmp_path / "pg"
    contigs = {"GX_c1": rand_seq(5000, 4), "GX_c2": rand_seq(3000, 5), "GX_c3": rand_seq(2000, 6)}
    make_genome(str(ob), "GX", contigs=contigs, isles=[], marker={"outcome": "no_islands", "n_islands": "0",
                                                                    "tiger_mode": "circleOrigin"})
    make_genome(str(ob), "GY", contigs={"GY_c1": rand_seq(20000, 7)},
                isles=[isles_line("GY_c1", 5001, 15000, "GY.10.K", gnmok="GY")], marker={})
    _, out = collect(str(ob), str(tmp_path), genome_list=_list(str(tmp_path / "gl"), ["GX", "GY"]))
    s = read_table(out["summary"]).set_index("genome")
    assert (s.loc["GX", "n_contigs"], s.loc["GX", "n50_bp"], s.loc["GX", "tiger_mode"]) == ("3", "5000", "circleOrigin")
    gt = mio.load_genome_table(out["summary"])
    uni = mio.analysed_genomes(gt)
    assert sorted(uni["accession"]) == ["GX", "GY"] and dict(zip(uni["accession"], uni["n_islands"])) == {"GX": 0, "GY": 1}


# ------------------------------------------------------------------ real June genomes
def _june_run(june_pergenome, tmp_path):
    gl = _list(str(tmp_path / "gl"), ["G0010_i1", "G0038_i2", "G0055_i1", "G0075_i4"])
    return collect(june_pergenome, str(tmp_path), genome_list=gl)


def test_june_islands_reproduced(june_pergenome, tmp_path):
    """CC-14, CC-13: on four real June genomes the island rows reproduce the June island_calls.tsv in every shared
    column (coordinates, lengths, scores, n_cds, ...), and the cargo rows reproduce island_genes.tsv coordinates;
    only the intended columns change."""
    _, out = _june_run(june_pergenome, tmp_path)
    jc = read_table(os.path.join(JUNE, "results", "island_calls.tsv"))
    nc = read_table(out["table"])
    jc = jc[jc["genome"].isin(set(nc["genome"]))]
    m = jc.merge(nc, left_on=["accession", "island_id"], right_on=["accession", "tiger_island_id"], suffixes=("_j", "_n"))
    assert len(m) == len(jc) == len(nc) == 4
    changed = {"island_id", "n_transposase", "n_hypothetical", "functional_tags", "accession"}
    for c in jc.columns:
        if c in nc.columns and c not in changed:
            assert (m[c + "_j"] == m[c + "_n"]).all(), c
    assert (m["pct_support"] == m["supp_pct_of_genome_max"]).all()
    jg = read_table(os.path.join(JUNE, "results", "island_genes.tsv"))
    ng = read_table(out["genes"])
    jg = jg[jg["genome"].isin(set(ng["genome"]))]
    k = ["accession", "replicon", "gene_id", "gene_start", "gene_end", "gene_type", "product"]
    assert sorted(map(tuple, jg[k].values)) == sorted(map(tuple, ng[k].values))


def test_replicon_rows_for_reject_only_and_zero_island_genomes(june_pergenome, tmp_path):
    """CC-13: genome.fa is read once per genome before the island loop, so G0075_i4 (its only island is a Reject;
    June gc_pct blank) gets its replicon GC, and G0010_i1 (no islesFinal.gff; June: no replicon row) gets a
    replicon row with length and GC. Both are no_islands genomes."""
    _, out = _june_run(june_pergenome, tmp_path)
    r = read_table(out["replicons"]).set_index("replicon")
    assert r.loc["G0075_i4_c1", "gc_pct"] not in ("", None) and float(r.loc["G0075_i4_c1", "gc_pct"]) == pytest.approx(30.21, abs=0.01)
    assert r.loc["G0075_i4_c1", "n_islands"] == "0" and r.loc["G0075_i4_c1", "n_rejected"] == "1"
    assert r.loc["G0010_i1_c1", "replicon_length_bp"] == "1859729" and float(r.loc["G0010_i1_c1", "gc_pct"]) > 25
    s = read_table(out["summary"]).set_index("genome")
    assert s.loc["G0075_i4", "status"] == "no_islands" and s.loc["G0010_i1", "status"] == "no_islands"


def test_island_uid_fasta_headers_and_pipe_free_ids(june_pergenome, tmp_path):
    """Contract 1 (CC-16 helpers): every island row has island_uid = accession__island_id; island_id has TIGER's
    '|' replaced by '_' (TIGER's own idok form) with the original in tiger_island_id; the site keeps the TIGER
    target; FASTA headers are the island_uid and the sequences have length_bp."""
    _, out = _june_run(june_pergenome, tmp_path)
    c = read_table(out["table"]).set_index("tiger_island_id")
    r = c.loc["NoNick.56.HYP|DUF11"]
    assert (r["island_id"], r["island_uid"], r["site"]) == ("NoNick.56.HYP_DUF11", "G0038_i2__NoNick.56.HYP_DUF11", "HYP|DUF11")
    assert not c["island_id"].str.contains("|", regex=False).any()
    heads, lens, cur = [], {}, None
    for line in open(out["fasta"]):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            heads.append(cur)
            lens[cur] = 0
        else:
            lens[cur] += len(line.strip())
    assert sorted(heads) == sorted(c["island_uid"])
    assert all(lens[u] == int(L) for u, L in zip(c["island_uid"], c["length_bp"]))


def test_support_column_renamed(june_pergenome, tmp_path):
    """CC-11: islesFinal column 8 (100*supp / best supp of the same genome) is exported as supp_pct_of_genome_max,
    not 'pct_support'; raw supp is kept."""
    _, out = _june_run(june_pergenome, tmp_path)
    c = read_table(out["table"])
    assert "pct_support" not in c.columns and "supp_pct_of_genome_max" in c.columns and "supp" in c.columns
    best = c.groupby("genome")["supp_pct_of_genome_max"].apply(lambda s: max(float(x) for x in s))
    assert (best == 100.0).all()          # by construction: why it is not a support measure


# ------------------------------------------------------------------ CC-15: feature counts
def test_rna_counts_and_reject_tallies(tmp_path):
    """CC-15: n_trna_genes counts tRNA/tmRNA only (rRNA in n_rrna_genes), n_genes counts CDS + RNA genes but not
    repeat regions, the hypothetical count is over CDS; with --include-rejects a rejected island adds neither bp
    nor a count to the per-replicon tallies (consistent with n_islands)."""
    ob = tmp_path / "pg"
    seq = rand_seq(60000, 8)
    isles = [isles_line("GR_c1", 5001, 15000, "GR.10.K", gnmok="GR"),
             isles_line("GR_c1", 30001, 40000, "GR.10.CMD", gnmok="GR", typeok="Reject")]
    gff = [gff_line("GR_c1", 5101, 6000, "g1"), gff_line("GR_c1", 6101, 6180, "t1", ftype="tRNA", product="tRNA-Ser"),
           gff_line("GR_c1", 7001, 8500, "r1", ftype="rRNA", product="16S ribosomal RNA"),
           gff_line("GR_c1", 9001, 9300, "c1", ftype="repeat_region", product="CRISPR"),
           gff_line("GR_c1", 10001, 11000, "g2", product="Ribokinase", pfams=["PfkB"])]
    make_genome(str(ob), "GR", contigs={"GR_c1": seq}, isles=isles, gff=gff, marker={"n_islands": "2"})
    _, out = collect(str(ob), str(tmp_path), "--include-rejects", genome_list=_list(str(tmp_path / "gl"), ["GR"]))
    c = read_table(out["table"]).set_index("island_id")
    r = c.loc["GR.10.K"]
    assert r["n_trna_genes"] == "1"                       # baseline: 2 (the rRNA was counted as a tRNA)
    assert (r["n_rrna_genes"], r["n_cds"], r["n_genes"], r["n_hypothetical"]) == ("1", "2", "4", "1")
    rep = read_table(out["replicons"]).iloc[0]
    assert (rep["n_islands"], rep["island_bp"], rep["n_rejected"]) == ("1", "10000", "1")


# ------------------------------------------------------------------ CC-16: helpers
@pytest.mark.parametrize("site,expect", [("O", "tRNA/tmRNA"), ("?", "tRNA/tmRNA"), ("Kq", "tRNA/tmRNA"), ("Z", "tRNA/tmRNA"),
                                         ("A,B", "tRNA/tmRNA"), ("K,HYP", "mixed"), ("HYP|DUF11", "protein/other"),
                                         ("", "NA")])
def test_site_class_codes(site, expect):
    """CC-16: resolve3's aalookup emits O (Pyl) and ? (undetermined) and joins multi-target contexts with ','."""
    ci = load_module("collect_islands")
    assert ci.site_class(site) == expect


def test_revcomp_full_iupac():
    """CC-16: the reverse complement maps every IUPAC code (R<->Y, K<->M, B<->V, D<->H; S, W, N unchanged)."""
    ci = load_module("collect_islands")
    assert ci.revcomp("ACGTRYKMSWBDHVN") == "NBDHVWSKMRYACGT"
    assert ci.revcomp("acgtrykmswbdhvn") == "nbdhvwskmryacgt"


def test_site_parse_does_not_depend_on_nickname_shape():
    """CC-16: the target is taken after the nickname located with gnmok/idok, so an all-digit or dotted nickname
    is not mistaken for the length field."""
    ci = load_module("collect_islands")
    assert ci.parse_site("2104.7.K", idok="7.K", gnmok="2104") == "K"
    assert ci.parse_site("G0010_i1.57.HYP|DUF11", idok="57.HYP_DUF11", gnmok="") == "HYP|DUF11"
    assert ci.parse_site("NoNick.10.CMD") == "CMD"


def test_reference_db_level_reaches_calls_and_genome_table(tmp_path):
    """CC-24: the reference DB each genome was called against (per_genome/<gid>/reference_db.tsv: db_source,
    db_level, db_taxon, n_ref_genomes) is copied into the genome table and into every island call (ref_db_* columns),
    so calls from genus-level or sparse references can be flagged; 'NA' when the file is absent (older runs)."""
    ob = tmp_path / "pg"
    seq = rand_seq(20000, 4)
    one = lambda g: [isles_line(g + "_c1", 5001, 15000, g + ".10.CMD", gnmok=g)]
    make_genome(str(ob), "G1", contigs={"G1_c1": seq}, isles=one("G1"), marker={})
    make_genome(str(ob), "G2", contigs={"G2_c1": seq}, isles=one("G2"), marker={})
    make_genome(str(ob), "G3", contigs={"G3_c1": seq}, isles=one("G3"), marker={})
    for g, kv in (("G1", {"db_source": "combined", "db_level": "all_inputs", "db_taxon": "all", "n_ref_genomes": "72"}),
                  ("G2", {"db_source": "per_taxon", "db_level": "genus", "db_taxon": "g__Methanocatella",
                          "n_ref_genomes": "3"})):
        (ob / g / "reference_db.tsv").write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in kv.items()) +
                                                 "db_prefix\t/x/db\nquery_in_db\tno\n")
    gl = _list(str(tmp_path / "gl"), ["G1", "G2", "G3"])
    _, out = collect(str(ob), str(tmp_path), genome_list=gl)
    s = read_table(out["summary"]).set_index("genome")
    c = read_table(out["table"]).set_index("genome")
    cols = ["ref_db_source", "ref_db_level", "ref_db_taxon", "ref_n_genomes"]
    assert list(s.loc["G1", cols]) == ["combined", "all_inputs", "all", "72"]
    assert list(s.loc["G2", cols]) == ["per_taxon", "genus", "g__Methanocatella", "3"]
    assert list(s.loc["G3", cols]) == ["NA"] * 4
    for g in ("G1", "G2", "G3"):
        assert list(c.loc[g, cols]) == list(s.loc[g, cols])   # every call carries its genome's reference DB


def test_inferred_islands_have_their_own_caller_column(tmp_path):
    """Integration finding (October 2026 methanogen run, TIGER -cross on draft assemblies): resolve3.pl labels an
    island it infers across a contig break with source 'Inferred'; the genome table counted it in n_islands but in
    none of the caller columns (n_tiger_only + n_islander_only + n_both = 82 of 84 islands). It now has n_inferred,
    and an island of an unknown source class is reported instead of vanishing from the caller columns."""
    ob = tmp_path / "pg"
    seq = rand_seq(60000, 9)
    isles = [isles_line("GI_c1", 5001, 15000, "GI.1.K", gnmok="GI"),
             isles_line("GI_c1", 20001, 30000, "GI.2.CMD", gnmok="GI", source="Inferred",
                        coord="GI_c1/20001-25000+GI_c2/1-5000"),
             isles_line("GI_c1", 40001, 50000, "GI.3.HYP", gnmok="GI", source="SomethingNew")]
    make_genome(str(ob), "GI", contigs={"GI_c1": seq, "GI_c2": rand_seq(8000, 10)}, isles=isles,
                marker={"n_islands": "3"})
    p, out = collect(str(ob), str(tmp_path), genome_list=_list(str(tmp_path / "gl"), ["GI"]))
    g = read_table(out["summary"]).iloc[0]
    assert (g["n_islands"], g["n_tiger_only"], g["n_inferred"], g["n_islander_only"], g["n_both"]) == \
        ("3", "1", "1", "0", "0")
    assert "1 island(s) with source class SomethingNew are in n_islands but in no caller column" in p.stderr
