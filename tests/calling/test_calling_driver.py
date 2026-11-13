"""run_pipeline.sh: step ledger and exit status, failed.list, preflight, reference DB, option wiring.

The driver runs from a temporary copy of the repository in which every downstream script is a stub that records
its arguments (tests/calling/stubs/scripts), with the TIGER and BLAST stubs, so these tests check the driver
against the contract rather than against the other leaves' scripts. In baseline mode (MI_CALLING_BASELINE=1)
the base commit's run_pipeline.sh, run_one_genome.sh and setup.sh are copied instead.
"""
import os
import shutil

import pytest

from calling_helpers import (STUBS, base_env, calls, gff_rows, make_repo_copy, make_tigerbin, make_toolbin,
                             opt_value, read_kv, read_tsv, run, seq, write_fasta, THREAD_CAPS, env_seen,
                             export_precedes_python)


class Pipe:
    def __init__(self, tmp, omit_tools=()):
        self.tmp = str(tmp)
        self.repo = make_repo_copy(self.tmp)
        self.toolbin = make_toolbin(self.tmp, omit=omit_tools)
        self.tigerbin = make_tigerbin(self.tmp)
        self.indir = os.path.join(self.tmp, "in")
        self.out = os.path.join(self.tmp, "out")
        os.makedirs(self.indir, exist_ok=True)
        self.env = base_env(self.tmp, self.toolbin)

    def genome(self, gid, contigs=1, final_newline=True, names=None, ext=".fna", seed=0):
        names = names or ["c%d" % (i + 1) for i in range(contigs)]
        recs = [(n, seq(20000, seed + i)) for i, n in enumerate(names)]
        return write_fasta(os.path.join(self.indir, gid + ext), recs, final_newline=final_newline)

    def table(self, name, header, rows):
        p = os.path.join(self.tmp, name)
        with open(p, "w") as fh:
            fh.write("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
        return p

    def run(self, *opts, cwd=None, io=None, **env):
        e = dict(self.env)
        e.update({k: str(v) for k, v in env.items()})
        i, o = io or (self.indir, self.out)
        cmd = ["bash", os.path.join(self.repo, "run_pipeline.sh"), "-i", i, "-o", o, "--tiger-bin", self.tigerbin]
        return run(cmd + list(opts), e, cwd=cwd or self.tmp, timeout=600)

    def steps(self):
        return {r["step"]: r for r in read_tsv(os.path.join(self.out, "logs", "steps.tsv"))}

    def calls(self, name=None):
        return calls(self.env, name)

    def status(self, gid):
        return read_kv(os.path.join(self.out, "per_genome", gid, "status.tsv"))


@pytest.fixture
def pipe(tmp_path):
    p = Pipe(tmp_path)
    for i in (1, 2):
        p.genome("G000%d_i1" % i, seed=10 * i)
    return p


def meta(pipe):
    return pipe.table("meta.tsv", ["accession", "species", "location"],
                      [("G0001_i1", "smithii", "Gabon"), ("G0002_i1", "intestini", "Germany")])


def test_step_ledger_records_failures_and_skips(pipe):
    """CC-01, EA-23: every step's outcome goes to logs/steps.tsv (OK / FAILED / SKIPPED with the reason) and the
    summary; a failed requested step makes the run exit 1 instead of printing 'pipeline complete'."""
    r = pipe.run("--reblast", "--cluster-islands", "--compare", meta(pipe), "--rda", "--no-plots",
                 STUB_RC_cluster_islands=1)
    assert r.returncode == 1, r.stdout[-2000:] + r.stderr[-2000:]
    st = pipe.steps()
    for ok in ("preflight", "refdb", "calling", "collect", "reblast", "compare", "adaptive_cargo"):
        assert st[ok]["status"] == "OK", (ok, st[ok])
    assert st["cluster"]["status"] == "FAILED" and "logs/steps/cluster.log" in st["cluster"]["reason"]
    assert st["family_occupancy"]["status"] == "SKIPPED" and "input missing" in st["family_occupancy"]["reason"]
    assert st["rda"]["status"] == "SKIPPED" and "family matrix" in st["rda"]["reason"]
    assert "step summary" in r.stdout and "RESULT: FAILED" in r.stderr
    assert "pipeline complete" not in r.stdout


def test_not_applicable_steps_and_zero_islands(pipe):
    """CC-01, L01: a step exiting 3 is NOT_APPLICABLE with its reason; with no island in any genome the island
    steps are NOT_APPLICABLE (not failed, not silently skipped); neither fails the run."""
    r = pipe.run("--reblast", "--no-plots", STUB_TIGER_ROWS=0)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["calling"]["status"] == "OK" and "2 without islands" in st["calling"]["reason"]
    assert st["collect"]["status"] == "OK"
    assert st["reblast"]["status"] == "NOT_APPLICABLE" and "no islands" in st["reblast"]["reason"]
    assert all(pipe.status(g)["outcome"] == "no_islands" for g in ("G0001_i1", "G0002_i1"))
    r = pipe.run("--compare", meta(pipe), "--no-plots", STUB_RC_compare_groups=3)
    assert r.returncode == 0, r.stderr[-1500:]
    st = pipe.steps()
    assert st["compare"]["status"] == "NOT_APPLICABLE" and "nothing to test" in st["compare"]["reason"]


def test_failed_list_is_reset_each_run(pipe):
    """CC-00: logs/failed.list lists this run's failed genomes only; a genome fixed on a re-run disappears from it,
    finished genomes are skipped and the failed one is re-run."""
    r = pipe.run("--no-plots", STUB_FAIL_ISLANDER="G0002_i1")
    assert r.returncode == 1
    failed = read_tsv(os.path.join(pipe.out, "logs", "failed.list"))
    assert [f["gid"] for f in failed] == ["G0002_i1"] and failed[0]["log"].endswith("G0002_i1/run.log")
    assert pipe.steps()["calling"]["status"] == "FAILED"
    r = pipe.run("--no-plots")
    assert r.returncode == 0, r.stderr[-1500:]
    assert read_tsv(os.path.join(pipe.out, "logs", "failed.list")) == []
    assert open(os.path.join(pipe.out, "logs", "failed.list")).read().startswith("gid\tinput\toutcome\tlog")
    isl = [os.path.basename(os.path.dirname(c["cwd"])) for c in pipe.calls("islander.pl")]
    assert isl.count("G0001_i1") == 1 and isl.count("G0002_i1") == 2


def test_use_called_genomes_runs_the_downstream_steps_without_calling(pipe):
    """Patch 24: --use-called-genomes takes per_genome as it is. With parameters that would make the runner recompute
    every genome (another resolve logic), no genome is called again and no params.tsv changes; refdb is SKIPPED,
    calling is recorded from the done markers and collect runs. A genome without a finished call fails the calling
    step and is listed in logs/failed.list, still without being called. Without the option the changed parameter
    re-runs the genomes."""
    r = pipe.run("--no-plots")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    n_isl, n_collect = len(pipe.calls("islander.pl")), len(pipe.calls("collect_islands.py"))
    par = lambda g: open(os.path.join(pipe.out, "per_genome", g, "params.tsv")).read()
    before = {g: par(g) for g in ("G0001_i1", "G0002_i1")}
    r = pipe.run("--no-plots", "--resolve-logic", "strict", "--use-called-genomes")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["refdb"]["status"] == "SKIPPED" and "--use-called-genomes" in st["refdb"]["reason"]
    assert st["calling"]["status"] == "OK" and "none called or recomputed" in st["calling"]["reason"]
    assert st["calling"]["reason"].startswith("2 with islands, 0 without islands, 0 without a finished call")
    assert st["collect"]["status"] == "OK" and len(pipe.calls("collect_islands.py")) == n_collect + 1
    assert len(pipe.calls("islander.pl")) == n_isl and {g: par(g) for g in before} == before
    pipe.genome("G0003_i1", seed=30)
    r = pipe.run("--no-plots", "--use-called-genomes")
    assert r.returncode == 1
    st = pipe.steps()
    assert st["calling"]["status"] == "FAILED" and "1 without a finished call" in st["calling"]["reason"]
    failed = read_tsv(os.path.join(pipe.out, "logs", "failed.list"))
    assert [f["gid"] for f in failed] == ["G0003_i1"] and "not called" in failed[0]["outcome"]
    assert st["collect"]["status"] == "OK" and len(pipe.calls("islander.pl")) == n_isl
    assert not os.path.exists(os.path.join(pipe.out, "per_genome", "G0003_i1"))
    os.remove(os.path.join(pipe.indir, "G0003_i1.fna"))
    r = pipe.run("--no-plots", "--resolve-logic", "strict")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert len(pipe.calls("islander.pl")) == n_isl + 2 and pipe.steps()["refdb"]["status"] == "OK"


def gtdb_meta(pipe, gids):
    rows = [("RS_" + g if g.startswith("GC") else g,
             "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;"
             "g__Methanobrevibacter;s__Methanobrevibacter %s" % ("smithii" if i % 2 == 0 else "intestini"), "f")
            for i, g in enumerate(gids)]
    return pipe.table("gtdb.tsv", ["accession", "gtdb_taxonomy", "gtdb_representative"], rows)


def test_m_is_a_deprecated_alias_of_ref_meta(tmp_path):
    """L09, CC-24: -m keeps working as the reference-DB metadata (--ref-meta) with a deprecation warning; the
    per-genome reference_db.tsv records the DB source, level and reference count (CC-24: genus level and 3
    references, the query excluded, for a genus of 4 genomes). -m no longer feeds --extra-analyses: without
    --gtdb-meta no extra analysis gets the -m table, and the marker-sensitivity survey (the one that needs GTDB
    metadata) is skipped with that reason."""
    pipe = Pipe(tmp_path)
    gids = ["G0001_i1", "G0002_i1", "G0003_i1", "G0004_i1"]
    for i, g in enumerate(gids):
        pipe.genome(g, seed=7 * i)
    m = gtdb_meta(pipe, gids)
    r = pipe.run("-m", m, "--no-plots")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "-m is deprecated" in r.stderr and "--ref-meta" in r.stderr
    assert pipe.steps()["refdb"]["status"] == "OK"
    ref = read_kv(os.path.join(pipe.out, "per_genome", "G0001_i1", "reference_db.tsv"))
    assert ref["db_source"] == "per_taxon" and ref["db_level"] == "genus" and ref["n_ref_genomes"] == "3"
    r = pipe.run("-m", m, "--classify-mge", "--extra-analyses", "--no-plots")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["marker_sensitivity"]["status"] == "SKIPPED" and "--gtdb-meta" in st["marker_sensitivity"]["reason"]
    assert st["genome_ecology"]["status"] == "OK" and st["mge_cooccurrence"]["status"] == "OK"
    for name in ("island_genome_ecology.py", "island_mge_cooccurrence.py"):
        assert m not in pipe.calls(name)[-1]["args"]


def test_extra_analyses_get_design_metadata_and_status(pipe):
    """EA-24, EA-23, EA-25: the extra analyses get the --compare design as --design, the grouping factors, the genome
    table and domain; --gtdb-meta reaches only the two analyses that use GTDB metadata (marker sensitivity, genome
    ecology); each one's outcome is a step (FAILED, NOT_APPLICABLE ...), and the closing note names the real
    missing input (besthits_with_confidence.tsv), not a script that does not exist."""
    g = gtdb_meta(pipe, ["G0001_i1", "G0002_i1"])
    c = meta(pipe)
    r = pipe.run("--classify-mge", "--extra-analyses", "--gtdb-meta", g, "--compare", c, "--no-plots",
                 STUB_RC_island_genome_ecology=1, STUB_RC_island_mge_cooccurrence=3)
    assert r.returncode == 1, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["mge_screen"]["status"] == "OK" and st["classify_mge"]["status"] == "OK"
    assert st["marker_sensitivity"]["status"] == "OK"
    assert st["genome_ecology"]["status"] == "FAILED"
    assert st["mge_cooccurrence"]["status"] == "NOT_APPLICABLE"
    for name in ("island_marker_sensitivity.py", "island_genome_ecology.py", "island_mge_cooccurrence.py"):
        a = pipe.calls(name)[0]["args"]
        assert opt_value(a, "--design") == c and opt_value(a, "--group-cols") == "species,location", (name, a)
        assert opt_value(a, "--genome-table").endswith("results/island_summary_per_genome.tsv")
        assert opt_value(a, "--domain") == "A" and "--legacy-island-ids" not in a
    assert opt_value(pipe.calls("island_marker_sensitivity.py")[0]["args"], "--meta") == g
    assert opt_value(pipe.calls("island_genome_ecology.py")[0]["args"], "--meta") == g
    assert "--meta" not in pipe.calls("island_mge_cooccurrence.py")[0]["args"]
    assert "--tree" not in pipe.calls("island_marker_sensitivity.py")[0]["args"]
    assert "besthits_with_confidence.tsv" in r.stdout
    assert "compare_islands_to_known_plasmids" not in r.stdout + r.stderr


def test_preflight_refuses_missing_perl_module(pipe):
    """L12: the preflight stops the run when IPC::Run3 (rfind.pl, rfam.pl) cannot be loaded, naming the module,
    before any genome is processed; upstream started and every tater.pl failed inside Islander."""
    env = {"PERL5LIB": os.pathsep.join([os.path.join(STUBS, "perl_hide"), os.path.join(STUBS, "perl5")])}
    r = pipe.run("--no-plots", **env)
    assert r.returncode == 1
    st = pipe.steps()
    assert st["preflight"]["status"] == "FAILED" and "IPC::Run3" in st["preflight"]["reason"]
    assert "calling" not in st
    assert not pipe.calls("islander.pl")
    v = {r_["component"]: r_ for r_ in read_tsv(os.path.join(pipe.out, "logs", "versions.tsv"))}
    assert v["perl:IPC::Run3"]["version"] == "MISSING"


@pytest.mark.parametrize("tool", ["pfscan", "cmscan", "hmmsearch", "blastdb_aliastool", "TIGER/bin/aragorn1.2.40"])
def test_preflight_refuses_missing_tools(tmp_path, tool):
    """L12: tools whose absence used to fail silently inside TIGER (pfscan, cmscan, hmmsearch, the bundled ARAGORN
    TIGER calls by path) and the leave-one-out tool are checked before any genome runs."""
    pipe = Pipe(tmp_path, omit_tools=() if tool.startswith("TIGER/") else (tool,))
    pipe.genome("G0001_i1")
    if tool.startswith("TIGER/"):
        os.remove(os.path.join(pipe.tigerbin, os.path.basename(tool)))
    r = pipe.run("--no-plots")
    assert r.returncode == 1
    assert tool in pipe.steps()["preflight"]["reason"]
    assert not pipe.calls("islander.pl")


def test_versions_are_recorded(pipe):
    """CC-03, L12: every run writes logs/versions.tsv with the tools on PATH, the binaries TIGER calls by path,
    the Perl modules, the pinned TIGER upstream commit, the tree state, checksums of the TIGER entry points and
    the pipeline commit."""
    r = pipe.run("--no-plots")
    assert r.returncode == 0, r.stderr[-1500:]
    v = {row["component"]: row for row in read_tsv(os.path.join(pipe.out, "logs", "versions.tsv"))}
    for comp in ("perl", "python3", "prokka", "tRNAscan-SE", "cmscan", "cmsearch", "barrnap", "hmmsearch", "pfscan",
                 "bedtools", "intersectBed", "blastn", "makeblastdb", "blastdbcmd", "blastdb_aliastool",
                 "TIGER/bin/hmmsearch", "TIGER/bin/aragorn1.1", "TIGER/bin/aragorn1.2.40", "perl:IPC::Run3",
                 "perl:List::MoreUtils", "TIGER", "TIGER_upstream", "TIGER_db", "TIGER/bin/resolve3.pl",
                 "TIGER/bin/typing.pl", "pipeline"):
        assert comp in v, comp
    assert v["TIGER_upstream"]["version"] == "566651ba6154468da4eff53514c570faca463b2d"
    assert v["TIGER/bin/resolve3.pl"]["version"].startswith("sha256:")
    assert v["TIGER/bin/hmmsearch"]["version"].startswith("# HMMER 3.1b2")
    assert len(v) >= 10


def test_reblast_threads_are_separate_from_jobs(pipe):
    """L13: the re-BLAST runs blastn single-threaded by default (BLAST+ 2.16.0 hangs with -num_threads > 1); -j
    keeps meaning genomes in parallel and --reblast-threads sets the blastn threads explicitly."""
    r = pipe.run("-j", "3", "--reblast", "--no-plots")
    assert r.returncode == 0, r.stderr[-1500:]
    assert opt_value(pipe.calls("island_reblast.py")[-1]["args"], "--threads") == "1"
    r = pipe.run("-j", "3", "--reblast", "--reblast-threads", "2", "--no-plots")
    assert r.returncode == 0
    assert opt_value(pipe.calls("island_reblast.py")[-1]["args"], "--threads") == "2"


def test_aggregation_and_plot_interfaces_are_wired(pipe):
    """L13, CC-01: island_reblast.py gets --threads (blastn threads), --jobs (genomes in parallel), the genome table,
    --assembly-info and the species table when given; plot_islands.py gets the genome table, domain,
    --allow-missing-metadata and the island families when clustering ran (interfaces of the returned leaves)."""
    info = pipe.table("info.tsv", ["accession", "contig", "circular", "replicon_type"],
                      [("G0001_i1", "c1", "Y", "chromosome"), ("G0002_i1", "c1", "Y", "chromosome")])
    c = meta(pipe)
    r = pipe.run("-j", "2", "--reblast", "--cluster-islands", "--compare", c, "--assembly-info", info,
                 "--allow-missing-metadata")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    a = pipe.calls("island_reblast.py")[-1]["args"]
    assert opt_value(a, "--threads") == "1" and opt_value(a, "--jobs") == "2"
    assert opt_value(a, "--genome-table").endswith("results/island_summary_per_genome.tsv")
    assert opt_value(a, "--assembly-info") == info and opt_value(a, "--metadata") == c
    assert opt_value(a, "--species-col") == "species" and "--allow-missing-metadata" in a
    p = pipe.calls("plot_islands.py")[-1]["args"]
    assert opt_value(p, "--families").endswith("results/families/island_families.tsv")
    assert opt_value(p, "--domain") == "A" and "--allow-missing-metadata" in p and "--genome-table" in p
    col = pipe.calls("collect_islands.py")[-1]["args"]
    assert opt_value(col, "--genome-list").endswith("logs/genomes.list") and opt_value(col, "--assembly-info") == info
    r = pipe.run("--reblast", "--no-plots", STUB_HELP_DROP="--jobs")
    assert r.returncode == 1 and "island_reblast.py:--jobs" in pipe.steps()["preflight"]["reason"]


def test_mge_interfaces_and_not_applicable_propagation(pipe):
    """CC-01, EA-23: run_mge_screen.sh gets --conjscan-profiles when configured; classify_and_analyze_islands.py gets
    --island-sequences, --domain, the genome table, --families, --group-cols and the metadata options (interfaces of
    the returned MGE leaf); a NOT_APPLICABLE screen (exit 3) makes the classifier and the extra analyses
    NOT_APPLICABLE instead of 'failed' or silently skipped, and the run still succeeds."""
    prof = os.path.join(pipe.tmp, "conjscan")
    os.makedirs(prof)
    c = meta(pipe)
    r = pipe.run("--classify-mge", "--cluster-islands", "--compare", c, "--allow-missing-metadata", "--conjscan-profiles",
                 prof, "--no-plots")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    ms = pipe.calls("run_mge_screen.sh")[-1]["args"]
    assert opt_value(ms, "--conjscan-profiles") == prof
    a = pipe.calls("classify_and_analyze_islands.py")[-1]["args"]
    assert opt_value(a, "--island-sequences").endswith("results/island_sequences.fna")
    assert opt_value(a, "--domain") == "A" and opt_value(a, "--group-cols") == "species,location"
    assert opt_value(a, "--families").endswith("results/families/island_families.tsv")
    assert opt_value(a, "--genome-table").endswith("results/island_summary_per_genome.tsv")
    assert opt_value(a, "--metadata") == c and "--allow-missing-metadata" in a
    g = gtdb_meta(pipe, ["G0001_i1", "G0002_i1"])
    r = pipe.run("--classify-mge", "--extra-analyses", "--gtdb-meta", g, "--no-plots", STUB_RC_run_mge_screen=3)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["mge_screen"]["status"] == "NOT_APPLICABLE" and "nothing to do" in st["mge_screen"]["reason"]
    for name in ("classify_mge", "marker_sensitivity", "genome_ecology", "mge_cooccurrence"):
        assert st[name]["status"] == "NOT_APPLICABLE", (name, st[name])
    r = pipe.run("--classify-mge", "--no-plots", STUB_RC_run_mge_screen=1)
    assert r.returncode == 1
    st = pipe.steps()
    assert st["mge_screen"]["status"] == "FAILED" and st["classify_mge"]["status"] == "SKIPPED"


def test_stats_interfaces_and_not_applicable_clustering(pipe):
    """CC-01: the comparative scripts get the options of the returned Stats leaf (cluster_islands.py and
    family_occupancy.py --island-calls, no --genome-dir; compare_groups.py --families; island_phylo.py, island_rda.py,
    island_betadiv.py the genome table; run_crispr.sh --families; --allow-missing-metadata wherever metadata is
    joined), the preflight checks Java for minced, and a NOT_APPLICABLE clustering (exit 3) makes the family-based
    steps NOT_APPLICABLE instead of 'input missing'."""
    tree = os.path.join(pipe.tmp, "host.nwk")
    open(tree, "w").write("(G0001_i1:0.1,G0002_i1:0.1);\n")
    c = meta(pipe)
    opts = ("--reblast", "--cluster-islands", "--compare", c, "--rda", "--rda-env-cols", "temp", "--betadiv", "--phylo",
            tree, "--crispr", "--tree", "--allow-missing-metadata", "--no-plots")
    r = pipe.run(*opts)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    gt = lambda a: opt_value(a, "--genome-table").endswith("results/island_summary_per_genome.tsv")
    cl = pipe.calls("cluster_islands.py")[-1]["args"]
    assert opt_value(cl, "--island-calls").endswith("results/island_calls.tsv")
    fo = pipe.calls("family_occupancy.py")[-1]["args"]
    assert opt_value(fo, "--island-calls").endswith("results/island_calls.tsv") and "--genome-dir" not in fo
    assert gt(fo) and "--allow-missing-metadata" in fo
    cg = pipe.calls("compare_groups.py")[-1]["args"]
    assert gt(cg) and opt_value(cg, "--families").endswith("island_families.tsv") and "--allow-missing-metadata" in cg
    assert opt_value(cg, "--group-cols") == "species,location"
    for name in ("island_rda.py", "island_betadiv.py"):
        a = pipe.calls(name)[-1]["args"]
        assert gt(a) and opt_value(a, "--group-cols") == "species,location" and "--allow-missing-metadata" in a, name
    assert opt_value(pipe.calls("island_rda.py")[-1]["args"], "--env-cols") == "temp"
    assert gt(pipe.calls("island_phylo.py")[-1]["args"])
    assert "--allow-missing-metadata" in pipe.calls("genome_distance.py")[-1]["args"]
    cr = pipe.calls("run_crispr.sh")[-1]["args"]
    assert opt_value(cr, "--families").endswith("island_families.tsv") and "--island-families" not in cr
    assert "--allow-missing-metadata" in cr
    v = {row["component"]: row for row in read_tsv(os.path.join(pipe.out, "logs", "versions.tsv"))}
    assert "java" in v and "minced" in v
    r = pipe.run(*opts, STUB_RC_cluster_islands=3)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    st = pipe.steps()
    assert st["cluster"]["status"] == "NOT_APPLICABLE"
    for name in ("family_occupancy", "rda", "betadiv", "phylo"):
        assert st[name]["status"] == "NOT_APPLICABLE", (name, st[name])


def test_defense_interfaces_are_wired(pipe):
    """CC-01: the defense and cargo scripts get the options of the returned Defense leaf: defense_islands.py the
    genome table and --genome-list (plus families, grouping, metadata options); island_replication_arcogs.py the
    genome table, MGE classification, families and domain; annotate_cargo.sh the island genes, per-genome Prokka
    proteins, defense results, domain and the --defensefinder-models / --amrfinder-db pass-through;
    adaptive_cargo.py the island calls, curated cargo and defense results."""
    sys_tab = pipe.table("systems.tsv", ["sys_id", "type"], [("s1", "RM")])
    gffs = os.path.join(pipe.tmp, "gffs")
    os.makedirs(gffs)
    hmm = pipe.table("arcogs.h3m", ["x"], [("y",)])
    tab = pipe.table("arcogs.tsv", ["arcog"], [("arCOG00001",)])
    models = os.path.join(pipe.tmp, "df_models")
    amr = os.path.join(pipe.tmp, "amr_db")
    os.makedirs(models)
    os.makedirs(amr)
    c = meta(pipe)
    r = pipe.run("--defensefinder", sys_tab, "--gff-dir", gffs, "--replication-arcogs", "--hmm-db", hmm, "--arcog-table", tab,
                 "--annotate-cargo", "--cluster-islands", "--classify-mge", "--compare", c, "--allow-missing-metadata",
                 "--defensefinder-models", models, "--amrfinder-db", amr, "--no-plots",
                 PYTHONPATH=os.path.join(STUBS, "python"))
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    gt = lambda a: opt_value(a, "--genome-table").endswith("results/island_summary_per_genome.tsv")
    fam = lambda a: opt_value(a, "--families").endswith("results/families/island_families.tsv")
    di = pipe.calls("defense_islands.py")[-1]["args"]
    assert gt(di) and opt_value(di, "--genome-list").endswith("logs/genomes.list") and fam(di)
    assert opt_value(di, "--group-cols") == "species,location" and "--allow-missing-metadata" in di
    assert opt_value(di, "--island-classification").endswith("island_mge_analysis/island_mge_classification.tsv")
    ra = pipe.calls("island_replication_arcogs.py")[-1]["args"]
    assert gt(ra) and fam(ra) and opt_value(ra, "--domain") == "A"
    assert opt_value(ra, "--island-classification").endswith("island_mge_classification.tsv")
    an = pipe.calls("annotate_cargo.sh")[-1]["args"]
    assert opt_value(an, "--island-genes").endswith("results/island_genes.tsv")
    assert opt_value(an, "--outbase").endswith("per_genome") and opt_value(an, "--domain") == "A"
    assert opt_value(an, "--defense-islands-dir").endswith("results/defense_islands")
    assert opt_value(an, "--defensefinder-models") == models and opt_value(an, "--amrfinder-db") == amr
    ac = pipe.calls("adaptive_cargo.py")[-1]["args"]
    assert gt(ac) and fam(ac) and opt_value(ac, "--island-calls").endswith("results/island_calls.tsv")
    assert opt_value(ac, "--curated-cargo").endswith("results/curated_cargo.tsv")
    assert opt_value(ac, "--defense-islands-dir").endswith("results/defense_islands")
    assert opt_value(ac, "--domain") == "A" and "--allow-missing-metadata" in ac
    r = pipe.run("--annotate-cargo", "--defensefinder-models", os.path.join(pipe.tmp, "missing"))
    assert r.returncode == 2 and "--defensefinder-models" in r.stderr


def test_combined_reference_db_is_renamed_newline_safe_and_rebuilt(tmp_path):
    """CC-02: the combined reference DB names contigs <genome>__<contig> (generic contig names no longer collide),
    a member without a final newline cannot merge into the next file, the DB records its genome set and checksums
    (refdb/refdb_genomes.tsv) and is rebuilt when the set changes, reused when it does not."""
    pipe = Pipe(tmp_path)
    pipe.genome("G0001_i1", names=["contig_1"], final_newline=False, seed=1)
    pipe.genome("G0002_i1", names=["contig_1"], seed=2)
    r = pipe.run("--no-plots")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    prefix = os.path.join(pipe.out, "refdb", "all_genomes")
    assert open(prefix + ".ids").read().split() == ["G0001_i1__contig_1", "G0002_i1__contig_1"]
    fa = open(prefix + ".nsq").read().splitlines()
    assert [l for l in fa if ">" in l] == [">G0001_i1__contig_1", ">G0002_i1__contig_1"]
    man = read_tsv(os.path.join(pipe.out, "refdb", "refdb_genomes.tsv"))
    assert [m["accession"] for m in man] == ["G0001_i1", "G0002_i1"]
    params = read_kv(os.path.join(pipe.out, "per_genome", "G0001_i1", "params.tsv"))
    assert man[0]["sha256"] == params["input_sha256"]
    loo = open(os.path.join(pipe.out, "per_genome", "G0001_i1", "loo_db.ids")).read().split()
    assert loo == ["G0002_i1__contig_1"]
    r = pipe.run("--no-plots")
    assert "unchanged" in open(os.path.join(pipe.out, "logs", "steps", "refdb.log")).read()
    pipe.genome("G0003_i1", names=["contig_1"], seed=3)
    r = pipe.run("--no-plots")
    assert r.returncode == 0
    assert "G0003_i1__contig_1" in open(prefix + ".ids").read().split()
    assert "changed; rebuilding" in open(os.path.join(pipe.out, "logs", "steps", "refdb.log")).read()


def test_relative_input_and_output_paths(pipe):
    """L10: relative -i/-o work: the genomes are processed and their islands collected (upstream: no caller ran,
    every genome 'succeeded' with zero islands)."""
    r = pipe.run("--no-plots", cwd=pipe.tmp, io=("in", "out"))
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert pipe.status("G0001_i1")["outcome"] == "ok"
    calls_tsv = read_tsv(os.path.join(pipe.out, "results", "island_calls.tsv"))
    assert len(calls_tsv) == 2


@pytest.mark.parametrize("opts,msg", [
    (["--rda"], "--rda needs"),
    (["--bogus"], "unknown option"),
    (["-j", "0"], "-j must be"),
    (["--extra-analyses"], "--extra-analyses needs"),
    (["--tiger-mode", "both"], "--tiger-mode"),
])
def test_usage_errors_exit_2(pipe, opts, msg):
    """CC-01, L09: an impossible request (option combination, value) is a usage error (exit 2) before any work,
    not a run that silently skips the requested step."""
    r = pipe.run(*opts)
    assert r.returncode == 2 and msg in r.stderr, r.stderr
    assert not os.path.exists(os.path.join(pipe.out, "logs", "steps.tsv"))


def test_script_interface_skew_is_refused_by_default(pipe):
    """CC-01: a script that does not accept a contract option stops the preflight (no silent fallback); only the
    explicit pre-merge switch MI_ALLOW_SCRIPT_SKEW=1 drops the option, and the step records that it did."""
    r = pipe.run("--no-plots", STUB_HELP_DROP="--genome-list")
    assert r.returncode == 1
    assert "contract section 7" in pipe.steps()["preflight"]["reason"]
    r = pipe.run("--no-plots", STUB_HELP_DROP="--genome-list", MI_ALLOW_SCRIPT_SKEW=1)
    assert r.returncode == 0, r.stderr[-1500:]
    st = pipe.steps()["collect"]
    assert st["status"] == "OK" and "ran without --genome-list" in st["reason"]
    assert "--genome-list" not in pipe.calls("collect_islands.py")[-1]["args"]


def test_inputs_are_validated_before_calling(pipe):
    """CC-09, CC-02: two files that map to the same genome id, or an assembly with duplicate contig ids, stop the
    run in the preflight (logs/genome_check.tsv) before any genome is processed."""
    pipe.genome("G0001_i1", ext=".fasta")
    r = pipe.run("--no-plots")
    assert r.returncode == 1 and "same genome id" in pipe.steps()["preflight"]["reason"]
    os.remove(os.path.join(pipe.indir, "G0001_i1.fasta"))
    write_fasta(os.path.join(pipe.indir, "G0005_i1.fna"), [("c1", "ACGT" * 50), ("c1", "ACGT" * 50)])
    r = pipe.run("--no-plots")
    assert r.returncode == 1 and "duplicate contig" in pipe.steps()["preflight"]["reason"]
    chk = read_tsv(os.path.join(pipe.out, "logs", "genome_check.tsv"))
    assert {c["gid"] for c in chk} == {"G0001_i1", "G0002_i1", "G0005_i1"}
    assert not pipe.calls("islander.pl")


def test_thread_pools_are_capped_for_python_steps(pipe):
    """CC-26: run_pipeline.sh exports the runner's thread-pool caps before its first Python step, so its own Python
    steps (genome check, reference DB, collect) fit SGE's per-slot h_vmem limit like the runner; caller values win."""
    assert export_precedes_python(os.path.join(pipe.repo, "run_pipeline.sh"))
    log = os.path.join(pipe.tmp, "env.log")
    pipe.env = {k: v for k, v in pipe.env.items() if k not in THREAD_CAPS}
    r = pipe.run("--no-plots", STUB_ENV_LOG=log, STUB_ENV_KEYS=",".join(sorted(THREAD_CAPS)))
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert "collect_islands.py" in {n for n, _ in seen} and "islander.pl" in {n for n, _ in seen}
    assert all(d == THREAD_CAPS for _, d in seen), seen
    os.remove(log)
    r = pipe.run("--no-plots", STUB_ENV_LOG=log, STUB_ENV_KEYS=",".join(sorted(THREAD_CAPS)), MKL_NUM_THREADS="2")
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    seen = env_seen(log)
    assert seen and all(d["MKL_NUM_THREADS"] == "2" and d["OPENBLAS_NUM_THREADS"] == "1" for _, d in seen), seen
