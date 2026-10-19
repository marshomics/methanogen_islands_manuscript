"""bin/build_tiger_dbs.py (per-taxon reference DBs, run_pipeline.sh --ref-meta) and the pinned environments.

makeblastdb is the stub of tests/calling/stubs/tools (it records sequence ids and keeps the input FASTA)."""
import gzip
import os
import re

import pytest

from calling_helpers import BASELINE, REPO, base_env, export, make_toolbin, read_tsv, run, seq, write_fasta

TAX = ("d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__%s;g__%s;s__%s")


class Refdb:
    def __init__(self, tmp):
        self.tmp = str(tmp)
        self.toolbin = make_toolbin(self.tmp)
        self.env = base_env(self.tmp, self.toolbin)
        self.script = (export("bin/build_tiger_dbs.py", os.path.join(self.tmp, "base")) if BASELINE
                       else os.path.join(REPO, "bin", "build_tiger_dbs.py"))
        self.indir = os.path.join(self.tmp, "in")
        self.files = []
        self.rows = []

    def genome(self, fname, family, genus, species, acc=None, contigs=("c1",), final_newline=True, rep="f"):
        p = os.path.join(self.indir, fname)
        write_fasta(p, [(c, seq(5000, len(self.files) * 10 + i)) for i, c in enumerate(contigs)],
                    gz=fname.endswith(".gz"), final_newline=final_newline)
        self.files.append(p)
        gid = re.sub(r"\.(fna|fa|fasta|fas)$", "", os.path.basename(fname)[:-3] if fname.endswith(".gz") else
                     os.path.basename(fname))
        self.rows.append((acc or gid, TAX % (family, genus, species), rep))
        return gid

    def build(self, *extra, **env):
        meta = os.path.join(self.tmp, "meta.tsv")
        with open(meta, "w") as fh:
            fh.write("accession\tgtdb_taxonomy\tgtdb_representative\n" + "".join("\t".join(r) + "\n" for r in self.rows))
        glist = os.path.join(self.tmp, "genomes.list")
        with open(glist, "w") as fh:
            fh.write("".join(f + "\n" for f in self.files))
        e = dict(self.env)
        e.update({k: str(v) for k, v in env.items()})
        out = os.path.join(self.tmp, "dbs")
        return run(["python3", self.script, "--metadata", meta, "--genome-list", glist, "--outdir", out] + list(extra),
                   e), out

    @staticmethod
    def lookup(out):
        return {r["accession"]: r for r in read_tsv(os.path.join(out, "genome_to_db.tsv"))}


def test_any_genome_name_and_extension_is_indexed(tmp_path):
    """CC-23: genomes without a GCA/GCF accession in the name and every accepted extension (.fna/.fa/.fasta/.fas,
    gzipped or not) are indexed under the contract genome id; .gz files are decompressed and contigs are renamed
    <genome>__<contig>."""
    rd = Refdb(tmp_path)
    gids = [rd.genome("G0001_i1.fna", "Methanobacteriaceae", "Methanobrevibacter", "Methanobrevibacter smithii"),
            rd.genome("G0002_i1.fa.gz", "Methanobacteriaceae", "Methanobrevibacter", "Methanobrevibacter smithii"),
            rd.genome("G0003_i1.fasta", "Methanobacteriaceae", "Methanobrevibacter", "Methanobrevibacter intestini"),
            rd.genome("G0004_i1.fas", "Methanobacteriaceae", "Methanobrevibacter", "Methanobrevibacter intestini")]
    r, out = rd.build()
    assert r.returncode == 0, r.stderr
    lk = rd.lookup(out)
    assert sorted(lk) == sorted(gids)
    prefix = lk["G0001_i1"]["db_prefix"]
    assert sorted(open(prefix + ".ids").read().split()) == sorted(g + "__c1" for g in gids)
    data = open(prefix + ".nsq", "rb").read()
    assert b"\x1f\x8b" not in data and data.count(b">") == 4
    man = read_tsv(prefix + ".members.tsv")
    assert sorted(m["accession"] for m in man) == sorted(gids)


def test_twin_accessions_and_genome_map(tmp_path):
    """CC-23: a GCA_ file matches the GCF_ metadata row of the same assembly (RS_/GB_ prefixes ignored), and
    --genome-map maps in-house ids to metadata accessions."""
    rd = Refdb(tmp_path)
    rd.genome("GCA_000001.1_x.fna", "F1", "G1", "G1 sp1", acc="RS_GCF_000001.1")
    rd.genome("GCF_000002.1.fna", "F1", "G1", "G1 sp1", acc="GB_GCA_000002.1")
    rd.genome("in_house_7.fna", "F1", "G1", "G1 sp2", acc="LAB_7")
    rd.genome("G0004_i1.fna", "F1", "G1", "G1 sp2")
    gm = os.path.join(rd.tmp, "map.tsv")
    with open(gm, "w") as fh:
        fh.write("genome_id\tmetadata_accession\nin_house_7\tLAB_7\n")
    r, out = rd.build("--genome-map", gm)
    assert r.returncode == 0, r.stderr
    lk = rd.lookup(out)
    assert lk["GCA_000001.1_x"]["metadata_accession"] == "GCF_000001.1"
    assert lk["in_house_7"]["metadata_accession"] == "LAB_7"
    r, out = rd.build()
    assert r.returncode == 1 and "in_house_7" in r.stderr


def test_reference_counts_exclude_the_query_and_climb_stops_at_genus(tmp_path):
    """CC-24: min_refs counts reference genomes other than the query (a 3-genome species has 2 references), the
    climb stops at --max-level (default genus; an unplaceable genome is an error, not a class-level DB), and
    db_level, db_taxon, n_refs and below_min_refs are recorded per genome."""
    rd = Refdb(tmp_path)
    for i in range(3):
        rd.genome("A%d.fna" % i, "F1", "G1", "G1 alpha")
    rd.genome("B0.fna", "F1", "G1", "G1 beta")
    r, out = rd.build("--min-refs", "3")
    assert r.returncode == 0, r.stderr
    lk = rd.lookup(out)
    assert lk["A0"]["db_level"] == "genus" and lk["A0"]["n_refs"] == "3" and lk["A0"]["below_min_refs"] == "no"
    r, out = rd.build("--min-refs", "2")
    lk = rd.lookup(out)
    assert lk["A0"]["db_level"] == "species" and lk["A0"]["db_taxon"] == "G1 alpha" and lk["A0"]["n_refs"] == "2"
    assert lk["B0"]["db_level"] == "genus" and lk["B0"]["n_refs"] == "3"
    r, out = rd.build("--min-refs", "5")
    lk = rd.lookup(out)
    assert lk["A0"]["db_level"] == "genus" and lk["A0"]["below_min_refs"] == "yes"
    rd.genome("C0.fna", "F1", "G2", "G2 gamma")          # alone in its genus
    r, out = rd.build("--min-refs", "3")
    assert r.returncode == 1 and "C0" in r.stderr and not os.path.exists(os.path.join(out, "genome_to_db.tsv"))
    r, out = rd.build("--min-refs", "3", "--max-level", "family")
    assert r.returncode == 0 and rd.lookup(out)["C0"]["db_level"] == "family"


def test_failed_build_exits_nonzero_without_lookup_table(tmp_path):
    """CC-25: a makeblastdb failure makes the script exit 1 and leaves no genome_to_db.tsv pointing at DBs that
    were never built (also when an earlier run had written one)."""
    rd = Refdb(tmp_path)
    for i in range(4):
        rd.genome("A%d.fna" % i, "F1", "G1", "G1 alpha")
    r, out = rd.build("--min-refs", "1")
    assert r.returncode == 0 and os.path.exists(os.path.join(out, "genome_to_db.tsv"))
    rd.genome("A9.fna", "F1", "G1", "G1 alpha")
    r, out = rd.build("--min-refs", "1", STUB_MAKEBLASTDB_FAIL="1")
    assert r.returncode == 1 and "failed to build" in r.stderr
    assert not os.path.exists(os.path.join(out, "genome_to_db.tsv"))


def test_members_are_newline_safe_and_unchanged_dbs_reused(tmp_path):
    """CC-25: a member FASTA without a final newline cannot merge its last line with the next member's header,
    contig ids are prefixed with the genome id, and an unchanged DB (same members manifest) is reused."""
    rd = Refdb(tmp_path)
    rd.genome("A0.fna", "F1", "G1", "G1 alpha", contigs=("contig_1", "contig_2"), final_newline=False)
    rd.genome("A1.fna", "F1", "G1", "G1 alpha", contigs=("contig_1",))
    r, out = rd.build("--min-refs", "1")
    assert r.returncode == 0, r.stderr
    prefix = rd.lookup(out)["A0"]["db_prefix"]
    lines = open(prefix + ".nsq").read().splitlines()
    assert [l for l in lines if ">" in l] == [">A0__contig_1", ">A0__contig_2", ">A1__contig_1"]
    r, out = rd.build("--min-refs", "1")
    assert r.returncode == 0 and "reused" in r.stderr


# ----------------------------------------------------------------------------- environments (L13, CC-03)
def deps(path):
    out, in_deps = [], False
    for ln in open(path):
        s = ln.split("#", 1)[0].rstrip()
        if s.strip() == "dependencies:":
            in_deps = True
            continue
        if in_deps and s.strip().startswith("- "):
            out.append(s.strip()[2:].strip())
    return out


def channels(path):
    out, inside = [], False
    for ln in open(path):
        s = ln.split("#", 1)[0].rstrip()
        if s.strip() == "channels:":
            inside = True
            continue
        if inside:
            if s.strip().startswith("- "):
                out.append(s.strip()[2:].strip())
            elif s.strip():
                inside = False
    return out


def env_file(tmp_path, name):
    return export(name, str(tmp_path / "e")) if BASELINE else os.path.join(REPO, name)


def test_core_environment_is_pinned_to_validated_versions(tmp_path):
    """L13, CC-03: environment.yml pins every tool to the version validated with the pipeline (BLAST+ 2.16.0 with
    single-threaded re-BLAST, prokka 1.14.6, tRNAscan-SE 2.0.12, ...), uses conda-forge and bioconda only, and
    lists the setup utilities (patch, git)."""
    p = env_file(tmp_path, "environment.yml")
    d = deps(p)
    unpinned = [x for x in d if not re.match(r"^[A-Za-z0-9_.-]+=[0-9][^=<>]*$", x) and x not in ("git", "patch", "wget",
                                                                                                "gzip")]
    assert unpinned == []
    pins = dict(x.split("=", 1) for x in d if "=" in x)
    assert pins["blast"] == "2.16.0" and pins["prokka"] == "1.14.6" and pins["trnascan-se"] == "2.0.12"
    assert pins["perl-ipc-run3"] and pins["pftools"] and pins["infernal"] and pins["hmmer"]
    assert "patch" in d and "git" in d
    assert channels(p) == ["conda-forge", "bioconda", "nodefaults"]


def test_optional_environments_avoid_the_defaults_channel(tmp_path):
    """CC-03: the MGE environment is pinned to its validated versions, carries the Java runtime minced needs, and
    neither optional environment pulls from the anaconda 'defaults' channel."""
    mge = env_file(tmp_path, "environment-mge.yml")
    pins = dict(x.split("=", 1) for x in deps(mge) if "=" in x)
    assert pins["genomad"] == "1.13.0" and pins["checkv"] == "1.1.1" and pins["virsorter"] == "2.2.4"
    assert "minced" in pins and "openjdk" in pins
    for name in ("environment-mge.yml", "environment-annotation.yml"):
        ch = channels(env_file(tmp_path, name))
        assert "defaults" not in ch and "nodefaults" in ch, (name, ch)
