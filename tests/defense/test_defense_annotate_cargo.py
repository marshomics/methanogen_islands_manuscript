"""Tests for bin/annotate_cargo.sh (findings DC-27 to DC-30) with stand-ins for prodigal, DefenseFinder 3.0 and
AMRFinderPlus 4.2.7 that reproduce the tools' file formats and id conventions (column order of the DefenseFinder
genes table with 'replicon' first; replicon = protein id minus '_<n>' only with --db-type gembase, else the FASTA
stem; anti-defense systems only with -a; AMRFinderPlus STRESS/METAL elements only with --plus).
'baseline-capable' tests use only -f/-o/-t and are also run against the audited script by baseline_check.py."""
import os
import stat
import sys

import pandas as pd
import pytest

import defense_testlib as T

SCRIPT = "annotate_cargo.sh"
PLAIN = "ACGT" * 75
RM, ACR, MER = "G" * 12 + "ACGT" * 72, "C" * 12 + "ACGT" * 72, "T" * 12 + "ACGT" * 72
ISLANDS = {"A__I1": [PLAIN, RM, RM], "A__I2": [RM, RM, PLAIN], "B__I1": [PLAIN, ACR, MER, PLAIN]}

FAKE_COMMON = r'''
import os, re, sys
def fasta(path):
    seqs, name = {}, None
    for ln in open(path):
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}
def log(tool):
    p = os.environ.get("FAKE_TOOL_LOG")
    if p:
        open(p, "a").write(tool + " " + " ".join(sys.argv[1:]) + "\n")
'''
FAKE_PRODIGAL = FAKE_COMMON + r'''
a = sys.argv[1:]
if "-v" in a:
    sys.stderr.write("Prodigal V2.6.3: February, 2016\n"); sys.exit(0)
log("prodigal")
seqs = fasta(a[a.index("-i") + 1])
with open(a[a.index("-a") + 1], "w") as out:
    for name, s in seqs.items():
        for n, k in enumerate(range(0, len(s), 300), 1):
            ch = s[k:k + 300]
            p = "MRMRMRMRMRK" if "G" * 10 in ch else "MACRACRACRK" if "C" * 10 in ch else "MMERMERMERK" if "T" * 10 in ch else "MSTNPQSTNPK"
            out.write(f">{name}_{n} # {k + 1} # {k + len(ch)} # 1 # ID={n};partial=00\n{p}\n")
'''
FAKE_DF = FAKE_COMMON + r'''
a = sys.argv[1:]
if a and a[0] == "version":
    print("Using DefenseFinder version 3.0.0"); sys.exit(0)
log("defense-finder")
if os.environ.get("FAKE_DF_FAIL"):
    sys.stderr.write("Error: no models found in the models directory\n"); sys.exit(1)
o, faa = a[a.index("-o") + 1], a[-1]
gembase = "--db-type" in a and a[a.index("--db-type") + 1] == "gembase"
anti = "-a" in a or "--antidefensefinder" in a
stem = re.sub(r"\.(faa|fasta|fa)$", "", os.path.basename(faa))
prots = fasta(faa)
rep = lambda p: re.sub(r"_\d+$", "", p) if gembase else stem
systems, run = [], []
for p, s in list(prots.items()) + [(None, "")]:
    if p is not None and s.startswith("MRMR") and (not run or rep(run[-1]) == rep(p)):
        run.append(p); continue
    if run:
        systems.append(("RM_Type_I", "N6_RM_Type_I", "Defense", run)); run = []
    if p is not None and s.startswith("MRMR"):
        run = [p]
    if p is not None and anti and s.startswith("MACR"):
        systems.append(("Anti_CRISPR", "acriii1", "Antidefense", [p]))
os.makedirs(o, exist_ok=True)
with open(os.path.join(o, stem + "_defense_finder_systems.tsv"), "w") as fs, \
        open(os.path.join(o, stem + "_defense_finder_genes.tsv"), "w") as fg:
    fs.write("sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname_of_profiles_in_sys\n")
    fg.write("replicon\thit_id\tgene_name\thit_pos\tmodel_fqn\tsys_id\ttype\tsubtype\tactivity\n")
    for k, (t, st, act, ps) in enumerate(systems, 1):
        sid = f"{rep(ps[0])}_{st}_{k}"
        fs.write(f"{sid}\t{t}\t{st}\t{act}\t{ps[0]}\t{ps[-1]}\t{','.join(ps)}\t{len(ps)}\tprofile\n")
        if k == 1 and os.environ.get("FAKE_DF_DUP"):   # DefenseFinder 3.0.0 prints some system lines twice
            fs.write(f"{sid}\t{t}\t{st}\t{act}\t{ps[0]}\t{ps[-1]}\t{','.join(ps)}\t{len(ps)}\tprofile\n")
        for p in ps:
            fg.write(f"{rep(p)}\t{p}\tprofile\t1\tdefense-finder-models/{t}/{st}\t{sid}\t{t}\t{st}\t{act}\n")
'''
FAKE_AMR = FAKE_COMMON + r'''
a = sys.argv[1:]
if "--version" in a:
    print("4.2.7"); sys.exit(0)
if "-V" in a:
    print("Software version: 4.2.7\nDatabase version: 2026-05-15.1"); sys.exit(0)
log("amrfinder")
if os.environ.get("FAKE_AMR_FAIL"):
    sys.stderr.write("ERROR: Database directory does not exist\n"); sys.exit(1)
prots, plus = fasta(a[a.index("-p") + 1]), "--plus" in a
cols = ["Protein id", "Element symbol", "Element name", "Scope", "Type", "Subtype", "Class", "Subclass", "Method",
        "Target length", "Reference sequence length", "% Coverage of reference", "% Identity to reference",
        "Alignment length", "Closest reference accession", "Closest reference name", "HMM accession", "HMM description"]
with open(a[a.index("-o") + 1], "w") as out:
    out.write("\t".join(cols) + "\n")
    for p, s in prots.items():
        if s.startswith("MMER") and plus:
            out.write("\t".join([p, "merA", "mercury(II) reductase MerA", "plus", "STRESS", "METAL", "MERCURY",
                                 "MERCURY", "EXACTP", "561", "561", "100.00", "100.00", "561", "WP_000105628.1",
                                 "mercury(II) reductase MerA", "NA", "NA"]) + "\n")
'''


def fake_bin(tmp, tools=("prodigal", "defense-finder", "amrfinder")):
    d = os.path.join(str(tmp), "fakebin")
    os.makedirs(d, exist_ok=True)
    src = {"prodigal": FAKE_PRODIGAL, "defense-finder": FAKE_DF, "amrfinder": FAKE_AMR}
    for t in tools:
        p = os.path.join(d, t)
        with open(p, "w") as fh:
            fh.write(f"#!{sys.executable}\n" + src[t])
        os.chmod(p, os.stat(p).st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    py = os.path.join(d, "python3")
    if not os.path.exists(py):
        os.symlink(sys.executable, py)
    return d


def env_with(bindir, **extra):
    e = dict(os.environ)
    e["PATH"] = bindir + os.pathsep + "/usr/bin:/bin:/usr/sbin:/sbin"
    e.update({k: str(v) for k, v in extra.items()})
    return e


def island_fasta(path, islands=ISLANDS):
    with open(path, "w") as fh:
        for uid, chunks in islands.items():
            fh.write(f">{uid}\n{''.join(chunks)}\n")
    return str(path)


def run_cargo(tmp, extra=(), env_extra=None, tools=("prodigal", "defense-finder", "amrfinder"), fasta=None):
    fa = fasta or island_fasta(os.path.join(str(tmp), "island_sequences.fna"))
    out = os.path.join(str(tmp), "res")
    log = os.path.join(str(tmp), "tool_calls.log")
    env = env_with(fake_bin(tmp, tools), FAKE_TOOL_LOG=log, **(env_extra or {}))
    p = T.run_script(SCRIPT, ["-f", fa, "-o", out, "-t", "2"] + list(extra), env=env)
    calls = open(log).read() if os.path.exists(log) else ""
    return p, out, calls


def _curated(out):
    return T.read(os.path.join(out, "curated_cargo.tsv"))


def test_defensefinder_hits_keep_their_island_accession(tmp_path):
    """DC-27 (baseline-capable): DefenseFinder hits are written to the island's own accession and island_id (no
    'island_proteins' pseudo-accession); every row names a sequence of the island FASTA."""
    p, out, _calls = run_cargo(tmp_path)
    cur = _curated(out)
    df = cur[cur["tool"] == "DefenseFinder"]
    assert len(df) > 0, p.stdout + p.stderr
    assert "island_proteins" not in set(cur["accession"])
    assert set(cur["accession"] + "__" + cur["island_id"]) <= set(ISLANDS)
    assert set(df["accession"]) == {"A"}


def test_defensefinder_runs_one_replicon_per_island(tmp_path):
    """DC-28 (baseline-capable): proteins of adjacent islands are never assembled into one system: the RM genes at
    the end of A__I1 and the start of A__I2 are two systems, one per island (DefenseFinder --db-type gembase)."""
    p, out, calls = run_cargo(tmp_path)
    cur = _curated(out)
    rm = cur[cur["tool"] == "DefenseFinder"]
    assert len(rm) == 2, rm
    if "island_uid" in rm.columns:
        assert sorted(rm["island_uid"]) == ["A__I1", "A__I2"] and set(rm["n_proteins"]) == {"2"}
        assert "--db-type gembase" in calls and " -a " in calls


def test_antidefense_systems_are_labelled(tmp_path):
    """DC-27: AntiDefenseFinder systems keep their activity (tool AntiDefenseFinder, activity Antidefense)."""
    p, out, _calls = run_cargo(tmp_path)
    cur = _curated(out).set_index("tool")
    r = cur.loc["AntiDefenseFinder"]
    assert (r["island_uid"], r["system"], r["activity"], r["detail"]) == ("B__I1", "acriii1", "Antidefense", "Anti_CRISPR")


def test_amrfinder_runs_with_plus_and_records_the_class(tmp_path):
    """DC-29 (baseline-capable): AMRFinderPlus runs with --plus, so metal-resistance (STRESS/METAL) elements are
    reported; the system is Type:Subtype:Class and the symbol is kept as detail."""
    p, out, calls = run_cargo(tmp_path)
    cur = _curated(out)
    amr = cur[cur["tool"] == "AMRFinderPlus"]
    assert len(amr) == 1 and amr.iloc[0]["accession"] == "B" and amr.iloc[0]["island_id"] == "I1"
    assert amr.iloc[0]["system"] == "STRESS:METAL:MERCURY"
    assert amr.iloc[0]["detail"].split(";")[0] == "merA"


def _prokka_inputs(tmp):
    """island_genes.tsv + <outbase>/<accession>/protein/protein.faa (TIGER layout) for the same islands."""
    rows, base = [], os.path.join(str(tmp), "per_genome")
    prot = {"A": {}, "B": {}}
    seq = {RM: "MRMRMRMRMRK", ACR: "MACRACRACRK", MER: "MMERMERMERK", PLAIN: "MSTNPQSTNPK"}
    for uid, chunks in ISLANDS.items():
        acc, iid = uid.split("__")
        for k, ch in enumerate(chunks):
            gid = f"{acc}_{iid}_{k:03d}"
            prot[acc][gid] = seq[ch]
            rows.append((acc, acc, iid, f"{acc}_c1", gid, "CDS", 1000 + 300 * (len(chunks) - k), 1250 + 300 * (len(chunks) - k), "x"))
    for acc, d in prot.items():
        os.makedirs(os.path.join(base, acc, "protein"), exist_ok=True)
        with open(os.path.join(base, acc, "protein", "protein.faa"), "w") as fh:
            for gid, s in d.items():
                fh.write(f">{gid} product\n{s}\n")
    genes = T.write_tsv(os.path.join(str(tmp), "island_genes.tsv"),
                        ["genome", "accession", "island_id", "replicon", "gene_id", "gene_type", "gene_start", "gene_end",
                         "product"], rows)
    return genes, base


def test_prokka_proteins_are_used_when_given(tmp_path):
    """DC-29: with --island-genes/--outbase the islands' own Prokka proteins are annotated (same gene models as the
    cargo tables), renamed <island_uid>_<k> in coordinate order and mapped back to gene_id; prodigal is not run."""
    genes, base = _prokka_inputs(tmp_path)
    p, out, calls = run_cargo(tmp_path, ["--island-genes", genes, "--outbase", base])
    assert p.returncode == 0, p.stderr
    assert "prodigal" not in calls
    m = T.read(os.path.join(out, "cargo_raw", "island_proteins_map.tsv"))
    a1 = m[m["island_uid"] == "A__I1"].sort_values("protein_id")
    assert list(a1["protein_id"]) == ["A__I1_1", "A__I1_2", "A__I1_3"]
    assert list(a1["gene_id"]) == ["A_I1_002", "A_I1_001", "A_I1_000"]   # gene_start order (reversed in the input)
    cur = _curated(out)
    assert set(cur.loc[cur["tool"] == "DefenseFinder", "island_uid"]) == {"A__I1", "A__I2"}


def test_pre_contract_assembly_named_genome_dirs_resolve(tmp_path):
    """DC-29: a per_genome directory named <accession>_<assembly> (pre-contract runs) is found when unique; a
    missing proteome fails the step (exit 1) and tools_run.tsv stays a rectangular table."""
    genes, base = _prokka_inputs(tmp_path)
    os.rename(os.path.join(base, "B"), os.path.join(base, "B_ASM1v1"))
    p, out, _calls = run_cargo(tmp_path, ["--island-genes", genes, "--outbase", base])
    assert p.returncode == 0, p.stderr
    os.rename(os.path.join(base, "B_ASM1v1"), os.path.join(tmp_path, "gone"))
    p, out, _calls = run_cargo(tmp_path, ["--island-genes", genes, "--outbase", base])
    assert p.returncode == 1 and "no proteome for B" in p.stderr
    lines = open(os.path.join(out, "cargo_raw", "tools_run.tsv")).read().rstrip("\n").split("\n")
    assert {len(x.split("\t")) for x in lines} == {8}
    assert not os.path.exists(os.path.join(out, "curated_cargo.tsv"))


def test_defense_islands_calls_are_reused(tmp_path):
    """DC-28: with --defense-islands-dir the genome-level DefenseFinder systems placed on islands by
    defense_islands.py are reused (status 'reused'), keyed by island_uid; DefenseFinder is not re-run."""
    d = tmp_path / "defisl"
    d.mkdir()
    T.write_tsv(str(d / "defense_systems_annotated.tsv"),
                ["sys_id", "type", "subtype", "activity", "accession", "island_id", "island_uid", "on_island", "n_genes_total"],
                [("A_RM_1", "RM", "RM_Type_I", "Defense", "A", "I1", "A__I1", "yes", "3"),
                 ("A_Gab_2", "Gabija", "Gabija", "Defense", "A", "", "", "no", "2")])
    T.write_tsv(str(d / "antidefense_systems_annotated.tsv"),
                ["sys_id", "type", "subtype", "activity", "accession", "island_id", "island_uid", "on_island", "n_genes_total"],
                [("B_acr_3", "Anti_CRISPR", "acriii1", "Antidefense", "B", "I1", "B__I1", "yes", "1")])
    p, out, calls = run_cargo(tmp_path, ["--defense-islands-dir", str(d), "--tools", "defensefinder"])
    assert p.returncode == 0, p.stderr
    assert "defense-finder" not in calls
    cur = _curated(out)
    assert sorted(zip(cur["island_uid"], cur["tool"], cur["system"])) == [
        ("A__I1", "DefenseFinder", "RM_Type_I"), ("B__I1", "AntiDefenseFinder", "acriii1")]
    runs = T.read(os.path.join(out, "cargo_raw", "tools_run.tsv")).set_index("tool")
    assert runs.loc["defensefinder", "status"] == "reused" and runs.loc["defensefinder", "n_records"] == "2"


def test_tool_failure_is_an_error_not_no_hits(tmp_path):
    """DC-30: an installed tool that fails makes the run exit 1 without curated_cargo.tsv; tools_run.tsv records
    the tool, version, status 'failed' and exit code, and its stderr is kept in cargo_raw/logs."""
    p, out, _calls = run_cargo(tmp_path, env_extra={"FAKE_DF_FAIL": 1})
    assert p.returncode == 1 and "DefenseFinder failed" in p.stderr
    assert not os.path.exists(os.path.join(out, "curated_cargo.tsv"))
    runs = T.read(os.path.join(out, "cargo_raw", "tools_run.tsv")).set_index("tool")
    assert (runs.loc["defensefinder", "status"], runs.loc["defensefinder", "rc"]) == ("failed", "1")
    assert runs.loc["defensefinder", "version"] == "3.0.0" and runs.loc["amrfinder", "status"] == "ok"
    assert "no models found" in open(os.path.join(out, "cargo_raw", "logs", "defensefinder.log")).read()


def test_amrfinder_failure_and_stale_outputs(tmp_path):
    """DC-30: an AMRFinderPlus failure is reported (exit 1); a curated table from an earlier run is removed."""
    p, out, _calls = run_cargo(tmp_path)
    assert p.returncode == 0 and os.path.exists(os.path.join(out, "curated_cargo.tsv"))
    p, out, _calls = run_cargo(tmp_path, env_extra={"FAKE_AMR_FAIL": 1})
    assert p.returncode == 1 and not os.path.exists(os.path.join(out, "curated_cargo.tsv"))
    runs = T.read(os.path.join(out, "cargo_raw", "tools_run.tsv")).set_index("tool")
    assert runs.loc["amrfinder", "status"] == "failed" and runs.loc["amrfinder", "version"].startswith("4.2.7 db 2026-05-15.1")


def test_no_tool_or_no_islands_is_not_applicable(tmp_path):
    """DC-30: with no annotation tool installed, or an empty island FASTA, the script exits 3 (NOT_APPLICABLE)
    instead of writing an empty table that looks like 'no hits'."""
    p, out, _calls = run_cargo(tmp_path, tools=())
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr
    runs = T.read(os.path.join(out, "cargo_raw", "tools_run.tsv")).set_index("tool")
    assert set(runs["status"]) <= {"skipped_not_installed"}
    empty = tmp_path / "empty.fna"
    empty.write_text("")
    p, out, _calls = run_cargo(tmp_path, fasta=str(empty))
    assert p.returncode == 3 and "NOT_APPLICABLE" in p.stderr


def test_exact_duplicate_defensefinder_lines_are_counted_once(tmp_path):
    """Integration (DefenseFinder 3.0.0 prints some system lines twice): a repeated systems line gives one curated
    row, the same curated table as without the copy, and a NOTE in the log."""
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    p0, out0, _ = run_cargo(tmp_path / "a")
    p1, out1, _ = run_cargo(tmp_path / "b", env_extra={"FAKE_DF_DUP": "1"})
    assert p0.returncode == 0 and p1.returncode == 0, p1.stdout + p1.stderr
    assert "exact duplicate DefenseFinder system line(s)" in p1.stdout + p1.stderr
    cols = ["accession", "island_id", "tool", "system", "activity", "n_proteins", "proteins"]
    a, b = (_curated(o) for o in (out0, out1))
    keep = [c for c in cols if c in a.columns]
    pd.testing.assert_frame_equal(a[keep].reset_index(drop=True), b[keep].reset_index(drop=True))

