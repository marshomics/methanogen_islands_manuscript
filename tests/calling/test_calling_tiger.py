"""TIGER code: pinned upstream + patch series (setup.sh) and the behaviour of the patched TIGER scripts.

Scripts are run from a temporary bin/ with stand-ins for the helpers they call, so each test exercises exactly
one patched behaviour. In baseline mode (MI_CALLING_BASELINE=1, see calling_helpers.py) the TIGER/ tree and
setup.sh of the base commit are used instead.
"""
import hashlib
import os
import re
import shutil
import subprocess

import pytest

from calling_helpers import (BASELINE, REPO, base_env, chmod_x, export, make_toolbin, read_tsv, run, seq,
                             write_fasta)

PDIR = os.path.join(REPO, "patches", "tiger")
UPSTREAM_COMMIT = "566651ba6154468da4eff53514c570faca463b2d"
RESOLVE3_BLOB = "5f7824e70d3315b8e6df7f7f1083ce6a13a46d88"


def blob(path):
    b = open(path, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()


def tiger_tree(tmp):
    """The TIGER/ tree under test (without db/)."""
    d = export("TIGER", os.path.join(str(tmp), "code"))
    assert d, "TIGER/ is missing in this version"
    return d


def patches():
    assert os.path.isdir(PDIR) and not BASELINE, "this version has no patches/tiger series (CC-03)"
    return sorted(os.path.join(PDIR, f) for f in os.listdir(PDIR) if re.match(r"\d\d-.*\.patch$", f))


def apply(tree, patch, reverse=False):
    cmd = ["patch", "-d", tree, "-p1", "-F", "0", "-s", "-f"] + (["-R"] if reverse else [])
    r = subprocess.run(cmd, stdin=open(patch), capture_output=True, text=True)
    assert r.returncode == 0, "%s %s: %s%s" % ("reverse" if reverse else "apply", os.path.basename(patch), r.stdout, r.stderr)
    for dp, _, fs in os.walk(tree):     # BSD patch leaves an empty file where a created file was removed
        for f in fs:
            p = os.path.join(dp, f)
            if (f.endswith((".orig", ".rej")) or os.path.getsize(p) == 0) and os.path.isfile(p):
                os.remove(p)


def manifest():
    return read_tsv(os.path.join(PDIR, "MANIFEST.tsv"))


def tree_matches(tree, column):
    bad = []
    for r in manifest():
        p = os.path.join(tree, r["path"])
        have = blob(p) if os.path.isfile(p) else "-"
        if have != r[column]:
            bad.append(r["path"])
    return bad


def reconstruct(tmp, down_to):
    """Reverse-apply the series from the last patch down to patch number `down_to` (1: upstream, 5: baseline)."""
    tree = tiger_tree(tmp)
    for p in reversed(patches()):
        if int(os.path.basename(p)[:2]) >= down_to:
            apply(tree, p, reverse=True)
    return tree


def test_patch_series_reproduces_tracked_tree(tmp_path):
    """CC-03, CC-04: TIGER/ is exactly upstream 566651b plus patches/tiger/NN-*.patch in order. Reverse-applying the
    whole series gives every upstream blob (resolve3.pl absent), patch 01 restores resolve3.pl as blob 5f7824e of
    80eaf84 and patches 01-04 give the baseline tree (resolve3.pl restored BEFORE the dash and modern-Perl
    rewrites, so a first install is covered), patches 01-12 the tracked tree of the release before the follow-up
    patches (release1, 7e7c0d2), patches 01-14 the tracked tree of 7b9737f (release2, before patch 15), patches
    01-15 the tracked tree of the GTDB r232 archaea run (release3, 979de01 to 3bb3b5e, before patches 19-21; the
    numbers 16-18 are pipeline patches outside TIGER), patches 01-21 the tracked tree of 5c04581 to 06a51ee
    (release4, before patch 23; number 22 is a pipeline patch); re-applying everything gives the tracked tree."""
    up = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(os.path.join(PDIR, "UPSTREAM.tsv"))}
    assert up["commit"] == UPSTREAM_COMMIT and up["resolve3_blob"] == RESOLVE3_BLOB
    names = [os.path.basename(p) for p in patches()]
    assert names[:4] == ["01-restore-resolve3.patch", "02-resolve3-modern-perl.patch", "03-dash-safe-redirects.patch",
                         "04-tater-no-rnammer.patch"]
    tree = reconstruct(tmp_path, 1)
    assert tree_matches(tree, "upstream_blob") == []
    assert not os.path.exists(os.path.join(tree, "bin", "resolve3.pl"))
    apply(tree, patches()[0])
    assert blob(os.path.join(tree, "bin", "resolve3.pl")) == RESOLVE3_BLOB
    for p in patches()[1:4]:
        apply(tree, p)
    assert tree_matches(tree, "baseline_blob") == []
    rel1, rel2, rel3, rel4 = (int(up["release%d_last_patch" % i]) for i in (1, 2, 3, 4))
    assert (rel1, rel2, rel3, rel4) == (12, 14, 15, 21) and max(int(os.path.basename(p)[:2]) for p in patches()) > rel4
    assert [int(n[:2]) for n in names] == list(range(1, 16)) + [19, 20, 21, 23]
    for p in patches()[4:]:
        apply(tree, p)
        if int(os.path.basename(p)[:2]) == rel1:
            assert tree_matches(tree, "release1_blob") == []
        if int(os.path.basename(p)[:2]) == rel2:
            assert tree_matches(tree, "release2_blob") == []
        if int(os.path.basename(p)[:2]) == rel3:
            assert tree_matches(tree, "release3_blob") == []
        if int(os.path.basename(p)[:2]) == rel4:
            assert tree_matches(tree, "release4_blob") == []
    assert tree_matches(tree, "patched_blob") == []
    # the tracked tree is the patched state
    assert tree_matches(os.path.join(REPO, "TIGER"), "patched_blob") == []
    # the patched tree has no bash-only redirects left (dash: '&>' backgrounds the command)
    for f in os.listdir(os.path.join(tree, "bin")):
        if f.endswith(".pl"):
            assert "&>" not in open(os.path.join(tree, "bin", f), errors="replace").read(), f


def setup_script(tmp):
    """setup.sh under test; the working-tree copy runs in place (it finds patches/tiger next to itself)."""
    return export("setup.sh", os.path.join(str(tmp), "base")) if BASELINE else os.path.join(REPO, "setup.sh")


def test_setup_patches_pristine_and_baseline_trees(tmp_path):
    """CC-03, CC-04: setup.sh --patch-tiger brings a pristine upstream tree, a baseline (pre-fix setup.sh) tree and
    a release1 tree (patches 01-12, the release before the follow-up patches), a release2 tree (patches 01-14,
    7b9737f), a release3 tree (patches 01-15, the GTDB r232 archaea run) and a release4 tree (patches 01-21,
    06a51ee) to the identical patched state, is
    idempotent, and refuses an unrecognised tree without touching it."""
    setup = setup_script(tmp_path)
    env = dict(os.environ)
    for name, down_to in (("pristine", 1), ("baseline", 5), ("release1", 13), ("release2", 15), ("release3", 16),
                          ("release4", 22)):
        tree = reconstruct(tmp_path / name, down_to)
        r = run(["bash", setup, "--tiger-state", tree], env)
        assert r.stdout.strip().splitlines()[-1] == name, r.stdout + r.stderr
        r = run(["bash", setup, "--patch-tiger", tree], env)
        assert r.returncode == 0, r.stdout + r.stderr
        assert tree_matches(tree, "patched_blob") == []
        r2 = run(["bash", setup, "--patch-tiger", tree], env)
        assert r2.returncode == 0 and "already patched" in r2.stdout
    # an edited tree is refused and left as it was
    bad = reconstruct(tmp_path / "edited", 1)
    f = os.path.join(bad, "bin", "tiger.pl")
    with open(f, "a") as fh:
        fh.write("# local edit\n")
    before = blob(f)
    r = run(["bash", setup, "--patch-tiger", bad], env)
    assert r.returncode != 0 and "refusing" in (r.stdout + r.stderr)
    assert blob(f) == before and not os.path.exists(os.path.join(bad, "bin", "resolve3.pl"))


def test_setup_uses_portable_edits_and_pins_upstream(tmp_path):
    """CC-03, CC-04: setup.sh clones the pinned commit (no unpinned HEAD, no 'git log --all' search for resolve3.pl)
    and uses no GNU-only 'sed -i -E' (BSD sed reads -E as the backup suffix)."""
    text = open(setup_script(tmp_path)).read()
    assert "sed -i" not in text
    assert "git log --all" not in text
    assert 'checkout --quiet "$TIGER_COMMIT"' in text
    assert "upstream_value commit" in text


# ----------------------------------------------------------------------------- failure exit status (CC-08, L12)
def runcommand_bare_exits(text):
    return re.findall(r"failed with error message[^\n]*?;\s*exit\s*[;}]", text)


def test_runcommand_failures_exit_nonzero_in_every_tiger_script(tmp_path):
    """CC-08: no TIGER script ends a failed sub-command with a bare 'exit' (status 0); tiger.pl checks
    tigercore.pl's status and rfind.pl dies (instead of warning) when blastn or bedtools merge fails."""
    tree = tiger_tree(tmp_path)
    offenders = {}
    for f in sorted(os.listdir(os.path.join(tree, "bin"))):
        if f.endswith(".pl"):
            hits = runcommand_bare_exits(open(os.path.join(tree, "bin", f), errors="replace").read())
            if hits:
                offenders[f] = len(hits)
    assert offenders == {}
    tiger = open(os.path.join(tree, "bin", "tiger.pl")).read()
    assert re.search(r"system\(\$cmd\) == 0 or die", tiger)
    rfind = open(os.path.join(tree, "bin", "rfind.pl")).read()
    assert 'warn "Exited with error' not in rfind and 'warn "Killed by signal' not in rfind


def script_bin(tmp, scripts, stubs):
    """tmp/T/bin with the TIGER scripts under test and stand-in helper scripts {name: perl source}."""
    tree = tiger_tree(tmp)
    b = os.path.join(str(tmp), "T", "bin")
    os.makedirs(b, exist_ok=True)
    os.makedirs(os.path.join(str(tmp), "T", "db"), exist_ok=True)
    for s in scripts:
        shutil.copy2(os.path.join(tree, "bin", s), os.path.join(b, s))
    for name, src in stubs.items():
        with open(os.path.join(b, name), "w") as fh:
            fh.write(src)
        chmod_x(os.path.join(b, name))
    return b


def test_islander_subcommand_failure_exits_nonzero(tmp_path):
    """CC-08: when a sub-command inside islander.pl fails (here tater.pl, as with a missing IPC::Run3 on morty),
    islander.pl exits non-zero; upstream's RunCommand printed 'failed with error message' and exited 0."""
    b = script_bin(tmp_path, ["islander.pl"], {"tater.pl": "exit 3;\n"})
    work = tmp_path / "work"
    work.mkdir()
    write_fasta(str(work / "genome.fa"), [("c1", seq(3000))])
    r = run(["perl", os.path.join(b, "islander.pl"), "-verbose", "-tax", "A", "genome.fa"], dict(os.environ), cwd=str(work))
    assert "failed with error message" in r.stdout
    assert r.returncode != 0


def test_islander_requires_island_finder_result_per_contig(tmp_path):
    """CC-08: islander.pl fails when a contig has no in.island.gff (island_finder.pl did not complete) instead of
    silently writing an islander.gff without that contig; per-contig candidate/island counts are logged."""
    stubs = {
        "tater.pl": "open my $f, '>', 'genome.gff' or die; close $f; exit 0;\n",
        "dnaStats.pl": ("open my $f, '>', 'genome.stats' or die; print $f \"c1\\t3000\\tCir\\tScf\\nall\\t3000\\n\"; close $f;\n"
                        "mkdir 'c1'; open $f, '>', 'c1/in.fa' or die; print $f \">c1\\nACGT\\n\"; close $f;\n"
                        "open $f, '>', 'c1/in.trna.fa' or die; close $f; exit 0;\n"),
        "island_finder.pl": "print \"0 candidate islands (blast hits) initially\\n\"; exit 0;\n",
    }
    b = script_bin(tmp_path, ["islander.pl"], stubs)
    tb = make_toolbin(str(tmp_path))
    work = tmp_path / "work"
    work.mkdir()
    write_fasta(str(work / "genome.fa"), [("c1", seq(3000))])
    env = base_env(str(tmp_path), tb)
    r = run(["perl", os.path.join(b, "islander.pl"), "-verbose", "-tax", "A", "genome.fa"], env, cwd=str(work))
    assert r.returncode != 0, r.stdout[-500:]
    assert "in.island.gff is missing" in r.stderr
    # with the result present the run succeeds and reports the counts
    stubs["island_finder.pl"] = ("open my $f, '>', 'in.island.gff' or die; close $f;\n"
                                 "print \"0 candidate islands (blast hits) initially\\n\"; exit 0;\n")
    shutil.rmtree(str(work))
    work.mkdir()
    write_fasta(str(work / "genome.fa"), [("c1", seq(3000))])
    b = script_bin(tmp_path / "ok", ["islander.pl"], stubs)
    r = run(["perl", os.path.join(b, "islander.pl"), "-verbose", "-tax", "A", "genome.fa"], env, cwd=str(work))
    assert r.returncode == 0, r.stdout[-500:] + r.stderr[-500:]
    assert "Islander contig c1:" in r.stdout and os.path.exists(str(work / "islander.gff"))


def test_islander_passes_circularity_to_dnastats(tmp_path):
    """L06, CC-06: islander.pl takes -circle C|L|FILE and passes it to dnaStats.pl (default C, as upstream), so the
    contigs of a draft can be declared linear; upstream had no -circle and made every sequence circular, which
    lets island_finder.pl join the two ends of any contig."""
    stubs = {
        "tater.pl": "open my $f, '>', 'genome.gff' or die; close $f; exit 0;\n",
        "dnaStats.pl": ("open my $a, '>>', 'dnastats.args' or die; print $a \"@ARGV\\n\"; close $a;\n"
                        "open my $f, '>', 'genome.stats' or die; print $f \"c1\\t3000\\tLin\\tScf\\nall\\t3000\\n\"; close $f;\n"
                        "mkdir 'c1'; open $f, '>', 'c1/in.fa' or die; print $f \">c1\\nACGT\\n\"; close $f;\n"
                        "open $f, '>', 'c1/in.trna.fa' or die; close $f; exit 0;\n"),
        "island_finder.pl": "open my $f, '>', 'in.island.gff' or die; close $f; exit 0;\n",
    }
    b = script_bin(tmp_path, ["islander.pl"], stubs)
    env = base_env(str(tmp_path), make_toolbin(str(tmp_path)))
    for extra, want in (([], "-circle C"), (["-circle", "L"], "-circle L"), (["-circle", "genome.circle"], "-circle genome.circle")):
        work = tmp_path / ("w%d" % len(extra) + (extra[-1] if extra else ""))
        work.mkdir()
        write_fasta(str(work / "genome.fa"), [("c1", seq(3000))])
        r = run(["perl", os.path.join(b, "islander.pl"), "-tax", "A"] + extra + ["genome.fa"], env, cwd=str(work))
        assert r.returncode == 0, r.stdout[-300:] + r.stderr[-300:]
        assert want in open(str(work / "dnastats.args")).read()


def test_integrase_finder_dies_when_pfscan_cannot_run(tmp_path):
    """L12: integrase_finder.pl stops when pfscan fails (missing pftools, broken profile); upstream treated the
    failure as 'not a Xer' and kept every Xer recombinase as an island integrase, exiting 0."""
    b = script_bin(tmp_path, ["integrase_finder.pl"], {})
    tb = make_toolbin(str(tmp_path), omit=("pfscan",))
    with open(os.path.join(tb, "pfscan"), "w") as fh:
        fh.write("#!/bin/sh\necho 'pfscan: cannot open profile file' >&2\nexit 1\n")
    chmod_x(os.path.join(tb, "pfscan"))
    work = tmp_path / "work"
    work.mkdir()
    (work / "protein.faa").write_text(">p1\nMKKLLIVAVSLLAAGCSSNK\n")
    (work / "protein.domtbl").write_text("# precomputed\n")
    (work / "protein.pfam.gff").write_text(
        "c1\tPfam\tCDS\t1\t900\t.\t+\t0\tID=p1;pfam1=Phage_integrase;score1=150.0;\n")
    (work / "protein.integron.tbl").write_text("# precomputed\n")
    (work / "int_doms.txt").write_text("")
    env = base_env(str(tmp_path), tb)
    r = run(["perl", os.path.join(b, "integrase_finder.pl"), "-faa", "protein.faa", "-gff", "protein.gff", "-integron",
             "x.hmm", "-pfam", "x.hmm", "-xer", "xers.prf", "-intDoms", "int_doms.txt"], env, cwd=str(work))
    assert r.returncode != 0, r.stdout
    assert "pfscan failed" in r.stderr
    # pfscan working and reporting no Xer match: the integrase is kept
    with open(os.path.join(tb, "pfscan"), "w") as fh:
        fh.write("#!/bin/sh\ncat > /dev/null\nexit 0\n")
    r = run(["perl", os.path.join(b, "integrase_finder.pl"), "-faa", "protein.faa", "-gff", "protein.gff", "-integron",
             "x.hmm", "-pfam", "x.hmm", "-xer", "xers.prf", "-intDoms", "int_doms.txt"], env, cwd=str(work))
    assert r.returncode == 0, r.stderr
    assert "ID=p1;" in (work / "protein.phage").read_text()


# ----------------------------------------------------------------------------- replicon types (CC-34, L05, L06)
def dnastats(tmp, records, replicons=None, circle=None, complete=True):
    b = script_bin(tmp, ["dnaStats.pl"], {})
    shutil.copy2(os.path.join(REPO, "TIGER", "bin", "relAbun.pl"), os.path.join(b, "relAbun.pl"))
    db = os.path.join(str(tmp), "T", "db")
    for f in ("housekeep_enrich.txt", "foreign_enrich.txt"):
        open(os.path.join(db, f), "w").close()
    work = os.path.join(str(tmp), "work")
    os.makedirs(os.path.join(work, "protein"))
    os.makedirs(os.path.join(work, "trna"))
    write_fasta(os.path.join(work, "genome.fa"), records)
    for f in ("genome.gff", "protein/protein.domains.gff", "trna/ttm.fa"):
        open(os.path.join(work, f), "w").close()
    if replicons:
        with open(os.path.join(work, "genome.replicons"), "w") as fh:
            fh.write("".join("%s\t%s\n" % kv for kv in replicons.items()))
    args = ["perl", os.path.join(b, "dnaStats.pl")] + (["-complete"] if complete else [])
    if circle:
        with open(os.path.join(work, "genome.circle"), "w") as fh:
            fh.write("".join("%s\t%s\n" % kv for kv in circle.items()))
        args += ["-circle", "genome.circle"]
    r = run(args + ["genome"], dict(os.environ), cwd=work)
    assert r.returncode == 0, r.stdout[-400:] + r.stderr[-400:]
    rows = {}
    for ln in open(os.path.join(work, "genome.stats")):
        f = ln.rstrip("\n").split("\t")
        rows[f[0]] = {"len": f[1], "circ": f[2], "replicon": f[3]}
    return rows


def test_dnastats_types_replicons_from_assembly_evidence(tmp_path):
    """CC-34, L05: with -complete, replicon types come from the per-contig evidence file genome.replicons
    (written by run_one_genome.sh from --assembly-info replicon_type), not from bacterial size thresholds."""
    rows = dnastats(tmp_path, [("chrom", seq(300000, 1)), ("plas", seq(20000, 2))],
                    replicons={"chrom": "Chr", "plas": "Plm"})
    assert rows["chrom"]["replicon"] == "Chr" and rows["plas"]["replicon"] == "Plm"


def test_dnastats_no_size_threshold_typing_without_evidence(tmp_path):
    """CC-34: without evidence, a complete multi-replicon genome is not typed by size (upstream: <= 278 kb 'Plm',
    >= 2.58 Mb 'Chr', else 'Int', which made archaeal chromosomes 'Int' and contig fragments 'Plm');
    a single-sequence complete genome is still 'Chr'."""
    rows = dnastats(tmp_path / "multi", [("c1", seq(300000, 1)), ("c2", seq(20000, 2))])
    assert rows["c1"]["replicon"] == "Scf" and rows["c2"]["replicon"] == "Scf"
    rows = dnastats(tmp_path / "single", [("c1", seq(30000, 3))])
    assert rows["c1"]["replicon"] == "Chr"


def test_dnastats_circle_file_gives_cir_lin_codes(tmp_path):
    """L06: a per-contig -circle file (genome.circle from --assembly-info) yields the 'Cir'/'Lin' codes that
    island_finder.pl tests for; upstream wrote 'C'/'L', which read as linear."""
    rows = dnastats(tmp_path, [("c1", seq(30000, 4)), ("c2", seq(20000, 5))], circle={"c1": "circular", "c2": "linear"},
                    complete=False)
    assert rows["c1"]["circ"] == "Cir" and rows["c2"]["circ"] == "Lin"


# ----------------------------------------------------------------------------- typing (CC-37, CC-38)
TYPING_STUBS = {
    "gff2fa.pl": ("while (<>) {next if /^#/; my @f = split /\\t/; next unless @f >= 9 and $f[8] =~ /ID=([^;]+)/;"
                  " print \">$1\\nACGT\\n\"}\n"),
    "splitFa.pl": ("mkdir 'Isles'; open my $f, '<', 'isles.fa' or die; while (<$f>) {if (/^>(\\S+)/) {mkdir \"Isles/$1\"}}\n"),
    "makejobs.pl": ("opendir my $d, 'Isles' or die; my @i = sort grep {!/^\\./ and -d \"Isles/$_\"} readdir $d;\n"
                    "open my $j, '>', 'job' or die;\n"
                    "if ($ENV{STUB_JOB_FAIL}) {print $j \"false\\ncd .\\n\"; exit 0}\n"
                    "for (@i) {print $j \"printf '$_\\\\t.\\\\t.\\\\t2\\\\n' > Isles/$_/phage.txt\\n\";"
                    " print $j \"printf '$_\\\\t1\\\\t2\\\\t3\\\\t4\\\\t5\\\\t6\\\\t7\\\\t8\\\\t2\\\\n' > Isles/$_/ICE.txt\\n\"}\n"
                    "print $j \"cd .\\n\";\n"),
}
STUDY = ("c1\tTIGER\tisland\t1001\t9000\t.\t+\t.\tID=NoNick.8.K;coord=c1/1001-9000;ints=Y-Int.1:2000-3200;crossover=0;"
         "len=8000;supp=0;\n"
         "c1\tTIGER\tisland\t1\t6000\t.\t+\t.\tID=NoNick.6.R;coord=c1/1-3000+c2/1-3000;ints=Y-Int.2:100-1200;"
         "crossover=0;len=6000;supp=2;\n")


def typing(tmp, study, **env_extra):
    b = script_bin(tmp, ["typing.pl"], TYPING_STUBS)
    work = os.path.join(str(tmp), "work")
    os.makedirs(work)
    with open(os.path.join(work, "resolve3.gff"), "w") as fh:
        fh.write(study)
    env = dict(os.environ)
    env.update(env_extra)
    r = run(["perl", os.path.join(b, "typing.pl"), "resolve3.gff"], env, cwd=work)
    return r, os.path.join(work, "islesFinal.gff")


def isles(path):
    out = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        out[attrs["ID"]] = attrs
    return out


def test_phage_and_ice_strip_only_the_trailing_cross_suffix(tmp_path):
    """Patch 15: phage.pl and ice.pl name an island after its Isles/ directory minus a trailing '.x' (an island that
    gff2fa.pl writes as cross-contig or origin-spanning). Upstream's unanchored s/\\.x// removed the first '.x'
    anywhere, so an island whose target gene starts with 'x' ('N.182.xad.x', 'N.7.xerC') was reported as 'N.182ad.x'
    or 'N.7erC' and typing.pl found no result for it (archaea_mge run, 2026-11-07: GCA_000337455.1, GCA_001261915.1)."""
    tater = ("my $f = $ARGV[-1]; (my $n = $f) =~ s/.*\\///; $n =~ s/\\.fa$//;\n"
             "open my $g, '>', \"$n.gff\" or die; close $g; mkdir 'protein';\n"
             "open my $p, '>', 'protein/protein.faa' or die; close $p;\n")
    b = script_bin(tmp_path, ["phage.pl", "ice.pl"], {"tater.pl": tater})
    for f in ("PhageStructure.txt", "OtherPhage.txt", "ICEhmm.txt"):
        open(os.path.join(os.path.dirname(b), "db", f), "w").close()
    cases = (("N.182.xad.x", "N.182.xad"), ("N.2.xseAExonuc_VII_S.x", "N.2.xseAExonuc_VII_S"), ("N.5.ppaC.x", "N.5.ppaC"),
             ("N.7.xerC", "N.7.xerC"), ("N.9.K", "N.9.K"))
    for d, want in cases:
        work = tmp_path / "Isles" / d
        work.mkdir(parents=True)
        write_fasta(str(work / "genome.fa"), [("c1", seq(3000))])
        for script, out in (("phage.pl", "phage.txt"), ("ice.pl", "ICE.txt")):
            r = run(["perl", os.path.join(b, script), "genome.fa"], dict(os.environ), cwd=str(work))
            assert r.returncode == 0, "%s %s: %s%s" % (script, d, r.stdout, r.stderr)
            names = [l.split("\t")[0] for l in open(str(work / out)).read().splitlines() if not l.startswith("#")]
            assert names == [want], (script, d, names)

def test_typing_stops_when_phage_or_ice_search_fails(tmp_path):
    """CC-37: when the per-island phage/ICE job fails, typing.pl exits non-zero; upstream ran it unchecked
    ('bash job' returned the status of its final cd), typed every island 'other' and exited 0."""
    r, out = typing(tmp_path, STUDY, STUB_JOB_FAIL="1")
    assert r.returncode != 0, r.stdout
    assert "failed" in r.stderr


def test_typing_results_and_empty_input(tmp_path):
    """CC-37, L01: with working searches every island gets its phage/ICE result; an input without islands gives an
    empty islesFinal.gff (the zero-island done state) without running any search."""
    r, out = typing(tmp_path / "two", STUDY)
    assert r.returncode == 0, r.stderr
    got = isles(out)
    assert set(got) == {"NoNick.8.K", "NoNick.6.R"}
    assert got["NoNick.8.K"]["phage"] == "2" and got["NoNick.8.K"]["ice"] == "2"
    r, out = typing(tmp_path / "none", "")
    assert r.returncode == 0, r.stderr
    assert os.path.exists(out) and os.path.getsize(out) == 0
    assert not os.path.exists(os.path.join(os.path.dirname(out), "job"))


def test_typing_size_rule_sums_coordinate_segments(tmp_path):
    """CC-38: the 5-kb Reject rule uses the summed length of all coord segments; a 6-kb cross-contig island made of
    two 3-kb segments is no longer rejected as if it were 3 kb, while a genuinely short island still is."""
    short = ("c1\tTIGER\tisland\t1\t4000\t.\t+\t.\tID=NoNick.4.T;coord=c1/1-4000;ints=Y-Int.3:100-1200;crossover=0;"
             "len=4000;\n")
    r, out = typing(tmp_path, STUDY + short)
    assert r.returncode == 0, r.stderr
    got = isles(out)
    assert got["NoNick.6.R"]["typeok"] != "Reject"
    assert got["NoNick.8.K"]["typeok"] != "Reject"
    assert got["NoNick.4.T"]["typeok"] == "Reject"


# ----------------------------------------------------------------------------- patches 19-21 (GTDB r232 archaea run)
FIXTURES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures")


def island_finder_case(tmp_path, genes, hit_starts):
    """Run island_finder.pl on a synthetic 20-kb contig c1 with one tRNA gene (1001..1076, + strand), the CDS rows
    `genes` [(start, end, 'integrase' | 'integrase_no_pfam' | 'hypothetical')] and, besides the tRNA gene's hit on
    itself, one blast hit of its 3' part (37 nt) starting at each of `hit_starts` (each is the far end of a
    candidate island that starts in the tRNA gene). Returns (process, [(start, end, intList) per reported island])."""
    b = script_bin(tmp_path, ["island_finder.pl", "collectSeq.pl", "relAbun.pl"], {})
    db = os.path.join(str(tmp_path), "T", "db")
    for f in ("integrase_domain_pfams.txt", "housekeep_enrich.txt", "foreign_enrich.txt"):
        open(os.path.join(db, f), "w").close()
    work = tmp_path / "c1"
    work.mkdir()
    dna = seq(20000, 3)
    write_fasta(str(work / "in.fa"), [("c1", dna)])
    (work / "in.stats").write_text("\t".join(["c1", "20000", "Lin", "Scf", "5", "3", "0.4", "0.1", "0.1"] + ["1.0"] * 11))
    trna = ("ID=trna.1;aa=Arg;ac=CCG;a_site=37;j_site=66;seq=%s;cca=tcc;product=tRNA-Arg(CCG);questionable=;" % dna[1000:1076])
    attrs = {"integrase": "ID=g_%05d;product=integrase;annot=Y-Int.1;pfam1=Phage_integrase;score1=140.2;",
             "integrase_no_pfam": "ID=g_%05d;product=hypothetical protein;annot=Y-Int.1;",
             "hypothetical": "ID=g_%05d;product=hypothetical protein;"}
    gff = [("c1", "tRNAscan-SE2.0", "tRNA", "1001", "1076", "80.0", "+", ".", trna)]
    gff += [("c1", "Prodigal", "CDS", str(l), str(r), ".", "+", "0", attrs[kind] % (i + 1)) for i, (l, r, kind) in enumerate(genes)]
    (work / "in.gff").write_text("".join("\t".join(r) + "\n" for r in gff))
    (work / "in.domains.gff").write_text("".join(
        "c1\tpfamA\tCDS\t%d\t%d\t140.2\t+\t.\tID=g_%05d_dom1;pfam=Phage_integrase;\n" % (l + 30, r - 100, i + 1)
        for i, (l, r, kind) in enumerate(genes) if kind == "integrase"))
    hits = ["trna.1\tc1\t100.000\t76\t0\t0\t1\t76\t1001\t1076\t1e-30\t140"]
    hits += ["trna.1\tc1\t100.000\t37\t0\t0\t40\t76\t%d\t%d\t1e-10\t60.0" % (h, h + 36) for h in hit_starts]
    (work / "in.trnablast").write_text("\n".join(hits) + "\n")
    r = run(["perl", os.path.join(b, "island_finder.pl"), "in", "genome", "-nickname", "TEST", "-verbose", "-criterion",
             "score"], dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0"), cwd=str(work))
    out = str(work / "in.island.gff")
    rows = [l.rstrip("\n").split("\t") for l in open(out) if l.count("\t") >= 8] if os.path.exists(out) else []
    return r, [(x[3], x[4], re.search(r";intList=([^;]*)", x[8]).group(1)) for x in rows]


def test_island_finder_scores_spans_without_pfam_annotated_genes(tmp_path):
    """Patch 19: island_finder.pl's Foreign() divided the foreign and housekeeping enrichment sums by the number of
    Pfam-annotated genes in the span it scores, and 'Illegal division by zero' stopped islander.pl for the whole
    genome when there was none (GCA_963809035.1 in the GTDB r232 archaea run). Such a span is now scored with sums
    of 0, as resolve3.pl's own Foreign() always did. The genome reached the division through a tandem span without
    an integrase, which patch 23 no longer scores (next test); the case kept here is a candidate island whose genes,
    the integrase included, have no Pfam call."""
    r, rows = island_finder_case(tmp_path, [(3000, 4000, "integrase_no_pfam"), (5000, 6000, "hypothetical")], [9001])
    assert "division by zero" not in r.stdout + r.stderr, (r.stdout + r.stderr)[-600:]
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "1 got 9. Accepted after initial interval check" in r.stdout
    assert rows == [("1066", "9026", "Y-Int.1,")], rows


def test_island_finder_reports_no_tandem_span_without_an_integrase(tmp_path):
    """Patch 23: TandemTile() tests each part of a split of a tandem array with 'not $ints2', but IntsWithin()
    returns a hash reference, which is always true, so a span between the ends of tandem candidates that holds no
    integrase gene was scored and reported as an island of its own (25 Islander islands without an integrase in 24
    genomes of the GTDB r232 archaea run; with only hypothetical genes in the span, the division by zero of patch
    19). The test now looks at the content of the hash. Here four fragments of one tRNA gene end four tandem
    candidates; the third segment (9027..12026) holds two hypothetical genes and no integrase: upstream reported
    it alone, now it stays with the fourth segment and every reported island has an integrase."""
    genes = [(2000, 3000, "integrase"), (6000, 7000, "integrase"), (9500, 10000, "hypothetical"),
             (10500, 11500, "hypothetical"), (13000, 14000, "integrase")]
    r, rows = island_finder_case(tmp_path, genes, [5001, 9001, 12001, 16001])
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "4 got 9. Accepted after initial interval check" in r.stdout
    assert rows == [("1066", "5026", "Y-Int.1,"), ("5027", "9026", "Y-Int.1,"), ("9027", "16026", "Y-Int.1,")], rows


def resolve3_fixture(tmp, name):
    """Run resolve3.pl on a copy of tests/calling/fixtures/<name> (cut from the GTDB r232 archaea run, see its
    README.txt); returns (process, [(sequence, source, start, end, ID, coord) per island row]). The TIGER db/ tables
    are not part of the repository, so scores are not compared."""
    b = script_bin(tmp, ["resolve3.pl", "collectSeq.pl", "relAbun.pl"], {})
    work = os.path.join(str(tmp), "work")
    shutil.copytree(os.path.join(FIXTURES, name), work)
    r = run(["perl", os.path.join(b, "resolve3.pl"), "mixed", "lenient", "genome", "genome.island.merge.gff",
             "islander/islander.gff"], dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0"), cwd=work)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    attr = lambda x, k: (re.search(r"(?:^|;)%s=([^;]*)" % k, x[8]) or [None, ""])[1]
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(work, "resolve3.gff")) if l.count("\t") >= 8]
    return r, [(x[0], x[1], x[3], x[4], attr(x, "ID"), attr(x, "coord")) for x in rows]


def test_resolve3_orders_cross_contig_pieces_by_their_own_coordinates(tmp_path):
    """Patch 20: resolve3.pl's Tiger() ordered the two coordinates of each piece of a cross-contig TIGER call with
    'sort {$a <=> $b} ($2, $3)', a numeric sort applied to the regex capture variables themselves. Perl compared the
    number it had cached for $3 while reading the previous piece, so the second piece could keep left > right; its
    TIGER call then matched no island span. In GCA_030607735.1 the best-supported call (6.dtdA|argF, two pieces,
    the second on the minus strand of a shorter contig) was lost and an 'Inferred' island without a sequence name
    was written instead (the row the runner's patch 17 step removes). Both calls are now reported as TIGER wrote
    them."""
    r, rows = resolve3_fixture(tmp_path, "resolve3_piece_order")
    assert rows == [
        ("JAUWJK010000007.1", "TIGER", "30355", "34832", "GCA_030607735_1.6.dtdA|argF",
         "JAUWJK010000007.1/30355-34832+JAUWJK010000069.1/8283-6534"),
        ("JAUWJK010000103.1", "TIGER", "4019", "5558", "GCA_030607735_1.3.HYP",
         "JAUWJK010000103.1/4019-5558+JAUWJK010000087.1/6674-4959")], rows
    text = open(os.path.join(str(tmp_path), "T", "bin", "resolve3.pl")).read()
    assert not re.search(r"sort\s*\{\s*\$a\s*<=>\s*\$b\s*\}\s*\(?\s*\$\d", text)   # no numeric sort of capture variables


def test_resolve3_gives_every_island_its_own_id(tmp_path):
    """Patch 21: resolve3.pl rebuilds the ID of a cross-contig island from its summed length after its uniqueness
    bookkeeping, so that island could take the ID of another one (GCA_022865455.1: TIGER's 6.HYP on one contig and
    6.HYP.2 across two contigs both left as 6.HYP; typing.pl then cannot tell their phage/ICE results apart).
    resolve3.pl now renames the repeats itself, with the rule of the runner's patch 16 step (the island that TIGER
    gave this ID keeps it; the others take their own TIGER ID, else ID.K), and logs each rename."""
    r, rows = resolve3_fixture(tmp_path, "resolve3_repeated_ids")
    assert rows == [
        ("JALHSY010000072.1", "TIGER", "786", "6804", "GCA_022865455_1.6.HYP", "JALHSY010000072.1/6804-786"),
        ("JALHSY010000032.1", "TIGER", "5380", "6680", "GCA_022865455_1.6.HYP.2",
         "JALHSY010000032.1/5380-6680+JALHSY010000051.1/16277-11426")], rows
    assert "Renamed repeated island ID GCA_022865455_1.6.HYP to GCA_022865455_1.6.HYP.2" in r.stdout + r.stderr


def test_setup_compile_checks_every_script_the_pipeline_runs():
    """CC-04 follow-up: setup.sh's TIGER_SCRIPTS (compile-checked by --check) is the call graph of the scripts
    run_one_genome.sh runs (islander.pl, tiger.pl, resolve3.pl, typing.pl and every script they call, as
    tools/perl_hash_order.py follows it); 7e7c0d2 missed splitFa.pl (called by typing.pl)."""
    import importlib.util
    import tempfile
    spec = importlib.util.spec_from_file_location("pho", os.path.join(REPO, "tools", "perl_hash_order.py"))
    pho = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pho)
    tmp = tempfile.mkdtemp()
    try:
        bindir = export(os.path.join("TIGER", "bin"), tmp)
        setup = export("setup.sh", tmp)
        listed = set(re.search(r'TIGER_SCRIPTS="([^"]*)"', open(setup).read(), re.S).group(1).split())
        graph = set(pho.closure(bindir, pho.ENTRY))
        assert listed == graph, f"not compile-checked: {sorted(graph - listed)}; not run: {sorted(listed - graph)}"
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
