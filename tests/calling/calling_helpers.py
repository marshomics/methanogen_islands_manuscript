"""Shared helpers of the Calling leaf tests (tests/calling).

The tests run the real bin/run_one_genome.sh, run_pipeline.sh, setup.sh, cluster/make_tiger_batches.py,
bin/build_tiger_dbs.py and TIGER scripts against stand-ins for the heavy tools (tests/calling/stubs/): TIGER's
four entry points, BLAST+ (ids instead of databases), version-printing stand-ins for the tools the preflight
checks, and the downstream analysis scripts. The scenarios with the real tools are run on morty
(tests/calling/morty/, evidence in tests/calling/evidence/).

Baseline mode: with MI_CALLING_BASELINE=1 every helper hands out the files of the base commit BASE instead of
the working tree, which is how each test is shown to fail on the code the audit examined:

    MI_CALLING_BASELINE=1 python -m pytest tests/calling -m "not morty"

MI_CALLING_BASE=<commit> selects another base commit (tools/check_followups.py uses the release before the
follow-up patches).
"""
import atexit
import gzip
import os
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import io

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
# MI_CALLING_BASE overrides the base commit (default: the commit the audit examined); the follow-up checks use
# it to show that their tests fail on the release before the follow-up patches (tools/check_followups.py).
BASE = os.environ.get("MI_CALLING_BASE", "7e09a8fce30f3c93fe83c0a128ad20897509ed32")
STUBS = os.path.join(HERE, "stubs")
BASELINE = os.environ.get("MI_CALLING_BASELINE") == "1"

# downstream scripts replaced by stubs in a repository copy (run_pipeline.sh tests)
STUB_PY = ["collect_islands.py", "archaeal_replication.py", "island_reblast.py", "plot_islands.py", "cluster_islands.py", "family_occupancy.py",
           "classify_and_analyze_islands.py", "defense_islands.py", "island_replication_arcogs.py",
           "adaptive_cargo.py", "compare_groups.py", "island_rda.py", "island_betadiv.py", "island_phylo.py",
           "genome_distance.py", "island_marker_sensitivity.py", "island_genome_ecology.py",
           "island_mge_cooccurrence.py", "island_phylo_signal.py"]
STUB_SH = ["run_mge_screen.sh", "annotate_cargo.sh", "run_crispr.sh"]
# tools whose presence/version the preflight checks; stand-ins print a version line
VERSION_TOOLS = ["prokka", "tRNAscan-SE", "cmscan", "cmsearch", "barrnap", "hmmsearch", "pfscan", "bedtools",
                 "intersectBed", "blastn", "skani", "mash", "minced", "java", "genomad", "checkv", "virsorter", "prodigal",
                 "defense-finder", "amrfinder"]


def git(*args, text=True):
    r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=text)
    if r.returncode != 0:
        raise RuntimeError("git %s failed: %s" % (" ".join(args), r.stderr if text else r.stderr.decode()))
    return r.stdout


def chmod_x(path):
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def export(rel, dest_root, baseline=None):
    """Copy repository path `rel` (file or directory) as it is under test to dest_root/rel and return that path,
    or None when it does not exist in that version. baseline=None follows MI_CALLING_BASELINE."""
    baseline = BASELINE if baseline is None else baseline
    dest = os.path.join(dest_root, rel)
    if not baseline:
        src = os.path.join(REPO, rel)
        if not os.path.exists(src):
            return None
        if os.path.isdir(src):
            shutil.copytree(src, dest, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "db"), symlinks=True,
                            dirs_exist_ok=True)
        else:
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            shutil.copy2(src, dest)
        return dest
    try:
        data = git("archive", "--format=tar", BASE, "--", rel, text=False)
    except RuntimeError:
        return None
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        tf.extractall(dest_root, filter="tar") if hasattr(tarfile, "data_filter") else tf.extractall(dest_root)
    return dest if os.path.exists(dest) else None


def make_toolbin(tmp, omit=()):
    """Directory of stand-in tools for the preflight plus the functional BLAST stubs."""
    tb = os.path.join(tmp, "toolbin")
    os.makedirs(tb, exist_ok=True)
    for t in VERSION_TOOLS:
        if t in omit:
            continue
        p = os.path.join(tb, t)
        extra = ""
        if t == "prokka":
            extra = 'case "$1" in --depends) exit 0;; esac\n'
        with open(p, "w") as fh:
            fh.write("#!/bin/sh\n# stand-in for %s (tests/calling)\n%secho \"%s 0.0 (stub; INFERNAL HMMER pftools)\"\n"
                     % (t, extra, t))
        chmod_x(p)
    for t in ("makeblastdb", "blastdbcmd", "blastdb_aliastool"):
        if t not in omit:
            shutil.copy2(os.path.join(STUBS, "tools", t), os.path.join(tb, t))
    py = os.path.join(tb, "python3")
    if not os.path.exists(py):
        os.symlink(sys.executable, py)
    return tb


def make_tigerbin(tmp):
    """Copy of the stub TIGER bin (islander.pl, tiger.pl, resolve3.pl, typing.pl, bundled binaries)."""
    d = os.path.join(tmp, "TIGER_stub", "bin")
    shutil.copytree(os.path.join(STUBS, "tiger"), d)
    return d


SYSTEM_DIRS = ["/usr/bin", "/bin", "/usr/sbin", "/sbin"]
# every tool a stand-in replaces; a clean environment must find no other copy of these names
STUBBED_TOOLS = frozenset(VERSION_TOOLS) | {"makeblastdb", "blastdbcmd", "blastdb_aliastool"}
# thread pools vs h_vmem, as the pipeline's job scripts set them (CC-26): a Python child that imports numpy
# (bin/build_tiger_dbs.py, ...) exits 1 at load on a many-core host under a virtual-memory limit without them
CLEAN_ENV_THREAD_CAPS = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                         "MALLOC_ARENA_MAX": "4"}
_SYSTEM_BIN = []


def system_bin():
    """The system directories as one directory of symlinks, without the stubbed tools (first occurrence wins, as on
    PATH). Some hosts install BLAST+, HMMER, Infernal or pftools under /usr/bin (morty's compute nodes do); on PATH
    directly, those copies would stand in for an omitted tool and for the stubs. Built once per test process."""
    if not _SYSTEM_BIN:
        d = tempfile.mkdtemp(prefix="mi_sysbin_")
        atexit.register(shutil.rmtree, d, True)
        seen = set()
        for sd in SYSTEM_DIRS:
            try:
                names = sorted(os.listdir(sd))
            except OSError:
                continue
            for n in names:
                p = os.path.join(sd, n)
                if n in seen or n in STUBBED_TOOLS or not (os.path.isfile(p) and os.access(p, os.X_OK)):
                    continue
                os.symlink(p, os.path.join(d, n))
                seen.add(n)
        _SYSTEM_BIN.append(d)
    return _SYSTEM_BIN[0]


def base_env(tmp, toolbin, tigerbin=None, perl5=True, **extra):
    """A clean environment: stand-in tools first (toolbin/python3 is this Python), then the system tools only (minus
    every stubbed name, see system_bin), so neither the real tools of a conda environment nor system copies of
    pfscan, BLAST+, ... can stand in for a stub or a missing tool. Thread pools are capped as in the pipeline's job
    scripts; values in ``extra`` win."""
    tmpdir = os.path.join(tmp, "tmpdir")
    os.makedirs(tmpdir, exist_ok=True)
    path = [toolbin] + ([tigerbin] if tigerbin else []) + [system_bin()]
    env = {"PATH": os.pathsep.join(path), "HOME": os.environ.get("HOME", tmp), "LANG": "C", "LC_ALL": "C",
           "TMPDIR": tmpdir, "STUB_LOG": os.path.join(tmp, "stub.log"), **CLEAN_ENV_THREAD_CAPS}
    if perl5:
        env["PERL5LIB"] = os.path.join(STUBS, "perl5")
    env.update({k: str(v) for k, v in extra.items()})
    return env


def write_fasta(path, records, gz=False, final_newline=True, crlf=False, width=60):
    nl = "\r\n" if crlf else "\n"
    parts = []
    for name, seq in records:
        parts.append(">" + name)
        parts.extend(seq[i:i + width] for i in range(0, len(seq), width))
    text = nl.join(parts) + (nl if final_newline else "")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    if gz:
        with gzip.open(path, "wb") as fh:
            fh.write(text.encode())
    else:
        with open(path, "w", newline="") as fh:
            fh.write(text)
    return path


def seq(n, seed=0):
    """Deterministic pseudo-random DNA."""
    out, x = [], 12345 + seed
    for _ in range(n):
        x = (1103515245 * x + 12345) % (1 << 31)
        out.append("ACGT"[(x >> 16) & 3])
    return "".join(out)


def stub_db(tmp, name, ids, manifest_rows=None):
    """A stub BLAST DB (ids only). manifest_rows: list of accessions for <db>.members.tsv (None: no manifest)."""
    d = os.path.join(tmp, "db")
    os.makedirs(d, exist_ok=True)
    prefix = os.path.join(d, name)
    with open(prefix + ".ids", "w") as fh:
        fh.write("".join(i + "\n" for i in ids))
    open(prefix + ".nsq", "w").close()
    if manifest_rows is not None:
        with open(prefix + ".members.tsv", "w") as fh:
            fh.write("accession\tsource_file\tsha256\tn_contigs\n")
            fh.write("".join("%s\t-\t-\t1\n" % a for a in manifest_rows))
    return prefix


def run(cmd, env, cwd=None, timeout=300):
    return subprocess.run(cmd, env=env, cwd=cwd, capture_output=True, text=True, timeout=timeout)


def read_kv(path):
    kv = {}
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if "\t" in ln:
                k, v = ln.split("\t", 1)
                if k != "key":
                    kv[k] = v
    return kv


def read_tsv(path):
    with open(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    return [dict(zip(lines[0], r)) for r in lines[1:]] if lines else []


def calls(env, name=None):
    """Stub invocations recorded in $STUB_LOG: dicts with name, cwd, args."""
    p = env["STUB_LOG"]
    out = []
    if os.path.exists(p):
        for ln in open(p):
            parts = ln.rstrip("\n").split("\t")
            if len(parts) == 3:
                rec = {"name": parts[0], "cwd": parts[1], "args": parts[2].split("\x1f") if parts[2] else []}
                if name is None or rec["name"] == name:
                    out.append(rec)
    return out


THREAD_CAPS = {"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "MALLOC_ARENA_MAX": "4",
               "JAVA_TOOL_OPTIONS": "-XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g"}


def env_seen(path):
    """(name, {key: value}) per stub call logged through STUB_ENV_LOG/STUB_ENV_KEYS."""
    out = []
    if os.path.exists(path):
        for ln in open(path):
            parts = ln.rstrip("\n").split("\t")
            out.append((parts[0], dict(p.split("=", 1) for p in parts[1:] if "=" in p)))
    return out


def export_precedes_python(path):
    """True when the script exports the thread caps before any non-comment line that runs python3."""
    lines = open(path).read().splitlines()
    exp = next((i for i, l in enumerate(lines) if l.lstrip().startswith("export OPENBLAS_NUM_THREADS=")), None)
    py = next((i for i, l in enumerate(lines) if "python3" in l and not l.lstrip().startswith("#")), len(lines))
    return exp is not None and exp < py


def opt_value(args, key):
    return args[args.index(key) + 1] if key in args and args.index(key) + 1 < len(args) else None


def gff_rows(path):
    if not os.path.exists(path):
        return None
    return sum(1 for l in open(path) if not l.startswith("#") and len(l.rstrip("\n").split("\t")) >= 9)


def make_repo_copy(tmp):
    """Copy of the repository code run_pipeline.sh needs, with stubs for every downstream script (so the driver is
    tested against the contract, not against other leaves' code). Returns the copy's root."""
    root = os.path.join(tmp, "repo")
    os.makedirs(os.path.join(root, "bin"), exist_ok=True)
    for rel in ("run_pipeline.sh", "setup.sh", "patches", "bin/run_one_genome.sh", "bin/build_tiger_dbs.py", "bin/dedup_island_ids.py",
                "bin/drop_unplaced_islands.py",
                "cluster", "environment.yml", "refs"):
        export(rel, root)
    export("bin/mi_common", root, baseline=False)    # foundation module (unchanged since BASE)
    for s in STUB_PY:
        shutil.copy2(os.path.join(STUBS, "scripts", "stub_script.py"), os.path.join(root, "bin", s))
    for s in STUB_SH:
        shutil.copy2(os.path.join(STUBS, "scripts", "stub_step.sh"), os.path.join(root, "bin", s))
    for dp, _, fs in os.walk(root):
        for f in fs:
            if f.endswith((".sh", ".py", ".pl")):
                chmod_x(os.path.join(dp, f))
    return root
