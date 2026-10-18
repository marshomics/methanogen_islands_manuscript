"""Contract-format inputs derived from the June 2026 run tables (tests/fixtures/june; never edited).

The June tables predate contract revision 1, so tests convert them in a temporary directory:

* genome table: status 'completed' with >= 1 island -> ok, 'completed' with 0 islands -> no_islands,
  'MISSING_islesFinal' -> no_islands (L01: TIGER wrote no islesFinal.gff for genomes without islands);
  genome_length_bp is left empty where the June table has none (compare_groups.py then takes the metadata
  genome_size, and says so).
* families: the June island_families.tsv lists one accession per bare island_id (CS-00). The audit's
  provisional correction assigns every called island the family of its island_id (the 35 clustered ids);
  island sequences are not in the bundle, so this is the best available stand-in for re-clustering.
* identifiers: 28 of the 76 June island_ids contain '|' (TIGER target names such as 'HYP|DUF11'), which
  contract section 1 forbids (keys.island_uid() rejects it). collect_islands.py (Aggregation leaf) now writes
  safe ids: '|' -> '_', whitespace runs -> '_', then '__' collapsed to '_', keeping TIGER's id in
  tiger_island_id. Every derived table applies exactly that rule (sid(); no collisions arise in June), and
  island_calls.tsv gets the island_uid and tiger_island_id columns of the new format.
* island_calls.tsv: pct_support is renamed supp_pct_of_genome_max (Aggregation interface).
* island_reference_status.tsv stays in the June (pre-contract) format, ids made safe; family_occupancy.py reads
  it only through its explicit --legacy-status path (the contract table has site_state, ref_accession, ...).
"""
import re
import os
import shutil

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin")
JUNE = os.path.join(REPO, "tests", "fixtures", "june", "output")
RESULTS = os.path.join(JUNE, "results")
COMPARE = os.path.join(JUNE, "compare")
METADATA = os.path.join(REPO, "nanopore_metadata_cds.txt")
BASE_COMMIT = "7e09a8fce30f3c93fe83c0a128ad20897509ed32"


def read(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]
    return df.apply(lambda col: col.str.replace("\r", "", regex=False).str.strip())


def sid(x):
    """June island id -> the id collect_islands.py writes: '|' -> '_', whitespace runs -> '_', '__' -> '_'."""
    s = re.sub(r"\s+", "_", str(x).replace("|", "_"))
    while "__" in s:
        s = s.replace("__", "_")
    return s


def sanitise_ids(df, cols):
    out = df.copy()
    for c in cols:
        out[c] = out[c].map(sid)
    return out


def genome_table(dest):
    s = read(os.path.join(RESULTS, "island_summary_per_genome.tsv"))
    n = pd.to_numeric(s["n_islands"], errors="coerce").fillna(0).astype(int)
    st = []
    for status, k in zip(s["status"], n):
        if status == "completed":
            st.append("ok" if k > 0 else "no_islands")
        elif status == "MISSING_islesFinal":
            st.append("no_islands")
        else:
            raise ValueError(status)
    out = s.copy()
    out["status"] = st
    out["n_islands"] = n.astype(str)
    path = os.path.join(dest, "island_summary_per_genome.tsv")
    out.to_csv(path, sep="\t", index=False)
    return path


def results_dir(dest):
    """A results directory with the June calls/genes and a contract-format genome table."""
    os.makedirs(dest, exist_ok=True)
    raw = read(os.path.join(RESULTS, "island_calls.tsv"))
    calls = sanitise_ids(raw, ["island_id"])
    assert not calls.duplicated(["accession", "island_id"]).any()
    calls.insert(0, "island_uid", calls["accession"] + "__" + calls["island_id"])
    calls["tiger_island_id"] = raw["island_id"]
    calls = calls.rename(columns={"pct_support": "supp_pct_of_genome_max"})
    calls.to_csv(os.path.join(dest, "island_calls.tsv"), sep="\t", index=False)
    for f, cols in (("island_genes.tsv", ["island_id"]), ("island_presence_absence.tsv", ["island_id"]),
                    ("island_reference_status.tsv", ["island_id"])):
        t = read(os.path.join(RESULTS, f))
        t = sanitise_ids(t, [c for c in cols if c in t.columns])
        t.to_csv(os.path.join(dest, f), sep="\t", index=False)
    genome_table(dest)
    return dest


def corrected_families(dest):
    """island_families.tsv keyed by island_uid (provisional: family of the island's island_id) + matrix."""
    os.makedirs(dest, exist_ok=True)
    f = sanitise_ids(read(os.path.join(RESULTS, "families", "island_families.tsv")), ["island_id"])
    fam_of_id = dict(zip(f["island_id"], f["family_id"]))
    c = sanitise_ids(read(os.path.join(RESULTS, "island_calls.tsv")), ["island_id"])
    fam = pd.DataFrame({"island_uid": c["accession"] + "__" + c["island_id"], "accession": c["accession"],
                        "island_id": c["island_id"], "family_id": c["island_id"].map(fam_of_id),
                        "length_bp": c["length_bp"]})
    fam["family_size"] = fam.groupby("family_id")["island_uid"].transform("size")
    fam["family_n_genomes"] = fam.groupby("family_id")["accession"].transform("nunique")
    fam = fam.sort_values(["family_id", "island_uid"])
    fp = os.path.join(dest, "island_families.tsv")
    fam.to_csv(fp, sep="\t", index=False)
    pa = (pd.crosstab(fam["family_id"], fam["accession"]) > 0).astype(int).reset_index()
    mp = os.path.join(dest, "family_presence_absence.tsv")
    pa.to_csv(mp, sep="\t", index=False)
    return fp, mp


def bundled_family_matrix():
    return os.path.join(RESULTS, "families", "family_presence_absence.tsv")


def metadata_without_crlf(dest):
    p = os.path.join(dest, "metadata.tsv")
    with open(METADATA, newline="") as fh:
        txt = fh.read().replace("\r\n", "\n")
    with open(p, "w") as fh:
        fh.write(txt if txt.endswith("\n") else txt + "\n")
    return p


def git_show(relpath, commit=BASE_COMMIT):
    """Content of ``relpath`` at ``commit``, or None when no repository with that commit is reachable.

    Tries the repository git finds from REPO (honours GIT_DIR/GIT_WORK_TREE, as the gate commands set them) and
    then the separate git directory layout used in the sandbox (<REPO>/../mi_gitdir).
    """
    import subprocess
    cmds = [["git", "-C", REPO, "show", f"{commit}:{relpath}"]]
    alt = os.path.join(os.path.dirname(REPO), "mi_gitdir")
    if os.path.isdir(alt):
        cmds.append(["git", "--git-dir", alt, "show", f"{commit}:{relpath}"])
    for cmd in cmds:
        try:
            p = subprocess.run(cmd, capture_output=True, text=True)
        except OSError:
            return None
        if p.returncode == 0:
            return p.stdout
    return None


def baseline_script(name, dest):
    """Write the baseline (commit BASE_COMMIT) version of bin/<name> into dest/bin (with mi_common next to it)."""
    txt = git_show(f"bin/{name}")
    if txt is None:
        return None
    b = os.path.join(dest, "bin")
    os.makedirs(b, exist_ok=True)
    path = os.path.join(b, name)
    with open(path, "w") as fh:
        fh.write(txt)
    for extra in ("plot_extras.py",):
        src = os.path.join(BIN, extra)
        if os.path.exists(src) and not os.path.exists(os.path.join(b, extra)):
            shutil.copyfile(src, os.path.join(b, extra))
    if not os.path.exists(os.path.join(b, "mi_common")):
        shutil.copytree(os.path.join(BIN, "mi_common"), os.path.join(b, "mi_common"))
    return path


def contig_map(dest):
    """contig<TAB>accession for the June re-BLAST subjects ('<accession>_c<k>', as in the assemblies' headers)."""
    import re
    acc = set(read(os.path.join(RESULTS, "island_summary_per_genome.tsv"))["accession"])
    subj = set(read(os.path.join(RESULTS, "island_reference_status.tsv"))["ref_subject"])
    rows = []
    for s in sorted(subj):
        m = re.match(r"^(.*)_c\d+$", s)
        if not m or m.group(1) not in acc:
            raise ValueError(s)
        rows.append((s, m.group(1)))
    p = os.path.join(dest, "contig_map.tsv")
    pd.DataFrame(rows, columns=["contig", "accession"]).to_csv(p, sep="\t", index=False)
    return p


# ---------------------------------------------------------------------------------------- test helpers
def run(script, args, env=None, cwd=None):
    """Run a pipeline script with this interpreter; returns CompletedProcess (text)."""
    import subprocess
    import sys
    e = dict(os.environ)
    e.setdefault("MPLBACKEND", "Agg")
    if env:
        e.update(env)
    return subprocess.run([sys.executable, script] + [str(a) for a in args], capture_output=True, text=True,
                          env=e, cwd=cwd)


def script_for(impl, name, tmp_path):
    """Path of bin/<name> for impl 'fixed' (this tree) or 'baseline' (commit BASE_COMMIT); skips if unavailable."""
    import pytest
    if impl == "fixed":
        return os.path.join(BIN, name)
    p = baseline_script(name, str(tmp_path / "baseline"))
    if p is None:
        pytest.skip("baseline commit %s not reachable from this checkout" % BASE_COMMIT[:12])
    return p


def import_script(impl, name, tmp_path):
    """Import bin/<name> (fixed) or its baseline version as a module object."""
    import importlib.util
    import sys
    path = script_for(impl, name, tmp_path)
    mod_name = ("baseline_" if impl == "baseline" else "fixed_") + name[:-3]
    spec = importlib.util.spec_from_file_location(mod_name, path)
    mod = importlib.util.module_from_spec(spec)
    saved = list(sys.path)
    sys.path.insert(0, os.path.dirname(path))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path[:] = saved          # a baseline directory must never shadow the fixed modules later on
    return mod


def impl_params():
    """'fixed' must pass; 'baseline' must fail (strict xfail: the test demonstrates the baseline defect)."""
    import pytest
    return ["fixed", pytest.param("baseline", marks=pytest.mark.xfail(strict=True, reason="baseline defect"))]


def svg_texts(path):
    import re
    with open(path) as fh:
        return re.findall(r"<text[^>]*>(.*?)</text>", fh.read(), flags=re.S)
