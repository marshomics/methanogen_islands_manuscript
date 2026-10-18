"""Shared builders and runners for tests/defense (synthetic DefenseFinder/GFF/island inputs, script runner).

Scripts are run from MI_DEFENSE_IMPL_BIN (default: the repository's bin/). tests/defense/baseline_check.py points it
at the baseline scripts (git show <base>:bin/...) to show that the must-fix tests fail on the audited code.
"""
import functools
import gzip
import os
import re
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(HERE, "data")


def impl_bin():
    return os.environ.get("MI_DEFENSE_IMPL_BIN") or os.path.join(REPO, "bin")


def is_baseline():
    return bool(os.environ.get("MI_DEFENSE_IMPL_BIN"))


@functools.lru_cache(maxsize=None)
def script_help(script):
    p = subprocess.run([sys.executable, os.path.join(impl_bin(), script), "--help"], capture_output=True, text=True)
    return p.stdout + p.stderr


def supports(script, option):
    return option in script_help(script)


def run_script(script, args, check=False, env=None):
    """Run bin/<script> with the options it supports; returns CompletedProcess."""
    cmd = [sys.executable if script.endswith(".py") else "bash", os.path.join(impl_bin(), script)] + list(args)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if check and p.returncode != 0:
        raise AssertionError(f"{script} exited {p.returncode}\nSTDOUT:\n{p.stdout[-3000:]}\nSTDERR:\n{p.stderr[-3000:]}")
    return p


def opt(script, option, value=None):
    """[option, value] when the implementation supports the option, else []."""
    if not supports(script, option):
        return []
    return [option] if value is None else [option, str(value)]


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def read_commented(path):
    """TSV whose leading '#' lines are comments (hmms/*.tsv panels)."""
    import io
    with open(path) as fh:
        body = "".join(line for line in fh if not line.startswith("#"))
    return pd.read_csv(io.StringIO(body), sep="\t", dtype=str, keep_default_na=False)


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return str(path)


# ------------------------------------------------------------------------------- synthetic defense data
def gff_line(contig, start, end, attrs, ftype="CDS", strand="+"):
    return f"{contig}\tProdigal:002006\t{ftype}\t{start}\t{end}\t.\t{strand}\t0\t{attrs}\n"


def write_gff(path, contigs, cds, fasta=None, gz=False):
    """contigs: {name: length}; cds: [(contig, start, end, attrs)]; fasta: {name: sequence} for ##FASTA."""
    op = gzip.open if gz else open
    with op(path, "wt") as fh:
        fh.write("##gff-version 3\n")
        for c, L in contigs.items():
            fh.write(f"##sequence-region {c} 1 {L}\n")
        for c, s, e, a in cds:
            fh.write(gff_line(c, s, e, a))
        if fasta:
            fh.write("##FASTA\n")
            for n, seq in fasta.items():
                fh.write(f">{n}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
    return str(path)


DF_HEADER = ["sys_id", "type", "subtype", "activity", "sys_beg", "sys_end", "protein_in_syst", "genes_count",
             "name_of_profiles_in_sys", "genome", "country", "location"]


def df_row(genome, sys_id, typ, subtype, activity, prots, country="gabon", location="african"):
    return [sys_id, typ, subtype, activity, prots[0], prots[-1], ",".join(prots), len(prots), "x", genome, country, location]


def genome_table(path, rows):
    """rows: [(accession, status, n_islands, genome_length_bp)]"""
    return write_tsv(path, ["genome", "accession", "status", "n_islands", "genome_length_bp"],
                     [(a, a, s, n, L) for a, s, n, L in rows])


def island_calls(path, rows):
    """rows: [(accession, island_id, replicon, start, end, mge_class)]"""
    return write_tsv(path, ["genome", "accession", "replicon", "start", "end", "island_id", "mge_class"],
                     [(a, a, r, s, e, i, c) for a, i, r, s, e, c in rows])


def defense_inputs(tmp, n_genomes=6, alias_style="prokka"):
    """A small realistic DefenseFinder + Prokka-GFF data set.

    Genome Gk (k = 0..n-1) has one 20 kb contig named '1' in the GFF and 'Gk_c1' in the island calls (re-headered,
    same length), CDS every 600 bp, gene symbols (Name=/gene=) on ~half of the CDS. Every genome carries:
      * an RM_Type_I system of 4 genes; in even genomes 3 of them inside island I1 (8000-12000), else off-island;
      * a Gabija system of 2 genes off-island;
      * in genomes 0 and 1 an Anti_CRISPR (Antidefense) protein inside the island;
    Odd genomes have no islands except G1 (to keep a zero-island and an island genome per species)."""
    gdir = os.path.join(tmp, "gff")
    os.makedirs(gdir, exist_ok=True)
    df_rows, calls, gt = [], [], []
    for k in range(n_genomes):
        g = f"G{k}"
        cds = []
        for j in range(30):
            s = 200 + j * 600
            lt = f"{g}_{j + 1:05d}"
            attrs = f"ID={lt};locus_tag={lt}"
            if j % 2 == 0:
                attrs = f"ID={lt};Name=hsd{chr(65 + j % 26)};gene=hsd{chr(65 + j % 26)};locus_tag={lt}"
            cds.append(("1", s, s + 450, attrs + ";product=protein"))
        write_gff(os.path.join(gdir, g + ".gff"), {"1": 20000}, cds)
        rm = [f"{g}_{j:05d}" for j in (14, 15, 16, 23)] if k % 2 == 0 else [f"{g}_{j:05d}" for j in (2, 3, 4, 5)]
        df_rows.append(df_row(g, f"{g}_RM_Type_I_1", "RM", "RM_Type_I", "Defense", rm))
        df_rows.append(df_row(g, f"{g}_Gabija_2", "Gabija", "Gabija", "Defense", [f"{g}_00026", f"{g}_00027"]))
        if k in (0, 1):
            df_rows.append(df_row(g, f"{g}_Anti_CRISPR_3", "Anti_CRISPR", "acriii1", "Antidefense", [f"{g}_{14 + 4:05d}"]))
        has_isl = (k % 2 == 0) or k == 1
        if has_isl:
            calls.append((g, "I1", f"{g}_c1", 8000, 12000, "phage_plasmid" if k < 2 else "plasmid"))
        gt.append((g, "ok" if has_isl else "no_islands", 1 if has_isl else 0, 20000))
    paths = {
        "defensefinder": write_tsv(os.path.join(tmp, "df.tsv"), DF_HEADER, df_rows),
        "gff_dir": gdir,
        "island_calls": island_calls(os.path.join(tmp, "island_calls.tsv"), calls),
        "genome_table": genome_table(os.path.join(tmp, "genomes.tsv"), gt),
        "replicon_summary": write_tsv(os.path.join(tmp, "replicons.tsv"),
                                      ["genome", "accession", "replicon", "replicon_length_bp"],
                                      [(f"G{k}", f"G{k}", f"G{k}_c1", 20000) for k in range(n_genomes)]),
        "metadata": write_tsv(os.path.join(tmp, "meta.tsv"), ["accession", "species", "location", "gc"],
                              [(f"G{k}", "smithii" if k < n_genomes // 2 else "intestini",
                                ["gabon", "germany"][k % 2], 30 + k / 10) for k in range(n_genomes)]),
    }
    return paths


def defense_cli(paths, outdir, extra=()):
    """Command line for defense_islands.py that both the baseline and the fixed script accept."""
    s = "defense_islands.py"
    a = ["--defensefinder", paths["defensefinder"], "--gff-dir", paths["gff_dir"], "--island-calls",
         paths["island_calls"], "--outdir", outdir]
    for k, o in (("replicon_summary", "--replicon-summary"), ("metadata", "--metadata"),
                 ("island_classification", "--island-classification")):
        if paths.get(k):
            a += [o, paths[k]]
    a += opt(s, "--genome-table", paths.get("genome_table")) if paths.get("genome_table") else []
    a += opt(s, "--allow-missing-metadata")
    for o, v in (("--permutations", 199), ("--bootstrap", 100)):
        a += opt(s, o, v)
    return a + list(extra)


# ------------------------------------------------------------------------------- SVG helpers
def svg_bar_fills(svg_path):
    """[(gid, fill colour)] of the bars of a horizontal bar chart, in drawing order.

    Uses the gid 'bar__<direction>__<subtype>' when present (fixed script); otherwise the filled patches inside the
    axes in drawing order (baseline), skipping the axes background."""
    txt = open(svg_path).read()
    out = []
    for m in re.finditer(r'<g id="(bar__[^"]+)">\s*<path[^>]*style="([^"]*)"', txt):
        fill = re.search(r"fill:\s*(#[0-9a-fA-F]{6})", m.group(2))
        out.append((m.group(1), fill.group(1).lower() if fill else ""))
    if out:
        return out
    axes = txt.split('<g id="axes_1">', 1)[1]
    for m in re.finditer(r'<g id="(patch_\d+)">\s*<path[^>]*style="([^"]*)"', axes):
        fill = re.search(r"fill:\s*(#[0-9a-fA-F]{6})", m.group(2))
        if fill and fill.group(1).lower() != "#ffffff":
            out.append((m.group(1), fill.group(1).lower()))
    return out


def svg_point_counts(svg_path):
    """Number of scatter points per PathCollection / 'points_*' group (one point per genome in fig_def_08)."""
    txt = open(svg_path).read()
    starts = [m.start() for m in re.finditer(r'<g id="', txt)] + [len(txt)]
    counts = {}
    for i, m in enumerate(re.finditer(r'<g id="((?:PathCollection_\d+)|(?:points_[^"]+))"', txt)):
        nxt = min(x for x in starts if x > m.start())
        counts[m.group(1)] = txt[m.start():nxt].count("<use ")
    return counts
