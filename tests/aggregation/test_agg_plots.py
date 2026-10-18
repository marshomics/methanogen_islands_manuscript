"""plot_islands.py / plot_extras.py: count model for island load vs genome size (CC-28), family-level size test
(CC-29), relabelled GC/Pfam panel (CC-30), figure failure accounting and class colours (CC-31), Wilson intervals
for empty groups (CC-32), the no-SciPy Spearman fallback (CC-33), raw support (CC-11), CDS denominators
(CC-15), and the interface of contract sections 2-4 (genome table, metadata joins, domain labels)."""
import os
import re

import numpy as np
import pandas as pd
import pytest

from agg_helpers import JUNE, load_module, read_table, run_script

SIZES = [int(x) for x in np.linspace(1.6e6, 3.0e6, 14)]
NISL = [0, 1, 2, 0, 3, 2, 4, 1, 5, 3, 0, 2, 6, 4]
TYPES = ["phage", "other", "other", "ICE"]
SITES = [("tRNA/tmRNA", "tRNA-Leu"), ("protein/other", "DUF1"), ("tRNA/tmRNA", "tRNA-Arg"), ("NA", "")]


def make_results(d, replicon_pct=True):
    os.makedirs(d, exist_ok=True)
    g_rows, c_rows, r_rows, gene_rows = [], [], [], []
    k = 0
    for i, (size, n) in enumerate(zip(SIZES, NISL)):
        acc = "G%02d" % (i + 1)
        tot = 0
        for j in range(n):
            t = TYPES[k % 4]
            sc, site = SITES[k % 4]
            L = 8000 + 3700 * ((k * 7) % 11) + (20000 if t == "phage" else 0)
            tot += L
            c_rows.append({"genome": acc, "accession": acc, "island_id": "%s.%d.%s" % (acc, j + 1, t.upper()),
                           "replicon": acc + "_c1", "start": 1000 + 100000 * j, "end": 1000 + 100000 * j + L - 1,
                           "length_bp": L, "type_class": t, "source_class": ["both", "TIGER", "Islander"][k % 3],
                           "site_class": sc, "site": site, "score": 10 + k % 7, "supp": 1 + k % 9,
                           "supp_pct_of_genome_max": "100.00" if j == 0 else "50.00", "crossover": 0.1 * (k % 5),
                           "delta_GC": -0.01 * (k % 6), "foreign": 0.05 * (k % 4), "n_cds": 10 + k % 5,
                           "n_genes": 12 + k % 5, "n_hypothetical": 4 + k % 3, "qc_pass": "1",
                           "functional_tags": "integrase;RM" if k % 2 else "integrase"})
            gene_rows.append({"accession": acc, "island_id": c_rows[-1]["island_id"], "category": ["RM", "TA", "integrase", "hypothetical"][k % 4]})
            k += 1
        g_rows.append({"accession": acc, "genome": acc, "status": "ok" if n else "no_islands", "n_islands": n,
                       "n_rejected": 1 if i % 5 == 0 else 0, "genome_length_bp": size,
                       "islands_per_Mb": round(n / (size / 1e6), 4), "pct_genome_in_islands": round(100 * tot / size, 3)})
        r = {"accession": acc, "replicon": acc + "_c1", "replicon_length_bp": size, "replicon_type": "Chr",
             "replicon_type_source": "assembly_info"}
        if replicon_pct:
            r["pct_replicon_in_islands"] = round(100 * tot / size, 3)
        r_rows.append(r)
    g_rows.append({"accession": "G99", "genome": "G99", "status": "failed", "n_islands": 0, "n_rejected": 0,
                   "genome_length_bp": "", "islands_per_Mb": "", "pct_genome_in_islands": ""})
    for name, rows in (("island_summary_per_genome", g_rows), ("island_calls", c_rows), ("replicon_summary", r_rows),
                       ("island_genes", gene_rows)):
        pd.DataFrame(rows).to_csv(os.path.join(d, name + ".tsv"), sep="\t", index=False)
    return d


def plots(results, outdir, *extra, check=False):
    return run_script("plot_islands.py", "--results", results, "--outdir", outdir, *extra, check=check)


def svg_text(path):
    with open(path, encoding="utf-8") as fh:
        return re.sub(r"\s+", " ", fh.read())


@pytest.fixture(scope="module")
def default_run(tmp_path_factory):
    d = tmp_path_factory.mktemp("plots")
    res = make_results(str(d / "results"))
    out = str(d / "plots")
    p = plots(res, out)
    return {"results": res, "out": out, "proc": p}


@pytest.fixture(scope="module")
def june_plots(tmp_path_factory):
    """plot_islands.py on the June results tables (written by the baseline collect_islands.py)."""
    out = str(tmp_path_factory.mktemp("june_plots"))
    p = plots(os.path.join(JUNE, "results"), out)
    return {"out": out, "proc": p}


# ------------------------------------------------------------------ CC-28
def test_load_vs_size_is_a_count_model_including_zeros(default_run):
    """CC-28: bio_10 is n_islands ~ log2(genome size) with a log(genome length) offset (Poisson/NB GLM, written
    to bio_10_load_vs_genome_size_glm.tsv), fitted over every analysed genome including the 3 zero-island
    genomes (status no_islands) and excluding the failed one; the islands-per-Mb vs genome size regression is
    gone. The coefficient matches an independent statsmodels fit."""
    import statsmodels.api as sm
    assert default_run["proc"].returncode == 0, default_run["proc"].stderr[-2000:]
    out = default_run["out"]
    tab = read_table(os.path.join(out, "bio_10_load_vs_genome_size_glm.tsv"))
    row = tab[tab["term"].str.contains("log2_genome_Mb")].iloc[0]
    assert int(row["n"]) == 14 and "offset" in row["model"]
    if row["family"].lower().startswith("poisson"):
        X = sm.add_constant(np.log2(np.array(SIZES) / 1e6))
        fit = sm.GLM(np.array(NISL), X, family=sm.families.Poisson(), offset=np.log(SIZES)).fit()
        assert float(row["estimate"]) == pytest.approx(fit.params[1], rel=1e-5)
        assert float(row["rate_ratio"]) == pytest.approx(np.exp(fit.params[1]), rel=1e-5)
    svg = svg_text(os.path.join(out, "bio_10_load_vs_genome_size.svg"))
    assert "islands per Mb" not in svg and "offset log(genome length)" in svg and "3 with 0 islands" in svg
    assert "n=14, 3 with 0" in svg_text(os.path.join(out, "bio_03_island_load.svg"))


# ------------------------------------------------------------------ CC-29
def test_size_test_is_not_run_on_islands(default_run):
    """CC-29: without island families the phage-vs-other size ECDF shows n and the non-independence instead of
    an island-level KS p-value (baseline: 'phage vs other KS p=...' over all islands)."""
    svg = svg_text(os.path.join(default_run["out"], "bio_09_size_ecdf.svg"))
    assert "KS p" not in svg and "no test shown" in svg and "are not independent" in svg


def test_size_test_uses_one_value_per_family(tmp_path):
    """CC-29: with --families the KS test compares one value (median length) per island family; the reported
    p-value equals scipy's two-sample KS on the family medians, and islands without a family are singletons."""
    from scipy import stats as ss
    res = make_results(str(tmp_path / "results"))
    calls = read_table(os.path.join(res, "island_calls.tsv"))
    calls["family_id"] = calls["type_class"] + "_F" + (calls.groupby("type_class").cumcount() % 4).astype(str)
    calls.loc[calls.index[-1], "family_id"] = ""
    calls[["accession", "island_id", "family_id"]].to_csv(tmp_path / "fam.tsv", sep="\t", index=False)
    p = plots(res, str(tmp_path / "out"), "--families", str(tmp_path / "fam.tsv"), check=True)
    calls["L"] = calls["length_bp"].astype(float)
    calls.loc[calls["family_id"] == "", "family_id"] = "single"
    med = calls.groupby("family_id").agg(L=("L", "median"), t=("type_class", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"))
    a, b = med.loc[med["t"] == "phage", "L"], med.loc[med["t"] == "other", "L"]
    want = "KS p=%.2g (families %d vs %d)" % (ss.ks_2samp(a, b).pvalue, len(a), len(b))
    svg = svg_text(os.path.join(tmp_path / "out", "bio_09_size_ecdf.svg"))
    assert want in svg and "one value (median length) per island family" in svg
    assert "1 islands without a family counted as singletons" in svg


# ------------------------------------------------------------------ CC-30
def test_gc_vs_foreign_panel_is_relabelled(default_run):
    """CC-30: the former 'Amelioration' figure is bio_11_gc_vs_pfam_foreign with axes 'ΔGC, island − genome
    (fraction)' and 'Pfam foreign-enrichment, island − genome'; no figure claims amelioration or residence time."""
    out = default_run["out"]
    svg = svg_text(os.path.join(out, "bio_11_gc_vs_pfam_foreign.svg"))
    assert "Pfam foreign-enrichment, island − genome" in svg and "ΔGC, island − genome (fraction)" in svg
    assert not os.path.exists(os.path.join(out, "bio_11_amelioration.svg"))
    for f in os.listdir(out):
        if f.endswith(".svg"):
            t = svg_text(os.path.join(out, f)).lower()
            assert "amelior" not in t and "residence" not in t, f


def test_june_load_vs_size_is_a_count_model(june_plots):
    """CC-28 (June data): bio_10 on the June tables has no islands-per-Mb vs genome size panel (baseline: a
    Spearman fit of islands_per_Mb on the size it is divided by); it is the offset count GLM over the 60
    analysed genomes including the 3 with zero islands, and its coefficient equals an independent statsmodels
    Poisson fit of the June genome table."""
    import statsmodels.api as sm
    out = june_plots["out"]
    svg = svg_text(os.path.join(out, "bio_10_load_vs_genome_size.svg"))
    assert "islands per Mb" not in svg and "Size-normalised" not in svg
    tab = read_table(os.path.join(out, "bio_10_load_vs_genome_size_glm.tsv"))
    row = tab[tab["term"].str.contains("log2_genome_Mb")].iloc[0]
    g = read_table(os.path.join(JUNE, "results", "island_summary_per_genome.tsv"))
    g = g[g["status"] == "completed"]
    y = g["n_islands"].astype(int).values
    L = g["genome_length_bp"].astype(float).values
    assert (int(row["n"]), int((y == 0).sum())) == (60, 3)
    if row["family"].lower().startswith("poisson"):
        fit = sm.GLM(y, sm.add_constant(np.log2(L / 1e6)), family=sm.families.Poisson(), offset=np.log(L)).fit()
        assert float(row["estimate"]) == pytest.approx(fit.params[1], rel=1e-5)
        assert float(row["se"]) == pytest.approx(fit.bse[1], rel=1e-4)


def test_june_size_ecdf_has_no_island_level_test(june_plots):
    """CC-29 (June data): without --families, bio_09 on the June islands states n and the non-independence; the
    baseline printed 'phage vs other KS p=...' over all islands as if independent."""
    svg = svg_text(os.path.join(june_plots["out"], "bio_09_size_ecdf.svg"))
    assert "KS p" not in svg
    assert re.search(r"no test shown: \d+ islands from \d+ genomes are not independent", svg)


def test_june_figures_make_no_amelioration_claim(june_plots):
    """CC-30 (June data): no June figure claims amelioration or residence time (baseline: bio_11_amelioration,
    '≈0 = host-like / ameliorated'); the GC/Pfam panel is bio_11_gc_vs_pfam_foreign with stated units."""
    out = june_plots["out"]
    for f in sorted(os.listdir(out)):
        if f.endswith(".svg"):
            t = svg_text(os.path.join(out, f)).lower()
            assert "amelior" not in t and "residence" not in t, f
    assert "(fraction)" in svg_text(os.path.join(out, "bio_11_gc_vs_pfam_foreign.svg"))


# ------------------------------------------------------------------ CC-31
def test_figure_failures_are_counted_and_set_the_exit_code(tmp_path):
    """CC-31: a figure that raises (replicon_summary.tsv without pct_replicon_in_islands) is listed as FAILED with
    its error, counted separately from made and skipped figures, and the script exits 1 (baseline: a stderr note
    and 'done (16 plot groups attempted)', exit 0); --allow-figure-errors exits 0 but still lists the failure."""
    res = make_results(str(tmp_path / "results"), replicon_pct=False)
    p = plots(res, str(tmp_path / "out"))
    assert p.returncode == 1
    assert re.search(r"figures: 17 attempted, 15 made, 1 skipped, 1 failed", p.stdout), p.stdout[-800:]
    assert re.search(r"FAILED\s+replicon load\s+ValueError", p.stderr)
    p = plots(res, str(tmp_path / "out2"), "--allow-figure-errors")
    assert p.returncode == 0 and "FAILED" in p.stderr


def test_failed_figure_leaves_no_stale_file(tmp_path):
    """CC-31 (contract 6): re-running into the same directory, a figure that now fails or is skipped does not
    leave the previous run's PNG/SVG behind (it would look current), and the baseline's bio_11_amelioration
    files are removed with the renamed figure."""
    out = str(tmp_path / "out")
    res = make_results(str(tmp_path / "results"))
    plots(res, out, check=True)
    assert os.path.isfile(os.path.join(out, "bio_06_replicon_load.png"))
    open(os.path.join(out, "bio_11_amelioration.svg"), "w").write("<svg/>")
    res2 = make_results(str(tmp_path / "results2"), replicon_pct=False)
    os.remove(os.path.join(res2, "island_genes.tsv"))
    c = read_table(os.path.join(res2, "island_calls.tsv")).drop(columns=["functional_tags"])
    c.to_csv(os.path.join(res2, "island_calls.tsv"), sep="\t", index=False)
    p = plots(res2, out)
    assert p.returncode == 1
    for stem in ("bio_06_replicon_load", "bio_05_cargo_categories", "bio_11_amelioration"):
        for ext in (".png", ".svg"):
            assert not os.path.exists(os.path.join(out, stem + ext)), stem + ext
    assert os.path.isfile(os.path.join(out, "bio_11_gc_vs_pfam_foreign.svg"))


def test_skipped_figures_are_reported_and_strict_fails(tmp_path):
    """CC-31: a figure whose input is absent (no island_genes.tsv and no functional_tags) is 'skipped' with the
    reason (exit 0), and --strict turns skips into exit 1."""
    res = make_results(str(tmp_path / "results"))
    os.remove(os.path.join(res, "island_genes.tsv"))
    c = read_table(os.path.join(res, "island_calls.tsv")).drop(columns=["functional_tags"])
    c.to_csv(os.path.join(res, "island_calls.tsv"), sep="\t", index=False)
    p = plots(res, str(tmp_path / "out"))
    assert p.returncode == 0 and re.search(r"skipped\s+cargo categories\s+no categorised cargo genes", p.stdout)
    assert plots(res, str(tmp_path / "out2"), "--strict").returncode == 1


def test_site_colours_follow_class_names(tmp_path, monkeypatch):
    """CC-31: integration-site bars are coloured by class name (tRNA/tmRNA green, protein/other yellow), not by
    position in the frequency order (baseline: the most frequent class was always green)."""
    import matplotlib.colors as mc
    pi = load_module("plot_islands")
    figs = []
    monkeypatch.setattr(pi, "save", lambda fig, outdir, name: figs.append(fig) or name)
    calls = pd.DataFrame({"site_class": ["protein/other"] * 5 + ["tRNA/tmRNA"] * 2 + ["NA"],
                          "site": ["x"] * 5 + ["tRNA-Leu"] * 2 + [""]})
    pi.fig_site(calls, str(tmp_path))
    bars = figs[0].axes[0].patches
    got = [mc.to_hex(b.get_facecolor()).lower() for b in bars]
    assert got == ["#ccbb44", "#228833", "#bbbbbb"]


# ------------------------------------------------------------------ CC-11, CC-15
def test_confidence_panel_plots_raw_support(tmp_path, monkeypatch):
    """CC-11: the support histogram shows raw TIGER support (supp), not the within-genome percentage of the best
    island (supp_pct_of_genome_max, formerly pct_support, 100 for every genome's best island)."""
    pi = load_module("plot_islands")
    figs = []
    monkeypatch.setattr(pi, "save", lambda fig, outdir, name: figs.append(fig) or name)
    calls = pd.DataFrame({"score": [5, 6, 7], "supp": [2, 9, 4], "supp_pct_of_genome_max": ["100.00"] * 3,
                          "pct_support": ["100.00"] * 3})
    pi.fig_conf(calls, str(tmp_path))
    ax = figs[0].axes[1]
    data = sorted(round(p.get_x(), 6) for p in ax.patches if p.get_height() > 0)
    assert min(data) == pytest.approx(2.0) and "raw" in ax.get_xlabel()


def test_hypothetical_fraction_uses_cds_denominator(tmp_path, monkeypatch):
    """CC-15: the unknown-gene fraction is n_hypothetical / n_cds (both CDS counts); baseline divided by n_genes,
    which includes tRNA/rRNA genes (here 5/10 = 0.5, not 5/12)."""
    pi = load_module("plot_islands")
    seen = []
    monkeypatch.setattr(pi.px, "scatter_fit", lambda ax, x, y, **k: seen.append(np.asarray(y, float)))
    monkeypatch.setattr(pi, "save", lambda fig, outdir, name: name)
    calls = pd.DataFrame({"length_bp": [10000, 20000, 30000], "n_cds": [10, 10, 10], "n_genes": [12, 12, 12],
                          "n_hypothetical": [5, 5, 5]})
    pi.fig_coding_density(calls, str(tmp_path))
    assert np.allclose(seen[1], 0.5)


# ------------------------------------------------------------------ CC-32, CC-33
def test_wilson_interval_is_nan_for_empty_groups():
    """CC-32: wilson(k, 0) is (nan, nan, nan) (baseline: (0, 0, 0), drawn as a 0% estimate with a zero-width CI);
    non-empty groups keep the Wilson score interval (3/10: 0.108-0.603)."""
    px = load_module("plot_extras")
    assert all(np.isnan(v) for v in px.wilson(0, 0))
    p, lo, hi = px.wilson(3, 10)
    assert (round(p, 3), round(lo, 3), round(hi, 3)) == (0.3, 0.108, 0.603)


def test_dot_ci_marks_empty_rows():
    """CC-32: dot_ci draws rows without data as 'no data (n = 0)' instead of a point at 0."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    px = load_module("plot_extras")
    est, lo, hi = zip(*(px.wilson(k, n) for k, n in ((3, 10), (0, 0))))
    fig, ax = plt.subplots()
    px.dot_ci(ax, ["A", "B"], list(est), list(lo), list(hi))
    texts = [t.get_text() for t in ax.texts]
    assert any("no data (n = 0)" in t for t in texts)
    plt.close(fig)


def test_spearman_fallback_uses_average_ranks(monkeypatch):
    """CC-33: without SciPy, Spearman's rho uses average ranks for ties (equal to scipy.stats.spearmanr and
    independent of input order; baseline: ordinal ranks) and the p-value is NaN."""
    from scipy import stats as ss
    px = load_module("plot_extras")
    x = np.array([1, 2, 2, 3, 4, 4, 4, 5.0]); y = np.array([2, 1, 3, 3, 5, 4, 6, 6.0])
    want = ss.spearmanr(x, y)[0]
    monkeypatch.setattr(px, "_ss", None)
    rho, p = px._spearman(x, y)
    assert rho == pytest.approx(want) and np.isnan(p)
    perm = np.array([0, 2, 1, 3, 6, 5, 4, 7])
    assert px._spearman(x[perm], y[perm])[0] == pytest.approx(want)


def test_scatter_fit_says_when_no_p_value(monkeypatch):
    """CC-33: the scatter_fit annotation says that no p-value is available when SciPy is missing."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    px = load_module("plot_extras")
    monkeypatch.setattr(px, "_ss", None)
    fig, ax = plt.subplots()
    px.scatter_fit(ax, [1, 2, 3, 4, 5], [2, 1, 4, 3, 5])
    assert any("no p-value (SciPy unavailable)" in t.get_text() for t in ax.texts)
    plt.close(fig)


# ------------------------------------------------------------------ contract 2-4 interface
def test_interface_and_domain_labels(default_run, tmp_path):
    """Contract 2 and 4: --help documents --genome-table, --domain and --allow-missing-metadata; --domain A
    labels the figures 'archaea' (labels only); the failed genome is excluded from per-genome figures."""
    h = run_script("plot_islands.py", "--help", check=True).stdout
    for opt in ("--genome-table", "--domain", "--allow-missing-metadata", "--families", "--strict", "--allow-figure-errors"):
        assert opt in h
    assert "1 genome(s) excluded from analysis" in default_run["proc"].stderr
    plots(default_run["results"], str(tmp_path / "out"), "--domain", "A", check=True)
    assert "— archaea" in svg_text(os.path.join(tmp_path / "out", "bio_03_island_load.svg"))
    assert "archaea" not in svg_text(os.path.join(default_run["out"], "bio_03_island_load.svg"))


def test_taxonomy_join_is_checked(tmp_path):
    """Contract 3: the taxonomy table (headerless, CRLF line ends) is read with mio.load_metadata; analysed
    genomes without a taxon fail bio_08 (exit 1) unless --allow-missing-metadata, which warns, writes
    metadata_join_report.tsv and draws the figure; CR characters never reach the taxon labels."""
    res = make_results(str(tmp_path / "results"))
    tax = tmp_path / "taxonomy.txt"
    tax.write_bytes(b"".join(b"G%02d\t%s\r\n" % (i + 1, b"smithii" if i % 2 else b"oralis") for i in range(12)))
    p = plots(res, str(tmp_path / "out"), "--taxonomy", str(tax))
    assert p.returncode == 1 and re.search(r"FAILED\s+load by taxon", p.stderr) and "G13" in p.stderr
    out2 = str(tmp_path / "out2")
    p = plots(res, out2, "--taxonomy", str(tax), "--allow-missing-metadata", check=True)
    rep = read_table(os.path.join(out2, "metadata_join_report.tsv"))
    assert len(rep) > 0
    svg = svg_text(os.path.join(out2, "bio_08_load_by_taxon.svg"))
    assert "smithii" in svg and "\r" not in svg and "n=12 genomes" in svg


def test_baseline_june_tables_still_plot(june_plots):
    """Contract 2: the June tables from the baseline collect_islands.py (status completed/MISSING_islesFinal) are
    mapped with a warning, and every figure except the taxon panel (no --taxonomy) is made."""
    p = june_plots["proc"]
    assert p.returncode == 0, p.stderr[-2000:]
    assert "baseline genome table" in p.stderr and "figures: 17 attempted, 16 made, 1 skipped, 0 failed" in p.stdout
    assert re.search(r"skipped\s+load by taxon\s+no --taxonomy", p.stdout)
