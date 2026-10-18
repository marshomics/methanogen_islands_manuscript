#!/usr/bin/env python3
"""
integrase_tiger.py

Detect integrases the SAME way TIGER/Islander did on the islands (HMM search, not geNomad), so the
799 reference plasmids and the islands are compared apples-to-apples.

TIGER's integrase call = prodigal ORFs -> hmmsearch vs Pfam-A v25.0 (`TIGER/db/Pfam-A.hmm`), keeping
the hits whose Pfam accession is in TIGER's curated `TIGER/db/integrase_domain_pfams.txt` (plus the
integron integrase `intI_Cterm.hmm` and the Xer profile `xers.prf`); `TnpPred*`/`is*.hmm` are
transposase/IS models and are NOT integrases. Hits are labelled `Y-Int` (tyrosine recombinase / phage
integrase) vs `S-Int`/`S-Core` (serine recombinase), the same split `collect_islands.py int_type()`
records. Every retained island has its integrase WITHIN its bounds (a TIGER detection requirement),
so islands are ~100% by construction; the informative number is the PLASMID rate + tyrosine/serine
diversity.

Entry points (all emit per_element_integrase.tsv: element, n_integrase, n_tyrosine, n_serine, families):
  ISLANDS (TIGER's own calls):
     --island-calls island_calls.tsv [--class island_mge_classification.tsv --class-filter mge_class==plasmid]
  PLASMIDS (replicate TIGER's HMM detection):
     --plasmid-fasta representative_plasmids.fasta --pfam TIGER/db/Pfam-A.hmm \
        --int-pfam-list TIGER/db/integrase_domain_pfams.txt [--extra-hmm TIGER/db/intI_Cterm.hmm] [--threads N]
        (runs prodigal+hmmsearch if present, else prints the exact commands; or ingest with --domtbl FILE...)
  COMPARE:
     --compare islands_pe.tsv plasmids_pe.tsv --labels "plasmid islands" "reference plasmids"

Self-test: python3 integrase_tiger.py --selftest
"""
import argparse, os, re, subprocess, sys, shutil
import numpy as np
import pandas as pd

# name-based tyrosine/serine fallback (used when a Pfam isn't typed by the list)
TYR_RE = re.compile(r"^Y-Int|phage[_ ]?int|\bxer[cd]\b|integron|\binti|arm-dna-bind|recombinase xer|tyrosine", re.I)
SER_RE = re.compile(r"^S-Int|^S-Core|resolvase|\brecombinase\b|invertase|zn_ribbon_recom|serine", re.I)
EXCL_RE = re.compile(r"transpos|\brve\b|\bdde\b|holliday|\breca\b|\brada\b|relaxase|y1_tnp|tnppred", re.I)


def model_type(name):
    n = str(name)
    if EXCL_RE.search(n):
        return None
    if TYR_RE.search(n):
        return "tyrosine"
    if SER_RE.search(n):
        return "serine"
    return None


def read_int_pfam_list(path):
    """TIGER's integrase_domain_pfams.txt -> (set of PFxxxxx accessions, {acc: tyrosine|serine})."""
    accs, tmap = set(), {}
    with open(path) as fh:
        for line in fh:
            low = line.lower()
            for a in re.findall(r"PF\d{5}", line):
                accs.add(a)
                if any(k in low for k in ("tyros", "y-int", "phage_int", "xer")):
                    tmap[a] = "tyrosine"
                elif any(k in low for k in ("serine", "s-int", "s-core", "resolv", "invert")):
                    tmap[a] = "serine"
    return accs, tmap


def write_per_element(per, universe, set_name, outdir):
    os.makedirs(outdir, exist_ok=True)
    per = per.reindex(sorted(universe)).fillna(0)
    if "n_integrase" not in per.columns:
        per["n_integrase"] = per.get("n_tyrosine", 0) + per.get("n_serine", 0)
    if "families" not in per.columns:
        per["families"] = ""
    per["set"] = set_name
    per = per[["n_integrase", "n_tyrosine", "n_serine", "families", "set"]].copy()
    for c in ("n_integrase", "n_tyrosine", "n_serine"):
        per[c] = pd.to_numeric(per[c], errors="coerce").fillna(0).astype(int)
    out = os.path.join(outdir, "per_element_integrase.tsv")
    per.reset_index().rename(columns={"index": "element"}).to_csv(out, sep="\t", index=False)
    n = len(per); k = int((per.n_integrase > 0).sum())
    print(f"== {set_name}: {k}/{n} ({100*k/max(n,1):.1f}%) carry an integrase; "
          f"tyrosine {int((per.n_tyrosine>0).sum())}, serine {int((per.n_serine>0).sum())} -> {out}")
    return per


def from_island_calls(path, class_path, class_filter, outdir):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df["element"] = df["accession"] + "||" + df["island_id"]
    universe = set(df["element"])
    if class_path and class_filter and os.path.exists(class_path):
        cls = pd.read_csv(class_path, sep="\t", dtype=str, keep_default_na=False)
        col, val = class_filter.split("==")
        cls["element"] = cls["accession"] + "||" + cls["island_id"]
        universe = set(cls.loc[cls[col] == val, "element"])
        df = df[df["element"].isin(universe)]
    intcol = "integrase" if "integrase" in df.columns else ("ints" if "ints" in df.columns else None)
    rows = {}
    for _, r in df.iterrows():
        s = str(r.get(intcol, "")) if intcol else ""
        ny = len(re.findall(r"Y-Int", s)); ns = len(re.findall(r"S-Int|S-Core", s))
        rows[r["element"]] = dict(n_tyrosine=ny, n_serine=ns, n_integrase=ny + ns,
                                  families=";".join(sorted(set(re.findall(r"[YS]-\w+", s)))))
    per = pd.DataFrame(rows).T if rows else pd.DataFrame(columns=["n_tyrosine", "n_serine", "n_integrase", "families"])
    return write_per_element(per, universe, "plasmid islands", outdir)


def fasta_ids(path):
    ids = []
    op = (lambda p: __import__("gzip").open(p, "rt")) if path.endswith(".gz") else open
    with op(path) as fh:
        for line in fh:
            if line[:1] == ">":
                ids.append(line[1:].split()[0])
    return ids


def parse_domtbl(domtbls, universe, outdir, set_name, int_accs=None, type_map=None):
    best = {}   # orf -> (type, evalue, model)
    for domtbl in domtbls:
        if not (domtbl and os.path.exists(domtbl)):
            continue
        with open(domtbl) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.split()
                if len(f) < 7:
                    continue
                orf, pname = f[0], f[3]
                pacc = re.sub(r"\.\d+$", "", f[4]) if f[4] not in ("-", "") else ""
                try:
                    ev = float(f[6])           # full-sequence E-value
                except ValueError:
                    continue
                if int_accs is not None:
                    if re.match(r"PF\d{5}", pacc):        # Pfam-A hit -> strict TIGER integrase list
                        if pacc not in int_accs:
                            continue
                        t = (type_map or {}).get(pacc) or model_type(pname) or "tyrosine"
                    else:                                 # dedicated integrase HMM (intI_Cterm, etc.)
                        t = model_type(pname)
                        if t is None:
                            continue
                else:                                     # no list -> classify by model name
                    t = model_type(pname) or model_type(pacc)
                    if t is None:
                        continue
                if orf not in best or ev < best[orf][1]:
                    best[orf] = (t, ev, pname or pacc)
    rows = {}
    for orf, (t, _, model) in best.items():
        elem = re.sub(r"_\d+$", "", orf)
        d = rows.setdefault(elem, {"n_tyrosine": 0, "n_serine": 0, "fam": set()})
        d["n_tyrosine" if t == "tyrosine" else "n_serine"] += 1
        d["fam"].add(model)
    per = (pd.DataFrame([{"element": e, "n_tyrosine": v["n_tyrosine"], "n_serine": v["n_serine"],
                          "families": ";".join(sorted(v["fam"]))} for e, v in rows.items()]).set_index("element")
           if rows else pd.DataFrame(columns=["n_tyrosine", "n_serine", "families"]).set_index(pd.Index([], name="element")))
    return write_per_element(per, universe, set_name, outdir)


def run_plasmids(fasta, pfam, int_pfam_list, extra_hmm, domtbls, threads, hmm_flags, extra_hmm_flags, outdir):
    os.makedirs(outdir, exist_ok=True)
    universe = set(fasta_ids(fasta))
    int_accs, type_map = (read_int_pfam_list(int_pfam_list)
                          if int_pfam_list and os.path.exists(int_pfam_list) else (None, None))
    if int_accs is not None:
        sys.stderr.write(f"[int] {len(int_accs)} integrase Pfam accessions from {int_pfam_list} "
                         f"({sum(1 for v in type_map.values() if v=='tyrosine')} tyr / "
                         f"{sum(1 for v in type_map.values() if v=='serine')} ser typed)\n")
    if domtbls:
        return parse_domtbl(domtbls, universe, outdir, "reference plasmids", int_accs, type_map)
    prots = os.path.join(outdir, "proteins.faa")
    hmms = [pfam] + list(extra_hmm or [])
    dts = [os.path.join(outdir, f"hmmsearch.{i}.domtbl") for i, _ in enumerate(hmms)]
    have = shutil.which("prodigal") and shutil.which("hmmsearch")
    cmds = [f"prodigal -p meta -i {fasta} -a {prots} -o /dev/null"]
    for i, (h, dt) in enumerate(zip(hmms, dts)):
        # Pfam-A carries GA cutoffs (--cut_ga); TIGER's custom HMMs (intI_Cterm) do NOT -> use an E-value
        flags = hmm_flags if i == 0 else extra_hmm_flags
        cmds.append(f"hmmsearch {flags} --cpu {threads} --domtblout {dt} "
                    f"{h or '$TIGER/db/Pfam-A.hmm'} {prots}")
    if not (have and pfam):
        print("prodigal/hmmsearch not available here (or --pfam not given). Run on the TIGER/prokka env:")
        for c in cmds:
            print("   " + c)
        ilist = int_pfam_list or "$TIGER/db/integrase_domain_pfams.txt"
        print("then: python3 integrase_tiger.py --plasmid-fasta %s --domtbl %s --int-pfam-list %s --outdir %s"
              % (fasta, " ".join(dts), ilist, outdir))
        return None
    for c in cmds:
        sys.stderr.write("[run] " + c + "\n"); subprocess.run(c, shell=True, check=True)
    return parse_domtbl(dts, universe, outdir, "reference plasmids", int_accs, type_map)


def compare(a, b, labels, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42,
                                "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
                                "axes.spines.top": False, "axes.spines.right": False,
                                "savefig.dpi": 300, "savefig.bbox": "tight"})
    os.makedirs(outdir, exist_ok=True)

    def wil(k, n, z=1.96):
        if n == 0:
            return (np.nan, np.nan, np.nan)
        p = k / n; d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
        return p, max(0, c - h), min(1, c + h)
    sets = []
    for lab, path in zip(labels, (a, b)):
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        for c in ["n_integrase", "n_tyrosine", "n_serine"]:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0)
        sets.append((lab, df))
    CO = ["#D55E00", "#0072B2"]
    fig, ax = plt.subplots(figsize=(4.8, 4.0)); xs = np.arange(2); ps = []; los = []; his = []; ns = []
    for lab, df in sets:
        n = len(df); k = int((df.n_integrase > 0).sum()); p, lo, hi = wil(k, n)
        ps.append(100 * p); los.append(100 * lo); his.append(100 * hi); ns.append(n)
    ax.bar(xs, ps, color=CO, edgecolor="#222", linewidth=0.4, width=0.6)
    ax.errorbar(xs, ps, yerr=[np.array(ps) - los, np.array(his) - ps], fmt="none", ecolor="#222", capsize=3)
    for x, p, n in zip(xs, ps, ns):
        ax.text(x, p, f" {p:.0f}%\n(n={n})", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(xs); ax.set_xticklabels([l for l, _ in sets]); ax.set_ylim(0, max(his + [10]) * 1.25)
    ax.set_ylabel("% carrying an integrase (TIGER HMM method)")
    ax.set_title("Site-specific integrase carriage")
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"fig_int_tiger_proportion.{ext}"))
    plt.close(fig)
    # tyrosine/serine composition
    fig, ax = plt.subplots(figsize=(5.4, 3.8)); cats = ["tyrosine", "serine", "both", "none"]
    cc = ["#0072B2", "#E69F00", "#009E73", "#BBBBBB"]
    for i, (lab, df) in enumerate(sets):
        t = (df.n_tyrosine > 0) & (df.n_serine == 0); s = (df.n_serine > 0) & (df.n_tyrosine == 0)
        bo = (df.n_tyrosine > 0) & (df.n_serine > 0); no = df.n_integrase == 0
        left = 0
        for v, c in zip([100 * t.mean(), 100 * s.mean(), 100 * bo.mean(), 100 * no.mean()], cc):
            ax.barh(i, v, left=left, color=c, edgecolor="white"); left += v
    ax.set_yticks([0, 1]); ax.set_yticklabels([l for l, _ in sets]); ax.set_xlim(0, 100); ax.set_xlabel("% of elements")
    ax.set_title("Integrase family composition")
    ax.legend(handles=[Patch(facecolor=c, label=k) for k, c in zip(cats, cc)], fontsize=7, frameon=False,
              ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"fig_int_tiger_families.{ext}"))
    plt.close(fig)
    rows = []
    for lab, df in sets:
        n = len(df); k = int((df.n_integrase > 0).sum()); p, lo, hi = wil(k, n)
        rows.append(dict(set=lab, n=n, pct_integrase=round(100 * p, 1), ci=f"{100*lo:.1f}-{100*hi:.1f}",
                         pct_tyrosine=round(100 * (df.n_tyrosine > 0).mean(), 1),
                         pct_serine=round(100 * (df.n_serine > 0).mean(), 1)))
    out = pd.DataFrame(rows); out.to_csv(os.path.join(outdir, "integrase_tiger_comparison.tsv"), sep="\t", index=False)
    print("== integrase comparison (TIGER HMM method) =="); print(out.to_string(index=False))
    return out


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    assert model_type("Phage_integrase") == "tyrosine" and model_type("Resolvase") == "serine"
    assert model_type("Transposase_IS66") is None and model_type("TnpPred") is None
    ic = pd.DataFrame({"accession": ["GCA_1.1", "GCA_2.1"], "island_id": ["A", "B"],
                       "integrase": ["Y-Int.3:1-100", "S-Int.1:5-9,Y-Int.2:20-40"]})
    icp = os.path.join(d, "ic.tsv"); ic.to_csv(icp, sep="\t", index=False)
    pi = from_island_calls(icp, None, None, os.path.join(d, "isl"))
    assert pi.loc["GCA_2.1||B", "n_integrase"] == 2 and pi.loc["GCA_2.1||B", "n_serine"] == 1
    # TIGER-faithful Pfam route: integrase_domain_pfams.txt + a Pfam-A domtbl
    il = os.path.join(d, "int_pfams.txt")
    open(il, "w").write("PF00589  Phage_integrase  tyrosine\nPF00239  Resolvase  serine\n")
    int_accs, tmap = read_int_pfam_list(il)
    assert int_accs == {"PF00589", "PF00239"} and tmap["PF00589"] == "tyrosine"
    fa = os.path.join(d, "pl.fasta"); open(fa, "w").write(">p1 x\nA\n>p2 y\nA\n>p3 z\nA\n>p4 w\nA\n")
    dt = os.path.join(d, "h.domtbl")
    with open(dt, "w") as f:
        f.write("# hmmsearch domtblout\n")
        f.write("p1_1 - 300 Phage_integrase PF00589.16 200 1e-40 130 0 1 1 - - - - - - - - -\n")
        f.write("p2_4 - 200 Resolvase PF00239.18 150 1e-22 90 0 1 1 - - - - - - - - -\n")
        f.write("p2_5 - 200 DDE_Tnp_IS66 PF03050.10 150 1e-30 95 0 1 1 - - - - - - - - -\n")  # not in list -> excluded
        f.write("p4_2 - 250 intI_Cterm - 200 1e-25 95 0 1 1 - - - - - - - - -\n")  # dedicated integron-integrase HMM -> kept
    per = parse_domtbl([dt], set(fasta_ids(fa)), os.path.join(d, "pl"), "reference plasmids", int_accs, tmap)
    assert per.loc["p1", "n_tyrosine"] == 1 and per.loc["p2", "n_serine"] == 1 and per.loc["p3", "n_integrase"] == 0
    assert per.loc["p4", "n_tyrosine"] == 1, "dedicated integrase HMM (intI_Cterm) must be kept"
    compare(os.path.join(d, "isl", "per_element_integrase.tsv"),
            os.path.join(d, "pl", "per_element_integrase.tsv"), ["islands", "plasmids"], os.path.join(d, "cmp"))
    assert os.path.exists(os.path.join(d, "cmp", "fig_int_tiger_proportion.svg"))
    print("SELFTEST PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--island-calls")
    ap.add_argument("--class", dest="cls", default=""); ap.add_argument("--class-filter", default="")
    ap.add_argument("--plasmid-fasta")
    ap.add_argument("--pfam", default="", help="TIGER/db/Pfam-A.hmm")
    ap.add_argument("--int-pfam-list", default="", help="TIGER/db/integrase_domain_pfams.txt (the integrase Pfam accessions)")
    ap.add_argument("--extra-hmm", nargs="*", default=[], help="extra integrase HMMs e.g. TIGER/db/intI_Cterm.hmm")
    ap.add_argument("--domtbl", nargs="+", default=[], help="precomputed hmmsearch --domtblout file(s)")
    ap.add_argument("--hmm-flags", default="--cut_ga", help="flags for the Pfam-A search (has GA cutoffs)")
    ap.add_argument("--extra-hmm-flags", default="-E 1e-5", help="flags for custom HMMs without GA cutoffs (intI_Cterm)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--compare", nargs=2); ap.add_argument("--labels", nargs=2, default=["plasmid islands", "reference plasmids"])
    ap.add_argument("--outdir", default="island_analysis/integrase_tiger")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.compare:
        compare(a.compare[0], a.compare[1], a.labels, a.outdir)
    elif a.island_calls:
        from_island_calls(a.island_calls, a.cls or None, a.class_filter or None, a.outdir)
    elif a.plasmid_fasta:
        run_plasmids(a.plasmid_fasta, a.pfam or None, a.int_pfam_list or None, a.extra_hmm,
                     a.domtbl, a.threads, a.hmm_flags, a.extra_hmm_flags, a.outdir)
    else:
        sys.exit("Provide --island-calls, or --plasmid-fasta (+--pfam/--int-pfam-list/--domtbl), or --compare A B, or --selftest.")
