#!/usr/bin/env python3
"""Validation of TIGER patch 14 (ice.pl searches ICE.hmm against the island's translated genes); gates leaf-F2:C2-C3.

    ice_validation.py fetch   --spec tests/calling/ice_positives.tsv --out DIR
    ice_validation.py run     --elements DIR --code LABEL=CHECKOUT --out OUT        (one checkout per call)
    ice_validation.py collect --elements DIR --out OUT --code LABEL=CHECKOUT ...    > ice_aice_validation.tsv
    ice_validation.py scores  --hmm ICE.hmm --hmmsearch BIN --label L --faa-glob 'GLOB' [--faa-glob ...] > TSV

fetch    downloads every element of the spec from NCBI (efetch FASTA; start/end when given), writes DIR/<label>.fa
         with the header '>label' and DIR/fetched.tsv (label, accession, range, length, sha256 of the sequence).
run      runs <checkout>/TIGER/bin/ice.pl on each element the way typing.pl does: genome.fa in a directory of its
         own (OUT/<code>/<label>/), 'perl ice.pl genome.fa' with that directory as working directory.
collect  one row per element and checkout: ICE.txt (genes counted, ICE genes, ICE families, ICE call), the number
         of genes whose top annotation (pfam1, the one ice.pl counts) is RepSAv2, and the best RepSAv2 hit in the
         ICE.hmm domain table ice.pl wrote.
scores   the distribution behind the cutoff: hmmsearch of ICE.hmm without thresholds (-E 1e3 --domE 1e3) against
         the proteins of every protein.faa matched by the globs (one island or element each); with --max the
         acceleration filters are off as well (hmmsearch --max: every protein is scored, so the best score of
         unrelated proteins is measured instead of being filtered out); mode = default|max; per file the
         number of proteins, the best per-sequence E-value and bit score, and the number of proteins at or below
         the E-value cutoffs 1e-3, 1e-5, 1e-10, 1e-20 (per-sequence E-value and best domain conditional E-value both
         at or below it: the reporting rule of ice.pl's '-E x --domE x').
Standard library only (runs with the cluster environment's python3); needs prokka, perl and the TIGER db.
"""
import argparse
import csv
import glob
import hashlib
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CUTOFFS = ["1e-3", "1e-5", "1e-10", "1e-20"]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def git_head(code):
    r = subprocess.run(["git", "-C", code, "rev-parse", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else "unknown"


def cmd_fetch(a):
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for e in read_tsv(a.spec):
        q = {"db": "nuccore", "id": e["accession"], "rettype": "fasta", "retmode": "text"}
        if e.get("start") and e.get("end"):
            q.update(seq_start=e["start"], seq_stop=e["end"])
        with urllib.request.urlopen(EUTILS + "?" + urllib.parse.urlencode(q), timeout=60) as fh:
            text = fh.read().decode()
        seq = "".join(l.strip() for l in text.splitlines() if l and not l.startswith(">"))
        if not seq or set(seq.upper()) - set("ACGTNRYKMSWBDHV"):
            sys.exit(f"{e['label']}: efetch returned no nucleotide sequence")
        with open(os.path.join(a.out, e["label"] + ".fa"), "w") as fh:
            fh.write(f">{e['label']}\n" + "".join(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80)))
        rows.append([e["label"], e["accession"], f"{e.get('start') or 1}-{e.get('end') or len(seq)}", len(seq),
                     hashlib.sha256(seq.upper().encode()).hexdigest()])
        time.sleep(0.4)  # NCBI: at most 3 requests per second without a key
    with open(os.path.join(a.out, "fetched.tsv"), "w") as fh:
        fh.write("label\taccession\trange\tlength\tsequence_sha256\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"fetched {len(rows)} elements into {a.out}")


def parse_code(spec):
    label, _, path = spec.partition("=")
    if not label or not path:
        sys.exit(f"--code wants LABEL=CHECKOUT, got {spec!r}")
    return label, os.path.abspath(path)


def cmd_run(a):
    label, code = parse_code(a.code)
    ice = os.path.join(code, "TIGER", "bin", "ice.pl")
    rc_all = 0
    for fa in sorted(glob.glob(os.path.join(a.elements, "*.fa"))):
        el = os.path.basename(fa)[:-3]
        d = os.path.join(a.out, label, el)
        if os.path.exists(d):
            subprocess.run(["rm", "-rf", d], check=True)
        os.makedirs(d)
        with open(fa) as src, open(os.path.join(d, "genome.fa"), "w") as dst:
            dst.write(src.read())
        t0 = time.time()
        r = subprocess.run(["perl", ice, "genome.fa"], cwd=d, capture_output=True, text=True)
        with open(os.path.join(d, "ice.log"), "w") as fh:
            fh.write(r.stdout + r.stderr)
        print(f"{label} {el}: ice.pl exit {r.returncode} ({time.time() - t0:.0f} s)", flush=True)
        rc_all = rc_all or r.returncode
    sys.exit(rc_all)


def best_hit(domtbl, profile="RepSAv2"):
    """Best (E-value, bit score, target) of `profile` in a HMMER domain table; None if absent or no table."""
    if not os.path.isfile(domtbl):
        return None
    best = None
    for line in open(domtbl):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if f[3] != profile:
            continue
        hit = (float(f[6]), float(f[7]), f[0])  # full-sequence E-value and score
        if best is None or hit[0] < best[0]:
            best = hit
    return best


def cmd_collect(a):
    fetched = {r["label"]: r for r in read_tsv(os.path.join(a.elements, "fetched.tsv"))}
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["code", "commit", "label", "accession", "range", "length", "sequence_sha256", "ice_exit", "genes",
                "ice_genes", "ice_families", "ice_call", "repsav2_genes", "repsav2_best_evalue", "repsav2_best_score"])
    for spec in a.code:
        label, code = parse_code(spec)
        commit = git_head(code)
        for el in sorted(fetched):
            d = os.path.join(a.out, label, el)
            ice_txt = os.path.join(d, "ICE.txt")
            row = {}
            if os.path.isfile(ice_txt):
                lines = [l.rstrip("\n").split("\t") for l in open(ice_txt) if l.strip()]
                if len(lines) >= 2:
                    row = dict(zip([h.lstrip("#") for h in lines[0]], lines[1]))
            rep = 0
            gff = os.path.join(d, "genome.gff")
            if os.path.isfile(gff):
                rep = sum(1 for l in open(gff) if "pfam1=RepSAv2;" in l)
            log = os.path.join(d, "ice.log")
            exit_note = "ok" if os.path.isfile(ice_txt) else ("failed" if os.path.isfile(log) else "not_run")
            hit = best_hit(os.path.join(d, "protein", f"{el}_ICE.domtbl"))
            f = fetched[el]
            w.writerow([label, commit, el, f["accession"], f["range"], f["length"], f["sequence_sha256"], exit_note,
                        row.get("tot", ""), row.get("ICEtot", ""), row.get("ICEpfams", "") or "-",
                        row.get("ICEcall", ""), rep, f"{hit[0]:.3g}" if hit else "none",
                        f"{hit[1]:.1f}" if hit else "none"])


def cmd_scores(a):
    files = sorted({p for g in a.faa_glob for p in glob.glob(g)})
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    mode = "max" if a.max else "default"
    w.writerow(["label", "mode", "faa", "proteins", "best_evalue", "best_score"] + [f"n_le_{c}" for c in CUTOFFS])
    tmp = os.path.abspath(a.tmp or ".")
    for faa in files:
        n = sum(1 for l in open(faa) if l.startswith(">"))
        row = [a.label, mode, faa, n]
        if n == 0:
            w.writerow(row + ["none", "none"] + [0] * len(CUTOFFS))
            continue
        out = os.path.join(tmp, f".scores_{os.getpid()}.domtbl")
        r = subprocess.run([a.hmmsearch, "--noali", "-E", "1e3", "--domE", "1e3"] + (["--max"] if a.max else []) +
                           ["--domtblout", out, a.hmm, faa],
                           capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(f"hmmsearch failed on {faa}: {r.stderr[-500:]}")
        per_seq = {}
        for line in open(out):
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            seq_e, seq_s, dom_e = float(f[6]), float(f[7]), float(f[11])  # full-sequence E, score; domain c-Evalue (what --domE thresholds)
            prev = per_seq.get(f[0])
            per_seq[f[0]] = (seq_e, seq_s, min(dom_e, prev[2]) if prev else dom_e)
        os.remove(out)
        if per_seq:
            be = min(v[0] for v in per_seq.values())
            bs = max(v[1] for v in per_seq.values())
            row += [f"{be:.3g}", f"{bs:.1f}"]
        else:
            row += ["none", "none"]
        row += [sum(1 for v in per_seq.values() if v[0] <= float(c) and v[2] <= float(c)) for c in CUTOFFS]
        w.writerow(row)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch"); f.add_argument("--spec", required=True); f.add_argument("--out", required=True)
    r = sub.add_parser("run"); r.add_argument("--elements", required=True); r.add_argument("--code", required=True)
    r.add_argument("--out", required=True)
    c = sub.add_parser("collect"); c.add_argument("--elements", required=True); c.add_argument("--out", required=True)
    c.add_argument("--code", action="append", required=True)
    s = sub.add_parser("scores"); s.add_argument("--hmm", required=True); s.add_argument("--hmmsearch", required=True)
    s.add_argument("--label", required=True); s.add_argument("--faa-glob", action="append", required=True)
    s.add_argument("--tmp"); s.add_argument("--max", action="store_true")
    a = ap.parse_args()
    {"fetch": cmd_fetch, "run": cmd_run, "collect": cmd_collect, "scores": cmd_scores}[a.cmd](a)


if __name__ == "__main__":
    main()
