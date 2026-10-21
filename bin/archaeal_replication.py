#!/usr/bin/env python3
"""
archaeal_replication.py
=======================

Homologs of archaeal plasmid replication proteins in archaeal genomes and on their genomic islands. Archaeal inputs
only: with --domain B, M or G the script exits 3 (NOT_APPLICABLE); bacterial inputs are classified with the existing
plasmid-gene searches alone (geNomad, CONJScan, TIGER/Islander).

References (refs/archaeal_replication/): refs.faa (386 archaeal plasmid replication proteins: 45 literature references
in 16 families C01-C16 and 341 Orc1/Cdc6 representatives of family C16), families.tsv (one row per protein),
screen_config.tsv (thresholds and family classes, selected by the calibration).

Search (HMMER3 through pyhmmer)
  * every reference is turned into a profile with HMMER's single-sequence builder (BLOSUM62, as phmmer does) and the
    profiles are searched (hmmsearch) against each genome's Prokka proteome (per_genome/<genome>/protein/protein.faa);
  * E-values on a fixed scale: E = P x Z with Z = the proteome size (also for the domain i-Evalues), so a call does not
    depend on which other genomes were analysed;
  * a protein's best reference is its highest-scoring reference (ties broken by reference id); it is ACCEPTED when
    E <= evalue and the domains with i-Evalue <= dom_evalue cover >= ref_cov of the reference and >= target_cov of
    the protein (union of the alignment intervals); identity = identical aligned columns / aligned columns.

Family classes (screen_config.tsv)
  * plasmid_specific: an accepted hit is plasmid replication evidence wherever it is found;
  * paralog_prone (archaeal chromosomes carry homologs, e.g. Orc1/Cdc6, MCM): an island protein counts only as an
    EXTRA COPY: its genome has >= 1 accepted homolog of the same family outside every island (a host copy), its
    identity to its best reference is >= the family's paralog_identity cutoff, and it scores higher (by more than
    margin_bits) against the family's references than against every host copy, both scored with one profile built
    from the island protein (comparable bit scores; HMMER filters off, as hmmsearch --max). A sole copy, a copy below
    the identity cutoff, or a copy closer to a host copy is reported with its outcome and not credited. (The identity
    cutoff was added after the first calibration run: closeness to the references alone credited 83-100% of
    chromosomal Orc1/Cdc6 copies, because the 341 plasmid Orc1/Cdc6 references span the family.)

Outputs (--outdir; earlier outputs are replaced)
  archrep_hits.tsv        every accepted protein (island and non-island), best reference, scores, coverage, identity
  archrep_host_copies.tsv genome x family: accepted proteins on islands and outside them
  archrep_islands.tsv     one row per island of --island-genes: proteins searched, credited genes, paralog outcomes
  archrep_manifest.tsv    inputs and checksums, thresholds, family classes, versions, commit
"""
import argparse
import collections
import hashlib
import os
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys  # noqa: E402
from mi_common import status  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REFS_DIR = os.path.join(os.path.dirname(HERE), "refs", "archaeal_replication")
CLASSES = ("plasmid_specific", "paralog_prone")
THRESHOLD_KEYS = ("evalue", "dom_evalue", "ref_cov", "target_cov", "margin_bits")
HIT_COLUMNS = ["accession", "gene_id", "island_uid", "length_aa", "ref_id", "cluster", "family", "protein_type",
               "family_class", "bitscore", "evalue", "Z", "ref_cov", "target_cov", "identity", "n_domains",
               "runner_up_ref", "runner_up_cluster", "runner_up_bitscore", "outcome", "credited", "ref_bits_competitive",
               "host_bits_competitive", "n_host_copies"]
ISLAND_COLUMNS = ["island_uid", "accession", "status", "n_island_genes", "n_proteins_searched", "n_credited",
                  "credited_families", "credited_genes", "paralog_genes"]


# ================================================================================ inputs
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_table(path):
    """TSV of strings; lines starting with '#' are comments (a '#' inside a line is data)."""
    import io as _io
    with open(path) as fh:
        txt = "".join(ln for ln in fh if not ln.startswith("#"))
    return mio.read_tsv(_io.StringIO(txt))


def read_fasta(path):
    out, name, buf = {}, None, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def load_refs(refs_dir=REFS_DIR):
    """[{id, seq, cluster, family, protein_type, length}] in file order, from refs.faa and families.tsv."""
    seqs = read_fasta(os.path.join(refs_dir, "refs.faa"))
    fam = read_table(os.path.join(refs_dir, "families.tsv"))
    fam = fam.set_index("protein_id")
    missing = sorted(set(seqs) - set(fam.index))
    if missing:
        raise ValueError(f"families.tsv lacks {len(missing)} reference(s), e.g. {missing[:3]}")
    return [{"id": pid, "seq": s.rstrip("*").upper(), "cluster": fam.at[pid, "cluster"], "family": fam.at[pid, "family"],
             "protein_type": fam.at[pid, "protein_type"], "length": len(s.rstrip("*"))} for pid, s in seqs.items()]


def load_config(refs_dir=REFS_DIR, path=None):
    """(thresholds {key: float, 'paralog_identity': {cluster: cutoff}}, classes {cluster: class}, bases {key: basis})
    from screen_config.tsv; every paralog_prone family needs a paralog_identity cutoff."""
    path = path or os.path.join(refs_dir, "screen_config.tsv")
    cfg = read_table(path)
    thr, cls, basis, ident = {}, {}, {}, {}
    for r in cfg.itertuples(index=False):
        if r.section == "threshold":
            thr[r.key] = float(r.value)
        elif r.section == "family":
            if r.value not in CLASSES:
                raise ValueError(f"{path}: family {r.key} class {r.value!r} not in {CLASSES}")
            cls[r.key] = r.value
        elif r.section == "paralog_identity":
            ident[r.key] = float(r.value)
        else:
            raise ValueError(f"{path}: unknown section {r.section!r}")
        basis[f"{r.section}:{r.key}"] = r.basis
    miss = [k for k in THRESHOLD_KEYS if k not in thr]
    if miss:
        raise ValueError(f"{path}: missing thresholds {miss}")
    no_cut = sorted(c for c, v in cls.items() if v == "paralog_prone" and c not in ident)
    if no_cut:
        raise ValueError(f"{path}: paralog_prone families without a paralog_identity cutoff: {no_cut}")
    thr["paralog_identity"] = ident
    return thr, cls, basis


def load_proteome(path):
    """{protein id: sequence} (trailing stop removed, upper case, empty sequences dropped)."""
    out = {}
    for k, s in read_fasta(path).items():
        s = s.rstrip("*").upper()
        if s:
            out[k] = s
    return out


# ================================================================================ search
def _alphabet():
    import pyhmmer
    return pyhmmer.easel.Alphabet.amino()


def build_profiles(refs):
    """One profile HMM per reference with HMMER's single-sequence builder (what phmmer does internally)."""
    import pyhmmer
    alph = _alphabet()
    builder, bg = pyhmmer.plan7.Builder(alph), pyhmmer.plan7.Background(alph)
    out = []
    for r in refs:
        seq = pyhmmer.easel.TextSequence(name=r["id"].encode(), sequence=r["seq"]).digitize(alph)
        hmm, _, _ = builder.build(seq, bg)
        out.append(hmm)
    return out


def _block(seqs):
    import pyhmmer
    alph = _alphabet()
    dig, bad = [], []
    for k, s in seqs.items():
        try:
            dig.append(pyhmmer.easel.TextSequence(name=k.encode(), sequence=s).digitize(alph))
        except Exception as e:                    # reported, never silently dropped
            bad.append((k, str(e)))
    return pyhmmer.easel.DigitalSequenceBlock(alph, dig), bad


def _union(iv):
    tot, cur = 0, None
    for a, b in sorted(iv):
        if cur is None or a > cur[1] + 1:
            if cur:
                tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    if cur:
        tot += cur[1] - cur[0] + 1
    return tot


def search(profiles, seqs, Z, cpus=1):
    """{target id: [ {ref, bits, pvalue, domains: [(dom_pvalue, q_from, q_to, t_from, t_to, n_ident, n_cols)]} ]}."""
    import pyhmmer
    block, bad = _block(seqs)
    if bad:
        status.warn(f"{len(bad)} protein(s) could not be digitised and were not searched, e.g. {bad[:2]}")
    out = collections.defaultdict(list)
    if len(block) == 0:
        return out
    for top in pyhmmer.hmmer.hmmsearch(profiles, block, cpus=cpus, Z=max(Z, 1), E=10.0, domE=10.0):
        q = top.query
        ref = q.name.decode() if isinstance(q.name, bytes) else str(q.name)
        for hit in top:
            if not hit.reported:
                continue
            doms = []
            for d in hit.domains:
                if not d.reported:
                    continue
                a = d.alignment
                ident = sum(1 for ch in a.identity_sequence if ch.isalpha())
                doms.append((float(d.pvalue), int(a.hmm_from), int(a.hmm_to), int(a.target_from), int(a.target_to),
                             ident, len(a.identity_sequence)))
            name = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
            out[name].append({"ref": ref, "bits": float(hit.score), "pvalue": float(hit.pvalue), "domains": doms})
    return out


def best_accepted(hits_for_target, target_len, ref_info, Z, thr, exclude=frozenset()):
    """Best-scoring reference of one target (references in ``exclude`` ignored, e.g. self references in a
    leave-one-out calibration) and whether it passes the thresholds -> dict, or None when no reference hit."""
    ranked = sorted((h for h in hits_for_target if h["ref"] not in exclude), key=lambda h: (-h["bits"], h["ref"]))
    if not ranked:
        return None
    best = ranked[0]
    info = ref_info[best["ref"]]
    doms = [d for d in best["domains"] if d[0] * Z <= thr["dom_evalue"]]
    rcov = _union([(d[1], d[2]) for d in doms]) / max(info["length"], 1) if doms else 0.0
    tcov = _union([(d[3], d[4]) for d in doms]) / max(target_len, 1) if doms else 0.0
    ident = sum(d[5] for d in doms) / max(sum(d[6] for d in doms), 1) if doms else 0.0
    e = best["pvalue"] * Z
    runner = next((h for h in ranked[1:] if ref_info[h["ref"]]["cluster"] != info["cluster"]), None)
    return {"ref_id": best["ref"], "cluster": info["cluster"], "family": info["family"],
            "protein_type": info["protein_type"], "bitscore": round(best["bits"], 2), "evalue": e, "Z": Z,
            "ref_cov": round(rcov, 3), "target_cov": round(tcov, 3), "identity": round(ident, 3),
            "n_domains": len(doms), "runner_up_ref": runner["ref"] if runner else "",
            "runner_up_cluster": ref_info[runner["ref"]]["cluster"] if runner else "",
            "runner_up_bitscore": round(runner["bits"], 2) if runner else "",
            "accepted": bool(doms) and e <= thr["evalue"] and rcov >= thr["ref_cov"] and tcov >= thr["target_cov"]}


def profile_scores(query_seq, targets, cpus=1):
    """{target id: (bit score, identity)} of every target that aligns to ONE profile built from ``query_seq``.

    HMMER's acceleration filters are off (as hmmsearch --max) and every alignment is reported, so a score does not
    depend on filter heuristics; bit scores do not depend on the number of targets. A target without any alignment
    is absent (treated as -inf). identity = identical aligned columns / aligned columns over all domains."""
    import pyhmmer
    alph = _alphabet()
    builder, bg = pyhmmer.plan7.Builder(alph), pyhmmer.plan7.Background(alph)
    q = pyhmmer.easel.TextSequence(name=b"query", sequence=query_seq).digitize(alph)
    hmm, _, _ = builder.build(q, bg)
    block, _ = _block(targets)
    out = {}
    if len(block) == 0:
        return out
    for top in pyhmmer.hmmer.hmmsearch([hmm], block, cpus=cpus, Z=max(len(targets), 1), E=1e9, domE=1e9,
                                       F1=1.0, F2=1.0, F3=1.0, bias_filter=False):
        for hit in top:
            name = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
            ident = cols = 0
            for d in hit.domains:
                a = d.alignment
                ident += sum(1 for ch in a.identity_sequence if ch.isalpha())
                cols += len(a.identity_sequence)
            out[name] = (float(hit.score), ident / cols if cols else 0.0)
    return out


def competitive_scores(island_seq, family_refs, host_seqs, cpus=1, exclude=frozenset()):
    """(best bit score against the family's references, best against the host copies), both with ONE profile built
    from the island protein, so the two scores share a query model; references in ``exclude`` are left out."""
    targets = {f"ref::{r['id']}": r["seq"] for r in family_refs if r["id"] not in exclude}
    targets.update({f"host::{k}": s for k, s in host_seqs.items()})
    best = {"ref": float("-inf"), "host": float("-inf")}
    for name, (bits, _) in profile_scores(island_seq, targets, cpus=cpus).items():
        kind = name.split("::", 1)[0]
        best[kind] = max(best[kind], bits)
    return best["ref"], best["host"]


def screen_genome(genome, proteome, island_of, refs, profiles, classes, thr, cpus=1):
    """Accepted rows of one genome (dicts with HIT_COLUMNS) after the paralog rule."""
    ref_info = {r["id"]: r for r in refs}
    Z = len(proteome)
    hits = search(profiles, proteome, Z, cpus=cpus)
    rows = []
    for pid, hs in hits.items():
        b = best_accepted(hs, len(proteome[pid]), ref_info, Z, thr)
        if b and b["accepted"]:
            b = dict(b)
            b.pop("accepted")
            b.update(accession=genome, gene_id=pid, island_uid=island_of.get(pid, ""), length_aa=len(proteome[pid]),
                     family_class=classes.get(b["cluster"], "plasmid_specific"))
            rows.append(b)
    host = collections.defaultdict(dict)                     # family -> {protein: seq} outside every island
    for r in rows:
        if not r["island_uid"]:
            host[r["cluster"]][r["gene_id"]] = proteome[r["gene_id"]]
    fam_refs = collections.defaultdict(list)
    for r in refs:
        fam_refs[r["cluster"]].append(r)
    for r in rows:
        r.update(outcome="", credited="", ref_bits_competitive="", host_bits_competitive="",
                 n_host_copies=len(host[r["cluster"]]))
        if not r["island_uid"]:
            r["outcome"] = "not on an island"
            continue
        if r["family_class"] == "plasmid_specific":
            r.update(outcome="plasmid-specific family", credited=1)
            continue
        hc = host[r["cluster"]]
        if not hc:
            r.update(outcome="sole copy (no host copy outside islands)", credited=0)
            continue
        cut = thr["paralog_identity"][r["cluster"]]
        if r["identity"] < cut:
            r.update(outcome="extra copy below the identity cutoff (%.3f < %.2f)" % (r["identity"], cut), credited=0)
            continue
        rb, hb = competitive_scores(proteome[r["gene_id"]], fam_refs[r["cluster"]], hc, cpus=cpus)
        r.update(ref_bits_competitive=round(rb, 2), host_bits_competitive=round(hb, 2))
        if rb > hb + thr["margin_bits"]:
            r.update(outcome="extra copy closer to plasmid references", credited=1)
        else:
            r.update(outcome="extra copy closer to a host copy", credited=0)
    return rows


# ================================================================================ island table
def island_rows(genes, hits_df, searched):
    """One row per island of the island-gene table."""
    out = []
    hd = hits_df[hits_df["island_uid"] != ""] if len(hits_df) else hits_df
    by_island = {u: g for u, g in hd.groupby("island_uid")} if len(hd) else {}
    for (uid, acc), g in genes.groupby(["island_uid", "accession"], sort=True):
        h = by_island.get(uid)
        n_search = int(g["gene_id"].isin(searched.get(acc, set())).sum())
        st = ("no proteome" if acc not in searched else "no island proteins" if n_search == 0 else "searched")
        cred, para = [], []
        if h is not None:
            for r in h.sort_values("gene_id").itertuples(index=False):
                txt = f"{r.gene_id}={r.cluster}|{r.protein_type}|{r.ref_id}|E={r.evalue:.2g}|refcov={r.ref_cov}"
                if r.family_class == "paralog_prone":
                    para.append(f"{r.gene_id}={r.cluster}|{r.protein_type}|{r.outcome}|ref={r.ref_bits_competitive}"
                                f"|host={r.host_bits_competitive}|host_copies={r.n_host_copies}")
                if str(r.credited) == "1":
                    cred.append(txt)
        fams = sorted({c.split("=", 1)[1].split("|", 1)[0] for c in cred})
        out.append({"island_uid": uid, "accession": acc, "status": st, "n_island_genes": len(g),
                    "n_proteins_searched": n_search, "n_credited": len(cred), "credited_families": ";".join(fams),
                    "credited_genes": ";".join(cred), "paralog_genes": ";".join(para)})
    return pd.DataFrame(out, columns=ISLAND_COLUMNS)


def load_island_genes(path):
    """CDS rows of island_genes.tsv with island_uid built/validated as everywhere else (mi_common.keys)."""
    genes = mio.read_tsv(path)
    for c in ("accession", "island_id", "gene_id"):
        if c not in genes.columns:
            raise ValueError(f"{path}: missing column {c!r}")
    if "gene_type" in genes.columns:
        genes = genes[genes["gene_type"].isin(["CDS", ""])]
    genes = genes.copy()
    if "genome" not in genes.columns:
        genes["genome"] = genes["accession"]
    genes["accession"] = genes["accession"].map(mio.norm_acc)
    try:
        return keys.add_uid(genes)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from e


def proteome_path(outbase, acc, dirs=()):
    """per_genome/<genome>/protein/protein.faa of an accession: the per-genome directories island_genes.tsv names for
    it (column genome: the input file's stem, e.g. GCF_000006805.1_ASM680v1 for accession GCF_000006805.1), then a
    directory named by the accession; None when there is none."""
    for d in [str(x) for x in dirs if str(x)] + [acc]:
        p = os.path.join(outbase, d, "protein", "protein.faa")
        if os.path.isfile(p):
            return p
    return None


def git_commit():
    try:
        return subprocess.run(["git", "-C", HERE, "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "unknown"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--island-genes", required=True, help="island_genes.tsv (accession, island_id, gene_id, gene_type)")
    ap.add_argument("--outbase", required=True, help="per_genome directory (<genome>/protein/protein.faa)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--domain", required=True, help="input domain A|B|M|G (archaea only)")
    ap.add_argument("--refs-dir", default=REFS_DIR)
    ap.add_argument("--config", default="", help="screen_config.tsv (default: REFS_DIR/screen_config.tsv)")
    ap.add_argument("--cpus", type=int, default=1)
    a = ap.parse_args(argv)
    status.require_domain(a.domain, ("A",), "the archaeal plasmid replication screen")
    import pyhmmer
    refs = load_refs(a.refs_dir)
    thr, classes, basis = load_config(a.refs_dir, a.config or None)
    unknown = sorted({r["cluster"] for r in refs} - set(classes))
    if unknown:
        raise ValueError(f"screen_config.tsv has no class for families {unknown}")
    genes = load_island_genes(a.island_genes)
    profiles = build_profiles(refs)
    rows, searched, missing = [], {}, []
    dirs = {acc: sorted(set(g["genome"].astype(str))) for acc, g in genes.groupby("accession")}
    for acc in sorted(genes["accession"].unique()):
        faa = proteome_path(a.outbase, acc, dirs.get(acc, []))
        if faa is None:
            missing.append(acc)
            continue
        prot = load_proteome(faa)
        searched[acc] = set(prot)
        island_of = {g: u for g, u in genes.loc[genes["accession"] == acc, ["gene_id", "island_uid"]].itertuples(index=False)}
        rows += screen_genome(acc, prot, island_of, refs, profiles, classes, thr, cpus=a.cpus)
    if missing:
        status.warn(f"no proteome (protein/protein.faa) for {len(missing)} genome(s): {missing[:10]}; their islands "
                    "are reported with status 'no proteome'")
    hits = pd.DataFrame(rows, columns=HIT_COLUMNS).sort_values(["accession", "gene_id"]) if rows else \
        pd.DataFrame(columns=HIT_COLUMNS)
    os.makedirs(a.outdir, exist_ok=True)
    mio.write_tsv_atomic(hits, os.path.join(a.outdir, "archrep_hits.tsv"))
    cen = []
    for (acc, cl), g in hits.groupby(["accession", "cluster"]) if len(hits) else []:
        cen.append({"accession": acc, "cluster": cl, "family": g["family"].iloc[0],
                    "family_class": g["family_class"].iloc[0], "n_on_islands": int((g["island_uid"] != "").sum()),
                    "n_outside_islands": int((g["island_uid"] == "").sum())})
    mio.write_tsv_atomic(pd.DataFrame(cen, columns=["accession", "cluster", "family", "family_class", "n_on_islands",
                                                    "n_outside_islands"]),
                         os.path.join(a.outdir, "archrep_host_copies.tsv"))
    isl = island_rows(genes, hits, searched)
    mio.write_tsv_atomic(isl, os.path.join(a.outdir, "archrep_islands.tsv"))
    man = [("refs_faa_sha256", sha256_file(os.path.join(a.refs_dir, "refs.faa"))),
           ("families_tsv_sha256", sha256_file(os.path.join(a.refs_dir, "families.tsv"))),
           ("screen_config_sha256", sha256_file(a.config or os.path.join(a.refs_dir, "screen_config.tsv"))),
           ("n_references", len(refs)), ("n_genomes_searched", len(searched)), ("genomes_without_proteome", ";".join(missing)),
           ("n_accepted_proteins", len(hits)), ("n_islands", len(isl)),
           ("n_islands_credited", int((isl["n_credited"] > 0).sum()) if len(isl) else 0),
           ("pyhmmer_version", pyhmmer.__version__), ("pipeline_commit", git_commit())]
    man += [(f"threshold_{k}", thr[k]) for k in THRESHOLD_KEYS]
    man += [(f"paralog_identity_{c}", v) for c, v in sorted(thr["paralog_identity"].items())]
    man += [(f"class_{c}", classes[c]) for c in sorted(classes)]
    man += [(f"basis_{k}", v) for k, v in sorted(basis.items())]
    mio.write_tsv_atomic(pd.DataFrame(man, columns=["key", "value"]), os.path.join(a.outdir, "archrep_manifest.tsv"))
    print(f"archaeal replication screen: {len(searched)} genome(s), {len(hits)} accepted protein(s), "
          f"{int((isl['n_credited'] > 0).sum()) if len(isl) else 0} of {len(isl)} island(s) with credited genes")
    return 0


if __name__ == "__main__":
    status.run_main(main)
