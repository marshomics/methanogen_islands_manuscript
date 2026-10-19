#!/usr/bin/env bash
# =============================================================================
# annotate_cargo.sh  —  OPTIONAL curated functional annotation of island cargo.
#
# Runs whichever of DefenseFinder (+AntiDefenseFinder), AMRFinderPlus (--plus) and ISEScan are installed on the
# island proteins/sequences and writes  <out>/curated_cargo.tsv :
#   accession, island_id, tool, system, island_uid, activity, detail, n_proteins, proteins
# (one row per DefenseFinder system, per AMRFinderPlus element, per ISEScan IS element). compare_groups.py
# (--curated-cargo) and adaptive_cargo.py (--curated-cargo) read it.
#
# Proteins  (DC-29) with --island-genes/--outbase: the islands' own Prokka proteins (the gene models used by
#           adaptive_cargo.py and island_replication_arcogs.py), renamed <island_uid>_<k> in coordinate order;
#           otherwise prodigal -p meta on the island sequences (ids <island_uid>_<n>; a warning says the gene
#           models differ from the cargo tables).
# DefenseFinder (DC-27, DC-28) runs with --db-type gembase, so every island is its own replicon and no system is
#           assembled across island or genome boundaries; -a adds AntiDefenseFinder. Rows come from the SYSTEMS
#           table (sys_id, type, subtype, activity, protein_in_syst), one per system; antidefense systems get tool
#           'AntiDefenseFinder'. With --defense-islands-dir the genome-level DefenseFinder calls already mapped onto
#           islands by defense_islands.py are reused instead (island-borne systems; no island-level re-run).
# AMRFinderPlus (DC-29) runs with --plus (AMR, STRESS incl. metal/biocide, VIRULENCE); system = Type:Subtype:Class,
#           detail = element symbol.
# Checks    columns are chosen by preference order; every parsed island must be a sequence of the island FASTA.
# Failures (DC-30): each tool's version, exit code, runtime and record count go to <out>/cargo_raw/tools_run.tsv and
#           its stderr to <out>/cargo_raw/logs/<tool>.log. A tool that is installed but fails makes the script exit
#           1 without writing curated_cargo.tsv; when no tool is available it exits 3 (NOT_APPLICABLE). Outputs of a
#           previous run are removed first; curated_cargo.tsv is written atomically.
#
# Usage: bash annotate_cargo.sh -f island_sequences.fna -o results/ [-t threads]
#          [--island-genes results/island_genes.tsv --outbase per_genome] [--defense-islands-dir DIR]
#          [--tools defensefinder,amrfinder,isescan] [--defensefinder-models DIR] [--amrfinder-db DIR]
#          [--domain A|B|M|G]
# Tools are not in the core env (heavy + databases): see environment-annotation.yml.
# =============================================================================
set -uo pipefail

FASTA=""; OUT=""; THREADS=4; GENES=""; OUTBASE=""; DEFISL=""; TOOLS="defensefinder,amrfinder,isescan"
DFMODELS=""; AMRDB=""; DOMAIN=""
usage() { echo "usage: annotate_cargo.sh -f island_sequences.fna -o results/ [-t N] [--island-genes F --outbase DIR] [--defense-islands-dir DIR] [--tools LIST] [--defensefinder-models DIR] [--amrfinder-db DIR] [--domain A|B|M|G]" >&2; }
while [ $# -gt 0 ]; do
  case "$1" in
    -f|--fasta) FASTA="${2:-}"; shift 2;;
    -o|--outdir) OUT="${2:-}"; shift 2;;
    -t|--threads) THREADS="${2:-}"; shift 2;;
    --island-genes) GENES="${2:-}"; shift 2;;
    --outbase) OUTBASE="${2:-}"; shift 2;;
    --defense-islands-dir) DEFISL="${2:-}"; shift 2;;
    --tools) TOOLS="${2:-}"; shift 2;;
    --defensefinder-models) DFMODELS="${2:-}"; shift 2;;
    --amrfinder-db) AMRDB="${2:-}"; shift 2;;
    --domain) DOMAIN="${2:-}"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "ERROR: unknown argument: $1" >&2; usage; exit 2;;
  esac
done
[ -n "$FASTA" ] && [ -n "$OUT" ] || { usage; exit 2; }
case "$THREADS" in ''|*[!0-9]*) echo "ERROR: -t needs an integer" >&2; exit 2;; esac
case "$DOMAIN" in ''|A|B|M|G) ;; *) echo "ERROR: --domain must be A, B, M or G" >&2; exit 2;; esac
if { [ -n "$GENES" ] && [ -z "$OUTBASE" ]; } || { [ -z "$GENES" ] && [ -n "$OUTBASE" ]; }; then
  echo "ERROR: --island-genes and --outbase go together" >&2; exit 2
fi
BIN="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RAW="$OUT/cargo_raw"; LOGS="$RAW/logs"; CURATED="$OUT/curated_cargo.tsv"; RUNS="$RAW/tools_run.tsv"
PROT="$RAW/island_proteins.faa"; PMAP="$RAW/island_proteins_map.tsv"
mkdir -p "$OUT"
# stale outputs of a previous run must not survive this one
rm -rf "$RAW/defensefinder" "$RAW/isescan" "$LOGS"
rm -f "$CURATED" "$RUNS" "$PROT" "$PMAP" "$RAW/amrfinder.tsv" "$RAW/defense_islands_reuse.tsv"
if [ ! -s "$FASTA" ]; then
  echo "NOT_APPLICABLE: island FASTA $FASTA is missing or empty (no islands to annotate)" >&2; exit 3
fi
mkdir -p "$RAW" "$LOGS"
printf 'tool\tversion\tstatus\trc\tseconds\tn_records\tcommand\tlog\n' > "$RUNS"
FAILED=0; RAN=0

want() { case ",$TOOLS," in *",$1,"*) return 0;; *) return 1;; esac; }
record() {  # tool version status rc seconds n_records command log  (tabs/newlines in a field become spaces)
  local f out=""
  for f in "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8"; do
    f=${f//$'\t'/ }; f=${f//$'\n'/ }; f=${f//$'\r'/ }
    out="${out:+$out$'\t'}$f"
  done
  printf '%s\n' "$out" >> "$RUNS"
  [ "$3" = "failed" ] && FAILED=1
  case "$3" in ok|reused) RAN=1;; esac
  return 0
}
run_tool() {  # name log cmd... : runs, times, returns the tool's exit code
  local name="$1" log="$2"; shift 2
  local t0; t0=$(date +%s)
  "$@" > "$log" 2>&1
  local rc=$?
  LAST_SECONDS=$(( $(date +%s) - t0 ))
  return $rc
}
nrec() { local f="$1"; [ -s "$f" ] && echo $(( $(wc -l < "$f") - 1 )) || echo 0; }
nseq() { local n; n=$(grep -c '^>' "$1" 2>/dev/null) || true; echo "${n:-0}"; }   # grep -c prints 0 AND exits 1
[ -n "$DOMAIN" ] && echo "  domain: $DOMAIN (the curated tools are domain-neutral; AMRFinderPlus is bacteria-centred)"

# ---- proteins (one gene model for all cargo analyses when Prokka proteins are available) -------------------
NEED_PROT=0; { want defensefinder && [ -z "$DEFISL" ]; } && NEED_PROT=1; want amrfinder && NEED_PROT=1
if [ "$NEED_PROT" = 1 ]; then
  if [ -n "$GENES" ]; then
    t0=$(date +%s)
    python3 - "$BIN" "$GENES" "$OUTBASE" "$FASTA" "$PROT" "$PMAP" > "$LOGS/island_proteins.log" 2>&1 <<'PY'
import csv, glob, os, sys
bin_, genes, outbase, fasta, prot, pmap = sys.argv[1:7]
sys.path.insert(0, bin_)
from mi_common import keys
isl = set()
with open(fasta) as fh:
    for ln in fh:
        if ln.startswith(">"):
            isl.add(ln[1:].split()[0])
by_genome, gdirs = {}, {}
with open(genes, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r.get("gene_type", "CDS") not in ("CDS", ""):
            continue
        uid = r.get("island_uid") or keys.island_uid(r["accession"], r["island_id"])
        by_genome.setdefault(r["accession"], []).append((uid, int(r["gene_start"]), r["gene_id"]))
        if r.get("genome"):
            gdirs.setdefault(r["accession"], set()).add(r["genome"])


def proteome(acc):
    """<outbase>/<gid>/protein/protein.faa (TIGER); gid = accession (contract 2.3), else the 'genome' column,
    else one unique pre-contract '<accession>_<assembly name>' directory."""
    for d in [acc] + sorted(gdirs.get(acc, set()) - {acc}):
        p = os.path.join(outbase, d, "protein", "protein.faa")
        if os.path.isfile(p):
            return p
    hits = sorted(glob.glob(os.path.join(outbase, glob.escape(acc) + "_*", "protein", "protein.faa")))
    if len(hits) > 1:
        sys.exit(f"ERROR: several proteomes match accession {acc}: {hits[:3]}")
    if not hits:
        sys.exit(f"ERROR: no proteome for {acc}: looked for {os.path.join(outbase, acc, 'protein', 'protein.faa')}")
    return hits[0]
miss_isl = sorted({u for v in by_genome.values() for u, _s, _g in v} - isl)
if miss_isl:
    sys.exit(f"ERROR: {len(miss_isl)} island(s) of {genes} are not in {fasta}, e.g. {miss_isl[:3]}")
n = 0
with open(prot, "w") as fa, open(pmap, "w") as mp:
    mp.write("protein_id\tisland_uid\taccession\tisland_id\tgene_id\n")
    for genome, rows in sorted(by_genome.items()):
        faa = proteome(genome)
        seqs, name = {}, None
        with open(faa) as fh:
            for ln in fh:
                if ln.startswith(">"):
                    name = ln[1:].split()[0]; seqs[name] = []
                elif name:
                    seqs[name].append(ln.strip())
        k = {}
        for uid, start, gid in sorted(rows, key=lambda x: (x[0], x[1])):
            s = "".join(seqs.get(gid, []))
            if not s:
                sys.exit(f"ERROR: gene {gid} of {uid} not in {faa}")
            k[uid] = k.get(uid, 0) + 1
            pid = f"{uid}_{k[uid]}"
            fa.write(f">{pid}\n{s}\n")
            acc, iid = keys.split_uid(uid)
            mp.write(f"{pid}\t{uid}\t{acc}\t{iid}\t{gid}\n")
            n += 1
print(f"island proteins: {n} from {len(by_genome)} genomes")
PY
    rc=$?
    record island_proteins prokka "$([ $rc = 0 ] && echo ok || echo failed)" "$rc" "$(( $(date +%s) - t0 ))" \
      "$(nseq "$PROT")" "Prokka proteins of --island-genes" "$LOGS/island_proteins.log"
    [ $rc = 0 ] || { echo "ERROR: building island proteins failed: $(tail -1 "$LOGS/island_proteins.log")" >&2; }
  elif command -v prodigal >/dev/null 2>&1; then
    echo "  WARNING: no --island-genes/--outbase: predicting proteins with prodigal -p meta; gene models differ from" \
         "island_genes.tsv (adaptive_cargo.py, replication screen)" >&2
    V=$(prodigal -v 2>&1 | grep -o 'V[0-9.]*' | head -1)
    run_tool prodigal "$LOGS/prodigal.log" prodigal -p meta -q -i "$FASTA" -a "$PROT" -o /dev/null; rc=$?
    if [ $rc = 0 ]; then
      awk 'BEGIN{OFS="\t"; print "protein_id","island_uid","accession","island_id","gene_id"}
           /^>/{id=substr($1,2); u=id; sub(/_[0-9]+$/,"",u); n=index(u,"__"); print id,u,substr(u,1,n-1),substr(u,n+2),id}' \
        "$PROT" > "$PMAP"
    fi
    record prodigal "${V:-unknown}" "$([ $rc = 0 ] && echo ok || echo failed)" "$rc" "$LAST_SECONDS" \
      "$(nseq "$PROT")" "prodigal -p meta -q -i $FASTA -a $PROT" "$LOGS/prodigal.log"
  else
    record proteins NA skipped_not_installed NA 0 0 "no --island-genes and no prodigal" ""
  fi
fi
HAVE_PROT=0; [ -s "$PROT" ] && [ "$FAILED" = 0 ] && HAVE_PROT=1

# ---- DefenseFinder -----------------------------------------------------------------------------------------
if want defensefinder; then
  if [ -n "$DEFISL" ]; then
    if [ -s "$DEFISL/defense_systems_annotated.tsv" ]; then
      record defensefinder genome-level reused 0 0 \
        "$(awk -F'\t' 'FNR==1{for(i=1;i<=NF;i++) if($i=="on_island") c=i; next} $c=="yes"' "$DEFISL/defense_systems_annotated.tsv" "$DEFISL/antidefense_systems_annotated.tsv" 2>/dev/null | wc -l | tr -d ' ')" \
        "defense_islands.py tables in $DEFISL" ""
    else
      echo "ERROR: --defense-islands-dir $DEFISL has no defense_systems_annotated.tsv" >&2
      record defensefinder genome-level failed 1 0 0 "defense_islands.py tables in $DEFISL" ""
    fi
  elif ! command -v defense-finder >/dev/null 2>&1; then
    record defensefinder NA skipped_not_installed NA 0 0 "" ""
  elif [ "$HAVE_PROT" != 1 ]; then
    record defensefinder NA skipped_no_proteins NA 0 0 "" ""
  else
    echo "  running DefenseFinder (gembase: one replicon per island; with AntiDefenseFinder)"
    V=$(defense-finder version 2>&1 | grep -o '[0-9][0-9.]*' | head -1)
    DFOPT=(run --db-type gembase -a -w "$THREADS" -o "$RAW/defensefinder")
    [ -n "$DFMODELS" ] && DFOPT+=(--models-dir "$DFMODELS")
    run_tool defensefinder "$LOGS/defensefinder.log" defense-finder "${DFOPT[@]}" "$PROT"; rc=$?
    S=$(find "$RAW/defensefinder" -name '*defense_finder_systems.tsv' 2>/dev/null | head -1)
    if [ $rc != 0 ] || [ -z "$S" ]; then
      echo "ERROR: DefenseFinder failed (rc=$rc); see $LOGS/defensefinder.log" >&2
      record defensefinder "${V:-unknown}" failed "$rc" "$LAST_SECONDS" 0 "defense-finder ${DFOPT[*]} $PROT" "$LOGS/defensefinder.log"
    else
      record defensefinder "${V:-unknown}" ok "$rc" "$LAST_SECONDS" "$(nrec "$S")" "defense-finder ${DFOPT[*]} $PROT" "$LOGS/defensefinder.log"
    fi
  fi
fi

# ---- AMRFinderPlus (--plus: AMR + STRESS (metal, biocide) + VIRULENCE) -------------------------------------
if want amrfinder; then
  if ! command -v amrfinder >/dev/null 2>&1; then
    record amrfinder NA skipped_not_installed NA 0 0 "" ""
  elif [ "$HAVE_PROT" != 1 ]; then
    record amrfinder NA skipped_no_proteins NA 0 0 "" ""
  else
    echo "  running AMRFinderPlus --plus"
    AOPT=(-p "$PROT" --plus --threads "$THREADS" -o "$RAW/amrfinder.tsv")
    [ -n "$AMRDB" ] && AOPT+=(-d "$AMRDB")
    V=$(amrfinder --version 2>/dev/null | head -1)
    DBV=$(amrfinder ${AMRDB:+-d "$AMRDB"} -V 2>/dev/null | grep -i 'database version' | head -1 | sed 's/.*: *//')
    run_tool amrfinder "$LOGS/amrfinder.log" amrfinder "${AOPT[@]}"; rc=$?
    if [ $rc != 0 ] || [ ! -s "$RAW/amrfinder.tsv" ]; then
      echo "ERROR: AMRFinderPlus failed (rc=$rc); see $LOGS/amrfinder.log" >&2
      record amrfinder "${V:-unknown} db ${DBV:-unknown}" failed "$rc" "$LAST_SECONDS" 0 "amrfinder ${AOPT[*]}" "$LOGS/amrfinder.log"
    else
      record amrfinder "${V:-unknown} db ${DBV:-unknown}" ok "$rc" "$LAST_SECONDS" "$(nrec "$RAW/amrfinder.tsv")" "amrfinder ${AOPT[*]}" "$LOGS/amrfinder.log"
    fi
  fi
fi

# ---- ISEScan (nucleotide) -----------------------------------------------------------------------------------
if want isescan; then
  ISE=$(command -v isescan.py || command -v isescan || true)
  if [ -z "$ISE" ]; then
    record isescan NA skipped_not_installed NA 0 0 "" ""
  else
    echo "  running ISEScan"
    V=$("$ISE" --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1)
    run_tool isescan "$LOGS/isescan.log" "$ISE" --seqfile "$FASTA" --output "$RAW/isescan" --nthread "$THREADS"; rc=$?
    T=$(find "$RAW/isescan" -name '*.tsv' 2>/dev/null | head -1)
    if [ $rc != 0 ]; then
      echo "ERROR: ISEScan failed (rc=$rc); see $LOGS/isescan.log" >&2
      record isescan "${V:-unknown}" failed "$rc" "$LAST_SECONDS" 0 "$ISE --seqfile $FASTA" "$LOGS/isescan.log"
    else
      record isescan "${V:-unknown}" ok "$rc" "$LAST_SECONDS" "$( [ -n "$T" ] && nrec "$T" || echo 0)" "$ISE --seqfile $FASTA" "$LOGS/isescan.log"
    fi
  fi
fi

if [ "$FAILED" = 1 ]; then
  echo "ERROR: at least one curated-annotation step failed; $CURATED not written (see $RUNS)" >&2
  exit 1
fi
if [ "$RAN" = 0 ]; then
  echo "NOT_APPLICABLE: no curated-annotation tool available (DefenseFinder, AMRFinderPlus, ISEScan); install them via environment-annotation.yml (see $RUNS)" >&2
  exit 3
fi

# ---- parse every completed tool into one table, validated against the island FASTA --------------------------
python3 - "$BIN" "$FASTA" "$RAW" "$RUNS" "$PMAP" "$DEFISL" "$CURATED" <<'PY'
import csv, glob, os, re, sys
bin_, fasta, raw, runs, pmap, defisl, out = sys.argv[1:8]
sys.path.insert(0, bin_)
from mi_common import keys
csv.field_size_limit(10 ** 8)


def pick(cols, *names):
    """First of ``names`` (preference order, case-insensitive) present in ``cols`` (DC-27)."""
    low = {c.lower(): c for c in cols}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    return None


def table(path):
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd), rd.fieldnames or []


islands = set()
with open(fasta) as fh:
    for ln in fh:
        if ln.startswith(">"):
            islands.add(ln[1:].split()[0])
prot2uid = {}
if os.path.isfile(pmap):
    for r in table(pmap)[0]:
        prot2uid[r["protein_id"]] = r["island_uid"]
status = {r["tool"]: r["status"] for r in table(runs)[0]}


def uid_of_protein(pid):
    return prot2uid.get(pid) or re.sub(r"_\d+$", "", pid)


rows = []
if status.get("defensefinder") == "ok":
    path = glob.glob(os.path.join(raw, "defensefinder", "**", "*defense_finder_systems.tsv"), recursive=True)[0]
    recs, cols = table(path)
    c_prot = pick(cols, "protein_in_syst")
    c_sub = pick(cols, "subtype", "type")
    c_type = pick(cols, "type", "subtype")
    c_act = pick(cols, "activity")
    if c_prot is None or c_sub is None:
        sys.exit(f"ERROR: {path}: not a DefenseFinder systems table (columns {cols})")
    seen, n_dup = set(), 0
    for r in recs:
        line = tuple(r.get(c, "") for c in cols)
        if line in seen:                 # DefenseFinder 3.0.0 can print a system line twice
            n_dup += 1
            continue
        seen.add(line)
        prots = [p for p in (r[c_prot] or "").split(",") if p]
        uids = sorted({uid_of_protein(p) for p in prots})
        if len(uids) != 1:
            sys.exit(f"ERROR: DefenseFinder system {r.get('sys_id')} spans {len(uids)} islands {uids[:3]} (gembase mode expected)")
        act = (r.get(c_act) or "Defense") if c_act else "Defense"
        rows.append({"island_uid": uids[0], "tool": "AntiDefenseFinder" if act.lower().startswith("anti") else "DefenseFinder",
                     "system": r[c_sub] or r[c_type], "activity": act, "detail": r[c_type] or "",
                     "n_proteins": len(prots), "proteins": ",".join(prots)})
    if n_dup:
        print(f"NOTE: {n_dup} exact duplicate DefenseFinder system line(s) in {path} dropped", file=sys.stderr)
elif status.get("defensefinder") == "reused":
    for fn in ("defense_systems_annotated.tsv", "antidefense_systems_annotated.tsv"):
        p = os.path.join(defisl, fn)
        if not os.path.isfile(p):
            continue
        recs, cols = table(p)
        for r in recs:
            if r.get("on_island") != "yes" or not r.get("island_uid"):
                continue
            act = r.get("activity") or ("Antidefense" if fn.startswith("anti") else "Defense")
            rows.append({"island_uid": r["island_uid"],
                         "tool": "AntiDefenseFinder" if act.lower().startswith("anti") else "DefenseFinder",
                         "system": r.get("subtype") or r.get("type", ""), "activity": act,
                         "detail": "genome-level DefenseFinder call mapped by defense_islands.py (%s)" % r.get("sys_id", ""),
                         "n_proteins": r.get("n_genes_total", ""), "proteins": ""})
if status.get("amrfinder") == "ok":
    recs, cols = table(os.path.join(raw, "amrfinder.tsv"))
    c_pid = pick(cols, "Protein id", "Protein identifier", "protein_id")
    c_sym = pick(cols, "Element symbol", "Gene symbol")
    c_typ = pick(cols, "Type", "Element type")
    c_sub = pick(cols, "Subtype", "Element subtype")
    c_cls = pick(cols, "Class")
    c_scl = pick(cols, "Subclass")
    if c_pid is None or c_typ is None:
        sys.exit(f"ERROR: unexpected AMRFinderPlus columns {cols}")
    for r in recs:
        pid = r[c_pid]
        parts = [r.get(c_typ, "") or "NA", (r.get(c_sub, "") if c_sub else "") or "NA", (r.get(c_cls, "") if c_cls else "") or "NA"]
        rows.append({"island_uid": uid_of_protein(pid), "tool": "AMRFinderPlus", "system": ":".join(parts),
                     "activity": "", "detail": ";".join(x for x in (r.get(c_sym, "") if c_sym else "",
                                                                    (r.get(c_scl, "") if c_scl else "")) if x and x != "NA"),
                     "n_proteins": 1, "proteins": pid})
if status.get("isescan") == "ok":
    for path in glob.glob(os.path.join(raw, "isescan", "**", "*.tsv"), recursive=True):
        recs, cols = table(path)
        c_seq = pick(cols, "seqID", "seq_id", "seqid", "seqname")
        c_fam = pick(cols, "family", "cluster", "type")
        if c_seq is None:
            sys.exit(f"ERROR: {path}: no seqID column")
        for r in recs:
            rows.append({"island_uid": r[c_seq].strip(), "tool": "ISEScan", "system": "IS:%s" % ((r.get(c_fam) or "IS").strip()),
                         "activity": "", "detail": "%s-%s" % (r.get("isBegin", ""), r.get("isEnd", "")),
                         "n_proteins": "", "proteins": ""})
bad = sorted({r["island_uid"] for r in rows} - islands)
if bad:
    sys.exit(f"ERROR: {len(bad)} parsed island(s) are not sequences of {fasta}, e.g. {bad[:3]} (parser/ID mismatch)")
tmp = out + ".tmp"
cols = ["accession", "island_id", "tool", "system", "island_uid", "activity", "detail", "n_proteins", "proteins"]
with open(tmp, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for r in sorted(rows, key=lambda x: (x["island_uid"], x["tool"], x["system"])):
        acc, iid = keys.split_uid(r["island_uid"])
        w.writerow([acc, iid, r["tool"], r["system"], r["island_uid"], r["activity"], r["detail"], r["n_proteins"], r["proteins"]])
os.replace(tmp, out)
by_tool = {}
for r in rows:
    by_tool[r["tool"]] = by_tool.get(r["tool"], 0) + 1
print(f"  curated cargo rows: {len(rows)} {by_tool} in {len({r['island_uid'] for r in rows})} islands -> {out}")
PY
rc=$?
if [ $rc != 0 ]; then
  rm -f "$CURATED" "$CURATED.tmp"
  echo "ERROR: parsing the curated-annotation outputs failed (rc=$rc)" >&2
  exit 1
fi
column -t -s $'\t' "$RUNS" 2>/dev/null || cat "$RUNS"
exit 0
