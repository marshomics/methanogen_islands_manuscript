#!/usr/bin/env bash
# =============================================================================
# annotate_cargo.sh  —  OPTIONAL curated functional annotation of island cargo.
#
# Predicts proteins on the island sequences and runs whichever of DefenseFinder,
# AMRFinderPlus and ISEScan are on PATH, then maps hits back onto islands to write
# results/curated_cargo.tsv  (accession, island_id, tool, system).
# compare_groups.py uses that file (via --curated-cargo) to add curated
# defense-system / resistance / IS comparisons alongside the keyword categories.
#
# Tools are NOT in the core env (heavy + DB downloads): see environment-annotation.yml.
# Any missing tool is simply skipped. Best-effort parsing tolerant to tool versions.
#
# Usage: bash annotate_cargo.sh -f island_sequences.fna -o results/ [-t threads]
# =============================================================================
set -uo pipefail

FASTA=""; OUT=""; THREADS=4
while [ $# -gt 0 ]; do
  case "$1" in
    -f) FASTA="$2"; shift 2;;
    -o) OUT="$2"; shift 2;;
    -t) THREADS="$2"; shift 2;;
    *) echo "unknown arg: $1"; exit 1;;
  esac
done
[ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "usage: annotate_cargo.sh -f island_sequences.fna -o results/ [-t N]"; exit 1; }
[ -s "$FASTA" ] || { echo "NOTE: $FASTA empty/missing; nothing to annotate."; exit 0; }
mkdir -p "$OUT/cargo_raw"
CURATED="$OUT/curated_cargo.tsv"
printf 'accession\tisland_id\ttool\tsystem\n' > "$CURATED"

# ---- proteins (prodigal meta mode); protein ids = "<accession>__<island_id>_<n>"
PROT="$OUT/cargo_raw/island_proteins.faa"
if command -v prodigal >/dev/null 2>&1; then
  prodigal -p meta -q -i "$FASTA" -a "$PROT" -o /dev/null 2>/dev/null || true
fi

mapback() {  # parse "<acc>__<island>_<n>" protein id -> "acc<TAB>island"
  python3 -c '
import sys,re
for pid in sys.stdin:
    pid=pid.strip()
    rec=re.sub(r"_\d+$","",pid)          # drop prodigal _N
    acc,_,isl=rec.partition("__")
    print("%s\t%s"%(acc,isl if isl else rec))'
}

# ---- DefenseFinder ----------------------------------------------------------
if command -v defense-finder >/dev/null 2>&1 && [ -s "$PROT" ]; then
  echo "  running DefenseFinder"
  defense-finder run -o "$OUT/cargo_raw/defensefinder" "$PROT" >/dev/null 2>&1 || true
  G=$(find "$OUT/cargo_raw/defensefinder" -name '*genes*.tsv' 2>/dev/null | head -1)
  if [ -s "${G:-}" ]; then
    python3 - "$G" "$CURATED" <<'PY'
import sys,csv,re
gpath,out=sys.argv[1],sys.argv[2]
with open(gpath) as fh:
    rd=csv.DictReader(fh,delimiter="\t"); rows=list(rd); cols=rd.fieldnames or []
hit=next((c for c in cols if c.lower() in ("hit_id","replicon","gene_name","hit")),None)
typ=next((c for c in cols if c.lower() in ("type","gene_name","subtype")),None)
with open(out,"a") as o:
    for r in rows:
        pid=(r.get(hit) or "").strip()
        rec=re.sub(r"_\d+$","",pid); acc,_,isl=rec.partition("__")
        o.write("%s\t%s\tDefenseFinder\t%s\n"%(acc,isl or rec,(r.get(typ) or "defense").strip()))
PY
  fi
fi

# ---- AMRFinderPlus (protein mode) ------------------------------------------
if command -v amrfinder >/dev/null 2>&1 && [ -s "$PROT" ]; then
  echo "  running AMRFinderPlus"
  amrfinder -p "$PROT" --threads "$THREADS" -o "$OUT/cargo_raw/amrfinder.tsv" >/dev/null 2>&1 || true
  if [ -s "$OUT/cargo_raw/amrfinder.tsv" ]; then
    python3 - "$OUT/cargo_raw/amrfinder.tsv" "$CURATED" <<'PY'
import sys,csv,re
amr,out=sys.argv[1],sys.argv[2]
with open(amr) as fh:
    rd=csv.DictReader(fh,delimiter="\t"); rows=list(rd); cols=rd.fieldnames or []
pidc=next((c for c in cols if c.lower() in ("protein identifier","protein_id","protein id","name")),None)
sysc=next((c for c in cols if c.lower() in ("class","subclass","element symbol","gene symbol")),None)
with open(out,"a") as o:
    for r in rows:
        pid=(r.get(pidc) or "").strip()
        rec=re.sub(r"_\d+$","",pid); acc,_,isl=rec.partition("__")
        o.write("%s\t%s\tAMRFinderPlus\t%s\n"%(acc,isl or rec,(r.get(sysc) or "AMR").strip()))
PY
  fi
fi

# ---- ISEScan (nucleotide) ---------------------------------------------------
if command -v isescan.py >/dev/null 2>&1 || command -v isescan >/dev/null 2>&1; then
  echo "  running ISEScan"
  ISE=$(command -v isescan.py || command -v isescan)
  "$ISE" --seqfile "$FASTA" --output "$OUT/cargo_raw/isescan" --nthread "$THREADS" >/dev/null 2>&1 || true
  T=$(find "$OUT/cargo_raw/isescan" -name '*.tsv' 2>/dev/null | head -1)
  if [ -s "${T:-}" ]; then
    python3 - "$T" "$CURATED" <<'PY'
import sys,csv
ise,out=sys.argv[1],sys.argv[2]
with open(ise) as fh:
    rd=csv.DictReader(fh,delimiter="\t"); rows=list(rd); cols=rd.fieldnames or []
seqc=next((c for c in cols if c.lower() in ("seqid","seqid ","seq_id","seqname")),cols[0] if cols else None)
famc=next((c for c in cols if c.lower() in ("family","cluster","type")),None)
with open(out,"a") as o:
    for r in rows:
        rec=(r.get(seqc) or "").strip(); acc,_,isl=rec.partition("__")
        o.write("%s\t%s\tISEScan\tIS:%s\n"%(acc,isl or rec,(r.get(famc) or "IS").strip()))
PY
  fi
fi

N=$(($(wc -l < "$CURATED") - 1))
if [ "$N" -le 0 ]; then
  echo "  no curated-annotation tools available (DefenseFinder/AMRFinder/ISEScan); wrote header-only $CURATED"
  echo "  install them via environment-annotation.yml to enable curated cargo comparisons"
else
  echo "  curated cargo hits: $N  -> $CURATED"
fi
