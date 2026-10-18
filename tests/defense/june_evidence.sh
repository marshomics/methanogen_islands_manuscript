#!/usr/bin/env bash
# =============================================================================
# June 2026 evidence runs of the defense leaf on the real Methanobrevibacter data (73 genomes; morty).
#
#   bash tests/defense/june_evidence.sh OUTDIR PIPELINE_COMMIT        (run from the repository root)
#
# Steps: legacy June fixture tables -> contract format (tests/defense/defense_june_inputs.py, safe_island_id rule);
# defense_islands.py on the genome-level DefenseFinder table + Prokka GFFs; island_replication_arcogs.py against
# the full arCOG database (competition all, and panel-only for comparison); annotate_cargo.sh with DefenseFinder
# and AMRFinderPlus on the island proteins (plus a forced failure and the --defense-islands-dir reuse path);
# adaptive_cargo.py on the island genes with the curated evidence; pytest tests/defense in the run environment.
# tests/defense/june_evidence_summary.py then writes the evidence files (with pipeline_commit) into OUTDIR/evidence.
# Paths default to the morty locations and can be overridden:
#   MI_PY (python with pandas, scipy, statsmodels, matplotlib, pyhmmer), MI_DF_TABLE, MI_GFF_DIR, MI_FNA_DIR,
#   MI_JUNE_OUTPUT (per_genome/ and results/island_sequences.fna of the June run), MI_ARCOG_DB, MI_DF_BIN,
#   MI_AMR_BIN, MI_AMR_DB, MI_DF_MODELS, MI_THREADS
# =============================================================================
set -uo pipefail
OUT=${1:?usage: june_evidence.sh OUTDIR PIPELINE_COMMIT}; SHA=${2:?pipeline commit}
PY=${MI_PY:-/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander/bin/python}
DATA=/ebio/abt3_projects2/methanogen_defense/data
DF_TABLE=${MI_DF_TABLE:-$DATA/defensefinder/defense_systems_combined.txt}
GFF_DIR=${MI_GFF_DIR:-$DATA/gff_combined}
FNA_DIR=${MI_FNA_DIR:-$DATA/fna_combined}
JUNE=${MI_JUNE_OUTPUT:-/ebio/abt3_scratch/jmarsh/software/meth_islands/output}
ARCOG_DB=${MI_ARCOG_DB:-/ebio/abt3_scratch/jmarsh/software/meth_islands/hmms/hmm/arCOGs_combined.h3m}
DF_BIN=${MI_DF_BIN:-/tmp/global2/jmarsh/code/conda_envs/macsyfinder/bin}
AMR_BIN=${MI_AMR_BIN:-/tmp/global2/jmarsh/code/conda_envs/hgn-checks/bin}
AMR_DB=${MI_AMR_DB:-/ebio/abt3_projects2/databases_no-backup/bakta-dbs/db/amrfinderplus-db/latest}
DF_MODELS=${MI_DF_MODELS:-/ebio/abt3_scratch/jmarsh/software/science/leaf_defense/probe4/df_models}
T=${MI_THREADS:-4}
mkdir -p "$OUT/in" "$OUT/logs"
STEPS="$OUT/steps.tsv"; printf 'step\trc\tseconds\tcommand\n' > "$STEPS"
step() {  # name cmd... ; stdout+stderr -> logs/<name>.log
  local name=$1; shift; local t0; t0=$(date +%s)
  "$@" > "$OUT/logs/$name.log" 2>&1; local rc=$?
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$(( $(date +%s) - t0 ))" "$*" >> "$STEPS"
  echo "$name rc=$rc"; return 0
}
IN=$OUT/in
step convert "$PY" tests/defense/defense_june_inputs.py "$IN" --island-fasta "$JUNE/results/island_sequences.fna"
"$PY" - "$IN/genome_table.tsv" "$FNA_DIR" "$IN/genomes.list" <<'PY'
import csv, os, sys
gt, fna, out = sys.argv[1:4]
accs = [r["accession"] for r in csv.DictReader(open(gt), delimiter="\t")]
with open(out, "w") as fh:
    for a in accs:
        p = os.path.join(fna, a + ".fna")
        if os.path.isfile(p):
            fh.write(p + "\n")
PY
META=$(awk -F'\t' '$1=="metadata"{print $2}' "$OUT/logs/convert.log")
# ---- defense_islands.py
step defense_islands "$PY" bin/defense_islands.py --defensefinder "$DF_TABLE" --gff-dir "$GFF_DIR" \
  --island-calls "$IN/island_calls.tsv" --island-classification "$IN/island_classification.tsv" \
  --genome-table "$IN/genome_table.tsv" --replicon-summary "$IN/replicon_summary.tsv" --genome-list "$IN/genomes.list" \
  --metadata "$META" --allow-missing-metadata --domain A --outdir "$OUT/defense_islands"
step defense_islands_any "$PY" bin/defense_islands.py --defensefinder "$DF_TABLE" --gff-dir "$GFF_DIR" \
  --island-calls "$IN/island_calls.tsv" --island-classification "$IN/island_classification.tsv" \
  --genome-table "$IN/genome_table.tsv" --replicon-summary "$IN/replicon_summary.tsv" --genome-list "$IN/genomes.list" \
  --metadata "$META" --allow-missing-metadata --domain A --island-rule any --outdir "$OUT/defense_islands_any"
# ---- replication arCOGs (full database competition, and panel-only = the audited behaviour)
for comp in all panel; do
  step "replication_$comp" "$PY" bin/island_replication_arcogs.py --island-calls "$IN/island_calls.tsv" \
    --island-genes "$IN/island_genes.tsv" --island-classification "$IN/island_classification.tsv" \
    --genome-table "$IN/genome_table.tsv" --outbase "$JUNE/per_genome" --hmm-db "$ARCOG_DB" \
    --arcog-table hmms/arcog_replication.tsv --domain A --competition "$comp" --cpus "$T" --outdir "$OUT/replication_$comp"
done
# ---- curated cargo (DefenseFinder + AMRFinderPlus on the islands' Prokka proteins)
export PATH="$DF_BIN:$AMR_BIN:$(dirname "$PY"):$PATH"
CARGO=(-f "$IN/island_sequences.fna" -t "$T" --island-genes "$IN/island_genes.tsv" --outbase "$JUNE/per_genome"
       --defensefinder-models "$DF_MODELS" --amrfinder-db "$AMR_DB" --domain A)
step annotate_cargo bash bin/annotate_cargo.sh "${CARGO[@]}" -o "$OUT/cargo" --tools defensefinder,amrfinder
step annotate_cargo_fail bash bin/annotate_cargo.sh -f "$IN/island_sequences.fna" -t "$T" --island-genes "$IN/island_genes.tsv" \
  --outbase "$JUNE/per_genome" --amrfinder-db /nonexistent_amrfinder_db --tools amrfinder -o "$OUT/cargo_fail"
step annotate_cargo_reuse bash bin/annotate_cargo.sh -f "$IN/island_sequences.fna" -t "$T" \
  --defense-islands-dir "$OUT/defense_islands" --tools defensefinder -o "$OUT/cargo_reuse"
# ---- adaptive cargo
step adaptive_cargo "$PY" bin/adaptive_cargo.py --genes "$IN/island_genes.tsv" --island-calls "$IN/island_calls.tsv" \
  --genome-table "$IN/genome_table.tsv" --metadata "$META" --allow-missing-metadata --domain A \
  --curated-cargo "$OUT/cargo/curated_cargo.tsv" --defense-islands-dir "$OUT/defense_islands" --outdir "$OUT/adaptive_cargo"
# ---- tests in the run environment (pyhmmer available here)
step pytest "$PY" -m pytest -q -p no:cacheprovider tests/defense -rs
step summary "$PY" tests/defense/june_evidence_summary.py "$OUT" "$SHA"
cat "$STEPS"
