#!/usr/bin/env bash
# Integration runs of the merged pipeline for gates I1-I3 (leaf 1.3). Run on morty inside an SGE job:
#   qsub -pe parallel 4 -l h_vmem=10G ... tests/integration/run_integration.sh <run> <root>
#   <run> = controls_bact | controls_arch | methanogens
# Each run goes through tools/run_recorded.sh (logs/run_info.tsv) and is harvested with tools/harvest_run.sh into
# <root>/harvest/<run>/ for download to tests/integration/runs/<run>/. Inputs and databases are those recorded in
# tests/integration/PROVENANCE.md. Environment: the validated core environment first on PATH (python3 and the shared
# tools), the MGE environment after it (geNomad, CheckV, VirSorter2); no MI_ALLOW_SCRIPT_SKEW.
set -u
run=$1; root=$2
REPO=${MI_REPO:-$(cd "$(dirname "$0")/../.." && pwd -P)}
# qsub copies a submitted script to its spool directory: submit with 'qsub -b y bash <this script>' or set MI_REPO
[ -f "$REPO/run_pipeline.sh" ] && [ -f "$REPO/tools/run_recorded.sh" ] || { echo "not a pipeline checkout: $REPO (set MI_REPO)" >&2; exit 2; }
S=/ebio/abt3_scratch/jmarsh/software/science
ENV=$S/env/tiger_islander; ENVM=$S/env/tiger_islander_mge
DB=/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db
CTL=$S/.claude-science/jobs/74229608-29b5-42d6-ae04-e4ff08d5ae9b
CIN=$S/integration/control_inputs
MD=/ebio/abt3_projects2/methanogen_defense/data
unset MI_ALLOW_SCRIPT_SKEW
CONDABIN=/ebio/abt3_projects/software/miniconda3/condabin   # conda only: VirSorter2's Snakemake rules activate the
                                                           # environments 'virsorter setup' built in its database
export TMPDIR=/tmp/${USER}/mi_integ_${JOB_ID:-$$}; mkdir -p "$TMPDIR/wrap"
wrap() {  # wrap NAME ENVDIR: NAME on PATH runs ENVDIR/bin/NAME with ENVDIR/bin first (the tool's own python etc.)
  printf '#!/bin/bash\nPATH="%s/bin:$PATH" exec "%s/bin/%s" "$@"\n' "$2" "$2" "$1" > "$TMPDIR/wrap/$1"
  chmod +x "$TMPDIR/wrap/$1"
}
wrap virsorter "$ENVM"   # VirSorter2's Snakemake rules call a bare 'python', which must be its own environment's
export PATH="$ENV/bin:$TMPDIR/wrap:$ENVM/bin:$CONDABIN:/usr/bin:/bin" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
J=${NSLOTS:-4}
DFENV=/tmp/global2/jmarsh/code/conda_envs/macsyfinder   # DefenseFinder 3.0.0 (control inputs and --annotate-cargo)
dfwrap() { wrap defense-finder "$DFENV"; }  # its hmmsearch/prodigal/macsyfinder first
MGE=(--classify-mge --genomad-db "$DB/genomad/db/genomad_db" --checkv-db "$DB/checkv/db/checkv-db-v1.5"
     --virsorter-db "$DB/virsorter/db/db" --conjscan-profiles /ebio/abt3/jmarsh/.macsyfinder/models/CONJScan/profiles)
MODULES=(--reblast --cluster-islands --rda --betadiv --crispr --replication-arcogs --extra-analyses)
case "$run" in
  controls_bact)
    out=$root/controls_bact; dfwrap
    args=(-i "$CTL/genomes_bact" -t B --compare "$REPO/tests/integration/controls_metadata.tsv"
          --gtdb-meta "$REPO/tests/integration/controls_bact_gtdb_r207.tsv"
          --defensefinder "$CIN/defense_systems_combined.tsv" --gff-dir "$CIN/gff"
          --defensefinder-models "$S/integration/df_models" --annotate-cargo);;
  controls_arch)
    out=$root/controls_arch; dfwrap
    args=(-i "$CTL/genomes_arch" -t A --compare "$REPO/tests/integration/controls_metadata.tsv"
          --gtdb-meta "$REPO/tests/integration/controls_arch_gtdb_r232.tsv"
          --defensefinder "$CIN/defense_systems_combined.tsv" --gff-dir "$CIN/gff"
          --defensefinder-models "$S/integration/df_models" --annotate-cargo);;
  methanogens)
    out=$root/output_v2
    args=(-i "$MD/fna_combined" -t A --compare "$REPO/nanopore_metadata_cds.txt" --allow-missing-metadata
          --gtdb-meta "$REPO/tests/integration/methanogens_gtdb_format.tsv"
          --defensefinder "$MD/defensefinder/defense_systems_combined.txt" --gff-dir "$MD/gff_combined");;
  *) echo "unknown run: $run" >&2; exit 2;;
esac
echo "host $(hostname) slots $J job ${JOB_ID:-none} repo $(git -C "$REPO" rev-parse HEAD) run $run -> $out"
rm -rf "$out"
bash "$REPO/tools/run_recorded.sh" "$run" "$out" -j "$J" "${args[@]}" "${MODULES[@]}" "${MGE[@]}"
rc=$?
echo "driver exit $rc"
bash "$REPO/tools/harvest_run.sh" "$out" "$root/harvest/$run"
rm -rf "$TMPDIR"
exit $rc
