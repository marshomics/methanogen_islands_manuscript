#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — end-to-end TIGER2 + Islander genomic-island pipeline.
#
#   input directory of genome assemblies
#        -> reference BLAST database
#        -> TIGER2 + Islander per genome (leave-one-out)   [parallel]
#        -> resolve + typing  (islesFinal.gff per genome)
#        -> collect_islands.py   (tables, cargo, replicon stats, island FASTA)
#        -> [optional] island_reblast.py   (presence/absence across references)
#        -> plot_islands.py   (publication PNG + SVG figures)
#
# Run AFTER `conda activate <env>` (see setup.sh). Resumable: finished genomes
# (those with islesFinal.gff) are skipped.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$HERE/bin"

INPUT=""; OUTDIR=""; JOBS=4; TAX="A"; CPU=1; METADATA=""; TAXONOMY=""
REBLAST=0; PLOTS=1; PATTERN=""; TIGER_BIN="${TIGER_BIN:-$HERE/TIGER/bin}"
COMPARE=""; CLUSTER=0; TREE=0; ANNOT=0
CLASSIFY_MGE=0; GENOMAD_DB="${GENOMAD_DB:-}"; CHECKV_DB="${CHECKVDB:-}"; VIRSORTER_DB="${VIRSORTER_DB:-}"
RDA=0; BETADIV=0; PHYLO_TREE=""; CRISPR=0; EXTRA=0
DEFENSEFINDER=""; GFF_DIR=""
REPL_ARCOG=0; HMM_DB="${HMM_DB:-$HERE/hmms/hmm/arCOGs_combined.h3m}"; ARCOG_TABLE="${ARCOG_TABLE:-$HERE/hmms/arcog_replication.tsv}"

usage() {
  cat <<EOF
Usage: run_pipeline.sh -i INPUT_DIR -o OUTDIR [options]

Required:
  -i DIR       directory of genome assemblies (.fna/.fa/.fasta, optionally .gz)
  -o DIR       output directory

Options:
  -j N         genomes processed in parallel (default 4; each uses -c CPUs)
  -c N         CPUs per genome (default 1)
  -t A|B       taxonomy/genetic-code: A=archaea (default), B=bacteria
  -m FILE      GTDB metadata TSV -> per-species reference DBs (build_tiger_dbs.py).
               Default (no -m): one combined BLAST DB of all input genomes.
  --reblast    also compute island presence/absence across references (needs blastn)
  --taxonomy F accession->taxonomy TSV (2 cols) for the basic load-by-taxon plot
  --no-plots   skip the basic per-dataset plotting step

Comparative (two-species / multi-location) analyses:
  --compare F  sample metadata TSV (accession,species,location[,lat,lon,assembly_N50,
               completeness,genome_size]) -> runs compare_groups.py (all within/between
               species & geography analyses + stats)
  --cluster-islands  cluster island sequences into families (skani) for sharing/ordination.
               Combined with --reblast, also writes per-family genome occupancy
               (which genomes carry each family vs have the confirmed empty att site).
  --tree       compute Mash genome distances + dendrogram (for partial Mantel / context)
  --annotate-cargo   curated cargo annotation (DefenseFinder/AMRFinder/ISEScan if installed)
  --classify-mge     classify each island as plasmid/virus/ICE/phage-plasmid/other
                     (geNomad primary + optional CheckV/VS2; environment-mge.yml)
  --genomad-db DIR   geNomad database dir (or set GENOMAD_DB)
  --checkv-db DIR    CheckV database dir (or set CHECKVDB)
  --virsorter-db DIR VirSorter2 database dir (or set VIRSORTER_DB); optional VS2 corroboration.
                     One-time setup: 'virsorter setup -d DIR -j 4'. Omit to skip VS2 cleanly.
  --rda              db-RDA + variance partitioning of island content among species,
                     geography and environment (needs --cluster-islands; env columns in --compare)
  --betadiv          β-diversity turnover/nestedness + endemism + co-occurrence (needs --cluster-islands)
  --phylo TREE       host phylogeny (Newick): per-family gain/loss + codivergence (needs --cluster-islands)
  --crispr           CRISPR spacer-island matching (minced; host immune memory vs islands)
                     (adaptive-cargo enrichment runs automatically whenever --compare is set)
  --defensefinder F  DefenseFinder systems table  ) together -> analyse islands vs defense
  --gff-dir DIR      GFF dir (per assembly)        ) systems (defense_islands.py)
  --replication-arcogs  screen island ORFs for the 65 DNA-replication arCOGs (hmms/) and test
                     which island type each is present/enriched in (island_replication_arcogs.py)
  --extra-analyses   after --classify-mge (+ -m metadata): marker sensitivity, genome ecology,
                     MGE co-occurrence (and phylogenetic signal if --phylo TREE is given)

  --pattern P  filename glob to select inputs (default: *.fna *.fa *.fasta [.gz])
  --tiger-bin DIR   path to TIGER/bin (default: $TIGER_BIN)
  -h           help
EOF
}

# ----------------------------------------------------------------- parse args
while [ $# -gt 0 ]; do
  case "$1" in
    -i) INPUT="$2"; shift 2;;
    -o) OUTDIR="$2"; shift 2;;
    -j) JOBS="$2"; shift 2;;
    -c) CPU="$2"; shift 2;;
    -t) TAX="$2"; shift 2;;
    -m) METADATA="$2"; shift 2;;
    --reblast) REBLAST=1; shift;;
    --taxonomy) TAXONOMY="$2"; shift 2;;
    --no-plots) PLOTS=0; shift;;
    --compare) COMPARE="$2"; shift 2;;
    --cluster-islands) CLUSTER=1; shift;;
    --tree) TREE=1; shift;;
    --annotate-cargo) ANNOT=1; shift;;
    --classify-mge) CLASSIFY_MGE=1; shift;;
    --genomad-db) GENOMAD_DB="$2"; shift 2;;
    --checkv-db) CHECKV_DB="$2"; shift 2;;
    --virsorter-db) VIRSORTER_DB="$2"; shift 2;;
    --rda) RDA=1; shift;;
    --betadiv) BETADIV=1; shift;;
    --phylo) PHYLO_TREE="$2"; shift 2;;
    --crispr) CRISPR=1; shift;;
    --defensefinder) DEFENSEFINDER="$2"; shift 2;;
    --gff-dir) GFF_DIR="$2"; shift 2;;
    --replication-arcogs) REPL_ARCOG=1; shift;;
    --hmm-db) HMM_DB="$2"; shift 2;;
    --arcog-table) ARCOG_TABLE="$2"; shift 2;;
    --extra-analyses) EXTRA=1; shift;;
    --pattern) PATTERN="$2"; shift 2;;
    --tiger-bin) TIGER_BIN="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "unknown option: $1"; usage; exit 1;;
  esac
done
[ -n "$INPUT" ] && [ -n "$OUTDIR" ] || { usage; exit 1; }
[ -d "$INPUT" ] || { echo "input dir not found: $INPUT"; exit 1; }
[ -d "$TIGER_BIN" ] || { echo "TIGER/bin not found: $TIGER_BIN (run setup.sh, or pass --tiger-bin)"; exit 1; }

# ------------------------------------------------------------- env sanity check
for t in prokka blastn makeblastdb blastdbcmd tRNAscan-SE bedtools; do
  command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not on PATH — did you 'conda activate' the env from setup.sh?"; exit 1; }
done
[ -x "$TIGER_BIN/islander.pl" ] || { echo "ERROR: $TIGER_BIN/islander.pl missing/not executable"; exit 1; }
[ -s "$TIGER_BIN/resolve3.pl" ] || { echo "ERROR: $TIGER_BIN/resolve3.pl missing — re-run setup.sh"; exit 1; }
export PATH="$TIGER_BIN:$PATH"

mkdir -p "$OUTDIR"/{logs,refdb,per_genome,results,plots}
GENOME_LIST="$OUTDIR/logs/genomes.list"

# ------------------------------------------------------------- 0. find genomes
: > "$GENOME_LIST"
if [ -n "$PATTERN" ]; then
  find "$INPUT" -maxdepth 1 -type f -name "$PATTERN" | sort >> "$GENOME_LIST"
else
  find "$INPUT" -maxdepth 1 -type f \
    \( -name '*.fna' -o -name '*.fa' -o -name '*.fasta' \
       -o -name '*.fna.gz' -o -name '*.fa.gz' -o -name '*.fasta.gz' \) | sort >> "$GENOME_LIST"
fi
NG=$(wc -l < "$GENOME_LIST")
[ "$NG" -gt 0 ] || { echo "no genome files found in $INPUT"; exit 1; }
echo "==> $NG genome assemblies found"

# ------------------------------------------------- 1. build reference database
if [ -n "$METADATA" ]; then
  echo "==> building per-species reference DBs (build_tiger_dbs.py)"
  python3 "$BIN/build_tiger_dbs.py" --metadata "$METADATA" --genome-dir "$INPUT" \
    --outdir "$OUTDIR/tiger_dbs" --threads "$JOBS"
  export GENOME_TO_DB="$OUTDIR/tiger_dbs/genome_to_db.tsv"
  unset TIGER_DB 2>/dev/null || true
else
  REFDB="$OUTDIR/refdb/all_genomes"
  if [ ! -s "${REFDB}.nsq" ] && [ ! -s "${REFDB}.nal" ]; then
    echo "==> building one combined reference DB from all input genomes"
    CAT="$OUTDIR/refdb/all_genomes.fna"; : > "$CAT"
    while IFS= read -r g; do
      case "$g" in *.gz) zcat -- "$g" >> "$CAT";; *) cat -- "$g" >> "$CAT";; esac
    done < "$GENOME_LIST"
    makeblastdb -in "$CAT" -dbtype nucl -parse_seqids -out "$REFDB" -title all_genomes >/dev/null
    rm -f "$CAT"
  fi
  export TIGER_DB="$REFDB"
  unset GENOME_TO_DB 2>/dev/null || true
fi

# ------------------------------------------ 2-3. TIGER+Islander per genome (||)
echo "==> running TIGER2 + Islander on $NG genomes ($JOBS parallel, leave-one-out)"
export OUTBASE="$OUTDIR/per_genome" TAX CPU LEAVE_ONE_OUT=1
# one genome per invocation; failures are logged but do not abort the batch
xargs -a "$GENOME_LIST" -P "$JOBS" -I GENOME \
  bash -c 'bash "$0" "$1" || echo "FAILED: $1" >> "$2"' \
  "$BIN/run_one_genome.sh" GENOME "$OUTDIR/logs/failed.list"
NFAIL=$( [ -f "$OUTDIR/logs/failed.list" ] && wc -l < "$OUTDIR/logs/failed.list" || echo 0 )

# ----------------------------------------------------- 4. aggregate (collect_islands.py)
echo "==> aggregating islands (collect_islands.py)"
python3 "$BIN/collect_islands.py" \
  --outbase "$OUTBASE" \
  --out-table     "$OUTDIR/results/island_calls.tsv" \
  --out-summary   "$OUTDIR/results/island_summary_per_genome.tsv" \
  --out-genes     "$OUTDIR/results/island_genes.tsv" \
  --out-replicons "$OUTDIR/results/replicon_summary.tsv" \
  --out-missing   "$OUTDIR/results/genomes_without_islesFinal.txt" \
  --fasta         "$OUTDIR/results/island_sequences.fna"

# ----------------------------------------- 5. (optional) presence/absence re-BLAST
if [ "$REBLAST" = 1 ]; then
  echo "==> island presence/absence across references (island_reblast.py)"
  python3 "$BIN/island_reblast.py" \
    --islands "$OUTDIR/results/island_calls.tsv" --outbase "$OUTBASE" \
    --threads "$JOBS" \
    --out-status  "$OUTDIR/results/island_reference_status.tsv" \
    --out-summary "$OUTDIR/results/island_presence_absence.tsv"
fi

# ------------------------------------- 5b. comparative genomics (optional)
FAMDIR="$OUTDIR/results/families"; FAM_MATRIX=""; WANI=""; GDIST=""; CURATED=""
if [ "$CLASSIFY_MGE" = 1 ]; then
  echo "==> MGE classification + plasmid/ICE analysis (geNomad +/- CheckV/VS2 -> classify_and_analyze_islands.py)"
  MS_OPT=(); [ -n "$GENOMAD_DB" ] && MS_OPT+=(--genomad-db "$GENOMAD_DB"); [ -n "$CHECKV_DB" ] && MS_OPT+=(--checkv-db "$CHECKV_DB"); [ -n "$VIRSORTER_DB" ] && MS_OPT+=(--vs2-db "$VIRSORTER_DB")
  bash "$BIN/run_mge_screen.sh" -f "$OUTDIR/results/island_sequences.fna" -o "$OUTDIR/results/mge" -t "$JOBS" "${MS_OPT[@]}" || true
  if find "$OUTDIR/results/mge/genomad" -name '*_genes.tsv' 2>/dev/null | grep -q .; then
    CA_OPT=(--island-calls "$OUTDIR/results/island_calls.tsv"
            --genomad-dir "$OUTDIR/results/mge"
            --island-sequences "$OUTDIR/results/island_sequences.fna"
            --update-calls --outdir "$OUTDIR/results/island_mge_analysis")
    [ -s "$OUTDIR/results/island_genes.tsv" ] && CA_OPT+=(--island-genes "$OUTDIR/results/island_genes.tsv")
    [ -s "$OUTDIR/results/island_summary_per_genome.tsv" ] && CA_OPT+=(--island-summary "$OUTDIR/results/island_summary_per_genome.tsv")
    [ -s "$OUTDIR/results/replicon_summary.tsv" ] && CA_OPT+=(--replicon-summary "$OUTDIR/results/replicon_summary.tsv")
    [ -s "$OUTDIR/results/mge/checkv/quality_summary.tsv" ] && CA_OPT+=(--checkv "$OUTDIR/results/mge/checkv/quality_summary.tsv")
    [ -s "$OUTDIR/results/mge/vs2/final-viral-score.tsv" ] && CA_OPT+=(--virsorter "$OUTDIR/results/mge/vs2/final-viral-score.tsv")
    [ -n "$COMPARE" ] && CA_OPT+=(--metadata "$COMPARE")
    python3 "$BIN/classify_and_analyze_islands.py" "${CA_OPT[@]}" || true
  else
    echo "  geNomad produced no genes.tsv (tool/DB missing?) — skipping classification; see $OUTDIR/results/mge/"
  fi
fi
if [ -n "$DEFENSEFINDER" ] && [ -n "$GFF_DIR" ]; then
  echo "==> islands in the context of defense systems (defense_islands.py)"
  DI_OPT=(--defensefinder "$DEFENSEFINDER" --gff-dir "$GFF_DIR"
          --island-calls "$OUTDIR/results/island_calls.tsv"
          --replicon-summary "$OUTDIR/results/replicon_summary.tsv"
          --outdir "$OUTDIR/results/defense_islands")
  [ -s "$OUTDIR/results/island_mge_analysis/island_mge_classification.tsv" ] && \
    DI_OPT+=(--island-classification "$OUTDIR/results/island_mge_analysis/island_mge_classification.tsv")
  [ -n "$COMPARE" ] && DI_OPT+=(--metadata "$COMPARE")
  python3 "$BIN/defense_islands.py" "${DI_OPT[@]}" || true
fi
if [ "$REPL_ARCOG" = 1 ]; then
  if [ -s "$HMM_DB" ] && [ -s "$ARCOG_TABLE" ] && [ -s "$OUTDIR/results/island_genes.tsv" ]; then
    echo "==> DNA-replication arCOGs on islands (island_replication_arcogs.py)"
    python3 "$BIN/island_replication_arcogs.py" \
      --island-calls "$OUTDIR/results/island_calls.tsv" \
      --island-genes "$OUTDIR/results/island_genes.tsv" \
      --outbase "$OUTBASE" --hmm-db "$HMM_DB" --arcog-table "$ARCOG_TABLE" \
      --outdir "$OUTDIR/results/replication_arcogs" --cpus "$JOBS" || true
  else
    echo "  --replication-arcogs: need HMM db ($HMM_DB), arcog table, and island_genes.tsv — skipping"
  fi
fi
if [ "$CLUSTER" = 1 ]; then
  echo "==> clustering islands into families (cluster_islands.py)"
  python3 "$BIN/cluster_islands.py" --fasta "$OUTDIR/results/island_sequences.fna" \
    --outdir "$FAMDIR" --threads "$JOBS" || true
  [ -s "$FAMDIR/family_presence_absence.tsv" ] && FAM_MATRIX="$FAMDIR/family_presence_absence.tsv"
  [ -s "$FAMDIR/within_family_ani.tsv" ] && WANI="$FAMDIR/within_family_ani.tsv"
fi
# per-family genome-level occupancy: who carries each family vs who has the empty att
# site (needs both island families and the re-BLAST locus status)
if [ "$CLUSTER" = 1 ] && [ "$REBLAST" = 1 ] && [ -s "$FAMDIR/island_families.tsv" ] && [ -s "$OUTDIR/results/island_reference_status.tsv" ]; then
  echo "==> per-family genome occupancy (carried vs empty-site-absent) (family_occupancy.py)"
  FO_OPT=(); [ -n "$COMPARE" ] && FO_OPT+=(--metadata "$COMPARE")
  python3 "$BIN/family_occupancy.py" --families "$FAMDIR/island_families.tsv" \
    --status "$OUTDIR/results/island_reference_status.tsv" --genome-dir "$INPUT" \
    --outdir "$OUTDIR/results/family_occupancy" "${FO_OPT[@]}" || true
fi
if [ "$ANNOT" = 1 ]; then
  echo "==> curated cargo annotation (annotate_cargo.sh)"
  bash "$BIN/annotate_cargo.sh" -f "$OUTDIR/results/island_sequences.fna" -o "$OUTDIR/results" -t "$JOBS" || true
  [ -s "$OUTDIR/results/curated_cargo.tsv" ] && CURATED="$OUTDIR/results/curated_cargo.tsv"
fi
if [ "$TREE" = 1 ]; then
  echo "==> genome distances + dendrogram (genome_distance.py)"
  GD_OPT=(); [ -n "$FAM_MATRIX" ] && GD_OPT+=(--family-matrix "$FAM_MATRIX"); [ -n "$COMPARE" ] && GD_OPT+=(--metadata "$COMPARE")
  python3 "$BIN/genome_distance.py" --input-dir "$INPUT" --outdir "$OUTDIR/results" \
    --threads "$JOBS" "${GD_OPT[@]}" || true
  [ -s "$OUTDIR/results/genome_distances.tsv" ] && GDIST="$OUTDIR/results/genome_distances.tsv"
fi
if [ -n "$COMPARE" ]; then
  echo "==> comparative analyses (compare_groups.py) -> $OUTDIR/compare"
  CG_OPT=()
  [ -n "$FAM_MATRIX" ] && CG_OPT+=(--family-matrix "$FAM_MATRIX")
  [ -n "$WANI" ]       && CG_OPT+=(--within-family-ani "$WANI")
  [ -n "$GDIST" ]      && CG_OPT+=(--genome-distances "$GDIST")
  [ -n "$CURATED" ]    && CG_OPT+=(--curated-cargo "$CURATED")
  python3 "$BIN/compare_groups.py" --results "$OUTDIR/results" --metadata "$COMPARE" \
    --outdir "$OUTDIR/compare" "${CG_OPT[@]}" || true
fi

# --------------------- 5c. additional ecological / evolutionary analyses
if [ -n "$COMPARE" ] && [ -s "$OUTDIR/results/island_genes.tsv" ]; then
  echo "==> adaptive cargo enrichment by group (adaptive_cargo.py)"
  python3 "$BIN/adaptive_cargo.py" --genes "$OUTDIR/results/island_genes.tsv" \
    --metadata "$COMPARE" --outdir "$OUTDIR/compare/adaptive_cargo" || true
fi
if [ "$RDA" = 1 ] && [ -n "$FAM_MATRIX" ] && [ -n "$COMPARE" ]; then
  echo "==> db-RDA + variance partitioning (island_rda.py)"
  python3 "$BIN/island_rda.py" --family-matrix "$FAM_MATRIX" --metadata "$COMPARE" \
    --outdir "$OUTDIR/compare/rda" || true
fi
if [ "$BETADIV" = 1 ] && [ -n "$FAM_MATRIX" ] && [ -n "$COMPARE" ]; then
  echo "==> β-diversity turnover/nestedness + endemism + co-occurrence (island_betadiv.py)"
  python3 "$BIN/island_betadiv.py" --family-matrix "$FAM_MATRIX" --metadata "$COMPARE" \
    --outdir "$OUTDIR/compare/betadiv" || true
fi
if [ -n "$PHYLO_TREE" ] && [ -n "$FAM_MATRIX" ]; then
  if [ -s "$PHYLO_TREE" ]; then
    echo "==> host-tree gain/loss + codivergence (island_phylo.py)"
    PH_OPT=(); [ -n "$WANI" ] && PH_OPT+=(--within-family-ani "$WANI")
    python3 "$BIN/island_phylo.py" --tree "$PHYLO_TREE" --family-matrix "$FAM_MATRIX" \
      --outdir "$OUTDIR/compare/phylo" "${PH_OPT[@]}" || true
  else
    echo "  --phylo given but tree not found: $PHYLO_TREE"
  fi
fi
if [ "$CRISPR" = 1 ]; then
  echo "==> CRISPR spacer-island matching (run_crispr.sh)"
  CR_OPT=()
  [ -s "$FAMDIR/island_families.tsv" ] && CR_OPT+=(--island-families "$FAMDIR/island_families.tsv")
  [ -n "$COMPARE" ] && CR_OPT+=(--metadata "$COMPARE")
  bash "$BIN/run_crispr.sh" -g "$INPUT" -i "$OUTDIR/results/island_sequences.fna" \
    -o "$OUTDIR/compare/crispr" -t "$JOBS" "${CR_OPT[@]}" || true
fi

# ------------------------------------------------ 5b. extra insight analyses
if [ "$EXTRA" = 1 ]; then
  MGEDIR="$OUTDIR/results/island_mge_analysis"
  CLS="$MGEDIR/island_mge_classification.tsv"
  PGCC="$MGEDIR/per_genome_class_counts.tsv"
  EX="$OUTDIR/results/extra_analyses"
  if [ -s "$CLS" ] && [ -n "$METADATA" ]; then
    echo "==> extra analyses (marker sensitivity / genome ecology / MGE co-occurrence)"
    python3 "$BIN/island_marker_sensitivity.py" --class-tsv "$CLS" --meta "$METADATA" \
      --outdir "$EX/marker_sensitivity" || true
    [ -s "$PGCC" ] && python3 "$BIN/island_genome_ecology.py" --counts "$PGCC" --meta "$METADATA" \
      --outdir "$EX/genome_ecology" || true
    [ -s "$PGCC" ] && python3 "$BIN/island_mge_cooccurrence.py" --counts "$PGCC" --meta "$METADATA" \
      --outdir "$EX/mge_cooccurrence" || true
    if [ -n "$PHYLO_TREE" ] && [ -s "$PHYLO_TREE" ] && [ -s "$PGCC" ]; then
      echo "==> phylogenetic signal of MGE load (island_phylo_signal.py)"
      python3 "$BIN/island_phylo_signal.py" --tree "$PHYLO_TREE" --counts "$PGCC" --meta "$METADATA" \
        --outdir "$EX/phylo_signal" || true
    fi
    echo "   (candidate triage needs besthits from compare_islands_to_known_plasmids.py;"
    echo "    defense synthesis needs DefenseFinder+CRISPR outputs; Rep/backbone: rep_backbone_phylo.py --prepare)"
  else
    echo "  --extra-analyses needs --classify-mge outputs ($CLS) and -m GTDB metadata"
  fi
fi

# ----------------------------------------------------------------- 6. plots
if [ "$PLOTS" = 1 ]; then
  echo "==> publication plots (plot_islands.py) -> $OUTDIR/plots"
  TAXOPT=()
  [ -n "$TAXONOMY" ] && TAXOPT=(--taxonomy "$TAXONOMY")
  python3 "$BIN/plot_islands.py" --results "$OUTDIR/results" --outdir "$OUTDIR/plots" "${TAXOPT[@]}"
fi

echo ""
echo "==================== pipeline complete ===================="
echo "genomes processed : $NG   (failed: $NFAIL — see $OUTDIR/logs/failed.list)"
echo "tables + sequences: $OUTDIR/results/"
[ "$PLOTS" = 1 ] && echo "figures (PNG+SVG) : $OUTDIR/plots/"
[ "$CLASSIFY_MGE" = 1 ] && [ -s "$OUTDIR/results/island_mge_analysis/island_mge_classification.tsv" ] && echo "MGE class+report: $OUTDIR/results/island_mge_analysis/  (classification + criteria + plasmid/ICE analysis + figures)"
[ -s "$OUTDIR/results/family_occupancy/family_occupancy_matrix.tsv" ] && echo "family occupancy: $OUTDIR/results/family_occupancy/  (carried vs empty-site-absent per genome)"
[ -n "$DEFENSEFINDER" ] && [ -s "$OUTDIR/results/defense_islands/defense_systems_annotated.tsv" ] && echo "defense×islands  : $OUTDIR/results/defense_islands/"
[ -n "$COMPARE" ] && echo "comparative output: $OUTDIR/compare/  (figures + stats/)"
[ -s "$OUTDIR/results/replication_arcogs/replication_arcog_presence.tsv" ] && echo "replication arCOGs: $OUTDIR/results/replication_arcogs/  (presence + per-class enrichment + figures)"
echo "==========================================================="
