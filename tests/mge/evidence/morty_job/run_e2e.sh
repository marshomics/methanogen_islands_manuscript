set +e
# End-to-end check of leaf 'mge' with the real tools on the June island sequences (read-only use of the June run).
LEAF=/ebio/abt3_scratch/jmarsh/software/science/leaf_mge
W=$LEAF/e2e_$(date +%Y%m%d_%H%M%S)
mkdir -p "$W/src" out
echo "workdir $W" > out/run_info.txt
echo "source_commit $(cat commit.txt 2>/dev/null)" >> out/run_info.txt
tar -xzf leaf_mge_src.tar.gz -C "$W/src"
O=/ebio/abt3_scratch/jmarsh/software/meth_islands/output/results
ENVM=/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander_mge
PY=/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander/bin/python
DB=/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db
CJ=/ebio/abt3/jmarsh/.macsyfinder/models/CONJScan/profiles
# June-era inputs predate collect_islands.py's safe island ids (28/76 ids contain '|'): read them through the
# explicit legacy path --legacy-island-ids of the screen and both classifiers (no rewriting here)
cp "$O/island_sequences.fna" "$W/island_sequences.fna"
grep -c '^>' "$W/island_sequences.fna" >> out/run_info.txt
grep '^>' "$W/island_sequences.fna" | grep -c '|' >> out/run_info.txt
$PY prep_inputs.py "$O" "$W/src" "$W/in" > out/prep.log 2>&1
echo "prep_rc=$?" >> out/prep.log
# ---- 1. complete screen (geNomad + CheckV + CONJscan; VirSorter2 skipped: not initialised in this env)
start=$(date +%s)
PATH="$ENVM/bin:$PATH" bash "$W/src/bin/run_mge_screen.sh" -f "$W/island_sequences.fna" -o "$W/mge" -t 4 \
  --genomad-db "$DB/genomad/db/genomad_db" --checkv-db "$DB/checkv/db/checkv-db-v1.5" --skip-vs2 \
  --conjscan-profiles "$CJ" --legacy-island-ids > out/screen.log 2>&1
echo "screen_rc=$? seconds=$(( $(date +%s) - start ))" >> out/screen.log
cp "$W/mge/mge_screen_manifest.tsv" out/ 2>/dev/null
cp "$W/mge/island_seq_map.tsv" out/ 2>/dev/null
ls -R "$W/mge" | head -80 > out/mge_listing.txt
wc -l "$W/mge/conjscan/conjscan.domtblout" >> out/mge_listing.txt 2>&1
cp "$W/mge/conjscan.log" out/conjscan.log 2>/dev/null
cp "$W/mge/conjscan/conjscan.domtblout" out/conjscan.domtblout 2>/dev/null
echo "conjscan hit lines: $(grep -v '^#' "$W/mge/conjscan/conjscan.domtblout" 2>/dev/null | wc -l | tr -d ' ')" >> out/run_info.txt
# ---- 2. classifier on the fresh outputs (manifest checked), with genome-level statistics
$PY "$W/src/bin/classify_and_analyze_islands.py" --island-calls "$O/island_calls.tsv" --legacy-island-ids \
  --island-genes "$O/island_genes.tsv" --genomad-dir "$W/mge" --checkv "$W/mge/checkv/quality_summary.tsv" \
  --genome-table "$W/in/genome_table.tsv" --metadata "$W/src/nanopore_metadata_cds.txt" --allow-missing-metadata \
  --island-sequences "$W/island_sequences.fna" --domain A --permutations 9999 --outdir "$W/cls" > out/classify.log 2>&1
echo "classify_rc=$?" >> out/classify.log
for f in island_mge_classification.tsv classification_criteria.md classification_parameters.tsv mge_class_summary.tsv \
         analysis_blocks.tsv cmp_class_carriage_by_group.tsv cmp_class_by_group.tsv cmp_load_by_group.tsv \
         cargo_enrichment_by_class.tsv per_genome_class_counts.tsv plasmid_score_only_islands.tsv; do
  cp "$W/cls/$f" out/ 2>/dev/null
done
grep -c '^>' "$W"/cls/sequences/*.fna > out/sequences_listing.txt 2>&1
# ---- 3. legacy entry point on the same outputs
$PY "$W/src/bin/classify_islands.py" --genomad-dir "$W/mge" --checkv "$W/mge/checkv/quality_summary.tsv" \
  --island-calls "$O/island_calls.tsv" --island-genes "$O/island_genes.tsv" --domain A --legacy-island-ids \
  --out out/legacy_classification.tsv > out/legacy.log 2>&1
echo "legacy_rc=$?" >> out/legacy.log
# ---- 4. stale-output scenario: input changed (first island dropped) and geNomad cannot run -> screen exits 1,
#         removes the previous outputs, and the classifier refuses to run
awk 'BEGIN{n=0} /^>/{n++} n>1' "$W/island_sequences.fna" > "$W/island_sequences.changed.fna"
PATH="$ENVM/bin:$PATH" bash "$W/src/bin/run_mge_screen.sh" -f "$W/island_sequences.changed.fna" -o "$W/mge" -t 4 \
  --genomad-db "$W/no_such_db" --skip-checkv --skip-vs2 --skip-conjscan --legacy-island-ids > out/screen_stale.log 2>&1
echo "screen_stale_rc=$?" >> out/screen_stale.log
ls "$W/mge" > out/mge_listing_after_failed_run.txt 2>&1
cp "$W/mge/mge_screen_manifest.tsv" out/mge_screen_manifest_failed_run.tsv 2>/dev/null
$PY "$W/src/bin/classify_and_analyze_islands.py" --island-calls "$O/island_calls.tsv" --legacy-island-ids \
  --island-genes "$O/island_genes.tsv" --genomad-dir "$W/mge" --checkv "$W/mge/checkv/quality_summary.tsv" \
  --domain A --no-figures --outdir "$W/cls_stale" > out/classify_stale.log 2>&1
echo "classify_stale_rc=$?" >> out/classify_stale.log
echo done >> out/run_info.txt
