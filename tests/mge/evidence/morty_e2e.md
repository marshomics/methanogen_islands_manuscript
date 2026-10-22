# Leaf 'mge': end-to-end run with the real tools on morty

pipeline_commit: 7e93286fc3218af2a5202c967efa62fb4dabd493
generated: 2026-10-22 11:39 (UTC)

Job script: tests/mge/evidence/morty_job/run_e2e.sh (inputs prepared by prep_inputs.py). June island sequences (76, read with --legacy-island-ids: '|' -> '_' by the safe_island_id rule), geNomad 1.13.0 + DB 1.9, CheckV 1.1.1 + DB 1.5, CONJScan 2.1 profiles (hmmsearch --cut_ga); VirSorter2 skipped (--skip-vs2: not initialised in that environment).

## Run info

```
workdir /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147
source_commit 7e93286fc3218af2a5202c967efa62fb4dabd493
76
28
conjscan hit lines: 0
done
```

## 1. Screen (run_mge_screen.sh)

```
  renamed 76 island sequences
  running geNomad end-to-end (geNomad, version 1.13.0)
  running CheckV end_to_end
  running hmmsearch with 125 CONJscan profiles (gathering thresholds, one search per profile)
  MGE screen: genomad=OK checkv=OK vs2=SKIPPED conjscan=OK (manifest /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/mge_screen_manifest.tsv)
screen_rc=0 seconds=803
```

| key | value |
|---|---|
| input_fasta | /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/island_sequences.fna |
| input_sha256 | 01f41a5eddbe7d8e5f4609ce6f7b98d3616419432812c317461a136b87734c98 |
| n_sequences | 76 |
| renamed_fasta | island_seqs.renamed.fna |
| renamed_sha256 | 40b9580bf32302e4e73d352e53c9097411a928f176bc2479f7f169a0579f8035 |
| map | island_seq_map.tsv |
| map_sha256 | 0c520559bae2eaba74a0becd17395f70db5759c2ddbfc400f15795f9fded07fe |
| genomad_status | OK |
| genomad_rc | 0 |
| genomad_reason |  |
| genomad_version | geNomad, version 1.13.0 |
| checkv_status | OK |
| checkv_rc | 0 |
| checkv_reason |  |
| checkv_version | CheckV, version 1.1.1 |
| vs2_status | SKIPPED |
| vs2_rc | NA |
| vs2_reason | --skip-vs2 |
| vs2_version |  |
| conjscan_status | OK |
| conjscan_rc | 0 |
| conjscan_reason |  |
| conjscan_version | HMMER 3.4 |
| genomad_db | /ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/genomad/db/genomad_db |
| genomad_calibration | not requested (raw aggregated scores) |
| legacy_island_ids | 1 |
| conjscan_profiles | /ebio/abt3/jmarsh/.macsyfinder/models/CONJScan/profiles |
| conjscan_n_profiles | 125 |
| conjscan_hits | conjscan/conjscan.domtblout |
| finished_at | 2026-10-22T11:35:15Z |
| pipeline_commit | unknown |

## 2. Classifier on the fresh outputs

```
  doc: classification_criteria.md
classification method: geNomad (domain A; geNomad raw aggregated score (uncalibrated))
classified 76 islands: virus=29, other=24, plasmid_score_only=23
  fasta: sequences/islands_virus.fna (29 seqs)
  fasta: sequences/islands_plasmid_score_only.fna (23 seqs)
  fasta: sequences/islands_other.fna (24 seqs)
  fig: fig_01_class_composition
  fig: fig_02_genomad_scores
  fig: fig_17_score_decision_space
  fig: fig_03_class_vs_tiger_type
  fig: fig_04_size_by_class
  fig: fig_16_size_ecdf_by_class
  fig: fig_05_cargo_by_class
  fig: fig_11_cargo_enrichment_by_class
  fig: fig_12_length_spectrum
  fig: fig_13_coding_density
  fig: fig_06a_site_type_by_class
  fig: fig_15_cargo_cooccurrence
  fig: fig_07a_load_per_genome
  fig: fig_07b_load_per_Mb
  fig: fig_09_amelioration_by_class
  fig: fig_10_class_per_genome
  fig: fig_cmp_class_by_species
  fig: fig_cmp_load_by_species
  fig: fig_cmp_class_by_location
  fig: fig_cmp_load_by_location
  table: plasmid_score_only_islands (23 islands; excluded from the plasmid block)
analysis blocks: OK=19, SKIPPED=4
done. classification + figures + summaries in /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/cls
classify_rc=0
```

Classes: other/provisional=24, plasmid_score_only/provisional=23, virus/provisional=3, virus/strong=26

Per-class FASTA (sequences/):

```
/ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/cls/sequences/islands_other.fna:24
/ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/cls/sequences/islands_plasmid_score_only.fna:23
/ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/cls/sequences/islands_virus.fna:29
```

Compared with the classification of the June fixture outputs (geNomad 1.12.0) at this commit (classified here by this commit's classifier): 76 islands, 0 with a different class or confidence.

## 3. Legacy entry point (classify_islands.py) on the same outputs

Identical class, confidence and rule for all islands: True

```
WARNING: classify_islands.py is superseded by classify_and_analyze_islands.py; it uses the same module detection and decision rules (see that script's classification_criteria.md)
  --legacy-island-ids: 28 island_id value(s) in island_calls.tsv rewritten with the safe_island_id rule
  --legacy-island-ids: 1115 island_id value(s) in island_genes.tsv rewritten with the safe_island_id rule
wrote out/legacy_classification.tsv (76 islands)
  other              provisional 24
  plasmid_score_only provisional 23
  virus              provisional 3
  virus              strong      26
legacy_rc=0
```

## 4. Failed re-run (changed input, geNomad database missing)

```
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/checkv
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/conjscan
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/genomad.log
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/checkv.log
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/conjscan.log
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/island_seqs.renamed.fna
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/island_seq_map.tsv
  removed previous output /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/mge_screen_manifest.tsv
  renamed 75 island sequences
  MGE screen: genomad=FAILED checkv=SKIPPED vs2=SKIPPED conjscan=SKIPPED (manifest /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge/mge_screen_manifest.tsv)
ERROR: genomad failed: geNomad database not found (set GENOMAD_DB or --genomad-db; 'genomad download-database')
screen_stale_rc=1
```

Directory after the failed run:

```
island_seq_map.tsv
island_seqs.renamed.fna
mge_screen_manifest.tsv
```

Classifier on that directory:

```
  --legacy-island-ids: 28 island_id value(s) in island_calls.tsv rewritten with the safe_island_id rule
  --legacy-island-ids: 1115 island_id value(s) in island_genes.tsv rewritten with the safe_island_id rule
ERROR: no geNomad *_aggregated_classification.tsv under /ebio/abt3_scratch/jmarsh/software/science/leaf_mge/e2e_20261022_112147/mge: the geNomad run is missing or incomplete (re-run run_mge_screen.sh)
classify_stale_rc=1
```
