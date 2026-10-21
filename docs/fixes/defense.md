# Defense, cargo and replication modules: fixes DC-00 to DC-30

Leaf `defense`, contract revision 1, base commit 7e09a8fce30f3c93fe83c0a128ad20897509ed32.
Scripts: `bin/defense_islands.py`, `bin/adaptive_cargo.py`, `bin/annotate_cargo.sh`,
`bin/island_replication_arcogs.py`; panels in `hmms/`. Records: `resolutions/defense.json`.
Each script's docstring (`--help`) is the full method description; this file lists what changed and why.

June 2026 numbers below come from the 73-genome *Methanobrevibacter* run (genome-level DefenseFinder table with 511
systems, 73 Prokka GFFs, 76 TIGER islands). The evidence files are in `tests/defense/evidence/`, produced by
`tests/defense/june_evidence.sh`, and each records the commit it ran.

## 1. defense_islands.py (DC-00 to DC-14)

| change | finding | June effect |
|---|---|---|
| Every CDS is indexed under all of its aliases (ID, locus_tag, protein_id, Name, gene, ...) per genome. ID-type aliases are tried first; ambiguous aliases are left unmapped; the on + off count is asserted against the distinct mapped defense CDS | DC-00, DC-12 | defense genes counted 126 on + 1,180 off = 1,306 of 1,306 distinct defense CDS in the 57 genomes with islands (baseline 137 + 651 = 788 of 1,673 proteins) |
| DefenseFinder `activity` decides defense vs anti-defense (type prefix `Anti_` only as fallback). Anti-defense goes to separate `antidefense_*` tables and `fig_def_11` | DC-02 | anti-CRISPR (acriii1) 11 of 12 on islands, all phage_plasmid; phage_plasmid islands with a defense system 11/12 → 0/12 |
| Protein ids are looked up in the GFF of their own genome. Without a genome column, ids found in several GFFs abort the run | DC-12 | 1,673/1,673 proteins mapped, 0 ambiguous |
| Contigs map one-to-one by explicit map, then name, then sequence MD5 (`--genome-list` assemblies or GFF `##FASTA`), then a unique exact length; equal lengths are ambiguous and left unmapped | DC-10 | 197/197 contigs mapped by sequence |
| Systems without coordinates or on unresolved contigs get `on_island = NA` and are excluded and counted; below `--min-mapped-fraction` (0.9) the run fails | DC-11 | 511/511 placed |
| `--island-rule majority` (default: more than half of the genes inside); `any` and `all` are available, and `on_island_any` is always reported | DC-14 | island-borne defense systems 43 (majority) / 46 (any); baseline 57 including 11 anti-CRISPRs; RM_Type_I 24 → 21 |
| Gene-level table is descriptive (no p). Inference is a system-level O/E against random placement of each system on its own genome (gene layout kept, both orientations), with an exact Poisson-binomial p and a genome-cluster bootstrap CI | DC-01 | 43 observed vs 7.63 expected, O/E 5.63 (95% CI 4.15–7.66), p = 5.1e-20 (400 systems in 57 genomes with islands) |
| Subtype enrichment: Fisher on (island family, subtype) acquisitions with `--families`; otherwise the exact conditional test stratified by genome (R `mantelhaen.test(exact=TRUE)`); conditional-MLE OR with exact CI; BH | DC-07 | RM_Type_I 21/48, OR 18.2 (6.9–56.4), q = 2.6e-10; PD-T4-7 5/5, q = 0.0023; depleted: RM_Type_IV_1 0/42, Prometheus 1/58 (q = 0.036) |
| `fig_def_07`: red = enriched (q < 0.05, OR > 1), blue = depleted, grey = n.s.; zero-fraction markers | DC-03 | RM_Type_IV_1 and Prometheus are blue (were red) |
| Forest plot: reference line labelled "pooled rate across all defense systems"; table gives `rest_frac_on_island` (leave-one-out) and `pooled_frac_on_island` | DC-13 | pooled rate 0.1075 |
| Group analyses use the genome as unit and include zero-load genomes. Load is modelled with `stats.count_glm` (log genome-length offset, all factors jointly, LR tests). Carriage per subtype: exact test stratified by the other factor (two levels) or permutation within strata (more than two levels); levels with < 3 genomes and subtypes with < 3 carriers are reported, not tested; one row per subtype | DC-04, DC-05, DC-06 | load: Poisson (dispersion 0.67), n = 72; species RR 0.66 (0.33–1.30), p = 0.23; location p = 0.49. RM_Type_I carriage intestini 15/24 vs smithii 6/48, location-stratified OR 7.5 (1.8–35.8), q = 0.010; location within species p = 0.042, q = 0.21 |
| Composition tests use the full table (the top-N selection only affects `fig_def_09`, which adds an "other subtypes" remainder) | DC-05 | all island-borne subtypes tested or reported |
| Only `--group-cols` (default `species,location`) are factors; numeric columns become covariates of the load model | DC-08 | no `defense_by_group_{gc,cds,genome_size}.tsv` |
| DefenseFinder `country`/`location` are kept as `df_country`/`df_location` and never merged with the metadata | DC-09 | location levels gabon/germany/vietnam (not african/eurasian) |

New or changed options: `--genome-table` (required), `--genome-list`, `--contig-map`, `--group-cols`,
`--allow-missing-metadata`, `--families`, `--island-rule`, `--min-mapped-fraction`, `--min-carriers`,
`--permutations`, `--bootstrap`, `--seed`, `--domain` (accepted; the method is domain-neutral).
New outputs: `defense_system_enrichment.tsv`, `defense_contig_map.tsv`, `antidefense_systems_annotated.tsv`,
`antidefense_island_intersections.tsv`, `antidefense_by_island_class.tsv`, `defense_per_genome.tsv`,
`defense_island_load_{model,tests,by_group}.tsv`, `defense_composition_by_<factor>.tsv`, `metadata_join_report.tsv`.
`defense_systems_annotated.tsv` now holds Defense systems only, with `island_uid`, `on_island` yes/no/NA,
`on_island_any`, `placement`, `placement_status` and `df_*` columns. `defense_enrichment.tsv` has a `genomes` column
(`with_islands`, `all_analysed`). If the load model cannot be fitted, `defense_island_load_tests.tsv` gives the
reason (`not estimated: ...`) rather than being left out. All four scripts report how many genomes of the genome table
were analysed and how many were excluded by status (contract 2.2). Exit 3 when the analysed genomes have no islands
or no defense systems.

## 2. island_replication_arcogs.py (DC-15 to DC-21)

* Competition (DC-15): every profile of `--hmm-db` competes (`--competition all`, default). A protein is assigned
  to a panel arCOG only if that arCOG is its best hit; outscored panel hits and ties are listed in
  `replication_arcog_candidates.tsv`. June: the baseline's two Orc1/Cdc6 (arCOG00472) calls on the G0055 gltX islands
  (22.5 bits) are outscored by arCOG03169 (218.7 bits). Accepted: 3 proteins (DnaG on V115_i2; PCNA on G0065_i2 and
  G0363_i4); baseline: 5.
* Fixed Z (DC-16): E = P × Z with Z = the genome's proteome size (`protein.faa`, June 1,770–1,944) or `--Z`.
* Coverage (DC-17): union of the HMM intervals of the domains passing `--dom-evalue`.
* Copies (DC-18): carriers are collapsed to island families (`--families`) or to identical hit sequences. A profile is
  tested only with ≥ `--min-carriers` (5) copy groups, and `min_attainable_p` is reported. June: the two PCNA
  carriers are one copy group, so they are not testable. The baseline tested them, and the Orc1/Cdc6 calls,
  as virus 2/17 vs 0/59 with a Haldane OR of 19.19 and p = 0.048.
* Circularity (DC-19): plasmid/viral-tier profiles are not tested against plasmid, phage_plasmid or
  plasmid_score_only (whose geNomad plasmid score draws on plasmid marker genes, including replication proteins);
  those cells are flagged `circular`, with the class-call replication evidence when available.
* Odds ratio (DC-20): conditional MLE with exact CI from `stats.fisher_2x2` (no Haldane +0.5).
* Universe (DC-21): islands without searched proteins (no proteome) are listed in `replication_arcog_islands.tsv`
  and excluded. Islands without a class are `unclassified`. Panel HMMs missing from the database are listed in
  `replication_arcog_missing_hmms.tsv` (June: 76/76 islands searched, 0 missing).
* Domain: the panel and the competition database are archaeal. `--domain B/M/G` exits 3 unless the panel has
  rows for that domain (contract section 4).

## 3. adaptive_cargo.py and hmms/adaptive_cargo_panel.tsv (DC-22 to DC-26)

* Panel (DC-22, DC-23): `hmms/adaptive_cargo_panel.tsv` (99 Pfam accessions with names, 146 gene symbols,
  terms, exclusions; 13 categories, new `methanogenesis_core`). Pfam is matched by exact accession or name from
  `pfam` ∪ `pfam_all`. Terms match on word boundaries via `mi_common.match` (case-insensitive); gene symbols match
  case-sensitively. `functional_tags` is never read. Ambiguous families are excluded (e.g. Fer4_NifH, which tags
  CfbC/F430 synthesis, and Oxidored_nitro). Precision on the 70 labelled examples
  (`hmms/adaptive_cargo_labelled_set.tsv`) is 1.0 for all 13 categories; transporter recall is 0.7.
  June tagged genes, baseline → fixed: restriction_modification 0 → 126, toxin_antitoxin 2 → 11,
  transporter 4 → 16, crispr_cas 0 → 2, hydrogenase 5 → 1, heavy_metal_resistance 3 → 1,
  cobalamin_corrinoid 6 → 4.
* Curated evidence (DC-23): `--curated-cargo` (annotate_cargo.sh) and `--defense-islands-dir` add categories
  per island_uid.
* Denominators (DC-24): every island (from `--island-calls`) and every analysed genome of a group, including those
  without hits.
* Tests (DC-25): genome-level carriage with the same exact stratified / within-strata permutation tests as
  defense_islands.py; one row per category. `--families` reports the number of distinct island families.
  June: RM carriage intestini 17/24 vs smithii 13/48, location-stratified OR 4.5 (1.3–17.6), q = 0.043.
* Output format (DC-26): rectangular TSVs with LF line ends; the docstring lists the real outputs; stale outputs
  are removed; methyl-coenzyme M reductase → `methanogenesis_core`.
* QC: `adaptive_cargo_annotation_qc.tsv` gives annotation coverage (June: 94% hypothetical products, 32% with Pfam)
  and, for current collect_islands tables, the agreement of RM/TA/CAS tags with the island_genes `category` codes.
* Domain: the panel is archaeal; `--domain B/M/G` exits 3 unless `--panel` gives categories for that domain.

## 4. annotate_cargo.sh (DC-27 to DC-30)

* Proteins (DC-29): with `--island-genes/--outbase` the islands' own Prokka proteins (`per_genome/<gid>/protein/
  protein.faa`) are used, renamed `<island_uid>_<k>` in coordinate order and mapped back in
  `cargo_raw/island_proteins_map.tsv`; otherwise prodigal `-p meta` is used, with a warning.
* DefenseFinder (DC-27, DC-28): `--db-type gembase -a`, so each island is its own replicon and AntiDefenseFinder runs
  too. Rows come from the systems table by column name; each system must lie within one island.
  `--defense-islands-dir` reuses the genome-level calls of defense_islands.py. `--defensefinder-models DIR` is
  passed as `--models-dir`.
* AMRFinderPlus (DC-29): `--plus`; system = `Type:Subtype:Class`, detail = element symbol; `--amrfinder-db`.
* Failures (DC-30): `cargo_raw/tools_run.tsv` records tool, version, status, exit code, runtime and record count;
  stderr goes to `cargo_raw/logs/`. A failing tool gives exit 1 and no `curated_cargo.tsv`; no tool or an empty
  FASTA gives exit 3; the table is written atomically.
* June (DefenseFinder 3.0.0, AMRFinderPlus 4.2.7 db 2026-05-15.1): 57 rows in 53 islands (46 DefenseFinder,
  11 AntiDefenseFinder), all on island FASTA sequences; AMRFinderPlus 0 elements; forced failure → exit 1.

## 5. Design decisions

* Statistics are genome-level or conditional throughout, so islands, genes and copies are not treated as
  independent draws. The exact stratified test (`defense_islands.exact_cmh`) reproduces R
  `mantelhaen.test(exact=TRUE)` (reference: `tests/defense/r/make_exact_cmh_reference.R`, R 4.5.3).
* Bacterial runs: no bacterial cargo or replication panel can be validated here, so `adaptive_cargo.py` and
  `island_replication_arcogs.py` exit 3 for `--domain B` (contract section 4). `annotate_cargo.sh`
  (DefenseFinder, AMRFinderPlus) and `defense_islands.py` are domain-neutral.
* Legacy June tables are converted only in tests (`tests/defense/defense_june_inputs.py`, using the collect_islands
  `safe_island_id` rule). The scripts refuse `|` in island ids.
* `--families` tables (cluster_islands.py: island_uid, accession, island_id, family_id, family_size, ...) are read
  by island_uid in all three scripts; duplicated keys and island_uid values that disagree with accession/island_id
  are refused. The June island_families.tsv (41 duplicated keys) is therefore not read.
* MGE classes (classify_and_analyze_islands.py) are used as given. The classification table takes precedence over an
  `mge_class` column of island_calls. `plasmid_score_only` (geNomad plasmid score without hallmark/module support),
  `IME` and `unclassified` are strata of their own in `defense_by_island_class.tsv`, `antidefense_by_island_class.tsv`,
  the replication tables and the figures; `plasmid_score_only` is never merged into `plasmid` (stratified, not
  excluded).

## 6. Residual limitations

* `island_families.tsv` from the June run is not keyable (76 rows, 35 distinct keys). Family-level tests
  (`--families`) were verified on synthetic data only.
* The DefenseFinder models used in the June evidence were downloaded into a private directory
  (`defense-finder update --models-dir`) because the user's `~/.macsyfinder` holds duplicate and outdated CasFinder
  models.
* Transporter recall on the labelled set is 0.7. The panel is conservative by design (precision first).
* The June per-class numbers above (e.g. phage_plasmid 11/12 → 0/12) use the June (legacy) classification. The MGE
  leaf reclassifies these islands (phage_plasmid 12 → 0, plasmid 24 → 0: 23 plasmid_score_only, 1 other), so the
  per-class rows change after the merge; the anti-defense exclusion itself (DC-02) does not depend on the classes.

## Integration addendum: DefenseFinder 3.0.0 repeats some system lines

Found in the control run of the merged pipeline (no audit id): DefenseFinder 3.0.0 wrote two of its
`*_defense_finder_systems.tsv` lines twice, byte for byte (E. coli Sakai `N6_RM_Type_IIG_13`, H. salinarum
GCF_000069025.1 `N6_RM_Type_IIG_9`), and `defense_islands.py` stopped on the duplicated `(genome, sys_id)` check.

- `bin/defense_islands.py`: rows identical in every column are dropped on reading (warning, and the count in
  `defense_mapping_qc.tsv` as `defensefinder_exact_duplicate_rows_dropped`); a `sys_id` repeated with different
  content still stops the run. Tests: `test_exact_duplicate_defensefinder_rows_are_dropped`,
  `test_conflicting_defensefinder_rows_still_stop_the_run` (tests/defense/test_defense_islands.py).
- `bin/annotate_cargo.sh`: the DefenseFinder parser writes one curated row per distinct systems line and logs a NOTE
  for each repeated line. Test: `test_exact_duplicate_defensefinder_lines_are_counted_once`
  (tests/defense/test_defense_annotate_cargo.py).

## Integration addendum: genome ids and accessions (NCBI file names)

Found in the archaeal control run (no audit id): for an input such as `GCF_000006805.1_ASM680v1.fna` the genome
table keys the genome by the assembly accession `GCF_000006805.1` (`collect_islands.genome_accession`, unchanged from
June), while the Prokka GFF (`GCF_000006805.1_ASM680v1.gff`) and the DefenseFinder `genome` column use the genome id.
`defense_islands.py` matched neither and reported `NOT_APPLICABLE` (no analysed genome with a GFF). It now maps genome
ids to accessions with the genome table (`genome` -> `accession`) for the GFF files, the DefenseFinder genome names and
the `--genome-list` sequence hashes; two files that map to one accession stop the run. Test:
`test_inputs_named_by_ncbi_genome_id_map_to_the_accession` (the same data with NCBI-style names give identical tables).
`island_replication_arcogs.py` had the same mismatch for the Prokka proteomes (found by the tier release's
integration runs, 2026-10-21). It looked for `per_genome/<accession>/protein/protein.faa`, while the per-genome
directory is named by the input file's stem, so genomes with NCBI-style names were reported without proteome and
none of their islands was searched (the three H. salinarum controls since the 2026-10-19 runs). It now uses the
per-genome directories that `island_genes.tsv` lists for the accession (column `genome`), then one named by the
accession. Test: `test_proteome_under_the_genome_directory`.

