# MGE classifier fixes (leaf `mge`, CONTRACT.md revision 1)

Scope: `bin/classify_and_analyze_islands.py` (pipeline classifier), `bin/classify_islands.py` (legacy entry point),
`bin/run_mge_screen.sh` (geNomad / CheckV / VirSorter2 / CONJscan screen). Findings MC-00 to MC-24; one record per
finding in `resolutions/mge.json`; tests in `tests/mge/`.

## 0. Keys and inputs after the Aggregation change
* Every output of the classifier is keyed by `island_uid` = `accession__island_id` (contract section 1), with
  `accession` and `island_id` alongside. collect_islands.py now writes safe island ids (TIGER's id with '|' and
  whitespace runs replaced by '_', '__' collapsed; the original in `tiger_island_id`) and `island_uid` in every
  per-island table and as the island FASTA header; existing `island_uid` columns are checked against
  accession/island_id.
* MGE screen keys: `run_mge_screen.sh` takes the island FASTA whose headers are `island_uid`; geNomad, CheckV,
  VirSorter2 and the CONJscan search see positional ids `isl000001 ...`; `island_seq_map.tsv` maps each `new_id` to
  its `island_uid` (and `length_bp`), and `mge_screen_manifest.tsv` records the checksums that tie the tool outputs
  to that FASTA and map. The classifier translates every tool result back to `island_uid` through the map.
* Legacy path: tables and FASTA files written before the safe ids (the June 2026 run: 28/76 ids contain '|') are
  refused unless `--legacy-island-ids` is given (classifier, `classify_islands.py` and `run_mge_screen.sh`). It
  rewrites `island_id` in island_calls, island_genes, island_seq_map, `--families` and FASTA headers with exactly
  collect_islands.py's rule (`legacy_island_id()`), keeps the TIGER id in `tiger_island_id` and notes how many ids
  changed. The June fixtures are tested through this path (e.g. `NoNick.56.HYP|DUF11` -> `NoNick.56.HYP_DUF11`).
* island_genes `category` codes (integrase, integron-integrase, transposase, recombinase, RM, TA, CAS, CONJ, MOB,
  REP, PAR): only `integrase` enters the classification, to locate the island integrase (which never counts as
  module evidence). All other codes are cargo categories; REP/PAR are gene-family calls of a curated Pfam panel and
  are not plasmid evidence, MOB/CONJ carry no component identity and are not relaxase/MPF evidence (those come from
  geNomad accessions, hallmarks and CONJscan profiles). `functional_tags` is not read; the annotation fallback types
  genes from their product/Pfam text only. Tables keep the codes; figures label them (e.g. 'restriction-modification
  (RM)').
* island_calls columns read: `accession`, `island_id`/`island_uid`, `coord` (or `replicon`/`start`/`end`/`strand`),
  `length_bp`, `qc_pass`, `integrase`, `type`/`type_class`, `source`, `site`/`site_class`. `pct_support` /
  `supp_pct_of_genome_max` is not used. The genome table is read with `mio.load_genome_table()` and
  `mio.analysed_genomes()` (status ok or no_islands).

## 1. What changes for users

### Classes and rules
`mge_class` now takes one of eight values; the rule that fired is in `decision_rule`, the confidence in
`mge_confidence`. Rules are applied in this order (first match wins); the text of each rule is generated into
`classification_criteria.md` from the same table the code uses.

| rule | class | condition | strong when |
|---|---|---|---|
| R0 | `unclassified` (new) | island has no geNomad record | never (excluded from tests) |
| R1a | `phage_plasmid` | virion module AND plasmid replication module AND geNomad plasmid score >= chromosome score | virion module complete (tail gene) or corroborated by >= 1 tool, AND Rep + Par genes |
| R1b | `virus` | virion module without a qualifying plasmid module | complete or corroborated by >= 1 tool |
| R2 | `ICE` | >= 2 distinct MPF (T4SS) components on distinct genes | relaxase or T4CP present |
| R3 | `plasmid` | plasmid replication module, no virion/MPF module, plasmid score >= chromosome score | geNomad confidently plasmid |
| R4 | `virus` | no module; geNomad virus-confident with >= `--min-virus-hallmark` hallmarks, or >= 2 of 3 tools corroborate | archaea (`--domain A`): never; bacteria: >= 2 tools agree |
| R5 | `IME` (new) | relaxase without MPF module (integrative mobilizable element; formerly called ICE) | relaxase from a CONJscan MOB profile or a verified accession |
| R6 | `plasmid_score_only` (new; label "plasmid-like (score only)") | geNomad plasmid-confident but no plasmid replication gene | never |
| R7 | `other` | no module or signal | geNomad confidently chromosome AND >= `--min-annotation-coverage` (0.5) of genes annotated |

*Virion module* = a major-capsid gene plus a large-terminase or portal gene (distinct genes). *Plasmid replication
module* = a plasmid-specific Rep gene, or >= `--min-plasmid-hallmark` geNomad plasmid hallmarks that are not
conjugation genes (0 = hallmarks not used; never "every island qualifies"). Viral corroboration = CheckV viral >
host genes; VirSorter2 max_score >= `--vs2-min-score`; geNomad virus-confident or a geNomad provirus region inside
the island (`find_proviruses`, now ingested).

`plasmid_score_only` islands are a class of their own: tested as such in the comparative tables, but kept out of the
plasmid block (plasmid tables, plasmid figures, `sequences/islands_plasmid.fna`; they are written to
`sequences/islands_plasmid_score_only.fna` and `plasmid_score_only_islands.tsv`).

With `--annotation-fallback` (no geNomad), rules F1-F6 classify from annotation text and TIGER typing; every call
is provisional and the documents and figures name the method.

### Gene typing
Module components come from profile accessions in geNomad's `annotation_accessions` (Pfam 34.0, TIGRFAMs 15.0,
eggNOG/COG), geNomad's `plasmid_hallmark`/`virus_hallmark` flags and CONJscan profile names (geNomad's
`annotation_conjscan`, plus the optional CONJscan HMM search of `run_mge_screen.sh`). Matching uses
`mi_common.match`. Every panel accession was checked against the reference databases on morty
(`tests/mge/data/panel_accessions_verified.tsv`: 129 used, 34 rejected with the reason, 13 negative controls).
Word-boundary text terms are used only for genes without any accession. Negative controls veto hits: Rad3/XPD
helicase (the June 'DNA repair helicase (rad3)' genes), RPA, DnaA/B/C and other chromosomal replication proteins,
SMC/MukB, chromosomal Spo0J/ParB-like nuclease, MobA molybdenum-cofactor guanylyltransferase, methyl-accepting
chemotaxis proteins, small terminase, tail-specific protease, type II secretion/pilus and archaellum ATPases. geNomad
plasmid hallmarks whose identity is Rad3, RPA, BREX (BrxC/D) or SMC are reported (`plasmid_hallmark_annotations`,
'not counted: ...') but do not count. The island's own integrase (coordinate overlap with the island_genes /
island_calls integrase, mapped through the extraction coordinates) never counts as module evidence; it is often the
single geNomad plasmid-specific marker of an island (20 of the 23 June score-only islands).

`rep_family` is typed from the same genes as `rep_gene` (plasmid-specific Rep accessions only; no bare 'primase' or
'dnaA' patterns).

### `island_mge_classification.tsv`
Keyed by `island_uid` (contract section 1) with `accession`, `island_id` and `tiger_island_id` (TIGER's id, from
collect_islands.py or the legacy path). New or changed columns:

* component flags and the genes behind them: `capsid`, `terminase`, `portal`, `tail`, `virion_module`, `virion_full`,
  `rep_gene`, `par_gene`, `plasmid_hallmark`, `plasmid_hallmark_nonconj`, `plasmid_hallmark_annotations`,
  `plasmid_module`, `plasmid_support`, `relaxase`, `relaxase_evidence`, `t4cp`, `mpf_components`,
  `n_mpf_components`, `conj_full` (replaces `conjugation`/`t4ss`, which mixed relaxase and MPF genes),
  `integrase_genes`, `n_plasmid_markers`, `n_plasmid_markers_integrase`;
* geNomad: `genomad_argmax`, `genomad_argmax_score`, `genomad_confident`, `genomad_call` (now blank unless geNomad is
  confident), `genomad_score_type` ('raw aggregated score (uncalibrated)' unless the summaries report an FDR),
  `genomad_{plasmid,virus}_{fdr,n_hallmarks,marker_enrichment}`, `genomad_virus_taxonomy`, `genomad_provirus`,
  `genomad_provirus_regions`, `genomad_provirus_fraction`;
* corroboration: `cv_viral`, `vs2_viral`, `genomad_viral`, `n_corroborations`;
* `annotation_coverage`, `n_genes`, `n_annotated_genes`, `conjugation_search` (what was searched);
* evidence layers from distinct genes: `plasmid_evidence(_score,_tier)`; ICE/IME `ice_evidence(_score,_tier)` count
  distinct conjugation genes and have no integrase layer; `ice_completeness`; `mobility` never says
  'non-mobilizable' ('no relaxase detected', with what was searched).

After writing, every call is re-derived from the written table and `classification_parameters.tsv`; the run fails
if any call does not reproduce, and `classification_criteria.md` states 'N/N reproduced'. `gene_evidence.tsv` gives
the typing of every gene.

### Options (`classify_and_analyze_islands.py`)
New: `--genome-table` (analysed-genome universe, contract section 2; `--island-summary` is a deprecated alias
source), `--domain A|B|M|G` (default A with a warning; run_pipeline.sh should pass `-t`), `--families`
(island_families.tsv), `--group-cols` (default `species,location`), `--allow-missing-metadata`, `--conjscan-hits`
(default: the hits recorded in the screen manifest), `--min-annotation-coverage` (0.5), `--permutations` (9999,
>= 99), `--seed`, `--no-figures`. Thresholds are validated (exit 2). `--amelioration-dgc` is accepted and ignored
(deprecated). With `--genomad-db` and `--island-sequences` the classifier runs geNomad itself in
`<outdir>/mge_screen` (removed first; a failing tool is an error).

`--legacy-island-ids` reads tables written before collect_islands.py's safe island ids (section 0).

Exit codes: 0 ok; 1 error, including any failed analysis block (`analysis_blocks.tsv` lists OK/SKIPPED/FAILED
with the reason) and any ingest inconsistency; 2 usage; 3 no QC-passing islands (not applicable).

### Ingest checks
The classifier stops (exit 1) when: no or several geNomad runs are found under `--genomad-dir` (no silent first
match); the aggregated classification table is missing; the island map and geNomad's sequence set differ; gene-table
sequences, CheckV contigs or VirSorter2 inputs are not in the map; lengths reported by geNomad summaries, CheckV or
the VirSorter2 input table differ from the renamed FASTA (or island_calls `length_bp`); the screen manifest
records geNomad as failed, a CheckV/VS2/CONJscan output is passed although the manifest records that tool as not
run (stale output), or the map / renamed FASTA / `--island-sequences` checksums differ from the manifest; island
ids are not contract island keys (e.g. contain `|`); a families table has duplicated island keys.

### `run_mge_screen.sh`
* `set -euo pipefail`; bash 3.2 compatible. Previous outputs (`genomad/`, `checkv/`, `vs2/`, `conjscan/`, logs,
  renamed FASTA, map, manifest) are deleted before each run; a failed tool's partial output is deleted.
* Exit 0 every requested tool succeeded; 1 a requested tool failed (geNomad is always required: missing binary or
  database is a failure); 2 usage; 3 empty input FASTA.
* FASTA headers must be island keys `<accession>__<island_id>` without `|` and unique (`--legacy-island-ids`
  rewrites June-era headers with the safe_island_id rule and records `legacy_island_ids 1` in the manifest);
  `island_seq_map.tsv` has `new_id, accession, island_id, island_uid, length_bp`.
* `mge_screen_manifest.tsv` (key/value, written atomically): input path, sha256 and sequence count; renamed FASTA and
  map with sha256; per tool `<tool>_status` (OK/FAILED/SKIPPED), `_rc`, `_reason`, `_version`; `genomad_db`,
  `genomad_calibration`, CONJscan profile directory, profile count and hits file; `finished_at`; `pipeline_commit`.
* `--genomad-calibrate` passes `--enable-score-calibration` only with >= 1,000 sequences (with fewer, geNomad would
  substitute a preset sample composition rather than calibrate on the input); the manifest records what happened.
* New: `--conjscan-profiles DIR` / `CONJSCAN_PROFILES` (hmmsearch `--cut_ga` of each CONJScan 2.1 profile against
  geNomad's island proteins, one search per profile because the profile directory mixes HMMER3 format versions;
  hits filtered by i-Evalue <= 1e-3 and profile coverage >= 0.5 as in MacSyFinder), `--skip-conjscan`. The
  classifier picks up the hits recorded in the manifest and warns when a tool is recorded as FAILED.
* The header names `classify_and_analyze_islands.py` as the consumer.

### Legacy `classify_islands.py`
Now a thin entry point that imports the module detection, rules and ingest checks of
`classify_and_analyze_islands.py` (no keyword lexicon of its own), prints a deprecation note, and writes the legacy
columns first (`has_capsid`, `plasmid_rep`, `t4ss` = full MPF module, ...) followed by every decision variable. On the
June inputs both entry points give identical calls.

### Statistics (contract section 5)
* The unit is the genome, over the analysed universe from `--genome-table` (status ok or no_islands; zero-island
  genomes included). `per_genome_class_counts.tsv` has every analysed genome with `n_islands` and one column per
  class.
* `cmp_class_by_group.tsv` / `cmp_load_by_group.tsv`: per class (and total load), a count GLM (`stats.count_glm`,
  Poisson with log genome-length offset, NB only when supported) with all factors jointly; drop-one LR test per
  factor; rate ratios with 95% CI; levels with < 3 genomes and classes with < 3 carrier genomes are reported
  descriptively. `cmp_class_carriage_by_group.tsv`: carriage by two-level factors with CMH stratified by the other
  factors (Fisher when there are none). BH (`q_BH`) over each table.
* Factors absent from the metadata, numeric columns, single-level columns and factors that are a deterministic
  function of another factor (e.g. `region` of `location`, in either order) are dropped with a note.
* `cargo_enrichment_by_class.tsv`: with `--families`, units are island families (a family counts once per side;
  `n_families_*` reported) and Fisher exact tests with conditional-MLE odds ratios; without families, islands are
  units and p-values come from permuting class labels within genomes (odds ratios descriptive). The reference set is
  every other classified island. Universal categories and `integrase` are not tested.
* Heatmap (fig_11): zero or infinite odds ratios are masked and labelled, not drawn as -3.
* Figure titles carry the tested q-values (GLM LR), the genomad cutoff actually used, the score type and the
  classification method. Prevalence titles use the analysed-genome denominator.

## 2. June 2026 run re-classified (76 islands, 73 genomes)
With the fixed classifier on the June geNomad/CheckV/VS2 outputs, read through `--legacy-island-ids` (section 0):

| June class / confidence / rule | n | fixed class / confidence / rule |
|---|---|---|
| phage_plasmid / strong / R1 | 11 | virus / strong / R1b (plasmid evidence was 'DNA repair helicase (rad3)') |
| phage_plasmid / provisional / R1 | 1 | virus / strong / R1b (G0321_i2: Spo0J ParB-like nuclease; baseplate gene, corroborated) |
| virus / strong / R1 | 14 | virus / strong / R1b |
| virus / provisional / R4 | 3 | virus / provisional / R4 (archaea) |
| plasmid / provisional / R6 | 23 | plasmid_score_only / provisional / R6 |
| plasmid / provisional / R3 | 1 | other / provisional / R7 (T262_i2: the one hallmark is BREX BrxC/D; chromosome 0.9053) |
| other / strong / R7 | 23 | other / provisional / R7 |

Genome level (72 genomes with metadata): score-only plasmid-like islands are carried by 17/24 *M. intestini* and
6/48 *M. smithii* genomes; CMH within location strata OR (smithii vs intestini) 0.074 [0.019, 0.287], q_BH 0.0004.
The cargo association of these islands with restriction-modification genes cannot be family-collapsed for June:
the June `island_families.tsv` has duplicated island keys and is refused (see section 4). Before/after tables and
the baseline test logs are in `tests/mge/evidence/`.

## 3. Design decisions
* **MC-06, hallmark requirement instead of a marker-enrichment floor.** The audit offered either. 20 of the 23 June
  score-only islands have a plasmid marker enrichment of 1.7129, which comes from their integrase and would pass
  geNomad's conservative floor (1.5). A replication-gene requirement (Rep accession or non-conjugation plasmid
  hallmark) is not fooled by the integrase and is testable here. Score-only calls are kept visible as a separate
  class rather than dropped.
* **MC-03, phage-plasmid criteria.** Supporting plasmid score = geNomad plasmid score >= chromosome score (an
  integrated phage-plasmid scores low on every class); strong needs Rep + Par, because phage-plasmids such as P1,
  N15 and SSU5 are maintained as plasmids by their own replication and partition genes.
* **MC-04/MC-05, ICE and IME.** An ICE needs >= 2 distinct MPF components (as CONJscan requires several components
  for a system); a relaxase alone makes an IME.
* **MC-07, 'other' is provisional by default.** Absence of module genes in islands where geNomad annotated a median
  of a few percent of genes is weak evidence.
* **Accessions only from verified sources.** KEGG orthologs are not used (no KEGG reference available here to
  verify them); COGs are used only when verified in eggNOG 5.0.2 or by geNomad co-annotation.
* **MC-13, families.** With `--families` the families define units; without them the contract's within-genome
  permutation is used and the table says the odds ratio is descriptive.
* **MC-23, stale outputs.** Both remedies the audit offered: outputs are deleted before each run and a checksum
  manifest lets the classifier verify that every input belongs to the screen run.
* **Domain.** `--domain` selects the R4 confidence rule and the caveat text: archaea (A) keep module-negative viral
  calls provisional; bacteria (B/M/G) are the tools' training domain, so agreement of >= 2 tools is strong. For M/G
  the criteria document compares the implied genetic code with geNomad's predicted code.

## 4. Requests to other owners and integration notes
* **Calling (`run_pipeline.sh`, `environment-mge.yml`)**: pass `--domain` (from `-t`), `--genome-table
  results/island_summary_per_genome.tsv`, `--families results/families/island_families.tsv` (when present),
  `--group-cols`, `--allow-missing-metadata` (when wanted) and `--island-sequences` to
  `classify_and_analyze_islands.py`; drop `|| true`; stop on exit 1 and treat exit 3 of either step as 'not
  applicable'; pass `--conjscan-profiles` to `run_mge_screen.sh` when CONJscan profiles are configured.
* **Foundation (`bin/mi_common`)**: provide collect_islands.py's `safe_island_id` in `mi_common.keys`, so that
  collect_islands.py and this leaf's legacy path (`legacy_island_id()`, which reproduces the rule and is pinned by
  tests on the June ids) share one implementation.
* **Families**: the June `island_families.tsv` has 76 rows but 41 duplicated accession+island_id keys; the classifier
  refuses it, so June cargo tests use within-genome permutation.
* **Consumers of `island_mge_classification.tsv` / `per_genome_class_counts.tsv`**: new class values `IME`,
  `plasmid_score_only`, `unclassified`; `genomad_call` is blank unless geNomad is confident (use `genomad_argmax` for
  the top class); `conjugation`/`t4ss` are replaced by `conj_full` and `relaxase`; per-genome counts include
  zero-island genomes and an `n_islands` column.

## 5. Limitations
* Module detection depends on geNomad's annotation of island genes (13% of June genes carry a description);
  module-negative calls stay provisional for that reason.
* Within-genome permutation does not remove homology between islands of different genomes; only a valid families
  table does.
* The heatmap and cargo tests cover the categories present in `island_genes.tsv`; categories carried by every unit
  are reported, not tested.

## 6. Categories and evidence tiers (2026-10-21, gate ledgers `.unlazy/tiers/`)
A tier layer next to the class of section 1; the class, its rules and every downstream output are unchanged
(byte-identical on the June fixture and the three 4bf6ac4 integration runs).

* **Rules.** `TIER_RULES` in `classify_and_analyze_islands.py` defines the categories and tiers (PP, PV, ICE, IP, IME,
  U, NS). The island's category is the one with the best tier; ties are broken by `TIER_PRECEDENCE` (signal-only
  provirus last). Criteria: `docs/mge_tier_criteria.md`, generated from the table (`--print-tier-criteria`); columns:
  `docs/output_guide.md`.
* **Evidence per input domain.** Every domain uses geNomad (annotations, markers, hallmarks, scores), CONJScan, CheckV,
  VirSorter2, TIGER/Islander element evidence and TIGER's Pfam 25.0 annotation of the island genes. Archaeal input
  (`-t A`) adds the archaeal replication screen (`bin/archaeal_replication.py`) and, with `--replication-arcogs`, the
  replication-arCOG search run before classification. `--archrep-dir` and `--arcog-hits` are refused for other
  domains.
* **One protein, one gene.** Prokka genes (TIGER Pfam, archaeal screens) are mapped onto geNomad genes by coordinate
  overlap of at least 50% of the shorter gene. A Prokka gene without a geNomad counterpart is listed as
  `prokka:<locus>`.
* **Paralog-prone replication proteins.** Orc1/Cdc6, MCM and the families classed with them by the calibration count
  only as an extra island copy that is closer to the plasmid references than to every host copy and at least as
  identical to its best reference as the family's cutoff (`refs/archaeal_replication/screen_config.tsv`). The
  calibration is reviewed in `docs/archaeal_replication_calibration.md`.
* **Tests.** `tests/tiers/` (rules, screen, wiring); `tools/check_tiers.py` checks the reference bundle, the
  calibration, the columns, legacy equality and the criteria document.

Changes made by the validation (`docs/tier_validation.md`):
* **Classifier ingest.** VirSorter2 2.2.4 records a circular input (first 10 bp recurring at the 3' end) without the
  duplicated overlap. The MC-19 length guard now applies that rule to the renamed FASTA; it had stopped
  classification on 21 complete virus and plasmid genomes. Any other difference still stops the run, and without the
  FASTA the check stays strict (`tests/mge/test_ingest.py::test_vs2_circular_trimming_is_not_a_mismatch`).
* **IP2.** A non-conjugative geNomad plasmid hallmark counts as replication evidence only with plasmid score >=
  chromosome score, as in PP2 and legacy R3. This is a revision after the V2 gate: 7 of 200 decoys had been
  integrated_plasmid Tier 2 on a hallmark-flagged radical SAM protein. The revision was confirmed on a second set
  selected afterwards: decoys at Tier 1-2 were 1/200 in set A after the revision and 0/200 in set B.

Limitations of the tier layer:
* The attached references recognise thermococcal and crenarchaeal plasmids far more often than methanogen plasmids
  (detected: Thermococci 6/11, Thermoprotei_A 12/23; Methanococci 2/18, Methanosarcinia 1/16, Methanobacteria 0/9).
  In a methanogen island, missing archaeal replication evidence is not evidence against a plasmid origin.
* Orc1/Cdc6 is credited only at >= 90% identity to a reference, i.e. for close relatives of database plasmids
  (208 of 1,007 plasmid copies at the cutoff).
* TIGER's Pfam database is release 25.0 (2011); families added later are not typed from it.
* geNomad, CheckV and VirSorter2 are trained mostly on bacteria and phages, and CONJScan's models come mostly from
  bacterial systems. Archaeal provirus and phage-plasmid calls carry the flag `archaeal_virus_reference_gap`, archaeal
  ICE and IME calls `archaeal_conjugation_reference_gap`; the tier itself is not lowered.
* No held-out archaeal plasmid reached Tier 1. IP1 needs a replicon module (Rep plus Par or another hallmark), and
  no archaeal partition gene is recognised by the current panels.
* Tiers are ordinal evidence levels, not calibrated probabilities.

