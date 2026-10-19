# Comparative island analyses — methods & defensibility

This documents the within/between-group analyses run by `compare_groups.py` and the scripts around it
(`cluster_islands.py`, `family_occupancy.py`, `genome_distance.py`, `island_rda.py`, `island_betadiv.py`,
`island_phylo.py`, `run_crispr.sh` + `crispr_match.py`, `adaptive_cargo.py`, `defense_islands.py`,
`island_replication_arcogs.py`, `annotate_cargo.sh`, the MGE classifier and the extra analyses). It is
written for a design like **two species sampled at three locations**, but applies to any grouping. Each
analysis lists its question, inputs, statistic, output, and the caveat that keeps it defensible. How to run
them is in the [README](../README.md); output files are described in [output_guide.md](output_guide.md).

## Before anything: the sample metadata and two standing caveats

Provide a metadata TSV — `accession` and the grouping columns named by `--group-cols` (default `species`,
`location`) are required; `lat`, `lon`, `genome_size`, `assembly_N50`, `completeness` and numeric columns
for `--rda-env-cols` are optional, used when present. Every comparison is a grouping or model on top of this.
An analysed genome without a metadata row stops a step unless `--allow-missing-metadata` is given, and each
step that joins the metadata reports the join in `metadata_join_report.tsv` in its output directory
(`genome_distance_metadata_join_report.tsv` for the Mash step).

Two caveats colour everything and are handled explicitly below:

1. **Detection bias.** TIGER is comparative, so its sensitivity depends on the
   reference panel; uneven sampling across groups biases island counts. Mitigations:
   run with per-taxon reference DBs (`--ref-meta`; every island records `ref_db_level` and `ref_n_genomes`),
   report Islander (reference-free) calls separately, and check the assembly-quality diagnostics
   (`stats/load_quality_diagnostic.tsv`, `cmp_diag_load_vs_<covariate>`). The re-BLAST reports how its calls
   depend on its thresholds (`island_presence_absence_sensitivity.tsv`).
2. **Non-independence & confounding.** Genomes are phylogenetically related, islands of one genome are not
   independent, homologous islands recur in many genomes, and species can be confounded with location (if a
   species was sampled at only some sites). The genome is the unit, each factor is tested conditional on the
   others, permutations are restricted within strata, homologous copies are collapsed to island families where
   it matters, and the partial Mantel controls relatedness. Report n per cell (`cmp_00_design`,
   `stats/group_sizes.tsv`).

## Statistical design used by every script

- **Unit and universe.** The unit is the genome. The analysed genomes are those with status `ok` or
  `no_islands` in the genome table (`results/island_summary_per_genome.tsv`); genomes without islands take part
  as zeros. Island-, gene- or system-level data are aggregated to genomes, or tested by permuting labels at
  genome level (all units of a genome move together), or collapsed to island families.
- **Factors.** Only the `--group-cols` columns are grouping factors; numeric columns are covariates, never
  groups. Each factor is tested conditional on the others: count models with drop-one (type II)
  likelihood-ratio tests, PERMANOVA with marginal sums of squares and each term permuted within strata of the
  other factors, and genome-label permutation tests within strata (or exact tests stratified by the other
  factor). Two-level factors give one test (no mirrored rows); factors with more levels give one row per level
  against the rest.
- **Counts.** Islands, systems or families per genome are modelled with a Poisson log-link GLM with
  log(genome length) as offset, dispersion estimated; a negative binomial is used only when the
  boundary-corrected NB-vs-Poisson likelihood-ratio test supports it. Rate ratios come with 95% CIs. Ratios such
  as islands per Mb are descriptive only.
- **Small cells.** Groups with fewer than 3 genomes are reported descriptively, without a p-value.
- **Multiple testing and effect sizes.** Benjamini–Hochberg within each output table (`q_BH`). Every p-value
  comes with an effect size, its 95% CI and the n behind it; odds ratios are conditional maximum-likelihood
  estimates with exact CIs (or Mantel–Haenszel estimates for stratified tests).
- **No imputation.** Genomes with a missing value in a variable a model needs are excluded and counted next to
  the result.
- **Failures.** A script that cannot answer the question for this input exits with a `NOT_APPLICABLE:` reason;
  a failing tool or analysis block is an error, never an empty result.

## Island burden / load

- Question: do species/locations differ in how many islands they carry?
- Inputs: the genome table + metadata.
- Statistic: the count model above, `n_islands ~ all grouping factors + offset(log genome length)`, over every
  analysed genome, zeros included; one likelihood-ratio test per factor conditional on the others. A genome
  without a length (genome table, else metadata `genome_size`) stops the block. Islands per Mb and % genome in
  islands are shown descriptively.
- Output: `stats/load_tests.tsv` (per factor: df, chi², p, `q_BH`, rate ratios with 95% CIs, family,
  dispersion, NB-vs-Poisson p, n, zero-island n, levels, offset), `stats/load_count_glm.tsv` (coefficients with
  SE, z, p, rate ratio and CI), `stats/load_descriptive.tsv` (per group: n, zero-island n, mean/median islands,
  islands per Mb, % genome in islands), `stats/load_quality_diagnostic.tsv` (rate ratio per doubling of N50 or
  contig count and per 10 points of completeness, in the same model); figures `cmp_load_by_<factor>`,
  `cmp_load_raincloud_by_<factor>`, `cmp_diag_load_vs_<covariate>`.
- Caveat: comparing islands per Mb with rank tests confounds group with genome size; the offset model does not.
  Check that the quality diagnostics do not drive the group differences.

## Island type & integration-site spectra

- Type composition (`type_class`), caller agreement (`source_class`: Islander / TIGER / both) and MGE class are
  tested as genome-level carriage of each category among island-carrying genomes: group labels are permuted
  among genomes within strata of the other factors (statistic: Mantel–Haenszel O − E), with the
  Mantel–Haenszel odds ratio and CI, the marginal conditional-MLE odds ratio and Wilson proportions
  (`stats/type_enrichment_by_<factor>.tsv`, `stats/source_enrichment_by_<factor>.tsv`,
  `stats/mge_class_enrichment_by_<factor>.tsv`). A column with a single category is not tested
  (`stats/notes.tsv`). Stacked bars (`cmp_type_by_<factor>`, `cmp_source_by_<factor>`,
  `cmp_mge_class_by_<factor>`) are descriptive and show islands and genomes per group.
- tRNA integration-site usage: which tRNAs are hotspots, and whether the species use the same att sites →
  site × group count heatmap (`cmp_site_usage_by_<factor>`, descriptive).
- Caveat: archaeal islands are mostly `type=other` (bacterially-trained HMMs), and TIGER as installed never
  types an island as ICE ([output_guide.md](output_guide.md#known-limitation-tiger-never-types-an-island-as-ice));
  use the MGE classes for element types.

## Cargo / functional content

- Categories in `island_genes.tsv`: TIGER's own `annot` calls (integrase, integron-integrase, transposase,
  recombinase), then a curated panel of Pfam families of the Pfam release TIGER searches (`RM`, `TA`, `CAS`,
  `CONJ`, `MOB`, `REP`, `PAR`; look-alike families are excluded), then whole-word product rules; each gene
  carries its `category_evidence` → `cmp_cargo_category_by_<factor>` (gene counts, descriptive).
- Curated systems (optional, `annotate_cargo.sh` → `curated_cargo.tsv`): DefenseFinder with AntiDefenseFinder
  per island, AMRFinderPlus `--plus`, ISEScan → `cmp_curated_system_by_<factor>` (descriptive).
- Caveat: a `REP` or `PAR` tag is a gene-family call, not by itself plasmid evidence; for publication-grade
  functional claims use the curated annotations (install via `environment-annotation.yml`).

## Island sharing / homology (pan-island)

- Island families: `cluster_islands.py` runs skani all-vs-all on `island_sequences.fna` (small-genome
  parameters). An edge needs ANI ≥ `--min-ani` (95) and aligned fraction ≥ `--min-af` (50%) on **both**
  islands; families are clusters by **complete linkage** (`--linkage complete`), so every pair in a family is an
  edge and members cannot be chained through intermediates. Output `island_families.tsv` (keyed by
  `island_uid`), `family_presence_absence.tsv`, `family_summary.tsv` (minimum/maximum ANI, diameter, edge
  density), `within_family_ani.tsv` (every within-family pair). A failing skani is an error; no placeholder
  families are written.
- Sharing within vs between groups: each family's scope per factor (`singleton (1 genome)`,
  `single-<factor>`, `cross-<factor>`; `stats/family_sharing_classification.tsv`), and the observed number of
  cross-group families against a genome-label permutation null among family-carrying genomes
  (`stats/family_sharing_null.tsv`, `cmp_family_sharing`); a clustered family × genome presence/absence heatmap
  annotated by species/location (`cmp_family_presence_absence_heatmap`).
- Orthologous-locus occupancy (with `--reblast`): how many reference genomes lack each island at its locus, by
  group (`cmp_occupancy_by_<factor>`, from `island_presence_absence.tsv`; descriptive).
- **Per-family genome occupancy** (`family_occupancy.py`, needs `--cluster-islands` + `--reblast`): joins
  family membership with the re-BLAST site states and resolves them to genome level. Each island family gets,
  per genome, one of: `present` (carries a family island), `absent_empty_site` (an empty att site was found at
  a member island's locus and no occupied one → *defensible* absence), `occupied_by_other` (the site holds a
  called island of another family), `occupied_unknown` (the site holds an insertion without a called island),
  `mixed`, `ambiguous`, or `not_assessed`. An insertion of the island's size is not taken as carriage: every
  occupied site is checked against the called islands of the reference genome overlapping the gap (at least
  half of the shorter of gap and island). Outputs `family_occupancy_matrix.tsv` (family × genome),
  `family_occupancy_summary.tsv`, `family_genome_occupancy_long.tsv`, `site_occupants.tsv` and
  `family_carriage_by_group.tsv`: present vs `absent_empty_site` only, labels permuted within strata of the
  other factors, Mantel–Haenszel odds ratio with CI, and assessability among non-carriers per group with a
  Fisher p. This is the defensible "groups of genomes that share an island, and which other genomes provably
  lack it" analysis: `absent_empty_site` is the empty cognate site (same attB logic TIGER uses), not a
  non-detection.
- Caveats: family definition depends on the ANI/coverage thresholds — report them (`clustering_info.tsv`);
  very short islands give unstable ANI; the empty-site call inherits `island_reblast` flank thresholds (see its
  sensitivity table); flank similarity, and so assessability, is higher within the carriers' species.

## Biogeography

- Community structure: Jaccard distances on family presence/absence between genomes that carry at least one
  family (the distance between two empty sets is undefined; island-free genomes are counted, not compared) →
  PCoA (`cmp_family_pcoa`) and PERMANOVA with all factors in one model, marginal sums of squares and each term
  permuted within strata of the other factors (`stats/family_permanova.tsv`, with the number of informative
  strata), plus PERMDISP per factor (`stats/family_permdisp.tsv`).
- Distance-decay: a one-sided Mantel test (r > 0) of island-content distance vs geographic distance (haversine
  from lat/lon), run only with more than 3 distinct sites, and a **partial Mantel** controlling whole-genome
  distance (`--tree`) to separate geography from relatedness (`cmp_distance_decay`,
  `stats/distance_decay_mantel.tsv`).
- Caveat: a significant PERMANOVA term with unequal dispersion (PERMDISP) partly reflects spread, not location
  shift; with few sites, location is tested by the PERMANOVA term rather than by distance-decay. Permutation
  p-values default to 999 permutations.

## Diversity

- Island-family richness per genome by group (`cmp_richness_by_<factor>`) and family
  accumulation/rarefaction curves (`cmp_rarefaction_by_<factor>`) so diversity
  is compared at matched sampling depth, not raw counts (descriptive).

## Phylogenetic context & HGT

- Relatedness: `genome_distance.py` computes Mash whole-genome distances
  (`genome_distances.tsv`; a pair without a value stops the run, it never becomes 0) and a UPGMA dendrogram with
  island-family presence/absence painted beside it (`genome_dendrogram`). This is a distance dendrogram for
  structure and as the partial-Mantel covariate — **not** a core-gene ML phylogeny; build the latter (e.g.
  Panaroo + IQ-TREE) per species for a publication tree.
- Acquired-DNA signals: `foreign`, `delta_GC`, `dinuc` (host-likeness) by group (`cmp_amelioration_by_<factor>`;
  descriptive). They are not converted into acquisition times.
- Island vs host divergence: for every within-family island pair, island distance (100 − ANI) against host
  Mash distance, with per-family one-sided Mantel tests and a pooled test that permutes genomes within families
  (`stats/island_vs_genome_distance.tsv`, `cmp_island_ani_vs_genome_distance`). The output states the
  association and makes no transfer claim.

## MGE classification of islands (virus / phage-plasmid / ICE / IME / plasmid / other)

- Question: what kind of mobile element is each island a copy of?
- Tools: geNomad (required; its raw aggregated plasmid/virus/chromosome scores, hallmark flags and gene
  annotations) run on `island_sequences.fna` via `run_mge_screen.sh`; CheckV (viral vs host genes) and
  VirSorter2 (independent viral score) as optional corroboration; an optional CONJScan profile search.
  `classify_and_analyze_islands.py` makes the call.
- Decision (identity modules, not stray genes; rules applied in this order, the first match wins):
  - R0 `unclassified` — no geNomad record (not tested);
  - R1a `phage_plasmid` — virion module (major capsid + large terminase or portal, distinct genes) **plus** a
    plasmid replication module (plasmid-specific Rep gene or non-conjugation geNomad plasmid hallmark) and a
    geNomad plasmid score ≥ chromosome score;
  - R1b `virus` — virion module without a qualifying plasmid module;
  - R2 `ICE` — a mating-pair-formation module: ≥ 2 distinct T4SS components on distinct genes (strong with a
    relaxase or coupling protein);
  - R3 `plasmid` — plasmid replication module, no virion or MPF module, plasmid score ≥ chromosome score;
  - R4 `virus` — no module, but geNomad confidently virus with a virus hallmark, or 2 of 3 tools agreeing
    (always provisional for archaea);
  - R5 `IME` — relaxase without an MPF module (integrative mobilizable element);
  - R6 `plasmid_score_only` — geNomad confidently plasmid without a plasmid replication gene; always
    provisional, a class of its own, never merged into `plasmid`;
  - R7 `other` — no MGE module or signal (provisional unless geNomad is confidently chromosome and at least
    half of the genes are annotated).
- Output: `results/island_mge_analysis/island_mge_classification.tsv` (class, `strong`/`provisional`
  confidence, `decision_rule`, every decision variable and the genes behind it, `tiger_type`),
  `classification_criteria.md`, `per_genome_class_counts.tsv`; `mge_class`/`mge_confidence` merged into
  `island_calls.tsv`; genome-level class load and carriage tests (`cmp_class_by_group.tsv`,
  `cmp_load_by_group.tsv`, `cmp_class_carriage_by_group.tsv`), cargo enrichment by class
  (`cargo_enrichment_by_class.tsv`: island families as units with families, otherwise class labels permuted
  within genomes), and, with `--compare`, the MGE-class composition tests of `compare_groups.py`.
- Caveats: (1) the elements are *integrated*, so classify on gene content, not the raw score, and run the tools
  on the extracted island so geNomad scores the element, not its chromosomal context; (2) require the
  *complete* virion module before calling virus — a few viral genes do not make an island a prophage; the
  island's own integrase never counts as module evidence (it is often geNomad's only plasmid-specific marker on
  an island, which is why score-only calls form their own class); (3) geNomad/CheckV/VS2 are bacteria/phage-
  trained and under-call archaeal MGEs, so calls that rest on scores or weak evidence rather than a complete
  module are flagged provisional (a score-only plasmid call always, a score-based virus call always for
  archaea) and never silently upgraded; (4) the call is reported alongside TIGER's typing, which is a note only.

## What structures the repertoire — variance partitioning (`island_rda.py`, `--rda`)

- Distance-based RDA (McArdle & Anderson 2001) on sqrt(Jaccard) family distances (Euclidean, so the fractions
  are proper variance shares; `--distance jaccard` reports its negative-eigenvalue mass), partitioned (adjusted
  R² of Peres-Neto et al. 2006) into one predictor set per `--group-cols` column, an environment set only from
  `--rda-env-cols` (passed as `--env-cols`, z-scored; no default) and a coordinate set only with `--coord-cols`
  when the script is run directly. Every fraction is labelled with its variables. Tests (`rda_tests.tsv`): each
  set alone (marginal, labelled confounded), each unique fraction by partial db-RDA (permuting residuals of the
  conditioning model; F and adjusted R² match vegan), and the full model; `q_BH`.
- Output `compare/rda/`: `rda_tests.tsv`, `rda_variance_partition.tsv`, `rda_genomes.tsv` (genomes used and
  excluded, with the reason), ordination + varpart figures.
- Caveats: genomes with a missing value, island-free genomes and groups below 3 genomes are excluded, never
  imputed; the full model needs residual degrees of freedom (otherwise the partition reports
  `NOT_COMPUTABLE`); collinear sets fall into the shared fraction, which has no test, and unique fractions can be
  negative (reported and drawn below zero).

## Turnover vs nestedness, endemism, co-occurrence (`island_betadiv.py`, `--betadiv`)

- Baselga (2010) partition of pairwise Sørensen into turnover (β_sim, family replacement) and nestedness
  (β_sne, family loss), computed only between genomes that carry families (the partition is undefined
  otherwise; excluded genomes are counted), summarised within vs between the levels of each factor. The
  between − within difference of mean dissimilarity is tested with group labels permuted among genomes within
  strata of the other factors (one-sided), with a delete-one-genome jackknife 95% CI
  (`betadiversity_tests.tsv`). Pairs are never treated as independent observations.
- Endemism: families classed singleton, private (≥ 2 genomes, one site), shared or core; each site's private
  non-singleton count is compared with a site-label permutation null and a rarefied count at the smallest site
  size (`family_endemism.tsv`, `endemism_by_site.tsv`, UpSet figure). Sites come from the `location` column.
- Co-occurrence: families of intermediate prevalence; one family's presence permuted within species × location
  strata; Mantel–Haenszel odds ratio with CI; `association` co-occur / exclude / none
  (`family_cooccurrence.tsv`). For mobile elements, exclusion is consistent with site competition or
  superinfection immunity, but shared descent can also produce it.
- Output `compare/betadiv/`: the tables above, `betadiv_notes.tsv`, four figures.
- Caveat: presence is detection-based (see `family_occupancy.py` for empty-site absence); turnover and
  nestedness are descriptions, not mechanisms.

## Gain/loss on the host tree + codivergence (`island_phylo.py`, `--phylo TREE`)

- With a host core-gene Newick tree: unit-cost Sankoff parsimony, exact on polytomies (Hartigan 1973), counts
  gains and losses per family; by default an island-free ancestor sits above the root (`--root-state absent`),
  so a family in every genome costs one stem gain. Dollo counts (one gain at the carriers' MRCA) are given
  alongside. Labels: singleton (strain-specific acquisition), ancestral, single gain with carriers forming a
  clade, single gain with losses, multiple gains (candidate horizontal transfer). Per family with ≥ 4 carriers,
  a codivergence test (one-sided Mantel of host patristic distance vs island distance; Hommola et al. 2009) uses
  every within-family pair of `within_family_ani.tsv`; a family with a pair lacking ANI is not tested.
- Output `compare/phylo/`: `family_gain_loss.tsv` (`gains`, `losses`, `min_changes`, root state),
  `cophylogeny_codivergence.tsv` (with `min_attainable_p`), `phylo_info.tsv` (root used, polytomies), tree
  painted by family, gains histogram, codivergence scatter.
- Caveat: supply a real core-gene ML tree; the pipeline's Mash UPGMA is a proxy. Families that are not
  significant, or cannot reach significance with their number of carriers, are inconclusive — never evidence of
  horizontal transfer.

## Host immune memory — CRISPR spacers (`run_crispr.sh` + `crispr_match.py`, `--crispr`)

- minced detects CRISPR arrays per assembly (one directory per genome); spacers are BLASTed against the island
  sequences (`blastn-short`, ungapped, one HSP per spacer–island pair). A match allows at most 2 differences
  counted over the whole spacer (mismatches and unaligned spacer ends both count); matches inside CRISPR arrays
  carried by the islands themselves are removed. Each match records that a host lineage encountered the element; targeting is classed
  self, cross-genome same-species, or cross-species.
- Output `compare/crispr/`: `crispr_spacer_island_hits.tsv` (one row per spacer–island pair),
  `crispr_targeting_summary.tsv` and `crispr_targeting_by_island.tsv` (distinct spacers, distinct host genomes,
  targeted copies, fraction of copies targeted), `crispr_sensitivity.tsv` (0, 1, 2 differences),
  `crispr_masked_array_hits.tsv`, `crispr_genome_status.tsv`, targeting figures. Needs minced and Java.
- Caveat: spacer matches are historical encounters, not current susceptibility, and no PAM is checked; archaeal
  CRISPR arrays and protospacers are under-catalogued, so absence of a match is weak. Raw hit counts track how
  many copies of a family exist, which is why the summaries count distinct spacers.

## Niche-adaptive cargo (`adaptive_cargo.py`, automatic with `--compare`)

- A curated panel (`hmms/adaptive_cargo_panel.tsv`: restriction-modification, CRISPR-Cas, anti-CRISPR,
  toxin-antitoxin, heavy-metal and arsenic resistance, nitrogen fixation, methanogenesis methyltransferases and
  core enzymes, hydrogenases, cobalamin/corrinoid, transporters, sulfur metabolism) tags island cargo by exact
  Pfam accession or name, word-boundary product phrases and case-sensitive gene symbols, with exclusions;
  curated evidence from `annotate_cargo.sh` and `defense_islands.py` is added per island. Precision and recall on
  labelled examples are reported (`adaptive_cargo_panel_validation.tsv`), and annotation coverage in
  `adaptive_cargo_annotation_qc.tsv`.
- Statistic: genome-level carriage of each category (zero-island genomes included; all islands and genomes as
  denominators), an exact test stratified by the other factor for two-level factors and a permutation test within
  strata otherwise; with families, the number of distinct families per category.
- Output `compare/adaptive_cargo/`: tagged genes and islands, `adaptive_cargo_counts_<factor>.tsv`,
  `adaptive_cargo_enrichment_<factor>.tsv`, `cmp_adaptive_cargo_by_<factor>`.
- Caveat: the panel is archaeal (other domains are not applicable) and conservative by design (precision first);
  most archaeal island genes are hypothetical, so absence of a tag is weak evidence.

## Islands vs defense systems (`defense_islands.py`, `--defensefinder` + `--gff-dir`)

- Question: do islands carry the host's anti-MGE defense arsenal, which island types, which
  systems, and does this differ by species/geography?
- Inputs: a DefenseFinder *systems* table (`sys_id`, type, subtype, `activity`, member proteins, genome) and a
  directory of GFFs (the annotation DefenseFinder was run on). Only systems whose `activity` is Defense are
  defense systems; anti-defense systems are reported separately. Proteins are looked up in the GFF of their own
  genome, and GFF contigs are mapped one-to-one to the assembly contigs (explicit map, name, identical sequence,
  unique length; `defense_contig_map.tsv`, `defense_mapping_qc.tsv`). A system is island-borne when more than half
  of its mapped genes lie in islands (`--island-rule majority`); unplaced systems are excluded and counted, and
  the run fails when fewer than 90% can be placed.
- Analyses: gene-level counts on vs off islands (descriptive); system-level enrichment on islands against
  random placement of each system on its own genome (exact Poisson-binomial p, genome-cluster bootstrap CI;
  `defense_system_enrichment.tsv`); defense systems by island MGE class; subtype enrichment on family acquisitions
  (Fisher) with families, otherwise an exact test stratified by genome, with conditional-MLE odds ratios and BH;
  defense islands (≥ 2 systems) and subtype co-occurrence; within/between species and geography at genome level:
  island-borne defense load with the count model and carriage of each subtype with stratified exact or
  permutation tests. DefenseFinder's own country/location columns are kept as `df_country`/`df_location` and
  never merged with the metadata.
- Output `results/defense_islands/`: annotated systems and intersections (defense and anti-defense),
  `defense_enrichment.tsv`, `defense_system_enrichment.tsv`, `defense_subtype_enrichment.tsv`,
  `defense_by_island_class.tsv`, `defense_per_genome.tsv`, `defense_island_load_model.tsv`,
  `defense_island_load_tests.tsv`, `defense_by_group_<factor>.tsv`, `defense_composition_by_<factor>.tsv`, and
  `fig_def_*.{png,svg}`.
- Caveats: placement is only as good as the identifier/coordinate concordance across the three sources (the
  mapping QC makes this visible); DefenseFinder is bacteria-biased, so archaeal defense systems may be
  under-detected; the enrichment answers "are defense systems preferentially island-borne", not causation.

## DNA-replication arCOGs on islands (`island_replication_arcogs.py`, `--replication-arcogs`)

- Question: which DNA-replication profiles occur on islands, and in which MGE class?
- Method: the islands' Prokka proteins are searched with every profile of the arCOG database (`--hmm-db`); a
  protein is assigned to a panel profile (`hmms/arcog_replication.tsv`) only when it is its best-scoring
  profile; E-values use the genome's proteome size as search space; coverage is the union of the accepted
  domains. Carriers are collapsed to copy groups (island families, else identical proteins) and a profile is
  tested against a class only with ≥ 5 copy groups (Fisher, conditional-MLE odds ratio, BH; the minimum
  attainable p is reported). Plasmid/viral-tier profiles are not tested against `plasmid`, `phage_plasmid` or
  `plasmid_score_only`, whose calls can rest on replication genes (circular).
- Output `results/replication_arcogs/`: hits, outscored candidates, searched islands, missing HMMs, presence and
  class-enrichment tables, figures.
- Caveat: the panel and database are archaeal (other domains are not applicable).

## Extra analyses (`--extra-analyses`)

- **Marker sensitivity** (`island_marker_sensitivity.py`; needs GTDB metadata, `--gtdb-meta`): the reference set
  is defined without the markers (every analysed island with geNomad plasmid score ≥ 0.7, whatever its class), so
  the detection rate of Rep/Par (primary), hallmark and relaxase markers is not a by-product of the decision
  rules. Source-clade hosts (archaeal default `c__Halobacteria,o__Sulfolobales`) are compared with other hosts by
  a genome-level permutation test and a genome-cluster bootstrap CI; the divergence model (island-level logistic
  regression on patristic distance to the nearest source-clade tip, cluster-robust SEs) needs a tree containing
  source clades and is available when the script is run directly. Hosts without taxonomy are reported as
  unmapped.
- **Genome ecology** (`island_genome_ecology.py`): the count model of islands per genome on z-scored host traits
  (genome table first, then GTDB metadata, then numeric design columns) with species and location as
  covariates; traits that are species markers in the design are not fitted; Spearman correlations are
  descriptive.
- **MGE co-occurrence** (`island_mge_cooccurrence.py`): a null that keeps every genome's island count fixed and
  shuffles class labels within species × location strata; observed vs expected genomes carrying both classes,
  95% null interval, permutation P, `q_BH`.
- **Phylogenetic signal** (`island_phylo_signal.py`, with `--phylo`): Fritz & Purvis' D for binary carriage,
  Blomberg's K and Pagel's lambda (mixture likelihood-ratio test) for log island counts, on the tree pruned to
  the matched genomes.
- Caveats: species and location enter as fixed effects (no mixed or phylogenetic GLM); co-occurrence does not
  collapse homologous islands into families, so shared descent is reduced by the strata but not removed;
  `plasmid_score_only` results are flagged provisional.

## Statistical defensibility checklist (applied throughout)

- Genome as the unit, zero-island genomes included; islands, genes and systems never treated as independent.
- Each factor tested conditional on the others (drop-one LR tests, marginal PERMANOVA, permutations within
  strata); n per cell reported, groups below 3 genomes descriptive only.
- Count models with a log genome-length offset; negative binomial only when supported; per-Mb values descriptive.
- Homologous copies collapsed to island families, or labels permuted within genomes.
- Benjamini–Hochberg within each table (`q_BH`); effect sizes with 95% CIs and n next to every p-value; exact or
  permutation tests for small counts.
- Assembly quality and reference depth checked as diagnostics, not assumed away.
- Distinguish reliable signals (TIGER's HMM `annot`, both-caller islands, verified profile accessions) from
  heuristic ones (text matches, `type=other`, provisional MGE classes).

## What needs extra tools / data

| Analysis | Needs |
|----------|-------|
| island families, sharing, ordination, PERMANOVA, Mantel | `--cluster-islands` (skani; in core env) |
| partial Mantel, dendrogram, island vs host distance | `--tree` (mash; in core env) |
| locus occupancy, per-family genome occupancy | `--reblast` (blastn; with `--cluster-islands` for occupancy) |
| curated cargo (defense/AMR/IS) | `--annotate-cargo` + `environment-annotation.yml` |
| island MGE class | `--classify-mge` + `environment-mge.yml` (geNomad DB; CheckV/VS2 optional) |
| variance partitioning (db-RDA) | `--rda` + `--cluster-islands`; environment columns named with `--rda-env-cols` |
| turnover/nestedness, endemism, co-occurrence | `--betadiv` + `--cluster-islands` |
| host-tree gain/loss + codivergence | `--phylo TREE` (core-gene Newick) + `--cluster-islands` |
| CRISPR spacer-island matching | `--crispr` (minced and Java in the core env and in `environment-mge.yml`) |
| adaptive cargo enrichment | automatic with `--compare` (in core env; archaeal panel) |
| islands vs defense systems | `--defensefinder TABLE --gff-dir DIR` (DefenseFinder run separately; no extra tool at analysis time) |
| replication arCOGs | `--replication-arcogs` + an arCOG HMM database (`--hmm-db`; not in the repository) |
| extra analyses | `--extra-analyses` + `--classify-mge`; `--gtdb-meta` for marker sensitivity; `--phylo` for phylogenetic signal |
| core-gene ML phylogeny | external (Panaroo/IQ-TREE); supply the tree yourself |
| lat/lon for distance-decay | metadata columns `lat`,`lon` |
