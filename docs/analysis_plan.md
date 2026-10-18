# Comparative island analyses — methods & defensibility

This documents the within/between-group analyses run by `compare_groups.py` (plus the
upstream `cluster_islands.py`, `genome_distance.py`, `annotate_cargo.sh`). It is
written for a design like **two species sampled at three locations**, but applies to
any grouping. Each analysis lists its question, inputs, statistic, output, and the
caveat that keeps it defensible.

## Before anything: the sample metadata and two standing caveats

Provide a metadata TSV — `accession`, `species`, `location` (required); `lat`, `lon`,
`assembly_N50`, `completeness`, `genome_size` (optional, used when present). Every
comparison is a grouping or model on top of this.

Two caveats colour everything and are handled explicitly below:

1. **Detection bias.** TIGER is comparative, so its sensitivity depends on the
   reference panel; uneven sampling across groups biases island counts. Mitigations:
   run with per-species reference DBs (matched depth), report Islander (reference-free)
   calls separately, and carry assembly quality as a covariate (`cmp_diag_load_vs_*`).
2. **Non-independence & confounding.** Genomes are phylogenetically related, and
   species can be confounded with location (if a species was sampled at only some
   sites). Analyse the factorial design (species + location + interaction), use
   permutation tests (PERMANOVA/Mantel), and control relatedness with the partial
   Mantel. Report n per cell (`cmp_00_design`, `stats/group_sizes.tsv`).

## Island burden / load

- Question: do species/locations differ in how many islands they carry?
- Inputs: `island_summary_per_genome.tsv` + metadata.
- Statistic: per-genome `islands_per_Mb`, `n_islands`, `% genome in islands` compared
  by species and by location with Kruskal–Wallis + pairwise Mann–Whitney (BH-FDR);
  and a negative-binomial GLM `n_islands ~ species + location` with a `log(genome
  size)` offset (`stats/load_negbinom_glm.tsv`) when statsmodels is available.
- Output: `cmp_load_by_species`, `cmp_load_by_location`, `stats/load_tests.tsv`;
  detection-bias diagnostics `cmp_diag_load_vs_assembly_N50`, `…_completeness`.
- Caveat: use per-Mb (size-normalised) load; check the diagnostics show assembly
  quality is not driving group differences.

## Island type & integration-site spectra

- Type composition (phage/ICE/other) and caller agreement (Islander/TIGER/both) as
  proportions per group → stacked bars + per-category Fisher exact with BH-FDR
  (`cmp_type_by_*`, `cmp_source_by_*`, `stats/*_enrichment_by_*.tsv`).
- tRNA integration-site usage: which tRNAs are hotspots, and whether the species use
  the same att sites → site×group count heatmap (`cmp_site_usage_by_*`).
- Caveat: archaeal islands are mostly `type=other` (bacterially-trained HMMs), so read
  type differences cautiously; FDR-correct the many site/type contrasts.

## Cargo / functional content

- Keyword categories (from `island_genes.tsv`): integrase/transposase/recombinase
  (TIGER HMM `annot`, reliable) + restriction-modification, CRISPR-Cas, toxin-antitoxin,
  conjugation, replication/partition (product/Pfam keyword scan, heuristic) →
  `cmp_cargo_category_by_*`.
- Curated systems (optional, `annotate_cargo.sh` → `curated_cargo.tsv`): DefenseFinder
  (defense systems), AMRFinderPlus (resistance), ISEScan (IS) → `cmp_curated_system_by_*`.
- Caveat: keyword categories are a first pass; for publication-grade functional claims
  use the curated annotations (install via `environment-annotation.yml`).

## Island sharing / homology (pan-island)

- Island families: `cluster_islands.py` runs skani all-vs-all ANI on
  `island_sequences.fna`; an edge (ANI ≥ `--min-ani`, aligned fraction ≥ `--min-af`)
  joins islands; connected components = families. Output `island_families.tsv`,
  `family_presence_absence.tsv`, `family_summary.tsv`, `within_family_ani.tsv`.
- Sharing within vs between groups: families classified single/cross-species and
  single/cross-location (`stats/family_sharing_classification.tsv`, `cmp_family_sharing`)
  and a clustered family×genome presence/absence heatmap annotated by species/location
  (`cmp_family_presence_absence_heatmap`).
- Orthologous-locus occupancy (with `--reblast`): how many reference genomes lack each
  island at its locus, compared by group (`cmp_occupancy_by_*`, from
  `island_presence_absence.tsv`).
- **Per-family genome occupancy** (`family_occupancy.py`, needs `--cluster-islands` +
  `--reblast`): joins family membership with the re-BLAST locus status and resolves it to
  genome level, so each island family gets, per genome, one of: `present` (carries a
  family island), `absent_empty_site` (the empty att site is positively present →
  *defensible* absence), `occupied_by_other` (locus present, holds something else),
  `mixed`, `ambiguous`, or `not_assessed`. Outputs `family_occupancy_matrix.tsv`
  (family × genome), `_summary.tsv`, `_long.tsv`, and `family_carriage_by_group.tsv`
  (present vs confirmed-absent per species/location, Fisher + BH-FDR). This is the
  defensible "groups of genomes that share an island, and which other genomes provably
  lack it" analysis: `absent_empty_site` is the empty cognate site (same attB logic TIGER
  uses), not a non-detection, so it is not confounded with a missed call.
- Caveats: family definition depends on the ANI/coverage thresholds — report them; very
  short islands give unstable ANI; the empty-site call inherits `island_reblast` flank
  thresholds; and because family members may integrate at different sites, the per-genome
  state is summarised across member islands with the per-island counts retained.

## Biogeography

- Community structure: Jaccard distance on family presence/absence → PCoA ordination
  (`cmp_family_pcoa`) and PERMANOVA for species and location
  (`stats/family_permanova.tsv`, label-permutation pseudo-F).
- Distance-decay: Mantel of island-content (Jaccard) vs geographic distance (haversine
  from lat/lon), and **partial Mantel** controlling whole-genome distance to separate
  geography from relatedness (`cmp_distance_decay`, `stats/distance_decay_mantel.tsv`).
- Caveat: Mantel/PERMANOVA p-values come from permutation (default 999); with few
  genomes per group, report effect sizes and treat p-values as exploratory.

## Diversity

- Island-family richness per genome by group (`cmp_richness_by_*`) and family
  accumulation/rarefaction curves per species (`cmp_rarefaction_by_species`) so diversity
  is compared at matched sampling depth, not raw counts.

## Phylogenetic context & HGT

- Relatedness: `genome_distance.py` computes Mash whole-genome distances
  (`genome_distances.tsv`) and a UPGMA dendrogram with island-family presence/absence
  painted beside it (`genome_dendrogram`). This is a distance dendrogram for structure
  and as the partial-Mantel covariate — **not** a core-gene ML phylogeny; build the
  latter (e.g. Panaroo + IQ-TREE) per species for a publication tree.
- Amelioration / island age: `foreign`, `delta_GC`, `dinuc` (host-likeness) by group
  (`cmp_amelioration_by_*`) — less host-like ⇒ more recent acquisition.
- HGT signal: within-family island ANI vs host Mash distance, same-species vs
  cross-species pairs (`cmp_island_ani_vs_genome_distance`) — islands more conserved
  than their hosts indicate recent horizontal transfer.

## MGE classification of islands (plasmid / virus / ICE / phage-plasmid / other)

- Question: what kind of mobile element is each island a copy of?
- Tools: geNomad (primary — calibrated plasmid/virus/chromosome scores + hallmark,
  conjscan and replication gene annotations) run on `island_sequences.fna` via
  `run_mge_screen.sh`; CheckV (viral vs host genes, completeness) and VirSorter2
  (independent viral score) as optional corroboration. `classify_islands.py` makes the
  call.
- Decision (identity modules, not stray genes):
  - `virus` — complete virion morphogenesis module (capsid + large-terminase/portal),
    viral genes > host (CheckV) or geNomad/VS2 viral;
  - `phage_plasmid` — that module **plus** plasmid replication/partition;
  - `ICE` — integrase (present in every island by definition) + conjugation machinery
    (T4SS/VirB + relaxase/coupling);
  - `plasmid` — plasmid replication/partition and/or relaxase, no virion module, no full
    T4SS (integrated/mobilizable plasmid-like);
  - `other` — integrase-bearing cargo island with no clear MGE signature.
- Output: `results/island_mge_classification.tsv` (class + `strong`/`provisional`
  confidence + evidence columns + `tiger_type`), `mge_class`/`mge_confidence` merged into
  `island_calls.tsv`, and (with `--compare`) `cmp_mge_class_by_*` composition + Fisher/FDR
  enrichment.
- Caveats: (1) the elements are *integrated*, so classify on gene content/topology, not
  the raw score, and run the tools on the extracted island so geNomad scores the element,
  not its chromosomal context; (2) require the *complete* virion module before calling
  virus — a few viral genes do not make an island a prophage; (3) geNomad/CheckV/VS2 are
  bacteria/phage-trained and under-call archaeal MGEs, so calls without a complete module
  are flagged provisional and never silently upgraded; (4) the call is reported alongside
  TIGER's independent phage/ICE typing, not in place of it.

## What structures the repertoire — variance partitioning (`island_rda.py`, `--rda`)

- Distance-based RDA (McArdle & Anderson 2001) on Jaccard family distances, partitioned
  (Legendre & Legendre; adjusted R² of Peres-Neto et al. 2006) into species, geography
  (lat/lon, else location) and environment (extra numeric metadata columns). Each set's
  unique and shared contribution is reported with permutation pseudo-F.
- Output `compare/rda/`: rda_tests.tsv, rda_variance_partition.tsv, ordination + varpart figs.
- Caveats: needs enough genomes for residual df (full model needs n > predictors + 1, or
  it reports NOT_COMPUTABLE); collinear geography/environment fall into the shared
  fraction and unique fractions can be slightly negative (reported as-is, standard).

## Turnover vs nestedness, endemism, co-occurrence (`island_betadiv.py`, `--betadiv`)

- Baselga (2010) partition of pairwise Sørensen into turnover (β_sim, family replacement)
  and nestedness (β_sne, family loss), summarised within vs between species and location
  with a Mann-Whitney on turnover. Per-site endemism (private/shared/core) + a site UpSet.
  Family co-occurrence / mutual exclusivity (2×2 Fisher + BH-FDR) as an attract/exclude
  network — for mobile elements, exclusion suggests site competition / superinfection
  immunity.
- Output `compare/betadiv/`: betadiversity_by_group.tsv, family_endemism.tsv,
  family_cooccurrence.tsv, three figs.
- Caveat: presence is detection-based (see family_occupancy.py for empty-site absence).

## Gain/loss on the host tree + codivergence (`island_phylo.py`, `--phylo TREE`)

- With a host core-gene Newick tree: Fitch parsimony (root assumed island-absent) counts
  gains/losses per family; Dollo parsimony gives the conservative single-origin count. A
  monophyletic / single-gain family is a vertically inherited acquisition; several Fitch
  gains flags recurrent horizontal acquisition. Per family with >=4 carriers, a
  codivergence test (Hommola et al. 2009: Mantel of host patristic vs island 1-ANI
  distance) separates codivergence (vertical) from horizontal transfer.
- Output `compare/phylo/`: family_gain_loss.tsv, cophylogeny_codivergence.tsv, tree
  painted by family, gains histogram, codivergence scatter.
- Caveat: supply a real core-gene ML tree; the pipeline's Mash UPGMA is a proxy. The
  codivergence test uses the thresholded within-family ANI (missing pairs filled
  conservatively), so treat it as a screen.

## Host immune memory — CRISPR spacers (`run_crispr.sh` + `crispr_match.py`, `--crispr`)

- minced detects CRISPR arrays per assembly; spacers are BLASTed against the island /
  prophage sequences (short-read settings, identity/coverage/mismatch thresholds). Each
  match records that a host lineage encountered the element; targeting is classed self,
  cross-genome same-species, or cross-species.
- Output `compare/crispr/`: crispr_spacer_island_hits.tsv, crispr_targeting_summary.tsv,
  targeting figure. Needs minced.
- Caveat: spacer matches are historical encounters, not current susceptibility; archaeal
  CRISPR arrays and protospacers are under-catalogued, so absence of a match is weak.

## Niche-adaptive cargo (`adaptive_cargo.py`, automatic with `--compare`)

- A focused keyword panel (restriction-modification, CRISPR-Cas, anti-CRISPR,
  toxin-antitoxin, heavy-metal and arsenic resistance, nitrogen fixation, methanogenesis
  methyltransferases, hydrogenases, cobalamin/corrinoid, transporters, sulfur metabolism)
  tagged on island cargo, with per-site/species enrichment (Fisher + BH-FDR).
- Output `compare/adaptive_cargo/`: tagged genes, counts, enrichment, heatmaps.
- Caveat: keyword screen, not curated; pair with `annotate_cargo.sh` for firm calls.

## Islands vs defense systems (`defense_islands.py`, `--defensefinder` + `--gff-dir`)

- Question: do islands carry the host's anti-MGE defense arsenal, which island types, which
  systems, and does this differ by species/geography?
- Inputs: a DefenseFinder *systems* table (type, subtype, member proteins, genome,
  country/location) and a directory of GFFs (the annotation DefenseFinder was run on).
  Defense proteins are mapped to coordinates via the GFFs and intersected with island
  coordinates (same genome + contig + overlap of a member gene); the genome key must match
  between the DefenseFinder `genome` column, the GFF filenames, and `island_calls`
  accessions (mapping rate is reported in `defense_mapping_qc`).
- Analyses: gene-level enrichment of defense on islands vs all CDS background (Fisher);
  defense-system counts and the fraction of islands carrying defense by `mge_class`; subtype
  × island-class (which systems exactly, plus per-subtype island-association with BH-FDR);
  defense islands (≥2 systems) and subtype co-occurrence; and within/between species and
  geography (load per genome with Kruskal-Wallis, subtype composition with Fisher/BH-FDR;
  geography from the table's country/location, species from `--metadata`/`--compare`).
- Output `results/defense_islands/`: defense_systems_annotated.tsv,
  defense_island_intersections.tsv, defense_enrichment.tsv, defense_subtype_enrichment.tsv,
  defense_by_group_*.tsv, and fig_def_*.{png,svg}.
- Caveats: intersection is only as good as the ID/coordinate concordance across the three
  sources (mapping QC makes this visible); DefenseFinder is bacteria-biased so archaeal
  defense systems may be under-detected; and enrichment is gene-level against the annotated
  CDS background, so it answers "are defense genes preferentially island-borne," not causation.

## Statistical defensibility checklist (applied throughout)

- Factorial design: species + location (+ interaction in the GLM); report n per cell.
- Permutation tests for community structure (PERMANOVA, Mantel, partial Mantel).
- BH-FDR on all multiple categorical contrasts.
- Assembly quality as a covariate; per-Mb (size-normalised) load.
- Negative-binomial (not Poisson/Gaussian) for over-dispersed island counts.
- Distinguish reliable signals (HMM `annot`, both-caller islands) from heuristic ones
  (keyword cargo tags, `type=other`).

## What needs extra tools / data

| Analysis | Needs |
|----------|-------|
| island families, sharing, ordination, PERMANOVA, Mantel, HGT | `--cluster-islands` (skani; in core env) |
| partial Mantel, dendrogram | `--tree` (mash; in core env) |
| locus occupancy | `--reblast` (blastn) |
| curated cargo (defense/AMR/IS) | `--annotate-cargo` + `environment-annotation.yml` |
| island MGE class (plasmid/virus/ICE/phage-plasmid/other) | `--classify-mge` + `environment-mge.yml` (geNomad DB; CheckV/VS2 optional) |
| variance partitioning (db-RDA) | `--rda` + `--cluster-islands`; environment columns in `--compare` |
| turnover/nestedness, endemism, co-occurrence | `--betadiv` + `--cluster-islands` |
| host-tree gain/loss + codivergence | `--phylo TREE` (core-gene Newick) + `--cluster-islands` |
| CRISPR spacer-island matching | `--crispr` + minced (`environment-mge.yml`) |
| adaptive cargo enrichment | automatic with `--compare` (in core env) |
| islands vs defense systems | `--defensefinder TABLE --gff-dir DIR` (DefenseFinder run separately; no extra tool at analysis time) |
| core-gene ML phylogeny | external (Panaroo/IQ-TREE); supply the tree yourself |
| lat/lon for distance-decay | metadata columns `lat`,`lon` |
