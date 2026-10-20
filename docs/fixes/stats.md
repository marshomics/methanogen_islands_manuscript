# Comparative statistics: fixes, behaviour changes and design decisions (leaf `stats`, contract revision 1)

Scripts: `cluster_islands.py`, `compare_groups.py`, `island_betadiv.py`, `island_rda.py`, `family_occupancy.py`,
`crispr_match.py`, `run_crispr.sh`, `island_phylo.py`, `genome_distance.py`. Findings: CS-00..CS-30, L02, L03, L07,
L08 (resolution records: `resolutions/stats.json`; tests: `tests/stats/`).

## Conventions shared by all scripts

* **Island identity.** Every island is keyed by `island_uid = <accession>__<island_id>` (contract section 1).
  Island ids repeat across genomes (`NoNick.53.HYP|DUF11` in seven June genomes); nothing is keyed by bare
  `island_id` any more. Tables keyed by bare ids are refused or, for baseline tables without collisions,
  upgraded with `keys.add_uid()`. Ids containing `|` are rejected by `keys.island_uid()` (contract section 1);
  collect_islands.py writes safe ids ('|' -> '_', whitespace runs -> '_', '__' -> '_'; TIGER's id is kept in
  `tiger_island_id`). Pre-contract tables (the June 2026 run) are read only through explicit legacy paths that
  apply exactly that rule (`family_occupancy.py --legacy-status`; the test harness `tests/stats/stats_june_inputs.py`).
* **Genome universe.** `--genome-table results/island_summary_per_genome.tsv`: genomes with status `ok` or
  `no_islands` are analysed; genomes without islands enter as zeros. Without `--genome-table` the scripts that
  accept it fall back to the genomes in their main input and warn that island-free genomes are unknown.
* **Metadata.** Joined with `mi_common.io.load_metadata()`: CRLF-safe, duplicate or empty keys are errors, an
  analysed genome without metadata stops the run unless `--allow-missing-metadata`, and every join writes
  `metadata_join_report.tsv` in the output directory (`genome_distance.py`: `genome_distance_metadata_join_report.tsv`,
  because it writes into the shared `results/` directory). Grouping factors come from `--group-cols`
  (default `species,location`); a column that holds numbers is rejected as a grouping factor (exit 2).
* **Statistics.** The genome is the unit. Each factor is tested conditional on the others: count GLMs with
  drop-one LR tests, PERMANOVA with marginal sums of squares and permutations within strata of the other
  factors, and genome-level permutation tests in which group labels are permuted among genomes within strata of
  the other factors (`mi_common.stats.genome_permutation_test`). Two-level factors give one row per test (no
  mirrored rows); factors with more levels give one row per level vs the rest. Groups with fewer than 3 genomes
  are reported without a p-value. Every table of tests has a `q_BH` column (Benjamini-Hochberg over the table).
  Effect sizes come with 95% CIs (rate ratios, Mantel-Haenszel and conditional-MLE odds ratios, Wilson
  proportions, jackknife CIs for pairwise-distance contrasts) and the n behind them.
* **Failures.** Python scripts exit 0 (complete), 1 (error, message on stderr), 2 (usage) or 3 (not applicable,
  `NOT_APPLICABLE:` on stderr). No tool failure becomes an empty result. Each script removes its own outputs of an
  earlier run before writing, and writes tables atomically.

## cluster_islands.py (CS-00, CS-01, CS-02)

* Keys: FASTA headers must be island_uids (`<accession>__<island_id>`, as collect_islands.py writes them);
  duplicated or malformed headers stop the run. skani input files are named by index, so any uid is safe.
  `--island-calls FILE` (new, optional) checks that every called island has exactly one sequence.
* Edges (behaviour change): an edge needs ANI >= `--min-ani` (default **95**, was 80) and an aligned fraction >=
  `--min-af` (50%) on **both** islands (`--af-rule both`); `--af-rule shorter` requires the AF of the shorter
  island plus `--min-len-ratio` (0.5). The old rule (AF of the better-covered island) linked a short island
  contained in a long one. skani does not report pairs below its ~80% screen, so 80 was inactive. 95% ANI is
  the species-level ANI threshold MIUViG recommends for virus genomes (Roux et al. 2019,
  doi:10.1038/nbt.4306), used as a convention for islands; in the June data every edge passing the two-sided AF
  rule has ANI >= 95.85, so the choice does not change those families.
* Families (behaviour change): complete linkage (`--linkage complete`, default) instead of connected components,
  so families cannot be chained through intermediates; `average` (UPGMA) and `single` (the old behaviour, for
  comparison) remain available. `family_summary.tsv` adds min/max pairwise ANI, diameter, edge density and the
  number of member pairs without a skani value.
* skani parameters: `-c 30 -m 200` (`--skani-preset small`, default; skani's small-genome setting without its
  aggressive filter) because most islands are < 20 kb; `--skani-preset default` restores genome-sized defaults.
  A recall test on 5-8 kb islands is in `tests/stats/test_stats_cluster.py`.
* Failure (behaviour change): a missing or failing skani exits 1; no singleton "families" are written and stale
  family tables are removed first, so no downstream analysis can run on a placeholder. An empty island FASTA
  (no islands called) exits 3 (`NOT_APPLICABLE`).
* Outputs: `island_families.tsv` now has `island_uid, accession, island_id, family_id, family_size,
  family_n_genomes, length_bp`; `within_family_ani.tsv` lists **every** within-family island pair with uids,
  accessions, ANI, the aligned fraction of each island, `skani_reported` and `passes_edge_rule` (the old file held
  only thresholded edges, keyed by bare island_id); `clustering_info.tsv` records parameters, skani version and
  command, and counts. `family_presence_absence.tsv` keeps its layout (genomes with >= 1 island only).
* Shared readers: `read_island_families()`, `read_family_matrix()` and `family_matrix_for()` are used by every
  family consumer. `family_matrix_for()` adds island-free genomes as all-zero rows and refuses matrices that
  contradict the genome table (a genome with islands but no family, which is what the June CS-00 matrix shows for
  29 genomes; a genome with families but no islands; a stale matrix without some genomes).

## compare_groups.py (L02, L03, L08, CS-03..CS-10)

New options: `--genome-table` (default `<results>/island_summary_per_genome.tsv`), `--group-cols`,
`--allow-missing-metadata`, `--families` (distinct families next to counts), `--mge-classification`, `--seed`. `--perm` must be >= 99.
The genome table must be in the contract format (statuses ok/no_islands/failed/not_run); island_calls.tsv must
agree with its island counts.

* Load (L02, L03, CS-05). Primary test: `mi_common.stats.count_glm()` of islands per genome on all grouping
  factors with offset log(genome length), Poisson unless the boundary-corrected NB-vs-Poisson LR test supports
  a negative binomial (dispersion estimated, never fixed at alpha = 1). Zero-island genomes are included. A
  missing genome length (genome table, else metadata `genome_size`) stops the run. Outputs (replace
  `load_negbinom_glm.tsv` and the Kruskal-Wallis/Mann-Whitney rows of `load_tests.tsv`):
  `stats/load_tests.tsv` (one LR test per factor, conditional on the others: df, chi2, p, q_BH, rate ratios with
  95% CIs, family, alpha, Pearson dispersion, NB-vs-Poisson p, n, zero-island n, levels, offset),
  `stats/load_count_glm.tsv` (coefficients with SE, z, p, rate ratio and CI), `stats/load_descriptive.tsv`
  (per group: n, zero-island n, mean/median islands, islands per Mb and % genome in islands, descriptive only),
  `stats/load_quality_diagnostic.tsv` (rate ratio per doubling of N50 / contigs, per 10 points of completeness,
  in the count model). Figures show islands per genome with zeros and label per-Mb panels descriptive.
  June result: smithii vs intestini rate ratio 0.96 [0.57, 1.61], LR p = 0.874, n = 72 (15 without islands);
  the old "species effect" (Kruskal-Wallis on islands per Mb, p = 1.17e-4) was a genome-size artefact.
* Metadata (L08): see conventions; `stats/analysis_universe.tsv` lists every genome of the genome table, whether
  it is in the design and why not, and which analyses it entered.
* Composition (CS-06, CS-07): type, caller source and MGE class are tested at genome level: carriage of the
  category among island-carrying genomes, labels permuted within strata of the other factors (statistic: the
  Mantel-Haenszel O - E, exactly centred under the restricted permutation), Mantel-Haenszel OR with CI, marginal
  conditional-MLE OR with exact CI, Wilson proportions; one row per class for two-level factors. A column with a
  single category (June `source_class` = TIGER only) is not tested; `stats/notes.tsv` says so. Stacked-bar figures
  are labelled descriptive and show islands and genomes per group.
* MGE classes (interface of the MGE leaf): read from `results/island_mge_analysis/island_mge_classification.tsv`
  (`--mge-classification`), keyed by island_uid; it replaces the `mge_class` column of island_calls.tsv, and a
  called island without a class fails the MGE block (stale table). Without the table (runs before contract
  revision 1, e.g. June 2026) the calls column with the old values is used and `stats/notes.tsv` says so.
  `plasmid_score_only` (geNomad plasmid score without hallmark or module support) is tested as its own class and
  flagged `provisional = yes` in `mge_class_enrichment_by_<factor>.tsv`; it is never merged into `plasmid`.
  `unclassified` islands are drawn in the composition figures but not tested as a class. IME is an ordinary class.
* Family content (CS-03, CS-04): Jaccard distances only between genomes that carry >= 1 family (the distance
  between two empty sets is undefined); island-free genomes are counted in every table and in
  `analysis_universe.tsv`. `stats/family_permanova.tsv`: both factors in one model, marginal SS (adonis2
  by = "margin"), permutations within strata of the other factor, `n_strata_informative` and a note listing the
  strata in which each factor varies (in the June design location varies mainly within *M. smithii*).
  `stats/family_permdisp.tsv`: PERMDISP per factor with distances to centroid. June (corrected families):
  species | location F = 5.06, p = 0.001; location | species F = 1.46, p = 0.13; PERMDISP species F = 18.1, p = 0.001
  (dispersion differs, so part of the species effect is spread rather than location).
* Sharing (CS-08): `stats/family_sharing_classification.tsv` has `family_id`, `n_genomes`, per factor a scope
  (`singleton (1 genome)`, `single-<factor>`, `cross-<factor>`) and the levels; `stats/family_sharing_null.tsv`
  compares the observed number of cross-group families with a genome-label permutation null among
  family-carrying genomes (observed, null mean and 95% range, one- and two-sided p).
* Distance-decay (CS-10): with lat/lon in the metadata, a one-sided Mantel (r > 0) is run only with more than 3
  distinct sites; otherwise a note explains that location is tested by the PERMANOVA term. A partial Mantel that
  cannot be run (genomes missing from the distance matrix) is reported.
* Island ANI vs genome distance (CS-09): uses every within-family pair from the new `within_family_ani.tsv`
  (legacy tables are refused), genome-level island distances (mean over island pairs), per-family one-sided Mantel
  tests and a pooled within-family test that permutes genomes within families (`stats/island_vs_genome_distance.tsv`).
  The figure title makes no HGT claim.
* A block that fails no longer disappears: the traceback is printed, `stats/notes.tsv` records it and the script
  exits 1 after the other blocks.

## island_betadiv.py (CS-23..CS-26)

New options: `--genome-table`, `--group-cols`, `--site-col` (default location), `--allow-missing-metadata`,
`--perm`, `--rarefy-draws`, `--seed`.

* Baselga partition (CS-24): genomes without families are excluded and counted (the partition is undefined for
  them; the old code scored one-empty pairs as pure nestedness and empty-empty pairs as identical). June: within
  species beta_sim / beta_sne = 0.757 / 0.049 (the bundled run reported 0.229 / 0.511).
* Tests (CS-23): `betadiversity_tests.tsv` replaces the pairwise Mann-Whitney column: difference of mean
  dissimilarity between and within groups, labels permuted among genomes within strata of the other factors
  (one-sided, between > within), with a delete-one-genome jackknife 95% CI. The permutation p conditions on the
  observed genomes; the jackknife CI describes sampling variation of genomes and is wider. Under a null with an
  unbalanced design (18 vs 6 heterogeneous genomes, 200 simulated datasets) the pairwise Mann-Whitney rejected in 32.5%, the permutation test in 2.5%
  (test `test_turnover_test_keeps_its_size_under_the_null`). `betadiversity_by_group.tsv` adds means among pairs
  that share the other factors' levels. Turnover and nestedness are described, not attributed to mechanisms.
* Endemism (CS-25): `family_endemism.tsv` classes families as singleton, private (>= 2 genomes, one site), shared
  or core, with carriers per site; `endemism_by_site.tsv` compares private non-singleton counts with a site-label
  permutation null (within species) and a rarefied count at the smallest site size.
* Co-occurrence (CS-26): families of intermediate prevalence among family-carrying genomes; one family's presence
  permuted within species x location strata; Mantel-Haenszel OR with CI; `association` is co-occur / exclude /
  none (OR = 1 or undefined). Pairs without an informative stratum get no p-value. When no family is in the
  prevalence window, an empty `family_cooccurrence.tsv` is written and `betadiv_notes.tsv` gives the reason.

## island_rda.py (L07, CS-20, CS-21, CS-22)

New options: `--genome-table`, `--group-cols`, `--coord-cols`, `--distance`, `--allow-missing-metadata`, `--seed`.

* Predictor sets: one per grouping column, environment only from `--env-cols` (no default, L07), coordinates only
  from `--coord-cols`. The old automatic geography set (lat/lon if present, else location) is now the `location`
  set unless `--coord-cols` is given. Every fraction is labelled with its variables.
* Tests (CS-20): `rda_tests.tsv` has `test_type` marginal (each set alone; labelled confounded), conditional (each
  unique fraction by partial db-RDA, permuting residuals of the conditioning model like
  `vegan::anova(dbrda(...), by = "margin")`; F and adjusted R^2 equal vegan in `tests/stats/test_stats_rda.py`)
  and full, with q_BH.
* Distance (CS-21): sqrt(Jaccard) by default (Euclidean, no negative eigenvalues); `--distance jaccard` is
  available and the negative-eigenvalue mass is reported (June plain Jaccard: 1.3%). Negative adjusted fractions
  are drawn below zero.
* Missing values (CS-22): genomes with a missing covariate are excluded and listed in `rda_genomes.tsv` with the
  reason (as are island-free genomes and groups with fewer than 3 genomes); nothing is imputed.

## family_occupancy.py (CS-11, CS-12, CS-13)

New options: `--island-calls` (default: next to `--status`), `--genome-table` (default: the
`island_summary_per_genome.tsv` next to `--status`, if present), `--legacy-status`, `--group-cols`,
`--allow-missing-metadata`, `--min-occupant-overlap` (0.5), `--perm`, `--seed`.

* Input (interface change): `island_reference_status.tsv` in the contract format of island_reblast.py, one row per
  (island, reference genome) with `island_uid`, `ref_accession`, `ref_contig`, `status` (island_absent,
  interrupted_same_size, other_insertion, rearranged, inverted, overlap, split_by_contig_break,
  one_flank_only(L|R), no_hit), `site_state` (empty, occupied_same_size, occupied_other, uninformative) and the gap
  on the reference (`ref_gap_start`, `ref_gap_end`, `gap_wraps_origin`, `gap_bp`). Unknown status or site_state
  values, rows without `ref_accession` and repeated (island, reference) pairs are errors. A pre-contract table
  (status `interrupted`, flank coordinates `l_sstart`..`r_send`, contig-named subjects) is refused unless
  `--legacy-status` is given; that path keys island ids with the collect_islands.py rule, derives the gap from the
  flank coordinates and needs `--contig-map`/`--genome-dir` for bare contig ids.
* Carriers come from island_calls.tsv keyed by island_uid (CS-11); the families table and the calls must agree.
* Every occupied site (`occupied_same_size` or `occupied_other`) is checked against the called islands of the
  reference genome on `ref_contig` that overlap the gap (overlap >= 50% of the shorter of gap and island; a gap
  that wraps the origin covers both contig ends): same family, other family (recorded) or unknown. An insertion
  of the island's size is not taken as carriage. `site_occupants.tsv` lists every row with its `site_state` and
  verdict. New state `occupied_unknown` (an insert without a called island); `occupied_by_other` now needs a
  verified occupant. June (legacy path): all 76 true carriage pairs are `present` (35 before); of 845
  interrupted sites 422 hold the same family, 275 another family and 148 no called island.
* Carriage tests (CS-12): present vs `absent_empty_site` only; occupied, mixed, ambiguous and unassessed genomes are
  excluded and counted per group; labels permuted within strata of the other factors; MH OR with CI; assessability
  (empty or occupied site found) among non-carriers per group with a Fisher p; one row per two-level factor.
* Reference genomes (CS-13): `ref_accession` (contract table). Legacy path: `ref_accession` if present, else
  `<accession>__<contig>` subject ids, else a contig map (`--contig-map`, or `--genome-dir` read from the
  assemblies) that fails on contig ids shared by two assemblies. An unresolvable subject stops the run; rows on
  genomes outside the analysed universe are counted and ignored. Matrix codes: P, A, O (occupied by another
  family), U (occupied, unknown), M, X, `.`.

## crispr_match.py and run_crispr.sh (CS-14..CS-19)

* Keys (CS-14): targets are island_uids; with `--families` (new spelling; `--island-families` still works with a
  deprecation warning) an unmapped target is written to `crispr_unmapped_targets.tsv` and the run fails;
  `family_id` holds only family ids; without families the summary is keyed by `target_island_uid`.
* Match rule (CS-15): differences over the whole spacer (mismatches + gaps + unaligned ends) <= `--max-differences`
  (default 2); gapped alignments rejected unless `--allow-gaps`; coverage = (qend - qstart + 1)/qlen;
  `crispr_sensitivity.tsv` at 0/1/2 differences. `--max-mismatch` is deprecated (warning; used as
  `--max-differences`). No PAM check is made; this is stated in the output docs.
* Counting (CS-16): one row per spacer-island pair (best HSP, `n_hsps` kept); `crispr_targeting_summary.tsv` per
  family and `crispr_targeting_by_island.tsv` per island report distinct spacers, distinct host genomes,
  spacer-island pairs, targeted copies, family size, fraction of copies targeted, and the classes by distinct
  spacers. June fam_00002: 249 distinct spacers from 51 hosts behind 980 hits. Figures plot distinct spacers.
* Arrays (CS-17): `--island-arrays` (minced GFF on the island sequences, produced by run_crispr.sh) removes matches
  inside arrays carried by the islands themselves; they are listed in `crispr_masked_array_hits.tsv`.
* run_crispr.sh (CS-18, CS-19): one directory per genome, spacers read from the exact file minced writes, contract
  genome ids, outputs of an earlier run removed, per-genome status in `crispr_genome_status.tsv`, `spacer_index.tsv`
  maps spacer ids to minced headers; minced, makeblastdb, blastn or crispr_match.py failures exit 1; BLAST is
  `blastn-short -ungapped -max_hsps 1` with `nident`; no island sequences: exit 3. New options `--families`,
  `--genome-list`, `--allow-missing-metadata`, `--max-differences`. minced needs a Java runtime.

## island_phylo.py (CS-27, CS-28, CS-29)

New options: `--genome-table`, `--root as-is|midpoint|outgroup:<tip>`, `--root-state absent|free`,
`--min-carriers`, `--alpha`, `--seed`. Trees are read with dendropy (quoted labels, support values).

* Parsimony (CS-28): unit-cost Sankoff, exact on polytomies; gains + losses always equal the minimum number of
  changes (old Fitch: 1 change but 2 gains on a star tree). Basal polytomies and multifurcations are reported;
  `phylo_info.tsv` records the root used.
* Root state and labels (CS-27): `--root-state absent` (default) puts an island-free ancestor above the root, so a
  family in every genome costs one stem gain; `free` gives the parsimonious root state (zero gains possible).
  Labels: singleton (terminal, strain-specific acquisition); ancestral; single gain, carriers form a clade; single
  gain with losses; multiple gains (candidate horizontal transfer). The gains histogram starts at 0. Output columns
  renamed: `gains`, `losses`, `min_changes` (were `fitch_*`), plus `root_state_mode`, `root_state`, `stem_gain`,
  `min_changes_free_root`.
* Codivergence (CS-29): one-sided Mantel (r > 0) per family with >= `--min-carriers` carriers on genome-level
  island distances from the new `within_family_ani.tsv`; families with a pair lacking ANI are not tested (no
  imputation); `min_attainable_p` = max(1/m!, 1/(perm + 1)); non-significant or underpowered families are
  'inconclusive', never 'horizontal'. ParaFit/PACo are not implemented.
* With `--genome-table`, tips that are not analysed genomes are pruned and island-free genomes count as absences.

## genome_distance.py (CS-30)

The matrix starts as NaN; a pair seen in one direction keeps its value, both directions are averaged (and must
agree within `--max-asymmetry`), and any missing pair stops the run (exit 1) without writing a matrix. Genome ids
follow contract section 2.3 (`norm_acc`), the ids every other table uses (the old GCF regex turned
`GCF_000005845.2_ASM584v2_genomic.fna` into `GCF_000005845.2`). The matrix's first column is named `accession`.
A missing or failing mash is an error (exit 1); fewer than 3 genomes is exit 3.

## Validation

* `tests/stats/`: one module per script. Each behavioural test that demonstrates a defect runs twice: on the fixed
  script and, as a strict xfail, on the commit-7e09a8f script (`[baseline]`), which must fail it.
* Real tools where available: skani (clustering, recall), minced + BLAST (run_crispr.sh end to end), mash.
* R: partial db-RDA tests and variance partitioning against vegan 2.7.5 (`tests/stats/r/make_rda_reference.R`).
* June regression: `tests/stats/make_june_evidence.py` writes `tests/stats/evidence/june_regression.txt`: per finding,
  the value in the June run's own tables (scripts of commit 7e09a8f on the bundled families) next to the value from
  the fixed scripts on contract-format June inputs (safe island ids, contract genome table, provisional corrected
  families, the legacy re-BLAST table through `--legacy-status`), with the pipeline commit that produced it.

## Integration addendum: CRISPR spacer hosts keyed by accession (NCBI file names)

Found in the E. coli control run of the merged pipeline (no audit id): `run_crispr.sh` named each genome's spacers
`SP::<genome id>::<k>`, so for an input such as `GCF_000005845.2_ASM584v2.fna` the spacer host was
`GCF_000005845.2_ASM584v2`, while island uids, the genome table and the metadata use the accession `GCF_000005845.2`
(`collect_islands.genome_accession`). `crispr_match.py` then stopped on the metadata join ("2 analysed genome(s) lack
metadata"), and a spacer matching an island of its own genome could not have been counted as `self`.

- `bin/run_crispr.sh`: the genome list carries the accession of `collect_islands.genome_accession` next to the
  genome id; spacer ids, `spacer_index.tsv` and `crispr_genome_status.tsv` use the accession (the column already
  named `accession`), with the genome id in a new last column `genome_id`; two genome ids that give one accession
  stop the run. Genome ids without a GCA_/GCF_ accession (the methanogen ids) are unchanged.
- Test: `test_ncbi_named_genomes_use_their_accession_for_spacers_metadata_and_self_targeting`
  (tests/stats/test_stats_crispr.py); it fails on the previous `run_crispr.sh` with the control run's error.

## Follow-up (2026-10-20): figure-title spacing

`cmp_family_sharing` (`compare_groups.py`) put its figure title (`suptitle`) above two panels with two-line titles without reserving room for it, so the title overlapped both panel titles (CHANGELOG known limitation 'Cosmetic', 2026-10-19). The figure is now created with `layout="constrained"`, which reserves space for the figure title; no other figure, table or value changes. The check is renderer-based: `tools/figprobe.py` (with `MI_FIGPROBE_LAYOUT=1`) and `tools/figure_layout.py` measure the rendered text of every saved figure (figure title against panel titles, axis labels and drawn tick labels; text outside the figure), and `tools/check_figure_layout.py --base 7e7c0d2` runs both scripts on real inputs with the working tree and with 7e7c0d2: the working-tree figures must have no issue, and the 7e7c0d2 versions of `cmp_family_sharing` and `fig_co_03_prevalence` must show theirs (gate leaf-F3:P1). Test: `tests/stats/test_stats_figure_layout.py::test_compare_groups_figures_keep_their_titles_clear`.
