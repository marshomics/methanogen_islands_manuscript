# Extra analyses: fixes (leaf `extra`, contract revision 1)

Scripts: `bin/island_mge_cooccurrence.py`, `bin/island_genome_ecology.py`, `bin/island_phylo_signal.py`,
`bin/island_marker_sensitivity.py` (the `--extra-analyses` block of `run_pipeline.sh`).
Findings: EA-00 to EA-22, 23 records in `resolutions/extra.json`, all `fixed`. Base commit `7e09a8f`.

None of these outputs existed in the June run (the baseline block could not join the locally named genomes), so no
published number changes. What changes is that the four scripts now run on pipeline genome ids, test what they claim
to test, and refuse (exit 3, with a reason) when the data cannot answer the question.

## 1. Changes common to the four scripts

| change | findings |
|---|---|
| `--genome-table results/island_summary_per_genome.tsv` is required (contract 2.2). The analysed universe is the genomes with status `ok` or `no_islands` (`mi_common.io.analysed_genomes`); `failed` and `not_run` genomes are excluded and counted on stderr. Zero-island genomes take part in every analysis. A pre-contract table (statuses `completed` / `MISSING_islesFinal`) is refused with `ERROR: --genome-table ...` (exit 1); regenerate it with the fixed `collect_islands.py`. | EA-07, EA-19 |
| Islands are keyed by `island_uid = accession__island_id` (contract 1), never by `island_id` alone; only marker sensitivity reads island-level tables. Raw TIGER ids from tables written before the `collect_islands.py` fix (28 of the 76 June ids contain `\|`) are refused unless `--legacy-island-ids` converts them with collect_islands' `safe_island_id` rule (same code); the raw id is kept in `tiger_island_id`. | EA-02 |
| Metadata joins are on the pipeline genome id: exact id, then the GTDB `RS_`/`GB_` prefix removed, then GCA/GCF accession with version (GenBank/RefSeq twins match). A key matching two genomes is an error. `meta_id_matches.tsv` records the method per genome. | EA-02, EA-06, EA-12, EA-18 |
| An analysed genome without metadata stops the run (exit 1, listed) unless `--allow-missing-metadata` is given (then it is listed and left out). Fewer than `--min-match-fraction` (default 0.5) matched is an error in all cases. Every join writes `metadata_join_report*.tsv` (accession, in_universe, in_metadata, used), unused metadata rows included. | EA-02, EA-06 |
| `--domain A\|B\|M\|G`, `--design FILE` (the `--compare` table), `--group-cols` (default `species,location`) and `--allow-missing-metadata` are accepted by all four (contract 7). | EA-08, EA-16 |
| Exit codes (contract 6): 0 ok, 1 error, 2 usage, 3 not applicable with a one-line `NOT_APPLICABLE:` reason. Completed and not-applicable runs write `analysis_status.tsv` (status, reason, counts). | EA-03, EA-10, EA-18 |
| Outputs of a previous run, including files under the old names, are deleted at start. Tables are written atomically; figures are written to a temporary file and renamed. | EA-03, EA-15 |
| MGE classes follow the fixed classifier (`virus`, `phage_plasmid`, `ICE`, `IME`, `plasmid`, `plasmid_score_only`, `other`, `unclassified`). **`plasmid_score_only`** (geNomad plasmid score without plasmid replication/hallmark support) is a provisional class of its own in every analysis: tested or modelled like any class, flagged (`provisional` columns, "(provisional)" in figures, `--provisional-classes`), never merged into `plasmid`. `unclassified` is never tested (`--exclude-classes`). In the counts table, `status`, `status_source` and `n_islands` are not classes. A counts table without `n_islands` (written before the MGE fix) is used as given, with a note that its `plasmid` can include score-only calls. | EA-00, EA-12, EA-17, EA-19 |
| Titles and console lines are built from the data and the domain; nothing is concluded unless it was tested. | EA-01, EA-15 |
| `--selftest` remains and checks the fixed behaviour (simulated effects must be detected; the null must hold island counts fixed). | EA-11, EA-13 |

## 2. `island_mge_cooccurrence.py` (EA-12 to EA-17)

**Question.** Do MGE classes share host genomes more or less often than expected when each genome keeps its own
number of islands and population structure is held fixed?

**Method.** Two classes can share a genome only if it has at least two islands. The null therefore keeps every
genome's island count fixed and shuffles the class labels of the islands among genomes (EA-13). Only genomes with
`>= --min-islands` classified islands (default 2) are tested. Labels are shuffled within strata of the design factors
(`--group-cols`, default species x location; EA-16), so a class that is commoner in one species or site is not read as
excluding another. Genome size is no longer used: the island count, through which genome size would act, is held
fixed exactly. For each pair of classes carried by `>= --min-class-genomes` tested genomes (default 3), the output gives
observed, expected, the central 95% null interval, log2((obs + 0.5)/(exp + 0.5)), one- and two-sided permutation P
(`--nperm`, default 9999), and BH q over the pairs (`mi_common.stats.bh`; EA-14). `direction` is `co-occur` or
`exclude` only when q < `--alpha`. Classes below the threshold, or absent, are listed in `class_prevalence.tsv` with
their counts and never enter a pair (EA-17). A pair whose null has no variation gets no P value.

**Removed: the logistic cross-check** (`pairwise_logistic_OR.tsv`, `fig_co_02_logistic_OR`). With a size covariate it
has the EA-13 defect. With island count as the covariate it is still biased: on simulated data with independent
labels it reports exclusion (OR < 0.6, P < 1e-10;
`test_ea13_ea17_logistic_with_island_count_covariate_is_biased`). This is because a genome's islands are a fixed number
of draws, so carrying class A leaves fewer islands for class B. The permutation null has no such bias.

**Outputs.** `class_prevalence.tsv`, `strata.tsv` (genomes and islands per stratum, informative or not),
`genome_inputs.tsv` (per analysed genome: islands, stratum, used or why not), `cooccurrence_observed_expected.tsv`,
`metadata_join_report.tsv`, `analysis_status.tsv`, `fig_co_01_obs_exp_heatmap`, `fig_co_02_obs_vs_null` (observed
against the null interval) and `fig_co_03_prevalence` (by island count and by stratum). `fig_co_03_prevalence` replaces
`fig_co_03_prevalence_by_size`. `--meta` is deprecated: it is accepted and ignored with a warning.
Exit 3: fewer than 3 tested genomes, fewer than 2 testable classes, or no stratum in which labels can be exchanged.

**June data.** The June genome table is used in the form the fixed `collect_islands.py` gives the June run: 73
analysed genomes, 57 `ok` and 16 `no_islands` (the 13 former `MISSING_islesFinal` genomes completed without islands).
`nanopore_metadata_cds.txt` has no row for G0315_i2, so with it as `--design` the run stops (exit 1, G0315_i2 listed)
unless `--allow-missing-metadata` is given. With that option, 72 genomes enter the strata and 14 have at least 2
islands. Those 14 fall in 4 species x location strata, 3 of which hold at least 2 tested genomes. All four
classes are tested, giving 6 pairs. Every pair has observed >= expected and none has q < 0.05; the smallest is
other-virus (6 vs 3.06, two-sided P = 0.035, q = 0.21). With the fixed classifier's June classes (run in a merge
simulation, see section 6), `plasmid` and `phage_plasmid` have no June genome. The tested classes are `virus`,
`other` and `plasmid_score_only` (provisional); none of the 3 pairs has q < 0.05 (virus-other 8 vs 5.21, q = 0.34). With metadata keyed by these ids, the baseline gave every
genome one genome size; its null then never permuted and every pair came out as observed = expected (EA-12). On data
with independent labels, its size-decile null reports spurious exclusion (EA-13).

## 3. `island_genome_ecology.py` (EA-06 to EA-11)

**Question.** Do host genome traits (genome size, GC, coding density, fragmentation, completeness) predict the number of
islands, once species and location are held fixed?

**Universe and model.** Every analysed genome, zero-island genomes included, with `n_islands` from the genome table
(EA-07); per-class responses come from `--counts`. The model is `mi_common.stats.count_glm`: Poisson log-link with
offset log(genome length) and dispersion estimated, switching to negative binomial only when the boundary-corrected
NB-vs-Poisson LR test supports it. Every term gets a drop-one LR test, with BH q over the table. Traits are z-scored,
so rate ratios are per SD; genome size enters beyond the proportional offset.

**Traits** (`trait_sources.tsv`) come from the genome table first (`genome_length_bp`, `n_contigs`/`n_replicons`,
`n50_bp`), then from `--meta` (`--gtdb-meta`) GTDB columns (`gc_percentage`, `coding_density`,
`checkm2_completeness`, ...), then from numeric `--design` columns. Each genome receives its own metadata row (EA-06).

**Species and location** (EA-08). With `--design`, the `--group-cols` enter as categorical covariates. The reference
level is the most frequent one, so a rare level cannot make every contrast degenerate. A factor with more than
max(2, n/5) levels is not used as a fixed effect, and the reason goes in `design_covariates.tsv`. A trait whose multiple
correlation with species (`--taxon-col`) exceeds `--max-taxon-r` (default 0.8) is a species marker in this design. It is
not fitted, and the reason is given in `trait_screen.tsv`, on stderr and in the figure. Without `--design` the run
warns that species and location are not adjusted for.

**Robustness** (EA-10). Zero-variance and unavailable traits are dropped with a warning. A failed fit is reported in
`count_glm_fits.tsv`; the descriptive outputs are written first and the script then exits 1. If no trait can be
estimated, the exit is 3.

**Spearman correlations** (EA-09) are descriptive and marginal (not adjusted), BH-adjusted over the table. A ratio
response is never correlated with its own denominator; islands per Mb is no longer a response.

**Per-class models.** One count model per class with enough carriers and non-carriers (`--min-class-genomes`, default
5); `count_glm_fits.tsv` flags provisional classes (`plasmid_score_only`) in its `provisional` column.

**Self-test** (EA-11). A detectable effect is simulated (no clipping) and the self-test asserts that the 95% CIs for
genome size and contig count exclude 1.

**Outputs.** `per_genome_traits.tsv`, `trait_sources.tsv`, `trait_screen.tsv`, `design_covariates.tsv`,
`spearman_correlations.tsv`, `count_glm_fits.tsv`, `count_glm_coefficients.tsv`, `count_glm_lr_tests.tsv` (these three
replace `nb_glm_*.tsv`), `metadata_join_report.tsv`, `metadata_join_report_meta.tsv`, `meta_id_matches.tsv`,
`analysis_status.tsv`. Figures: `fig_ge_01_islands_vs_genomesize`, `fig_ge_02_islands_vs_composition` (was
`fig_ge_02_load_vs_GC_coding`), `fig_ge_03_count_glm` (trait rate ratios with CIs; was `fig_ge_03_nb_coefficients`),
`fig_ge_04_fragmentation` (was `fig_ge_04_assembly_confound`).

**June data** (genome table + design with `--allow-missing-metadata`, no GTDB metadata for these local genomes): 73
analysed genomes, 16 without islands. Genome size (R = 0.90) and GC (R = 0.96 with species) are species markers in
this design and are not fitted. Coding density and completeness are not available. Contig count is fitted; the
legacy June table has no replicon count for the 13 former `MISSING_islesFinal` genomes, so the model uses 60 genomes
and counts 13 as excluded for missing values (the regenerated table carries `n_contigs` for every genome). Poisson
model (Pearson dispersion 0.41, NB-vs-Poisson P = 1), contig count LR P = 0.68. Per class, plasmid carriage differs
by species (LR P = 0.0014, q = 0.020); no other term has q < 0.05. The baseline gave all 57 genomes G0010_i1's genome size and GC (EA-06), modelled
carriers only (EA-07), and crashed on a constant predictor (EA-10).

## 4. `island_phylo_signal.py` (EA-18 to EA-22)

**Question.** Is carrying integrated elements a property of host lineages?

**Traits and statistics.** All analysed genomes are included, zeros among them (EA-19).
- Binary traits: carries any island; carries each class (classes with `>= --min-carriers` carriers and non-carriers,
  default 3). The statistic is Fritz & Purvis' D, following the `caper::phylo.d` algorithm. P_random is the share of
  trait permutations with a sum of sister-clade differences <= the observed one (H0: D = 1). P_brownian, which is
  descriptive, is the share of Brownian-threshold simulations with a sum >= the observed one.
- Count trait: islands per genome, log1p-transformed. Blomberg's K is tested by permutation; Pagel's lambda by an LR
  test against the 50:50 mixture of chi2(0) and chi2(1), because lambda = 0 is on the boundary (EA-22). Both are
  Brownian statistics, used as an approximation for counts.
- BH q is computed over all rows of `phylo_signal_stats.tsv` (long format: trait, statistic, estimate, P, q, n, notes,
  `provisional`). `carries_plasmid_score_only` is flagged as provisional in the table and the figure.

**Tips** (EA-18) are matched to genome ids exactly, then with the GTDB prefix removed, then by GCA/GCF accession; the
result is in `tip_match_report.tsv`. Matching fewer than `--min-tip-match` (default 0.8) of the analysed genomes is an
error naming them. Fewer than `--min-tips` (default 10) matched gives exit 3. The tree is pruned to the matched genomes
before any matrix is built (EA-21); covariances are measured from the root of the pruned tree, as `ape::vcv` does after
`drop.tip`. Above `--max-tips` (default 5000), K and lambda are skipped with a message, while D is computed on the tree
directly.

**Zero-length branches** (EA-20). For K and lambda, genomes within `--collapse-tol` x tree height of each other
(default 1e-6) are merged into one tip carrying their mean trait. No ridge is added. The condition number of the
covariance matrix is reported (warning above 1e10), and K is always reported together with lambda. D uses the full
pruned tree, with zero-length branches handled as the limit of caper's weights.

**Options.** `--meta` is deprecated (accepted, ignored with a warning; it was never read). `--design` and
`--allow-missing-metadata` are accepted for interface compatibility and not used. Outputs: `phylo_signal_stats.tsv`,
`per_tip_traits.tsv` (was `per_tip_load.tsv`), `tip_match_report.tsv`, `analysis_status.tsv`,
`fig_ps_01_signal_by_trait` (was `fig_ps_01_signal_by_class`).

**June data.** There is no host tree in the June bundle. On a 73-tip tree labelled with the June ids, all 73 analysed
genomes match (16 without islands), against 0 for the baseline, which then wrote an empty table with exit 0.

## 5. `island_marker_sensitivity.py` (EA-00 to EA-05)

**Question.** Are plasmid Rep/Par, plasmid-hallmark and relaxase (MOB) markers detected less often on plasmid-like
islands of hosts far from the clades the marker sets were built from?

**Reference set** (EA-00). The pipeline calls an island `plasmid` either because a plasmid module was found (R3) or,
without one, because geNomad's plasmid score is high (R6). The share of plasmid calls carrying a marker is therefore the
R3 share of the calls, not a detection rate. The reference set is now defined without the markers: every analysed
island with geNomad plasmid score >= `--score-threshold` (default 0.7), whatever its class. The detection rate is the
share of reference islands with a marker. The primary outcome is Rep/Par from the island annotation; Rep/Par/hallmark and
relaxase are secondary. geNomad hallmarks also feed geNomad's score, so the hallmark outcome is not independent of
the reference definition. `plasmid_call_composition.tsv` reports how the classifier's calls split by class, decision
rule and marker status, labelled as classifier composition. `plasmid` and `plasmid_score_only` are on separate rows
(`class_note`). In a legacy table, the score-only R6 `plasmid` calls are named as what the fixed classifier calls
`plasmid_score_only`, on stderr and in `class_note`. Score-only islands enter the reference set through their score,
not their class; no class is merged into another. `fig_ms_04` compares geNomad scores of all analysed islands with and
without markers; the fixed claim in its title is gone.

**Source clades** (EA-03) are set with `--source-clades` (GTDB rank tokens). For `--domain A` the default is
`c__Halobacteria,o__Sulfolobales`. Its rationale: the archaeal replicon and mobilisation genes behind current marker
sets come mainly from haloarchaeal plasmids (e.g. pNRC100, pHV) and Sulfolobales plasmids (pRN family, conjugative
pNOB8/pKEF). There is no default for B, M or G: without `--source-clades` the run exits 3. Host taxonomy comes from
`--meta` (`--meta-key`, `--taxonomy-col`, default `gtdb_taxonomy` then `classification`).

**Contrasts.** Each is reported with n islands, n genomes and n host clusters (EA-01, EA-04).
- A, source-clade vs other hosts: the detection-rate difference with a genome-cluster bootstrap CI (`--nboot`, default
  2000) and a permutation P with labels permuted among genomes, so that all islands of a genome move together
  (`--nperm`, default 9999). It needs `>= --min-genomes-per-group` genomes per group (default 3).
- B, divergence: host GC is no longer used as a proxy. Divergence is the patristic distance from each host to the
  nearest source-clade tip in `--tree`, a tree containing the hosts and source-clade genomes (e.g. a GTDB-Tk or GTDB
  tree). The model is an island-level logistic regression on divergence and log10 island length, with cluster-robust
  standard errors (cluster = GTDB species, else the first design column, else the genome) and a t reference with G - 1
  df. It needs `>= --min-clusters` clusters (default 10). Islands whose host has no taxonomy are left out even when
  the host is on the tree (`excluded_unmapped_host`). Islands whose host is not on the tree, or that have no length,
  are left out and counted (`excluded_not_on_tree_or_no_length`).

**Unmapped hosts** (EA-02) are never counted as "other". They are reported as `unmapped` in every table, and zero
coverage is a clear error (exit 1), not an AttributeError. `detection_by_phylum.tsv` and `fig_ms_01` group by phylum x
source status, so a mixed phylum such as Halobacteriota is split, not labelled by its first row (EA-05). The hard-coded
console FINDING is removed (EA-01). Figure titles give estimates, CIs and P, or the reason a contrast was not tested.

**Outputs.** `reference_islands.tsv` (new: every analysed island with `island_uid`, its score, markers and
`in_reference_set`; `tiger_island_id` with `--legacy-island-ids`),
`plasmid_call_composition.tsv` (new), `detection_by_phylum.tsv`,
`detection_source_vs_divergent.tsv`, `logistic_fit.tsv` (now the divergence model), `genomad_score_by_gene_detection.tsv`,
`metadata_join_report_meta.tsv`, `meta_id_matches.tsv`, `analysis_status.tsv`, `fig_ms_01_detection_by_phylum`,
`fig_ms_02_detection_vs_divergence` (replaces `fig_ms_02_detection_vs_hostGC`), `fig_ms_03_source_vs_divergent` and
`fig_ms_04_genomad_score_vs_gene`. When the contrasts are not testable, the descriptive tables and figures are still
written before the exit 3.

**June data** (the June classification table predates the `collect_islands.py` fix, so it needs
`--legacy-island-ids`; its 28 raw ids are converted, e.g. `NoNick.56.HYP|DUF11` -> `NoNick.56.HYP_DUF11`). The
reference set is 23 islands in 23 genomes, all R6 calls. Rep/Par was detected on 0 of 23 (island-level
Wilson 95% CI 0-14.3%). There is no source-clade host (all hosts are c__Methanobacteria) and no tree containing source
clades, so neither contrast is testable: exit 3, `NOT_APPLICABLE`. The fixed classifier's June table needs no legacy
option and gives the same 23 reference islands, all `plasmid_score_only` (it finds no Rep/Par gene on any June
island). The baseline's rate was the R3 share of plasmid calls (EA-00), and it printed the same FINDING for any data
(EA-01).

## 6. Validation

- **Tests.** `tests/extra/` contains 104 tests, plus one GTDB test marked `morty`; all pass with `tests/common/`, except
  that `test_ea02_safe_island_id_is_collect_islands_rule` is skipped until the Aggregation fix is merged (it runs and
  passes in the merge simulation below). With the four baseline scripts copied into `bin/`, 91 of the 104 fail, and
  every finding has at least one cited test that fails. The 13 that still pass are the 12 `*_baseline_*` tests, which
  run `tests/extra/baseline_scripts/` and assert the audit's symptom, and one method test of the rejected logistic
  alternative.
- **R references.** `tests/extra/fixtures/r_reference/` was generated by `tests/extra/r/make_reference.R` (ape 5.8.1,
  phytools 2.5.2, caper 1.0.4, sandwich). The tests compare:

  | quantity | R reference | asserted agreement |
  |---|---|---|
  | Blomberg's K | `phytools::phylosig` | within 1e-9 |
  | Pagel's lambda | `phytools::phylosig` | lambda within 1e-3, log-likelihood at lambda = 0 within 1e-8 |
  | mixture P | `phylosig`'s chi2(1) P | twice the mixture P equals it within 1e-6 |
  | D observed sums | `caper` | within 1e-8 |
  | pruned covariance | `ape::vcv` after `drop.tip` | within 1e-12 |
  | cluster-robust logit | `sandwich::vcovCL(type = "HC1")` | coefficients within 1e-6, SEs within 1e-5 relative |

  The trees include polytomies.
- **Merge simulation with the returned Aggregation and MGE bundles.** Both branches merge into `leaf/extra` without
  conflicts. The fixed MGE classifier, run on the June fixture in the merged tree, writes a counts table (73 genomes,
  `status`, eight classes, `n_islands`) and a classification table with `island_uid` and every marker column; all four
  extra analyses read them, and co-occurrence reproduces exactly the numbers of the fixture-based test. The
  `tests/extra` and `tests/common` suites pass in the merged tree, including the direct `safe_island_id` comparison
  with `collect_islands.py`.
- **Post-merge formats in the tests.** `tests/extra/test_mge_interface.py` runs all four scripts on June tables in the
  post-merge formats, built from the MGE leaf's June reclassification (`tests/extra/fixtures/README.md`). It also runs
  them on the legacy tables through the explicit legacy paths.
- **Simulations.** The tests simulate:
  - independent labels, where co-occurrence must report no exclusion;
  - clade-structured binary traits, where D must be near 0, against random traits, where D must be near 1;
  - a Brownian count, which must show signal;
  - detectable trait effects in the count model;
  - a mixed phylum given in both row orders.
- **Realistic GTDB check** (`tests/extra/evidence/gtdb_ar53_realistic.txt`, generator `tests/extra/gtdb_realistic.py`;
  the same check is `tests/extra/test_gtdb_realistic.py`, marked `morty`):
  - Inputs: the real GTDB ar53 metadata (22,343 rows, CRLF) and tree (10,122 tips), with synthetic islands on 300 real
    species representatives (90 from the source clades).
  - Ids: two thirds of the genomes use the GTDB accession without its prefix, one third the twin assembly accession,
    so both fallback match levels are exercised.
  - Results: all four scripts exit 0. All 300 genomes are matched to tips (200 by prefix, 100 by twin accession), and
    the phylogenetic-signal step runs in under 5 s. The simulated decline of detection with divergence is recovered:
    source vs other hosts 86.3% vs 32.3%, difference 0.54 [0.40, 0.67], genome permutation P = 0.001; OR 0.25 per SD
    of divergence [0.14, 0.44], cluster-robust P = 4.7e-6, from 113 islands, 89 genomes and 89 GTDB species.
  - These are synthetic islands on real hosts: the check validates joins, scale and recovery of a known effect. It is
    not a biological result.

## 7. Driver integration (requests to Calling; `run_pipeline.sh` is not owned here)

1. Pass `--genome-table results/island_summary_per_genome.tsv` and `--domain` to all four scripts. Pass
   `--design <--compare table>`, `--group-cols` and `--allow-missing-metadata` when given.
2. Pass `--gtdb-meta FILE` as `--meta FILE` to `island_marker_sensitivity.py` and `island_genome_ecology.py` only. Stop
   passing `--meta` to `island_mge_cooccurrence.py` and `island_phylo_signal.py` (deprecated, ignored). GTDB metadata
   is no longer a precondition for ecology, co-occurrence or phylogenetic signal.
3. Run `island_phylo_signal.py` only with `--phylo TREE`. Do not pass the host-only `--phylo` tree to
   `island_marker_sensitivity.py --tree`: it contains no source-clade tips. Pass a tree that contains them (GTDB-Tk or
   GTDB) when the user provides one.
4. Record exit 3 as `NOT_APPLICABLE` in `logs/steps.tsv` (reason = the `NOT_APPLICABLE:` line), not `FAILED`, and drop
   the `|| true` (contract 6). For the June data, marker sensitivity is expected to give 3.
5. Never pass `--legacy-island-ids` from the driver: its tables come from the fixed `collect_islands.py` and MGE
   classifier. The option exists for tables written before those fixes.
6. June design: `nanopore_metadata_cds.txt` has no row for G0315_i2 (`no_islands` after regeneration). Add the row,
   or run with `--allow-missing-metadata`; otherwise the extra analyses that join the design stop with exit 1 and
   name it.
7. Families: contract 7 passes `--families` to none of the extra analyses, and none of them reads
   `island_families.tsv` or `within_family_ani.tsv`. A later family-collapsed co-occurrence would have to read those
   tables by `island_uid`.

## 8. Limitations and residual risk

- **Counts models.** No GLMM or phylogenetic GLMM is available in the pinned environment. Species and location enter
  as fixed effects; a singleton level absorbs its genome. Phylogenetic signal in island counts is measured with
  Brownian K and lambda on log1p counts, an approximation.
- **Power on June.** In the two-species June design, genome size and GC cannot be separated from species (by design of
  the screen), and only 14 genomes are informative for co-occurrence.
- **Co-occurrence and descent.** Co-occurrence does not collapse homologous islands into families: `--families` is not
  passed to these scripts by contract 7. Species x location strata reduce, but do not remove, co-occurrence by shared
  descent. A tree-structured null is not implemented.
- **Reference set definition.** The reference set depends on geNomad's calibration. The Rep/Par outcome depends on the
  MGE classifier's annotation columns, so MC-00 (Rad3 is not Rep) matters.
- **Provisional class.** Results for `plasmid_score_only` are flagged, not withheld; it is a geNomad-score-only call
  without plasmid marker support. To drop it from the class analyses, pass it in `--exclude-classes`.
- **Legacy island ids.** `safe_island_id` is a copy of the `collect_islands.py` rule. After the merge,
  `test_ea02_safe_island_id_is_collect_islands_rule` compares the two on edge cases and on all 76 June ids (verified
  against the returned Aggregation bundle); before the merge it is skipped. Moving the rule into `mi_common.keys` is
  requested from Foundation.
- **June legacy fixture.** The June tests convert the legacy genome table as the fixed `collect_islands.py` does (57
  `ok`, 16 `no_islands`). Values that the legacy table lacks for the 13 former `MISSING_islesFinal` genomes (genome
  length, replicon count) stay missing; the regenerated table will have them.
- **Duplicated helpers.** The join, tree and class-column helpers are identical copies in the scripts, kept identical
  by `tests/extra/test_shared_helpers.py`, pending a move into `mi_common` (request to Foundation).
- **Where the GTDB evidence ran.** The realistic evidence was generated locally on byte copies of the morty GTDB files
  (checksums in the evidence file). The `morty`-marked test repeats the same check on morty.

## 9. Follow-up (2026-10-20): figure-title spacing

`fig_co_03_prevalence` (`island_mge_cooccurrence.py`) put its figure title within a point of the left panel's title (no room was reserved; CHANGELOG known limitation 'Cosmetic', 2026-10-19). The figure is now created with `layout="constrained"`; no other figure, table or value changes. The check is renderer-based: `tools/figprobe.py` (with `MI_FIGPROBE_LAYOUT=1`) and `tools/figure_layout.py` measure the rendered text of every saved figure (figure title against panel titles, axis labels and drawn tick labels; text outside the figure), and `tools/check_figure_layout.py --base 7e7c0d2` runs both scripts on real inputs with the working tree and with 7e7c0d2: the working-tree figures must have no issue, and the 7e7c0d2 versions of `cmp_family_sharing` and `fig_co_03_prevalence` must show theirs (gate leaf-F3:P1). Test: `tests/extra/test_extra_figure_layout.py::test_cooccurrence_figures_keep_their_titles_clear`.
