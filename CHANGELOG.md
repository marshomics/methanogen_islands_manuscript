# Changelog

## 2026-11-13 — Patch 24 (driver): `--use-called-genomes`

- **Problem.** Every change of TIGER's code changes the TIGER manifest digest in each genome's `params.tsv`, so a
  restart recomputes all genomes, also when the change was measured to alter few of them (patches 19, 20 and 23: 597 of
  the 21,233 genomes of the GTDB r232 archaea run, whose calling took 6,726 CPU-hours by SGE accounting). The driver could not run the
  steps after calling on a `per_genome/` directory without comparing every genome with the current parameters.
- **Change.** `run_pipeline.sh --use-called-genomes` takes `OUTDIR/per_genome` as it is: `refdb` is `SKIPPED`, the
  calling step is recorded from the done markers (a genome without outcome `ok` or `no_islands` is listed in
  `logs/failed.list` and fails the step), `bin/run_one_genome.sh` is not run, and collect and the later steps run as
  usual. The option does not check that the calls belong to the current pipeline version; that evidence is the
  caller's (`tools/resolve3_effect/`, `tools/islander_effect/`). Without the option nothing changes; TIGER's code, its
  manifest and `params.tsv` are unchanged by this patch.
- **Tests.** `test_use_called_genomes_runs_the_downstream_steps_without_calling` (no genome called again with a
  changed parameter, `params.tsv` untouched, unfinished genome reported; fails on d16eb48, where the option is unknown).

## 2026-11-13 — TIGER patch 23: Islander reports no tandem span without an integrase

- **Problem.** island_finder.pl's `TandemTile()` cuts the candidate islands that end in fragments of one tRNA gene (a
  tandem array) into segments and scores every split into a proximal and a distal part. A part without an integrase
  gene should rule the split out, but the test (`not $ints2`) is applied to the hash reference that `IntsWithin()`
  returns, which is always true. Such a part was scored and could be reported as an island of its own: 25 of the 7,283
  Islander islands of the GTDB r232 archaea run, in 24 genomes, hold no integrase gene, and GCA_963809035.1 reached
  the division by zero of patch 19 this way.
- **Change.** The test looks at the hash itself (`not %$ints2`). A split with an integrase-less part is not
  considered; the span stays with the next segment that has an integrase gene, or is left out when none follows.
  Patch 19's guard stays for a span whose genes all lack a Pfam call. island_finder2.pl has the same line; the
  pipeline does not run it and it is unchanged. setup.sh recognises the tree of 5c04581 to 06a51ee as `release4`
  (upstream + patches 01-21) and applies patch 23; `tools/tiger_manifest.py` writes the `release4_blob` column.
- **Effect on finished runs.** The TIGER manifest changes, so `params.tsv` changes and a restart recomputes every
  genome. Measured on the GTDB r232 archaea run without touching it (`tools/islander_effect/`): of 2,395,606 contigs,
  3,064 have two or more island candidates (the others have no array to cut) and were run with the run's
  island_finder.pl, which reproduced the delivered result in all 3,063 contigs that have one, and with the patched
  script. The result changes on 26 contigs in 26 genomes: the 24 genomes with such islands, GCA_963809035.1 and one
  genome in which only per-contig serial numbers change, which islander.gff does not keep. Islander islands without
  an integrase gene go from 25 to 0 (23 are no longer reported, 2 are now part of a longer island). In the 24
  genomes resolve3.pl's result changes too (patched resolve3.pl, the run's islander.gff against the new one): 7
  `Inferred` islands that spanned a whole
  array are replaced by the array's Islander islands, 4 islands change one end by 1 bp, 26 keep their coordinates
  with other attributes, and 21 islands are new in all. All 11 replaced islands and 25 of the 26 others are final
  islands of the run (island_calls.tsv). Tables: tests/calling/evidence/patch23_genomes.tsv,
  patch23_islander_islands.tsv, patch23_resolve3_islands.tsv and patch23_reruns.tsv.
  End-to-end reruns of the 26 genomes and of 6 unaffected genomes with tandem arrays all finished. GCA_963809035.1
  gets 4 islands and no rerun genome has an Islander island without an integrase gene. The 6 controls and the
  genome with changed serial numbers reproduce the delivered islesFinal.gff (apart from the absolute path in the
  `db=` attribute). In the 24 genomes islesFinal.gff changes as the comparison predicts: 16 have other islands, 8 the
  same islands with other attributes; 4 of the 24 also show an end change from patch 20. Typing results and the
  MGE classification of the run were not recomputed.
- **Tests.** `test_island_finder_reports_no_tandem_span_without_an_integrase` (synthetic tandem array; fails on
  06a51ee, where the third segment is reported without an integrase).
  `test_island_finder_scores_spans_without_pfam_annotated_genes` (patch 19) now uses a candidate whose genes, the
  integrase included, have no Pfam call; it still fails on 3bb3b5e. The patch-series and setup tests cover `release4`.

## 2026-11-13 — Patch 22 (runner): GNU parallel's files stay out of the home directory

- **Problem.** prokka, which TIGER's tater.pl runs in the islander, tiger and typing steps, calls GNU parallel, and GNU
  parallel keeps per-host files (`tmp/sshlogin/<host>/linelen`, `setpgrp_func`) under `$HOME/.parallel` unless
  `PARALLEL_HOME` is set. The pipeline never set it, so a run wrote outside its output directory, into a home directory
  that on morty was at its file-count quota during the GTDB r232 archaea run (a file under `~/.parallel` changed
  during that run).
- **Change.** bin/run_one_genome.sh exports `PARALLEL_HOME` as a temporary directory of the genome under the output
  base (`per_genome/.parallel.XXXXXX`), removed on exit like the staging directory; bin/finish_resolve_typing.sh does
  the same for its run. A `PARALLEL_HOME` set by the caller is passed on and left in place. Results, `params.tsv` and
  TIGER's code are unchanged by this patch.
- **Tests.** `test_gnu_parallel_files_stay_out_of_home` (stub option `STUB_ENV_ISDIR`; fails with the runner of
  3bb3b5e). On morty, the 22 validation genomes (1-slot SGE jobs, `PARALLEL_HOME` unset) wrote GNU parallel's files
  to `per_genome/.parallel.*` and none to `~/.parallel`.

## 2026-11-13 — TIGER patches 19-21: Islander division by zero; resolve3.pl piece order and island IDs

- **Problem (19).** island_finder.pl's `Foreign()` divides by the number of Pfam-annotated genes of the span it
  scores. `TandemTile()` also scores spans between the ends of tandem candidates of one tRNA gene (its test for a span
  without an integrase, `not $ints2`, is applied to a hash reference and never skips one); a span whose genes all lack
  a Pfam call stopped island_finder.pl with `Illegal division by zero`, and islander.pl failed the genome:
  GCA_963809035.1, the one genome of 21,233 that never finished in the GTDB r232 archaea run.
- **Problem (20).** resolve3.pl's `Tiger()` ordered the two coordinates of each piece of a TIGER call with
  `sort {$a <=> $b} ($2, $3)`, applied to the regex captures themselves; Perl compared a number it had cached for `$3`
  at the previous piece. The second piece of a cross-contig call could keep start > end and then matched no span.
  This was the cause of the islands without a sequence name (patch 17: 4 genomes), and it was much wider: in 575 of
  the run's 21,232 genomes resolve3.pl's output differs once the order is right.
- **Problem (21).** resolve3.pl rebuilds the ID of a cross-contig island after its uniqueness bookkeeping, which is
  how two islands got one ID (patch 16: 10 genomes).
- **Change.** Patch 19: a sum with nothing to average stays 0, as in resolve3.pl's own `Foreign()`; spans with a
  Pfam-annotated gene are computed as before. Patch 20: `Tiger()` sorts copies of the captures. Patch 21: `Write()`
  renames repeated IDs before printing, with the rule of bin/dedup_island_ids.py, and logs each rename. The runner's
  patch 16 and 17 steps stay as checks. setup.sh recognises the tree of 979de01 to 3bb3b5e as `release3` (upstream +
  patches 01-15) and applies 19-21; `tools/tiger_manifest.py` writes the `release3_blob` column and accepts gaps in
  the patch numbers (16-18 are pipeline patches outside TIGER).
- **Effect on finished runs.** The TIGER manifest changes, so `params.tsv` changes and a restart recomputes every
  genome. Measured on the GTDB r232 archaea run without touching it (`tools/resolve3_effect/`: the run's own
  resolve3.pl and the patched one on copies of each genome's inputs; the run's resolve3.pl reproduced the delivered
  output in all 21,232 genomes): 20,657 genomes are byte-identical; in 575, 583 islands get other coordinates (544
  differ only in the end of the second piece; median 13 bp, 68 by more than 1 kb, largest 188,765 bp; 550 of the 583
  now carry exactly the coordinates of a TIGER call, 7 did before; 140 change from `Inferred` to `TIGER`; 106 change
  their ID, which contains the length), 13 islands are new, 3 are no longer reported and 36 keep their coordinates
  with other attributes changed. Of the run's 11,425 final islands (island_calls.tsv), 464 in 433 genomes are among
  the 583 (194 change by at most 10 bp, 109 by 11-100 bp, 100 by 101-1,000 bp, 61 by more than 1 kb), 2 are among
  the 3 no longer reported and 28 among the 36 with other attributes changed: 494 final islands in 455 genomes in
  all. Typing and the MGE classification of the affected genomes were not rerun for the whole run. With the patched resolve3.pl no genome has a row without a sequence name or a repeated ID. Tables:
  tests/calling/evidence/patch20_resolve3_genomes.tsv, patch20_resolve3_islands.tsv,
  patch20_resolve3_coord_changes.tsv and patch20_final_islands_affected.tsv.
  Full reruns of 22 genomes with the patched pipeline (1-slot SGE jobs on 8 nodes): GCA_963809035.1 now finishes
  (4 islands); the 10 genomes of patch 16, the 4 of patch 17 and 7 controls finish without a resolve3.raw.gff,
  resolve3_dropped.tsv or resolve3_renamed.tsv; islesFinal.gff equals the delivered file in 17 of these 21 (apart from
  the absolute path in the `db=` attribute) and differs as the comparison predicts in GCA_028329965.1,
  GCA_030607735.1 and GCA_964464395.1 (one more TIGER island each) and GCA_045808185.1.
- **Not changed.** tiger.pl sorts captures the same way in six places but applies no numeric operator to them first;
  200,000 randomised replays gave no wrong order. `TandemTile()`'s `not $ints2` test is left as upstream wrote it
  (changing it would change which tandem spans Islander reports in every genome). resolve3.pl gives another result
  when it is run a second time in a directory that still holds the `prevScores.gff` of the first run (625 of 21,232
  genomes with the patched script; the unpatched script did the same in 40 of 40 sampled genomes); the runner always
  starts a genome in an empty directory, so the pipeline is not affected.
- **Tests.** `test_island_finder_scores_spans_without_pfam_annotated_genes` (synthetic tandem array),
  `test_resolve3_orders_cross_contig_pieces_by_their_own_coordinates` and `test_resolve3_gives_every_island_its_own_id`
  (fixtures cut from GCA_030607735.1 and GCA_022865455.1 with tests/calling/fixtures/make_resolve3_fixture.py); all
  three fail on 3bb3b5e. The patch-series and setup tests cover the `release3` state.

## 2026-11-09 — Patch 18 (MGE stage): replication-arCOG figures at full scale

- **Problem.** bin/island_replication_arcogs.py draws figure 3 (`repl_03_island_carriage`) with one 0.4-inch row per
  island carrying a replication protein. In the GTDB r232 archaea run (11,425 islands, ~3,480 with hits) this needed a
  417,600-px PNG; matplotlib refused it (`Image size ... must be less than 2^16`), the pre-classification search exited
  1 after writing all its tables, and the driver classified every island without the replication-arCOG evidence
  (`replication-arCOG search not run`). `--no-plots` covers only plot_islands.py.
- **Change.** Figure 3 draws at most 150 islands, those with the most distinct replication subsystems (ties: MGE class
  order, then island_uid), and its title says so ("top N of M"); all islands stay in replication_arcog_islands.tsv. Any
  figure whose PNG would exceed 60,000 px per side is saved at a lower resolution instead of failing. Tables, statistics
  and classification inputs are unchanged; TIGER's code, its manifest and `params.tsv` are unchanged.
- **Tests.** tests/defense/test_replication_figures.py (a 4,000-island figure, the island selection, an unchanged small
  figure, the PNG resolution guard); all but the small-figure test fail at 1f62679.

## 2026-11-08 — Patch 17 (runner): island rows without a sequence name after resolve3.pl

- **Problem.** resolve3.pl can write an island without a sequence name (empty first column, `coord=/R-L`): here an
  `Inferred` island of 1,750 bp cut from a tandem array. gff2fa.pl cannot extract it (`collectSeq.pl -e ''`), so
  typing.pl found no phage/ICE result and stopped the genome (patch 10), which also lost the genome's other, typable
  island. Found in the GTDB r232 archaea run at 979de01: GCA_030607735.1, 1 of the first 11,200 genomes.
- **Change.** bin/run_one_genome.sh runs the new bin/drop_unplaced_islands.py before bin/dedup_island_ids.py. Only when
  such rows exist, they are removed before typing and listed in resolve3_dropped.tsv; resolve3.raw.gff keeps
  resolve3.pl's output (dedup_island_ids.py no longer overwrites it). A genome without such rows runs exactly as
  before; TIGER's code, its manifest and `params.tsv` are unchanged, so finished genomes are reused by a restart.
- **Tests.** tests/calling/test_calling_dropped.py (the GCA_030607735.1 rows, untouched input, both pre-typing steps
  acting) and a runner test (stub option `STUB_RESOLVE_UNPLACED`).

## 2026-11-07 — Patch 16 (runner): repeated island IDs after resolve3.pl

- **Problem.** resolve3.pl rebuilds each island ID from TIGER's short name (`brief`), so two non-overlapping TIGER
  calls that TIGER named `N.20.T` and `N.20.T.2` (here a single-contig and a cross-contig island at the same target
  gene) both left resolve3.pl as `N.20.T`. typing.pl gave them one Isles/ name (gff2fa.pl writes only the first
  sequence of a cross-contig name), renamed the second `N.20.T.2`, found no phage/ICE result for it and stopped the
  genome (patch 10); before patch 10 the two islands would have shared one result. Found in the GTDB r232 archaea run
  at 979de01: GCA_003151535.1, 1 of the first 1,139 genomes (13 had `.N`-suffixed TIGER calls; in the other 12,
  resolve3.pl kept only one call of each name).
- **Change.** bin/run_one_genome.sh runs the new bin/dedup_island_ids.py between resolve3.pl and typing.pl. Only when an
  ID occurs more than once, every occurrence but one is renamed: to the ID of its TIGER call (same `coord`) when that
  call is unique and its ID unused, else to `ID.K` with the smallest unused K >= 2; the occurrence whose TIGER call
  carries the ID keeps it. resolve3.raw.gff keeps resolve3.pl's output and resolve3_renamed.tsv lists the renames. A
  genome without repeated IDs runs exactly as before; TIGER's code, its manifest and `params.tsv` are unchanged, so
  finished genomes are reused by a restart.
- **Tests.** tests/calling/test_calling_dedup.py (the GCA_003151535.1 rows, untouched input without repeats, suffix
  fallback, keeper choice, malformed input) and two runner tests (stub options `STUB_TIGER_SUFFIX_IDS`,
  `STUB_RESOLVE_STRIP_SUFFIX`).

## 2026-11-07 — TIGER patch 15: island names whose target gene starts with "x"

- **Problem.** phage.pl and ice.pl name each island after its Isles/ directory and strip the cross-contig suffix
  with the unanchored `s/\.x//`, which removes the first `.x` anywhere in the name. An island whose target gene
  starts with `x` (`xad`, `xseA`, `xerC`, ...) was reported as `N.182ad.x` instead of `N.182.xad` (single-contig
  `N.7.xerC` as `N.7erC`), so typing.pl (patch 10) found no phage/ICE result and the genome failed; upstream typed
  such an island without its phage and ICE results. Found in the GTDB r232 archaea run: GCA_000337455.1 and
  GCA_001261915.1, 2 of the first 1,373 genomes called at 7b9737f.
- **Change.** Patch 15 anchors the substitution (`s/\.x$//`), as makejobs.pl already does. Island names without an
  inner `.x` are unchanged. setup.sh recognises the 7b9737f tree as `release2` (upstream + patches 01-14) and applies
  patch 15; `tools/tiger_manifest.py` writes the `release2_blob` column.
- **Tests.** `test_phage_and_ice_strip_only_the_trailing_cross_suffix` (fails on 7b9737f, passes now); the patch-series
  and setup tests cover the `release2` state.

## 2026-10-21 — MGE categories with evidence tiers; archaeal replication screen

Every classified island now also gets a mechanism-defined MGE category with an ordinal evidence tier, for bacterial
and archaeal input. Two searches feed it for archaeal input only. The legacy class (`mge_class`, `mge_confidence`,
`decision_rule`) is unchanged: byte-identical on the June fixture and, island by island, in the three final
integration runs (pipeline commit 9793a8f). Every other difference of those runs from the 4bf6ac4 runs is attributed in
`docs/reports/tier_effects.md` (593 files compared, none unattributed): the new columns, steps and files, the harvested
CONJScan hits, the proteome-lookup fix below, and the row order or floating-point rounding of three external-tool
outputs (skani, CheckV, geNomad's mmseqs2 search). Gate ledgers: `.unlazy/tiers/`.

### Categories and tiers (`classify_and_analyze_islands.py`)

- **Problem.** The class is one label with a two-level confidence (`strong`/`provisional`). It does not say how many
  independent lines of evidence support a call, it puts a score-only call (`plasmid_score_only`) next to
  mechanism-defined ones, and it ignores TIGER's own Pfam annotation of the island genes.
- **Change.** 20 columns in `island_mge_classification.tsv` (described in `docs/output_guide.md`):
  - `mge_category`: `provirus`, `phage_plasmid`, `integrated_plasmid`, `ICE`, `IME`, `unclassified` or `not_screened`.
  - `mge_tier`: 1 strong, 2 moderate, 3 weak.
  - The rule that set them: `PP1`-`PP2`, `PV1`-`PV3`, `ICE1`-`ICE3`, `IP1`-`IP3`, `IME1`-`IME3`, `U` or `NS`.
  - Secondary modules, evidence lines, flags, provirus state and element evidence.
  - The genes behind each module and the archaeal evidence.

  A category needs encoded machinery (virion, replicon or conjugation module, or a relaxase), and a tier counts
  independent lines of evidence; a score alone never defines a category. The rules are a table in the classifier.
  They are written to `docs/mge_tier_criteria.md` and to `results/island_mge_analysis/mge_tier_criteria.md`
  (`--print-tier-criteria` prints them). `island_calls.tsv` gains `mge_category` and `mge_tier`; the new
  `mge_category_summary.tsv` counts islands per category, tier and rule.
- **TIGER Pfam typing (every input domain).** Island genes that TIGER annotated with Pfam 25.0 (`TIGER/db/Pfam-A.hmm`)
  are typed with the same accession rules as geNomad's annotations. Their names are mapped to accessions through
  `refs/tiger_pfam/pfam25_names.tsv` (provenance in `refs/tiger_pfam/provenance.tsv`), and each gene is merged with
  the geNomad gene that covers at least 50% of the shorter of the two.

### Archaeal replication screen (`bin/archaeal_replication.py`, `-t A` only)

- **Reference set.** 386 archaeal plasmid replication proteins (`refs/archaeal_replication/`), searched as
  single-sequence profiles (pyhmmer) against the genome's Prokka proteome with proteome-scale E-values:
  - 45 literature references in 16 families (C01-C16);
  - 341 Orc1/Cdc6 representatives of 252 plasmids of the archaeal plasmid database (family C16).
- **Thresholds.** Calibrated by `tools/archrep_calibrate.py` on the 799 plasmids of the database, the chromosomes of
  their 351 host assemblies and 73 methanogens. Evidence is in `tests/tiers/evidence/archrep_calibration_*.tsv`, the
  review in `docs/archaeal_replication_calibration.md`. Selected: E-value <= 1e-5, reference coverage >= 0.3, protein
  coverage >= 0.5 and domain i-Evalue <= 1e-3. After the proteome-lookup fix changed `bin/archaeal_replication.py`,
  the calibration was run again at 9793a8f on the same inputs: all 10 compared files (the evidence tables and the raw
  search records) are identical to the calibration of record (`archrep_calibration_reproduction.tsv`).
- **Paralog-prone families.** Orc1/Cdc6 (C16), MCM (C08) and the families with chromosomal copies (C01, C03, C04)
  count only as an extra island copy. That copy must be closer to the plasmid references than to every host copy and
  at least 90% identical to its best reference (MCM 60%). With these cutoffs:
  - 64 of 2,143 chromosomal copies are credited (2.99%; Orc1/Cdc6 64 of 2,036, 3.14%);
  - 208 of 1,042 plasmid copies are credited.
- **Detection.** 185 of the 799 plasmids are detected (macro-average over classes 0.245). Per class: Halobacteria
  164/711, Thermococci 6/11, Thermoprotei_A 12/23, Methanococci 2/18, Methanosarcinia 1/16, Methanobacteria 0/9.
  Leave-one-out recall of the literature references is 40 of 42. No family hits the four E. coli genomes.
- **Rule revision.** The paralog rule fixed before the calibration (daa8d3c: closer to the references than to every
  host copy, by 0-40 bits) failed its false-credit limit at all 36 grid points. The identity cutoff was added
  afterwards. Both grids are kept (`archrep_calibration_prespecified_grid.tsv`).

### Replication arCOGs before classification (`-t A` only)

- With `--classify-mge --replication-arcogs`, `island_replication_arcogs.py` also runs before classification (step
  `replication_arcogs_search`, `results/replication_arcogs_search/`).
- Plasmid/viral-tier arCOGs count as replication genes, except casposon PolB (arCOG15271). Core and associated arCOGs
  are supporting evidence only.
- For `-t B/M/G` both archaeal steps are NOT_APPLICABLE and the tier columns say so.

### Changes made by the validation

- **VirSorter2 circular inputs (classifier ingest).** VirSorter2 2.2.4 (`scripts/circular-linear-split.py`) treats an
  input whose first 10 bp recur at its 3' end as circular and records it without the duplicated overlap. The
  stale-output guard compared that length with the renamed FASTA and stopped classification on 21 complete virus
  and plasmid genomes of the validation. The guard now applies VirSorter2's own rule to the renamed FASTA; any other
  length difference still stops the run, and without the FASTA the check stays strict. No island of the integration
  runs was affected.
- **IP2 (rule revision after a validation gate).** A non-conjugative geNomad plasmid hallmark counts as replication
  evidence only with geNomad plasmid score >= chromosome score, as in PP2 and the legacy R3 rule. Before the
  revision, 7 of 200 methanogen chromosome windows were integrated_plasmid Tier 2 on one hallmark-flagged radical
  SAM protein with chromosome-like scores (plasmid 0.03, chromosome 0.95). The plasmid gate failed as a result
  (17/71 held-out plasmids against 10 x 4% of decoys). A Rep gene still needs no score support. The pre-revision
  scoring is kept, and the revision was confirmed on a second set selected afterwards
  (`docs/tier_validation.md`).

### Validation (`docs/tier_validation.md`, `tools/tier_validation.py`)

- **Method.** Elements ran through the real MGE screen, the archaeal screens and the classifier (`--domain A`) on
  morty. Set A: 200 decoy windows of the methanogen chromosomes, 71 held-out archaeal plasmids, 120 archaeal virus
  genomes. After the IP2 revision, a confirmation set B was selected before scoring: 200 new decoys, 17 plasmids and
  16 viruses.
- **Decoys.** At Tier 1-2: 8/200 before the revision, 1/200 after it (set A) and 0/200 in set B. At Tier 1: 0 in
  every scoring.
- **Positives.** Held-out plasmids got a plasmid category in 17/71 (set A) and 3/17 (set B). Archaeal viruses got
  provirus or phage_plasmid in 108/120 and 16/16, almost all on viral signal only (Tier 3).
- **Tier ceiling for archaeal plasmids.** No held-out plasmid reached integrated_plasmid Tier 1: no archaeal partition
  gene is recognised, so there is no replicon module. Conjugative plasmids are called ICE, with the replicon as a
  secondary module when one is detected. One set B plasmid (ArchPlas000307, Halobacteria) is IME Tier 1 (IME1: a
  CONJScan MOB relaxase without an MPF module).
- **Refresh at the final code.** After the proteome-lookup fix, the two archaeal searches of both sets were run again
  at 9793a8f (`tier_validation.py classify --rerun-steps`); the MGE screens, whose code did not change, were kept.
  Every search table is identical to the earlier one, and the results, summaries and gates are byte-identical.

### Proteomes of NCBI-named genomes (found by the integration runs)

- **Problem.** `island_replication_arcogs.py` and the new `archaeal_replication.py` looked for the Prokka proteome
  under `per_genome/<accession>/`. The per-genome directory is named by the input file's stem, and that differs from
  the accession for NCBI-style names: `GCF_000006805.1_ASM680v1` against `GCF_000006805.1`. Such genomes were
  reported "without proteome", and none of their islands was searched, while the step still ended OK. The three
  H. salinarum controls were affected; this was already the case in the 2026-10-19 and 2026-10-20 runs (the
  replication-arCOG analysis searched 0 of their 4 islands). Genomes named like their accession, such as the 73
  methanogens, were not affected.
- **Fix.** Both scripts look in the per-genome directories that `island_genes.tsv` lists for the accession (column
  `genome`), then in one named by the accession. Tests: `tests/tiers/test_archaeal_replication.py` and
  `tests/defense/test_defense_replication.py` (`test_proteome_*_genome_directory`); both fail on the previous code.
- **Effect.** In the final runs every island of the `-t A` runs has its proteome found and searched (controls 4,
  methanogens 84). One H. salinarum NRC-1 island (`GCF_000006805_1_ASM680v1.10.GSPII_E`, 10.0 kb, legacy class
  `other`) is now `integrated_plasmid` Tier 2 (IP2): the replication-arCOG search finds a phage/plasmid DNA primase
  (PrimPol, arCOG06914, E = 3e-105) among its genes. The replication-arCOG analysis of the controls changes
  accordingly. `tools/check_tiers.py --part runs` now fails a `-t A` run with any island whose proteome was not found.

### Tests

- `tests/calling/test_calling_determinism.py` (merge-tie test). Its precondition, that the unpatched TIGER
  `merge.pl` resolves the V115_i2 and V287_i2 support ties in more than one way, ran 8 hash seeds. A fixed
  `PERL_HASH_SEED` does not pin the unpatched script's choice, and on morty all 8 runs once agreed (about 1 in 128
  for an even split). The test now samples up to 64 runs until both outcomes appear. The patched `merge.pl`, whose
  determinism is the point of the test, is checked under 16 seeds instead of 8.

### Pipeline

- `run_pipeline.sh` runs `archaeal_replication` and `replication_arcogs_search` before `classify_mge` and records
  them in the run records.
- Preflight checks pyhmmer and the reference files.
- `tools/check_run.py` requires the steps when their options are set.

## 2026-10-20 — follow-up release: TIGER hash order, ICE.hmm search, figure titles

Three follow-ups to the 2026-10-19 release, each validated by its own run with a positive control that fails on
the 2026-10-19 code (7e7c0d2). Gate ledgers: `.unlazy/followups/`.

### TIGER: calls no longer depend on Perl's hash order (patch 13)

- **Problem.** Perl randomises hash order per process, and TIGER's scripts looped over hashes, numbered items and
  chose among equals in that order. A hash-seed experiment on 7e7c0d2 (12 genomes x 7 seeds, `PERL_HASH_SEED` 0-6)
  found seed-dependent output in every genome: the row order of `resolve3.gff` (12 of 12 genomes), `islesFinal.gff`
  (11) and `genome.stats` (6), the transposase serial numbers in `genome.gff` (9), and in two genomes the calls
  themselves: the 9-kb `.9.CMD` element of V115_i2 and V287_i2 has two equally supported end pairs (1 bp apart at the
  start, 2 bp at the end), and the seed decided which one was called.
- **Fix.** `patches/tiger/13-sorted-tie-breaks.patch`: every script the pipeline runs (24, the call graph from
  `islander.pl`, `tiger.pl`, `resolve3.pl` and `typing.pl`) visits hash keys in sorted order and ends every sort of
  hash keys with the key itself (102 sites in 7e7c0d2; `tools/perl_hash_order.py` checks both rules). Rules where an
  order decides something are listed in `docs/fixes/calling.md`; each change only adds lower-priority keys or fixes an
  order that was arbitrary.
- **Hash-seed guard.** `bin/run_one_genome.sh` runs the calling steps with `PERL_HASH_SEED=0` and
  `PERL_PERTURB_KEYS=0` unless the caller sets them; `params.tsv` records both (`perl_hash_seed`,
  `perl_perturb_keys`).
- **Validation.** The same 12 genomes and 7 seeds on the patched code (ce75e4d) give one digest per output file and
  genome, the whole output tree included, and every island it calls is among the old code's draws
  (`tests/calling/evidence/hash_seed_panel.tsv`; `tools/check_determinism.py --panel`: DETERMINISM_PANEL_OK). In both
  tie genomes the sorted rule chooses the end pair with crossover 7 (V115_i2 691892-700901, V287_i2 1180185-1189194).
  On the full dataset, the final runs (code 4bf6ac4, seed 0; 80 genomes: 73 methanogens and the 7 controls) and a
  calling-only replicate at seed 1 agree in every calling output file: 1,280 of 1,280 genome-files
  (`tests/integration/hash_seed_replicate.tsv`; `tools/check_determinism.py --replicate`: DETERMINISM_REPLICATE_OK).
- `setup.sh` upgrades trees of the 2026-10-19 release (`release1` state: upstream + patches 01-12) and compile-checks
  `splitFa.pl` too (24 scripts).

### TIGER: ice.pl searches ICE.hmm against the island's proteins (patch 14)

- **Problem.** `TIGER/db/ICE.hmm` holds one protein profile, RepSAv2 (the replication protein of actinobacterial
  integrative and conjugative elements), and upstream `ice.pl` searched it against the island's nucleotide sequence,
  so RepSAv2 was never annotated. The other ICE families of `db/ICEhmm.txt` are counted from the Pfam-A annotation,
  which works; 16 of the 47 (Pfam-B and other names absent from Pfam-A 25.0) can never be found.
- **Fix.** `ice.pl` annotates the island first, searches `ICE.hmm` against `protein/protein.faa` with
  `-E 1e-5 --domE 1e-5` and merges the hits through `tater.pl -extraDoms`; counting and call rules are unchanged.
- **Validation.** On four actinobacterial ICEs (pSAM2 AJ005260.1 and RepSA loci of *S. albidoflavus*, *S.
  vietnamensis* and *S. griseoincarnatus*), 7e7c0d2's `ice.pl` annotates no RepSAv2 gene and the patched one annotates
  one per element (E = 1.1e-151 to 2.3e-188); with one ICE gene among 13-23 genes their ICE call stays 0. The cutoff
  1e-5 lies about three orders of magnitude below the best of 4,706 proteins of all 139 islands of the 2026-10-19 runs
  (E = 7.2e-3 with HMMER's filters off), and the follow-up runs' islands give the same result (139 islands, 4,706
  proteins, best E = 7.2e-3, none at E <= 1e-3; `tests/calling/evidence/ice_negative_controls.tsv`,
  `tools/check_ice_validation.py --negatives`: ICE_NEGATIVES_OK).
- **Correction.** The 2026-10-19 notes said that TIGER could not type an island as ICE at all; that was inaccurate
  (only `ICE.hmm` was affected). README, output guide and analysis plan are rewritten; `docs/fixes/calling.md`, the
  patch header, `resolutions/calling.json` and the 2026-10-19 entry carry the note *Corrected 2026-10-20*.

### Figures: titles keep clear of the panels

- `cmp_family_sharing` (`compare_groups.py`) and `fig_co_03_prevalence` (`island_mge_cooccurrence.py`) are drawn
  with constrained layout, which reserves space for the figure title (it overlapped the two-line panel titles,
  respectively touched the left panel's title). A renderer-based check (`tools/check_figure_layout.py`) measures every
  figure the two scripts draw on real inputs: no layout issue now, the two defects with 7e7c0d2's scripts.

### Effects on the results

- **Report.** `docs/reports/followup_effects.md` (and `.tsv`) compares every harvested file of the 2026-10-19 runs
  (7234c7c) with the follow-up runs (4bf6ac4) and attributes each difference to patch 13 or 14
  (`tests/integration/followup_rules.tsv`; evidence `tests/integration/followup_morty_checks.tsv` and
  `followup_fasta_check.tsv`); none is unattributed (`followup_effects.py --check`: FOLLOWUP_EFFECTS_OK). Patch 14
  annotates no ICE.hmm gene in these runs' islands, so no ICE score changes.
- **Controls (4 E. coli, 3 H. salinarum).** The same calls. Patch 13's sorted orders change only how results are
  listed: an island's integrases (6 E. coli islands), the order of the island FASTA (the MGE screen numbers islands in
  that order, so its IDs and the file digests change; the 35 records are the same), skani's pair orientation (2 of 43
  pairs, values identical), CheckV completeness in the last digits (below 1e-12 relative: floating-point sums in input
  order) and transposase serial numbers. `tools/check_run.py --run controls`: RUN_CONTROLS_OK (baseline-call recall
  35/38 and 4/6, as on 2026-10-19).
- **Methanogens (73 genomes).** One call changed: V287_i2's `.9.CMD` element is now 1180185-1189194 (June and
  2026-10-19: 1180186-1189196), the end pair patch 13 also chooses for V115_i2 (both 9,010 bp). Its geNomad plasmid
  score is then 0.6863 instead of 0.7201, below the 0.7 of rule R6, so it is classed other instead of
  plasmid_score_only, as V115_i2's has been since 2026-10-19: other 27, plasmid_score_only 21, virus 36 islands.
  17 islands keep their call but TIGER now writes another of their equally valid records: another reference genome
  (12) or another hit in the same reference (2), the TIGER-supported record of G0315_i2.13.CMD instead of an inferred
  join across a contig break, and the other piece's name for two islands across a contig's origin;
  `tools/island_change_check.py` explains every changed field (the panel's draws, the same candidate restated against
  another reference, another of the same candidates). The class tables and statistics follow; no test changes its
  conclusion at q < 0.05. plasmid_score_only is carried by 4 instead of 5 of 36 M. smithii genomes (q = 0.003
  unchanged); virus and plasmid_score_only islands co-occur in 9 genomes vs 5.10 expected (2026-10-19: 10 vs 5.70; q
  0.033 instead of 0.0222). Two unadjusted p-values cross 0.05, neither significant after BH correction before or
  after: other-class load ~ coding density (p 0.021 -> 0.067) and virus/other co-occurrence (one-sided p 0.056 ->
  0.026). `check_run.py --run methanogens`: RUN_METHANOGENS_OK; `tools/check_signatures.py`: SIGNATURES_ABSENT_OK.
- **Before/after report.** `docs/reports/before_after.md` is regenerated from the new harvest: two boundary changes
  against June (V115_i2 and V287_i2, both the sorted tie-break) and two plasmid_score_only -> other transitions
  (`tools/check_followups.py --part before-after`: FOLLOWUP_BEFORE_AFTER_OK).
- **Latent-signature runs.** The before side runs the June code, whose hash order is not pinned, so its island
  attributes are other draws of the old code's values; the after side has patch 13's sorted choices and patch 14's
  annotation lines in its logs. Every signature is still detected before and absent after.

### Tests and tooling

- `tools/seed_experiment.py`, `tools/check_determinism.py` (panel and replicate oracles), `tools/perl_hash_order.py`,
  `tools/ice_validation.py`, `tools/check_ice_validation.py`, `tools/check_figure_layout.py`,
  `tools/figure_layout.py`, `tools/check_followups.py` (series, tie unit, seed guard, hash scan, documentation claims,
  before/after inputs), `tools/before_after_record.py` (records the before/after report's inputs and digests so that
  the report can be re-generated and compared), `tests/integration/followup_effects.py` (every harvested file of the
  2026-10-19 runs against the follow-up runs, each difference attributed by `tests/integration/followup_rules.tsv`)
  with its morty-side evidence tools `tools/attr_draws.py` (the values each TIGER island attribute takes across the
  old code's hash-seed draws), `tools/fasta_record_check.py` (island FASTA records with and without order),
  `tools/candidate_support.py` (whether a changed reference hit is the same TIGER candidate restated against another
  equally supporting reference genome, or another of the same candidates) and `tools/island_change_check.py` (why an
  island's TIGER record differs between two runs when its call does not); tests in
  `tests/calling/test_calling_determinism.py`, `test_calling_ice.py` (morty), `test_calling_tiger.py`,
  `test_calling_runner.py`, `tests/stats/test_stats_figure_layout.py`, `tests/extra/test_extra_figure_layout.py`,
  `tests/integration/test_followup_effects.py`, `tests/integration/test_evidence_tools.py`.

### Known limitations

- In `fig_co_03_prevalence` the stratum labels of the right panel overlap when the design has dozens of strata (48
  in the 300-genome GTDB test of the extra leaf); with the methanogen design (6 strata) they do not.
- TIGER calls few islands ICE: 16 of its 47 ICE families cannot be found in Pfam-A 25.0; use the MGE classes.
- In `cmp_load_raincloud_by_species` and `cmp_load_raincloud_by_location` (`compare_groups.py`) the group-size labels
  (n=) are drawn just above the axis maximum, so they touch the highest points of a group that reaches it (M.
  intestini and Gabon, 4 islands, in the methanogen run); the labels stay legible. Not changed in this release.
- The effects report attributes a table that a run computes from other harvested tables when its script is the same
  in both runs' commits (apart from figure layout) and every change of the run's other files is attributed; such
  tables were not recomputed from counterfactual inputs.
- The ICE.hmm cutoff is validated on four RepSAv2-carrying actinobacterial elements; the protein-level search finds
  no RepSAv2 in the methanogen or control islands, so it does not change their results.

## 2026-10-19 — audit fix release

This release resolves the 162 findings of the 2026 audit of the pipeline as it stood in June 2026 (code of
2026-06-19, commit `ff68960`). Every finding has one record in `resolutions/<module>.json` (id, status, summary,
files, tests, verification): 159 are `fixed` and 3 are `fixed_guard` (the step now refuses or skips with a reason
instead of producing a wrong result: MC-19, DC-19, CS-02). Each module's changes are described, with their
reasons, in `docs/fixes/<module>.md`; the audit itself is in `audit/meth_islands_AUDIT.md` and
`audit/findings.json`. User-facing documentation (README, output guide, analysis plan) was updated to match.

### Fixes by module

#### Calling: driver, per-genome runner, setup, TIGER, reference databases, cluster jobs

Detail: [docs/fixes/calling.md](docs/fixes/calling.md); records: `resolutions/calling.json` (29).

- Per-genome done marker `per_genome/<gid>/status.tsv`, written atomically as the last action; a genome without
  islands gets an empty `islesFinal.gff` and outcome `no_islands` and is no longer re-run on every restart; a
  restart reuses a genome only when its marker says `ok`/`no_islands` and `params.tsv` is unchanged (L01).
- All paths made absolute; tool exit codes start as `NA`, so a block that did not run never counts as success;
  configuration errors exit 2 before anything is written for a genome (L10).
- Leave-one-out uses the staged genome's contig ids, verifies the alias database and fails when it would remove
  nothing or only part of the genome (L04).
- Replicon types come from `--assembly-info` (`genome.replicons`, read by the patched `dnaStats.pl`) instead of
  size thresholds; complete genomes get `-complete`; islands on plasmids are kept by `resolve3.pl` (L05, CC-34).
- `--tiger-mode auto` chooses `circleOrigin`, `cross` or `intact` per genome; both callers get the same
  circularity (`islander.pl -circle`, patch 12); the mode is recorded (L06). Islander runs in its own directory,
  `per_genome/<gid>/islander/`, and both callers get the same nickname (CC-06).
- `-m` is split into `--ref-meta` (per-taxon reference databases) and `--gtdb-meta` (extra analyses); `-m` remains
  a deprecated alias of `--ref-meta` (L09).
- Preflight of every tool, Perl module, Python package, TIGER tree and database and script interface the
  requested steps need, recorded in `logs/versions.tsv`; `integrase_finder.pl` stops when pfscan cannot run (L12).
- `--reblast-threads` (default 1) is separate from `-j`; the environments are pinned to the validated versions
  (L13).
- `logs/failed.list` is rewritten on every run from this run's exit codes and done markers (CC-00).
- Every step is recorded in `logs/steps.tsv` (OK / FAILED / SKIPPED / NOT_APPLICABLE with a reason) and printed
  at the end; any FAILED step makes the run exit 1; no step's failure is hidden; outputs are removed before a
  step runs; impossible option combinations exit 2 (CC-01).
- The combined reference database renames contigs `<gid>__<contig>`, normalises every member and is rebuilt
  whenever its genome set or any genome changes (`refdb/refdb_genomes.tsv`) (CC-02).
- TIGER is pinned to upstream commit `566651b` plus an ordered patch series; tree and database states are
  verified by blob hashes (CC-03); patches apply in order without fuzz and every TIGER script the pipeline runs is
  compile-checked (CC-04).
- Failures inside TIGER propagate: sub-commands exit 1 instead of 0, `tiger.pl` checks `tigercore.pl`,
  `rfind.pl` stops on blastn/bedtools errors, `islander.pl` requires every contig's result, and the runner treats
  any non-zero exit or missing product as a failed genome (CC-08).
- One genome-id rule everywhere: file name without `.gz` and the sequence extension; duplicate ids are refused
  (CC-09).
- `build_tiger_dbs.py` accepts any genome id and extension, GTDB metadata or GTDB-Tk summaries, GCA/GCF twins
  and `RS_`/`GB_` prefixes (CC-23); its reference count excludes the query, the climb stops at genus, and the
  database level, taxon and size reach `reference_db.tsv`, `island_calls.tsv` and the genome table as
  `ref_db_source`, `ref_db_level`, `ref_db_taxon`, `ref_n_genomes` (CC-24); members are written record by record,
  a failed build exits 1 and leaves no lookup table (CC-25).
- SGE: batch jobs run `bin/run_one_genome.sh` instead of an embedded copy, record failed genomes per batch and
  exit 1 on failures, and an aggregation job held on all batches runs `collect_islands.py --genome-list`; the
  runner, driver and jobs cap thread pools so 1-slot jobs fit the default `h_vmem` (CC-26). No personal e-mail
  or site paths: mail only with `--email`, required path arguments, `--activate` (CC-27).
- `--resolve-logic lenient|strict` (default `lenient`, as in June) is recorded in `params.tsv` (CC-35).
- `resolve3.pl` writes zero-valued attributes (CC-36); `typing.pl`, `phage.pl` and `ice.pl` check every step,
  and the runner requires one `islesFinal.gff` row per `resolve3.gff` row (CC-37); the 5-kb reject rule sums all
  segments of multi-segment islands (CC-38).
- Each extra analysis is its own recorded step and runs only after `--classify-mge` succeeded in the same run
  (EA-23); the extra analyses get the genome table, `--domain`, the `--compare` design, `--group-cols` and
  `--allow-missing-metadata`, `--gtdb-meta` goes only to marker sensitivity and genome ecology, and exit 3 is
  recorded as NOT_APPLICABLE (EA-24); the closing note names the missing input of candidate triage,
  `besthits_with_confidence.tsv` (EA-25).

#### Aggregation, re-BLAST and plots

Scripts `collect_islands.py`, `island_reblast.py`, `plot_islands.py`, `plot_extras.py`. Detail:
[docs/fixes/aggregation.md](docs/fixes/aggregation.md); records: `resolutions/aggregation.json` (19).

- The genome table has one row per input genome (`--genome-list`), with status `ok`, `no_islands`, `failed` or
  `not_run` from the done marker (or the `run.log` of older runs), `status_source`, `status_reason`, the tool exit
  codes, `n_contigs`, `n50_bp` and `tiger_mode`; `genomes_without_islesFinal.txt` lists only failed and not-run
  genomes (CC-14).
- Island identity: `island_uid` (= `accession__island_id`) in every per-island table and as FASTA header;
  `|` in TIGER ids becomes `_` (original in `tiger_island_id`); the integration site is parsed from TIGER's own
  attributes, `site_class` knows every tRNA code and `mixed` sites; full IUPAC reverse complement (CC-16).
- Column 8 of `islesFinal.gff` is exported as `supp_pct_of_genome_max` (formerly `pct_support`) and is no
  longer used as support; `diag_03_confidence` plots raw `supp` (CC-11).
- Cargo categories from TIGER's `annot`, a curated Pfam panel checked against TIGER's Pfam release (all domains
  of a protein), then whole-word product rules; codes `RM`, `TA`, `CAS`, `CONJ`, `MOB`, `REP`, `PAR` with
  `category_evidence` (CC-12).
- `replicon_summary.tsv` has a row for every replicon of every analysed genome, with GC and the replicon type
  from `--assembly-info` when given (CC-13).
- Gene counts per island (`n_genes`, `n_cds`, `n_rna_genes`, `n_trna_genes`, `n_rrna_genes`, `n_hypothetical`
  of CDS only); rejected islands never enter tallies (CC-15).
- Re-BLAST: flanks in island orientation with origin wrap-around; one call per (island, reference genome) from a
  jointly chosen flank pair; circular references (CC-17); size-relative classes `interrupted_same_size`,
  `other_insertion`, `rearranged` replace `interrupted`, with `site_state` (CC-18); every island re-classified over
  a threshold grid, with species strata, flank identities and `--conspecific-only` (CC-19); subjects mapped to
  reference genomes, self hits dropped, `split_by_contig_break` and `no_hit` per genome (CC-20); BLAST failures,
  missing databases and unresolvable subjects are statuses and make the script exit 1 (CC-21); complete reference
  lists, `--max-list` deprecated (CC-22); an empty island table gives header-only outputs and exit 3 (L11).
- Figures: `bio_10_load_vs_genome_size` uses a count model with genome-length offset instead of regressing
  islands per Mb on genome size (CC-28); `bio_09_size_ecdf` tests one value per island family, and shows no
  p-value without families (CC-29); `bio_11_amelioration` became `bio_11_gc_vs_pfam_foreign` without amelioration
  wording (CC-30); every figure is attempted, skips and failures are reported, a failure exits 1 and old files of
  a figure are removed before it is drawn (CC-31); Wilson intervals are NaN for empty groups (CC-32); the
  no-SciPy Spearman fallback handles ties and gives no p-value (CC-33).
- Found while re-running the methanogens (no audit finding): islands that TIGER infers across a contig break in
  `-cross` mode (source `Inferred`) were in `n_islands` but in no caller column of the genome table; they are now
  counted in the new column `n_inferred` (integration addendum in [docs/fixes/aggregation.md](docs/fixes/aggregation.md)).

#### MGE classifier

Scripts `classify_and_analyze_islands.py`, `classify_islands.py`, `run_mge_screen.sh`. Detail:
[docs/fixes/mge.md](docs/fixes/mge.md); records: `resolutions/mge.json` (25).

- Module components come from verified profile accessions in geNomad's annotations, geNomad hallmark flags and
  CONJScan profiles, with negative controls (Rad3/XPD, RPA, DnaA/B/C, SMC/MukB, ParB-like nucleases, …) and no
  credit for Rad3/RPA/BREX/SMC-identity plasmid hallmarks (MC-00); virion components require distinct major-capsid
  and large-terminase/portal genes (MC-01); relaxase and MPF components come from CONJScan names and verified
  accessions (MC-02).
- Rules: `phage_plasmid` needs a virion module, a plasmid replication module and a supporting plasmid score
  (MC-03); `ICE` needs ≥ 2 distinct MPF components (MC-04); relaxase without MPF is the new class `IME` (MC-05);
  `plasmid` needs a replication module, and score-only calls are the new provisional class `plasmid_score_only`,
  with the island's integrase never counted as plasmid evidence (MC-06); `other` is provisional by default
  (MC-07); islands without a geNomad record are `unclassified` (MC-11); `--min-plasmid-hallmark 0` means
  hallmarks are not used (MC-21); geNomad proviruses are ingested as viral corroboration (MC-22).
- geNomad's score type is taken from the data (raw aggregated scores unless calibration ran;
  `--genomad-calibrate` calibrates only with ≥ 1,000 sequences) (MC-08); figures name the cutoff, score type and
  method, and texts follow `--domain` (MC-09).
- Every decision variable is written and every call is re-derived from the written table after writing (MC-10).
- Comparisons are genome-level over the analysed genomes (count models with genome-length offset, stratified
  carriage tests) (MC-12); cargo enrichment uses island families, or permutes class labels within genomes
  (MC-13), against every other classified island (MC-14); class load and carriage include genomes without the
  class or without islands (MC-15).
- `mobility` never claims "non-mobilizable" (MC-16); `rep_family` comes from the same genes as `rep_gene`
  (MC-17); the cargo heatmap masks zero and infinite odds ratios (MC-18).
- Inputs are checked (single geNomad run, sequence sets and lengths, manifest checksums, contract island ids);
  tables with pre-fix island ids are read only through `--legacy-island-ids` (MC-19, fixed with a guard);
  ICE/IME evidence counts distinct conjugation genes without an integrase layer (MC-20).
- `run_mge_screen.sh` removes previous outputs, fails when geNomad fails and writes a checksum manifest
  (MC-23); the legacy `classify_islands.py` imports the fixed detection and rules (MC-24).

#### Defense, cargo and replication

Scripts `defense_islands.py`, `adaptive_cargo.py`, `annotate_cargo.sh`, `island_replication_arcogs.py` and the
panels in `hmms/`. Detail: [docs/fixes/defense.md](docs/fixes/defense.md); records: `resolutions/defense.json`
(31).

- `defense_islands.py`: every CDS indexed under all its aliases within its own genome and counted once (DC-00);
  the gene-level table is descriptive and enrichment is tested at system level against random placement on the
  own genome (DC-01); DefenseFinder's `activity` separates defense from anti-defense (DC-02); `fig_def_07`
  colours enriched, depleted and non-significant subtypes (DC-03); defense load per genome with a count model,
  zero-load genomes included (DC-04); composition tested on the full subtype table (DC-05); species and location
  tested within strata of each other (DC-06); subtype enrichment on family acquisitions or stratified by genome
  (DC-07); only `--group-cols` are factors (DC-08); DefenseFinder geography kept as `df_country`/`df_location`
  (DC-09); one-to-one contig mapping, including by sequence (DC-10); unplaced systems excluded and counted, with
  a minimum placed fraction (DC-11); protein ids keyed by genome (DC-12); the forest-plot reference is labelled
  as the pooled rate (DC-13); `--island-rule majority` by default (DC-14).
- `island_replication_arcogs.py`: every profile of the database competes (DC-15); E-values on the genome's
  proteome size (DC-16); coverage as the union of accepted domains (DC-17); carriers collapsed to copy groups,
  tested only with ≥ 5 (DC-18); replication-tier profiles not tested against classes defined by replication
  evidence (DC-19, fixed with a guard); conditional-MLE odds ratios (DC-20); searched-island universe and
  `unclassified` islands (DC-21).
- `adaptive_cargo.py`: an anchored, validated panel (exact Pfam, word-boundary terms, case-sensitive symbols;
  no `functional_tags` scan) (DC-22); Pfam and curated evidence per island (DC-23); all islands and genomes as
  denominators (DC-24); genome-level carriage tests (DC-25); rectangular outputs and the `methanogenesis_core`
  category (DC-26).
- `annotate_cargo.sh`: the DefenseFinder systems table parsed by column name (DC-27); DefenseFinder per island
  with AntiDefenseFinder, or reuse of `defense_islands.py`'s placed systems (DC-28); AMRFinderPlus `--plus` on
  the islands' own Prokka proteins (DC-29); tool versions, exit codes and failures recorded, exit 1 on a failing
  tool (DC-30).

- Found while running the controls (no audit finding): DefenseFinder 3.0.0 writes some systems lines twice.
  `defense_islands.py` drops rows identical in every column (warning; `defensefinder_exact_duplicate_rows_dropped`
  in `defense_mapping_qc.tsv`) and still stops on a `sys_id` repeated with different content; `annotate_cargo.sh`
  writes one curated row per distinct systems line (integration addendum in
  [docs/fixes/defense.md](docs/fixes/defense.md)).
- Found while running the controls (no audit finding): with NCBI file names the genome table keys a genome by its
  assembly accession (`GCF_000006805.1`) while Prokka GFFs and DefenseFinder name it by the genome id
  (`GCF_000006805.1_ASM680v1`); `defense_islands.py` matched none and reported `NOT_APPLICABLE`. It now maps genome
  ids to accessions through the genome table.

#### Comparative statistics

Scripts `compare_groups.py`, `cluster_islands.py`, `family_occupancy.py`, `crispr_match.py`, `run_crispr.sh`,
`island_betadiv.py`, `island_rda.py`, `island_phylo.py`, `genome_distance.py`. Detail:
[docs/fixes/stats.md](docs/fixes/stats.md); records: `resolutions/stats.json` (35).

- Island families: keyed by `island_uid` (CS-00); edges need ANI ≥ 95 and aligned fraction ≥ 50% on both
  islands, families are complete-linkage clusters, skani uses small-genome parameters (CS-01); a missing or
  failing skani is an error and no placeholder families are written; an empty island set is not applicable
  (CS-02, fixed with a guard).
- `compare_groups.py`: zero-island genomes included (L02); island load tested with a count model with
  genome-length offset instead of rank tests on islands per Mb (L03, CS-05); metadata joins with a join report
  and `stats/analysis_universe.tsv` (L08); PERMANOVA with marginal terms and restricted permutations, plus
  PERMDISP (CS-03); Jaccard distances only between family-carrying genomes (CS-04); composition tested at genome
  level (CS-06); single-category columns not tested (CS-07); family sharing against a permutation null (CS-08);
  island ANI vs genome distance on every within-family pair (CS-09); one-sided distance-decay Mantel with more
  than 3 sites (CS-10).
- `family_occupancy.py`: carriers from the island calls, occupants of every occupied site verified (CS-11);
  carriage tested as present vs empty-site absent (CS-12); reference genomes from `ref_accession` (CS-13).
- CRISPR: targets keyed by `island_uid`, `--families` (CS-14); differences counted over the whole spacer
  (CS-15); distinct spacers and host genomes counted (CS-16); matches inside island-borne arrays removed (CS-17);
  one directory per genome with status records (CS-18); tool failures exit 1, BLAST is ungapped `blastn-short`
  (CS-19).
- `island_rda.py`: environment only from `--env-cols` (`--rda-env-cols`), coordinates only from `--coord-cols`
  (L07); each unique fraction tested by partial db-RDA (CS-20); sqrt(Jaccard) distances (CS-21); no imputation
  (CS-22).
- `island_betadiv.py`: genome-level permutation test with jackknife CI instead of pairwise Mann–Whitney (CS-23);
  genomes without families excluded from the Baselga partition (CS-24); endemism against a permutation null and
  rarefaction (CS-25); co-occurrence permuted within strata with Mantel–Haenszel odds ratios (CS-26).
- `island_phylo.py`: explicit root state and honest labels (CS-27); Sankoff parsimony exact on polytomies and
  explicit rooting (CS-28); one-sided codivergence tests, inconclusive instead of horizontal (CS-29).
- `genome_distance.py`: the Mash matrix starts empty, a missing pair is an error, ids follow the genome-id rule
  (CS-30).
- Found while running the controls (no audit finding): `run_crispr.sh` named spacers by the genome id
  (`GCF_000005845.2_ASM584v2`) while island uids and the metadata use the accession (`GCF_000005845.2`), so the
  CRISPR step stopped on the metadata join and own-genome matches could not count as `self`. Spacers now carry the
  accession; the genome id is kept in `genome_id` (integration addendum in [docs/fixes/stats.md](docs/fixes/stats.md)).

#### Extra analyses

Scripts `island_marker_sensitivity.py`, `island_genome_ecology.py`, `island_mge_cooccurrence.py`,
`island_phylo_signal.py`. Detail: [docs/fixes/extra.md](docs/fixes/extra.md); records:
`resolutions/extra.json` (23).

- Marker sensitivity: a reference set defined without the markers (EA-00); no hard-coded finding (EA-01);
  joins on the pipeline genome id, unmapped hosts reported as such (EA-02); source clades as a parameter and
  divergence from a tree instead of host GC (EA-03); a cluster-robust divergence model and a genome-level
  permutation test (EA-04); grouping by phylum × source status (EA-05).
- Genome ecology: one metadata row per genome (EA-06); every analysed genome with a count model and
  genome-length offset (EA-07); species and location as covariates, species-marker traits not fitted (EA-08);
  descriptive, BH-adjusted Spearman correlations (EA-09); failed fits reported, not swallowed (EA-10); a self-test
  that detects simulated effects (EA-11).
- MGE co-occurrence: joins through the genome table and design (EA-12); a null that holds each genome's island
  count fixed within strata (EA-13); BH q over the pairs (EA-14); titles from the data (EA-15); strata from the
  design (EA-16); omitted classes listed with their counts (EA-17).
- Phylogenetic signal: tips matched to genome ids (EA-18); every analysed genome with D, K and lambda (EA-19);
  zero-length branches collapsed without a ridge (EA-20); the tree pruned before any matrix is built (EA-21);
  lambda tested against the boundary mixture (EA-22).

#### Shared library

`bin/mi_common/`, new in this release and used by the fixed scripts; conventions in [CONTRACT.md](CONTRACT.md),
tests in `tests/common/`.

- `keys` (CONTRACT.md section 1; CS-00, CS-11, CS-13, CS-14, DC-12): island identity (`island_uid`,
  `split_uid`, `add_uid`, `assert_unique`, `sanitize_nickname`, and `safe_island_id`, the canonical id rule of
  CC-16).
- `io` (sections 2 and 3; L01, L02, L08, CC-09, CS-04, CS-12, CS-22, CS-24, DC-04, DC-09, DC-24, MC-12, MC-15,
  EA-02, EA-06, EA-12): the genome-id rule, the genome table and its analysed universe, metadata joins with join
  reports, and atomic writes.
- `stats` (section 5; L02, L03, CS-03, CS-05, CS-06, CS-23, DC-01, DC-06, DC-07, DC-18, DC-25, MC-12, MC-13,
  EA-04, EA-08, EA-14, EA-16): Benjamini–Hochberg, Wilson intervals, exact 2×2 and stratified tests, count models
  with offset, PERMANOVA/PERMDISP, Mantel, genome-level permutation tests, cluster bootstrap, PCoA and Jaccard,
  validated against R reference values (`tests/fixtures/r_reference/`).
- `match` (section 0; MC-00, MC-01, MC-02, CC-12, DC-22, DC-23): accession and word-boundary annotation matching
  without substring false positives.
- `status` (section 6; CC-01, CC-08, CC-21, CC-25, CC-31, CC-37, CS-02, CS-19, DC-30, EA-10, EA-23, L11, L12,
  MC-19, MC-23): exit codes, `NOT_APPLICABLE` and domain checks of the Python scripts; the shell and Perl parts
  of section 6 follow the same exit-code convention.
- `unvalidated`: the guard of the standalone helpers ([docs/UNVALIDATED_HELPERS.md](docs/UNVALIDATED_HELPERS.md)).

#### Tests and tooling

- Test suites per module in `tests/calling/`, `tests/aggregation/`, `tests/mge/`, `tests/defense/`,
  `tests/stats/`, `tests/extra/` and `tests/common/`; each resolution record lists the tests that cover its
  finding. `python3 tools/run_all_tests.py` runs the suite (tests marked for the cluster run only with
  `MI_ON_MORTY=1`).
- Real-tool calling scenarios (`tests/calling/morty/scenarios.py`, checked by `tools/check_calling_evidence.py`)
  cover L01, L04, L05, L06, L10, L12, L13, CC-00, CC-06, CC-08, CC-26 and CC-34, and the comparison of the two
  resolve logics covers CC-35 (`tests/calling/evidence/`).
- Module evidence on the June 2026 data in `tests/*/evidence/` (for example the aggregation scripts on all June
  genomes, `tests/aggregation/evidence/june_validation_morty.tsv`).
- Checks across modules: `tools/check_interfaces.py` (every script accepts the options the driver passes; CC-01,
  EA-24), `tools/offline_regression.py` (the June tables), `tools/check_signatures.py` and `tools/check_run.py`
  (recorded runs), `tools/check_revert_sensitivity.py` (tests fail when a fix is reverted),
  `tools/make_resolution_table.py` (a resolution table generated from the records and the commit history).
- `tools/run_recorded.sh` invokes the driver as documented (`bash run_pipeline.sh`).
- The stubbed calling tests give the same result on a workstation and on an SGE node: the system directories enter
  PATH as a mirror without the stubbed tool names (morty's compute nodes install pfscan, Infernal, HMMER and BLAST+
  under `/usr/bin`) and thread pools are capped (`tests/calling/calling_helpers.py`);
  `tests/calling/morty/run_tests.sh` caps the same pools and keeps pytest's full log in the evidence.
- `tools/check_signatures.py` compares re-rendered tables cell by cell (text exact, numbers within rtol 1e-9, the
  NB-vs-Poisson statistic at its boundary), re-renders the extra analyses with the run's recorded `--gtdb-meta`, and
  accepts the documented reject-only genome for L01 (done marker `ok`, genome table `no_islands`).
- `tests/integration/before_after.py` writes [docs/reports/before_after.md](docs/reports/before_after.md): the
  headline results of the June run, of the fixed scripts on the June calls and of the October re-run, each change
  attributed to findings or to measured upstream sources, with a reviewer's section
  ([docs/reports/before_after_review.md](docs/reports/before_after_review.md)).

### Behaviour and output changes

What a user of the June 2026 version will see differently:

- **Options.** New: `--ref-meta`, `--gtdb-meta`, `--assembly-info`, `--tiger-mode`, `--resolve-logic`,
  `--reblast-threads`, `--group-cols`, `--allow-missing-metadata`, `--conjscan-profiles`, `--rda-env-cols`,
  `--defensefinder-models`, `--amrfinder-db`. `-m` still works as `--ref-meta`, with a deprecation warning, and no
  longer feeds `--extra-analyses`. `--extra-analyses` needs `--classify-mge` (not GTDB metadata); without
  `--gtdb-meta` its marker-sensitivity survey is SKIPPED. `-t` is checked (`A`, `B`, `M`, `G`) and passed to the
  analysis scripts as `--domain`. `.fas` inputs are found by default. Impossible option combinations exit 2.
- **Run behaviour.** A preflight stops the run before any work when a tool, Perl module, database or TIGER patch
  state is missing. Every step is recorded in `logs/steps.tsv`; the run exits 1 when any requested step failed
  (including a single failed genome), so "complete" no longer hides skipped or failed analyses. New run records:
  `logs/versions.tsv`, `logs/genome_check.tsv`, `logs/calling_exit_codes.tsv`; `logs/failed.list` is no longer
  cumulative across runs. Each requested step deletes its previous outputs before it runs.
- **Calling.** TIGER failures that were silent now fail the genome. `--tiger-mode auto` runs draft genomes in
  `cross` mode and genomes whose contigs are all circular (per `--assembly-info`) in `circleOrigin` mode (June:
  `intact` for every genome), so island sets change on a re-run. Islands on plasmid replicons are kept. Island ids
  use the genome id as nickname (for example `G0010_i1.7.K` instead of `NoNick.7.K`). Islander's files moved to
  `per_genome/<gid>/islander/`. Each genome directory has `status.tsv`, `params.tsv` and `reference_db.tsv`; a
  restart reuses a genome only when the marker and the parameters agree, and a change in the combined reference
  database re-runs every genome.
- **Tables.** Genome-table statuses are `ok`, `no_islands`, `failed`, `not_run` (June: `completed`,
  `MISSING_islesFinal`), with one row per input genome. `island_calls.tsv` gains `island_uid`, `tiger_island_id`,
  safe `island_id`s, new gene counts, `qc_pass` and the `ref_db_*` columns; `pct_support` is renamed
  `supp_pct_of_genome_max`. `island_genes.tsv` uses the category codes `RM`, `TA`, `CAS`, `CONJ`, `MOB`, `REP`,
  `PAR` with evidence. `replicon_summary.tsv` covers every replicon of every analysed genome. FASTA headers are
  island uids. `genomes_without_islesFinal.txt` no longer lists zero-island genomes.
- **Re-BLAST.** One row per (island, reference genome) with `ref_accession` and `site_state`; the June class
  `interrupted` is replaced by `interrupted_same_size`, `other_insertion` and `rearranged` (`rearranged` also
  takes co-oriented flanks in the wrong order); new summary columns and the
  `_sensitivity` and `_flank_identity` tables; BLAST failures are recorded and fail the step instead of counting
  as zero hits.
- **Families and comparisons.** Island families use 95% ANI with the aligned fraction on both islands and
  complete linkage (June: 80% ANI, connected components), so families change. Island load is tested with a count
  model (`stats/load_tests.tsv`, `stats/load_count_glm.tsv`, `stats/load_descriptive.tsv`,
  `stats/load_quality_diagnostic.tsv` replace `stats/load_negbinom_glm.tsv` and the Kruskal–Wallis /
  Mann–Whitney rows); composition, sharing, beta-diversity, occupancy and co-occurrence tests are genome-level and
  conditional on the other factors; the db-RDA fits an environment fraction only with `--rda-env-cols` (June: any
  extra numeric metadata column) and coordinates only with `island_rda.py --coord-cols`; `island_phylo.py`
  reports `gains`, `losses` and `min_changes` (June: `fitch_*`) with new labels; CRISPR summaries count distinct
  spacers; `--island-families` is now `--families`.
- **MGE classes.** Eight classes: new `IME` (relaxase without MPF, formerly `ICE`), `plasmid_score_only`
  (formerly `plasmid` without a replication gene) and `unclassified`; `other` is provisional by default;
  `genomad_call` is blank unless geNomad is confident; `conj_full` and `relaxase` replace `conjugation` and
  `t4ss`; geNomad scores are labelled raw; `per_genome_class_counts.tsv` includes zero-island genomes and
  `n_islands`.
- **Defense and cargo.** Anti-defense systems are reported separately; a system is island-borne by the majority
  rule; enrichment is tested at system level; DefenseFinder geography appears as `df_*` columns; the
  `defense_by_group_{gc,cds,genome_size}.tsv` tables are gone. Adaptive-cargo tags come from the curated panel,
  replication arCOGs from full-database competition.
- **Extra analyses.** They now run on pipeline genome ids with the genome table; renamed outputs (`nb_glm_*` →
  `count_glm_*`, `per_tip_load.tsv` → `per_tip_traits.tsv`, figure renames), the logistic co-occurrence table is
  removed, and "not applicable" is a recorded status.
- **Figures.** `bio_09_size_ecdf`, `bio_10_load_vs_genome_size` (with its GLM table), `bio_11_gc_vs_pfam_foreign`
  (formerly `bio_11_amelioration`) and `bio_12_coding_density`; a failed figure makes the `plots` step FAILED.

### Known limitations

- **TIGER never types an island as ICE.** TIGER's `makejobs.pl` runs `perl ice.pl genome.fa` for each island,
  and `ice.pl` searches the protein profiles of `TIGER/db/ICE.hmm` against that island nucleotide sequence, so no
  ICE domain is found and TIGER's `type` (and the classifier's `tiger_type`) is not `ICE` (no ICE type in the
  June run or in the October 2026 calling scenarios). The fixed MGE classifier calls `ICE` from its own mating-pair-formation evidence
  and keeps `tiger_type` as a note only. This upstream defect is not patched in this release (see
  [docs/output_guide.md](docs/output_guide.md#tigers-ice-typing)). *Corrected 2026-10-20: this entry is inaccurate.
  Only `TIGER/db/ICE.hmm` (one profile, RepSAv2) was searched against nucleotides; the other ICE families are
  counted from the Pfam-A annotation (two E. coli control islands have one ICE gene each), so TIGER can type an
  island as ICE, although no island here reached its thresholds. The ICE.hmm search is fixed by TIGER patch 14
  (2026-10-20 release).*
- **Unvalidated helpers.** Four standalone scripts (`aggregate_island_presence_absence.py`,
  `plot_presence_absence_evolution.py`, `make_main_figures.py`, `island_defense_synthesis.py`) were not ported to
  the fixed outputs; they refuse to run without `--unvalidated` (exit 2) and list their known issues
  ([docs/UNVALIDATED_HELPERS.md](docs/UNVALIDATED_HELPERS.md)). Other standalone scripts that the pipeline does
  not call were not reviewed and are not guarded (listed in the same document).
- **Calling.** The preflight checks the BioPerl modules prokka actually loads instead of `Bio::Perl` (absent from
  the validated environment). The pinned BLAST+ 2.16.0 hangs with more than one thread, hence
  `--reblast-threads 1` by default. The 14 real-tool calling scenarios and the CC-35 comparison in
  `tests/calling/evidence/` were re-run with the final scripts and no script skew at commit `2addb4e`
  (`tests/calling/morty/scenarios.py all --no-skew`, 2026-10-19); all pass (`tools/check_calling_evidence.py`), as
  does the test suite on an SGE node with the morty-marked tests (`tests/calling/morty/run_tests.sh`: 219 passed).
- **VirSorter2 needs `conda` and its own `python`.** Its Snakemake rules run in the environments `virsorter setup`
  built, so a `conda` command must be on PATH, and they call a bare `python` that must be VirSorter2's own (activate
  its environment last, or wrap `virsorter`); the preflight checks only that `virsorter` runs.
- **TIGER is not reproducible to the base pair.** TIGER breaks ties between equally supported reference hits in
  Perl's hash order, which changes from run to run: with identical calling code the `.9.CMD` element of V115_i2 and
  V287_i2 ended 1-3 bp differently between runs (`tests/integration/tiger_replicates.tsv`). In the October run this
  moved V115_i2's element below the 0.7 geNomad plasmid score (`plasmid_score_only` -> `other`). A fixed hash seed
  (`PERL_HASH_SEED=0`) or a sorted tie-break would make calls reproducible; neither is part of this release (each
  needs its own validation). *Resolved in the 2026-10-20 release: TIGER patch 13 (sorted tie-breaks) and a pinned
  hash seed, validated by a 12-genome, 7-seed panel (`tests/calling/evidence/hash_seed_panel.tsv`,
  DETERMINISM_PANEL_OK) and a seed-1 replicate of all 80 genomes of the final runs
  (`tests/integration/hash_seed_replicate.tsv`, DETERMINISM_REPLICATE_OK).*
- **System tools on morty's compute nodes.** `/usr/bin` on the nodes provides pfscan, Infernal, HMMER and BLAST+ in
  other versions than the validated environment. Run the pipeline with that environment first on PATH (as the job
  scripts do); the preflight records the version and path of every tool in `logs/versions.tsv`.
- **Cosmetic.** `setup.sh -h` prints its header comment block including the line `set -euo pipefail`. In
  `cmp_family_sharing` the figure title overlaps the two-line panel titles, and in `fig_co_03_prevalence` it touches
  the left panel's title (no space is reserved for the title). *The two figure titles are fixed in the 2026-10-20
  release.*
- **Re-BLAST.** An insertion of the island's size (`interrupted_same_size`) is not compared with the island's
  sequence; the default thresholds are not tuned values (use the sensitivity table).
- **MGE classification.** Module detection depends on geNomad's annotation of island genes, which is sparse
  (13% of the June genes carry a description), so calls without a module are mostly provisional:
  `plasmid_score_only` always, a score-based `virus` always for `-t A` (strong for other domains only when at
  least 2 tools agree), and `other` unless geNomad is confidently chromosome with at least half of the genes
  annotated; within-genome permutation does not remove homology between islands of different genomes (only
  island families do); categories carried by every unit are reported, not tested.
  The sentence in [docs/fixes/mge.md](docs/fixes/mge.md) §5 that module-negative calls "stay provisional" omits
  these two exceptions (R4 strong for non-archaeal input with 2 agreeing tools; R7 strong as stated above).
- **Defense and cargo.** Family-level defense tests were verified on synthetic data only (the June families
  table has duplicated island keys and is refused); the adaptive-cargo panel favours precision (transporter
  recall 0.7 on the labelled set).
- **Comparative statistics.** CRISPR matches are sequence matches without a PAM check; codivergence uses a
  distance-correlation test (ParaFit/PACo are not implemented).
- **Extra analyses.** No mixed or phylogenetic GLM is available, so species and location enter as fixed effects;
  co-occurrence does not collapse homologous islands into families; the marker-sensitivity reference set depends on
  geNomad's scores; the divergence contrast needs a tree with source-clade tips, for which `run_pipeline.sh` has
  no option (run `island_marker_sensitivity.py --tree` directly); `plasmid_score_only` results are flagged, not
  withheld. Some helpers are duplicated across the four scripts (kept identical by
  `tests/extra/test_shared_helpers.py`) pending a move into `bin/mi_common/`.
