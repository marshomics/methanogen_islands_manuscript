# Calling leaf: fixes (contract revision 1)

Scope: `run_pipeline.sh`, `bin/run_one_genome.sh`, `setup.sh`, `cluster/`, `bin/build_tiger_dbs.py`, `TIGER/`,
`patches/`, the three environment files. 29 findings (4 must-fix: CC-08, CC-26, L01, L10). Resolution records:
`resolutions/calling.json`. Tests: `tests/calling/` (stubs for the heavy tools; `MI_CALLING_BASELINE=1` runs every
test against the base commit, where each fails). Real-tool scenarios on morty: `tests/calling/morty/`, results in
`tests/calling/evidence/`.

## Per-genome runner (`bin/run_one_genome.sh`)

* **Done marker (L01, CC-07).** `per_genome/<gid>/status.tsv` (contract 2.1) is written atomically as the last
  action: rc of each caller (`NA` = not run), `n_islands`, `outcome` `ok` / `no_islands` / `failed`. A genome
  without islands gets an empty `islesFinal.gff` and outcome `no_islands`; resolve3 and typing always run (also on
  0 calls). A restart skips a genome only when the marker says `ok`/`no_islands` **and** `params.tsv` (input
  checksum, taxonomy, nickname, TIGER mode, resolve logic, leave-one-out, reference-DB manifest digest, assembly
  evidence digest, TIGER code digest) is unchanged; otherwise it prints `[rerun]` with the differences.
* **Absolute paths (L10).** OUTBASE, the input, the DBs and `--assembly-info` are made absolute; the rc variables
  start as `NA`, so a block that did not run is never a success. Configuration errors exit 2 before anything is
  written for the genome.
* **Leave-one-out (L04).** Query ids come from the staged, decompressed `genome.fa`; pipeline DBs name contigs
  `<gid>__<contig>` (contract 1). Requested leave-one-out that removes nothing (unless the DB manifest says the
  genome is not a member), removes only part of the genome or would empty the DB is a failure; the alias is
  verified with `blastdbcmd`. `reference_db.tsv` records source, level, taxon, members, sequences removed.
* **TIGER mode (L06, CC-10).** `--tiger-mode auto` (default): `circleOrigin` when every contig is circular per
  `--assembly-info`, `cross` for multi-contig drafts, `intact` otherwise. Both callers get the same circularity
  (`-circle`): the per-contig file when it is known, `L` for a multi-contig assembly without evidence (upstream
  Islander declared every draft contig circular, so island_finder.pl could join the two ends of any contig), `C`
  for a single sequence. This follows the TIGER2 README: CircleOrigin is for complete assemblies (GIs that wrap
  around the origin of a circular replicon), Cross for fragmented ones (GIs with termini on separate contigs).
  A single sequence without `--assembly-info` is therefore not assumed complete and stays in `intact` mode
  (`circular=Y` in `--assembly-info` enables circleOrigin), while Islander keeps its upstream circular default
  for it. On morty, S08 (origin inside the reference island) and S09 (contig break inside it) require intact
  mode to miss the island and auto mode to choose circleOrigin and cross respectively and recover it, as in
  the README's mode figure. `status.tsv` records the mode used; `run_one_genome.sh --check` and
  `logs/genome_check.tsv` give contigs, N50, mode and reason per genome (covariates for the load models).
* **Replicon types (L05, CC-34).** `--assembly-info` (`accession, contig, circular[, replicon_type]`;
  chromosome/plasmid/virus/contig) is written per genome as `genome.replicons`, read by the patched `dnaStats.pl`;
  complete genomes get `-complete`. No size thresholds are used (they made archaeal chromosomes 'Int').
* **Separate working directories (CC-06).** Islander runs in `per_genome/<gid>/islander/` (its own annotation and
  stats), TIGER in `per_genome/<gid>/` (unchanged paths for the downstream readers). Both get the same `-nickname`.
* **Checked steps (CC-08, CC-37).** Any non-zero exit, a caller that exits 0 without its product, and an
  `islesFinal.gff` whose row count differs from `resolve3.gff` make the genome `failed`. TIGER without a merge
  file is accepted only when `tiger.log` says `No integrases found in genome`.
* **Genome id (CC-09)** = file name minus `.gz` and `.fna|.fa|.fasta|.fas` (`mi_common.io.norm_acc`).
* **Resolve logic (CC-35).** `--resolve-logic lenient|strict` (default lenient). See the CC-35 section below.
* TIGER scripts run under the `perl` on PATH (the one the preflight checks), not their `#!/usr/bin/perl` line.

## Driver (`run_pipeline.sh`)

* **Step ledger (CC-01, EA-23).** Every step is recorded in `logs/steps.tsv` (`OK`, `FAILED`, `SKIPPED` with the
  missing input, `NOT_APPLICABLE` from exit code 3 with the script's `NOT_APPLICABLE:` reason) and printed at the
  end; any FAILED step (including any failed genome) gives exit 1, usage errors exit 2. No `|| true`; outputs of a
  step are removed before it runs, so stale files never pass for results.
* **failed.list (CC-00)** is rewritten every run (`gid, input, outcome, log`) from this run's exit codes
  (`logs/calling_exit_codes.tsv`) and done markers.
* **Combined reference DB (CC-02).** Contigs renamed `<gid>__<contig>`, every file normalised (CRLF, missing final
  newline, gzip), `refdb/refdb_genomes.tsv` (accession, source_file, sha256, n_contigs) written last; the DB is
  reused only when that manifest is identical and the DB opens, rebuilt otherwise.
* **Options (L09, EA-24, L13).** `--ref-meta` (per-taxon DBs) and `--gtdb-meta` (extra analyses) replace the
  double-duty `-m`, which still works as `--ref-meta` with a deprecation warning. `--extra-analyses` does not
  require `--gtdb-meta`: the marker-sensitivity survey, which needs it, is SKIPPED with a reason naming
  `--gtdb-meta`, and genome ecology uses it when given. `--reblast-threads N` (default 1) is separate from `-j`. Also `--assembly-info`, `--tiger-mode`, `--resolve-logic`, `--group-cols`,
  `--allow-missing-metadata`, `--rda-env-cols`. Impossible combinations are usage errors.
* **Preflight (L12, CC-03).** Every tool the requested steps need, every compulsory dependency prokka declares
  (`prokka --depends`), the binaries TIGER calls by path (`TIGER/bin/hmmsearch`, ARAGORN), the Perl modules
  (IPC::Run3, List::MoreUtils, and the BioPerl modules the installed prokka loads), Python packages, the TIGER
  tree state and `db/` against the pinned manifests, and each script's interface (contract section 7).
  `logs/versions.tsv` records versions, paths, the TIGER upstream commit, sha256 of the TIGER entry points and the
  pipeline commit. Input genomes are validated (`run_one_genome.sh --check`: duplicate/reserved contig ids, ids
  over makeblastdb's 50-character limit, duplicate genome ids) before any genome runs.
* **Interfaces of the returned leaves.** `collect_islands.py --genome-list logs/genomes.list [--assembly-info]`;
  `island_reblast.py --threads $REBLAST_THREADS --jobs $JOBS --genome-table ... [--assembly-info]
  [--metadata <--compare file> --species-col species [--allow-missing-metadata]]` (all reference DBs the driver
  uses name subjects `<accession>__<contig>`, so `--subject-map-from-outbase` is never needed);
  `plot_islands.py --genome-table --domain [--allow-missing-metadata] [--families results/families/island_families.tsv]`;
  `run_mge_screen.sh ... [--conjscan-profiles DIR]` (`--conjscan-profiles` or `CONJSCAN_PROFILES`);
  `classify_and_analyze_islands.py --island-sequences --domain --genome-table [--families] --group-cols
  [--metadata [--allow-missing-metadata]]`; `cluster_islands.py` and `family_occupancy.py --island-calls` (no
  `--genome-dir`); `compare_groups.py --families`; `island_phylo.py`, `island_rda.py`, `island_betadiv.py` the
  genome table; `run_crispr.sh --families` (Java for minced is checked; `environment-mge.yml` carries openjdk);
  `defense_islands.py --genome-table --genome-list [--families] --group-cols`; `island_replication_arcogs.py
  --genome-table --domain [--families] [--island-classification]`; `annotate_cargo.sh --island-genes --outbase
  --domain [--defense-islands-dir] [--defensefinder-models DIR] [--amrfinder-db DIR]` (new driver options
  `--defensefinder-models`, `--amrfinder-db`; DefenseFinder refuses to start where `~/.macsyfinder` holds two Cas
  model packages); `adaptive_cargo.py --island-calls [--curated-cargo] [--defense-islands-dir] [--families]`;
  extra analyses: `island_marker_sensitivity.py --class-tsv --meta`, `island_genome_ecology.py --counts [--meta]`,
  `island_mge_cooccurrence.py --counts`, `island_phylo_signal.py --tree --counts` (with `--phylo` only), each with
  the genome table, `--domain`, `[--design <--compare file>]`, `--group-cols` and never `--legacy-island-ids`;
  `--allow-missing-metadata` wherever metadata is joined. Exit 3 from any script is NOT_APPLICABLE, any other
  non-zero exit FAILED; a NOT_APPLICABLE MGE screen or clustering makes the steps that need its output
  NOT_APPLICABLE, a failed one makes them SKIPPED (input missing). `tools/check_interfaces.py` prints
  INTERFACES_OK on a merge of this branch with the five other leaf branches as returned on 18 October
  (aggregation 7bf9035, mge 7e0882c, stats 53684f3, defense 3285c5e, extra 4e09771). Option arrays are expanded
  at each call rather than nested, because the checker resolves one level of `"${ARRAY[@]}"`.
* **EA-25.** The note names the actual missing input (`besthits_with_confidence.tsv`).
* `MI_ALLOW_SCRIPT_SKEW=1` (pre-merge testing only) drops contract options a script does not yet accept and says
  so in the step reason; without it such a script stops the preflight.

## TIGER (`setup.sh`, `patches/tiger/`)

`setup.sh` clones upstream `sandialabs/TIGER` at `566651ba6154468da4eff53514c570faca463b2d` (CC-03) and applies
`patches/tiger/NN-*.patch` in order with zero fuzz. Tree states are recognised by git blob hashes
(`patches/tiger/MANIFEST.tsv`: pristine / baseline (= the pre-October tree) / patched); anything else is refused.
`setup.sh --check | --tiger-state DIR | --patch-tiger DIR | --db-state DIR`. `db/` is checked against
`DB_MANIFEST.tsv` (upstream blobs and sizes) and Pfam-A (release 25.0). The prokka BioPerl check is patched with
`perl -i` (no GNU `sed -i -E`; CC-04). All 24 TIGER scripts the pipeline runs (the call graph of `islander.pl`,
`tiger.pl`, `resolve3.pl` and `typing.pl`) are compile-checked; `splitFa.pl` was missing from the list until the
follow-up (`test_setup_compile_checks_every_script_the_pipeline_runs`).

| patch | findings | change |
|---|---|---|
| 01 | CC-03, CC-04 | restore `resolve3.pl` (blob 5f7824e of 80eaf84) before any rewrite |
| 02 | CC-04 | `keys %{...}` for Perl >= 5.24 |
| 03 | CC-04 | dash-safe redirects (`> f 2>&1`) |
| 04 | CC-04 | prokka without `--rnammer` (barrnap) |
| 05 | CC-08, L12 | `exit 1` instead of a bare `exit` after a failed sub-command (islander, islander2, tfind, trna, tmrna, rfam, introns, tigercore); tiger.pl checks tigercore.pl; rfind.pl dies on blastn/bedtools errors; islander.pl requires every contig's `in.island.gff` and logs candidates vs islands per contig |
| 06 | L12 | integrase_finder.pl dies when pfscan cannot run (it kept every Xer recombinase) |
| 07 | CC-34, L05 | resolve3.pl keeps islands on `replicon=Plm` replicons |
| 08 | CC-36 | resolve3.pl writes defined zero values (`supp=0`, ...) |
| 09 | CC-34, L05, CC-06 | dnaStats.pl: replicon types from `<prefix>.replicons`, no bacterial size thresholds; per-contig circle file gives `Cir`/`Lin` |
| 10 | CC-37 | typing.pl, phage.pl, ice.pl check every step; each island needs phage and ICE results; empty input gives an empty islesFinal.gff |
| 11 | CC-38 | typing.pl's 5-kb rule sums all coordinate segments |
| 12 | L06, CC-06 | islander.pl takes `-circle C|L|FILE` (default C) and passes it to dnaStats.pl |
| 13 | follow-up | hash keys visited in sorted order and sorts of hash keys ending with the key, in every script the pipeline runs (see *Follow-up patches*) |
| 14 | follow-up | ice.pl searches `db/ICE.hmm` against the island's translated genes, E <= 1e-5 (see *Follow-up patches*) |

## SGE batches and per-taxon DBs

* `cluster/make_tiger_batches.py` (CC-26, CC-27, CC-09): batch jobs call `bin/run_one_genome.sh` (no embedded
  copy), keep a per-batch exit-code ledger and failed list and exit 1 on failures; `collect.sh` runs
  `collect_islands.py --genome-list` after all batches (`submit_all.sh` holds it on every batch job). Paths are
  required arguments, `--email` is empty by default (no `-m/-M`), `--activate` replaces `~/.bashrc` + mamba.
* Thread-pool caps (CC-26). SGE's per-slot `h_vmem` (default `--h-vmem 8G`) is an address-space limit, and
  OpenBLAS (numpy) and the JVM size their thread pools by the node's cores. In 1-slot jobs on morty the runner's
  prepare step stopped with `OpenBLAS error: Memory allocation still failed`, and prokka's minced JVM with
  `pthread_create failed (EAGAIN)`; prokka then read that warning as GFF, and Islander failed (loudly, CC-08).
  `run_one_genome.sh` and `run_pipeline.sh` export `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`,
  `MALLOC_ARENA_MAX=4` and `JAVA_TOOL_OPTIONS=-XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g` (minced is the only
  JVM on the calling path) before their first Python step, and the batch and collect jobs export the first three.
  These are defaults only: values in the caller's environment win.
* `bin/build_tiger_dbs.py` (CC-23, CC-24, CC-25): any genome id/extension (.gz decompressed), GTDB metadata or
  GTDB-Tk summary, `--genome-map`, GCA/GCF twins, RS_/GB_ prefixes; the reference count excludes the query; the
  climb stops at `--max-level` (default genus); `genome_to_db.tsv` records `db_level, db_taxon, n_refs,
  below_min_refs`; members are renamed and newline-safe; a failed build exits 1 and no lookup table survives.
  The runner writes the DB used to `per_genome/<gid>/reference_db.tsv`; `collect_islands.py` copies it into the
  genome table and every island call (`ref_db_source, ref_db_level, ref_db_taxon, ref_n_genomes`; done at
  integration, CC-24), so calls from genus-level or sparse references can be flagged.

## Environments (L13, CC-03)

`environment.yml` pins every tool to the versions validated on morty (BLAST+ 2.16.0, prokka 1.14.6, tRNAscan-SE
2.0.12, Infernal 1.1.5, HMMER 3.4, pftools 3.2.12, BioPerl 1.7.8, IPC::Run3 0.049, ... plus patch and git for
setup). That BLAST+ build hangs with `-num_threads > 1`, hence `--reblast-threads 1`. `environment-mge.yml` is
pinned (geNomad 1.13.0, CheckV 1.1.1, VirSorter 2.2.4, plus the Java runtime minced needs);
`environment-annotation.yml` sets the lower bounds the Defense leaf tested (DefenseFinder >= 2, AMRFinderPlus >= 4);
all three use conda-forge + bioconda with `nodefaults`.

## CC-35: lenient vs strict resolve logic

`resolve3.pl` *lenient* uses a 2-kb minimum for tandem cutting and lets any annotated mobility gene (except Xer,
Integron-Int, Hom_end) act as a cut point; *strict* uses 5 kb and only Y-/S-integrases and transposases. typing.pl
then rejects islands under 5 kb (summed segments), with crossover >= 300 or without a Y-/S-integrase, whichever
logic ran. The pipeline keeps lenient as the default (the June results used it) and exposes `--resolve-logic`.
Both logics were run with the patched resolve3.pl on the June intermediates of every genome with islands; numbers
of calls, calls passing the typing rules and boundary agreement are in
`tests/calling/evidence/CC35_resolve_logic.tsv` (per genome: `CC35_resolve_logic_per_genome.tsv`).

## Verification on morty (real tools)

`python3 tests/calling/morty/scenarios.py all --work DIR` runs scenarios S01-S14 (H. salinarum NRC-1, R1, 91-R6;
E. coli MG1655, CFT073, Sakai, 536; June genome G0010_i1) under SGE with at most 4 slots and writes
`tests/calling/evidence/S*.tsv`, checked by `tools/check_calling_evidence.py`. `tests/calling/morty/run_tests.sh`
runs the test suite on morty, including the tests marked `morty`. After the merge, `scenarios.py all --no-skew`
runs every scenario with the merged scripts and without `MI_ALLOW_SCRIPT_SKEW`. Before it,
`scenarios.py merged --work DIR2 --repo MERGED_REPO --from DIR` restarts copies of the A1 and B1 output
directories with a merged tree's `run_pipeline.sh` (no skew): every genome must be reused from its done marker
and `collect_islands.py`/`island_reblast.py` of the merged leaves must run without a failed step, with the genome
table and `island_calls.tsv` agreeing with each `status.tsv` (`n_islands + n_rejected` = islesFinal rows, since
`collect_islands.py` leaves rejected islands out unless `--include-rejects`; `DIR2/merged_check.tsv`, not part of the
evidence).

Test environment (integration). The stubbed tests build their environment with `calling_helpers.base_env`: the
stand-in tools first, then the system directories as one symlink mirror without any stubbed tool name, because
morty's compute nodes install pfscan, Infernal, HMMER and BLAST+ under `/usr/bin` (on PATH directly, those copies
replaced an omitted tool, so the preflight tests passed a 'missing' tool). Thread pools are capped as in the
pipeline's job scripts (a Python child that imports numpy exits 1 in OpenBLAS under a node's virtual-memory limit).
The tests marked `morty` skip before they read their inputs. `run_tests.sh` caps the same thread pools, keeps
pytest's full verbose log in the evidence and records whether pytest printed its result line. The suite gives the
same result on a workstation (morty-marked tests skipped) and on an SGE node (all run).

## Follow-up patches (October 2026): hash order and the ICE.hmm search

### Patch 13: TIGER's output no longer depends on Perl's hash order

Perl randomises the order of hash keys per process. TIGER's scripts looped over hashes, numbered items and chose
among equals in that order, so identical runs on identical inputs could differ. A seed experiment on 7e7c0d2
(`tools/seed_experiment.py`, `PERL_HASH_SEED` 0-6, evidence `tests/calling/evidence/hash_seed_panel.tsv`, label `old`)
showed these kinds of difference: the 9-kb `.9.CMD` element of V115_i2 and V287_i2 called with ends 1 bp (start) and
2 bp (end) apart (equal support of the integrase's left- and right-side queries, decided in `merge.pl`), the
reference genome reported for a call (`gnm=`, with its reference hit `OU=`) when several references give the same
bit-score sum (`tiger.pl`), which of an island's records is written when they are equally valid (a TIGER-supported
record or an inferred join across a contig break, as for G0315_i2.13.CMD; another of the same candidates), which piece
of an island across a contig's origin `tandem=` names, the order of the integrase list `ints=`, transposase serial
numbers in `genome.gff` (`annot=Tnp_<family>.<n>`, numbered in hash order by `tater.pl`), and the row order of
`genome.stats`, `resolve3.gff`, `islesFinal.gff`, `isles.fa` and `uninterrupteds.txt`. The follow-up methanogen run
shows the same kinds against the 2026-10-19 run (`docs/reports/followup_effects.md`; every changed record explained by
`tools/island_change_check.py`).

Rule: in every script the pipeline runs (24, the call graph from `islander.pl`, `tiger.pl`, `resolve3.pl` and
`typing.pl`) hash keys are visited in sorted (string) order -- `keys %h` in a loop, `join`, slice or `return` became
`sort keys %h` -- and every sort of hash keys ends with a comparison of the keys themselves, so ties no longer fall back
to hash order. Each change only adds lower-priority keys or fixes an order that was arbitrary, so no decision without
a tie changes. `tools/perl_hash_order.py` checks both rules (102 sites in 7e7c0d2, 0 now;
`test_calling_scripts_visit_hash_keys_in_sorted_order`, `tools/check_followups.py --part hash-scan`). The rules where
an order decides something:

| script | rule |
|---|---|
| merge.pl | candidates: support, then contig, start, end, line; representative of a group of virtually identical calls: support, then the bit-score sum of the category's representative, then the category name (integrase + query side); value lists (briefs, contexts, ISs, islanders): count, then value |
| tiger.pl | of equally scored records for one candidate the lexicographically smaller record wins (was the first one read); GFF rows: contig, L, R, then key; `ints=` sorted |
| tigercore.pl | filtering fates by count, then name; candidate islands by number of supporting references, then name; a candidate's records by bit-score sum, then text |
| tater.pl | transposase serials numbered in sorted protein-ID order (genome order for prokka locus tags); `genome.gff` rows: contig, L, R, then gene ID |
| dnaStats.pl | `.stats` rows: length, then name |
| introns.pl | splice site: splice score, iso score, then site name |
| island_finder.pl | tandem groups tiled in sorted order (the order numbers the tiled islands; equal-score overlaps go to the lower number); integrase lists and questionable tRNAs sorted |
| resolve3.pl | tandems by start of the first span, then name; `TandemDeoverlap('multi')`: bestSupp, bestScore, questionable, power, then name; the tandem a vertex joins when it touches several (upstream comment: 'Choose one at random') is the first in sorted order; an island's target list (the context in its ID) and the `ints=`/`rejectees=` lists sorted; `resolve3.gff` rows: support, then coordinates |

Every site, by line of the 7e7c0d2 file (`unsorted` = iterations that became `sort keys`, `comparator` = sorts of
hash keys that gained the key as last criterion; `merge.pl`, `tiger.pl` and `tigercore.pl` got the specific rules
above). The hunks of `patches/tiger/13-sorted-tie-breaks.patch` are the complete change.

| script | unsorted | lines | comparator lines |
|---|---|---|---|
| dnaStats.pl | 7 | 20, 24, 106, 132, 133, 138, 142 | 113 |
| introns.pl | 2 | 170, 237 | 107 |
| island_finder.pl | 9 | 120, 248, 267, 300, 301, 343, 429, 493, 494 | - |
| islander.pl | 1 | 37 | - |
| merge.pl | 5 | 71, 88, 104, 112, 121 | 119, 123 |
| relAbun.pl | 1 | 105 | - |
| resolve3.pl | 54 | 48, 148, 149, 195, 236, 237, 277, 278, 317, 332, 338, 352, 369, 375, 376, 398, 418, 464, 466, 471, 484, 488, 494, 498, 511, 522, 534, 535, 538, 550, 551, 563, 564, 567, 570, 595, 597, 598, 601, 674, 688, 713, 822, 827, 856, 868, 922, 949, 994, 995, 1010, 1120, 1136 | 309, 448, 647 |
| rfind.pl | 2 | 24, 134 | - |
| tater.pl | 1 | 112 | 135 |
| tfind.pl | 1 | 37 | - |
| tiger.pl | 7 | 124, 136, 155, 190, 225, 325, 498 | 311 |
| tigercore.pl | 0 |  | 180, 181, 182 |

The patch's own header predates its final extent: it counts 86 `sort keys` sites and calls the two end pairs 1-3 bp
apart. The hunks convert 90 hash iterations (the scanner's 90 iteration sites in 7e7c0d2) and fix its 12 comparators,
and the end pairs differ by 1 bp at the start and 2 bp at the end. The header is left unchanged so that the patch
series stays the one the final runs used (`tools/check_run.py` treats any change under `patches/` as new code).

Hash-seed guard: `bin/run_one_genome.sh` runs the calling steps with `PERL_HASH_SEED=0` and `PERL_PERTURB_KEYS=0`
unless the caller sets them, and records both in `params.tsv` (`perl_hash_seed`, `perl_perturb_keys`; the
`status.tsv` contract is unchanged). With the sorted orders the outputs no longer depend on the seed; the guard keeps
anything the rules do not reach (a hash function that differs between Perl builds, future code) reproducible.

Validation: the seed experiment repeated on the patched code (label `new`, the same 12 genomes and seeds) must give one
output per file and genome across all seeds, the whole output tree included, keep every island the old code called
under every seed and call no island the old code never called (`tools/check_determinism.py --panel`); a calling-only
replicate of all 80 control and methanogen genomes under a second seed must reproduce the final runs file for file
(`--replicate`, `tests/integration/hash_seed_replicate.tsv`).

### Patch 14: ice.pl searches ICE.hmm against the island's proteins

`db/ICE.hmm` holds one protein profile, RepSAv2 (RepSA, the replication protein of actinobacterial integrative and
conjugative elements; no GA/TC/NC cutoffs). Upstream `ice.pl` ran `hmmsearch` of it against the island's nucleotide
sequence, which cannot match, so RepSAv2 was never annotated. ICE typing otherwise counts genes whose top Pfam
annotation (`pfam1`) is one of the 47 families of `db/ICEhmm.txt`; 30 of them are in Pfam-A 25.0, and 17 are not
(Mob_L, ten Pfam-B families, Replic_Relax, RepSAv2, traK/L/P/Q_typeI), so RepSAv2 could only come from `ICE.hmm`.
Patch 14: `ice.pl` annotates the island first (`tater.pl`: prokka genes and proteins, Pfam-A, integrases), searches
`ICE.hmm` against `protein/protein.faa` with `-E 1e-5 --domE 1e-5`, and merges the hits through `tater.pl
-extraDoms`, as upstream intended; the counting and the ICE call rules are unchanged.

Cutoff (E <= 1e-5 per sequence and per domain). Scores with HMMER's filters off, one search per island as `ice.pl`
runs it (`tests/calling/evidence/ice_scores_7234c7c.tsv`): the RepSA proteins of four actinobacterial ICEs
(`tests/calling/ice_positives.tsv`: pSAM2 AJ005260.1 and RepSA loci of three Streptomyces genomes) score E = 1.1e-151
to 2.3e-188 (495.7-616.2 bits); the 4,706 proteins of all 139 islands of the 7234c7c control and methanogen runs score
at best E = 7.2e-3 (4.3 bits; highest bit score 6.8), none at E <= 1e-3. 1e-5 lies about three orders of magnitude
below the best unrelated protein and more than 140 above the weakest positive; at 1e-5 the expected number of chance
hits over the 139 islands is about 1.4e-3. `tests/calling/evidence/ice_negative_controls.tsv` tabulates the same for
the islands of the final runs, and `ice_aice_validation.tsv` compares 7e7c0d2's and the patched `ice.pl` on the
positives (`tools/check_ice_validation.py`). One RepSA gene among the 13-23 genes of these elements does not reach
`ice.pl`'s ICE call thresholds (more than 2 ICE genes, or at least 12 % (up to 10 kb) / more than 7 % of the genes),
so their ICE call stays 0: the patch corrects the ICE gene counts and families (`ICEtot`, `ICEpfams`), not the call
rules.

## Deviations and limits

* L12 asked for `perl -MBio::Perl -e1`; `Bio/Perl.pm` is absent from the validated environment although prokka
  works, so the preflight checks the BioPerl modules the installed prokka actually loads.
* The pre-merge evidence runs use `MI_ALLOW_SCRIPT_SKEW=1`, because the downstream scripts on this branch are the
  pre-contract versions (e.g. `collect_islands.py` without `--genome-list`/`--assembly-info`). The supplementary
  `merged` check runs without it; the full set should be re-run with `all --no-skew` after the merge.
* Following the Extra leaf's interface notice, `--extra-analyses` no longer requires `--gtdb-meta` (L09's
  original fix made that combination a usage error); only the marker-sensitivity survey needs it.
* With `--tiger-mode auto` complete and draft genomes are no longer run in intact mode only, so a re-run of the 73
  June genomes will change island sets (by design: islands across contig breaks and the origin become visible).
* Corrected 2026-10-20: this list said that TIGER's `ice.pl` never finds ICE markers because it searches
  `db/ICE.hmm` against the nucleotide genome. Only `db/ICE.hmm` (one profile, RepSAv2) was affected: the other ICE
  families of `db/ICEhmm.txt` are counted from the Pfam-A annotation, which works (two E. coli islands of the
  7234c7c control run have one ICE gene each, MobA_MobL). Patch 14 fixes the ICE.hmm search; 16 of the 47
  families (Pfam-B and other names absent from Pfam-A 25.0) still cannot be found (*Follow-up patches*).
