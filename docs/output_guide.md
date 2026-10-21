# Interpreting TIGER / Islander output

This guide describes the files a run of `bash run_pipeline.sh` writes and how to read them. Options and the
analyses themselves are described in the [README](../README.md).

## Which file

Read **`islesFinal.gff`** (one per genome, in `per_genome/<gid>/`). It's the final product: Islander's and TIGER's island calls merged, de-overlapped, and classified. The intermediates feed into it and are only needed for tool-specific calls:

- `islander/islander.gff` — Islander's raw tRNA/tmRNA-anchored calls (Islander runs in its own subdirectory, `islander/`).
- `genome.island.merge.gff` — TIGER's raw comparative (ping-pong BLAST) calls. When TIGER finds no integrase in the genome it writes none; the runner then continues with an empty `tiger_no_integrases.gff`.
- `resolve3.gff` — the merged set before typing.

`islesFinal.gff` has one row per row of `resolve3.gff`; a genome whose callers found nothing gets an empty `islesFinal.gff` and the outcome `no_islands`.

## The 9 GFF columns

| Col | Meaning |
|----|---------|
| 1 | replicon (contig) the island sits on |
| 2 | which tool called it: `Islander`, `TIGER`, or `Islander,TIGER` |
| 3 | always `island` |
| 4–5 | left / right coordinate on that replicon (for an island in several segments see `coord`) |
| 6 | TIGER's composite score: the negated `logscore` (log false-positive score) of `resolve3.pl`, so higher values mean a lower false-positive estimate |
| 7 | strand |
| 8 | support relative to the genome's best call: 100 × `supp` / the largest `supp` among the genome's calls. The best-supported island of every genome is 100 by construction, so this is not a confidence measure; `collect_islands.py` exports it as `supp_pct_of_genome_max` |

## Column 9 (the `;`-delimited attributes)

Identity and size: `ID` is named `nickname.size-in-kb.site` (so `NoNick.7.K` is a 7 kb island integrated at a Lys tRNA; `NoNick.27.tbp2` is a 27 kb island at the *tbp2* gene). New runs pass the genome id as nickname, with every character other than letters, digits and `_` replaced by `_`, so ids such as `G0010_i1.7.K` no longer repeat across genomes; runs before that used TIGER's default nickname `NoNick` for every genome. `len` is the size in bp, `coord` the location, `compose` the architecture (`simple`, `cross` = split across contigs, `circle` = spanning the replicon origin).

Mobility gene: `ints` lists the integrase(s) and their coordinates — `Y-Int` = tyrosine integrase, `S-Int`/`S-Core` = serine. An island without a recognizable Y- or S-integrase is rejected (see below). `intLongest` is the longest integrase length (aa).

Integration site: `isleLseq` and `isleRseq` are the attL/attR boundary sequences with flank, `unintSeq` is the attB "empty" site from a reference genome lacking the island, `crossover` is the att direct-repeat length, and `gnm` names an example reference where the island was absent.

Acquired-DNA signals: `foreign`, `housekeep`, `hypoth`, `delta_GC`, `dinuc` — high foreignness, few housekeeping genes, many hypotheticals, and GC/dinucleotide skew relative to the host all indicate the region was acquired. These feed column 6.

Classification: `type` is TIGER's typing from its phage and ICE sub-scores (`phage=`, `ice=`): `Phage1`, `Phage2`, `PhageFil`, `ICE1`, `ICE2`, `PhageICE` or `other`. `collect_islands.py` condenses it to `type_class` `phage`, `phage_ICE`, `ICE` or `other`. TIGER calls few islands ICE (`ICE1`, `ICE2`, `PhageICE`; see [TIGER's ICE typing](#tigers-ice-typing)). `typeok` is the QC'd call, set to **`Reject`** when the island fails QC: crossover ≥ 300 bp (likely a spurious repeat boundary), size < 5 kb (summed over all coordinate segments of `cross` and `circle` islands), or no Y-/S-integrase.

Tandem arrays: `tandem`, `tandem_power`, `tandem_pos` describe whether the island is one of several nested at the same tRNA, and its position in that array.

## Reading confidence

1. **Always filter `typeok != Reject` first** (`collect_islands.py` does; `qc_pass` in its tables).
2. **`source=Islander,TIGER` is the strongest evidence** — an integrase-in-a-tRNA (Islander) and a comparative island-absent reference (TIGER) independently agree on the same locus.
3. Single-tool calls are still good; rank them by raw `supp` and the column-6 score, not by column 8 (which is 100 for every genome's best call). `ref_db_level` and `ref_n_genomes` say how close and how many the references behind a TIGER call were; `--reblast` gives the full per-reference picture.

## Worked example

```
AE004437.1  Islander,TIGER  island  748843  755584  7.582  +  100.00
  ID=NoNick.7.K; supp=18; ints=Y-Int.3:754459-755481; len=6742;
  foreign=1.64; housekeep=5.49; type=other; typeok=other; compose=simple
```

A 6742 bp island in the Halobacterium chromosome, integrated at a Lys tRNA, carrying a tyrosine integrase, with elevated foreignness and low housekeeping-gene content, called by both methods. Column 8 is 100 because it is the genome's best-supported call, not because it is certain; the evidence is the agreement of both callers, `supp=18` and the integrase. A high-confidence integrative element. (The id comes from a run with TIGER's default nickname.)

## Why archaeal islands are usually `type=other`

TIGER's phage typing uses HMM models trained on bacteria. An archaeal island with a clear integrase and foreign composition that doesn't match those models is classified `other`. That is not a quality flag — it's a genuine integrative element that simply isn't classifiable as a prophage from bacterial models. Treat `other` as a real island; reserve scepticism for `typeok=Reject`. TIGER's ICE typing does not work at all as installed (next section), so `other` also includes islands that carry conjugation machinery; use `--classify-mge` for MGE classes.

## TIGER's ICE typing

During typing, TIGER's `makejobs.pl` writes the command `perl ice.pl genome.fa` for each island directory under `Isles/`. `ice.pl` annotates the island (`tater.pl`: prokka genes and proteins, Pfam-A 25.0 with the models' trusted cutoffs, integrases), searches the protein profile of `TIGER/db/ICE.hmm` (RepSAv2, the replication protein of actinobacterial integrative and conjugative elements) against the island's translated genes (`Isles/<island>/protein/protein.faa`; hits at E <= 1e-5 per sequence and per domain, domain table `Isles/<island>/protein/<island>_ICE.domtbl`), and counts the genes whose top annotation (`pfam1`) is one of the 47 ICE families of `TIGER/db/ICEhmm.txt` (`Isles/<island>/ICE.txt`: `ICEtot`, `ICEpfams`, `%ICE`, `ICEcall`). Islands up to 10 kb are `ICE1` with at least 7 ICE genes or 15 % ICE genes and `ICE2` with more than 2 or at least 12 %; longer islands are `ICE1` by the same rule and `ICE2` with more than 2 ICE genes or more than 7 %. Before the follow-up release (TIGER patch 14) `ice.pl` searched `ICE.hmm` against the island's nucleotide sequence, so RepSAv2 was never annotated; the other families were counted as they are now. 16 of the 47 families (Pfam-B profiles and other names absent from Pfam-A 25.0) can never be found, so few islands reach the thresholds.

The MGE classifier (`--classify-mge`) does not depend on it: it calls `ICE` from its own evidence, a mating-pair-formation (MPF / type IV secretion) module of at least two distinct components found in geNomad's and CONJScan's annotations of the island proteins (rule R2), and keeps TIGER's typing as `tiger_type`, a note that never decides a class (`class_vs_tiger_type.tsv` compares the two). Only the classifier's annotation-only fallback (`--annotation-fallback`, which `run_pipeline.sh` does not use) consults TIGER's typing.

## Run records (`logs/`)

| File | Content |
|------|---------|
| `steps.tsv` | `step`, `status`, `rc`, `reason`, `seconds` for every step of this run (below) |
| `versions.tsv` | `component`, `version`, `path`, `needed_by`: every tool, Perl module and Python package the preflight checked (`MISSING` when absent), TIGER's tree state, upstream commit and database state, sha256 of the TIGER entry points, and the pipeline commit |
| `genomes.list` | input files of this run, sorted |
| `genome_check.tsv` | per input: `input`, `gid`, `n_contigs`, `total_bp`, `n50_bp`, `tiger_mode` (the mode that will be used), `mode_reason`, `complete` (1 when every contig is circular per `--assembly-info`), `info_rows` (rows in `--assembly-info`), `error` (empty when the genome is valid) |
| `failed.list` | genomes that did not finish in this run: `gid`, `input`, `outcome`, `log`; rewritten at the start of every run (not cumulative) |
| `calling_exit_codes.tsv` | exit status of `run_one_genome.sh` and input file, for every genome of this run |
| `steps/<step>.log` | output of each step |
| `help/` | `--help` output of each script used, from the interface check |

The `outcome` of `failed.list` is one of `not run`, `exit 0 but marker outcome '<outcome>'`, `failed (outcome <outcome>)`, `configuration error (exit 2)` or `exit <n>`; `log` is the genome's `run.log`.

### Step records (`logs/steps.tsv`)

Status: `OK` (exit 0); `FAILED` (non-zero exit other than 3, or an expected output missing; the run then exits 1); `SKIPPED` (an input the step needs is missing because an earlier step failed or did not run, or an optional input was not given; the reason starts with `input missing:` or names the step that failed); `NOT_APPLICABLE` (the script exited 3 with a `NOT_APPLICABLE:` reason, no island was called in any analysed genome, or the step whose output it needs was not applicable). `rc` is the exit status (`NA` for steps that were not run).

| Step | Requested by | Runs |
|------|--------------|------|
| `preflight` | always | tools, Perl modules, TIGER tree and database, script interfaces, input validation; FAILED stops the run |
| `refdb` | always | combined reference database, or per-taxon databases with `--ref-meta` (`build_tiger_dbs.py`) |
| `refdb_coverage` | `--ref-meta` | recorded only as FAILED, when an input genome has no per-taxon database |
| `calling` | always | `run_one_genome.sh` per genome; FAILED when any genome failed (listed in `failed.list`); SKIPPED when the reference database step failed. The reason counts genomes with islands, without islands and failed |
| `collect` | always | `collect_islands.py` |
| `reblast` | `--reblast` | `island_reblast.py` |
| `cluster` | `--cluster-islands` | `cluster_islands.py` |
| `cluster_outputs` | `--cluster-islands` | recorded only as FAILED, when clustering exited 0 without its family tables |
| `family_occupancy` | `--cluster-islands` + `--reblast` | `family_occupancy.py` |
| `mge_screen` | `--classify-mge` | `run_mge_screen.sh` (geNomad, CheckV, VirSorter2, CONJScan) |
| `archaeal_replication` | `--classify-mge` | `archaeal_replication.py` (attached-reference replication screen) for `-t A`, before `classify_mge`; NOT_APPLICABLE for `-t B/M/G` |
| `replication_arcogs_search` | `--replication-arcogs` | `island_replication_arcogs.py` without classification, into `results/replication_arcogs_search/`, for `-t A` with `--classify-mge`, before `classify_mge`; NOT_APPLICABLE for `-t B/M/G` or without `--classify-mge` |
| `classify_mge` | `--classify-mge` | `classify_and_analyze_islands.py`; FAILED when the screen exited 0 without geNomad gene tables |
| `defense` | `--defensefinder` + `--gff-dir` | `defense_islands.py` |
| `replication_arcogs` | `--replication-arcogs` | `island_replication_arcogs.py` |
| `annotate_cargo` | `--annotate-cargo` | `annotate_cargo.sh` |
| `tree` | `--tree` | `genome_distance.py` |
| `compare` | `--compare` | `compare_groups.py` |
| `adaptive_cargo` | `--compare` | `adaptive_cargo.py` |
| `rda` | `--rda` | `island_rda.py` |
| `betadiv` | `--betadiv` | `island_betadiv.py` |
| `phylo` | `--phylo` + `--cluster-islands` | `island_phylo.py` |
| `crispr` | `--crispr` | `run_crispr.sh` |
| `marker_sensitivity` | `--extra-analyses` | `island_marker_sensitivity.py`; SKIPPED without `--gtdb-meta` |
| `genome_ecology` | `--extra-analyses` | `island_genome_ecology.py` |
| `mge_cooccurrence` | `--extra-analyses` | `island_mge_cooccurrence.py` |
| `phylo_signal` | `--extra-analyses` + `--phylo` | `island_phylo_signal.py` |
| `plots` | unless `--no-plots` | `plot_islands.py` |

Steps that need islands are NOT_APPLICABLE when no island was called in any analysed genome and SKIPPED when `collect` did not succeed. Steps that need island families are SKIPPED when clustering failed and NOT_APPLICABLE when it was not applicable; the extra analyses are SKIPPED when `classify_mge` did not succeed and NOT_APPLICABLE when it was not applicable.

## Per-genome directory (`per_genome/<gid>/`)

| File | Content |
|------|---------|
| `status.tsv` | done marker (`key`/`value`), written atomically as the last action of the genome run |
| `params.tsv` | the inputs that determine the result; a restart reuses the genome only when they are unchanged |
| `reference_db.tsv` | the reference database the genome was called against |
| `run.log` | all tool output |
| `genome.fa` | staged, decompressed assembly (TIGER requires this name) |
| `islander/` | Islander's own working directory (`genome.fa` is a link to `../genome.fa`; `islander.gff`) |
| `genome.circle`, `genome.replicons` | per-contig circularity and replicon types from `--assembly-info` (when the genome has rows there) |
| `loo_db.*` | leave-one-out alias of the reference database |
| `genome.island.merge.gff`, `resolve3.gff`, `islesFinal.gff` | TIGER calls, merged calls, final typed calls |
| `genome.gff`, `genome.stats`, `isles.fa`, `Isles/` | TIGER's annotation, per-replicon statistics and island sequences (`isles.fa` and `Isles/` include rejected calls) |

`status.tsv` keys, in order: `gid`, `input`, `tax`, `nickname`, `tiger_mode` (the mode actually used), `rc_islander`, `rc_tiger`, `rc_resolve`, `rc_typing` (exit codes; `NA` = not run, which never counts as success), `n_islands` (rows of `islesFinal.gff`, rejected calls included), `outcome`, `finished_at`, `pipeline_commit`. `outcome` is `ok` (at least one row in `islesFinal.gff`), `no_islands` (every step exited 0 and there is no island) or `failed` (a step exited non-zero, a required output is missing, or `islesFinal.gff` and `resolve3.gff` differ in row count). A genome is finished only with `ok` or `no_islands`.

`params.tsv` keys: `input`, `input_sha256`, `tax`, `nickname`, `tiger_mode`, `resolve_logic`, `leave_one_out`, `refdb_digest`, `assembly_info_digest`, `tiger_code`, `perl_hash_seed`, `perl_perturb_keys` (the `PERL_HASH_SEED` and `PERL_PERTURB_KEYS` the calling steps ran with: 0 and 0 unless the caller set them; TIGER's output does not depend on them since TIGER patch 13, and a changed value makes a restart re-run the genome).

`reference_db.tsv` keys: `db_source` (`combined` or `per_taxon`), `db_prefix`, `db_level`, `db_taxon`, `n_ref_genomes` (reference genomes other than the query), `db_manifest`, `query_in_db`, `n_db_sequences`, `n_loo_removed`, `refdb_used` (the database or leave-one-out alias TIGER searched).

## Aggregating across the batch

`collect_islands.py` reads, for every genome in the input list (`logs/genomes.list`, never the directories it happens to find), `status.tsv`, `reference_db.tsv`, `islesFinal.gff`, `genome.gff`, `genome.stats` and `genome.fa`, applies the `typeok != Reject` filter, and writes:

- **island_calls.tsv** — one row per QC-passing island: `genome`, `accession`, `island_uid` (= `accession__island_id`, the unique key), `island_id` (TIGER's id with `|` replaced by `_`), `tiger_island_id` (TIGER's original id), `replicon`, `start`, `end`, `strand`, `length_bp`, `score`, `supp_pct_of_genome_max` (column 8; formerly `pct_support`), `supp`, `source`/`source_class` (`both`, `Islander`, `TIGER`), `type`/`type_class`, `site`/`site_class` (`tRNA/tmRNA`, `protein/other`, `mixed`), `integrase_type`, `integrase`, `compose`, `crossover`, the foreignness scores, tandem position, `example_ref`, `coord`, the raw `phage_score`/`ice_score` and further TIGER fields, the gene-content summary (`n_features`, `n_genes` = CDS + RNA genes, `n_cds`, `n_rna_genes`, `n_trna_genes`, `n_rrna_genes`, `n_integrase`, `n_transposase`, `n_hypothetical` = hypothetical CDS, `functional_tags`), `qc_pass`, `seq_in_fasta`, and the reference database of the genome: `ref_db_source`, `ref_db_level`, `ref_db_taxon`, `ref_n_genomes` (`NA` for genomes without `reference_db.tsv`). `--classify-mge` adds `mge_class`, `mge_confidence`, `decision_rule`, `genomad_call`, `genomad_confident`, `genomad_argmax` and the plasmid / ICE evidence scores.
- **island_summary_per_genome.tsv** (the genome table) — one row per input genome: `status` (below), counts by type, source and site (`n_islands`, `n_phage`, `n_phage_ICE`, `n_ICE`, `n_other`, `n_islander_only`, `n_tiger_only`, `n_both`, `n_inferred`, `n_tRNA_site`, `n_protein_site`, `n_mixed_site`; every QC-passing island is in exactly one caller column: `n_inferred` counts islands that TIGER's resolve3.pl infers across a contig break or the origin (source `Inferred`, `-cross` mode)), `n_rejected`, `total_island_bp`, `genome_length_bp`, `n_replicons`, `n_contigs`, `n50_bp`, `islands_per_Mb` and `pct_genome_in_islands` (descriptive only), `tiger_mode`, `status_source`, `status_reason`, `rc_islander`, `rc_tiger`, `rc_resolve`, `rc_typing`, and `ref_db_source`, `ref_db_level`, `ref_db_taxon`, `ref_n_genomes`.
- **island_genes.tsv** — the cargo: one row per (island, gene), from `genome.gff` features whose midpoint falls inside the island, with `island_uid`, product (URL-unescaped), `pfam` and `pfam_all` (every Pfam domain), `cog`, the TIGER `annot` label, `category` and `category_evidence`.
- **replicon_summary.tsv** — per replicon of every analysed genome, zero-island genomes included: `replicon_length_bp`, `gc_pct`, `replicon_type` with `replicon_type_source` (`assembly_info`, `tiger` or `none`), `circular`, `tiger_replicon_type`, island count, island bp and % of the replicon in islands.
- **genomes_without_islesFinal.txt** — genomes to resubmit: status `failed` or `not_run`. Genomes that finished without islands are no longer listed.

Genome `status`: `ok` (finished, at least one QC-passing island), `no_islands` (finished, no QC-passing island; rejected calls are counted in `n_rejected`), `failed` (a tool exited non-zero or a required output is missing) or `not_run` (no completion record). `status_source` is `marker` (`status.tsv`), `run.log` (the completion line of runs made before the done marker existed, such as the June 2026 run) or `none`; `status_reason` says why. The statuses `completed` and `MISSING_islesFinal` of the June version no longer exist. Every downstream analysis uses the genomes with status `ok` or `no_islands`.

Cargo categories (`category`, and the island-level `functional_tags`) come, in this order, from TIGER's own `annot=` labels (`integrase`, `integron-integrase`, `transposase`, `recombinase`), a curated panel of Pfam families of the Pfam release TIGER searches (every `pfam1..pfamN` domain of the protein is checked), and whole-word product rules. The codes are `RM` (restriction-modification), `TA` (toxin-antitoxin), `CAS` (CRISPR-associated), `CONJ` (conjugation machinery), `MOB` (relaxase/mobilisation), `REP` (replication initiator) and `PAR` (partition); anything else is `hypothetical` or `other`. `category_evidence` is `annot:<label>`, `pfam:<name>(<accession>)` (with `+adjacent_toxin:<gene>(<toxin family>)` for the AbrB/MazE-fold antitoxin family `SpoVT_AbrB`, which counts as `TA` only next to a toxin gene on the same strand) or `product:<rule>`. A `REP` or `PAR` tag is a gene-family call, not by itself evidence of a plasmid.

```bash
python3 bin/collect_islands.py \
    --outbase OUT/per_genome --genome-list OUT/logs/genomes.list \
    --out-table island_calls.tsv \
    --out-summary island_summary_per_genome.tsv \
    --out-genes island_genes.tsv \
    --out-replicons replicon_summary.tsv \
    --out-missing genomes_without_islesFinal.txt \
    --fasta island_sequences.fna
# --include-rejects keeps Reject rows (qc_pass=0, never counted as islands); --with-seqs adds attL/attB/attR
# columns; --assembly-info gives replicon types; --no-genes / --no-stats skip the genome.gff / genome.stats reads.
```

## Island sequences

`--fasta island_sequences.fna` writes the full nucleotide sequence of each QC-passing island into one multi-FASTA, pulled from each genome's `genome.fa` using the island `coord` field — so it correctly handles `cross` islands (segments on two contigs, concatenated) and `circle` islands (spanning the origin), and reverse-complements minus-strand islands (full IUPAC complement). Each header is the `island_uid`, followed by `replicon=`, `loc=`, `strand=`, `type=`, `source=`, `len=` and `compose=`.

TIGER also writes island sequences itself during typing, if you want them per genome without re-extraction: `<genome_dir>/isles.fa` (all islands for that genome) and `<genome_dir>/Isles/<island_id>/genome.fa` (one file per island). Those include the rejected calls, so for the clean QC-passing set prefer the `--fasta` output above. The att (integration-site) sequences are separate — `--with-seqs` adds the `attL`/`attB`/`attR` columns to the table.

For the host-genome island landscape: keep `typeok != Reject`, then break down by `type_class`, by `source_class` (both / Islander / TIGER), and by `site_class` (tRNA vs protein), and relate each host's island load to its genome size with the count model the pipeline uses (`bio_10_load_vs_genome_size`).

## Island presence/absence across the reference set

`islesFinal.gff` names only ONE island-absent reference (`gnm`/`example_ref`). `island_reblast.py` (`--reblast`) gives the full picture: for each island it extracts the flanks immediately left (upstream of the first base) and right (downstream of the last base) of the island from the host `genome.fa`, in island orientation (multi-segment coordinates handled; flanks wrap around the origin of contigs known to be circular), BLASTs them against the host's reference database (the `ref_db` TIGER recorded, i.e. the leave-one-out database; resolved under `per_genome/` when the recorded path no longer exists), maps every BLAST subject to its reference genome (`<accession>__<contig>`), and makes one call per (island, reference genome) from the best co-oriented flank pair on one contig:

| status | rule | `site_state` |
|--------|------|--------------|
| `island_absent` | flank gap ≤ `--gap-max` (1000 bp; overlap up to `--max-overlap`, 300 bp) | `empty` |
| `interrupted_same_size` | gap / island length within `--same-size` (0.8–1.25): the only carriage-like class | `occupied_same_size` |
| `other_insertion` | any other gap ≤ `--max-isle` (200 kb) | `occupied_other` |
| `rearranged` | gap > `--max-isle`, or co-oriented flanks in the wrong order | `uninformative` |
| `inverted` | flanks on opposite strands | `uninformative` |
| `overlap` | flank hits overlap by more than `--max-overlap` | `uninformative` |
| `split_by_contig_break` | both flanks found, but only on different contigs of the reference | `uninformative` |
| `one_flank_only(L)` / `one_flank_only(R)` | one flank found | `uninformative` |
| `no_hit` | reference genome in the database without a flank hit | `uninformative` |

The June version's single class `interrupted` no longer exists. When the reference contig is circular (`--assembly-info`, or `tiger_mode` `circleOrigin` in the genome table) the pair may span the origin (`gap_wraps_origin=yes`). Hits on the island's own genome are dropped and counted (`n_self_hits_dropped`).

Outputs (in `results/` with `--reblast`):

- `island_reference_status.tsv` — one row per (island, reference genome): `island_uid`, `ref_accession`, `ref_contig`, `status`, `site_state`, `gap_bp`, `gap_over_island_len`, `gap_wraps_origin`, `ref_gap_start`, `ref_gap_end`, per-flank identity, coverage and coordinates, `ref_same_species`, `notes`.
- `island_presence_absence.tsv` — one row per island: `status` (`ok`, or why the island could not be classified: `skipped_*`, or `blast_failed`, `db_missing`, `subject_unresolved` with blank counts and the error in `status_reason`), counts of reference **genomes** per class (`n_ref_genomes_in_db`, `n_ref_genomes_hit`, `n_ref_genomes_both_flanks`, `n_island_absent`, `n_interrupted_same_size`, `n_other_insertion`, `n_rearranged`, `n_inverted_or_overlap`, `n_split_by_contig_break`, `n_one_flank_only`, `n_no_hit`), the complete lists `island_absent_refs` and `same_size_insertion_refs`, and the range of `n_island_absent` over the threshold grid. With `--compare`, counts are also split into same- and cross-species references.
- `island_presence_absence_sensitivity.tsv` — every island re-classified over a threshold grid (`--grid`; identity 85/90/95%, coverage 0.3/0.5/0.8, gap 250/1000/2000 bp, minimum flank 200/1000 bp): class counts and agreement with the default call per grid point and stratum. The defaults are not tuned values, so check how the counts you use depend on them.
- `island_presence_absence_flank_identity.tsv` — flank-hit identity quantiles and the fraction below the identity cut-off, overall and, with `--compare`, for same- and cross-species references.

A BLAST failure, a missing database or an unresolvable subject is never recorded as zero hits: the script finishes all genomes and exits 1, and the step is FAILED. An island table without islands gives header-only tables and NOT_APPLICABLE. `blastn` runs with one thread per call by default (`--reblast-threads`).

```bash
python3 bin/island_reblast.py \
    --islands results/island_calls.tsv --outbase OUT/per_genome \
    --genome-table results/island_summary_per_genome.tsv \
    --out-status island_reference_status.tsv \
    --out-summary island_presence_absence.tsv
# defaults: --flank 2000, --min-flank 200, --gap-max 1000, --max-overlap 300, --same-size 0.8,1.25,
# --max-isle 200000, --min-pident 90, --min-cov 0.5, --threads 1, --jobs 1, --blast-timeout 3600
```

## MGE classes (`--classify-mge`)

`results/island_mge_analysis/island_mge_classification.tsv` has one row per island (`island_uid`, `accession`, `island_id`, `tiger_island_id`) with `mge_class`, `mge_class_label`, `mge_confidence` (`strong` or `provisional`), `decision_rule` and `classification_method`:

| `mge_class` | rule | definition |
|-------------|------|------------|
| `virus` | R1b, R4 | virion module (major capsid + large terminase or portal, distinct genes) without a qualifying plasmid module (R1b; strong when complete with a tail gene or corroborated by another tool); or, without a module, geNomad confidently virus with a virus hallmark, or 2 of 3 tools agreeing (R4; always provisional for archaea) |
| `phage_plasmid` | R1a | virion module + plasmid replication module + geNomad plasmid score ≥ chromosome score; strong with Rep and Par genes and a complete or corroborated virion module |
| `ICE` | R2 | mating-pair-formation (MPF / T4SS) module: ≥ 2 distinct T4SS components on distinct genes; strong with a relaxase or a type IV coupling protein |
| `IME` | R5 | relaxase without an MPF module (integrative mobilizable element; such islands were called `ICE` in the June version) |
| `plasmid` | R3 | plasmid replication module (plasmid-specific Rep gene or geNomad plasmid hallmark that is neither a conjugation gene nor the island integrase), no virion or MPF module, geNomad plasmid score ≥ chromosome score |
| `plasmid_score_only` | R6 | label "plasmid-like (score only)": geNomad confidently plasmid without any plasmid replication gene; always provisional; a class of its own, kept out of the plasmid tables, figures and `sequences/islands_plasmid.fna` |
| `other` | R7 | no MGE module or signal; strong only when geNomad is confidently chromosome and ≥ 50% of the genes are annotated |
| `unclassified` | R0 | no geNomad record for the island; excluded from tests |

Other columns: the component flags and the genes behind them (`capsid`, `terminase`, `portal`, `tail`, `virion_module`, `virion_full`, `rep_gene`, `par_gene`, `plasmid_hallmark`, `plasmid_hallmark_nonconj`, `plasmid_hallmark_annotations`, `plasmid_module`, `plasmid_support`, `relaxase`, `relaxase_evidence`, `t4cp`, `mpf_components`, `n_mpf_components`, `conj_full` — which, with `relaxase`, replaces the June columns `conjugation` and `t4ss` — `integrase_genes`, `n_plasmid_markers`, `n_plasmid_markers_integrase`); geNomad results (`genomad_argmax`, `genomad_argmax_score`, `genomad_confident`, `genomad_call` — blank unless geNomad is confident — `genomad_score_type`, provirus regions); corroboration (`cv_viral`, `vs2_viral`, `genomad_viral`, `n_corroborations`); `annotation_coverage`; the evidence layers `plasmid_evidence_score`/`_tier` and `ice_evidence_score`/`_tier` (distinct genes; no integrase layer), `ice_completeness`, `mobility` (never "non-mobilizable": without a relaxase it reads "no relaxase detected"), `rep_family`; and `tiger_type`, TIGER's own typing as a note. `classification_criteria.md` states the rules and thresholds of the run, generated from the rule table the code applies, and how many calls were reproduced from the written table; `gene_evidence.tsv` gives the typing of every gene; `per_genome_class_counts.tsv` has every analysed genome (`status`, `n_islands`, one count column per class).

## MGE categories and evidence tiers (`--classify-mge`)

Alongside the legacy classes above (unchanged, still used by the downstream analyses), `island_mge_classification.tsv` assigns each island a mechanism-defined category with an ordinal evidence tier. The rules are in [mge_tier_criteria.md](mge_tier_criteria.md) (generated from the classifier's rule table; a copy is written to `results/island_mge_analysis/mge_tier_criteria.md`), the calibration of the archaeal screen in [archaeal_replication_calibration.md](archaeal_replication_calibration.md), the validation on decoys and archaeal positives in [tier_validation.md](tier_validation.md). `island_calls.tsv` gets `mge_category` and `mge_tier`; `results/island_mge_analysis/mge_category_summary.tsv` counts islands per category, tier and rule.

| column | content |
|--------|---------|
| `mge_category` | `provirus`, `phage_plasmid`, `integrated_plasmid`, `ICE`, `IME`; `unclassified` (screened, no rule applies; score-only evidence never defines a category); `not_screened` (no geNomad record) |
| `mge_tier` | `1` (strong), `2` (moderate), `3` (weak); empty for `unclassified` and `not_screened` |
| `mge_tier_label` | `Tier 1 (strong)`, `Tier 2 (moderate)`, `Tier 3 (weak)`, `no MGE module`, `not screened` |
| `mge_tier_rule` | the rule that set category and tier: `PP1`-`PP2`, `PV1`-`PV3`, `ICE1`-`ICE3`, `IP1`-`IP3`, `IME1`-`IME3`, `U`, `NS` |
| `mge_secondary_modules` | the other categories whose rules also apply, `category:T<tier>(rule)`; the island's category is the one with the best tier (ties: phage_plasmid, provirus, ICE, integrated_plasmid, IME, signal-only provirus) |
| `mge_evidence_lines` | the evidence lines present: virion module (complete or partial), each virus tool, CheckV Medium or better, viral signal, Rep (with its sources), Par, plasmid hallmark, replicon module, archaeal extra copy, plasmid score above or equal to the chromosome score, plasmid-marker homology, host-type replication arCOGs (supporting only), relaxase (with its evidence), T4CP, number of MPF components, element evidence |
| `mge_flags` | `plasmid_score_only`, `multi_module`, `plasmid_score_below_chromosome`, `boundaries_inferred`, `archaeal_virus_reference_gap`, `archaeal_conjugation_reference_gap`, `annotation_fallback` |
| `provirus_state` | `intact` (complete virion module and CheckV Medium or better), `partial`, `signal only`; provirus and phage_plasmid only |
| `element_evidence` | `TIGER empty site`, `Islander tRNA/tmRNA site` (both count as element evidence), or `inferred by TIGER island resolution`, followed by the target-site class |
| `tiger_typing_support` | whether TIGER's own phage/ICE typing agrees with the category: `agrees (TIGER <type>)`, `differs (TIGER <type>)`, `TIGER other (no typing)`, `TIGER reject`, `not typed`; reported, not used by the rules |
| `tier_virion_genes`, `tier_rep_genes`, `tier_par_genes`, `tier_conjugation_genes` | the genes behind the tier modules after merging geNomad, TIGER Pfam and (archaea) the archaeal screens; geNomad gene names, or `prokka:<locus>` for a gene without a geNomad counterpart; `tier_rep_genes` lists each gene's sources (`genomad`, `tiger_pfam`, `archrep:<family>`, `arcog:<arCOG>`) |
| `tiger_pfam_components` | island genes typed from TIGER's Pfam annotation (Pfam 25.0 names mapped through `refs/tiger_pfam/pfam25_names.tsv`), `gene=component`; every input domain |
| `archaeal_searches` | the archaeal searches used and their thresholds; `not applicable (bacterial input)` for `-t B/M/G` |
| `archrep_status` | `searched`, `no island proteins`, `no proteome`, `island not in the screen output`, `not run`, `not applicable (bacterial input)` |
| `archrep_credited_genes` | island genes credited by the attached-reference screen, `gene=family|protein type|outcome` |
| `archrep_paralog_genes` | island hits of paralog-prone families (Orc1/Cdc6, MCM and the families classed with them) with their outcome: extra copy credited, below the identity cutoff, closer to a host copy, or sole copy |
| `arcog_replication_genes` | replication-arCOG hits of the island (`gene=arCOG|tier|subsystem`); plasmid/viral-tier arCOGs other than casposon PolB count as replication genes, core and associated arCOGs are supporting evidence only |

Archaeal inputs (`-t A`) also get `results/archaeal_replication/` (`archrep_hits.tsv`: every accepted protein with its best reference, scores, coverage, identity and paralog outcome; `archrep_host_copies.tsv`: accepted copies per genome and family on and off islands; `archrep_islands.tsv`; `archrep_manifest.tsv`: reference and configuration checksums, thresholds, commit) and, with `--replication-arcogs`, `results/replication_arcogs_search/` (the arCOG search run before classification; the enrichment step after classification still writes `results/replication_arcogs/`).

## Other result directories

| Directory | Written by | Described in |
|-----------|-----------|--------------|
| `results/families/` | `cluster_islands.py` | [README: Island families](../README.md#island-families) |
| `results/family_occupancy/` | `family_occupancy.py` | [README: Comparative analyses](../README.md#comparative-analyses-within--between-species-conditions--geography) |
| `results/mge/`, `results/island_mge_analysis/` | `run_mge_screen.sh`, `classify_and_analyze_islands.py` | [README: Classifying islands](../README.md#classifying-islands-into-mge-classes) |
| `results/archaeal_replication/`, `results/replication_arcogs_search/` | `archaeal_replication.py`, `island_replication_arcogs.py` (`-t A`) | [MGE categories and evidence tiers](#mge-categories-and-evidence-tiers---classify-mge) |
| `results/defense_islands/` | `defense_islands.py` | [README: defense systems](../README.md#islands-in-the-context-of-defense-systems) |
| `results/curated_cargo.tsv`, `results/cargo_raw/`, `results/replication_arcogs/` | `annotate_cargo.sh`, `island_replication_arcogs.py` | [README: curated cargo](../README.md#curated-cargo-and-dna-replication-arcogs) |
| `results/extra_analyses/` | the four extra-analysis scripts | [README: Extra analyses](../README.md#extra-analyses) |
| `compare/` | `compare_groups.py`, `adaptive_cargo.py`, `island_rda.py`, `island_betadiv.py`, `island_phylo.py`, `run_crispr.sh` | [README: Comparative analyses](../README.md#comparative-analyses-within--between-species-conditions--geography) and [analysis_plan.md](analysis_plan.md) |
