# Aggregation fixes: collect_islands.py, island_reblast.py, plot_islands.py, plot_extras.py

Leaf `aggregation`, contract revision 1. Findings: CC-11, CC-12, CC-13, CC-14, CC-15, CC-16, CC-17, CC-18,
CC-19, CC-20, CC-21, CC-22, CC-28, CC-29, CC-30, CC-31, CC-32, CC-33, L11. Per-finding records:
`resolutions/aggregation.json`; tests: `tests/aggregation/`; baseline-versus-fixed outcomes of every test:
`tests/aggregation/evidence/baseline_vs_fixed.tsv` (produced by `tests/aggregation/baseline_check.py`); the
fixed scripts on the complete June output (73 genomes, real BLAST+, production environment on morty) compared
with the June tables: `tests/aggregation/evidence/june_validation_morty.tsv` (`tests/aggregation/june_validation_job.sh`,
`tests/aggregation/june_validation.py`).

## 1. collect_islands.py

### Genome universe and genome table (CC-14; contract 2)
- The genome table (`--out-summary`, `results/island_summary_per_genome.tsv`) has one row per genome of the
  input list, `--genome-list` (the pipeline's `logs/genomes.list`; default `<outbase>/../logs/genomes.list`).
  Subdirectories of `--outbase` that are not listed are ignored with a warning. Without any list the old
  directory scan is used, with a deprecation warning. `--outbase` is now required (no project default).
- `status` is `ok` (completed, at least one QC-passing island), `no_islands` (completed, zero QC-passing
  islands), `failed` (a tool exited non-zero or a required output is missing) or `not_run` (no completion
  record). `MISSING_islesFinal` and `completed` no longer exist.
- `status_source` records what the status rests on: `marker` (`per_genome/<gid>/status.tsv`, contract 2.1;
  keys, gid, exit codes, islesFinal.gff presence and the island count are validated), `run.log` (runs made
  before the marker existed, such as the June run: the last `=== <gid> done ... (rc islander=.. tiger=..
  resolve=.. typing=..)` line, the 'no islands from either caller' note, Islander's exit-0 'failed with error
  message' lines and `[<gid>] ERROR:` lines) or `none`. A genome is never `no_islands` without a completion
  record. `status_reason` says why, and `rc_islander`, `rc_tiger`, `rc_resolve` and `rc_typing` carry the exit codes.
- New genome-table columns: `n_mixed_site`, `n_contigs`, `n50_bp`, `tiger_mode`, `status_source`,
  `status_reason`, `rc_*`. `genomes_without_islesFinal.txt` (`--out-missing`) lists the genomes to resubmit
  (status `failed` or `not_run`), so zero-island genomes are no longer re-run on every restart.
- Integration addendum (CC-24, Calling's finding): the genome table and `island_calls.tsv` end with
  `ref_db_source, ref_db_level, ref_db_taxon, ref_n_genomes` from `per_genome/<gid>/reference_db.tsv` (`NA` when
  absent), so calls from genus-level or sparse reference DBs can be flagged.

### Island identity (contract 1; CC-16)
- Every per-island table carries `accession`, `island_id` and `island_uid = accession__island_id`. Island
  FASTA headers (`--fasta`) are the island_uid.
- TIGER writes `|` into island IDs (28 of the 76 June islands, e.g. `NoNick.56.HYP|DUF11`). BLAST treats `|`
  as a seq-id separator and `mi_common.keys` rejects it, so `island_id` is TIGER's ID with `|` replaced by
  `_`. That is TIGER's own convention: its `idok` attribute. The original ID is kept in `tiger_island_id`.
- The integration site is parsed from TIGER's `gnmok` and `idok` attributes, not from the nickname's shape.
  `site_class` recognises every tRNA code of TIGER's aa lookup, including `O` (Pyl) and `?` (undetermined), as
  well as comma lists, and reports `mixed` when a list combines tRNA and protein sites. Island sequences use a full IUPAC
  reverse complement.

### Support column (CC-11)
- islesFinal column 8 is `100 * supp / (largest supp among the genome's own calls)`. It is exported as
  `supp_pct_of_genome_max` (formerly `pct_support`). The best island of every genome is 100 by construction,
  so it is not a support measure: use raw `supp`.

### Cargo categories (CC-12)
- `island_genes.tsv` `category` is assigned from three sources, in order:
  1. TIGER's own `annot=` call: `integrase`, `integron-integrase`, `transposase` (Tnp_*), or `recombinase`
     (a site-specific recombinase that TIGER does not call an integrase).
  2. A curated panel of 236 Pfam families from the Pfam release TIGER searches (Pfam 25.0 Pfam-A.hmm,
     12,273 families; md5 3aa7a68c6094ec453ac951ea0b379647). Every `pfam1..pfamN` domain of the protein is
     checked, not only the first.
  3. Whole-word product rules (`mi_common.match`, word boundaries).
  Anything else is `hypothetical` or `other`.
- Codes: `RM` (restriction-modification), `TA` (toxin-antitoxin), `CAS` (CRISPR-associated), `CONJ`
  (conjugation machinery), `MOB` (relaxase/mobilisation), `REP` (replication initiator), `PAR`
  (ParA/ParB-family partition). Labels are in `collect_islands.CATEGORY_LABELS`. The codes contain no
  keyword that a downstream substring scan could match (for example 'conjugation' or 'plasmid'). A REP or PAR
  tag is a gene-family call, not by itself evidence of a plasmid.
- The SpoVT/AbrB antitoxin domain (PF04014) is also a general transcription-regulator fold. It counts as `TA`
  only when the neighbouring CDS of the same island is a TA toxin (same strand, at most 150 bp apart).
- Look-alike families are deliberately not in the panel: ResIII (PF04851), Methyltransf_11 (PF08241),
  SpoU_methylase (PF00588), UPF0020 (PF01170), Fic (PF02661), CbiA (PF01656), Cas1p (PF07779), CAS_CSE1
  (PF03378), RAMP (PF04901), PIN_2 (PF10130) and MutH (PF02976).
- `tests/aggregation/data/pfam25_panel_names.tsv` records the panel-to-release check: 237 names OK (the 236
  panel families plus SpoVT_AbrB) and 11 excluded look-alikes. `test_pfam_panel_matches_tiger_release`
  re-checks the panel against that file.
- New gene columns: `island_uid`, `category_evidence`, `pfam_all`, `cog`. Evidence strings are
  `annot:<label>`, `pfam:<name>(<accession>)` or `product:<rule>`. `;also:<codes>` lists the other categories
  the gene matched, and the conditional TA call is `pfam:SpoVT_AbrB(PF04014)+adjacent_toxin:<gene>(<family>)`.
  Products are URL-unescaped (`%2C` becomes `,`).

### Feature counts and replicon rows (CC-13, CC-15)
- Per-island counts: `n_features`, `n_genes` (CDS + RNA genes, not repeat regions), `n_cds`, `n_rna_genes`,
  `n_trna_genes` (tRNA and tmRNA only), `n_rrna_genes`, `n_integrase`, `n_transposase`, `n_hypothetical`
  (CDS only).
- With `--include-rejects`, rejected islands are written with `qc_pass=0`. They are counted in `n_rejected`
  and never in `n_islands`, island bp or the per-replicon tallies.
- `replicon_summary.tsv` has a row for every replicon of every analysed genome, including zero-island and
  reject-only genomes. genome.fa is read once per genome, so GC is never blank. Columns `replicon_type`,
  `replicon_type_source` (`assembly_info` or `tiger`), `circular` and `tiger_replicon_type` are new. With
  `--assembly-info` (`accession, contig, circular (Y/N)[, replicon_type]`), the type and circularity come
  from that table instead of TIGER's size rule (L05, CC-34).
- All outputs are removed at start and written atomically (contract 6).

## 2. island_reblast.py

### What is classified (CC-17, CC-18, CC-20)
- Flanks are extracted in island orientation: L is upstream of the island's first base, R downstream of its
  last base. Multi-segment (cross/circle) coordinates are handled, and flanks wrap around the origin of query
  contigs known to be circular.
- Every BLAST subject is mapped to its reference genome:
  - Subject ids `<accession>__<contig>` (contract 1) are mapped directly.
  - DBs built before contig renaming need `--subject-map FILE` (subject, accession) or
    `--subject-map-from-outbase`, which maps contig ids through the genome.fa files under `--outbase`.
  - An unresolvable subject is status `subject_unresolved` (exit 1).
  - Hits on the island's own genome are dropped and reported (`n_self_hits_dropped`).
- One classification is made per (island, reference genome). Among HSP pairs on the same contig, the L/R
  pair is chosen jointly: co-oriented, in the order an uninterrupted locus implies (L before R on the plus
  strand, R before L on the minus strand), with the smallest gap.

| status | rule |
|---|---|
| `island_absent` | gap <= `--gap-max` (1000), overlap up to `--max-overlap` (300) allowed (site empty) |
| `interrupted_same_size` | gap / island length within `--same-size` (0.8-1.25): the only carriage-like class |
| `other_insertion` | any other gap <= `--max-isle` (200 kb) |
| `rearranged` | gap > `--max-isle`, or co-oriented flanks in the wrong order (on a contig not known to be circular, the wrap-around gap is given in `notes`) |
| `inverted` | flanks on opposite strands |
| `overlap` | flank hits overlap by more than `--max-overlap` |
| `split_by_contig_break` | both flanks found, but only on different contigs of the reference |
| `one_flank_only(L)` / `one_flank_only(R)` | one flank found |
| `no_hit` | reference in the DB (blastdbcmd member list) without a flank hit |

- `site_state` condenses these to `empty`, `occupied_same_size`, `occupied_other` or `uninformative`. The old
  status `interrupted` no longer exists.
- Circular references: when the subject contig is circular (`--assembly-info`, or `--genome-table`
  `tiger_mode` `circleOrigin`), the pair may span the origin, and `gap_wraps_origin=yes` is reported. The
  June case is NoNick.57.HYP of G0065_i2 and G0363_i4 against G0174_i2_c1: the gap was 2,047,605 bp
  ('interrupted') and is 10,403 bp across the origin (`other_insertion`).
- Status table columns (one row per island x reference genome): `island_uid, island_id, genome, accession,
  ref_accession, ref_subject, ref_contig, status, site_state, gap_bp, gap_over_island_len, gap_wraps_origin,
  ref_gap_start, ref_gap_end, island_len, flank_bp, l_flank_bp, r_flank_bp, l_subject, r_subject,
  subject_len, subject_circular, l_pident, l_cov, r_pident, r_cov, l_sstart, l_send, r_sstart, r_send,
  n_l_hsps, n_r_hsps, ref_same_species, notes`.
- Summary (one row per island) adds `status`, `status_reason`, counts of reference **genomes** per class
  (`n_ref_genomes_in_db`, `n_ref_genomes_hit`, `n_ref_genomes_both_flanks`, `n_island_absent`,
  `n_interrupted_same_size`, `n_other_insertion`, `n_rearranged`, `n_inverted_or_overlap`,
  `n_split_by_contig_break`, `n_one_flank_only`, `n_no_hit`, `n_self_hits_dropped`), species strata, grid
  range, and the complete `island_absent_refs` and `same_size_insertion_refs` lists (CC-22; `--max-list` is
  deprecated and ignored). `n_subjects_both_flanks` and `n_interrupted` are gone.

### Thresholds (CC-19)
- The defaults (90% identity, 50% query coverage, 1-kb gap, 2-kb flanks, 200-bp minimum flank) are kept but
  are not presented as tuned. Every island is re-classified over `--grid` (default
  `pident=85,90,95;cov=0.3,0.5,0.8;gap=250,1000,2000;min_flank=200,1000`). Class counts and agreement with
  the default call per grid point and stratum go to `--out-sensitivity` (default `<summary stem>_sensitivity.tsv`).
- With `--metadata` and `--species-col`, counts are split into same-species and cross-species references,
  the flank identity distribution per stratum goes to `--out-identity` (quantiles, and the fraction below the
  identity cut-off), and `--conspecific-only` restricts the reference set to conspecifics. Missing metadata is
  an error unless `--allow-missing-metadata` (contract 3).

### Failures and exit codes (CC-21, L11; contract 6)
- BLAST failure (non-zero exit or timeout), a missing database and an unresolvable subject are recorded as
  `blast_failed`, `db_missing` and `subject_unresolved` in the summary `status` column, with blank counts and
  the error in `status_reason`. They are never recorded as zero hits. The script finishes all genomes and
  exits 1.
- Islands that cannot be re-BLASTed carry the reason in `status` (`skipped_*`, e.g.
  `skipped_replicon_not_found`, `skipped_no_genome_fa`), never in a reference-list column.
- `ref_db` is the path TIGER recorded. If it no longer exists (moved outputs), the DB of the same name under
  `--outbase/<genome>` is used, else `--outbase/<genome>/<--loo-name>`, with a note on stderr.
- An island table without islands gives header-only status and summary tables and exit 3 (`NOT_APPLICABLE`),
  not exit 1.
- `blastn` runs with `--threads 1` by default (L13). `--jobs N` runs genomes in parallel, and
  `--blast-timeout` (3600 s) kills a hung call.
- Outputs are removed at start and written atomically.

## 3. plot_islands.py and plot_extras.py

- New options:
  - `--genome-table` (default `<results>/island_summary_per_genome.tsv`; baseline tables with
    `completed`/`MISSING_islesFinal` are mapped with a warning).
  - `--domain A|B|M|G` (labels only).
  - `--taxonomy` (header optional, CRLF-safe, via `mi_common.io.load_metadata`; analysed genomes without a
    taxon fail bio_08 unless `--allow-missing-metadata`; `metadata_join_report.tsv` is written).
  - `--families` (island families for the size test).
  - `--strict`, and `--allow-figure-errors`.
- Per-genome figures use the analysed universe (status `ok` or `no_islands`), zero-island genomes included.
- `bio_10_load_vs_genome_size` (CC-28): the islands-per-Mb vs genome size regression is removed. The panel
  shows island counts with a Poisson/NB GLM, `n_islands ~ log2(genome Mb) + offset(log genome length)`
  (`mi_common.stats.count_glm`). The coefficients, rate ratio per doubling and LR test are written to
  `bio_10_load_vs_genome_size_glm.tsv`. A rate ratio of 1 means islands scale in proportion to genome size.
- `bio_09_size_ecdf` (CC-29): without `--families` no p-value is shown, only n and the non-independence. With
  `--families` the phage-vs-other KS test uses one value (median length) per island family. Families of
  mixed type are excluded, and islands without a family count as singletons.
- `bio_11_gc_vs_pfam_foreign` (formerly `bio_11_amelioration`; CC-30): axes are 'ΔGC, island − genome
  (fraction)' and 'Pfam foreign-enrichment, island − genome (TIGER resolve3 Foreign() score)'. There is no
  amelioration or residence-time wording.
- `diag_03_confidence` plots raw `supp` (CC-11). `bio_02` colours site classes by name (CC-31). `bio_12` uses
  `n_hypothetical / n_cds` (CC-15).
- Failure accounting (CC-31): every figure is attempted and the run reports
  `figures: N attempted, M made, S skipped, F failed`, with each skip reason and each error. It exits 1 if any
  figure failed (`--allow-figure-errors`: 0), and with `--strict` also if any was skipped. A figure's files
  from a previous run are deleted before it is drawn, so a failed or skipped figure leaves nothing that looks
  current.
- `plot_extras.wilson(k, n)` returns NaN for n <= 0 (CC-32), and `dot_ci` draws such rows as 'no data (n = 0)'
  in grey. The no-SciPy Spearman fallback uses average ranks for ties, gives p = NaN, and `scatter_fit` says
  'no p-value (SciPy unavailable)' (CC-33).

## 4. Design decisions

- **`|` in TIGER IDs becomes `_`.** It is TIGER's own `idok` convention, it keeps IDs readable and joinable,
  and island_uid uniqueness is asserted, so a collision would stop the run rather than merge islands. The
  original ID stays in `tiger_island_id`.
- **Empty island table: exit 3.** The finding suggested exit 0. Contract 6 defines 3 as 'not applicable for
  this input (nothing to analyse)', and the driver records it as NOT_APPLICABLE and continues. Header-only
  tables are still written, so downstream steps see an empty, not a missing, result.
- **Circularity is used only with evidence** (`--assembly-info`, or TIGER's `circleOrigin` mode). Treating a
  single-contig assembly as circular would misclassify linear chromosomes and plasmids. Without evidence, a
  pair in the wrong order is `rearranged`, and the wrap-around gap is reported in `notes`.
- **CC-18 size window 0.8-1.25.** An insertion of about the island's size is the carriage-like signal. The
  window allows for att-site and assembly-edge slack, and `gap_over_island_len` is reported, so another
  window can be applied afterwards. Insert identity (BLAST of the island against the gap) is not checked; see
  residual risks.
- **CC-19: sensitivity, not new constants.** No single identity threshold separates M. smithii from
  M. intestini. The fix makes every count's dependence on the thresholds visible (grid, species strata,
  identity distribution) and offers `--conspecific-only`, instead of replacing one unjustified constant with
  another.
- **CC-29: a family-level KS test** (one value per family) rather than a mixed model. It is testable here
  without a model fit per figure, it removes the dominant non-independence (copies of one element), and the
  figure states n either way.
- **CC-31: failure is exit 1.** A figure that raised is a failed step under contract 6. `--allow-figure-errors`
  keeps exploratory runs going without hiding the failure.
- **Pfam panel curation.** A family enters a category only when the family itself is specific to that
  function in archaea. Ubiquitous folds (generic methyltransferases, helicases, Fic, CbiA) stay out, and
  SpoVT/AbrB needs a toxin neighbour.

## 5. Consequences for other scripts (requests in `resolutions/aggregation.json`)

- The re-BLAST vocabulary changed (`interrupted` is now split into `interrupted_same_size`, `other_insertion`
  and `rearranged`; `site_state`; one row per reference genome with `ref_accession`). `family_occupancy.py`
  (Stats) and `aggregate_island_presence_absence.py` (lead) read `status == 'interrupted'` and contig-level
  `ref_subject`.
- Category codes changed (RM, TA, CAS, CONJ, MOB, REP, PAR). `adaptive_cargo.py` (Defense),
  `classify_and_analyze_islands.py` (MGE), and `make_main_figures.py` and
  `plot_presence_absence_evolution.py` (lead) match the old category strings or keyword-scan
  `functional_tags`.
- The genome-table status vocabulary follows contract 2.2. `compare_groups.py` (Stats) filters
  `status == 'completed'`.
- Driver options (Calling): pass `--genome-list` and `--assembly-info` to collect_islands.py. For
  island_reblast.py, pass `--threads "$REBLAST_THREADS"` (not `$JOBS`), `--jobs`, `--genome-table`,
  `--assembly-info`, and `--subject-map-from-outbase` for DBs with old subject ids. Pass `--genome-table`,
  `--domain`, `--taxonomy`/`--allow-missing-metadata` and `--families` to plot_islands.py. Treat exit 3 as
  NOT_APPLICABLE.

## Integration addendum: islands TIGER infers across contig breaks

Found in the methanogen re-run of the merged pipeline (no audit id): with `--tiger-mode auto` the 13 draft
assemblies run TIGER in `-cross` mode (L06), and resolve3.pl gives an island it infers across a contig break the
source `Inferred` (two islands, in G0315_i2 and G0391_i2). The genome table counted them in `n_islands` but in none
of `n_tiger_only`, `n_islander_only` and `n_both` (82 of 84 islands); `island_calls.tsv` (`source`, `source_class`)
and the analyses that read it were not affected.

- `bin/collect_islands.py`: new genome-table column `n_inferred` (after `n_both`); every QC-passing island is
  counted in exactly one caller column, and an island of any other source class is reported on stderr instead of
  disappearing from them.
- Test: `test_inferred_islands_have_their_own_caller_column` (tests/aggregation/test_agg_collect.py); it fails on
  the previous script.

