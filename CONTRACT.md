# meth_islands fix contract (revision 1)

_Revision 1 was finalised before any leaf was dispatched._

This contract fixes the shared conventions for implementing all 162 findings of the October 2026 audit
(`audit/findings.json`: problem, measurement, fix and location of every finding; report `audit/meth_islands_AUDIT.md`). Every leaf codes against it. A change to
anything here is a contract revision: the driver (lead) makes it, increments the revision number, and
tells every affected leaf. Leaves never edit this file.

Baseline: commit `ff6896083f8d` (pipeline as audited, code as of 2026-06-19).

## 0. Ground rules

1. Fix the defect the finding describes, at its root, in the files you own. Do not paper over it in a
   consumer. Where the finding offers alternatives, implement the one that can be tested here and record
   why in the resolution record (`rationale`).
2. No silent behaviour. Anything dropped, skipped, imputed, capped or not applicable is reported on stderr
   and, where it affects results, in an output table or log.
3. Every behaviour change has a test that fails on the baseline code and passes on yours (state in the
   test docstring which finding IDs it covers, e.g. `"""MC-00: Rad3 helicase must not count as Rep."""`).
4. Keep the command-line interface backward compatible where possible; when an option's meaning must
   change, keep the old spelling working with a deprecation warning on stderr.
5. Do not modify files you do not own (section 9). If you need a change elsewhere, record it under
   `requests` in your resolution file; the lead integrates it.
6. Python: 3.12, pandas 2.3, numpy 2.5, scipy 1.18, statsmodels 0.15, scikit-learn 1.9, networkx 3.7,
   dendropy 5.1, matplotlib 3.9 (the versions of the run environment on morty). Shell: bash.
   Perl: TIGER's own perl (IPC::Run3, BioPerl via prokka).

## 1. Island identity (C1; findings CS-00, CC-05, CS-11, CS-13, CS-14, DC-12)

- TIGER `island_id` values are NOT unique across genomes (all genomes are nicknamed `NoNick`).
- The unique key of an island is the pair `(accession, island_id)`, materialised as
  `island_uid = accession + "__" + island_id` (two underscores). Build and parse it only with
  `mi_common.keys.island_uid()` / `split_uid()`; they reject parts that contain `__` or are empty.
- `island_uid` is also the FASTA header token of every island sequence (`results/island_sequences.fna`)
  and the name stem of per-island files. Never use `|` in identifiers (BLAST parses it).
- Every table with one row per island carries `accession`, `island_id` and `island_uid` columns.
  Consumers join on `island_uid` (or on both `accession` and `island_id`), never on `island_id` alone.
  Tables written by the baseline code (no `island_uid` column) are upgraded on read with
  `mi_common.keys.add_uid()`.
- Any dictionary keyed by island must be keyed by `island_uid`; assert uniqueness with
  `mi_common.keys.assert_unique()` (exits non-zero with the duplicated keys listed).
- New runs: `run_one_genome.sh` passes `-nickname <gid sanitised to [A-Za-z0-9_]>` (no dots: resolve3
  truncates at the first dot) to both islander.pl and tiger.pl, so new island_ids look like
  `G0010_i1.7.K`. Consumers must still not parse the genome out of `island_id`.
- Protein and contig identifiers are also only unique within a genome: key them as `(accession, id)`.
- Contigs in the combined reference BLAST DB built by `run_pipeline.sh` are renamed `<gid>__<contig_id>`
  (same separator), and `refdb_genomes.tsv` next to the DB lists accession, source file, sha256 and contig count;
  the DB is rebuilt when that list differs from the current input (CC-02). Consumers (`island_reblast.py`,
  `family_occupancy.py`) map BLAST subjects to genomes with `mi_common.keys.split_uid()` and fail on subjects they
  cannot resolve (CC-20, CS-13).

## 2. Genome universe and per-genome status (C2; findings L01, L02, CC-07, DC-04, DC-24, MC-12, MC-15, CS-04, CS-12, CS-24)

### 2.1 Done marker (written by `bin/run_one_genome.sh`, read by `bin/collect_islands.py`)

`<outdir>/per_genome/<gid>/status.tsv`, written atomically (tmp + rename) as the LAST action of a genome
run, two columns `key<TAB>value`, header line `key	value`, these keys in this order:

| key | value |
|---|---|
| gid | genome id (see 2.3) |
| input | absolute path of the input assembly |
| tax | A, B, M or G |
| nickname | value passed to -nickname |
| tiger_mode | intact, circleOrigin or cross (mode actually used) |
| rc_islander | exit code (integer; `NA` if not run) |
| rc_tiger | exit code |
| rc_resolve | exit code |
| rc_typing | exit code |
| n_islands | number of islands in islesFinal.gff (0 allowed) |
| outcome | `ok` (>=1 island), `no_islands` (all rc 0, zero islands), `failed` (any rc != 0 or missing required output) |
| finished_at | ISO-8601 timestamp |
| pipeline_commit | `git rev-parse HEAD` of the pipeline, or `unknown` |

A genome is complete only when `status.tsv` exists with outcome `ok` or `no_islands`. Restarts skip
exactly those genomes. A zero-island genome writes an empty (header-only) `islesFinal.gff`.

### 2.2 Genome table

`results/island_summary_per_genome.tsv` (written by `collect_islands.py`) has one row per genome in the
input list (`logs/genomes.list`), never per subdirectory found on disk. Column `status` takes exactly:
`ok`, `no_islands`, `failed`, `not_run` (no marker). Existing columns stay; add `n_contigs`, `n50_bp`,
`tiger_mode`. The analysed universe for every downstream statistic is `status in {ok, no_islands}`
(`mi_common.io.analysed_genomes()`), with `n_islands = 0` for `no_islands`. Downstream scripts that compute
per-genome quantities take `--genome-table FILE` (section 7) and report how many genomes were analysed and
how many were excluded by status.

Addendum (2026-10-19, integration; additive, CC-24): the genome table and `results/island_calls.tsv` end with
`ref_db_source`, `ref_db_level`, `ref_db_taxon`, `ref_n_genomes`, copied by `collect_islands.py` from the
per-genome `reference_db.tsv` that `run_one_genome.sh` writes (`NA` when the file is absent). Without
`--ref-meta` the values are `combined`, `all_inputs`, `all` and the number of other input genomes.

### 2.3 Genome id

`gid` = input file name minus a trailing `.gz` and then minus `.fna|.fa|.fasta|.fas` (CC-09). The same
rule is `mi_common.io.norm_acc()`, which also strips directories, whitespace and CR.

Integration addendum (2026-10-19): the `accession` written to every table, and so the key of every metadata
join and of `island_uid`, is the GCA_/GCF_ assembly accession inside the gid when there is one, else the gid
(`collect_islands.genome_accession`, unchanged from the June code; `GCF_000005845.2_ASM584v2` →
`GCF_000005845.2`); duplicated accessions stop the collect step. `per_genome/<gid>/` and the reference-DB contig
prefix use the gid.

## 3. Metadata and joins (C3; findings L08, EA-02, EA-06, EA-12, DC-09, CS-22)

- Load every metadata/taxonomy table with `mi_common.io.load_metadata()`: CRLF-safe, key column
  normalised with `norm_acc`, duplicate keys and empty keys are errors.
- Join against the analysed universe. Default: if any analysed genome lacks metadata, exit 1 listing them.
  With `--allow-missing-metadata`, warn on stderr with the list and continue without them. Either way write
  `<outdir>/metadata_join_report.tsv` (accession, in_universe, in_metadata, used).
- No silent imputation: rows with missing values in a column a model needs are excluded and counted, and
  the count is reported next to the result.
- Grouping factors are explicit: `--group-cols` (default `species,location`). Columns that parse as
  numeric are covariates, never grouping factors (DC-08).
- Columns with the same name but different meaning (e.g. DefenseFinder `location` vs metadata
  `location`) must be renamed on read, never merged.

## 4. Domain (C4; bacterial-compatibility table, MC/DC/EA findings with archaea-specific assumptions)

- `run_pipeline.sh -t A|B|M|G` is passed to downstream scripts as `--domain A|B|M|G`.
- A script whose method is archaea-specific must either implement the bacterial equivalent (when the
  resources exist here and it can be tested) or exit with code 3 (not applicable, section 6) and a one-line
  reason on stderr. It must never run archaeal panels, archaeal labels or archaeal clades on bacteria.
- Text in outputs and figures (titles, legends, criteria documents) must be derived from the domain and the
  data, never hard-coded facts (EA-01, EA-15, MC-08, MC-09).

## 5. Statistics (C5; L02, L03, CS-03, CS-05, CS-06, CS-23, DC-01, DC-06, DC-07, DC-18, DC-25, MC-12, MC-13, EA-04, EA-08, EA-14, EA-16 and others)

Use `bin/mi_common/stats.py` (validated against R; section 8) instead of local re-implementations.

1. Unit of analysis for group comparisons is the genome, from the analysed universe, zeros included.
   Island-, gene- or system-level data are either aggregated to genome level, or tested by permuting
   labels at genome level (all units of a genome move together), stratified by the other design factor.
2. Species and location are confounded and unbalanced in the methanogen design (intestini almost only in
   Gabon). Test each factor conditional on the other: joint models with marginal (drop-one, type II)
   likelihood-ratio tests, or permutations restricted within strata of the other factor, or CMH stratified
   tests. Report cells with too few genomes instead of testing them (fewer than 3 genomes in a group:
   report descriptively, no p-value).
3. Counts (islands, systems, families per genome): `stats.count_glm()` — Poisson log-link with
   `log(genome length)` offset when the outcome scales with genome size; dispersion estimated; negative
   binomial only when the NB-vs-Poisson likelihood-ratio test (boundary-corrected) supports it. Report rate
   ratios with 95% CI, LR test per term, family, dispersion and n. Ratios such as islands per Mb are
   descriptive only.
4. Homologous copies: where independence across islands matters (enrichment by subtype/category/class),
   collapse to island families when a families table is available (`--families`), and always report the
   number of distinct families next to counts. Otherwise permute within genomes.
5. Distance matrices: `stats.permanova()` with both factors in one model, marginal terms, restricted
   permutations (each term's permutations within strata of the other categorical factors), plus
   `stats.permdisp()` per factor. Mantel tests are one-sided (positive association) unless stated.
6. Multiple testing: Benjamini-Hochberg step-up via `stats.bh()` within each output table's family of
   tests; column `q_BH`. One test per two-level factor (no mirrored rows).
7. Effect sizes, CIs and n accompany every p-value. Exact tests or permutation tests for small counts.
8. Odds ratios: conditional MLE with exact CI (`stats.fisher_2x2()`), consistent with the exact p-value;
   never pair a Haldane-corrected estimate with an uncorrected exact p without labelling it.

## 6. Failure handling and exit codes (C6; CC-01, CC-08, CC-21, CC-25, CC-31, CC-37, CS-02, CS-19, DC-30, EA-10, EA-23, L11, L12, MC-19, MC-23)

| exit code | meaning |
|---|---|
| 0 | success; outputs complete |
| 1 | error (a requested step failed); message on stderr |
| 2 | usage error |
| 3 | not applicable for this input (e.g. domain guard, nothing to analyse); one-line reason on stderr starting `NOT_APPLICABLE:` |

- Python scripts wrap `main()` with `mi_common.status.run_main()`, which maps `NotApplicable` to 3.
- Never swallow a failing tool or exception into an empty result. A tool failure is not "zero hits".
- Outputs that a partial run could leave looking complete are written atomically
  (`mi_common.io.write_tsv_atomic`).
- Stale outputs from a previous run must not survive a failed or skipped step (delete or overwrite first).
- `run_pipeline.sh` records each step in `logs/steps.tsv` (step, status OK|FAILED|SKIPPED|NOT_APPLICABLE,
  rc, reason, seconds), prints that table at the end, and exits 1 if any requested step FAILED. No `|| true`
  on requested steps. `logs/failed.list` is reset at the start of each run (CC-00).
- Preflight checks every external dependency the requested steps need, including perl modules
  (IPC::Run3 and the BioPerl modules the installed prokka loads; `Bio::Perl` itself is not required), pfscan,
  cmscan, hmmsearch, aragorn, blastn (L12), and records versions in
  `logs/versions.tsv`.

## 7. Driver interface (C7; owned by the Calling leaf, consumed by all)

New or changed `run_pipeline.sh` options (names are fixed by this contract):

| option | effect |
|---|---|
| `--ref-meta FILE` | GTDB metadata for per-species reference DBs (build_tiger_dbs.py); `-m` stays as a deprecated alias (L09) |
| `--gtdb-meta FILE` | GTDB metadata for `--extra-analyses` only (L09) |
| `--allow-missing-metadata` | passed to every script that joins metadata (section 3) |
| `--group-cols LIST` | passed to compare_groups.py, defense_islands.py, adaptive_cargo.py, classify_and_analyze_islands.py, island_betadiv.py, island_rda.py |
| `--assembly-info FILE` | per-contig table: `accession, contig, circular (Y/N)[, replicon_type]`; drives TIGER mode and replicon typing (L05, L06, CC-34) |
| `--tiger-mode auto|intact|circleOrigin|cross` | default `auto`: circleOrigin when every contig of the genome is circular per --assembly-info, cross for multi-contig drafts, intact otherwise |
| `--reblast-threads N` | threads per blastn in island_reblast.py, default 1 (L13); `-j` keeps meaning genomes in parallel |
| `--rda-env-cols LIST` | environment columns for island_rda.py; no default: without it the environment fraction is not fitted (L07) |

The driver passes these script options (each consuming script implements them):

| script option | passed to |
|---|---|
| `--genome-table results/island_summary_per_genome.tsv` | compare_groups.py, classify_and_analyze_islands.py, defense_islands.py, adaptive_cargo.py, island_rda.py, island_betadiv.py, family_occupancy.py, island_replication_arcogs.py, island_genome_ecology.py, island_mge_cooccurrence.py, island_phylo_signal.py, island_marker_sensitivity.py, plot_islands.py |
| `--domain A|B|M|G` | classify_and_analyze_islands.py, adaptive_cargo.py, island_replication_arcogs.py, island_marker_sensitivity.py, island_genome_ecology.py, island_mge_cooccurrence.py, island_phylo_signal.py, plot_islands.py |
| `--families results/families/island_families.tsv` (when clustering ran) | defense_islands.py, adaptive_cargo.py, classify_and_analyze_islands.py, island_replication_arcogs.py, crispr_match.py (via run_crispr.sh) |
| `--allow-missing-metadata` (when given) | every script with a metadata option |
| `--genome-list logs/genomes.list` | collect_islands.py (aggregate only the input genomes; CC-14) |
| `--assembly-info FILE` (when given) | collect_islands.py (replicon typing in replicon_summary; L05, CC-34) |
| `--design FILE` (the `--compare` table, when given) | island_genome_ecology.py, island_mge_cooccurrence.py, island_marker_sensitivity.py, island_phylo_signal.py (species/location strata or covariates; EA-08, EA-16, EA-24) |
| `--env-cols LIST` (from `--rda-env-cols`) | island_rda.py |

Scripts must accept these options with exactly these spellings. A script may ignore `--domain` when it is
genuinely domain-neutral, but must accept it.

## 8. Shared library `bin/mi_common` (owned by Foundation; read-only for leaves)

Import from any script in `bin/`:

```python
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio, keys, stats, match, status
```

| module | functions |
|---|---|
| `keys` | `island_uid(acc, iid)`, `split_uid(uid)`, `add_uid(df)`, `assert_unique(values, what)`, `sanitize_nickname(gid)` |
| `io` | `norm_acc(x)`, `read_tsv(path)`, `load_genome_table(path)`, `analysed_genomes(df)`, `load_metadata(path, universe=None, key='accession', required=(), allow_missing=False, report_path=None)`, `MetadataJoinError`, `numeric_columns(df)`, `write_tsv_atomic(df, path)`, `write_text_atomic(text, path)` |
| `stats` | `bh(p)`, `wilson(k, n)`, `fisher_2x2(a, b, c, d)`, `cmh_2x2xk(tables)`, `count_glm(df, response, terms, offset=None, family='auto')`, `permanova(D, design, terms, strata='other', permutations=999, seed=0)`, `permdisp(D, groups, permutations=999, seed=0)`, `mantel(D1, D2, permutations=999, method='pearson', alternative='greater', partial=None, seed=0)`, `genome_permutation_test(...)`, `cluster_bootstrap_ci(...)`, `pcoa(D)`, `jaccard(P)` |
| `match` | `accessions(text)`, `term_regex(terms)`, `Panel` (category -> accessions, terms, exclusions; `tag()`), with negative-control helpers |
| `status` | exit codes, `NotApplicable`, `run_main(main)`, `require_domain(domain, allowed, what)` |

Validation: `tests/common/` compares every statistic to R (stats, MASS, vegan) reference values stored in
`tests/fixtures/r_reference/` and generated by `tests/common/r/make_reference.R`.

## 9. Ownership (exact paths; one owner per path)

| leaf | owns |
|---|---|
| Foundation (lead) | `CONTRACT.md`, `audit/**`, `bin/mi_common/**`, `tests/common/**`, `tests/fixtures/**`, `tests/conftest.py`, `pytest.ini`, `tools/**`, `.gitignore` |
| Calling | `run_pipeline.sh`, `bin/run_one_genome.sh`, `setup.sh`, `cluster/**`, `bin/build_tiger_dbs.py`, `TIGER/**`, `patches/**`, `environment.yml`, `environment-mge.yml`, `environment-annotation.yml`, `tests/calling/**`, `resolutions/calling.json`, `docs/fixes/calling.md` |
| Aggregation | `bin/collect_islands.py`, `bin/island_reblast.py`, `bin/plot_islands.py`, `bin/plot_extras.py`, `tests/aggregation/**`, `resolutions/aggregation.json`, `docs/fixes/aggregation.md` |
| MGE classifier | `bin/classify_and_analyze_islands.py`, `bin/classify_islands.py`, `bin/run_mge_screen.sh`, `tests/mge/**`, `resolutions/mge.json`, `docs/fixes/mge.md` |
| Defense cargo | `bin/defense_islands.py`, `bin/adaptive_cargo.py`, `bin/annotate_cargo.sh`, `bin/island_replication_arcogs.py`, `hmms/*.tsv`, `tests/defense/**`, `resolutions/defense.json`, `docs/fixes/defense.md` |
| Comparative stats | `bin/compare_groups.py`, `bin/cluster_islands.py`, `bin/family_occupancy.py`, `bin/crispr_match.py`, `bin/run_crispr.sh`, `bin/island_betadiv.py`, `bin/island_rda.py`, `bin/island_phylo.py`, `bin/genome_distance.py`, `tests/stats/**`, `resolutions/stats.json`, `docs/fixes/stats.md` |
| Extra analyses | `bin/island_marker_sensitivity.py`, `bin/island_genome_ecology.py`, `bin/island_mge_cooccurrence.py`, `bin/island_phylo_signal.py`, `tests/extra/**`, `resolutions/extra.json`, `docs/fixes/extra.md` |
| Handover (lead, last) | `README.md`, `docs/*.md` (not `docs/fixes/`), `CHANGELOG.md`, `resolutions/RESOLUTIONS.md` |

Finding assignment (each finding has exactly one owner; cross-leaf parts are listed as dependencies):
`tools/finding_owners.tsv`.

## 10. Resolution records (C10)

`resolutions/<leaf>.json`:

```json
{"leaf": "mge", "contract_revision": 1,
 "records": [
  {"id": "MC-00", "status": "fixed", "files": ["bin/classify_and_analyze_islands.py"],
   "summary": "what changed, in one or two sentences",
   "tests": ["tests/mge/test_modules.py::test_rad3_is_not_rep"],
   "verification": "how the audit's symptom is shown to be gone (test, data check)",
   "rationale": "why this option where the finding offered alternatives",
   "behaviour_change": true, "depends_on": [], "residual_risk": ""}],
 "requests": []}
```

`status` is one of: `fixed` (code change plus test), `fixed_guard` (the step now refuses or skips with a
reason instead of producing a wrong result; plus test), `documented` (limitation stated where users read
it; needs `docs` path and rationale), `not_reproduced` (re-examined and found not to apply; needs the
evidence), `superseded` (fixed by another finding's change; needs `by`). `fixed` and `fixed_guard` need at
least one test whose docstring names the finding ID.

## 11. Git and handoff

- Local repositories use a separate git directory (the sandbox forbids paths named `.git`):
  `git --git-dir=<gitdir> --work-tree=<tree> ...`.
- Commit messages: `FIX(<ID>[,<ID>...]): <summary>`; one logical fix per commit where practical.
- A leaf hands back a git bundle of its branch (`leaf/<name>`, based on the commit it received) as an
  artifact, plus its resolution file and gate results.
