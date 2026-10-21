# Provenance of the integration-run inputs (gates I1-I3)

All paths are on morty. The control genomes were downloaded from NCBI RefSeq during the audit (job
74229608-29b5-42d6-ae04-e4ff08d5ae9b); the derived inputs below were produced on 2026-10-18 by three
morty jobs whose scripts remain in `/ebio/abt3_scratch/jmarsh/software/science/.claude-science/jobs/<id>/cmd.sh`:

| job | started | what it did |
|---|---|---|
| d3ffda13-96ab-4cad-8d50-a92a9b01b36f | 21:36 | prokka per control genome (`--kingdom` Bacteria for E. coli, Archaea for H. salinarum; `--prefix`/`--locustag` per genome), GFFs copied to `control_inputs/gff/`; a first DefenseFinder pass with the user's default models dir did not start (two CasFinder versions in `~/.macsyfinder/models`) |
| ae20f1a3-2553-47cd-9801-468ea01b2961 | 22:07 | DefenseFinder `-a --models-dir integration/df_models` with defense-finder-models and CasFinder 3.1.1 linked |
| e1a20834-6065-4ce5-a1c9-8e5e460868b7 | 22:10 | retry with `df_models/CasFinder` linked to CASFinder 3.1.0; per-genome systems tables combined into `control_inputs/defense_systems_combined.tsv` (genome, country, location columns appended) |

The user's `~/.macsyfinder` was not modified; `integration/df_models` holds symlinks only:

| link | target |
|---|---|
| `CasFinder` | `/ebio/abt3/jmarsh/.macsyfinder/models/CASFinder` |
| `defense-finder-models` | `/ebio/abt3/jmarsh/.macsyfinder/models/defense-finder-models` |

`control_inputs/versions.txt` (verbatim):

```
prokka 1.14.6
Using DefenseFinder version 3.0.0
vers: 3.1.0
Using DefenseFinder version 3.0.0
models: defense-finder-models vers: 3.1.0 CasFinder vers: 3.1.1
flags: -a --models-dir /ebio/abt3_scratch/jmarsh/software/science/integration/df_models
models (retry): defense-finder-models vers: 3.1.0 CasFinder->CASFinder vers: 3.1.0
```

## Control genomes (`.../jobs/74229608-29b5-42d6-ae04-e4ff08d5ae9b/`)

| sha256 | file |
|---|---|
| `53bb6a51b6e92139ced1e38f74b7938781027c52200922ff03718c2237d23bb4` | `genomes_bact/GCF_000005845.2_ASM584v2.fna` |
| `75da516700784524cb92a5d61116f0c7d05ae50d8e6431670b858ac82c231e03` | `genomes_bact/GCF_000007445.1_ASM744v1.fna` |
| `71c2e5c364293c9ba36fc2c7acbcaa75cd6884295fe06260ba198826a8b1ddd3` | `genomes_bact/GCF_000008865.2_ASM886v2.fna` |
| `68319392e5ea6cb477d6a4908298e936c8f8f0d1cff85054d956c17891589534` | `genomes_bact/GCF_000013305.1_ASM1330v1.fna` |
| `3655c20ed99f1b630b6ede174eccd9e42d4f821913ce4e72d07b5f6f2683573e` | `genomes_arch/GCF_000006805.1_ASM680v1.fna` |
| `5fe1f437df758515400bbb097f740b9fa390e2d045981fc16746b92a45e7d738` | `genomes_arch/GCF_000069025.1_ASM6902v1.fna` |
| `47ee7168eefc1222314d38befc5993dd3329bf1f9020324766e579a0e70ed0f8` | `genomes_arch/GCF_004799605.1_ASM479960v1.fna` |

## Derived inputs (`/ebio/abt3_scratch/jmarsh/software/science/integration/control_inputs/`)

| sha256 | file |
|---|---|
| `4e77d154f1e9f4352ef25981b242e8847f54e0549f0a96cf88ebf059a62e1681` | `defense_systems_combined.tsv` |
| `eb2d9f7a3e438b0f28d1540897dffbe1e72532e917fe6b4b45135cd41d26cc61` | `gff/GCF_000005845.2_ASM584v2.gff` |
| `ed49fe5184d17f4a7b1a09e84eb1f68ce2f2222164edb8cdf7d56cd917e374ed` | `gff/GCF_000006805.1_ASM680v1.gff` |
| `59ab0e093e32b79928b1788e36ab3513a903ef193494947c40db9bd589c59ea6` | `gff/GCF_000007445.1_ASM744v1.gff` |
| `236aa166c1bf2b06615b3500e056f6de90b7f190976508f3da332941e43a25ef` | `gff/GCF_000008865.2_ASM886v2.gff` |
| `f30c4142ed2a45ad784de60aa46d0b7e531e6ebcbda8acf7c3ce70c457d305bc` | `gff/GCF_000013305.1_ASM1330v1.gff` |
| `08e551e2ac9dce7c96fd3d79567247dad4c91b568d5a8e364502dfa362149cec` | `gff/GCF_000069025.1_ASM6902v1.gff` |
| `67e0324f7ed5895e3e29bb71ba04e9c2c16f930ef2ea43070bd6aabf05b252a7` | `gff/GCF_004799605.1_ASM479960v1.gff` |

DefenseFinder systems per genome and activity in `defense_systems_combined.tsv`:

| kind | value | systems |
|---|---|---|
| activity | Antidefense | 27 |
| activity | Defense | 67 |
| genome | GCF_000005845.2_ASM584v2 | 12 |
| genome | GCF_000006805.1_ASM680v1 | 7 |
| genome | GCF_000007445.1_ASM744v1 | 20 |
| genome | GCF_000008865.2_ASM886v2 | 25 |
| genome | GCF_000013305.1_ASM1330v1 | 16 |
| genome | GCF_000069025.1_ASM6902v1 | 11 |
| genome | GCF_004799605.1_ASM479960v1 | 3 |

## Methanogen run inputs

The 73 June assemblies (`/ebio/abt3_projects2/methanogen_defense/data/fna_combined/`), their prokka GFFs
(`.../data/gff_combined/`) and the June DefenseFinder table (`.../data/defensefinder/defense_systems_combined.txt`)
are used unchanged; the baseline `defense_islands.py` reproduces all 14 June defense tables from them (audit job
ffd749d3-e945-4271-8839-419c87e3b0fe). Local copies used by `tools/offline_regression.py` were verified against
checksums computed on morty: the 73 GFFs and the DefenseFinder table (74 files), and the 73 assemblies.
Genome attributes: `tests/fixtures/june/derived/`.

## VirSorter2

June used virsorter 2.2.4 with `DBDIR: /ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/virsorter/db/db`
(June `results/mge/vs2/config.yaml`, line 83). The same version is in `env/tiger_islander_mge`, whose own
configuration has no database; the regenerated runs pass the June database explicitly.


## Run environment (`tests/integration/run_integration.sh`)

PATH: `env/tiger_islander/bin` (validated core environment), a wrapper directory, `env/tiger_islander_mge/bin`
(geNomad, CheckV, VirSorter2), then `/usr/bin:/bin`. The wrapper `virsorter` runs the MGE environment's VirSorter2
with that environment's `bin` first: VirSorter2's Snakemake rules call a bare `python`, which otherwise resolves to
the core environment's (no `click`; probe of the archaeal control: `ModuleNotFoundError: No module named 'click'`).
The control runs (`--annotate-cargo`) add a `defense-finder` wrapper; it runs `/tmp/global2/jmarsh/code/conda_envs/macsyfinder/bin/defense-finder` (DefenseFinder 3.0.0, the
version that produced `control_inputs/defense_systems_combined.tsv`) with that environment's own `bin` first, so its
`hmmsearch`, `prodigal` and `macsyfinder` are the ones used for the control inputs. The methanogen run has no
`--annotate-cargo` (June module set) and no wrapper. `/ebio/abt3_projects/software/miniconda3/condabin` (only
`conda` and `mamba`) follows on PATH in every run: VirSorter2 2.2.4 runs its Snakemake rules in the conda
environments `virsorter setup` created in its database (`conda_envs/`), and Snakemake stops when no `conda` command
is on PATH (first control attempt: `CreateCondaEnvironmentException`). Snakemake names that environment by the md5 of
the database path and the rule file `virsorter/envs/vs2.yaml`: the database holds the June-built environment
`9a8d6524` (from `9a8d6524.yaml`), while the MGE environment's `vs2.yaml` (md5 `a3494c47...`) differs by one line
(`- defaults` among the channels) and hashes to `50aded94`, an environment Snakemake then tried to build in the
shared database and could not (`libmamba Non-conda folder exists at prefix`; that attempt left
`conda_envs/50aded94.yaml`, 285 bytes, in the database directory). The MGE environment's
`lib/python3.10/site-packages/virsorter/envs/vs2.yaml` was therefore made identical to `9a8d6524.yaml` (md5
`13517f1c...`; original kept as `vs2.yaml.orig`; the package-cache copy in `env/pkgs/` is unchanged), so every run
uses the June-built rule environment. `MI_ALLOW_SCRIPT_SKEW` is unset in every run.

## Latent calling signatures (gate I3 section C; `tests/integration/latent_calling.sh`)

L10, CC-08 and CC-26 are not visible in the June outputs (absolute paths, no failed Islander sub-command: 0 of 73
June `run.log` files contain 'failed with error message' and all record `rc islander=0`; no cluster run). Each is
reproduced as a matched pair on morty: the same trigger, inputs and database on the original tree and on the current
tree. The original tree is commit ff68960 (the import of the June tree) checked out from this repository, every file's
mode copied from `/ebio/abt3_scratch/jmarsh/software/meth_islands` and its content compared with it (counts in
`info.tsv`); its `TIGER/db` links the current checkout's, so both sides read the same database.

| signature | trigger | input |
|---|---|---|
| L10 | driver started inside the run directory with relative `-i arch -o rel` | the 3 H. salinarum control genomes |
| CC-08 | prokka shim that fails when `islander.pl` is an ancestor (Islander's annotation via `tater.pl`) | NRC-1, raw-id BLAST DB of the 3 H. salinarum genomes, leave-one-out |
| CC-26 | the cluster path's runner on a genome without an Islander call | V107_i2 (June: empty `islander.gff`, 3 TIGER merge rows, 2 TIGER islands), June `refdb/all_genomes`, leave-one-out |

The original cluster generator's SGE wrapper (`. ~/.bashrc`, `mamba activate`) is written with `--email ""` and
harvested but not run; its embedded runner is run with the wrapper's exports. `tools/check_signatures.py` judges
both sides of each pair with the same rule from the harvested files.

## Metadata tables given to the integration runs (`tests/integration/`)

| file | run | content |
|---|---|---|
| `controls_metadata.tsv` | controls (`--compare`) | keyed by the pipeline's genome accession (`GCF_xxxxxxxxx.v`, which the pipeline derives from the RefSeq file name; the first attempt keyed by the file stem and every metadata step stopped, as it should); species of each control genome (from its GTDB/RefSeq taxonomy); a single `location` level `control`: no group contrast is intended, so comparative steps may be NOT_APPLICABLE |
| `controls_bact_gtdb_r207.tsv` | controls_bact (`--gtdb-meta`) | the four E. coli rows of GTDB release 207 `bac120_metadata_r207.tsv` (the newest bac120 metadata on morty) |
| `controls_arch_gtdb_r232.tsv` | controls_arch (`--gtdb-meta`) | the three H. salinarum rows of GTDB r232 `ar53_metadata.tsv` |
| `methanogens_gtdb_format.tsv` | methanogens (`--gtdb-meta`) | derived, not GTDB records: the study genomes are not in GTDB. Keyed by pipeline genome ids; `gtdb_taxonomy` is the GTDB r232 lineage of each genome's species in `nanopore_metadata_cds.txt` (s__Methanocatella smithii / intestini; empty for G0315_i2, which has no metadata row); size, GC, coding density, contigs and N50 from the assemblies (`tests/fixtures/june/derived/`); `checkm2_completeness` empty (not available) |

Source tables (sha256):

| sha256 | file |
|---|---|
| `d12b610bdbf674a7461f2d769e4ed86d9dd62f9f262956c8731f002ccbfe8a49` | `/ebio/abt3_projects2/databases_no-backup/GTDB/release207/metadata/bac120_metadata_r207.tsv` |
| `1ea838781efe91adffe0ca0a5cd8f04741c6db5f13769b228e6a9ff8ae9623b3` | `/ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/ar53_metadata.tsv` |

## Final runs (follow-up release, 2026-10-20; harvested into `tests/integration/runs/`)

Every run below used the pipeline at commit `4bf6ac48e730` (the clone `integration/repo_final_4bf6ac4` on morty, no
tracked changes, run root `integration/runs_4bf6ac4`; later commits change only tests, tools and documentation, so
`tools/check_run.py` accepts them as fresh). Values are read from each harvest's `logs/run_info.tsv`,
`environment.tsv` or `info.tsv` and from the SGE submission records. Morty job `04b83903` submitted the runs; the
methanogen run was resubmitted independently of it (SGE 6264409), because `qsub -sync y` tied the first submission
(6263935) to that job's run clock; 6263935 was deleted before it started.

| harvest | SGE job | host | started - finished (UTC, 2026-10-20) | checker |
|---|---|---|---|---|
| `methanogens` (73 genomes, June module set) | 6264409 | node607 | 17:51:31 - 23:50:24 | `check_run.py --run methanogens`: RUN_METHANOGENS_OK |
| `controls_bact` (4 E. coli, `-t B`) | 6263939 | node518 | 16:55:31 - 19:08:53 | `check_run.py --run controls`: RUN_CONTROLS_OK (baseline-call recall 35/38) |
| `controls_arch` (3 H. salinarum, `-t A`) | 6265695 | node704 | 19:09:31 - 20:06:04 | as above (4/6) |
| `latent_calling` (L10, CC-08, CC-26, section C) | 6265701 | node522 | 19:09:33 - 20:24:38 | `check_signatures.py` section C |
| `latent_cargo` (DC-27, section D) | 6266027 | node527 | after `controls_bact`, finished by 20:26:50 | `check_signatures.py` section D |

`tools/check_signatures.py` on these harvests: SIGNATURES_ABSENT_OK, 32 signatures; as for the 2026-10-19 runs, 11
re-rendered tables equal the harvested ones within rtol 1e-9, not byte for byte. ICE.hmm negative controls: SGE
6267309 (node522, 23:52:30-23:53:04), `tests/calling/evidence/ice_negative_controls.tsv`. Evidence of
`docs/reports/followup_effects.md` (morty jobs on the login node, reading files only): `90c72a29` (the L10
reference-DB manifests, the control runs' island FASTA records), `715db754` (the methanogen harvest's package and its
FASTA records), `1bc38d0f` (the latent runs' final GFF digests) and `f6ab09c9` (the panel's attribute draws, the latent
candidate support, the methanogen run's changed island records; `tests/integration/followup_morty_checks.tsv`).

## Runs of the 2026-10-19 release (superseded on 2026-10-20; their harvests are in git at `7e7c0d2`)

Every run below used the pipeline at commit `7234c7c5dee7` (no tracked changes in the morty checkout; the commits
that followed until the follow-up release changed only tests, tools and documentation, so `tools/check_run.py`
accepted them as fresh until then). Values are read from each
harvest's `logs/run_info.tsv`, `environment.tsv` or `info.tsv`; "job" is the id of the morty job that ran it.

| harvest | job | host | started - finished (UTC, 2026-10-19) | checker |
|---|---|---|---|---|
| `methanogens` (73 genomes, June module set) | `ee267104` | node526 | 15:45:18 - 19:30:42 | `check_run.py --run methanogens`: RUN_METHANOGENS_OK |
| `controls_bact` (4 E. coli, `-t B`) | `bcbc0a15` | node609 | 16:46:18 - 19:37:15 | `check_run.py --run controls`: RUN_CONTROLS_OK (baseline-call recall 35/38) |
| `controls_arch` (3 H. salinarum, `-t A`) | `4cce0248` | node515 | 19:32:19 - 20:32:06 | as above (4/6: the 2 others are TIGER-only calls of 3.2 and 4.8 kb in GCF_004799605.1 that typing.pl marks `typeok=Reject`; counted in `n_rejected`) |
| `latent_cargo` (DC-27, section D) | `bcbc0a15` | node528 | after `controls_bact` | `check_signatures.py` section D |
| `latent_calling` (L10, CC-08, CC-26, section C) | `1e07d39d` (SGE 6255942) | node522 | 19:32:21 - 20:37:39 | `check_signatures.py` section C |

`tools/check_signatures.py` on these harvests: SIGNATURES_ABSENT_OK, 32 signatures. The re-renders it uses
(defense and extra analyses, run locally on the harvested inputs) equal the harvested tables cell by cell; 11 tables
only within rtol 1e-9 (host floating point) and the NB-vs-Poisson statistic at its boundary (the tool lists them).

The Aggregation June validation (`tests/aggregation/june_validation_job.sh`, job `7302027f`, SGE 6255939, node515,
code of commit `29f6e03`) is summarised in `tests/aggregation/evidence/june_validation_morty.tsv`.

TIGER calls differ by 1-2 bp between runs of identical calling code (`tiger_replicates.tsv`; CHANGELOG, known
limitations): the methanogen run is one draw, and its V115_i2 `.9.CMD` call is the only island boundary that
differs from the June calls. (Resolved in the 2026-10-20 release: the differences came from Perl's per-process hash
order, which TIGER's scripts followed when choosing among equally supported candidates; patch 13 replaces those
choices with a sorted order and `bin/run_one_genome.sh` pins `PERL_HASH_SEED=0`, so repeated runs give identical
calls. See "Hash-seed experiments" below.)

## Hash-seed experiments (follow-up release; gates leaf-F1:T4 and node-F4:N7)

`tools/seed_experiment.py` re-runs `bin/run_one_genome.sh` of a checkout on genomes of a finished run, with that run's
recorded parameters and reference DB (leave-one-out), once per Perl hash seed (`PERL_HASH_SEED`; `PERL_PERTURB_KEYS`
0 for seed 0, 2 otherwise; CPU=1), and hashes the calling outputs (`collect`).

| evidence | code | SGE arrays (morty, 2026-10-20) | driver jobs | result |
|---|---|---|---|---|
| `tests/calling/evidence/hash_seed_panel.tsv`, label `old` | 7e7c0d2 (no patch 13) | 6257504 (84 tasks); 6258302 (5 re-runs of a start-up directory race); 6260254 (7 re-runs, below) | `2b4c5768`, then `0f83fbda`, `1e52ef39`, `a6c3a1d8` | calls vary with the seed in V115_i2 and V287_i2 |
| same file, label `new` | ce75e4d (patches 13-14) | 6258302 (84 tasks) | as above | one digest per file and genome: `check_determinism.py --panel` DETERMINISM_PANEL_OK |
| same file, label `recorded` | 7234c7c (the 2026-10-19 runs, calling as 7e7c0d2) | none (`collect --existing`) | `a6c3a1d8` | an old draw of each genome |
| `tests/integration/hash_seed_replicate.tsv`, label `production` | 4bf6ac4 (the final runs, seed 0) | none (`collect --existing` of runs_4bf6ac4: output_v2, controls_bact, controls_arch) | `9cedfe12` (collect) | 80 genomes (73 methanogens, 7 controls); seed 0 as each `params.tsv` records |
| same file, label `replicate` | 4bf6ac4, seed 1 (calling only) | 6266061 (7 controls), 6266827 (71 methanogens), 6267310 (2 methanogens); 2026-10-20 20:40 to 2026-10-21 02:09 UTC | `0ed88ac1`, `b7e620d5`, `1b9f0ab8` | 1,280 of 1,280 genome-files identical to production: `check_determinism.py --replicate` DETERMINISM_REPLICATE_OK |

Two incidents, both without effect on the evidence: the baseline array's wrapper (job `2b4c5768`) submitted it with
`qsub -sync y` and reached its run clock at 10:42 UTC, so SGE deleted the array with 7 tasks running (CFT073 seeds 3-6,
GCF_004799605.1 seeds 3, 4 and 6); they were re-run from scratch in array 6260254. From 09:22 to 09:54 UTC 13-14 slots
were in use instead of 12 (SGE accounting: the baseline array refilled up to its own cap of 10 while the patched array
held 4); drivers 2-3 set both arrays' caps so that their sum stays within 12.

The replicate (label `replicate`) re-called every genome of the final runs. The task list of array 6266827 was built
while the production methanogen run (SGE 6264409) was still running, so it covers the 71 genomes that had a production
`params.tsv` then; array 6267310 covered the other two (V365_i3, V416_i1). A first driver for 6266827 (`0eb42185`)
ended before submitting anything: the job runner starts scripts under `bash -eo pipefail`, and a loop over earlier
waves' task files (none yet) returned 1; the drivers now `set +e`. All 80 replicate `params.tsv` record
`perl_hash_seed` 1 and `perl_perturb_keys` 2, all 80 production ones 0 and 0 (read on morty; the oracle compares
outputs, not these records). From 09:54 UTC on 2026-10-20 to the end of the replicate, this session's SGE jobs
used at most 12 slots at once (qacct of the jobs named `mi_*`).

The calling scenarios (S01-S14, CC35; `tests/calling/morty/scenarios.py`, job `b7f01af3`) and the morty pytest (job
`8ea4081c`: 226 passed; the baseline run's 2 expected failures) first ran at ce75e4d. A first pytest run inside job
`b7f01af3` is not evidence: `qsub -b y` split its `bash -c` command, so it ran under the system python3 without pandas
(6 collection errors). That evidence went stale when `docs/fixes/calling.md`, a file the calling leaf owns, changed in
d8254f7 and 7ee619d (the only calling-owned change since ce75e4d), so both were re-run at 1e35ace: job `1d849669`,
2026-10-21 04:07-06:43 UTC, clone `repo_scen_1e35ace`, the scenarios capped at 11 SGE slots, then the pytest as SGE
job 6269684 on node704 (226 passed; the baseline run's 2 expected failures). All 14 scenarios pass again, and the
regenerated files differ from those of ce75e4d only in the commit, run paths and memory addresses.
