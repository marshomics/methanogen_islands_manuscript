# islandflow — an end-to-end TIGER2 + Islander genomic-island pipeline

Run [TIGER2 + Islander](https://github.com/sandialabs/TIGER) on a directory of genome
assemblies and get back tidy island tables, island/cargo sequences, and
publication-ready figures — with one install script and one run command.

```
input genomes ─▶ preflight: tools, Perl modules, TIGER tree + db, script interfaces, input validation
              ─▶ reference DB (combined + leave-one-out, or per taxon with --ref-meta)
              ─▶ Islander + TIGER2 + resolve3 + typing per genome (islesFinal.gff + done marker)
              ─▶ aggregate tables + cargo genes + replicon stats + island FASTA (collect_islands.py)
              ─▶ [optional] re-BLAST presence/absence, island families, MGE classes,
                 defense / cargo / replication, group comparisons, extra analyses
              ─▶ publication figures (PNG + editable-text SVG)
  every step ─▶ logs/steps.tsv (OK / FAILED / SKIPPED / NOT_APPLICABLE)
```

The wrapper installs TIGER at a pinned upstream commit plus an ordered patch series that makes it run on a
current system and fail loudly instead of silently (see [Why a wrapper](#why-a-wrapper)), checks that
installation before every run, and records what every step did. What changed relative to the June 2026 version
is listed in [CHANGELOG.md](CHANGELOG.md); the resolution of each audit finding is in
[resolutions/RESOLUTIONS.md](resolutions/RESOLUTIONS.md), and how the changes alter the June 2026 methanogen results
is in [docs/reports/before_after.md](docs/reports/before_after.md).

---

## Requirements

- Linux/macOS with bash, `conda` or (recommended) `mamba` (`setup.sh` uses mamba when it is on PATH)
- ~10 GB disk for the conda env + Pfam-A database
- Internet access at install time (`setup.sh` clones TIGER at the pinned commit and downloads Pfam-A release 25.0)
- For VirSorter2 (`--virsorter-db`): a `conda` command on PATH while the pipeline runs. VirSorter2 runs its
  Snakemake rules in the conda environments that `virsorter setup` created in its database, and stops when it
  finds no `conda` (the preflight checks only `virsorter --version`). Its rules also call a bare `python`, which
  must be the python of VirSorter2's own environment: activate that environment last (`conda activate --stack`)
  or put a small wrapper named `virsorter` first on PATH that runs it with its environment's `bin` first

Everything else (Prokka, tRNAscan-SE, Infernal, BLAST+, bedtools, HMMER, pftools, skani, Mash, minced, …) is
installed by `setup.sh` into a self-contained conda environment whose versions are pinned in `environment.yml`.
Two optional environments hold the heavy tools of single steps: `environment-mge.yml` (geNomad, CheckV,
VirSorter2; `--classify-mge`) and `environment-annotation.yml` (DefenseFinder, AMRFinderPlus, ISEScan;
`--annotate-cargo`).

## Installation

```bash
git clone <your-repo-url> islandflow
cd islandflow
bash setup.sh            # creates/updates the 'tiger_islander' conda env, installs + patches TIGER, verifies
conda activate tiger_islander
```

`setup.sh` is idempotent. It:

1. creates or updates the conda environment `tiger_islander` from `environment.yml` (conda-forge and bioconda
   only, pinned versions);
2. installs TIGER as upstream `sandialabs/TIGER` at the commit pinned in `patches/tiger/UPSTREAM.tsv` plus the
   patch series `patches/tiger/NN-*.patch`, applied in order without fuzz (see [Why a wrapper](#why-a-wrapper)).
   The state of the tree is recognised from the git blob hashes in `patches/tiger/MANIFEST.tsv`; a tree in an
   unrecognised state is never patched;
3. fetches TIGER's reference data (`TIGER/db/`) of the pinned commit when it does not match
   `patches/tiger/DB_MANIFEST.tsv`;
4. downloads Pfam-A release 25.0 to `TIGER/db/Pfam-A.hmm` when it is missing, then verifies `db/` by blob hash
   and checks that `Pfam-A.hmm` is an HMMER3 file;
5. disables the BioPerl version comparison in the environment's `prokka` script (it aborts on three-part
   version strings such as 1.7.8);
6. runs `bash setup.sh --check` inside the environment.

Sub-commands (none of them installs anything):

| Command | Effect |
|---------|--------|
| `bash setup.sh --check` | verify an existing installation (run it inside the activated environment): the TIGER tree must be `patched`, `TIGER/db/` must match `DB_MANIFEST.tsv` and `Pfam-A.hmm` must be HMMER3; then the calling tools (and every tool prokka declares compulsory), prokka's BioPerl modules, the Perl modules TIGER loads, the Python packages pandas, numpy, scipy, statsmodels and matplotlib, the TIGER-bundled `hmmsearch` and ARAGORN binaries, and `perl -c` of the 24 TIGER scripts the pipeline runs. Prints `SETUP_CHECK_OK` |
| `bash setup.sh --tiger-state DIR` | print the state of the TIGER tree in `DIR`: `patched`, `release4` (upstream + patches 01-21, the tree of 5c04581 to 06a51ee), `release3` (upstream + patches 01-15, the tree of the GTDB r232 archaea run, 979de01 to 3bb3b5e), `release2` (upstream + patches 01-14, the tree of 7b9737f), `release1` (upstream + patches 01-12, the tree of the 2026-10-19 release), `baseline` (upstream + patches 01-04, the tree the previous `setup.sh` produced), `pristine` (upstream as cloned), `unknown (...)` or `absent` |
| `bash setup.sh --patch-tiger DIR` | bring a `pristine`, `baseline`, `release1`, `release2`, `release3` or `release4` tree in `DIR` to `patched`; any other state is refused |
| `bash setup.sh --db-state DIR` | print `ok` when `DIR/db` holds every upstream `db/` file (sizes per `DB_MANIFEST.tsv`) and an HMMER3 `Pfam-A.hmm`, otherwise the problems |
| `bash setup.sh -h` | usage |

Environment variables of `setup.sh`: `ENV_NAME` (default `tiger_islander`), `TIGER_DIR` (default
`<repo>/TIGER`), `PFAM_VER` and `TIGER_URL` (defaults from `patches/tiger/UPSTREAM.tsv`: Pfam release 25.0 and
the upstream GitHub URL). `run_pipeline.sh` calls `setup.sh --tiger-state` and `--db-state` in its preflight, so
a run stops before any work when the TIGER tree or its database is not in the expected state.

### Optional environments

```bash
mamba env create -f environment-mge.yml          # --classify-mge: geNomad, CheckV, VirSorter2 (+ minced, Java, BLAST+)
genomad download-database <DBDIR>                # then --genomad-db <DBDIR>/genomad_db (or export GENOMAD_DB)
checkv download_database <CVDIR>                 # optional corroboration: --checkv-db (or export CHECKVDB)
virsorter setup -d <VSDIR> -j 4                  # optional corroboration: --virsorter-db (or export VIRSORTER_DB)
conda activate tiger_islander
conda activate --stack tiger_islander_mge        # the driver looks tools up on PATH

mamba env create -f environment-annotation.yml   # --annotate-cargo: DefenseFinder, AMRFinderPlus, ISEScan, prodigal
defense-finder update --models-dir DIR           # then --defensefinder-models DIR
amrfinder -u                                     # or amrfinder_update -d DIR, then --amrfinder-db DIR
```

The preflight of a run fails when a tool of a requested step is not on PATH (see [Preflight](#preflight)), so
make the optional environment's tools available alongside the core environment, for example by stacking it as
above.

## Usage

```bash
conda activate tiger_islander
bash run_pipeline.sh -i /path/to/genome_assemblies -o /path/to/output -j 8 -t A
```

Run the driver through `bash` (`run_pipeline.sh` is not marked executable in the repository).
`bash run_pipeline.sh -h` prints the option summary; the tables below list every option with its default.

### Options of run_pipeline.sh

Required:

| Option | Meaning | Default |
|--------|---------|---------|
| `-i DIR` | directory of genome assemblies (`.fna`, `.fa`, `.fasta`, `.fas`, each optionally `.gz`); see [Inputs](#inputs) | none (required) |
| `-o DIR` | output directory; created when missing, relative paths are made absolute; must not contain whitespace or shell metacharacters (TIGER builds unquoted shell commands from it) | none (required) |

Calling:

| Option | Meaning | Default |
|--------|---------|---------|
| `-j N` | genomes processed in parallel (genome validation and calling); also the thread or job count of the multi-threaded optional steps (per-taxon database build, skani, MGE screen, replication arCOGs, cargo annotation, Mash, CRISPR) and the number of genomes the re-BLAST runs in parallel | `4` |
| `-c N` | CPUs per genome, passed to `islander.pl` and `tiger.pl` as `-cpu` | `1` |
| `-t A\|B\|M\|G` | domain / genetic code: `A` archaea, `B` bacteria, `M` genetic code 4, `G` genetic code 25; passed to Islander and TIGER as `-tax` and to the analysis scripts as `--domain` | `A` |
| `--tiger-mode MODE` | TIGER2 mode: `auto`, `intact`, `circleOrigin` or `cross`; see [TIGER mode and assembly information](#tiger-mode-and-assembly-information) | `auto` |
| `--assembly-info FILE` | per-contig table `accession`, `contig`, `circular` (Y/N)[, `replicon_type`]; drives the automatic TIGER mode, the circularity both callers get (TIGER's `-circle` file) and the replicon types (chromosome / plasmid / virus / contig) | none |
| `--resolve-logic L` | `lenient` or `strict` logic of `resolve3.pl`; see [Resolve logic](#resolve-logic) | `lenient` |
| `--ref-meta FILE` | GTDB metadata (or a GTDB-Tk summary): per-taxon reference databases built by `bin/build_tiger_dbs.py`; see [Reference database](#reference-database) | none: one combined database of all input genomes |
| `-m FILE` | deprecated alias of `--ref-meta` (prints a warning); it no longer feeds `--extra-analyses`, use `--gtdb-meta` for that | none |
| `--pattern GLOB` | file-name glob selecting the inputs in `-i` (one glob, matched case-sensitively) | `*.fna *.fa *.fasta *.fas`, each optionally `.gz` (matched case-insensitively) |
| `--use-called-genomes` | do not call: use `OUTDIR/per_genome` as it is and run only the steps after calling. No genome is called, recomputed or compared with the current parameters and no reference database is built; every input genome needs a done marker with outcome `ok` or `no_islands` (others go to `logs/failed.list` and fail the calling step). See [Restarting a run](#restarting-a-run) | off |
| `--tiger-bin DIR` | TIGER `bin/` directory to use. Tree state and database are verified only for the bundled `TIGER/bin`; another directory is recorded in `logs/versions.tsv`, with a warning when its `db/` differs from the pinned commit | `TIGER/bin` of the repository, or the `TIGER_BIN` environment variable |

Aggregation, re-BLAST and figures:

| Option | Meaning | Default |
|--------|---------|---------|
| `--reblast` | island presence/absence across the reference genomes (`island_reblast.py`); see [docs/output_guide.md](docs/output_guide.md#island-presenceabsence-across-the-reference-set) | off |
| `--reblast-threads N` | threads per `blastn` call in the re-BLAST; `-j` still sets the number of genomes in parallel. The pinned BLAST+ 2.16.0 build hangs with more than one thread | `1` |
| `--taxonomy FILE` | `accession<TAB>taxon` table (header optional) for the island-load-by-taxon figure `bio_08_load_by_taxon`; an analysed genome without a taxon makes that figure, and so the `plots` step, fail unless `--allow-missing-metadata` is given | none |
| `--no-plots` | skip `plot_islands.py` | figures are drawn |

Group comparisons:

| Option | Meaning | Default |
|--------|---------|---------|
| `--compare FILE` | sample metadata (`accession` + the `--group-cols` columns): runs `compare_groups.py` and `adaptive_cargo.py`, gives the groups to the re-BLAST, MGE, defense, family-occupancy, db-RDA, beta-diversity, Mash and CRISPR steps, and is the `--design` of the extra analyses; see [Comparative analyses](#comparative-analyses-within--between-species-conditions--geography) | none |
| `--group-cols LIST` | grouping factors: comma-separated categorical columns of the `--compare` table, passed to every comparative script (numeric columns are refused as factors) | `species,location` |
| `--allow-missing-metadata` | leave out analysed genomes that have no metadata row, with a warning; without it such a genome makes the step fail. Each step that joins the metadata reports the join in its output directory (`metadata_join_report.tsv`; `genome_distance_metadata_join_report.tsv` for the Mash step) | off |
| `--cluster-islands` | cluster island sequences into families (`cluster_islands.py`, skani); with `--reblast` also per-family genome occupancy (`family_occupancy.py`) | off |
| `--tree` | Mash whole-genome distances and dendrogram (`genome_distance.py`) | off |
| `--rda` | db-RDA and variance partitioning (`island_rda.py`); needs `--cluster-islands` and `--compare` | off |
| `--rda-env-cols LIST` | environmental columns of the `--compare` table for the db-RDA (passed as `--env-cols`); needs `--rda`. Without it no environment fraction is fitted | none |
| `--betadiv` | turnover/nestedness, endemism and family co-occurrence (`island_betadiv.py`); needs `--cluster-islands` and `--compare` | off |
| `--phylo TREE` | host phylogeny (Newick): per-family gain/loss and codivergence (`island_phylo.py`, with `--cluster-islands`) and, with `--extra-analyses`, the phylogenetic signal of island carriage; needs `--cluster-islands` or `--extra-analyses` | none |
| `--crispr` | CRISPR spacer–island matching (`run_crispr.sh` + `crispr_match.py`; minced, Java, BLAST+) | off |

MGE classification:

| Option | Meaning | Default |
|--------|---------|---------|
| `--classify-mge` | classify each island into an MGE class and a mechanism category with an evidence tier (`run_mge_screen.sh` + `classify_and_analyze_islands.py`; with `-t A` also the archaeal replication screen `archaeal_replication.py` before classification); see [Classifying islands into MGE classes](#classifying-islands-into-mge-classes) and [Categories and evidence tiers](#categories-and-evidence-tiers) | off |
| `--genomad-db DIR` | geNomad database (required by `--classify-mge`) | environment variable `GENOMAD_DB`, else none |
| `--checkv-db DIR` | CheckV database; optional corroboration, CheckV is skipped without it | environment variable `CHECKVDB`, else none |
| `--virsorter-db DIR` | VirSorter2 database; optional corroboration, VirSorter2 is skipped without it | environment variable `VIRSORTER_DB`, else none |
| `--conjscan-profiles DIR` | CONJScan HMM profiles: an additional relaxase / mating-pair-formation profile search of the island proteins in the MGE screen | environment variable `CONJSCAN_PROFILES`, else none |

Defense, cargo and replication:

| Option | Meaning | Default |
|--------|---------|---------|
| `--defensefinder FILE` | DefenseFinder systems table of the same assemblies: islands vs defense systems (`defense_islands.py`); needs `--gff-dir` | none |
| `--gff-dir DIR` | GFF3 files, one per genome (the annotation DefenseFinder ran on); needs `--defensefinder` | none |
| `--annotate-cargo` | curated cargo annotation of the islands (`annotate_cargo.sh`: DefenseFinder with AntiDefenseFinder, AMRFinderPlus `--plus`, ISEScan, whichever are installed) | off |
| `--defensefinder-models DIR` | DefenseFinder models (`defense-finder update --models-dir DIR`) for `--annotate-cargo`; needed where `~/.macsyfinder` holds two Cas model packages | environment variable `DEFENSEFINDER_MODELS`, else not passed |
| `--amrfinder-db DIR` | AMRFinderPlus database for `--annotate-cargo` | environment variable `AMRFINDER_DB`, else not passed |
| `--replication-arcogs` | island proteins against the DNA-replication arCOG panel (`island_replication_arcogs.py`); needs an existing `--hmm-db` and `--arcog-table`; with `-t A --classify-mge` the search also runs before classification and feeds the evidence tiers (archaeal input only) | off |
| `--hmm-db FILE` | arCOG HMM database of `--replication-arcogs` (HMMER3, read with pyhmmer). `hmms/hmm/` is not tracked in the repository: put the database there or give its path | `hmms/hmm/arCOGs_combined.h3m`, or the `HMM_DB` environment variable |
| `--arcog-table FILE` | replication arCOG panel of `--replication-arcogs` | `hmms/arcog_replication.tsv`, or the `ARCOG_TABLE` environment variable |

Extra analyses:

| Option | Meaning | Default |
|--------|---------|---------|
| `--extra-analyses` | marker sensitivity, genome ecology, MGE co-occurrence and, with `--phylo`, phylogenetic signal; needs `--classify-mge` in the same run; the `--compare` table is their design. See [Extra analyses](#extra-analyses) | off |
| `--gtdb-meta FILE` | GTDB metadata, passed as `--meta`: required by the marker-sensitivity survey (SKIPPED without it) and an optional source of genome traits for genome ecology | none |

Help:

| Option | Meaning | Default |
|--------|---------|---------|
| `-h`, `--help` | print the usage summary | none |

Other environment variables: `run_pipeline.sh`, the per-genome runner and the cluster jobs set
`OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `MALLOC_ARENA_MAX=4` (the driver and runner also
`JAVA_TOOL_OPTIONS=-XX:+UseSerialGC -XX:CICompilerCount=2 -Xmx1g`, for the JVM of prokka's minced) unless the
caller already set them, so that thread pools sized by the node's cores fit an SGE per-slot `h_vmem` limit.
The per-genome runner also sets `PARALLEL_HOME` to a temporary directory under the per-genome output base
(`per_genome/.parallel.XXXXXX`, removed when the genome is done) unless the caller set it: prokka calls GNU
parallel, which otherwise keeps per-host files in `$HOME/.parallel` (patch 22).
`MI_ALLOW_SCRIPT_SKEW=1` is for testing only (it drops script options a script does not accept, see
[Preflight](#preflight)).

### Option combinations that stop a run

Usage errors exit with status 2 before any work starts: `-i` or `-o` missing; an input directory that does
not exist; `-j`, `-c` or `--reblast-threads` that is not a positive integer; a value of `-t`, `--tiger-mode` or
`--resolve-logic` outside its list; `--group-cols` or `--rda-env-cols` that is not a comma-separated list of
column names; a file given to `--ref-meta`, `--gtdb-meta`, `--assembly-info`, `--taxonomy`, `--compare`,
`--defensefinder` or `--phylo` that is missing or empty; a missing `--gff-dir`; with `--annotate-cargo`, a given
`--defensefinder-models` or `--amrfinder-db` that does not exist; with `--classify-mge`, a given
`--conjscan-profiles` that does not exist; `--defensefinder` without `--gff-dir` or the reverse; `--rda` or
`--betadiv` without `--cluster-islands` and `--compare`; `--phylo` without `--cluster-islands` or
`--extra-analyses`; `--rda-env-cols` without `--rda`; `--extra-analyses` without `--classify-mge`;
`--replication-arcogs` without an existing `--hmm-db` and `--arcog-table`; a missing TIGER `bin/`; an output or
TIGER path with whitespace or shell metacharacters; an unknown option or an option without its value.

### Preflight

Before any reference database or genome is processed, the preflight checks everything the requested steps need
and records it in `logs/versions.tsv` (component, version, path, needed by):

- the calling tools: perl, python3, prokka and every tool prokka itself declares compulsory (`prokka --depends`),
  tRNAscan-SE, cmscan, cmsearch, barrnap, hmmsearch, pfscan, bedtools, intersectBed, blastn, makeblastdb,
  blastdbcmd, blastdb_aliastool, and the binaries TIGER calls by path (`TIGER/bin/hmmsearch`, `aragorn1.1`,
  `aragorn1.2.40`), which must run;
- the Perl modules IPC::Run3, List::MoreUtils, List::Util, Getopt::Long, File::Spec, POSIX and Cwd, plus the
  BioPerl modules the installed prokka loads; the Python packages pandas, numpy and matplotlib (scipy,
  statsmodels, scikit-learn, networkx, dendropy, Biopython and pyhmmer are recorded when present);
- the tools of the requested optional steps: skani (`--cluster-islands`), mash (`--tree`), minced and Java
  (`--crispr`), geNomad and an existing `--genomad-db` directory when one is given (`--classify-mge`), CheckV
  and VirSorter2 when their databases are given, prodigal plus at least one of DefenseFinder, AMRFinderPlus or
  ISEScan (`--annotate-cargo`), pyhmmer (`--replication-arcogs`, and `-t A` with `--classify-mge`);
- the TIGER tree (`setup.sh --tiger-state`: the bundled tree must be `patched`) and its database
  (`setup.sh --db-state` must be `ok`), the pinned upstream commit, the sha256 of `resolve3.pl`, `typing.pl`,
  `tiger.pl` and `islander.pl`, and the pipeline commit (flagged when the checkout has uncommitted changes);
- the interface of every script a requested step will call: its `--help` must run and list the shared options
  the driver passes to it (genome table, domain, families, grouping, metadata and design options; cached in
  `logs/help/`). With `MI_ALLOW_SCRIPT_SKEW=1` (testing only) such options are dropped
  with a warning instead;
- the inputs: at least one genome file (`logs/genomes.list`); every genome validated by
  `bin/run_one_genome.sh --check` (`logs/genome_check.tsv`, see [Inputs](#inputs)); no two files with the same
  genome id; a usable `--assembly-info`.

Any failure records `preflight` as FAILED in `logs/steps.tsv`, prints the step summary and exits with status 1.
A geNomad database that is not configured at all is not a preflight error: the MGE screen step then fails.

### Run records and exit status

| File | Content |
|------|---------|
| `logs/steps.tsv` | one row per step of this run: `step`, `status` (OK, FAILED, SKIPPED, NOT_APPLICABLE), `rc`, `reason`, `seconds`; printed as a summary at the end of the run |
| `logs/versions.tsv` | tool, Perl-module, Python-package, TIGER and pipeline versions found by the preflight |
| `logs/genomes.list` | the input files of this run (sorted) |
| `logs/genome_check.tsv` | per input: `input`, `gid`, `n_contigs`, `total_bp`, `n50_bp`, `tiger_mode`, `mode_reason`, `complete`, `info_rows`, `error` |
| `logs/failed.list` | genomes that failed in this run: `gid`, `input`, `outcome`, `log`. Rewritten at the start of every run, so it is not cumulative across runs |
| `logs/calling_exit_codes.tsv` | the exit status of the per-genome runner for every input of this run |
| `logs/steps/<step>.log` | output of each step (`calling.log` for the per-genome runs, `refdb.log` for the combined database) |
| `logs/help/` | the `--help` text of every script used, from the interface check |

A step is OK when it exited 0. It is FAILED when it exited non-zero (other than 3) or did not write its main
output; the reason says why and names the step's log. It is SKIPPED when an input it needs is missing because an earlier step
failed or was not run, or because an optional input was not given (for example the marker-sensitivity survey
without `--gtdb-meta`). It is NOT_APPLICABLE when its script exited 3 with a `NOT_APPLICABLE:` reason (for
example an archaeal-only panel with `-t B`), when no island was called in any analysed genome, or when the step
whose output it needs was itself not applicable. The full list of step names is in
[docs/output_guide.md](docs/output_guide.md#step-records-logsstepstsv).

`run_pipeline.sh` exits with status 1 when any step FAILED (a single failed genome makes the `calling` step
FAILED), 2 for a usage error, and 0 otherwise; SKIPPED and NOT_APPLICABLE steps do not change the exit status,
so read `logs/steps.tsv`. The last line of the output is `RESULT: OK` or `RESULT: FAILED (...)`. A failed genome
does not stop the run: the later steps use the genomes that finished.

Each requested step deletes its previous outputs before it runs, so a failed or skipped step never leaves an
older result that looks current. Outputs of optional steps that are not requested in a run are left as they
were; `logs/steps.tsv` tells which steps belong to the current run.

### Restarting a run

Rerun the same command on the same output directory. A genome is reused only when
`per_genome/<gid>/status.tsv` records outcome `ok` or `no_islands` **and** `per_genome/<gid>/params.tsv` is
identical to the parameters of the new run: input path and content checksum, `-t`, nickname, the TIGER mode
actually chosen, resolve logic, leave-one-out, the digest of the reference-database manifest, the digest of the
genome's `--assembly-info` rows, and the TIGER code (a digest of `patches/tiger/MANIFEST.tsv` for the bundled
tree, the path for another `--tiger-bin`). Otherwise the runner prints `[rerun]` with the
differences, deletes the genome directory and recomputes the genome from scratch (TIGER skips any step whose
product exists, so partial results are never reused). A genome that failed or was interrupted is always
recomputed.

`--use-called-genomes` turns the comparison off: the driver takes `per_genome/` as it is, records the calling step
from the done markers (`refdb` is `SKIPPED`) and runs the steps after calling. Use it to repeat the downstream
steps on genomes called elsewhere, for example after a pipeline change whose effect on the calls has been measured
and only the affected genomes were called again (`tools/resolve3_effect/`, `tools/islander_effect/`). The run
does not check that the calls belong to the current pipeline version; that is the caller's evidence to keep.

The combined reference database is part of every genome's parameters: adding or changing an input genome
rebuilds it and therefore re-runs every genome. With per-taxon databases (`--ref-meta`) only the genomes whose
database membership changed are re-run.

### TIGER mode and assembly information

TIGER2 has three modes (described, with a figure, in TIGER's own [README](TIGER/README.md)): `intact` finds
islands that lie within one contig; `circleOrigin` also finds islands that wrap around the origin of a circular
replicon (complete assemblies); `cross` also finds islands whose ends lie on different contigs of a draft
assembly (only the terminal fragments of an island split into several pieces are included).

With `--tiger-mode auto` (default) the mode is chosen per genome: `circleOrigin` when every contig of the genome
is marked circular in `--assembly-info`; `cross` for an assembly with more than one contig; `intact` otherwise
(a single contig without assembly information, or a single linear contig). An explicit mode applies to every
genome; `circleOrigin` for a genome of which `--assembly-info` marks some contigs linear gives a warning. Both callers
get the same circularity: the per-contig `circular`/`linear` file built from `--assembly-info` when the genome has
rows there, `L` (linear) for a multi-contig assembly without them, and `C` (circular) for a single sequence.
TIGER receives `-circle` in `intact` mode (`cross` treats contigs as linear, `circleOrigin` as circular);
Islander always receives it. Genomes whose contigs are all circular per `--assembly-info` also get `-complete`.

The mode actually used is recorded in `per_genome/<gid>/status.tsv`, in the genome table (`tiger_mode`) and,
with the reason, in `logs/genome_check.tsv`. Because the June 2026 runs used `intact` mode for every genome, a
rerun in `auto` mode can call islands that span contig breaks or the origin and so changes island sets.

`--assembly-info FILE` is a tab-separated table with a header:

| Column | Content |
|--------|---------|
| `accession` | genome id (the file name without `.gz` and the sequence extension) |
| `contig` | contig identifier (first word of the FASTA header) |
| `circular` | `Y` or `N` (case-insensitive) |
| `replicon_type` (optional) | `chromosome`/`chr`, `plasmid`/`plm`, `virus`/`phage`/`vir`, or `contig`/`scaffold`/`scf`/`unknown` |

A genome with rows must list each of its contigs exactly once and no contig that is not in its FASTA file;
otherwise it fails validation and the preflight stops the run, as it does for duplicated
(`accession`, `contig`) rows or `circular` values other than Y/N. Genomes without rows get their mode from their
contig count (with a warning). Replicon types replace TIGER's size-based typing: they are written per genome as
`genome.replicons` for the patched `dnaStats.pl` and appear in `results/replicon_summary.tsv`. The re-BLAST uses
the circularity to extract flanks across the origin of circular contigs.

### Resolve logic

`resolve3.pl` merges the Islander and TIGER calls and cuts tandem arrays. `--resolve-logic lenient` (default; the
June 2026 results used it) uses a 2-kb minimum island length and lets any annotated mobility gene except Xer,
integron integrase and homing-endonuclease (`Hom_end_hint`) annotations act as a cut point; `strict` uses 5 kb
and only Y-/S-integrases and transposases. In both cases `typing.pl` then rejects islands shorter than 5 kb
(summed over all coordinate segments), with a crossover of 300 bp or more, or without a Y-/S-integrase. A
comparison of the two logics on the June 2026 intermediates is in
[tests/calling/evidence/CC35_resolve_logic.tsv](tests/calling/evidence/CC35_resolve_logic.tsv).

Upstream `resolve3.pl` could write two islands under one ID (it rebuilds the ID of a cross-contig island from
TIGER's short name, so calls that TIGER named `X` and `X.2` both came out as `X`) and an island without a sequence
name (the second piece of a cross-contig call read with its ends swapped). Both are fixed in `resolve3.pl` itself
(patches 21 and 20). The runner still checks every `resolve3.gff` before typing: `bin/dedup_island_ids.py`
(patch 16) renames repeated IDs only, to the ID of the TIGER call with the same coordinates, else to `X.K`, and
keeps the original as `resolve3.raw.gff`; `bin/drop_unplaced_islands.py` (patch 17) removes rows without a
sequence name and lists them in `resolve3_dropped.tsv`. With the patched `resolve3.pl` neither step has anything
to change in the 21,232 genomes of the GTDB r232 archaea run.

### Reference database

TIGER is comparative: it calls an island by finding a reference genome where the locus is *uninterrupted*. By
default the pipeline builds **one BLAST database from all input genomes** (`refdb/all_genomes`, contigs renamed
`<genome>__<contig>`; `refdb/refdb_genomes.tsv` lists accession, source file, sha256 and contig count of every
member) and runs each genome **leave-one-out**: its own contigs are removed through a BLAST alias database
(`per_genome/<gid>/loo_db`), which is verified with `blastdbcmd`. The database is reused only when its manifest
is unchanged and it opens; otherwise it is rebuilt. A genome fails when leave-one-out would remove none of its
contigs (unless the database manifest says it is not a member), only some of them, or every sequence of the
database. This works best when the input contains multiple related genomes.

For large, taxonomically structured sets, `--ref-meta FILE` (GTDB metadata or a GTDB-Tk summary) builds
**per-taxon reference databases** with `bin/build_tiger_dbs.py` in `OUTDIR/tiger_dbs/` (`genome_to_db.tsv`,
`db_summary.tsv`, one `<db>.members.tsv` per database). A genome is matched to its metadata row by genome id,
GCA/GCF accession (or its GenBank/RefSeq twin), ignoring GTDB's `RS_`/`GB_` prefixes. Its reference set is the
lowest rank up to genus with at least three genomes besides the query, capped at 200 members (GTDB
representatives first); a genome whose genus has fewer is used with the genus set and flagged `below_min_refs`,
and a genome without any other genome in its genus is an error. When some input genome gets no database, the
`refdb_coverage` step is FAILED and calling is SKIPPED. The driver uses the script's defaults; run
`build_tiger_dbs.py` directly for other settings (`--min-refs`, `--max-refs`, `--max-level`, `--genome-map`).

Each genome records the database it was called against in `per_genome/<gid>/reference_db.tsv` (source, prefix,
level, taxon, number of reference genomes, manifest, whether the query is a member, sequences removed by
leave-one-out). `collect_islands.py` copies source, level, taxon and size into `island_calls.tsv` and the genome
table as `ref_db_source`, `ref_db_level`, `ref_db_taxon` and `ref_n_genomes` (`combined`, `all_inputs`, `all`
and the number of other input genomes without `--ref-meta`), so calls made against genus-level or sparse
references can be flagged. Islander (tRNA-anchored) needs no reference and works either way.

### Running on a cluster (SGE)

For thousands of genomes, `cluster/make_tiger_batches.py` writes SGE jobs that run the pipeline's own
per-genome runner, `bin/run_one_genome.sh`, in batches (no embedded copy of it), followed by one aggregation job.
The jobs therefore write the same per-genome directories and done markers as `run_pipeline.sh`. Build the
reference database first: per-taxon databases with `bin/build_tiger_dbs.py` (`--genome-to-db genome_to_db.tsv`),
or one database whose contigs are named `<genome>__<contig>`, such as the `refdb/all_genomes` that
`run_pipeline.sh` writes (`--tiger-db PREFIX`).

```bash
python3 cluster/make_tiger_batches.py --assemblies-dir genomes/ --jobdir jobs/ --outbase out/per_genome \
    --tiger-db out/refdb/all_genomes --leave-one-out --tax A --genomes-per-job 4
bash jobs/submit_all.sh
```

- Required: `--assemblies-dir DIR` or `--genome-list FILE`, `--jobdir`, `--outbase`, and `--tiger-db PREFIX` or
  `--genome-to-db FILE`. There are no site defaults. Pass `--leave-one-out` so that each genome is excluded from
  its own reference database, as `run_pipeline.sh` always does.
- Calling options as in the driver: `--tax` (`A`), `--tiger-mode` (`auto`), `--assembly-info`,
  `--resolve-logic` (`lenient`), `--cpu` (CPUs per genome, 1), `--tiger-bin`; `--pattern` (repeatable) selects
  files in `--assemblies-dir`. Genome ids must be unique.
- Jobs: `--batch-size` genomes per SGE job (250), `--genomes-per-job` genomes run in parallel inside a job (4),
  `--pe` parallel environment (`parallel`, with genomes-per-job × cpu slots), `--h-rt` (48:0:0), `--h-vmem`
  (8G per slot), `--name`, `--logdir` (default `<jobdir>/stdout`), `--results-dir` (default
  `<jobdir>/results`).
- Environment: jobs inherit the submitting shell's environment (`qsub -V`) unless `--activate CMD` gives a
  command to run first (for example a conda activation). No e-mail is sent unless `--email ADDRESS` is given.

It writes `batches/batch_<NNN>.list` (the genomes of each batch), `submit/tiger_b<NNN>.sh` (one job per batch:
every genome's exit status goes to `failed/batch_<NNN>.exit_codes.tsv` and the failed genomes to
`failed/batch_<NNN>.list`; the job exits 1 when any genome failed or did not run), `submit/collect.sh` (the aggregation job:
`collect_islands.py --genome-list` over exactly the submitted genomes into the results directory, plus
`<jobdir>/genomes.list` and `<jobdir>/failed.list`; it exits non-zero when aggregation failed or any genome
failed or did not run) and `submit_all.sh` (submits every batch, then the aggregation job held with
`-hold_jid` until all batch jobs ended). The cluster path covers calling and aggregation only; the optional
analyses and figures are steps of `run_pipeline.sh`.

## Inputs

A directory of genome assemblies in FASTA, one assembly per file (`.fna`, `.fa`, `.fasta`, `.fas`, optionally
gzipped; `--pattern` selects other names). The genome id (`<gid>`) is the file name without `.gz` and the
sequence extension (`G0010_i1.fna.gz` → `G0010_i1`); it names `per_genome/<gid>/` and prefixes the contigs of the
combined reference database (`<gid>__<contig>`). The `accession` key of every table and metadata join is the
GCA_/GCF_ assembly accession inside the genome id when it has one (`GCF_000005845.2_ASM584v2.fna` →
`GCF_000005845.2`), else the genome id itself (`G0010_i1`); two inputs with the same accession stop the collect
step. Every file is validated by `bin/run_one_genome.sh --check` before any genome
runs (`logs/genome_check.tsv`), and any failure stops the run:

- the genome id must match `[A-Za-z0-9][A-Za-z0-9._+-]*` and must not contain `__`; two files with the same
  genome id are refused;
- the file must be FASTA (no sequence before the first header) with at least one sequence and no empty
  sequence; CRLF line ends are accepted;
- contig identifiers (the first word of each header) must be unique within the file and must not contain `|`
  or `__`;
- `<gid>__<contig>`, the identifier used in the reference database, must be at most 50 characters (the limit of
  `makeblastdb -parse_seqids`).

Contig identifiers need not be unique across the input set: contigs are renamed `<genome>__<contig>` in the
reference database.

Tables given to options are tab-separated with a header (except `--taxonomy`, where it is optional); CRLF line
ends are accepted, and duplicated or empty keys are errors:

| Table | Required columns | Optional columns |
|-------|------------------|------------------|
| `--compare` | `accession`, the `--group-cols` columns (categorical) | `lat`, `lon` (distance-decay), `genome_size` (genome length where the genome table has none), `assembly_N50`, `completeness` (detection diagnostics), numeric columns named in `--rda-env-cols`. With `--reblast`, a `species` column is required (same- vs cross-species references) |
| `--assembly-info` | `accession`, `contig`, `circular` | `replicon_type` (see [TIGER mode and assembly information](#tiger-mode-and-assembly-information)) |
| `--taxonomy` | accession, taxon | |
| `--ref-meta` | GTDB metadata (`accession` or `ncbi_genbank_assembly_accession`, and `gtdb_taxonomy`) or a GTDB-Tk summary (`user_genome`, `classification`) | `gtdb_representative` |
| `--gtdb-meta` | GTDB metadata keyed by `accession`, with `gtdb_taxonomy` (or `classification`) | trait columns such as `gc_percentage`, `coding_density`, `checkm2_completeness` (genome ecology) |

Metadata keys are matched to the `accession` key exactly; the GTDB tables (`--ref-meta`, `--gtdb-meta`) are also matched
with the `RS_`/`GB_` prefix removed and by GCA/GCF accession twin.

## Outputs

```
output/
├── logs/                          # run records (see "Run records and exit status")
│   ├── steps.tsv  versions.tsv  genomes.list  genome_check.tsv  failed.list  calling_exit_codes.tsv
│   ├── steps/<step>.log           #   output of every step
│   └── help/                      #   --help of every script used (interface check)
├── refdb/                         # combined reference DB (all_genomes.*) + refdb_genomes.tsv
├── tiger_dbs/                     # per-taxon reference DBs with --ref-meta (genome_to_db.tsv, db_summary.tsv)
├── per_genome/<gid>/              # one directory per genome
│   ├── status.tsv                 #   done marker, written last
│   ├── params.tsv                 #   inputs that decide whether a restart reuses the genome
│   ├── reference_db.tsv           #   reference DB used (source, level, taxon, size, leave-one-out counts)
│   ├── run.log                    #   all tool output
│   ├── genome.fa                  #   staged, decompressed assembly (TIGER requires this name)
│   ├── islander/                  #   Islander's own working directory (islander.gff)
│   ├── genome.island.merge.gff    #   TIGER's raw calls
│   ├── resolve3.gff               #   merged calls before typing
│   ├── resolve3.raw.gff           #   resolve3.pl's output, only when a pre-typing step changed it (patches 16-17)
│   ├── resolve3_dropped.tsv       #   island rows without a sequence name, removed before typing (patch 17)
│   ├── resolve3_renamed.tsv       #   the repeated IDs renamed before typing (patch 16)
│   ├── islesFinal.gff             #   final merged + typed island calls
│   ├── genome.gff, genome.stats   #   TIGER's annotation and per-replicon stats
│   ├── loo_db.*                   #   leave-one-out alias of the reference DB
│   └── isles.fa, Isles/…          #   TIGER's own island sequences
├── results/
│   ├── island_calls.tsv               # one row per QC-passing island (all fields + gene summary)
│   ├── island_summary_per_genome.tsv  # the genome table: one row per input genome
│   ├── island_genes.tsv               # island cargo: one row per (island, gene)
│   ├── replicon_summary.tsv           # per replicon: length, GC, type, island load
│   ├── island_sequences.fna           # island nucleotide sequences (headers = island_uid)
│   ├── genomes_without_islesFinal.txt # genomes to resubmit (status failed or not_run)
│   ├── island_reference_status.tsv, island_presence_absence.tsv,
│   │   island_presence_absence_sensitivity.tsv, island_presence_absence_flank_identity.tsv  # --reblast
│   ├── families/                      # --cluster-islands
│   ├── family_occupancy/              # --cluster-islands + --reblast
│   ├── mge/, island_mge_analysis/     # --classify-mge (screen, classification)
│   ├── defense_islands/               # --defensefinder + --gff-dir
│   ├── curated_cargo.tsv, cargo_raw/  # --annotate-cargo
│   ├── replication_arcogs/            # --replication-arcogs
│   ├── genome_distances.tsv, genome_dendrogram.{png,svg}  # --tree
│   └── extra_analyses/                # --extra-analyses
├── compare/                       # --compare: figures + stats/, adaptive_cargo/; rda/, betadiv/, phylo/, crispr/
└── plots/                         # PNG + SVG figures (see below)
```

Islander works in `per_genome/<gid>/islander/` (its own working directory, with its own annotation and
statistics) and TIGER in `per_genome/<gid>/`. `per_genome/<gid>/status.tsv` is the done marker, written last,
and `per_genome/<gid>/params.tsv` decides whether a restart reuses the genome (see
[Restarting a run](#restarting-a-run)).

- `island_calls.tsv` has one row per island that passed TIGER's QC (`typeok` not `Reject`). Islands are keyed
  by `island_uid` = `accession__island_id`; `island_id` is TIGER's id with `|` replaced by `_` (the original is
  in `tiger_island_id`), and new runs give each genome its own nickname, so ids look like `G0010_i1.7.K`. The
  support column is `supp` (raw); `supp_pct_of_genome_max` is column 8 of `islesFinal.gff` (100 for the best
  island of every genome by construction). The table ends with `ref_db_source`, `ref_db_level`, `ref_db_taxon`
  and `ref_n_genomes`; `--classify-mge` adds the MGE class columns.
- The genome table has one row per input genome with `status` `ok` (finished, at least one QC-passing island),
  `no_islands` (finished, none), `failed` or `not_run`, plus `status_source`, `status_reason`, the tool exit
  codes, `n_contigs`, `n50_bp`, `tiger_mode`, island counts by type, source and site, and the `ref_db_*`
  columns. Every downstream analysis uses the genomes with status `ok` or `no_islands`, the latter as zeros.
  Islands per Mb and % genome in islands are descriptive.
- `island_genes.tsv` gives each cargo gene a `category` (`RM`, `TA`, `CAS`, `CONJ`, `MOB`, `REP`, `PAR`,
  `integrase`, `integron-integrase`, `transposase`, `recombinase`, else `hypothetical` or `other`) with the
  evidence behind it in `category_evidence`.

See [`docs/output_guide.md`](docs/output_guide.md) for the meaning of every column, the per-genome files, the
step and status vocabularies, the island-type / reject rules and how to judge confidence.

## Figures

Each figure is written as **`<name>.png`** (300 dpi) and **`<name>.svg`**. The SVG
keeps text as **editable text objects** (`svg.fonttype='none'`) in a standard
sans-serif font, so it opens in Adobe Illustrator / Inkscape with labels you can
edit. (If the editing machine lacks Arial it falls back to DejaVu Sans; pass
`--svg-paths` to `plot_islands.py` to convert text to vector outlines instead.)

Diagnostic: `diag_01_pipeline_qc` (genome status counts and rejected islands), `diag_02_island_length`,
`diag_03_confidence` (island score and raw TIGER `supp`), `diag_04_crossover`, `diag_05_source`.

Biological / ecological / evolutionary: `bio_01_island_type`,
`bio_02_integration_sites` (tRNA vs protein + tRNA hotspots), `bio_03_island_load`
(per genome + per Mb, zero-island genomes included), `bio_04_pct_genome_in_islands`, `bio_05_cargo_categories`,
`bio_06_replicon_load` (chromosome vs plasmid), `bio_07_size_by_type`,
`bio_08_load_by_taxon` (with `--taxonomy`), `bio_09_size_ecdf` (phage vs other island length; a KS test is shown
only with island families, on one value per family, so with `--cluster-islands`), `bio_10_load_vs_genome_size`
(island count against genome size with a Poisson/negative-binomial model and a log genome-length offset;
coefficients in `bio_10_load_vs_genome_size_glm.tsv`), `bio_11_gc_vs_pfam_foreign` (GC deviation vs Pfam
foreign-enrichment, formerly `bio_11_amelioration`) and `bio_12_coding_density` (CDS per kb and hypothetical
fraction vs island length).

Per-genome figures use the analysed genomes (status `ok` or `no_islands`). Every figure is attempted; the
`plots` step reports `figures: N attempted, M made, S skipped, F failed` with a reason for each skip, and any
failed figure makes the step FAILED. A figure's files from a previous run are deleted before it is drawn.

## Comparative analyses (within / between species, conditions & geography)

Given a sample-metadata table, the pipeline compares islands across groups — designed
for cases like two species sampled at several locations. Add `--compare metadata.tsv`
and turn on the steps that need extra tools:

```bash
bash run_pipeline.sh -i genomes/ -o output/ -j 8 -t A \
  --compare metadata.tsv --cluster-islands --tree --reblast
```

Metadata TSV (tab-separated, header): `accession` and the `--group-cols` columns (default `species`,
`location`) are required; `lat`, `lon`, `genome_size`, `assembly_N50` and `completeness` are used when present
(see [Inputs](#inputs)).

Every comparative script follows the same design:

- **Unit and universe.** The unit is the genome. The analysed genomes are those with status `ok` or
  `no_islands` in the genome table; genomes without islands take part as zeros. Island-, gene- and system-level
  data are aggregated to genomes, permuted within genomes, or collapsed to island families, never treated as
  independent draws.
- **Metadata.** An analysed genome without a metadata row stops the step unless `--allow-missing-metadata` is
  given; each step that joins the metadata reports the join in `metadata_join_report.tsv` in its output
  directory.
- **Factors.** Only `--group-cols` columns are grouping factors (a column holding numbers is refused). Each
  factor is tested conditional on the others, because species and location can be confounded: count models with
  drop-one likelihood-ratio tests, PERMANOVA with marginal sums of squares and permutations within strata of the
  other factors, and genome-level permutation tests within strata.
- **Reporting.** Groups with fewer than 3 genomes are reported without a p-value. Every table of tests has a
  `q_BH` column (Benjamini–Hochberg over the table), and effect sizes come with 95% confidence intervals and the
  numbers of genomes behind them. A step that is not applicable to the data exits with a `NOT_APPLICABLE:`
  reason instead of writing empty results.

Everything from `compare_groups.py` lands in `output/compare/` — figures as PNG + editable SVG, statistics in
`compare/stats/*.tsv`:

- **island burden** — a count model of islands per genome (Poisson with a log genome-length offset; negative
  binomial only when a boundary-corrected likelihood-ratio test supports it) with all grouping factors jointly.
  `stats/load_tests.tsv` holds one likelihood-ratio test per factor, conditional on the others, with rate
  ratios and 95% CIs, model family, dispersion, n and the number of zero-island genomes;
  `stats/load_count_glm.tsv` holds the coefficients (SE, z, p, rate ratio with CI); `stats/load_descriptive.tsv`
  holds per-group n, zero-island n, mean and median islands, islands per Mb and % genome in islands (descriptive
  only); `stats/load_quality_diagnostic.tsv` gives the rate ratio per doubling of N50 or contig count and per 10
  points of completeness in the same model (detection-bias diagnostic). A genome without a length (genome table,
  else metadata `genome_size`) stops the block. Figures `cmp_load_by_<factor>`, `cmp_load_raincloud_by_<factor>`,
  `cmp_diag_load_vs_<covariate>`;
- **island type, caller agreement and MGE class** — carriage of each category among island-carrying genomes,
  tested with group labels permuted within strata of the other factors, with Mantel–Haenszel odds ratios
  (`stats/type_enrichment_by_<factor>.tsv`, `stats/source_enrichment_by_<factor>.tsv`,
  `stats/mge_class_enrichment_by_<factor>.tsv`; figures `cmp_type_by_<factor>`, `cmp_source_by_<factor>` and
  `cmp_mge_class_by_<factor>`, labelled descriptive). A column with a single category is not tested (`stats/notes.tsv` says so). MGE classes
  come from `results/island_mge_analysis/island_mge_classification.tsv`; `plasmid_score_only` is tested as a
  provisional class of its own and `unclassified` islands are drawn but not tested;
- tRNA integration-site usage heatmaps (`cmp_site_usage_by_<factor>`), cargo categories
  (`cmp_cargo_category_by_<factor>`) and, with `--annotate-cargo`, curated systems
  (`cmp_curated_system_by_<factor>`), and amelioration (GC / dinucleotide / foreignness scores,
  `cmp_amelioration_by_<factor>`) — all descriptive;
- **island-family content** (`--cluster-islands`) — Jaccard distances between genomes that carry at least one
  family (island-free genomes are counted, not compared); `stats/family_permanova.tsv` (all factors in one
  model, marginal terms, permutations within strata of the other factors), `stats/family_permdisp.tsv`, PCoA
  `cmp_family_pcoa`; family sharing within vs between groups against a genome-label permutation null
  (`stats/family_sharing_classification.tsv`, `stats/family_sharing_null.tsv`, `cmp_family_sharing`); a
  clustered presence/absence heatmap (`cmp_family_presence_absence_heatmap`); family richness and rarefaction
  (`cmp_richness_by_<factor>`, `cmp_rarefaction_by_<factor>`);
- **distance-decay** (needs `lat`/`lon`) — a one-sided Mantel test of island-content distance against geographic
  distance, run only with more than 3 distinct sites, and a partial Mantel controlling whole-genome relatedness
  with `--tree` (`stats/distance_decay_mantel.tsv`, `cmp_distance_decay`);
- **island ANI vs host distance** (`--cluster-islands` + `--tree`) — every within-family island pair,
  per-family one-sided Mantel tests and a pooled test permuting genomes within families
  (`stats/island_vs_genome_distance.tsv`, `cmp_island_ani_vs_genome_distance`);
- orthologous-locus occupancy by group (`--reblast`; `cmp_occupancy_by_<factor>`, descriptive);
- `stats/analysis_universe.tsv` (every genome of the genome table, the analyses it entered and why not the
  others), `stats/group_sizes.tsv` and `stats/notes.tsv` (blocks skipped and why). A block that raises an error
  is recorded in `stats/notes.tsv`, the other blocks still run, and the step is then FAILED.

**Per-family genome occupancy** (`--cluster-islands` + `--reblast`; `family_occupancy.py`, outputs in
`results/family_occupancy/`): for each island family and analysed genome, one of `present` (the genome has a
called island of the family), `absent_empty_site` (an empty integration site was found at a member island's
locus and no occupied one — a defensible absence), `occupied_by_other` (the site holds a called island of
another family), `occupied_unknown` (the site holds an insertion without a called island), `mixed`, `ambiguous`
or `not_assessed`. An insertion of the island's size is not taken as carriage: every occupied site is checked
against the called islands of the reference genome. Carriage is tested as `present` vs `absent_empty_site` only,
with labels permuted within strata of the other factors (`family_carriage_by_group.tsv`); the other states are
excluded and counted. Other outputs: `family_occupancy_matrix.tsv`, `family_occupancy_summary.tsv`,
`family_genome_occupancy_long.tsv`, `site_occupants.tsv`.

The methods and the defensibility caveats — detection bias, species/location
confounding, phylogenetic non-independence, FDR, sample size — are in
[`docs/analysis_plan.md`](docs/analysis_plan.md). The Mash dendrogram is for structure
and as the partial-Mantel covariate, not a substitute for a core-gene ML phylogeny.

### Island families

`cluster_islands.py` (`--cluster-islands`) compares all island sequences with skani. Two islands are linked when
skani reports ANI ≥ 95% (`--min-ani`) and an aligned fraction ≥ 50% (`--min-af`) on **both** islands
(`--af-rule both`). Families are **complete-linkage** clusters of these links (`--linkage complete`), so every
pair of islands in a family is linked and a family's minimum pairwise ANI is at least 95%; islands cannot be
chained into one family through intermediates. skani runs with small-genome parameters (`--skani-preset small`)
because most islands are shorter than 20 kb. The pipeline uses these defaults; run `cluster_islands.py`
directly to change them. Outputs in `results/families/`: `island_families.tsv` (`island_uid`, `accession`,
`island_id`, `family_id`, `family_size`, `family_n_genomes`, `length_bp`), `family_presence_absence.tsv`
(family × genome with ≥ 1 island), `family_summary.tsv` (minimum/maximum ANI, diameter, edge density),
`within_family_ani.tsv` (every within-family island pair, with `skani_reported` and `passes_edge_rule`) and
`clustering_info.tsv`. A missing or failing skani makes the `cluster` step FAILED without writing placeholder
families, and every family-based step is then SKIPPED; an empty island set makes it NOT_APPLICABLE.

When clustering succeeded the driver passes the family tables to the scripts that take them:

- `--families results/families/island_families.tsv`: `compare_groups.py` (distinct families next to counts),
  `classify_and_analyze_islands.py` (cargo enrichment on families), `defense_islands.py` (subtype enrichment on
  family acquisitions), `adaptive_cargo.py` (distinct families per category), `island_replication_arcogs.py`
  (copy groups), `family_occupancy.py`, `plot_islands.py` (family-level size test) and `run_crispr.sh` /
  `crispr_match.py` (where `--island-families` is the deprecated spelling, still accepted with a warning);
- `--family-matrix results/families/family_presence_absence.tsv`: `compare_groups.py`, `island_rda.py`,
  `island_betadiv.py`, `island_phylo.py`, `genome_distance.py`;
- `--within-family-ani results/families/within_family_ani.tsv`: `compare_groups.py`, `island_phylo.py`.

### Ecological & evolutionary add-ons

Four further analyses, each behind its own flag (`--rda`, `--betadiv` and the gain/loss part of `--phylo` build
on `--cluster-islands`; `--crispr` also runs without it):

```bash
bash run_pipeline.sh -i genomes/ -o output/ -t A \
  --compare metadata.tsv --cluster-islands --reblast \
  --rda --rda-env-cols temperature,ph --betadiv --phylo host_coregene.nwk --crispr
```

(`temperature,ph` stands for numeric columns of your metadata table.)

- `--rda` — distance-based RDA + variance partitioning (`island_rda.py`): how much of island-content variation
  each predictor set explains, uniquely and jointly (adjusted R²). Distances are sqrt(Jaccard) between genomes
  that carry families. There is one predictor set per `--group-cols` column; environmental variables enter
  only when named with `--rda-env-cols` (passed as `--env-cols`, z-scored), and without it no environment
  fraction is fitted; coordinates form a set only when `island_rda.py` is run directly with `--coord-cols`
  (the pipeline does not pass it). `rda_tests.tsv` gives marginal tests (each set alone, labelled confounded),
  conditional tests of each unique fraction (partial db-RDA) and the full-model test, with `q_BH`. Genomes with a
  missing value in a variable used, island-free genomes and groups below 3 genomes are excluded and listed in
  `rda_genomes.tsv`; nothing is imputed. Output `compare/rda/` (`rda_variance_partition.tsv`, `rda_tests.tsv`,
  `rda_genomes.tsv`, `cmp_rda_ordination`, `cmp_rda_varpart`).
- `--betadiv` — `island_betadiv.py`: Baselga turnover-vs-nestedness of family content (genomes without families
  are excluded and counted), with the within- vs between-group difference tested by permuting group labels among
  genomes within strata of the other factors and a delete-one-genome jackknife CI (`betadiversity_tests.tsv`);
  per-site endemism (sites from the `location` column) against a site-label permutation null and a rarefied count
  (`family_endemism.tsv`, `endemism_by_site.tsv`, UpSet figure); family co-occurrence / exclusion for families of
  intermediate prevalence, with presence permuted within species × location strata and Mantel–Haenszel odds
  ratios (`family_cooccurrence.tsv`, association `co-occur`, `exclude` or `none`). Output `compare/betadiv/`.
- `--phylo TREE` — `island_phylo.py`: with a host core-genome Newick tree, gains and losses per family by
  unit-cost Sankoff parsimony (exact on polytomies; by default an island-free ancestor is placed above the root),
  with Dollo counts alongside, labelled `singleton`, `ancestral`, single gain (clade / with losses) or
  `multiple gains (candidate horizontal transfer)`; and a per-family codivergence test (one-sided Mantel of host
  patristic distance vs island distance from `within_family_ani.tsv`, families with at least 4 carriers).
  Families that are not significant or cannot reach significance are labelled inconclusive, never horizontal.
  Tree tips that are not analysed genomes are pruned and island-free genomes count as absences. Output
  `compare/phylo/` (`family_gain_loss.tsv`, `cophylogeny_codivergence.tsv`, `phylo_info.tsv` and figures).
- `--crispr` — `run_crispr.sh` + `crispr_match.py`: detect host CRISPR spacers (minced) and match them to islands,
  classifying targeting as self, cross-genome same-species, or cross-species — the host population's immune memory
  of each element. A match is an ungapped alignment with at most 2 differences counted over the whole spacer
  (mismatches and unaligned spacer ends both count); matches inside CRISPR arrays carried by the islands themselves
  are removed (`crispr_masked_array_hits.tsv`); counts are distinct spacers and host genomes per island and, with
  `--cluster-islands`, per family (`crispr_targeting_summary.tsv`, `crispr_targeting_by_island.tsv`), with
  `crispr_sensitivity.tsv` at 0, 1 and 2 differences. No PAM check is made. Output `compare/crispr/`. minced and Java are in the core environment (and
  in `environment-mge.yml`).

Adaptive-cargo enrichment (`adaptive_cargo.py`) runs automatically whenever `--compare` is set. Its panel
(`hmms/adaptive_cargo_panel.tsv`: restriction-modification, CRISPR-Cas, anti-CRISPR, toxin-antitoxin,
heavy-metal and arsenic resistance, nitrogen fixation, methanogenesis methyltransferases and core enzymes,
hydrogenases, cobalamin/corrinoid, transporters, sulfur metabolism) tags genes by exact Pfam accession or name,
word-boundary product phrases and case-sensitive gene symbols, with curated evidence from `--annotate-cargo` and
`--defensefinder` when those ran. Precision and recall on the labelled examples in
`hmms/adaptive_cargo_labelled_set.tsv` are reported (`adaptive_cargo_panel_validation.tsv`). Carriage of each
category is tested at genome level (an exact test stratified by the other factor for two-level factors, a
permutation test within strata otherwise), with all islands and all analysed genomes as denominators. Output
`compare/adaptive_cargo/`. The panel is archaeal: with `-t B`, `M` or `G` the step is NOT_APPLICABLE. Methods and
caveats for all of these are in [`docs/analysis_plan.md`](docs/analysis_plan.md).

### Islands in the context of defense systems

If you have run DefenseFinder on the same assemblies, `--defensefinder TABLE --gff-dir DIR`
runs `defense_islands.py`, which places every defense system on its genome and analyses the result.

```bash
bash run_pipeline.sh -i genomes/ -o output/ --classify-mge --genomad-db DB \
  --defensefinder defense_systems.tsv --gff-dir gffs/ --compare metadata.tsv
```

- **Defense vs anti-defense.** DefenseFinder's `activity` column decides: only Defense systems enter the
  defense tables and tests; anti-defense systems (for example anti-CRISPRs) are reported separately
  (`antidefense_*` tables, `fig_def_11`).
- **DefenseFinder 3.0.0 output.** DefenseFinder 3.0.0 writes some systems lines twice. Rows identical in every
  column are dropped with a warning and counted (`defensefinder_exact_duplicate_rows_dropped` in
  `defense_mapping_qc.tsv`); a `sys_id` repeated with different content stops the run. `annotate_cargo.sh`
  likewise writes one curated row per distinct systems line.
- **Genome names.** GFF files and the DefenseFinder `genome` column may name a genome by its genome id
  (`GCF_000005845.2_ASM584v2`) or by its accession (`GCF_000005845.2`); ids are mapped to accessions through the
  genome table.
- **Placement.** Proteins are looked up in the GFF of their own genome; GFF contigs are mapped one-to-one to the
  assembly contigs by name, then by identical sequence (the input assemblies or the GFF's `##FASTA`), then by a
  unique length (`defense_contig_map.tsv`, `defense_mapping_qc.tsv`). A system is island-borne when more than
  half of its mapped genes lie in islands (`--island-rule majority`; `on_island_any` is reported too). Systems
  that cannot be placed are excluded and counted, and the step fails when fewer than 90% of systems can be
  placed.
- **Tests.** The gene-level table is descriptive. Enrichment on islands is tested at system level: observed
  island-borne systems against the expectation when each system is placed at random on its own genome, with an
  exact Poisson-binomial p and a bootstrap CI (`defense_system_enrichment.tsv`). Subtype enrichment uses island
  families (Fisher on acquisitions) when clustering ran, otherwise an exact test stratified by genome, with
  conditional-MLE odds ratios and BH (`defense_subtype_enrichment.tsv`, `fig_def_07`: red enriched, blue depleted,
  grey not significant). Group comparisons are at genome level, zero-load genomes included: island-borne defense
  load with the count model and carriage of each subtype with stratified exact or permutation tests.
- **Geography.** Country/location columns of the DefenseFinder table are kept as `df_country` / `df_location`
  and never merged with the metadata; groups come from `--compare`.

Output `results/defense_islands/` (systems and intersections, enrichment tables, `defense_by_island_class.tsv`
by MGE class, `defense_per_genome.tsv`, `defense_island_load_model.tsv`, `defense_island_load_tests.tsv`,
`defense_by_group_<factor>.tsv`, `defense_composition_by_<factor>.tsv`, `fig_def_*`). When no defense system
of the analysed genomes can be placed, or the analysed genomes have no islands, the step is NOT_APPLICABLE. Method and caveats in
[`docs/analysis_plan.md`](docs/analysis_plan.md).

### Curated cargo and DNA-replication arCOGs

`--annotate-cargo` runs `annotate_cargo.sh` on the islands' own Prokka proteins (renamed
`<island_uid>_<k>`): DefenseFinder per island (each island its own replicon) with AntiDefenseFinder — or, when
`--defensefinder` ran, its island-borne systems — AMRFinderPlus `--plus`, and ISEScan, whichever are installed.
It writes `results/curated_cargo.tsv` (one row per system or element, keyed by `island_uid`) and
`results/cargo_raw/tools_run.tsv` (version, status, exit code, runtime and record count per tool). A tool that is
installed but fails makes the step FAILED and no `curated_cargo.tsv` is written. `compare_groups.py` and
`adaptive_cargo.py` read the table.

`--replication-arcogs` runs `island_replication_arcogs.py`: the islands' Prokka proteins are searched with every
profile of `--hmm-db`, and a protein is assigned to a panel arCOG only when that arCOG is its best-scoring
profile. E-values use the genome's proteome size as search space and coverage is the union of the accepted
domains. Carriers are collapsed to copy groups (island families, else identical proteins) and a profile is
tested against an MGE class only with at least 5 copy groups (Fisher, conditional-MLE odds ratio, BH);
plasmid/viral-tier profiles are not tested against `plasmid`, `phage_plasmid` or `plasmid_score_only`, whose
calls can rest on replication genes (flagged `circular`). Output `results/replication_arcogs/`. Figure 3 draws at most
150 islands (those with the most replication subsystems; the title says so); all islands are in
replication_arcog_islands.tsv. The panel is
archaeal: with `-t B`, `M` or `G` the step is NOT_APPLICABLE.

### Extra analyses

`--extra-analyses` runs four analyses on the MGE classification of the same run (it needs `--classify-mge`). The
`--compare` table, when given, is their design (species and location strata or covariates), and
`--gtdb-meta` is needed only by the marker-sensitivity survey. Outputs are in `results/extra_analyses/`, one
directory per analysis, each with an `analysis_status.tsv`.

- **marker_sensitivity** (`island_marker_sensitivity.py`, needs `--gtdb-meta`; without it the step is SKIPPED
  with a reason naming `--gtdb-meta`): are plasmid Rep/Par, hallmark and relaxase markers detected less often on
  plasmid-like islands of hosts far from the clades the marker sets were built from? The reference set is
  defined without the markers: every analysed island with geNomad plasmid score ≥ 0.7, whatever its class. Hosts
  in the source clades (for `-t A` by default `c__Halobacteria,o__Sulfolobales`; no default for other domains,
  which are NOT_APPLICABLE) are compared with other hosts by a genome-level permutation test and a
  genome-cluster bootstrap CI; hosts without taxonomy are reported as unmapped, never as other hosts. The
  divergence contrast needs a tree with source-clade tips (`--tree`), which the pipeline does not pass; run the
  script directly for it. When neither contrast can be tested (for example no source-clade host) the step is
  NOT_APPLICABLE and the descriptive tables are still written.
- **genome_ecology** (`island_genome_ecology.py`): do host genome traits (genome size, contig count, N50, and
  from `--gtdb-meta` GC, coding density, completeness, …) predict island counts once species and location are
  held fixed? Count model over all analysed genomes with a log genome-length offset, the `--group-cols` as
  covariates (with `--compare`), z-scored traits and likelihood-ratio tests; a trait that is a species marker in
  the design (multiple correlation with species above 0.8) is not fitted and the reason is reported. Spearman
  correlations are descriptive.
- **mge_cooccurrence** (`island_mge_cooccurrence.py`): do MGE classes share host genomes more or less often than
  expected? The null keeps every genome's island count fixed and shuffles class labels within species ×
  location strata; only genomes with at least 2 classified islands are tested, and only classes carried by at
  least 3 of them (observed/expected per class pair, 95% null interval, permutation P, `q_BH`; a direction only
  when q < 0.05).
- **phylo_signal** (`island_phylo_signal.py`, with `--phylo`): is island carriage a property of host lineages?
  Fritz & Purvis' D for carrying any island and each class, Blomberg's K and Pagel's lambda for log island counts;
  tree tips are matched to genome ids (exactly, without the GTDB prefix, or by assembly twin). Fewer than 80% of
  the analysed genomes matched is an error; fewer than 10 matched genomes is NOT_APPLICABLE.

MGE classes follow the classifier below: `plasmid_score_only` is analysed as a provisional class of its own
(flagged in the tables and figures, never merged into `plasmid`) and `unclassified` is never tested. When
`--classify-mge` did not succeed in the run the extra analyses are SKIPPED; when it was not applicable they are
NOT_APPLICABLE; an analysis whose script exits 3 is recorded as NOT_APPLICABLE with its reason. Candidate triage
(`island_candidate_triage.py`, which needs a known-plasmid best-hit table, `besthits_with_confidence.tsv`, that
no script here produces), the defense synthesis (`island_defense_synthesis.py`) and the Rep/backbone phylogeny
(`rep_backbone_phylo.py`) are not run by the pipeline.

## Classifying islands into MGE classes

`--classify-mge` runs **geNomad** (required) on the *extracted island sequences*, optionally with **CheckV** and
**VirSorter2** as corroboration (each runs only when its database is configured) and a **CONJScan** profile
search (`--conjscan-profiles`), through `run_mge_screen.sh` (outputs in `results/mge/`). The screen renames the
island FASTA headers (`island_uid`) to positional ids and maps them back (`island_seq_map.tsv`), deletes the
previous run's tool outputs, and writes `mge_screen_manifest.tsv` (checksums and the status, exit code and version
of every tool); the classifier refuses outputs that do not match it. geNomad's scores are its raw aggregated
scores (the pipeline does not enable geNomad's score calibration). `classify_and_analyze_islands.py` then assigns
each island one class, a confidence (`strong` or `provisional`) and the `decision_rule` that fired, applying the
rules in this order:

| class | rule | requires |
|-------|------|----------|
| `unclassified` | R0 | the island has no geNomad record (excluded from tests) |
| `phage_plasmid` | R1a | virion module (major capsid + large terminase or portal, distinct genes) **and** plasmid replication module (plasmid-specific Rep gene or geNomad plasmid hallmark) **and** geNomad plasmid score ≥ chromosome score |
| `virus` (prophage) | R1b | virion module without a qualifying plasmid module |
| `ICE` | R2 | mating-pair-formation (MPF / T4SS) module: ≥ 2 distinct T4SS components on distinct genes; strong with a relaxase or coupling protein |
| `plasmid` | R3 | plasmid replication module, no virion or MPF module, geNomad plasmid score ≥ chromosome score |
| `virus` | R4 | no module, but geNomad confidently virus with a virus hallmark, or ≥ 2 of 3 tools agree; always provisional for `-t A` |
| `IME` | R5 | relaxase without an MPF module (integrative mobilizable element) |
| `plasmid_score_only` | R6 | geNomad confidently plasmid but no plasmid replication gene ("plasmid-like (score only)"); always provisional; kept out of every plasmid table, figure and FASTA |
| `other` | R7 | no MGE module or signal; provisional unless geNomad is confidently chromosome and ≥ 50% of the genes are annotated |

"Confident" means the top geNomad score is at least `--genomad-min-score` (0.7) of the classifier. Module
components are typed from verified profile accessions in geNomad's gene annotations (Pfam, TIGRFAM, COG),
geNomad's hallmark flags and CONJScan profiles; text matches are used only for genes without any accession.
Negative controls veto look-alikes (Rad3/XPD helicase, RPA, DnaA/B/C, SMC/MukB, chromosomal ParB-like nucleases,
MobA molybdenum-cofactor enzyme, chemotaxis proteins, small terminase, tail-specific protease, type II/IV pilus
and archaellum ATPases), and the island's own integrase never counts as module evidence.

It writes everything to `results/island_mge_analysis/`: `island_mge_classification.tsv` (class, confidence,
decision rule, every decision variable and the genes behind it, geNomad's top class and score, corroboration,
plasmid and ICE/IME evidence layers, `ice_completeness`, `mobility`, `rep_family`), `gene_evidence.tsv`,
`classification_criteria.md` (the rules and thresholds used, generated from the same rule table the code applies;
after writing, every call is re-derived from the written table and the run fails if one does not reproduce),
`classification_parameters.tsv`, `per_genome_class_counts.tsv` (every analysed genome, `n_islands` and one column
per class), class summaries (`mge_class_summary.tsv`, `plasmid_islands_summary.tsv`,
`plasmid_score_only_islands.tsv`, `ice_islands_summary.tsv`), `class_vs_tiger_type.tsv`, `analysis_blocks.tsv`
(status of every analysis block), per-class FASTAs (`sequences/islands_<class>.fna`) and figures. It also merges
`mge_class`, `mge_confidence`, `decision_rule`, the geNomad call and the evidence scores into
`island_calls.tsv`. Genome-level comparisons use the analysed genomes, zeros included: per class a count model with
all grouping factors and drop-one likelihood-ratio tests (`cmp_class_by_group.tsv`, `cmp_load_by_group.tsv`) and
carriage tests stratified by the other factors (`cmp_class_carriage_by_group.tsv`); cargo enrichment by class
counts island families once per side when clustering ran, otherwise it permutes class labels within genomes
(`cargo_enrichment_by_class.tsv`). An island set without QC-passing islands makes the step NOT_APPLICABLE.

Three things keep it defensible: the call is driven by complete *identity modules*, not
stray genes (archaeal plasmids carry viral genes); the tools run on the extracted island
so they score the element, not its chromosomal neighbourhood; and because geNomad/CheckV/
VS2 are bacteria/phage-trained and under-call archaeal MGEs, a call that rests on scores or on weak evidence
rather than on a complete module is flagged **provisional** (a score-only plasmid call always, a score-based
virus call always for `-t A`), and TIGER's own typing is reported next to the class rather than overwritten by
it. TIGER's typing (`tiger_type`) is a note only and never decides a class; TIGER calls few islands ICE (see
[TIGER's ICE typing](docs/output_guide.md#tigers-ice-typing)). Install the
tools via `environment-mge.yml` (each needs a one-time database download); method and caveats are in
[`docs/analysis_plan.md`](docs/analysis_plan.md).

### Categories and evidence tiers

Next to the class above (kept for the downstream analyses), every island gets a **mechanism-defined category**
(`mge_category`: `provirus`, `phage_plasmid`, `integrated_plasmid`, `ICE`, `IME`, or `unclassified` /
`not_screened`) with an ordinal **evidence tier** (`mge_tier` 1 strong, 2 moderate, 3 weak) and the rule that set
both (`mge_tier_rule`). A category is defined by encoded machinery (virion module, replicon module, conjugation
module, relaxase); score-only evidence never defines one. Tiers count independent lines of evidence: module
completeness, agreement of the virus tools, CheckV quality, geNomad plasmid support, homology to plasmid proteins,
and element evidence (a TIGER empty site or an Islander tRNA/tmRNA site). Islands carrying more than one module list
the others in `mge_secondary_modules`. The rules are generated from the classifier's rule table into
[`docs/mge_tier_criteria.md`](docs/mge_tier_criteria.md); the columns are described in
[`docs/output_guide.md`](docs/output_guide.md#mge-categories-and-evidence-tiers---classify-mge). `island_calls.tsv`
gets `mge_category` and `mge_tier`.

Evidence sources: for every input the established searches of geNomad (annotations, markers, hallmarks, scores),
CONJScan, CheckV, VirSorter2 and TIGER/Islander, including TIGER's own Pfam annotation of the island genes. For
archaeal input (`-t A`) only, two more: the replication-arCOG search (with `--replication-arcogs`, run before
classification as well as after it) and a homology screen against 386 archaeal plasmid replication proteins
(`refs/archaeal_replication/`: 45 literature references in 16 families and 341 plasmid Orc1/Cdc6
representatives; `bin/archaeal_replication.py`). Bacterial inputs use neither. Orc1/Cdc6 and MCM, which archaeal
chromosomes also carry, count only as an extra copy on the island that is closer to the plasmid references than to
every host copy and at least 90% (Orc1/Cdc6) or 60% (MCM) identical to its best reference. The thresholds, the
family classes and these cutoffs come from a calibration on the 799 plasmids of the archaeal plasmid database
against plasmid-host and methanogen chromosomes ([`docs/archaeal_replication_calibration.md`](docs/archaeal_replication_calibration.md)):
at most 3.1% of chromosomal Orc1/Cdc6 copies would be credited, and the references recognise thermococcal and
crenarchaeal plasmids far better than methanogen plasmids, so a methanogen island without archaeal replication
evidence is not evidence against a plasmid origin. The categories were validated on decoy windows of the methanogen
chromosomes, held-out archaeal plasmids and archaeal virus genomes
([`docs/tier_validation.md`](docs/tier_validation.md)): at most 1 of 200 decoys reaches Tier 2 (none Tier 1). Novel
archaeal plasmids get the integrated_plasmid category in 18-24% (17/71 and 3/17), at most Tier 2 because no
archaeal partition gene is recognised; conjugative ones are called ICE (Tier 2), and one mobilisable plasmid is IME
Tier 1. Archaeal viruses get provirus or phage_plasmid in 90-100% (108/120, 105 of them provirus, and 16/16),
mostly Tier 3 (viral signal only).

## Why a wrapper

Stock TIGER does not run out of the box on a current system, and some of its failures are silent. `setup.sh`
installs upstream TIGER at a pinned commit and applies an ordered patch series, `patches/tiger/` (all
idempotently; the preflight of every run checks the result):

| patch | change |
|-------|--------|
| 01 | restore the last working `resolve3.pl` from upstream history (upstream ships an unfinished `resolve4.pl` that exits before writing output) |
| 02 | modern Perl: `keys %{ }` instead of `keys` on a hash-element scalar (removed as auto-deref in Perl ≥ 5.24) |
| 03 | dash-safe redirects: Perl `system()` uses `/bin/sh`, where TIGER's `cmd &> log` backgrounds the command and truncates the log; rewritten to `> log 2>&1` |
| 04 | prokka without `--rnammer` (not conda-redistributable); rRNA comes from the bundled `barrnap` |
| 05 | a failed sub-command exits 1 instead of a bare `exit` in islander, islander2, tfind, trna, tmrna, rfam, introns and tigercore; `tiger.pl` checks `tigercore.pl`; `rfind.pl` dies on blastn/bedtools errors; `islander.pl` requires every contig's result |
| 06 | `integrase_finder.pl` dies when pfscan cannot run (it kept every Xer recombinase) |
| 07 | `resolve3.pl` keeps islands on replicons typed as plasmids |
| 08 | `resolve3.pl` writes zero-valued attributes (for example `supp=0`) |
| 09 | `dnaStats.pl` takes replicon types from the assembly information instead of bacterial size thresholds; per-contig circularity |
| 10 | `typing.pl`, `phage.pl` and `ice.pl` check every step; each island needs phage and ICE results; an empty input gives an empty `islesFinal.gff` |
| 11 | `typing.pl`'s 5-kb reject rule sums all segments of cross-contig and origin-spanning islands |
| 12 | `islander.pl` takes `-circle C\|L\|FILE` and passes it on |
| 13 | TIGER's output does not depend on Perl's hash order: every script the pipeline runs visits hash keys in sorted order, and every sort of hash keys ends with the key itself (before, ties between equally supported calls, the reference reported for a call and transposase serial numbers changed from run to run) |
| 14 | `ice.pl` searches `db/ICE.hmm` (RepSAv2) against the island's translated genes instead of its nucleotide sequence (E <= 1e-5) |
| 15 | `phage.pl` and `ice.pl` strip only a trailing `.x` (cross-contig suffix) from the island name: the unanchored `s/\.x//` broke islands whose target gene starts with `x` (`xad`, `xseA`, `xerC`), which then had no phage/ICE result and failed the genome |
| 19 | `island_finder.pl` scores a span without a Pfam-annotated gene (or without any gene) instead of stopping with `Illegal division by zero`; before patch 23 `TandemTile` scored such spans between tandem candidates, and one failed a whole genome |
| 20 | `resolve3.pl` orders the two coordinates of every piece of a cross-contig TIGER call correctly: a numeric sort applied to the regex captures themselves could leave the second piece with start > end, so the call matched no span and its island was written with another end, as `Inferred`, without a sequence name, or not at all |
| 21 | `resolve3.pl` writes every island under its own ID: the ID of a cross-contig island is rebuilt after the uniqueness bookkeeping and could repeat another island's; repeats are renamed with the rule of `bin/dedup_island_ids.py` |
| 23 | `island_finder.pl` no longer reports a span of a tandem array that holds no integrase gene as an island of its own: `TandemTile`'s test for an integrase was applied to a hash reference, which is always true, and never ruled such a split out |

Patch numbers are shared with the pipeline's own patches: 16, 17, 18 and 22 change the runner and the MGE stage
(see [CHANGELOG.md](CHANGELOG.md)), not TIGER, so the TIGER series runs 01-15, 19-21, 23.

`setup.sh` also disables prokka's BioPerl version check (it aborts on three-part version strings), and the
environment adds `bedtools` (required by `tfind.pl` but undocumented upstream).

The pipeline also handles TIGER's input quirks for you: it stages each genome as `genome.fa` (TIGER hardcodes that
name) in its own clean working directory, runs Islander in its own subdirectory, gives both callers the genome id
as nickname (TIGER's default nickname made island ids repeat across genomes), and runs TIGER with leave-one-out.
Each genome's calling steps run with `PERL_HASH_SEED=0` and `PERL_PERTURB_KEYS=0` unless you set them; both are
recorded in `per_genome/<gid>/params.tsv` (`perl_hash_seed`, `perl_perturb_keys`). Since patch 13 the calls do not
depend on them, and the hash-seed experiment shows it (`tests/calling/evidence/hash_seed_panel.tsv`).

## Components

| Path | Role |
|------|------|
| `setup.sh` | install env + pinned, patched TIGER + verify (`--check`, `--tiger-state`, `--patch-tiger`, `--db-state`) |
| `run_pipeline.sh` | end-to-end driver (preflight, steps, run records) |
| `bin/run_one_genome.sh` | Islander + TIGER + resolve3 + typing for one genome (leave-one-out, done marker); `--check` validates inputs |
| `bin/dedup_island_ids.py` | renames repeated island IDs of `resolve3.gff` before typing (patch 16) |
| `bin/drop_unplaced_islands.py` | removes `resolve3.gff` rows without a sequence name before typing (patch 17) |
| `bin/build_tiger_dbs.py` | per-taxon reference DBs from GTDB metadata (optional) |
| `bin/collect_islands.py` | aggregate islesFinal.gff → island table, genome table, cargo, replicon stats, FASTA |
| `bin/island_reblast.py` | island presence/absence across reference genomes (optional) |
| `bin/plot_islands.py`, `bin/plot_extras.py` | per-dataset publication figures (PNG + editable SVG) |
| `bin/cluster_islands.py` | island families via skani (complete linkage) |
| `bin/family_occupancy.py` | per-family genome occupancy: carried vs confirmed empty-site-absent |
| `bin/genome_distance.py` | Mash genome distances + dendrogram |
| `bin/compare_groups.py` | within/between-group comparative stats + figures |
| `bin/island_rda.py` | db-RDA + variance partitioning |
| `bin/island_betadiv.py` | turnover/nestedness + endemism + co-occurrence |
| `bin/island_phylo.py` | host-tree gain/loss (Sankoff parsimony) + codivergence test |
| `bin/run_crispr.sh` + `bin/crispr_match.py` | CRISPR spacer-to-island matching (minced) |
| `bin/adaptive_cargo.py` | niche-adaptive cargo panel, genome-level carriage tests |
| `bin/defense_islands.py` | DefenseFinder systems on islands; defense-on-island analysis |
| `bin/annotate_cargo.sh` | optional curated cargo (DefenseFinder/AntiDefenseFinder, AMRFinderPlus, ISEScan) |
| `bin/island_replication_arcogs.py` | DNA-replication arCOG profiles on island proteins by MGE class |
| `bin/run_mge_screen.sh` | geNomad ± CheckV/VirSorter2/CONJScan on island sequences (optional) |
| `bin/classify_and_analyze_islands.py` | MGE classification (rule table, criteria document, evidence) + class analyses |
| `bin/classify_islands.py` | legacy entry point; uses the classifier above |
| `bin/island_marker_sensitivity.py`, `bin/island_genome_ecology.py`, `bin/island_mge_cooccurrence.py`, `bin/island_phylo_signal.py` | extra analyses (`--extra-analyses`) |
| `bin/mi_common/` | shared library: identifiers, metadata joins, statistics, exit statuses |
| `cluster/make_tiger_batches.py` | SGE batch jobs + aggregation job |
| `patches/tiger/` | pinned TIGER commit, patch series, tree and db manifests |
| `docs/output_guide.md` | output files, columns and statuses |
| `docs/analysis_plan.md` | comparative analyses: methods + defensibility caveats |
| `docs/UNVALIDATED_HELPERS.md` | standalone helpers that are not part of the pipeline |

Four standalone helpers in `bin/` refuse to run without `--unvalidated`
([docs/UNVALIDATED_HELPERS.md](docs/UNVALIDATED_HELPERS.md)).

## Citation

If you use this pipeline, cite the underlying tools (references and DOIs checked against CrossRef, 2026-10-19):

- TIGER2: Mageeney CM, Trubl G, Williams KP. *Front Bioinform* 2022;2:866850
  (doi:10.3389/fbinf.2022.866850); Mageeney CM et al. *Nucleic Acids Res* 2020;48:4052 (doi:10.1093/nar/gkaa156).
- Islander: Hudson CM, Lau BY, Williams KP. *Nucleic Acids Res* 2015;43:D48 (doi:10.1093/nar/gku1072).
- Reference-DB design (SmartDBs): Yu SL et al. *PLoS One* 2024;19:e0298641 (doi:10.1371/journal.pone.0298641).
- Prokka: Seemann T. *Bioinformatics* 2014;30:2068 (doi:10.1093/bioinformatics/btu153).
- tRNAscan-SE 2.0: Chan PP, Lowe TM. *Methods Mol Biol* 2019:1-14 (doi:10.1007/978-1-4939-9173-0_1).
- Infernal: Nawrocki EP, Eddy SR. *Bioinformatics* 2013;29:2933 (doi:10.1093/bioinformatics/btt509).
- BLAST+: Camacho C et al. *BMC Bioinformatics* 2009;10:421 (doi:10.1186/1471-2105-10-421).
- bedtools: Quinlan AR, Hall IM. *Bioinformatics* 2010;26:841 (doi:10.1093/bioinformatics/btq033).

If you use `--classify-mge`, also cite the classifiers you enable:

- geNomad: Camargo AP et al. *Nat Biotechnol* 2024;42:1303 (doi:10.1038/s41587-023-01953-y).
- CheckV: Nayfach S et al. *Nat Biotechnol* 2021;39:578 (doi:10.1038/s41587-020-00774-7).
- VirSorter2: Guo J et al. *Microbiome* 2021;9:37 (doi:10.1186/s40168-020-00990-y).

If you use the ecological/evolutionary add-ons, also cite the methods:

- Distance-based RDA: Legendre P, Anderson MJ. *Ecol Monogr* 1999;69:1
  (doi:10.1890/0012-9615(1999)069[0001:DBRATM]2.0.CO;2); McArdle BH, Anderson MJ. *Ecology* 2001;82:290
  (doi:10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2); variance partitioning adjusted R²: Peres-Neto PR et al.
  *Ecology* 2006;87:2614 (doi:10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2).
- Turnover/nestedness partition: Baselga A. *Glob Ecol Biogeogr* 2010;19:134 (doi:10.1111/j.1466-8238.2009.00490.x).
- Parsimony on trees with polytomies: Hartigan JA. *Biometrics* 1973;29:53 (doi:10.2307/2529676).
- Codivergence test: Hommola K et al. *Mol Biol Evol* 2009;26:1457 (doi:10.1093/molbev/msp062).
- Island-family ANI threshold (MIUViG convention): Roux S et al. *Nat Biotechnol* 2019;37:29 (doi:10.1038/nbt.4306).
- minced (CRISPR detection): Bland C et al. *BMC Bioinformatics* 2007;8:209 (doi:10.1186/1471-2105-8-209).

## License

The wrapper scripts in this repository are released under the MIT License. TIGER /
Islander are © Sandia Corporation under their own BSD-style license (see the cloned
`TIGER/` directory); Prokka, tRNAscan-SE, Infernal, BLAST+, bedtools and HMMER carry
their respective licenses.
