# islandflow — an end-to-end TIGER2 + Islander genomic-island pipeline

Run [TIGER2 + Islander](https://github.com/sandialabs/TIGER) on a directory of genome
assemblies and get back tidy island tables, island/cargo sequences, and
publication-ready figures — with one install script and one run command.

```
input genomes ─▶ reference DB ─▶ TIGER2 + Islander (per genome, leave-one-out)
              ─▶ resolve + typing  (islesFinal.gff)
              ─▶ aggregate tables + cargo genes + replicon stats + island FASTA
              ─▶ [optional] island presence/absence across references (re-BLAST)
              ─▶ publication figures (PNG + editable-text SVG)
```

The wrapper bakes in every fix needed to make TIGER run on a modern system, so it
installs and runs without the usual breakage (see [Why a wrapper](#why-a-wrapper)).

---

## Requirements

- Linux/macOS, `conda` or (recommended) `mamba`
- ~10 GB disk for the conda env + Pfam-A database
- Internet access at install time (clones TIGER, downloads Pfam-A v25)

Everything else (Prokka, tRNAscan-SE, Infernal, BLAST+, bedtools, HMMER, …) is
installed by `setup.sh` into a self-contained conda environment.

## Installation

```bash
git clone <your-repo-url> islandflow
cd islandflow
bash setup.sh            # creates the 'tiger_islander' conda env + clones/patches TIGER
conda activate tiger_islander
```

`setup.sh` is idempotent and ends with a verification step that fails loudly if any
tool is missing or any TIGER script does not compile. It:

1. builds the conda env from `environment.yml`;
2. clones `sandialabs/TIGER` and downloads **Pfam-A v25.0** into `TIGER/db/`;
3. applies the patches in [Why a wrapper](#why-a-wrapper);
4. verifies `prokka`, `tRNAscan-SE`, `blastn`, `makeblastdb`, `bedtools`, `cmscan`,
   `barrnap`, … and `perl -c` on every TIGER Perl script.

## Usage

```bash
conda activate tiger_islander
bash run_pipeline.sh -i /path/to/genome_assemblies -o /path/to/output -j 8 -t A
```

| Flag | Meaning |
|------|---------|
| `-i DIR` | directory of assemblies (`.fna`/`.fa`/`.fasta`, optionally `.gz`) |
| `-o DIR` | output directory |
| `-j N` | genomes processed in parallel (default 4) |
| `-c N` | CPUs per genome (default 1) |
| `-t A\|B` | genetic code: `A` archaea (default), `B` bacteria |
| `-m FILE` | GTDB metadata TSV → per-species reference DBs (default: one combined DB) |
| `--reblast` | also compute island presence/absence across references |
| `--taxonomy F` | `accession<TAB>taxon` TSV → adds an island-load-by-taxon figure |
| `--classify-mge` | classify islands as plasmid/virus/ICE/phage-plasmid/other (geNomad ± CheckV/VS2) |
| `--compare F` / `--cluster-islands` / `--tree` / `--annotate-cargo` | comparative analyses (see below) |
| `--no-plots` | skip plotting |
| `--tiger-bin DIR` | path to `TIGER/bin` (default `./TIGER/bin`) |

The run is **resumable**: genomes that already produced `islesFinal.gff` are skipped,
and a killed genome restarts from a clean directory.

### Reference database

TIGER is comparative: it calls an island by finding a reference genome where the
locus is *uninterrupted*. By default the pipeline builds **one BLAST database from
all input genomes** and runs each genome with **leave-one-out** (its own contigs are
excluded), so your input set is its own reference panel. This works best when the
input contains multiple related genomes. For large, taxonomically structured sets,
pass `-m GTDB_metadata.tsv` to build per-species reference databases instead
(`bin/build_tiger_dbs.py`). Islander (tRNA-anchored) needs no reference and works
either way.

### Running on a cluster (SGE)

For thousands of genomes, `cluster/make_tiger_batches.py` generates SGE array jobs
(batches of 250, configurable) that call the same per-genome runner. See its header.

## Inputs

A directory of genome assemblies in FASTA. One assembly per file; contig names must
be unique across the input set (standard for NCBI/GTDB accessions) so the combined
reference DB and leave-one-out matching work.

## Outputs

```
output/
├── per_genome/<genome>/        # TIGER+Islander working dir per genome
│   ├── islesFinal.gff          #   final merged + typed island calls
│   ├── genome.gff genome.stats #   annotation + per-replicon stats
│   └── isles.fa, Isles/…       #   TIGER's own island sequences
├── results/
│   ├── island_calls.tsv               # one row per island (all fields + gene summary)
│   ├── island_summary_per_genome.tsv  # per genome: counts, islands/Mb, % in islands
│   ├── island_genes.tsv               # island cargo: one row per (island, gene)
│   ├── replicon_summary.tsv           # per replicon: length, GC, island load
│   ├── island_sequences.fna           # island nucleotide sequences (multi-FASTA)
│   ├── genomes_without_islesFinal.txt # genomes that did not finish (resubmit list)
│   └── island_{reference_status,presence_absence}.tsv   # with --reblast
└── plots/                       # PNG + SVG (see below)
```

See [`docs/output_guide.md`](docs/output_guide.md) for the meaning of every column,
how to judge confidence, and the island-type / reject rules.

## Figures

Each figure is written as **`<name>.png`** (300 dpi) and **`<name>.svg`**. The SVG
keeps text as **editable text objects** (`svg.fonttype='none'`) in a standard
sans-serif font, so it opens in Adobe Illustrator / Inkscape with labels you can
edit. (If the editing machine lacks Arial it falls back to DejaVu Sans; pass
`--svg-paths` to `plot_islands.py` to convert text to vector outlines instead.)

Diagnostic: `diag_01_pipeline_qc`, `diag_02_island_length`, `diag_03_confidence`,
`diag_04_crossover`, `diag_05_source`.

Biological / ecological / evolutionary: `bio_01_island_type`,
`bio_02_integration_sites` (tRNA vs protein + tRNA hotspots), `bio_03_island_load`
(per genome + per Mb), `bio_04_pct_genome_in_islands`, `bio_05_cargo_categories`,
`bio_06_replicon_load` (chromosome vs plasmid), `bio_07_size_by_type`, and
`bio_08_load_by_taxon` (with `--taxonomy`).

## Comparative analyses (within / between species, conditions & geography)

Given a sample-metadata table, the pipeline compares islands across groups — designed
for cases like two species sampled at several locations. Add `--compare metadata.tsv`
and turn on the steps that need extra tools:

```bash
bash run_pipeline.sh -i genomes/ -o output/ -j 8 -t A \
  --compare metadata.tsv --cluster-islands --tree --reblast
```

Metadata TSV (tab-separated, header): `accession`, `species`, `location` are required;
`lat`, `lon`, `assembly_N50`, `completeness`, `genome_size` are used when present.

Everything lands in `output/compare/` — figures as PNG + editable SVG, statistics in
`compare/stats/*.tsv`:

- island burden by species/location (Kruskal–Wallis + negative-binomial GLM with a
  genome-size offset) and assembly-quality detection-bias diagnostics;
- island type and caller-agreement composition (Fisher exact + BH-FDR);
- tRNA integration-site usage heatmaps;
- cargo functional categories, plus curated defense/AMR/IS systems with
  `--annotate-cargo` (see `environment-annotation.yml`);
- amelioration (GC/dinucleotide/foreignness) by group;
- island-family sharing within vs between groups + a clustered presence/absence
  heatmap (requires `--cluster-islands`, skani);
- **per-family genome occupancy** (`--cluster-islands` + `--reblast`): for each island
  family, which genomes carry it vs which have the *confirmed empty att site*
  (`absent_empty_site`) vs an occupied locus — `results/family_occupancy/` plus a
  present-vs-confirmed-absent carriage test by group (Fisher + FDR);
- Jaccard PCoA + PERMANOVA, and distance-decay Mantel + **partial Mantel** controlling
  whole-genome relatedness (requires `--tree`, mash, and `lat`/`lon`);
- family richness and rarefaction;
- orthologous-locus occupancy (requires `--reblast`);
- an island-ANI-vs-host-distance HGT plot.

The methods and the defensibility caveats — detection bias, species/location
confounding, phylogenetic non-independence, FDR, sample size — are in
[`docs/analysis_plan.md`](docs/analysis_plan.md). The Mash dendrogram is for structure
and as the partial-Mantel covariate, not a substitute for a core-gene ML phylogeny.

### Ecological & evolutionary add-ons

Four further analyses, each behind its own flag (all build on `--cluster-islands`):

```bash
bash run_pipeline.sh -i genomes/ -o output/ -t A \
  --compare metadata.tsv --cluster-islands --reblast \
  --rda --betadiv --phylo host_coregene.nwk --crispr
```

- `--rda` — distance-based RDA + variance partitioning (`island_rda.py`): how much of
  island-content variation is explained by species, geography, and environment, uniquely
  and jointly (adjusted R², permutation-tested). Environmental columns are any extra
  numeric columns in the metadata. Output `compare/rda/`.
- `--betadiv` — `island_betadiv.py`: Baselga turnover-vs-nestedness between sites and
  species, per-site endemism + an UpSet of site sharing, and a family co-occurrence /
  mutual-exclusivity network (Fisher + FDR). Output `compare/betadiv/`.
- `--phylo TREE` — `island_phylo.py`: with a host core-gene Newick tree, Fitch/Dollo
  gain-loss per family (single vertical acquisition vs recurrent horizontal gains) and a
  per-family codivergence test (Hommola/Mantel of host patristic vs island ANI distance),
  with the tree painted by family presence. Output `compare/phylo/`.
- `--crispr` — `run_crispr.sh` + `crispr_match.py`: detect host CRISPR spacers (minced)
  and match them to islands/prophages, classifying targeting as self, cross-genome
  same-species, or cross-species — the host population's immune memory of each element.
  Output `compare/crispr/`. Needs minced (`environment-mge.yml`).

Adaptive-cargo enrichment (`adaptive_cargo.py`: restriction-modification, CRISPR-Cas,
anti-CRISPR, heavy-metal/arsenic resistance, nitrogen fixation, methanogenesis
methyltransferases, hydrogenases, etc., tested by site/species) runs automatically
whenever `--compare` is set. Methods and caveats for all of these are in
[`docs/analysis_plan.md`](docs/analysis_plan.md).

### Islands in the context of defense systems

If you have run DefenseFinder on the same assemblies, `--defensefinder TABLE --gff-dir DIR`
runs `defense_islands.py`: it maps each defense protein to genome coordinates via the GFFs,
intersects defense systems with island coordinates, and analyses the result.

```bash
bash run_pipeline.sh -i genomes/ -o output/ --classify-mge --genomad-db DB \
  --defensefinder defense_systems.tsv --gff-dir gffs/ --compare metadata.tsv
```

Output `results/defense_islands/`: whether defense genes are **enriched on islands** vs
the genome background (gene-level Fisher), which island **types** carry defense systems,
**which systems exactly** are island-associated (subtype × class heatmap + per-subtype
enrichment with BH-FDR), **defense islands** carrying several systems and which systems
co-occur, and **within/between species and geography** comparisons (load by group +
composition with Fisher/FDR; geography read from the DefenseFinder table's country/location
columns, species from `--compare`). Needs only the DefenseFinder systems table + GFFs (no
extra tools). Method and caveats in [`docs/analysis_plan.md`](docs/analysis_plan.md).

## Classifying islands as plasmid / virus / ICE / phage-plasmid / other

`--classify-mge` runs **geNomad** (primary; calibrated plasmid/virus/chromosome scores
plus hallmark, conjugation and replication gene annotations) on the *extracted island
sequences*, optionally with **CheckV** and **VirSorter2** as corroboration, then
`classify_and_analyze_islands.py` assigns each island a class, a confidence, and the
evidence behind the call:

| class | requires |
|-------|----------|
| `virus` (prophage) | complete virion module (capsid + large-terminase/portal); viral genes > host |
| `phage_plasmid` | virion module **and** plasmid replication/partition |
| `ICE` | integrase (every island has one) + conjugation machinery (T4SS + relaxase/coupling) |
| `plasmid` | plasmid replication/partition and/or relaxase; no virion module, no full T4SS |
| `other` | integrase-bearing cargo island, no clear MGE signature |

```bash
export GENOMAD_DB=/path/to/genomad_db      # one-time: genomad download-database <dir>
bash run_pipeline.sh -i genomes/ -o output/ --classify-mge [--genomad-db DIR] [--checkv-db DIR]
```

It writes everything to `results/island_mge_analysis/`: `island_mge_classification.tsv`
(class, `strong`/`provisional` confidence, the explicit `decision_rule` that fired, geNomad
calibrated call/score, all evidence columns, and the `plasmid_evidence`/`ice_evidence`
layer tallies + `ice_completeness`/`mobility`/`rep_family` typing), a methods-ready
`classification_criteria.md` recording the exact rules and thresholds used, per-class
FASTAs (`sequences/islands_<class>.fna`), `plasmid_islands_summary.tsv`/`ice_islands_summary.tsv`,
and ~40 figures including the plasmid- and ICE-specific diversity/distribution panels. It
also merges `mge_class`/`mge_confidence`/`decision_rule`/evidence into `island_calls.tsv`,
so with `--compare`, MGE-class composition is contrasted across groups (`cmp_mge_class_by_*`,
Fisher + FDR). The geNomad dominance call uses geNomad's **calibrated score cutoff**
(default 0.7, `--genomad-min-score`), not a bare argmax.

Three things keep it defensible: the call is driven by complete *identity modules*, not
stray genes (archaeal plasmids carry viral genes); the tools run on the extracted island
so they score the element, not its chromosomal neighbourhood; and because geNomad/CheckV/
VS2 are bacteria/phage-trained and under-call archaeal MGEs, any call without a complete
module is flagged **provisional** and reported next to TIGER's own typing rather than
overwriting it. Install the tools via `environment-mge.yml` (each needs a one-time
database download); method and caveats are in [`docs/analysis_plan.md`](docs/analysis_plan.md).

## Why a wrapper

Stock TIGER does not run out of the box on a current system. `setup.sh` fixes, all
idempotently:

- **dash redirects** — Perl `system()` uses `/bin/sh`; on Debian/Ubuntu that is
  `dash`, where TIGER's `cmd &> log` *backgrounds* the command and truncates the log,
  causing silent race conditions. Rewritten to `> log 2>&1`.
- **Prokka BioPerl check** — the v1.11 `$bpver < $minbpver` comparison aborts on
  three-part version strings; the offending line is commented out.
- **rnammer** — Prokka's `--rnammer` (not conda-redistributable) is removed so rRNA
  is annotated by the bundled `barrnap` (equivalent for island calling).
- **resolve3.pl** — the repo currently ships an unfinished `resolve4.pl` that exits
  before writing output; the last working `resolve3.pl` is restored from git history.
- **modern Perl** — `keys/values/each` on a hash-element scalar (removed as auto-deref
  in Perl ≥ 5.24) is rewritten with explicit `%{ }`.
- **bedtools** — required by `tfind.pl` but undocumented upstream; added to the env.

The pipeline also handles TIGER's input quirks for you: it stages each genome as
`genome.fa` (TIGER hardcodes that name) in its own clean working directory, with
leave-one-out enabled.

## Components

| Path | Role |
|------|------|
| `setup.sh` | install env + clone/patch TIGER + verify |
| `run_pipeline.sh` | end-to-end driver |
| `bin/run_one_genome.sh` | TIGER+Islander+resolve+typing for one genome (leave-one-out) |
| `bin/build_tiger_dbs.py` | per-species reference DBs from GTDB metadata (optional) |
| `bin/collect_islands.py` | aggregate islesFinal.gff → tables, cargo, replicon stats, FASTA |
| `bin/island_reblast.py` | island presence/absence across references (optional) |
| `bin/plot_islands.py` | per-dataset publication figures (PNG + editable SVG) |
| `bin/cluster_islands.py` | island families via skani (for sharing/ordination) |
| `bin/family_occupancy.py` | per-family genome occupancy: carried vs confirmed empty-site-absent |
| `bin/genome_distance.py` | Mash genome distances + dendrogram |
| `bin/compare_groups.py` | within/between-group comparative stats + figures |
| `bin/island_rda.py` | db-RDA + variance partitioning (species/geography/environment) |
| `bin/island_betadiv.py` | turnover/nestedness + endemism/UpSet + co-occurrence network |
| `bin/island_phylo.py` | host-tree gain/loss (Fitch/Dollo) + codivergence test |
| `bin/run_crispr.sh` + `bin/crispr_match.py` | CRISPR spacer-to-island matching (minced) |
| `bin/adaptive_cargo.py` | niche-adaptive cargo panel enrichment by group |
| `bin/defense_islands.py` | intersect DefenseFinder systems with islands; defense-on-island analysis |
| `bin/annotate_cargo.sh` | optional curated cargo (DefenseFinder/AMRFinder/ISEScan) |
| `bin/run_mge_screen.sh` | run geNomad ± CheckV/VS2 on island sequences (optional) |
| `bin/classify_and_analyze_islands.py` | classify (decision rule, calibrated cutoff, criteria doc, plasmid/ICE evidence + completeness/mobility/Rep typing) + plasmid/ICE diversity analysis |
| `bin/classify_islands.py` | legacy lighter classifier (superseded by the above) |
| `cluster/make_tiger_batches.py` | SGE array-job generator |
| `docs/output_guide.md` | island output field reference |
| `docs/analysis_plan.md` | comparative analyses: methods + defensibility caveats |

## Citation

If you use this pipeline, cite the underlying tools:

- TIGER2: Mageeney CM, Trubl G, Williams KP. *Front Bioinform* 2022; Mageeney CM
  et al. *Nucleic Acids Res* 2020;48:4052.
- Islander: Hudson CM, Lau BY, Williams KP. *Nucleic Acids Res* 2015;43:D48.
- Reference-DB design (SmartDBs): Yu SL et al. *PLoS One* 2024;19:e0298641.
- Prokka: Seemann T. *Bioinformatics* 2014;30:2068.
- tRNAscan-SE 2.0: Chan PP, Lowe TM. *Methods Mol Biol* 2019.
- Infernal: Nawrocki EP, Eddy SR. *Bioinformatics* 2013;29:2933.
- BLAST+: Camacho C et al. *BMC Bioinformatics* 2009;10:421.
- bedtools: Quinlan AR, Hall IM. *Bioinformatics* 2010;26:841.

If you use `--classify-mge`, also cite the classifiers you enable:

- geNomad: Camargo AP et al. *Nat Biotechnol* 2024;42:1303.
- CheckV: Nayfach S et al. *Nat Biotechnol* 2021;39:578.
- VirSorter2: Guo J et al. *Microbiome* 2021;9:37.

If you use the ecological/evolutionary add-ons, also cite the methods:

- Distance-based RDA: Legendre P, Anderson MJ. *Ecol Monogr* 1999;69:1; variance
  partitioning adjusted R²: Peres-Neto PR et al. *Ecology* 2006;87:2614.
- Turnover/nestedness partition: Baselga A. *Glob Ecol Biogeogr* 2010;19:134.
- Codivergence test: Hommola K et al. *Mol Biol Evol* 2009;26:1457.
- minced (CRISPR detection): Bland C et al. *BMC Bioinformatics* 2007;8:209.

## License

The wrapper scripts in this repository are released under the MIT License. TIGER /
Islander are © Sandia Corporation under their own BSD-style license (see the cloned
`TIGER/` directory); Prokka, tRNAscan-SE, Infernal, BLAST+, bedtools and HMMER carry
their respective licenses.
