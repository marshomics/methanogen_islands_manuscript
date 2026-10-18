# Interpreting TIGER / Islander output

## Which file

Read **`islesFinal.gff`** (one per genome, in each genome's output directory). It's the final product: Islander's and TIGER's island calls merged, de-overlapped, and classified. The intermediates feed into it and are only needed for tool-specific calls:

- `islander.gff` — Islander's raw tRNA/tmRNA-anchored calls.
- `genome.island.merge.gff` — TIGER's raw comparative (ping-pong BLAST) calls.
- `resolve3.gff` — the merged set before typing.

## The 9 GFF columns

| Col | Meaning |
|----|---------|
| 1 | replicon the island sits on (chromosome or plasmid accession) |
| 2 | which tool called it: `Islander`, `TIGER`, or `Islander,TIGER` |
| 3 | always `island` |
| 4–5 | left / right coordinate on that replicon |
| 6 | composite island score (the 7-test false-positive formula); higher = more island-like |
| 7 | strand |
| 8 | % support, relative to competing calls at the same integration site |

## Column 9 (the `;`-delimited attributes)

Identity and size: `ID` is named `nickname.size-in-kb.site` (so `NoNick.7.K` is a 7 kb island integrated at a Lys tRNA; `NoNick.27.tbp2` is a 27 kb island at the *tbp2* gene). `len` is the size in bp, `coord` the location, `compose` the architecture (`simple`, `cross` = split across contigs, `circle` = spanning the replicon origin).

Mobility gene: `ints` lists the integrase(s) and their coordinates — `Y-Int` = tyrosine integrase, `S-Int`/`S-Core` = serine. Every genuine island has one. `intLongest` is the longest integrase length (aa).

Integration site: `isleLseq` and `isleRseq` are the attL/attR boundary sequences with flank, `unintSeq` is the attB "empty" site from a reference genome lacking the island, `crossover` is the att direct-repeat length, and `gnm` names an example reference where the island was absent.

Acquired-DNA signals: `foreign`, `housekeep`, `hypoth`, `delta_GC`, `dinuc` — high foreignness, few housekeeping genes, many hypotheticals, and GC/dinucleotide skew relative to the host all indicate the region was acquired. These feed column 6.

Classification: `type`/`typeok` = `phage`, `ICE`, or `other`, with `phage=` and `ice=` as the raw sub-scores. `typeok` is the QC'd call, set to **`Reject`** when the island fails QC: crossover ≥ 300 bp (likely a spurious repeat boundary), size < 5 kb, or no recognizable integrase.

Tandem arrays: `tandem`, `tandem_power`, `tandem_pos` describe whether the island is one of several nested at the same tRNA, and its position in that array.

## Reading confidence

1. **Always filter `typeok != Reject` first.**
2. **`source=Islander,TIGER` is the strongest evidence** — an integrase-in-a-tRNA (Islander) and a comparative island-absent reference (TIGER) independently agree on the same locus.
3. Single-tool calls are still good; rank them by `supp` (raw support), column-8 % support, and the column-6 score.

## Worked example

```
AE004437.1  Islander,TIGER  island  748843  755584  7.582  +  100.00
  ID=NoNick.7.K; supp=18; ints=Y-Int.3:754459-755481; len=6742;
  foreign=1.64; housekeep=5.49; type=other; typeok=other; compose=simple
```

A 6742 bp island in the Halobacterium chromosome, integrated at a Lys tRNA, carrying a tyrosine integrase, with elevated foreignness and low housekeeping-gene content, called by both methods at 100% support. High-confidence integrative element.

## Why archaeal islands are usually `type=other`

TIGER's phage/ICE typing uses HMM models trained on bacteria. An archaeal island with a clear integrase and foreign composition that doesn't match those models is classified `other`. That is not a quality flag — it's a genuine integrative element that simply isn't classifiable as a prophage or ICE from bacterial models. Treat `other` as a real island; reserve scepticism for `typeok=Reject`.

## Aggregating across the batch

`collect_islands.py` walks `<outbase>/*/islesFinal.gff`, applies the `typeok != Reject` filter, and writes five outputs:

- **island_calls.tsv** — one row per island with every interpretable `islesFinal.gff` field (coordinates, scores, type, source, integrase, att/boundary windows, foreignness scores, `intLongest`, `deltaint`, the raw `phage`/`ice` sub-scores, tandem info, reference db) plus a per-island gene-content summary (`n_genes`, `n_integrase`, `n_transposase`, `n_hypothetical`, `functional_tags`).
- **island_summary_per_genome.tsv** — per genome: island counts by type/source/site, total island bp, genome length, **islands per Mb**, **% of genome in islands**, and status (genomes with no `islesFinal.gff` flagged `MISSING_islesFinal`).
- **island_genes.tsv** — the cargo: one row per (island, gene), from `genome.gff` features whose midpoint falls inside the island, with product, Pfam, the TIGER `annot` label, and a category.
- **replicon_summary.tsv** — per replicon: length, GC, island count, island bp, and **% of the replicon that is island** (for the chromosome-vs-plasmid island-load comparison).
- **genomes_without_islesFinal.txt** — genomes that did not finish (resubmit list).

```bash
python3 collect_islands.py \
    --outbase /ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/tiger_islander/out \
    --out-table island_calls.tsv \
    --out-summary island_summary_per_genome.tsv \
    --out-genes island_genes.tsv \
    --out-replicons replicon_summary.tsv \
    --fasta island_sequences.fna
# --include-rejects keeps Reject rows; --with-seqs adds attL/attB/attR columns;
# --no-genes / --no-stats skip the genome.gff / genome.stats reads (faster).
```

`functional_tags` is part HMM-based (integrase/transposase/recombinase come from TIGER's own `annot=` labels) and part keyword heuristic (restriction-modification, CRISPR-Cas, toxin-antitoxin, conjugation, replication/partition, from product/Pfam name scans) — treat the keyword categories as a first pass, not curated detection.

## Island sequences

`--fasta island_sequences.fna` writes the full nucleotide sequence of each QC-passing island into one multi-FASTA, pulled from each genome's `genome.fa` using the island `coord` field — so it correctly handles `cross` islands (segments on two contigs, concatenated) and `circle` islands (spanning the origin), and reverse-complements minus-strand islands. Headers carry the genome, island ID, location, type, source, and length.

TIGER also writes island sequences itself during typing, if you want them per genome without re-extraction: `<genome_dir>/isles.fa` (all islands for that genome) and `<genome_dir>/Isles/<island_id>/genome.fa` (one file per island). Those include the rejected calls, so for the clean QC-passing set prefer the `--fasta` output above. The att (integration-site) sequences are separate — `--with-seqs` adds the `attL`/`attB`/`attR` columns to the table.

For the host-genome island landscape across the archaeal plasmid set: keep `typeok != Reject`, then break down by `type_class` (phage / ICE / other), by `source_class` (both / Islander / TIGER), and by `site_class` (tRNA vs protein), and relate each host's island load to its plasmid content.

## Island presence/absence across the reference set

`islesFinal.gff` names only ONE island-absent reference (`gnm`/`example_ref`). To get the full set of reference genomes in which a locus is uninterrupted (island absent), run the companion `island_reblast.py` (needs `blastn`). For each island it extracts the flanks immediately left and right of the island from the host `genome.fa`, BLASTs them against the host's reference DB (the `ref_db` recorded by TIGER, i.e. the per-genome leave-one-out DB), and classifies each reference subject: **island_absent** (both flanks hit, co-oriented, gap ≤ `--gap-max`, the empty attB site), **interrupted** (flanks present but separated, locus carries an insertion), `inverted`, or `one_flank_only`.

```bash
python3 island_reblast.py \
    --islands island_calls.tsv \
    --outbase /ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/tiger_islander/out \
    --out-status island_reference_status.tsv \
    --out-summary island_presence_absence.tsv
# --flank 2000, --gap-max 1000, --min-pident 90, --min-cov 0.5 are the defaults.
```

`island_reference_status.tsv` is the long island×reference table; `island_presence_absence.tsv` is one row per island with `n_island_absent`, the list of island-absent references, and TIGER's single `gnm` for comparison. Note it only applies to `compose=simple` islands (the runs used `intact` mode, so all are simple), and Islander-only islands without a `ref_db` fall back to the genome's `loo_db`.
