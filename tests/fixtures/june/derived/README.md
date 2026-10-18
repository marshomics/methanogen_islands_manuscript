# Derived June inputs (not outputs of the June run)

`june_genome_attributes.tsv`: per-genome attributes of the 73 June input assemblies, computed on morty
(job 0dcc4f6e-6472-4a1b-81df-4f26f9500896, 2026-10-18) from the FASTAs listed in `../output/logs/genomes.list`
(`/ebio/abt3_projects2/methanogen_defense/data/fna_combined/`) and the prokka GFFs in
`/ebio/abt3_projects2/methanogen_defense/data/gff_combined/`: genome_size (sum of contig lengths), gc_percentage
(G+C over non-N bases), contig_count, n50_contigs, coding_density (union of CDS intervals / genome size), cds_count.
genome_size and cds_count equal `nanopore_metadata_cds.txt` for all 72 genomes that have a metadata row
(G0315_i2 has none). These are the values the fixed collect_islands.py derives from genome.fa
(genome_length_bp, n_contigs, n50_bp); the offline regression (tools/offline_regression.py) uses them to give the
legacy June genome table its contract columns. Never edit.
