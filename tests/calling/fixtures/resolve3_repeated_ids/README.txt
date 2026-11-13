resolve3.pl fixture for TIGER patch 21 (tests/calling/test_calling_tiger.py).
Source: GTDB r232 archaea run, pipeline commit 979de01, per_genome/GCA_022865455.1 (GenBank GCA_022865455.1).
Made with: make_resolve3_fixture.py <per_genome>/GCA_022865455.1 resolve3_repeated_ids 0 4
Content: two of the genome's six TIGER calls (genome.island.merge.gff rows 0 and 4: 6.HYP and 6.HYP.2) and the
records of their three contigs in genome.fa, genome.gff, genome.stats (plus the genome-wide 'all' row) and
trna/ttm.gff; the genome's one Islander island lies on another contig (islander/islander.gff is empty here).
Coordinates are unchanged.
