resolve3.pl fixture for TIGER patch 20 (tests/calling/test_calling_tiger.py).
Source: GTDB r232 archaea run, pipeline commit 979de01, per_genome/GCA_030607735.1 (GenBank GCA_030607735.1).
Made with: make_resolve3_fixture.py <per_genome>/GCA_030607735.1 resolve3_piece_order 0 1
Content: both TIGER calls of the genome (genome.island.merge.gff rows 0 and 1) and the records of their four
contigs in genome.fa, genome.gff, genome.stats (plus the genome-wide 'all' row) and trna/ttm.gff; Islander
reported no island (islander/islander.gff is empty). Coordinates are unchanged.
