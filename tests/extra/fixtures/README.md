# tests/extra fixtures

- `june_design.tsv`: byte copy of `nanopore_metadata_cds.txt` (CRLF; species/location design of the June run; no row
  for G0315_i2).
- `june_mge_fixed_classification.tsv`: the 76 June islands as the fixed MGE classifier calls them. This is a byte copy
  of `tests/mge/evidence/june_fixed_classification.tsv` from the MGE leaf (bundle head 7e0882c, table generated at
  pipeline commit 0e7fb13; columns include `island_uid`, `mge_class`, `decision_rule`, `rep_genes`, `par_genes`,
  `plasmid_hallmark_annotations`). `extra_testlib.june_fixed_class_table()` and `june_fixed_counts()` turn it into
  tables in the post-merge formats of `island_mge_classification.tsv` and `per_genome_class_counts.tsv`.
- `r_reference/`: R reference values (`tests/extra/r/make_reference.R`).
