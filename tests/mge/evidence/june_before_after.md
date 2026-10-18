# Leaf 'mge': June 2026 run re-classified, must-fix tests on baseline and fix

pipeline_commit: 0e7fb13d92278fb1b1e33510c2606d6e732411fe
baseline_commit: 7e09a8fce30f3c93fe83c0a128ad20897509ed32
generated: 2026-10-18 20:53 (UTC)
environment: python 3.12.15; pandas 2.3.3; numpy 2.5.4; scipy 1.18.1; statsmodels 0.15.0

Inputs: tests/fixtures/june/output (76 islands, 73 genomes), read through --legacy-island-ids (28/76 June island ids contain '|'; collect_islands.py's safe_island_id rule gives e.g. NoNick.56.HYP_DUF11); genome table derived from the June island_summary_per_genome.tsv as in tests/mge/conftest.py; metadata nanopore_metadata_cds.txt with --allow-missing-metadata (G0315_i2 has no metadata).

Per-island table: tests/mge/evidence/june_fixed_classification.tsv.

## 1. Must-fix tests against the baseline scripts (7e09a8fce3)

pytest exit code 1 (expected: failures).

```
E       AssertionError: 12 phage_plasmid call(s) without plasmid replication evidence: ['isl000003', 'isl000010', 'isl000016', 'isl000020', 'isl000026', 'isl000028', 'isl000031', 'isl000032', 'isl000039', 'isl000045', 'isl000056', 'isl000076']
E       assert ['isl000003',...l000028', ...] == []
E       AssertionError: {'plasmid': 23}
E       assert np.False_
E       AssertionError: ['calibrated plasmid/virus/chromosome scores corrobo']
E       assert ['calibrated ...ores corrobo'] == []
E       AssertionError: 12 legacy phage_plasmid call(s) without plasmid replication evidence: ['isl000003', 'isl000010', 'isl000016', 'isl000020', 'isl000026', 'isl000028', 'isl000031', 'isl000032', 'isl000039', 'isl000045', 'isl000056', 'isl000076']
E       assert ['isl000003',...l000028', ...] == []
FAILED tests/mge/test_june_regression.py::test_no_phage_plasmid_call_rests_on_rad3_or_parb
FAILED tests/mge/test_june_regression.py::test_score_only_plasmid_calls_are_not_plasmid
FAILED tests/mge/test_june_regression.py::test_scores_not_described_as_calibrated
FAILED tests/mge/test_legacy.py::test_legacy_phage_plasmid_needs_plasmid_replication_evidence
```

## 2. The same tests against this commit

pytest exit code 0 (expected: 0).

```
PASSED tests/mge/test_june_regression.py::test_no_phage_plasmid_call_rests_on_rad3_or_parb
PASSED tests/mge/test_june_regression.py::test_score_only_plasmid_calls_are_not_plasmid
PASSED tests/mge/test_june_regression.py::test_scores_not_described_as_calibrated
PASSED tests/mge/test_legacy.py::test_legacy_phage_plasmid_needs_plasmid_replication_evidence
```

## 3. June classification before (June run) and after (this commit)

June: other=23, phage_plasmid=12, plasmid=24, virus=17

Fixed: other=24, plasmid_score_only=23, virus=29

| june | fixed | islands |
|---|---|---|
| other / strong / R7 | other / provisional / R7 | 23 |
| phage_plasmid / provisional / R1 | virus / strong / R1b | 1 |
| phage_plasmid / strong / R1 | virus / strong / R1b | 11 |
| plasmid / provisional / R3 | other / provisional / R7 | 1 |
| plasmid / provisional / R6 | plasmid_score_only / provisional / R6 | 23 |
| virus / provisional / R4 | virus / provisional / R4 | 3 |
| virus / strong / R1 | virus / strong / R1b | 14 |

Islands whose class or confidence changed (59):

| island_uid | genomad_seq_name | june | fixed | rep_genes | par_genes | plasmid_hallmark_annotations | n_plasmid_markers | n_plasmid_markers_integrase | n_corroborations | tail |
|---|---|---|---|---|---|---|---|---|---|---|
| G0023_i2__NoNick.8.CMD | isl000001 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0032_i2__NoNick.10.Methylase_S | isl000002 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0038_i2__NoNick.56.HYP_DUF11 | isl000003 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 0 |
| G0038_i2__NoNick.8.Methylase_S | isl000004 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 1 | 0 | 0 |
| G0046_i2__NoNick.9.DUF11_HYP | isl000005 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0055_i1__NoNick.18.CMD | isl000007 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0065_i2__NoNick.53.HYP_DUF11 | isl000010 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 0 |
| G0065_i2__NoNick.10.Arch_ATPase_CMD | isl000011 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0065_i2__NoNick.10.uxaC_HYP | isl000012 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0078_i1__NoNick.10.Methylase_S | isl000013 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0115_i2__NoNick.10.Methylase_S | isl000014 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0120_i1__NoNick.19.CMD | isl000015 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0120_i2__NoNick.56.HYP_DUF11 | isl000016 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 0 |
| G0120_i2__NoNick.8.Methylase_S | isl000017 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 1 | 0 | 0 |
| G0228_i3__NoNick.53.HYP_DUF11 | isl000020 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0228_i3__NoNick.10.Methylase_S | isl000021 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0262_i1b__NoNick.18.CMD | isl000022 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0315_i1__NoNick.19.CMD | isl000023 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0315_i1__NoNick.9.DUF11_HYP | isl000024 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0317_i1__NoNick.10.DUF11_HYP | isl000025 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0321_i2__NoNick.47.DUF1724 | isl000026 | phage_plasmid / provisional / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0321_i2__NoNick.10.DUF11_HYP | isl000027 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0333_i1__NoNick.53.HYP_DUF11 | isl000028 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0349_i1__NoNick.10.Methylase_S | isl000029 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0354_i4__NoNick.10.uxaC_HYP | isl000030 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0361_i1__NoNick.52.HYP_DUF11 | isl000031 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0363_i4__NoNick.53.HYP_DUF11 | isl000032 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 0 |
| G0363_i4__NoNick.10.Arch_ATPase_CMD | isl000034 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0363_i4__NoNick.10.uxaC_HYP | isl000035 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0366_i3__NoNick.19.CMD | isl000036 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0370_i3__NoNick.9.DUF11_HYP | isl000037 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0380_i2__NoNick.9.DUF11_HYP | isl000038 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0384_i2__NoNick.53.HYP_DUF11 | isl000039 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0385_i1__NoNick.20.CMD | isl000040 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| G0385_i1__NoNick.6.Methylase_S | isl000041 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0391_i2__NoNick.10.Methylase_S | isl000042 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0411_i1__NoNick.10.Methylase_S | isl000044 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| G0415_i1b__NoNick.53.HYP_DUF11 | isl000045 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| G0416_i3__NoNick.10.Methylase_S | isl000046 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| LL_i39__NoNick.10.Arch_ATPase_CMD | isl000047 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 1 | 0 | 0 | 0 |
| T002_i2__NoNick.19.CMD | isl000048 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| T061_i1__NoNick.28.trm5b_dphB | isl000049 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| T112_i1a__NoNick.28.trm5b_dphB | isl000050 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| T198_i1__NoNick.11.CMD | isl000051 | other / strong / R7 | other / provisional / R7 |  |  |  | 1 | 0 | 0 | 0 |
| T253_i1__NoNick.19.CMD | isl000052 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| T253_i1__NoNick.12.DUF11_HYP | isl000053 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| T262_i2__NoNick.171.Chlam_PMP_DUF772 | isl000054 | plasmid / provisional / R3 | other / provisional / R7 |  |  | isl000054_112 [not counted: brex]: BREX system ATP-binding protein BrxC/D | 4 | 0 | 0 | 0 |
| V033_i4__NoNick.53.HYP_DUF11 | isl000056 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 1 |
| V057_i1__NoNick.10.CMD | isl000059 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V073_i4__NoNick.19.CMD | isl000060 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V107_i2__NoNick.11.CMD | isl000062 | other / strong / R7 | other / provisional / R7 |  |  |  | 1 | 0 | 0 | 0 |
| V115_i2__NoNick.9.CMD | isl000064 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 0 | 0 | 0 |
| V115_i2__NoNick.79.UPF0020 | isl000065 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V157_i2__NoNick.8.CMD | isl000066 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V193_i1__NoNick.10.Methylase_S | isl000068 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 1 | 0 | 0 |
| V221_i4__NoNick.21.CMD | isl000070 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V229_i1__NoNick.9.CMD | isl000071 | other / strong / R7 | other / provisional / R7 |  |  |  | 0 | 0 | 0 | 0 |
| V287_i2__NoNick.9.CMD | isl000074 | plasmid / provisional / R6 | plasmid_score_only / provisional / R6 |  |  |  | 0 | 0 | 0 | 0 |
| V416_i1__NoNick.52.HYP_DUF11 | isl000076 | phage_plasmid / strong / R1 | virus / strong / R1b |  |  |  | 0 | 0 | 3 | 0 |

## 4. Genome-level carriage (cmp_class_carriage_by_group.tsv)

| mge_class | factor | test | contrast | n_genomes | odds_ratio | or_ci_low | or_ci_high | p | q_BH | levels |
|---|---|---|---|---|---|---|---|---|---|---|
| virus | species | CMH (stratified by location) | smithii vs intestini | 72 | 2.6 | 0.733 | 9.24 | 0.242 | 0.242 | intestini: 6/24 genomes carry, mean 0.333; smithii: 21/48 genomes carry, mean 0.438 |
| virus | location | descriptive only |  | 72 |  |  |  |  |  | gabon: 15/39 genomes carry, mean 0.436; germany: 1/11 genomes carry, mean 0.0909; vietnam: 11/22 genomes carry, mean 0.5 |
| plasmid_score_only | species | CMH (stratified by location) | smithii vs intestini | 72 | 0.074 | 0.0191 | 0.287 | 0.000129 | 0.000386 | intestini: 17/24 genomes carry, mean 0.708; smithii: 6/48 genomes carry, mean 0.125 |
| plasmid_score_only | location | descriptive only |  | 72 |  |  |  |  |  | gabon: 18/39 genomes carry, mean 0.462; germany: 2/11 genomes carry, mean 0.182; vietnam: 3/22 genomes carry, mean 0.136 |
| other | species | CMH (stratified by location) | smithii vs intestini | 72 | 4.21 | 1.11 | 16 | 0.0661 | 0.0991 | intestini: 4/24 genomes carry, mean 0.167; smithii: 20/48 genomes carry, mean 0.417 |
| other | location | descriptive only |  | 72 |  |  |  |  |  | gabon: 11/39 genomes carry, mean 0.282; germany: 6/11 genomes carry, mean 0.545; vietnam: 7/22 genomes carry, mean 0.318 |

## 5. Cargo enrichment as run (no valid families table: within-genome permutation, 9999)

| mge_class | category | unit | n_units_class | with_class | n_units_rest | with_rest | odds_ratio | p | q_BH | p_method |
|---|---|---|---|---|---|---|---|---|---|---|
| virus | replication/partition | island | 29 | 1 | 47 | 0 |  |  |  |  |
| virus | restriction-modification | island | 29 | 2 | 47 | 27 | 0.05696532564355849 | 0.0046 | 0.0138 | class labels permuted within genomes (9999 permutations) |
| virus | transposase | island | 29 | 1 | 47 | 3 | 0.5278912661662544 | 0.4978 | 0.9956 | class labels permuted within genomes (9999 permutations) |
| plasmid_score_only | replication/partition | island | 23 | 0 | 53 | 1 |  |  |  |  |
| plasmid_score_only | restriction-modification | island | 23 | 22 | 53 | 7 | 129.0420149021105 | 0.0015 | 0.009000000000000001 | class labels permuted within genomes (9999 permutations) |
| plasmid_score_only | transposase | island | 23 | 1 | 53 | 3 | 0.7602041276800561 | 1.0 | 1.0 | class labels permuted within genomes (9999 permutations) |
| other | replication/partition | island | 24 | 0 | 52 | 1 |  |  |  |  |
| other | restriction-modification | island | 24 | 5 | 52 | 24 | 0.31164835983290007 | 0.7286 | 1.0 | class labels permuted within genomes (9999 permutations) |
| other | transposase | island | 24 | 2 | 52 | 2 | 2.245737157031209 | 1.0 | 1.0 | class labels permuted within genomes (9999 permutations) |

## 6. Provisional: restriction-modification enrichment on proxy families

Not a pipeline output. The June island_families.tsv is refused (duplicated island keys), so this uses a proxy: islands in geNomad's plasmid_summary with identical marker_enrichment, hallmark count and 1-kb length bin form one family; all other islands are singletons. The 23 score-only islands fall into 5 proxy families.

| mge_class | category | unit | n_families_class | with_class | n_families_rest | with_rest | n_islands_class | odds_ratio | p | q_BH |
|---|---|---|---|---|---|---|---|---|---|---|
| virus | restriction-modification | island family | 29 | 2 | 29 | 9 | 29 | 0.16957601260754493 | 0.04112181118723557 | 0.1233654335617067 |
| plasmid_score_only | restriction-modification | island family | 5 | 4 | 53 | 7 | 23 | 23.89424461211486 | 0.003485725808774811 | 0.020914354852648864 |
| other | restriction-modification | island family | 24 | 5 | 34 | 6 | 24 | 1.2236806524287707 | 1.0 | 1.0 |
