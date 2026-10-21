All 45 headline rows were read against the tables they summarise; v2 is the methanogen run of the current release
(the 2026-10-20 follow-up, pipeline commit 4bf6ac4; the 2026-10-19 values are in this file's git history at 7e7c0d2).
The June -> fixed column isolates the
downstream fixes (the same 76 islands, the same geNomad scores, the June re-BLAST and DefenseFinder tables). The
fixed -> v2 column adds everything upstream of the downstream scripts: the island set, the family clustering and the
re-BLAST statuses changed; the MGE screen did not (section 'Upstream sources'). Numbers are quoted from the tables
above; where a file is named, it is in `tests/integration/runs/methanogens` (v2) or in the offline regression work
directory (`after/`, the June calls).

### 1. Island calls (A1-A12)

- **Eight islands only in v2, none lost.** All eight are in 7 of the 13 genomes that TIGER now runs with `-cross`
  because they are draft assemblies (L06; A9: cross 13, intact 60); 1 of the 8 is an 'Inferred' join across a contig
  break (A5). The 2026-10-19 run had 2: there TIGER's hash order had written G0315_i2.13.CMD as an inferred join, while
  its TIGER-supported record, which TIGER patch 13 now always selects, is equally valid (both are among the old code's
  hash-seed draws). Seven are classed virus and one other (`results/island_mge_analysis/island_mge_classification.tsv`),
  which is why virus islands rise from 29 to 36 (C1). G0315_i2 and G0393_i1 had no island in June and have islands
  now: no_islands 16 -> 14, genomes with >=1 island 57 -> 59 (A2, A3).
- **The gain is not uniform across the compared groups.** The 13 cross-mode drafts are 8 of the 39 Gabon genomes,
  2 of 11 German, 2 of 22 Vietnamese and G0315_i2, which has no metadata row
  (`results/extra_analyses/genome_ecology/per_genome_traits.tsv`, `results/island_summary_per_genome.tsv`). The 7
  genomes that gained islands are 6 Gabon genomes and G0315_i2. Recovering islands split by a contig break is a real
  gain in sensitivity, but it adds islands to one location only (see C5 and G3).
- **Two boundary changes, V115_i2 and V287_i2 (resolved in the 2026-10-20 release).** The same 9-kb `.9.CMD` element
  of both genomes has two equally supported end pairs (1 bp apart at the start, 2 bp at the end). Until 2026-10-19
  TIGER chose between them in Perl's per-process hash order, so the ends changed between runs of the same code
  (`tests/integration/tiger_replicates.tsv`; the 2026-10-19 run had drawn the shorter pair for V115_i2 and the June
  pair for V287_i2; over 7 hash seeds the old code drew the shorter pair 4 times for V115_i2 and once for V287_i2). TIGER
  patch 13 chooses in sorted order, the end pair with crossover 7 in both genomes: V115_i2 691892-700901 (June
  691893-700903) and V287_i2 1180185-1189194 (June 1180186-1189196). The hash-seed panel shows both pairs among the
  old code's draws and a single result under patch 13 (`tests/calling/evidence/hash_seed_panel.tsv`).
- **A2 (L01, CC-14).** The 16 no_islands genomes on the June calls are June's 13 MISSING_islesFinal genomes (finished
  with rc 0 and no island) and 3 'completed' genomes whose only candidate was a reject (G0075_i4, G0162_i2,
  G0305_i3).
- **A10 (L05, CC-13).** v2 tabulates every replicon of every analysed genome (Scf 382 instead of 200); no replicon is
  typed as a plasmid.
- **A12 re-BLAST (CC-17, CC-18, CC-20, CC-22).** On the same June calls and reference DB (section 'Re-BLAST') the
  fixed table has one row per island and reference genome (76 x 72 = 5472; v2 84 x 72 = 6048), where June had 5265
  rows per subject contig (CC-20) under 35 distinct island ids (CS-00). June's 845 'interrupted' pairs become 504
  interrupted_same_size, 335 other_insertion and 6 rearranged (CC-18; `tests/aggregation/evidence/
  june_validation_morty.tsv`).

### 2. Island load (B1, B2)

- June's species difference in islands per Mb (KW p=0.000117) is the genome-size artefact of L03 (the count test gave
  p=0.684), computed without the zero-island genomes (L02). With all 72 genomes, zeros and a log-length offset
  (CS-05) there is no species difference on the June calls (p=0.874) or in v2 (p=0.729; smithii vs intestini 0.917
  [0.56, 1.5]), and no location difference (p=0.708; v2 p=0.465).
- Island load is not associated with assembly contiguity in v2 (`compare/stats/load_quality_diagnostic.tsv`, adjusted
  for species and location: rate ratio per doubling of the contig count 1.09 [0.923, 1.29], p=0.334; per doubling of
  N50 0.906 [0.727, 1.13], p=0.409).

### 3. MGE classes (C1-C5)

- **June -> fixed, the same 76 islands** (transition table): all 12 phage_plasmid islands become virus (MC-00:
  substring REP/PAR keywords fired on DNA-repair and chromosomal genes; MC-03). 23 of the 24 'plasmid' islands become
  plasmid_score_only (MC-06: the call rests on geNomad's score alone). The 24th becomes other: T262_i2
  `NoNick.171.Chlam_PMP_DUF772` (170.6 kb) was called plasmid in June from one plasmid-module gene (rule R3), although
  geNomad scores it chromosome (0.905). The 23 'other (strong)' islands become provisional (MC-07). The scores are
  raw, not calibrated (MC-08, C3).
- **fixed -> v2**: the 8 new islands and two transitions. The `.9.CMD` elements of V115_i2 and V287_i2 go from
  plasmid_score_only to other: with the end pair patch 13 chooses (9010 instead of 9011 bp) their geNomad plasmid
  score is 0.6863 instead of 0.7201, below the 0.7 minimum of rule R6 (`island_mge_classification.tsv`). Before the
  2026-10-20 release the class of these two elements followed TIGER's hash order (section 1; resolved in the
  2026-10-20 release); it no longer changes between runs.
- **C4 (CS-06, MC-12) is stable.** 2 of 3 class x species tests are significant on the June calls and in v2:
  plasmid_score_only islands are carried by 17 of 22 M. intestini and 4 of 36 M. smithii island-carrying genomes
  (OR 0.0697, q=0.003), other islands by 4 of 22 and 21 of 36 (OR 6.58, q=0.018)
  (`compare/stats/mge_class_enrichment_by_species.tsv`). G2's one significant term agrees (plasmid_score_only load
  ~ species, q=0.0289 on the June calls, 0.0266 in v2; `results/extra_analyses/genome_ecology/count_glm_lr_tests.tsv`).
  V287_i2's transition (above) moved one M. smithii genome from plasmid_score_only to other carriage; no test changes
  its conclusion (2026-10-19: 5 of 36 and 20 of 36, OR 0.0703 and 6.5, the same q).
- **C5 is new in v2 and provisional.** 1 of 8 German island-carrying genomes carries a virus island vs 32 of 50 others
  (q=0.018; `compare/stats/mge_class_enrichment_by_location.tsv`); on the June calls 1 of 8 vs 26 of 49 (q=0.243).
  The 6 added carriers are exactly the 6 Gabon genomes that gained a cross-mode virus island; the 2 German drafts
  gained none. The result appears only with islands recovered from draft assemblies, which are concentrated in
  Gabon.

### 4. Defense (D1-D10)

- **D1-D3 (DC-02, DC-14).** 12 of the 511 DefenseFinder systems are anti-defense and are analysed separately; with
  the majority-of-genes rule, June's 57 'systems on islands' are 43 defense + 11 anti-defense systems on the June
  calls (44 + 12 in v2), and islands with >=1 defense system fall from 54 to 40 of 76 (41 of 84 in v2).
- **D5, D6 (DC-00, DC-01).** June's gene-level test (OR 8.71, p=2.18e-72) counted 788 defense genes through one alias
  per CDS and treated co-located genes as independent. The gene table now has 1306 defense genes in 57 genomes on the
  June calls (1335 in 59 genomes in v2) and its odds ratio is descriptive (4.39; 4.16). Inference is at system level:
  43 systems on islands vs 7.63 expected (O/E 5.63, p=5.09e-20) on the June calls, 44 vs 7.97 (O/E 5.52,
  p=4.44e-20) in v2. **The enrichment of defense systems on islands survives every fix.**
- **D7.** June's 4 enriched and 5 depleted subtypes treated systems as independent units. Counting island-family
  acquisitions, none is significant on the June calls (min q 0.0936); in v2 PD-Lambda-1 (q=0.00155) and PD-T4-7
  (q=0.0196) are. In `results/defense_islands/defense_subtype_enrichment.tsv`, PD-Lambda-1 has 3 island-borne
  systems in 2 families on the June calls and 4 in 3 families in v2; PD-T4-7 has 5 systems in 1 family and 5 in 2.
  The change comes from the re-clustered families (FAMILIES, CS-01) and one new island; each result rests on 2-3
  acquisitions. RM_Type_I, enriched in June, has 21 island-borne systems in v2 but in only 3 island families
  (q=0.736): its island association reflects a few elements shared by many genomes, not repeated acquisition.
- **D8 (DC-04, DC-08).** June's test used only the 46 genomes with an island-borne system. With all 72 genomes there
  is no species (p=0.226; v2 0.176) or location (p=0.49; v2 0.529) difference in island-borne defense load.
- **D9, D10 (DC-05, DC-06).** Genome-level carriage of an island-borne RM_Type_I system: 15 of 24 M. intestini vs 6 of
  48 M. smithii genomes, OR 7.5 [1.83, 35.8], q=0.0105 (exact conditional test stratified by location), identical on
  the June calls and in v2. June's OR 6 (q=0.0323) used denominators truncated to the 12 most frequent subtypes. It is
  the only significant test of the 5 subtype x species tests that could be run (8 subtypes have fewer than 3 carrier
  genomes).

### 5. Adaptive cargo (E1-E4)

- **E1-E3 (DC-22, DC-23, DC-24).** June's panel read only the 'product' column with unanchored substrings: 20 genes in
  8 islands and no restriction-modification gene. The fixed panel tags 161 genes in 44 islands on the June calls (126
  restriction-modification) and 164 genes in 45 islands in v2. June's per-species denominators counted only islands
  with a panel hit (2 and 6); they are now all islands (29 and 47; v2 33 and 49).
- **E4 (DC-25).** The one significant category x species test on the June calls is restriction-modification
  carriage: 17 of 24 M. intestini vs 13 of 48 M. smithii genomes, p=0.0108, q=0.0434. v2 has the same counts and p,
  but q=0.0542, because cobalamin_corrinoid gained carriers and became testable (5 tests instead of 4;
  `compare/adaptive_cargo/adaptive_cargo_enrichment_species.tsv`). The change from 1 to 0 significant tests is a
  multiplicity effect, not a change in the restriction-modification data; D9 shows the same species difference for
  RM_Type_I systems.

### 6. Families and between-group comparisons (F1-F9)

- **F1.** v2 clusters all 84 islands with the fixed rule (CS-01: no chaining through one-sided aligned fractions)
  into 30 families (14 singletons). The offline tree keeps June's family assignments (19 families), so 63 of 2701
  pairs of identical islands are grouped differently (Upstream sources: FAMILIES).
- **F2, F5 (CS-00, CS-04, CS-11).** June keyed islands by non-unique TIGER ids: 29 of 57 genome columns of the family
  matrix were all zero, and only 35 family x genome cells were 'present'. With unique keys every carrier is present
  (76 on the June calls, 84 in v2); v2 assesses every cell from sequences (not_assessed 0).
- **F3, F4 (CS-03): the June conclusion reverses.** June's one-factor-at-a-time PERMANOVA pointed to location (F=3.62,
  p=0.001) rather than species (F=1.65, p=0.099). In a joint model with marginal sums of squares, species is
  significant and location is not: species R2=0.0673, p=0.001; location R2=0.0424, p=0.149 (v2, n=58; June calls
  0.08, p=0.001 and 0.0463, p=0.134). Species and location are confounded in this sample, and location adds little
  once species is in the model. PERMDISP finds unequal dispersion between species (F=15.5, p=0.002), so part of the
  species term reflects a difference in spread, not only in centroid.
- **F9 (L07, CS-20, CS-21).** db-RDA agrees: conditional species adjR2=0.0481, p=0.002; conditional location
  adjR2=0.00976, p=0.089. June's 'environment' set was every numeric metadata column.
- **F6, F7 (CS-24).** Turnover is lower within than between groups for species and for location (permutation p=0.001
  and 0.011). With empty genomes excluded, the Baselga partition is dominated by turnover (within-species turnover
  0.807, nestedness 0.0454); June's nestedness of 0.511 came from pairs that include an empty genome.
- **F8 (CS-14 to CS-19).** June rolled 1087 of 2479 spacer-island hits up under 'acc|island' keys; in v2 each of the
  2238 hits has a family.

### 7. Extra analyses (G1-G3)

- **G1 (EA-00 to EA-05)** is not testable on this data set (0 source-clade genomes).
- **G2 (EA-06 to EA-10).** June's unkeyed metadata gave every genome the same genome size (1 distinct value); there are
  now 73. The one significant term is described under C4.
- **G3 (EA-12 to EA-17): new in v2 and provisional.** June's null was never permuted (observed = expected in all 10
  pairs). In v2, virus and plasmid_score_only islands co-occur more than expected (9 genomes vs 5.10, q=0.033;
  `results/extra_analyses/mge_cooccurrence/cooccurrence_observed_expected.tsv`; 2026-10-19: 10 vs 5.70, q=0.0222,
  before V287_i2's transition); on the June calls 6 vs 4.20 (q=0.355). Like C5, the result appears only with the
  cross-mode virus islands.

### Conclusions

- **Robust (June calls and v2 agree):**
  - defense systems are enriched on islands (O/E 5.5-5.6);
  - island-borne RM_Type_I is more often carried by M. intestini (OR 7.5);
  - plasmid_score_only islands are more common in M. intestini;
  - island-family content differs between species (with unequal dispersion);
  - island load does not differ between species or locations.
- **Removed or reversed by the fixes:**
  - the species difference in islands per Mb (genome-size artefact);
  - location as the main driver of family content (confounded with species);
  - the gene-level defense OR of 8.71 (pseudo-replication);
  - the phage_plasmid class (keyword artefact);
  - nestedness-dominated turnover (empty genomes).
- **New in v2 and provisional:**
  - virus islands depleted in German genomes (C5);
  - virus / plasmid_score_only co-occurrence (G3);
  - PD-Lambda-1 and PD-T4-7 enrichment (D7).

  Each depends on the 8 islands recovered from draft assemblies or on the re-clustered families, and each rests on
  few genomes or families.
