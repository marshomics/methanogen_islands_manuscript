# Island MGE classification — criteria used in this run

Classification method: **geNomad**

Primary signal is the identity gene-content MODULE on the island sequence; geNomad's calibrated plasmid/virus/chromosome scores corroborate and resolve module-negative cases; CheckV and VirSorter2 corroborate viral calls; TIGER's phage/ICE typing is reported as an independent cross-check and never overrides. Calls without a complete module are flagged `provisional`.

## Thresholds used

| parameter | value | meaning |
|---|---|---|
| genomad_min_score | 0.70 | min geNomad class score to count as a *confident* geNomad call (bare argmax is not enough) |
| vs2_min_score | 0.50 | min VirSorter2 max_score to count as viral corroboration |
| min_virus_hallmark | 1 | min geNomad virus-hallmark genes for the module-negative virus rule |
| min_plasmid_hallmark | 1 | min geNomad plasmid-hallmark genes to count as a plasmid module |

## Decision rules (applied in priority order; first match wins)

1. **R1 virus / phage_plasmid** — complete virion module (capsid AND (large-terminase OR portal)). If the island ALSO has a plasmid module (Rep/Par or geNomad plasmid hallmark) -> phage_plasmid, else virus. STRONG if the module is complete (incl. tail) or corroborated by CheckV (viral>host genes), VirSorter2 (max_score >= 0.5), or geNomad virus-dominant at score >= 0.7; else provisional.
2. **R2 ICE** — conjugation module (T4SS/VirB or geNomad conjscan gene) with the island's integrase. STRONG if a relaxase/coupling protein is also present; else provisional.
3. **R3 plasmid** — plasmid module (Rep and/or Par, or geNomad plasmid hallmark) with no virion module and no full T4SS. STRONG if geNomad is confidently plasmid-dominant (score >= 0.7); else provisional.
4. **R4 virus (divergent/partial)** — no complete virion module, but geNomad is confidently virus-dominant (score >= 0.7) with >= 1 virus hallmark gene(s), OR >=2 of {CheckV viral>host, VS2>= 0.5, geNomad-virus} agree. Always provisional (archaeal viruses are under-modelled).
5. **R5 ICE (mobilizable)** — no virion/plasmid/T4SS module but a relaxase is present with the integrase. provisional.
6. **R6 plasmid (geNomad-only)** — no gene module detected, but geNomad confidently plasmid-dominant (score >= 0.7). provisional.
7. **R7 other** — integrase-bearing cargo island with no virion, plasmid or conjugation signature. STRONG if any genes were predicted; provisional if none. TIGER's phage/ICE typing, if any, is noted but does not override (it is not gene-content evidence).

## Plasmid-island evidence layers (`plasmid_evidence` column)

For islands classed `plasmid`, `plasmid_evidence_score` counts the independent support layers, `plasmid_evidence` lists which fired, and `plasmid_evidence_tier` bins the score (strong >=3, moderate 2, weak 1, minimal 0):
1. `genomad_plasmid_score` — geNomad confidently plasmid-dominant (score >= 0.70).
2. `replication_gene` — a Rep replication gene or geNomad plasmid hallmark.
3. `partition_gene` — a Par partition gene.
4. `mobilization_relaxase` — a relaxase / MOB gene (mobilizable element).
(Host-chromosome GC offset is intentionally NOT an evidence layer: plasmids generally track host GC, so an island-host GC difference does not indicate plasmid identity.)
Layers 1 and 2 are partially correlated (geNomad's plasmid score is itself partly driven by Rep/hallmark genes); relaxase and partition are more nearly independent.

## ICE-island evidence layers (`ice_evidence` column)

For islands classed `ICE`, `ice_evidence_score` counts support layers, `ice_evidence` lists which fired, `ice_evidence_tier` bins the score, and `ice_completeness` types the conjugation system (complete = integrase+T4SS+relaxase / MPF-only / mobilizable-like / uncertain):
1. `conjugation_T4SS` — T4SS / VirB / mating-pair-formation genes.
2. `relaxase_MOB` — a relaxase / MOB gene.
3. `conjscan_system` — geNomad conjscan (CONJscan / MacSyFinder) marker gene(s).
4. `integrase` — integrase present (the I in ICE; near-universal for islands).
(GC offset is not counted as ICE evidence either, for the same reason.)
T4SS and conjscan are partially correlated; a complete ICE needs the integrase plus a T4SS and a relaxase. geNomad has no ICE class, so ICE calls come from the conjugation gene module, not a geNomad score — the integrate-and-conjugate gene content is the evidence.

## Per-island provenance

`island_mge_classification.tsv` records for every island: `mge_class`, `mge_confidence`, the `decision_rule` that fired, `genomad_call`/`genomad_confident`, the module flags (`virion_module`, `plasmid_module`, `conjugation`), hallmark counts, the geNomad / CheckV / VirSorter2 values, `tiger_type`, and free-text `notes`. Each call is reproducible from the recorded evidence plus these thresholds.

## Caveats

- geNomad / CheckV / VirSorter2 are bacteria/phage-trained and under-call divergent archaeal viruses and plasmids; module-negative calls stay provisional.
- Islands are integrated, so one may carry a complete prophage/plasmid module yet score 'chromosome' on geNomad's whole-sequence model — hence the module-first logic.
- Record the geNomad / CheckV / VirSorter2 tool and database versions alongside this file.
