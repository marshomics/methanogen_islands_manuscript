# Island MGE classification: criteria used in this run

Classification method: **geNomad**; input domain: **A (archaea)**; islands classified: 84.

geNomad scores are **raw aggregated score (uncalibrated)** (fdr = NA in the geNomad summaries: score calibration did not run; geNomad only calibrates with --enable-score-calibration, and with < 1,000 sequences it substitutes a preset sample composition).

## Thresholds

| parameter | value | meaning |
|---|---|---|
| genomad_min_score | 0.70 | top geNomad score needed for a *confident* geNomad call |
| vs2_min_score | 0.50 | VirSorter2 max_score counted as viral corroboration |
| min_virus_hallmark | 1 | virus-hallmark genes required by R4 (0: not required) |
| min_plasmid_hallmark | 1 | non-conjugation plasmid-hallmark genes forming a replication module (0: hallmarks not used) |
| min_annotation_coverage | 0.50 | fraction of geNomad-annotated genes for a strong 'other' call |

## Gene typing

Components are detected from profile accessions in geNomad's `annotation_accessions` (Pfam, TIGRFAM, COG; 129 verified accessions in 18 components), geNomad's `plasmid_hallmark` / `virus_hallmark` flags and CONJscan profile names (geNomad CONJscan annotations + CONJscan HMM search (0 proteins with hits)). Text terms (whole words) are used only for genes without any accession. Negative controls veto hits: brex, chromosomal_parb_spo0j, chromosomal_replication, mcp_chemotaxis, moba_moco, orc1_cdc6, rad3_xpd_helicase, rpa_ssb, small_terminase, smc_mukb, t2sse_archaellum, tail_specific_protease. The island's own integrase never counts as module evidence. Capsid and terminase/portal must come from distinct genes; MPF components are counted on distinct genes.

## Decision rules (priority order; first match wins)

- **R0 unclassified (no geNomad record)**: the island has no geNomad record (it was not in the screened FASTA or geNomad dropped it). Excluded from every test and figure comparison; the count is reported on stderr.
- **R1a phage-plasmid**: virion module (a major-capsid gene plus a large-terminase or portal gene, distinct genes) AND plasmid replication module (a plasmid-specific Rep gene, or 1 or more geNomad plasmid-hallmark gene(s) that are neither conjugation genes nor the island integrase) AND supporting plasmid score (geNomad plasmid score >= chromosome score). STRONG if the virion module is complete (a tail gene) or corroborated by >= 1 tool, AND the plasmid module has both a Rep and a Par gene; otherwise provisional.
- **R1b virus**: virion module without a qualifying plasmid module (absent, or plasmid score < chromosome score). STRONG if complete (a tail gene) or corroborated by >= 1 tool; otherwise provisional.
- **R2 ICE**: mating-pair formation (MPF) module: >= 2 distinct T4SS components (VirB4, T4CP, VirB2-10 or type-specific CONJscan MPF profiles) on distinct genes. STRONG if a relaxase or a type IV coupling protein (T4CP) is present; otherwise provisional (MPF without relaxase/T4CP may be a non-conjugative T4SS).
- **R3 plasmid**: plasmid replication module (as in R1a) without virion or MPF module AND geNomad plasmid score >= chromosome score. STRONG if geNomad is confidently plasmid (plasmid is the top score and >= 0.7); otherwise provisional.
- **R4 virus**: no virion module, but geNomad confidently virus (top score >= 0.7) with 1 or more virus-hallmark gene(s) (island integrase excluded), OR >= 2 of the 3 tools corroborate (CheckV viral > host genes; VirSorter2 max_score >= 0.5; geNomad virus-confident or a geNomad provirus region). Always provisional for archaeal input: archaeal viruses are under-represented in the reference data of geNomad, CheckV and VirSorter2.
- **R5 IME (mobilizable)**: relaxase without an MPF module (integrative mobilizable element). STRONG if the relaxase is a CONJscan MOB profile hit or a verified relaxase accession; provisional if it rests on a text match.
- **R6 plasmid-like (score only)**: 'plasmid-like (score only)': geNomad confidently plasmid (top score >= 0.7) but no plasmid replication gene. Always provisional; the island's own integrase (a geNomad plasmid-specific marker in many islands) is not plasmid evidence. A class of its own (tested as such), kept out of the plasmid block: plasmid tables, plasmid figures and sequences/islands_plasmid.fna.
- **R7 other (no MGE module)**: no MGE module or signal. STRONG only with positive non-MGE evidence (geNomad confidently chromosome, top score >= 0.7, and >= 50% of the island's genes annotated by geNomad); otherwise provisional: absence of module genes in a sparsely annotated island is weak evidence.

## Evidence columns

`island_mge_classification.tsv` records every decision variable: the component flags and the genes behind them (`capsid`, `terminase`, `portal`, `tail`, `virion_module`, `virion_full`, `rep_gene`, `par_gene`, `plasmid_hallmark_nonconj`, `plasmid_module`, `plasmid_support`, `relaxase`, `t4cp`, `n_mpf_components`, `conj_full`), the geNomad scores with `genomad_argmax`/`genomad_confident` (`genomad_call` is blank unless confident), the corroboration flags (`cv_viral`, `vs2_viral`, `genomad_viral` incl. provirus regions, `n_corroborations`) and the annotation coverage; `gene_evidence.tsv` gives the typing of every gene. After writing, every call was re-derived from the table and `classification_parameters.tsv`: **84/84 reproduced**.

Plasmid evidence layers (`plasmid_evidence`): geNomad plasmid-confident, Rep gene, Par gene, other plasmid hallmark, relaxase (distinct genes). ICE/IME evidence (`ice_evidence_score`): number of distinct conjugation genes (relaxase and MPF components); the integrase is not a layer (every island has one). `mobility` never asserts 'non-mobilizable': without a relaxase it reads 'no relaxase detected' (searched: geNomad CONJscan annotations + CONJscan HMM search (0 proteins with hits)).

## Caveats

- geNomad, CheckV and VirSorter2 are trained mostly on bacterial and phage sequences; archaeal viruses and plasmids are under-represented, so module-negative viral calls stay provisional and the absence of a module is weak evidence.
- Islands are integrated: an island carrying a complete module may still score 'chromosome' with geNomad's whole-sequence model, hence the module-first rules.
- geNomad annotated 15.4% of island genes (median per island 0.08); absence of a module gene in poorly annotated islands is uninformative.

## MGE screen (mge_screen_manifest.tsv)

- genomad_version: geNomad, version 1.13.0
- genomad_db: /ebio/abt3_scratch/jmarsh/archaea_plasmids/db/final_db/genomad/db/genomad_db
- genomad_calibration: not requested (raw aggregated scores)
- checkv_status: OK
- checkv_version: CheckV, version 1.1.1
- vs2_status: OK
- vs2_version: [2026-10-19 18:59 INFO] VirSorter 2.2.4
- conjscan_status: OK
- conjscan_profiles: /ebio/abt3/jmarsh/.macsyfinder/models/CONJScan/profiles
- n_sequences: 84
- input_sha256: bf712f3b72d91cd0bf0f4ce4b3386add4addec2b84390b76ef124e3268dcb26f
