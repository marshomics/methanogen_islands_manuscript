# Unvalidated standalone helpers

Four scripts in `bin/` are not called by `run_pipeline.sh`, were outside the scope of the 2026 audit, and were not
updated to the fixed output contract. They read another project's layout (`island_analysis/...`) and the pre-fix
vocabulary, and several repeat defects that the audit fixed in the pipeline's own scripts. Updating them without
inputs to validate against would give false assurance, so each one now refuses to run unless `--unvalidated` is
given (exit status 2 otherwise; `--help` always works). With the flag the script runs unchanged and prints its known
issues to stderr. The guard is `bin/mi_common/unvalidated.py`; tests: `tests/common/test_unvalidated_guard.py`.

| script | known issues |
|---|---|
| `aggregate_island_presence_absence.py` | reads the pre-fix re-BLAST vocabulary (status `interrupted`, contig-level `ref_subject`) where the fixed `island_reblast.py` reports `site_state` and `ref_accession`, so interrupted/occupied counts would be silently wrong; joins GTDB metadata through a numeric accession key that pipeline ids (e.g. `G0010_i1`) do not have (the EA-02/EA-06 defect); keys islands by `island_id` alone (TIGER ids repeat across genomes; use `island_uid`) |
| `plot_presence_absence_evolution.py` | default inputs from another project's layout (`island_analysis/...`, `besthits_with_confidence.tsv`); numeric-accession GTDB join (EA-02/EA-06); pre-fix MGE classes and presence/absence vocabulary |
| `make_main_figures.py` | hard-coded inputs of another project (`island_analysis/`, `island_plasmid_comparison/`, `known_lineage/`, `integrase_comparison/`); pre-fix MGE classes (no `IME`, `plasmid_score_only`, `unclassified`) and cargo category names (fixed codes `RM`, `TA`, `CAS`, `CONJ`, `MOB`, `REP`, `PAR`); a figure title states a fixed conclusion ("Conjugative islands concentrate antiviral defenses"), the EA-15 defect |
| `island_defense_synthesis.py` | counts anti-defense (`Anti_CRISPR`) systems as defense when given the raw DefenseFinder table (the DC-02 defect; `defense_islands.py` reports them separately); joins genome size through a numeric accession key and `drop_duplicates('nkey')`, so unkeyed genomes all inherit one size (the EA-06/EA-12 defect); pre-fix MGE classes |

To bring one into the pipeline: port it to the contract (`island_uid`, the genome table's `genome_length_bp`, the
classifier's class list, `site_state`, `mi_common.keys` for metadata joins, `mi_common.stats.bh`), add tests on the
June fixtures, and remove its `guard(...)` call.

## Other standalone scripts

`run_pipeline.sh` does not call the following scripts in `bin/` either. They are not among the scripts reviewed in
the 2026 audit (`audit/findings.json` lists the reviewed scripts), are unchanged since the June 2026 code, and carry
no guard, so their results are not validated against the fixed tables: `build_nuccore_assembly_map.py`,
`finish_resolve_typing.sh`, `integrase_analysis.py`, `integrase_phylogeny.py`, `integrase_tiger.py`,
`island_candidate_triage.py`, `island_ice_lineage.py`, `island_phage_plasmid.py`, `island_plasmid_known_lineage.py`,
`island_polymorphic_species.py`, `make_integrated_island_figure.py`, `make_pipeline_figure.py`,
`plasmid_integrase_vs_island_lineage.py`, `plot_presence_absence.py`, `rep_backbone_phylo.py` and
`run_presence_absence.sh`. The last one ends by calling `aggregate_island_presence_absence.py` without
`--unvalidated`, so that step refuses to run.

`classify_islands.py` is not in this group: it is a legacy entry point of the fixed MGE classifier and imports its
module detection, rules and input checks from `classify_and_analyze_islands.py`.
