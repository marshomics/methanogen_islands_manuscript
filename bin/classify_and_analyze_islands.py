#!/usr/bin/env python3
"""
classify_and_analyze_islands.py
===============================

Classify every genomic-island SEQUENCE as one MGE class and run descriptive and genome-level comparative analyses
(TSV tables plus PNG/SVG figures).

Classes (``mge_class``; the rule that fired is in ``decision_rule``)
-------------------------------------------------------------------
  virus               virion module (major capsid + large terminase or portal, from distinct genes)      R1b, R4
  phage_plasmid       virion module + plasmid replication module + supporting geNomad plasmid score     R1a
  ICE                 mating-pair-formation (MPF/T4SS) module: >= 2 distinct T4SS components           R2
  IME                 relaxase without an MPF module (integrative mobilizable element)                  R5
  plasmid             plasmid replication module (plasmid-specific Rep gene or geNomad plasmid
                      hallmark) and geNomad plasmid score >= chromosome score                          R3
  plasmid_score_only  'plasmid-like (score only)': geNomad plasmid score >= cutoff without any plasmid
                      replication gene; kept out of every plasmid analysis                             R6
  other               no MGE module or signal (provisional unless positive non-MGE evidence)           R7
  unclassified        island absent from the geNomad run (excluded from tests)                         R0

How genes are typed
-------------------
Module components are detected from profile ACCESSIONS (geNomad ``annotation_accessions``: Pfam, TIGRFAM, COG),
geNomad's own hallmark flags (``plasmid_hallmark``/``virus_hallmark``; geNomad derives them from curated accession
lists and marker specificity) and CONJscan annotations (geNomad ``annotation_conjscan`` and, when run, a CONJscan HMM
search). Every accession in the panels below was checked against Pfam 34.0, TIGRFAMs 15.0, eggNOG 5.0.2 or geNomad
marker co-annotations (tests/mge/data/panel_accessions_verified.tsv). Word-boundary text terms are used only for genes
without any profile accession (and in --annotation-fallback). Negative controls (Rad3/XPD helicase, RPA, DnaA/B/C,
SMC/MukB, chromosomal Spo0J/ParB-like nuclease, MobA molybdenum-cofactor guanylyltransferase, methyl-accepting
chemotaxis proteins, small terminase, tail-specific protease, type II/IV pilus and archaellum ATPases) veto module
hits. The island's own integrase (coordinate overlap with island_genes / island_calls, or an integrase accession)
never counts as module evidence.

geNomad scores are geNomad's RAW aggregated classification scores unless the geNomad summaries report an FDR
(i.e. score calibration actually ran); the outputs say which.

Inputs
------
  --island-calls       island_calls.tsv from collect_islands.py                                  (required)
  geNomad (one of):    --genomad-dir DIR (ingest run_mge_screen.sh output: geNomad run, island_seq_map.tsv,
                       island_seqs.renamed.fna, mge_screen_manifest.tsv) or --genomad-db DIR (+ --island-sequences)
  --checkv / --virsorter / --conjscan-hits   CheckV quality_summary, VirSorter2 final-viral-score, CONJscan domtblout
  --island-genes       island_genes.tsv (integrase coordinates, cargo categories)
  --genome-table       island_summary_per_genome.tsv (genome universe: status ok|no_islands; zeros included)
  --metadata / --group-cols / --allow-missing-metadata   group comparisons (default factors species,location)
  --families           island_families.tsv (cargo enrichment on element families instead of islands)
  --domain A|B|M|G     input domain (text, caveats and the module-negative virus rule depend on it)

Outputs (--outdir): island_mge_classification.tsv (one row per island with every decision variable; each call is
re-derived from the written table after writing), gene_evidence.tsv, classification_criteria.md,
classification_parameters.tsv, summaries, genome-level comparison tables, analysis_blocks.tsv (status of every
analysis block) and fig_*.{png,svg}; with --island-sequences also sequences/islands_<class>.fna.

Exit codes: 0 ok, 1 error (also when an analysis block fails), 2 usage, 3 nothing to classify.
Self-test:  python3 classify_and_analyze_islands.py --selftest
"""

import argparse
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys
import traceback
from collections import Counter, OrderedDict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio, keys, stats, match, status  # noqa: E402

try:
    import plot_extras as px   # shared figure primitives (optional)
except Exception:  # pragma: no cover - figures degrade, classification does not
    px = None


class IngestError(RuntimeError):
    """MGE tool outputs are missing, ambiguous or inconsistent with the island map (exit 1)."""


# ===================================================================================== classes and labels
CLASS_ORDER = ["virus", "phage_plasmid", "ICE", "IME", "plasmid", "plasmid_score_only", "other", "unclassified"]
CLASS_LABEL = {"virus": "virus", "phage_plasmid": "phage-plasmid", "ICE": "ICE", "IME": "IME (mobilizable)",
               "plasmid": "plasmid", "plasmid_score_only": "plasmid-like (score only)", "other": "other (no MGE module)",
               "unclassified": "unclassified (no geNomad record)"}
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733", "IME": "#CCBB44",
             "plasmid": "#4477AA", "plasmid_score_only": "#99BBDD", "other": "#BBBBBB", "unclassified": "#E0E0E0"}
TESTED_CLASSES = [c for c in CLASS_ORDER if c != "unclassified"]
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "teal": "#009988", "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["yellow"], COL["purple"], COL["cyan"], COL["orange"]]
DOMAIN_TEXT = {"A": "archaea", "B": "bacteria", "M": "bacteria (genetic code 4)", "G": "bacteria (genetic code 25)"}
DOMAIN_CODE = {"A": 11, "B": 11, "M": 4, "G": 25}

# ===================================================================================== verified panels
# (component, accession, reference, 'name: description'). Every row is checked against the reference files on
# morty by tests/mge/test_panels.py::test_every_panel_accession_is_verified (table tests/mge/data/...).
PANEL_ACCESSIONS = [
    # major capsid protein (MCP)
    ("capsid", "PF05065", "Pfam 34.0", "Phage_capsid: Phage capsid family"),
    ("capsid", "PF05125", "Pfam 34.0", "Phage_cap_P2: Phage major capsid protein, P2 family"),
    ("capsid", "PF03864", "Pfam 34.0", "Phage_cap_E: Phage major capsid protein E"),
    ("capsid", "PF07068", "Pfam 34.0", "Gp23: Major capsid protein Gp23"),
    ("capsid", "PF11651", "Pfam 34.0", "P22_CoatProtein: P22 coat protein - gene protein 5"),
    ("capsid", "PF02305", "Pfam 34.0", "Phage_F: Capsid protein (F protein)"),
    ("capsid", "TIGR01554", "TIGRFAMs 15.0", "major_cap_HK97: phage major capsid protein, HK97 family"),
    ("capsid", "TIGR01551", "TIGRFAMs 15.0", "major_capsid_P2: phage major capsid protein, P2 family"),
    ("capsid", "COG4653", "eggNOG 5.0.2", "Phage capsid family (geNomad markers: phage major capsid protein, HK97 family)"),
    ("capsid", "COG4397", "eggNOG 5.0.2", "Mu-like prophage major head subunit gpT"),
    # large terminase subunit (TerL)
    ("terminase_large", "PF03354", "Pfam 34.0", "Terminase_1: Phage Terminase"),
    ("terminase_large", "PF04466", "Pfam 34.0", "Terminase_3: Phage terminase large subunit"),
    ("terminase_large", "PF03237", "Pfam 34.0", "Terminase_6: Terminase-like family"),
    ("terminase_large", "PF17289", "Pfam 34.0", "Terminase_6C: Terminase RNaseH-like domain"),
    ("terminase_large", "PF17288", "Pfam 34.0", "Terminase_3C: Terminase RNAseH like domain"),
    ("terminase_large", "PF05876", "Pfam 34.0", "Terminase_GpA: Phage terminase large subunit (GpA)"),
    ("terminase_large", "PF06056", "Pfam 34.0", "Terminase_5: Putative ATPase subunit of terminase (gpP-like)"),
    ("terminase_large", "TIGR01547", "TIGRFAMs 15.0", "phage_term_2: phage terminase, large subunit, PBSX family"),
    ("terminase_large", "COG1783", "eggNOG 5.0.2", "DNA packaging (geNomad markers: phage terminase, large subunit)"),
    ("terminase_large", "COG4626", "eggNOG 5.0.2", "Terminase (geNomad markers: phage terminase-like protein, large subunit)"),
    ("terminase_large", "COG4373", "geNomad marker co-annotation", "Mu-like prophage FluMu protein gp28 / terminase large subunit (co-annotated TIGR01547)"),
    # small terminase subunit (recorded only; never counts as TerL)
    ("terminase_small", "PF07141", "Pfam 34.0", "Phage_term_sma: Putative bacteriophage terminase small subunit"),
    ("terminase_small", "PF03592", "Pfam 34.0", "Terminase_2: Terminase small subunit"),
    ("terminase_small", "PF05119", "Pfam 34.0", "Terminase_4: Phage terminase, small subunit"),
    # portal
    ("portal", "PF04860", "Pfam 34.0", "Phage_portal: Phage portal protein"),
    ("portal", "PF05133", "Pfam 34.0", "Phage_prot_Gp6: Phage portal protein, SPP1 Gp6-like"),
    ("portal", "PF05136", "Pfam 34.0", "Phage_portal_2: Phage portal protein, lambda family"),
    ("portal", "PF12236", "Pfam 34.0", "Head-tail_con: Bacteriophage head to tail connecting protein"),
    ("portal", "TIGR01537", "TIGRFAMs 15.0", "portal_HK97: phage portal protein, HK97 family"),
    ("portal", "TIGR01538", "TIGRFAMs 15.0", "portal_SPP1: phage portal protein, SPP1 family"),
    ("portal", "TIGR01539", "TIGRFAMs 15.0", "portal_lambda: phage portal protein, lambda family"),
    ("portal", "TIGR01540", "TIGRFAMs 15.0", "portal_PBSX: phage portal protein, PBSX family"),
    ("portal", "COG4695", "eggNOG 5.0.2", "Portal protein"),
    ("portal", "COG5518", "eggNOG 5.0.2", "Phage portal protein"),
    ("portal", "COG5511", "eggNOG 5.0.2", "Phage portal protein, lambda family"),
    # tail (sheath, tube, tape measure, baseplate, fibre, minor tail)
    ("tail", "PF04984", "Pfam 34.0", "Phage_sheath_1: Phage tail sheath protein subtilisin-like domain"),
    ("tail", "PF17482", "Pfam 34.0", "Phage_sheath_1C: Phage tail sheath C-terminal domain"),
    ("tail", "PF04985", "Pfam 34.0", "Phage_tube: Phage tail tube protein FII"),
    ("tail", "PF10618", "Pfam 34.0", "Tail_tube: Phage tail tube protein"),
    ("tail", "PF06791", "Pfam 34.0", "TMP_2: Prophage tail length tape measure protein"),
    ("tail", "PF10145", "Pfam 34.0", "PhageMin_Tail: Phage-related minor tail protein"),
    ("tail", "PF04865", "Pfam 34.0", "Baseplate_J: Baseplate J-like protein"),
    ("tail", "PF06805", "Pfam 34.0", "Lambda_tail_I: Bacteriophage lambda tail assembly protein I"),
    ("tail", "PF05939", "Pfam 34.0", "Phage_min_tail: Phage minor tail protein"),
    ("tail", "PF05100", "Pfam 34.0", "Phage_tail_L: Phage minor tail protein L"),
    ("tail", "PF06763", "Pfam 34.0", "Minor_tail_Z: Prophage minor tail protein Z (GPZ)"),
    ("tail", "PF08400", "Pfam 34.0", "phage_tail_N: Prophage tail fibre N-terminal"),
    ("tail", "PF03406", "Pfam 34.0", "Phage_fiber_2: Phage tail fibre repeat"),
    ("tail", "PF02413", "Pfam 34.0", "Caudo_TAP: Caudovirales tail fibre assembly protein, lambda gpK"),
    ("tail", "PF05709", "Pfam 34.0", "Sipho_tail: Phage tail protein"),
    ("tail", "PF06605", "Pfam 34.0", "Prophage_tail: Prophage endopeptidase tail"),
    ("tail", "TIGR02243", "TIGRFAMs 15.0", "putative baseplate assembly protein"),
    ("tail", "TIGR01760", "TIGRFAMs 15.0", "tape_meas_TP901: phage tail tape measure protein, TP901 family, core region"),
    ("tail", "TIGR02675", "TIGRFAMs 15.0", "tape_meas_nterm: tape measure domain"),
    ("tail", "TIGR01541", "TIGRFAMs 15.0", "tape_meas_lam_C: phage tail tape measure protein, lambda family"),
    ("tail", "COG3497", "eggNOG 5.0.2", "Phage tail sheath protein subtilisin-like domain"),
    ("tail", "COG3498", "eggNOG 5.0.2", "Phage tail tube protein FII"),
    ("tail", "COG3948", "eggNOG 5.0.2", "Baseplate J-like protein"),
    ("tail", "COG4540", "eggNOG 5.0.2", "Baseplate assembly protein"),
    ("tail", "COG3299", "eggNOG 5.0.2", "Baseplate J-like protein"),
    ("tail", "COG5280", "eggNOG 5.0.2", "Phage tail tape measure protein TP901"),
    ("tail", "COG3628", "geNomad marker co-annotation", "Phage baseplate assembly protein W"),
    ("tail", "COG5283", "geNomad marker co-annotation", "Phage-related tail protein"),
    ("tail", "COG4386", "geNomad marker co-annotation", "Mu-like prophage tail sheath protein gpL"),
    # integrase / site-specific recombinase (the island's own integration machinery; never module evidence)
    ("integrase", "PF00589", "Pfam 34.0", "Phage_integrase: Phage integrase family"),
    ("integrase", "PF02899", "Pfam 34.0", "Phage_int_SAM_1: Phage integrase, N-terminal SAM-like domain"),
    ("integrase", "PF13495", "Pfam 34.0", "Phage_int_SAM_4: Phage integrase, N-terminal SAM-like domain"),
    ("integrase", "PF14659", "Pfam 34.0", "Phage_int_SAM_3: Phage integrase, N-terminal SAM-like domain"),
    ("integrase", "PF13102", "Pfam 34.0", "Phage_int_SAM_5: Phage integrase SAM-like domain"),
    ("integrase", "PF00239", "Pfam 34.0", "Resolvase: Resolvase, N terminal domain"),
    ("integrase", "PF07508", "Pfam 34.0", "Recombinase: Recombinase"),
    ("integrase", "PF13356", "Pfam 34.0", "Arm-DNA-bind_3: Arm DNA-binding domain"),
    ("integrase", "TIGR02224", "TIGRFAMs 15.0", "recomb_XerC: tyrosine recombinase XerC"),
    ("integrase", "TIGR02225", "TIGRFAMs 15.0", "recomb_XerD: tyrosine recombinase XerD"),
    ("integrase", "TIGR02249", "TIGRFAMs 15.0", "integrase_gron: integron integrase"),
    ("integrase", "COG0582", "eggNOG 5.0.2", "DNA integration"),
    ("integrase", "COG4973", "eggNOG 5.0.2", "DNA integration"),
    ("integrase", "COG4974", "eggNOG 5.0.2", "Belongs to the 'phage' integrase family"),
    ("integrase", "COG1961", "eggNOG 5.0.2", "recombinase activity"),
    # plasmid-specific replication initiators (Rep)
    ("rep", "PF01446", "Pfam 34.0", "Rep_1: Replication protein"),
    ("rep", "PF01719", "Pfam 34.0", "Rep_2: Plasmid replication protein"),
    ("rep", "PF01051", "Pfam 34.0", "Rep_3: Initiator Replication protein"),
    ("rep", "PF02486", "Pfam 34.0", "Rep_trans: Replication initiation factor"),
    ("rep", "PF06970", "Pfam 34.0", "RepA_N: Replication initiator protein A (RepA) N-terminus"),
    ("rep", "PF03090", "Pfam 34.0", "Replicase: Replicase family"),
    ("rep", "PF04796", "Pfam 34.0", "RepA_C: Plasmid encoded RepA protein"),
    ("rep", "PF05732", "Pfam 34.0", "RepL: Firmicute plasmid replication protein (RepL)"),
    ("rep", "PF03428", "Pfam 34.0", "RP-C: Replication protein C N-terminal domain"),
    ("rep", "PF07042", "Pfam 34.0", "TrfA: TrfA protein"),
    ("rep", "PF10134", "Pfam 34.0", "RPA: Replication initiator protein A"),
    ("rep", "PF02387", "Pfam 34.0", "IncFII_repA: IncFII RepA protein family"),
    ("rep", "COG5527", "eggNOG 5.0.2", "Initiator Replication protein"),
    ("rep", "COG5655", "eggNOG 5.0.2", "RePlication protein (geNomad markers: plasmid rolling circle replication initiator REP)"),
    ("rep", "COG2946", "eggNOG 5.0.2", "Replication initiation factor"),
    # plasmid-specific partition (ParB/ParA/tubulin families count only through geNomad's plasmid-hallmark flag)
    ("par", "PF06406", "Pfam 34.0", "StbA: StbA protein"),
    # relaxases (MOB)
    ("relaxase", "PF03432", "Pfam 34.0", "Relaxase: Relaxase/Mobilisation nuclease domain"),
    ("relaxase", "PF03389", "Pfam 34.0", "MobA_MobL: MobA/MobL family"),
    ("relaxase", "PF01076", "Pfam 34.0", "Mob_Pre: Plasmid recombination enzyme"),
    ("relaxase", "PF08751", "Pfam 34.0", "TrwC: TrwC relaxase"),
    ("relaxase", "PF18340", "Pfam 34.0", "TraI_2B: DNA relaxase TraI 2B/2B-like domain"),
    ("relaxase", "TIGR03760", "TIGRFAMs 15.0", "ICE_TraI_Pfluor: integrating conjugative element relaxase, PFGI-1 class"),
    ("relaxase", "TIGR02686", "TIGRFAMs 15.0", "relax_trwC: conjugative relaxase domain"),
    ("relaxase", "TIGR02768", "TIGRFAMs 15.0", "TraA_Ti: Ti-type conjugative transfer relaxase TraA"),
    ("relaxase", "COG3843", "eggNOG 5.0.2", "relaxase mobilization nuclease domain protein"),
    # mating-pair formation (T4SS) components
    ("VirB4", "PF03135", "Pfam 34.0", "CagE_TrbE_VirB: CagE, TrbE, VirB family, component of type IV transporter system"),
    ("VirB4", "PF19044", "Pfam 34.0", "P-loop_TraG: TraG P-loop domain (geNomad markers: VirB4-family conjugative ATPase)"),
    ("VirB4", "TIGR00929", "TIGRFAMs 15.0", "VirB4_CagE: type IV secretion/conjugal transfer ATPase, VirB4 family"),
    ("VirB4", "TIGR02746", "TIGRFAMs 15.0", "TraC-F-type: type-IV secretion system protein TraC"),
    ("VirB4", "COG3451", "geNomad marker co-annotation", "Type IV secretory pathway, VirB4 component"),
    ("T4CP", "PF02534", "Pfam 34.0", "T4SS-DNA_transf: Type IV secretory system Conjugative DNA transfer"),
    ("T4CP", "PF12696", "Pfam 34.0", "TraG-D_C: TraM recognition site of TraD and TraG"),
    ("T4CP", "PF10412", "Pfam 34.0", "TrwB_AAD_bind: Type IV secretion-system coupling protein DNA-binding domain"),
    ("T4CP", "TIGR03743", "TIGRFAMs 15.0", "SXT_TraD: conjugative coupling factor TraD, SXT/TOL subfamily"),
    ("T4CP", "TIGR02759", "TIGRFAMs 15.0", "TraD_Ftype: type IV conjugative transfer system coupling protein TraD"),
    ("T4CP", "COG3505", "eggNOG 5.0.2", "unidirectional conjugation (VirD4 coupling protein)"),
    ("VirB6", "PF04610", "Pfam 34.0", "TrbL: TrbL/VirB6 plasmid conjugal transfer protein"),
    ("VirB6", "COG3846", "eggNOG 5.0.2", "protein secretion by the type IV secretion system (TrbL/VirB6)"),
    ("VirB8", "PF04335", "Pfam 34.0", "VirB8: VirB8 protein"),
    ("VirB8", "COG3736", "eggNOG 5.0.2", "protein secretion by the type IV secretion system (VirB8)"),
    ("VirB8", "COG3701", "geNomad marker co-annotation", "Type IV secretory pathway, TrbF (VirB8-like) components"),
    ("VirB9", "PF03524", "Pfam 34.0", "CagX: Conjugal transfer protein"),
    ("VirB9", "COG3504", "eggNOG 5.0.2", "Conjugal transfer protein"),
    ("VirB10", "PF03743", "Pfam 34.0", "TrbI: Bacterial conjugation TrbI-like protein"),
    ("VirB10", "COG2948", "geNomad marker co-annotation", "Type IV secretory pathway, VirB10 components"),
    ("VirB3", "PF05101", "Pfam 34.0", "VirB3: Type IV secretory pathway, VirB3-like protein"),
    ("VirB3", "COG3702", "geNomad marker co-annotation", "Type IV secretory pathway, VirB3 components"),
    ("VirB5", "PF07996", "Pfam 34.0", "T4SS: Type IV secretion system proteins"),
    ("VirB2", "PF04956", "Pfam 34.0", "TrbC: TrbC/VIRB2 pilin"),
    ("VirB2", "COG3838", "eggNOG 5.0.2", "Conjugal transfer protein Trbc"),
]
MPF_COMPONENTS = ("VirB4", "T4CP", "VirB6", "VirB8", "VirB9", "VirB10", "VirB3", "VirB5", "VirB2")

# word-boundary text terms (only for genes without profile accessions, and for --annotation-fallback)
PANEL_TERMS = {
    "capsid": (["major capsid protein", "major capsid", "major head protein", "major head subunit",
                "Phage_capsid", "Phage_cap_P2", "Phage_cap_E", "P22_CoatProtein"],
               ["minor capsid", "scaffold", "scaffolding", "capsid assembly", "maturation", "protease",
                "portal", "decoration", "spore coat"]),
    "terminase_large": (["terminase large subunit", "large terminase", "terminase, large subunit", "terminase large",
                         "large subunit terminase", "Terminase_1", "Terminase_3", "Terminase_6", "Terminase_GpA"],
                        ["small subunit", "terminase small", "small terminase"]),
    "terminase_small": (["terminase small subunit", "small terminase", "terminase, small subunit", "Phage_term_sma"],
                        []),
    "portal": (["portal protein", "portal vertex", "head-to-tail connector", "head to tail connecting protein",
                "Phage_portal", "Phage_portal_2", "Phage_prot_Gp6", "Head-tail_con"], []),
    "tail": (["tail sheath", "tail tube", "tape measure", "tape-measure", "baseplate", "tail fiber", "tail fibre",
              "tail assembly", "tail protein", "tail completion", "tail terminator", "tail tubular", "minor tail",
              "major tail", "Phage_sheath_1", "Phage_tube", "Tail_tube", "TMP_2", "PhageMin_Tail", "Baseplate_J",
              "Phage_min_tail", "Phage_tail_L", "Sipho_tail"],
             ["tail-specific protease", "tail specific protease", "type VI", "T6SS", "tail-anchored"]),
    "integrase": (["integrase", "tyrosine recombinase", "site-specific recombinase", "serine recombinase",
                   "resolvase", "XerC", "XerD", "XerA", "Phage_integrase"], ["RecA", "RadA", "DNA repair"]),
    "rep": (["plasmid replication protein", "plasmid replication initiator", "plasmid replication initiation",
             "plasmid replication", "RepA", "RepB", "RepC", "RepE", "RepL", "Rep_1", "Rep_2", "Rep_3", "Rep_trans",
             "RepA_N", "RepA_C", "IncFII_repA", "TrfA", "rolling circle replication initiator",
             "rolling-circle replication"],
            ["repair", "replication protein A", "replication factor A", "RPA", "DnaA", "DnaB", "DnaC", "primase",
             "helicase", "Orc1", "Cdc6", "chromosome", "chromosomal"]),
    "par": (["plasmid partition", "plasmid partitioning", "plasmid segregation", "ParM", "StbA", "TubZ"],
            ["chromosome", "chromosomal", "Spo0J", "Soj", "SMC", "MukB", "nuclease", "cell division"]),
    "relaxase": (["relaxase", "conjugative relaxase", "TrwC", "Mob_Pre", "MobA_MobL"],
                 ["molybdenum", "molybdopterin", "molybdate", "guanylyltransferase"]),
    "VirB4": (["VirB4", "TrbE"], []),
    "T4CP": (["VirD4", "type IV coupling protein", "coupling protein TraD", "T4SS coupling protein"], []),
    "VirB6": (["VirB6", "TrbL"], []),
    "VirB8": (["VirB8", "TrbF"], []),
    "VirB9": (["VirB9", "TrbG"], []),
    "VirB10": (["VirB10", "TrbI"], []),
    "VirB3": (["VirB3", "TrbD"], []),
    "VirB5": (["VirB5", "TrbJ"], []),
    "VirB2": (["VirB2", "TrbC"], []),
}
_MPF_TEXT_EXCLUDE = ["type II secretion", "type IV pilus", "pilus assembly", "archaeal flagell", "archaellum",
                     "flagellar", "twitching", "type VI", "type VII"]
for _c in MPF_COMPONENTS:
    PANEL_TERMS[_c] = (PANEL_TERMS[_c][0], PANEL_TERMS[_c][1] + _MPF_TEXT_EXCLUDE)

# Negative controls: identities that veto module hits. An accession match vetoes every listed component; a text
# match vetoes only text-based component hits (accession hits stand, as in mi_common.match).
NEGATIVE_SPEC = {
    "rad3_xpd_helicase": {"accessions": ["TIGR00604", "COG1199"], "terms": ["rad3", "DNA repair helicase", "XPD", "DinG"],
                          "veto": ("rep", "par")},
    "rpa_ssb": {"accessions": [], "terms": ["replication protein A", "replication factor A", "RPA"], "veto": ("rep",)},
    "chromosomal_replication": {"accessions": ["PF01695"], "terms": ["DnaA", "DnaB", "DnaC", "DNA primase",
                                                                       "replicative helicase"], "veto": ("rep",)},
    "orc1_cdc6": {"accessions": [], "terms": ["Orc1", "Cdc6", "origin recognition"], "veto": ("rep",)},
    "brex": {"accessions": [], "terms": ["BREX", "BrxC", "BrxD"], "veto": ("rep", "par")},
    "smc_mukb": {"accessions": ["PF02463", "TIGR02168", "TIGR02169", "COG1196"],
                 "terms": ["SMC", "MukB", "structural maintenance of chromosomes", "chromosome partition protein"],
                 "veto": ("par",)},
    "chromosomal_parb_spo0j": {"accessions": [], "terms": ["Spo0J", "chromosome segregation", "nucleoid occlusion",
                                                             "ParB-like nuclease"], "veto": ("par", "rep")},
    "moba_moco": {"accessions": ["PF12804", "TIGR02665", "COG0746"],
                  "terms": ["molybdenum", "molybdopterin", "molybdate"], "veto": ("relaxase",)},
    "t2sse_archaellum": {"accessions": ["PF00437"], "terms": ["type II secretion", "pilus assembly", "archaellum",
                                                              "archaeal flagell", "twitching motility",
                                                              "type IV pilus"], "veto": MPF_COMPONENTS},
    "mcp_chemotaxis": {"accessions": ["PF00015"], "terms": ["methyl-accepting", "chemotaxis"], "veto": ("capsid",)},
    "tail_specific_protease": {"accessions": ["PF03572"], "terms": ["tail-specific protease", "tail specific protease"],
                               "veto": ("tail",)},
    "small_terminase": {"accessions": ["PF07141", "PF03592", "PF05119"],
                        "terms": ["terminase small subunit", "small terminase", "terminase, small subunit"],
                        "veto": ("terminase_large",)},
}
NEGATIVE_SOURCES = {"TIGR00604": "TIGRFAMs 15.0 rad3: DNA repair helicase (rad3)",
                    "COG1199": "eggNOG 5.0.2 ATP-dependent helicase activity (Rad3-related)",
                    "PF01695": "Pfam 34.0 IstB_IS21: IstB-like ATP binding protein (DnaC family)",
                    "PF02463": "Pfam 34.0 SMC_N", "TIGR02168": "TIGRFAMs 15.0 SMC_prok_B",
                    "TIGR02169": "TIGRFAMs 15.0 SMC_prok_A", "COG1196": "eggNOG 5.0.2 nuclear chromosome segregation",
                    "PF12804": "Pfam 34.0 NTP_transf_3: MobA-like NTP transferase domain",
                    "TIGR02665": "TIGRFAMs 15.0 molyb_mobA: molybdenum cofactor guanylyltransferase",
                    "COG0746": "eggNOG 5.0.2 molybdenum cofactor guanylyltransferase activity",
                    "PF00437": "Pfam 34.0 T2SSE: Type II/IV secretion system protein",
                    "PF00015": "Pfam 34.0 MCPsignal", "PF03572": "Pfam 34.0 Peptidase_S41",
                    "PF07141": "Pfam 34.0 Phage_term_sma", "PF03592": "Pfam 34.0 Terminase_2",
                    "PF05119": "Pfam 34.0 Terminase_4"}

# Negative identities that also stop a geNomad plasmid hallmark from counting toward the plasmid replication module
# (clearly non-replication functions). Orc1/Cdc6, ParB/Spo0J-like and DnaB/primase-like hallmarks keep counting:
# geNomad flags them only on plasmid-specific markers, and archaeal plasmids replicate with Orc1/Cdc6 proteins.
HALLMARK_VETO = ("rad3_xpd_helicase", "rpa_ssb", "brex", "smc_mukb")

# geNomad plasmid hallmarks whose accessions are partition families (ParB/ParA/tubulin): partition evidence only
# when geNomad itself flags the gene as a plasmid hallmark (marker specificity separates plasmid Par from Spo0J/Soj).
PAR_HALLMARK_ACCESSIONS = frozenset({"PF02195", "TIGR00180", "COG1475", "COG1192", "PF00091", "PF06406"})

# CONJscan profile names (CONJScan 2.x; geNomad annotation_conjscan uses the names without the 'T4SS_' prefix)
_CONJSCAN_VIRB = {"T_virB2": "VirB2", "T_virB3": "VirB3", "T_virB5": "VirB5", "T_virB6": "VirB6",
                  "T_virB8": "VirB8", "T_virB9": "VirB9", "T_virB10": "VirB10"}


def conjscan_role(name):
    """Map a CONJscan profile name to ('relaxase'|'T4CP'|'VirB4'|<MPF component>, label) or (None, '')."""
    n = re.sub(r"^T4SS_", "", str(name or "").strip())
    if not n or n.upper() in ("NA", "NONE"):
        return None, ""
    if re.fullmatch(r"MOB[A-Z][0-9]?", n):
        return "relaxase", n
    if n in ("t4cp1", "t4cp2", "tcpA"):
        return "T4CP", n
    if n in ("virb4", "I_traU"):
        return "VirB4", n
    if n in _CONJSCAN_VIRB:
        return _CONJSCAN_VIRB[n], n
    if re.fullmatch(r"(B|C|F|G|I|T|FA|FATA)_[A-Za-z0-9_]+", n):
        return "MPF:" + n, n          # type-specific MPF component (distinct label)
    return None, ""


def _build_panels():
    spec = OrderedDict()
    for comp, acc, ref, desc in PANEL_ACCESSIONS:
        d = spec.setdefault(comp, {"accessions": [], "terms": [], "exclude": [], "source": "verified accessions"})
        d["accessions"].append(acc)
    for comp, (terms, exclude) in PANEL_TERMS.items():
        d = spec.setdefault(comp, {"accessions": [], "terms": [], "exclude": [], "source": "terms"})
        d["terms"], d["exclude"] = list(terms), list(exclude)
    neg = OrderedDict((k, {"accessions": v["accessions"], "terms": v["terms"]}) for k, v in NEGATIVE_SPEC.items())
    return match.Panel(spec), match.Panel(neg)


PANEL, NEGATIVE = _build_panels()
ACCESSION_SOURCE = {acc: "%s: %s" % (ref, desc) for _c, acc, ref, desc in PANEL_ACCESSIONS}
ACCESSION_COMPONENT = {acc: comp for comp, acc, _r, _d in PANEL_ACCESSIONS}

# controls exercised by --selftest and tests/mge/test_panels.py (synthetic probes from the audit plus June genes)
NEGATIVE_CONTROLS = {
    "rep": ["DNA repair helicase (rad3)", "dna repair protein rada", "replication protein a",
            "DNA replication protein DnaC", "Replication factor A (RPA)", "orc1/cdc6 family replication initiation protein",
            "BREX system ATP-binding protein BrxC/D"],
    "par": ["Chromosome segregation protein Spo0J, contains ParB-like nuclease domain",
            "chromosome partition protein smc", "separase", "Paraquat-inducible protein", "Soj ParA family ATPase"],
    "relaxase": ["molybdenum cofactor guanylyltransferase moba", "DNA nickase", "strain constraint protein"],
    "VirB4": ["extradiol ring-cleavage dioxygenase"], "T4CP": ["extradiol ring-cleavage dioxygenase"],
    "capsid": ["methyl-accepting chemotaxis protein (mcp) signalling domain", "Phage minor capsid protein 2",
               "capsid scaffolding protein", "Bacteriophage capsid portal protein"],
    "terminase_large": ["putative bacteriophage terminase small subunit", "Terminase small subunit"],
    "tail": ["phage integrase family", "Tail-specific protease", "prohead protease", "phage protein"],
}
POSITIVE_CONTROLS = {
    "rep": ["RepA plasmid replication protein", "Rep_3 initiator", "plasmid replication initiator protein"],
    "par": ["plasmid partition protein ParM", "StbA protein"],
    "relaxase": ["conjugative relaxase TraI", "MobA/MobL relaxase domain protein (relaxase)"],
    "capsid": ["phage major capsid protein, HK97 family"],
    "terminase_large": ["phage terminase, large subunit, PBSX family"],
    "portal": ["phage portal protein, HK97 family", "Bacteriophage capsid portal protein"],
    "tail": ["Phage tail sheath protein", "phage tail tape measure protein"],
    "VirB4": ["type IV secretion system protein VirB4"],
}


# ===================================================================================== gene typing
def _is_na(x):
    return x is None or (isinstance(x, float) and x != x) or str(x).strip() in ("", "NA", "na", "nan", "None")


def _truthy(x):
    return (not _is_na(x)) and str(x).strip() in ("1", "1.0", "True", "true", "yes", "Yes")


def type_gene(description="", accession_text="", conjscan="", texts=(), allow_text=None):
    """Type one gene into module components.

    Returns (components: dict component -> reason, vetoes: dict negative-identity -> reason). Accessions are the
    primary evidence; text terms are consulted only when the gene has no profile accession (or ``allow_text``).
    CONJscan profile names (geNomad annotation_conjscan or an HMM hit) add relaxase/T4CP/MPF components.
    """
    desc = "" if _is_na(description) else str(description)
    acc_text = "" if _is_na(accession_text) else str(accession_text)
    accs = match.accessions(acc_text) | match.accessions(desc)
    all_texts = [t for t in [desc, *[x for x in texts if not _is_na(x)]] if t]
    use_text = (not accs) if allow_text is None else bool(allow_text)
    comps = {}
    for comp, cat in PANEL.categories.items():
        hit = sorted(cat.accessions & accs)
        if hit:
            comps[comp] = "accession:" + ",".join(hit)
        elif use_text and cat._rx is not None:
            for t in all_texts:
                m = cat._rx.search(t)
                if m and not (cat._ex is not None and cat._ex.search(t)):
                    comps[comp] = "term:" + m.group(0)
                    break
    for name in re.split(r"[;,]\s*", "" if _is_na(conjscan) else str(conjscan)):
        role, lab = conjscan_role(name)
        if role:
            comps.setdefault(role, "conjscan:" + lab)
    vetoes = {}
    for neg, cat in NEGATIVE.categories.items():
        hit = sorted(cat.accessions & accs)
        if hit:
            vetoes[neg] = "accession:" + ",".join(hit)
        elif cat._rx is not None:
            for t in all_texts:
                m = cat._rx.search(t)
                if m:
                    vetoes[neg] = "term:" + m.group(0)
                    break
    for neg, why in vetoes.items():
        for comp in NEGATIVE_SPEC[neg]["veto"]:
            if comp in comps and (why.startswith("accession:") or comps[comp].startswith("term:")):
                comps.pop(comp)
    # a 'conjscan:'-typed component is a profile hit and is only vetoed by accession identities (handled above)
    if "integrase" in comps and comps["integrase"].startswith("accession:"):
        comps = {"integrase": comps["integrase"]}
    return comps, vetoes


def check_panel_controls():
    """Negative/positive controls on the text panel (no accessions): returns a list of failures."""
    errs = []
    for comp, examples in NEGATIVE_CONTROLS.items():
        for ex in examples:
            got, _v = type_gene(ex, allow_text=True)
            if comp in got:
                errs.append("%r must not be typed %s (%s)" % (ex, comp, got[comp]))
    for comp, examples in POSITIVE_CONTROLS.items():
        for ex in examples:
            got, _v = type_gene(ex, allow_text=True)
            if comp not in got:
                errs.append("%r should be typed %s (got %s)" % (ex, comp, sorted(got)))
    return errs


# ===================================================================================== island coordinates
_SEG = re.compile(r"^(.+)/(\d+)-(\d+)$")


def island_segments(row):
    """Segments of the extracted island sequence: [(contig, a, b)], a > b meaning reverse-complemented.

    Uses island_calls 'coord' (collect_islands --fasta extraction rule); without it, replicon/start/end/strand.
    """
    coord = str(row.get("coord", "") or "").strip()
    segs = []
    if coord and not _is_na(coord):
        for s in coord.split("+"):
            m = _SEG.match(s.strip())
            if not m:
                return []
            segs.append((m.group(1), int(m.group(2)), int(m.group(3))))
        return segs
    try:
        st, en = int(float(row.get("start"))), int(float(row.get("end")))
    except (TypeError, ValueError):
        return []
    rep = str(row.get("replicon", ""))
    return [(rep, en, st)] if str(row.get("strand", "+")).strip() == "-" else [(rep, st, en)]


def to_local(segs, contig, pos):
    """Genomic position -> 1-based position on the extracted island sequence (None if outside)."""
    off = 0
    for c, a, b in segs:
        lo, hi = (a, b) if a <= b else (b, a)
        if (contig is None or c == contig or not c) and lo <= pos <= hi:
            return off + (pos - a + 1 if a <= b else a - pos + 1)
        off += hi - lo + 1
    return None


def segments_length(segs):
    return sum(abs(b - a) + 1 for _c, a, b in segs)


def local_interval(segs, contig, start, end):
    p, q = to_local(segs, contig, start), to_local(segs, contig, end)
    if p is None or q is None:
        return None
    return (min(p, q), max(p, q))


def overlap_frac(a, b):
    """Overlap of intervals a=(s,e), b=(s,e) as a fraction of the shorter one."""
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    if hi < lo:
        return 0.0
    return (hi - lo + 1) / float(min(a[1] - a[0] + 1, b[1] - b[0] + 1))


_INT_RE = re.compile(r"(?:^|[;,\s])[^:;,\s]*:(\d+)-(\d+)")


def integrase_intervals(call_row, gene_rows):
    """Island-local intervals of the island's integrase gene(s) (island_genes category 'integrase', else the
    island_calls 'integrase' column 'name:start-end')."""
    segs = island_segments(call_row)
    out = []
    for g in gene_rows or []:
        if str(g.get("category", "")).strip().lower() != "integrase":
            continue
        try:
            iv = local_interval(segs, str(g.get("replicon", "")) or None, int(float(g["gene_start"])),
                                int(float(g["gene_end"])))
        except (TypeError, ValueError, KeyError):
            iv = None
        if iv:
            out.append(iv)
    if not out:
        for m in _INT_RE.finditer(" " + str(call_row.get("integrase", "") or "")):
            iv = local_interval(segs, None, int(m.group(1)), int(m.group(2)))
            if iv:
                out.append(iv)
    return out


# ===================================================================================== per-island evidence
EVIDENCE_LISTS = ("capsid", "terminase_large", "terminase_small", "portal", "tail", "rep", "par", "relaxase",
                  "integrase", "virus_hallmark", "plasmid_hallmark", "plasmid_hallmark_nonconj",
                  "plasmid_hallmark_vetoed", "conjscan")


def empty_evidence():
    ev = {k + "_genes": [] for k in EVIDENCE_LISTS}
    ev.update(n_genes=0, n_annotated=0, mpf={}, relaxase_kinds=set(), plasmid_specific_markers=[],
              virus_specific_markers=[], hallmark_annotations=[], rep_families=[], integrase_overlap_genes=[],
              plasmid_markers_integrase=[])
    return ev


def add_gene(ev, gene, desc, acc_text, conjscan, phall, vhall, marker, is_island_integrase):
    """Fold one geNomad gene into the island evidence; returns the gene-evidence record (for gene_evidence.tsv)."""
    ev["n_genes"] += 1
    annotated = not (_is_na(acc_text) and _is_na(desc))
    ev["n_annotated"] += int(annotated)
    comps, vetoes = type_gene(desc, acc_text, conjscan)
    if is_island_integrase:
        ev["integrase_overlap_genes"].append(gene)
        comps = {"integrase": "coordinate overlap with the island integrase"}
    is_int = "integrase" in comps
    if is_int:
        ev["integrase_genes"].append(gene)
    spec = ""
    m = re.search(r"\.([A-Z]{2})$", str(marker or ""))
    if m:
        spec = m.group(1)
        if is_int and spec[0] == "P":
            ev["plasmid_markers_integrase"].append(gene)
        if not is_int and spec[0] == "P":
            ev["plasmid_specific_markers"].append(gene)
        if not is_int and spec[0] == "V":
            ev["virus_specific_markers"].append(gene)
    conj_role = any(c == "relaxase" or c in MPF_COMPONENTS or c.startswith("MPF:") for c in comps)
    if not is_int:
        for c in ("capsid", "terminase_large", "terminase_small", "portal", "tail", "rep", "par", "relaxase"):
            if c in comps:
                ev[c + "_genes"].append(gene)
        if "relaxase" in comps:
            ev["relaxase_kinds"].add(comps["relaxase"].split(":", 1)[0])
        for c, why in comps.items():
            if c in MPF_COMPONENTS or c.startswith("MPF:"):
                ev["mpf"].setdefault(c, []).append(gene)
        if any(why.startswith("conjscan:") for why in comps.values()):
            ev["conjscan_genes"].append(gene)
        if _truthy(vhall):
            ev["virus_hallmark_genes"].append(gene)
        if _truthy(phall):
            ev["plasmid_hallmark_genes"].append(gene)
            accs = match.accessions(acc_text)
            vetoing = sorted(k for k in vetoes if k in HALLMARK_VETO)
            tag = "conjugation" if conj_role else ("not counted: " + ",".join(vetoing) if vetoing else "counted")
            ev["hallmark_annotations"].append("%s [%s]: %s" % (gene, tag, "NA" if _is_na(desc) else desc))
            if conj_role:
                pass
            elif vetoing:
                ev["plasmid_hallmark_vetoed_genes"].append(gene)
            else:
                ev["plasmid_hallmark_nonconj_genes"].append(gene)
                if accs & PAR_HALLMARK_ACCESSIONS and gene not in ev["par_genes"]:
                    ev["par_genes"].append(gene)
        if "rep" in comps:
            hit = comps["rep"]
            fam = []
            if hit.startswith("accession:"):
                for a in hit.split(":", 1)[1].split(","):
                    fam.append("%s (%s)" % (ACCESSION_SOURCE.get(a, a).split(": ", 1)[-1].split(":")[0], a))
            else:
                fam.append("text match '%s'" % hit.split(":", 1)[1])
            ev["rep_families"].append("%s: %s" % (gene, "; ".join(fam)))
    return {"gene": gene, "components": ";".join("%s=%s" % kv for kv in sorted(comps.items())),
            "vetoes": ";".join("%s=%s" % kv for kv in sorted(vetoes.items())), "plasmid_hallmark": int(_truthy(phall)),
            "virus_hallmark": int(_truthy(vhall)), "marker": "" if _is_na(marker) else marker, "marker_class": spec,
            "island_integrase": int(bool(is_island_integrase)), "annotated": int(annotated),
            "annotation_accessions": "" if _is_na(acc_text) else acc_text,
            "annotation_description": "" if _is_na(desc) else desc}


def module_flags(ev):
    """Module-level flags and counts from the gene evidence (distinct genes where the rules require it)."""
    C, T, P = set(ev["capsid_genes"]), set(ev["terminase_large_genes"]), set(ev["portal_genes"])
    virion = any(c != x for c in C for x in (T | P))
    tail = bool(set(ev["tail_genes"]) - C - T - P)
    # distinct MPF components on distinct genes: greedy assignment, scarcest component first
    used, comps = set(), []
    for lab in sorted(ev["mpf"], key=lambda k: (len(set(ev["mpf"][k])), k)):
        free = sorted(set(ev["mpf"][lab]) - used)
        if free:
            used.add(free[0])
            comps.append(lab)
    return {"capsid": int(bool(C)), "terminase": int(bool(T)), "portal": int(bool(P)), "tail": int(tail),
            "virion_module": int(virion), "virion_full": int(virion and tail),
            "rep_gene": int(bool(ev["rep_genes"])), "par_gene": int(bool(ev["par_genes"])),
            "plasmid_hallmark": len(set(ev["plasmid_hallmark_genes"])),
            "plasmid_hallmark_nonconj": len(set(ev["plasmid_hallmark_nonconj_genes"])),
            "plasmid_hallmark_vetoed": len(set(ev["plasmid_hallmark_vetoed_genes"])),
            "virus_hallmark": len(set(ev["virus_hallmark_genes"])),
            "relaxase": int(bool(ev["relaxase_genes"])), "t4cp": int("T4CP" in comps),
            "n_mpf_components": len(comps), "mpf_components": ";".join(sorted(comps)), "conj_full": int(len(comps) >= 2),
            "conjscan": len(set(ev["conjscan_genes"])),
            "relaxase_evidence": ";".join(sorted(ev["relaxase_kinds"]))}


def uid_table(df, what):
    """keys.add_uid() with a clear error for tables whose ids violate contract section 1 (e.g. '|')."""
    try:
        out = keys.add_uid(df)
    except ValueError as e:
        raise IngestError("%s: cannot build island keys (%s). Island ids must not contain '|' or '__' (contract "
                          "section 1): regenerate the table with this pipeline version, or pass --legacy-island-ids "
                          "for tables written before collect_islands.py wrote safe island ids (e.g. the June 2026 run)."
                          % (what, e))
    return out


def legacy_island_id(island_id):
    """The safe island id rule of collect_islands.py (safe_island_id), for tables written before it existed:
    '|' -> '_', whitespace runs -> '_', then '__' collapsed to '_'. Exactly that rule; no other rewriting."""
    s = str(island_id).replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    while "__" in s:
        s = s.replace("__", "_")
    return s


def apply_legacy_ids(df, what):
    """--legacy-island-ids: rewrite island_id with legacy_island_id() (original kept in tiger_island_id)."""
    if df is None or "island_id" not in df.columns:
        return df
    out = df.copy()
    new = out["island_id"].map(legacy_island_id)
    n = int((new != out["island_id"]).sum())
    if "tiger_island_id" not in out.columns:
        out["tiger_island_id"] = out["island_id"]
    out["island_id"] = new
    if n:
        note("--legacy-island-ids: %d island_id value(s) in %s rewritten with the safe_island_id rule" % (n, what))
    return out


# ===================================================================================== ingest: files
def warn(msg):
    print("WARNING: %s" % msg, file=sys.stderr, flush=True)


def note(msg):
    print("  %s" % msg, file=sys.stderr, flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_table(path):
    """TSV as strings ('' for empty), CRLF-safe; None when the path is empty."""
    if not path:
        return None
    if not os.path.isfile(path):
        raise IngestError("file not found: %s" % path)
    return mio.read_tsv(path)


def find_unique(root, pattern, what, required=True):
    """Exactly one file under ``root`` matching ``pattern`` (recursive); ambiguity is an error (MC-19)."""
    hits = sorted(set(glob.glob(os.path.join(root, "**", pattern), recursive=True)))
    if not hits:
        if required:
            raise IngestError("no %s (%s) under %s" % (what, pattern, root))
        return None
    if len(hits) > 1:
        raise IngestError("%d candidate %s files under %s (refusing to guess): %s"
                          % (len(hits), what, root, ", ".join(os.path.relpath(h, root) for h in hits[:6])))
    return hits[0]


def locate_genomad_run(root):
    """Paths of one geNomad end-to-end run under ``root``; refuses zero or several runs."""
    aggs = [p for p in glob.glob(os.path.join(root, "**", "*_aggregated_classification.tsv"), recursive=True)
            if not p.endswith("_provirus_aggregated_classification.tsv")]
    aggs = sorted(set(aggs))
    if not aggs:
        raise IngestError("no geNomad *_aggregated_classification.tsv under %s: the geNomad run is missing or "
                          "incomplete (re-run run_mge_screen.sh)" % root)
    if len(aggs) > 1:
        raise IngestError("%d geNomad runs under %s (refusing to guess which one belongs to the island map): %s"
                          % (len(aggs), root, ", ".join(os.path.relpath(a, root) for a in aggs)))
    agg = aggs[0]
    d = os.path.dirname(agg)
    prefix = os.path.basename(d)[:-len("_aggregated_classification")]
    base = os.path.dirname(d)

    def p(sub, name):
        f = os.path.join(base, prefix + "_" + sub, prefix + "_" + name)
        return f if os.path.isfile(f) else None
    run = {"aggregated": agg, "prefix": prefix, "base": base,
           "genes": p("annotate", "genes.tsv"), "proteins": p("annotate", "proteins.faa"),
           "plasmid_summary": p("summary", "plasmid_summary.tsv"), "virus_summary": p("summary", "virus_summary.tsv"),
           "provirus": p("find_proviruses", "provirus.tsv")}
    if not run["genes"]:
        raise IngestError("geNomad run %s has no %s_annotate/%s_genes.tsv" % (base, prefix, prefix))
    return run


def load_map(path, legacy=False):
    """island_seq_map.tsv -> {new_id: island_uid}; columns new_id, accession, island_id (island_uid optional)."""
    df = mio.read_tsv(path)
    if legacy:
        df = apply_legacy_ids(df.drop(columns=[c for c in ("island_uid",) if c in df.columns]), os.path.basename(path))
    if not {"new_id", "accession", "island_id"} <= set(df.columns):
        raise IngestError("%s: expected columns new_id, accession, island_id; found %s" % (path, list(df.columns)))
    keys.assert_unique(df["new_id"], "new_id in %s" % os.path.basename(path))
    df = uid_table(df, path)
    keys.assert_unique(df["island_uid"], "island_uid in %s" % os.path.basename(path))
    return dict(zip(df["new_id"], df["island_uid"]))


VS2_CIRCULAR_PREFIX = 10   # VirSorter2 2.2.4 scripts/circular-linear-split.py


def vs2_input_length(seq):
    """The input length VirSorter2 (2.2.4, scripts/circular-linear-split.py; iter-0/pp-seqname-length.tsv) records for
    a sequence: when its first 10 bp occur again at a later position i (the last occurrence at or after position 10)
    and seq[i:] equals the start of the sequence, VirSorter2 treats it as circular and removes the duplicated 3'
    overlap (length i); otherwise the full length."""
    prefix = seq[:VS2_CIRCULAR_PREFIX]
    i = seq.rfind(prefix, VS2_CIRCULAR_PREFIX)
    if i != -1 and seq[i:] == seq[:len(seq) - i]:
        return i
    return len(seq)


def fasta_vs2_lengths(path):
    """{name: vs2_input_length(sequence)} of a FASTA file."""
    out, name, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = vs2_input_length("".join(parts))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        out[name] = vs2_input_length("".join(parts))
    return out


def fasta_lengths(path):
    out, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        out[name] = n
    return out


def read_manifest(path):
    if not path or not os.path.isfile(path):
        return {}
    df = mio.read_tsv(path)
    if not {"key", "value"} <= set(df.columns):
        raise IngestError("%s: not a key/value manifest" % path)
    return dict(zip(df["key"], df["value"]))


def num(x):
    try:
        v = float(x)
        return v if v == v else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def load_checkv(path):
    df = read_table(path)
    if df is None:
        return {}
    need = {"contig_id", "viral_genes", "host_genes"}
    if not need <= set(df.columns):
        raise IngestError("%s: not a CheckV quality_summary (needs %s)" % (path, sorted(need)))
    out = {}
    for r in df.to_dict("records"):
        out[r["contig_id"]] = {"viral_genes": num(r.get("viral_genes")), "host_genes": num(r.get("host_genes")),
                               "completeness": num(r.get("completeness")), "quality": r.get("checkv_quality", ""),
                               "provirus": r.get("provirus", ""), "length": num(r.get("contig_length"))}
    return out


def load_vs2(path):
    """VirSorter2 final-viral-score.tsv -> {seq: {max_score, parts}}; plus the screened input set and lengths from
    iter-0/pp-seqname-length.tsv when present (the 'length' column of final-viral-score.tsv is the TRIMMED viral
    region, not the input length, so it is not used for consistency checks)."""
    df = read_table(path)
    if df is None:
        return {}
    if "seqname" not in df.columns or "max_score" not in df.columns:
        raise IngestError("%s: not a VirSorter2 final-viral-score.tsv" % path)
    out = {}
    for r in df.to_dict("records"):
        sid, _, part = str(r["seqname"]).partition("||")
        e = out.setdefault(sid, {"max_score": float("nan"), "parts": [], "length": float("nan")})
        s = num(r.get("max_score"))
        if s == s and not (e["max_score"] == e["max_score"] and e["max_score"] >= s):
            e["max_score"] = s
        e["parts"].append(part or "full")
    pp = os.path.join(os.path.dirname(path), "iter-0", "pp-seqname-length.tsv")
    if os.path.isfile(pp):
        inputs = {}
        with open(pp) as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                if len(f) >= 2 and f[1].strip().isdigit():
                    inputs[f[0]] = int(f[1])
        out["__inputs__"] = inputs
    return out


def load_conjscan_hits(path, max_i_evalue=1e-3, min_profile_cov=0.5):
    """CONJscan hmmsearch --domtblout -> {protein_id: set(profile names)}.

    Filters as MacSyFinder's CONJScan defaults: gathering thresholds at search time (--cut_ga), i-Evalue <= 1e-3 and
    profile coverage >= 0.5.
    """
    if not path:
        return {}
    if not os.path.isfile(path):
        raise IngestError("CONJscan hits file not found: %s" % path)
    best = {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split()
            if len(f) < 22:
                raise IngestError("%s: not an hmmsearch --domtblout table (line has %d fields)" % (path, len(f)))
            target, qname, qlen = f[0], f[3], int(f[5])
            i_eval, hfrom, hto = float(f[12]), int(f[15]), int(f[16])
            cov = (hto - hfrom + 1) / float(qlen) if qlen else 0.0
            if i_eval <= max_i_evalue and cov >= min_profile_cov:
                best.setdefault(target, set()).add(re.sub(r"^T4SS_", "", qname))
    return best


def load_genomad_tables(run):
    """Read geNomad tables of one run: (genes, scores, plasmid_summary, virus_summary, provirus)."""
    genes = mio.read_tsv(run["genes"])
    for c in ("gene", "start", "end"):
        if c not in genes.columns:
            raise IngestError("%s: missing column %r" % (run["genes"], c))
    agg = mio.read_tsv(run["aggregated"])
    for c in ("seq_name", "chromosome_score", "plasmid_score", "virus_score"):
        if c not in agg.columns:
            raise IngestError("%s: missing column %r" % (run["aggregated"], c))
    keys.assert_unique(agg["seq_name"], "seq_name in geNomad aggregated classification")
    scores = {r["seq_name"]: {k: num(r[k]) for k in ("chromosome_score", "plasmid_score", "virus_score")}
              for r in agg.to_dict("records")}
    psum = mio.read_tsv(run["plasmid_summary"]) if run["plasmid_summary"] else None
    vsum = mio.read_tsv(run["virus_summary"]) if run["virus_summary"] else None
    prov = mio.read_tsv(run["provirus"]) if run["provirus"] else None
    return genes, scores, psum, vsum, prov


def check_consistency(map_ids, scores, genes, psum, vsum, checkv, vs2, fa_len, uid_len, vs2_len=None):
    """MC-19: geNomad/CheckV/VS2 results must belong to the island map. Raises IngestError on any mismatch.
    VirSorter2's input lengths are compared with ``vs2_len`` (the renamed FASTA after VirSorter2's own circular-overlap
    trimming, fasta_vs2_lengths) when given, otherwise with the reference lengths."""
    errs = []
    ids, seqs = set(map_ids), set(scores)
    if ids != seqs:
        miss, extra = sorted(ids - seqs), sorted(seqs - ids)
        errs.append("geNomad classified %d sequence(s), the island map lists %d: %d map id(s) missing from geNomad "
                    "(%s), %d geNomad sequence(s) not in the map (%s)"
                    % (len(seqs), len(ids), len(miss), ", ".join(miss[:5]), len(extra), ", ".join(extra[:5])))
    gene_seqs = {re.sub(r"_\d+$", "", g) for g in genes["gene"]}
    stray = sorted(gene_seqs - ids)
    if stray:
        errs.append("%d geNomad gene-table sequence(s) are not in the island map: %s" % (len(stray), ", ".join(stray[:5])))
    ref = fa_len if fa_len else uid_len
    ref_name = "renamed FASTA" if fa_len else "island_calls length_bp"
    checked = Counter()

    def cmp(tool, sid, length, against=None, against_name=""):
        r_, nm = (ref, ref_name) if against is None else (against, against_name)
        if length != length or sid not in r_ or r_[sid] is None:
            return
        checked[tool] += 1
        if int(round(length)) != int(r_[sid]):
            errs.append("%s length of %s is %d but the %s says %d" % (tool, sid, int(length), nm, int(r_[sid])))
    for tab, tool in ((psum, "geNomad plasmid_summary"), (vsum, "geNomad virus_summary")):
        if tab is not None and "length" in tab.columns:
            for r in tab.to_dict("records"):
                if "|provirus" not in r["seq_name"]:
                    cmp(tool, r["seq_name"], num(r["length"]))
    for sid, e in checkv.items():
        if sid not in ids:
            errs.append("CheckV contig %s is not in the island map" % sid)
        else:
            cmp("CheckV", sid, e["length"])
    for sid, e in vs2.items():
        if sid == "__inputs__":
            vin = set(e)
            if vin != ids:
                errs.append("VirSorter2 screened %d sequence(s), the island map lists %d (%d differ)"
                            % (len(vin), len(ids), len(vin ^ ids)))
            for s2, ln in e.items():
                cmp("VirSorter2 input", s2, ln, vs2_len,
                    "renamed FASTA after VirSorter2's circular-overlap trimming")
        elif sid not in ids:
            errs.append("VirSorter2 sequence %s is not in the island map" % sid)
    if errs:
        raise IngestError("MGE tool outputs do not match the island map (stale or mixed runs?):\n  - "
                          + "\n  - ".join(errs[:20]) + ("\n  ... (%d problems)" % len(errs) if len(errs) > 20 else ""))
    return dict(checked)


def check_manifest(manifest, map_path, renamed, island_sequences, checkv_path, vs2_path, conjscan_path):
    """MC-23: tool outputs must come from the screen run recorded in mge_screen_manifest.tsv."""
    if not manifest:
        return []
    errs, notes = [], []
    if manifest.get("map_sha256") and map_path and sha256_file(map_path) != manifest["map_sha256"]:
        errs.append("island_seq_map.tsv changed after the screen run (sha256 differs from the manifest)")
    if manifest.get("renamed_sha256") and renamed and sha256_file(renamed) != manifest["renamed_sha256"]:
        errs.append("the renamed island FASTA changed after the screen run")
    if manifest.get("input_sha256") and island_sequences and os.path.isfile(island_sequences):
        if sha256_file(island_sequences) != manifest["input_sha256"]:
            errs.append("--island-sequences (%s) is not the FASTA that was screened (sha256 differs from the "
                        "manifest): re-run run_mge_screen.sh" % island_sequences)
    if manifest.get("genomad_status", "OK") != "OK":
        errs.append("the screen manifest records geNomad as %s" % manifest.get("genomad_status"))
    for path, tool in ((checkv_path, "checkv"), (vs2_path, "vs2"), (conjscan_path, "conjscan")):
        st = manifest.get(tool + "_status", "")
        if path and st and st != "OK":
            errs.append("--%s output given but the screen manifest records %s as %s (%s): stale output"
                        % ({"checkv": "checkv", "vs2": "virsorter", "conjscan": "conjscan-hits"}[tool], tool, st,
                           manifest.get(tool + "_reason", "")))
        if not path and st == "OK" and tool != "conjscan":
            notes.append("%s ran in the screen but its output was not passed; not used" % tool)
        if not path and st == "FAILED":
            warn("the screen manifest records %s as FAILED (%s): its evidence is not available to this run"
                 % (tool, manifest.get(tool + "_reason", "")))
    if errs:
        raise IngestError("MGE screen manifest check failed:\n  - " + "\n  - ".join(errs))
    return notes


# ===================================================================================== decision rules
DEFAULT_THR = {"genomad_min_score": 0.7, "vs2_min_score": 0.5, "min_virus_hallmark": 1, "min_plasmid_hallmark": 1,
               "min_annotation_coverage": 0.5, "domain": "A"}

# One entry per rule, in priority order. The criteria document is generated from this list and decide() below
# implements exactly these sentences (tests/mge/test_rules.py compares both on synthetic islands).
RULES = [
    ("R0", "unclassified", "the island has no geNomad record (it was not in the screened FASTA or geNomad dropped it)."
     " Excluded from every test and figure comparison; the count is reported on stderr."),
    ("R1a", "phage_plasmid", "virion module (a major-capsid gene plus a large-terminase or portal gene, distinct "
     "genes) AND plasmid replication module (a plasmid-specific Rep gene, or {mph_txt}) AND supporting plasmid score "
     "(geNomad plasmid score >= chromosome score). STRONG if the virion module is complete (a tail gene) or "
     "corroborated by >= 1 tool, AND the plasmid module has both a Rep and a Par gene; otherwise provisional."),
    ("R1b", "virus", "virion module without a qualifying plasmid module (absent, or plasmid score < chromosome score)."
     " STRONG if complete (a tail gene) or corroborated by >= 1 tool; otherwise provisional."),
    ("R2", "ICE", "mating-pair formation (MPF) module: >= 2 distinct T4SS components (VirB4, T4CP, VirB2-10 or "
     "type-specific CONJscan MPF profiles) on distinct genes. STRONG if a relaxase or a type IV coupling protein "
     "(T4CP) is present; otherwise provisional (MPF without relaxase/T4CP may be a non-conjugative T4SS)."),
    ("R3", "plasmid", "plasmid replication module (as in R1a) without virion or MPF module AND geNomad plasmid score "
     ">= chromosome score. STRONG if geNomad is confidently plasmid (plasmid is the top score and >= {gms}); "
     "otherwise provisional."),
    ("R4", "virus", "no virion module, but geNomad confidently virus (top score >= {gms}) with {mvh_txt}, OR >= 2 of "
     "the 3 tools corroborate (CheckV viral > host genes; VirSorter2 max_score >= {vms}; geNomad virus-confident or "
     "a geNomad provirus region). {r4_conf}"),
    ("R5", "IME", "relaxase without an MPF module (integrative mobilizable element). STRONG if the relaxase is a "
     "CONJscan MOB profile hit or a verified relaxase accession; provisional if it rests on a text match."),
    ("R6", "plasmid_score_only", "'plasmid-like (score only)': geNomad confidently plasmid (top score >= {gms}) but no "
     "plasmid replication gene. Always provisional; the island's own integrase (a geNomad plasmid-specific marker "
     "in many islands) is not plasmid evidence. A class of its own (tested as such), kept out of the plasmid block: "
     "plasmid tables, plasmid figures and sequences/islands_plasmid.fna."),
    ("R7", "other", "no MGE module or signal. STRONG only with positive non-MGE evidence (geNomad confidently "
     "chromosome, top score >= {gms}, and >= {mac:.0%} of the island's genes annotated by geNomad); otherwise "
     "provisional: absence of module genes in a sparsely annotated island is weak evidence."),
]
FALLBACK_RULES = [
    ("F1", "virus", "virion module from annotation text (major capsid + large terminase or portal); provisional."),
    ("F2", "ICE", "MPF module (>= 2 distinct T4SS components) from annotation text; provisional."),
    ("F3", "plasmid", "plasmid-specific Rep gene from annotation text; provisional."),
    ("F4", "IME", "relaxase from annotation text; provisional."),
    ("F5", "virus|ICE", "TIGER typed the island phage or ICE (typing only); provisional."),
    ("F6", "other", "none of the above; provisional."),
]


def rule_text(thr):
    mph, mvh = int(thr["min_plasmid_hallmark"]), int(thr["min_virus_hallmark"])
    dom = thr["domain"]
    mph_txt = ("%d or more geNomad plasmid-hallmark gene(s) that are neither conjugation genes nor the island "
               "integrase" % mph) if mph >= 1 else "(plasmid hallmarks not used: --min-plasmid-hallmark 0)"
    mvh_txt = ("%d or more virus-hallmark gene(s) (island integrase excluded)" % mvh) if mvh >= 1 else \
        "no hallmark requirement (--min-virus-hallmark 0)"
    r4 = ("Always provisional for archaeal input: archaeal viruses are under-represented in the reference data of "
          "geNomad, CheckV and VirSorter2." if dom == "A" else
          "STRONG if >= 2 tools corroborate (bacterial input: the tools' training domain); otherwise provisional.")
    fmt = dict(gms=thr["genomad_min_score"], vms=thr["vs2_min_score"], mph_txt=mph_txt, mvh_txt=mvh_txt, r4_conf=r4,
               mac=thr["min_annotation_coverage"])
    return [(rid, cls, txt.format(**fmt)) for rid, cls, txt in RULES]


def genomad_argmax(v, p, c):
    vals = {"virus": v, "plasmid": p, "chromosome": c}
    vals = {k: x for k, x in vals.items() if x == x}
    if not vals:
        return "", float("nan")
    top = max(vals, key=vals.get)
    return top, vals[top]


def _f(x):
    return num(x)


def _i(x):
    v = num(x)
    return 0 if v != v else int(v)


def derive_flags(r, thr):
    """Threshold-dependent decision variables from the recorded primary evidence (one table row or dict)."""
    v, p, c = _f(r.get("genomad_virus_score")), _f(r.get("genomad_plasmid_score")), _f(r.get("genomad_chromosome_score"))
    top, top_s = genomad_argmax(v, p, c)
    conf = bool(top) and top_s >= thr["genomad_min_score"]
    mph = int(thr["min_plasmid_hallmark"])
    hall_ok = mph >= 1 and _i(r.get("plasmid_hallmark_nonconj")) >= mph
    cvv, cvh = _f(r.get("checkv_viral_genes")), _f(r.get("checkv_host_genes"))
    cv_viral = cvv == cvv and cvv > 0 and cvv > (cvh if cvh == cvh else 0)
    vs = _f(r.get("vs2_max_score"))
    vs2_viral = vs == vs and vs >= thr["vs2_min_score"]
    gen_viral = (top == "virus" and conf) or _i(r.get("genomad_provirus")) > 0
    return {"genomad_argmax": top, "genomad_argmax_score": top_s, "genomad_confident": int(conf),
            "genomad_call": top if conf else "",
            "plasmid_module": int(bool(_i(r.get("rep_gene"))) or hall_ok),
            "plasmid_support": int(p == p and c == c and p >= c),
            "cv_viral": int(cv_viral), "vs2_viral": int(vs2_viral), "genomad_viral": int(gen_viral),
            "n_corroborations": int(cv_viral) + int(vs2_viral) + int(gen_viral)}


def decide(r, thr):
    """Apply RULES to one island (recorded evidence + derived flags). Returns (class, confidence, rule, notes)."""
    f = dict(r)
    f.update(derive_flags(r, thr))
    notes = []
    if not _i(f.get("has_genomad")):
        return "unclassified", "", "R0 no_genomad_record", ["island sequence absent from the geNomad run"]
    corrob = f["n_corroborations"]
    top, conf = f["genomad_argmax"], bool(f["genomad_confident"])
    p, c = _f(f.get("genomad_plasmid_score")), _f(f.get("genomad_chromosome_score"))
    rep, par = bool(_i(f.get("rep_gene"))), bool(_i(f.get("par_gene")))
    if _i(f.get("virion_module")):
        if f["plasmid_module"] and f["plasmid_support"]:
            strong = (bool(_i(f.get("virion_full"))) or corrob >= 1) and rep and par
            if not strong:
                notes.append("phage-plasmid: %s" % ("plasmid module lacks Rep+Par" if not (rep and par)
                                                    else "virion module neither complete nor corroborated"))
            return "phage_plasmid", ("strong" if strong else "provisional"), "R1a virion+plasmid_replication", notes
        if f["plasmid_module"]:
            notes.append("plasmid replication gene(s) present but geNomad plasmid score %.3g < chromosome %.3g: "
                         "not called phage_plasmid" % (p, c))
        strong = bool(_i(f.get("virion_full"))) or corrob >= 1
        if not strong:
            notes.append("virion module without a tail gene or tool corroboration")
        return "virus", ("strong" if strong else "provisional"), "R1b virion_module", notes
    if _i(f.get("conj_full")):
        strong = bool(_i(f.get("relaxase"))) or bool(_i(f.get("t4cp")))
        if not strong:
            notes.append("MPF module without relaxase or T4CP")
        if f["plasmid_module"]:
            notes.append("also carries a plasmid replication module")
        return "ICE", ("strong" if strong else "provisional"), "R2 mpf_module", notes
    if f["plasmid_module"] and f["plasmid_support"]:
        strong = top == "plasmid" and conf
        if not strong:
            notes.append("plasmid replication module; geNomad not confidently plasmid")
        if _i(f.get("relaxase")):
            notes.append("relaxase present (mobilizable plasmid)")
        return "plasmid", ("strong" if strong else "provisional"), "R3 plasmid_replication_module", notes
    if f["plasmid_module"]:
        notes.append("plasmid replication module but geNomad plasmid score %.3g < chromosome %.3g: not called plasmid"
                     % (p, c))
    mvh = int(thr["min_virus_hallmark"])
    if (top == "virus" and conf and (mvh <= 0 or _i(f.get("virus_hallmark")) >= mvh)) or corrob >= 2:
        strong = thr["domain"] in ("B", "M", "G") and corrob >= 2
        notes.append("viral signal without a virion module (divergent or partial element)")
        return "virus", ("strong" if strong else "provisional"), "R4 viral_signal_no_module", notes
    if _i(f.get("relaxase")):
        ev = str(f.get("relaxase_evidence", ""))
        strong = ("conjscan" in ev) or ("accession" in ev)
        return "IME", ("strong" if strong else "provisional"), "R5 relaxase_no_mpf", notes
    if top == "plasmid" and conf:
        n_pm, n_pm_int = _i(f.get("n_plasmid_markers")), _i(f.get("n_plasmid_markers_integrase"))
        if n_pm == 0 and n_pm_int > 0:
            notes.append("score only; the only plasmid-specific geNomad marker(s) lie on the island integrase")
        elif n_pm == 0:
            notes.append("score only; no plasmid-specific geNomad marker and no plasmid replication gene")
        else:
            notes.append("score only; %d plasmid-specific geNomad marker(s) besides the integrase, none a plasmid "
                         "replication gene" % n_pm)
        return "plasmid_score_only", "provisional", "R6 genomad_plasmid_score_only", notes
    cov = _f(f.get("annotation_coverage"))
    strong = top == "chromosome" and conf and cov == cov and cov >= thr["min_annotation_coverage"]
    if _i(f.get("plasmid_hallmark_vetoed")):
        notes.append("%d geNomad plasmid hallmark(s) not counted (non-replication identity, see "
                     "plasmid_hallmark_annotations)" % _i(f.get("plasmid_hallmark_vetoed")))
    tt = str(f.get("tiger_type", "") or "").lower()
    if tt in ("phage", "ice", "phage_ice"):
        notes.append("no MGE module; TIGER typed %s (typing only, not overriding)" % f.get("tiger_type"))
    if not strong:
        notes.append("no MGE module; annotation coverage %s, geNomad top %s %.3g"
                     % ("NA" if cov != cov else "%.2f" % cov, top or "NA", _f(f.get("genomad_argmax_score"))))
    return "other", ("strong" if strong else "provisional"), "R7 no_mge_module", notes


def decide_fallback(r):
    """--annotation-fallback rules (no geNomad): text-typed modules plus TIGER typing; always provisional."""
    tt = str(r.get("tiger_type", "") or "").lower()
    if _i(r.get("virion_module")):
        return "virus", "provisional", "F1 virion_module_text", ["annotation-based (no geNomad)"]
    if _i(r.get("conj_full")):
        return "ICE", "provisional", "F2 mpf_module_text", ["annotation-based (no geNomad)"]
    if _i(r.get("rep_gene")):
        return "plasmid", "provisional", "F3 rep_gene_text", ["annotation-based (no geNomad)"]
    if _i(r.get("relaxase")):
        return "IME", "provisional", "F4 relaxase_text", ["annotation-based (no geNomad)"]
    if tt == "phage":
        return "virus", "provisional", "F5 tiger_typing", ["TIGER typing only"]
    if tt in ("ice", "phage_ice"):
        return "ICE", "provisional", "F5 tiger_typing", ["TIGER typing only"]
    return "other", "provisional", "F6 no_module_text", ["annotation-based (no geNomad)"]


def reproduce_check(tab, thr):
    """Re-derive every call from the written table; returns a list of mismatch messages (MC-10)."""
    errs = []
    for r in tab.to_dict("records"):
        if str(r.get("classification_method", "")).startswith("annotation_fallback"):
            k, cf, rule, _n = decide_fallback(r)
        else:
            k, cf, rule, _n = decide(r, thr)
            d = derive_flags(r, thr)
            for col in ("plasmid_module", "plasmid_support", "cv_viral", "vs2_viral", "genomad_viral",
                        "n_corroborations", "genomad_confident"):
                if col in r and str(r[col]) != "" and _i(r[col]) != int(d[col]) and r.get("mge_class") != "unclassified":
                    errs.append("%s: recorded %s=%s, re-derived %s" % (r.get("island_uid"), col, r[col], d[col]))
        if (k, cf, rule) != (r.get("mge_class"), r.get("mge_confidence") or "", r.get("decision_rule")):
            errs.append("%s: recorded %s/%s/%s, re-derived %s/%s/%s" % (
                r.get("island_uid"), r.get("mge_class"), r.get("mge_confidence"), r.get("decision_rule"), k, cf, rule))
    return errs


# ===================================================================================== evidence -> table
OUTPUT_COLUMNS = [
    "island_uid", "accession", "island_id", "genome", "replicon", "length_bp",
    "mge_class", "mge_class_label", "mge_confidence", "decision_rule", "classification_method", "notes",
    "tiger_type", "source_class", "site_class", "site",
    "has_genomad", "genomad_seq_name", "genomad_virus_score", "genomad_plasmid_score", "genomad_chromosome_score",
    "genomad_argmax", "genomad_argmax_score", "genomad_confident", "genomad_call", "genomad_score_type",
    "genomad_plasmid_fdr", "genomad_plasmid_n_hallmarks", "genomad_plasmid_marker_enrichment",
    "genomad_virus_fdr", "genomad_virus_n_hallmarks", "genomad_virus_marker_enrichment", "genomad_virus_taxonomy",
    "genomad_provirus", "genomad_provirus_regions", "genomad_provirus_fraction",
    "n_genes", "n_annotated_genes", "annotation_coverage", "n_plasmid_markers", "n_plasmid_markers_integrase",
    "n_virus_markers", "has_integrase", "integrase_genes",
    "capsid", "capsid_genes", "terminase", "terminase_genes", "terminase_small_genes", "portal", "portal_genes",
    "tail", "tail_genes", "virion_module", "virion_full", "virus_hallmark", "virus_hallmark_genes",
    "rep_gene", "rep_genes", "rep_family", "par_gene", "par_genes", "plasmid_hallmark", "plasmid_hallmark_nonconj",
    "plasmid_hallmark_vetoed", "plasmid_hallmark_genes", "plasmid_hallmark_annotations", "plasmid_module", "plasmid_support",
    "relaxase", "relaxase_genes", "relaxase_evidence", "t4cp", "n_mpf_components", "mpf_components", "mpf_genes",
    "conj_full", "conjscan", "conjugation_search",
    "checkv_viral_genes", "checkv_host_genes", "checkv_quality", "checkv_completeness", "cv_viral",
    "vs2_max_score", "vs2_viral", "genomad_viral", "n_corroborations",
    "delta_GC", "foreign", "dinuc", "phage_score", "ice_score",
]


def _fmt(x, nd=4):
    try:
        if x is None or (isinstance(x, float) and x != x):
            return ""
        if isinstance(x, (int, np.integer)):
            return str(int(x))
        return ("%.*f" % (nd, float(x))).rstrip("0").rstrip(".")
    except (TypeError, ValueError):
        return str(x)


def has_integrase_from_call(r):
    if str(r.get("integrase", "")).strip() not in ("", "0", "nan", "NA"):
        return 1
    return 1 if str(r.get("n_integrase", "")).strip() not in ("", "0", "0.0", "nan", "NA") else 0


def summary_index(tab, key="seq_name"):
    if tab is None or key not in tab.columns:
        return {}
    return {r[key]: r for r in tab.to_dict("records")}


def build_classification(calls, gnm, map_uid, checkv, vs2, conj_hits, genes_df, thr, fallback=False,
                         fa_len=None, conjugation_search="geNomad CONJscan annotations", collect=None):
    """Classify every island in ``calls``.

    gnm: dict(genes=DataFrame, scores={seq: {...}}, psum, vsum, prov) or None for --annotation-fallback.
    map_uid: {new_id: island_uid}. Returns (classification DataFrame, gene-evidence DataFrame, method string).
    """
    calls = keys.add_uid(calls)
    keys.assert_unique(calls["island_uid"], "island_uid in island_calls")
    uid2sid = {u: s for s, u in map_uid.items()}
    gtab = {}
    if genes_df is not None and len(genes_df):
        g2 = keys.add_uid(genes_df) if "island_uid" not in genes_df.columns or (genes_df["island_uid"] == "").any() \
            else genes_df
        for r in g2.to_dict("records"):
            gtab.setdefault(r["island_uid"], []).append(r)
    by_seq = {}
    score_type = "raw aggregated score (uncalibrated)"
    psum_i = vsum_i = {}
    prov_by_seq = {}
    if gnm is not None:
        for r in gnm["genes"].to_dict("records"):
            by_seq.setdefault(re.sub(r"_\d+$", "", r["gene"]), []).append(r)
        psum_i, vsum_i = summary_index(gnm["psum"]), summary_index(gnm["vsum"])
        fdrs = [str(t.get("fdr", "NA")) for t in list(psum_i.values()) + list(vsum_i.values())]
        if any(not _is_na(x) for x in fdrs):
            score_type = "calibrated score (geNomad score calibration; FDR reported)"
        if gnm["prov"] is not None and len(gnm["prov"]):
            for r in gnm["prov"].to_dict("records"):
                by = r.get("source_seq") or str(r.get("seq_name", "")).split("|")[0]
                prov_by_seq.setdefault(by, []).append(r)
    rows, gene_rows = [], []
    for cr in calls.to_dict("records"):
        uid = cr["island_uid"]
        sid = uid2sid.get(uid)
        tiger = cr.get("type_class", cr.get("type", ""))
        ev = empty_evidence()
        ints = integrase_intervals(cr, gtab.get(uid))
        text_mode = gnm is None
        gcoords = []
        if text_mode:
            for g in gtab.get(uid, []):
                is_int = str(g.get("category", "")).lower() == "integrase"
                comps_text = " ".join(str(g.get(k, "")) for k in ("product", "pfam", "annot"))
                rec = add_gene(ev, g.get("gene_id", ""), comps_text, "", "", "0", "0", "", is_int)
                rec.update(island_uid=uid, source="island_genes")
                gene_rows.append(rec)
        elif sid is not None:
            for g in by_seq.get(sid, []):
                try:
                    giv = (int(float(g["start"])), int(float(g["end"])))
                except (TypeError, ValueError):
                    giv = None
                is_int = bool(giv) and any(overlap_frac(giv, iv) >= 0.5 for iv in ints)
                gcoords.append((g["gene"], giv))
                cj = [g.get("annotation_conjscan", "")] + sorted(conj_hits.get(g["gene"], []))
                rec = add_gene(ev, g["gene"], g.get("annotation_description", ""), g.get("annotation_accessions", ""),
                               ";".join(x for x in cj if not _is_na(x)), g.get("plasmid_hallmark", ""),
                               g.get("virus_hallmark", ""), g.get("marker", ""), is_int)
                rec.update(island_uid=uid, source="geNomad")
                gene_rows.append(rec)
        mf = module_flags(ev)
        if collect is not None:          # evidence for the tier layer (add_tier_columns); legacy columns unaffected
            collect[uid] = {"ev": ev, "gcoords": gcoords, "segs": island_segments(cr), "prokka": gtab.get(uid, []),
                            "text_mode": text_mode}
        sc = gnm["scores"].get(sid, {}) if (gnm is not None and sid is not None) else {}
        ps, vsr = psum_i.get(sid, {}), vsum_i.get(sid, {})
        cv, v2 = (checkv.get(sid) if sid else None) or {}, (vs2.get(sid) if sid else None) or {}
        L = fa_len.get(sid) if (fa_len and sid) else num(cr.get("length_bp"))
        regions = prov_by_seq.get(sid, []) if sid else []
        plen = sum(num(x.get("length")) for x in regions if num(x.get("length")) == num(x.get("length")))
        n_pm_int = len(ev["plasmid_markers_integrase"])
        row = {
            "island_uid": uid, "accession": cr.get("accession", ""), "island_id": cr.get("island_id", ""),
            "tiger_island_id": cr.get("tiger_island_id", cr.get("island_id", "")), "genome": cr.get("genome", ""), "replicon": cr.get("replicon", ""), "length_bp": cr.get("length_bp", ""),
            "tiger_type": tiger, "source_class": cr.get("source_class", cr.get("source", "")),
            "site_class": cr.get("site_class", ""), "site": cr.get("site", ""),
            "has_genomad": int(bool(sc)) if gnm is not None else "",
            "genomad_seq_name": sid or "",
            "genomad_virus_score": _fmt(sc.get("virus_score")), "genomad_plasmid_score": _fmt(sc.get("plasmid_score")),
            "genomad_chromosome_score": _fmt(sc.get("chromosome_score")),
            "genomad_score_type": score_type if gnm is not None else "",
            "genomad_plasmid_fdr": ps.get("fdr", ""), "genomad_plasmid_n_hallmarks": ps.get("n_hallmarks", ""),
            "genomad_plasmid_marker_enrichment": ps.get("marker_enrichment", ""),
            "genomad_virus_fdr": vsr.get("fdr", ""), "genomad_virus_n_hallmarks": vsr.get("n_hallmarks", ""),
            "genomad_virus_marker_enrichment": vsr.get("marker_enrichment", ""),
            "genomad_virus_taxonomy": vsr.get("taxonomy", ""),
            "genomad_provirus": int(bool(regions)) if gnm is not None else "",
            "genomad_provirus_regions": ";".join("%s-%s" % (x.get("start"), x.get("end")) for x in regions),
            "genomad_provirus_fraction": _fmt(plen / L) if (regions and L == L and L) else "",
            "n_genes": ev["n_genes"], "n_annotated_genes": ev["n_annotated"],
            "annotation_coverage": _fmt(ev["n_annotated"] / ev["n_genes"]) if ev["n_genes"] else "",
            "n_plasmid_markers": len(ev["plasmid_specific_markers"]), "n_plasmid_markers_integrase": n_pm_int,
            "n_virus_markers": len(ev["virus_specific_markers"]),
            "has_integrase": has_integrase_from_call(cr), "integrase_genes": ";".join(sorted(set(ev["integrase_genes"]))),
            "capsid_genes": ";".join(ev["capsid_genes"]), "terminase_genes": ";".join(ev["terminase_large_genes"]),
            "terminase_small_genes": ";".join(ev["terminase_small_genes"]), "portal_genes": ";".join(ev["portal_genes"]),
            "tail_genes": ";".join(ev["tail_genes"]), "virus_hallmark_genes": ";".join(ev["virus_hallmark_genes"]),
            "rep_genes": ";".join(ev["rep_genes"]),
            "rep_family": " | ".join(ev["rep_families"]) if ev["rep_families"] else "no Rep gene detected",
            "par_genes": ";".join(ev["par_genes"]), "plasmid_hallmark_genes": ";".join(ev["plasmid_hallmark_genes"]),
            "plasmid_hallmark_annotations": " | ".join(ev["hallmark_annotations"]),
            "relaxase_genes": ";".join(ev["relaxase_genes"]),
            "mpf_genes": ";".join("%s=%s" % (k, ",".join(v)) for k, v in sorted(ev["mpf"].items())),
            "conjugation_search": conjugation_search,
            "checkv_viral_genes": _fmt(cv.get("viral_genes")), "checkv_host_genes": _fmt(cv.get("host_genes")),
            "checkv_quality": cv.get("quality", ""), "checkv_completeness": _fmt(cv.get("completeness")),
            "vs2_max_score": _fmt(v2.get("max_score")),
            "delta_GC": cr.get("delta_GC", ""), "foreign": cr.get("foreign", ""), "dinuc": cr.get("dinuc", ""),
            "phage_score": cr.get("phage_score", ""), "ice_score": cr.get("ice_score", ""),
        }
        row.update(mf)
        if gnm is not None:
            row.update(derive_flags(row, thr))
            k, cf, rule, notes = decide(row, thr)
            method = "geNomad" if row["has_genomad"] else "geNomad(no-result)"
        else:
            k, cf, rule, notes = decide_fallback(row)
            method = "annotation_fallback"
            for col in ("genomad_argmax", "genomad_argmax_score", "genomad_confident", "genomad_call", "plasmid_module",
                        "plasmid_support", "cv_viral", "vs2_viral", "genomad_viral", "n_corroborations"):
                row[col] = ""
        if sid is None and gnm is not None:
            notes = notes + ["no entry in the island map (not in the screened FASTA)"]
        row.update(mge_class=k, mge_class_label=CLASS_LABEL.get(k, k), mge_confidence=cf, decision_rule=rule,
                   classification_method=method, notes="; ".join(notes))
        rows.append(row)
    tab = pd.DataFrame(rows)
    for c in OUTPUT_COLUMNS:
        if c not in tab.columns:
            tab[c] = ""
    tab = tab[OUTPUT_COLUMNS + [c for c in tab.columns if c not in OUTPUT_COLUMNS]]
    for c in ("genomad_argmax_score",):
        tab[c] = [_fmt(x) for x in tab[c]]
    gene_cols = ["island_uid", "gene", "source", "components", "vetoes", "plasmid_hallmark", "virus_hallmark", "marker",
                 "marker_class", "island_integrase", "annotated", "annotation_accessions", "annotation_description"]
    gdf = pd.DataFrame(gene_rows, columns=gene_cols) if gene_rows else pd.DataFrame(columns=gene_cols)
    method = "annotation_fallback" if gnm is None else "geNomad"
    return tab, gdf, method


# ===================================================================================== genome universe + design
def load_universe(genome_table, island_summary=""):
    """Analysed genomes (status ok|no_islands) from the contract genome table.

    Returns (DataFrame or None, message). An explicitly given --genome-table that cannot be read is an error; an
    --island-summary that is not a contract genome table only disables genome-level analyses (with the reason).
    """
    path, explicit = genome_table or island_summary or "", bool(genome_table)
    if not path:
        return None, "no --genome-table given: genome-level statistics, per-genome tables over the full genome " \
                     "universe and prevalence denominators are skipped"
    try:
        gt = mio.load_genome_table(path)
    except ValueError as e:
        if explicit or isinstance(e, keys.DuplicateKeyError):
            raise
        return None, "--island-summary %s is not a contract genome table (%s); pass --genome-table" % (path, e)
    an = mio.analysed_genomes(gt)
    an["genome_length_bp"] = pd.to_numeric(an.get("genome_length_bp", pd.Series(np.nan, index=an.index)),
                                           errors="coerce") if "genome_length_bp" in an.columns else np.nan
    msg = "genome universe: %d analysed genome(s) (%d ok, %d no_islands); %d excluded by status" % (
        len(an), int((an["status"] == "ok").sum()), int((an["status"] == "no_islands").sum()), len(gt) - len(an))
    return an.reset_index(drop=True), msg


def per_genome_counts(cls, universe):
    """Islands per genome and class over the analysed universe (zeros included), or over island-bearing genomes."""
    acc = cls["accession"].map(mio.norm_acc)
    if universe is not None:
        inu = acc.isin(set(universe["accession"]))
        if (~inu).any():
            warn("%d classified island(s) belong to genome(s) outside the analysed universe and are excluded from "
                 "genome-level statistics: %s" % (int((~inu).sum()), ", ".join(sorted(set(acc[~inu]))[:10])))
        base = universe[["accession", "status"]].copy()
    else:
        inu = pd.Series(True, index=cls.index)
        base = pd.DataFrame({"accession": sorted(set(acc)), "status": "island-bearing (no genome table)"})
    ct = pd.crosstab(acc[inu], cls.loc[inu, "mge_class"]) if inu.any() else pd.DataFrame()
    for c in CLASS_ORDER:
        base[c] = base["accession"].map(ct[c]).fillna(0).astype(int) if c in ct.columns else 0
    base["n_islands"] = base[CLASS_ORDER].sum(axis=1).astype(int)
    return base


def prepare_design(counts, universe, meta, group_cols):
    """Join per-genome counts to metadata; validate grouping factors (contract section 3, 5.2).

    Drops factors absent from the metadata, numeric columns (covariates, DC-08) and factors that are a
    deterministic function of another selected factor (e.g. region nested in location). Returns
    (design DataFrame, factors, notes).
    """
    notes = []
    d = counts.merge(universe[["accession", "genome_length_bp"]], on="accession", how="left")
    d = d.merge(meta, on="accession", how="inner")
    numeric = set(mio.numeric_columns(meta))
    factors = []
    for f in group_cols:
        if f not in meta.columns:
            notes.append("group column %r not in the metadata; dropped" % f)
        elif f in numeric:
            notes.append("group column %r is numeric (a covariate, not a grouping factor); dropped" % f)
        elif f in factors:
            continue
        else:
            factors.append(f)
    for f in factors:
        d[f] = d[f].replace("", np.nan)
        nmiss = int(d[f].isna().sum())
        if nmiss:
            notes.append("%d genome(s) lack a value for %r and are excluded from models using it" % (nmiss, f))
    keep = []
    for f in factors:
        if d[f].nunique() < 2:
            notes.append("group column %r has a single level in these genomes; dropped" % f)
            continue
        nested_in = None
        for g in factors:
            if g == f or d[g].nunique() < 2:
                continue
            sub = d[[f, g]].dropna()
            if not len(sub) or sub.groupby(g)[f].nunique().max() > 1:
                continue                      # f is not a function of g
            identical = sub.groupby(f)[g].nunique().max() <= 1
            if not identical or factors.index(f) > factors.index(g):
                nested_in = g                 # f is coarser than g (or the later of two identical partitions)
                break
        if nested_in:
            notes.append("%r is a deterministic function of %r in these genomes (nested or identical partition); "
                         "dropped from the joint model" % (f, nested_in))
        else:
            keep.append(f)
    for n in notes:
        warn(n)
    return d, keep, notes


def _drop_small_levels(d, factors, min_n=3):
    dd, notes = d.copy(), []
    for f in factors:
        vc = dd[f].value_counts()
        small = sorted(vc[vc < min_n].index)
        if small:
            notes.append("%s level(s) %s have < %d genomes: reported descriptively, excluded from tests"
                         % (f, ", ".join("%s (n=%d)" % (s, vc[s]) for s in small), min_n))
            dd = dd[~dd[f].isin(small)]
    return dd, notes


def _levels_text(d, f, y):
    out = []
    for lev, sub in d.groupby(f):
        out.append("%s: %d/%d genomes carry, mean %.3g" % (lev, int((sub[y] > 0).sum()), len(sub), sub[y].mean()))
    return "; ".join(out)


def _rr_text(fit, f):
    co = fit["coefficients"]
    sel = co[co["term"].str.contains('Q("%s")' % f, regex=False)]
    return "; ".join("%s RR %.3g [%.3g, %.3g]" % (re.sub(r".*\[T\.(.*)\]$", r"\1", t), rr, lo, hi)
                     for t, rr, lo, hi in zip(sel["term"], sel["rate_ratio"], sel["rr_ci_low"], sel["rr_ci_high"]))


def glm_by_group(d, responses, factors, offset="genome_length_bp", what="mge_class"):
    """Count GLM per response with all factors jointly; LR (drop-one) test per factor; BH over the table."""
    rows = []
    use_off = offset if (offset in d.columns and pd.to_numeric(d[offset], errors="coerce").gt(0).any()) else None
    for y in responses:
        dd, notes = _drop_small_levels(d.dropna(subset=factors), factors)
        testable = [f for f in factors if dd[f].nunique() >= 2]
        carriers = int((dd[y] > 0).sum()) if len(dd) else 0
        base = {what: y, "n_genomes": len(dd), "n_carrier_genomes": carriers, "n_islands": int(dd[y].sum()) if len(dd) else 0}
        if carriers < 3 or not testable:
            why = "fewer than 3 carrier genomes" if carriers < 3 else "no factor with >= 2 testable levels"
            for f in factors:
                rows.append(dict(base, factor=f, conditioned_on=",".join(x for x in testable if x != f),
                                 levels=_levels_text(d.dropna(subset=[f]), f, y), test="descriptive only",
                                 family="", dispersion="", rate_ratios="", lr_chi2=np.nan, df=np.nan, p=np.nan,
                                 notes="; ".join(notes + [why])))
            continue
        try:
            fit = stats.count_glm(dd, y, testable, offset=use_off)
        except Exception as e:  # reported per row, never hidden
            for f in testable:
                rows.append(dict(base, factor=f, conditioned_on=",".join(x for x in testable if x != f),
                                 levels=_levels_text(dd, f, y), test="count GLM failed", family="", dispersion="",
                                 rate_ratios="", lr_chi2=np.nan, df=np.nan, p=np.nan, notes=str(e)))
            continue
        lr = fit["lr_tests"].set_index("term") if len(fit["lr_tests"]) else pd.DataFrame()
        for f in factors:
            if f not in testable:
                rows.append(dict(base, factor=f, conditioned_on="", levels=_levels_text(d.dropna(subset=[f]), f, y),
                                 test="descriptive only", family="", dispersion="", rate_ratios="", lr_chi2=np.nan,
                                 df=np.nan, p=np.nan, notes="; ".join(notes + ["< 2 testable levels"])))
                continue
            t = lr.loc[f] if f in lr.index else None
            rows.append(dict(base, factor=f, conditioned_on=",".join(x for x in testable if x != f) or "none",
                             levels=_levels_text(dd, f, y),
                             test="count GLM LR (drop-one)%s" % (", offset log(%s)" % use_off if use_off else ""),
                             family=fit["family"], dispersion=_fmt(fit["pearson_dispersion_poisson"]),
                             rate_ratios=_rr_text(fit, f), lr_chi2=float(t["lr_chi2"]) if t is not None else np.nan,
                             df=float(t["df"]) if t is not None else np.nan,
                             p=float(t["p"]) if t is not None else np.nan,
                             notes="; ".join(notes + fit["notes"] + (["%d row(s) dropped (missing values)" % fit["dropped"]]
                                                                      if fit["dropped"] else []))))
    out = pd.DataFrame(rows)
    if len(out):
        out["q_BH"] = stats.bh(out["p"].values)
    return out


def carriage_by_group(d, classes, factors):
    """Carriage (>= 1 island of the class) by two-level factors: CMH stratified by the other factors (Fisher when
    there are none). Multi-level factors are described only (their test is the count GLM)."""
    rows = []
    for y in classes:
        for f in factors:
            others = [g for g in factors if g != f]
            dd, notes = _drop_small_levels(d.dropna(subset=factors), [f] + others)
            levs = sorted(dd[f].dropna().unique())
            base = {"mge_class": y, "factor": f, "conditioned_on": ",".join(others) or "none", "n_genomes": len(dd),
                    "levels": _levels_text(dd, f, y) if len(dd) else ""}
            carriers = int((dd[y] > 0).sum()) if len(dd) else 0
            if len(levs) != 2 or carriers < 3:
                rows.append(dict(base, contrast="", test="descriptive only", odds_ratio=np.nan, or_ci_low=np.nan,
                                 or_ci_high=np.nan, p=np.nan, breslow_day_p=np.nan, n_strata="",
                                 notes="; ".join(notes + (["%d levels (see count GLM)" % len(levs)] if len(levs) != 2
                                                          else ["fewer than 3 carrier genomes"]))))
                continue
            l1, l0 = levs[1], levs[0]

            def tab(sub):
                a = int(((sub[f] == l1) & (sub[y] > 0)).sum()); b = int(((sub[f] == l1) & (sub[y] == 0)).sum())
                c = int(((sub[f] == l0) & (sub[y] > 0)).sum()); e = int(((sub[f] == l0) & (sub[y] == 0)).sum())
                return [[a, b], [c, e]]
            if others:
                strata = dd[others].astype(str).agg("|".join, axis=1)
                res = stats.cmh_2x2xk([tab(sub) for _s, sub in dd.groupby(strata)])
                rows.append(dict(base, contrast="%s vs %s" % (l1, l0), test="CMH (stratified by %s)" % "+".join(others),
                                 odds_ratio=res["or_mh"], or_ci_low=res["ci_low"], or_ci_high=res["ci_high"],
                                 p=res["p"], breslow_day_p=res["breslow_day_p"], n_strata=res["n_strata"],
                                 notes="; ".join(notes)))
            else:
                t = tab(dd)
                res = stats.fisher_2x2(t[0][0], t[0][1], t[1][0], t[1][1])
                rows.append(dict(base, contrast="%s vs %s" % (l1, l0), test="Fisher exact (conditional MLE OR)",
                                 odds_ratio=res["odds_ratio"], or_ci_low=res["ci_low"], or_ci_high=res["ci_high"],
                                 p=res["p"], breslow_day_p=np.nan, n_strata=1, notes="; ".join(notes)))
    out = pd.DataFrame(rows)
    if len(out):
        out["q_BH"] = stats.bh(out["p"].values)
    return out


# ===================================================================================== cargo enrichment
EXCLUDED_CARGO = ("", "hypothetical", "other", "nan", "integrase")   # integrase: universal by island definition
# island_genes 'category' codes (collect_islands.py; evidence in category_evidence) and how this script uses them.
# Only 'integrase' enters the classification (it locates the island integrase, which is excluded from all module
# evidence). Every other code is a cargo category only: REP/PAR are gene-family calls of a curated Pfam panel, not
# plasmid evidence by themselves, and MOB/CONJ carry no component identity, so relaxase/MPF evidence comes from
# geNomad accessions and CONJscan profiles, never from these codes. Older free-text categories pass through as cargo.
CATEGORY_CODES = {
    "integrase": ("island integrase locator; not cargo", "integrase"),
    "integron-integrase": ("cargo", "integron integrase"), "transposase": ("cargo", "transposase"),
    "recombinase": ("cargo", "recombinase"), "RM": ("cargo", "restriction-modification (RM)"),
    "TA": ("cargo", "toxin-antitoxin (TA)"), "CAS": ("cargo", "CRISPR-Cas (CAS)"),
    "CONJ": ("cargo; not MPF evidence", "conjugation gene family (CONJ)"),
    "MOB": ("cargo; not relaxase evidence", "mobilization gene family (MOB)"),
    "REP": ("cargo; not plasmid evidence", "replication gene family (REP)"),
    "PAR": ("cargo; not plasmid evidence", "partition gene family (PAR)"),
}


def cargo_label(category):
    """Figure label of a cargo category code (tables keep the code)."""
    return CATEGORY_CODES.get(str(category), ("", str(category)))[1]


def island_cargo(cls, genes_df):
    """{island_uid: set(cargo categories)} for classified islands (island_genes 'category')."""
    out = {u: set() for u in cls["island_uid"]}
    if genes_df is None or "category" not in genes_df.columns:
        return out
    g = keys.add_uid(genes_df) if "island_uid" not in genes_df.columns else genes_df
    for u, cat in zip(g["island_uid"], g["category"].astype(str)):
        if u in out and cat.strip() not in EXCLUDED_CARGO:
            out[u].add(cat.strip())
    return out


def load_families(path, cls, legacy=False):
    """island_families.tsv -> {island_uid: family_id}; duplicated island keys are an error (CS-00 tables)."""
    fam = mio.read_tsv(path)
    if "family_id" not in fam.columns:
        raise IngestError("%s: no family_id column" % path)
    if legacy:
        fam = apply_legacy_ids(fam, os.path.basename(path))
    fam = uid_table(fam, path)
    keys.assert_unique(fam["island_uid"], "island_uid in families table %s" % os.path.basename(path))
    m = dict(zip(fam["island_uid"], fam["family_id"]))
    missing = [u for u in cls["island_uid"] if u not in m]
    if missing:
        warn("%d classified island(s) are not in the families table and count as singleton families: %s"
             % (len(missing), ", ".join(missing[:5])))
    return {u: m.get(u, "singleton:" + u) for u in cls["island_uid"]}


def _within_genome_perm(labels, groups, M, n_cls, B, seed):
    """Null distribution of class x category counts with class labels permuted among islands of the same genome."""
    rng = np.random.default_rng(seed)
    multi = [np.asarray(ix) for ix in groups if len(ix) > 1]
    out = np.empty((B, n_cls, M.shape[1]))
    eye = np.eye(n_cls)
    lab = labels.copy()
    for b in range(B):
        for ix in multi:
            lab[ix] = rng.permutation(labels[ix])
        out[b] = eye[lab].T @ M
    return out


def cargo_enrichment(cls, cargo, fam_of=None, permutations=9999, seed=0):
    """Class-vs-rest cargo enrichment. With families: units are island families (a family counts once on each side
    on which it has islands; cargo present if any of those islands carries it), Fisher exact with conditional MLE OR.
    Without families: island units, p from permuting class labels within genomes (contract 5.4), OR descriptive."""
    sub = cls[cls["mge_class"].isin(TESTED_CLASSES)].copy()
    sub["acc_n"] = sub["accession"].map(mio.norm_acc)
    classes = [c for c in TESTED_CLASSES if (sub["mge_class"] == c).any()]
    cats = sorted({k for u in sub["island_uid"] for k in cargo.get(u, ()) if str(k).strip() not in EXCLUDED_CARGO})
    rows = []
    if len(classes) < 2 or not cats:
        return pd.DataFrame(rows)
    if fam_of is None:
        uids = list(sub["island_uid"])
        lab = np.array([classes.index(c) for c in sub["mge_class"]])
        M = np.array([[k in cargo.get(u, ()) for k in cats] for u in uids], dtype=float)
        groups = [np.flatnonzero(sub["acc_n"].values == g) for g in sorted(set(sub["acc_n"]))]
        obs = np.eye(len(classes))[lab].T @ M
        null = _within_genome_perm(lab, groups, M, len(classes), permutations, seed)
        centre = null.mean(axis=0)
    for ci, c in enumerate(classes):
        isc = sub["mge_class"] == c
        if fam_of is not None:
            fc = {}
            fr = {}
            for u, inc in zip(sub["island_uid"], isc):
                tgt = fc if inc else fr
                tgt.setdefault(fam_of[u], set()).update(cargo.get(u, ()))
            n1, n0 = len(fc), len(fr)
            n_isl1, n_isl0 = int(isc.sum()), int((~isc).sum())
        else:
            n1, n0 = int(isc.sum()), int((~isc).sum())
            n_isl1, n_isl0 = n1, n0
        for ki, k in enumerate(cats):
            if fam_of is not None:
                a = sum(1 for s in fc.values() if k in s); cc = sum(1 for s in fr.values() if k in s)
            else:
                a = int(M[isc.values, ki].sum()); cc = int(M[~isc.values, ki].sum())
            base = {"mge_class": c, "category": k, "unit": "island family" if fam_of is not None else "island",
                    "n_units_class": n1, "n_units_rest": n0, "with_class": a, "with_rest": cc,
                    "n_islands_class": n_isl1, "n_islands_rest": n_isl0}
            if fam_of is not None:
                base["n_families_class"], base["n_families_rest"] = n1, n0
            if a == n1 and cc == n0:
                rows.append(dict(base, odds_ratio=np.nan, or_ci_low=np.nan, or_ci_high=np.nan, p=np.nan,
                                 p_method="", notes="universal category (carried by every unit)"))
                continue
            if a + cc < 3 or n1 < 2 or n0 < 2:
                rows.append(dict(base, odds_ratio=np.nan, or_ci_low=np.nan, or_ci_high=np.nan, p=np.nan,
                                 p_method="", notes="too few units (with < 3 or a side < 2)"))
                continue
            fx = stats.fisher_2x2(a, n1 - a, cc, n0 - cc)
            if fam_of is not None:
                p, pm = fx["p"], "Fisher exact on island families"
                nt = ""
            else:
                dev = np.abs(null[:, ci, ki] - centre[ci, ki])
                p = (np.sum(dev >= abs(obs[ci, ki] - centre[ci, ki]) - 1e-9) + 1) / (permutations + 1)
                pm = "class labels permuted within genomes (%d permutations)" % permutations
                nt = "odds ratio is island-level and descriptive (islands are not independent)"
            rows.append(dict(base, odds_ratio=fx["odds_ratio"], or_ci_low=fx["ci_low"], or_ci_high=fx["ci_high"],
                             p=p, p_method=pm, notes=nt))
    out = pd.DataFrame(rows)
    if len(out):
        out["q_BH"] = stats.bh(out["p"].values)
    return out


# ===================================================================================== figures
def set_style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": COL["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


def save(fig, outdir, name):
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, name + ".svg"))
    plt.close(fig)
    print("  fig: %s" % name)


def present_classes(df):
    return [c for c in CLASS_ORDER if (df["mge_class"] == c).any()]


def score_phrase(score_type):
    return "calibrated" if score_type.startswith("calibrated") else "raw aggregated"


def grouped_box(ax, df, value, group, order, ylab, title):
    data = [pd.to_numeric(df.loc[df[group] == g, value], errors="coerce").dropna().values for g in order]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.6)
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels(["%s\n(n=%d)" % (g, len(d)) for g, d in zip(order, data)], rotation=20, ha="right")
    for i, (patch, d) in enumerate(zip(bp["boxes"], data)):
        patch.set_facecolor(CLASS_COL.get(order[i], CYCLE[i % len(CYCLE)])); patch.set_alpha(0.6)
        if len(d):
            ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(d)), d, s=7, color=COL["dark"], alpha=0.5)
    for m in bp["medians"]:
        m.set_color(COL["dark"])
    ax.set_ylabel(ylab); ax.set_title(title)


def plot_class_composition(df, outdir, method):
    classes = present_classes(df)
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    strong = [int(((df["mge_class"] == c) & (df["mge_confidence"] == "strong")).sum()) for c in classes]
    prov = [int(((df["mge_class"] == c) & (df["mge_confidence"] != "strong")).sum()) for c in classes]
    cols = [CLASS_COL.get(c, COL["grey"]) for c in classes]
    labels = [CLASS_LABEL.get(c, c) for c in classes]
    ax.bar(labels, strong, color=cols, label="strong")
    ax.bar(labels, prov, bottom=strong, color=cols, alpha=0.45, label="provisional / unclassified")
    for i in range(len(classes)):
        ax.text(i, strong[i] + prov[i] + 0.3, str(strong[i] + prov[i]), ha="center", fontsize=8)
    ax.set_ylabel("islands"); ax.set_title("Island MGE-class composition (%s)" % method)
    ax.legend(); plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    save(fig, outdir, "fig_01_class_composition")


def _scores(df):
    sc = df.copy()
    for c in ("genomad_virus_score", "genomad_plasmid_score", "genomad_chromosome_score"):
        sc[c] = pd.to_numeric(sc[c], errors="coerce")
    return sc


def plot_genomad_scores(df, outdir, score_type):
    sc = _scores(df)
    if sc[["genomad_virus_score", "genomad_plasmid_score"]].notna().all(axis=1).sum() < 3:
        return "fewer than 3 islands with geNomad scores"
    fig, ax = plt.subplots(figsize=(5.8, 3.9))
    for c in present_classes(sc):
        sub = sc[sc["mge_class"] == c]
        ax.scatter(sub["genomad_plasmid_score"], sub["genomad_virus_score"], s=26, color=CLASS_COL.get(c),
                   edgecolor=COL["dark"], linewidth=0.3, label=CLASS_LABEL.get(c, c), alpha=0.8)
    ax.set_xlabel("geNomad plasmid score"); ax.set_ylabel("geNomad virus score")
    ax.set_title("geNomad %s scores by assigned class" % score_phrase(score_type))
    ax.plot([0, 1], [0, 1], color=COL["grey"], lw=0.5, ls="--"); ax.legend(fontsize=7)
    save(fig, outdir, "fig_02_genomad_scores")


def plot_score_decision_space(df, outdir, thr, score_type):
    sc = _scores(df)
    m = sc["genomad_virus_score"].notna() & sc["genomad_plasmid_score"].notna()
    if m.sum() < 3:
        return "fewer than 3 islands with geNomad scores"
    cut = float(thr["genomad_min_score"])
    L = pd.to_numeric(sc.get("length_bp"), errors="coerce")
    rankpct = L.rank(pct=True).fillna(0.5)
    fig, ax = plt.subplots(figsize=(6.0, 4.6))
    ax.axhspan(cut, 1.02, color=CLASS_COL["virus"], alpha=0.05)
    ax.axvspan(cut, 1.02, color=CLASS_COL["plasmid"], alpha=0.05)
    for c in present_classes(sc[m]):
        sel = m & (sc["mge_class"] == c)
        ax.scatter(sc.loc[sel, "genomad_plasmid_score"], sc.loc[sel, "genomad_virus_score"], s=20 + 80 * rankpct[sel],
                   color=CLASS_COL.get(c), edgecolor=COL["dark"], linewidth=0.3, alpha=0.82,
                   label="%s (n=%d)" % (CLASS_LABEL.get(c, c), int(sel.sum())))
    ax.axhline(cut, color=COL["dark"], ls="--", lw=0.8); ax.axvline(cut, color=COL["dark"], ls="--", lw=0.8)
    ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.02)
    ax.set_xlabel("geNomad plasmid score"); ax.set_ylabel("geNomad virus score")
    ax.set_title("MGE decision space (geNomad %s scores, cutoff %.2f)\npoint size proportional to island length"
                 % (score_phrase(score_type), cut))
    ax.legend(fontsize=7, loc="upper right")
    save(fig, outdir, "fig_17_score_decision_space")


def plot_class_vs_tiger(df, outdir, method):
    ct = pd.crosstab(df["mge_class"], df["tiger_type"].replace("", "NA"))
    if ct.empty:
        return "no TIGER typing"
    fig, ax = plt.subplots(figsize=(1.1 * ct.shape[1] + 2.8, 0.5 * ct.shape[0] + 2))
    ax.imshow(ct.values, aspect="auto", cmap="Blues")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels([CLASS_LABEL.get(c, c) for c in ct.index])
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            ax.text(j, i, int(ct.values[i, j]), ha="center", va="center",
                    color="white" if ct.values[i, j] > ct.values.max() / 2 else "black", fontsize=8)
    ax.set_xlabel("TIGER type"); ax.set_ylabel("MGE class (%s)" % method)
    ax.set_title("MGE class (%s) vs TIGER typing" % method)
    save(fig, outdir, "fig_03_class_vs_tiger_type")


def plot_size_by_class(df, outdir):
    d = df.copy(); d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")
    classes = present_classes(d)
    if not classes or d["length_bp"].notna().sum() < 3:
        return "fewer than 3 island lengths"
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    grouped_box(ax, d, "length_bp", "mge_class", classes, "island length (bp)", "Island size by MGE class")
    ax.set_yscale("log")
    save(fig, outdir, "fig_04_size_by_class")


def plot_size_ecdf_by_class(df, outdir):
    if px is None:
        return "plot_extras not importable"
    L = pd.to_numeric(df["length_bp"], errors="coerce")
    classes = present_classes(df)
    series = [L[df["mge_class"] == c].dropna().values for c in classes]
    if sum(len(s) for s in series) < 3:
        return "fewer than 3 island lengths"
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    px.ecdf(ax, series, labels=[CLASS_LABEL.get(c, c) for c in classes], colors=[CLASS_COL.get(c) for c in classes])
    ax.set_xlabel("island length (bp)"); ax.set_title("Island size distribution by MGE class (ECDF)")
    save(fig, outdir, "fig_16_size_ecdf_by_class")


def plot_cargo_by_class(cls, cargo, outdir):
    classes = present_classes(cls)
    cats = sorted({k for s in cargo.values() for k in s})
    if not cats:
        return "no categorised cargo"
    M = np.array([[sum(1 for u, c in zip(cls["island_uid"], cls["mge_class"]) if c == k and cat in cargo.get(u, ()))
                   / max(int((cls["mge_class"] == k).sum()), 1) for k in classes] for cat in cats])
    fig, ax = plt.subplots(figsize=(1.1 * len(classes) + 3, 0.34 * len(cats) + 1.8))
    im = ax.imshow(M, aspect="auto", cmap="magma", vmin=0, vmax=1)
    ax.set_xticks(range(len(classes))); ax.set_xticklabels([CLASS_LABEL.get(c, c) for c in classes], rotation=20, ha="right")
    ax.set_yticks(range(len(cats))); ax.set_yticklabels([cargo_label(c) for c in cats], fontsize=7)
    fig.colorbar(im, ax=ax, label="fraction of islands")
    ax.set_title("Cargo functional categories by MGE class (integrase excluded: present by definition)")
    save(fig, outdir, "fig_05_cargo_by_class")


def plot_integration_sites(df, outdir):
    out = []
    if "site_class" in df.columns and df["site_class"].astype(str).str.len().gt(0).any():
        ct = pd.crosstab(df["mge_class"], df["site_class"].replace("", "NA"))
        prop = ct.div(ct.sum(axis=1), axis=0)
        fig, ax = plt.subplots(figsize=(5.6, 3.4))
        bottom = np.zeros(len(prop))
        for j, scl in enumerate(prop.columns):
            ax.bar([CLASS_LABEL.get(c, c) for c in prop.index], prop[scl], bottom=bottom, label=str(scl),
                   color=CYCLE[j % len(CYCLE)])
            bottom += prop[scl].values
        ax.set_ylabel("fraction"); ax.set_title("Integration-site type by MGE class")
        ax.legend(fontsize=7); plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
        save(fig, outdir, "fig_06a_site_type_by_class")
    else:
        out.append("no site_class")
    sites = df.loc[df["site_class"].astype(str) == "tRNA/tmRNA", "site"] if "site_class" in df.columns else df.get("site")
    if sites is not None:
        vc = sites.replace("", np.nan).dropna().value_counts().head(15)
        if len(vc):
            fig, ax = plt.subplots(figsize=(5.5, 3.4))
            ax.barh(range(len(vc))[::-1], vc.values, color=COL["teal"])
            ax.set_yticks(range(len(vc))[::-1]); ax.set_yticklabels(vc.index, fontsize=7)
            ax.set_xlabel("islands"); ax.set_title("Top integration sites (att / tRNA)")
            save(fig, outdir, "fig_06b_integration_hotspots")
    return "; ".join(out) if out else None


def plot_load_per_genome(counts, universe, outdir):
    n = counts["n_islands"].values
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.hist(n, bins=range(0, int(n.max()) + 2), align="left", color=COL["blue"], edgecolor=COL["dark"])
    what = ("%d analysed genomes, zero-island genomes included" % len(counts)) if universe is not None else \
        "%d island-bearing genomes (no genome table: zero-island genomes not shown)" % len(counts)
    ax.set_xlabel("classified islands per genome"); ax.set_ylabel("genomes")
    ax.set_title("Island load per genome\n(%s)" % what)
    save(fig, outdir, "fig_07a_load_per_genome")
    if universe is not None and "genome_length_bp" in universe.columns:
        d = counts.merge(universe[["accession", "genome_length_bp"]], on="accession", how="left")
        L = pd.to_numeric(d["genome_length_bp"], errors="coerce")
        v = (d["n_islands"] / (L / 1e6))[L > 0]
        if len(v) >= 3:
            fig, ax = plt.subplots(figsize=(5, 3.4))
            ax.hist(v.values, bins=12, color=COL["green"], edgecolor=COL["dark"])
            ax.set_xlabel("islands per Mb (descriptive)"); ax.set_ylabel("genomes")
            ax.set_title("Island density per genome (n=%d)" % len(v))
            save(fig, outdir, "fig_07b_load_per_Mb")


def plot_replicon_context(cls, repl, outdir):
    if repl is None or "replicon_type" not in repl.columns:
        return "no replicon_summary with replicon_type"
    rmap = {(mio.norm_acc(a), r): t for a, r, t in zip(repl["accession"], repl["replicon"], repl["replicon_type"])}
    d = cls.copy()
    d["replicon_type"] = [rmap.get((mio.norm_acc(a), r), "NA") for a, r in zip(d["accession"], d["replicon"])]
    ct = pd.crosstab(d["mge_class"], d["replicon_type"])
    if ct.shape[1] < 1:
        return "no replicon types"
    prop = ct.div(ct.sum(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    bottom = np.zeros(len(prop))
    for j, rt in enumerate(prop.columns):
        ax.bar([CLASS_LABEL.get(c, c) for c in prop.index], prop[rt], bottom=bottom, label=str(rt), color=CYCLE[j % len(CYCLE)])
        bottom += prop[rt].values
    ax.set_ylabel("fraction"); ax.set_title("Replicon context by MGE class")
    ax.legend(fontsize=7); plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    save(fig, outdir, "fig_08_replicon_context_by_class")


def plot_amelioration(df, outdir):
    cols = [c for c in ("delta_GC", "foreign", "dinuc") if c in df.columns and pd.to_numeric(df[c], errors="coerce").notna().sum() >= 3]
    if not cols:
        return "no composition columns"
    classes = present_classes(df)
    fig, axes = plt.subplots(1, len(cols), figsize=(3.8 * len(cols), 3.6))
    for ax, c in zip(np.atleast_1d(axes), cols):
        grouped_box(ax, df, c, "mge_class", classes, c, c)
    fig.suptitle("Acquired-DNA signal (amelioration) by MGE class", fontweight="bold")
    save(fig, outdir, "fig_09_amelioration_by_class")


def plot_class_per_genome(cls, outdir, max_g=40):
    ct = pd.crosstab(cls["accession"], cls["mge_class"])
    classes = [c for c in CLASS_ORDER if c in ct.columns]
    ct = ct[classes]
    if len(ct) > max_g:
        ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index[:max_g]]
    fig, ax = plt.subplots(figsize=(max(5, 0.22 * len(ct) + 2), 3.8))
    bottom = np.zeros(len(ct))
    for c in classes:
        ax.bar(range(len(ct)), ct[c].values, bottom=bottom, color=CLASS_COL.get(c), label=CLASS_LABEL.get(c, c))
        bottom += ct[c].values
    ax.set_xticks(range(len(ct))); ax.set_xticklabels(ct.index, rotation=90, fontsize=5)
    ax.set_ylabel("islands"); ax.set_title("MGE-class composition per island-bearing genome%s"
                                           % (" (top %d)" % max_g if len(ct) == max_g else ""))
    ax.legend(fontsize=7, ncol=max(1, min(4, len(classes))))
    save(fig, outdir, "fig_10_class_per_genome")


def cargo_or_matrix(enr):
    """(classes, categories, log2 OR matrix, q matrix, labels) for the cargo heatmap. Odds ratios of 0 or infinity
    (and untested cells) are NaN with a text label instead of an arbitrary colour (MC-18); categories without any
    tested cell and universal categories are left out."""
    t = enr[(enr["notes"] != "universal category (carried by every unit)") & enr["p"].notna()]
    classes = [c for c in CLASS_ORDER if c in set(t["mge_class"])]
    cats = sorted(set(t["category"]))
    OR = np.full((len(cats), len(classes)), np.nan)
    Q = np.full_like(OR, np.nan)
    labels = {}
    for r in t.to_dict("records"):
        i, j = cats.index(r["category"]), classes.index(r["mge_class"])
        o = float(r["odds_ratio"])
        Q[i, j] = r.get("q_BH", np.nan)
        if 0 < o < np.inf:
            OR[i, j] = np.log2(o)
        elif o == 0:
            labels[(i, j)] = "OR 0"
        elif o == np.inf:
            labels[(i, j)] = "OR ∞"
    return classes, cats, OR, Q, labels


def plot_cargo_enrichment(enr, outdir):
    """Heatmap of log2 odds ratios (conditional MLE; the tests of cargo_enrichment_by_class.tsv)."""
    if enr is None or not len(enr):
        return "no cargo enrichment tests"
    classes, cats, OR, Q, lab = cargo_or_matrix(enr)
    if len(classes) < 2 or not cats:
        return "fewer than 2 classes with a tested cargo category"
    fig, ax = plt.subplots(figsize=(1.3 * len(classes) + 3.4, 0.42 * len(cats) + 2.4))
    finite = OR[np.isfinite(OR)]
    vmax = float(np.max(np.abs(finite))) if finite.size else 1.0
    cmap = matplotlib.colormaps["RdBu_r"].copy()
    cmap.set_bad("#DDDDDD")
    im = ax.imshow(np.ma.masked_invalid(OR), aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels([CLASS_LABEL.get(c, c) for c in classes], rotation=20, ha="right")
    ax.set_yticks(range(len(cats))); ax.set_yticklabels([cargo_label(c) for c in cats], fontsize=7)
    for (i, j), s in lab.items():
        ax.text(j, i, s, ha="center", va="center", fontsize=7, color=COL["dark"])
    for i in range(len(cats)):
        for j in range(len(classes)):
            if Q[i, j] == Q[i, j] and Q[i, j] < 0.05:
                ax.text(j, i + 0.28, "*", ha="center", va="center", fontsize=11, color="black")
    fig.colorbar(im, ax=ax, label="log2 odds ratio")
    unit = str(enr["unit"].iloc[0])
    meth = "island families, Fisher exact" if unit == "island family" else \
        "islands, p from within-genome permutation"
    ax.set_title("Cargo enrichment by MGE class\n(%s; * q_BH < 0.05; grey: OR 0/∞ or untested)" % meth)
    save(fig, outdir, "fig_11_cargo_enrichment_by_class")


def plot_length_spectrum(cls, outdir):
    d = cls.copy(); d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce"); d = d.dropna(subset=["length_bp"])
    if len(d) < 5:
        return "fewer than 5 island lengths"
    bins = np.logspace(np.log10(max(d["length_bp"].min(), 100)), np.log10(d["length_bp"].max() + 1), 25)
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for c in present_classes(d):
        ax.hist(d.loc[d["mge_class"] == c, "length_bp"], bins=bins, histtype="step", linewidth=1.6,
                color=CLASS_COL.get(c), label=CLASS_LABEL.get(c, c))
    ax.set_xscale("log"); ax.set_xlabel("island length (bp)"); ax.set_ylabel("islands")
    ax.set_title("Island length spectrum by MGE class"); ax.legend(fontsize=7)
    save(fig, outdir, "fig_12_length_spectrum")


def plot_coding_density(cls, outdir):
    d = cls.copy()
    d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")
    d["n"] = pd.to_numeric(d["n_genes"], errors="coerce")
    d = d.dropna(subset=["length_bp", "n"])
    if len(d) < 5:
        return "fewer than 5 islands with gene counts"
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    for c in present_classes(d):
        sub = d[d["mge_class"] == c]
        ax.scatter(sub["length_bp"] / 1000, sub["n"], s=22, color=CLASS_COL.get(c), edgecolor=COL["dark"],
                   linewidth=0.3, alpha=0.8, label=CLASS_LABEL.get(c, c))
    ax.set_xlabel("island length (kb)"); ax.set_ylabel("predicted genes (geNomad)")
    ax.set_title("Coding content vs island size"); ax.legend(fontsize=7)
    save(fig, outdir, "fig_13_coding_density")


def plot_site_class_heatmap(cls, outdir):
    if "site_class" not in cls.columns:
        return "no site_class"
    d = cls[cls["site_class"].astype(str) == "tRNA/tmRNA"]
    if d.empty:
        return "no tRNA/tmRNA integration sites"
    top = d["site"].replace("", np.nan).dropna().value_counts().head(15).index
    ct = pd.crosstab(d[d["site"].isin(top)]["site"], d[d["site"].isin(top)]["mge_class"])
    if ct.empty:
        return "no tRNA sites"
    ct = ct[[c for c in CLASS_ORDER if c in ct.columns]]
    fig, ax = plt.subplots(figsize=(1.2 * ct.shape[1] + 2.8, 0.32 * ct.shape[0] + 1.8))
    im = ax.imshow(ct.values, aspect="auto", cmap="viridis")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels([CLASS_LABEL.get(c, c) for c in ct.columns], rotation=20, ha="right")
    ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index, fontsize=7)
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            if ct.values[i, j]:
                ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=7,
                        color="white" if ct.values[i, j] < ct.values.max() / 2 else "black")
    fig.colorbar(im, ax=ax, label="islands"); ax.set_title("tRNA integration-site usage by class")
    save(fig, outdir, "fig_14_trna_site_by_class")


def plot_cargo_cooccurrence(cargo, outdir):
    freq = Counter(c for s in cargo.values() for c in s)
    cats = [c for c, _n in freq.most_common(12)]
    if len(cats) < 3:
        return "fewer than 3 cargo categories"
    M = np.zeros((len(cats), len(cats)))
    for s in cargo.values():
        pres = [c for c in cats if c in s]
        for a in pres:
            for b in pres:
                M[cats.index(a), cats.index(b)] += 1
    fig, ax = plt.subplots(figsize=(0.5 * len(cats) + 3, 0.5 * len(cats) + 2.5))
    im = ax.imshow(M, cmap="magma")
    ax.set_xticks(range(len(cats))); ax.set_xticklabels([cargo_label(c) for c in cats], rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(cats))); ax.set_yticklabels([cargo_label(c) for c in cats], fontsize=7)
    fig.colorbar(im, ax=ax, label="islands carrying both"); ax.set_title("Cargo category co-occurrence within islands")
    save(fig, outdir, "fig_15_cargo_cooccurrence")


def _q_for(tab, cls_name, factor):
    if tab is None or not len(tab) or "q_BH" not in tab.columns:
        return ""
    key = "mge_class" if "mge_class" in tab.columns else "response"
    sel = tab[(tab[key] == cls_name) & (tab["factor"] == factor)]
    if not len(sel) or sel["q_BH"].isna().all():
        return " (not tested)"
    return " (count GLM LR, conditional on %s: q_BH=%.3g)" % (sel["conditioned_on"].iloc[0], sel["q_BH"].iloc[0])


def plot_comparative(design, factors, glm_tab, load_tab, outdir):
    for f in factors:
        d = design.dropna(subset=[f])
        order = sorted(d[f].unique())
        if len(order) < 2:
            continue
        classes = [c for c in TESTED_CLASSES if c in d.columns and d[c].sum() > 0]
        fig, ax = plt.subplots(figsize=(1.6 * len(order) + 2.6, 3.9))
        w = 0.8 / max(len(classes), 1)
        for k, c in enumerate(classes):
            fr = [float((d.loc[d[f] == g, c] > 0).mean()) for g in order]
            ax.bar(np.arange(len(order)) + k * w - 0.4 + w / 2, fr, width=w, color=CLASS_COL.get(c), label=CLASS_LABEL.get(c, c))
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(["%s\n(n=%d genomes)" % (g, int((d[f] == g).sum())) for g in order], rotation=15)
        ax.set_ylabel("fraction of genomes carrying the class"); ax.set_ylim(0, 1)
        ax.set_title("MGE-class carriage by %s (genome level, zero-island genomes included)" % f)
        ax.legend(fontsize=7, ncol=2)
        save(fig, outdir, "fig_cmp_class_by_%s" % f)
        fig, ax = plt.subplots(figsize=(1.2 * len(order) + 2.2, 3.6))
        grouped_box(ax, d, "n_islands", f, order, "islands per genome", "Island load by %s%s" % (f, _q_for(load_tab, "n_islands", f)))
        save(fig, outdir, "fig_cmp_load_by_%s" % f)


def plot_class_load_by_group(design, factors, glm_tab, cls_name, outdir, prefix):
    for f in factors:
        d = design.dropna(subset=[f])
        order = sorted(d[f].unique())
        if len(order) < 2:
            continue
        fig, ax = plt.subplots(figsize=(1.2 * len(order) + 2.2, 3.6))
        grouped_box(ax, d, cls_name, f, order, "%s islands / genome" % CLASS_LABEL.get(cls_name, cls_name),
                    "%s load by %s%s" % (CLASS_LABEL.get(cls_name, cls_name), f, _q_for(glm_tab, cls_name, f)))
        save(fig, outdir, "%s_07_load_by_%s" % (prefix, f))


def plot_prevalence(sub, n_total, universe_known, cls_name, outdir, prefix, colour):
    per = sub.groupby("accession").size()
    carrying = int((per > 0).sum())
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.hist(per.values, bins=range(1, int(per.max()) + 2), align="left", color=colour, edgecolor=COL["dark"])
    ax.set_xlabel("%s islands per carrying genome" % CLASS_LABEL.get(cls_name, cls_name)); ax.set_ylabel("genomes")
    denom = ("%d analysed genomes" % n_total) if universe_known else \
        ("%d island-bearing genomes (no genome table)" % n_total)
    ax.set_title("Prevalence: %d/%s carry >= 1 (%.0f%%)" % (carrying, denom, 100.0 * carrying / max(n_total, 1)))
    save(fig, outdir, "%s_10_prevalence" % prefix)


# ===================================================================================== plasmid / ICE evidence
def _genes(x):
    return [g for g in str(x or "").split(";") if g]


def _tier(score):
    return ("strong (>=3 layers)" if score >= 3 else "moderate (2)" if score == 2
            else "weak (1)" if score == 1 else "minimal (0)")


def plasmid_evidence_layers(row):
    """Independent support layers for a plasmid-like call; each layer from distinct genes (MC-06, MC-17)."""
    flags = []
    if row.get("genomad_argmax") == "plasmid" and _i(row.get("genomad_confident")):
        flags.append("genomad_plasmid_confident")
    rep, par = set(_genes(row.get("rep_genes"))), set(_genes(row.get("par_genes")))
    if rep:
        flags.append("rep_gene")
    if par - rep:
        flags.append("par_gene")
    other = set(_genes(row.get("plasmid_hallmark_genes"))) - rep - par
    conj = set()
    for part in _genes(row.get("mpf_genes")):
        conj.update(part.split("=", 1)[-1].split(","))
    conj |= set(_genes(row.get("relaxase_genes")))
    if other - conj:
        flags.append("other_plasmid_hallmark")
    if _i(row.get("relaxase")):
        flags.append("relaxase")
    return len(flags), flags, _tier(len(flags))


def conjugation_genes(row):
    """{gene: [labels]} for relaxase and MPF genes of one island row."""
    out = {}
    for g in _genes(row.get("relaxase_genes")):
        out.setdefault(g, []).append("relaxase")
    for part in _genes(row.get("mpf_genes")):
        lab, _, gs = part.partition("=")
        for g in gs.split(","):
            if g:
                out.setdefault(g, []).append(lab)
    return out


def ice_evidence_layers(row):
    """ICE/IME evidence: distinct conjugation genes (each gene once, whatever it matched); no integrase layer
    (every island has one by construction; MC-20)."""
    cg = conjugation_genes(row)
    labels = sorted({lab for v in cg.values() for lab in v})
    return len(cg), labels, _tier(len(cg))


def ice_completeness(row):
    rel, full, n = _i(row.get("relaxase")), _i(row.get("conj_full")), _i(row.get("n_mpf_components"))
    if full and rel:
        return "complete (MPF + relaxase)"
    if full:
        return "MPF without relaxase"
    if rel:
        return "relaxase only (IME)"
    if n == 1:
        return "single MPF component"
    return "no conjugation genes detected"


def mobility_class(row):
    """Never asserts 'non-mobilizable' from absent evidence (MC-16)."""
    rel, full, n = _i(row.get("relaxase")), _i(row.get("conj_full")), _i(row.get("n_mpf_components"))
    if rel and full:
        return "conjugative (MPF + relaxase)"
    if rel:
        return "mobilizable (relaxase)"
    if full:
        return "MPF without relaxase"
    if n == 1:
        return "no relaxase detected (1 MPF component)"
    return "no relaxase detected"


def add_layer_columns(cls):
    cls = cls.copy()
    ps, pl, pt, isc, il, it, comp, mob = [], [], [], [], [], [], [], []
    for row in cls.to_dict("records"):
        if row["mge_class"] in ("plasmid", "plasmid_score_only", "phage_plasmid"):
            s, f, t = plasmid_evidence_layers(row); ps.append(s); pl.append(";".join(f)); pt.append(t)
        else:
            ps.append(""); pl.append(""); pt.append("")
        if row["mge_class"] in ("ICE", "IME"):
            s, f, t = ice_evidence_layers(row); isc.append(s); il.append(";".join(f)); it.append(t)
            comp.append(ice_completeness(row))
        else:
            isc.append(""); il.append(""); it.append(""); comp.append("")
        mob.append(mobility_class(row))
    cls["plasmid_evidence_score"], cls["plasmid_evidence"], cls["plasmid_evidence_tier"] = ps, pl, pt
    cls["ice_evidence_score"], cls["ice_evidence"], cls["ice_evidence_tier"] = isc, il, it
    cls["ice_completeness"], cls["mobility"] = comp, mob
    return cls


# ===================================================================================== class blocks
def class_block(kind, cls, cargo, design, factors, glm_tab, enr, counts, universe, outdir, figures):
    """Plasmid (kind='plasmid') or ICE (kind='ICE') island block. Returns a skip reason or None."""
    sub = cls[cls["mge_class"] == kind].copy()
    prefix = "fig_plasmid" if kind == "plasmid" else "fig_ice"
    if kind == "plasmid":
        so = cls[cls["mge_class"] == "plasmid_score_only"]
        cols = ["island_uid", "accession", "island_id", "length_bp", "genomad_plasmid_score", "genomad_chromosome_score",
                "genomad_score_type", "genomad_plasmid_n_hallmarks", "genomad_plasmid_marker_enrichment",
                "n_plasmid_markers", "n_plasmid_markers_integrase", "annotation_coverage", "mobility", "notes"]
        mio.write_tsv_atomic(so[cols], os.path.join(outdir, "plasmid_score_only_islands.tsv"))
        print("  table: plasmid_score_only_islands (%d islands; excluded from the plasmid block)" % len(so))
    if sub.empty:
        return "no %s-class islands" % kind
    sub["cargo_categories"] = [";".join(sorted(cargo.get(u, ()))) for u in sub["island_uid"]]
    if kind == "plasmid":
        cols = ["island_uid", "accession", "island_id", "length_bp", "mge_confidence", "decision_rule",
                "plasmid_evidence_score", "plasmid_evidence_tier", "plasmid_evidence", "mobility", "conjugation_search",
                "annotation_coverage", "rep_family", "rep_genes", "par_genes", "plasmid_hallmark_annotations",
                "genomad_plasmid_score", "genomad_chromosome_score", "genomad_score_type", "genomad_plasmid_n_hallmarks",
                "genomad_plasmid_marker_enrichment", "delta_GC", "foreign", "cargo_categories"]
        mio.write_tsv_atomic(sub[cols], os.path.join(outdir, "plasmid_islands_summary.tsv"))
    else:
        cols = ["island_uid", "accession", "island_id", "length_bp", "mge_confidence", "ice_evidence_score",
                "ice_evidence_tier", "ice_evidence", "ice_completeness", "mpf_components", "relaxase_evidence",
                "conjscan", "conjugation_search", "genomad_chromosome_score", "genomad_plasmid_score", "delta_GC",
                "foreign", "cargo_categories"]
        mio.write_tsv_atomic(sub[cols], os.path.join(outdir, "ice_islands_summary.tsv"))
    if enr is not None and len(enr):
        e = enr[enr["mge_class"] == kind]
        if len(e):
            mio.write_tsv_atomic(e, os.path.join(outdir, "%s_cargo_enrichment.tsv" % kind.lower()))
    print("  %s islands: %d" % (kind, len(sub)))
    if not figures:
        return None
    colour = COL["blue"] if kind == "plasmid" else COL["orange"]
    lab = "plasmid" if kind == "plasmid" else "ICE"
    vc = sub["mobility" if kind == "plasmid" else "ice_completeness"].value_counts()
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.bar(range(len(vc)), vc.values, color=colour, edgecolor=COL["dark"])
    ax.set_xticks(range(len(vc))); ax.set_xticklabels(vc.index, rotation=18, ha="right", fontsize=7)
    ax.set_ylabel("%s islands" % lab)
    ax.set_title(("Mobility of plasmid islands\n(%s; 'no relaxase detected' is not 'non-mobilizable')"
                  % sub["conjugation_search"].iloc[0]) if kind == "plasmid" else "ICE conjugation-system completeness")
    save(fig, outdir, "%s_01_%s" % (prefix, "mobility" if kind == "plasmid" else "completeness"))
    if kind == "plasmid":
        rf = sub["rep_family"].value_counts()
        fig, ax = plt.subplots(figsize=(6.4, 0.35 * len(rf) + 1.6))
        ax.barh(range(len(rf))[::-1], rf.values, color=colour, edgecolor=COL["dark"])
        ax.set_yticks(range(len(rf))[::-1]); ax.set_yticklabels([s[:70] for s in rf.index], fontsize=6)
        ax.set_xlabel("plasmid islands"); ax.set_title("Replication (Rep) evidence (same genes as rep_gene)")
        save(fig, outdir, "fig_plasmid_02_rep_families")
    if enr is not None and len(enr):
        e = enr[(enr["mge_class"] == kind) & enr["p"].notna()].sort_values("p").head(12)
        if len(e):
            fig, ax = plt.subplots(figsize=(5.8, 0.4 * len(e) + 1.6))
            frac = e["with_class"] / e["n_units_class"].clip(lower=1)
            ax.barh(range(len(e))[::-1], frac.values, color=[COL["red"] if q < 0.05 else colour for q in e["q_BH"]],
                    edgecolor=COL["dark"])
            ax.set_yticks(range(len(e))[::-1]); ax.set_yticklabels([cargo_label(c) for c in e["category"]], fontsize=7)
            ax.set_xlabel("fraction of %s %ss" % (lab, e["unit"].iloc[0]))
            ax.set_title("%s cargo (red = enriched vs other units, q_BH<0.05)" % lab)
            save(fig, outdir, "%s_03_cargo" % prefix)
    L = pd.to_numeric(sub["length_bp"], errors="coerce"); dgc = pd.to_numeric(sub["delta_GC"], errors="coerce")
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    axes[0].hist(L.dropna() / 1000, bins=15, color=colour, edgecolor=COL["dark"])
    axes[0].set_xlabel("%s island length (kb)" % lab); axes[0].set_ylabel("islands"); axes[0].set_title("Size")
    if dgc.notna().sum() >= 3:
        axes[1].scatter(L / 1000, dgc, s=20, color=COL["purple"], edgecolor=COL["dark"], linewidth=0.3)
        axes[1].axhline(0, color=COL["grey"], lw=0.6); axes[1].set_xlabel("length (kb)")
        axes[1].set_ylabel("ΔGC (island − host)"); axes[1].set_title("Amelioration vs size")
    else:
        axes[1].axis("off")
    save(fig, outdir, "%s_04_size_amelioration" % prefix)
    if design is not None and factors:
        plot_class_load_by_group(design, factors, glm_tab, kind, outdir, prefix)
    n_total = len(counts)
    plot_prevalence(sub, n_total, universe is not None, kind, outdir, prefix, colour)
    return None


# ===================================================================================== documents and tables
def write_parameters(outdir, thr, extra):
    rows = [("genomad_min_score", thr["genomad_min_score"]), ("vs2_min_score", thr["vs2_min_score"]),
            ("min_virus_hallmark", thr["min_virus_hallmark"]), ("min_plasmid_hallmark", thr["min_plasmid_hallmark"]),
            ("min_annotation_coverage", thr["min_annotation_coverage"]), ("domain", thr["domain"])]
    rows += list(extra.items())
    mio.write_tsv_atomic(pd.DataFrame(rows, columns=["parameter", "value"]),
                         os.path.join(outdir, "classification_parameters.tsv"))


def read_parameters(path):
    df = mio.read_tsv(path)
    p = dict(zip(df["parameter"], df["value"]))
    thr = dict(DEFAULT_THR)
    for k in ("genomad_min_score", "vs2_min_score", "min_annotation_coverage"):
        thr[k] = float(p[k])
    for k in ("min_virus_hallmark", "min_plasmid_hallmark"):
        thr[k] = int(float(p[k]))
    thr["domain"] = p["domain"]
    return thr


def write_criteria_doc(outdir, thr, method, cls, score_type, manifest, reproduced, genetic_codes):
    dom = thr["domain"]
    n = len(cls)
    L = ["# Island MGE classification: criteria used in this run", "",
         "Classification method: **%s**; input domain: **%s (%s)**; islands classified: %d." % (
             method, dom, DOMAIN_TEXT.get(dom, dom), n), "",
         "geNomad scores are **%s**%s." % (score_type, "" if score_type.startswith("calibrated") else
                                          " (fdr = NA in the geNomad summaries: score calibration did not run; "
                                          "geNomad only calibrates with --enable-score-calibration, and with < 1,000 "
                                          "sequences it substitutes a preset sample composition)"), "",
         "## Thresholds", "", "| parameter | value | meaning |", "|---|---|---|",
         "| genomad_min_score | %.2f | top geNomad score needed for a *confident* geNomad call |" % thr["genomad_min_score"],
         "| vs2_min_score | %.2f | VirSorter2 max_score counted as viral corroboration |" % thr["vs2_min_score"],
         "| min_virus_hallmark | %d | virus-hallmark genes required by R4 (0: not required) |" % thr["min_virus_hallmark"],
         "| min_plasmid_hallmark | %d | non-conjugation plasmid-hallmark genes forming a replication module (0: hallmarks not used) |" % thr["min_plasmid_hallmark"],
         "| min_annotation_coverage | %.2f | fraction of geNomad-annotated genes for a strong 'other' call |" % thr["min_annotation_coverage"],
         "", "## Gene typing", "",
         "Components are detected from profile accessions in geNomad's `annotation_accessions` (Pfam, TIGRFAM, COG; "
         "%d verified accessions in %d components), geNomad's `plasmid_hallmark` / `virus_hallmark` flags and CONJscan "
         "profile names (%s). Text terms (whole words) are used only for genes without any accession. Negative "
         "controls veto hits: %s. The island's own integrase never counts as module evidence. Capsid and "
         "terminase/portal must come from distinct genes; MPF components are counted on distinct genes."
         % (len(PANEL_ACCESSIONS), len({c for c, *_ in PANEL_ACCESSIONS}),
            str(cls["conjugation_search"].iloc[0]) if n else "", ", ".join(sorted(NEGATIVE_SPEC))),
         "", "## Decision rules (priority order; first match wins)", ""]
    for rid, k, txt in (rule_text(thr) if method == "geNomad" else FALLBACK_RULES):
        L.append("- **%s %s**: %s" % (rid, CLASS_LABEL.get(k, k), txt))
    L += ["", "## Evidence columns", "",
          "`island_mge_classification.tsv` records every decision variable: the component flags and the genes "
          "behind them (`capsid`, `terminase`, `portal`, `tail`, `virion_module`, `virion_full`, `rep_gene`, `par_gene`, "
          "`plasmid_hallmark_nonconj`, `plasmid_module`, `plasmid_support`, `relaxase`, `t4cp`, `n_mpf_components`, "
          "`conj_full`), the geNomad scores with `genomad_argmax`/`genomad_confident` (`genomad_call` is blank unless "
          "confident), the corroboration flags (`cv_viral`, `vs2_viral`, `genomad_viral` incl. provirus regions, "
          "`n_corroborations`) and the annotation coverage; `gene_evidence.tsv` gives the typing of every gene. "
          "After writing, every call was re-derived from the table and `classification_parameters.tsv`: "
          "**%d/%d reproduced**." % (reproduced, n), "",
          "Plasmid evidence layers (`plasmid_evidence`): geNomad plasmid-confident, Rep gene, Par gene, other plasmid "
          "hallmark, relaxase (distinct genes). ICE/IME evidence (`ice_evidence_score`): number of distinct "
          "conjugation genes (relaxase and MPF components); the integrase is not a layer (every island has one). "
          "`mobility` never asserts 'non-mobilizable': without a relaxase it reads 'no relaxase detected' (searched: "
          "%s)." % (str(cls["conjugation_search"].iloc[0]) if n else ""), "", "## Caveats", ""]
    if dom == "A":
        L.append("- geNomad, CheckV and VirSorter2 are trained mostly on bacterial and phage sequences; archaeal "
                 "viruses and plasmids are under-represented, so module-negative viral calls stay provisional and the "
                 "absence of a module is weak evidence.")
    else:
        L.append("- Bacterial input: the reference models of geNomad, CheckV and VirSorter2 are built largely from "
                 "bacteria and their phages; module-negative viral calls agreed by >= 2 tools are therefore strong.")
    if dom in ("M", "G"):
        L.append("- Genetic code: the domain implies code %d; geNomad predicted genes with code(s) %s.%s"
                 % (DOMAIN_CODE[dom], ", ".join(sorted(genetic_codes)) or "NA",
                    "" if str(DOMAIN_CODE[dom]) in genetic_codes else " Gene-based modules may be incomplete."))
    L.append("- Islands are integrated: an island carrying a complete module may still score 'chromosome' with "
             "geNomad's whole-sequence model, hence the module-first rules.")
    cov = pd.to_numeric(cls.get("annotation_coverage"), errors="coerce")
    if cov.notna().any():
        L.append("- geNomad annotated %.1f%% of island genes (median per island %.2f); absence of a module gene in "
                 "poorly annotated islands is uninformative." % (
                     100.0 * pd.to_numeric(cls["n_annotated_genes"], errors="coerce").sum()
                     / max(pd.to_numeric(cls["n_genes"], errors="coerce").sum(), 1), cov.median()))
    if manifest:
        L += ["", "## MGE screen (mge_screen_manifest.tsv)", ""]
        for k in ("genomad_version", "genomad_db", "genomad_calibration", "checkv_status", "checkv_version",
                  "vs2_status", "vs2_version", "conjscan_status", "conjscan_profiles", "n_sequences", "input_sha256"):
            if k in manifest:
                L.append("- %s: %s" % (k, manifest[k]))
    mio.write_text_atomic("\n".join(L) + "\n", os.path.join(outdir, "classification_criteria.md"))
    print("  doc: classification_criteria.md")


# ===================================================================================== mechanism categories and tiers
# The legacy classification above (mge_class, mge_confidence, decision_rule and every other legacy column) is left
# exactly as it was. The tier layer adds mechanism-defined categories with ordinal tiers (1 = strongest) from the
# same gene evidence plus three further evidence sources:
#   * TIGER's own Pfam annotation of the island genes (island_genes.tsv pfam/pfam_all; every domain), typed with the
#     same panels and vetoes as geNomad's annotation accessions;
#   * archaeal input only (--domain A): the attached-reference replication screen (bin/archaeal_replication.py,
#     --archrep-dir) and the pre-classification replication-arCOG search (--arcog-hits). Ignored for B/M/G.
# Prokka genes are mapped onto geNomad genes by coordinate overlap (>= 50% of the shorter gene), so one protein is
# one gene in every count. TIER_RULES is the single statement of the criteria; docs/mge_tier_criteria.md is
# generated from it (--print-tier-criteria) and decide_tier() implements exactly these sentences.
TIER_CATEGORIES = ("phage_plasmid", "provirus", "integrated_plasmid", "ICE", "IME", "unclassified", "not_screened")
TIER_LABEL = {1: "Tier 1 (strong)", 2: "Tier 2 (moderate)", 3: "Tier 3 (weak)"}
TIER_RULES = [
    ("PP1", "phage_plasmid", 1, "virion module (a major-capsid gene plus a large-terminase or portal gene, distinct "
     "genes) that is complete (a tail gene) or corroborated by >= 1 virus tool, AND a replicon module (a Rep gene plus a "
     "Par gene or another non-conjugative plasmid-hallmark gene, distinct genes), AND geNomad plasmid score >= "
     "chromosome score."),
    ("PP2", "phage_plasmid", 2, "virion module AND either a replicon module without the PP1 support, or a single "
     "replication gene (Rep or non-conjugative plasmid hallmark) with geNomad plasmid score >= chromosome score."),
    ("PV1", "provirus", 1, "complete virion module (tail gene) AND >= 1 virus tool (CheckV viral genes > host genes; "
     "VirSorter2 max_score >= {vms}; geNomad confidently virus or a geNomad provirus region) AND CheckV quality Medium "
     "or better AND element evidence (TIGER empty site or Islander tRNA/tmRNA site)."),
    ("PV2", "provirus", 2, "virion module not meeting PV1 (no tail gene, no tool support, CheckV below Medium or not "
     "determined, or no element evidence)."),
    ("PV3", "provirus", 3, "no virion module; viral signal only: geNomad confidently virus (top score >= {gms}) with "
     ">= {mvh} virus-hallmark gene(s), or >= 2 of the 3 virus tools. Archaeal input: undetected virion genes are weak "
     "evidence (archaeal viruses are poorly represented in the tools' references)."),
    ("ICE1", "ICE", 1, "complete conjugation module: relaxase AND T4CP AND VirB4 AND >= 1 further MPF component "
     "(distinct genes)."),
    ("ICE2", "ICE", 2, ">= 2 distinct MPF components (T4CP counted) with a T4CP or a relaxase, not complete. Archaeal "
     "conjugation is capped here unless complete."),
    ("ICE3", "ICE", 3, ">= 2 distinct MPF components without T4CP or relaxase (possibly a non-conjugative T4SS)."),
    ("IP1", "integrated_plasmid", 1, "replicon module AND geNomad plasmid score > chromosome score AND plasmid "
     "homology (a geNomad plasmid-specific marker gene besides the integrase; archaeal input also a credited "
     "attached-reference replication gene or a plasmid/viral replication arCOG) AND element evidence."),
    ("IP2", "integrated_plasmid", 2, "a replication gene not meeting IP1: a Rep gene (geNomad annotation or TIGER "
     "Pfam on the panels; archaeal input also a credited plasmid-specific attached-reference family or a "
     "plasmid/viral replication arCOG other than casposon PolB), or a non-conjugative geNomad plasmid hallmark with "
     "geNomad plasmid score >= chromosome score (a hallmark without plasmid support is not replication evidence)."),
    ("IP3", "integrated_plasmid", 3, "archaeal input only: the only replication evidence is a credited extra copy of a "
     "paralog-prone family (Orc1/Cdc6 or MCM closer to the plasmid references than to every host copy)."),
    ("IME1", "IME", 1, "relaxase without an MPF module (< 2 MPF components); the relaxase is a CONJScan MOB profile hit."),
    ("IME2", "IME", 2, "as IME1, the relaxase from a verified panel accession (geNomad annotation or TIGER Pfam)."),
    ("IME3", "IME", 3, "as IME1, the relaxase from annotation text only."),
    ("U", "unclassified", "", "screened, no rule above applies. Flag plasmid_score_only when geNomad is confidently "
     "plasmid without a replication gene: score-only evidence never defines a category."),
    ("NS", "not_screened", "", "no geNomad record (not in the screened FASTA or dropped by geNomad): no category or "
     "tier (legacy R0)."),
]
# selection: best (lowest) tier; ties by this order (module evidence before signal-only evidence)
TIER_PRECEDENCE = ["PP1", "PP2", "PV1", "PV2", "ICE1", "ICE2", "ICE3", "IP1", "IP2", "IP3", "IME1", "IME2", "IME3",
                   "PV3"]
TIER_SELECTION = ("Every rule that applies gives a candidate (category, tier); within a category the best tier counts. "
                  "The island gets the candidate with the best (lowest) tier; ties are broken by the order phage_plasmid, "
                  "provirus (virion module), ICE, integrated_plasmid, IME, provirus (signal only). All other candidates "
                  "are listed in mge_secondary_modules (flag multi_module).")
CASPOSON_ARCOGS = frozenset({"arCOG15271"})   # casposon protein-primed PolB: a transposon-like element, not a plasmid
TIER_COLUMNS = ["mge_category", "mge_tier", "mge_tier_label", "mge_tier_rule", "mge_secondary_modules",
                "mge_evidence_lines", "mge_flags", "provirus_state", "element_evidence", "tiger_typing_support",
                "tier_virion_genes", "tier_rep_genes", "tier_par_genes", "tier_conjugation_genes",
                "tiger_pfam_components", "archaeal_searches", "archrep_status", "archrep_credited_genes",
                "archrep_paralog_genes", "arcog_replication_genes"]
TIGER_PFAM_MAP = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "refs", "tiger_pfam",
                              "pfam25_names.tsv")


def tier_rule_text(thr):
    fmt = dict(gms=thr["genomad_min_score"], vms=thr["vs2_min_score"], mvh=int(thr["min_virus_hallmark"]))
    return [(rid, cat, tier, txt.format(**fmt)) for rid, cat, tier, txt in TIER_RULES]


def tier_criteria_markdown(thr=None):
    thr = dict(DEFAULT_THR, **(thr or {}))
    L = ["# MGE categories and evidence tiers", "",
         "Generated by `bin/classify_and_analyze_islands.py --print-tier-criteria` from its rule table (TIER_RULES); "
         "the columns are written to `island_mge_classification.tsv` (and `mge_category`, `mge_tier` to "
         "`island_calls.tsv`). The legacy classification (`mge_class`, `mge_confidence`, `decision_rule`) is unchanged.",
         "", "## Evidence sources", "",
         "- Every input: geNomad gene annotations, marker classes, hallmark flags and scores; CONJScan profiles "
         "(geNomad annotation and the island-protein hmmsearch); CheckV; VirSorter2; TIGER and Islander island calls "
         "(element evidence, typing); TIGER's Pfam annotation of the island genes (island_genes.tsv), typed with the "
         "same panels and negative-control vetoes as the geNomad accessions.",
         "- Archaeal input (`--domain A`) only: the attached-reference replication screen (bin/archaeal_replication.py; "
         "386 archaeal plasmid replication proteins, 16 families; thresholds and family classes from the calibration "
         "in refs/archaeal_replication/screen_config.tsv) and the replication-arCOG search run before classification "
         "(plasmid/viral-tier arCOGs count as replication genes except casposon PolB; core and associated arCOGs are "
         "reported as host-type replication machinery and define nothing). Bacterial input uses neither.",
         "- One protein is one gene: Prokka genes are mapped to geNomad genes by coordinate overlap (>= 50% of the "
         "shorter gene) before counting distinct genes.",
         "- Calibration of the archaeal screen (thresholds, family classes, paralog identity cutoffs, the measured "
         "recall and chromosomal hit rates, and the rule revision after the first run): "
         "docs/archaeal_replication_calibration.md.", "",
         "## Rules", "", "| rule | category | tier | criterion |", "|---|---|---|---|"]
    for rid, cat, tier, txt in tier_rule_text(thr):
        L.append("| %s | %s | %s | %s |" % (rid, cat, tier if tier != "" else "-", txt))
    L += ["", "## Selection", "", TIER_SELECTION, "",
          "## Other columns", "",
          "- `mge_evidence_lines`: the independent evidence lines present (virion, tools, replication, homology, "
          "conjugation, element).",
          "- `provirus_state`: intact (complete virion module and CheckV Medium or better), partial (virion module "
          "otherwise), signal only (PV3); empty for other categories.",
          "- `element_evidence`: TIGER empty site, Islander tRNA/tmRNA site, or inferred by TIGER's island resolution; "
          "the target-site class.",
          "- `tiger_typing_support`: whether TIGER's own typing (phage / ICE) agrees with the category; reported, not "
          "used by the rules.",
          "- `archaeal_searches`, `archrep_*`, `arcog_replication_genes`: the archaeal searches and their island hits "
          "(`not applicable` for bacterial input).",
          "- `mge_flags`: plasmid_score_only, multi_module, plasmid_score_below_chromosome, boundaries_inferred, "
          "archaeal_virus_reference_gap, archaeal_conjugation_reference_gap, annotation_fallback."]
    return "\n".join(L) + "\n"


def load_tiger_pfam_map(path=TIGER_PFAM_MAP):
    """{Pfam name: accession without version} of TIGER's Pfam database (refs/tiger_pfam/pfam25_names.tsv)."""
    if not path or not os.path.isfile(path):
        warn("TIGER Pfam name table %s not found: TIGER's Pfam annotation is not used" % path)
        return {}
    t = mio.read_tsv(path)
    return {n: a.split(".")[0] for n, a in zip(t["name"], t["accession"])}


def load_archrep(path):
    """bin/archaeal_replication.py outputs -> (hits by island_uid, island rows by uid, manifest dict) or None."""
    if not path:
        return None
    d = path if os.path.isdir(path) else os.path.dirname(path)
    files = {k: os.path.join(d, "archrep_%s.tsv" % k) for k in ("hits", "islands", "manifest")}
    miss = [f for f in files.values() if not os.path.isfile(f)]
    if miss:
        raise IngestError("archaeal replication screen output incomplete in %s: missing %s" % (d, miss))
    hits = mio.read_tsv(files["hits"])
    by = {}
    for r in hits.to_dict("records"):
        if r.get("island_uid"):
            by.setdefault(r["island_uid"], []).append(r)
    isl = {r["island_uid"]: r for r in mio.read_tsv(files["islands"]).to_dict("records")}
    man = dict(zip(*[mio.read_tsv(files["manifest"])[c] for c in ("key", "value")]))
    return {"hits": by, "islands": isl, "manifest": man}


def load_arcog_hits(path):
    """replication_arcog_hits.tsv of the pre-classification arCOG search -> {island_uid: [rows]} or None."""
    if not path:
        return None
    if not os.path.isfile(path):
        raise IngestError("replication-arCOG hits table not found: %s" % path)
    by = {}
    for r in mio.read_tsv(path).to_dict("records"):
        by.setdefault(r.get("island_uid", ""), []).append(r)
    return by


def map_prokka_to_genomad(segs, prokka_rows, gcoords):
    """{Prokka gene_id: gene key}; the key is the geNomad gene overlapping >= 50% of the shorter gene (best overlap),
    else 'prokka:<gene_id>'."""
    out = {}
    for g in prokka_rows or []:
        gid = str(g.get("gene_id", ""))
        if not gid:
            continue
        key = "prokka:" + gid
        try:
            iv = local_interval(segs, str(g.get("replicon", "")) or None, int(float(g["gene_start"])),
                                int(float(g["gene_end"])))
        except (TypeError, ValueError, KeyError):
            iv = None
        if iv and gcoords:
            best = max(((overlap_frac(iv, giv), name) for name, giv in gcoords if giv), default=(0.0, ""))
            if best[0] >= 0.5:
                key = best[1]
        out[gid] = key
    return out


def _checkv_ok(q):
    return str(q or "").strip().lower().startswith(("complete", "high", "medium"))


def element_evidence(row):
    sc = str(row.get("source_class", "") or "")
    parts = []
    if sc in ("TIGER", "both"):
        parts.append("TIGER empty site")
    if sc in ("Islander", "both"):
        parts.append("Islander tRNA/tmRNA site")
    if sc == "Inferred":
        parts.append("inferred by TIGER island resolution")
    if not parts:
        parts.append("caller %s" % (sc or "NA"))
    site = str(row.get("site_class", "") or "")
    if site and not _is_na(site):
        parts.append("target %s" % site)
    return "; ".join(parts), sc in ("TIGER", "Islander", "both")


def tier_evidence(row, ctx, thr, tiger_map, archrep=None, arcog=None, mode="geNomad"):
    """Evidence variables of one island for decide_tier(): the legacy gene evidence (ctx['ev'], geNomad genes) plus
    TIGER Pfam genes and, for --domain A, the archaeal screens; every gene counted once (mapped keys)."""
    import copy
    ev = copy.deepcopy(ctx.get("ev") or empty_evidence())
    archaea = str(thr.get("domain", "")).upper() == "A"
    key_of = map_prokka_to_genomad(ctx.get("segs") or [], ctx.get("prokka") or [], ctx.get("gcoords") or [])
    integrase = set(ev["integrase_genes"]) | set(ev["integrase_overlap_genes"])
    rep_src = {k: {"genomad"} for k in ev["rep_genes"]}          # before TIGER Pfam genes are added to the lists
    tiger_comp = []
    for g in ctx.get("prokka") or []:
        gid = str(g.get("gene_id", ""))
        if str(g.get("category", "")).strip().lower() == "integrase" or gid not in key_of:
            continue
        names = [n.strip() for n in re.split(r"[,;]", str(g.get("pfam_all") or g.get("pfam") or "")) if n.strip()]
        accs = sorted({tiger_map[n] for n in names if n in tiger_map})
        if not accs:
            continue
        comps, _veto = type_gene("", ";".join(accs), "")
        key = key_of[gid]
        if "integrase" in comps or key in integrase:
            continue
        for c, why in sorted(comps.items()):
            tiger_comp.append("%s=%s" % (gid, c))
            if c in ("capsid", "terminase_large", "terminase_small", "portal", "tail", "rep", "par", "relaxase"):
                if key not in ev[c + "_genes"]:
                    ev[c + "_genes"].append(key)
                if c == "relaxase":
                    ev["relaxase_kinds"].add("tiger_pfam")
            elif c in MPF_COMPONENTS or c.startswith("MPF:"):
                ev["mpf"].setdefault(c, [])
                if key not in ev["mpf"][c]:
                    ev["mpf"][c].append(key)
    for item in tiger_comp:
        gid, c = item.split("=", 1)
        if c == "rep":
            rep_src.setdefault(key_of[gid], set()).add("tiger_pfam")
    extra_copy, ar_cred, ar_para, arcog_lines, arcog_host = set(), [], [], [], []
    a_status, a_text = "not applicable (bacterial input)", "not applicable (bacterial input)"
    uid = row.get("island_uid", "")
    if archaea:
        a_status = "not run"
        if archrep is not None:
            isl = archrep["islands"].get(uid)
            a_status = isl.get("status", "") if isl else "island not in the screen output"
            for h in archrep["hits"].get(uid, []):
                key = key_of.get(h["gene_id"], "prokka:" + h["gene_id"])
                desc = "%s=%s|%s|%s" % (h["gene_id"], h["cluster"], h["protein_type"], h["outcome"])
                if h.get("family_class") == "paralog_prone":
                    ar_para.append(desc)
                if str(h.get("credited")) == "1":
                    ar_cred.append(desc)
                    if h.get("family_class") == "plasmid_specific":
                        rep_src.setdefault(key, set()).add("archrep:" + h["cluster"])
                    else:
                        extra_copy.add(key)
        if arcog is not None:
            for h in arcog.get(uid, []):
                key = key_of.get(h["gene_id"], "prokka:" + h["gene_id"])
                tier = str(h.get("tier", ""))
                desc = "%s=%s|%s|%s" % (h["gene_id"], h.get("arCOG", h.get("profile_id", "")), tier, h.get("subsystem", ""))
                if tier == "plasmid/viral" and h.get("arCOG", h.get("profile_id")) not in CASPOSON_ARCOGS:
                    rep_src.setdefault(key, set()).add("arcog:" + str(h.get("arCOG", "")))
                    arcog_lines.append(desc)
                else:
                    arcog_host.append(desc)
        parts = []
        if archrep is not None:
            m = archrep["manifest"]
            parts.append("attached-reference replication screen (%s references; E <= %s, ref cov >= %s, target cov >= "
                         "%s; basis %s)" % (m.get("n_references", "?"), m.get("threshold_evalue", "?"),
                                            m.get("threshold_ref_cov", "?"), m.get("threshold_target_cov", "?"),
                                            m.get("basis_threshold:evalue", "?")))
        else:
            parts.append("attached-reference replication screen not run")
        parts.append("replication arCOGs (pre-classification search)" if arcog is not None
                     else "replication-arCOG search not run")
        a_text = "; ".join(parts)
    rep = set(rep_src)
    extra_copy -= rep
    par = set(ev["par_genes"]) - rep
    mph = int(thr["min_plasmid_hallmark"])
    hall = (set(ev["plasmid_hallmark_nonconj_genes"]) - rep - par) if mph >= 1 else set()
    hall_ok = mph >= 1 and len(set(ev["plasmid_hallmark_nonconj_genes"])) >= mph     # as legacy plasmid_module
    mf = module_flags(ev)
    p, c = _f(row.get("genomad_plasmid_score")), _f(row.get("genomad_chromosome_score"))
    p_ge_c = p == p and c == c and p >= c
    tools = _i(row.get("n_corroborations")) if mode == "geNomad" else 0
    top, conf = str(row.get("genomad_argmax", "") or ""), bool(_i(row.get("genomad_confident")))
    mvh = int(thr["min_virus_hallmark"])
    viral_signal = mode == "geNomad" and ((top == "virus" and conf and (mvh <= 0 or _i(row.get("virus_hallmark")) >= mvh))
                                          or tools >= 2)
    elem_txt, elem = element_evidence(row)
    kinds = set(ev["relaxase_kinds"])
    comps = set(c_ for c_ in mf["mpf_components"].split(";") if c_)
    homology = _i(row.get("n_plasmid_markers")) >= 1 or (archaea and any(
        s.startswith(("archrep:", "arcog:")) for v in rep_src.values() for s in v))
    e = {"virion": bool(mf["virion_module"]), "virion_full": bool(mf["virion_full"]), "tools": tools,
         "checkv_ok": _checkv_ok(row.get("checkv_quality")), "element": elem, "viral_signal": bool(viral_signal),
         "rep": bool(rep), "replicon": bool(rep) and bool(par | hall),
         "rep_line": bool(rep) or (hall_ok and p_ge_c), "extra_copy": bool(extra_copy) and archaea,
         "p_ge_c": p_ge_c, "p_gt_c": p == p and c == c and p > c, "homology": bool(homology),
         "relaxase": bool(mf["relaxase"]), "relaxase_kinds": kinds, "t4cp": "T4CP" in comps, "virb4": "VirB4" in comps,
         "n_mpf": mf["n_mpf_components"], "screened": mode != "geNomad" or bool(_i(row.get("has_genomad"))),
         "genomad_plasmid_confident": top == "plasmid" and conf, "archaea": archaea, "mode": mode,
         "boundaries_inferred": str(row.get("source_class", "")) == "Inferred"}
    lines = []
    if e["virion"]:
        lines.append("virion_module_complete" if e["virion_full"] else "virion_module_partial")
    for k, lab in (("cv_viral", "tool_checkv"), ("vs2_viral", "tool_virsorter2"), ("genomad_viral", "tool_genomad_virus")):
        if mode == "geNomad" and _i(row.get(k)):
            lines.append(lab)
    if e["checkv_ok"]:
        lines.append("checkv_medium_or_better")
    if e["viral_signal"] and not e["virion"]:
        lines.append("viral_signal")
    srcs = sorted({s.split(":")[0] for v in rep_src.values() for s in v})
    if rep:
        lines.append("rep_gene(%s)" % ",".join(srcs))
    if par:
        lines.append("par_gene")
    if hall:
        lines.append("plasmid_hallmark")
    if e["replicon"]:
        lines.append("replicon_module")
    if e["extra_copy"]:
        lines.append("archrep_extra_copy")
    if e["p_gt_c"]:
        lines.append("plasmid_score_gt_chromosome")
    elif e["p_ge_c"]:
        lines.append("plasmid_score_ge_chromosome")
    if _i(row.get("n_plasmid_markers")) >= 1:
        lines.append("plasmid_marker_homology")
    if arcog_host:
        lines.append("arcog_host_replication(supporting)")
    if e["relaxase"]:
        lines.append("relaxase(%s)" % ",".join(sorted(kinds)))
    if e["t4cp"]:
        lines.append("t4cp")
    if e["n_mpf"]:
        lines.append("mpf_components=%d" % e["n_mpf"])
    lines.append("element:" + ("TIGER_empty_site" if str(row.get("source_class")) in ("TIGER", "both") else "")
                 + ("+" if str(row.get("source_class")) == "both" else "")
                 + ("Islander_tRNA_site" if str(row.get("source_class")) in ("Islander", "both") else "")
                 + ("inferred" if e["boundaries_inferred"] else "")
                 + ("" if str(row.get("source_class")) in ("TIGER", "Islander", "both", "Inferred") else "none"))
    vir = sorted(set(ev["capsid_genes"]) | set(ev["terminase_large_genes"]) | set(ev["portal_genes"]) | set(ev["tail_genes"]))
    conj = sorted(set(ev["relaxase_genes"]) | {g for v in ev["mpf"].values() for g in v})
    e["display"] = {"mge_evidence_lines": ";".join(lines), "element_evidence": elem_txt,
                    "tier_virion_genes": ";".join(vir), "tier_rep_genes": ";".join(
                        "%s(%s)" % (k, ",".join(sorted(rep_src[k]))) for k in sorted(rep_src)),
                    "tier_par_genes": ";".join(sorted(par)), "tier_conjugation_genes": ";".join(conj),
                    "tiger_pfam_components": ";".join(tiger_comp), "archaeal_searches": a_text,
                    "archrep_status": a_status, "archrep_credited_genes": ";".join(ar_cred),
                    "archrep_paralog_genes": ";".join(ar_para),
                    "arcog_replication_genes": ";".join(arcog_lines + arcog_host)}
    return e


def tier_candidates(e):
    """{category: (tier, rule)} of every rule that applies (best tier per category)."""
    cand = {}

    def put(rule, cat, tier):
        if cat not in cand or tier < cand[cat][0]:
            cand[cat] = (tier, rule)
    if e["virion"]:
        if (e["virion_full"] or e["tools"] >= 1) and e["replicon"] and e["p_ge_c"]:
            put("PP1", "phage_plasmid", 1)
        elif e["replicon"] or (e["rep_line"] and e["p_ge_c"]):
            put("PP2", "phage_plasmid", 2)
        if e["virion_full"] and e["tools"] >= 1 and e["checkv_ok"] and e["element"]:
            put("PV1", "provirus", 1)
        else:
            put("PV2", "provirus", 2)
    elif e["viral_signal"]:
        put("PV3", "provirus", 3)
    if e["n_mpf"] >= 2:
        if e["relaxase"] and e["t4cp"] and e["virb4"] and e["n_mpf"] >= 3:
            put("ICE1", "ICE", 1)
        elif e["t4cp"] or e["relaxase"]:
            put("ICE2", "ICE", 2)
        else:
            put("ICE3", "ICE", 3)
    if e["rep_line"]:
        if e["replicon"] and e["p_gt_c"] and e["homology"] and e["element"]:
            put("IP1", "integrated_plasmid", 1)
        else:
            put("IP2", "integrated_plasmid", 2)
    elif e["extra_copy"]:
        put("IP3", "integrated_plasmid", 3)
    if e["relaxase"] and e["n_mpf"] < 2:
        k = e["relaxase_kinds"]
        if "conjscan" in k:
            put("IME1", "IME", 1)
        elif k & {"accession", "tiger_pfam"}:
            put("IME2", "IME", 2)
        else:
            put("IME3", "IME", 3)
    return cand


def decide_tier(e):
    """(category, tier, rule, secondary [(category, tier, rule)], flags) by TIER_RULES and TIER_SELECTION."""
    flags = []
    if e["mode"] != "geNomad":
        flags.append("annotation_fallback")
    if not e["screened"]:
        return "not_screened", "", "NS", [], flags
    cand = tier_candidates(e)
    if e["boundaries_inferred"]:
        flags.append("boundaries_inferred")
    if not cand:
        if e["genomad_plasmid_confident"]:
            flags.append("plasmid_score_only")
        return "unclassified", "", "U", [], flags
    order = sorted(cand.items(), key=lambda kv: (kv[1][0], TIER_PRECEDENCE.index(kv[1][1])))
    cat, (tier, rule) = order[0]
    sec = [(c, t, r) for c, (t, r) in order[1:]]
    if sec:
        flags.append("multi_module")
    if cat == "integrated_plasmid" and not e["p_ge_c"]:
        flags.append("plasmid_score_below_chromosome")
    if e["archaea"] and cat in ("provirus", "phage_plasmid"):
        flags.append("archaeal_virus_reference_gap")
    if e["archaea"] and cat in ("ICE", "IME"):
        flags.append("archaeal_conjugation_reference_gap")
    return cat, tier, rule, sec, flags


def provirus_state(cat, e):
    if cat not in ("provirus", "phage_plasmid"):
        return ""
    if e["virion"]:
        return "intact (complete virion module, CheckV Medium or better)" if (e["virion_full"] and e["checkv_ok"]) \
            else "partial (virion module incomplete or CheckV below Medium)"
    return "signal only (no virion module)"


def tiger_typing_support(row, cat):
    t = str(row.get("tiger_type", "") or "").strip()
    tl = t.lower()
    if tl in ("", "na", "nan"):
        return "not typed"
    if tl == "other":
        return "TIGER other (no typing)"
    if tl == "reject":
        return "TIGER reject"
    agree = {"phage": ("provirus", "phage_plasmid"), "ice": ("ICE", "IME"),
             "phage_ice": ("provirus", "phage_plasmid", "ICE", "IME")}.get(tl, ())
    return ("agrees (TIGER %s)" if cat in agree else "differs (TIGER %s)") % t


def add_tier_columns(cls, ctx, thr, tiger_map, archrep=None, arcog=None, mode="geNomad"):
    """Append TIER_COLUMNS to the classification table (legacy columns untouched)."""
    cls = cls.copy()
    out = {c: [] for c in TIER_COLUMNS}
    for row in cls.to_dict("records"):
        e = tier_evidence(row, ctx.get(row["island_uid"], {}), thr, tiger_map, archrep, arcog, mode)
        cat, tier, rule, sec, flags = decide_tier(e)
        vals = {"mge_category": cat, "mge_tier": tier, "mge_tier_label": TIER_LABEL.get(tier, {
            "unclassified": "no MGE module", "not_screened": "not screened"}.get(cat, "")),
            "mge_tier_rule": rule, "mge_secondary_modules": ";".join("%s:T%s(%s)" % s for s in sec),
            "mge_flags": ";".join(flags), "provirus_state": provirus_state(cat, e),
            "tiger_typing_support": tiger_typing_support(row, cat)}
        vals.update(e["display"])
        for c in TIER_COLUMNS:
            out[c].append(vals.get(c, ""))
    for c in TIER_COLUMNS:
        cls[c] = out[c]
    return cls


def merge_into_calls(calls_path, cls):
    """--update-calls: add classification columns to island_calls.tsv (atomic rewrite)."""
    add = ["mge_class", "mge_confidence", "decision_rule", "genomad_call", "genomad_confident", "genomad_argmax",
           "plasmid_evidence_score", "plasmid_evidence_tier", "ice_evidence_score", "ice_evidence_tier", "ice_completeness",
           "mge_category", "mge_tier"]
    add = [c for c in add if c in cls.columns]
    calls = mio.read_tsv(calls_path)
    tmp = keys.add_uid(calls)
    hit = cls.set_index("island_uid")
    for c in add:
        calls[c] = [str(hit.at[u, c]) if u in hit.index else "" for u in tmp["island_uid"]]
    mio.write_tsv_atomic(calls, calls_path)
    print("  merged %d classification columns into %s" % (len(add), os.path.basename(calls_path)))


def read_island_seqs(path, legacy=False):
    """{island_uid: sequence}; with ``legacy`` the island_id part of each header is rewritten with
    legacy_island_id() (June-era headers)."""
    seqs, name, buf = {}, None, []

    def key(h):
        if legacy and keys.SEP in h:
            acc, iid = h.split(keys.SEP, 1)
            return acc + keys.SEP + legacy_island_id(iid)
        return h
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = key((line[1:].split() or [""])[0]), []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def export_class_fasta(cls, seqs, outdir):
    sub = os.path.join(outdir, "sequences")
    os.makedirs(sub, exist_ok=True)
    missing = 0
    for klass in CLASS_ORDER:
        rows = cls[cls["mge_class"] == klass]
        if rows.empty:
            continue
        out = []
        for r in rows.to_dict("records"):
            s = seqs.get(r["island_uid"])
            if not s:
                missing += 1
                continue
            out.append(">%s mge_class=%s confidence=%s rule=%s\n%s\n" % (
                r["island_uid"], klass, r["mge_confidence"] or "NA", r["decision_rule"].split()[0],
                "\n".join(s[i:i + 70] for i in range(0, len(s), 70))))
        mio.write_text_atomic("".join(out), os.path.join(sub, "islands_%s.fna" % klass))
        print("  fasta: sequences/islands_%s.fna (%d seqs)" % (klass, len(out)))
    if missing:
        warn("%d classified island(s) have no sequence in --island-sequences" % missing)


OUTPUT_PATTERNS = ["island_mge_classification.tsv", "gene_evidence.tsv", "classification_criteria.md",
                   "classification_parameters.tsv", "mge_class_summary.tsv", "per_genome_class_counts.tsv",
                   "class_vs_tiger_type.tsv", "metadata_join_report.tsv", "analysis_blocks.tsv", "cmp_*.tsv",
                   "cargo_enrichment_by_class.tsv", "plasmid_*.tsv", "ice_*.tsv", "fig_*.png", "fig_*.svg",
                   "mge_category_summary.tsv", "mge_tier_criteria.md",
                   os.path.join("sequences", "islands_*.fna")]


def clean_outdir(outdir):
    """Remove this script's outputs from a previous run so a skipped block cannot leave stale files (contract 6)."""
    n = 0
    for pat in OUTPUT_PATTERNS:
        for f in glob.glob(os.path.join(outdir, pat)):
            os.remove(f)
            n += 1
    if n:
        note("removed %d output file(s) of a previous run from %s" % (n, outdir))


# ===================================================================================== running the tools (legacy path)
def run_tools_here(args, outdir):
    """--genomad-db (+ --island-sequences): rename, run geNomad (and CheckV/VirSorter2 if requested) in
    <outdir>/mge_screen, write map + manifest; a failing requested tool is an error (never 'zero hits')."""
    work = os.path.join(outdir, "mge_screen")
    if os.path.isdir(work):
        shutil.rmtree(work)          # stale tool outputs must not survive (MC-23)
    os.makedirs(work)
    db = args.genomad_db or os.environ.get("GENOMAD_DB", "")
    if not db or not os.path.isdir(db):
        raise IngestError("geNomad database %r not found (--genomad-db or GENOMAD_DB)" % db)
    if shutil.which(args.genomad_bin) is None:
        raise IngestError("geNomad ('%s') not on PATH" % args.genomad_bin)
    ren, mp = os.path.join(work, "island_seqs.renamed.fna"), os.path.join(work, "island_seq_map.tsv")
    rows, n, seen = [], 0, set()
    with open(args.island_sequences) as fi, open(ren, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                n += 1
                nid, hid = "isl%06d" % n, (line[1:].split() or [""])[0]
                try:
                    acc, iid = keys.split_uid(hid)
                    if args.legacy_island_ids:
                        iid = legacy_island_id(iid)
                        hid = keys.island_uid(acc, iid)
                    keys.island_uid(acc, iid)
                except ValueError as e:
                    raise IngestError("%s: FASTA header %r is not an island key <accession>__<island_id> (%s)"
                                      % (args.island_sequences, hid, e))
                if hid in seen:
                    raise IngestError("%s: duplicated FASTA header %r" % (args.island_sequences, hid))
                seen.add(hid)
                rows.append((nid, acc, iid, hid))
                fo.write(">%s\n" % nid)
            else:
                fo.write(line)
    if not n:
        raise status.NotApplicable("no island sequences in %s" % args.island_sequences)
    mio.write_tsv_atomic(pd.DataFrame(rows, columns=["new_id", "accession", "island_id", "island_uid"]), mp)
    man = {"input_fasta": os.path.abspath(args.island_sequences), "input_sha256": sha256_file(args.island_sequences),
           "n_sequences": n, "renamed_sha256": sha256_file(ren), "map_sha256": sha256_file(mp)}
    cmd = [args.genomad_bin, "end-to-end", "--cleanup", "--threads", str(args.threads), ren,
           os.path.join(work, "genomad"), db]
    note("running geNomad: %s" % " ".join(cmd))
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        raise IngestError("geNomad failed (rc=%d):\n%s" % (p.returncode, p.stdout[-2000:]))
    man.update(genomad_status="OK", genomad_calibration="not run (raw aggregated scores)")
    if args.checkv_db:
        out = os.path.join(work, "checkv")
        c = [args.checkv_bin, "end_to_end", ren, out, "-t", str(args.threads), "-d", args.checkv_db]
        p = subprocess.run(c, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode != 0 or not os.path.isfile(os.path.join(out, "quality_summary.tsv")):
            raise IngestError("CheckV failed (rc=%d):\n%s" % (p.returncode, p.stdout[-1200:]))
        args.checkv = os.path.join(out, "quality_summary.tsv")
        man["checkv_status"] = "OK"
    if args.run_virsorter:
        out = os.path.join(work, "vs2")
        c = [args.virsorter_bin, "run", "-w", out, "-i", ren, "-j", str(args.threads), "--min-length", "1500"]
        c += (["--db-dir", args.virsorter_db] if args.virsorter_db else []) + ["all"]
        p = subprocess.run(c, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode != 0 or not os.path.isfile(os.path.join(out, "final-viral-score.tsv")):
            raise IngestError("VirSorter2 failed (rc=%d):\n%s" % (p.returncode, p.stdout[-1200:]))
        args.virsorter = os.path.join(out, "final-viral-score.tsv")
        man["vs2_status"] = "OK"
    mio.write_tsv_atomic(pd.DataFrame(list(man.items()), columns=["key", "value"]),
                         os.path.join(work, "mge_screen_manifest.tsv"))
    return work


def resolve_inputs(args, calls, outdir):
    """Locate and cross-check every MGE tool output. Returns None when geNomad is not configured."""
    if args.genomad_dir:
        root = args.genomad_dir
    elif args.island_sequences and (args.genomad_db or os.environ.get("GENOMAD_DB")):
        root = run_tools_here(args, outdir)
    else:
        return None
    run = locate_genomad_run(root)
    map_path = find_unique(root, "island_seq_map.tsv", "island map", required=False)
    renamed = (find_unique(root, "island_seqs.renamed.fna", "renamed island FASTA", required=False)
               or find_unique(root, "islands.renamed.fna", "renamed island FASTA", required=False))
    manifest = read_manifest(find_unique(root, "mge_screen_manifest.tsv", "MGE screen manifest", required=False))
    genes, scores, psum, vsum, prov = load_genomad_tables(run)
    if map_path:
        map_uid = load_map(map_path, legacy=args.legacy_island_ids)
    else:
        try:
            map_uid = {s: keys.island_uid(*keys.split_uid(s)) for s in scores}
        except ValueError:
            raise IngestError("no island_seq_map.tsv under %s and the geNomad sequence names are not island keys "
                              "(accession__island_id)" % root)
        note("no island map: geNomad sequence names are island keys")
    conj_path = args.conjscan_hits
    if not conj_path and manifest.get("conjscan_status") == "OK" and manifest.get("conjscan_hits"):
        cand = os.path.join(root, manifest["conjscan_hits"])
        if os.path.isfile(cand):
            conj_path = cand
            note("using the CONJscan HMM hits recorded in the screen manifest: %s" % cand)
    notes = check_manifest(manifest, map_path, renamed, args.island_sequences, args.checkv, args.virsorter,
                           conj_path if args.conjscan_hits else "")
    if not manifest:
        warn("no mge_screen_manifest.tsv under %s (screen run by an older run_mge_screen.sh): tool outputs are "
             "checked against the island map and lengths only" % root)
    checkv, vs2 = load_checkv(args.checkv), load_vs2(args.virsorter)
    conj = load_conjscan_hits(conj_path)
    fa_len = fasta_lengths(renamed) if renamed else None
    vs2_len = fasta_vs2_lengths(renamed) if renamed else None
    uid2sid = {u: s for s, u in map_uid.items()}
    uid_len = {}
    for r in calls.to_dict("records"):
        sid = uid2sid.get(r["island_uid"])
        segs = island_segments(r)
        if sid and len(segs) == 1 and num(r.get("length_bp")) == num(r.get("length_bp")):
            uid_len[sid] = int(num(r["length_bp"]))
    checked = check_consistency(list(map_uid), scores, genes, psum, vsum, checkv, vs2, fa_len, uid_len, vs2_len)
    if fa_len:
        bad = [s for s, ln in fa_len.items() if s in uid_len and uid_len[s] != ln]
        if bad:
            warn("%d island(s) have a FASTA length different from island_calls length_bp (e.g. %s)" % (len(bad), bad[0]))
    in_map = set(map_uid.values())
    absent = sorted(set(calls["island_uid"]) - in_map)
    if absent:
        warn("%d island(s) of island_calls are not in the island map and will be 'unclassified' (R0): %s"
             % (len(absent), ", ".join(absent[:5])))
    extra = sorted(in_map - set(calls["island_uid"]))
    if extra:
        note("%d screened island(s) are not among the classified calls (e.g. QC-rejected): %s"
             % (len(extra), ", ".join(extra[:3])))
    for n_ in notes:
        note(n_)
    note("geNomad run %s: %d sequences; length checks %s" % (
        run["prefix"], len(scores), ", ".join("%s %d" % kv for kv in sorted(checked.items())) or "none possible"))
    search = "geNomad CONJscan annotations" + (" + CONJscan HMM search (%d proteins with hits)" % len(conj)
                                               if conj_path else "")
    codes = set(genes["genetic_code"].astype(str)) if "genetic_code" in genes.columns else set()
    return {"gnm": {"genes": genes, "scores": scores, "psum": psum, "vsum": vsum, "prov": prov},
            "map_uid": map_uid, "fa_len": fa_len, "checkv": checkv, "vs2": vs2, "conj": conj, "manifest": manifest,
            "conjugation_search": search, "genetic_codes": codes, "run": run}


# ===================================================================================== main run
def summaries(cls, outdir):
    mio.write_tsv_atomic(cls.groupby(["mge_class", "mge_confidence", "decision_rule"]).size().rename("n").reset_index(),
                         os.path.join(outdir, "mge_class_summary.tsv"))
    ct = pd.crosstab(cls["mge_class"], cls["tiger_type"].replace("", "NA")).reset_index()
    mio.write_tsv_atomic(ct, os.path.join(outdir, "class_vs_tiger_type.tsv"))
    if "mge_category" in cls.columns:
        mio.write_tsv_atomic(cls.groupby(["mge_category", "mge_tier", "mge_tier_rule"]).size().rename("n").reset_index(),
                             os.path.join(outdir, "mge_category_summary.tsv"))


def run(args):
    set_style()
    thr = {"genomad_min_score": args.genomad_min_score, "vs2_min_score": args.vs2_min_score,
           "min_virus_hallmark": args.min_virus_hallmark, "min_plasmid_hallmark": args.min_plasmid_hallmark,
           "min_annotation_coverage": args.min_annotation_coverage, "domain": args.domain}
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    clean_outdir(outdir)
    calls = mio.read_tsv(args.island_calls)
    if "qc_pass" in calls.columns and not args.keep_rejected:
        rej = calls["qc_pass"].str.lower().isin(("0", "false", "no", "fail", "reject", "rejected"))
        if rej.any():
            note("%d QC-rejected island(s) not classified (--keep-rejected to include)" % int(rej.sum()))
        calls = calls[~rej]
    if calls.empty:
        raise status.NotApplicable("no QC-passing islands in %s" % args.island_calls)
    if args.legacy_island_ids:
        calls = apply_legacy_ids(calls.drop(columns=[c for c in ("island_uid",) if c in calls.columns]),
                                 os.path.basename(args.island_calls))
    calls = uid_table(calls, args.island_calls)
    keys.assert_unique(calls["island_uid"], "island_uid in %s" % os.path.basename(args.island_calls))
    genes_df = mio.read_tsv(args.island_genes) if args.island_genes else None
    if genes_df is not None:
        if args.legacy_island_ids:
            genes_df = apply_legacy_ids(genes_df.drop(columns=[c for c in ("island_uid",) if c in genes_df.columns]),
                                        os.path.basename(args.island_genes))
        genes_df = uid_table(genes_df, args.island_genes)
    inp = resolve_inputs(args, calls, outdir)
    if inp is None:
        if not args.annotation_fallback:
            raise IngestError(
                "no geNomad classification available. Provide --genomad-dir DIR (output of run_mge_screen.sh) or "
                "--genomad-db DIR with --island-sequences; --annotation-fallback classifies from annotation text "
                "instead (weaker; all calls provisional)")
        warn("geNomad not configured: using --annotation-fallback (text-based, all calls provisional)")
        inp = {"gnm": None, "map_uid": {}, "fa_len": None, "checkv": {}, "vs2": {}, "conj": {}, "manifest": {},
               "conjugation_search": "annotation text only", "genetic_codes": set()}
    tier_ctx = {}
    cls, gdf, method = build_classification(calls, inp["gnm"], inp["map_uid"], inp["checkv"], inp["vs2"], inp["conj"],
                                            genes_df, thr, fallback=inp["gnm"] is None, fa_len=inp["fa_len"],
                                            conjugation_search=inp["conjugation_search"], collect=tier_ctx)
    cls = add_layer_columns(cls)
    archrep = arcog = None
    if thr["domain"] == "A":
        archrep, arcog = load_archrep(args.archrep_dir), load_arcog_hits(args.arcog_hits)
        if archrep is None:
            warn("--domain A without --archrep-dir: the attached-reference replication screen is not used")
    elif args.archrep_dir or args.arcog_hits:
        warn("--archrep-dir/--arcog-hits ignored for --domain %s: archaeal searches apply to archaeal input only"
             % thr["domain"])
    cls = add_tier_columns(cls, tier_ctx, thr, load_tiger_pfam_map(args.tiger_pfam_map), archrep, arcog,
                           mode="geNomad" if method == "geNomad" else "annotation_fallback")
    mio.write_text_atomic(tier_criteria_markdown(thr), os.path.join(outdir, "mge_tier_criteria.md"))
    score_type = cls["genomad_score_type"].iloc[0] if method == "geNomad" else "not used"
    n_uncl = int((cls["mge_class"] == "unclassified").sum())
    if n_uncl:
        warn("%d island(s) unclassified (R0: no geNomad record); excluded from tests" % n_uncl)
    cpath = os.path.join(outdir, "island_mge_classification.tsv")
    mio.write_tsv_atomic(cls, cpath)
    mio.write_tsv_atomic(gdf, os.path.join(outdir, "gene_evidence.tsv"))
    write_parameters(outdir, thr, {"classification_method": method, "genomad_score_type": score_type,
                                   "conjugation_search": inp["conjugation_search"]})
    back = mio.read_tsv(cpath)
    errs = reproduce_check(back, read_parameters(os.path.join(outdir, "classification_parameters.tsv")))
    if errs:
        raise RuntimeError("recorded evidence does not reproduce %d call(s):\n  " % len(errs) + "\n  ".join(errs[:10]))
    write_criteria_doc(outdir, thr, method, cls, score_type, inp["manifest"], len(cls) - len(errs), inp["genetic_codes"])
    if args.update_calls:
        merge_into_calls(args.island_calls, cls)
    tally = cls["mge_class"].value_counts()
    print("classification method: %s (domain %s; geNomad %s)" % (method, thr["domain"], score_type))
    print("classified %d islands: %s" % (len(cls), ", ".join("%s=%d" % (k, tally[k]) for k in tally.index)))
    summaries(cls, outdir)

    universe, umsg = load_universe(args.genome_table, args.island_summary)
    note(umsg)
    counts = per_genome_counts(cls, universe)
    mio.write_tsv_atomic(counts, os.path.join(outdir, "per_genome_class_counts.tsv"))
    cargo = island_cargo(cls, genes_df)
    blocks, figures = [], not args.no_figures
    design, factors = None, []
    group_cols = [c.strip() for c in (args.group_cols or "").split(",") if c.strip()]

    def block(name, fn, figure=False):
        if figure and not figures:
            blocks.append((name, "SKIPPED", "--no-figures"))
            return None
        try:
            r = fn()
            blocks.append((name, "SKIPPED" if isinstance(r, str) else "OK", r if isinstance(r, str) else ""))
            if isinstance(r, str):
                note("%s skipped: %s" % (name, r))
            return r
        except Exception as e:
            traceback.print_exc()
            blocks.append((name, "FAILED", "%s: %s" % (type(e).__name__, e)))
            return None

    glm_tab = load_tab = None
    if args.metadata and universe is not None:
        meta_path = args.metadata
        hdr = mio.read_tsv(meta_path).columns
        key = "accession" if "accession" in hdr else hdr[0]
        if key != "accession":
            warn("metadata %s has no 'accession' column; using its first column %r as the genome key" % (meta_path, key))
        meta, _rep = mio.load_metadata(meta_path, universe=list(universe["accession"]), key=key,
                                       allow_missing=args.allow_missing_metadata,
                                       report_path=os.path.join(outdir, "metadata_join_report.tsv"))
        if key != "accession":
            meta = meta.rename(columns={key: "accession"})
        design, factors, _dn = prepare_design(counts, universe, meta, group_cols)
        note("group comparisons: %d genome(s) with metadata; factors %s" % (len(design), factors or "none"))
        if factors:
            classes = [c for c in TESTED_CLASSES if counts[c].sum() > 0]

            def comp():
                nonlocal glm_tab, load_tab
                glm_tab = glm_by_group(design, classes, factors)
                mio.write_tsv_atomic(glm_tab, os.path.join(outdir, "cmp_class_by_group.tsv"))
                car = carriage_by_group(design, classes, factors)
                mio.write_tsv_atomic(car, os.path.join(outdir, "cmp_class_carriage_by_group.tsv"))
                load_tab = glm_by_group(design, ["n_islands"], factors, what="response")
                mio.write_tsv_atomic(load_tab, os.path.join(outdir, "cmp_load_by_group.tsv"))
            block("group comparisons (genome level)", comp)
        else:
            blocks.append(("group comparisons (genome level)", "SKIPPED", "no usable grouping factor"))
    else:
        blocks.append(("group comparisons (genome level)", "SKIPPED",
                       "no --metadata" if not args.metadata else "no genome table (" + umsg + ")"))
    fam_of = load_families(args.families, cls, legacy=args.legacy_island_ids) if args.families else None
    enr = None

    def enrich():
        nonlocal enr
        enr = cargo_enrichment(cls, cargo, fam_of, args.permutations, args.seed)
        if not len(enr):
            return "fewer than 2 classes or no categorised cargo"
        mio.write_tsv_atomic(enr, os.path.join(outdir, "cargo_enrichment_by_class.tsv"))
        if fam_of is None:
            warn("cargo enrichment without --families: islands are units and p-values come from permuting classes "
                 "within genomes (homologous copies in different genomes are not collapsed)")
    block("cargo enrichment by class", enrich)
    if args.island_sequences and os.path.isfile(args.island_sequences):
        block("per-class FASTA export", lambda: export_class_fasta(cls, read_island_seqs(args.island_sequences,
                                                                                   legacy=args.legacy_island_ids), outdir))
    else:
        blocks.append(("per-class FASTA export", "SKIPPED", "no --island-sequences"))
    figs = [
        ("fig composition", lambda: plot_class_composition(cls, outdir, method)),
        ("fig geNomad scores", lambda: plot_genomad_scores(cls, outdir, score_type)),
        ("fig decision space", lambda: plot_score_decision_space(cls, outdir, thr, score_type)),
        ("fig class vs TIGER", lambda: plot_class_vs_tiger(cls, outdir, method)),
        ("fig size", lambda: plot_size_by_class(cls, outdir)),
        ("fig size ECDF", lambda: plot_size_ecdf_by_class(cls, outdir)),
        ("fig cargo by class", lambda: plot_cargo_by_class(cls, cargo, outdir)),
        ("fig cargo enrichment", lambda: plot_cargo_enrichment(enr, outdir)),
        ("fig length spectrum", lambda: plot_length_spectrum(cls, outdir)),
        ("fig coding density", lambda: plot_coding_density(cls, outdir)),
        ("fig integration sites", lambda: plot_integration_sites(cls, outdir)),
        ("fig tRNA sites", lambda: plot_site_class_heatmap(cls, outdir)),
        ("fig cargo co-occurrence", lambda: plot_cargo_cooccurrence(cargo, outdir)),
        ("fig load per genome", lambda: plot_load_per_genome(counts, universe, outdir)),
        ("fig replicon context", lambda: plot_replicon_context(cls, mio.read_tsv(args.replicon_summary)
                                                              if args.replicon_summary else None, outdir)),
        ("fig amelioration", lambda: plot_amelioration(cls, outdir)),
        ("fig class per genome", lambda: plot_class_per_genome(cls, outdir)),
    ]
    for name, fn in figs:
        block(name, fn, figure=True)
    if design is not None and factors:
        block("fig group comparisons", lambda: plot_comparative(design, factors, glm_tab, load_tab, outdir), figure=True)
    block("plasmid block", lambda: class_block("plasmid", cls, cargo, design, factors, glm_tab, enr, counts, universe,
                                               outdir, figures))
    block("ICE block", lambda: class_block("ICE", cls, cargo, design, factors, glm_tab, enr, counts, universe,
                                           outdir, figures))
    bt = pd.DataFrame(blocks, columns=["block", "status", "reason"])
    mio.write_tsv_atomic(bt, os.path.join(outdir, "analysis_blocks.tsv"))
    failed = bt[bt["status"] == "FAILED"]
    print("analysis blocks: %s" % ", ".join("%s=%d" % kv for kv in bt["status"].value_counts().items()))
    if len(failed):
        print("ERROR: %d analysis block(s) failed: %s" % (len(failed), "; ".join(failed["block"])), file=sys.stderr)
        return 1
    print("done. classification + figures + summaries in %s" % outdir)
    return 0


# ===================================================================================== self-test + CLI
def selftest():
    errs = check_panel_controls()
    t = dict(DEFAULT_THR)
    base = dict(has_genomad=1, genomad_virus_score=0.05, genomad_plasmid_score=0.05, genomad_chromosome_score=0.9,
                annotation_coverage=0.1)
    cases = [
        (dict(base, virion_module=1, virion_full=1, genomad_virus_score=0.9, genomad_chromosome_score=0.05), "virus"),
        (dict(base, virion_module=1, rep_gene=1, par_gene=1, genomad_virus_score=0.6, genomad_plasmid_score=0.3,
              genomad_chromosome_score=0.1), "phage_plasmid"),
        (dict(base, virion_module=1, rep_gene=0, plasmid_hallmark_nonconj=0, genomad_virus_score=0.9,
              genomad_chromosome_score=0.05), "virus"),
        (dict(base, conj_full=1, t4cp=1), "ICE"), (dict(base, relaxase=1, relaxase_evidence="conjscan"), "IME"),
        (dict(base, rep_gene=1, genomad_plasmid_score=0.9, genomad_chromosome_score=0.05), "plasmid"),
        (dict(base, genomad_plasmid_score=0.9, genomad_chromosome_score=0.05), "plasmid_score_only"),
        (dict(base, plasmid_hallmark_nonconj=1), "other"), (dict(base, has_genomad=0), "unclassified"),
    ]
    for row, want in cases:
        got = decide(row, t)[0]
        if got != want:
            errs.append("decide(%s) = %s, expected %s" % (row, got, want))
    for e in errs:
        print("  FAIL", e)
    print("SELFTEST", "PASS" if not errs else "FAIL (%d)" % len(errs))
    return 0 if not errs else 1


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--island-calls", help="island_calls.tsv from collect_islands.py")
    ap.add_argument("--island-sequences", default="", help="island_sequences.fna (FASTA export; to run geNomad here)")
    ap.add_argument("--genomad-dir", default="", help="run_mge_screen.sh output dir (results/mge) to ingest")
    ap.add_argument("--genomad-db", default="", help="geNomad database dir (or $GENOMAD_DB) to run geNomad here")
    ap.add_argument("--genomad-bin", default="genomad")
    ap.add_argument("--checkv", default="", help="CheckV quality_summary.tsv of the same screen run")
    ap.add_argument("--checkv-db", default="", help="run CheckV here (with --genomad-db)")
    ap.add_argument("--checkv-bin", default="checkv")
    ap.add_argument("--virsorter", default="", help="VirSorter2 final-viral-score.tsv of the same screen run")
    ap.add_argument("--run-virsorter", action="store_true", help="run VirSorter2 here (with --genomad-db)")
    ap.add_argument("--virsorter-db", default="")
    ap.add_argument("--virsorter-bin", default="virsorter")
    ap.add_argument("--conjscan-hits", default="", help="CONJscan hmmsearch --domtblout of the island proteins "
                    "(default: the one recorded in mge_screen_manifest.tsv, if any)")
    ap.add_argument("--island-genes", default="", help="island_genes.tsv (integrase coordinates, cargo categories, "
                    "TIGER Pfam annotation for the tiers)")
    ap.add_argument("--archrep-dir", default="", help="--domain A: output dir of bin/archaeal_replication.py "
                    "(archrep_hits/islands/manifest.tsv); ignored for B/M/G")
    ap.add_argument("--arcog-hits", default="", help="--domain A: replication_arcog_hits.tsv of the replication-arCOG "
                    "search run before classification; ignored for B/M/G")
    ap.add_argument("--tiger-pfam-map", default=TIGER_PFAM_MAP, help="TIGER Pfam name -> accession table "
                    "(default refs/tiger_pfam/pfam25_names.tsv)")
    ap.add_argument("--print-tier-criteria", action="store_true", help="print the tier criteria document and exit")
    ap.add_argument("--island-summary", default="", help="deprecated alias source of the genome table")
    ap.add_argument("--genome-table", default="", help="results/island_summary_per_genome.tsv (genome universe)")
    ap.add_argument("--replicon-summary", default="")
    ap.add_argument("--metadata", default="", help="genome metadata (--compare table) for group comparisons")
    ap.add_argument("--group-cols", default="species,location", help="grouping factors (default species,location)")
    ap.add_argument("--allow-missing-metadata", action="store_true",
                    help="continue (with a warning) when analysed genomes lack metadata")
    ap.add_argument("--families", default="", help="results/families/island_families.tsv (cargo tests on families)")
    ap.add_argument("--legacy-island-ids", action="store_true",
                    help="tables written before collect_islands.py wrote safe island ids (e.g. the June 2026 run): "
                         "rewrite island_id in island_calls, island_genes, island_seq_map and --families with its "
                         "safe_island_id rule ('|' and whitespace runs -> '_', '__' -> '_') before keying; the "
                         "original id is kept in tiger_island_id")
    ap.add_argument("--domain", choices=sorted(DOMAIN_TEXT), default=None,
                    help="input domain A|B|M|G as run_pipeline.sh -t (default A, with a warning)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--genomad-min-score", type=float, default=DEFAULT_THR["genomad_min_score"],
                    help="top geNomad score for a confident geNomad call (default 0.7)")
    ap.add_argument("--vs2-min-score", type=float, default=DEFAULT_THR["vs2_min_score"])
    ap.add_argument("--min-virus-hallmark", type=int, default=DEFAULT_THR["min_virus_hallmark"],
                    help="virus-hallmark genes required by rule R4 (0 = not required)")
    ap.add_argument("--min-plasmid-hallmark", type=int, default=DEFAULT_THR["min_plasmid_hallmark"],
                    help="non-conjugation plasmid-hallmark genes forming a replication module (0 = hallmarks not used)")
    ap.add_argument("--min-annotation-coverage", type=float, default=DEFAULT_THR["min_annotation_coverage"],
                    help="annotated-gene fraction needed for a strong 'other' call (default 0.5)")
    ap.add_argument("--permutations", type=int, default=9999, help="within-genome permutations (cargo tests)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--amelioration-dgc", type=float, default=None, help="deprecated; ignored")
    ap.add_argument("--annotation-fallback", action="store_true",
                    help="classify from annotation text + TIGER typing when geNomad is unavailable (provisional)")
    ap.add_argument("--outdir", default="island_mge_analysis")
    ap.add_argument("--keep-rejected", action="store_true")
    ap.add_argument("--update-calls", action="store_true", help="merge class columns into --island-calls")
    ap.add_argument("--no-figures", action="store_true", help="tables only (no PNG/SVG figures)")
    ap.add_argument("--selftest", action="store_true")
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if args.print_tier_criteria:
        sys.stdout.write(tier_criteria_markdown())
        return 0
    if not args.island_calls:
        ap.error("--island-calls is required (or use --selftest)")
    if not 0 < args.genomad_min_score <= 1:
        ap.error("--genomad-min-score must be in (0, 1]")
    if not 0 <= args.vs2_min_score <= 1:
        ap.error("--vs2-min-score must be in [0, 1]")
    if args.min_virus_hallmark < 0 or args.min_plasmid_hallmark < 0:
        ap.error("--min-virus-hallmark / --min-plasmid-hallmark must be >= 0 (0 disables the hallmark criterion)")
    if not 0 <= args.min_annotation_coverage <= 1:
        ap.error("--min-annotation-coverage must be in [0, 1]")
    if args.permutations < 99:
        ap.error("--permutations must be >= 99")
    if args.domain is None:
        warn("--domain not given; assuming A (archaea). run_pipeline.sh passes --domain from -t")
        args.domain = "A"
    if args.amelioration_dgc is not None:
        warn("--amelioration-dgc is deprecated and ignored (GC offset is not MGE-class evidence)")
    if args.min_plasmid_hallmark == 0:
        warn("--min-plasmid-hallmark 0: geNomad plasmid hallmarks are not used; plasmid modules need a Rep gene")
    try:
        return run(args)
    except IngestError as e:
        print("ERROR: %s" % e, file=sys.stderr, flush=True)
        return status.EXIT_ERROR


if __name__ == "__main__":
    status.run_main(main)
