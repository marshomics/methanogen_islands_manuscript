#!/usr/bin/env python3
"""
collect_islands.py
==================

Aggregate TIGER/Islander per-genome output into QC-filtered tables, the genome table and the island
multi-FASTA. The genome universe is the input list (``--genome-list``, the pipeline's logs/genomes.list),
never the set of subdirectories found on disk (CC-14). For every listed genome it reads

    <outbase>/<gid>/status.tsv        done marker written by run_one_genome.sh (contract 2.1)
    <outbase>/<gid>/run.log           fallback completion record for runs made before status.tsv existed
    <outbase>/<gid>/reference_db.tsv  reference DB the genome was called against (CC-24): db_source, db_level,
                                      db_taxon and n_ref_genomes become the ref_db_source, ref_db_level,
                                      ref_db_taxon and ref_n_genomes columns of island_calls.tsv and the genome table
                                      ('NA' when absent), so calls from distant or sparse references can be flagged
    <outbase>/<gid>/islesFinal.gff    merged + typed island calls (header-only for zero-island genomes)
    <outbase>/<gid>/genome.gff        tater gene annotation -> island cargo
    <outbase>/<gid>/genome.stats      TIGER per-replicon statistics
    <outbase>/<gid>/genome.fa         staged assembly: lengths, GC, N50, island sequences

Genome status (column ``status``, contract 2.2): ``ok`` (completed, >= 1 QC-passing island), ``no_islands``
(completed, zero QC-passing islands), ``failed`` (a tool exited non-zero or a required output is missing),
``not_run`` (no completion record). ``status_source`` says what the call rests on: ``marker``
(status.tsv), ``run.log`` (the '=== <gid> done ... (rc islander=.. tiger=.. resolve=.. typing=..)' line of
older runs, plus islesFinal.gff and the 'no islands from either caller' note) or ``none``. A genome is never
called ``no_islands`` without such a completion record.

QC filter: islands with ``typeok == Reject`` are dropped unless --include-rejects (they are always counted
in n_rejected; they never enter n_islands, island bp or per-replicon tallies).

Identifiers (contract 1): every per-island table carries ``accession``, ``island_id`` and
``island_uid = accession__island_id``; island FASTA headers are the island_uid. TIGER writes ``|`` into
island IDs (e.g. NoNick.56.HYP|DUF11), which BLAST parses and mi_common.keys rejects, so ``island_id`` is
TIGER's ID with ``|`` replaced by ``_`` -- TIGER's own convention (its idok attribute) -- and the original
is kept in ``tiger_island_id``.

Outputs
-------
  --out-table      one row per island: all interpretable islesFinal fields plus a cargo summary
                   (n_features, n_genes, n_cds, n_rna_genes, n_trna_genes, n_rrna_genes, n_integrase,
                   n_transposase, n_hypothetical, functional_tags). Column 8 of islesFinal.gff is
                   ``supp_pct_of_genome_max`` = 100*supp/(largest supp among the genome's own calls), so the
                   best island of every genome is 100 by construction (CC-11); use raw ``supp`` for QC.
  --out-summary    the genome table: one row per listed genome (contract 2.2), with status, status_source,
                   status_reason, tool exit codes, tiger_mode, n_contigs, n50_bp and island counts.
                   islands_per_Mb is descriptive only.
  --out-genes      one row per (island, feature): cargo from genome.gff features whose midpoint lies inside
                   the island; products are URL-unescaped; ``category`` with its ``category_evidence``.
  --out-replicons  one row per replicon of every analysed genome (also zero-island genomes): length, GC,
                   replicon type (from --assembly-info when given, else TIGER's), island count and bp.
  --out-missing    genome ids to (re)submit: status failed or not_run.
  --fasta FILE     island nucleotide sequences (header = island_uid), extracted from genome.fa via the
                   ``coord`` field (cross/circle segments and strand handled; full IUPAC complement).

Cargo categories (``category``; island-level ``functional_tags``) come from, in this order: TIGER's own
annot= labels (integrase, integron-integrase, transposase, recombinase), curated Pfam families of the Pfam
release TIGER uses (all pfam1..pfamN domains of the protein), then whole-word product rules
(mi_common.match). Codes: RM, TA, CAS, CONJ, MOB, REP, PAR (labels in CATEGORY_LABELS); a REP/PAR tag is a
gene-family call, not by itself evidence of a plasmid.

Options --no-genes (skip genome.gff), --no-stats (skip genome.stats/per-replicon rows), --with-seqs
(attL/attB/attR columns), --assembly-info (per-contig accession, contig, circular Y/N[, replicon_type]).
Exit codes follow contract section 6 (0 ok, 1 error, 2 usage).
"""

import argparse
import csv
import glob
import gzip
import io
import os
import re
import sys
import urllib.parse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import io as mio  # noqa: E402
from mi_common import keys, match  # noqa: E402
from mi_common import status as mstatus  # noqa: E402

# one-letter target codes of resolve3.pl's %aalookup (TIGER): the 20 amino acids plus J (Ile2), O (Pyl),
# U (SeC), Z (tmRNA), B (iMet/fMet), X (Sup) and '?' (Undet)  (CC-16)
AA1 = set("ARNDCQEGHILKMFPSTWYVBJZUXO?")
# full IUPAC complement (R<->Y, K<->M, B<->V, D<->H; S, W, N self-complementary)  (CC-16)
_RC = str.maketrans("ACGTURYKMSWBDHVNacgturykmswbdhvn", "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn")
_SEG = re.compile(r"^(.+)/(\d+)-(\d+)$")
_CTRL = re.compile(r"[\x00-\x1f\x7f]+")

# --------------------------------------------------------------------------- cargo categories (CC-12)
# Category codes are short identifiers that contain none of the keywords downstream scripts scan for
# (e.g. 'partition', 'para', 'crispr', 'antitoxin', 'restriction-modification'), so a tag can never be
# re-read as evidence by a keyword panel. Human-readable labels are in CATEGORY_LABELS.
CATEGORY_LABELS = {
    "integrase": "integrase (TIGER Y-Int/S-Int/S-Core call)",
    "integron-integrase": "integron integrase (TIGER call)",
    "transposase": "transposase / IS element protein",
    "recombinase": "site-specific recombinase (not called an integrase by TIGER)",
    "RM": "restriction-modification component",
    "TA": "toxin-antitoxin component",
    "CAS": "CRISPR-associated protein",
    "CONJ": "conjugation machinery (T4SS / coupling protein)",
    "MOB": "relaxase / mobilisation protein",
    "REP": "replication initiator (plasmid / phage type)",
    "PAR": "ParA/ParB-family partition protein (chromosomal or plasmid)",
    "hypothetical": "hypothetical protein without category evidence",
    "other": "other annotated feature",
}
CATEGORY_ORDER = ["integrase", "transposase", "recombinase", "RM", "TA", "CAS", "CONJ", "MOB", "REP", "PAR"]

# Pfam families by NAME as written by TIGER's tater.pl into genome.gff (pfam1..pfamN), with the accession
# of the Pfam release TIGER uses (TIGER/db/Pfam-A.hmm: 12,273 families, file dated 2011-03-30, i.e.
# Pfam 25.0). Names were resolved against that file before being listed here (see
# tests/aggregation/test_cargo_categories.py::test_pfam_panel_matches_tiger_release and
# tests/aggregation/evidence/pfam25_panel_check.tsv). Deliberately NOT listed (generic or not specific):
# ResIII (SF2 helicase domain; DinG/RecD here), Methyltransf_* / SpoU_methylase / UPF0020 (SAM MTases),
# Fic (AMPylators), PIN_2, CbiA (CobQ/MinD/ParA nucleotide-binding), MutH, DnaA/DnaB/Rep_fac (chromosomal),
# Cas1p / CAS_CSE1 / RAMP (not CRISPR despite the name), DUF families other than DUF772/DUF3701.
PFAM_PANEL = {
    "integrase": {"Phage_integ_N": "PF09003", "Integrase_DNA": "PF02920", "Integrase_1": "PF12835",
                  "Integrase_l_N": "PF12834", "DUF3701": "PF12482"},
    "recombinase": {"Phage_integrase": "PF00589", "Phage_integr_N": "PF02899", "Recombinase": "PF07508",
                    "Resolvase": "PF00239", "HTH_7": "PF02796", "SpecificRecomb": "PF10136",
                    "Flp_C": "PF05202", "Flp_N": "PF03930"},
    "transposase": {"DDE_2": "PF02914", "DDE_Tnp_1": "PF01609", "DDE_Tnp_2": "PF04693",
                    "DDE_Tnp_IS1595": "PF12762", "DDE_Tnp_IS1": "PF03400", "DDE_Tnp_IS66": "PF03050",
                    "DDE_Tnp_ISAZ013": "PF07592", "DDE_Tnp_ISL3": "PF01610", "DDE_Tnp_Tn3": "PF01526",
                    "DEDD_Tnp_IS110": "PF01548", "Dimer_Tnp_Tn5": "PF02281", "DUF772": "PF05598",
                    "HTH_OrfB_IS605": "PF12323", "HTH_Tnp_1": "PF01527", "HTH_Tnp_IS1": "PF12759",
                    "HTH_Tnp_IS630": "PF01710", "HTH_Tnp_IS66": "PF13005", "HTH_Tnp_Tc3_1": "PF11427",
                    "HTH_Tnp_Tc3_2": "PF01498", "HTH_Tnp_Tc5": "PF03221", "DBD_Tnp_Hermes": "PF10683",
                    "DBD_Tnp_Mut": "PF03108", "IstB_IS21": "PF01695", "IstB_IS21_ATP": "PF08483",
                    "LZ_Tnp_IS66": "PF13007", "MULE": "PF10551", "Mu-transpos_C": "PF09299",
                    "Nterm_IS4": "PF13006", "OrfB_IS605": "PF01385", "OrfB_Zn_ribbon": "PF07282",
                    "PDDEXK_2": "PF12784", "TnpB_IS66": "PF05717", "Tnp_P_element": "PF12017",
                    "Tnp_P_element_C": "PF12596", "Transposase_1": "PF01359", "Transposase_20": "PF02371",
                    "Transposase_21": "PF02992", "Transposase_23": "PF03017", "Transposase_24": "PF03004",
                    "Transposase_30": "PF04740", "Transposase_31": "PF04754", "Transposase_mut": "PF00872",
                    "Transp_Tc5_C": "PF04236", "Y1_Tnp": "PF01797", "Y2_Tnp": "PF04986",
                    "Zn_Tnp_IS1595": "PF12760", "Zn_Tnp_IS1": "PF03811", "rve": "PF00665"},
    "RM": {"HSDR_N": "PF04313", "EcoR124_C": "PF12008", "Methylase_S": "PF01420", "HsdM_N": "PF12161",
           "N6_Mtase": "PF02384", "N6_N4_Mtase": "PF01555", "DNA_methylase": "PF00145",
           "MethyltransfD12": "PF02086", "Eco57I": "PF07669", "TypeIII_RM_meth": "PF12564",
           "Mrr_cat": "PF04471", "McrBC": "PF10117", "BamHI": "PF02923", "BpuJI_N": "PF11564",
           "Bse634I": "PF07832", "BsuBI_PstI_RE": "PF06616", "DpnII": "PF04556", "EcoRII-N": "PF09217",
           "EcoRI": "PF02963", "Endonuc-BglII": "PF09195", "Endonuc-BsobI": "PF09194",
           "Endonuc-EcoRV": "PF09233", "Endonuc-FokI_C": "PF09254", "Endonuc-HincII": "PF09226",
           "Endonuc-MspI": "PF09208", "Endonuc-PvuII": "PF09225", "FokI_C": "PF02980", "FokI_N": "PF02981",
           "NaeI": "PF09126", "NgoMIV_restric": "PF09015", "NotI": "PF12183", "RE_AccI": "PF09545",
           "RE_Alw26IDE": "PF09665", "RE_AlwI": "PF09491", "RE_ApaLI": "PF09499", "RE_Bpu10I": "PF09549",
           "RE_Bsp6I": "PF09504", "RE_BstXI": "PF09552", "RE_CfrBI": "PF09516", "RE_Eco29kI": "PF09517",
           "RE_Eco47II": "PF09553", "RE_HaeIII": "PF09556", "RE_HaeII": "PF09554", "RE_HindIII": "PF09518",
           "RE_HindVP": "PF09519", "RE_HpaII": "PF09561", "RE_LlaJI": "PF09563", "RE_LlaMI": "PF09562",
           "RE_MamI": "PF09567", "RE_MjaII": "PF09520", "RE_MjaI": "PF09568", "RE_NgoBV": "PF09564",
           "RE_NgoFVII": "PF09565", "RE_NgoPII": "PF09521", "RE_R_Pab1": "PF09522", "RE_SacI": "PF09566",
           "RE_ScaI": "PF09569", "RE_SinI": "PF09570", "RE_TaqI": "PF09573", "RE_XamI": "PF09572",
           "RE_XcyI": "PF09571", "RestrictionMunI": "PF11407", "RestrictionSfiI": "PF11487",
           "R-HINP1I": "PF11463", "TaqI_C": "PF12950", "Tsp45I": "PF06300", "XhoI": "PF04555"},
    "TA": {"PIN": "PF01850", "PemK": "PF02452", "Plasmid_stabil": "PF05016", "Plasmid_Txe": "PF06769",
           "CcdB": "PF01845", "Zeta_toxin": "PF06414", "Toxin_YhaV": "PF11663", "plasmid_Toxin": "PF12703",
           "PhdYeFM": "PF02604", "RelB": "PF04221", "RelB_N": "PF12910", "ParD": "PF09386",
           "CcdA": "PF07362", "HicB": "PF05534", "Epsilon_antitox": "PF08998", "Unstab_antitox": "PF09720",
           "YcfA": "PF07927", "Gp49": "PF05973"},  # YcfA = HicA toxin family, Gp49 (DUF891) = HigB-like toxin
    "CAS": {"Cas6": "PF09559", "Cas_APE2256": "PF09651", "Cas_Cas02710": "PF09670", "Cas_Cas1": "PF01867",
            "Cas_Cas2CT1978": "PF09707", "Cas_Cas4": "PF01930", "Cas_Cas5d": "PF09704", "Cas_Cas6": "PF01881",
            "Cas_Cmr3": "PF09700", "Cas_Cmr5": "PF09701", "Cas_Csa4": "PF09703", "Cas_Csa5": "PF09702",
            "Cas_Csd1": "PF09709", "Cas_Csm6": "PF09659", "Cas_Csn2": "PF09711", "Cas_csx3": "PF09620",
            "Cas_Csx8": "PF09657", "Cas_Csx9": "PF09658", "Cas_Csy1": "PF09611", "Cas_Csy2": "PF09614",
            "Cas_Csy3": "PF09615", "Cas_Csy4": "PF09618", "Cas_CT1975": "PF09344", "Cas_CXXC_CXXC": "PF09706",
            "Cas_DxTHG": "PF09455", "Cas_GSU0053": "PF09617", "Cas_GSU0054": "PF09609", "Cas_NE0113": "PF09623",
            "Cas_TM1802": "PF09484", "Cas_VVA1548": "PF09652", "CRISPR_assoc": "PF08798",
            "CRISPR_Cas2": "PF09827", "CRISPR_Cse1": "PF09481", "CRISPR_Cse2": "PF09485", "DevR": "PF01905",
            "DUF3692": "PF12469", "RAMPs": "PF03787"},
    "CONJ": {"CagE_TrbE_VirB": "PF03135", "CagX": "PF03524", "T4SS-DNA_transf": "PF02534", "T4SS": "PF07996",
             "TraD": "PF06412", "TraG-D_C": "PF12696", "TraG_N": "PF07916", "TraH": "PF06122", "TraO": "PF10626",
             "TraQ": "PF09679", "TraS": "PF10624", "TraV": "PF09676", "TrbC_Ftype": "PF09673", "TrbC": "PF04956",
             "TrbE": "PF11100", "TrbH": "PF07283", "TrbI_Ftype": "PF09677", "TrbI": "PF03743", "TrbL": "PF04610",
             "TrwB_AAD_bind": "PF10412", "VirB3": "PF05101", "VirB8": "PF04335", "PilI": "PF10623",
             "CtnDOT_TraJ": "PF07863", "TpcC": "PF12642"},
    "MOB": {"Relaxase": "PF03432", "TrwC": "PF08751", "MobC": "PF05713"},
    "REP": {"Rep_1": "PF01446", "Rep_2": "PF01719", "Rep_3": "PF01051", "RepA_C": "PF04796", "RepA_N": "PF06970",
            "Replicase": "PF03090", "RepL": "PF05732", "Rep_N": "PF08724", "Rep_trans": "PF02486",
            "IncFII_repA": "PF02387", "L_lactis_RepB_C": "PF06430", "KfrA_N": "PF11740", "RPA": "PF10134",
            "Phage_rep_O": "PF04492", "Phage_rep_org_N": "PF09681", "Rep_Org_C": "PF06926"},
    "PAR": {"ParA": "PF10609", "ParBc": "PF02195", "ParBc_2": "PF08857", "ParB": "PF08775",
            "Plasmid_parti": "PF01672", "RepB": "PF07506", "StbA": "PF06406", "KorB": "PF08535",
            "KorB_C": "PF06613"},
}
# Antitoxin-like families that are also ordinary transcription regulators (AbrB/MazE fold): tagged TA only
# when the neighbouring CDS of the same island (same strand, <= TA_PAIR_MAX_GAP bp apart) is a TA toxin.
# In the June run 8 of 19 SpoVT_AbrB genes overlap a PIN (VapC) gene by 4 bp on the same strand.
TA_CONDITIONAL = {"SpoVT_AbrB": "PF04014"}
TA_TOXIN_FAMILIES = {"PIN", "PemK", "Plasmid_stabil", "Plasmid_Txe", "CcdB", "Zeta_toxin", "Toxin_YhaV",
                     "plasmid_Toxin", "YcfA", "Gp49"}
TA_PAIR_MAX_GAP = 150

# Word-boundary product rules (mi_common.match: a term never matches inside a longer word, so 'repa'-style
# false positives such as 'DNA repair' cannot occur). Used only when TIGER's annot= and the Pfam domains
# give no category.
TEXT_PANEL_SPEC = {
    "integrase": {"terms": ["integrase"]},
    "transposase": {"terms": ["transposase", "insertion element", "insertion sequence", "IS element"]},
    "recombinase": {"terms": ["recombinase", "resolvase", "site-specific recombinase", "DNA invertase",
                              "tyrosine recombinase", "serine recombinase", "XerA", "XerB", "XerC", "XerD"],
                    "exclude": ["Holliday junction", "RecA", "RadA", "RadB", "recombinase A", "UvsX", "Rad51",
                                "DMC1"]},
    "RM": {"terms": ["restriction endonuclease", "restriction enzyme", "restriction-modification",
                     "restriction modification", "restriction system", "modification methylase",
                     "modification methyltransferase", "DNA methylase", "DNA methyltransferase",
                     "DNA adenine methylase", "DNA adenine methyltransferase", "DNA cytosine methylase",
                     "DNA cytosine methyltransferase", "HsdR", "HsdM", "HsdS", "McrB", "McrC", "Mrr"],
           "exclude": ["antirestriction", "anti-restriction", "tRNA", "rRNA"]},
    "TA": {"terms": ["toxin-antitoxin", "antitoxin", "addiction module", "VapC", "VapB", "MazF", "MazE", "RelE",
                     "RelB", "HigB", "HigA", "HicA", "HicB", "YoeB", "YefM", "CcdA", "CcdB", "PemK",
                     "ParE toxin", "type II toxin"],
           "exclude": ["topoisomerase"]},
    "CAS": {"terms": ["CRISPR-associated", "CRISPR associated"] +
                     ["Cas%d" % i for i in range(1, 14)] +
                     ["Csm%d" % i for i in range(1, 7)] + ["Cmr%d" % i for i in range(1, 7)] +
                     ["Csa%d" % i for i in range(1, 6)] + ["Csy%d" % i for i in range(1, 5)] +
                     ["Cse1", "Cse2", "Csn1", "Csn2", "Cst1", "Cst2", "Csh1", "Csh2", "Csx1", "Csx3", "Csd1",
                      "Csd2", "Csf1", "Csf2", "Csf3", "Csf4"]},
    "CONJ": {"terms": ["conjugal transfer", "conjugative transfer", "conjugation protein", "type IV secretion",
                       "type IV secretory", "T4SS", "VirB4", "VirB6", "VirB8", "VirB9", "VirB10", "VirB11",
                       "VirD4", "TraG", "TrbE", "TrbL"],
             "exclude": ["conjugated bile", "bile salt", "bile acid"]},
    "MOB": {"terms": ["relaxase", "mobilization protein", "mobilisation protein", "mobilization nuclease",
                      "plasmid mobilization"],
            "exclude": ["molybdenum", "molybdopterin"]},
    "REP": {"terms": ["replication initiator protein", "replication initiation protein", "plasmid replication",
                      "rolling circle replication", "RepA"],
            "exclude": ["chromosomal replication initiator", "DnaA", "Orc1", "Cdc6", "replication factor",
                        "replication protein A"]},
    "PAR": {"terms": ["partition protein", "partitioning protein", "plasmid partition", "plasmid partitioning",
                      "plasmid segregation", "ParA", "ParB", "ParM", "StbA", "SopA", "SopB", "KorB", "Spo0J",
                      "Soj"],
            "exclude": ["Smc", "MukB", "MukE", "MukF", "ScpA", "ScpB", "segregation and condensation"]},
}

TEXT_PANEL = match.Panel(TEXT_PANEL_SPEC)
_PFAM_INDEX = {name: (cat, acc) for cat, fams in PFAM_PANEL.items() for name, acc in fams.items()}
_ACC_INDEX = {acc: (cat, name) for cat, fams in PFAM_PANEL.items() for name, acc in fams.items()}
_TOXIN_TEXT = match.term_regex(["VapC", "MazF", "RelE", "HigB", "HicA", "YoeB", "YafQ", "CcdB", "PemK",
                                "ParE toxin", "type II toxin"])

# ------------------------------------------------------------------------------- small parsers
def acc_re(s):
    m = re.search(r"GC[AF]_\d+\.\d+", s or "")
    return m.group(0) if m else ""


def genome_accession(gid):
    """Accession written to every table: the GCA_/GCF_ accession inside the genome id, else the id."""
    return acc_re(gid) or gid


def unescape(v):
    """GFF3 percent-decoding (e.g. '%2C' -> ','); control characters become spaces (CC-12)."""
    return _CTRL.sub(" ", urllib.parse.unquote(v or "")).strip()


def parse_attrs(col9):
    d = {}
    for kv in (col9 or "").split(";"):
        if "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        d[k.strip()] = unescape(v)
    return d


def type_class(typeok):
    t = (typeok or "").strip()
    tl = t.lower()
    if tl == "reject":
        return "Reject"
    if tl == "phageice":
        return "phage_ICE"
    if tl.startswith("phage"):
        return "phage"
    if tl.startswith("ice"):
        return "ICE"
    if tl == "other":
        return "other"
    return t or "NA"


def source_class(src):
    s = src or ""
    if "," in s:
        return "both"
    if "Islander" in s:
        return "Islander"
    if "TIGER" in s:
        return "TIGER"
    return s or "NA"


def safe_island_id(tiger_id):
    """island_id written to the tables: TIGER's ID with '|' (parsed by BLAST, rejected by
    mi_common.keys) replaced by '_' as in TIGER's own idok attribute; whitespace runs become '_' and
    '__' (the island_uid separator) collapses to '_'."""
    s = (tiger_id or "").strip().replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    return re.sub(r"_{2,}", "_", s)


def split_tiger_id(tiger_id, idok="", gnmok=""):
    """Split '<nickname>.<kb>.<target>' into (nickname, kb, target).

    The nickname is located with TIGER's gnmok attribute, else with the idok suffix (ID with '|'->'_' equals
    gnmok + '.' + idok), and only then by the first all-digit token after the first token, so an all-digit
    or dotted nickname cannot be mistaken for the length field.
    """
    s = (tiger_id or "").strip()
    nick = None
    if gnmok and s.startswith(gnmok + "."):
        nick = gnmok
    elif idok and len(s) > len(idok) + 1 and s.replace("|", "_").endswith("." + idok):
        nick = s[:len(s) - len(idok) - 1]
    if nick is not None:
        kb, _, target = s[len(nick) + 1:].partition(".")
        if kb.isdigit():
            return nick, kb, target
    toks = s.split(".")
    for i in list(range(1, len(toks) - 1)) + [0]:
        if i < len(toks) - 1 and toks[i].isdigit():
            return ".".join(toks[:i]), toks[i], ".".join(toks[i + 1:])
    return s, "", ""


def parse_site(island_id, idok="", gnmok=""):
    return split_tiger_id(island_id, idok, gnmok)[2]


def _is_trna_code(part):
    core = part[:-1] if len(part) > 1 and part.endswith("q") else part
    return 1 <= len(core) <= 2 and all(ch in AA1 for ch in core.upper())


def site_class(site):
    """'tRNA/tmRNA' when every comma-separated target (resolve3 joins multi-target contexts with ',') is a
    TIGER tRNA/tmRNA code (incl. O = Pyl and ? = undetermined), 'protein/other' when none is, 'mixed' when
    both occur, 'NA' without a target (CC-16)."""
    parts = [p.strip() for p in (site or "").split(",") if p.strip()]
    if not parts:
        return "NA"
    flags = [_is_trna_code(p) for p in parts]
    if all(flags):
        return "tRNA/tmRNA"
    if not any(flags):
        return "protein/other"
    return "mixed"


def int_type(ints):
    out = []
    s = ints or ""
    if "Y-Int" in s:
        out.append("Y")
    if "S-Int" in s or "S-Core" in s:
        out.append("S")
    return "/".join(out)


def _open_text(path):
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")


def read_fasta(path):
    """{id: sequence}; ids are the first word of the header; a duplicated id is an error."""
    seqs, name, buf = {}, None, []
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                words = line[1:].split()
                name = words[0] if words else ""
                if name in seqs:
                    raise ValueError("%s: duplicated sequence id %r" % (path, name))
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def fasta_lengths(path):
    lens, cur = [], None
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    lens.append(cur)
                cur = 0
            elif cur is not None:
                cur += len(line.strip())
    if cur is not None:
        lens.append(cur)
    return lens


def n50(lengths):
    lens = sorted((int(x) for x in lengths if x), reverse=True)
    total, acc = sum(lens), 0
    for x in lens:
        acc += x
        if 2 * acc >= total:
            return x
    return ""


def revcomp(s):
    return s.translate(_RC)[::-1]


def gc_pct(seq):
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    n = gc + seq.count("A") + seq.count("T")
    return round(100.0 * gc / n, 2) if n else ""


def read_genome_gff(path):
    """replicon -> list of features {id, type, L, R, mid, strand, product, pfam, pfams, cog, annot}.

    ``pfams`` holds every domain TIGER's tater.pl recorded for the protein (pfam1..pfamN, in order);
    ``pfam`` is pfam1 as before. Products are URL-unescaped.
    """
    by_rep = {}
    with open(path, errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            try:
                L, R = int(f[3]), int(f[4])
            except ValueError:
                continue
            a = parse_attrs(f[8])
            pk = sorted((k for k in a if re.fullmatch(r"pfam\d+", k)), key=lambda k: int(k[4:]))
            pfams = [a[k] for k in pk if a[k]]
            if not pfams and a.get("pfam"):
                pfams = [p for p in re.split(r"[,\s]+", a["pfam"]) if p]
            by_rep.setdefault(f[0], []).append({
                "id": a.get("ID") or a.get("locus_tag") or "",
                "type": f[2], "L": min(L, R), "R": max(L, R), "mid": (L + R) // 2,
                "strand": f[6], "product": a.get("product", ""),
                "pfam": pfams[0] if pfams else "", "pfams": pfams,
                "cog": ",".join(sorted(set(re.findall(r"COG\d{4}", a.get("db_xref", ""))))),
                "annot": a.get("annot", ""),
            })
    return by_rep


def read_genome_stats(path):
    """replicon -> {len, circ, rtype, cds}; skips the 'all' row."""
    reps = {}
    with open(path, errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 2 or f[0] == "all":
                continue
            try:
                length = int(f[1])
            except ValueError:
                length = None
            reps[f[0]] = {"len": length, "circ": f[2] if len(f) > 2 else "",
                          "rtype": f[3] if len(f) > 3 else "", "cds": f[4] if len(f) > 4 else ""}
    return reps


def island_intervals(coord, replicon, start, end):
    out = []
    for seg in (coord.split("+") if coord else []):
        m = _SEG.match(seg.strip())
        if m:
            out.append((m.group(1), min(int(m.group(2)), int(m.group(3))), max(int(m.group(2)), int(m.group(3)))))
    if not out:
        try:
            out = [(replicon, min(int(start), int(end)), max(int(start), int(end)))]
        except ValueError:
            out = []
    return out


def genes_in_intervals(intervals, by_rep):
    genes, seen = [], set()
    for c, lo, hi in intervals:
        for g in by_rep.get(c, []):
            if lo <= g["mid"] <= hi:
                k = (c, g["id"], g["L"], g["R"])
                if k not in seen:
                    seen.add(k)
                    genes.append((c, g))
    return genes


def revcomp_extract(coord, replicon, start, end, seqs):
    segs = coord.split("+") if coord else ["%s/%s-%s" % (replicon, start, end)]
    out = []
    for seg in segs:
        m = _SEG.match(seg.strip())
        if not m:
            return None
        c, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        s = seqs.get(c)
        if s is None:
            return None
        lo, hi = (a, b) if a <= b else (b, a)
        if lo < 1 or hi > len(s):
            return None
        piece = s[lo - 1:hi]
        out.append(revcomp(piece) if a > b else piece)
    return "".join(out) if out else None


def wrap(seq, width=70):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


# ------------------------------------------------------------------------------- cargo classification
def classify_feature(ftype, annot, product, pfams):
    """(category, evidence) for one genome.gff feature (CC-12).

    Order: TIGER annot= (integrase / integron-integrase / transposase / recombinase), then the curated Pfam
    families (any domain of the protein; accession tokens are accepted as well), then whole-word product
    rules. Non-CDS features are 'other' and never receive a keyword category.
    """
    if ftype != "CDS":
        return "other", "type:%s" % ftype
    a = (annot or "").strip()
    if a.startswith(("Y-Int", "S-Int", "S-Core")):
        return "integrase", "annot:" + a
    if a.startswith("Integron"):
        return "integron-integrase", "annot:" + a
    if a.startswith("Tnp"):
        return "transposase", "annot:" + a
    if a.startswith("Xer"):
        return "recombinase", "annot:" + a
    hits = {}
    for p in pfams or ():
        if p in _PFAM_INDEX:
            cat, acc = _PFAM_INDEX[p]
            hits.setdefault(cat, "pfam:%s(%s)" % (p, acc))
    for acc in sorted(match.accessions(" ".join(pfams or ()))):
        if acc in _ACC_INDEX:
            cat, name = _ACC_INDEX[acc]
            hits.setdefault(cat, "pfam:%s(%s)" % (name, acc))
    if not hits and product:
        for cat, why in TEXT_PANEL.explain(product).items():
            hits.setdefault(cat, "product:" + why)
    if hits:
        cat = next(c for c in CATEGORY_ORDER if c in hits)
        others = [c for c in CATEGORY_ORDER if c in hits and c != cat]
        return cat, hits[cat] + ((";also:" + ",".join(others)) if others else "")
    if (product or "").strip().lower() in ("hypothetical protein", "", "putative protein"):
        return "hypothetical", ""
    return "other", ""


def gene_category(annot, product, pfam):
    """Backward-compatible wrapper (one CDS, pfam given as a string of domain names)."""
    pf = [p for p in re.split(r"[,;\s]+", pfam or "") if p]
    return classify_feature("CDS", annot, product, pf)[0]


def _is_toxin(feature):
    if any(p in TA_TOXIN_FAMILIES for p in feature["pfams"]):
        return True
    return bool(feature["category"] == "TA" and _TOXIN_TEXT is not None and _TOXIN_TEXT.search(feature["product"] or ""))


def apply_ta_pairing(feats):
    """Tag AbrB/MazE-fold antitoxin candidates (TA_CONDITIONAL) as TA only when the adjacent CDS on the same
    replicon and strand, at most TA_PAIR_MAX_GAP bp away (overlap allowed), is a TA toxin. ``feats`` are the
    classified features of one island (dicts with replicon, type, L, R, strand, pfams, category, evidence, id)."""
    cds = sorted((f for f in feats if f["type"] == "CDS"), key=lambda f: (f["replicon"], f["L"], f["R"]))
    for i, f in enumerate(cds):
        if f["category"] not in ("hypothetical", "other"):
            continue
        cond = [p for p in f["pfams"] if p in TA_CONDITIONAL]
        if not cond:
            continue
        for j in (i - 1, i + 1):
            if not 0 <= j < len(cds):
                continue
            o = cds[j]
            if o["replicon"] != f["replicon"] or o["strand"] != f["strand"] or not _is_toxin(o):
                continue
            gap = max(o["L"], f["L"]) - min(o["R"], f["R"]) - 1
            if gap <= TA_PAIR_MAX_GAP:
                tox = next((p for p in o["pfams"] if p in TA_TOXIN_FAMILIES), "product")
                f["category"] = "TA"
                f["evidence"] = "pfam:%s(%s)+adjacent_toxin:%s(%s)" % (cond[0], TA_CONDITIONAL[cond[0]], o["id"], tox)
                break


# ------------------------------------------------------------------------------- genome status (CC-14, L01 consumer)
RC_KEYS = ("rc_islander", "rc_tiger", "rc_resolve", "rc_typing")
MARKER_KEYS = ("gid", "input", "tax", "nickname", "tiger_mode", "rc_islander", "rc_tiger", "rc_resolve",
               "rc_typing", "n_islands", "outcome", "finished_at", "pipeline_commit")
TIGER_MODES = ("intact", "circleOrigin", "cross")
DONE_RE = re.compile(r"^=== (?P<gid>\S+)\s+done\b.*\(rc islander=(?P<rc_islander>[^\s)]+) "
                     r"tiger=(?P<rc_tiger>[^\s)]+) resolve=(?P<rc_resolve>[^\s)]+) typing=(?P<rc_typing>[^\s)]+)\)")
START_RE = re.compile(r"^=== (?P<gid>\S+)\s+start\b")
ERROR_RE = re.compile(r"^\[(?P<gid>[^\]]+)\] ERROR: (?P<msg>.*)$")
NOTE_NO_ISLANDS = "no islands from either caller"
ISLANDER_FAILED = "failed with error message"   # islander.pl's RunCommand prints this and exits 0 (CC-08)
TIGER_CALL_RE = re.compile(r'Called "[^"]*\btiger\.pl\b([^"]*)"')
CROSS_RE = re.compile(r"-cross\s+(\S+)")
TIGERCORE_RE = re.compile(r"\btigercore\.pl\b.*\s(intact|cross|circleOrigin)\s*$")


def _rc_ok(v):
    return str(v).strip() in ("0", "NA")   # NA = step not run (e.g. resolve/typing without calls)


def read_reference_db(gdir):
    """The reference DB a genome was called against (CC-24): <gdir>/reference_db.tsv written by run_one_genome.sh
    (db_source per_taxon or combined, db_level, db_taxon, n_ref_genomes = reference genomes excluding the query).
    Returns the REFDB_COLS values; 'NA' where the file or a key is absent (runs made before the file existed)."""
    out = {c: "NA" for c in REFDB_COLS}
    p = os.path.join(gdir, REFDB_FILE)
    if not os.path.isfile(p):
        return out
    kv = {}
    with open(p) as fh:
        for ln in fh:
            k, sep, v = ln.rstrip("\n").partition("\t")
            if sep and k != "key":
                kv[k] = v.strip()
    for k, c in _REFDB_KEYS:
        if kv.get(k, "") != "":
            out[c] = kv[k]
    return out


def read_marker(path):
    """Parse a per-genome status.tsv (contract 2.1); raises ValueError when it is malformed."""
    df = mio.read_tsv(path)
    if list(df.columns[:2]) != ["key", "value"]:
        raise ValueError("header is %r, expected 'key<TAB>value'" % "\t".join(df.columns))
    d = {}
    for k, v in zip(df["key"], df["value"]):
        if k in d:
            raise ValueError("duplicated key %r" % k)
        d[k] = v
    missing = [k for k in MARKER_KEYS if k not in d]
    if missing:
        raise ValueError("missing key(s) %s" % missing)
    if d["outcome"] not in ("ok", "no_islands", "failed"):
        raise ValueError("outcome %r is not ok/no_islands/failed" % d["outcome"])
    return d


def parse_run_log(path):
    """Completion facts of the LAST run recorded in run.log (written by run_one_genome.sh)."""
    lines = open(path, errors="replace").read().splitlines()
    starts = [i for i, l in enumerate(lines) if START_RE.match(l)]
    dones = [i for i, l in enumerate(lines) if DONE_RE.match(l)]
    s = starts[-1] if starts else None
    d = dones[-1] if dones else None
    info = {"done": None, "started": s is not None, "note_no_islands": False, "islander_failed": False,
            "errors": [], "tiger_mode": ""}
    finished = d is not None and (s is None or d > s)
    lo = s if s is not None else 0
    hi = (d + 1) if finished else len(lines)
    seg = lines[lo:hi]
    if finished:
        info["done"] = DONE_RE.match(lines[d]).groupdict()
    for l in (seg if s is not None else lines):
        m = ERROR_RE.match(l)
        if m:
            info["errors"].append(m.group("msg").strip())
    for l in seg:
        if NOTE_NO_ISLANDS in l:
            info["note_no_islands"] = True
        if ISLANDER_FAILED in l:
            info["islander_failed"] = True
        m = TIGER_CALL_RE.search(l)
        if m and not info["tiger_mode"]:
            cm = CROSS_RE.search(m.group(1))
            info["tiger_mode"] = cm.group(1) if cm else "intact"   # tiger.pl default (-cross intact)
        if not info["tiger_mode"]:
            mc = TIGERCORE_RE.search(l)
            if mc:
                info["tiger_mode"] = mc.group(1)
    return info


def completion_record(gdir, gid, args):
    """How far the genome's run got, from status.tsv, else run.log (older runs), else nothing.

    Returns {state: completed|failed|not_run, source: marker|run.log|none, reason, tiger_mode, rc_*,
    marker_n_islands, isles_present}. 'completed' still has to pass the island-count check in main().
    """
    rec = {"state": "not_run", "source": "none", "reason": "", "tiger_mode": "", "marker_n_islands": None,
           "isles_present": False}
    rec.update({k: "" for k in RC_KEYS})
    if not os.path.isdir(gdir):
        rec["reason"] = "no per-genome directory"
        return rec
    isles = os.path.join(gdir, args.isles_name)
    rec["isles_present"] = os.path.isfile(isles)
    mpath = os.path.join(gdir, args.status_name)
    if os.path.isfile(mpath):
        rec["source"] = "marker"
        try:
            m = read_marker(mpath)
        except Exception as e:  # malformed marker: the run cannot be trusted
            rec.update(state="failed", reason="unreadable %s: %s" % (args.status_name, e))
            return rec
        rec["tiger_mode"] = m.get("tiger_mode", "")
        rec.update({k: m[k] for k in RC_KEYS})
        rcs = ", ".join("%s=%s" % (k[3:], m[k]) for k in RC_KEYS)
        if m["gid"] != gid:
            rec.update(state="failed", reason="%s is for genome %r, not %r" % (args.status_name, m["gid"], gid))
        elif m["outcome"] == "failed":
            rec.update(state="failed", reason="marker outcome failed (%s)" % rcs)
        elif not all(_rc_ok(m[k]) for k in RC_KEYS):
            rec.update(state="failed", reason="marker outcome %s but exit codes %s" % (m["outcome"], rcs))
        elif not rec["isles_present"]:
            rec.update(state="failed", reason="marker outcome %s but %s is missing" % (m["outcome"], args.isles_name))
        else:
            rec.update(state="completed", reason="marker outcome %s" % m["outcome"], marker_n_islands=m["n_islands"])
        return rec
    lpath = os.path.join(gdir, args.log_name)
    if not os.path.isfile(lpath):
        rec["reason"] = "no %s and no %s" % (args.status_name, args.log_name)
        if rec["isles_present"]:
            rec["reason"] += " (%s present, but there is no completion record)" % args.isles_name
        return rec
    rec["source"] = "run.log"
    info = parse_run_log(lpath)
    rec["tiger_mode"] = info["tiger_mode"]
    d = info["done"]
    if d is None:
        if info["errors"]:
            rec.update(state="failed", reason="run.log ERROR: %s" % info["errors"][-1])
        elif info["started"]:
            rec["reason"] = "run.log: the last run has no 'done' line (interrupted or still running)"
        else:
            rec["reason"] = "run.log has no start/done lines"
        return rec
    rec.update({k: d[k] for k in RC_KEYS})
    bad = ["%s=%s" % (k[3:], d[k]) for k in RC_KEYS if not _rc_ok(d[k])]
    if d["gid"] != gid:
        rec.update(state="failed", reason="run.log done line is for genome %r, not %r" % (d["gid"], gid))
    elif bad:
        rec.update(state="failed", reason="run.log: non-zero exit code(s) " + ", ".join(bad))
    elif info["islander_failed"]:
        rec.update(state="failed", reason="run.log: an Islander sub-command 'failed with error message' "
                                          "(islander.pl exits 0 after such failures)")
    elif rec["isles_present"]:
        rec.update(state="completed", reason="run.log: all exit codes 0")
    elif info["note_no_islands"]:
        rec.update(state="completed", reason="run.log: all exit codes 0 and 'no islands from either caller' "
                                             "(no %s written by this pipeline version)" % args.isles_name)
    else:
        rec.update(state="failed", reason="run.log: exit codes 0 but %s is missing" % args.isles_name)
    return rec


# ------------------------------------------------------------------------------- inputs
def read_genome_list(path):
    """Genome ids (contract 2.3: mio.norm_acc of each line) in list order, and id -> input path."""
    gids, inputs = [], {}
    with open(path, errors="replace") as fh:
        for line in fh:
            s = line.strip().replace("\r", "")
            if not s or s.startswith("#"):
                continue
            gid = mio.norm_acc(s)
            gids.append(gid)
            inputs.setdefault(gid, s)
    keys.assert_unique(gids, "genome id in %s" % path)
    return gids, inputs


_YES = {"y", "yes", "true", "1", "circular"}
_NO = {"n", "no", "false", "0", "linear"}
_RTYPE = {"chromosome": "Chr", "chr": "Chr", "chrom": "Chr", "plasmid": "Plm", "plm": "Plm",
          "megaplasmid": "Plm", "virus": "Vir", "vir": "Vir", "phage": "Vir", "viral": "Vir",
          "scaffold": "Scf", "scf": "Scf", "contig": "Scf", "int": "Int", "chromid": "Int"}


def load_assembly_info(path, alias, keep_unknown=False):
    """--assembly-info: accession, contig, circular (Y/N)[, replicon_type] -> {(accession, contig): (Y|N, type)}.

    ``alias`` maps genome ids and accessions to the table accession. Bad circular values, duplicated
    (accession, contig) pairs and missing columns are errors; rows for genomes outside the list are reported
    and ignored, unless ``keep_unknown`` (island_reblast.py: reference genomes need not be in the list).
    """
    df = mio.read_tsv(path)
    need = [c for c in ("accession", "contig", "circular") if c not in df.columns]
    if need:
        raise ValueError("%s: missing column(s) %s; expected accession, contig, circular[, replicon_type]" % (path, need))
    out, bad, unknown = {}, [], set()
    for _, r in df.iterrows():
        acc = alias.get(mio.norm_acc(r["accession"]))
        if acc is None and keep_unknown:
            acc = mio.norm_acc(r["accession"])
        contig = str(r["contig"]).strip()
        c = str(r["circular"]).strip().lower()
        if c in _YES:
            circ = "Y"
        elif c in _NO:
            circ = "N"
        else:
            bad.append("%s/%s=%r" % (r["accession"], contig, r["circular"]))
            continue
        rt = str(r.get("replicon_type", "") or "").strip()
        rt = _RTYPE.get(rt.lower(), rt)
        if acc is None:
            unknown.add(mio.norm_acc(r["accession"]))
            continue
        k = (acc, contig)
        if k in out:
            raise ValueError("%s: duplicated (accession, contig) %s" % (path, k))
        out[k] = (circ, rt)
    if bad:
        raise ValueError("%s: circular must be Y or N; bad values: %s" % (path, ", ".join(bad[:10])))
    if unknown:
        mstatus.warn("%s: %d accession(s) not in the genome list ignored: %s" % (
            path, len(unknown), ", ".join(sorted(unknown)[:10])))
    return out


def write_rows(path, cols, rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
    w.writeheader()
    w.writerows(rows)
    mio.write_text_atomic(buf.getvalue(), path)


# ------------------------------------------------------------------------------- table layout
BASE_COLS = [
    "genome", "accession", "island_uid", "island_id", "tiger_island_id", "replicon", "start", "end", "strand",
    "length_bp", "score", "supp_pct_of_genome_max", "supp", "source", "source_class", "type", "type_class",
    "site", "site_class", "integrase_type", "integrase", "compose", "crossover", "foreign", "housekeep",
    "hypoth", "delta_GC", "dinuc", "tandem_power", "tandem_pos", "example_ref", "coord",
]
EXTRA_COLS = [
    "phage_score", "ice_score", "intLongest", "deltaint", "deltaside",
    "OLL", "OLR", "ORL", "ORR", "int_site", "int_site_type", "trna_dupe",
    "tRNA_len", "qStart", "qEnd", "bit_score", "tandem_id", "ref_db",
]
GENE_COLS = [
    "n_features", "n_genes", "n_cds", "n_rna_genes", "n_trna_genes", "n_rrna_genes", "n_integrase",
    "n_transposase", "n_hypothetical", "functional_tags",
]
SEQ_COLS = ["attL_isleLseq", "attB_unintSeq", "attR_isleRseq"]
TAIL = ["qc_pass", "seq_in_fasta"]

# reference DB each genome was called against (CC-24), copied from <outbase>/<gid>/reference_db.tsv
REFDB_FILE = "reference_db.tsv"
REFDB_COLS = ["ref_db_source", "ref_db_level", "ref_db_taxon", "ref_n_genomes"]
_REFDB_KEYS = (("db_source", "ref_db_source"), ("db_level", "ref_db_level"), ("db_taxon", "ref_db_taxon"),
               ("n_ref_genomes", "ref_n_genomes"))

SUMMARY_COLS = [
    "genome", "accession", "status", "n_islands", "n_phage", "n_phage_ICE", "n_ICE",
    "n_other", "n_islander_only", "n_tiger_only", "n_both", "n_inferred", "n_tRNA_site",
    "n_protein_site", "total_island_bp", "genome_length_bp", "n_replicons",
    "islands_per_Mb", "pct_genome_in_islands", "n_rejected",
    "n_mixed_site", "n_contigs", "n50_bp", "tiger_mode", "status_source", "status_reason",
    "rc_islander", "rc_tiger", "rc_resolve", "rc_typing",
] + REFDB_COLS
COUNT_COLS = ["n_islands", "n_phage", "n_phage_ICE", "n_ICE", "n_other", "n_islander_only", "n_tiger_only",
              "n_both", "n_inferred", "n_tRNA_site", "n_protein_site", "n_mixed_site", "total_island_bp", "n_rejected"]
# caller columns of the genome table: every QC-passing island is counted in exactly one of them. 'Inferred' is
# resolve3.pl's source for an island it infers across a contig break or the origin (TIGER -cross mode, L06).
CALLER_COLS = {"Islander": "n_islander_only", "TIGER": "n_tiger_only", "both": "n_both", "Inferred": "n_inferred"}
GENES_OUT_COLS = [
    "genome", "accession", "island_uid", "island_id", "island_type", "island_source", "replicon",
    "gene_id", "gene_type", "gene_start", "gene_end", "gene_strand", "category", "category_evidence",
    "product", "pfam", "pfam_all", "cog", "annot",
]
REPLICON_COLS = [
    "genome", "accession", "replicon", "replicon_length_bp", "replicon_type", "replicon_type_source",
    "circular", "tiger_replicon_type", "gc_pct", "n_islands", "island_bp", "pct_replicon_in_islands", "n_rejected",
]


def island_row(gid, acc, cols, attrs, with_seqs):
    typeok = attrs.get("typeok", "")
    tclass = type_class(typeok)
    length = attrs.get("len", "")
    if not length:
        try:
            length = str(int(cols[4]) - int(cols[3]) + 1)
        except (ValueError, IndexError):
            length = ""
    tiger_id = attrs.get("ID", "")
    iid = safe_island_id(tiger_id)
    site = parse_site(tiger_id, attrs.get("idok", ""), attrs.get("gnmok", ""))
    row = {
        "genome": gid, "accession": acc, "island_uid": keys.island_uid(acc, iid), "island_id": iid,
        "tiger_island_id": tiger_id, "replicon": cols[0], "start": cols[3], "end": cols[4], "strand": cols[6],
        "length_bp": length, "score": cols[5], "supp_pct_of_genome_max": cols[7], "supp": attrs.get("supp", ""),
        "source": cols[1], "source_class": source_class(cols[1]),
        "type": typeok, "type_class": tclass, "site": site, "site_class": site_class(site),
        "integrase_type": int_type(attrs.get("ints", "")), "integrase": attrs.get("ints", ""),
        "compose": attrs.get("compose", ""), "crossover": attrs.get("crossover", ""),
        "foreign": attrs.get("foreign", ""), "housekeep": attrs.get("housekeep", ""),
        "hypoth": attrs.get("hypoth", ""), "delta_GC": attrs.get("delta_GC", ""),
        "dinuc": attrs.get("dinuc", ""), "tandem_power": attrs.get("tandem_power", ""),
        "tandem_pos": attrs.get("tandem_pos", ""), "example_ref": attrs.get("gnm", ""),
        "coord": attrs.get("coord", ""),
        "phage_score": attrs.get("phage", ""), "ice_score": attrs.get("ice", ""),
        "intLongest": attrs.get("intLongest", ""), "deltaint": attrs.get("deltaint", ""),
        "deltaside": attrs.get("deltaside", ""), "OLL": attrs.get("OLL", ""),
        "OLR": attrs.get("OLR", ""), "ORL": attrs.get("ORL", ""), "ORR": attrs.get("ORR", ""),
        "int_site": attrs.get("int_site", ""), "int_site_type": attrs.get("int_site_type", ""),
        "trna_dupe": attrs.get("trna_dupe", ""), "tRNA_len": attrs.get("tRNA_len", ""),
        "qStart": attrs.get("qStart", ""), "qEnd": attrs.get("qEnd", ""),
        "bit_score": attrs.get("bit_score", ""), "tandem_id": attrs.get("tandem", ""),
        "ref_db": attrs.get("db", ""),
        "qc_pass": "0" if tclass == "Reject" else "1",
    }
    if with_seqs:
        row["attL_isleLseq"] = attrs.get("isleLseq", "")
        row["attB_unintSeq"] = attrs.get("unintSeq", "")
        row["attR_isleRseq"] = attrs.get("isleRseq", "")
    return row


def fasta_header(row):
    return ">%s replicon=%s loc=%s-%s strand=%s type=%s source=%s len=%s compose=%s" % (
        row["island_uid"], row["replicon"], row["start"], row["end"], row["strand"],
        row["type"] or "NA", row["source_class"], row["length_bp"], row["compose"] or "NA")


def read_isles(path):
    """[(cols, attrs)] for every island row of islesFinal.gff, and the number of malformed rows."""
    out, bad = [], 0
    with open(path, errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                bad += 1
                continue
            out.append((cols, parse_attrs(cols[8])))
    return out, bad


def _int_or_none(v):
    try:
        return int(str(v).strip())
    except ValueError:
        return None


# ------------------------------------------------------------------------------- main
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outbase", required=True,
                    help="per-genome output directory (<outdir>/per_genome); required (no project default)")
    ap.add_argument("--genome-list", default="",
                    help="input genome list (logs/genomes.list: one path or genome id per line); the genome "
                         "table has one row per listed genome (CC-14). Default: <outbase>/../logs/genomes.list "
                         "when it exists, else every subdirectory of --outbase (deprecated, warned)")
    ap.add_argument("--assembly-info", default="",
                    help="per-contig TSV: accession, contig, circular (Y/N)[, replicon_type]; replicon type and "
                         "circularity in replicon_summary come from it instead of TIGER's size rule (L05, CC-34)")
    ap.add_argument("--isles-name", default="islesFinal.gff")
    ap.add_argument("--gff-name", default="genome.gff")
    ap.add_argument("--stats-name", default="genome.stats")
    ap.add_argument("--genome-name", default="genome.fa")
    ap.add_argument("--status-name", default="status.tsv", help="per-genome done marker (contract 2.1)")
    ap.add_argument("--log-name", default="run.log", help="per-genome run log (fallback completion record)")
    ap.add_argument("--out-table", default="island_calls.tsv")
    ap.add_argument("--out-summary", default="island_summary_per_genome.tsv")
    ap.add_argument("--out-genes", default="island_genes.tsv")
    ap.add_argument("--out-replicons", default="replicon_summary.tsv")
    ap.add_argument("--out-missing", default="genomes_without_islesFinal.txt",
                    help="genome ids to (re)submit: status failed or not_run")
    ap.add_argument("--fasta", default="", help="write island sequences (header = island_uid) to this file")
    ap.add_argument("--include-rejects", action="store_true",
                    help="also write typeok=Reject islands (qc_pass=0); they never count as islands")
    ap.add_argument("--with-seqs", action="store_true", help="add attL/attB/attR columns to the island table")
    ap.add_argument("--no-genes", action="store_true", help="skip genome.gff cargo extraction")
    ap.add_argument("--no-stats", action="store_true", help="skip genome.stats and per-replicon rows")
    return ap


def resolve_universe(args):
    """(gids, inputs, source text). Raises ValueError for an empty list."""
    lst = args.genome_list
    if not lst:
        cand = os.path.join(os.path.dirname(os.path.normpath(os.path.abspath(args.outbase))), "logs", "genomes.list")
        if os.path.isfile(cand):
            lst = cand
            print("note: using genome list %s (pass --genome-list to choose another)" % cand, file=sys.stderr)
    if lst:
        if not os.path.isfile(lst):
            raise ValueError("--genome-list %s does not exist" % lst)
        gids, inputs = read_genome_list(lst)
        src = lst
    else:
        gids = sorted(os.path.basename(d) for d in glob.glob(os.path.join(args.outbase, "*")) if os.path.isdir(d))
        inputs = {}
        src = "subdirectories of %s" % args.outbase
        mstatus.warn("no --genome-list and no logs/genomes.list next to --outbase: aggregating every "
                     "subdirectory of %s (deprecated; directories left by earlier runs would be included)" % args.outbase)
    if not gids:
        raise ValueError("no genomes to aggregate (%s is empty)" % src)
    return gids, inputs, src


def main(argv=None):
    args = build_parser().parse_args(argv)
    outputs = [args.out_table, args.out_summary, args.out_genes, args.out_replicons, args.out_missing] + \
              ([args.fasta] if args.fasta else [])
    for p in outputs:          # a failed run must not leave the previous run's tables looking current
        if os.path.isfile(p):
            os.remove(p)
    try:
        gids, inputs, uni_src = resolve_universe(args)
    except ValueError as e:
        print("ERROR: %s" % e, file=sys.stderr)
        return mstatus.EXIT_ERROR
    bad_ids = [g for g in gids if "__" in g or "|" in g]
    if bad_ids:
        print("ERROR: genome id(s) contain '__' or '|', which island_uid cannot represent (rename the inputs): "
              + ", ".join(bad_ids[:10]), file=sys.stderr)
        return mstatus.EXIT_ERROR
    accs = {g: genome_accession(g) for g in gids}
    keys.assert_unique(accs.values(), "genome accession (GCA_/GCF_ accession or genome id)")
    extra = sorted(set(os.path.basename(d) for d in glob.glob(os.path.join(args.outbase, "*"))
                       if os.path.isdir(d)) - set(gids))
    if extra:
        mstatus.warn("%d director%s under %s not in the genome list (ignored, not aggregated): %s%s" % (
            len(extra), "y" if len(extra) == 1 else "ies", args.outbase, ", ".join(extra[:20]),
            " ..." if len(extra) > 20 else ""))
    alias = {}
    for g, a in accs.items():
        alias[g] = a
        alias[a] = a
    asm = load_assembly_info(args.assembly_info, alias) if args.assembly_info else {}

    isle_cols = BASE_COLS + EXTRA_COLS + GENE_COLS + (SEQ_COLS if args.with_seqs else []) + TAIL + REFDB_COLS
    island_rows, gene_rows, rep_rows, summaries, fasta_parts = [], [], [], [], []
    n_by_status = {s: 0 for s in mio.GENOME_STATUSES}
    tot_type, tot_source, tot_site = {}, {}, {}
    n_islands = n_rejected = n_seq_written = n_seq_failed = n_len_mismatch = n_bad_rows = 0
    warn_no_fa = []

    for gid in gids:
        acc = accs[gid]
        gdir = os.path.join(args.outbase, gid)
        rec = completion_record(gdir, gid, args)
        refdb = read_reference_db(gdir)

        # assembly: genome.fa once per genome (CC-13), else the listed input, else genome.stats
        gseqs = None
        gfa = os.path.join(gdir, args.genome_name)
        if os.path.isfile(gfa):
            try:
                gseqs = read_fasta(gfa)
            except (OSError, ValueError) as e:
                mstatus.warn("%s: cannot read %s: %s" % (gid, gfa, e))
        stats = {}
        sp = os.path.join(gdir, args.stats_name)
        if not args.no_stats and os.path.isfile(sp):
            stats = read_genome_stats(sp)
        if gseqs:
            lengths = [len(s) for s in gseqs.values()]
        elif inputs.get(gid) and os.path.isfile(inputs[gid]):
            try:
                lengths = fasta_lengths(inputs[gid])
            except OSError:
                lengths = []
        else:
            lengths = [v["len"] for v in stats.values() if v["len"]]
        glen = sum(lengths) if lengths else 0
        if gseqs and stats:
            st_len = sum(v["len"] for v in stats.values() if v["len"])
            if st_len and st_len != glen:
                mstatus.warn("%s: %s total %d bp differs from %s total %d bp" % (gid, args.stats_name, st_len, args.genome_name, glen))

        isles, n_bad = ([], 0)
        if rec["state"] == "completed" and rec["isles_present"]:
            isles, n_bad = read_isles(os.path.join(gdir, args.isles_name))
            n_bad_rows += n_bad
            if n_bad:
                mstatus.warn("%s: %d malformed row(s) in %s skipped" % (gid, n_bad, args.isles_name))
        n_pass_rows = sum(1 for _, a in isles if type_class(a.get("typeok", "")) != "Reject")
        if rec["state"] == "completed" and rec["marker_n_islands"] is not None:
            mn = _int_or_none(rec["marker_n_islands"])
            if mn not in (len(isles), n_pass_rows):
                rec["state"] = "failed"
                rec["reason"] = ("marker n_islands=%s but %s has %d island row(s) (%d QC-passing): stale or "
                                 "inconsistent output" % (rec["marker_n_islands"], args.isles_name, len(isles), n_pass_rows))

        g = {"genome": gid, "accession": acc, "tiger_mode": rec["tiger_mode"], "status_source": rec["source"],
             "status_reason": rec["reason"], "n_contigs": len(lengths) if lengths else "",
             "n50_bp": n50(lengths) if lengths else "", "genome_length_bp": glen or ""}
        g.update({k: rec[k] for k in RC_KEYS})
        g.update(refdb)
        if rec["state"] != "completed":
            g["status"] = rec["state"]
            n_by_status[rec["state"]] += 1
            summaries.append(g)
            continue

        g.update({k: 0 for k in COUNT_COLS})
        uncounted = {}                    # QC-passing islands whose source class has no caller column
        by_rep = None
        if not args.no_genes and isles:
            gffp = os.path.join(gdir, args.gff_name)
            if os.path.isfile(gffp):
                by_rep = read_genome_gff(gffp)
            else:
                mstatus.warn("%s: %s missing; cargo columns left blank" % (gid, args.gff_name))
        if args.fasta and isles and not gseqs:
            warn_no_fa.append(gid)
        rep_bp, rep_n, rep_rej = {}, {}, {}
        for cols, attrs in isles:
            row = island_row(gid, acc, cols, attrs, args.with_seqs)
            is_reject = row["qc_pass"] == "0"
            if is_reject:
                g["n_rejected"] += 1
                n_rejected += 1
                rep_rej[row["replicon"]] = rep_rej.get(row["replicon"], 0) + 1
                if not args.include_rejects:
                    continue
            intervals = island_intervals(row["coord"], row["replicon"], row["start"], row["end"])
            if by_rep is not None:
                feats = []
                for c, gene in genes_in_intervals(intervals, by_rep):
                    cat, ev = classify_feature(gene["type"], gene["annot"], gene["product"], gene["pfams"])
                    feats.append(dict(gene, replicon=c, category=cat, evidence=ev))
                apply_ta_pairing(feats)
                n_cds = n_rna = n_trna = n_rrna = n_int = n_tnp = n_hyp = 0
                tags = set()
                for f in feats:
                    t = f["type"]
                    if t == "CDS":
                        n_cds += 1
                    elif t.endswith("RNA"):
                        n_rna += 1
                        n_trna += t in ("tRNA", "tmRNA")
                        n_rrna += t == "rRNA"
                    cat = f["category"]
                    n_int += cat in ("integrase", "integron-integrase")
                    n_tnp += cat == "transposase"
                    n_hyp += cat == "hypothetical"
                    if cat not in ("hypothetical", "other"):
                        tags.add(cat)
                    gene_rows.append({
                        "genome": gid, "accession": acc, "island_uid": row["island_uid"], "island_id": row["island_id"],
                        "island_type": row["type"], "island_source": row["source_class"], "replicon": f["replicon"],
                        "gene_id": f["id"], "gene_type": t, "gene_start": f["L"], "gene_end": f["R"],
                        "gene_strand": f["strand"], "category": cat, "category_evidence": f["evidence"],
                        "product": f["product"], "pfam": f["pfam"], "pfam_all": ",".join(f["pfams"]),
                        "cog": f["cog"], "annot": f["annot"],
                    })
                row.update({"n_features": len(feats), "n_genes": n_cds + n_rna, "n_cds": n_cds,
                            "n_rna_genes": n_rna, "n_trna_genes": n_trna, "n_rrna_genes": n_rrna,
                            "n_integrase": n_int, "n_transposase": n_tnp, "n_hypothetical": n_hyp,
                            "functional_tags": ";".join(sorted(tags))})
            if args.fasta:
                seq = revcomp_extract(row["coord"], row["replicon"], row["start"], row["end"], gseqs) if gseqs else None
                if seq:
                    fasta_parts.append(fasta_header(row) + "\n" + wrap(seq) + "\n")
                    n_seq_written += 1
                    row["seq_in_fasta"] = "1"
                    if str(row["length_bp"]).isdigit() and len(seq) != int(row["length_bp"]):
                        n_len_mismatch += 1
                else:
                    n_seq_failed += 1
                    row["seq_in_fasta"] = "0"
            row.update(refdb)
            island_rows.append(row)
            if is_reject:
                continue
            for c, lo, hi in intervals:
                rep_bp[c] = rep_bp.get(c, 0) + (hi - lo + 1)
            rep_n[row["replicon"]] = rep_n.get(row["replicon"], 0) + 1
            g["n_islands"] += 1
            n_islands += 1
            tc, sc, stc = row["type_class"], row["source_class"], row["site_class"]
            tot_type[tc] = tot_type.get(tc, 0) + 1
            tot_source[sc] = tot_source.get(sc, 0) + 1
            tot_site[stc] = tot_site.get(stc, 0) + 1
            g["n_phage"] += tc == "phage"
            g["n_phage_ICE"] += tc == "phage_ICE"
            g["n_ICE"] += tc == "ICE"
            g["n_other"] += tc == "other"
            if sc in CALLER_COLS:
                g[CALLER_COLS[sc]] += 1
            else:
                uncounted[sc] = uncounted.get(sc, 0) + 1
            g["n_tRNA_site"] += stc == "tRNA/tmRNA"
            g["n_protein_site"] += stc == "protein/other"
            g["n_mixed_site"] += stc == "mixed"
            try:
                g["total_island_bp"] += int(row["length_bp"])
            except (ValueError, TypeError):
                pass

        if uncounted:
            print("WARNING: %s: %d island(s) with source class %s are in n_islands but in no caller column (%s)"
                  % (gid, sum(uncounted.values()), ", ".join(sorted(uncounted)), ", ".join(CALLER_COLS.values())),
                  file=sys.stderr)
        g["status"] = "ok" if g["n_islands"] > 0 else "no_islands"
        if g["status"] == "no_islands" and g["n_rejected"]:
            g["status_reason"] += "; 0 QC-passing islands (%d rejected)" % g["n_rejected"]
        n_by_status[g["status"]] += 1
        g["n_replicons"] = len(gseqs) if gseqs else (len(stats) if stats else "")
        if glen:
            g["islands_per_Mb"] = round(g["n_islands"] / (glen / 1e6), 3)
            g["pct_genome_in_islands"] = round(100.0 * g["total_island_bp"] / glen, 3)
        summaries.append(g)

        if not args.no_stats:   # every replicon of every analysed genome, islands or not (CC-13)
            order = list(gseqs) if gseqs else list(stats)
            for c in sorted((set(rep_bp) | set(rep_n) | set(rep_rej)) - set(order)):
                order.append(c)
            for c in order:
                rlen = len(gseqs[c]) if gseqs and c in gseqs else (stats.get(c, {}).get("len") or "")
                ai = asm.get((acc, c))
                trt = stats.get(c, {}).get("rtype", "")
                if ai and ai[1]:
                    rtype, rsrc = ai[1], "assembly_info"
                elif trt:
                    rtype, rsrc = trt, "tiger"
                else:
                    rtype, rsrc = "", "none"
                ibp = rep_bp.get(c, 0)
                rep_rows.append({
                    "genome": gid, "accession": acc, "replicon": c, "replicon_length_bp": rlen,
                    "replicon_type": rtype, "replicon_type_source": rsrc, "circular": ai[0] if ai else "",
                    "tiger_replicon_type": trt, "gc_pct": gc_pct(gseqs[c]) if gseqs and c in gseqs else "",
                    "n_islands": rep_n.get(c, 0), "island_bp": ibp,
                    "pct_replicon_in_islands": round(100.0 * ibp / rlen, 3) if rlen else "",
                    "n_rejected": rep_rej.get(c, 0),
                })

    keys.assert_unique([r["island_uid"] for r in island_rows], "island_uid")
    write_rows(args.out_table, isle_cols, island_rows)
    write_rows(args.out_summary, SUMMARY_COLS, summaries)
    write_rows(args.out_genes, GENES_OUT_COLS, gene_rows)
    write_rows(args.out_replicons, REPLICON_COLS, rep_rows)
    resubmit = [g["genome"] for g in summaries if g["status"] in ("failed", "not_run")]
    mio.write_text_atomic("".join(x + "\n" for x in resubmit), args.out_missing)
    if args.fasta:
        mio.write_text_atomic("".join(fasta_parts), args.fasta)

    e = sys.stderr.write
    e("\n=== island collection summary ===\n")
    e("genome universe:          %d genomes (%s)\n" % (len(gids), uni_src))
    e("status:                   %s\n" % ", ".join("%s=%d" % (k, n_by_status[k]) for k in mio.GENOME_STATUSES))
    e("analysed (ok+no_islands): %d\n" % (n_by_status["ok"] + n_by_status["no_islands"]))
    for g in summaries:
        if g["status"] in ("failed", "not_run"):
            e("  %-9s %s [%s] %s\n" % (g["status"], g["genome"], g["status_source"], g["status_reason"]))
    e("QC-passing islands:       %d\n" % n_islands)
    e("rejected islands:         %d%s\n" % (n_rejected, "" if args.include_rejects else " (not written; --include-rejects)"))
    e("by type:    %s\n" % (", ".join("%s=%d" % (k, tot_type[k]) for k in sorted(tot_type)) or "-"))
    e("by source:  %s\n" % (", ".join("%s=%d" % (k, tot_source[k]) for k in sorted(tot_source)) or "-"))
    e("by site:    %s\n" % (", ".join("%s=%d" % (k, tot_site[k]) for k in sorted(tot_site)) or "-"))
    if n_bad_rows:
        e("malformed islesFinal rows skipped: %d\n" % n_bad_rows)
    e("island-gene (cargo) rows: %d  (-> %s)%s\n" % (len(gene_rows), args.out_genes, "  [--no-genes]" if args.no_genes else ""))
    e("per-replicon rows:        %d  (-> %s)%s\n" % (len(rep_rows), args.out_replicons, "  [--no-stats]" if args.no_stats else ""))
    if args.fasta:
        e("island sequences written: %d  (-> %s)\n" % (n_seq_written, args.fasta))
        if n_seq_failed:
            mstatus.warn("%d island sequence(s) could not be extracted (seq_in_fasta=0 in %s)%s" % (
                n_seq_failed, args.out_table, "; genomes without %s: %s" % (args.genome_name, ", ".join(warn_no_fa[:10])) if warn_no_fa else ""))
        if n_len_mismatch:
            mstatus.warn("%d extracted sequence(s) differ in length from length_bp" % n_len_mismatch)
    e("resubmit list (failed/not_run): %d  (-> %s)\n" % (len(resubmit), args.out_missing))
    e("\ntable:    %s\nsummary:  %s\ngenes:    %s\nreplicons:%s\n" % (args.out_table, args.out_summary, args.out_genes, args.out_replicons))
    return mstatus.EXIT_OK


if __name__ == "__main__":
    mstatus.run_main(main)
