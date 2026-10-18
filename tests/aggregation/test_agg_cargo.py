"""Cargo categories of collect_islands.py (CC-12): curated Pfam families of TIGER's Pfam release, whole-word
product rules, TA pairing, URL-unescaped products, tag names that downstream keyword scans cannot re-match."""
import os

import pytest

from agg_helpers import DATA, JUNE, collect, gff_line, isles_line, load_module, make_genome, rand_seq, read_table


def cat(product="hypothetical protein", pfams=(), annot=""):
    ci = load_module("collect_islands")
    if hasattr(ci, "classify_feature"):
        return ci.classify_feature("CDS", annot, product, list(pfams))[0]
    return ci.gene_category(annot, product, ",".join(pfams))     # baseline API


@pytest.mark.parametrize("product,pfams", [
    ("DNA repair protein RadA", ()), ("DNA repair protein RadC", ()), ("DNA repair protein RecN", ()),
    ("tRNA (guanine(10)-N2)-dimethyltransferase", ("UPF0020",)),
    ("tRNA (guanosine(18)-2'-O)-methyltransferase", ("SpoU_methylase",)),
    ("2-methoxy-6-polyprenyl-1,4-benzoquinol methylase, mitochondrial", ("Methyltransf_11",)),
    ("Methyl-coenzyme M reductase subunit methyltransferase MtrA", ()),
    ("Conjugated bile acid hydrolase", ()), ("Type IV pilin", ()), ("Archaeal flagellin", ()),
    ("ATP-dependent DNA helicase Rep", ("UvrD-helicase",)), ("3'-5' exonuclease DinG", ("ResIII",)),
    ("Chromosome partition protein Smc", ()),
])
def test_substring_false_positives_are_not_tagged(product, pfams):
    """CC-12: no keyword category from substrings: 'repa' in 'repair', SAM-dependent tRNA/rRNA/ubiquinone/Mtr
    methyltransferases, 'conjug' in 'conjugated bile acid hydrolase', archaeal pili/archaella, the Rep helicase,
    the generic ResIII helicase domain and SMC are not R-M, conjugation or replication/partition genes."""
    assert cat(product, pfams) in ("hypothetical", "other")


@pytest.mark.parametrize("product,pfams,expect", [
    ("tRNA(fMet)-specific endonuclease VapC", ("PIN",), "TA"),
    ("hypothetical protein", ("Methylase_S",), "RM"), ("hypothetical protein", ("HSDR_N",), "RM"),
    ("hypothetical protein", ("N6_Mtase",), "RM"), ("hypothetical protein", ("EcoR124_C",), "RM"),
    ("Type-1 restriction enzyme MjaXIP specificity protein", ("Methylase_S",), "RM"),
    ("hypothetical protein", ("Cas_Cas6",), "CAS"), ("CRISPR-associated endonuclease Cas1", (), "CAS"),
    ("hypothetical protein", ("ParBc",), "PAR"), ("hypothetical protein", ("Rep_3",), "REP"),
    ("hypothetical protein", ("DUF772",), "transposase"), ("Conjugal transfer protein TraG", (), "CONJ"),
    ("hypothetical protein", ("Relaxase",), "MOB"), ("hypothetical protein", ("ResIII", "EcoR124_C"), "RM"),
])
def test_curated_families_and_whole_word_terms(product, pfams, expect):
    """CC-12: categories come from curated Pfam families (any domain of the protein) and whole-word product
    terms: VapC (PIN) is TA, Methylase_S/HSDR_N/N6_Mtase/EcoR124_C are RM, Cas6/Cas1 CAS, ParBc PAR, Rep_3 REP,
    DUF772 (Pfam 25: 'Transposase domain') transposase."""
    assert cat(product, pfams) == expect


def test_tiger_annotation_has_priority():
    """CC-12: TIGER's own annot= labels decide integrase/transposase/recombinase calls."""
    assert cat("Tyrosine recombinase XerA", ("Phage_integrase",), annot="Y-Int.2") == "integrase"
    assert cat("hypothetical protein", ("Methylase_S",), annot="Tnp_4.2") == "transposase"
    assert cat("Tyrosine recombinase XerA", ("Phage_integrase",)) == "recombinase"   # not called by TIGER


def test_ta_pairing_rule():
    """CC-12: an AbrB/MazE-fold protein (SpoVT_AbrB) is a TA antitoxin only next to a TA toxin on the same strand
    (June: 8 of 19 overlap a PIN gene by 4 bp); an isolated one stays uncategorised."""
    ci = load_module("collect_islands")
    def f(i, L, R, strand, pf):
        c, ev = ci.classify_feature("CDS", "", "hypothetical protein", pf)
        return {"id": i, "replicon": "c1", "type": "CDS", "L": L, "R": R, "strand": strand, "pfams": pf,
                "product": "hypothetical protein", "category": c, "evidence": ev}
    pair = [f("a", 100, 400, "+", ["SpoVT_AbrB"]), f("t", 397, 800, "+", ["PIN"]), f("x", 5000, 5600, "+", ["SpoVT_AbrB"]),
            f("y", 900, 1200, "-", ["SpoVT_AbrB"])]
    ci.apply_ta_pairing(pair)
    got = {g["id"]: g["category"] for g in pair}
    assert got == {"a": "TA", "t": "TA", "x": "hypothetical", "y": "hypothetical"}
    assert "adjacent_toxin:t" in pair[0]["evidence"]


def test_june_gene_table_reclassified():
    """CC-12 (measured): on the June island_genes.tsv rows (product, first Pfam domain, annot) the 77 genuine
    R-M rows (Methylase_S x73, HSDR_N x4) stay RM, the 3 false positives (SpoU_methylase, Methyltransf_11,
    UPF0020) are no longer R-M, both VapC (PIN) toxins become TA, and no 'replication/partition' tag comes from a
    keyword; every gene with TIGER annot Y-Int is an integrase (76)."""
    g = read_table(os.path.join(JUNE, "results", "island_genes.tsv"))
    g["new"] = [cat(p, [x for x in [pf] if x], a) for p, pf, a in zip(g["product"], g["pfam"], g["annot"])]
    rm_old = g[g["category"] == "restriction-modification"]
    genuine = rm_old[rm_old["pfam"].isin(["Methylase_S", "HSDR_N"])]
    false_pos = rm_old[rm_old["pfam"].isin(["SpoU_methylase", "Methyltransf_11", "UPF0020"])]
    assert len(genuine) == 77 and len(false_pos) == 3
    assert (genuine["new"] == "RM").all() and not (false_pos["new"] == "RM").any()
    vapc = g[g["product"].str.contains("VapC")]
    assert len(vapc) == 2 and (vapc["new"] == "TA").all()
    assert int((g["new"] == "integrase").sum()) == 76 == int(g["annot"].str.startswith("Y-Int").sum())


def test_products_are_unescaped(tmp_path):
    """CC-12: GFF3 percent-escapes in product names are decoded ('%2C' -> ',')."""
    ob = tmp_path / "pg"
    seq = rand_seq(20000, 11)
    make_genome(str(ob), "GU", contigs={"GU_c1": seq}, isles=[isles_line("GU_c1", 5001, 15000, "GU.10.K", gnmok="GU")],
                gff=[gff_line("GU_c1", 6001, 7000, "g1", product="dCTP deaminase%2C dUMP-forming", pfams=["dUTPase"])],
                marker={})
    (tmp_path / "gl").write_text("GU\n")
    _, out = collect(str(ob), str(tmp_path), genome_list=str(tmp_path / "gl"))
    g = read_table(out["genes"])
    assert list(g["product"]) == ["dCTP deaminase, dUMP-forming"]


# Keyword panels of the downstream scripts at the base commit (classify_and_analyze_islands.py lines 92-101 and
# adaptive_cargo.py PANEL): a category name containing any of them would be re-read as evidence.
DOWNSTREAM_TERMS = [
    "capsid", "major capsid", "mcp", "head protein", "prohead", "head-tail", "terminase", "portal", "tail",
    "baseplate", "neck", "replication initiation", "rep protein", "repa", "replication protein", "replicase",
    "partition", "para", "parb", "parm", "stba", "soj", "chromosome partition", "plasmid segregation", "relaxase",
    "mobilization", "moba", "mobc", "mobl", "nickase", "trwc", "trai", "mobilisation", "type iv secretion", "t4ss",
    "virb", "trag", "tcpa", "conjugal transfer", "restriction endonuclease", "restriction-modification",
    "restriction modification", "type i restriction", "hsdr", "hsdm", "hsds", "dna methylase", "n6-adenine",
    "dna methyltransferase", "crispr", "cas protein", "cas1", "cas2", "cas3", "cas9", "cas10", "csm", "cmr",
    "argonaute", "anti-crispr", "acr", "toxin-antitoxin", "antitoxin", "addiction module", "vapc", "relbe", "hicab",
    "mazef", "heavy metal", "mercuric", "mera", "merr", "cadmium", "cada", "copa", "czc", "lead", "arsenic", "nifh",
    "hydrogenase", "cobalamin", "cobalt", "b12", "cbi", "transporter", "permease", "efflux", "sulfur", "dsr",
]


def test_category_names_cannot_be_rematched_downstream():
    """CC-12: the keyword-based tags were renamed to codes (RM, TA, CAS, CONJ, MOB, REP, PAR) that contain no
    keyword of the downstream panels, so classify_and_analyze_islands.py / adaptive_cargo.py cannot turn a tag
    name (e.g. 'replication/partition' -> 'partition') into new evidence."""
    ci = load_module("collect_islands")
    codes = [c for c in ci.CATEGORY_LABELS if c not in ("hypothetical", "other", "integrase", "integron-integrase",
                                                         "transposase", "recombinase")]
    assert set(codes) == {"RM", "TA", "CAS", "CONJ", "MOB", "REP", "PAR"}
    joined = ";".join(sorted(codes)).lower()
    for t in DOWNSTREAM_TERMS:
        assert t not in joined, t
        for c in codes:
            assert t not in c.lower(), (t, c)


def test_pfam_panel_matches_tiger_release():
    """CC-12: every curated (family name, accession) pair was resolved in TIGER's own Pfam-A.hmm (12,273 families,
    Pfam 25.0; data/pfam25_panel_names.tsv, extracted on morty), and the deliberately excluded look-alikes
    (ResIII, SAM methyltransferases, Fic, CbiA, Cas1p, CAS_CSE1, RAMP, PIN_2, MutH) are not in the panel."""
    ci = load_module("collect_islands")
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "pfam25_panel_names.tsv")) if not l.startswith("#")]
    hdr, rows = rows[0], rows[1:]
    ref = {(r[1], r[2]) for r in rows if r[4] == "OK"}
    excluded = {r[1] for r in rows if r[4] == "EXCLUDED"}
    panel = {(n, a) for fams in ci.PFAM_PANEL.values() for n, a in fams.items()} | set(ci.TA_CONDITIONAL.items())
    assert panel <= ref and len(panel) == len(ref) == 237
    names = {n for n, _ in panel}
    assert not (names & excluded)
