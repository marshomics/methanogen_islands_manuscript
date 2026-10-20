"""ice.pl on a real actinobacterial ICE (morty only: needs prokka, HMMER and TIGER/db) -- TIGER patch 14.

pSAM2 of Streptomyces ambofaciens (AJ005260.1, 8,820 bp; tests/calling/fixtures/ice/SOURCE.tsv) replicates with RepSA,
the protein that TIGER's db/ICE.hmm models (profile RepSAv2). Upstream ice.pl searched ICE.hmm against the island's
nucleotide sequence, so RepSAv2 was never annotated; patch 14 annotates the island first and searches the profile
against its translated genes with an E-value cutoff of 1e-5 (justified in docs/fixes/calling.md; evidence
tests/calling/evidence/ice_aice_validation.tsv and ice_negative_controls.tsv). Run on morty with
    MI_ON_MORTY=1 python -m pytest tests/calling/test_calling_ice.py
and against the release before patch 14 (both tests fail there):
    MI_ON_MORTY=1 MI_CALLING_BASELINE=1 MI_CALLING_BASE=7e7c0d2a0ddb8a1cd87e4899f77d6c57f565f24c python -m pytest ...
"""
import os
import shutil
import subprocess

import pytest

from calling_helpers import BASELINE, REPO, export

pytestmark = pytest.mark.morty

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(HERE, "fixtures", "ice", "pSAM2_AJ005260.fa")
DB = os.path.join(REPO, "TIGER", "db")
CUTOFF = 1e-5
REPSA_CDS = (5971, 7350)   # submitter's RepSA CDS of AJ005260.1


def tiger_bin(tmp):
    """TIGER/bin under test with the installed db/ next to it (baseline: the base commit's TIGER/bin)."""
    if not (os.path.isfile(os.path.join(DB, "ICE.hmm")) and os.path.isfile(os.path.join(DB, "Pfam-A.hmm"))
            and shutil.which("prokka")):
        pytest.skip("needs TIGER/db (ICE.hmm, Pfam-A.hmm) and prokka (morty)")
    if not BASELINE:
        return os.path.join(REPO, "TIGER", "bin")
    root = os.path.join(str(tmp), "base")
    export("TIGER/bin", root)
    os.symlink(os.path.realpath(DB), os.path.join(root, "TIGER", "db"))
    return os.path.join(root, "TIGER", "bin")


@pytest.fixture(scope="module")
def psam2(tmp_path_factory):
    """ice.pl run once on the fixture the way typing.pl runs it: genome.fa in the island's own directory."""
    tmp = tmp_path_factory.mktemp("ice")
    b = tiger_bin(tmp)
    work = os.path.join(str(tmp), "pSAM2")
    os.makedirs(work)
    shutil.copy(FIX, os.path.join(work, "genome.fa"))
    r = subprocess.run(["perl", os.path.join(b, "ice.pl"), "genome.fa"], cwd=work, capture_output=True, text=True,
                       timeout=3600)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    return work


def gff_attrs(line):
    return dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)


def test_ice_annotates_repsa_on_a_real_aice(psam2):
    """Patch 14: the RepSA gene of pSAM2 gets RepSAv2 as its top annotation (the one ice.pl counts) and ICE.txt
    counts it as an ICE gene; 7e7c0d2's ice.pl reports no RepSAv2 gene on this element."""
    rows = [l.split("\t") for l in open(os.path.join(psam2, "genome.gff"))
            if len(l.split("\t")) >= 9 and gff_attrs(l).get("pfam1") == "RepSAv2"]
    assert len(rows) == 1, f"{len(rows)} gene(s) with pfam1=RepSAv2"
    start, end = int(rows[0][3]), int(rows[0][4])
    overlap = min(end, REPSA_CDS[1]) - max(start, REPSA_CDS[0]) + 1
    assert overlap >= 0.8 * (REPSA_CDS[1] - REPSA_CDS[0] + 1), (start, end)
    lines = [l.rstrip("\n").split("\t") for l in open(os.path.join(psam2, "ICE.txt")) if l.strip()]
    ice = dict(zip([h.lstrip("#") for h in lines[0]], lines[1]))
    assert int(ice["ICEtot"]) >= 1 and "RepSAv2" in ice["ICEpfams"].split(","), ice


def test_ice_hmm_is_searched_against_proteins_with_the_documented_cutoff(psam2):
    """Patch 14: ICE.hmm is searched against the island's translated genes (targets are protein IDs of
    protein/protein.faa, not contigs), and every reported hit passes E <= 1e-5 per sequence and per domain."""
    domtbl = os.path.join(psam2, "protein", "pSAM2_ICE.domtbl")
    assert os.path.isfile(domtbl), sorted(os.listdir(os.path.join(psam2, "protein")))
    hits = [l.split() for l in open(domtbl) if l.strip() and not l.startswith("#")]
    assert hits, "no ICE.hmm hit"
    proteins = {l[1:].split()[0] for l in open(os.path.join(psam2, "protein", "protein.faa")) if l.startswith(">")}
    assert {h[0] for h in hits} <= proteins, {h[0] for h in hits} - proteins
    assert all(float(h[6]) <= CUTOFF and float(h[11]) <= CUTOFF for h in hits), [(h[0], h[6], h[11]) for h in hits]
    best = min(float(h[6]) for h in hits if h[3] == "RepSAv2")
    assert best <= 1e-100, best
