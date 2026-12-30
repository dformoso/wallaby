"""Tests for wallaby.sentinel taxon-split organism-flank contamination sentinel."""
import pytest

from wallaby.sentinel import (
    annotate_contamination,
    build_index,
    is_expected_flora,
    scan_cram_unmapped,
    scan_reads,
    species_of_donor,
)


def test_sentinel_detects_bulk_organism_and_flags_transfer():
    mouse_seq = "ACGTACGTAGCTAGCTAGCTAACGTTGCAAGTCCATGCTAGCTAGGCTAA"
    yeast_seq = "GGTACCATAGCGTTGACGTACGTTGACCGGTACGTAGCGTAAGCTTACCG"
    idx = build_index({"mouse": [mouse_seq], "yeast": [yeast_seq]}, k=21)
    reads = [mouse_seq] * 30 + ["TTTTTTTTTTCCCCCCCCCCAAAAAAAAAAGGGGGGGGGG"] * 70
    rep = scan_reads(reads, idx, k=21)
    assert rep["species"]["mouse"]["risk"] == "high"
    assert "yeast" not in rep["species"]

    contigs = [{"name": "IAP_MIA14", "label": "IAP (MIA14)", "kind": "transposon", "info": {"Organism": "Mus musculus"}}]
    transfers = [{"id": 1, "virus": "IAP_MIA14", "samples": ["S1"], "flags": []}]
    assert species_of_donor("IAP (MIA14)", contigs[0]["info"]) == "mouse"
    assert annotate_contamination(transfers, {"S1": rep}, contigs) == 1
    assert any(f["code"] == "organism_background" for f in transfers[0]["flags"])


def test_sentinel_splits_bacteria_buckets_and_separates_expected_flora():
    assert species_of_donor("IS6110", {"Organism": "Mycobacterium tuberculosis"}) == "intracellular"
    assert species_of_donor("CTnDOT", {"Organism": "Bacteroides thetaiotaomicron"}) == "mucosal_gut"
    assert species_of_donor("ISFn1", {"Organism": "Fusobacterium nucleatum"}) == "oral_flora"
    assert species_of_donor("Ralstonia_marker", {"Organism": "Ralstonia pickettii"}) == "kitome_reagent"
    assert species_of_donor("Tn10", {"Organism": "Escherichia coli"}) == "enterobacterales"

    assert is_expected_flora("oral_flora", {"tissue": "saliva"}) is True
    assert is_expected_flora("oral_flora", {"tissue": "whole blood"}) is False
    assert is_expected_flora("mucosal_gut", {"tissue": "colon biopsy"}) is True
    assert is_expected_flora("intracellular", {"disease": "Chlamydia infection"}) is True

    contigs = [{"name": "ISFn1", "label": "ISFn1", "kind": "bacterial_te", "info": {"Organism": "Fusobacterium nucleatum"}}]
    rep = {"checked": 100, "k": 21, "species": {"oral_flora": {"reads": 20, "checked": 100, "fraction": 0.2, "risk": "high"}}}

    # Expected flora in saliva emits flora_chimera_risk only (no organism_background)
    tr_saliva = [{"id": 1, "virus": "ISFn1", "samples": ["S_SAL"], "flags": []}]
    annotate_contamination(tr_saliva, {"S_SAL": rep}, contigs, sample_meta={"S_SAL": {"tissue": "saliva"}})
    codes_sal = {f["code"] for f in tr_saliva[0]["flags"]}
    assert "flora_chimera_risk" in codes_sal and "organism_background" not in codes_sal
    assert tr_saliva[0]["contamination"][0]["role"] == "expected_flora"

    # Same bacteria in blood emits unexpected organism_background
    tr_blood = [{"id": 2, "virus": "ISFn1", "samples": ["S_BLD"], "flags": []}]
    annotate_contamination(tr_blood, {"S_BLD": rep}, contigs, sample_meta={"S_BLD": {"tissue": "whole blood"}})
    codes_bld = {f["code"] for f in tr_blood[0]["flags"]}
    assert "organism_background" in codes_bld
    assert tr_blood[0]["contamination"][0]["role"] == "unexpected_kitome"

    # Legacy "bacteria" key still maps cleanly to split bucket
    tr_legacy = [{"id": 3, "virus": "ISFn1", "samples": ["S_BLD"], "flags": []}]
    rep_legacy = {"checked": 100, "k": 21, "species": {"bacteria": {"reads": 15, "checked": 100, "fraction": 0.15, "risk": "high"}}}
    annotate_contamination(tr_legacy, {"S_BLD": rep_legacy}, contigs)
    assert any(f["code"] == "organism_background" for f in tr_legacy[0]["flags"])


def test_scan_cram_unmapped(tmp_path):
    pysam = pytest.importorskip("pysam")
    marker = "ACGTACGTAGCTAGCTAGCTAACGTTGCAAGTCCATGCTAGCTAGGCTAA"
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "NNNN" * 50 + "\n", encoding="utf-8")
    pysam.faidx(str(ref))
    cram = tmp_path / "S1.wra.cram"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}]}
    with pysam.AlignmentFile(str(cram), "wc", header=header, reference_filename=str(ref)) as out:
        for i in range(30):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"u{i}"
            r.flag = 0x4
            r.query_sequence = marker
            r.query_qualities = pysam.qualitystring_to_array("I" * len(marker))
            out.write(r)
    idx = build_index({"oral_flora": [marker]}, k=21)
    rep = scan_cram_unmapped(cram, idx, reference_fasta=ref, k=21, max_reads=100)
    assert rep["checked"] == 30
    assert rep["species"]["oral_flora"]["risk"] == "high"


def test_round3_sentinel_specific_elements_before_catchall():
    for name in ("IS605", "IS4351", "Tn1546"):
        assert species_of_donor(name, {}) == "mucosal_gut", name
    for name in ("Tn551", "Tn554", "IS1595"):
        assert species_of_donor(name, {}) == "gram_pos", name
    assert species_of_donor("Tn10", {}) == "enterobacterales"
    # L2-18: generic unannotated IS/Tn elements (e.g. Vibrio Tn6677_VchCAST) must not be blindly routed to enterobacterales
    assert species_of_donor("Tn6677_VchCAST", {"Organism": "Vibrio cholerae"}) is None
    assert species_of_donor("IS1234", {}) is None


def test_l7_6_lab_vector_and_univec_priority_over_organism_patterns():
    # Lab vector contigs mentioning E. coli / yeast / UniVec must route to "vector", never enterobacterales/yeast
    assert species_of_donor("pUC19", {"Organism": "Escherichia coli", "sub_kind": "lab_vector"}) == "vector"
    assert species_of_donor("YCp50", {"Organism": "Saccharomyces cerevisiae", "sub_kind": "lab_vector"}) == "vector"
    assert species_of_donor("pBR322 cloning vector", {"Organism": "Escherichia coli"}) == "vector"
    assert species_of_donor("gnl|uv|J01636.1:1-4000", {"Description": "Enterobacteria phage lambda"}) == "vector"
    # Genuine bacterial MGEs without vector markers keep their organism bucket
    assert species_of_donor("Tn10", {"Organism": "Escherichia coli"}) == "enterobacterales"

