"""Tests for wallaby.sentinel organism-flank contamination sentinel."""
from wallaby.sentinel import annotate_contamination, build_index, scan_reads, species_of_donor


def test_sentinel_detects_bulk_organism_and_flags_transfer():
    mouse_seq = "ACGTACGTAGCTAGCTAGCTAACGTTGCAAGTCCATGCTAGCTAGGCTAA"
    yeast_seq = "GGTACCATAGCGTTGACGTACGTTGACCGGTACGTAGCGTAAGCTTACCG"
    idx = build_index({"mouse": [mouse_seq], "yeast": [yeast_seq]}, k=21)
    # 30 mouse reads out of 100 => 30% => high risk
    reads = [mouse_seq] * 30 + ["TTTTTTTTTTCCCCCCCCCCAAAAAAAAAAGGGGGGGGGG"] * 70
    rep = scan_reads(reads, idx, k=21)
    assert rep["species"]["mouse"]["risk"] == "high"
    assert "yeast" not in rep["species"]

    contigs = [{"name": "IAP_MIA14", "label": "IAP (MIA14)", "kind": "transposon", "info": {"Organism": "Mus musculus"}}]
    transfers = [{"id": 1, "virus": "IAP_MIA14", "samples": ["S1"], "flags": []}]
    assert species_of_donor("IAP (MIA14)", contigs[0]["info"]) == "mouse"
    assert annotate_contamination(transfers, {"S1": rep}, contigs) == 1
    assert any(f["code"] == "organism_background" for f in transfers[0]["flags"])
