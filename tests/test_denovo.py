"""Tests for wallaby.denovo library-free insertion-first clustering, assembly, and classification."""
from wallaby.denovo import assemble_flanks, build_classifier_index, classify_contig, pair_break_clusters


def test_pair_break_clusters_assembles_and_classifies():
    inserted = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC"
    left_clips = [("chr1", 1004, inserted[:28])] * 4
    right_clips = [("chr1", 1001, inserted[16:])] * 4
    sites = pair_break_clusters(left_clips, right_clips, min_reads=3, max_gap=20)
    assert len(sites) == 1
    s = sites[0]
    assert s["tsd_bp"] == 4
    assert s["merged"] is True
    assert s["merged_contig"] == inserted

    idx = build_classifier_index({"novel_te": inserted + "AAAAATTTTT", "other": "GGGGGGGGCCCCCCCCAAAA"}, k=17)
    cls = classify_contig(s["merged_contig"], idx, k=17)
    assert cls["status"] == "known_match"
    assert cls["top_hit"] == "novel_te"


def test_assemble_flanks_unmerged_still_returns_both():
    asm = assemble_flanks(["ACGT" * 6], ["GGCC" * 6], min_overlap=12)
    assert asm["merged"] is False
    assert len(asm["left_contig"]) == 24
    assert len(asm["right_contig"]) == 24
