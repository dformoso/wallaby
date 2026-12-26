"""Tests for wallaby.denovo library-free insertion-first clustering, CRAM streaming, and classification."""
import json
from pathlib import Path

import pytest

from wallaby.denovo import (
    _is_low_complexity,
    assemble_flanks,
    attach_external_hits,
    build_classifier_index,
    classify_contig,
    consensus_sequence,
    detect_q_mode,
    discover_from_bam,
    pair_break_clusters,
    parse_mmseqs_tsv,
    sites_to_loci,
    write_contigs_fasta,
)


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
    assert s["source"] == "assembled"
    assert s["supported_contig"] is True

    idx = build_classifier_index({"novel_te": inserted + "AAAAATTTTT", "other": "GGGGGGGGCCCCCCCCAAAA"}, k=17)
    cls = classify_contig(s["merged_contig"], idx, k=17)
    assert cls["status"] == "known_match"
    assert cls["top_hit"] == "novel_te"


def test_assemble_flanks_unmerged_still_returns_both():
    asm = assemble_flanks(["ACGT" * 6], ["GGCC" * 6], min_overlap=12)
    assert asm["merged"] is False
    assert len(asm["left_contig"]) == 24
    assert len(asm["right_contig"]) == 24
    assert asm["assembly_mode"] == "two_flank_stubs"


def test_consensus_085_095_and_low_complexity():
    # At depth 15, one error (14/15 = 93.3%) MUST NOT mask base to N
    seqs_15 = ["ACGTACGTACGTACGTACGT"] * 14 + ["TCGTACGTACGTACGTACGT"]
    cons, mean_agree, depth, mm_rate = consensus_sequence(seqs_15, return_stats=True)
    assert cons[0] == "A"
    assert depth == 15
    assert mean_agree > 0.99
    assert mm_rate > 0.0

    # At depth 20, one error (19/20 = 95%) passes; two errors (18/20 = 90%) masks to N
    seqs_20_bad = ["ACGTACGTACGTACGTACGT"] * 18 + ["TCGTACGTACGTACGTACGT"] * 2
    cons_20 = consensus_sequence(seqs_20_bad)
    assert cons_20[0] == "N"

    assert _is_low_complexity("AAAAAAAAAAAAAAAAAAAA") is True
    assert _is_low_complexity("ATATATATATATATATATAT") is True
    assert _is_low_complexity("ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC") is False


def test_deletion_allowed_when_overhang_differs_from_deleted_ref():
    # left_pos=1000, right_pos=1011 => tsd_bp = 1000 - 1011 + 1 = -10 (10 bp deletion)
    ins_left = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGC"
    ins_right = "CTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGA"
    left_clips = [("chr1", 1000, ins_left, 960 + i) for i in range(4)]
    right_clips = [("chr1", 1011, ins_right, 1011 + i) for i in range(4)]

    # When overhang differs from deleted reference, keep candidate!
    sites_keep = pair_break_clusters(
        left_clips, right_clips, min_reads=3, max_gap=30,
        ref_getter=lambda c, s, e: "TTTTTTTTTT",
    )
    assert len(sites_keep) == 1
    assert sites_keep[0]["tsd_bp"] == -10

    # When overhang matches deleted reference (pure host deletion), drop candidate!
    sites_drop = pair_break_clusters(
        left_clips, right_clips, min_reads=3, max_gap=30,
        ref_getter=lambda c, s, e: ins_left[:10],
    )
    assert sites_drop == []


def test_distinct_start_dedup_and_mate_bridged_assembly():
    left_seq = "ACGTTAGCGCTTAGCTAGGCTAGCATGG"
    bridge = "TAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTAGC"
    right_seq = "AGCGATCGTACGTTAGCTTAGCGCTTAG"
    # Identical (read_start, seq) repeated 5 times collapses to 1 -> fails min_reads=3
    dups_left = [("chr1", 1004, left_seq, 970)] * 5
    dups_right = [("chr1", 1001, right_seq, 1001)] * 5
    assert pair_break_clusters(dups_left, dups_right, min_reads=3) == []

    # Mate-anchored extension bridges non-overlapping stubs >~200 bp
    asm = assemble_flanks([left_seq], [right_seq], min_overlap=12, mate_seqs=[bridge])
    assert asm["merged"] is True
    assert asm["assembly_mode"] == "mate_bridged"


def test_detect_q_mode_and_mmseqs_roundtrip(tmp_path):
    cram = tmp_path / "S1.wra.cram"
    cram.write_bytes(b"")
    sc = tmp_path / "S1.wra.json"
    sc.write_text(json.dumps({"schema": 1, "q_mode": "drop", "reasons": {}}), encoding="utf-8")
    assert detect_q_mode(cram) == "drop"

    site = {
        "chr": "chr1", "left_pos": 1004, "right_pos": 1001, "tsd_bp": 4,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "ACGTTAGCGCTTAGCTAGGCTAGC", "right_contig": "GCTTAGCTAGGCTAGCATGGCCAA",
        "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAA", "merged": True, "overlap_bp": 16,
        "assembly_mode": "merged", "mean_agreement": 0.99, "max_depth": 4,
        "overhang_mismatch_rate": 0.01, "low_complexity": False, "consensus_ok": True,
        "supported_contig": True, "q_mode": "drop", "baseq_mean": None,
    }
    fa = write_contigs_fasta([site], tmp_path / "contigs.fa")
    assert fa.exists()
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(f"{site['contig_id']}\tIS26_custom\t98.5\t32\t1e-12\t65.0\n", encoding="utf-8")
    hits = parse_mmseqs_tsv(tsv)
    assert attach_external_hits([site], hits) == 1
    loci = sites_to_loci("S1", [site])
    assert loci[0]["source"] == "assembled"
    assert loci[0]["q_mode"] == "drop"
    assert loci[0]["junction_quality"]["baseq_mean"] is None
    assert loci[0]["viruses"] == {"IS26_custom": 8}


def test_discover_from_cram_requires_ref_and_streams_per_chrom(tmp_path):
    pysam = pytest.importorskip("pysam")
    with pytest.raises(ValueError, match="reference_fasta"):
        discover_from_bam(tmp_path / "fake.wra.cram")

    # Build a tiny reference + coordinate-sorted CRAM with sibling .wra.json (q_mode='drop')
    ref_fa = tmp_path / "ref.fa"
    ref_seq = "ACGT" * 250  # 1000 bp
    ref_fa.write_text(f">chr1\n{ref_seq}\n>chr2\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    inserted = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC"
    cram_path = tmp_path / "S2.wra.cram"
    cram_path.with_name("S2.wra.json").write_text(json.dumps({"schema": 1, "q_mode": "drop", "reasons": {}}), encoding="utf-8")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}, {"SN": "chr2", "LN": 1000}]}
    with pysam.AlignmentFile(str(cram_path), "wc", header=header, reference_filename=str(ref_fa)) as out:
        for i in range(4):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"L{i}"
            a.reference_id = 0
            a.reference_start = 460 + i  # ends at 500 + i -> keep within tol=3 at 500
            a.flag = 0
            a.mapping_quality = 60
            match_len = 500 - a.reference_start
            a.cigar = [(0, match_len), (4, 28)]
            a.query_sequence = ref_seq[a.reference_start:500] + inserted[:28]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
        for i in range(4):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"R{i}"
            a.reference_id = 0
            a.reference_start = 496  # 1-based start 497 => tsd = 500 - 497 + 1 = 4
            a.flag = 0
            a.mapping_quality = 60
            clip_len = 25 + i
            match_len = 40 + i
            a.cigar = [(4, clip_len), (0, match_len)]
            a.query_sequence = inserted[len(inserted) - clip_len:] + ref_seq[496:496 + match_len]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
        # Second chrom read to trigger per-chrom flush
        b = pysam.AlignedSegment(out.header)
        b.query_name = "C2"
        b.reference_id = 1
        b.reference_start = 100
        b.flag = 0
        b.mapping_quality = 60
        b.cigar = [(0, 40)]
        b.query_sequence = ref_seq[100:140]
        b.query_qualities = pysam.qualitystring_to_array("I" * 40)
        out.write(b)

    pysam.index(str(cram_path))
    sites = discover_from_bam(cram_path, reference_fasta=ref_fa, min_clip=15, min_reads=3)
    assert len(sites) == 1
    assert sites[0]["chr"] == "chr1"
    assert sites[0]["merged"] is True
    assert sites[0]["merged_contig"] == inserted
    assert sites[0]["q_mode"] == "drop"
    assert sites[0]["baseq_mean"] is None


def test_sites_to_loci_clamps_negative_tsd_microhomology():
    # [C1] Negative tsd_bp (host deletion) stays >= 0 in breakpoint microhomology
    site = {
        "chr": "chr1", "left_pos": 1000, "right_pos": 1024, "tsd_bp": -24,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "A" * 40, "right_contig": "C" * 40, "merged_contig": "G" * 60,
        "merged": True, "overlap_bp": 12, "assembly_mode": "merged", "mean_agreement": 0.99,
        "max_depth": 4, "overhang_mismatch_rate": 0.0, "low_complexity": False, "consensus_ok": True,
        "classification": {"status": "known_match", "top_hit": "VIRAL|X"},
    }
    loc = sites_to_loci("S1", [site])[0]
    assert all(bp["microhomology"] is None for bp in loc["breakpoints"])


def test_round3_denovo_c1_c2_c3_regressions():
    from wallaby.denovo import _overhang_matches_ref, assemble_flanks, pair_break_clusters

    # [C3] All-N reference must never match an overhang
    assert _overhang_matches_ref("ACGTACGTACGT", "NNNNNNNNNNNN") is False
    assert _overhang_matches_ref("ACGTACGTACGT", "ACGTACGTACGT") is True

    # [C2a] High-N consensus fails consensus_ok even when read agreement is 1.0
    left_clips = ["A" * 10 + "N" * 15] * 4
    right_clips = ["N" * 15 + "C" * 10] * 4
    asm = assemble_flanks(left_clips, right_clips, min_overlap=8)
    assert asm["consensus_ok"] is False

    # [C2b] Duplicate clip start positions (different overhang seqs) must not bypass min_reads; distinct starts succeed
    dup_l = [("chr1", 500, "ACGTACGTAGCTAGCTAGCTAACGTTGCA" + b, 460) for b in ("A", "C", "G", "T")]
    dup_r = [("chr1", 500, b + "TCGAAGCTAGCTAGCTAGCTACGTACGTA", 500) for b in ("A", "C", "G", "T")]
    assert pair_break_clusters(dup_l, dup_r, min_reads=3) == []
    ok_l = [("chr1", 500, "ACGTACGTAGCTAGCTAGCTAACGTTGCA", 460 + i) for i in range(4)]
    ok_r = [("chr1", 500, "TCGAAGCTAGCTAGCTAGCTACGTACGTA", 500 + i) for i in range(4)]
    assert len(pair_break_clusters(ok_l, ok_r, min_reads=3)) == 1

    # [C1a-b] Start is clamped >= 1 and reach is None when host-aligned lengths are absent
    edge_site = {
        "chr": "chr1", "left_pos": 10, "right_pos": 15, "tsd_bp": 0,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "A" * 40, "right_contig": "C" * 40, "merged_contig": "G" * 60,
        "merged": True, "overlap_bp": 12, "assembly_mode": "merged", "mean_agreement": 0.99,
        "max_depth": 4, "overhang_mismatch_rate": 0.0, "low_complexity": False, "consensus_ok": True,
        "classification": {"status": "known_match", "top_hit": "VIRAL|X"},
    }
    edge_loc = sites_to_loci("S1", [edge_site])[0]
    assert edge_loc["start"] == 1
    assert all(bp["reach"] is None for bp in edge_loc["breakpoints"])
    edge_site["left_host_len"], edge_site["right_host_len"] = 62, 58
    host_loc = sites_to_loci("S1", [edge_site])[0]
    assert [bp["reach"][0] for bp in host_loc["breakpoints"]] == [62, 58]

    # [C1] Host TSD (e.g. 26 bp) stays in assembly.tsd_bp and never triggers long_homology_cap via microhomology
    from wallaby.loci import Calling
    from wallaby.rank import rank_transfers
    edge_site["tsd_bp"] = 26
    tsd_loc = sites_to_loci("S1", [edge_site])[0]
    assert tsd_loc["assembly"]["tsd_bp"] == 26
    assert all(bp["microhomology"] is None for bp in tsd_loc["breakpoints"])
    tr = {
        "id": 1, "chr": "chr1", "start": tsd_loc["start"], "stop": tsd_loc["stop"], "samples": ["S1"], "n_samples": 1,
        "loci": [tsd_loc["key"]], "reads": tsd_loc["reads"], "fragments": tsd_loc["fragments"], "split": tsd_loc["split"],
        "discordant": 0, "score": tsd_loc["score"], "confidence": "medium", "donor": tsd_loc["donor"], "virus": "VIRAL|X",
        "viruses": tsd_loc["viruses"], "breakpoint": tsd_loc["breakpoints"][0], "joins": tsd_loc["breakpoints"],
        "source": "assembled", "assembly": tsd_loc["assembly"],
    }
    rank_transfers([tr], [tsd_loc], Calling(), 1, "VIRAL|X", {"alone": {"S1": 10}, "genome": 3.1e9, "reach": 1000}, {"VIRAL|X": "X"})
    assert not tr.get("long_homology_cap")
