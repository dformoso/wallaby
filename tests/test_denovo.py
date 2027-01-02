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
        "left_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTG",
        "right_contig": "CTAGCATGGCCAATTGCTAGCGATCGTACGTTA",
        "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTA", "merged": True, "overlap_bp": 16,
        "assembly_mode": "merged", "mean_agreement": 0.99, "max_depth": 4,
        "overhang_mismatch_rate": 0.01, "low_complexity": False, "consensus_ok": True,
        "supported_contig": True, "q_mode": "drop", "baseq_mean": None,
    }
    fa = write_contigs_fasta([site], tmp_path / "contigs.fa")
    assert fa.exists()
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(f"{site['contig_id']}\tIS26_custom\t98.5\t52\t1e-16\t88.0\t1\t52\t52\t120\t171\n", encoding="utf-8")
    hits = parse_mmseqs_tsv(tsv)
    assert attach_external_hits([site], hits) == 1
    loci = sites_to_loci("S1", [site])
    assert loci[0]["source"] == "assembled"
    assert loci[0]["q_mode"] == "drop"
    assert loci[0]["junction_quality"]["baseq_mean"] is None
    assert loci[0]["viruses"] == {"IS26_custom": 8}
    assert loci[0]["donor"] == [120, 171]
    bps = {bp["flank"]: bp for bp in loci[0]["breakpoints"]}
    assert bps["L"]["donor"] == 120 and bps["L"]["orientation"] == "+"
    assert bps["R"]["donor"] == 171 and bps["R"]["orientation"] == "+"


def test_calibrated_low_complexity_and_mmseqs_gates(tmp_path):
    # Microsatellites and elevated sliding-window SDUST are rejected
    assert _is_low_complexity("ATAT" * 15) is True
    assert _is_low_complexity("TGGTGATGGTGAGGATGGTGGTTGGTGGTGATGGTGATTGTAATG" * 2) is True
    assert _is_low_complexity("CCTT" * 15) is True
    # High-complexity 300 bp sequence passes (would fail naive whole-contig DUST >= 2.0 at >258 bp)
    complex_300 = (
        "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGT"
        "GGATCCAGTCATGCTACGTAGCTTCCGATAGCAATGGCTACCTGACGTTA"
        "TCAGTCGATGCAGCTTACGGTCAATGCTAGTCACGATGGATCCTAGCATG"
        "CAGTAGCTAGTCCTAGACGTTACGTAGCATGGCTAGTCGATCAATGCTAG"
        "GCTAGCATGCTACGTTGCAATCGATGCTAGGCTACGATCATGGTCAGCTA"
        "TGCATGCTACGTAGCTTGGCATGCATAGCTGACGTAGCTTACGATGGCAA"
    )
    assert _is_low_complexity(complex_300) is False
    # GC-rich KSHV-like 60 bp sequence (H2 ~ 2.78) passes (would fail naive H2 < 3.0)
    kshv_gc = "CCTGCGGCGCCTCCCGCCCGGGCATGGGGCCGCGCGCCGCACGTAGCTGCAATGGCGTAC"
    assert _is_low_complexity(kshv_gc) is False

    # parse_mmseqs_tsv rejects short/weak/high-E/human-competing hits, accepts real hits
    tsv = tmp_path / "adv.tsv"
    tsv.write_text("\n".join([
        "q_short\tVIRAL|A\t95.0\t35\t1e-9\t65.0",
        "q_lowbits\tVIRAL|B\t90.0\t45\t1e-8\t55.0",
        "q_highev\tVIRAL|C\t88.0\t45\t1e-5\t62.0",
        "q_hcomp\tVIRAL|D\t92.0\t50\t1e-12\t78.0",
        "q_hcomp\tHUMAN_SELF|rmsk|Alu\t90.0\t48\t1e-10\t70.0",
        "q_6col\tVIRAL|E\t92.0\t50\t1e-12\t80.0",
        "q_stub\tVIRAL|F\t94.0\t52\t1e-14\t84.0\t1\t52\t121\t400\t451",
        "q_lowcov\tVIRAL|G\t95.0\t52\t1e-12\t80.0\t1\t52\t200\t10\t61",
    ]) + "\n", encoding="utf-8")
    hits = parse_mmseqs_tsv(tsv)
    assert set(hits) == {"q_6col", "q_stub", "q_lowcov"}

    # 6-col hit without target coords gets donor=None and locus donor=[0,0] (no fake 1..contig_len)
    s_6col = {
        "contig_id": "q_6col", "chr": "chr1", "left_pos": 500, "right_pos": 497, "tsd_bp": 4,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC",
        "right_contig": "TAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTAGCA",
        "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTAGCA",
        "merged": True, "low_complexity": False, "consensus_ok": True, "supported_contig": True,
    }
    assert attach_external_hits([s_6col], hits) == 1
    loc_6 = sites_to_loci("S1", [s_6col])[0]
    assert loc_6["donor"] == [0, 0]
    assert all(bp["donor"] is None and bp["orientation"] is None for bp in loc_6["breakpoints"])

    # Unmerged stub: 52 bp hit on 60 bp left flank passes flank-aware qcov (52/60 >= 0.45) even though 52/121 < 0.45
    s_stub = {
        **s_6col, "contig_id": "q_stub", "merged": False, "merged_contig": "",
        "left_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTAGCAATGCA",
        "right_contig": "GGATCCAGTCATGCTACGTAGCTTCCGATAGCAATGGCTACCTGACGTTATCAGTCGATG",
    }
    assert attach_external_hits([s_stub], hits) == 1
    loc_stub = sites_to_loci("S1", [s_stub])[0]
    bps_stub = {bp["flank"]: bp for bp in loc_stub["breakpoints"]}
    assert bps_stub["L"]["donor"] == 400 and bps_stub["R"]["donor"] is None

    # Low coverage on merged contig (52 / 200 = 0.26 < 0.50) is rejected
    s_lc = {**s_6col, "contig_id": "q_lowcov", "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGC" * 5}
    assert attach_external_hits([s_lc], hits) == 0
    assert s_lc["classification"]["status"] == "novel_or_unclassified"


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


def test_l2_14_denovo_reach_no_reverse_merge_20n_spacer_and_clip_end_guard(tmp_path):
    # 1. Reverse-order overlap (right_cons suffix == left_cons prefix) must NOT produce an inverted merged contig
    left_c = "ACGTTAGCGCTTAGCTAGGCTAGCATGG"
    right_c = "TTGGCCAATTGCTAGCACGTTAGCGCTT"  # suffix "ACGTTAGCGCTT" (12 bp) matches prefix of left_c
    asm = assemble_flanks([left_c], [right_c], min_overlap=12)
    assert asm["merged"] is False and asm["assembly_mode"] == "two_flank_stubs"

    # 2. Unmerged stub spacer is 20 N's in write_contigs_fasta
    stub_site = {
        "contig_id": "stub1", "chr": "chr1", "left_pos": 1000, "right_pos": 1004, "tsd_bp": 4,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "A" * 55, "right_contig": "C" * 55, "merged_contig": "", "merged": False,
        "left_host_len": 70, "right_host_len": 65,
        "classification": {"status": "known_match", "top_hit": "VIRAL|Z", "qstart": 1, "qend": 55, "qlen": 130, "tstart": 200, "tend": 254},
    }
    fa = write_contigs_fasta([stub_site], tmp_path / "stubs.fa")
    fasta_txt = fa.read_text(encoding="utf-8")
    assert ("A" * 55 + "N" * 20 + "C" * 55) in fasta_txt

    # 3. sites_to_loci requires <=2 bp from clip boundary before assigning left_donor/right_donor
    loc_left_only = sites_to_loci("S1", [stub_site])[0]
    bps_lo = {bp["flank"]: bp for bp in loc_left_only["breakpoints"]}
    assert bps_lo["L"]["donor"] == 200 and bps_lo["R"]["donor"] is None
    assert bps_lo["L"]["reach"] == [70, 55] and bps_lo["R"]["reach"] == [65, 55]

    internal_site = {
        **stub_site, "merged": True, "merged_contig": "G" * 80,
        "classification": {"status": "known_match", "top_hit": "VIRAL|Z", "qstart": 15, "qend": 65, "qlen": 80, "tstart": 300, "tend": 350},
    }
    loc_int = sites_to_loci("S1", [internal_site])[0]
    assert all(bp["donor"] is None and bp["orientation"] is None for bp in loc_int["breakpoints"])

    # 4. discover_from_bam populates left_host_len and right_host_len automatically
    pysam = pytest.importorskip("pysam")
    ref_fa = tmp_path / "ref2.fa"
    ref_seq = "ACGT" * 250
    ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))
    inserted = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC"
    bam_p = tmp_path / "hostlen.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        for i in range(4):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"L{i}"
            a.reference_id = 0
            a.reference_start = 440 + i
            a.flag = 0
            a.mapping_quality = 60
            a.cigar = [(0, 500 - a.reference_start), (4, 28)]
            a.query_sequence = ref_seq[a.reference_start:500] + inserted[:28]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
        for i in range(4):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"R{i}"
            a.reference_id = 0
            a.reference_start = 496
            a.flag = 0
            a.mapping_quality = 60
            clip_len = 25 + i
            match_len = 50 + i
            a.cigar = [(4, clip_len), (0, match_len)]
            a.query_sequence = inserted[len(inserted) - clip_len:] + ref_seq[496:496 + match_len]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
    found = discover_from_bam(bam_p, reference_fasta=ref_fa, min_clip=15, min_reads=3)
    assert len(found) == 1
    assert found[0]["left_host_len"] == 60 and found[0]["right_host_len"] == 53
    loc_bam = sites_to_loci("S1", found)[0]
    bps_bam = {bp["flank"]: bp for bp in loc_bam["breakpoints"]}
    assert bps_bam["L"]["reach"][0] == 60 and bps_bam["R"]["reach"][0] == 53


def test_l7_4_denovo_mmseqs_reverse_qstart_sets_minus_strand():
    from wallaby.denovo import sites_to_loci

    site = {
        "chr": "chr1", "pos": 1000, "left_pos": 1000, "right_pos": 1005,
        "left_clips": 5, "right_clips": 5, "total_clips": 10, "left_contig": "A" * 55, "right_contig": "C" * 55,
        "left_host_len": 70, "right_host_len": 65,
        "merged": True, "merged_contig": "G" * 80,
        "classification": {
            "status": "known_match", "top_hit": "VIRAL|REV",
            "qstart": 80, "qend": 1, "qlen": 80, "tstart": 300, "tend": 380,
        },
    }
    loc = sites_to_loci("S1", [site])[0]
    bps = {bp["flank"]: bp for bp in loc["breakpoints"]}
    assert bps["L"]["orientation"] == "-" and bps["R"]["orientation"] == "-"
    assert bps["L"]["donor"] == 380 and bps["R"]["donor"] == 300


def test_l9_9_denovo_tandem_satellite_per_flank_n_and_longer_unmerged_stub():
    from wallaby.denovo import _is_low_complexity, assemble_flanks, sites_to_loci

    # 1. Period-5/10 HSATII tandem satellite rejected by _is_low_complexity
    hsatii = "AATGGAATCA" * 6
    assert _is_low_complexity(hsatii) is True
    telomere = "TTAGGG" * 8
    assert _is_low_complexity(telomere) is True

    # 2. Per-flank N-fraction rejects an N-heavy stub even when the other flank is long & clean
    clean_flank = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTAGCTTCCGATAGCAATGGCTACCTGACGTTATCAGTCGATGCAGCTTACGGT"
    n_heavy_flank = "ACGT" + "N" * 20 + "TGCA"
    asm = assemble_flanks([clean_flank], [n_heavy_flank], min_overlap=12)
    assert asm["merged"] is False
    assert asm["consensus_ok"] is False

    # 3. sites_to_loci selects the LONGER unmerged flank so contig_len matches len(contig_seq)
    short_l = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCC"  # 30 bp
    long_r = "GGATCCAGTCATGCTACGTAGCTTCCGATAGCAATGGCTACCTGACGTTATCAGTCGATGCAGCTTACGGTCAATGCTAGTCACGATGGATCCTAGCATG"  # 100 bp
    site = {
        "chr": "chr1", "left_pos": 1004, "right_pos": 1001, "tsd_bp": 4,
        "left_clips": 5, "right_clips": 5, "total_clips": 10, "distinct_starts": 10,
        "left_contig": short_l, "right_contig": long_r, "merged_contig": "", "merged": False,
        "assembly_mode": "two_flank_stubs", "low_complexity": False, "consensus_ok": True, "supported_contig": True,
    }
    loc = sites_to_loci("S1", [site])[0]
    assert loc["assembly"]["contig_len"] == len(long_r)
    assert loc["assembly"]["contig_seq"] == long_r


def test_parse_mmseqs_tsv_min_qcov_and_human_veto(tmp_path):
    from wallaby.denovo import parse_mmseqs_tsv

    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        "\n".join([
            # Short 73/1634 (4.5%) foreign stub -> dropped when min_qcov=0.50
            "stub_only\tDFAM_EUK|DF000003087\t89.0\t73\t1e-18\t95\t1\t73\t1634\t980\t1051",
            # Partial HUMAN_SELF| hit still vetoes foreign hit even when qcov < 0.50
            "vetoed\tHUMAN_SELF|AluY\t96.0\t80\t1e-30\t140\t1\t80\t300\t1\t80",
            "vetoed\tDFAM_EUK|GOOD\t95.0\t200\t1e-50\t155\t1\t200\t300\t1\t200",
            # High-qcov foreign hit with no human veto survives
            "good\tVIRAL|REAL\t96.0\t200\t1e-60\t320\t1\t200\t260\t10\t209",
        ]) + "\n",
        encoding="utf-8",
    )
    hits_loose = parse_mmseqs_tsv(tsv, min_qcov=0.0)
    assert "stub_only" in hits_loose and "good" in hits_loose and "vetoed" not in hits_loose
    hits_strict = parse_mmseqs_tsv(tsv, min_qcov=0.50)
    assert "stub_only" not in hits_strict
    assert "vetoed" not in hits_strict
    assert hits_strict["good"]["target"] == "VIRAL|REAL"


def test_parse_mmseqs_tsv_circular_merge_and_disjoint_human_veto(tmp_path):
    from wallaby.denovo import parse_mmseqs_tsv

    tsv = tmp_path / "circ_chim.tsv"
    tsv.write_text(
        "\n".join([
            # Circularly split HBV (two ~43% HSPs across origin -> merged ~86% qcov & summed bits!)
            "hbv_circ\tVIRAL|NC_003977.2\t97.1\t431\t1e-180\t680\t55\t485\t1012\t2782\t3179",
            "hbv_circ\tVIRAL|NC_003977.2\t98.1\t437\t1e-190\t710\t518\t954\t1012\t30\t473",
            # Chimeric AluY (1..280) + HBV (281..480): disjoint HUMAN_SELF| must NOT veto HBV!
            "chim_disjoint\tHUMAN_SELF|AluY\t100.0\t280\t1e-141\t503\t1\t280\t480\t1\t280",
            "chim_disjoint\tVIRAL|NC_003977.2\t100.0\t200\t1e-100\t358\t281\t480\t480\t100\t299",
            # Overlapping HUMAN_SELF| MUST still veto foreign hit!
            "chim_overlap\tHUMAN_SELF|AluY\t96.0\t180\t1e-80\t300\t100\t279\t480\t1\t180",
            "chim_overlap\tDFAM_EUK|FP_TE\t94.0\t200\t1e-70\t310\t90\t289\t480\t1\t200",
        ]) + "\n",
        encoding="utf-8",
    )
    hits = parse_mmseqs_tsv(tsv, min_qcov=0.50)
    assert hits["hbv_circ"]["target"] == "VIRAL|NC_003977.2"
    assert hits["hbv_circ"]["merged_qspan"] == 868
    assert hits["hbv_circ"]["bits"] == 1390.0
    assert hits["chim_disjoint"]["target"] == "VIRAL|NC_003977.2"
    assert "chim_overlap" not in hits


def test_is_low_complexity_length_aware_homopolymer():
    # Short-read stub (<100 bp) still rejects T*8 homopolymer
    assert _is_low_complexity("ACGTACGTTTTTTTTTACGTACGTACG") is True
    # High-complexity >=150 bp sequence with a single T*12 (like real ONT HBV clip) passes
    complex_body = (
        "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGT"
        "GGATCCAGTCATGCTACGTAGCTTCCGATAGCAATGGCTACCTGACGTTA"
        "TCAGTCGATGCAGCTTACGGTCAATGCTAGTCACGATGGATCCTAGCATG"
        "CAGTAGCTAGTCCTAGACGTTACGTAGCATGGCTAGTCGATCAATGCTAG"
    )
    assert _is_low_complexity(complex_body[:31] + ("T" * 12) + complex_body[31:]) is False
    # >=150 bp sequence with >=25 bp homopolymer is still rejected
    assert _is_low_complexity(complex_body[:31] + ("A" * 26) + complex_body[31:]) is True


def test_l3_pair_break_clusters_max_cluster_size_deterministic():
    l_clips = [("chr1", 500, ("ACGT" * 10) + ("T" * (i % 15)) + f"{'AG'[i % 2]}", 400 + i) for i in range(120)]
    r_clips = [("chr1", 500, ("TGCA" * 10) + ("C" * (i % 15)) + f"{'CT'[i % 2]}", 500 + i) for i in range(120)]
    # Make sequences distinct across all 120 reads
    l_clips = [("chr1", 500, f"{'ACGT' * 10}{'ATCG'[i % 4]}{'GCTA'[(i // 4) % 4]}{'TACG'[(i // 16) % 4]}{'CAGT'[(i // 64) % 4]}", 400 + i) for i in range(120)]
    r_clips = [("chr1", 500, f"{'TGCA' * 10}{'GCTA'[i % 4]}{'ACGT'[(i // 4) % 4]}{'CGTA'[(i // 16) % 4]}{'TCAG'[(i // 64) % 4]}", 500 + i) for i in range(120)]
    s1 = pair_break_clusters(l_clips, r_clips, min_reads=3, max_cluster_size=20)
    s2 = pair_break_clusters(list(reversed(l_clips)), list(reversed(r_clips)), min_reads=3, max_cluster_size=20)
    assert s1 == s2
    assert len(s1) == 1
    assert s1[0]["left_clips"] == 20 and s1[0]["right_clips"] == 20
    assert s1[0]["left_raw_clips"] == 120 and s1[0]["right_raw_clips"] == 120
    assert s1[0]["raw_total_clips"] == 240
    assert s1[0]["cluster_capped"] is True




