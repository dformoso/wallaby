"""Tests for wallaby.clonality diversity, strand balance, and allele-fraction tests."""
from wallaby.clonality import allele_fraction, binomial_two_sided_p, diversity_and_strand


def test_allele_fraction_classes():
    assert allele_fraction(15, 15)["clonality"] == "germline_like"
    assert allele_fraction(10, 40)["clonality"] == "clonal_somatic"
    assert allele_fraction(4, 96)["clonality"] == "subclonal"
    assert allele_fraction(2, 500)["clonality"] == "low_af_or_artifact"
    assert allele_fraction(0, 0)["vaf"] is None


def test_diversity_and_strand_balance():
    # 12 distinct fragments all on "+" strand => strongly strand-biased
    rows = [[0, f"r{i}", [[100 + i * 5, 200 + i * 5, 0, 0, "+"]], [[10 + i, 90 + i, 0, 0, "+"]], 2] for i in range(12)]
    res = diversity_and_strand(rows)
    assert res["distinct_human_starts"] == 12
    assert res["strand_biased"] is True
    assert res["strand_bias_p"] < 0.001
    # Duplicate row does not increase unique fragment count
    res_dup = diversity_and_strand(rows + [rows[0]])
    assert res_dup["distinct_human_starts"] == 12
    assert res_dup["dup_ratio"] > 1.0


def test_balanced_strands_not_flagged():
    assert binomial_two_sided_p(5, 10) > 0.9


def test_archive_cram_depth_returns_none(tmp_path):
    import json
    from wallaby.clonality import is_archive_cram, local_ref_depth

    cram = tmp_path / "SRR_TEST.wra.cram"
    cram.write_bytes(b"")
    cram.with_name("SRR_TEST.wra.json").write_text(json.dumps({"schema": 1, "reasons": {}}), encoding="utf-8")
    assert is_archive_cram(cram) is True
    assert local_ref_depth(cram, "chr1", 100) is None
    res = allele_fraction(10, None)
    assert res["vaf"] is None
    assert res["clonality"] == "unknown_archive_depth"


def test_round5_local_ref_depth_near_chrom_start_and_diversity_chrom_side(tmp_path):
    from types import SimpleNamespace
    import pytest
    from wallaby.clonality import local_ref_depth

    # [C4] Distinct donor chroms or swapped near/far do not collapse in diversity_and_strand
    mk = lambda chrom, s, e, st: SimpleNamespace(chrom=chrom, start=s, end=e, strand=st, primary=True)
    ev1 = SimpleNamespace(recipient=((mk("chr1", 100, 200, "+"),), ()), donor=((mk("DONOR_A", 50, 150, "+"),), ()))
    ev2 = SimpleNamespace(recipient=((mk("chr1", 100, 200, "+"),), ()), donor=((mk("DONOR_B", 50, 150, "+"),), ()))
    div = diversity_and_strand([ev1, ev2])
    assert div["distinct_donor_starts"] == 2 and div["dup_ratio"] == 1.0
    sw1 = [0, "a", [[100, 200, 0, 0, "+"]], [[50, 150, 0, 0, "+"]], 2]
    sw2 = [0, "b", [[50, 150, 0, 0, "+"]], [[100, 200, 0, 0, "+"]], 2]
    assert diversity_and_strand([sw1, sw2])["dup_ratio"] == 1.0

    # [C2] local_ref_depth counts reads spanning 1-based `pos` even when pos <= window
    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "edge.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        for nm, rstart, rlen in (("at_5", 2, 10), ("at_21_a", 18, 10), ("at_21_b", 19, 10), ("at_21_c", 20, 10)):
            a = pysam.AlignedSegment(out.header)
            a.query_name = nm
            a.reference_id = 0
            a.reference_start = rstart
            a.flag = 0
            a.mapping_quality = 60
            a.cigar = [(0, rlen)]
            a.query_sequence = "A" * rlen
            a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
            out.write(a)
    pysam.index(str(bam_p))
    assert local_ref_depth(bam_p, "chr1", pos=5, window=20) == 1
    assert local_ref_depth(bam_p, "chr1", pos=1, window=20) == 0


def test_l7_5_is_archive_cram_recognizes_nested_filter_reasons_beside_cram_and_wra_cram(tmp_path):
    import json
    from wallaby.clonality import is_archive_cram

    # Nested meta["filter"]["reasons"] beside plain .cram
    cram1 = tmp_path / "SRR11714478.cram"
    cram1.write_bytes(b"")
    (tmp_path / "SRR11714478.wra.json").write_text(
        json.dumps({"schema": 2, "filter": {"reasons": {"unmapped": 100}}}), encoding="utf-8"
    )
    assert is_archive_cram(cram1) is True

    # Nested meta["filter"]["reasons"] beside .wra.cram
    cram2 = tmp_path / "SRR11714479.wra.cram"
    cram2.write_bytes(b"")
    (tmp_path / "SRR11714479.wra.json").write_text(
        json.dumps({"schema": 2, "filter": {"reasons": {"split": 5}}}), encoding="utf-8"
    )
    assert is_archive_cram(cram2) is True

    # Unrelated .wra.json without reasons stays False
    cram3 = tmp_path / "SRR_RAW.cram"
    cram3.write_bytes(b"")
    (tmp_path / "SRR_RAW.wra.json").write_text(json.dumps({"schema": 2, "other": 1}), encoding="utf-8")
    assert is_archive_cram(cram3) is False


def test_l9_8_annotate_transfer_vaf_from_depth_track_with_min_ref_depth_guard(tmp_path):
    import gzip
    import json
    import struct
    from wallaby.clonality import annotate_transfer_vaf

    # Build a synthetic .wra.depth.gz for sample S1:
    # chr1 bin 0 (pos 1..1024): 200 reads * 150 bp / 1024 = ~29x depth (>= 8 -> emits VAF!)
    # chrX bin 0 (pos 1..1024): 0 reads = 0x depth (< 8 -> guarded, NO spurious vaf=1.0!)
    dp = tmp_path / "S1.wra.depth.gz"
    hdr = json.dumps({"bin_bp": 1024, "mean_read_len": 150.0, "chroms": [["chr1", 2], ["chrX", 2]]}) + "\n"
    raw = struct.pack("<HHHH", 200, 100, 0, 10)
    with gzip.open(dp, "wb") as fh:
        fh.write(hdr.encode("utf-8"))
        fh.write(raw)

    t_ok = {"id": 1, "chr": "chr1", "start": 400, "stop": 600, "samples": ["S1"], "fragments": 6, "breakpoint": {"recipient": 500}}
    t_zero = {"id": 2, "chr": "chrX", "start": 400, "stop": 600, "samples": ["S1"], "fragments": 6, "breakpoint": {"recipient": 500}, "vaf": 1.0}
    n = annotate_transfer_vaf([t_ok, t_zero], tmp_path)
    assert n == 1
    assert t_ok["vaf"] == round(6 / 29, 4)
    assert t_ok["clonality"] == "clonal_somatic"
    assert "vaf_depth_mismatch" not in t_ok
    assert "vaf" not in t_zero and "clonality" not in t_zero


def test_audit1_vaf_from_total_depth_genotype_likelihood_and_binom_sf(tmp_path):
    import gzip
    import json
    import struct
    from wallaby.clonality import annotate_transfer_vaf, binom_sf, genotype_likelihood, vaf_from_total_depth

    # Total-depth math avoids double-counting alt in denominator
    res = vaf_from_total_depth(10, 40)
    assert res["vaf"] == 0.25 and res["ref"] == 30 and res["total_depth"] == 40
    assert res["vaf_depth_mismatch"] is False
    # alt > total_depth clamps VAF to 1.0 and flags mismatch
    over = vaf_from_total_depth(25, 20)
    assert over["vaf"] == 1.0 and over["ref"] == 0 and over["vaf_depth_mismatch"] is True
    # annotate_transfer_vaf propagates vaf_depth_mismatch when alt > 1-kb binned total_depth
    dp = tmp_path / "S2.wra.depth.gz"
    hdr = json.dumps({"bin_bp": 1024, "mean_read_len": 150.0, "chroms": [["chr1", 2]]}) + "\n"
    with gzip.open(dp, "wb") as fh:
        fh.write(hdr.encode("utf-8"))
        fh.write(struct.pack("<HH", 100, 100))  # 100*150/1024 = 15x total depth
    t_over = {"id": 1, "chr": "chr1", "start": 400, "stop": 600, "samples": ["S2"], "fragments": 20, "breakpoint": {"recipient": 500}}
    assert annotate_transfer_vaf([t_over], tmp_path) == 1
    assert t_over["vaf"] == 1.0 and t_over["vaf_depth_mismatch"] is True

    # Diploid binomial genotype likelihood (Sniffles2-style)
    assert genotype_likelihood(0, 0) == ("./.", 0)
    gt_ref, gq_ref = genotype_likelihood(0, 30)
    gt_het, gq_het = genotype_likelihood(15, 15)
    gt_hom, gq_hom = genotype_likelihood(30, 0)
    assert gt_ref == "0/0" and gq_ref >= 50
    assert gt_het == "0/1" and gq_het >= 50
    assert gt_hom == "1/1" and gq_hom >= 50

    # Consolidated overflow-safe binom_sf
    assert 0.0 <= binom_sf(1500, 3000, 0.5) <= 1.0
    assert binom_sf(6, 6, 1.3 / 2.3) < 0.05 and binom_sf(5, 5, 1.3 / 2.3) >= 0.05


