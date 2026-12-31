"""Tests for wallaby.sentinel taxon-split organism-flank contamination sentinel."""
import pytest

from wallaby.sentinel import (
    _parse_crai,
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


def test_l9_4_scan_cram_unmapped_skips_mapped_anchors_and_reads_star_first(tmp_path):
    pysam = pytest.importorskip("pysam")
    marker = "ACGTACGTAGCTAGCTAGCTAACGTTGCAAGTCCATGCTAGCTAGGCTAA"
    human = "TTAGGCCTAGGCCTAGGCCTAGGCCTAGGCCTAGGCCTAGGCCTAGGCCT"
    bam_p = tmp_path / "S2.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 500}, {"SN": "chr2", "LN": 500}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        # 40 chr1 mapped human anchors with mate_is_unmapped + 40 chr1 unmapped mates
        for i in range(40):
            m = pysam.AlignedSegment(out.header)
            m.query_name = f"p{i}"
            m.reference_id = 0
            m.reference_start = 10 + i
            m.flag = 0x1 | 0x8  # mapped anchor, mate unmapped!
            m.mapping_quality = 60
            m.cigar = [(0, len(human))]
            m.query_sequence = human
            m.query_qualities = pysam.qualitystring_to_array("I" * len(human))
            out.write(m)
            u = pysam.AlignedSegment(out.header)
            u.query_name = f"p{i}"
            u.reference_id = 0
            u.reference_start = 10 + i
            u.flag = 0x1 | 0x4
            u.query_sequence = human
            u.query_qualities = pysam.qualitystring_to_array("I" * len(human))
            out.write(u)
        # 10 unmapped-unmapped (*) foreign reads at the tail
        for i in range(10):
            s = pysam.AlignedSegment(out.header)
            s.query_name = f"star{i}"
            s.reference_id = -1
            s.reference_start = -1
            s.flag = 0x1 | 0x4 | 0x8
            s.query_sequence = marker
            s.query_qualities = pysam.qualitystring_to_array("I" * len(marker))
            out.write(s)
    pysam.index(str(bam_p))

    idx = build_index({"oral_flora": [marker]}, k=21)
    # Budget of 20 would previously exhaust on chr1 mapped anchors + chr1 mates and miss all 10 '*' reads!
    rep = scan_cram_unmapped(bam_p, idx, k=21, max_reads=20)
    assert rep["checked"] == 20
    assert rep["species"]["oral_flora"]["reads"] == 10
    assert rep["species"]["oral_flora"]["risk"] == "high"


def test_l9_4_indexed_cram_crai_multi_container_star_and_chrom_sampling(tmp_path):
    """Real indexed CRAM v3 (.cram + .crai) must bypass htslib's single-slice fetch('*') quirk
    and zero-count get_index_statistics() to sample both early '*' containers and chr1/chr2 mates."""
    import shutil
    import subprocess
    pysam = pytest.importorskip("pysam")
    if not shutil.which("samtools"):
        pytest.skip("samtools required for multi-container CRAM test")

    marker_star = "ACGTACGTAGCTAGCTAGCTAACGTTGCAAGTCCATGCTAGCTAGGCTAA"
    marker_chr2 = "GCTAGCATGCTACGATCGTTAGCGTAAGCTTGGCCAATTCCGGATATCGA"
    human = "A" * 50
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 600 + "\n>chr2\n" + "C" * 600 + "\n", encoding="utf-8")
    pysam.faidx(str(ref))

    bam_p = tmp_path / "multi.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 600}, {"SN": "chr2", "LN": 600}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        for i in range(40):
            m = pysam.AlignedSegment(out.header)
            m.query_name = f"c1_{i}"
            m.reference_id = 0
            m.reference_start = 10 + i
            m.flag = 0x1 | 0x8
            m.mapping_quality = 60
            m.cigar = [(0, 50)]
            m.query_sequence = human
            m.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(m)
            u = pysam.AlignedSegment(out.header)
            u.query_name = f"c1_{i}"
            u.reference_id = 0
            u.reference_start = 10 + i
            u.flag = 0x1 | 0x4
            u.query_sequence = human
            u.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(u)
        for i in range(25):
            u2 = pysam.AlignedSegment(out.header)
            u2.query_name = f"c2_{i}"
            u2.reference_id = 1
            u2.reference_start = 10 + i
            u2.flag = 0x1 | 0x4
            u2.query_sequence = marker_chr2
            u2.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(u2)
        # 4 distinct '*' containers (25 reads/container = 100): container 0 has marker_star, containers 1..3 have plain DNA
        for i in range(100):
            s = pysam.AlignedSegment(out.header)
            s.query_name = f"star_{i:03d}"
            s.reference_id = -1
            s.reference_start = -1
            s.flag = 0x1 | 0x4 | 0x8
            s.query_sequence = marker_star if i < 25 else human
            s.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(s)

    cram_p = tmp_path / "multi.wra.cram"
    subprocess.run(
        [
            "samtools", "view", "-C", "-T", str(ref),
            "--output-fmt-option", "version=3.1",
            "--output-fmt-option", "seqs_per_slice=25",
            "--output-fmt-option", "slices_per_container=1",
            "-o", str(cram_p), str(bam_p),
        ],
        check=True,
    )
    subprocess.run(["samtools", "index", str(cram_p)], check=True)

    # Confirm multi-container CRAM actually triggers htslib's single-slice fetch('*') & zero-stat quirks
    all_off, star_off, rid_counts = _parse_crai(tmp_path / "multi.wra.cram.crai")
    assert len(star_off) >= 3
    assert set(rid_counts.keys()) == {0, 1}

    idx = build_index({"oral_flora": [marker_star], "vector": [marker_chr2]}, k=21)
    rep = scan_cram_unmapped(cram_p, idx, reference_fasta=ref, k=21, max_reads=80)
    assert rep["checked"] == 80
    assert rep["species"]["oral_flora"]["reads"] >= 10
    assert rep["species"]["vector"]["reads"] >= 8



