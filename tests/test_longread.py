"""Tests for wallaby.longread (MM/ML 5mC CpG forward/reverse orientation, real minimap2 -y round-trip, Hi-C hook, ROI slice)."""
import array
import shutil
import subprocess

import pytest

from wallaby.longread import (
    align_long_reads,
    build_align_cmd,
    call_insertions_from_bam,
    encode_cpg_bins,
    extract_5mc_cpg_positions,
    is_cpg_island,
    score_hic_cis_support,
)


def _revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def test_extract_5mc_cpg_excludes_bacterial_6ma_and_4mc_and_handles_reverse_strand():
    # Original 5'->3' read contains two CpG Cs (idx 0 and idx 6) and a non-CpG C (idx 4) and an A (idx 2)
    orig = "CGATCTCGGTAA"
    # MM entries: A+a (6mA bacterial - skip), C+21839 (4mC bacterial - skip), C+m (5mC - keep CpG only)
    mm = "A+a.,0;C+21839.,0;C+m.,0,0,0;"
    # ML: A+a=250, C+21839=240, C+m=[230 (CpG@0), 200 (non-CpG@4), 210 (CpG@6)]
    ml = [250, 240, 230, 200, 210]

    fwd_hits = extract_5mc_cpg_positions(orig, mm, ml, is_reverse=False)
    assert [p for p, _ in fwd_hits] == [0, 6]
    assert round(fwd_hits[0][1], 2) == round(230 / 255.0, 2)
    assert round(fwd_hits[1][1], 2) == round(210 / 255.0, 2)

    rev_seq = _revcomp(orig)
    rev_hits = extract_5mc_cpg_positions(rev_seq, mm, ml, is_reverse=True)
    # Mapped back onto aligned reverse-complement coordinates: n - 1 - orig_pos
    n = len(orig)
    assert [p for p, _ in rev_hits] == sorted([n - 1 - 0, n - 1 - 6])
    # Each mapped base on aligned rev_seq is the G of a forward-strand CG dinucleotide
    for pos, _ in rev_hits:
        assert rev_seq[pos - 1:pos + 1] == "CG"


def test_cpg_bins_and_cgi_heuristic_and_hic_hook():
    bins = encode_cpg_bins([(10, 0.92), (50, 0.15)], read_len=100, n_bins=32)
    assert len(bins) == 32
    assert "9" in bins and "1" in bins and "." in bins

    cgi_seq = "CG" * 120  # 240 bp, 100% GC, high Obs/Exp CpG
    non_cgi = "AT" * 120
    assert is_cpg_island(cgi_seq) is True
    assert is_cpg_island(non_cgi) is False

    # Low-VAF somatic insert skips Hi-C
    low = score_hic_cis_support(cis_contacts=10, trans_contacts=0, expected_cis_bg=0.5, vaf=0.05)
    assert low["skipped_low_vaf"] is True and low["cis_confirmed"] is False
    # Trans-only never confirms
    tr_only = score_hic_cis_support(cis_contacts=0, trans_contacts=20, expected_cis_bg=0.5, vaf=0.4)
    assert tr_only["cis_confirmed"] is False
    # Strong cis confirms
    ok = score_hic_cis_support(cis_contacts=8, trans_contacts=1, expected_cis_bg=0.5, vaf=0.45)
    assert ok["cis_confirmed"] is True


def test_align_cmd_uses_lowercase_y_and_uppercase_Y():
    fq, mm = build_align_cmd("reads.ubam", "hg38.fa", platform="ont", threads=4)
    assert fq == ["samtools", "fastq", "-T", "MM,ML,Mm,Ml,dx", "reads.ubam"]
    assert "-Y" in mm and "-y" in mm and "map-ont" in mm


def test_align_cmd_supports_sra_streaming():
    fq, mm = build_align_cmd("reads.sra", "hg38.fa", platform="ont", threads=4)
    assert fq == ["fastq-dump", "--stdout", "--skip-technical", "--defline-seq", "@$ac.$si/$ri", "--defline-qual", "+", "reads.sra"]
    assert mm == ["minimap2", "-ax", "map-ont", "-Y", "--secondary=no", "-M", "0.8", "-t", "4", "hg38.fa", "-"]
    assert "-y" not in mm
    fq_raw, mm_raw = build_align_cmd("reads.fastq.gz", "hg38.fa", platform="hifi", threads=4)
    assert fq_raw is None and "-y" not in mm_raw and "map-hifi" in mm_raw


@pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("minimap2")), reason="samtools/minimap2 not installed")
def test_real_samtools_minimap2_mm_ml_orientation_roundtrip(tmp_path):
    """Verifies real `samtools fastq -T MM,ML,Mm,Ml,dx | minimap2 -ax map-ont -Y -y` preserves MM/ML/dx on both strands."""
    pysam = pytest.importorskip("pysam")
    # Deterministic non-repetitive 1,800 bp synthetic chromosome with inserted 80 bp block
    bases = "ACGT"
    ref_list = []
    seed = 1234567
    for _ in range(1800):
        seed = (seed * 1103515245 + 12345) & 0x7FFFFFFF
        ref_list.append(bases[(seed >> 16) & 3])
    # Plant clear CpGs in host flanks so both forward and reverse reads hit known CpG positions
    ref = "".join(ref_list)
    ref = ref[:300] + "CG" + ref[302:1500] + "CG" + ref[1502:]
    ref_fa = tmp_path / "chr_syn.fa"
    ref_fa.write_text(f">chr1\n{ref}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    insert_seq = "GCTAGCGATCGTACGA" * 5  # 80 bp synthetic insert (contains CGs)
    read_fwd = ref[200:900] + insert_seq + ref[900:1600]
    read_rev = _revcomp(read_fwd)

    # Mark first CpG on read_fwd and first CpG on read_rev with high 5mC (ML=240)
    def first_cpg_mm(seq):
        c_positions = [i for i, ch in enumerate(seq) if ch == "C"]
        cpg_idx = next(idx for idx, pos in enumerate(c_positions) if pos + 1 < len(seq) and seq[pos + 1] == "G")
        return f"C+m.,{cpg_idx};", [240]

    ubam = tmp_path / "unaligned.bam"
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": len(ref)}]}
    with pysam.AlignmentFile(str(ubam), "wb", header=header) as out:
        for name, seq, dx in (("fwd_dx1", read_fwd, 1), ("rev_dx0", read_rev, 0)):
            mm_s, ml_a = first_cpg_mm(seq)
            r = pysam.AlignedSegment(out.header)
            r.query_name = name
            r.flag = 0x4
            r.query_sequence = seq
            r.query_qualities = pysam.qualitystring_to_array("?" * len(seq))  # Q30
            r.set_tag("MM", mm_s)
            r.set_tag("ML", array.array("B", ml_a))
            r.set_tag("dx", dx)
            out.write(r)

    aln_bam = tmp_path / "aligned.bam"
    align_events = []
    align_long_reads(ubam, ref_fa, aln_bam, platform="ont", threads=2, on_progress=lambda p, n: align_events.append((p, n)))
    align_pcts = [p for p, _ in align_events]
    assert align_pcts and align_pcts[0] == 0.0 and align_pcts[-1] == 100.0
    assert align_pcts == sorted(align_pcts)
    assert any(n == "indexing BAM" for _, n in align_events)
    assert any(n == "alignment complete" for _, n in align_events)

    # Confirm MM/ML/dx survived intact on BOTH forward and reverse alignments
    with pysam.AlignmentFile(str(aln_bam), "rb") as bam:
        recs = {r.query_name: r for r in bam.fetch(until_eof=True) if not r.is_secondary and not r.is_supplementary}
    assert set(recs) == {"fwd_dx1", "rev_dx0"}
    assert recs["fwd_dx1"].is_reverse is False and recs["fwd_dx1"].get_tag("dx") == 1
    assert recs["rev_dx0"].is_reverse is True and recs["rev_dx0"].get_tag("dx") == 0
    for nm, r in recs.items():
        assert r.has_tag("MM") and r.has_tag("ML"), f"{nm} missing MM/ML after minimap2 -y"
        hits = extract_5mc_cpg_positions(r.query_sequence, r.get_tag("MM"), r.get_tag("ML"), is_reverse=r.is_reverse)
        assert len(hits) == 1
        pos, prob = hits[0]
        assert prob > 0.9
        if r.is_reverse:
            assert r.query_sequence[pos - 1:pos + 1] == "CG"
        else:
            assert r.query_sequence[pos:pos + 2] == "CG"

    call_events = []
    out = call_insertions_from_bam(aln_bam, min_insert_bp=50, min_flank_bp=200, sample="ONT1", on_progress=lambda p, n: call_events.append((p, n)))
    call_pcts = [p for p, _ in call_events]
    assert call_pcts and call_pcts[-1] == 100.0 and call_pcts == sorted(call_pcts)
    assert any("clustering" in n for _, n in call_events)
    assert any(n == "calling complete" for _, n in call_events)
    assert len(out["calls"]) == 1
    call = out["calls"][0]
    assert call["meth"]["n_span"] == 2
    assert call["meth"]["n_duplex"] == 1
    assert call["meth"]["n_simplex_q20"] == 1
    assert len(call["long_reads"]) == 2
    assert len(call["long_reads"][0][6]) == 32


def test_round3_longread_c5_c7_regressions(tmp_path):
    # [C7a] prob_threshold filters ML probabilities when provided and keeps all when None
    orig = "CGATCTCGGTAA"
    mm = "C+m.,0,0,0;"
    ml = [0, 200, 255]  # CpG@0 -> 0.0, non-CpG@4 skipped, CpG@6 -> 1.0
    assert [p for p, _ in extract_5mc_cpg_positions(orig, mm, ml, prob_threshold=0.5)] == [6]
    assert [p for p, _ in extract_5mc_cpg_positions(orig, mm, ml, prob_threshold=None)] == [0, 6]

    # [C7b/c + C5 + C7a-in-caller] missing query_qualities does not drop simplex read; 199/201 cluster together;
    # prob=0.0 CpGs stay in host_pct (not biased to 100%); hic preserved in by_transfer
    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "r3.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
    ins = ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 2)  # 80 bp complex insert
    host_l = ("CGTACG" * 8) + "AA"  # 50 bp, 8 CpG Cs on left flank
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        for nm, pos in (("r_a", 199), ("r_b", 201)):
            a = pysam.AlignedSegment(out.header)
            a.query_name = nm
            a.reference_id = 0
            a.reference_start = pos - 50
            a.flag = 0
            a.mapping_quality = 60
            a.cigar = [(0, 50), (1, len(ins)), (0, 50)]
            a.query_sequence = host_l + ins + ("A" * 50)
            a.query_qualities = None  # absent base qualities
            if nm == "r_a":
                # First 4 CpG sites on left flank: ML = [0, 0, 0, 255] => host_pct must be 25.0%, not 100.0%
                c_pos = [i for i, ch in enumerate(host_l) if ch == "C"]
                cpg_idx = [i for i, p in enumerate(c_pos) if p + 1 < len(host_l) and host_l[p + 1] == "G"][:4]
                skips, prev = [], -1
                for idx in cpg_idx:
                    skips.append(str(idx - prev - 1))
                    prev = idx
                a.set_tag("MM", f"C+m.,{','.join(skips)};")
                a.set_tag("ML", array.array("B", [0, 0, 0, 255]))
            out.write(a)
    out = call_insertions_from_bam(
        bam_p, min_insert_bp=50, min_flank_bp=40, cluster_gap=200, sample="LR1",
        hic_map={"chr1:202": {"cis_contacts": 8, "trans_contacts": 1, "expected_cis_bg": 0.5, "vaf": 0.4}},
    )
    assert len(out["calls"]) == 1 and out["calls"][0]["meth"]["n_span"] == 2
    assert out["calls"][0]["meth"]["n_cpg"] == 4
    assert out["calls"][0]["meth"]["host_pct"] == 25.0
    assert out["by_transfer"]["chr1:202"]["hic"]["cis_confirmed"] is True
    assert out["by_transfer"]["chr1:202"]["lr_sample"] == "LR1"  # tagged so rerank never attaches it to another sample


def test_round9_longread_multimod_and_multi_insert_host_probs(tmp_path):
    # [C3a] Concatenated multi-mod code C+hm has stride 2 and must not drop m or shift subsequent G-m;
    # numeric ChEBI code C+21839 stays stride 1.
    hits = extract_5mc_cpg_positions("CGCG", "C+hm?,0;G-m?,0", [10, 240, 200], prob_threshold=None)
    assert [(p, round(pr, 4)) for p, pr in hits] == [(0, round(240 / 255.0, 4)), (1, round(200 / 255.0, 4))]
    hits_num = extract_5mc_cpg_positions("CGCG", "C+21839.,0;C+m.,0;", [50, 200], prob_threshold=None)
    assert [(p, round(pr, 4)) for p, pr in hits_num] == [(0, round(200 / 255.0, 4))]

    # [C3b] Two insertions on one read: host_probs excludes BOTH inserts' [q0, q1) intervals
    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "two_ins.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
    host = "CGTACG" * 8 + "AA"  # 50 bp
    ins1 = "CGAAATTTAACGTTATAACGTATATTACGATATTTCGAAATAACGTTATATTAGTCAGTA"  # 60 bp complex, 6 CpGs, <50% GC (non-CGI)
    assert len(ins1) == 60
    ins2 = ins1  # 60 bp complex (100% meth, non-CGI)
    seq = host + ins1 + host + ins2 + host
    c_pos = [i for i, ch in enumerate(seq) if ch == "C"]
    cpg_i = [i for i, p in enumerate(c_pos) if p + 1 < len(seq) and seq[p + 1] == "G"]
    skips, prev = [], -1
    ml = []
    for idx in cpg_i:
        p = c_pos[idx]
        skips.append(str(idx - prev - 1))
        prev = idx
        ml.append(255 if 160 <= p < 220 else 0)
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        a = pysam.AlignedSegment(out.header)
        a.query_name = "r2"
        a.reference_id = 0
        a.reference_start = 300
        a.flag = 0
        a.mapping_quality = 60
        a.cigar = [(0, 50), (1, 60), (0, 50), (1, 60), (0, 50)]
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
        a.set_tag("MM", f"C+m.,{','.join(skips)};")
        a.set_tag("ML", array.array("B", ml))
        out.write(a)
    res = call_insertions_from_bam(bam_p, min_insert_bp=50, min_flank_bp=40, cluster_gap=20, sample="LR2")
    assert len(res["calls"]) == 2
    assert res["calls"][0]["meth"]["host_pct"] == 0.0 and res["calls"][0]["meth"]["ins_pct"] == 0.0 and res["calls"][0]["meth"]["ok"] is True


def test_l2_4_cigar_i_flank_excludes_softclips(tmp_path):
    from wallaby.longread import _find_large_insertions

    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    # Chimeric read: 480S + 30M + 200I + 500M -> aligned left flank is only 30 bp (< 200 bp)
    bad = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(header))
    bad.query_name = "chimera_s"
    bad.reference_id = 0
    bad.reference_start = 1000
    bad.flag = 0
    bad.mapping_quality = 60
    bad.cigar = [(4, 480), (0, 30), (1, 200), (0, 500)]
    bad.query_sequence = "A" * (480 + 30 + 200 + 500)
    assert _find_large_insertions(bad, min_insert_bp=100, min_flank_bp=200) == []

    # True spanning read: 50S + 300M + 200I + 300M + 50S -> aligned flanks are 300 bp each (>= 200 bp)
    good = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(header))
    good.query_name = "true_span"
    good.reference_id = 0
    good.reference_start = 1000
    good.flag = 0
    good.mapping_quality = 60
    good.cigar = [(4, 50), (0, 300), (1, 200), (0, 300), (4, 50)]
    good.query_sequence = "A" * (50 + 300 + 200 + 300 + 50)
    evs = _find_large_insertions(good, min_insert_bp=100, min_flank_bp=200)
    assert len(evs) == 1
    assert evs[0][6] == 300  # min(left_aligned, right_aligned) excludes soft-clips


def test_l3_1_cached_mmi_and_cli_forwards_platform(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from wallaby import cli, longread

    ref = tmp_path / "hg38.fa"
    ref.write_text(">chr1\nACGT\n", encoding="utf-8")
    _, mm_fa = build_align_cmd("reads.sra", ref, platform="hifi", threads=4)
    assert str(ref) in mm_fa and "map-hifi" in mm_fa
    hifi_mmi = tmp_path / "hg38.hifi.mmi"
    hifi_mmi.write_bytes(b"MMI")
    _, mm_idx = build_align_cmd("reads.sra", ref, platform="hifi", threads=4)
    assert str(hifi_mmi) in mm_idx and str(ref) not in mm_idx

    captured = {}
    def fake_call(bam_path, **kwargs):
        captured["bam_path"] = bam_path
        captured.update(kwargs)
        return {"calls": [], "regions": []}

    monkeypatch.setattr(longread, "call_insertions_from_bam", fake_call)
    out_json = tmp_path / "lr.json"
    args = SimpleNamespace(
        input=str(tmp_path / "in.bam"), align=False, platform="hifi", recipient=str(ref),
        min_insert_bp=50, min_flank_bp=200, min_mapq=20, min_q=20.0, cpg_islands=None,
        hic_json=None, sample="S_HIFI", mmseqs_db=None, threads=4, roi_bam=None, out=str(out_json),
    )
    assert cli.command_longread_scan(args) == 0
    assert captured["platform"] == "hifi"


def test_l4_2_mmi_failure_cleanup_and_cli_align_exception_cleanup(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from wallaby import cli, longread

    ref = tmp_path / "hg38.fa"
    ref.write_bytes(b">chr1\n" + b"A" * 1000)

    def fail_run(cmd, check=False):
        tmp_idx = cmd[cmd.index("-d") + 1]
        tmp_p = tmp_path / tmp_idx if not str(tmp_idx).startswith("/") else None
        if tmp_p is None:
            from pathlib import Path
            tmp_p = Path(tmp_idx)
        tmp_p.write_bytes(b"partial")
        raise subprocess.CalledProcessError(1, cmd)

    monkeypatch.setattr(subprocess, "run", fail_run)
    got = longread.ensure_minimap2_index(ref, platform="hifi", threads=2, min_ref_bytes=100)
    assert got == str(ref)
    assert not list(tmp_path.glob("*.mmi.tmp.*")), "partial .mmi.tmp.* must be unlinked on failure"

    created_dirs = []
    real_td = __import__("tempfile").TemporaryDirectory

    def tracking_td(*a, **kw):
        td = real_td(dir=str(tmp_path), prefix="wallaby-lr-")
        created_dirs.append(td.name)
        return td

    monkeypatch.setattr(__import__("tempfile"), "TemporaryDirectory", tracking_td)
    monkeypatch.setattr(longread, "align_long_reads", lambda *a, **kw: (_ for _ in ()).throw(RuntimeError("boom")))
    args = SimpleNamespace(
        input=str(tmp_path / "in.sra"), align=True, platform="hifi", recipient=str(ref),
        min_insert_bp=50, min_flank_bp=200, min_mapq=20, min_q=20.0, cpg_islands=None,
        hic_json=None, sample="S_ERR", mmseqs_db=None, threads=2, roi_bam=None, out=str(tmp_path / "out.json"),
    )
    with pytest.raises(RuntimeError, match="boom"):
        cli.command_longread_scan(args)
    assert len(created_dirs) == 1
    assert not (tmp_path / created_dirs[0]).exists(), "wallaby-lr-* temp dir must be cleaned up on align failure"


def test_l5_14_slice_roi_bam_dedups_pads_and_indexes(tmp_path):
    from pathlib import Path
    from wallaby.longread import slice_roi_bam

    pysam = pytest.importorskip("pysam")
    raw_bam = tmp_path / "in.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50000}]}
    with pysam.AlignmentFile(str(raw_bam), "wb", header=header) as out:
        for nm, pos in (("inside_1", 10000), ("inside_2", 10200), ("outside", 40000)):
            a = pysam.AlignedSegment(out.header)
            a.query_name = nm
            a.reference_id = 0
            a.reference_start = pos
            a.flag = 0
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.query_sequence = "A" * 100
            a.query_qualities = pysam.qualitystring_to_array("?" * 100)
            out.write(a)
    pysam.index(str(raw_bam))

    roi_bam = tmp_path / "roi" / "sliced.bam"
    # Overlapping ROI windows + missing chrom must dedup reads cleanly and produce indexed BAM
    got = slice_roi_bam(raw_bam, roi_bam, [("chr1", 10050, 10150), ("chr1", 10100, 10250), ("chrNOPE", 1, 100)], pad=500)
    assert got == roi_bam and roi_bam.exists() and Path(f"{roi_bam}.bai").exists()
    with pysam.AlignmentFile(str(roi_bam), "rb") as chk:
        names = [r.query_name for r in chk.fetch(until_eof=True)]
    assert names == ["inside_1", "inside_2"]


def test_l7_2_sa_depth_includes_clipped_reads_and_neg_ctrl_not_precounted(tmp_path):
    from wallaby.longread import _classify_lr_inserts, _local_bam_depth

    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "sa.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        # Coordinate-sorted: SA-split reads at 700 first (ending at 1000 -> ref_1 = 1001), then spanning reads at 800
        for i in range(2):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"sa_{i}"
            r.reference_id = 0
            r.reference_start = 700
            r.flag = 0
            r.mapping_quality = 60
            r.cigar = [(0, 300), (4, 300)]
            r.query_sequence = "A" * 600
            r.query_qualities = pysam.qualitystring_to_array("?" * 600)
            r.set_tag("SA", "chr1,1001,+,300S300M,60,0;")
            out.write(r)
        for i in range(10):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"ref_{i}"
            r.reference_id = 0
            r.reference_start = 800
            r.flag = 0
            r.mapping_quality = 60
            r.cigar = [(0, 400)]
            r.query_sequence = "A" * 400
            r.query_qualities = pysam.qualitystring_to_array("?" * 400)
            out.write(r)
    pysam.index(str(bam_p))
    with pysam.AlignmentFile(str(bam_p), "rb") as bam:
        # Must count 10 uninterrupted spanning ref reads and 2 SA-split alt reads -> (10, 2)
        assert _local_bam_depth(bam, "chr1", 1001) == (10, 2)

    # _classify_lr_inserts leaves neg_ctrl_k == 0 (single source of truth is standalone_loci in ageing.py)
    # and preserves depth >= 12 for somatic human_te_somatic_k
    fake_db = tmp_path / "wallaby_nt_v2"
    fake_db.write_text("", encoding="utf-8")
    calls_test = [
        {"chr": "chr1", "pos": 1000, "local_depth": 20, "meth": {"n_span": 1}, "_ins_seq": "ACGT" * 75},  # neg_ctrl
        {"chr": "chr1", "pos": 2000, "local_depth": 10, "meth": {"n_span": 1}, "_ins_seq": "TGCA" * 75},  # AluY depth 10 (<12)
        {"chr": "chr1", "pos": 3000, "local_depth": 15, "meth": {"n_span": 1}, "_ins_seq": "GCTA" * 75},  # AluY depth 15 (>=12)
    ]
    from types import SimpleNamespace
    from wallaby import longread

    def fake_mm(cmd, capture_output=True, text=True, timeout=600):
        tsv_path = tmp_path / cmd[4] if not str(cmd[4]).startswith("/") else __import__("pathlib").Path(cmd[4])
        tsv_path.write_text(
            "lr_0\tV5|NC_005213.1|Nanoarchaeum_equitans\t99.0\t300\t1e-80\t500\t1\t300\t300\t1\t300\n"
            "lr_1\tHUMAN_SELF|AluY\t99.0\t300\t1e-80\t500\t1\t300\t300\t1\t300\n"
            "lr_2\tHUMAN_SELF|AluY\t99.0\t300\t1e-80\t500\t1\t300\t300\t1\t300\n",
            encoding="utf-8",
        )
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    orig_run = longread.subprocess.run
    longread.subprocess.run = fake_mm
    try:
        cls_out = _classify_lr_inserts(calls_test, mmseqs_db=fake_db)
    finally:
        longread.subprocess.run = orig_run
    assert cls_out["neg_ctrl_k"] == 0, "L7-2: neg_ctrl_k must not be pre-counted in summary"
    assert cls_out["human_te_somatic_k"] == 1, "L7-2: depth>=12 gate preserved (lr_1 skipped, lr_2 counted)"


def test_l7_4_longread_mmseqs_reverse_qstart_sets_minus_strand_and_swaps_donor_bps(tmp_path, monkeypatch):
    from wallaby import longread

    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "lr_rev.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        for i in range(3):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"lr_{i}"
            r.reference_id = 0
            r.reference_start = 4700
            r.flag = 0
            r.mapping_quality = 60
            r.cigar = [(0, 300), (1, 500), (0, 300)]
            r.query_sequence = "A" * 300 + ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 13)[:500] + "G" * 300
            r.query_qualities = pysam.qualitystring_to_array("?" * 1100)
            out.write(r)
    pysam.index(str(bam_p))

    def fake_cls(calls, mmseqs_db, threads=4, platform=None, **_kw):
        for c in calls:
            c["classification"] = {
                "target": "V5|NC_001526.4|HPV16", "pident": 99.0, "alnlen": 500,
                "qstart": 500, "qend": 1, "tstart": 100, "tend": 600, "evalue": 1e-100, "bits": 900.0,
            }
        return {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}

    monkeypatch.setattr(longread, "_classify_lr_inserts", fake_cls)
    res = longread.call_insertions_from_bam(bam_p, sample="S_LR", platform="hifi", mmseqs_db="fake_db")
    loci = res["standalone_loci"]
    assert len(loci) == 1
    bps = {bp["flank"]: bp for bp in loci[0]["breakpoints"]}
    assert bps["L"]["orientation"] == "-" and bps["R"]["orientation"] == "-"
    assert bps["L"]["donor"] == 600 and bps["R"]["donor"] == 100


def test_option3_sra_and_fastq_build_align_cmd_never_pass_dash_y(tmp_path):
    ref = tmp_path / "hg38.fa"
    ref.write_text(">chr1\nACGT\n", encoding="utf-8")
    for plat in ("hifi", "ont"):
        _, mm_sra = build_align_cmd("SRR12345.sra", ref, platform=plat, threads=10)
        _, mm_fq = build_align_cmd("reads.fastq.gz", ref, platform=plat, threads=10)
        _, mm_bam = build_align_cmd("reads.bam", ref, platform=plat, threads=10)
        assert "-y" not in mm_sra and "-Y" in mm_sra, (plat, mm_sra)
        assert "-y" not in mm_fq and "-Y" in mm_fq, (plat, mm_fq)
        assert "-y" in mm_bam and "-Y" in mm_bam, (plat, mm_bam)


def test_longread_progress_helpers(monkeypatch):
    import subprocess
    from wallaby import longread

    assert longread._fmt_reads(42) == "42"
    assert longread._fmt_reads(12500) == "12.5k"
    assert longread._fmt_reads(15_480_779) == "15.48M"

    monkeypatch.setattr(
        subprocess, "run",
        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, stdout='<Run spot_count="15480779" />', stderr=""),
    )
    assert longread._sra_spot_count("fake.sra") == 15_480_779


@pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("minimap2")), reason="samtools/minimap2 not installed")
def test_l9_3_real_minimap2_3k_6k_3k_hifi_and_ont_plus_secondary_and_sa_bridge(tmp_path):
    """L9-3: real minimap2 on synthetic 3 kb chr1 + 6 kb chr2 + 3 kb chr1 must call the 6 kb insert
    on BOTH map-hifi and map-ont (flag=2048 supplementary), plus flag=256 high-identity secondary
    records and 1–2 intervening SA segments, with per-read dedup and primary-only Q20 throughput."""
    import random
    pysam = pytest.importorskip("pysam")
    from wallaby import longread

    rng = random.Random(2026)
    chr1 = "".join(rng.choices("ACGT", k=20_000))
    chr2 = "".join(rng.choices("ACGT", k=20_000))
    ins_seq = chr2[5_000:11_000]  # 6,000 bp from chr2
    read_seq = chr1[5_000:8_000] + ins_seq + chr1[8_000:11_000]  # 12,000 bp

    ref_fa = tmp_path / "two_chr.fa"
    ref_fa.write_text(f">chr1\n{chr1}\n>chr2\n{chr2}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))
    fq = tmp_path / "reads.fq"
    fq.write_text(f"@syn1\n{read_seq}\n+\n{'?' * len(read_seq)}\n", encoding="utf-8")

    for plat in ("hifi", "ont"):
        bam_p = tmp_path / f"aln_{plat}.bam"
        align_long_reads(fq, ref_fa, bam_p, platform=plat, threads=2)
        out = call_insertions_from_bam(bam_p, min_insert_bp=50, min_flank_bp=200, sample=f"S_{plat}", platform=plat)
        assert len(out["calls"]) == 1, f"{plat} failed to call 6 kb insert: {out['calls']}"
        c = out["calls"][0]
        assert c["chr"] == "chr1"
        assert abs(c["pos"] - 8_001) <= 50
        assert abs(c["ins_len"] - 6_000) <= 50
        assert c["meth"]["n_span"] == 1
        # Primary-only Q20 throughput: supplementary must NOT inflate n_q20_reads
        assert out["summary"]["n_q20_reads"] == 1

    # Flag=256 secondary (MAPQ=0, SA=None) + noisy secondary rejection + empty '*' skip + primary/supp dedup
    sec_bam = tmp_path / "sec_test.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 30_000}, {"SN": "chr2", "LN": 30_000}]}
    with pysam.AlignmentFile(str(sec_bam), "wb", header=header) as out_b:
        # Clean high-identity flag=256 secondary (NM=6000 -> 0 flank errors)
        r1 = pysam.AlignedSegment(out_b.header)
        r1.query_name = "sec_good"
        r1.reference_id = 0
        r1.reference_start = 5_000
        r1.flag = 256
        r1.mapping_quality = 0
        r1.cigar = [(0, 3_000), (1, 6_000), (0, 3_000)]
        r1.query_sequence = read_seq
        r1.query_qualities = pysam.qualitystring_to_array("?" * len(read_seq))
        r1.set_tag("NM", 6_000)
        out_b.write(r1)

        # Noisy flag=256 secondary (NM=7500 -> 1500/6000 = 25% flank error > 15% -> rejected)
        r2 = pysam.AlignedSegment(out_b.header)
        r2.query_name = "sec_noisy"
        r2.reference_id = 0
        r2.reference_start = 12_000
        r2.flag = 256
        r2.mapping_quality = 0
        r2.cigar = [(0, 3_000), (1, 6_000), (0, 3_000)]
        r2.query_sequence = read_seq
        r2.query_qualities = pysam.qualitystring_to_array("?" * len(read_seq))
        r2.set_tag("NM", 7_500)
        out_b.write(r2)

        # Empty-sequence '*' secondary must skip cleanly without error
        r3 = pysam.AlignedSegment(out_b.header)
        r3.query_name = "sec_star"
        r3.reference_id = 0
        r3.reference_start = 15_000
        r3.flag = 256
        r3.mapping_quality = 0
        r3.cigar = [(0, 3_000), (1, 6_000), (0, 3_000)]
        r3.query_sequence = None
        r3.set_tag("NM", 6_000)
        out_b.write(r3)

        # Primary + supplementary for same read at same locus must dedup to n_span == 1
        for flg in (0, 2048):
            rd = pysam.AlignedSegment(out_b.header)
            rd.query_name = "dup_read"
            rd.reference_id = 0
            rd.reference_start = 18_000
            rd.flag = flg
            rd.mapping_quality = 60
            rd.cigar = [(0, 1_000), (1, 500), (0, 1_000)]
            rd.query_sequence = "A" * 1_000 + ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 13)[:500] + "G" * 1_000
            rd.query_qualities = pysam.qualitystring_to_array("?" * 2_500)
            out_b.write(rd)
    pysam.index(str(sec_bam))

    out_sec = call_insertions_from_bam(sec_bam, min_insert_bp=50, min_flank_bp=200, sample="SEC", platform="ont")
    by_pos = {c["pos"]: c for c in out_sec["calls"]}
    assert 8_001 in by_pos and by_pos[8_001]["ins_len"] == 6_000
    assert 15_001 not in by_pos  # noisy secondary rejected
    assert 19_001 in by_pos and by_pos[19_001]["meth"]["n_span"] == 1  # deduped primary+supp
    assert out_sec["summary"]["n_q20_reads"] == 1  # only dup_read primary counted

    # SA bridge across 1 and 2 intervening segments
    sa_bam = tmp_path / "sa_bridge.bam"
    with pysam.AlignmentFile(str(sa_bam), "wb", header=header) as out_sa:
        rs = pysam.AlignedSegment(out_sa.header)
        rs.query_name = "sa_bridge_2"
        rs.reference_id = 0
        rs.reference_start = 5_000
        rs.flag = 0
        rs.mapping_quality = 60
        rs.cigar = [(0, 1_000), (4, 5_000)]
        rs.query_sequence = "A" * 6_000
        rs.query_qualities = pysam.qualitystring_to_array("?" * 6_000)
        # Intervening chr2 + chr2 segments between chr1[5000..6000] and chr1[6000..7000]
        rs.set_tag(
            "SA",
            "chr2,1001,+,1000S1500M3500S,60,0;chr2,4001,+,2500S1500M2000S,60,0;chr1,6001,+,5000S1000M,60,0;",
        )
        out_sa.write(rs)
    with pysam.AlignmentFile(str(sa_bam), "rb") as in_sa:
        rec = next(iter(in_sa))
        evs = longread._find_sa_events(rec, min_insert_bp=50, min_flank_bp=500, min_mapq=30, mode="collinear", max_bridge=3)
    assert len(evs) == 1 and evs[0][0] == 6_001 and evs[0][3] == 4_000 and evs[0][5] == "sa_split"


def test_l9_2_missing_mmseqs_raises_and_cli_mei_truth_bed(tmp_path, monkeypatch):
    pysam = pytest.importorskip("pysam")
    from wallaby import cli, longread

    bam_p = tmp_path / "ins.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20_000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        r = pysam.AlignedSegment(out.header)
        r.query_name = "r1"
        r.reference_id = 0
        r.reference_start = 4_700
        r.flag = 0
        r.mapping_quality = 60
        r.cigar = [(0, 300), (1, 120), (0, 300)]
        r.query_sequence = "A" * 300 + ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 3) + "G" * 300
        r.query_qualities = pysam.qualitystring_to_array("?" * 720)
        out.write(r)
    pysam.index(str(bam_p))

    # Non-existent DB still returns cleanly
    res_nodb = longread.call_insertions_from_bam(bam_p, sample="S1", mmseqs_db=str(tmp_path / "missing_db"))
    assert len(res_nodb["calls"]) == 1

    # Existing DB + missing mmseqs binary MUST raise RuntimeError loudly
    fake_db = tmp_path / "wallaby_nt_v2"
    fake_db.with_suffix(".dbtype").write_bytes(b"ok")
    orig_which = shutil.which
    monkeypatch.setattr(shutil, "which", lambda name: None if name == "mmseqs" else orig_which(name))
    with pytest.raises(RuntimeError, match="mmseqs binary not found"):
        longread.call_insertions_from_bam(bam_p, sample="S1", mmseqs_db=str(fake_db))

    # Non-zero mmseqs exit (e.g. OOM rc=137), missing TSV, & timeout MUST raise RuntimeError loudly AND pass --split-memory-limit
    assert longread._mmseqs_split_mem("12G") == "12G"
    monkeypatch.setenv("WALLABY_MMSEQS_SPLIT_MEM", "9G")
    assert longread._mmseqs_split_mem() == "9G"
    monkeypatch.delenv("WALLABY_MMSEQS_SPLIT_MEM", raising=False)
    from wallaby import scheduler as _sched
    monkeypatch.setattr(_sched, "read_cgroup_memory", lambda: {"limit_gb": 44.0})
    assert longread._mmseqs_split_mem() == "10G"
    monkeypatch.setattr(_sched, "read_cgroup_memory", lambda: {"limit_gb": 12.0})
    assert longread._mmseqs_split_mem() == "10G"
    monkeypatch.setattr(_sched, "read_cgroup_memory", lambda: {"limit_gb": 8.0})
    assert longread._mmseqs_split_mem() == "6G"

    monkeypatch.setattr(shutil, "which", lambda name: "/opt/env/bin/mmseqs" if name == "mmseqs" else orig_which(name))
    seen_cmds = []

    def fake_oom(cmd, **kw):
        seen_cmds.append(cmd)
        return subprocess.CompletedProcess(cmd, 137, stdout="", stderr="Killed")

    monkeypatch.setattr(longread.subprocess, "run", fake_oom)
    with pytest.raises(RuntimeError, match="mmseqs easy-search failed.*rc=137"):
        longread.call_insertions_from_bam(bam_p, sample="S1", mmseqs_db=str(fake_db))
    assert seen_cmds and "--split-memory-limit" in seen_cmds[0]

    def fake_missing_tsv(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(longread.subprocess, "run", fake_missing_tsv)
    with pytest.raises(RuntimeError, match="tsv_exists=False"):
        longread.call_insertions_from_bam(bam_p, sample="S1", mmseqs_db=str(fake_db))

    def fake_timeout(cmd, **kw):
        raise subprocess.TimeoutExpired(cmd, 1800)

    monkeypatch.setattr(longread.subprocess, "run", fake_timeout)
    with pytest.raises(RuntimeError, match="mmseqs easy-search timed out"):
        longread.call_insertions_from_bam(bam_p, sample="S1", mmseqs_db=str(fake_db))
    monkeypatch.undo()

    # CLI --mei-truth-bed wiring computes germline_mei_recall
    mei_bed = tmp_path / "mei_truth.bed"
    mei_bed.write_text("chr1\t4950\t5050\tAluY\n", encoding="utf-8")
    out_json = tmp_path / "lr_out.json"
    rc = cli.main(["longread-scan", "--input", str(bam_p), "--sample", "S1", "--out", str(out_json), "--mei-truth-bed", str(mei_bed)])
    assert rc == 0
    import json
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["summary"]["germline_mei_recall"] == 1.0


def test_cross_chrom_sa_uses_sa_chrom_and_slice_roi_bam_clamps_atomically(tmp_path, monkeypatch):
    pysam = pytest.importorskip("pysam")
    from wallaby import longread

    bam_p = tmp_path / "xchrom.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr12", "LN": 10_000}, {"SN": "chr8", "LN": 50_000}],
    }
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        r = pysam.AlignedSegment(out.header)
        r.query_name = "xchrom_read"
        r.reference_id = 0  # primary on chr12 (len 10,000)
        r.reference_start = 1_000
        r.flag = 0
        r.mapping_quality = 60
        r.cigar = [(0, 600), (4, 5_400)]
        import random as _rnd
        _rng = _rnd.Random(7)
        r.query_sequence = "".join(_rng.choices("ACGT", k=6_000))
        r.query_qualities = pysam.qualitystring_to_array("?" * 6_000)
        # Matching SA pair lies on chr8 at pos 25,000 (> len(chr12) = 10,000!)
        r.set_tag("SA", "chr8,24001,+,600S1000M4400S,60,0;chr8,25001,+,4600S1000M400S,60,0;")
        out.write(r)
        # Add a real chr8 read at the target site for ROI slicing check
        r2 = pysam.AlignedSegment(out.header)
        r2.query_name = "chr8_anchor"
        r2.reference_id = 1
        r2.reference_start = 24_900
        r2.flag = 0
        r2.mapping_quality = 60
        r2.cigar = [(0, 200)]
        r2.query_sequence = "C" * 200
        r2.query_qualities = pysam.qualitystring_to_array("?" * 200)
        out.write(r2)
    pysam.index(str(bam_p))

    res = longread.call_insertions_from_bam(bam_p, sample="SX", min_insert_bp=50, min_flank_bp=500, min_mapq=30)
    assert len(res["calls"]) == 1
    assert res["calls"][0]["chr"] == "chr8" and res["calls"][0]["pos"] == 25_001
    assert res["regions"] == [["chr8", 24_501, 25_501]]

    # slice_roi_bam skips invalid start > chrom_len without raising, merges overlaps, writes atomically
    roi = tmp_path / "roi" / "SX.roi.bam"
    longread.slice_roi_bam(
        bam_p, roi,
        [("chr12", 142_123_474, 142_124_474), ("chr8", 24_950, 25_050), ("chr8", 25_000, 25_200)],
        pad=500,
    )
    assert roi.exists() and (tmp_path / "roi" / "SX.roi.bam.bai").exists()
    assert not list((tmp_path / "roi").glob("*.tmp.bam"))
    with pysam.AlignmentFile(str(roi), "rb") as chk:
        assert [r.query_name for r in chk.fetch(until_eof=True)] == ["chr8_anchor"]

    # When mmseqs_db exists, regions are restricted strictly to non-human standalone_loci
    fake_db = tmp_path / "nt_v2"
    fake_db.with_suffix(".dbtype").write_bytes(b"ok")
    monkeypatch.setattr(shutil, "which", lambda name: "/opt/env/bin/mmseqs" if name == "mmseqs" else None)

    def fake_mmseqs(cmd, **kw):
        from pathlib import Path as _P
        tsv = _P(cmd[4])
        tsv.write_text("lr_0\tHUMAN_SELF|AluY\t98.0\t200\t1e-50\t300\t1\t200\t3000\t1\t200\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(longread.subprocess, "run", fake_mmseqs)
    res_mm = longread.call_insertions_from_bam(bam_p, sample="SX", mmseqs_db=str(fake_db))
    assert res_mm["calls"] == [] and res_mm["standalone_loci"] == [] and res_mm["regions"] == []
    assert res_mm["summary"]["human_self_calls"] == 1 and res_mm["summary"]["unclassified_calls"] == 0


def test_classify_lr_inserts_rejects_low_complexity_and_short_qcov(tmp_path, monkeypatch):
    import shutil
    import subprocess
    from wallaby import longread
    fake_db = tmp_path / "nt_v2"
    fake_db.with_suffix(".dbtype").write_bytes(b"ok")
    monkeypatch.setattr(shutil, "which", lambda name: "/opt/env/bin/mmseqs" if name == "mmseqs" else None)

    polypurine = ("AGAAAGGGAGAGGAAGGAAGAGAAAGGGAGAGGAAGGAAGAGAAAGGGAGAGGAAGGAAG" * 3)[:140]
    gc_repeat = ("CGGCGCCGCGGCGGCCGGCGCCGCGGCGGCCGGCGCCGCGGCGGCCGGCGCCGCGGCGGC" * 3)[:140]
    complex_seq = (
        "ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATCCGTTAGCTAGTCAGCTGATC"
        "CGTACGTTAGCGGAATTCGGATCCTAGCTTGGCGATCCGTTAGCTAGTCAGCTGATCCGA"
        "TCGAAATTCCCGGGAATTCC"
    )
    calls = [
        {"_ins_seq": polypurine, "meth": {"n_span": 1}, "local_depth": 30},
        {"_ins_seq": gc_repeat, "meth": {"n_span": 1}, "local_depth": 30},
        {"_ins_seq": complex_seq, "meth": {"n_span": 3}, "local_depth": 30},
        {"_ins_seq": complex_seq, "meth": {"n_span": 3}, "local_depth": 30},
    ]

    def fake_mmseqs(cmd, **kw):
        from pathlib import Path as _P
        tsv = _P(cmd[4])
        tsv.write_text(
            "\n".join([
                "lr_0\tVIRAL|NC_021858.1\t86.5\t120\t1e-20\t110\t1\t120\t140\t1\t120",
                "lr_1\tVIRAL|NC_055561.1\t86.0\t120\t1e-20\t110\t1\t120\t140\t1\t120",
                "lr_2\tDFAM_EUK|DF000003087\t89.0\t60\t1e-18\t95\t1\t60\t140\t1\t60",
                "lr_3\tVIRAL|REAL_GOOD\t96.0\t130\t1e-55\t240\t1\t130\t140\t10\t139",
            ]) + "\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(longread.subprocess, "run", fake_mmseqs)
    longread._classify_lr_inserts(calls, str(fake_db), threads=2)
    assert "classification" not in calls[0]  # 85%+ A+G polypurine dropped
    assert "classification" not in calls[1]  # 100% GC repeat dropped
    assert "classification" not in calls[2]  # 60/140 (42.9% < 50% qcov) dropped
    assert calls[3]["classification"]["target"] == "VIRAL|REAL_GOOD"


@pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("minimap2")), reason="samtools/minimap2 not installed")
def test_lr_softclip_circular_hbv_and_complex_sa_and_normalize(tmp_path, monkeypatch):
    """P0 regression test: 1012S single-junction HBV soft-clip crossing circular origin,
    non-collinear SA deletion/translocation/inversion gaps, host_delta in meth, and canonicalization."""
    import random
    pysam = pytest.importorskip("pysam")
    from wallaby import longread

    rng = random.Random(42)
    host_chr1 = "".join(rng.choices("ACGT", k=12_000))
    hbv_genome = "".join(rng.choices("ACGT", k=3_182))
    donor_fa = tmp_path / "donors.fa"
    donor_fa.write_text(f">NC_003977.2\n{hbv_genome}\n", encoding="utf-8")

    # Circularly split HBV soft-clip (last 430 bp + first 480 bp = 910 bp HBV inside 1012S)
    lead_rand = "".join(rng.choices("ACGT", k=40))
    tail_rand = "".join(rng.choices("ACGT", k=62))
    hbv_clip = lead_rand + hbv_genome[2752:3182] + hbv_genome[0:480] + tail_rand
    assert len(hbv_clip) == 1012
    sc_read_seq = host_chr1[1000:3500] + hbv_clip
    unm_hbv_seq = "".join(rng.choices("ACGT", k=30)) + hbv_genome[1800:2400] + "".join(rng.choices("ACGT", k=30))

    bam_p = tmp_path / "lr_sc.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 20_000}, {"SN": "chr2", "LN": 20_000}],
    }
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        r_sc = pysam.AlignedSegment(out.header)
        r_sc.query_name = "hbv_1012s"
        r_sc.reference_id = 0
        r_sc.reference_start = 1000
        r_sc.flag = 0
        r_sc.mapping_quality = 60
        r_sc.cigar = [(0, 2500), (4, 1012)]
        r_sc.query_sequence = sc_read_seq
        r_sc.query_qualities = pysam.qualitystring_to_array("?" * len(sc_read_seq))
        out.write(r_sc)

        r_del = pysam.AlignedSegment(out.header)
        r_del.query_name = "sa_del"
        r_del.reference_id = 0
        r_del.reference_start = 4000
        r_del.flag = 0
        r_del.mapping_quality = 60
        r_del.cigar = [(0, 600), (4, 1100)]
        r_del.query_sequence = host_chr1[4000:4600] + hbv_genome[200:700] + host_chr1[5000:5600]
        r_del.query_qualities = pysam.qualitystring_to_array("?" * 1700)
        r_del.set_tag("SA", "chr1,5001,+,1100S600M,60,0;")
        out.write(r_del)

        r_unm = pysam.AlignedSegment(out.header)
        r_unm.query_name = "hbv_unm"
        r_unm.flag = 4
        r_unm.query_sequence = unm_hbv_seq
        r_unm.query_qualities = pysam.qualitystring_to_array("/" * len(unm_hbv_seq))  # Q14 ONT unmapped
        out.write(r_unm)
    pysam.index(str(bam_p))

    fake_db = tmp_path / "wallaby_nt_v2"
    fake_db.with_suffix(".dbtype").write_bytes(b"ok")
    orig_which = shutil.which
    monkeypatch.setattr(shutil, "which", lambda name: "/opt/env/bin/mmseqs" if name == "mmseqs" else orig_which(name))

    def fake_mmseqs(cmd, **kw):
        from pathlib import Path as _P
        qfa = _P(cmd[2]).read_text(encoding="utf-8")
        tsv = _P(cmd[4])
        lines = []
        for hdr in qfa.splitlines():
            if hdr.startswith(">"):
                qid = hdr[1:].strip()
                lines.append(f"{qid}\tVIRAL|NC_003977.2\t97.5\t430\t1e-180\t680\t41\t470\t1012\t2752\t3181")
                lines.append(f"{qid}\tVIRAL|NC_003977.2\t98.0\t480\t1e-190\t720\t471\t950\t1012\t1\t480")
        tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(longread.subprocess, "run", fake_mmseqs)
    res = longread.call_insertions_from_bam(
        bam_p, sample="S_HBV", platform="ont", donor_fa=str(donor_fa), mmseqs_db=str(fake_db), threads=2
    )
    assert res["summary"]["donor_screen_unmapped"] == 1
    assert "hbv_unm" in res.get("donor_unmapped_qnames", [])
    modes = {c["mode"]: c for c in res["calls"]}
    assert "soft_clip" in modes and modes["soft_clip"]["meth"]["junction_type"] == "single_junction"
    assert "sa_complex" in modes and modes["sa_complex"]["meth"]["sv_type"] == "deletion"
    assert modes["sa_complex"]["meth"]["host_delta"] == -400
    assert modes["sa_complex"]["observed_tsd_bp"] == 0
    assert len(res["standalone_loci"]) == 2
    by_src = {loc["breakpoints"][0]["recipient"]: loc for loc in res["standalone_loci"]}
    sc_loc = by_src[3500]
    assert len(sc_loc["breakpoints"]) == 1 and sc_loc["breakpoints"][0]["flank"] == "L"
    assert sc_loc["viruses"] == {"NC_003977.2": 1}  # canonicalized from VIRAL|NC_003977.2!

    # ROI slicer retains unmapped donor read names via extra_qnames
    roi = tmp_path / "roi" / "S_HBV.roi.bam"
    longread.slice_roi_bam(bam_p, roi, res["regions"], pad=500, extra_qnames=res.get("donor_unmapped_qnames"))
    with pysam.AlignmentFile(str(roi), "rb") as chk:
        qnames = {r.query_name for r in chk.fetch(until_eof=True)}
    assert {"hbv_1012s", "sa_del", "hbv_unm"} <= qnames


@pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("minimap2")), reason="samtools/minimap2 not installed")
def test_lr_ont_divergent_hbv_homopolymer_and_cigar_paf(tmp_path, monkeypatch):
    """Real-data ONT regression: ~10% diverged circular HBV soft-clip with T*12 near pos 31,
    ~10% diverged unmapped HBV (meanQ ~14), minimap2 -c base-level PAF, and ONT min_pident=75."""
    import random
    pysam = pytest.importorskip("pysam")
    from wallaby import longread

    rng = random.Random(101)
    bases = "ACGT"

    def mutate(seq, sub_rate=0.07, indel_rate=0.02):
        out = []
        for b in seq:
            r = rng.random()
            if r < indel_rate * 0.5:
                continue  # deletion
            if r < indel_rate:
                out.append(rng.choice(bases))  # insertion
            if rng.random() < sub_rate:
                out.append(rng.choice([x for x in bases if x != b]))
            else:
                out.append(b)
        return "".join(out)

    host_chr1 = "".join(rng.choices(bases, k=8_000))
    hbv_genome = "".join(rng.choices(bases, k=3_182))
    donor_fa = tmp_path / "donors.fa"
    donor_fa.write_text(f">NC_003977.2\n{hbv_genome}\n", encoding="utf-8")

    # ~10% diverged circular HBV clip + embedded T*12 run at pos 31 (like SRR24181842.3724132)
    raw_clip = mutate(hbv_genome[2752:3182] + hbv_genome[0:480])
    lead = "".join(rng.choices(bases, k=31))
    tail = "".join(rng.choices(bases, k=59))
    hbv_clip = (lead + ("T" * 12) + raw_clip + tail)[:1012]
    assert len(hbv_clip) == 1012
    sc_read_seq = host_chr1[1000:3500] + hbv_clip
    unm_hbv_seq = "".join(rng.choices(bases, k=25)) + mutate(hbv_genome[1800:2400]) + "".join(rng.choices(bases, k=25))

    bam_p = tmp_path / "lr_ont_div.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20_000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        r_sc = pysam.AlignedSegment(out.header)
        r_sc.query_name = "hbv_div_1012s"
        r_sc.reference_id = 0
        r_sc.reference_start = 1000
        r_sc.flag = 0
        r_sc.mapping_quality = 60
        r_sc.cigar = [(0, 2500), (4, 1012)]
        r_sc.query_sequence = sc_read_seq
        r_sc.query_qualities = pysam.qualitystring_to_array("?" * len(sc_read_seq))
        out.write(r_sc)

        r_unm = pysam.AlignedSegment(out.header)
        r_unm.query_name = "hbv_div_unm"
        r_unm.flag = 4
        r_unm.query_sequence = unm_hbv_seq
        r_unm.query_qualities = pysam.qualitystring_to_array("/" * len(unm_hbv_seq))
        out.write(r_unm)
    pysam.index(str(bam_p))

    fake_db = tmp_path / "wallaby_nt_v2"
    fake_db.with_suffix(".dbtype").write_bytes(b"ok")
    orig_which = shutil.which
    monkeypatch.setattr(shutil, "which", lambda name: "/opt/env/bin/mmseqs" if name == "mmseqs" else orig_which(name))

    def fake_mmseqs(cmd, **kw):
        from pathlib import Path as _P
        tsv = _P(cmd[4])
        # Circular ONT HBV HSPs at 77.8% and 89.6% (exact real SRR24181842.3724132 identity range)
        tsv.write_text(
            "\n".join([
                "lr_0\tVIRAL|NC_003977.2\t77.8\t442\t1e-110\t340\t54\t488\t1012\t2781\t3182",
                "lr_0\tVIRAL|NC_003977.2\t89.6\t510\t1e-150\t480\t491\t987\t1012\t3\t505",
            ]) + "\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(longread.subprocess, "run", fake_mmseqs)
    res = longread.call_insertions_from_bam(
        bam_p, sample="S_HBV_DIV", platform="ont", donor_fa=str(donor_fa), mmseqs_db=str(fake_db), threads=2
    )
    assert res["summary"]["donor_screen_unmapped"] == 1
    assert "hbv_div_unm" in res.get("donor_unmapped_qnames", [])
    assert len(res["standalone_loci"]) == 1
    assert res["standalone_loci"][0]["viruses"] == {"NC_003977.2": 1}
    assert res["calls"][0]["mode"] == "soft_clip"
    # HiFi / default strict min_pident=85.0 still rejects a single 78% hit
    def fake_mmseqs_78(cmd, **kw):
        from pathlib import Path as _P
        _P(cmd[4]).write_text("lr_0\tVIRAL|NC_003977.2\t78.0\t500\t1e-90\t280\t1\t500\t600\t1\t500\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
    monkeypatch.setattr(longread.subprocess, "run", fake_mmseqs_78)
    c_hifi = [{"_ins_seq": unm_hbv_seq, "meth": {"n_span": 1}, "local_depth": 20}]
    longread._classify_lr_inserts(c_hifi, str(fake_db), threads=2, platform="hifi")
    assert "classification" not in c_hifi[0]
    c_ont = [{"_ins_seq": unm_hbv_seq, "meth": {"n_span": 1}, "local_depth": 20}]
    longread._classify_lr_inserts(c_ont, str(fake_db), threads=2, platform="ont")
    assert c_ont[0]["classification"]["target"] == "VIRAL|NC_003977.2"


def test_screen_lr_uses_cached_mmi_and_records_donor_prescreen(tmp_path, monkeypatch):
    import io
    from wallaby import longread

    donor_fa = tmp_path / "lr_prescreen_v2.fa"
    donor_fa.write_text(">NC_003977.2\n" + "ACGT" * 40 + "\n", encoding="utf-8")
    hifi_mmi = tmp_path / "lr_prescreen_v2.hifi.mmi"
    hifi_mmi.write_bytes(b"fake_hifi_mmi")
    ont_mmi = tmp_path / "lr_prescreen_v2.ont.mmi"
    ont_mmi.write_bytes(b"fake_ont_mmi")
    cand_fa = tmp_path / "cands.fa"
    cand_fa.write_text(">sc_0\n" + "ACGT" * 40 + "\n", encoding="utf-8")

    seen_targets = []

    class _FakeProc:
        def __init__(self, cmd, **kw):
            seen_targets.append((cmd[2], cmd[-2]))
            self.stdout = io.StringIO("sc_0\t160\t0\t160\t+\tNC_003977.2\t160\t0\t160\t155\t160\t60\n")
            self.returncode = 0

        def communicate(self, timeout=None):
            return ("", "")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/minimap2" if name == "minimap2" else None)
    monkeypatch.setattr(longread.subprocess, "Popen", _FakeProc)

    acc_h, top_h = longread._screen_lr_candidates_against_donors(cand_fa, donor_fa, platform="hifi", threads=2)
    assert acc_h == {"sc_0"} and top_h["sc_0"][0] == "NC_003977.2"
    acc_o, _ = longread._screen_lr_candidates_against_donors(cand_fa, donor_fa, platform="ont", threads=2)
    assert acc_o == {"sc_0"}
    assert seen_targets == [
        ("map-hifi", str(hifi_mmi)),
        ("map-ont", str(ont_mmi)),
    ]

    # Empty BAM still records donor_prescreen when donor_fa exists
    pysam = pytest.importorskip("pysam")
    bam_p = tmp_path / "empty.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header):
        pass
    pysam.index(str(bam_p))
    res = longread.call_insertions_from_bam(bam_p, sample="S_EMPTY", platform="hifi", donor_fa=str(donor_fa))
    assert res["summary"]["donor_prescreen"] == "lr_prescreen_v2.fa"


def test_audit2_3_5_cancel_longread_regressions(tmp_path, monkeypatch):
    import random
    import threading
    from wallaby import longread

    pysam = pytest.importorskip("pysam")
    rng = random.Random(99)
    mkseq = lambda n: "".join(rng.choices("ACGT", k=n))

    # AUDIT-2: _local_bam_depth separates ref_span vs alt_span (excludes CIGAR I / clip / SA near pos) & no max() clamp
    bam_p = tmp_path / "lr_audit.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20_000}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        # Coordinate-sorted: alt reads at 4700 first, then ref reads at 4800
        # 2 alt CIGAR-I reads of different lengths (100 and 300) + 1 low-complexity CIGAR-I read (poly-A, dropped!)
        for nm, ilen, iseq in (("alt_1", 100, mkseq(100)), ("alt_2", 300, mkseq(300)), ("alt_lc", 200, "A" * 200)):
            r = pysam.AlignedSegment(out.header)
            r.query_name = nm
            r.reference_id = 0
            r.reference_start = 4_700
            r.flag = 0
            r.mapping_quality = 60
            r.cigar = [(0, 300), (1, ilen), (0, 300)]
            r.query_sequence = mkseq(300) + iseq + mkseq(300)
            r.query_qualities = pysam.qualitystring_to_array("?" * (600 + ilen))
            out.write(r)
        for i in range(4):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"ref_{i}"
            r.reference_id = 0
            r.reference_start = 4_800
            r.flag = 0
            r.mapping_quality = 60
            r.cigar = [(0, 400)]
            r.query_sequence = mkseq(400)
            r.query_qualities = pysam.qualitystring_to_array("?" * 400)
            out.write(r)
    pysam.index(str(bam_p))

    with pysam.AlignmentFile(str(bam_p), "rb") as bam:
        ref_sp, alt_sp = longread._local_bam_depth(bam, "chr1", 5_001)
    assert (ref_sp, alt_sp) == (4, 3)

    res = longread.call_insertions_from_bam(bam_p, sample="S_AUD", platform="hifi")
    assert len(res["calls"]) == 1
    c = res["calls"][0]
    assert c["meth"]["n_span"] == 2
    assert c["meth"]["ref_span"] == 4 and c["meth"]["alt_span"] == 3 and c["local_depth"] == 7
    assert c["ins_len"] == 200  # median(100, 300) == 200, NOT max()==300
    assert c["stdev_len"] == 100.0 and c["stdev_pos"] == 0.0
    assert res["summary"]["drop_reasons"]["low_complexity"] == 1

    # AUDIT-3: >1 kb low-complexity sampling catches pure repeat behind clean prefix
    assert longread._is_lr_low_complexity(mkseq(400) + ("ATAT" * 300)) is True
    assert longread._is_lr_low_complexity(mkseq(1600)) is False

    # L2-1: _pair_opposing_soft_clips was deleted so opposing soft clips remain honest single_junction events
    assert not hasattr(longread, "_pair_opposing_soft_clips")
    assert "soft_clip_pair" not in longread._MODE_PRIORITY

    # AUDIT-5: unified _cluster_lr_events prefers collinear over shadowed soft_clip and records drop_reasons
    clusters, drops = longread._cluster_lr_events({"chr1": [
        {"name": "a", "chr": "chr1", "pos": 1000, "mode": "cigar_i", "ins_len": 200},
        {"name": "b", "chr": "chr1", "pos": 1010, "mode": "soft_clip", "ins_len": 300},
    ]}, cluster_gap=200)
    assert len(clusters) == 1 and [x["name"] for x in clusters[0][1]] == ["a"]
    assert drops["shadowed_by_collinear"] == 1

    # P0-CANCEL-01: pre-set Event raises InterruptedError immediately without spawning subprocesses
    ev = threading.Event()
    ev.set()
    with pytest.raises(InterruptedError, match="cancelled"):
        longread.align_long_reads("fake.fq", "fake.fa", tmp_path / "out.bam", cancelled=ev)


def test_l3_find_sa_events_both_no_early_break_regression():
    """Loop 3 regression: mode='both' must never let a short/low-MAPQ or opposite-mode bridge mask valid SA events."""
    import pysam
    from wallaby import longread

    def make_rec(qlen, cigar, sa_tag):
        h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr2", "LN": 100000}]})
        r = pysam.AlignedSegment(h)
        r.query_name = "r1"
        r.reference_id = 0
        r.reference_start = 0
        r.flag = 0
        r.mapping_quality = 60
        r.cigar = cigar
        r.query_sequence = "A" * qlen
        r.set_tag("SA", sa_tag)
        return r

    # 1. Intervening 300 bp collinear segment b between 1000 bp a and c
    r1 = make_rec(3300, [(0, 1000), (4, 2300)], "chr1,1001,+,1100S300M1900S,60,0;chr1,1001,+,2300S1000M,60,0;")
    evs1 = longread._find_sa_events(r1, 50, 200, 20, mode="both", max_bridge=3, collinear_min_flank=500, collinear_min_mapq=30)
    assert any(e[5] == "sa_split" and e[6] == 1000 and e[7] == 60 for e in evs1)

    # 2. Intervening 300 bp MAPQ 25 translocation b between 1000 bp MAPQ 60 a and c
    r2 = make_rec(3600, [(0, 1000), (4, 2600)], "chr2,5000,+,1100S300M2200S,25,0;chr1,1001,+,2600S1000M,60,0;")
    evs2 = longread._find_sa_events(r2, 50, 200, 20, mode="both", max_bridge=3, collinear_min_flank=500, collinear_min_mapq=30)
    assert any(e[5] == "sa_split" and e[6] == 1000 and e[7] == 60 for e in evs2)
    assert any(e[5] == "sa_complex" and e[9] == "translocation" for e in evs2)

    # 3. Intervening 300 bp collinear segment b before 1000 bp deletion c (host_delta=-500)
    r3 = make_rec(3300, [(0, 1000), (4, 2300)], "chr1,1001,+,1100S300M1900S,60,0;chr1,1501,+,2300S1000M,60,0;")
    evs3 = longread._find_sa_events(r3, 50, 200, 20, mode="both", max_bridge=3, collinear_min_flank=500, collinear_min_mapq=30)
    assert any(e[5] == "sa_complex" and e[9] == "deletion" and e[4] == -500 for e in evs3)


def test_l6_link_paired_soft_clips_merges_hbv_split():
    """L10: opposing R+L soft_clip calls merge ONLY when canonical donor matches; win n_span stays site-anchored."""
    from wallaby import longread, loci

    c_r = {
        "chr": "chr5", "pos": 38040168, "ins_len": 1897, "mode": "soft_clip",
        "meth": {"clip_side": "R", "n_span": 1, "min_flank": 700, "junction_type": "single_junction"},
        "long_reads": [["SRR24181843.11602675/1", 4320, None, None, None, 0, ""]],
        "lr_read_ids": ["SRR24181843.11602675/1"],
        "classification": {"target": "V5|NC_003977.2", "bits": 167.0, "tstart": 213, "tend": 1800, "qstart": 1, "qend": 1897},
    }
    c_l = {
        "chr": "chr5", "pos": 38041461, "ins_len": 1143, "mode": "soft_clip",
        "meth": {"clip_side": "L", "n_span": 1, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [["SRR24181843.11602675/1", 4320, None, None, None, 0, ""]],
        "lr_read_ids": ["SRR24181843.11602675/1"],
        "classification": {"target": "V5|NC_028129.1", "bits": 449.0, "tstart": 32, "tend": 589, "qstart": 1, "qend": 1143},
    }
    # Sibling viral family (hepadnaviridae: HBV + WMHBV) merges into 1 call preserving losing clip in _paired_sc
    merged_hbv = longread._link_paired_soft_clips([dict(c_r, meth=dict(c_r["meth"])), dict(c_l, meth=dict(c_l["meth"]))])
    assert len(merged_hbv) == 1
    assert merged_hbv[0]["_paired_sc"]["pos"] == 38040168
    assert merged_hbv[0]["_paired_sc"]["classification"]["target"] == "V5|NC_003977.2"
    # Unrelated donors (e.g. HBV vs pBluescript vector) must stay separate
    c_vec = {**c_r, "classification": {"target": "X52328.1", "bits": 400.0}}
    assert len(longread._link_paired_soft_clips([c_vec, c_l])) == 2
    # HUMAN_SELF| must never merge with a viral clip
    c_human = {**c_r, "classification": {"target": "HUMAN_SELF|AluY", "bits": 900.0}}
    assert len(longread._link_paired_soft_clips([c_human, c_l])) == 2
    # Unrelated-donor 1-read vs 10-read clusters must stay separate
    ids_10 = [f"r{k}" for k in range(1, 11)]
    c_1 = {
        "chr": "chr1", "pos": 1000, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "R", "n_span": 1, "n_duplex": 0, "n_simplex_q20": 1, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 1, ""]],
        "lr_read_ids": ["r1"],
        "classification": {"target": "V5|NC_003977.2", "bits": 400.0},
    }
    c_10 = {
        "chr": "chr1", "pos": 15000, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "L", "n_span": 10, "n_duplex": 0, "n_simplex_q20": 10, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [[rid, 2000, None, None, None, 0, ""] for rid in ids_10],
        "lr_read_ids": ids_10,
        "classification": {"target": "X52328.1", "bits": 390.0},
    }
    m10 = longread._link_paired_soft_clips([c_1, c_10])
    assert len(m10) == 2
    # Compatible canonical donor with >=2 reads on BOTH opposing clips merges to paired_soft_clip,
    # keeping win's n_span anchored to win's breakpoint (3) while lr_read_ids holds the union (4).
    c_2r = {
        "chr": "chr1", "pos": 1000, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "R", "n_span": 2, "n_duplex": 0, "n_simplex_q20": 2, "min_flank": 600, "local_depth": 10, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 0, ""], ["r2", 2000, None, None, None, 0, ""]],
        "lr_read_ids": ["r1", "r2"],
        "classification": {"target": "V5|NC_003977.2", "bits": 350.0},
    }
    c_2l = {
        "chr": "chr1", "pos": 1600, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "L", "n_span": 3, "n_duplex": 0, "n_simplex_q20": 3, "min_flank": 600, "local_depth": 12, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 0, ""], ["r3", 2000, None, None, None, 0, ""], ["r4", 2000, None, None, None, 0, ""]],
        "lr_read_ids": ["r1", "r3", "r4"],
        "classification": {"target": "VIRAL|NC_003977.2", "bits": 380.0},
    }
    m2 = longread._link_paired_soft_clips([c_2r, c_2l])
    assert len(m2) == 1
    assert m2[0]["meth"]["n_span"] == 3
    assert m2[0]["_paired_sc"]["n_span"] == 2
    assert set(m2[0]["lr_read_ids"]) == {"r1", "r2", "r3", "r4"}
    assert m2[0]["meth"]["local_depth"] == 12
    assert m2[0]["meth"]["junction_type"] == "paired_soft_clip"
    assert loci.is_lr_single_junction(m2[0]["meth"]) is False


def test_l9_paired_soft_clip_guards_and_opposing_cluster_split():
    """L9/L10: unclassified opposing clips stay separate; opposing R+L <=200 bp stay split."""
    from wallaby import longread

    c_1cls = {
        "chr": "chr1", "pos": 1000, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "R", "n_span": 1, "n_duplex": 0, "n_simplex_q20": 1, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 0, ""]],
        "lr_read_ids": ["r1"],
        "classification": {"target": "V5|NC_003977.2", "bits": 350.0},
    }
    c_2uncls = {
        "chr": "chr1", "pos": 1600, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "L", "n_span": 2, "n_duplex": 0, "n_simplex_q20": 2, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 0, ""], ["r2", 2000, None, None, None, 0, ""]],
        "lr_read_ids": ["r1", "r2"],
        "classification": None,
    }
    assert len(longread._link_paired_soft_clips([c_1cls, c_2uncls])) == 2

    c_2cls = {
        "chr": "chr1", "pos": 1000, "ins_len": 500, "mode": "soft_clip",
        "meth": {"clip_side": "R", "n_span": 2, "n_duplex": 0, "n_simplex_q20": 2, "min_flank": 600, "junction_type": "single_junction"},
        "long_reads": [["r1", 2000, None, None, None, 0, ""], ["r3", 2000, None, None, None, 0, ""]],
        "lr_read_ids": ["r1", "r3"],
        "classification": {"target": "V5|NC_003977.2", "bits": 350.0},
    }
    assert len(longread._link_paired_soft_clips([c_2cls, c_2uncls])) == 2

    # Opposing R+L soft_clip events from the same read within <=200 bp remain in separate clusters
    clusters, drops = longread._cluster_lr_events({"chr1": [
        {"name": "r1", "pos": 1000, "ins_len": 400, "mode": "soft_clip", "side": "R"},
        {"name": "r1", "pos": 1004, "ins_len": 400, "mode": "soft_clip", "side": "L"},
    ]})
    assert len(clusters) == 2
    assert {c[1][0]["side"] for c in clusters} == {"L", "R"}
    assert drops.get("same_read_dedup", 0) == 0


def test_sa_complex_dedup_anchor_b_shadow_soft_clip_and_rank():
    from wallaby import longread, loci

    # Anchor B dedup + soft_clip shadowing inside sa_complex cluster
    clusters, drops = longread._cluster_lr_events({"chr8": [
        {"name": "r1", "pos": 1000, "ins_len": 400, "mode": "sa_complex", "mate_chr": "chr8", "mate_pos": 5000},
        {"name": "r1", "pos": 5005, "ins_len": 400, "mode": "soft_clip", "side": "L"},
        {"name": "r2", "pos": 1020, "ins_len": 350, "mode": "soft_clip", "side": "R"},
    ]}, cluster_gap=200)
    assert len(clusters) == 1
    assert [x["mode"] for x in clusters[0][1]] == ["sa_complex"]
    assert drops.get("same_read_dedup", 0) == 1
    assert drops.get("shadowed_by_sa_complex", 0) == 1

    # lr_meth_rank: dual-end collinear (2) > non-collinear sa_complex (1) > single_junction (0)
    r_col = loci.lr_meth_rank({"n_span": 1})
    r_sa = loci.lr_meth_rank({"sv_type": "duplication", "host_delta": 1000, "n_span": 10})
    r_sc = loci.lr_meth_rank({"junction_type": "single_junction", "n_span": 100})
    assert r_col > r_sa > r_sc








