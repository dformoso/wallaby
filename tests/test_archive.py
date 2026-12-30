"""Tests for Wallaby-lossless cleaned genome archiving (wallaby.archive)."""
import io
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from wallaby.archive import (
    filter_sam_binary,
    filter_sam_stream,
    parse_cigar_clips_and_aligned,
    parse_cigar_metrics,
    should_keep_pair,
)


def _sam_rec(qname, flag, rname="chr1", pos=100, mapq=60, cigar="150M", rnext="=", pnext=300, tlen=350, seq=None, qual=None, tags=()):
    seq = seq or ("A" * 150)
    qual = qual or ("F" * len(seq))
    return [qname, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), seq, qual, *tags]


def test_parse_cigar_clips_and_aligned():
    assert parse_cigar_clips_and_aligned("*") == (0, 0, 0)
    assert parse_cigar_clips_and_aligned("150M") == (0, 0, 150)
    assert parse_cigar_clips_and_aligned("10H5S135M") == (15, 0, 135)
    assert parse_cigar_clips_and_aligned("120M20S10H") == (0, 30, 120)
    assert parse_cigar_clips_and_aligned("15S120M2D15S") == (15, 15, 122)
    assert parse_cigar_metrics("15S70M4I50M2D15S") == (15, 15, 126, 4)


def test_filter_sam_rules():
    header = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:50000\n@SQ\tSN:chr2\tLN:50000\n"
    records = [
        # 1. Clean concordant pair -> DROP
        _sam_rec("clean", 99, pos=100, tlen=350, tags=["NM:i:1"]),
        _sam_rec("clean", 147, pos=300, tlen=-350, tags=["NM:i:0"]),
        # 2. Unmapped mate -> KEEP both primary mates
        _sam_rec("unmap", 73, pos=500, rnext="=", pnext=500, tlen=0, seq="C" * 150),
        _sam_rec("unmap", 133, rname="*", pos=0, mapq=0, cigar="*", rnext="=", pnext=500, tlen=0, seq="G" * 150),
        # 3. Soft-clipped >= 8 bp (Profile B) -> KEEP
        _sam_rec("clip8", 99, cigar="8S142M", tags=["NM:i:0"]),
        _sam_rec("clip8", 147, cigar="150M", tags=["NM:i:0"]),
        # 4. Short soft-clip (7 bp, MAPQ=60, proper, NM=0) -> DROP
        _sam_rec("clip7_ok", 99, cigar="7S143M", tags=["NM:i:0"]),
        _sam_rec("clip7_ok", 147, cigar="150M", tags=["NM:i:0"]),
        # 5. Supplementary alignment (0x800 / SA:Z:) -> KEEP primaries, drop 0x800 duplicate
        _sam_rec("supp", 99, cigar="143M7S", tags=["SA:Z:chr2,1000,+,7S143M,60,0;"]),
        _sam_rec("supp", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("supp", 2145, rname="chr2", pos=1000, cigar="7H143M", tags=["NM:i:0"]),
        # 6. Discordant pair (inter-chromosomal / large TLEN / improper flag) -> KEEP
        _sam_rec("disc_chr", 65, rname="chr1", rnext="chr2", pnext=200, tlen=0),
        _sam_rec("disc_chr", 129, rname="chr2", pos=200, rnext="chr1", pnext=100, tlen=0),
        _sam_rec("disc_tlen", 99, pos=100, pnext=2500, tlen=2500),
        _sam_rec("disc_tlen", 147, pos=2500, pnext=100, tlen=-2500),
        _sam_rec("disc_flag", 81, pos=100, pnext=300, tlen=350),
        _sam_rec("disc_flag", 161, pos=300, pnext=100, tlen=-350),
        # 7. Edit distance boundary: NM=5 (3.33% <= 3.5%) -> DROP; NM=6 (4.0% > 3.5%) -> KEEP
        _sam_rec("nm5_ok", 99, cigar="150M", tags=["NM:i:5"]),
        _sam_rec("nm5_ok", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("high_nm", 99, cigar="150M", tags=["NM:i:6"]),
        _sam_rec("high_nm", 147, cigar="150M", tags=["NM:i:0"]),
        # 8. Internal indel boundary: 2I -> DROP; 3I -> KEEP
        _sam_rec("indel2_ok", 99, cigar="74M2I74M", tags=["NM:i:2"]),
        _sam_rec("indel2_ok", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("indel3", 99, cigar="73M3I74M", tags=["NM:i:3"]),
        _sam_rec("indel3", 147, cigar="150M", tags=["NM:i:0"]),
        # 9. MAPQ=0 with 5 bp clip (>= 5 bp, Profile B) -> KEEP
        _sam_rec("mq0_clip", 99, mapq=0, cigar="5S145M", tags=["NM:i:0"]),
        _sam_rec("mq0_clip", 147, mapq=60, cigar="150M", tags=["NM:i:0"]),
    ]
    raw_sam = header + "".join("\t".join(r) + "\n" for r in records)
    out = io.StringIO()
    stats = filter_sam_stream(io.StringIO(raw_sam), out, q_mode="drop")

    assert stats["total_pairs"] == 13
    assert stats["kept_pairs"] == 9
    assert stats["reasons"]["unmapped"] == 1
    assert stats["reasons"]["clipped"] == 1
    assert stats["reasons"]["supplementary"] == 1
    assert stats["reasons"]["discordant"] == 3
    assert stats["reasons"]["high_nm"] == 1
    assert stats["reasons"]["indel"] == 1
    assert stats["reasons"]["low_mapq_clip"] == 1

    lines = out.getvalue().splitlines()
    assert lines[:3] == header.strip().splitlines()
    body = [ln.split("\t") for ln in lines[3:]]
    assert len(body) == 18  # 9 pairs x 2 primary mates (no 0x800 supplementary duplicate)
    assert [int(c[0]) for c in body] == [i for i in range(1, 10) for _ in (0, 1)]
    assert all(not (int(c[1]) & 0x900) for c in body)
    assert all(c[10] == "I" * len(c[9]) for c in body)
    assert should_keep_pair([_sam_rec("x", 99, cigar="8S142M")]) is True
    assert should_keep_pair([_sam_rec("x", 99, cigar="7S143M", tags=["NM:i:0"])]) is False
    assert should_keep_pair([_sam_rec("x", 99, cigar="73M3D74M", tags=["NM:i:3"])]) is True
    assert should_keep_pair([_sam_rec("x", 99, cigar="74M2D74M", tags=["NM:i:2"])]) is False


@pytest.mark.skipif(
    not (shutil.which("minimap2") and shutil.which("samtools")),
    reason="minimap2 and samtools required for CRAM 3.1 round-trip",
)
def test_cram31_roundtrip_with_real_samtools(tmp_path: Path):
    rng = random.Random(202612)

    def rand_dna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def rc(seq):
        return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    ref_seq = rand_dna(20_000)
    virus_seq = rand_dna(2_000)
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(ref_fa)], check=True)
    mmi = tmp_path / "ref.sr.mmi"
    subprocess.run(["minimap2", "-x", "sr", "-d", str(mmi), str(ref_fa)], check=True, capture_output=True)

    pairs = []
    # 50 clean concordant pairs
    for i in range(50):
        start = 500 + i * 300
        r1 = ref_seq[start : start + 150]
        r2 = rc(ref_seq[start + 200 : start + 350])
        pairs.append((f"clean_{i}", r1, r2))

    # 5 Wallaby-relevant pairs that MUST survive round-trip with exact bases
    expected = {
        "unmap_pair": (ref_seq[2000:2150], virus_seq[100:250]),
        "chimeric_split": (ref_seq[4000:4075] + virus_seq[300:375], rc(ref_seq[4250:4400])),
        "both_viral": (virus_seq[500:650], rc(virus_seq[700:850])),
        "discordant_far": (ref_seq[1000:1150], rc(ref_seq[15000:15150])),
        "high_mismatch": (
            "".join("T" if (k % 8 == 0 and ref_seq[8000 + k] != "T") else ("A" if k % 8 == 0 else ref_seq[8000 + k]) for k in range(150)),
            rc(ref_seq[8200:8350]),
        ),
    }
    for name, (r1, r2) in expected.items():
        pairs.append((name, r1, r2))

    fq = "".join(f"@{n}/1\n{r1}\n+\n{'F'*len(r1)}\n@{n}/2\n{r2}\n+\n{'F'*len(r2)}\n" for n, r1, r2 in pairs)
    mm2 = subprocess.run(
        ["minimap2", "-ax", "sr", "--secondary=no", str(mmi), "-"],
        input=fq, text=True, capture_output=True, check=True,
    )
    filtered_sam = io.StringIO()
    stats = filter_sam_stream(io.StringIO(mm2.stdout), filtered_sam, q_mode="drop")
    assert stats["total_pairs"] == 55
    assert stats["kept_pairs"] == 5

    cram = tmp_path / "sample.wra.cram"
    crai = tmp_path / "sample.wra.cram.crai"
    p_sort = subprocess.Popen(
        ["samtools", "sort", "-@", "1", "-m", "128M", "-T", str(tmp_path / "s"), "-u", "-"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE,
    )
    p_cram = subprocess.Popen(
        [
            "samtools", "view", "-@", "1", "-C", "-T", str(ref_fa),
            "--output-fmt-option", "version=3.1", "--output-fmt-option", "level=7",
            "-o", str(cram), "-",
        ],
        stdin=p_sort.stdout,
    )
    p_sort.stdout.close()
    p_sort.stdin.write(filtered_sam.getvalue().encode("utf-8"))
    p_sort.stdin.close()
    assert p_sort.wait() == 0
    assert p_cram.wait() == 0
    subprocess.run(["samtools", "index", str(cram)], check=True)
    assert cram.stat().st_size > 0
    assert crai.stat().st_size > 0

    out1 = tmp_path / "out1.fq"
    out2 = tmp_path / "out2.fq"
    p_col = subprocess.Popen(["samtools", "collate", "-O", "-u", str(cram)], stdout=subprocess.PIPE)
    p_fq = subprocess.Popen(
        ["samtools", "fastq", "-F", "0x900", "-1", str(out1), "-2", str(out2), "-0", "/dev/null", "-s", "/dev/null", "-"],
        stdin=p_col.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )
    p_col.stdout.close()
    assert p_col.wait() == 0
    assert p_fq.wait() == 0

    def read_fq(path):
        lines = path.read_text(encoding="utf-8").splitlines()
        return {lines[i][1:].split()[0].removesuffix("/1").removesuffix("/2"): lines[i + 1] for i in range(0, len(lines), 4)}

    rec1, rec2 = read_fq(out1), read_fq(out2)
    assert set(rec1) == set(rec2) == {"1", "2", "3", "4", "5"}
    recovered = {(rec1[k], rec2[k]) for k in rec1}
    assert recovered == set(expected.values())


def test_numba_filter_matches_python_byte_for_byte():
    header = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:50000\n@SQ\tSN:chr2\tLN:50000\n"
    records = [
        _sam_rec("clean", 99, pos=100, tlen=350, tags=["NM:i:1"]),
        _sam_rec("clean", 147, pos=300, tlen=-350, tags=["NM:i:0"]),
        _sam_rec("unmap/1", 73, pos=500, rnext="=", pnext=500, tlen=0, seq="C" * 150),
        _sam_rec("unmap/2", 133, rname="*", pos=0, mapq=0, cigar="*", rnext="=", pnext=500, tlen=0, seq="G" * 150),
        _sam_rec("clip8", 99, cigar="8S142M", tags=["NM:i:0"]),
        _sam_rec("clip8", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("clip7_ok", 99, cigar="7S143M", tags=["NM:i:0"]),
        _sam_rec("clip7_ok", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("supp", 99, cigar="143M7S", tags=["SA:Z:chr2,1000,+,7S143M,60,0;"]),
        _sam_rec("supp", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("supp", 2145, rname="chr2", pos=1000, cigar="7H143M", tags=["NM:i:0"]),
        _sam_rec("disc_chr", 65, rname="chr1", rnext="chr2", pnext=200, tlen=0),
        _sam_rec("disc_chr", 129, rname="chr2", pos=200, rnext="chr1", pnext=100, tlen=0),
        _sam_rec("disc_tlen", 99, pos=100, pnext=2500, tlen=2500),
        _sam_rec("disc_tlen", 147, pos=2500, pnext=100, tlen=-2500),
        _sam_rec("disc_flag", 81, pos=100, pnext=300, tlen=350),
        _sam_rec("disc_flag", 161, pos=300, pnext=100, tlen=-350),
        _sam_rec("nm5_ok", 99, cigar="150M", tags=["NM:i:5"]),
        _sam_rec("nm5_ok", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("high_nm", 99, cigar="150M", tags=["NM:i:6"]),
        _sam_rec("high_nm", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("indel2_ok", 99, cigar="74M2I74M", tags=["NM:i:2"]),
        _sam_rec("indel2_ok", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("indel3", 99, cigar="73M3D74M", tags=["NM:i:3"]),
        _sam_rec("indel3", 147, cigar="150M", tags=["NM:i:0"]),
        _sam_rec("mq0_clip", 99, mapq=0, cigar="5S145M", tags=["NM:i:0"]),
        _sam_rec("mq0_clip", 147, mapq=60, cigar="150M", tags=["NM:i:0"]),
    ]
    raw_sam = header + "".join("\t".join(r) + "\n" for r in records)
    for q_mode in ("drop", "keep"):
        out_py = io.StringIO()
        st_py = filter_sam_stream(io.StringIO(raw_sam), out_py, q_mode=q_mode)
        for chunk_bytes in (128, 4096):
            out_nb = io.BytesIO()
            st_nb = filter_sam_binary(io.BytesIO(raw_sam.encode("utf-8")), out_nb, q_mode=q_mode, chunk_bytes=chunk_bytes)
            assert st_nb == st_py, f"stats mismatch (q_mode={q_mode}, chunk={chunk_bytes}): {st_nb} != {st_py}"
            assert out_nb.getvalue() == out_py.getvalue().encode("utf-8"), f"bytes mismatch (q_mode={q_mode}, chunk={chunk_bytes})"


def test_u7a_and_u7b_uniform_5p_clip_and_cram_level2_commands(tmp_path: Path):
    from wallaby.archive import (
        CRAM_LEVEL,
        build_archive_commands,
        detect_uniform_5p_clip,
        probe_5p_clip_from_sam,
    )

    # U7b: CRAM_LEVEL=2, -K 500M, fused vs fallback command chains
    assert CRAM_LEVEL == "2"
    cmds_fused, need_idx_f = build_archive_commands(
        ["fastp"], 12, "ref.mmi", "st.json", "drop", "d.gz", 4, "sort", "ref.fa", "out.cram", "out.cram.crai", fused=True
    )
    assert need_idx_f is False and len(cmds_fused) == 4
    assert "-K" in cmds_fused[1] and cmds_fused[1][cmds_fused[1].index("-K") + 1] == "500M"
    assert "--write-index" in cmds_fused[3] and "cram,version=3.1,level=2" in cmds_fused[3]

    cmds_fb, need_idx_fb = build_archive_commands(
        ["fastp"], 12, "ref.mmi", "st.json", "drop", "d.gz", 4, "sort", "ref.fa", "out.cram", "out.cram.crai", fused=False
    )
    assert need_idx_fb is True and len(cmds_fb) == 5
    assert "level=2" in cmds_fb[4]

    # U7a: pure SAM probe handles + strand leading clips and - strand trailing clips (true 5' end)
    clean_sam = ["@HD\tVN:1.6\n"]
    pref_sam = ["@HD\tVN:1.6\n"]
    for i in range(250):
        clean_sam.append("\t".join(_sam_rec(f"c{i}", 99, cigar="150M")) + "\n")
        clean_sam.append("\t".join(_sam_rec(f"c{i}", 147, cigar="150M")) + "\n")
        # R1 (+ strand, flag 99) has 8S leading; R2 (- strand, flag 147) has 8S trailing = 5' end!
        pref_sam.append("\t".join(_sam_rec(f"p{i}", 99, cigar="8S142M")) + "\n")
        pref_sam.append("\t".join(_sam_rec(f"p{i}", 147, cigar="142M8S")) + "\n")
    assert probe_5p_clip_from_sam(clean_sam) == (0, 0)
    assert probe_5p_clip_from_sam(pref_sam) == (8, 8)

    if shutil.which("minimap2"):
        rng = random.Random(42)
        ref_seq = "".join(rng.choice("ACGT") for _ in range(12_000))
        rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        ref_fa = tmp_path / "ref.fa"
        ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
        mmi = tmp_path / "ref.sr.mmi"
        subprocess.run(["minimap2", "-x", "sr", "-d", str(mmi), str(ref_fa)], check=True, capture_output=True)
        c1, c2, p1, p2 = [], [], [], []
        for i in range(260):
            s = 200 + i * 35
            r1 = ref_seq[s : s + 150]
            r2 = rc(ref_seq[s + 200 : s + 350])
            c1.append(f"@c{i}\n{r1}\n+\n{'F'*150}\n")
            c2.append(f"@c{i}\n{r2}\n+\n{'F'*150}\n")
            p1.append(f"@p{i}\nGGGGGGGG{r1[:142]}\n+\n{'F'*150}\n")
            p2.append(f"@p{i}\nCCCCCCCC{r2[:142]}\n+\n{'F'*150}\n")
        f_c1, f_c2 = tmp_path / "c1.fq", tmp_path / "c2.fq"
        f_p1, f_p2 = tmp_path / "p1.fq", tmp_path / "p2.fq"
        f_c1.write_text("".join(c1), encoding="utf-8")
        f_c2.write_text("".join(c2), encoding="utf-8")
        f_p1.write_text("".join(p1), encoding="utf-8")
        f_p2.write_text("".join(p2), encoding="utf-8")
        assert detect_uniform_5p_clip(f_c1, f_c2, mmi, threads=2) == (0, 0)
        assert detect_uniform_5p_clip(f_p1, f_p2, mmi, threads=2) == (8, 8)
