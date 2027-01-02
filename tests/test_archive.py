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
    parse_cigar_metrics,
    should_keep_pair,
)


def _sam_rec(qname, flag, rname="chr1", pos=100, mapq=60, cigar="150M", rnext="=", pnext=300, tlen=350, seq=None, qual=None, tags=()):
    seq = seq or ("A" * 150)
    qual = qual or ("F" * len(seq))
    return [qname, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), seq, qual, *tags]


def test_parse_cigar_metrics():
    assert parse_cigar_metrics("*")[:3] == (0, 0, 0)
    assert parse_cigar_metrics("150M")[:3] == (0, 0, 150)
    assert parse_cigar_metrics("10H5S135M")[:3] == (15, 0, 135)
    assert parse_cigar_metrics("120M20S10H")[:3] == (0, 30, 120)
    assert parse_cigar_metrics("15S120M2D15S")[:3] == (15, 15, 122)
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

    # U7b + L6-1: CRAM_LEVEL=2, default low-mem -K 150M / sort -m 256M, explicit override, fused vs fallback chains
    assert CRAM_LEVEL == "2"
    cmds_fused, need_idx_f = build_archive_commands(
        ["fastp"], 12, "ref.mmi", "st.json", "drop", "d.gz", 4, "sort", "ref.fa", "out.cram", "out.cram.crai", fused=True
    )
    assert need_idx_f is False and len(cmds_fused) == 4
    assert "-K" in cmds_fused[1] and cmds_fused[1][cmds_fused[1].index("-K") + 1] == "150M"
    assert "-m" in cmds_fused[3] and cmds_fused[3][cmds_fused[3].index("-m") + 1] == "256M"
    assert "--write-index" in cmds_fused[3] and "cram,version=3.1,level=2" in cmds_fused[3]

    cmds_hi, _ = build_archive_commands(
        ["fastp"], 12, "ref.mmi", "st.json", "drop", "d.gz", 4, "sort", "ref.fa", "out.cram", "out.cram.crai",
        mm2_k="500M", sort_mem="512M", fused=True,
    )
    assert cmds_hi[1][cmds_hi[1].index("-K") + 1] == "500M"
    assert cmds_hi[3][cmds_hi[3].index("-m") + 1] == "512M"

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
        import threading
        ev = threading.Event()
        ev.set()
        assert detect_uniform_5p_clip(f_p1, f_p2, mmi, threads=2, cancelled=ev) == (0, 0)


def test_l5_2_multichunk_header_depth_parity_and_l5_3_5_archive_controls(tmp_path: Path, monkeypatch):
    import asyncio
    import gzip
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive

    # L5-2: @SQ lines spanning multiple small chunks must all appear in depth track with exact parity
    sam_lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:chr1\tLN:3000",
        "@SQ\tSN:chr2\tLN:3000",
        "@SQ\tSN:chrX\tLN:3000",
        "@PG\tID:mm2\tPN:minimap2",
        "\t".join(_sam_rec("q1", 99, rname="chr1", pos=100, tlen=300)),
        "\t".join(_sam_rec("q1", 147, rname="chr1", pos=250, tlen=-300)),
        "\t".join(_sam_rec("q2", 99, rname="chr2", pos=500, tlen=300)),
        "\t".join(_sam_rec("q2", 147, rname="chr2", pos=650, tlen=-300)),
        "\t".join(_sam_rec("q3", 99, rname="chrX", pos=1200, tlen=300)),
        "\t".join(_sam_rec("q3", 147, rname="chrX", pos=1350, tlen=-300)),
    ]
    raw_sam = "\n".join(sam_lines) + "\n"
    d_py = tmp_path / "py.depth.gz"
    d_nb = tmp_path / "nb.depth.gz"
    st_py = filter_sam_stream(io.StringIO(raw_sam), io.StringIO(), depth_out=d_py, bin_bp=1000)
    # 40-byte chunk forces @SQ lines for chr1/chr2/chrX across separate chunks before alignments arrive
    st_nb = filter_sam_binary(io.BytesIO(raw_sam.encode("utf-8")), io.BytesIO(), depth_out=d_nb, bin_bp=1000, chunk_bytes=40)
    assert st_nb == st_py
    with gzip.open(d_py, "rb") as f1, gzip.open(d_nb, "rb") as f2:
        b_py, b_nb = f1.read(), f2.read()
    assert b_nb == b_py
    hdr = json.loads(b_nb.split(b"\n", 1)[0].decode("utf-8"))
    assert hdr["chroms"] == [["chr1", 3], ["chr2", 3], ["chrX", 3]]

    # L5-3 + L5-5: trim_front_flags, auto_trim reuse skips re-probing, and <=20 GB budget reserves full memory_gb
    assert archive.trim_front_flags((10, 0)) == ["--trim_front1", "10"]
    assert archive.trim_front_flags((9, 11)) == ["--trim_front1", "9", "--trim_front2", "11"]
    assert archive.trim_front_flags(None) == []

    recorded = {}

    class FakeBudget:
        memory_gb = 19

        @asynccontextmanager
        async def reserve(self, kind, name, *, least=1, most=1, memory_gb=1):
            recorded["mem_gb"] = memory_gb
            yield 16

    async def fake_run_chain(commands, log_path, label):
        recorded["commands"] = commands
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        cram_out = commands[-1][commands[-1].index("-o") + 1]
        if "##idx##" in str(cram_out):
            c_p, i_p = str(cram_out).split("##idx##", 1)
            Path(c_p).write_bytes(b"CRAM")
            Path(i_p).write_bytes(b"CRAI")
        else:
            Path(cram_out).write_bytes(b"CRAM")

    monkeypatch.setattr(archive, "detect_uniform_5p_clip", lambda *a, **k: (_ for _ in ()).throw(AssertionError("should not re-probe")))
    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    summary = asyncio.run(archive.archive_sample(
        "S_TAG", (r1, r2), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch", tmp_path / "work", tmp_path / "scan", None,
        FakeBudget(), SimpleNamespace(threads=16), trim=True, floor_gb=0.0, auto_trim=(10, 10),
    ))
    assert summary is not None
    assert recorded["mem_gb"] == 19, "L5-5: archive must reserve full budget.memory_gb when <= 20 GB"
    assert "--trim_front1" in recorded["commands"][0] and "10" in recorded["commands"][0]
    sidecar = json.loads((tmp_path / "arch" / "S_TAG.wra.json").read_text(encoding="utf-8"))
    assert sidecar["auto_trim_front"] == [10, 10]


def test_u9b_archive_on_progress_checkpoints_and_streamed_ticker(tmp_path: Path, monkeypatch):
    import asyncio
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive, fetch, stream

    class FakeBudget:
        memory_gb = 24

        @asynccontextmanager
        async def reserve(self, *a, **k):
            yield 16

    # 1. Non-streamed FASTQ checkpoints (probing 5' clip -> aligning & filtering -> indexing CRAM -> saving to archive)
    seen_fq = []

    async def fake_run_chain_fq(commands, log_path, label):
        if len(commands) > 1:
            st_idx = commands[2].index("--stats") + 1
            Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
            cram_out = commands[-1][commands[-1].index("-o") + 1]
            Path(cram_out).write_bytes(b"CRAM")
        else:
            # samtools index fallback
            Path(f"{commands[0][-1]}.crai").write_bytes(b"CRAI")

    monkeypatch.setattr(archive, "detect_uniform_5p_clip", lambda *a, **k: (0, 0))
    monkeypatch.setattr(archive, "run_chain", fake_run_chain_fq)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: False)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    asyncio.run(archive.archive_sample(
        "S_FQ", (r1, r2), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch1", tmp_path / "work1", tmp_path / "scan1", None,
        FakeBudget(), SimpleNamespace(threads=16), trim=True, floor_gb=0.0,
        on_progress=lambda p, n: seen_fq.append((p, n)),
    ))
    assert (5.0, "probing 5' clip") in seen_fq
    assert (15.0, "aligning & filtering") in seen_fq
    assert (70.0, "indexing CRAM") in seen_fq
    assert (90.0, "writing CRAM & depth to archive") in seen_fq
    assert (100.0, "saved CRAM") in seen_fq

    # 2. Streamed .sra ticker is strictly monotonic across probing -> (0,12) -> (1,14) -> (total,total) -> saving
    seen_sra = []
    total_slices = 20
    ev_ready = [asyncio.Event() for _ in range(total_slices)]
    for i in range(12):
        ev_ready[i].set()

    class FakeArchiveFeed:
        def __init__(self):
            self.mates = (r1, r2)
            self.ranges = [(1, 100)] * total_slices
            self._ready = ev_ready
            self._consumed = [0] * total_slices

        def counts(self):
            return (sum(c >= 2 for c in self._consumed), sum(e.is_set() for e in self._ready), len(self.ranges))

        async def start(self, threads):
            return (r1, r2)

        async def finish(self):
            return {"pairs": 10}

        async def abort(self):
            pass

        def close(self):
            pass

    feed_box = []

    async def fake_open(sra, folder):
        f = FakeArchiveFeed()
        feed_box.append(f)
        return f

    orig_sleep = asyncio.sleep
    tick_steps = 0

    async def fast_sleep(delay):
        nonlocal tick_steps
        if delay == 5:
            tick_steps += 1
            f = feed_box[0]
            if tick_steps == 1:
                f._consumed[0] = 2
                f._ready[12].set()
                f._ready[13].set()
            elif tick_steps == 2:
                for idx in range(total_slices):
                    f._ready[idx].set()
                    f._consumed[idx] = 2
            await orig_sleep(0)
        else:
            await orig_sleep(delay)

    async def fake_run_chain_sra(commands, log_path, label):
        for _ in range(6):
            await orig_sleep(0)
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        c_p, i_p = str(commands[-1][commands[-1].index("-o") + 1]).split("##idx##", 1)
        Path(c_p).write_bytes(b"CRAM")
        Path(i_p).write_bytes(b"CRAI")

    monkeypatch.setattr(stream.Feed, "open", staticmethod(fake_open))
    monkeypatch.setattr(archive, "run_chain", fake_run_chain_sra)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())
    monkeypatch.setattr(asyncio, "sleep", fast_sleep)
    sra_f = tmp_path / "S_SRA.sra"
    sra_f.write_bytes(b"SRA")
    scan_d = tmp_path / "scan2"
    scan_d.mkdir()
    (scan_d / "fastp.json").write_text(json.dumps({"adapter_cutting": {}}), encoding="utf-8")
    asyncio.run(archive.archive_sample(
        "S_SRA", fetch.Streamed(sra_f), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch2", tmp_path / "work2", scan_d, None,
        FakeBudget(), SimpleNamespace(threads=16), trim=True, floor_gb=0.0, auto_trim=None,
        on_stage=lambda st, p, n: seen_sra.append((st, p, n)),
    ))
    by_stage = {}
    for st, p, _n in seen_sra:
        by_stage.setdefault(st, []).append(p)
    for st, ps in by_stage.items():
        assert ps == sorted(ps), f"progress in stage {st} must be monotonic, got {seen_sra}"
    assert ("human_align", 1.0, "probing 5' clip") in seen_sra
    assert any(st == "human_align" and "0 of 20 slices (12 decoded)" in n and p == round(99.0 * 3.0 / 20, 1) for st, p, n in seen_sra), seen_sra
    assert any(st == "human_align" and "1 of 20 slices aligned to hg38" in n and p == round(99.0 * 4.25 / 20, 1) for st, p, n in seen_sra), seen_sra
    assert not any(st == "saving" and p == 25.0 for st, p, _n in seen_sra), "L6-5: streamed SRA must not flip to saving before stats_path exists"
    assert ("saving", 90.0, "writing CRAM & depth to archive") in seen_sra
    assert ("saving", 100.0, "saved CRAM") in seen_sra


def test_l6_1_low_mem_archive_caps_and_prune_stale_archive_tmp(tmp_path: Path, monkeypatch):
    import asyncio
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive, fetch, stream

    # 1. prune_stale_archive_tmp deletes stale dirs while preserving active_names
    work_root = tmp_path / "work"
    (work_root / "archive_tmp" / "SRR_ORPHAN").mkdir(parents=True)
    (work_root / "archive_tmp" / "SRR_ORPHAN" / "partial.bam").write_bytes(b"1234")
    (work_root / "archive_tmp" / "SRR_ACTIVE").mkdir(parents=True)
    removed = archive.prune_stale_archive_tmp(work_root, active_names=("SRR_ACTIVE",))
    assert removed == ["SRR_ORPHAN"]
    assert not (work_root / "archive_tmp" / "SRR_ORPHAN").exists()
    assert (work_root / "archive_tmp" / "SRR_ACTIVE").exists()

    # 2. <=24 GB budget caps mm2_t<=14, -K 150M, sort -m 256M, disk feed dir (not /dev/shm), <=6 decoders
    r1 = tmp_path / "r1.fq"
    r2 = tmp_path / "r2.fq"
    r1.write_text("@r\nAAAA\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@r\nTTTT\n+\nFFFF\n", encoding="utf-8")
    sra_f = tmp_path / "S_LOW.sra"
    sra_f.write_bytes(b"SRA")
    scan_d = tmp_path / "scan_low"
    scan_d.mkdir()
    (scan_d / "fastp.json").write_text(json.dumps({"adapter_cutting": {}}), encoding="utf-8")

    seen = {}

    class FakeLowMemBudget:
        memory_gb = 21

        @asynccontextmanager
        async def reserve(self, kind, name, *, least=1, most=1, memory_gb=1):
            yield 26

    class FakeFeed:
        def __init__(self, folder):
            seen["feed_folder"] = Path(folder)
            self.mates = (r1, r2)
            self.ranges = [(1, 10)]
            self._ready = [asyncio.Event()]
            self._ready[0].set()
            self._consumed = [2]

        async def start(self, threads):
            seen["decoders"] = threads
            return (r1, r2)

        async def finish(self):
            return {"pairs": 10}

        async def abort(self):
            pass

        def close(self):
            pass

    async def fake_open(sra, folder):
        return FakeFeed(folder)

    async def fake_run_chain(commands, log_path, label):
        seen["commands"] = commands
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        c_p, i_p = str(commands[-1][commands[-1].index("-o") + 1]).split("##idx##", 1)
        Path(c_p).write_bytes(b"CRAM")
        Path(i_p).write_bytes(b"CRAI")

    monkeypatch.setattr(stream.Feed, "open", staticmethod(fake_open))
    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())

    asyncio.run(archive.archive_sample(
        "S_LOW", fetch.Streamed(sra_f), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch_low", work_root, scan_d, None,
        FakeLowMemBudget(), SimpleNamespace(threads=26), trim=True, floor_gb=0.0, auto_trim=(0, 0),
    ))
    mm2_cmd = seen["commands"][1]
    sort_cmd = seen["commands"][3]
    assert int(mm2_cmd[mm2_cmd.index("-t") + 1]) <= 14
    assert mm2_cmd[mm2_cmd.index("-K") + 1] == "150M"
    assert sort_cmd[sort_cmd.index("-m") + 1] == "256M"
    assert seen["decoders"] <= 6
    assert str(seen["feed_folder"]).startswith(str(work_root / "archive_tmp" / "S_LOW" / "feed"))


def test_option2c_high_mem_caps_arch_most_to_24_and_leaves_scan_threads(tmp_path: Path, monkeypatch):
    import asyncio
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive

    seen = {}

    class FakeHighMemBudget:
        memory_gb = 33

        @asynccontextmanager
        async def reserve(self, kind, name, *, least=1, most=1, memory_gb=1):
            seen["least"] = least
            seen["most"] = most
            seen["memory_gb"] = memory_gb
            yield most

    async def fake_run_chain(commands, log_path, label):
        seen["commands"] = commands
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        c_p, i_p = str(commands[-1][commands[-1].index("-o") + 1]).split("##idx##", 1)
        Path(c_p).write_bytes(b"CRAM")
        Path(i_p).write_bytes(b"CRAI")

    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")

    summary = asyncio.run(archive.archive_sample(
        "S_HI", (r1, r2), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch_hi", tmp_path / "work_hi", tmp_path / "scan_hi", None,
        FakeHighMemBudget(), SimpleNamespace(threads=32), trim=True, floor_gb=0.0, auto_trim=(0, 0),
    ))
    assert summary is not None
    assert seen["most"] == 28
    assert seen["memory_gb"] == 16
    mm2_cmd = seen["commands"][1]
    sort_cmd = seen["commands"][3]
    # L6-5: mm2_t subtracts fastp_t (3) + sam_t (4) from granted (28) -> 21
    assert int(mm2_cmd[mm2_cmd.index("-t") + 1]) == 21
    assert mm2_cmd[mm2_cmd.index("-K") + 1] == "150M"
    assert sort_cmd[sort_cmd.index("-m") + 1] == "256M"


def test_compact_mem_stays_active_at_43gb_with_disk_feed(tmp_path: Path, monkeypatch):
    import asyncio
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive, fetch, stream

    seen = {}

    class Fake43Budget:
        memory_gb = 43

        @asynccontextmanager
        async def reserve(self, kind, name, *, least=1, most=1, memory_gb=1):
            seen["least"] = least
            seen["most"] = most
            seen["memory_gb"] = memory_gb
            yield most

    r1, r2 = tmp_path / "p1.fq", tmp_path / "p2.fq"
    r1.write_text("@r\nAAAA\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@r\nTTTT\n+\nFFFF\n", encoding="utf-8")
    sra_f = tmp_path / "S43.sra"
    sra_f.write_bytes(b"SRA")
    scan_d = tmp_path / "scan_43"
    scan_d.mkdir()
    (scan_d / "fastp.json").write_text(json.dumps({"adapter_cutting": {}}), encoding="utf-8")
    work_root = tmp_path / "work_43"

    class FakeFeed:
        def __init__(self, folder):
            seen["feed_folder"] = str(folder)
            self.mates = (r1, r2)
            self.ranges = [(1, 10)]
            self._ready = [asyncio.Event()]
            self._ready[0].set()
            self._consumed = [2]

        async def start(self, decoders):
            seen["decoders"] = decoders
            return self.mates

        async def finish(self):
            return {"pairs": 10}

        async def abort(self):
            pass

        def close(self):
            pass

    async def fake_open(sra, folder):
        return FakeFeed(folder)

    async def fake_run_chain(commands, log_path, label):
        seen["commands"] = commands
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        c_p, i_p = str(commands[-1][commands[-1].index("-o") + 1]).split("##idx##", 1)
        Path(c_p).write_bytes(b"CRAM")
        Path(i_p).write_bytes(b"CRAI")
        return []

    monkeypatch.setattr(stream.Feed, "open", staticmethod(fake_open))
    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: archive.archive_paths(d, n)["json"].exists())

    stages = []
    asyncio.run(archive.archive_sample(
        "S43", fetch.Streamed(sra_f), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
        tmp_path / "arch_43", work_root, scan_d, None,
        Fake43Budget(), SimpleNamespace(threads=32), trim=True, floor_gb=0.0, auto_trim=(0, 0),
        on_stage=lambda st, p, n: stages.append((st, p, n)),
    ))
    assert ("human_align", 0.0, "reading SRA index") in stages
    assert ("human_align", 0.5, "decoding first of 1 slices") in stages
    mm2_cmd = seen["commands"][1]
    assert int(mm2_cmd[mm2_cmd.index("-t") + 1]) == 21
    assert mm2_cmd[mm2_cmd.index("-K") + 1] == "150M"
    assert seen["memory_gb"] == 16
    assert str(seen["feed_folder"]).startswith(str(work_root / "archive_tmp" / "S43" / "feed"))


def test_l6_4_archive_post_copy_integrity_failure_removes_sidecar(tmp_path: Path, monkeypatch):
    import asyncio
    import json
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import archive

    class FakeBudget:
        memory_gb = 32

        @asynccontextmanager
        async def reserve(self, kind, name, *, least=1, most=1, memory_gb=1):
            yield 16

    async def fake_run_chain(commands, log_path, label):
        st_idx = commands[2].index("--stats") + 1
        Path(commands[2][st_idx]).write_text(json.dumps({"total_pairs": 10, "kept_pairs": 1, "kept_fraction": 0.1}), encoding="utf-8")
        c_p, i_p = str(commands[-1][commands[-1].index("-o") + 1]).split("##idx##", 1)
        Path(c_p).write_bytes(b"CORRUPT_CRAM")
        Path(i_p).write_bytes(b"CRAI")

    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    arch_dir = tmp_path / "arch_bad"
    with pytest.raises(RuntimeError, match="post-copy integrity check"):
        asyncio.run(archive.archive_sample(
            "S_BAD", (r1, r2), tmp_path / "hg38.fa", tmp_path / "hg38.sr.mmi",
            arch_dir, tmp_path / "work_bad", tmp_path / "scan_bad", None,
            FakeBudget(), SimpleNamespace(threads=16), trim=True, floor_gb=0.0, auto_trim=(0, 0),
        ))
    assert not (arch_dir / "S_BAD.wra.json").exists(), "bad sidecar must be removed when post-copy check fails"


def test_option2d_fused_cached_depth_kernel_exact_parity_and_retry_safety(tmp_path: Path):
    import gzip
    from wallaby import archive

    compiled = archive._get_numba_filter()
    assert compiled is not None and len(compiled) == 2

    # Build a rich SAM covering all 7 Profile B keep reasons, dropped concordant pairs, low-MAPQ/secondary/dup exclusions,
    # multi-chunk @SQ headers, and >2048 records in one QNAME group to exercise status == -2 retry without double-counting!
    sam_lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:chr1\tLN:5000",
        "@SQ\tSN:chr2\tLN:5000",
        "@SQ\tSN:chrM\tLN:2000",
        "@SQ\tSN:chrUn_decoy\tLN:2000",
        "@PG\tID:mm2\tPN:minimap2",
        # Clean concordant pair (dropped from CRAM, counted in chr1 depth!)
        "\t".join(_sam_rec("clean1/1", 99, rname="chr1", pos=100, mapq=60, cigar="100M", tlen=300, seq="A" * 100)),
        "\t".join(_sam_rec("clean1/2", 147, rname="chr1", pos=250, mapq=60, cigar="100M", tlen=-300, seq="C" * 100)),
        # Low MAPQ (<20) and duplicate/secondary/supplementary (excluded from depth!)
        "\t".join(_sam_rec("lowmq", 99, rname="chr1", pos=150, mapq=10, cigar="100M", tlen=300)),
        "\t".join(_sam_rec("lowmq", 147, rname="chr1", pos=250, mapq=10, cigar="100M", tlen=-300)),
        "\t".join(_sam_rec("dup1", 99 | 0x400, rname="chr1", pos=150, mapq=60, cigar="100M", tlen=300)),
        "\t".join(_sam_rec("dup1", 147 | 0x400, rname="chr1", pos=250, mapq=60, cigar="100M", tlen=-300)),
        # Clipped + discordant + indel + high NM + unmapped + supplementary + low_mapq_clip
        "\t".join(_sam_rec("clip1", 99, rname="chr2", pos=1100, mapq=60, cigar="15S85M", tlen=300, seq="G" * 100)),
        "\t".join(_sam_rec("clip1", 147, rname="chr2", pos=1250, mapq=60, cigar="100M", tlen=-300, seq="T" * 100)),
        "\t".join(_sam_rec("disc1", 97, rname="chr1", pos=2100, mapq=60, cigar="100M", rnext="chr2", tlen=0)),
        "\t".join(_sam_rec("disc1", 145, rname="chr2", pos=2200, mapq=60, cigar="100M", rnext="chr1", tlen=0)),
        "\t".join(_sam_rec("indel1", 99, rname="chrM", pos=500, mapq=60, cigar="40M5I55M", tlen=250)),
        "\t".join(_sam_rec("indel1", 147, rname="chrM", pos=600, mapq=60, cigar="100M", tlen=-250)),
        "\t".join(_sam_rec("nm1", 99, rname="chr2", pos=3100, mapq=60, cigar="100M", tlen=250, tags=("NM:i:6",))),
        "\t".join(_sam_rec("nm1", 147, rname="chr2", pos=3200, mapq=60, cigar="100M", tlen=-250)),
        "\t".join(_sam_rec("unmap1", 73, rname="chr1", pos=3500, mapq=60, cigar="100M", tlen=0)),
        "\t".join(_sam_rec("unmap1", 133, rname="chr1", pos=3500, mapq=0, cigar="*", tlen=0)),
        "\t".join(_sam_rec("lmqc1", 99, rname="chr1", pos=4100, mapq=0, cigar="6S94M", tlen=250)),
        "\t".join(_sam_rec("lmqc1", 147, rname="chr1", pos=4200, mapq=0, cigar="100M", tlen=-250)),
        "\t".join(_sam_rec("supp1", 99, rname="chr2", pos=4100, mapq=60, cigar="100M", tlen=250, tags=("SA:Z:chr1,10,+,50S50M,60,0;",))),
        "\t".join(_sam_rec("supp1", 2147, rname="chr1", pos=10, mapq=60, cigar="50S50M", tlen=0)),
        # Large QNAME group (>1024 secondary records) to trigger grp_cap doubling (status == -2) mid-chunk
        "\t".join(_sam_rec("hugegrp", 99, rname="chr1", pos=1200, mapq=60, cigar="100M", tlen=250)),
        "\t".join(_sam_rec("hugegrp", 147, rname="chr1", pos=1300, mapq=60, cigar="100M", tlen=-250)),
        *["\t".join(_sam_rec("hugegrp", 256, rname="chr1", pos=1200, mapq=0, cigar="100M", tlen=0)) for _ in range(1030)],
        # Non-main chrom (ignored in depth)
        "\t".join(_sam_rec("decoy1", 99, rname="chrUn_decoy", pos=100, mapq=60, cigar="100M", tlen=250)),
        "\t".join(_sam_rec("decoy1", 147, rname="chrUn_decoy", pos=200, mapq=60, cigar="100M", tlen=-250)),
    ]
    raw_sam = "\n".join(sam_lines) + "\n"
    d_py, d_nb = tmp_path / "py_opt2d.depth.gz", tmp_path / "nb_opt2d.depth.gz"
    out_py, out_nb = io.StringIO(), io.BytesIO()
    st_py = filter_sam_stream(io.StringIO(raw_sam), out_py, q_mode="drop", depth_out=d_py, bin_bp=1000)
    # Small chunk_bytes=40 forces multi-chunk @SQ headers AND mid-chunk retries
    st_nb = filter_sam_binary(io.BytesIO(raw_sam.encode("utf-8")), out_nb, q_mode="drop", depth_out=d_nb, bin_bp=1000, chunk_bytes=40)
    assert st_nb == st_py
    assert out_nb.getvalue().decode("utf-8") == out_py.getvalue()
    with gzip.open(d_py, "rb") as f1, gzip.open(d_nb, "rb") as f2:
        assert f2.read() == f1.read()


def test_already_archived_verifies_sidecar_size_and_depth_track(tmp_path: Path):
    import json
    from wallaby.archive import already_archived, archive_paths

    adir = tmp_path / "arch"
    adir.mkdir()
    p = archive_paths(adir, "S1")
    p["cram"].write_bytes(b"x" * 16)
    p["crai"].write_bytes(b"y" * 8)
    p["json"].write_text(json.dumps({"cram_bytes": 32}), encoding="utf-8")
    assert already_archived(adir, "S1") is False  # cram_bytes mismatch

    p["json"].write_text(json.dumps({"cram_bytes": 16, "depth_track": "S1.wra.depth.gz"}), encoding="utf-8")
    assert already_archived(adir, "S1") is False  # missing depth_track

    p["depth"].write_bytes(b"")
    assert already_archived(adir, "S1") is False  # empty depth_track

    p["depth"].write_bytes(b"gzdata")
    # Real samtools quickcheck rejects dummy bytes (if samtools is installed)
    if shutil.which("samtools"):
        assert already_archived(adir, "S1") is False


def test_l2_already_archived_crai_depth_and_timeout(tmp_path: Path, monkeypatch):
    import gzip
    import json
    import subprocess
    from wallaby import archive

    adir = tmp_path / "arch"
    adir.mkdir()
    p = archive.archive_paths(adir, "S2")
    p["cram"].write_bytes(b"c" * 16)
    p["crai"].write_bytes(b"i" * 8)
    with gzip.open(p["depth"], "wb") as fh:
        fh.write(b"\x01\x02\x03")
    p["json"].write_text(
        json.dumps({"cram_bytes": 16, "crai_bytes": 99, "depth_track": "S2.wra.depth.gz"}),
        encoding="utf-8",
    )
    assert archive.already_archived(adir, "S2") is False  # crai_bytes mismatch

    p["json"].write_text(
        json.dumps({"cram_bytes": 16, "crai_bytes": 8, "depth_track": "S2.wra.depth.gz"}),
        encoding="utf-8",
    )
    p["depth"].write_bytes(b"NOT_GZIP")
    assert archive.already_archived(adir, "S2") is False  # invalid gzip depth track

    # Missing/zero sidecar sizes must fail closed
    p["json"].write_text(json.dumps({"depth_track": "S2.wra.depth.gz"}), encoding="utf-8")
    with gzip.open(p["depth"], "wb") as fh:
        fh.write(b"\x01\x02\x03" * 20)
    assert archive.already_archived(adir, "S2") is False

    # Half-truncated gzip depth track (first byte readable, EOF/CRC missing) must fail closed
    p["json"].write_text(
        json.dumps({"cram_bytes": 16, "crai_bytes": 8, "depth_track": "S2.wra.depth.gz"}),
        encoding="utf-8",
    )
    raw_gz = p["depth"].read_bytes()
    p["depth"].write_bytes(raw_gz[: len(raw_gz) // 2])
    assert archive._gzip_readable(p["depth"]) is False
    assert archive.already_archived(adir, "S2") is False

    with gzip.open(p["depth"], "wb") as fh:
        fh.write(b"\x01\x02\x03")
    monkeypatch.setattr(archive.shutil, "which", lambda name: "/usr/bin/samtools" if name == "samtools" else None)

    def _timeout(*a, **kw):
        assert kw.get("timeout") == 60
        raise subprocess.TimeoutExpired(cmd=a[0], timeout=60)

    monkeypatch.setattr(archive.subprocess, "run", _timeout)
    assert archive.already_archived(adir, "S2") is False  # fail closed on quickcheck timeout so raw reads stay safe


def test_l2_nb_filter_qual_star_no_buffer_overflow():
    import numpy as np
    from wallaby import archive

    seq = b"A" * 200
    sam_line = b"r1\t4\t*\t0\t0\t*\t*\t0\t0\t" + seq + b"\t*\n"
    data = np.frombuffer(sam_line, dtype=np.uint8)
    nl = len(sam_line) - 1
    f0e = sam_line.index(b"\t")
    f9s = sam_line.index(seq)
    f9e = f9s + 200
    f10s = f9e + 1
    f10e = f10s + 1
    # Budget tight enough to hold line with QUAL='*' (no extra 199 bytes) -> must return -1, NOT overflow
    tight_out = np.empty((nl - f0e) + 24, dtype=np.uint8)
    counts = np.zeros(9, dtype=np.int64)
    g = lambda v: np.array([v], dtype=np.int64)
    ret = archive._nb_eval_and_emit_depth(
        data, tight_out, 0, True, counts, 1,
        g(0), g(nl), g(f0e), g(f9s), g(f9e), g(f10s), g(f10e), g(4), g(1),
        g(-1), g(-1), g(0),
        np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.uint16),
        np.zeros(2, dtype=np.int64),
    )
    assert ret == -1
    big_out = np.empty(600, dtype=np.uint8)
    counts2 = np.zeros(9, dtype=np.int64)
    ret2 = archive._nb_eval_and_emit_depth(
        data, big_out, 0, True, counts2, 1,
        g(0), g(nl), g(f0e), g(f9s), g(f9e), g(f10s), g(f10e), g(4), g(1),
        g(-1), g(-1), g(0),
        np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.uint16),
        np.zeros(2, dtype=np.int64),
    )
    assert ret2 > 200 and ret2 <= big_out.shape[0]


def test_l4_gzip_readable_catches_zlib_error(tmp_path):
    import gzip
    from wallaby import archive

    gz_path = tmp_path / "sample.wra.depth.gz"
    gz_path.write_bytes(gzip.compress(b"A" * 512))
    assert archive._gzip_readable(gz_path) is True
    raw = bytearray(gz_path.read_bytes())
    raw[20] ^= 0xFF
    corrupt_path = tmp_path / "corrupt.wra.depth.gz"
    corrupt_path.write_bytes(bytes(raw))
    assert archive._gzip_readable(corrupt_path) is False


def test_l4_archive_sample_aborts_feed_on_early_error(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, fetch, stream

    events = []

    class FakeFeed:
        ranges = [(1, 100)]
        mates = (tmp_path / "R1.fq", tmp_path / "R2.fq")

        async def start(self, threads):
            events.append("start")
            raise RuntimeError("early single-end failure")

        async def finish(self):
            events.append("finish")

        async def abort(self):
            events.append("abort")

        def close(self):
            events.append("close")

    async def fake_open(sra, folder):
        events.append("open")
        return FakeFeed()

    sra = tmp_path / "S1.sra"
    sra.write_bytes(b"sra")
    recip = tmp_path / "hg38.fa"
    recip.write_text(">chr1\nACGT\n", encoding="utf-8")
    (tmp_path / "hg38.fa.hifi.mmi").write_bytes(b"")
    (tmp_path / "hg38.fa.mmi").write_bytes(b"idx")
    class _NullCtx:
        async def __aenter__(self):
            return 4

        async def __aexit__(self, *args):
            return False

    monkeypatch.setattr(stream.Feed, "open", fake_open)
    monkeypatch.setattr(archive, "_free_gb", lambda p: 999.0)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    budget = SimpleNamespace(memory_gb=16, jobs=[], reserve=lambda *a, **kw: _NullCtx())
    settings = SimpleNamespace(threads=4, memory_gb=16)
    with pytest.raises(RuntimeError, match="early single-end failure"):
        asyncio.run(archive.archive_sample(
            "S1", fetch.Streamed(sra), recip, tmp_path / "mmi",
            tmp_path / "arch", tmp_path / "work", tmp_path / "scan",
            None, budget, settings, trim=False, floor_gb=1.0,
        ))
    assert events == ["open", "start", "abort", "close"]


def test_l10_low_disk_archive_skip_and_detect_clip_cancel(tmp_path, monkeypatch):
    """L10-S2/S3: low-disk skip returns structured dict; detect_clip_async sets cancelled on task cancel."""
    import asyncio
    import threading
    from types import SimpleNamespace
    from wallaby import archive
    recip = tmp_path / "hg38.fa"
    recip.write_text(">chr1\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(archive, "_free_gb", lambda _p: 10.0)
    res = asyncio.run(archive.archive_sample(
        "S_LOW", (recip, recip), recip, tmp_path / "mmi",
        tmp_path / "arch", tmp_path / "work", tmp_path / "scan",
        None, SimpleNamespace(memory_gb=16, jobs=[]), SimpleNamespace(threads=4, memory_gb=16),
        trim=False, floor_gb=150.0, check_existing=False,
    ))
    assert res == {"skipped": "low_disk", "free_gb": 10.0, "floor_gb": 150.0}

    seen = []

    def slow_probe(r1, r2, mmi, *, threads=4, cancelled=None, proc_box=None):
        seen.append(cancelled)
        cancelled.wait(timeout=5.0)
        return (0, 0)

    monkeypatch.setattr(archive, "detect_uniform_5p_clip", slow_probe)

    async def _cancel_probe():
        t = asyncio.create_task(archive.detect_clip_async(recip, recip, tmp_path / "mmi", threads=2))
        for _ in range(50):
            if seen:
                break
            await asyncio.sleep(0.01)
        t.cancel()
        with pytest.raises(asyncio.CancelledError):
            await t

    asyncio.run(_cancel_probe())
    assert seen and isinstance(seen[0], threading.Event) and seen[0].is_set()


def test_detect_clip_async_stops_proc_and_probe_respects_cancel(tmp_path, monkeypatch):
    import asyncio
    import threading
    from wallaby import archive

    # 1. probe_5p_clip_from_sam exits early when cancelled is set
    ev = threading.Event()
    consumed = []

    def _infinite_sam():
        for i in range(1000):
            consumed.append(i)
            if i == 5:
                ev.set()
            yield f"r{i}\t0\tchr1\t10\t60\t10S90M\t*\t0\t0\t" + ("A" * 100) + "\t*\n"

    archive.probe_5p_clip_from_sam(_infinite_sam(), min_mapped=10, cancelled=ev)
    assert len(consumed) < 20

    # 2. detect_clip_async calls _stop_procs on captured Popen handle when cancelled
    stopped = []
    started = threading.Event()

    class FakeProc:
        pass

    fp = FakeProc()

    def fake_detect(r1, r2, mmi, *, threads=4, cancelled=None, proc_box=None):
        proc_box.append(fp)
        started.set()
        cancelled.wait(timeout=5.0)
        return (0, 0)

    monkeypatch.setattr(archive, "detect_uniform_5p_clip", fake_detect)
    monkeypatch.setattr(archive, "_stop_procs", lambda procs: stopped.extend(procs))
    dummy = tmp_path / "x"
    dummy.write_text("", encoding="utf-8")

    async def _run():
        t = asyncio.create_task(archive.detect_clip_async(dummy, dummy, dummy, threads=2))
        for _ in range(50):
            if started.is_set():
                break
            await asyncio.sleep(0.01)
        t.cancel()
        with pytest.raises(asyncio.CancelledError):
            await t

    asyncio.run(_run())
    assert stopped == [fp]






