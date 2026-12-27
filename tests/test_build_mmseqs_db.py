"""Unit tests for tools/build_mmseqs_db.py (HERV redirect, human masking intervals, donor selection, rmsk exemplars)."""
import gzip
import importlib.util
import io
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_mod():
    spec = importlib.util.spec_from_file_location("build_mmseqs_db", ROOT / "tools" / "build_mmseqs_db.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MOD = _load_mod()


def test_is_herv_header():
    assert MOD.is_herv_header("NC_022518.1 Human endogenous retrovirus K113 complete genome")
    assert MOD.is_herv_header("AF123456.1 HERV-W gag gene")
    assert MOD.is_herv_header("XX_1 endogenous retrovirus group H in human")
    assert not MOD.is_herv_header("NC_001802.1 Human immunodeficiency virus 1, complete genome")
    assert not MOD.is_herv_header("NC_032111.1 BeAn 58058 virus, complete genome")


def test_select_donor_fasta_prefers_masked(tmp_path):
    (tmp_path / "donors.unmasked.fa").write_text(">a\nACGT\n", encoding="utf-8")
    assert MOD.select_donor_fasta(tmp_path).name == "donors.unmasked.fa"
    (tmp_path / "donors.fa").write_text(">a\nNNNN\n", encoding="utf-8")
    assert MOD.select_donor_fasta(tmp_path).name == "donors.fa"


def test_copy_fasta_prefixed_redirects_herv(tmp_path):
    src = tmp_path / "viral.fna.gz"
    with gzip.open(src, "wt", encoding="utf-8") as fh:
        fh.write(">NC_022518.1 Human endogenous retrovirus K113 complete genome\nACGTACGT\n")
        fh.write(">NC_001802.1 Human immunodeficiency virus 1\nTTTTGGGG\n")
    out = io.StringIO()
    seen = set()
    total, bases, herv_n, herv_bp = MOD._copy_fasta_prefixed(src, out, "VIRAL|", seen, gz=True, herv_prefix="HUMAN_SELF|")
    text = out.getvalue()
    assert (total, bases, herv_n, herv_bp) == (2, 16, 1, 8)
    assert ">HUMAN_SELF|NC_022518.1\n" in text
    assert ">VIRAL|NC_001802.1\n" in text


def test_parse_sam_tile_hits_forward_reverse_and_filtering():
    sam = [
        "@HD\tVN:1.6",
        "0|100\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
        "0|100\t0\tchr1\t50\t60\t20S25M105S\t*\t0\t0\t*\t*",
        "0|100\t0\tchr1\t50\t60\t20S60M70S\t*\t0\t0\t*\t*",
        "1|200\t16\tchr2\t99\t60\t10H40M100H\t*\t0\t0\t*\t*",
    ]
    hits = MOD.parse_sam_tile_hits(sam, pad_bp=25, min_aligned=30)
    assert hits == {
        0: [(95, 205)],
        1: [(275, 365)],
    }


def test_apply_mask_and_drop_threshold():
    seq = "A" * 100
    masked, n_bp = MOD.apply_mask(seq, [(10, 30), (25, 45), (90, 120)])
    assert n_bp == 45
    assert masked[:10] == "A" * 10
    assert masked[10:45] == "N" * 35
    assert masked[45:90] == "A" * 45
    assert masked[90:] == "N" * 10


def test_mask_viral_against_human_drops_over_half(tmp_path, monkeypatch):
    viral_gz = tmp_path / "viral.fna.gz"
    masked_gz = tmp_path / "viral.masked.fna.gz"
    with gzip.open(viral_gz, "wt", encoding="utf-8") as fh:
        fh.write(">NC_DROP Mostly human\n" + "A" * 100 + "\n")
        fh.write(">NC_KEEP Partially human\n" + "C" * 100 + "\n")
        fh.write(">NC_022518.1 Human endogenous retrovirus K113\n" + "G" * 100 + "\n")

    class FakePipe:
        def __init__(self, lines):
            self.stdin = io.StringIO()
            self.stdout = io.StringIO("\n".join(lines) + "\n")
            self.stderr = io.StringIO("")
            self.stdin.close = lambda: None

        def wait(self):
            return 0

    fake_sam = [
        "0|0\t0\tchr1\t1\t60\t10S80M10S\t*\t0\t0\t*\t*",
        "1|0\t0\tchr1\t1\t60\t40S30M30S\t*\t0\t0\t*\t*",
    ]
    monkeypatch.setattr(MOD.subprocess, "Popen", lambda *a, **kw: FakePipe(fake_sam))
    stats = MOD.mask_viral_against_human(viral_gz, masked_gz, "/fake/hg38.fa", pad_bp=0, min_score=30, max_masked_frac=0.50, force=True)
    assert stats["records_kept"] == 1
    assert stats["records_masked"] == 1
    assert stats["records_dropped"] == 1
    assert stats["herv_preserved_for_human_self"] == 1
    recs = list(MOD.iter_fasta(masked_gz, gz=True))
    assert [h.split()[0] for h, _ in recs] == ["NC_KEEP", "NC_022518.1"]
    assert recs[0][1].count("N") == 30
    assert recs[1][1].count("N") == 0


def test_extract_rmsk_exemplars_prefix_and_cleanliness(tmp_path):
    pysam = pytest.importorskip("pysam")
    fa = tmp_path / "hg38.fa"
    seq_chr1 = ("A" * 200) + ("N" * 250) + ("C" * 300) + ("G" * 150) + ("T" * 120)
    fa.write_text(f">chr1\n{seq_chr1}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    bed = tmp_path / "rmsk.bed.gz"
    with gzip.open(bed, "wt", encoding="utf-8") as fh:
        fh.write("chr1\t200\t450\tSINE/Alu:AluY\n")     # 250 bp all N -> skipped
        fh.write("chr1\t450\t750\tSINE/Alu:AluY\n")     # 300 bp clean -> #1
        fh.write("chr1\t0\t200\tSINE/Alu:AluY\n")       # 200 bp clean -> #2
        fh.write("chr1\t750\t900\tSINE/Alu:AluY\n")     # 150 bp clean -> #3
        fh.write("chr1\t900\t1020\tSINE/Alu:AluY\n")    # 120 bp clean -> dropped (max 3)
        fh.write("chr1\t0\t50\tLINE/L1:Short\n")        # <100 bp -> skipped
        fh.write("chrZ\t0\t200\tSINE/MIR:Missing\n")    # missing chrom -> skipped

    out = io.StringIO()
    seen = set()
    res = MOD.extract_rmsk_exemplars(bed, fa, out, seen, max_per_subfamily=3, min_len=100, max_len=6000, max_n_frac=0.05)
    assert res["records"] == 3
    assert res["subfamilies"] == 1
    text = out.getvalue()
    assert ">HUMAN_SELF|rmsk|SINE_Alu:AluY#1\n" in text
    assert ">HUMAN_SELF|rmsk|SINE_Alu:AluY#2\n" in text
    assert ">HUMAN_SELF|rmsk|SINE_Alu:AluY#3\n" in text
    assert "#4" not in text
    assert "N" * 10 not in text
