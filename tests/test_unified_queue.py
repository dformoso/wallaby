"""Unit tests for the unified single-queue short-read + long-read architecture."""
from __future__ import annotations

import asyncio
import json
from pathlib import Path
from types import SimpleNamespace

from wallaby import ageing, fetch, pipeline, results, stream
from wallaby.datasets import Dataset, Sample
from wallaby.scheduler import Budget


async def _no_csra_stats(_sra):
    return (100, 10000, [])


def test_parse_report_any_prefers_submitted_bam_then_fastq():
    tsv_bam = (
        "run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\tsubmitted_ftp\tsubmitted_md5\tsubmitted_bytes\n"
        "SRR1\tftp.sra.ebi.ac.uk/SRR1.fastq.gz\tabc\t100\t"
        "ftp.sra.ebi.ac.uk/SRR1.bam;ftp.sra.ebi.ac.uk/SRR1.bam.bai\tdef;ghi\t500;5\n"
    )
    out_bam = fetch.parse_report_any(tsv_bam, "SRR1")
    assert out_bam == [("https://ftp.sra.ebi.ac.uk/SRR1.bam", "def", 500)]

    tsv_fq = (
        "run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\tsubmitted_ftp\tsubmitted_md5\tsubmitted_bytes\n"
        "SRR2\tftp.sra.ebi.ac.uk/SRR2_subreads.fastq.gz\tabc\t250\t\t\t\n"
    )
    out_fq = fetch.parse_report_any(tsv_fq, "SRR2")
    assert out_fq == [("https://ftp.sra.ebi.ac.uk/SRR2_subreads.fastq.gz", "abc", 250)]

    assert fetch.parse_report_any(tsv_fq, "WRONG") == []

    tsv_multi = (
        "run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\tsubmitted_ftp\tsubmitted_md5\tsubmitted_bytes\n"
        "SRR3\t\t\t\t"
        "ftp.sra.ebi.ac.uk/SRR3_a.bam;ftp.sra.ebi.ac.uk/SRR3_b.bam\tm1;m2\t100;200\n"
    )
    multi = fetch.parse_report_any(tsv_multi, "SRR3")
    assert multi == [
        ("https://ftp.sra.ebi.ac.uk/SRR3_a.bam", "m1", 100),
        ("https://ftp.sra.ebi.ac.uk/SRR3_b.bam", "m2", 200),
    ]
    import pytest
    with pytest.raises(RuntimeError, match="expected a single long-read file"):
        fetch.select_single_ena_file(multi, "SRR3")


def test_fetch_longread_prefers_sra_then_ena(tmp_path, monkeypatch):
    calls = []

    async def fake_sra_bytes(acc):
        return 1234 if acc == "SRR_SRA" else 0

    async def fake_download_sra(acc, folder, validate=True, expected=None):
        calls.append(("download_sra", acc, validate, expected))
        p = folder / f"{acc}.sra"
        p.write_bytes(b"x")
        return p

    async def fake_report_any(acc):
        return [("https://example.org/reads.fastq.gz", "md5", 99)]

    async def fake_fetch_file(url, md5, size, folder, conns):
        calls.append(("fetch_file", url, conns))
        p = folder / "reads.fastq.gz"
        p.write_bytes(b"y")
        return p

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "download_sra", fake_download_sra)
    monkeypatch.setattr(fetch, "file_report_any", fake_report_any)
    monkeypatch.setattr(fetch, "fetch_file", fake_fetch_file)

    r1 = asyncio.run(fetch.fetch_longread("SRR_SRA", tmp_path / "a"))
    assert r1.name == "SRR_SRA.sra"
    assert calls[0] == ("download_sra", "SRR_SRA", False, 1234)

    r2 = asyncio.run(fetch.fetch_longread("SRR_ENA", tmp_path / "b"))
    assert r2.name == "reads.fastq.gz"
    assert calls[1][0] == "fetch_file"


def test_migrate_legacy_longread_partial_preserves_bytes(tmp_path):
    donor = tmp_path / "donor.fa"
    donor.write_text(">d\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\nACGT\n", encoding="utf-8")
    ds = Dataset("test", donor, recip, (Sample("SRR_LR", accession="SRR_LR", modality="ont"),))
    settings = pipeline.Settings(threads=4, memory_gb=8, work=tmp_path / "work", out=tmp_path / "out", reads=tmp_path / "reads")
    run = pipeline.Run(ds, settings, Budget(4, 8))

    legacy_dir = settings.work / "longread_tmp" / "SRR_LR"
    legacy_dir.mkdir(parents=True)
    (legacy_dir / "SRR_LR.sra").write_bytes(b"PARTIAL_BYTES_123")
    (legacy_dir / "SRR_LR.sra.aria2").write_bytes(b"CTRL")

    dst_dir = run.reads_folder(ds.samples[0], tmp_path / "scratch")
    moved = run._migrate_legacy_longread_partial("SRR_LR", dst_dir)
    assert moved is True
    assert (dst_dir / "SRR_LR.sra").read_bytes() == b"PARTIAL_BYTES_123"
    assert (dst_dir / "SRR_LR.sra.aria2").read_bytes() == b"CTRL"
    assert not legacy_dir.exists()


def test_process_longread_and_assemble_propagate_summary_and_meth(tmp_path, monkeypatch):
    from wallaby import longread

    donor = tmp_path / "donor.fa"
    donor.write_text(">D1\n" + "A" * 500 + "\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "C" * 5000 + "\n", encoding="utf-8")
    arch = tmp_path / "archive"
    arch.mkdir()
    sample = Sample("SRR_HIFI", accession="SRR_HIFI", bytes=1_000_000_000, modality="hifi")
    ds = Dataset("test_lr", donor, recip, (sample,))
    settings = pipeline.Settings(
        threads=4, memory_gb=8, work=tmp_path / "work", out=tmp_path / "out",
        reads=tmp_path / "reads", archive_dir=arch, keep=False,
    )
    run = pipeline.Run(ds, settings, Budget(4, 8))

    roi_calls = []

    async def fake_sra_bytes(_acc):
        return 1_000_000_000

    async def fake_fetch_lr(acc, folder, connections=8, expected=None):
        p = Path(folder) / f"{acc}.sra"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"sra")
        return p

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "fetch_longread", fake_fetch_lr)
    monkeypatch.setattr(stream, "stats", _no_csra_stats)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda ref, platform="hifi", threads=4: str(ref))
    def fake_hifi_align(inp, ref, out_bam, platform="hifi", threads=4, sort_mem="256M", on_progress=None, cancelled=None, **_kw):
        if on_progress is not None:
            on_progress(42.0, "6.50M / 15.48M reads (hifi)")
        Path(out_bam).write_bytes(b"bam")

    monkeypatch.setattr(longread, "align_long_reads", fake_hifi_align)
    monkeypatch.setattr(longread, "slice_roi_bam", lambda in_bam, out_bam, regions, pad=5000, extra_qnames=None: roi_calls.append((Path(out_bam), regions)))

    fake_meth = {"n_span": 2, "cpg_mean": 0.12, "duplex": False, "platform": "hifi"}
    fake_lrs = [["read1", 12000, [0, 5000, "+"], [5000, 7000, "+", 0], [7000, 12000, "+"], 0, "000111"]]
    fake_summary = {
        "platform": "hifi", "modbase_available": True, "n_q20_reads": 5000, "total_q20_bp": 60_000_000,
        "n_eff_lr": 6.4, "span_geometry_factor": 0.72, "mean_q20_read_len": 12000.0,
        "germline_mei_recall": 0.91, "human_te_somatic_k": 0, "germline_mei_hits": 20, "neg_ctrl_k": 0,
    }
    monkeypatch.setattr(longread, "call_insertions_from_bam", lambda *a, **kw: {
        "calls": [{"chr": "chr1", "pos": 1000}],
        "regions": [["chr1", 500, 1500]],
        "standalone_loci": [{
            "id": 1, "sample": "SRR_HIFI", "key": "SRR_HIFI:lr1", "chr": "chr1", "start": 950, "stop": 1050,
            "reads": 2, "pairs": 2, "fragments": 2, "types": ["longread"], "kinds": {"longread": 2},
            "split": 2, "discordant": 0, "shared": 0, "unique": 2, "viruses": {"D1": 2},
            "donor": [1, 500], "score": 10.0, "confidence": "high", "observed_tsd_bp": 5,
            "breakpoints": [
                {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "D1", "donor": 1, "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [500, 500]},
                {"recipient": 996, "flank": "R", "orientation": "+", "donor_chrom": "D1", "donor": 500, "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [500, 500]},
            ],
            "detail": [], "source": "longread", "meth": fake_meth, "long_reads": fake_lrs,
        }],
        "summary": fake_summary,
    })

    async def _run_once():
        recipient = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recipient.ready.set_result(None)
        scratch = tmp_path / "scratch"
        r1 = await run.process(0, sample, None, recipient, scratch)
        r2 = await run.process(0, sample, None, recipient, scratch)
        return r1, r2, scratch

    res, res2, scratch = asyncio.run(_run_once())
    assert res["longread_summary"]["n_eff_lr"] == 6.4
    assert res["quality"]["sequenced"] == 5000
    assert roi_calls and roi_calls[0][0].name == "SRR_HIFI.roi.bam"
    assert not (scratch / "longread").exists()

    # Reuse hits cache cleanly without re-downloading
    assert res2["longread_summary"]["n_eff_lr"] == 6.4

    # results.assemble preserves longread_summary + transfer.meth + ageing n_eff_70_hifi
    found = results.Findings(
        dataset="test_lr", samples=["SRR_HIFI"], results={"SRR_HIFI": res},
        donor_name="D", donor_length=500, donor_genes=[], recipient_name="hg38",
        chromosomes=[("chr1", 5000)], status={"SRR_HIFI": {"stage": "done"}},
        sample_meta={"SRR_HIFI": {"modality": "hifi", "donor_age_years": 70.0, "disease_arm": "normal", "sample_group": "primary_solid", "study": "PRJNA200694"}},
    )
    doc = results.assemble(found)
    assert doc["samples"][0]["longread_summary"]["n_eff_lr"] == 6.4
    assert doc["transfers"][0]["meth"]["cpg_mean"] == 0.12
    assert doc["ageing"]["kpis"]["n_eff_70_hifi"] > 0


def test_gpu_gate_upload_chunked_frees_pinned_pool():
    import numpy as np
    from wallaby import gpu_gate

    freed = []

    class FakeGpuArr:
        def __init__(self, n, dtype):
            self.data = np.empty(n, dtype=dtype)

        def __setitem__(self, sl, _val):
            raise AssertionError("should use .set() on slice")

        class _Slice:
            def __init__(self, parent, sl):
                self.parent = parent
                self.sl = sl

            def set(self, val):
                self.parent.data[self.sl] = val

        def __getitem__(self, sl):
            return self._Slice(self, sl)

    class FakePool:
        def free_all_blocks(self):
            freed.append(True)

    class FakeCp:
        uint64 = np.uint64

        @staticmethod
        def empty(n, dtype=np.uint64):
            return FakeGpuArr(n, dtype)

        @staticmethod
        def get_default_pinned_memory_pool():
            return FakePool()

    src = np.arange(100, dtype=np.uint64)
    dst = gpu_gate._upload_chunked(FakeCp, src, chunk_elems=16)
    assert np.array_equal(dst.data, src)
    assert freed == [True]


def test_heavy_sem_shared_at_33gb_and_sra_crash_detection(tmp_path, monkeypatch):
    donor = tmp_path / "donor.fa"
    donor.write_text(">d\n" + "A" * 1000 + "\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "C" * 5000 + "\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "gate_usable", lambda: True)
    ds = Dataset("test_sem", donor, recip, (Sample("S1", accession="SRR1"),))
    run = pipeline.Run(ds, pipeline.Settings(threads=32, memory_gb=33, work=tmp_path, out=tmp_path), Budget(32, 33))
    run.donor_bases = 100_000_000
    run = pipeline.Run(ds, pipeline.Settings(threads=32, memory_gb=33, work=tmp_path, out=tmp_path, gate="on"), Budget(32, 33))
    assert run.heavy_sem is None or run.gate_sem is run.archive_sem

    # Force >40Mb donor check directly: <=24 GB shares heavy_sem; >24 GB splits for adaptive cgroup-aware overlap
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda _p: {"d": 120_000_000})
    run24 = pipeline.Run(ds, pipeline.Settings(threads=32, memory_gb=24, work=tmp_path, out=tmp_path, gate="on"), Budget(32, 24))
    assert run24.heavy_sem is not None
    assert run24.gate_sem is run24.heavy_sem
    assert run24.archive_sem is run24.heavy_sem

    for mem in (33, 48):
        run_hi = pipeline.Run(ds, pipeline.Settings(threads=32, memory_gb=mem, work=tmp_path, out=tmp_path, gate="on"), Budget(32, mem))
        assert run_hi.heavy_sem is None
        assert run_hi.gate_sem is not run_hi.archive_sem

    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump.3.4.1 fatal: SIGNAL - Segmentation fault"))
    assert not pipeline._is_sra_stream_crash(RuntimeError("fastq-dump quit with error code 3"))
    assert pipeline._is_sra_stream_crash(RuntimeError("failed to resolve column 'READ' idx '4'"))
    assert not pipeline._is_sra_stream_crash(RuntimeError("fastq-dump failed on spots 213,916,060 to 214,293,336"))
    assert not pipeline._is_sra_stream_crash(RuntimeError("unrelated error"))


def test_read_and_scan_falls_back_to_ena_on_segfault(tmp_path, monkeypatch):
    donor = tmp_path / "donor.fa"
    donor.write_text(">d\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\nACGT\n", encoding="utf-8")
    sample = Sample("SRR_SEG", accession="SRR_SEG", modality="clonal")
    ds = Dataset("test_fb", donor, recip, (sample,))
    settings = pipeline.Settings(threads=4, memory_gb=8, work=tmp_path / "work", out=tmp_path / "out", reads=tmp_path / "reads", trim=False, gate="off")
    run = pipeline.Run(ds, settings, Budget(4, 8))

    sra_file = tmp_path / "reads" / "test_fb" / "SRR_SEG" / "SRR_SEG.sra"
    fq1 = sra_file.parent / "SRR_SEG_1.fastq.gz"
    fq2 = sra_file.parent / "SRR_SEG_2.fastq.gz"
    seen_mates = []

    async def fake_size_of(_s):
        return 1.0

    async def fake_reads(_s, _scr, _sz):
        sra_file.parent.mkdir(parents=True, exist_ok=True)
        sra_file.write_bytes(b"bad_sra")
        return fetch.Streamed(sra_file)

    class FakeFeed:
        mates = (sra_file.parent / "r1.pipe", sra_file.parent / "r2.pipe")

        @staticmethod
        async def open(_sra, _dir):
            return FakeFeed()

        def progress(self):
            return "1 of 2"

        def close(self):
            pass

    async def fake_file_report(_acc):
        return [("https://example.org/1.fastq.gz", "m1", 10), ("https://example.org/2.fastq.gz", "m2", 10)]

    async def fake_ena_fb(_s, _folder, _files, _sz):
        fq1.write_bytes(b"fq1")
        fq2.write_bytes(b"fq2")
        return (fq1, fq2)

    async def fake_scan(name, mates, *a, **kw):
        seen_mates.append(mates)
        if len(seen_mates) == 1:
            raise RuntimeError("the reads of SRR_SEG could not be streamed: fastq-dump.3.4.1 fatal: SIGNAL - Segmentation fault")
        return tmp_path / "hits.bam", tmp_path / "fastp.json", []

    monkeypatch.setattr(run, "size_of", fake_size_of)
    monkeypatch.setattr(run, "reads", fake_reads)
    monkeypatch.setattr(pipeline.stream, "Feed", FakeFeed)
    monkeypatch.setattr(fetch, "file_report", fake_file_report)
    monkeypatch.setattr(run, "_download_ena_fallback", fake_ena_fb)
    monkeypatch.setattr(pipeline, "scan", fake_scan)

    async def _go():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        return await run.read_and_scan(0, sample, None, recip_obj, tmp_path / "scratch", "k")

    out = asyncio.run(_go())
    assert len(seen_mates) == 2
    assert seen_mates[1] == (fq1, fq2)
    assert not sra_file.exists()
    assert out[0] == tmp_path / "hits.bam"


def test_process_longread_falls_back_to_ena_on_sra_failure(tmp_path, monkeypatch):
    from wallaby import longread

    donor = tmp_path / "donor.fa"
    donor.write_text(">d\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "A" * 1000 + "\n", encoding="utf-8")
    sample = Sample("SRR_LRFB", accession="SRR_LRFB", bytes=1_000_000, modality="ont")
    ds = Dataset("test_lrfb", donor, recip, (sample,))
    settings = pipeline.Settings(threads=4, memory_gb=8, work=tmp_path / "work", out=tmp_path / "out", reads=tmp_path / "reads")
    run = pipeline.Run(ds, settings, Budget(4, 8))

    inputs = []

    async def fake_sra_bytes(_a):
        return 1_000_000

    async def fake_fetch_lr(acc, folder, connections=8, expected=None):
        p = Path(folder) / f"{acc}.sra"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"bad_sra")
        return p

    async def fake_report_any(_a):
        return [("https://example.org/reads.fastq.gz", "md5", 500)]

    async def fake_fetch_file(_u, _m, _sz, folder, _c):
        p = Path(folder) / "reads.fastq.gz"
        p.write_bytes(b"good_fq")
        return p

    def fake_align(inp, ref, out_bam, platform="ont", threads=4, sort_mem="256M", on_progress=None, cancelled=None, **_kw):
        inputs.append(Path(inp).name)
        if Path(inp).suffix == ".sra":
            raise RuntimeError("Long-read alignment pipeline failed (codes (-11, 0, 0)): SIGNAL - Segmentation fault")
        Path(out_bam).write_bytes(b"bam")

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "fetch_longread", fake_fetch_lr)
    monkeypatch.setattr(stream, "stats", _no_csra_stats)
    monkeypatch.setattr(fetch, "file_report_any", fake_report_any)
    monkeypatch.setattr(fetch, "fetch_file", fake_fetch_file)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda ref, platform="ont", threads=4: str(ref))
    monkeypatch.setattr(longread, "align_long_reads", fake_align)
    monkeypatch.setattr(longread, "call_insertions_from_bam", lambda *a, **kw: {
        "calls": [], "regions": [], "standalone_loci": [],
        "summary": {"platform": "ont", "n_q20_reads": 100, "total_q20_bp": 500000, "n_eff_lr": 0.0, "mean_q20_read_len": 5000.0},
    })

    async def _go():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        return await run.process_longread(0, sample, recip_obj, tmp_path / "scratch")

    res = asyncio.run(_go())
    assert inputs == ["SRR_LRFB.sra", "reads.fastq.gz"]
    assert res["quality"]["sequenced"] == 100


def test_l9_2_process_longread_sidecar_mei_truth_and_cancel_preserves_reads(tmp_path, monkeypatch):
    """L9-2 + cancel-safety: process_longread emits longread.json + by_transfer/calls, passes mei_truth_bed,
    and preserves downloaded .sra reads when cancelled with asyncio.CancelledError."""
    import sys
    from wallaby import longread

    donor = tmp_path / "donor.fa"
    donor.write_text(">D1\n" + "A" * 500 + "\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "C" * 5000 + "\n", encoding="utf-8")
    mei_bed = tmp_path / "mei_truth.bed"
    mei_bed.write_text("chr1\t950\t1050\tAluY\n", encoding="utf-8")
    monkeypatch.setenv("WALLABY_MEI_TRUTH_BED", str(mei_bed))

    sample = Sample("SRR_LRCAN", accession="SRR_LRCAN", bytes=1000, modality="ont")
    ds = Dataset("test_lrcan", donor, recip, (sample,))
    settings = pipeline.Settings(
        threads=4, memory_gb=8, work=tmp_path / "work", out=tmp_path / "out_root" / "out",
        reads=tmp_path / "reads", keep=False,
    )
    run = pipeline.Run(ds, settings, Budget(4, 8))

    async def fake_sra_bytes(_a):
        return 1000

    async def fake_fetch_lr(acc, folder, connections=8, expected=None):
        p = Path(folder) / f"{acc}.sra"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"VALUABLE_107GB_SRA")
        return p

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "fetch_longread", fake_fetch_lr)
    monkeypatch.setattr(stream, "stats", _no_csra_stats)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda ref, platform="ont", threads=4: str(ref))

    # 1. CancelledError during alignment MUST preserve downloaded .sra reads!
    def cancel_align(*a, **kw):
        raise asyncio.CancelledError()

    monkeypatch.setattr(longread, "align_long_reads", cancel_align)
    scratch_can = tmp_path / "scratch_can"

    async def _run_cancel():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        await run.process_longread(0, sample, recip_obj, scratch_can)

    import pytest
    with pytest.raises(asyncio.CancelledError):
        asyncio.run(_run_cancel())
    sra_kept = run.reads_folder(sample, scratch_can) / "SRR_LRCAN.sra"
    assert sra_kept.exists() and sra_kept.read_bytes() == b"VALUABLE_107GB_SRA"

    # 2. Restarted run completes normally: emits longread.json + by_transfer + calls, passes mei_truth_bed, and deletes reads
    run2 = pipeline.Run(ds, settings, Budget(4, 8))
    seen_mei = []
    monkeypatch.setattr(longread, "align_long_reads", lambda inp, ref, out_bam, **kw: Path(out_bam).write_bytes(b"bam"))

    def fake_call(bam, **kw):
        seen_mei.append(kw.get("mei_truth_bed"))
        return {
            "sample": "SRR_LRCAN",
            "calls": [{"chr": "chr1", "pos": 1000, "ins_len": 500}],
            "by_transfer": {"chr1:1000": {"meth": {"n_span": 2, "ok": True}, "long_reads": []}},
            "regions": [["chr1", 500, 1500]],
            "standalone_loci": [],
            "summary": {"platform": "ont", "n_q20_reads": 50, "total_q20_bp": 500000, "n_eff_lr": 0.0, "mean_q20_read_len": 10000.0, "germline_mei_recall": 1.0},
        }

    monkeypatch.setattr(longread, "call_insertions_from_bam", fake_call)

    async def _run_ok():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        return await run2.process_longread(0, sample, recip_obj, scratch_can)

    res = asyncio.run(_run_ok())
    assert seen_mei == [str(mei_bed)]
    assert res["longread_by_transfer"]["chr1:1000"]["meth"]["ok"] is True
    assert len(res["longread_calls"]) == 1
    assert isinstance(res["profile"]["longread"], list)
    assert res["profile"]["longread"][0]["name"] == "minimap2 (ont)"
    assert res["profile"]["longread"][0]["n_calls"] == 1
    assert not sra_kept.exists()  # deleted on normal completion

    addon_lr = settings.out.parent / "addons" / "SRR_LRCAN" / "longread.json"
    scratch_lr = scratch_can / "result" / "longread.json"
    assert addon_lr.exists() and scratch_lr.exists()
    data = json.loads(addon_lr.read_text(encoding="utf-8"))
    assert data["sample"] == "SRR_LRCAN" and "chr1:1000" in data["by_transfer"] and len(data["calls"]) == 1

    # merge_addon_sidecars picks up native addons/<sample>/longread.json cleanly
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
    import merge_addon_sidecars
    ms = merge_addon_sidecars.merge_sidecars(settings.out.parent, tmp_path / "empty_lr")
    assert ms["longread_calls"] == 1 and ms["longread_transfer_keys"] == 1


def test_h1_longread_1x_disk_skips_complete_sra_download_and_prunes_scratch_tmp(tmp_path, monkeypatch):
    from contextlib import asynccontextmanager
    from wallaby import longread

    # 1. prune_stale_scratch_tmp deletes dead */longread/ & longread_tmp/* without touching result/ or reads/
    work = tmp_path / "work"
    dead_lr = work / "samples" / "ds1" / "S1" / "longread"
    dead_lr.mkdir(parents=True)
    (dead_lr / "aligned.bam").write_bytes(b"stale")
    keep_res = work / "samples" / "ds1" / "S1" / "result"
    keep_res.mkdir(parents=True)
    (keep_res / "done.json").write_text("{}", encoding="utf-8")
    dead_tmp = work / "longread_tmp" / "SRR_OLD"
    dead_tmp.mkdir(parents=True)
    (dead_tmp / "part.bam").write_bytes(b"stale")
    keep_reads = work / "reads" / "ds1" / "S1"
    keep_reads.mkdir(parents=True)
    (keep_reads / "S1.sra").write_bytes(b"keep")

    removed = pipeline.prune_stale_scratch_tmp(work, "ds1")
    assert removed == 2
    assert not dead_lr.exists() and not dead_tmp.exists()
    assert (keep_res / "done.json").exists() and (keep_reads / "S1.sra").exists()

    # 2. process_longread reserves 1.0x raw_gb (not 1.5x) and skips download tracker when .sra is already complete
    donor = tmp_path / "donor.fa"
    donor.write_text(">D1\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "C" * 5000 + "\n", encoding="utf-8")
    raw_bytes = 50_000_000_000  # 50 GB -> 1.0x = 50.0 GB (not 75.0 GB!)
    sample = Sample("SRR_READY", accession="SRR_READY", bytes=raw_bytes, modality="hifi")
    ds = Dataset("ds1", donor, recip, (sample,))
    settings = pipeline.Settings(
        threads=4, memory_gb=8, disk_gb=200, work=work, out=tmp_path / "out", reads=work / "reads", keep=True,
    )
    budget = Budget(4, 8)
    run = pipeline.Run(ds, settings, budget)

    held_sizes = []
    orig_hold = run.space.hold
    @asynccontextmanager
    async def spy_hold(index, sz):
        held_sizes.append(sz)
        async with orig_hold(index, sz):
            yield
    monkeypatch.setattr(run.space, "hold", spy_hold)

    scratch = work / "samples" / "ds1" / "SRR_READY"
    reads_dir = run.reads_folder(sample, scratch)
    reads_dir.mkdir(parents=True, exist_ok=True)
    ready_sra = reads_dir / "SRR_READY.sra"
    ready_sra.write_bytes(b"complete_sra_payload")

    async def fake_sra_bytes(_acc):
        return raw_bytes
    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "sra_complete", lambda acc, folder, expected=None: (Path(folder) / f"{acc}.sra").exists() and expected == raw_bytes)

    dl_called = []
    async def forbid_dl(*a, **kw):
        dl_called.append(a)
        raise AssertionError("fetch_longread must not be called when .sra is already complete")
    monkeypatch.setattr(fetch, "fetch_longread", forbid_dl)
    monkeypatch.setattr(stream, "stats", _no_csra_stats)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda *a, **kw: str(recip))
    monkeypatch.setattr(longread, "align_long_reads", lambda inp, ref, out_bam, **kw: Path(out_bam).write_bytes(b"bam"))
    monkeypatch.setattr(longread, "call_insertions_from_bam", lambda *a, **kw: {
        "calls": [], "regions": [], "standalone_loci": [],
        "summary": {"platform": "hifi", "n_q20_reads": 10, "total_q20_bp": 100000, "n_eff_lr": 0.1},
    })

    async def _go():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        return await run.process_longread(0, sample, recip_obj, scratch)

    res = asyncio.run(_go())
    assert held_sizes == [150.0], f"expected 3.0x disk reservation capped at 0.85*disk_gb (150.0 GB), got {held_sizes}"
    assert dl_called == []
    assert not any(j.get("job") == "download" for j in budget.jobs), f"unexpected download job tracked: {budget.jobs}"
    assert res["longread_summary"]["n_q20_reads"] == 10


def test_l3_read_and_scan_preserves_reads_on_archive_failure(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from wallaby import pipeline
    from wallaby.scheduler import Budget

    work = tmp_path / "work"
    donor = tmp_path / "donor.fa"
    donor.write_text(">D1\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\nACGT\n", encoding="utf-8")
    sample = Sample("S_ARCH_FAIL", accession="SRR_AF", bytes=1000)
    ds = Dataset("ds1", donor, recip, (sample,))
    settings = pipeline.Settings(
        threads=2, memory_gb=4, disk_gb=50, work=work, out=tmp_path / "out",
        reads=work / "reads", archive_dir=tmp_path / "arch", keep=False, trim=False,
    )
    run = pipeline.Run(ds, settings, Budget(2, 4))
    deleted = []
    monkeypatch.setattr(run, "delete_reads", lambda smp, scr: deleted.append(smp.name))

    async def fake_size(_smp):
        return 0.1

    async def fake_reads(_smp, _scr, _sz):
        return (tmp_path / "1.fq", tmp_path / "2.fq")

    async def fake_scan(*a, **kw):
        return (tmp_path / "hits.bam", tmp_path / "report.json", [])

    async def fake_maybe_arch(smp, *a, **kw):
        run._record_archive_status(smp.name, "failed")
        return []

    monkeypatch.setattr(run, "size_of", fake_size)
    monkeypatch.setattr(run, "reads", fake_reads)
    monkeypatch.setattr(pipeline, "scan", fake_scan)
    monkeypatch.setattr(run, "maybe_archive", fake_maybe_arch)
    recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=None)
    asyncio.run(run.read_and_scan(0, sample, donor, recip_obj, work / "samples" / "ds1" / "S_ARCH_FAIL", "k_scan"))
    assert deleted == []


def test_l3_process_longread_rejects_multifile_ena_and_prefetches_csra_outside_sem(tmp_path, monkeypatch):
    import pytest
    from types import SimpleNamespace
    from wallaby import fetch, longread, pipeline, stream
    from wallaby.scheduler import Budget

    work = tmp_path / "work"
    donor = tmp_path / "donor.fa"
    donor.write_text(">D1\nACGT\n", encoding="utf-8")
    recip = tmp_path / "recip.fa"
    recip.write_text(">chr1\n" + "A" * 5000 + "\n", encoding="utf-8")
    sample = Sample("SRR_LR_L3", accession="SRR_LR_L3", bytes=1000, modality="hifi")
    ds = Dataset("ds1", donor, recip, (sample,))
    settings = pipeline.Settings(
        threads=4, memory_gb=8, disk_gb=50, work=work, out=tmp_path / "out", reads=work / "reads", keep=True,
    )
    run = pipeline.Run(ds, settings, Budget(4, 8))
    scratch = work / "samples" / "ds1" / "SRR_LR_L3"
    rdir = run.reads_folder(sample, scratch)
    rdir.mkdir(parents=True, exist_ok=True)
    sra_p = rdir / "SRR_LR_L3.sra"
    sra_p.write_bytes(b"sra_bytes")

    events = []
    orig_arch_sem = run.archive_sem

    class _SemProxy:
        async def __aenter__(self):
            events.append("enter_archive_sem")
            await orig_arch_sem.acquire()
            return None

        async def __aexit__(self, *a):
            orig_arch_sem.release()
            events.append("exit_archive_sem")

    run.archive_sem = _SemProxy()

    async def fake_sra_bytes(_acc):
        return 9

    async def fake_stats(_p):
        events.append("stream_stats")
        return (100, 10000, [("ref1", "https://example.org/ref1")])

    async def fake_fetch_refs(refs, folder):
        events.append("fetch_refs")
        return len(refs)

    async def fake_report_multi(_acc):
        return [
            ("https://example.org/a_1.fastq.gz", "m1", 10),
            ("https://example.org/a_2.fastq.gz", "m2", 10),
        ]

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "sra_complete", lambda *a, **kw: True)
    monkeypatch.setattr(fetch, "file_report_any", fake_report_multi)
    monkeypatch.setattr(stream, "stats", fake_stats)
    monkeypatch.setattr(stream, "fetch_references", fake_fetch_refs)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda *a, **kw: str(recip))

    def fail_align(*a, **kw):
        raise RuntimeError("fastq-dump failed on spots 1 to 100: SIGNAL - Segmentation fault")

    monkeypatch.setattr(longread, "align_long_reads", fail_align)

    async def _go():
        recip_obj = SimpleNamespace(prefix=recip, folder=tmp_path / "ridx", ready=asyncio.get_running_loop().create_future())
        recip_obj.ready.set_result(None)
        await run.process_longread(0, sample, recip_obj, scratch)

    with pytest.raises(RuntimeError, match="expected a single long-read file"):
        asyncio.run(_go())
    assert events.index("fetch_refs") < events.index("enter_archive_sem")
    assert sra_p.exists()  # must NOT unlink .sra when multi-file ENA fallback is rejected


