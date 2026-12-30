"""Unit tests for the unified single-queue short-read + long-read architecture."""
from __future__ import annotations

import asyncio
import json
from pathlib import Path
from types import SimpleNamespace

from wallaby import ageing, fetch, pipeline, results
from wallaby.datasets import Dataset, Sample
from wallaby.scheduler import Budget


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


def test_fetch_longread_prefers_sra_then_ena(tmp_path, monkeypatch):
    calls = []

    async def fake_sra_bytes(acc):
        return 1234 if acc == "SRR_SRA" else 0

    async def fake_download_sra(acc, folder, validate=True):
        calls.append(("download_sra", acc, validate))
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
    assert calls[0] == ("download_sra", "SRR_SRA", False)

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

    async def fake_fetch_lr(acc, folder, connections=8):
        p = Path(folder) / f"{acc}.sra"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"sra")
        return p

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    monkeypatch.setattr(fetch, "fetch_longread", fake_fetch_lr)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda ref, platform="hifi", threads=4: str(ref))
    monkeypatch.setattr(longread, "align_long_reads", lambda inp, ref, out_bam, platform="hifi", threads=4, sort_mem="256M": Path(out_bam).write_bytes(b"bam"))
    monkeypatch.setattr(longread, "slice_roi_bam", lambda in_bam, out_bam, regions, pad=5000: roi_calls.append((Path(out_bam), regions)))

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
