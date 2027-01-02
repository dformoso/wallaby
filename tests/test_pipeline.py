"""Runs the whole engine on simulated reads with planted gene transfers, and scores what it finds.

Needs the engine's tools (fastp, bwa-mem2, samtools), so it runs in the engine container and is
skipped elsewhere:
    docker compose run --rm --entrypoint python engine -m pytest tests/test_pipeline.py -q
"""
import json
import shutil

import pytest

from wallaby import cli, simulate
from wallaby.score import score

pytest.importorskip("pysam")
pytestmark = pytest.mark.skipif(not all(shutil.which(each) for each in ("fastp", "bwa-mem2", "samtools")),
                                reason="needs the engine's tools")


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    """Simulates a small dataset, runs the engine on it, and returns (results, truth)."""
    base = tmp_path_factory.mktemp("sim")
    data = base / "data"
    simulate.main([str(data), "--recipient-mbp", "4", "--samples", "3", "--pairs", "150000", "--sites", "6", "--seed", "11"])
    code = cli.main(["run", str(data), "--work", str(base / "work"), "--out", str(base / "out"), "--threads", "8",
                     "--memory-gb", "12"])
    assert code == 0
    return json.loads((base / "out" / "results.json").read_text()), json.loads((data / "truth.json").read_text())


def test_planted_transfers_are_found(run):
    results, truth = run
    found = score(results, truth)
    print(json.dumps({key: value for key, value in found.items() if key not in ("missed", "wrong")}, indent=1))
    assert found["site_recall"] >= 0.8
    assert found["precision"] >= 0.8


def test_breakpoints_are_within_a_few_bases(run):
    results, truth = run
    found = score(results, truth)
    assert found["breakpoint_error_recipient"]["median"] <= 3


def test_the_page_data_is_complete(run):
    results, _ = run
    assert results["version"] == 3 and results["meta"]["headline"]
    assert all(each["stage"] == "done" for each in results["samples"])
    assert results["run"]["usage"]["seconds"] > 0 and results["run"]["jobs"]


def test_gate_threads_does_not_oversubscribe():
    from wallaby.pipeline import gate_threads
    for granted in (7, 8, 10, 16):
        assert sum(gate_threads(granted)) <= granted, (granted, gate_threads(granted))
    assert gate_threads(10) == (4, 1, 4, 1)


def test_score_ignores_tier_zero_for_tiers_1_2():
    truth = {"sites": [{"id": 1, "chr": "chr1", "left_junction": 1000, "right_junction": 1005, "donor_start": 1, "donor_end": 100, "expected_fragments": {"S1": 5}}], "decoys": []}
    results = {"samples": [{"name": "S1"}], "transfers": [{"id": 1, "chr": "chr1", "start": 5000, "stop": 5100, "tier": 0, "samples": ["S1"], "confidence": "low"}], "loci": []}
    assert score(results, truth)["precision_tiers_1_2"] is None


def test_large_donor_gate_reserves_headroom_and_shares_heavy_semaphore(tmp_path, monkeypatch):
    from pathlib import Path
    from types import SimpleNamespace
    from wallaby import pipeline

    assert pipeline.scan_memory_gb(gate=True, donor_bases=108_000_000) >= 9.5
    donor_fa = tmp_path / "donors.fa"
    recip_fa = tmp_path / "recip.fa"
    donor_fa.write_text(">d1\n" + "A" * 100 + "\n", encoding="utf-8")
    recip_fa.write_text(">chr1\n" + "C" * 100 + "\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda p: {"d1": 45_000_000} if Path(p) == donor_fa else {"chr1": 100})
    monkeypatch.setattr(pipeline, "gate_usable", lambda: True)
    dataset = SimpleNamespace(
        name="big", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
        donor_title="big", recipient_title="human", samples=[], donor_seed=0,
    )
    settings = pipeline.Settings(work=tmp_path / "work", out=tmp_path / "out", threads=8, memory_gb=24, gate="on")
    r = pipeline.Run(dataset, settings, SimpleNamespace(memory_gb=24), pool=None)
    assert r.gate_sem is not None and r.archive_sem is r.gate_sem


def test_l5_3_scan_auto_trims_5p_clip_and_l5_14_corrupt_sra_redownload(tmp_path, monkeypatch):
    import asyncio
    from contextlib import asynccontextmanager
    from pathlib import Path
    from types import SimpleNamespace
    from wallaby import archive, fetch, pipeline, stream

    class FakeBudget:
        memory_gb = 24

        @asynccontextmanager
        async def reserve(self, *a, **k):
            yield 8

    # 1. L5-3: scan() detects uniform 5' clip via mm2_index, passes --trim_front1/--trim_front2 to fastp, records auto_trim
    seen_cmds = []

    async def fake_run_chain(commands, log_path, label):
        seen_cmds.append(commands)
        Path(log_path).write_text("ok\n", encoding="utf-8")
        return []

    monkeypatch.setattr(pipeline, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "detect_uniform_5p_clip", lambda *a, **k: (10, 9))
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    r2.write_text("@a\nACGT\n+\nFFFF\n", encoding="utf-8")
    mmi = tmp_path / "hg38.sr.mmi"
    mmi.write_bytes(b"MMI")
    settings = pipeline.Settings(work=tmp_path / "work", out=tmp_path / "out", threads=8, memory_gb=24, trim=True)
    donor = SimpleNamespace(prefix=tmp_path / "donors.fa")
    scan_dir = tmp_path / "scan"
    asyncio.run(pipeline.scan("S1", (r1, r2), donor, FakeBudget(), settings, scan_dir, "k1", gate=False, mm2_index=mmi))
    fastp_cmd = seen_cmds[0][0]
    assert "--trim_front1" in fastp_cmd and fastp_cmd[fastp_cmd.index("--trim_front1") + 1] == "10"
    assert "--trim_front2" in fastp_cmd and fastp_cmd[fastp_cmd.index("--trim_front2") + 1] == "9"
    done_meta = json.loads((scan_dir / "done.json").read_text(encoding="utf-8"))
    assert done_meta["auto_trim"] == [10, 9]

    # 2. L5-14: read_and_scan need_redownload closes Feed, unlinks corrupt .sra/.aria2, re-fetches once, and recovers
    sra_p = tmp_path / "S_CORR.sra"
    aria_p = tmp_path / "S_CORR.sra.aria2"
    events = {"reads": 0, "closed": 0, "scans": 0, "archived_trim": None}

    class FakeFeed:
        def __init__(self, path):
            self.mates = (tmp_path / "p1.fq", tmp_path / "p2.fq")

        def progress(self):
            return "1/2"

        def close(self):
            events["closed"] += 1

    async def fake_open(path, slices_dir):
        return FakeFeed(path)

    async def fake_reads(self, sample, scratch, size):
        events["reads"] += 1
        if events["reads"] == 2:
            assert not sra_p.exists() and not aria_p.exists(), "corrupt .sra and .aria2 must be unlinked before redownload"
        sra_p.write_bytes(b"ok" if events["reads"] > 1 else b"corrupt")
        aria_p.write_bytes(b"aria")
        return fetch.Streamed(sra_p)

    async def fake_scan(name, mates, donor_, budget, settings_, folder, key, gate=False, feed=None, **kw):
        events["scans"] += 1
        if events["scans"] == 1:
            raise RuntimeError("fastq-dump failed to resolve column 'READ' (exit 3)")
        assert sra_p.read_bytes() == b"ok"
        folder.mkdir(parents=True, exist_ok=True)
        pipeline.finish(folder, key, stages=[], gate=gate, auto_trim=[10, 10])
        return folder / "donor_hits.bam", folder / "gate.json", []

    async def fake_maybe_archive(self, sample, raw_source, recipient, scratch, report_path, size, *, auto_trim=None):
        events["archived_trim"] = auto_trim

    monkeypatch.setattr(stream.Feed, "open", staticmethod(fake_open))
    monkeypatch.setattr(pipeline, "scan", fake_scan)
    monkeypatch.setattr(pipeline.Run, "reads", fake_reads)
    monkeypatch.setattr(pipeline.Run, "size_of", lambda self, s: asyncio.sleep(0, result=1.0))
    monkeypatch.setattr(pipeline.Run, "maybe_archive", fake_maybe_archive)
    donor_fa = tmp_path / "donors.fa"
    recip_fa = tmp_path / "hg38.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    (tmp_path / "hg38.sr.mmi.done").write_text("3\n", encoding="utf-8")
    ds = SimpleNamespace(name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
                         donor_title="d", recipient_title="h", samples=[], donor_seed=0)
    run_settings = pipeline.Settings(work=tmp_path / "work", out=tmp_path / "out", threads=8, memory_gb=24,
                                     trim=True, archive_dir=tmp_path / "arch", keep=True)
    r = pipeline.Run(ds, run_settings, FakeBudget(), pool=None)
    r.space = pipeline.Space(10.0, 1)
    sample = SimpleNamespace(name="S_CORR", accession="S_CORR", fastq=(), bytes=1000)
    async def _drive():
        recip = SimpleNamespace(prefix=recip_fa, ready=asyncio.get_running_loop().create_future())
        recip.ready.set_result(None)
        return await r.read_and_scan(0, sample, donor, recip, tmp_path / "scr", "k_corr")

    res = asyncio.run(_drive())
    assert events["reads"] == 2 and events["scans"] == 2 and events["closed"] == 2
    assert events["archived_trim"] == (10, 10)
    assert res[3] == 1.0


def test_u9_progress_pct_and_maybe_archive_on_progress(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, pipeline

    # U9a: _progress_pct handles 'of', '/', '%', and ignores decimal GB notes
    assert pipeline._progress_pct("120 of 500 slices decoded") == 24.0
    assert pipeline._progress_pct("12/40 slices") == 30.0
    assert pipeline._progress_pct("45.5%") == 45.5
    assert pipeline._progress_pct("34.9/48.6 GB") is None
    assert pipeline._progress_pct("0 of 0 slices decoded") is None
    assert pipeline._progress_pct("") is None

    # U9b: maybe_archive sets waiting-for-slot and wires on_progress -> stage() + _set_job_pct()
    donor_fa = tmp_path / "d.fa"
    recip_fa = tmp_path / "r.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    ds = SimpleNamespace(name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
                         donor_title="d", recipient_title="h", samples=[], donor_seed=0)
    run_settings = pipeline.Settings(work=tmp_path / "work", out=tmp_path / "out", threads=8, memory_gb=24,
                                     archive_dir=tmp_path / "arch")
    r = pipeline.Run(ds, run_settings, SimpleNamespace(memory_gb=24), pool=None)
    stages_seen, job_pcts = [], []
    orig_stage = r.stage
    r.stage = lambda n, s, **kw: (stages_seen.append((n, s, kw)), orig_stage(n, s, **kw))
    r._set_job_pct = lambda n, j, p: job_pcts.append((n, j, p))

    async def fake_ensure(*a, **k):
        return tmp_path / "r.sr.mmi"

    async def fake_archive_sample(*a, on_stage=None, **kw):
        assert on_stage is not None
        on_stage("human_align", 64.0, "32 of 50 slices aligned to hg38")
        on_stage("saving", 90.0, "writing CRAM & depth to archive")
        return {"profile": [{"name": "minimap2", "seconds": 12.0, "cpu_seconds": 200.0, "memory_mb": 11000.0}]}

    monkeypatch.setattr(archive, "ensure_mm2_index", fake_ensure)
    monkeypatch.setattr(archive, "archive_sample", fake_archive_sample)

    async def _run():
        recip = SimpleNamespace(prefix=recip_fa, ready=asyncio.get_running_loop().create_future())
        recip.ready.set_result(None)
        sample = SimpleNamespace(name="S_ARCH", accession="S_ARCH", fastq=(), bytes=100)
        return await r.maybe_archive(sample, (tmp_path / "1.fq", tmp_path / "2.fq"), recip, tmp_path / "scr", None, 1.0)

    prof = asyncio.run(_run())
    assert ("S_ARCH", "waiting", {"note": "waiting for human-align slot"}) in stages_seen
    assert ("S_ARCH", "human_align", {"note": "32 of 50 slices aligned to hg38", "pct": 64.0}) in stages_seen
    assert ("S_ARCH", "saving", {"note": "writing CRAM & depth to archive", "pct": 90.0}) in stages_seen
    assert ("S_ARCH", "human-align", 64.0) in job_pcts
    assert ("S_ARCH", "save-cram", 90.0) in job_pcts
    assert prof == [{"name": "minimap2", "seconds": 12.0, "cpu_seconds": 200.0, "memory_mb": 11000.0}]


def test_option2b_split_heavy_sem_above_24gb_and_budget_overlap(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from wallaby import pipeline

    donor_fa = tmp_path / "d.fa"
    recip_fa = tmp_path / "r.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda p: {"d1": 105_765_744})
    monkeypatch.setattr(pipeline, "gate_usable", lambda: True)
    ds = SimpleNamespace(
        name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
        donor_title="d", recipient_title="h", samples=[], donor_seed=0,
    )

    # <= 24 GB: share single heavy_sem to prevent OOM on small containers
    r_lo = pipeline.Run(
        ds, pipeline.Settings(work=tmp_path / "w24", out=tmp_path / "o24", threads=32, memory_gb=24, gate="on"),
        SimpleNamespace(memory_gb=24), pool=None,
    )
    assert r_lo.heavy_sem is not None
    assert r_lo.gate_sem is r_lo.archive_sem

    # > 24 GB (incl. 33 GB under 40 GB WSL2 and 43/48 GB): split gate_sem and archive_sem for cgroup-aware overlap
    # >= 40 GB allows 2 concurrent archive/longread workloads
    for mem, expected_arch in ((33, 1), (43, 2), (48, 2)):
        r_hi = pipeline.Run(
            ds, pipeline.Settings(work=tmp_path / f"w{mem}", out=tmp_path / f"o{mem}", threads=32, memory_gb=mem, gate="on"),
            SimpleNamespace(memory_gb=mem), pool=None,
        )
        assert r_hi.heavy_sem is None
        assert r_hi.gate_sem is not None and r_hi.archive_sem is not None
        assert r_hi.gate_sem is not r_hi.archive_sem
        assert r_hi.archive_sem._value == expected_arch

    # Verify concurrent scan + archive reservation fits inside 33 GB budget
    scan_mem = min(pipeline.scan_memory_gb(gate=True, donor_bases=105_765_744), 33)
    arch_mem = min(16, 33)
    assert scan_mem + arch_mem <= 33


def test_process_resumes_archive_after_scan_without_rescan(tmp_path, monkeypatch):
    import asyncio
    import json
    from types import SimpleNamespace
    from wallaby import archive, fetch, pipeline

    donor_fa = tmp_path / "d.fa"
    recip_fa = tmp_path / "r.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda p: {"d1": 10_000})
    monkeypatch.setattr(pipeline, "gate_usable", lambda: False)
    ds = SimpleNamespace(
        name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
        donor_title="d", recipient_title="h", samples=[], donor_seed=0,
    )
    arch_dir = tmp_path / "arch"
    reads_dir = tmp_path / "reads"
    settings = pipeline.Settings(
        work=tmp_path / "w", out=tmp_path / "o", threads=8, memory_gb=16,
        reads=reads_dir, archive_dir=arch_dir, reuse=True, gate="off",
    )
    r = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16), pool=None)
    sample = SimpleNamespace(name="SRR999", accession="SRR999", fastq=(), bytes=100, modality="clonal")
    scratch = tmp_path / "scr"
    (scratch / "scan").mkdir(parents=True)
    (scratch / "scan" / "donor_hits.bam").write_bytes(b"")
    (scratch / "scan" / "fastp.json").write_text("{}", encoding="utf-8")
    donor = SimpleNamespace(folder=tmp_path / "di", prefix=donor_fa, ready=None)
    recip = SimpleNamespace(folder=tmp_path / "ri", prefix=recip_fa, ready=None, aligner="bwa")
    keys = r.keys(sample, donor, recip)
    pipeline.finish(scratch / "scan", keys["scan"], stages=[], gate=False, auto_trim=[6, 0])

    sra_folder = r.reads_folder(sample, scratch)
    sra_folder.mkdir(parents=True)
    sra_path = sra_folder / "SRR999.sra"
    sra_path.write_bytes(b"sra")

    archived_calls = []
    deleted_calls = []
    scanned_calls = []

    async def fake_skip(idx):
        return None

    async def fake_maybe_archive(smp, raw_src, recip, scr, rep, sz, *, auto_trim=None):
        archived_calls.append((smp.name, isinstance(raw_src, fetch.Streamed), raw_src.sra, auto_trim))

    async def fake_read_and_scan(*a, **kw):
        scanned_calls.append(True)
        raise AssertionError("should not re-scan")

    async def fake_flagstat(hits):
        return {"total": 0, "mapped": 0, "paired": 0, "primary": 0}

    async def fake_evidence(*a, **kw):
        return {"loci": [], "totals": {}, "alone": 0}

    monkeypatch.setattr(r.space, "skip", fake_skip)
    monkeypatch.setattr(r, "maybe_archive", fake_maybe_archive)
    monkeypatch.setattr(r, "delete_reads", lambda smp, scr: deleted_calls.append(smp.name))
    monkeypatch.setattr(r, "read_and_scan", fake_read_and_scan)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    monkeypatch.setattr(pipeline, "read_quality", lambda p: {})
    monkeypatch.setattr(pipeline, "flagstat", fake_flagstat)
    monkeypatch.setattr(pipeline, "check_pairing", lambda n, c: 0)
    monkeypatch.setattr(pipeline, "finish", lambda *a, **kw: None)
    monkeypatch.setattr(r, "evidence", fake_evidence)
    monkeypatch.setattr(r, "stage", lambda *a, **kw: None)

    async def _run():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        recip.ready = fut
        await r.process(0, sample, donor, recip, scratch)

    asyncio.run(_run())

    assert scanned_calls == []
    assert archived_calls == [("SRR999", True, sra_path, (6, 0))]
    assert "SRR999" in deleted_calls


def test_l9_10_and_l9_11_cached_external_meta_and_lr_call_progress_and_phase_gated_fallback(tmp_path, monkeypatch):
    import asyncio
    from contextlib import asynccontextmanager
    from pathlib import Path
    from types import SimpleNamespace
    from wallaby import fetch, longread, pipeline

    donor_fa = tmp_path / "d.fa"
    recip_fa = tmp_path / "r.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda p: {"d1": 10_000})
    monkeypatch.setattr(pipeline, "gate_usable", lambda: False)
    ds = SimpleNamespace(
        name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
        donor_title="d", recipient_title="h", samples=[], donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )

    class FakeBudget:
        memory_gb = 42.0
        def __init__(self):
            self.jobs = []
        @asynccontextmanager
        async def reserve(self, label, name, **kw):
            self.jobs.append({"job": label, "sample": name, "start": 0.0, "end": None, "threads": 4})
            try:
                yield 4
            finally:
                self.jobs[-1]["end"] = 1.0
        @asynccontextmanager
        async def track(self, label, name, **kw):
            yield

    budget = FakeBudget()
    settings = pipeline.Settings(work=tmp_path / "w", out=tmp_path / "o", threads=8, memory_gb=42, gate="off")
    run = pipeline.Run(ds, settings, budget, pool=None)

    # L9-10: Run.findings() caches self._external_meta after first load (zero repeated json.loads)
    tel = SimpleNamespace(series=lambda: [], summary=lambda *a: {})
    reads = []
    orig_read = Path.read_text
    def spy_read(self, *a, **kw):
        if self.name == "sample_metadata.json":
            reads.append(self)
        return orig_read(self, *a, **kw)
    monkeypatch.setattr(Path, "read_text", spy_read)
    run.findings(tel, {}, {})
    run.findings(tel, {}, {})
    assert len(reads) <= 1

    # L9-11: _on_lr_call updates "longread" job pct AND post-align calling error does NOT trigger ENA fallback!
    sample = SimpleNamespace(name="LR1", accession="SRR_LR1", fastq=(), bytes=100, modality="ont")
    scratch = tmp_path / "scr_lr"
    sra_dir = run.reads_folder(sample, scratch)
    sra_dir.mkdir(parents=True)
    sra_file = sra_dir / "SRR_LR1.sra"
    sra_file.write_bytes(b"sra")
    recip = SimpleNamespace(folder=tmp_path / "ri", prefix=recip_fa, ready=None, aligner="bwa")

    ena_called = []
    async def spy_ena(acc):
        ena_called.append(acc)
        return [("https://x/f.fq.gz", "", 100)]

    pct_seen = []
    monkeypatch.setattr(fetch, "file_report_any", spy_ena)
    monkeypatch.setattr(fetch, "fetch_longread", lambda *a, **kw: asyncio.sleep(0, result=sra_file))
    monkeypatch.setattr(pipeline.stream, "stats", lambda *a, **kw: asyncio.sleep(0, result=(10, 1000, [])))
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda *a, **kw: None)
    monkeypatch.setattr(longread, "align_long_reads", lambda *a, **kw: None)

    def fake_call_ok(bam, **kw):
        kw["on_progress"](42.0, "calling 42%")
        return {"summary": {"n_q20_reads": 10}, "standalone_loci": [], "regions": []}

    monkeypatch.setattr(longread, "call_insertions_from_bam", fake_call_ok)
    orig_set = run._set_job_pct
    def spy_set(nm, lbl, pct):
        pct_seen.append((nm, lbl, pct))
        orig_set(nm, lbl, pct)
    monkeypatch.setattr(run, "_set_job_pct", spy_set)

    async def _run_ok():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        recip.ready = fut
        await run.process_longread(0, sample, recip, scratch)
    asyncio.run(_run_ok())
    assert ("LR1", "longread", 42.0) in pct_seen

    # Now make call_insertions_from_bam raise after alignment -> must NOT trigger ENA fallback or delete .sra for retry!
    sample2 = SimpleNamespace(name="LR2", accession="SRR_LR2", fastq=(), bytes=100, modality="ont")
    sra_dir2 = run.reads_folder(sample2, scratch)
    sra_dir2.mkdir(parents=True, exist_ok=True)
    sra_file2 = sra_dir2 / "SRR_LR2.sra"
    sra_file2.write_bytes(b"sra")
    monkeypatch.setattr(fetch, "fetch_longread", lambda *a, **kw: asyncio.sleep(0, result=sra_file2))
    def fake_call_boom(bam, **kw):
        raise RuntimeError("mmseqs OOM")
    monkeypatch.setattr(longread, "call_insertions_from_bam", fake_call_boom)
    async def _run_fail():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        recip.ready = fut
        await run.process_longread(1, sample2, recip, scratch)
    with pytest.raises(RuntimeError, match="mmseqs OOM"):
        asyncio.run(_run_fail())
    assert ena_called == []


def test_l10_6_donor_depth_omits_top_level_mean_for_multi_contig_only(tmp_path):
    import pysam
    from wallaby.pipeline import donor_depth

    def _make_bam(path, refs):
        hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": nm, "LN": ln} for nm, ln in refs]}
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for idx, (nm, ln) in enumerate(refs):
                a = pysam.AlignedSegment()
                a.query_name = f"r_{idx}"
                a.query_sequence = "A" * 50
                a.flag = 0
                a.reference_id = idx
                a.reference_start = 10
                a.mapping_quality = 60
                a.cigar = ((0, 50),)
                a.query_qualities = pysam.qualitystring_to_array("I" * 50)
                a.set_tag("AS", 50)
                out.write(a)

    # 1. Single-donor BAM: top-level "mean" MUST be kept for !MULTI readers
    single_bam = tmp_path / "single.bam"
    _make_bam(single_bam, [("HPV16", 200)])
    d1 = donor_depth(single_bam, circular={})
    assert len(d1["contigs"]) == 1
    assert "mean" in d1 and d1["mean"] == d1["contigs"][0]["mean"]

    # 2. Multi-contig BAM: top-level "mean" MUST be omitted (saves ~5 MB at 94 samples / ~45 MB at 837)
    multi_bam = tmp_path / "multi.bam"
    _make_bam(multi_bam, [("D1", 200), ("D2", 200)])
    d2 = donor_depth(multi_bam, circular={})
    assert len(d2["contigs"]) == 2
    assert "mean" not in d2
    assert all(c["mean"] for c in d2["contigs"])


def test_stage_preserves_since_within_stage(monkeypatch):
    from wallaby import pipeline

    t = [100.0]
    monkeypatch.setattr(pipeline.time, "monotonic", lambda: t[0])
    run = object.__new__(pipeline.Run)
    run.begun = 0.0
    run.status = {}

    run.stage("S1", "reading", pct=1.0, note="1/10 GB")
    assert run.status["S1"]["since"] == 100.0
    t[0] = 145.5
    run.stage("S1", "reading", pct=5.0, note="5/10 GB")
    assert run.status["S1"]["since"] == 100.0 and run.status["S1"]["pct"] == 5.0
    t[0] = 210.0
    run.stage("S1", "scanning", pct=0.0, note="starting")
    assert run.status["S1"]["since"] == 210.0


def test_reads_resumes_ena_fallback_when_fastq_partial_and_no_sra(tmp_path, monkeypatch):
    import asyncio
    from contextlib import asynccontextmanager
    from types import SimpleNamespace
    from wallaby import fetch, pipeline
    from wallaby.datasets import Dataset, Sample
    from wallaby.scheduler import Budget

    def _make_run(reads_root):
        run = object.__new__(pipeline.Run)
        run.settings = SimpleNamespace(reads=reads_root, threads=4)
        run.dataset = SimpleNamespace(name="ds")
        run.sra = {"ACC1": 1000}
        run.files = {}
        run.streaming = True
        run.downloads = asyncio.Semaphore(1)
        run.status = {}
        run.begun = 0.0
        run._set_job_pct = lambda *a, **kw: None
        @asynccontextmanager
        async def _noop(*a, **kw):
            yield
        run.budget = SimpleNamespace(track=_noop)
        return run

    ena_calls = []
    sra_calls = []

    async def fake_ena_fb(sample, folder, ena_files, size):
        ena_calls.append((sample.accession, ena_files))
        return ("ena_ok",)

    async def fake_file_report(acc):
        return [("https://ena/R1.fastq.gz", "", 100), ("https://ena/R2.fastq.gz", "", 100)]

    async def fake_download_sra(acc, folder, validate=False):
        sra_calls.append(acc)
        return folder / f"{acc}.sra"

    monkeypatch.setattr(fetch, "file_report", fake_file_report)
    monkeypatch.setattr(fetch, "download_sra", fake_download_sra)

    sample = SimpleNamespace(name="ACC1", accession="ACC1", fastq=(), bytes=1000)

    # 1. Partial .fastq.gz.aria2 + NO .sra -> MUST resume ENA fallback (never redownload .sra)
    r1 = tmp_path / "case1"
    f1 = r1 / "ds" / "ACC1"
    f1.mkdir(parents=True)
    (f1 / "ACC1_1.fastq.gz").write_bytes(b"part")
    (f1 / "ACC1_1.fastq.gz.aria2").write_bytes(b"ctrl")
    run1 = _make_run(r1)
    monkeypatch.setattr(run1, "_download_ena_fallback", fake_ena_fb)
    out1 = asyncio.run(run1.reads(sample, tmp_path / "s1", 1.0))
    assert out1 == ("ena_ok",) and len(ena_calls) == 1 and sra_calls == []

    # 2. .sra present alongside .fastq.gz.aria2 -> MUST NOT trigger ENA fallback
    ena_calls.clear()
    r2 = tmp_path / "case2"
    f2 = r2 / "ds" / "ACC1"
    f2.mkdir(parents=True)
    (f2 / "ACC1.sra").write_bytes(b"sra")
    (f2 / "ACC1_1.fastq.gz.aria2").write_bytes(b"ctrl")
    run2 = _make_run(r2)
    monkeypatch.setattr(run2, "_download_ena_fallback", fake_ena_fb)
    asyncio.run(run2.reads(sample, tmp_path / "s2", 1.0))
    assert ena_calls == [] and sra_calls == ["ACC1"]

    # 3. Empty folder -> MUST NOT trigger ENA fallback
    sra_calls.clear()
    r3 = tmp_path / "case3"
    (r3 / "ds" / "ACC1").mkdir(parents=True)
    run3 = _make_run(r3)
    monkeypatch.setattr(run3, "_download_ena_fallback", fake_ena_fb)
    asyncio.run(run3.reads(sample, tmp_path / "s3", 1.0))
    assert ena_calls == [] and sra_calls == ["ACC1"]


def test_maybe_archive_failure_records_status_and_warning(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, pipeline

    donor_fa = tmp_path / "d.fa"
    recip_fa = tmp_path / "r.fa"
    donor_fa.write_text(">d1\nACGT\n", encoding="utf-8")
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(pipeline, "fasta_lengths", lambda p: {"d1": 10_000})
    monkeypatch.setattr(pipeline, "gate_usable", lambda: False)
    ds = SimpleNamespace(
        name="d", donor=donor_fa, recipient=recip_fa, donor_annotation=None,
        donor_title="d", recipient_title="h", samples=[], donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(
        work=tmp_path / "w", out=tmp_path / "o", threads=4, memory_gb=16,
        gate="off", archive_dir=tmp_path / "arch",
    )
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[]), pool=None)
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    async def boom(*a, **kw):
        raise RuntimeError("disk hiccup")
    monkeypatch.setattr(archive, "ensure_mm2_index", boom)

    async def _go():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        recip = SimpleNamespace(ready=fut, prefix=recip_fa)
        smp = SimpleNamespace(name="SFAIL", accession="SFAIL", bytes=0)
        return await run.maybe_archive(smp, (tmp_path / "1.fq", tmp_path / "2.fq"), recip, tmp_path / "sc", tmp_path / "q.json", 1.0)

    assert asyncio.run(_go()) == []
    assert run._archive_status["SFAIL"] == "failed"
    assert any("SFAIL" in w and "archive failed" in w for w in run.warnings)


def test_prune_stale_scratch_tmp_sweeps_orphan_feed_dirs(tmp_path):
    from wallaby import pipeline

    work = tmp_path / "w"
    stale_feed = work / "feed" / "wallaby-feed-SRR1-abc"
    stale_feed.mkdir(parents=True)
    (stale_feed / "s0").mkdir()
    fresh_feed = work / "feed" / "wallaby-feed-SRR2-xyz"
    fresh_feed.mkdir(parents=True)
    import os
    old_t = __import__("time").time() - 600
    os.utime(stale_feed, (old_t, old_t))

    removed = pipeline.prune_stale_scratch_tmp(work, orphan_age_s=300.0)
    assert removed == 1
    assert not stale_feed.exists()
    assert fresh_feed.exists()


def test_l2_existing_raw_source_ena_fallback_and_no_delete_on_archive_failure(tmp_path, monkeypatch):
    import asyncio
    from pathlib import Path
    from types import SimpleNamespace
    from wallaby import archive, pipeline

    folder = tmp_path / "reads"
    folder.mkdir()
    r1 = folder / "ERR4583362_1.fastq.gz"
    r2 = folder / "ERR4583362_2.fastq.gz"
    r1.write_bytes(b"r1data")
    r2.write_bytes(b"r2data")
    assert pipeline.Run._existing_raw_source("ERR4583362", folder) == (r1, r2)

    ctrl = Path(f"{r2}.aria2")
    ctrl.write_bytes(b"pending")
    assert pipeline.Run._existing_raw_source("ERR4583362", folder) is None
    ctrl.unlink()

    # Transient archive failure on resume must NOT delete raw FASTQs
    scratch = tmp_path / "work" / "samples" / "ds" / "ERR4583362"
    (scratch / "scan").mkdir(parents=True)
    (scratch / "scan" / "donor_hits.bam").write_bytes(b"bam")
    (scratch / "scan" / "fastp.json").write_text("{}", encoding="utf-8")
    recip_fa = tmp_path / "hg38.fa"
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    sample = SimpleNamespace(name="ERR4583362", accession="ERR4583362", fastq=(), bytes=12, modality="bulk")
    ds = SimpleNamespace(
        name="ds", samples=[sample], reads=None, donor=str(recip_fa), recipient=str(recip_fa),
        donor_annotation=None, donor_title="d", recipient_title="h", donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(
        work=tmp_path / "work", out=tmp_path / "out", threads=4, memory_gb=16,
        gate="off", archive_dir=tmp_path / "arch", reuse=True,
    )
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[]), pool=None)
    monkeypatch.setattr(run, "reads_folder", lambda s, sc: folder)
    monkeypatch.setattr(run, "keys", lambda *a: {"scan": "k1", "recipient": "k2", "evidence": "k3"})
    monkeypatch.setattr(pipeline, "finished", lambda p, k: {"stages": []} if p.name == "scan" else None)
    monkeypatch.setattr(pipeline, "flagstat", lambda h: asyncio.sleep(0, result={"primary": 0, "secondary": 0, "supplementary": 0, "singletons": 0, "paired": 0, "properly paired": 0}))
    monkeypatch.setattr(pipeline, "check_pairing", lambda n, c: 0)
    monkeypatch.setattr(pipeline, "read_quality", lambda r: {})
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    seen_src = []

    async def fake_maybe_archive(smp, raw_source, *a, **kw):
        seen_src.append(raw_source)
        run._record_archive_status(smp.name, "failed")
        return []

    monkeypatch.setattr(run, "maybe_archive", fake_maybe_archive)

    async def _go():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        recip = SimpleNamespace(ready=fut, prefix=recip_fa)
        donor = SimpleNamespace(prefix=recip_fa)
        return await run.process(0, sample, donor, recip, scratch)

    asyncio.run(_go())
    assert seen_src == [(r1, r2)]
    assert r1.exists() and r2.exists()


def test_l4_failed_archive_does_not_stamp_done_and_retries_on_resume(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, pipeline
    from wallaby.pipeline import finish, finished

    folder = tmp_path / "reads"
    folder.mkdir()
    r1 = folder / "S1_1.fastq.gz"
    r2 = folder / "S1_2.fastq.gz"
    r1.write_bytes(b"r1")
    r2.write_bytes(b"r2")
    scratch = tmp_path / "scratch"
    (scratch / "scan").mkdir(parents=True)
    (scratch / "scan" / "donor_hits.bam").write_bytes(b"bam")
    (scratch / "scan" / "fastp.json").write_text("{}", encoding="utf-8")
    recip_fa = tmp_path / "hg38.fa"
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")

    sample = SimpleNamespace(name="S1", accession="S1", fastq=(), bytes=12, modality="bulk")
    ds = SimpleNamespace(
        name="ds", samples=[sample], reads=None, donor=str(recip_fa), recipient=str(recip_fa),
        donor_annotation=None, donor_title="d", recipient_title="h", donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(
        work=tmp_path / "work", out=tmp_path / "out", threads=4, memory_gb=16,
        gate="off", archive_dir=tmp_path / "arch", reuse=True,
    )
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[]), pool=None)
    monkeypatch.setattr(run, "reads_folder", lambda s, sc: folder)
    monkeypatch.setattr(run, "keys", lambda *a: {"scan": "k1", "recipient": "k2", "evidence": "k3"})
    monkeypatch.setattr(pipeline, "flagstat", lambda h: asyncio.sleep(0, result={"primary": 0, "secondary": 0, "supplementary": 0, "singletons": 0, "paired": 0, "properly paired": 0}))
    monkeypatch.setattr(pipeline, "check_pairing", lambda n, c: 0)
    monkeypatch.setattr(pipeline, "read_quality", lambda r: {})
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    finish(scratch / "scan", "k1", stages=[])

    # 1. Failed archive must NOT stamp result/done.json and must preserve raw reads
    attempts = []

    async def fail_arch(smp, raw_source, *a, **kw):
        attempts.append("fail")
        run._record_archive_status(smp.name, "failed")
        return []

    monkeypatch.setattr(run, "maybe_archive", fail_arch)

    async def _call():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        return await run.process(0, sample, SimpleNamespace(prefix=recip_fa), SimpleNamespace(ready=fut, prefix=recip_fa), scratch)

    res1 = asyncio.run(_call())
    assert res1["archive_status"] == "failed"
    assert finished(scratch / "result", "k3") is None
    assert r1.exists() and r2.exists()

    # 2. Legacy pre-existing result/done.json with archive_status=="failed" must retry instead of deleting raw reads
    (scratch / "result").mkdir(parents=True, exist_ok=True)
    finish(scratch / "result", "k3", result=res1)

    async def ok_arch(smp, raw_source, *a, **kw):
        attempts.append("ok")
        run._record_archive_status(smp.name, "ok")
        return []

    monkeypatch.setattr(run, "maybe_archive", ok_arch)
    res2 = asyncio.run(_call())
    assert attempts == ["fail", "ok"]
    assert res2["archive_status"] == "ok"
    assert finished(scratch / "result", "k3")["result"]["archive_status"] == "ok"


def test_l4_is_lr_sra_failure_predicate():
    from wallaby import pipeline

    assert pipeline._is_lr_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (-11, 0, 0)): SIGSEGV")) is True
    assert pipeline._is_lr_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (-11, 1, 0)): mm2: ERROR: premature EOF")) is True
    assert pipeline._is_lr_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (139, 1, 0)): segfault")) is True
    assert pipeline._is_lr_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (3, 0, 0)): failed to resolve column 'READ'")) is True
    assert pipeline._is_lr_sra_failure(RuntimeError("fastq-dump failed on spots 1 to 10: SIGNAL - Segmentation fault")) is True
    assert pipeline._is_lr_sra_failure(InterruptedError("Long-read alignment cancelled")) is False
    # L5-1 + L6-1: generic fastq-dump exit-3, network, ref-fetch, permission, timeout, OOM, disk-full, and downstream errors must return False
    for msg in (
        "Long-read alignment pipeline failed (codes (3, 0, 0)): err",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): fq: the reference sequences could not be fetched",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): connection reset by peer",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): timeout while reading",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): Permission denied",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): errItem",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): Failed to call external services",
        "Long-read alignment pipeline failed (codes (-9, 0, 0)): Killed",
        "Long-read alignment pipeline failed (codes (137, 0, 0)): Killed",
        "Long-read alignment pipeline failed (codes (-15, 0, 0)): Terminated",
        "Long-read alignment pipeline failed (codes (143, 0, 0)): Terminated",
        "Long-read alignment pipeline failed (codes (0, -9, 0)): killed",
        "Long-read alignment pipeline failed (codes (-13, -9, 0)): broken pipe",
        "Long-read alignment pipeline failed (codes (0, 0, 1)): no space",
        "Long-read alignment pipeline failed (codes (3, -13, 1)): [E::bgzf_write] No space left on device",
        "Long-read alignment pipeline failed (codes (3, 0, 1)): No space left on device",
        "Long-read alignment pipeline failed (codes (3, 1, 0)): [M::main] failed to open index",
        "Long-read alignment pipeline failed (codes (3, -11, 0)): segfault",
        "Long-read alignment pipeline failed (codes (1, -13, 1)): err",
        "fastq-dump quit with error code 3: No space left on device",
        "fastq-dump quit with error code 3: Disk quota exceeded",
        "fastq-dump failed on spots 1 to 10: connection reset by peer",
        "Long-read alignment pipeline failed (codes (3, 0, 0)): Cannot allocate memory",
        "the reference sequences could not be fetched",
    ):
        assert pipeline._is_lr_sra_failure(RuntimeError(msg)) is False, msg
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump quit with error code 3: No space left on device")) is False
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump quit with error code 3: Disk quota exceeded")) is False
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump failed on spots 1 to 10: fq: the reference sequences could not be fetched")) is False
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump failed to resolve column 'READ'")) is True
    # Loop 7: errItem / killed / downstream SIGPIPE must not suppress real crash or corruption signatures
    assert pipeline._is_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (-11, 0, 0)): errItem")) is True
    assert pipeline._is_sra_failure(RuntimeError("fastq-dump failed on spots 1 to 10: errItem: failed to resolve column 'READ'")) is True
    assert pipeline._is_sra_failure(RuntimeError("fastq-dump failed on spots 1 to 10: errItem: SIGNAL - Segmentation fault")) is True
    assert pipeline._is_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (-11, 0, 0)): child was killed")) is True
    assert pipeline._is_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (1, 141, 0)): corrupt archive")) is True
    assert pipeline._is_sra_failure(RuntimeError("fastq-dump failed on spots 1 to 10 of SRR1 (exit code -11):\n")) is True
    assert pipeline._is_sra_failure(RuntimeError("Long-read alignment pipeline failed (codes (-9, 0)): Killed")) is False
    # Loop 7: _is_transient_scan_error parses (rc1, rc2, rc3) and (rc2, rc3) OOM/SIGKILL codes
    for oom_msg in (
        "Long-read alignment pipeline failed (codes (-9, 0, 0)): fq: Killed",
        "Long-read alignment pipeline failed (codes (0, -9, 0)): mm2: Killed",
        "Long-read alignment pipeline failed (codes (0, 137, 0)): mm2: Killed",
        "Long-read alignment pipeline failed (codes (0, 0, -9)): sort: Killed",
        "Long-read alignment pipeline failed (codes (137, 0, 0))",
        "Long-read alignment pipeline failed (codes (-9, 0)): Killed",
    ):
        assert pipeline._is_transient_scan_error(RuntimeError(oom_msg)) is True, oom_msg
    # Loop 7: exhausted aria2c multi-attempt error must not amplify in outer _download_with_retry,
    # while allow_exhausted=True keeps resumable partial .sra/.aria2 files intact in process_longread.
    assert pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 1) after 8 attempts: drop")) is False
    assert pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 2) after 8 attempts: network timeout"), allow_exhausted=True) is True
    assert pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 1): single")) is True
    # Loop 8: non-SRA tool crashes with SIGSEGV/SIGABRT/SIGBUS exit codes must NOT classify as .sra corruption
    for non_sra_msg in (
        "donor scan: bwa-mem2 failed with exit code -11:\nsegfault",
        "donor scan: bwa failed with exit code -11:\nkilled",
        "donor scan: fastp failed with exit code 134:\nabort",
        "human align: samtools failed with exit code 139:\nsegfault",
        "gate: python3 failed with exit code 139:\nsegfault",
    ):
        assert pipeline._is_sra_failure(RuntimeError(non_sra_msg)) is False, non_sra_msg
    assert pipeline._is_transient_ref_or_net_error("fq: the reference sequences could not be fetched") is True
    for net_msg in (
        "fastq-dump failed on spots 1 to 10 of SRR1 (exit code 3): failed to call external services",
        "could not resolve host: sra-pub-run-odp.s3.amazonaws.com",
        "network is unreachable",
    ):
        assert pipeline._is_transient_ref_or_net_error(net_msg) is True, net_msg
        assert pipeline._is_non_sra_failure(net_msg) is True, net_msg
    assert pipeline._is_transient_ref_or_net_error("minimap2 failed (exit 1)") is False


def test_l7_process_longread_read_cleanup_and_disk_hold(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import fetch, pipeline
    from wallaby.datasets import Dataset, Sample
    from wallaby.scheduler import Budget

    def _run_case(err, *, disk_gb=150.0, size_b=120_000_000_000, keep=False):
        case = tmp_path / f"case_{abs(hash((str(err), disk_gb, keep)))}"
        sra_dir = case / "reads" / "test_l7" / "S_LR"
        sra_dir.mkdir(parents=True)
        sra_file = sra_dir / "SRR123.sra"
        sra_file.write_bytes(b"valid-100gb-sra")
        held = []

        async def _no_bytes(_acc):
            return size_b

        async def _no_prefetch(*_a, **_kw):
            return None

        monkeypatch.setattr(fetch, "sra_bytes", _no_bytes)
        monkeypatch.setattr(fetch, "sra_complete", lambda *_a, **_kw: True)
        monkeypatch.setattr("wallaby.longread.ensure_minimap2_index", lambda *_a, **_kw: None)
        monkeypatch.setattr("wallaby.longread.align_long_reads", lambda *_a, **_kw: (_ for _ in ()).throw(err))
        monkeypatch.setattr(pipeline, "SCAN_RETRY_ATTEMPTS", 1)

        donor = case / "donor.fa"
        donor.write_text(">d\nACGT\n", encoding="utf-8")
        recip_fa = case / "recip.fa"
        recip_fa.write_text(">chr1\n" + "A" * 1000 + "\n", encoding="utf-8")
        sample = Sample("S_LR", accession="SRR123", fastq=(), modality="ont", bytes=size_b)
        ds = Dataset("test_l7", donor, recip_fa, (sample,))
        settings = pipeline.Settings(
            threads=4, memory_gb=8, disk_gb=disk_gb, work=case / "work",
            out=case / "out", reads=case / "reads", reuse=False, keep=keep,
        )
        run = pipeline.Run(ds, settings, Budget(4, 8))
        orig_hold = run.space.hold

        from contextlib import asynccontextmanager
        @asynccontextmanager
        async def _spy_hold(turn, gb):
            held.append(gb)
            async with orig_hold(turn, gb) as got:
                yield got

        monkeypatch.setattr(run.space, "hold", _spy_hold)
        monkeypatch.setattr(run, "_prefetch_csra_refs", _no_prefetch)
        loop = asyncio.new_event_loop()
        ready = loop.create_future()
        ready.set_result(None)
        loop.close()
        recip = SimpleNamespace(folder=case / "rec", prefix=recip_fa, ready=ready)
        with pytest.raises(type(err)):
            asyncio.run(run.process_longread(0, sample, recip, case / "work" / "S_LR"))
        return sra_file.exists(), held

    # Transient OOM preserves .sra AND reserves 3x raw_gb capped at 0.85 * disk_gb (no 0.6 * disk_gb pre-clamp)
    exists_oom, held_oom = _run_case(RuntimeError("Long-read alignment pipeline failed (codes (0, -9, 0)): Killed"))
    assert exists_oom is True
    assert held_oom == [127.5]

    # Loop 8: exhausted transient aria2c retry error must preserve resumable .sra
    exists_exhausted, _ = _run_case(RuntimeError("aria2c failed (exit 2) after 8 attempts: network timeout"))
    assert exists_exhausted is True

    # Permanent non-transient failure deletes .sra when keep=False, preserves when keep=True
    exists_perm, _ = _run_case(RuntimeError("minimap2 failed (exit 1)"))
    assert exists_perm is False
    exists_keep, _ = _run_case(RuntimeError("minimap2 failed (exit 1)"), keep=True)
    assert exists_keep is True


def test_l5_prune_preserves_resumable_legacy_sra(tmp_path):
    from wallaby import pipeline

    work = tmp_path / "work"
    keep_dir = work / "longread_tmp" / "SRR24181842"
    keep_dir.mkdir(parents=True)
    sra = keep_dir / "SRR24181842.sra"
    aria = keep_dir / "SRR24181842.sra.aria2"
    junk = keep_dir / "partial.bam"
    sra.write_bytes(b"sra")
    aria.write_bytes(b"aria")
    junk.write_bytes(b"junk")
    dead_dir = work / "longread_tmp" / "SRR_DEAD"
    dead_dir.mkdir(parents=True)
    (dead_dir / "aligned.bam").write_bytes(b"dead")

    removed = pipeline.prune_stale_scratch_tmp(work, "ds1")
    assert removed == 2  # junk file + dead_dir
    assert sra.exists() and aria.exists()
    assert not junk.exists() and not dead_dir.exists()


def test_l4_download_ticker_uses_max_expected_denom(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import fetch, pipeline
    from wallaby.datasets import Dataset, Sample
    from wallaby.scheduler import Budget

    recip_fa = tmp_path / "hg38.fa"
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    sample = SimpleNamespace(name="S_ENA", accession="ERR1", fastq=(), bytes=0, modality="bulk")
    ds = SimpleNamespace(
        name="ds", samples=[sample], reads=None, donor=str(recip_fa), recipient=str(recip_fa),
        donor_annotation=None, donor_title="d", recipient_title="h", donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(work=tmp_path / "work", out=tmp_path / "out", threads=4, memory_gb=16, gate="off")
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[], track=lambda *a, **kw: _NullAsyncCtx()), pool=None)
    monkeypatch.setattr(fetch, "downloaded_bytes", lambda folder: (9_900_000_000, 10_000_000_000))
    asyncio.run(run._download_with_retry(sample, tmp_path, 20_000_000_000, lambda: asyncio.sleep(0, result="ok"), 20.0))
    assert run.status["S_ENA"]["pct"] == 49.5
    assert "9.9/20.0 GB" in run.status["S_ENA"]["note"]


class _NullAsyncCtx:
    async def __aenter__(self):
        return self

    async def __aexit__(self, *args):
        return False


def test_l4_resume_resolves_expected_sra_size(tmp_path, monkeypatch):
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, fetch, pipeline
    from wallaby.pipeline import finish

    folder = tmp_path / "reads"
    folder.mkdir()
    sra = folder / "SRR999.sra"
    sra.write_bytes(b"short")
    scratch = tmp_path / "scratch"
    (scratch / "scan").mkdir(parents=True)
    (scratch / "scan" / "donor_hits.bam").write_bytes(b"bam")
    (scratch / "scan" / "fastp.json").write_text("{}", encoding="utf-8")
    recip_fa = tmp_path / "hg38.fa"
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    sample = SimpleNamespace(name="SRR999", accession="SRR999", fastq=(), bytes=0, modality="bulk")
    ds = SimpleNamespace(
        name="ds", samples=[sample], reads=None, donor=str(recip_fa), recipient=str(recip_fa),
        donor_annotation=None, donor_title="d", recipient_title="h", donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(
        work=tmp_path / "work", out=tmp_path / "out", threads=4, memory_gb=16,
        gate="off", archive_dir=tmp_path / "arch", reuse=True,
    )
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[]), pool=None)
    monkeypatch.setattr(run, "reads_folder", lambda s, sc: folder)
    monkeypatch.setattr(run, "keys", lambda *a: {"scan": "k1", "recipient": "k2", "evidence": "k3"})
    monkeypatch.setattr(pipeline, "flagstat", lambda h: asyncio.sleep(0, result={"primary": 0, "secondary": 0, "supplementary": 0, "singletons": 0, "paired": 0, "properly paired": 0}))
    monkeypatch.setattr(pipeline, "check_pairing", lambda n, c: 0)
    monkeypatch.setattr(pipeline, "read_quality", lambda r: {})
    monkeypatch.setattr(archive, "already_archived", lambda d, n: False)
    seen_expected = []

    async def fake_sra_bytes(acc):
        seen_expected.append(acc)
        return 1000

    monkeypatch.setattr(fetch, "sra_bytes", fake_sra_bytes)
    finish(scratch / "scan", "k1", stages=[])

    async def _call():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        return await run.process(0, sample, SimpleNamespace(prefix=recip_fa), SimpleNamespace(ready=fut, prefix=recip_fa), scratch)

    res = asyncio.run(_call())
    assert seen_expected == ["SRR999"]
    assert res["archive_status"] == "skipped"


def test_l10_low_disk_skip_warns_keeps_reads_and_budget_spike_guard(tmp_path, monkeypatch):
    """L10-S2/S4/S6: low-disk archive skip records warning & keeps raw reads; Budget ignores 1-off solo spike."""
    import asyncio
    from types import SimpleNamespace
    from wallaby import archive, pipeline
    from wallaby.scheduler import Budget

    recip_fa = tmp_path / "hg38.fa"
    recip_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    folder = tmp_path / "reads" / "S_LD"
    folder.mkdir(parents=True)
    r1 = folder / "S_LD_1.fastq.gz"
    r2 = folder / "S_LD_2.fastq.gz"
    r1.write_bytes(b"fq1")
    r2.write_bytes(b"fq2")
    sample = SimpleNamespace(name="S_LD", accession="", fastq=(str(r1), str(r2)), bytes=6, modality="bulk")
    ds = SimpleNamespace(
        name="ds", samples=[sample], reads=None, donor=str(recip_fa), recipient=str(recip_fa),
        donor_annotation=None, donor_title="d", recipient_title="h", donor_seed=0,
        library="dna", donor_circular=False, cohort_target=0, dataset_title="",
    )
    settings = pipeline.Settings(
        work=tmp_path / "work", out=tmp_path / "out", threads=4, memory_gb=16,
        gate="off", archive_dir=tmp_path / "arch", keep=False,
    )
    run = pipeline.Run(ds, settings, SimpleNamespace(memory_gb=16, jobs=[]), pool=None)
    monkeypatch.setattr(run, "reads_folder", lambda s, sc: folder)
    monkeypatch.setattr(archive, "already_archived_async", lambda *a, **kw: asyncio.sleep(0, result=False))
    monkeypatch.setattr(archive, "ensure_mm2_index", lambda *a, **kw: asyncio.sleep(0, result=tmp_path / "mmi"))
    monkeypatch.setattr(
        archive, "archive_sample",
        lambda *a, **kw: asyncio.sleep(0, result={"skipped": "low_disk", "free_gb": 12.3, "floor_gb": 150.0}),
    )

    async def _go():
        fut = asyncio.get_running_loop().create_future()
        fut.set_result(None)
        await run.maybe_archive(sample, (r1, r2), SimpleNamespace(prefix=recip_fa, ready=fut), tmp_path / "scratch", None, 0.01)

    asyncio.run(_go())
    assert run._archive_status["S_LD"] == "skipped_low_disk"
    assert any("low disk" in w for w in run.warnings)
    assert r1.exists() and r2.exists()

    # Budget._observed_gb ignores a single transient unreserved solo spike, confirms after 2 consecutive runs
    cur = {"v": 0.0}
    b = Budget(32, 42, memory_probe=lambda: {"used_gb": cur["v"], "anon_gb": cur["v"], "limit_gb": 44.0, "max_events": 0, "high_events": 0})

    async def _spike_run(peak):
        cur["v"] = 0.0
        async with b.reserve("human-align", "S1", least=4, most=16, memory_gb=16.0):
            cur["v"] = peak

    asyncio.run(_spike_run(24.0))
    assert b.effective_memory_gb("human-align", 16.0) == 16.0
    # A normal solo run clears the pending spike
    asyncio.run(_spike_run(14.0))
    assert b.effective_memory_gb("human-align", 16.0) == 16.0
    # Two consecutive >16 GB solo spikes (24 GB, 22 GB) confirm min(24, 22) = 22 GB
    asyncio.run(_spike_run(24.0))
    assert b.effective_memory_gb("human-align", 16.0) == 16.0
    asyncio.run(_spike_run(22.0))
    assert b.effective_memory_gb("human-align", 16.0) == 22.0

    # Also verify file_key() includes st_mtime_ns for equal-size DB/BED rebuilds (L10-S6)
    import os
    db = tmp_path / "wallaby_nt_v2.fa"
    db.write_bytes(b"ACGTACGT")
    k1 = pipeline.file_key(db)
    db.write_bytes(b"NCGTACGT")  # identical byte size, N-masked
    os.utime(db, ns=(db.stat().st_atime_ns, k1[0][2] + 1_000_000))
    k2 = pipeline.file_key(db)
    assert k1 != k2


def test_lr_file_fingerprint_ignores_mtime_and_path(tmp_path):
    import os
    from wallaby import pipeline
    d1, d2 = tmp_path / "a", tmp_path / "b"
    d1.mkdir()
    d2.mkdir()
    f1, f2 = d1 / "db.fa", d2 / "db.fa"
    f1.write_bytes(b"A" * 100_000)
    f2.write_bytes(b"A" * 100_000)
    os.utime(f2, (f1.stat().st_atime, f1.stat().st_mtime + 3600))
    assert pipeline._lr_file_fingerprint(f1) == pipeline._lr_file_fingerprint(f2)
    f2.write_bytes(b"C" + b"A" * 99_999)
    assert pipeline._lr_file_fingerprint(f1) != pipeline._lr_file_fingerprint(f2)










