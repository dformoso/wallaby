"""Smoke tests for new CLI subcommands (`denovo-scan`, `sentinel-scan`, `rerank`)."""
import json

from wallaby import cli


def test_cli_rerank_and_denovo_scan(tmp_path):
    pysam = __import__("pytest").importorskip("pysam")
    # Build tiny BAM with opposing soft-clips
    bam_path = tmp_path / "mini.bam"
    inserted = "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATC"
    ref_seq = "ACGT" * 250
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        for i in range(4):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"L{i}"
            a.reference_id = 0
            a.reference_start = 460 + i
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
            match_len = 40 + i
            a.cigar = [(4, clip_len), (0, match_len)]
            a.query_sequence = inserted[len(inserted) - clip_len:] + ref_seq[496:496 + match_len]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)

    dn_out = tmp_path / "denovo.json"
    contigs_fa = tmp_path / "contigs.fa"
    rc = cli.main(["denovo-scan", "--input", str(bam_path), "--sample", "S1", "--out", str(dn_out), "--contigs-fa", str(contigs_fa)])
    assert rc == 0 and dn_out.exists() and contigs_fa.exists()
    data = json.loads(dn_out.read_text(encoding="utf-8"))
    assert len(data["sites"]) == 1 and len(data["loci"]) == 1

    res_path = tmp_path / "results.json"
    res_doc = {
        "version": 3,
        "meta": {"title": "t", "headline": "", "summary": "", "dataset": "t", "library": "dna", "note": "",
                 "warnings": [], "annotated": False, "finished": True, "calling": {"alpha": 0.05}},
        "donor": {"name": "panel", "length": 1000, "circular": False, "genes": []},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 1000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 5}],
        "transfers": [], "loci": [], "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    res_path.write_text(json.dumps(res_doc), encoding="utf-8")
    rc2 = cli.main(["rerank", str(res_path), "--denovo", str(dn_out), "--out", str(tmp_path / "out")])
    assert rc2 == 0 and (tmp_path / "out" / "index.html").exists()
    updated = json.loads((tmp_path / "out" / "results.json").read_text(encoding="utf-8"))
    assert len(updated["transfers"]) == 1
    assert updated["transfers"][0]["source"] == "assembled"


def test_existing_done_count(tmp_path):
    assert cli._existing_done_count(tmp_path, "ds") == 0
    (tmp_path / "results.json").write_text(json.dumps({
        "meta": {"dataset": "ds"},
        "samples": [{"name": "S1", "stage": "done"}, {"name": "S2", "stage": "reading"}, {"name": "S3", "stage": "done"}],
    }), encoding="utf-8")
    assert cli._existing_done_count(tmp_path, "ds") == 0  # missing index.html
    (tmp_path / "index.html").write_text("<html></html>", encoding="utf-8")
    assert cli._existing_done_count(tmp_path, "other") == 0  # dataset mismatch
    assert cli._existing_done_count(tmp_path, "ds") == 2
    (tmp_path / "results.json").write_text("{bad json", encoding="utf-8")
    assert cli._existing_done_count(tmp_path, "ds") == 0


def test_memory_after_shm_uses_estimated_bases_and_guards_missing(tmp_path, monkeypatch):
    from pathlib import Path
    rec_gz = tmp_path / "hg38.fa.gz"
    rec_gz.write_bytes(b"0" * 1000)
    monkeypatch.setattr(Path, "resolve", lambda self: Path("/dev/shm/wallaby_work") if self == Path("/dev/shm/w") else self)
    # Missing recipient does not raise FileNotFoundError
    assert cli.memory_after_shm("/dev/shm/w", 64.0, tmp_path / "missing.fa.gz", 2) == 64.0
    # Gzipped recipient uses estimated_bases (*3.3) rather than raw compressed size
    import wallaby.pipeline as pip_mod
    monkeypatch.setattr(pip_mod, "estimated_bases", lambda p: 3_300_000_000.0)
    got = cli.memory_after_shm("/dev/shm/w", 64.0, rec_gz, 2)
    assert got == round(64.0 - (6.0 + 2.7 * 3.3), 1)


def test_l2_16_make_pool_capped_and_broken_pool_shutdown(monkeypatch):
    import asyncio
    from concurrent.futures.process import BrokenProcessPool
    from types import SimpleNamespace
    from wallaby import pipeline

    pool = pipeline.make_pool(32, in_flight=4)
    try:
        assert pool._max_workers == 6
    finally:
        pool.shutdown(wait=False)

    pool_hi = pipeline.make_pool(32, in_flight=12)
    try:
        assert pool_hi._max_workers == 8
    finally:
        pool_hi.shutdown(wait=False)

    shutdown_calls = []

    class FakePool:
        def __init__(self, fail_once=False):
            self.fail_once = fail_once

        def shutdown(self, wait=True, cancel_futures=False):
            shutdown_calls.append((wait, cancel_futures))

    class FakeBudget:
        memory_gb = 16.0

        def reserve(self, *args, **kwargs):
            class _Ctx:
                async def __aenter__(self_inner):
                    return None

                async def __aexit__(self_inner, *exc):
                    return False
            return _Ctx()

    old_pool = FakePool(fail_once=True)
    new_pool = FakePool(fail_once=False)
    monkeypatch.setattr(pipeline, "make_pool", lambda t, in_flight=0: new_pool)
    run = object.__new__(pipeline.Run)
    run.budget = FakeBudget()
    run.pool = old_pool
    run.settings = SimpleNamespace(threads=16, samples_in_flight=4, rules=None, calling=None)

    async def _run():
        loop = asyncio.get_running_loop()

        def fake_run_in_executor(executor, fn, *args):
            fut = loop.create_future()
            if executor is old_pool:
                fut.set_exception(BrokenProcessPool("worker died"))
            else:
                fut.set_result(([], {}, None))
            return fut

        monkeypatch.setattr(loop, "run_in_executor", fake_run_in_executor)
        return await run.evidence("S1", "hits.bam", "found.bam", 10)

    res = asyncio.run(_run())
    assert res == ([], {}, None)
    assert run.pool is new_pool
    assert shutdown_calls == [(False, True)]
