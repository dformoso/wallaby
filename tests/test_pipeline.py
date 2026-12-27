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
