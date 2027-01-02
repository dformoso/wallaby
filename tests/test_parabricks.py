"""Unit tests for the load-aware CPU/GPU Parabricks switcher (`wallaby/parabricks.py`)."""
from __future__ import annotations

import asyncio
import io
import json
import struct
import threading
import types
from pathlib import Path

import pytest

from wallaby import archive, gate, longread, parabricks


def _make_bwa_ref(tmp_path: Path) -> Path:
    ref = tmp_path / "hg38.fa"
    ref.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    for ext in (".bwt", ".pac", ".ann", ".amb", ".sa"):
        Path(f"{ref}{ext}").write_bytes(b"idx")
    return ref


def test_choose_processor_decision_matrix(monkeypatch):
    monkeypatch.setenv("WALLABY_PARABRICKS", "auto")
    monkeypatch.delenv("WALLABY_PARABRICKS_HIFI_OVERFLOW", raising=False)
    idle_gpu = {"free_mib": 15200, "total_mib": 16303, "util_pct": 5}

    # Bulk/Clonal WGS: GPU when large enough and idle
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (True, "gpu_fq2bam")
    assert parabricks.choose_processor("fq2bam", raw_gb=0.2, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (False, "too_small_for_gpu")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=True, gpu_info=idle_gpu, mem_avail_gb=30.0) == (False, "gpu_busy_lock")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=False, gpu_info={"free_mib": 9000, "total_mib": 16303, "util_pct": 5}, mem_avail_gb=30.0) == (False, "low_vram")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=False, gpu_info={"free_mib": 15200, "total_mib": 16303, "util_pct": 80}, mem_avail_gb=30.0) == (False, "gpu_util_high")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=20.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (False, "low_work_disk")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=14.0) == (False, "low_ram")

    # ONT: GPU when >= 1.5 GB and idle; CPU when small
    assert parabricks.choose_processor("minimap2-ont", raw_gb=5.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (True, "gpu_minimap2_ont")
    assert parabricks.choose_processor("minimap2-ont", raw_gb=0.5, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (False, "too_small_for_gpu")

    # HiFi: CPU by default; GPU only with overflow enabled and CPU saturated
    assert parabricks.choose_processor("minimap2-hifi", raw_gb=20.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0, cpu_busy_frac=0.95, free_threads=2) == (False, "hifi_faster_on_cpu")
    monkeypatch.setenv("WALLABY_PARABRICKS_HIFI_OVERFLOW", "1")
    assert parabricks.choose_processor("minimap2-hifi", raw_gb=20.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0, cpu_busy_frac=0.95, free_threads=2) == (True, "gpu_minimap2_hifi_overflow")
    assert parabricks.choose_processor("minimap2-hifi", raw_gb=20.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0, cpu_busy_frac=0.50, free_threads=16) == (False, "hifi_faster_on_cpu")

    # Disabled mode
    monkeypatch.setenv("WALLABY_PARABRICKS", "off")
    assert parabricks.choose_processor("fq2bam", raw_gb=10.0, work_free_gb=200.0, gpu_locked=False, gpu_info=idle_gpu, mem_avail_gb=30.0) == (False, "disabled")


def test_try_acquire_gpu_is_exclusive_nonblocking(tmp_path, monkeypatch):
    ref = _make_bwa_ref(tmp_path)
    monkeypatch.setenv("WALLABY_PARABRICKS", "auto")
    monkeypatch.setattr(parabricks, "parabricks_available", lambda: True)
    monkeypatch.setattr(parabricks, "gpu_snapshot", lambda: {"free_mib": 15200, "total_mib": 16303, "util_pct": 0})
    monkeypatch.setattr(parabricks, "mem_available_gb", lambda: 32.0)
    monkeypatch.setattr(parabricks, "_work_free_gb", lambda _p: 300.0)

    lease1 = parabricks.try_acquire_gpu("fq2bam", sample="s1", work_dir=tmp_path, raw_bytes=5_000_000_000, ref_fa=ref)
    assert lease1 is not None
    try:
        lease2 = parabricks.try_acquire_gpu("minimap2-ont", sample="s2", work_dir=tmp_path, raw_bytes=5_000_000_000, ref_fa=ref)
        assert lease2 is None
    finally:
        lease1.release()

    lease3 = parabricks.try_acquire_gpu("minimap2-ont", sample="s3", work_dir=tmp_path, raw_bytes=5_000_000_000, ref_fa=ref)
    assert lease3 is not None
    lease3.release()


def test_docker_payload_demux_and_progress_parser():
    client = parabricks._DockerUnixClient(sock_path=Path("/nonexistent/docker.sock"))
    payload = client.build_create_payload(
        ["pbrun", "minimap2"], work_bind="wallaby_scratch:/work", mem_gb=24, cpus=16, shm_gb=8, sample="S1",
    )
    assert payload["Labels"][parabricks.WORKER_LABEL_KEY] == parabricks.WORKER_LABEL_VAL
    assert payload["HostConfig"]["Binds"] == ["wallaby_scratch:/work"]
    assert payload["HostConfig"]["AutoRemove"] is True
    assert payload["HostConfig"]["Memory"] == 24 * 1024**3
    assert payload["HostConfig"]["NanoCpus"] == 16 * 1_000_000_000
    assert payload["HostConfig"]["DeviceRequests"][0]["Driver"] == "nvidia"

    def frame(stype: int, text: str) -> bytes:
        raw = text.encode("utf-8")
        return struct.pack(">BBBBI", stype, 0, 0, 0, len(raw)) + raw

    stream = io.BytesIO(
        frame(1, "Elapsed-Minutes\tProcessed-Reads\n")
        + frame(2, "\t0.1\t12000\n\t0.2\t35000\n")
    )
    seen = []
    tail = parabricks._demux_docker_stream(stream, on_line=seen.append)
    assert len(seen) == 3
    assert tail == seen
    assert parabricks.parse_processed_reads(seen[1]) == 12000
    assert parabricks.parse_processed_reads(seen[2]) == 35000
    assert parabricks.parse_processed_reads("not a progress row") is None


def test_gate_defaults_to_cpu_off(monkeypatch):
    monkeypatch.delenv("WALLABY_GPU_GATE", raising=False)
    fake_donor = types.SimpleNamespace(table=gate.np.zeros(2 << 20, dtype=gate.np.uint64), sieve=gate.np.zeros(1 << 20, dtype=gate.np.uint64), k=25)
    gpu_obj, lock = gate.maybe_gpu_gate(fake_donor)
    assert gpu_obj is None and lock is None


def test_run_minimap2_explicit_rg_and_copy_comment(tmp_path, monkeypatch):
    captured = {}

    class FakeClient:
        def resolve_work_bind(self, work_dir="/work"):
            return "wallaby_scratch:/work"

        def run_container(self, name, cmd, **kw):
            captured["name"] = name
            captured["cmd"] = cmd
            Path(cmd[cmd.index("--out-bam") + 1]).write_bytes(b"BAM")
            return 0, ["done"]

    monkeypatch.setattr(parabricks, "_DockerUnixClient", FakeClient)
    out_bam = tmp_path / "out.bam"
    lease = parabricks.GpuLease("minimap2-ont", "S:1\tbad", tmp_path)
    try:
        parabricks.run_minimap2(
            lease, ref_fa="/work/ref.fa", index_path="/work/ref.ont.mmi",
            in_fq="/work/in.fq.gz", out_bam=out_bam, tmp_dir=tmp_path / "pb",
            platform="ont", sample="S:1\tbad", copy_comment=True, threads=16,
        )
    finally:
        lease.release()
    cmd = captured["cmd"]
    assert captured["name"].startswith("wallaby-pb-mm2-")
    assert "--chaining-on-gpu" in cmd and "--gpusort" in cmd and "--gpuwrite" in cmd
    assert "--read-group-id-prefix" in cmd and "\t" not in cmd[cmd.index("--read-group-id-prefix") + 1]
    assert "-y" in cmd

    # Without copy_comment (SRA / clean FASTQ), -y must be absent
    lease2 = parabricks.GpuLease("minimap2-ont", "S2", tmp_path)
    try:
        parabricks.run_minimap2(
            lease2, ref_fa="/work/ref.fa", index_path="/work/ref.ont.mmi",
            in_fq="/work/in.fq.gz", out_bam=out_bam, tmp_dir=tmp_path / "pb2",
            platform="ont", sample="S2", copy_comment=False, threads=16,
        )
    finally:
        lease2.release()
    assert "-y" not in captured["cmd"]


def test_align_long_reads_gpu_fallback_to_cpu(tmp_path, monkeypatch):
    fq = tmp_path / "ont.fq"
    fq.write_text("@r1\n" + "A" * 100 + "\n+\n" + "I" * 100 + "\n", encoding="utf-8")
    ref = _make_bwa_ref(tmp_path)
    out_bam = tmp_path / "aligned.bam"
    calls = {"gpu": 0, "cpu_mm2": 0}

    monkeypatch.setattr(parabricks, "try_acquire_gpu", lambda *a, **kw: parabricks.GpuLease("minimap2-ont", "S1", tmp_path))

    def fail_gpu(*a, **kw):
        calls["gpu"] += 1
        raise RuntimeError("simulated OOM")

    monkeypatch.setattr(parabricks, "run_minimap2", fail_gpu)
    monkeypatch.setattr(longread, "ensure_minimap2_index", lambda r, platform="ont", threads=8: str(r))

    class FakeProc:
        def __init__(self, rc=0):
            self.stdout = io.StringIO("")
            self.stderr = io.StringIO("")
            self._rc = rc

        def poll(self):
            return self._rc

        def wait(self, timeout=None):
            return self._rc

    def fake_popen(cmd, **kw):
        if cmd[0] == "minimap2":
            calls["cpu_mm2"] += 1
        return FakeProc(0)

    monkeypatch.setattr(longread.subprocess, "Popen", fake_popen)
    monkeypatch.setattr(longread.subprocess, "run", lambda cmd, **kw: Path(out_bam).write_bytes(b"ok"))

    longread.align_long_reads(fq, ref, out_bam, platform="ont", threads=4, sample="S1", raw_bytes=5_000_000_000, work_dir=tmp_path)
    assert calls["gpu"] == 1
    assert calls["cpu_mm2"] == 1


def test_archive_sample_records_gpu_aligner_and_falls_back(tmp_path, monkeypatch):
    r1 = tmp_path / "r1.fastq.gz"
    r2 = tmp_path / "r2.fastq.gz"
    r1.write_bytes(b"r1")
    r2.write_bytes(b"r2")
    ref = _make_bwa_ref(tmp_path)
    arch_dir = tmp_path / "arch"
    work_dir = tmp_path / "work"
    scan_dir = tmp_path / "scan"
    scan_dir.mkdir(parents=True)

    class FakeBudget:
        memory_gb = 32.0

        def reserve(self, *a, **kw):
            class _Ctx:
                async def __aenter__(self):
                    return 6

                async def __aexit__(self, *exc):
                    return False

            return _Ctx()

        def track(self, *a, **kw):
            class _Ctx:
                async def __aenter__(self):
                    return None

                async def __aexit__(self, *exc):
                    return False

            return _Ctx()

    settings = types.SimpleNamespace(threads=16, trim=False)

    async def fake_run_chain(cmds, log_path, label):
        flat = " ".join(str(x) for c in cmds for x in c)
        if "pb_r1.fq.gz" in flat:
            (work_dir / "archive_tmp" / "S_GPU" / "pb_r1.fq.gz").write_bytes(b"fq1")
            (work_dir / "archive_tmp" / "S_GPU" / "pb_r2.fq.gz").write_bytes(b"fq2")
        if "wallaby.archive _filter" in flat:
            filt_cmd = next(c for c in cmds if "_filter" in c)
            st = Path(filt_cmd[filt_cmd.index("--stats") + 1])
            st.parent.mkdir(parents=True, exist_ok=True)
            st.write_text(json.dumps({"total_pairs": 10, "kept_pairs": 2, "kept_fraction": 0.2, "median_depth": 1.0}))
            tmp_d = work_dir / "archive_tmp" / "S_GPU"
            (tmp_d / "S_GPU.wra.cram").write_bytes(b"CRAM")
            (tmp_d / "S_GPU.wra.cram.crai").write_bytes(b"CRAI")
        return []

    async def always_ok(*a, **kw):
        return True

    monkeypatch.setattr(archive, "run_chain", fake_run_chain)
    monkeypatch.setattr(archive, "already_archived_async", always_ok)
    monkeypatch.setattr(archive, "_free_gb", lambda _p: 500.0)
    monkeypatch.setattr(archive, "samtools_supports_fused_cram_index", lambda: True)
    monkeypatch.setattr(parabricks, "try_acquire_gpu", lambda *a, **kw: parabricks.GpuLease("fq2bam", "S_GPU", work_dir))

    def fake_fq2bam(lease, *, out_bam, **kw):
        Path(out_bam).write_bytes(b"BAM")
        return Path(out_bam)

    monkeypatch.setattr(parabricks, "run_fq2bam", fake_fq2bam)

    summary = asyncio.run(archive.archive_sample(
        "S_GPU", (r1, r2), str(ref), str(ref), arch_dir, work_dir, scan_dir, None,
        FakeBudget(), settings, trim=False, check_existing=False, source_bytes=2_000_000_000,
    ))
    assert summary["aligner"] == "parabricks-fq2bam"
    sidecar = json.loads((arch_dir / "S_GPU.wra.json").read_text(encoding="utf-8"))
    assert sidecar["aligner"] == "parabricks-fq2bam"

    # Now fail GPU and verify clean fallback to CPU minimap2-sr
    def boom_fq2bam(*a, **kw):
        raise RuntimeError("GPU driver reset")

    monkeypatch.setattr(parabricks, "run_fq2bam", boom_fq2bam)
    summary_fb = asyncio.run(archive.archive_sample(
        "S_GPU", (r1, r2), str(ref), str(ref), arch_dir, work_dir, scan_dir, None,
        FakeBudget(), settings, trim=False, check_existing=False, source_bytes=2_000_000_000,
    ))
    assert summary_fb["aligner"] == "minimap2-sr"
