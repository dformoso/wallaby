"""Load-aware CPU/GPU switcher and sibling-container runner for NVIDIA Clara Parabricks.

Runs isolated GPU worker containers (`nvcr.io/nvidia/clara/clara-parabricks:4.7.1-1`) via
the Docker Unix socket (`/var/run/docker.sock`) while keeping the main Wallaby engine image
lightweight. Benchmarks on an RTX 5080 (16 GB VRAM) vs a 28-thread CPU established:

  * Bulk/Clonal WGS (`fq2bam`, BWA-MEM): ~1.74x faster than CPU minimap2 / ~3.88x vs bwa mem
    at steady state (~15% avg CPU usage), so large runs offload to GPU when free.
  * ONT long reads (`minimap2 --chaining-on-gpu --gpusort --gpuwrite`): ~1.38x faster than CPU
    minimap2 at steady state, so large runs (>= 1.5 GB) offload to GPU when free.
  * HiFi long reads: ~1.7-1.9x faster on 28-thread CPU -> stays on CPU unless overflow is enabled.
  * `wallaby.gate` defaults to CPU (Numba is ~1.5x faster and leaves all 16 GB VRAM free).

Every GPU path is strictly best-effort and guarded by a non-blocking exclusive GPU lock; if the
socket, image, VRAM, disk, or container fails, callers immediately fall back to CPU.
"""
from __future__ import annotations

import collections
import http.client
import json
import os
import re
import shutil
import socket
import struct
import subprocess
import threading
import time
import urllib.parse
import uuid
from contextlib import suppress
from pathlib import Path
from typing import Any, Callable

try:
    import fcntl
except ImportError:  # pragma: no cover - Windows host unit tests
    fcntl = None

PARABRICKS_IMAGE = os.environ.get("WALLABY_PARABRICKS_IMAGE", "nvcr.io/nvidia/clara/clara-parabricks:4.7.1-1")
DOCKER_SOCK = Path(os.environ.get("WALLABY_DOCKER_SOCK", "/var/run/docker.sock"))
WORKER_LABEL_KEY = "wallaby.role"
WORKER_LABEL_VAL = "parabricks-worker"

WGS_MIN_GB = float(os.environ.get("WALLABY_PB_WGS_MIN_GB", "0.5"))
ONT_MIN_GB = float(os.environ.get("WALLABY_PB_ONT_MIN_GB", "1.5"))

FQ2BAM_MIN_FREE_MIB = 14000
MM2_ONT_MIN_FREE_MIB = 12000
MAX_GPU_UTIL_PCT = 55
MIN_WORK_FREE_GB = 40.0
MAX_STAGING_HEADROOM_GB = 160.0
WGS_MIN_MEM_GB = 22.0
ONT_MIN_MEM_GB = 24.0

_BWA_INDEX_EXTS = (".bwt", ".pac", ".ann", ".amb", ".sa")
_PROCESSED_READS_RE = re.compile(r"^\s*\d+\.\d+\s+(\d+)\s*$")
_SAFE_RG_RE = re.compile(r"[^A-Za-z0-9_-]+")

_GPU_LOCK = threading.Lock()
_CACHE_LOCK = threading.Lock()
_IMG_CACHE: dict[str, tuple[float, bool]] = {}
_IMG_CACHE_TTL_S = 60.0


def mode() -> str:
    """Returns normalized `WALLABY_PARABRICKS` mode: `'auto'`, `'on'`, or `'off'`."""
    raw = os.environ.get("WALLABY_PARABRICKS", "auto").strip().lower()
    if raw in ("0", "off", "false", "no"):
        return "off"
    if raw in ("1", "on", "true", "yes"):
        return "on"
    return "auto"


def _hifi_overflow_enabled() -> bool:
    return os.environ.get("WALLABY_PARABRICKS_HIFI_OVERFLOW", "0").strip().lower() in ("1", "on", "true", "yes")


def _sanitize_rg(value: str, fallback: str = "sample") -> str:
    cleaned = _SAFE_RG_RE.sub("_", str(value or "").strip()).strip("_")
    return cleaned[:48] if cleaned else fallback


def _bwa_index_exists(ref_fa: str | Path | None) -> bool:
    if not ref_fa:
        return False
    p = Path(ref_fa)
    if not p.exists():
        return False
    return all(Path(f"{p}{ext}").exists() for ext in _BWA_INDEX_EXTS)


class _UnixHTTPConnection(http.client.HTTPConnection):
    """Minimal stdlib HTTP/1.1 connection over a local Unix domain socket."""

    def __init__(self, sock_path: str | Path, timeout: float = 30.0):
        super().__init__("localhost", timeout=timeout)
        self._sock_path = str(sock_path)

    def connect(self) -> None:
        sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
        sock.settimeout(self.timeout)
        sock.connect(self._sock_path)
        self.sock = sock


def _demux_docker_stream(stream: Any, on_line: Callable[[str], None] | None = None, tail_size: int = 40) -> list[str]:
    """Reads Docker multiplexed stdout/stderr frames (`8-byte header + payload`) into line callbacks."""
    tail: collections.deque[str] = collections.deque(maxlen=max(1, int(tail_size)))
    pending = {1: "", 2: ""}

    def _emit_chunk(stype: int, raw: bytes) -> None:
        text = raw.decode("utf-8", errors="replace").replace("\r", "\n")
        buf = pending.get(stype, "") + text
        lines = buf.split("\n")
        pending[stype] = lines.pop()
        for ln in lines:
            s = ln.strip()
            if s:
                tail.append(s)
                if on_line is not None:
                    with suppress(Exception):
                        on_line(s)

    def _read_exact(n: int) -> bytes:
        chunks = []
        rem = n
        while rem > 0:
            part = stream.read(rem)
            if not part:
                break
            chunks.append(part)
            rem -= len(part)
        return b"".join(chunks)

    while True:
        hdr = _read_exact(8)
        if not hdr:
            break
        if len(hdr) < 8:
            _emit_chunk(1, hdr)
            break
        stype, b1, b2, b3, length = struct.unpack(">BBBBI", hdr)
        if stype in (0, 1, 2) and b1 == 0 and b2 == 0 and b3 == 0:
            payload = _read_exact(length) if length > 0 else b""
            if payload:
                _emit_chunk(1 if stype == 0 else stype, payload)
        else:
            # Non-multiplexed plain stream fallback
            _emit_chunk(1, hdr)
            rest = stream.read()
            if rest:
                _emit_chunk(1, rest)
            break

    for stype in (1, 2):
        rem_txt = pending[stype].strip()
        if rem_txt:
            tail.append(rem_txt)
            if on_line is not None:
                with suppress(Exception):
                    on_line(rem_txt)
    return list(tail)


class _DockerUnixClient:
    """Minimal Docker Engine API client over `/var/run/docker.sock` (stdlib only)."""

    def __init__(self, sock_path: Path | None = None, timeout: float = 30.0):
        self.sock_path = Path(sock_path) if sock_path is not None else DOCKER_SOCK
        self.timeout = float(timeout)

    def request_json(self, method: str, path: str, body: dict[str, Any] | None = None, timeout: float | None = None) -> tuple[int, Any]:
        conn = _UnixHTTPConnection(self.sock_path, timeout=timeout or self.timeout)
        headers = {"Accept": "application/json"}
        payload = None
        if body is not None:
            payload = json.dumps(body).encode("utf-8")
            headers["Content-Type"] = "application/json"
            headers["Content-Length"] = str(len(payload))
        try:
            conn.request(method, path, body=payload, headers=headers)
            resp = conn.getresponse()
            raw = resp.read()
            status = resp.status
        finally:
            with suppress(Exception):
                conn.close()
        if not raw:
            return status, None
        try:
            return status, json.loads(raw.decode("utf-8", errors="replace"))
        except ValueError:
            return status, raw.decode("utf-8", errors="replace")

    def image_exists(self, image: str) -> bool:
        now = time.monotonic()
        with _CACHE_LOCK:
            cached = _IMG_CACHE.get(image)
            if cached is not None and (now - cached[0]) < _IMG_CACHE_TTL_S:
                return cached[1]
        q = urllib.parse.quote(image, safe="")
        try:
            status, _ = self.request_json("GET", f"/images/{q}/json", timeout=5.0)
            ok = status == 200
        except OSError:
            ok = False
        with _CACHE_LOCK:
            _IMG_CACHE[image] = (now, ok)
        return ok

    def resolve_work_bind(self, work_dir: str = "/work") -> str:
        override = os.environ.get("WALLABY_WORK_VOLUME", "").strip()
        if override:
            return override if ":" in override else f"{override}:{work_dir}"
        target = str(work_dir).rstrip("/") or "/work"
        cid = socket.gethostname()
        try:
            status, info = self.request_json("GET", f"/containers/{urllib.parse.quote(cid, safe='')}/json", timeout=5.0)
            if status == 200 and isinstance(info, dict):
                mounts = info.get("Mounts") or []
                best = None
                best_len = -1
                for m in mounts:
                    dst = str(m.get("Destination") or "").rstrip("/")
                    if not dst:
                        continue
                    if dst == target or target.startswith(dst + "/"):
                        if len(dst) > best_len:
                            best = m
                            best_len = len(dst)
                if best is not None:
                    dst = str(best.get("Destination") or target).rstrip("/")
                    if best.get("Type") == "volume" and best.get("Name"):
                        return f"{best['Name']}:{dst}"
                    if best.get("Source"):
                        return f"{best['Source']}:{dst}"
        except OSError:
            pass
        return f"wallaby_scratch:{target}"

    def prune_orphan_workers(self) -> int:
        flt = urllib.parse.quote(json.dumps({"label": [f"{WORKER_LABEL_KEY}={WORKER_LABEL_VAL}"]}))
        removed = 0
        try:
            status, items = self.request_json("GET", f"/containers/json?all=1&filters={flt}", timeout=10.0)
            if status != 200 or not isinstance(items, list):
                return 0
            for c in items:
                cid = c.get("Id")
                if not cid:
                    continue
                d_status, _ = self.request_json("DELETE", f"/containers/{cid}?force=1", timeout=15.0)
                if d_status in (200, 204):
                    removed += 1
        except OSError:
            return removed
        return removed

    def build_create_payload(
        self,
        cmd: list[str],
        *,
        work_bind: str,
        mem_gb: float = 24.0,
        cpus: int = 16,
        shm_gb: float = 8.0,
        sample: str = "",
        image: str | None = None,
    ) -> dict[str, Any]:
        return {
            "Image": image or PARABRICKS_IMAGE,
            "Cmd": list(cmd),
            "Tty": False,
            "AttachStdout": True,
            "AttachStderr": True,
            "Labels": {
                WORKER_LABEL_KEY: WORKER_LABEL_VAL,
                "wallaby.sample": str(sample or ""),
            },
            "HostConfig": {
                "Binds": [work_bind],
                "Memory": int(max(1.0, float(mem_gb)) * (1024 ** 3)),
                "NanoCpus": int(max(1, int(cpus)) * 1_000_000_000),
                "ShmSize": int(max(1.0, float(shm_gb)) * (1024 ** 3)),
                "AutoRemove": True,
                "DeviceRequests": [
                    {
                        "Driver": "nvidia",
                        "Count": -1,
                        "Capabilities": [["gpu"]],
                    }
                ],
            },
        }

    def run_container(
        self,
        name: str,
        cmd: list[str],
        *,
        work_bind: str,
        mem_gb: float = 24.0,
        cpus: int = 16,
        shm_gb: float = 8.0,
        sample: str = "",
        on_line: Callable[[str], None] | None = None,
        cancelled: threading.Event | None = None,
    ) -> tuple[int, list[str]]:
        if cancelled is not None and cancelled.is_set():
            raise InterruptedError("Parabricks worker cancelled before start")
        payload = self.build_create_payload(
            cmd, work_bind=work_bind, mem_gb=mem_gb, cpus=cpus, shm_gb=shm_gb, sample=sample,
        )
        qname = urllib.parse.quote(name, safe="")
        status, body = self.request_json("POST", f"/containers/create?name={qname}", body=payload, timeout=30.0)
        if status not in (200, 201) or not isinstance(body, dict) or not body.get("Id"):
            raise RuntimeError(f"Docker create failed for {name} (HTTP {status}): {body}")
        cid = str(body["Id"])
        tail: list[str] = []
        log_conn = None
        wait_res: dict[str, Any] = {"done": False, "status": -1, "err": None}

        def _cleanup_container() -> None:
            with suppress(Exception):
                self.request_json("POST", f"/containers/{cid}/kill", timeout=10.0)
            with suppress(Exception):
                self.request_json("DELETE", f"/containers/{cid}?force=1", timeout=15.0)

        try:
            st_start, b_start = self.request_json("POST", f"/containers/{cid}/start", timeout=30.0)
            if st_start not in (200, 204, 304):
                raise RuntimeError(f"Docker start failed for {name} (HTTP {st_start}): {b_start}")

            def _stream_logs() -> None:
                nonlocal log_conn, tail
                try:
                    conn = _UnixHTTPConnection(self.sock_path, timeout=None)
                    log_conn = conn
                    conn.request("GET", f"/containers/{cid}/logs?follow=1&stdout=1&stderr=1")
                    resp = conn.getresponse()
                    if resp.status == 200:
                        tail = _demux_docker_stream(resp, on_line=on_line)
                except Exception:
                    pass
                finally:
                    if log_conn is not None:
                        with suppress(Exception):
                            log_conn.close()

            def _wait_container() -> None:
                try:
                    w_status, w_body = self.request_json("POST", f"/containers/{cid}/wait", timeout=86400.0)
                    if w_status == 200 and isinstance(w_body, dict):
                        wait_res["status"] = int(w_body.get("StatusCode", -1))
                    else:
                        wait_res["err"] = RuntimeError(f"Docker wait failed (HTTP {w_status}): {w_body}")
                except Exception as exc:
                    wait_res["err"] = exc
                finally:
                    wait_res["done"] = True

            t_log = threading.Thread(target=_stream_logs, daemon=True)
            t_wait = threading.Thread(target=_wait_container, daemon=True)
            t_log.start()
            t_wait.start()

            while not wait_res["done"]:
                if cancelled is not None and cancelled.is_set():
                    _cleanup_container()
                    t_wait.join(timeout=10.0)
                    raise InterruptedError(f"Parabricks worker {name} cancelled")
                time.sleep(0.5)

            t_log.join(timeout=5.0)
            if wait_res["err"] is not None:
                raise wait_res["err"]
            return int(wait_res["status"]), list(tail)
        except BaseException:
            if not wait_res["done"]:
                _cleanup_container()
            raise
        finally:
            if log_conn is not None:
                with suppress(Exception):
                    log_conn.close()


def _resolve_work_bind(work_dir: str = "/work") -> str:
    return _DockerUnixClient().resolve_work_bind(work_dir=work_dir)


def prune_orphan_workers() -> int:
    """Force-removes any stale `parabricks-worker` sibling containers from previous runs."""
    if not DOCKER_SOCK.exists():
        return 0
    with suppress(Exception):
        return _DockerUnixClient().prune_orphan_workers()
    return 0


def gpu_snapshot() -> dict[str, int] | None:
    """Queries `nvidia-smi` for free/total VRAM (MiB) and GPU utilisation (%); returns None if unavailable."""
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=memory.free,memory.total,utilization.gpu", "--format=csv,noheader,nounits"],
            text=True, timeout=3.0, stderr=subprocess.DEVNULL,
        ).strip()
        if not out:
            return None
        first = out.splitlines()[0]
        parts = [x.strip() for x in first.split(",")]
        return {
            "free_mib": int(float(parts[0])),
            "total_mib": int(float(parts[1])),
            "util_pct": int(float(parts[2])),
        }
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None


def mem_available_gb() -> float | None:
    """Reads Linux `/proc/meminfo` `MemAvailable` in GiB (returns None off-Linux)."""
    p = Path("/proc/meminfo")
    if not p.exists():
        return None
    try:
        for line in p.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("MemAvailable:"):
                kb = float(line.split()[1])
                return round(kb / (1024.0 * 1024.0), 2)
    except (OSError, ValueError, IndexError):
        pass
    return None


def _work_free_gb(work_dir: str | Path) -> float:
    try:
        return shutil.disk_usage(str(work_dir)).free / (1024.0 ** 3)
    except OSError:
        return 0.0


def parabricks_available() -> bool:
    """True when Parabricks mode is enabled, Docker socket + image are present, and an NVIDIA GPU responds."""
    if mode() == "off":
        return False
    if not DOCKER_SOCK.exists():
        return False
    if not _DockerUnixClient().image_exists(PARABRICKS_IMAGE):
        return False
    return gpu_snapshot() is not None


def choose_processor(
    task: str,
    *,
    raw_gb: float,
    work_free_gb: float,
    gpu_locked: bool,
    gpu_info: dict[str, int] | None,
    mem_avail_gb: float | None = None,
    cpu_busy_frac: float | None = None,
    free_threads: int | None = None,
) -> tuple[bool, str]:
    """Pure load-aware decision helper returning `(use_gpu, reason)`."""
    cur_mode = mode()
    if cur_mode == "off":
        return False, "disabled"
    if gpu_locked:
        return False, "gpu_busy_lock"
    if gpu_info is None:
        return False, "no_gpu"
    if int(gpu_info.get("util_pct", 100)) >= MAX_GPU_UTIL_PCT:
        return False, "gpu_util_high"

    need_disk = min(MAX_STAGING_HEADROOM_GB, max(MIN_WORK_FREE_GB, float(raw_gb or 0.0) * 2.5))
    if float(work_free_gb or 0.0) < need_disk:
        return False, "low_work_disk"

    free_mib = int(gpu_info.get("free_mib", 0))
    raw = float(raw_gb or 0.0)

    if task == "fq2bam":
        if cur_mode != "on" and raw < WGS_MIN_GB:
            return False, "too_small_for_gpu"
        if free_mib < FQ2BAM_MIN_FREE_MIB:
            return False, "low_vram"
        if mem_avail_gb is not None and float(mem_avail_gb) < WGS_MIN_MEM_GB:
            return False, "low_ram"
        return True, "gpu_fq2bam"

    if task == "minimap2-ont":
        if cur_mode != "on" and raw < ONT_MIN_GB:
            return False, "too_small_for_gpu"
        if free_mib < MM2_ONT_MIN_FREE_MIB:
            return False, "low_vram"
        if mem_avail_gb is not None and float(mem_avail_gb) < ONT_MIN_MEM_GB:
            return False, "low_ram"
        return True, "gpu_minimap2_ont"

    if task == "minimap2-hifi":
        if _hifi_overflow_enabled() and cpu_busy_frac is not None and cpu_busy_frac >= 0.85 and free_threads is not None and free_threads < 8:
            if free_mib >= MM2_ONT_MIN_FREE_MIB and (mem_avail_gb is None or float(mem_avail_gb) >= ONT_MIN_MEM_GB):
                return True, "gpu_minimap2_hifi_overflow"
        return False, "hifi_faster_on_cpu"

    return False, "unsupported_task"


class GpuLease:
    """Exclusive non-blocking lease guarding the single RTX GPU across threads and processes."""

    def __init__(self, task: str, sample: str, work_dir: Path, lock_fh: Any = None, reason: str = ""):
        self.task = task
        self.sample = sample
        self.work_dir = Path(work_dir)
        self.reason = reason
        self._lock_fh = lock_fh
        self._released = False

    def release(self) -> None:
        if self._released:
            return
        self._released = True
        if self._lock_fh is not None:
            with suppress(Exception):
                if fcntl is not None:
                    fcntl.flock(self._lock_fh.fileno(), fcntl.LOCK_UN)
            with suppress(Exception):
                self._lock_fh.close()
            self._lock_fh = None
        with suppress(RuntimeError):
            _GPU_LOCK.release()

    def __enter__(self) -> "GpuLease":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.release()


def try_acquire_gpu(
    task: str,
    *,
    sample: str,
    work_dir: str | Path,
    raw_bytes: int = 0,
    ref_fa: str | Path | None = None,
    index_path: str | Path | None = None,
    cpu_busy_frac: float | None = None,
    free_threads: int | None = None,
) -> GpuLease | None:
    """Attempts to acquire an exclusive non-blocking GPU lease for `task`; returns None to stay on CPU."""
    if not parabricks_available():
        return None
    if task == "fq2bam" and not _bwa_index_exists(ref_fa):
        return None
    if not _GPU_LOCK.acquire(blocking=False):
        return None
    lock_fh = None
    wdir = Path(work_dir)
    try:
        if fcntl is not None:
            try:
                wdir.mkdir(parents=True, exist_ok=True)
                lock_fh = open(wdir / ".parabricks_gpu.lock", "a+", encoding="utf-8")
                fcntl.flock(lock_fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                if lock_fh is not None:
                    with suppress(Exception):
                        lock_fh.close()
                    lock_fh = None
                _GPU_LOCK.release()
                return None
        gpu_info = gpu_snapshot()
        raw_gb = float(raw_bytes or 0) / 1e9
        free_gb = _work_free_gb(wdir)
        mem_gb = mem_available_gb()
        use_gpu, reason = choose_processor(
            task,
            raw_gb=raw_gb,
            work_free_gb=free_gb,
            gpu_locked=False,
            gpu_info=gpu_info,
            mem_avail_gb=mem_gb,
            cpu_busy_frac=cpu_busy_frac,
            free_threads=free_threads,
        )
        if not use_gpu:
            if lock_fh is not None:
                with suppress(Exception):
                    if fcntl is not None:
                        fcntl.flock(lock_fh.fileno(), fcntl.LOCK_UN)
                with suppress(Exception):
                    lock_fh.close()
            _GPU_LOCK.release()
            return None
        return GpuLease(task, sample, wdir, lock_fh=lock_fh, reason=reason)
    except Exception:
        if lock_fh is not None:
            with suppress(Exception):
                if fcntl is not None:
                    fcntl.flock(lock_fh.fileno(), fcntl.LOCK_UN)
            with suppress(Exception):
                lock_fh.close()
        with suppress(RuntimeError):
            _GPU_LOCK.release()
        return None


def parse_processed_reads(line: str) -> int | None:
    """Extracts cumulative processed read count from a Parabricks progress table line."""
    m = _PROCESSED_READS_RE.match(line or "")
    return int(m.group(1)) if m else None


def run_fq2bam(
    lease: GpuLease,
    *,
    ref_fa: str | Path,
    r1_fq: str | Path,
    r2_fq: str | Path,
    out_bam: str | Path,
    tmp_dir: str | Path,
    sample: str = "",
    threads: int = 16,
    mem_gb: float = 22.0,
    total_reads: int = 0,
    on_progress: Callable[[float | None, str], None] | None = None,
    cancelled: threading.Event | None = None,
) -> Path:
    """Runs `pbrun fq2bam` (BWA-MEM, no MarkDuplicates/BQSR) inside a sibling GPU container."""
    del lease  # held by caller
    out_p = Path(out_bam)
    tmp_p = Path(tmp_dir)
    tmp_p.mkdir(parents=True, exist_ok=True)
    safe = _sanitize_rg(sample or out_p.stem)
    cname = f"wallaby-pb-fq2bam-{safe[:24]}-{uuid.uuid4().hex[:8]}"
    cmd = [
        "pbrun", "fq2bam",
        "--ref", str(ref_fa),
        "--in-fq", str(r1_fq), str(r2_fq),
        "--out-bam", str(out_p),
        "--no-markdups",
        "--no-warnings",
        "--bwa-options=-Y",
        "--bwa-nstreams", "auto",
        "--low-memory",
        "--memory-limit", "16",
        "--num-cpu-threads-per-stage", str(max(2, min(16, int(threads)))),
        "--read-group-id-prefix", safe,
        "--read-group-sm", safe,
        "--read-group-lb", "lib1",
        "--read-group-pl", "illumina",
        "--tmp-dir", str(tmp_p),
    ]

    def _on_line(line: str) -> None:
        if on_progress is None:
            return
        n = parse_processed_reads(line)
        if n is not None:
            pct = min(99.0, 100.0 * n / total_reads) if total_reads > 0 else None
            on_progress(pct, f"GPU fq2bam ({n:,} reads)")

    client = _DockerUnixClient()
    work_bind = client.resolve_work_bind("/work")
    rc, tail = client.run_container(
        cname, cmd, work_bind=work_bind, mem_gb=mem_gb, cpus=max(4, min(16, int(threads))),
        shm_gb=8.0, sample=sample, on_line=_on_line, cancelled=cancelled,
    )
    if rc != 0:
        raise RuntimeError(f"pbrun fq2bam failed (rc={rc}): {' | '.join(tail[-5:])}")
    if not out_p.exists() or out_p.stat().st_size <= 0:
        raise RuntimeError(f"pbrun fq2bam produced empty/missing BAM: {out_p}")
    return out_p


def run_minimap2(
    lease: GpuLease,
    *,
    ref_fa: str | Path,
    index_path: str | Path,
    in_fq: str | Path,
    out_bam: str | Path,
    tmp_dir: str | Path,
    platform: str = "ont",
    sample: str = "sample",
    copy_comment: bool = False,
    threads: int = 16,
    mem_gb: float = 24.0,
    total_reads: int = 0,
    on_progress: Callable[[float | None, str], None] | None = None,
    cancelled: threading.Event | None = None,
) -> Path:
    """Runs `pbrun minimap2` with GPU chaining/sort/write and explicit RG flags (safe with MM/ML tabs)."""
    del lease  # held by caller
    out_p = Path(out_bam)
    tmp_p = Path(tmp_dir)
    tmp_p.mkdir(parents=True, exist_ok=True)
    is_hifi = str(platform or "").strip().lower() == "hifi"
    preset = "map-hifi" if is_hifi else "map-ont"
    rg_pl = "pacbio" if is_hifi else "ont"
    safe = _sanitize_rg(sample or out_p.stem)
    cname = f"wallaby-pb-mm2-{safe[:24]}-{uuid.uuid4().hex[:8]}"
    cmd = [
        "pbrun", "minimap2",
        "--ref", str(ref_fa),
        "--index", str(index_path),
        "--in-fq", str(in_fq),
        "--out-bam", str(out_p),
        "--preset", preset,
        "--low-memory",
        "--chaining-on-gpu",
        "--gpusort",
        "--gpuwrite",
        "--max-queue-reads", "10000",
        "--chunk-size", "500",
        "--num-threads", str(max(4, min(28, int(threads)))),
        "--md",
        "--read-group-id-prefix", safe,
        "--read-group-sm", safe,
        "--read-group-lb", "lib1",
        "--read-group-pl", rg_pl,
    ]
    if copy_comment:
        cmd.append("-y")
    cmd.extend(["--tmp-dir", str(tmp_p)])

    def _on_line(line: str) -> None:
        if on_progress is None:
            return
        n = parse_processed_reads(line)
        if n is not None:
            pct = min(99.0, 100.0 * n / total_reads) if total_reads > 0 else None
            on_progress(pct, f"GPU minimap2 ({n:,} reads, {platform})")

    client = _DockerUnixClient()
    work_bind = client.resolve_work_bind("/work")
    rc, tail = client.run_container(
        cname, cmd, work_bind=work_bind, mem_gb=mem_gb, cpus=max(4, min(28, int(threads))),
        shm_gb=8.0, sample=sample, on_line=_on_line, cancelled=cancelled,
    )
    if rc != 0:
        raise RuntimeError(f"pbrun minimap2 failed (rc={rc}): {' | '.join(tail[-5:])}")
    if not out_p.exists() or out_p.stat().st_size <= 0:
        raise RuntimeError(f"pbrun minimap2 produced empty/missing BAM: {out_p}")
    return out_p
