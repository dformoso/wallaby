"""Optional RTX/CUDA GPU k-mer gate powered by CuPy (from tools/gate_bench.py).

Keeps the donor Bloom sieve and hash table resident in GPU VRAM and executes line-finding,
quick sieve checks, and exact k-mer lookups in parallel on the card while the CPU unpacks
the next chunk. Falls back cleanly (`gpu_usable() == False`) when CuPy or CUDA is unavailable.
"""
import atexit
import json
import os
import time
from pathlib import Path

import numpy as np

GPU_STAT_PATH = Path(os.environ.get("WALLABY_GPU_STAT", "/tmp/wallaby_gpu.json"))

KERNELS = r"""
typedef unsigned long long u64; typedef unsigned char u8;
#define MIX 0x9E3779B97F4A7C15ULL
__device__ __forceinline__ int me() { return blockIdx.x * blockDim.x + threadIdx.x; }

extern "C" __global__ void count_lines(const u8* text, long long size, int* counts) {
  long long at = me() * 4096LL, end = min(at + 4096, size); int n = 0;
  for (; at + 8 <= end; at += 8) {
    u64 w = *(const u64*)(text + at) ^ 0x0A0A0A0A0A0A0A0AULL;
    n += __popcll(~(((w & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL) | w | 0x7F7F7F7F7F7F7F7FULL));
  }
  for (; at < end; at++) n += text[at] == 10;
  if (me() * 4096LL < size) counts[me()] = n;
}
extern "C" __global__ void list_lines(const u8* text, long long size, const int* ends, const int* counts, unsigned* line) {
  long long at = me() * 4096LL, end = min(at + 4096, size); if (at >= size) return;
  int n = ends[me()] - counts[me()];
  for (; at + 8 <= end; at += 8) {
    u64 w = *(const u64*)(text + at) ^ 0x0A0A0A0A0A0A0A0AULL;
    for (u64 found = ~(((w & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL) | w | 0x7F7F7F7F7F7F7F7FULL); found; found &= found - 1)
      line[n++] = at + ((__ffsll(found) - 1) >> 3);
  }
  for (; at < end; at++) if (text[at] == 10) line[n++] = at;
}
__device__ __forceinline__ bool may_share(const u8* text, unsigned at, unsigned end, int k, const u64* sieve, int place) {
  u64 w = 0; int left = k - 3, top = 2 * left - 2; bool found = false;
  for (unsigned i = at; i < end; i++) {
    w = (w >> 2) | ((u64)((text[i] >> 1) & 3) << top);
    if (--left == 0) {
      u64 m = w * MIX, b = sieve[m >> place];
      found |= (b >> ((m >> 18) & 63)) & (b >> ((m >> 24) & 63)) & (b >> ((m >> 30) & 63)) & 1;
      left = 4;
    }
  }
  return found;
}
extern "C" __global__ void gate(const u8* text, const unsigned* line, int reads, int k, const u64* sieve, int place, const u64* table, int shift, u8* hits) {
  int r = me(); if (r >= reads) return;
  unsigned at = line[4 * r] + 1, end = line[4 * r + 1]; int known = 0; u64 w = 0, last = (1ULL << (64 - shift)) - 1; bool hit = false;
  if (may_share(text, at, end, k, sieve, place)) for (unsigned i = at; i < end && !hit; i++) {
    u8 c = text[i] & 0xDF; if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { known = 0; continue; }
    w = (w >> 2) | ((u64)((c >> 1) & 3) << (2 * k - 2));
    if (++known >= k) for (u64 slot = w * MIX >> shift; table[slot] != ~0ULL && !hit; slot = (slot + 1) & last) hit = table[slot] == w;
  }
  hits[r] = hit;
}
"""


def gpu_usable():
    """True when CuPy is installed and a CUDA device is accessible."""
    try:
        import cupy
        return bool(cupy.cuda.runtime.getDeviceCount() > 0)
    except (ImportError, OSError, RuntimeError):
        return False


def _upload_chunked(cp, arr, chunk_elems=8_388_608):
    """Uploads a uint64 array to GPU VRAM in bounded host chunks (default 64 MiB) to avoid multi-GB pinned RAM retention."""
    src = np.asarray(arr, dtype=np.uint64)
    n = src.size
    dst = cp.empty(n, dtype=cp.uint64)
    step = max(1, int(chunk_elems))
    for i in range(0, n, step):
        part = np.ascontiguousarray(src[i:i + step], dtype=np.uint64)
        dst[i:i + part.size].set(part)
    pool = getattr(cp, "get_default_pinned_memory_pool", None)
    if callable(pool):
        pool().free_all_blocks()
    return dst


class GpuGate:
    """Resident GPU k-mer matcher sharing the exact Bloom sieve + hash table layout of wallaby.gate."""

    def __init__(self, sieve, table, k, vram_limit_gb=None):
        import cupy
        self.cp = cupy
        if vram_limit_gb is None:
            vram_limit_gb = max(3.0, min(11.0, (sieve.nbytes + table.nbytes) / 1e9 + 1.5))
        self.vram_limit_gb = float(vram_limit_gb)
        self.cp.get_default_memory_pool().set_limit(size=int(self.vram_limit_gb * 1e9))
        self.mod = cupy.RawModule(code=KERNELS)
        self.k_count = self.mod.get_function("count_lines")
        self.k_list = self.mod.get_function("list_lines")
        self.k_gate = self.mod.get_function("gate")
        self.k = int(k)
        self.d_sieve = _upload_chunked(cupy, sieve)
        self.d_table = _upload_chunked(cupy, table)
        self.place = 64 - int(np.log2(len(sieve)))
        self.shift = 64 - int(np.log2(len(table)))
        self._pid = os.getpid()
        self._gpu_busy_s = 0.0
        self._stat_ts = 0.0
        self._stat_path = Path(os.environ.get("WALLABY_GPU_STAT", str(GPU_STAT_PATH)))
        self._write_gpu_stat(force=True)
        atexit.register(self._clear_gpu_stat)

    def _write_gpu_stat(self, force=False):
        now = time.monotonic()
        if not force and (now - self._stat_ts) < 0.5:
            return
        self._stat_ts = now
        try:
            vram_gb = round(self.cp.get_default_memory_pool().total_bytes() / 1e9, 2)
            payload = {"pid": self._pid, "ts": time.time(), "vram_gb": vram_gb, "busy_s": round(self._gpu_busy_s, 4)}
            tmp = Path(f"{self._stat_path}.{self._pid}.tmp")
            tmp.write_text(json.dumps(payload), encoding="utf-8")
            os.replace(tmp, self._stat_path)
        except OSError:
            pass

    def _clear_gpu_stat(self):
        try:
            if self._stat_path.exists():
                data = json.loads(self._stat_path.read_text(encoding="utf-8"))
                if int(data.get("pid", -1)) == self._pid:
                    self._stat_path.unlink(missing_ok=True)
        except (OSError, ValueError, TypeError):
            pass

    def match_chunk(self, buf, expected_reads=None):
        """Given a raw FASTQ bytes/uint8 buffer of complete records, returns a uint8 hit array (1 per read)."""
        cp = self.cp
        arr = np.frombuffer(buf, dtype=np.uint8)
        size = arr.size
        if size == 0:
            return np.empty(0, dtype=np.uint8)
        t0 = time.monotonic()
        d_text = cp.asarray(arr)
        pieces = -(-size // 4096)
        grid_p = (-(-pieces // 128),), (128,)
        counts = cp.zeros(pieces, dtype=cp.int32)
        self.k_count(*grid_p, (d_text, cp.int64(size), counts))
        ends = cp.cumsum(counts, dtype=cp.int32)
        total_lines = int(ends[-1])
        reads = total_lines // 4
        if expected_reads is not None and (total_lines != 4 * expected_reads):
            raise ValueError(f"GPU line count mismatch: {total_lines} lines for {expected_reads} FASTQ records")
        if reads == 0:
            self._gpu_busy_s += max(0.0, time.monotonic() - t0)
            self._write_gpu_stat()
            return np.empty(0, dtype=np.uint8)
        d_lines = cp.empty(total_lines, dtype=cp.uint32)
        self.k_list(*grid_p, (d_text, cp.int64(size), ends, counts, d_lines))
        d_hits = cp.empty(reads, dtype=cp.uint8)
        grid_r = (-(-reads // 256),), (256,)
        self.k_gate(*grid_r, (d_text, d_lines, cp.int32(reads), cp.int32(self.k), self.d_sieve, cp.int32(self.place), self.d_table, cp.int32(self.shift), d_hits))
        out = cp.asnumpy(d_hits)
        self._gpu_busy_s += max(0.0, time.monotonic() - t0)
        self._write_gpu_stat()
        return out
