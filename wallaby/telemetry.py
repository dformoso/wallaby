"""Records how busy the machine is, once a second, while a run goes on.

Inside the container, psutil gives the CPU, memory and disk of the Linux machine that Docker Desktop runs, and NVML
the memory and power of the graphics card. NVML cannot give the card's load from inside WSL2, so that, and the
CPU and memory of Windows itself, come from tools\\host-sampler.ps1, which wallaby.ps1 runs beside the engine.
Windows' figures are the ones that say how busy the PC was, whatever else it was doing.
"""
import bisect
import json
import os
import threading
import time
from pathlib import Path

import psutil

try:
    import pynvml
except ImportError:
    pynvml = None

HOST_FIELDS = {"cpu": "host_cpu", "memory_gb": "host_memory_gb", "gpu": "gpu", "gpu_memory_gb": "gpu_memory_gb",
               "gpu_watts": "gpu_watts"}


def _read_cgroup_cpu_usec(root):
    try:
        for line in (Path(root) / "cpu.stat").read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[0] == "usage_usec" and parts[1].isdigit():
                return int(parts[1])
    except OSError:
        pass
    return None


def _read_cgroup_memory_gb(root):
    base = Path(root)
    try:
        stat = {}
        for line in (base / "memory.stat").read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[1].isdigit():
                stat[parts[0]] = int(parts[1])
        if "anon" in stat:
            return (stat["anon"] + stat.get("shmem", 0)) / 1e9
    except OSError:
        pass
    try:
        raw = (base / "memory.current").read_text(encoding="utf-8").strip()
        if raw.isdigit():
            return int(raw) / 1e9
    except OSError:
        pass
    return None


def _read_cgroup_io_bytes(root):
    rb = wb = 0
    found = False
    try:
        for line in (Path(root) / "io.stat").read_text(encoding="utf-8").splitlines():
            for tok in line.split()[1:]:
                if tok.startswith("rbytes=") and tok[7:].isdigit():
                    rb += int(tok[7:])
                    found = True
                elif tok.startswith("wbytes=") and tok[7:].isdigit():
                    wb += int(tok[7:])
                    found = True
    except OSError:
        return None
    return (rb, wb) if found else None


def _pid_alive(pid):
    if pid <= 0:
        return False
    if Path("/proc").is_dir():
        return Path(f"/proc/{pid}").exists()
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False


def _read_wallaby_gpu_stat(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        pid = int(data["pid"])
        if not _pid_alive(pid):
            return None
        return pid, float(data.get("busy_s", 0.0)), float(data.get("vram_gb", 0.0))
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _is_same_or_child(child, parent):
    try:
        return os.path.commonpath([parent, child]) == parent
    except ValueError:
        return False


def _measure_disk_used_gb(paths, include_shm_wallaby=False):
    """Allocated disk space in decimal GB across `paths` (and optional `/dev/shm/wallaby*`), deduplicating overlaps & hardlinks."""
    raw = []
    for each in paths or ():
        if not each:
            continue
        norm = os.path.abspath(os.fspath(each))
        if norm not in raw:
            raw.append(norm)
    if include_shm_wallaby:
        shm = Path("/dev/shm")
        if shm.is_dir():
            try:
                for entry in shm.iterdir():
                    if entry.name.startswith("wallaby"):
                        norm = os.path.abspath(os.fspath(entry))
                        if norm not in raw:
                            raw.append(norm)
            except OSError:
                pass
    roots = []
    for cand in sorted(raw, key=len):
        if not any(_is_same_or_child(cand, existing) for existing in roots):
            roots.append(cand)
    total_bytes = 0
    seen_inodes = set()

    def _add_stat(st):
        nonlocal total_bytes
        if st.st_nlink > 1:
            key = (st.st_dev, st.st_ino)
            if key in seen_inodes:
                return
            seen_inodes.add(key)
        blocks = getattr(st, "st_blocks", 0)
        total_bytes += (blocks * 512) if blocks > 0 else st.st_size

    stack = []
    for root in roots:
        try:
            st = os.lstat(root)
        except OSError:
            continue
        if os.path.isdir(root) and not os.path.islink(root):
            stack.append(root)
        elif not os.path.islink(root):
            _add_stat(st)
    while stack:
        cur = stack.pop()
        try:
            with os.scandir(cur) as it:
                for entry in it:
                    try:
                        if entry.is_symlink():
                            continue
                        if entry.is_dir(follow_symlinks=False):
                            stack.append(entry.path)
                        elif entry.is_file(follow_symlinks=False):
                            _add_stat(entry.stat(follow_symlinks=False))
                    except OSError:
                        pass
        except OSError:
            pass
    return round(total_bytes / 1e9, 1)


class Telemetry:
    def __init__(self, interval=1.0, *, cgroup_root="/sys/fs/cgroup", gpu_stat_path=None,
                 disk_paths=None, disk_interval=15.0, include_shm_wallaby=True):
        self.interval = interval
        self.samples = []
        self.gpu = self._open_gpu()
        self.host = []  # (epoch, readings) from the Windows sampler, in time order
        self._host_offset = 0  # bytes of the sampler's file already read
        self._host_columns = None
        self._stop = threading.Event()
        self._thread = None
        self.begun = self.begun_epoch = None
        self.cgroup_root = Path(cgroup_root) if cgroup_root else None
        self.gpu_stat_path = Path(gpu_stat_path or os.environ.get("WALLABY_GPU_STAT", "/tmp/wallaby_gpu.json"))
        self.disk_paths = tuple(Path(p) for p in disk_paths) if disk_paths else None
        self.disk_interval = float(disk_interval)
        self.include_shm_wallaby = bool(include_shm_wallaby)
        self._disk_cache = None
        self._cg_cpu_usec = None
        self._cg_io = None
        self._gpu_busy = None

    @staticmethod
    def _open_gpu():
        """The first graphics card as an NVML handle, or None when there is none to read."""
        if pynvml is None:
            return None
        try:
            pynvml.nvmlInit()
            return pynvml.nvmlDeviceGetHandleByIndex(0)
        except pynvml.NVMLError:
            return None

    def gpu_name(self):
        if not self.gpu:
            return None
        name = pynvml.nvmlDeviceGetName(self.gpu)
        return name.decode() if isinstance(name, bytes) else name

    @staticmethod
    def _net_rx_bytes():
        """Total bytes received on non-loopback interfaces inside the container."""
        try:
            nics = psutil.net_io_counters(pernic=True) or {}
        except OSError:
            return 0
        return sum(c.bytes_recv for name, c in nics.items() if not name.lower().startswith("lo"))

    def start(self):
        self.begun, self.begun_epoch = time.monotonic(), time.time()
        psutil.cpu_percent(percpu=True)  # the first call has nothing to compare with
        self._io = psutil.disk_io_counters()
        self._net_rx = self._net_rx_bytes()
        if self.cgroup_root is not None:
            self._cg_cpu_usec = _read_cgroup_cpu_usec(self.cgroup_root)
            self._cg_io = _read_cgroup_io_bytes(self.cgroup_root)
        self._thread = threading.Thread(target=self._loop, daemon=True)
        self._thread.start()

    def stop(self):
        self._stop.set()
        if self._thread:
            self._thread.join()

    def _loop(self):
        previous = time.monotonic()
        while not self._stop.wait(self.interval):
            now = time.monotonic()
            self.samples.append(self.sample(now - previous, now - self.begun))
            previous = now

    def sample(self, seconds, at):
        """One reading of Wallaby's own cgroup CPU/RAM/IO, download rate, and GpuGate GPU%/VRAM (falling back to psutil)."""
        cores = psutil.cpu_percent(percpu=True)
        cg_root = getattr(self, "cgroup_root", None)
        dt = max(1e-3, seconds)
        cpu_pct = round(sum(cores) / len(cores), 1)
        if cg_root is not None:
            cur_usec = _read_cgroup_cpu_usec(cg_root)
            if cur_usec is not None:
                prev_usec = getattr(self, "_cg_cpu_usec", None)
                if prev_usec is not None:
                    cpu_pct = round(min(100.0, max(0.0, (cur_usec - prev_usec) / (dt * 1e6 * max(1, len(cores))) * 100.0)), 1)
                self._cg_cpu_usec = cur_usec
        cg_mem = _read_cgroup_memory_gb(cg_root) if cg_root is not None else None
        if cg_mem is not None:
            mem_gb = round(cg_mem, 2)
        else:
            memory = psutil.virtual_memory()
            mem_gb = round((memory.total - memory.available) / 1e9, 2)
        cur_io = _read_cgroup_io_bytes(cg_root) if cg_root is not None else None
        if cur_io is not None:
            prev_io = getattr(self, "_cg_io", None)
            if prev_io is not None:
                read_mb_s = round(max(0, cur_io[0] - prev_io[0]) / 1e6 / dt, 1)
                write_mb_s = round(max(0, cur_io[1] - prev_io[1]) / 1e6 / dt, 1)
            else:
                read_mb_s = write_mb_s = 0.0
            self._cg_io = cur_io
        else:
            io = psutil.disk_io_counters()
            read_mb_s = round((io.read_bytes - self._io.read_bytes) / 1e6 / dt, 1)
            write_mb_s = round((io.write_bytes - self._io.write_bytes) / 1e6 / dt, 1)
            self._io = io
        rx = self._net_rx_bytes()
        prev_rx = getattr(self, "_net_rx", None)
        down_mbps = round(max(0, rx - prev_rx) * 8 / 1e6 / dt, 2) if prev_rx is not None else 0.0
        self._net_rx = rx
        reading = {
            "t": round(at, 1),
            "cpu": cpu_pct,
            "cores": [round(each) for each in cores],
            "memory_gb": mem_gb,
            "read_mb_s": read_mb_s,
            "write_mb_s": write_mb_s,
            "down_mbps": down_mbps,
        }
        disk_paths = getattr(self, "disk_paths", None)
        if disk_paths:
            now_mono = time.monotonic()
            cache = getattr(self, "_disk_cache", None)
            if cache is None or (now_mono - cache[0]) >= getattr(self, "disk_interval", 15.0):
                gb = _measure_disk_used_gb(disk_paths, include_shm_wallaby=getattr(self, "include_shm_wallaby", True))
                self._disk_cache = (now_mono, gb)
            reading["disk_used_gb"] = self._disk_cache[1]
        gpu_stat = getattr(self, "gpu_stat_path", None)
        gstat = _read_wallaby_gpu_stat(gpu_stat) if gpu_stat is not None else None
        if gstat is not None:
            pid, busy_s, vram_gb = gstat
            prev = getattr(self, "_gpu_busy", None)
            delta_busy = max(0.0, busy_s - prev[1]) if (prev and prev[0] == pid) else 0.0
            self._gpu_busy = (pid, busy_s)
            reading["gpu"] = round(min(100.0, delta_busy / dt * 100.0), 1)
            reading["gpu_memory_gb"] = round(vram_gb, 2)
        elif self.gpu:
            self._gpu_busy = None
            reading["gpu"] = 0.0
            reading["gpu_memory_gb"] = 0.0
        return reading

    def attach_host(self, path):
        """Reads the new lines of the Windows sampler's CSV. Returns whether there are readings from this run.

        Each figure is read on its own, so that a graphics card that cannot be read loses only its own columns, and
        only whole lines are used: the sampler may be in the middle of writing the last one.
        """
        path = Path(path)
        if self.begun_epoch is None or not path.exists():
            return False
        if path.stat().st_size < self._host_offset:  # the sampler started over
            self._host_offset, self._host_columns = 0, None
        with open(path, "rb") as file:
            file.seek(self._host_offset)
            chunk = file.read()
        whole = chunk.rfind(b"\n") + 1
        self._host_offset += whole
        for line in chunk[:whole].decode("utf-8-sig", errors="replace").splitlines():
            fields = [each.strip() for each in line.split(",")]
            if self._host_columns is None:
                self._host_columns = fields
                continue
            row = dict(zip(self._host_columns, fields))
            try:
                epoch = float(row["epoch"])
            except (KeyError, ValueError):
                continue
            readings = {}
            for key, name in HOST_FIELDS.items():
                try:
                    readings[name] = float(row[key])
                except (KeyError, ValueError):  # empty, or [N/A]
                    pass
            if readings and epoch >= self.begun_epoch - 2:
                self.host.append((epoch, readings))
        return bool(self.host)

    def merged(self, samples=None):
        """The readings with the Windows ones added, each taken from the nearest second."""
        samples = self.samples if samples is None else samples
        if not self.host:
            return [dict(each) for each in samples]
        epochs = [epoch for epoch, _ in self.host]
        merged = []
        for each in samples:
            at = self.begun_epoch + each["t"]
            place = bisect.bisect_left(epochs, at)
            near = min((self.host[index] for index in (place - 1, place) if 0 <= index < len(epochs)),
                       key=lambda found: abs(found[0] - at))
            merged.append({**(near[1] if abs(near[0] - at) <= 2 else {}), **each})
        return merged

    def summary(self, start=0.0, end=None):
        """Averages over the part of the run between `start` and `end` seconds, when the work was going on."""
        window = [each for each in self.merged() if each["t"] >= start and (end is None or each["t"] <= end)]
        if not window:
            return {}
        cpu = sorted(each["cpu"] for each in window)
        p = 0.95 * (len(cpu) - 1)
        lo, hi = int(p), min(len(cpu) - 1, int(p) + 1)
        result = {
            "seconds": round(window[-1]["t"] - window[0]["t"], 1),
            "cpu_mean": round(sum(cpu) / len(cpu), 1),
            "cpu_p95": round(cpu[lo] + (cpu[hi] - cpu[lo]) * (p - lo), 1),
            "cpu_over_90_share": round(sum(each > 90 for each in cpu) / len(cpu), 2),
            "memory_mean_gb": round(sum(each["memory_gb"] for each in window) / len(window), 2),
            "memory_peak_gb": max(each["memory_gb"] for each in window),
            "read_mb_peak": max(each["read_mb_s"] for each in window),
            "write_mb_peak": max(each["write_mb_s"] for each in window),
        }
        downs = [each["down_mbps"] for each in window if "down_mbps" in each]
        if downs:
            result["down_mbps_mean"] = round(sum(downs) / len(downs), 1)
            result["down_mbps_peak"] = round(max(downs), 1)
            result["down_mbps_now"] = round(downs[-1], 1)
        disks = [each["disk_used_gb"] for each in window if "disk_used_gb" in each]
        if disks:
            result["disk_used_mean_gb"] = round(sum(disks) / len(disks), 1)
            result["disk_used_peak_gb"] = round(max(disks), 1)
            result["disk_used_now_gb"] = round(disks[-1], 1)

        def win_mean(key):
            values = [each[key] for each in window if key in each]
            return round(sum(values) / len(values), 1) if values else None

        def win_peak(key):
            values = [each[key] for each in window if key in each]
            return max(values) if values else None

        gpu_found = {"gpu_mean": win_mean("gpu"), "gpu_peak": win_peak("gpu"), "gpu_memory_peak_gb": win_peak("gpu_memory_gb")}
        result.update({key: value for key, value in gpu_found.items() if value is not None})
        host = [each for each in window if any(key in each for key in ("host_cpu", "gpu"))]

        def mean_of(key):
            values = [each[key] for each in host if key in each]
            return round(sum(values) / len(values), 1) if values else None

        def peak_of(key):
            values = [each[key] for each in host if key in each]
            return max(values) if values else None

        if host:
            load = [each["host_cpu"] for each in host if "host_cpu" in each]
            found = {
                "host_cpu_mean": mean_of("host_cpu"),
                "host_cpu_over_90_share": round(sum(each > 90 for each in load) / len(load), 2) if load else None,
                "host_memory_peak_gb": peak_of("host_memory_gb"),
                "gpu_watts_mean": mean_of("gpu_watts"),
            }
            result.update({key: value for key, value in found.items() if value is not None})
        return result

    def series(self, points=600):
        """The readings thinned to at most `points`, each the average of its neighbours, for drawing."""
        samples = self.merged()
        step = max(1, -(-len(samples) // points))
        thinned = []
        for at in range(0, len(samples), step):
            chunk = samples[at:at + step]
            keys = sorted({key for each in chunk for key in each if key not in ("cores", "t")})
            merged = {key: round(sum(each[key] for each in chunk if key in each) / sum(key in each for each in chunk), 1) for key in keys}
            merged["t"] = chunk[0]["t"]
            merged["cores"] = [round(sum(core) / len(chunk)) for core in zip(*(each["cores"] for each in chunk))]
            thinned.append(merged)
        return thinned
