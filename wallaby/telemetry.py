"""Records how busy the machine is, once a second, while a run goes on.

Inside the container, psutil gives the CPU, memory and disk of the Linux machine that Docker Desktop runs, and NVML
the memory and power of the graphics card. NVML cannot give the card's load from inside WSL2, so that, and the
CPU and memory of Windows itself, come from tools\\host-sampler.ps1, which wallaby.ps1 runs beside the engine.
Windows' figures are the ones that say how busy the PC was, whatever else it was doing.
"""
import bisect
import csv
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


class Telemetry:
    def __init__(self, interval=1.0):
        self.interval = interval
        self.samples = []
        self.gpu = self._open_gpu()
        self.host = []  # (epoch, readings) from the Windows sampler, in time order
        self._host_offset = 0  # bytes of the sampler's file already read
        self._host_columns = None
        self._stop = threading.Event()
        self._thread = None
        self.begun = self.begun_epoch = None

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
        """One reading from inside the container: each core's load, memory, disk and the card's memory."""
        cores = psutil.cpu_percent(percpu=True)
        memory = psutil.virtual_memory()
        io = psutil.disk_io_counters()
        rx = self._net_rx_bytes()
        prev_rx = getattr(self, "_net_rx", None)
        down_mbps = round(max(0, rx - prev_rx) * 8 / 1e6 / max(1e-3, seconds), 2) if prev_rx is not None else 0.0
        self._net_rx = rx
        reading = {
            "t": round(at, 1),
            "cpu": round(sum(cores) / len(cores), 1),
            "cores": [round(each) for each in cores],
            "memory_gb": round((memory.total - memory.available) / 1e9, 2),
            "read_mb_s": round((io.read_bytes - self._io.read_bytes) / 1e6 / seconds, 1),
            "write_mb_s": round((io.write_bytes - self._io.write_bytes) / 1e6 / seconds, 1),
            "down_mbps": down_mbps,
        }
        self._io = io
        if self.gpu:
            try:
                reading["gpu_memory_gb"] = round(pynvml.nvmlDeviceGetMemoryInfo(self.gpu).used / 1e9, 2)
                reading["gpu_watts"] = round(pynvml.nvmlDeviceGetPowerUsage(self.gpu) / 1000)
            except pynvml.NVMLError:
                pass  # some readings are not offered under WSL2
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
            merged.append({**each, **(near[1] if abs(near[0] - at) <= 2 else {})})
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
            "memory_peak_gb": max(each["memory_gb"] for each in window),
            "read_mb_peak": max(each["read_mb_s"] for each in window),
            "write_mb_peak": max(each["write_mb_s"] for each in window),
        }
        downs = [each["down_mbps"] for each in window if "down_mbps" in each]
        if downs:
            result["down_mbps_mean"] = round(sum(downs) / len(downs), 1)
            result["down_mbps_peak"] = round(max(downs), 1)
            result["down_mbps_now"] = round(downs[-1], 1)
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
                "gpu_mean": mean_of("gpu"), "gpu_peak": peak_of("gpu"),
                "gpu_memory_peak_gb": peak_of("gpu_memory_gb"), "gpu_watts_mean": mean_of("gpu_watts"),
            }
            result.update({key: value for key, value in found.items() if value is not None})
        elif any("gpu_memory_gb" in each for each in window):
            result["gpu_memory_peak_gb"] = max(each["gpu_memory_gb"] for each in window if "gpu_memory_gb" in each)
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
