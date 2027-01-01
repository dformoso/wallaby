"""Command line of wallaby."""
import argparse
import asyncio
import datetime as _dt
import json
import os
import platform
import shutil
import subprocess
import sys
import threading
import time
from contextlib import suppress
from dataclasses import replace
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import datasets, fetch, plan as planning, report, results as results_module
from .annotate import load_genes
from .evidence import Rules
from .loci import Calling
from .pipeline import Run, Settings, free_gb, gate_usable, make_pool
from .repeats import load_repeats
from .scheduler import Budget
from .stages import StageError
from .telemetry import Telemetry
from .versions import package_versions

HOST_FILE = Path("outputs/.host/host.csv")  # written by tools/host-sampler.ps1 while wallaby.ps1 runs the engine
SCAN_COST_GATE = 3  # CPU seconds a million pairs costs a scan that starts with the gate: 1.2 for the gate itself, 7 end to end on small samples
SCAN_COST_CLASSIC = 45  # and one that does not, measured 43 to 50
HISTORY_FILE = "telemetry_24h.jsonl"
HISTORY_WINDOW_S = 86400.0
HISTORY_BUCKET_S = 15.0
HISTORY_EXPORT_POINTS = 480
_HIST_SCALARS = ("cpu", "memory_gb", "read_mb_s", "write_mb_s", "down_mbps", "disk_used_gb",
                 "host_cpu", "host_memory_gb", "gpu", "gpu_memory_gb", "gpu_watts")


def _avg_telemetry_chunk(chunk, epoch_val):
    """Averages a non-empty list of merged telemetry dicts into one epoch-stamped record."""
    out = {"ep": round(float(epoch_val), 1)}
    for key in _HIST_SCALARS:
        vals = [each[key] for each in chunk if key in each and isinstance(each[key], (int, float))]
        if vals:
            out[key] = round(sum(vals) / len(vals), 1)
    core_rows = [each["cores"] for each in chunk if isinstance(each.get("cores"), list) and each["cores"]]
    if core_rows:
        n_cores = min(len(row) for row in core_rows)
        if n_cores > 0:
            out["cores"] = [round(sum(row[i] for row in core_rows) / len(core_rows)) for i in range(n_cores)]
    return out


def _thin_history(records, max_points=HISTORY_EXPORT_POINTS):
    """Time-bucketed thinning of epoch-stamped telemetry records to at most `max_points`, keeping the last 60s crisp."""
    if len(records) <= max_points:
        return [dict(r) for r in records]
    latest = records[-1]["ep"]
    tail_cut = latest - 60.0
    head = [r for r in records if r["ep"] < tail_cut]
    tail = [r for r in records if r["ep"] >= tail_cut]
    if len(tail) > max_points // 3:
        keep_tail = max(1, max_points // 4)
        step_t = max(1, -(-len(tail) // keep_tail))
        tail = [_avg_telemetry_chunk(tail[i:i + step_t], tail[min(len(tail) - 1, i + step_t - 1)]["ep"])
                for i in range(0, len(tail), step_t)]
    budget = max(1, max_points - len(tail))
    if not head or len(head) <= budget:
        return [*head, *tail]
    t0, t1 = head[0]["ep"], head[-1]["ep"]
    span = max(1.0, t1 - t0)
    bin_s = span / budget
    buckets = []
    cur = []
    cur_bin = 0
    for r in head:
        b = int((r["ep"] - t0) / bin_s)
        if cur and b != cur_bin:
            buckets.append(_avg_telemetry_chunk(cur, cur[-1]["ep"]))
            cur = []
        cur.append(r)
        cur_bin = b
    if cur:
        buckets.append(_avg_telemetry_chunk(cur, cur[-1]["ep"]))
    return [*buckets, *tail]


class TelemetryHistory:
    """Persists a rolling 24-hour telemetry log across container/batch restarts and backfills transient gaps from host.csv."""

    def __init__(self, out_dir, dataset_name="", window_s=HISTORY_WINDOW_S, bucket_s=HISTORY_BUCKET_S):
        self.out_dir = Path(out_dir)
        self.path = self.out_dir / HISTORY_FILE
        self.dataset_name = dataset_name
        self.window_s = float(window_s)
        self.bucket_s = float(bucket_s)
        self.records = []
        self._last_idx = 0
        self._last_prune = 0.0
        self._lock = threading.Lock()

    def load(self, now_epoch=None):
        now = time.time() if now_epoch is None else float(now_epoch)
        cutoff = now - self.window_s
        loaded = []
        if self.path.exists():
            try:
                for line in self.path.read_text(encoding="utf-8", errors="replace").splitlines():
                    if not line.strip():
                        continue
                    try:
                        rec = json.loads(line)
                    except ValueError:
                        continue
                    ep = rec.get("ep")
                    if isinstance(ep, (int, float)) and cutoff <= ep <= now + 10.0 and isinstance(rec.get("cpu"), (int, float)):
                        loaded.append(rec)
            except OSError:
                loaded = []
        if not loaded:
            loaded = self._bootstrap_from_results(now, cutoff)
        loaded.sort(key=lambda r: r["ep"])
        # Deduplicate near-identical timestamps
        deduped = []
        for rec in loaded:
            if not deduped or rec["ep"] > deduped[-1]["ep"] + 0.5:
                deduped.append(rec)
        with self._lock:
            self.records = deduped
            self._last_prune = now
        if deduped:
            self._rewrite_locked()
        return len(deduped)

    def _bootstrap_from_results(self, now, cutoff):
        res_path = self.out_dir / "results.json"
        if not res_path.exists():
            return []
        try:
            doc = json.loads(res_path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            return []
        if not isinstance(doc, dict):
            return []
        meta = doc.get("meta") or {}
        if self.dataset_name and meta.get("dataset") and meta.get("dataset") != self.dataset_name:
            return []
        run = doc.get("run") or {}
        if isinstance(run.get("history"), list) and run["history"]:
            return [r for r in run["history"] if isinstance(r, dict) and isinstance(r.get("ep"), (int, float)) and cutoff <= r["ep"] <= now + 10.0]
        tel = run.get("telemetry") or []
        if not tel:
            return []
        start_ep = run.get("started")
        if not isinstance(start_ep, (int, float)):
            gen = meta.get("generated")
            last_t = tel[-1].get("t") if isinstance(tel[-1], dict) else None
            if isinstance(gen, str) and isinstance(last_t, (int, float)):
                try:
                    start_ep = _dt.datetime.fromisoformat(gen).timestamp() - float(last_t)
                except ValueError:
                    start_ep = None
        if not isinstance(start_ep, (int, float)):
            return []
        seeded = []
        for each in tel:
            if not isinstance(each, dict) or not isinstance(each.get("t"), (int, float)) or not isinstance(each.get("cpu"), (int, float)):
                continue
            ep = round(float(start_ep) + float(each["t"]), 1)
            if cutoff <= ep <= now + 10.0:
                rec = {"ep": ep}
                for key in _HIST_SCALARS:
                    if key in each and isinstance(each[key], (int, float)):
                        rec[key] = each[key]
                if isinstance(each.get("cores"), list):
                    rec["cores"] = each["cores"]
                seeded.append(rec)
        return seeded

    def _rewrite_locked(self):
        try:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            tmp = self.path.with_name(self.path.name + ".tmp")
            lines = [json.dumps(r, separators=(",", ":")) for r in self.records]
            tmp.write_text(("\n".join(lines) + "\n") if lines else "", encoding="utf-8")
            results_module.replace_file(tmp, self.path)
        except OSError:
            pass

    def _append_lines(self, rows):
        if not rows:
            return
        try:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            with open(self.path, "a", encoding="utf-8") as fh:
                for r in rows:
                    fh.write(json.dumps(r, separators=(",", ":")) + "\n")
        except OSError:
            pass

    def _backfill_from_host(self, telemetry, prev_rec, gap_start, gap_end):
        """Synthesizes bucket_s records across a transient container stall using continuous host.csv readings."""
        host_rows = [(ep, vals) for ep, vals in list(getattr(telemetry, "host", ())) if gap_start + 1.0 < ep < gap_end - 1.0]
        if not host_rows:
            return []
        filled = []
        bucket_start = gap_start + self.bucket_s
        while bucket_start < gap_end - 1.0:
            bucket_end = min(gap_end - 1.0, bucket_start + self.bucket_s)
            slice_rows = [vals for ep, vals in host_rows if bucket_start - self.bucket_s <= ep <= bucket_end]
            if slice_rows:
                rec = {"ep": round(bucket_start, 1)}
                for key in ("host_cpu", "host_memory_gb", "gpu", "gpu_memory_gb", "gpu_watts"):
                    vals = [v[key] for v in slice_rows if key in v and isinstance(v[key], (int, float))]
                    if vals:
                        rec[key] = round(sum(vals) / len(vals), 1)
                if "host_cpu" in rec:
                    rec["cpu"] = rec["host_cpu"]
                elif prev_rec and "cpu" in prev_rec:
                    rec["cpu"] = prev_rec["cpu"]
                if prev_rec:
                    for carry in ("memory_gb", "down_mbps", "read_mb_s", "write_mb_s", "disk_used_gb"):
                        if carry in prev_rec:
                            rec[carry] = prev_rec[carry]
                    if isinstance(prev_rec.get("cores"), list) and prev_rec["cores"]:
                        if "cpu" in rec and prev_rec.get("cpu", 0) > 1:
                            scale = rec["cpu"] / prev_rec["cpu"]
                            rec["cores"] = [min(100, max(0, round(c * scale))) for c in prev_rec["cores"]]
                        else:
                            rec["cores"] = list(prev_rec["cores"])
                if "cpu" in rec:
                    filled.append(rec)
            bucket_start += self.bucket_s
        return filled

    def record(self, telemetry, force=False):
        """Flushes new Telemetry samples in time-bounded buckets to the rolling 24h store. Returns count added."""
        if telemetry.begun_epoch is None:
            return 0
        with self._lock:
            raw = list(telemetry.samples)
            if len(raw) <= self._last_idx:
                return 0
            pending = raw[self._last_idx:]
            span = (pending[-1]["t"] - pending[0]["t"]) if len(pending) >= 2 else 0.0
            if not force and span < self.bucket_s and len(pending) < int(self.bucket_s):
                return 0
            merged = telemetry.merged(pending)
            if not merged:
                return 0
            begun = float(telemetry.begun_epoch)
            # Split into wall-clock buckets of self.bucket_s so stalls never create oversized buckets
            groups = []
            cur = []
            bucket_t0 = merged[0]["t"]
            for sample in merged:
                if cur and (sample["t"] - bucket_t0) >= self.bucket_s:
                    groups.append(cur)
                    cur = []
                    bucket_t0 = sample["t"]
                cur.append(sample)
            if cur:
                if force or (cur[-1]["t"] - bucket_t0) >= self.bucket_s * 0.8 or len(cur) >= int(self.bucket_s):
                    groups.append(cur)
                    consumed = len(merged)
                else:
                    consumed = len(merged) - len(cur)
            else:
                consumed = len(merged)
            if not groups:
                return 0
            added = []
            prev_rec = self.records[-1] if self.records else None
            for grp in groups:
                ep = round(begun + grp[-1]["t"], 1)
                if prev_rec is not None and ep - prev_rec["ep"] > self.bucket_s * 1.6 and (ep - prev_rec["ep"]) <= 600.0:
                    for bf in self._backfill_from_host(telemetry, prev_rec, prev_rec["ep"], ep):
                        self.records.append(bf)
                        added.append(bf)
                        prev_rec = bf
                rec = _avg_telemetry_chunk(grp, ep)
                if prev_rec is None or rec["ep"] > prev_rec["ep"] + 0.5:
                    self.records.append(rec)
                    added.append(rec)
                    prev_rec = rec
            self._last_idx += consumed
            now_ep = prev_rec["ep"] if prev_rec else time.time()
            need_prune = (now_ep - self._last_prune) >= 1800.0
            if need_prune:
                cutoff = now_ep - self.window_s
                self.records = [r for r in self.records if r["ep"] >= cutoff]
                self._last_prune = now_ep
                self._rewrite_locked()
            elif added:
                self._append_lines(added)
            return len(added)

    def export(self, telemetry=None, max_points=HISTORY_EXPORT_POINTS):
        """Returns up to `max_points` epoch-stamped readings covering up to the last 24 hours."""
        with self._lock:
            combined = list(self.records)
        if telemetry is not None and telemetry.begun_epoch is not None:
            raw = list(telemetry.samples)
            if raw:
                tail = telemetry.merged(raw[-30:])
                begun = float(telemetry.begun_epoch)
                last_ep = combined[-1]["ep"] if combined else -1.0
                for each in tail:
                    ep = round(begun + each["t"], 1)
                    if ep > last_ep + 0.5:
                        rec = {"ep": ep}
                        for key in _HIST_SCALARS:
                            if key in each and isinstance(each[key], (int, float)):
                                rec[key] = each[key]
                        if isinstance(each.get("cores"), list):
                            rec["cores"] = each["cores"]
                        combined.append(rec)
                        last_ep = ep
        if not combined:
            return []
        latest = combined[-1]["ep"]
        cutoff = latest - self.window_s
        windowed = [r for r in combined if r["ep"] >= cutoff]
        return _thin_history(windowed, max_points=max_points)


def first_line(*command):
    """First line a command prints, for the version of a tool."""
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.TimeoutExpired):
        return "missing"
    lines = (done.stdout + done.stderr).strip().splitlines()
    return next((line.strip() for line in lines if any(char.isdigit() for char in line)), "unknown")


def tool_versions():
    """Versions of what a result is made with: those of the installed packages, or else what the programs say."""
    import numpy
    import polars
    import pysam
    found = package_versions()
    return {
        "fastp": found.get("fastp") or first_line("fastp", "--version").removeprefix("fastp "),
        "bwa-mem2": found.get("bwa-mem2") or first_line("bwa-mem2", "version"),
        "bwa": found.get("bwa") or first_line("bwa").removeprefix("Version: "),
        "samtools": found.get("samtools") or first_line("samtools", "--version").removeprefix("samtools "),
        "pysam": pysam.__version__, "polars": polars.__version__, "numpy": numpy.__version__,
        "numba": found.get("numba", ""), "python": platform.python_version(),
    }


def machine(telemetry, work=None):
    import psutil
    info = {"cpus": os.cpu_count(), "memory_gb": round(psutil.virtual_memory().total / 1e9, 1),
            "gpu": telemetry.gpu_name(), "system": platform.platform()}
    if work is not None:
        try:
            target = Path(work)
            while not target.exists() and target != target.parent:
                target = target.parent
            info["disk_gb"] = round(shutil.disk_usage(target).total / 1e9, 1)
        except OSError:
            pass
    return info


def default_memory():
    """Memory a run may use: nearly all that is free now."""
    import psutil
    memory = psutil.virtual_memory()
    return round(min(memory.total * 0.9, memory.available * 0.95) / 1e9, 1)


def memory_after_shm(work, memory_gb, recipient, in_flight):
    """Scratch files kept in memory (/dev/shm) use memory that the schedule would hand to jobs: a guess at them comes off."""
    if not str(Path(work).resolve()).startswith("/dev/shm"):
        return memory_gb
    rec_path = Path(recipient)
    if not rec_path.exists():
        return memory_gb
    from .pipeline import estimated_bases
    ballast = 3 * (in_flight or 3) + 2.7 * estimated_bases(rec_path) / 1e9  # reads in flight, and the genome with its index
    return round(max(memory_gb - ballast, memory_gb * 0.4), 1)


def serve(folder, port):
    """Serves the results folder in a background thread so that the page can read status.json while a run goes on."""
    class Quiet(SimpleHTTPRequestHandler):
        def log_message(self, *arguments):
            pass

        def end_headers(self):
            self.send_header("Cache-Control", "no-store")
            super().end_headers()

    server = ThreadingHTTPServer(("0.0.0.0", port), partial(Quiet, directory=str(folder)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server


class Publisher:
    """Writes the results, their tables and the page when samples finish, in a thread, so that the schedule never waits
    for it, and never two at a time. Asking while one is being written makes another follow it."""

    def __init__(self, snapshot, write, pause=2.0):
        self.snapshot, self.write, self.pause = snapshot, write, pause
        self.wanted = asyncio.Event()
        self.found = None
        self.task = asyncio.create_task(self.loop())

    def ask(self):
        self.wanted.set()

    async def once(self):
        try:
            findings = self.snapshot()  # quick, and made on the event loop so that nothing changes while it is made
            self.found = await asyncio.to_thread(self.write, findings)
        except Exception as error:  # a page that cannot be written must not lose the samples
            print(f"could not write the results: {error!r}", file=sys.stderr)

    async def loop(self):
        while True:
            await self.wanted.wait()
            self.wanted.clear()
            await self.once()
            await asyncio.sleep(self.pause)

    async def close(self):
        """Stops the loop, writes the results once more, and returns them (None if they could not be written)."""
        self.task.cancel()
        try:
            await self.task
        except asyncio.CancelledError:
            pass
        await self.once()
        return self.found


def _existing_done_count(out_dir, dataset_name):
    """Completed sample count already published in out_dir for dataset_name, or 0 if absent/mismatched."""
    res_path = Path(out_dir) / "results.json"
    page_path = Path(out_dir) / "index.html"
    if not (res_path.exists() and page_path.exists()):
        return 0
    try:
        doc = json.loads(res_path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return 0
    if not isinstance(doc, dict) or (doc.get("meta") or {}).get("dataset") != dataset_name:
        return 0
    return sum(1 for s in (doc.get("samples") or []) if isinstance(s, dict) and s.get("stage") == "done")


async def execute(dataset, settings, port=0, quiet=False):
    settings.out.mkdir(parents=True, exist_ok=True)
    disk_paths = [settings.work, *([settings.reads] if settings.reads else []), settings.out]
    telemetry = Telemetry(disk_paths=disk_paths)
    telemetry.start()
    history = TelemetryHistory(settings.out, dataset_name=dataset.name)
    await asyncio.to_thread(history.load, telemetry.begun_epoch)
    budget = Budget(settings.threads, settings.memory_gb)
    genes = await asyncio.to_thread(load_genes, dataset.recipient_annotation) if dataset.recipient_annotation else None
    repeats = (await asyncio.to_thread(load_repeats, dataset.recipient_repeats)
               if dataset.recipient_repeats and dataset.recipient_repeats.exists() else None)
    run = Run(dataset, settings, budget, None, genes, repeats=repeats)
    run.pool = make_pool(run.settings.threads, run.settings.samples_in_flight)
    versions, where = await asyncio.to_thread(tool_versions), machine(telemetry, work=settings.work)
    server = serve(settings.out, port) if port else None
    say = (lambda *words, **more: None) if quiet else print

    def write(findings):
        found = results_module.assemble(findings)
        run_blk = found.get("run")
        if isinstance(run_blk, dict):
            if telemetry.begun_epoch is not None:
                run_blk["started"] = round(telemetry.begun_epoch, 1)
            hist_pts = history.export(telemetry)
            if hist_pts:
                run_blk["history"] = hist_pts
        results_module.write(found, settings.out)
        report.write_page(found, settings.out / "index.html.tmp")
        results_module.replace_file(settings.out / "index.html.tmp", settings.out / "index.html")
        return found

    publisher = Publisher(lambda: run.findings(telemetry, versions, where), write)

    baseline_done = _existing_done_count(settings.out, dataset.name)
    started_mono = time.monotonic()
    last_publish = [started_mono]
    publish_every = 300.0
    closing = [False]
    fresh_done = [0]

    def can_publish():
        if baseline_done <= 0 or len(run.results) >= baseline_done or fresh_done[0] > 0:
            return True
        return (time.monotonic() - started_mono >= 60.0) and (
            len(run.results) > 0 or not any(s.get("stage") == "waiting" for s in run.status.values())
        )

    async def heartbeat():
        """Writes status.json each second: what each sample is doing and the latest machine readings."""
        complained = host_complained = False
        cached_history = history.export(telemetry)
        last_hist_export = 0.0
        while True:
            try:
                try:
                    await asyncio.to_thread(telemetry.attach_host, HOST_FILE)
                    host_complained = False
                except OSError as error:  # the Windows sampler may hold its file for a while: the status must be written all the same
                    if not host_complained:
                        print(f"could not read the Windows readings: {error!r}", file=sys.stderr)
                    host_complained = True
                added = await asyncio.to_thread(history.record, telemetry)
                now_mono = time.monotonic()
                if added or now_mono - last_hist_export >= 15.0:
                    cached_history = await asyncio.to_thread(history.export, telemetry)
                    last_hist_export = now_mono
                raw_samples = list(telemetry.samples)
                now_job = round(time.monotonic() - budget.begun, 1)
                live_jobs = [
                    {
                        "job": j.get("job", ""),
                        "sample": j.get("sample", ""),
                        "start": round(float(j.get("start") or 0.0), 1),
                        "end": round(float(j["end"]), 1) if j.get("end") is not None else now_job,
                        "threads": int(j.get("threads") or 0),
                        "live": j.get("end") is None,
                        **({"pct": j["pct"]} if j.get("pct") is not None else {}),
                    }
                    for j in budget.jobs[-150:]
                ]
                status = {"time": time.time(), "started": telemetry.begun_epoch, "dataset": dataset.name,
                          "threads": settings.threads, "busy": budget.busy_threads(), "samples": dict(run.status),
                          "jobs": live_jobs,
                          "telemetry": telemetry.merged(raw_samples[-1800:-30:15] + raw_samples[-30:])}
                if cached_history:
                    status["history"] = cached_history
                if dataset.cohort_target > 0:
                    status["cohort_target"] = dataset.cohort_target
                await asyncio.to_thread(results_module.write_json, settings.out / "status.json", status)
                if not closing[0] and can_publish() and time.monotonic() - last_publish[0] >= publish_every:
                    last_publish[0] = time.monotonic()
                    publisher.ask()
                complained = False
            except Exception as error:  # a reading that cannot be taken or written must not end the readings
                if not complained:
                    print(f"could not update status.json: {error!r}", file=sys.stderr)
                complained = True
            await asyncio.sleep(1)

    def changed(name, result):
        if name == "__init__":
            if can_publish():
                last_publish[0] = time.monotonic()
                publisher.ask()
            return
        if result is None:
            say(f"  {name}: FAILED {run.failures.get(name, '')[:140]}", flush=True)
        else:
            reused = bool(run.status.get(name, {}).get("reused"))
            if not reused:
                fresh_done[0] += 1
            say(f"  {name}: {len(result['loci'])} loci" + (" (from an earlier run)" if reused else ""),
                flush=True)
        if can_publish():
            last_publish[0] = time.monotonic()
            publisher.ask()

    beat = asyncio.create_task(heartbeat())
    run_settings = run.settings
    say(f"{dataset.name}: {len(dataset.samples)} samples, {run_settings.threads} threads, {run_settings.memory_gb} GB memory, "
        f"{run_settings.samples_in_flight} samples in flight, {run_settings.disk_gb:.0f} GB of disk for reads, "
        f"{run_settings.aligner}" + (f", live at http://localhost:{port}/" if port else ""), flush=True)
    try:
        seconds = await run.go(on_change=changed)
        closing[0] = True
        beat.cancel()
        await asyncio.gather(beat, return_exceptions=True)
        telemetry.stop()
        await asyncio.sleep(1.5)  # the Windows sampler writes once a second, so let its last reading land
        telemetry.attach_host(HOST_FILE)
        history.record(telemetry, force=True)
        found = await publisher.close()
    finally:
        if not beat.done():
            beat.cancel()
            with suppress(BaseException):
                await asyncio.gather(beat, return_exceptions=True)
        telemetry.stop()
        if server is not None:
            with suppress(Exception):
                server.shutdown()
                server.server_close()
        if run.pool is not None:
            run.pool.shutdown(wait=False, cancel_futures=True)
    if found is None:
        print("The results could not be written.", file=sys.stderr)
        return 1
    usage = found["run"]["usage"]
    say(f"done in {seconds:.1f} s; the engine's Linux machine was {usage.get('cpu_mean', 0)}% busy on average, "
        f"memory peak {usage.get('memory_peak_gb', 0)} GB")
    if "host_cpu_mean" in usage:
        say(f"Windows saw the CPU {usage['host_cpu_mean']}% busy, memory peak {usage.get('host_memory_peak_gb', 0)} GB"
            + (f", GPU {usage['gpu_mean']}% (peak {usage['gpu_peak']}%)" if "gpu_mean" in usage else ""))
    else:
        say("no Windows readings: start the engine with tools/keep-going.ps1 to record the graphics card's load")
    say(found["meta"]["headline"] + "\n" + found["meta"]["summary"])
    for warning in found["meta"]["warnings"]:
        say("note: " + warning)
    for name, message in run.failures.items():
        print(f"FAILED {name}: {message}", file=sys.stderr)
    return 1 if run.failures else 0


def at_least(minimum, kind=int):
    """An argparse type for a number of at least `minimum`."""
    def check(text):
        value = kind(text)
        if value < minimum:
            raise argparse.ArgumentTypeError(f"must be at least {minimum}, not {text}")
        return value
    return check


def load_dataset(arguments):
    dataset = datasets.load(arguments.dataset)
    if getattr(arguments, "samples", None):
        dataset = replace(dataset, samples=dataset.samples[:arguments.samples])
    if getattr(arguments, "circular", None) is not None:
        dataset = replace(dataset, donor_circular=arguments.circular)
    return dataset


def command_run(arguments):
    dataset = load_dataset(arguments)
    memory = memory_after_shm(arguments.work, arguments.memory_gb or default_memory(), dataset.recipient, arguments.in_flight)
    settings = Settings(
        threads=arguments.threads or os.cpu_count(), memory_gb=memory,
        work=Path(arguments.work), out=Path(arguments.out or f"outputs/{dataset.name}"), aligner=arguments.aligner,
        trim=not arguments.no_trim, scan_threads=arguments.scan_threads, samples_in_flight=arguments.in_flight,
        downloads=arguments.downloads, source=arguments.source, disk_gb=arguments.disk_gb, donor_seed=arguments.donor_seed,
        reads=Path(arguments.reads_dir) if arguments.reads_dir else None, convert=arguments.convert,
        donor_score=arguments.donor_score, recipient_score=arguments.recipient_score,
        recipient_aligner=arguments.recipient_aligner, gate=arguments.gate, rules=Rules(legacy_flags=arguments.legacy),
        calling=Calling(min_reads=arguments.min_reads, gap=arguments.gap, min_fragments=arguments.min_fragments, alpha=arguments.alpha),
        archive_dir=Path(arguments.archive_dir) if arguments.archive_dir else None,
        archive_floor_gb=arguments.archive_floor_gb,
        mei_truth_bed=Path(arguments.mei_truth_bed) if getattr(arguments, "mei_truth_bed", "") else None,
        keep=arguments.keep, reuse=arguments.reuse)
    try:
        return asyncio.run(execute(dataset, settings, arguments.serve))
    except StageError as error:
        print(f"Cannot run: {error}", file=sys.stderr)
        return 2


def command_report(arguments):
    """Builds the page of a results folder: of a run of the engine, or of the old pipeline."""
    folder = Path(arguments.folder)
    if (folder / "results.json").exists():
        found = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    else:
        from .legacy import findings_from_old_folder
        old = findings_from_old_folder(folder)
        old.library = arguments.library
        found = results_module.assemble(old)
        results_module.write(found, folder)
    tmp = folder / f".index.{os.getpid()}.html.tmp"
    report.write_page(found, tmp)
    results_module.replace_file(tmp, folder / "index.html")
    print(folder / "index.html")
    return 0


async def describe_samples(dataset, offline, verify, assume_gb):
    """For each sample of a dataset: its size, and, if asked, whether the archive serves its files (HEAD requests only)."""
    gate = asyncio.Semaphore(8)

    async def one(sample):
        info = {"name": sample.name, "accession": sample.accession, "study": sample.study, "note": sample.note,
                "gb": sample.bytes / 1e9, "pairs": sample.pairs, "known": bool(sample.bytes), "urls": [], "problems": []}
        if sample.accession and (verify or not (offline or info["known"])):
            async with gate:
                try:
                    files = await fetch.file_report(sample.accession)
                except Exception as error:
                    files = None
                    info["problems"].append(f"the archive could not be asked: {error}")
            if files:
                info.update(gb=sum(size for _, _, size in files) / 1e9, known=True, urls=[(url, size) for url, _, size in files])
            elif files == []:
                info["problems"].append("the archive holds no paired FASTQ files for this run")
        elif sample.fastq:
            info.update(gb=sum(Path(each).stat().st_size for each in sample.fastq if Path(each).exists()) / 1e9, known=True)
        if verify:
            for url, size in info["urls"]:
                problem = await fetch.check_file(url, size)
                if problem:
                    info["problems"].append(f"{url.rsplit('/', 1)[1]}: {problem}")
        if not info["known"]:
            info["gb"] = assume_gb
        if not info["pairs"]:
            info["pairs"] = int(info["gb"] * 1e9 / planning.BYTES_PER_PAIR)
        return info

    return await asyncio.gather(*(one(each) for each in dataset.samples))


def command_plan(arguments):
    """Prints when each sample would be fetched, scanned and deleted, and what limits the run, before anything is fetched."""
    dataset = load_dataset(arguments)
    threads = arguments.threads or os.cpu_count()
    gate = arguments.gate == "on" or (arguments.gate == "auto" and gate_usable())
    settings = Settings(threads=threads, memory_gb=default_memory(), work=Path(arguments.work), out=Path("outputs/plan"),
                        scan_threads=arguments.scan_threads, samples_in_flight=arguments.in_flight, downloads=arguments.downloads,
                        disk_gb=arguments.disk_gb).resolved(len(dataset.samples), gate)
    scan_cost = arguments.scan_cpu_s or (SCAN_COST_GATE if gate else SCAN_COST_CLASSIC)
    described = asyncio.run(describe_samples(dataset, arguments.offline, arguments.verify, arguments.assume_gb))
    samples = [{"name": each["name"], "gb": each["gb"], "pairs": each["pairs"]} for each in described]
    plan = planning.simulate(
        samples, mbit=arguments.mbit, threads=threads, scan_threads=settings.scan_threads, downloads=settings.downloads,
        disk_gb=settings.disk_gb, in_flight=settings.samples_in_flight, scan_cpu_s_per_mpair=scan_cost)
    unknown = sum(not each["known"] for each in described)
    print(planning.format_plan(plan, (
        f"{dataset.name}: {len(samples)} samples on {threads} threads ({settings.scan_threads} a scan, {plan['summary']['scans_at_once']} "
        f"scans at once), a {arguments.mbit:,.0f} Mbit/s line, {settings.downloads} downloads at once, {settings.samples_in_flight} samples "
        f"in flight, {settings.disk_gb:,.0f} GB of disk for reads, {'a scan with the gate' if gate else 'the classic scan'} costing {scan_cost} CPU seconds a million pairs."
        + (f" {unknown} sizes are not known and were taken as {arguments.assume_gb} GB." if unknown else ""))))
    problems = [(each["name"], problem) for each in described for problem in each["problems"]]
    table = Path(arguments.csv or f"outputs/{dataset.name}-plan.csv")
    table.parent.mkdir(parents=True, exist_ok=True)
    results_module.write_table(os.fspath(table), [
        "order", "sample", "accession", "study", "gb", "pairs", "download_start", "download_end", "scan_end", "done", "note", "problems"],
        [[number, each["name"], each["accession"], each["study"], round(each["gb"], 2), each["pairs"],
          planning.clock(row["download_start"]), planning.clock(row["download_end"]), planning.clock(row["scan_end"]),
          planning.clock(row["done"]), each["note"], "; ".join(each["problems"])]
         for number, (each, row) in enumerate(zip(described, plan["rows"]), 1)])
    print(f"\nThe plan is also in {table}.")
    if arguments.verify:
        print(f"\nChecked {len(described)} samples against the archive (list of files, then a HEAD request for each file): "
              f"{len(described) - len({name for name, _ in problems})} can be downloaded.")
    for name, problem in problems:
        print(f"  {name}: {problem}", file=sys.stderr)
    return 1 if problems and arguments.verify else 0


def command_bench(arguments):
    """Runs the same simulated samples with one, two, three... scans at once, and prints how fast each setting goes.

    It shows how many samples to scan at once for this machine, and whether the machine is kept busy. Run it when
    nothing else is using the PC: anything else that is running takes its share and the figures show it.
    """
    from . import simulate
    base = Path(arguments.work) / "bench"
    data = base / "data"
    if not (data / "truth.json").exists():
        simulate.main([str(data), "--recipient-mbp", "20", "--samples", "1", "--pairs", str(arguments.pairs), "--sites", "6",
                       "--seed", "3", "--threads", "0"])
    for mate in ("R1", "R2"):  # more samples from the one that was simulated: copies cost nothing in disk
        source = data / f"sample_01_{mate}.fastq.gz"
        for number in range(2, arguments.samples + 1):
            link = data / f"sample_{number:02d}_{mate}.fastq.gz"
            if not link.exists():
                link.symlink_to(source.name)
    dataset = datasets.from_simulation(data)
    threads = arguments.threads or os.cpu_count()
    print(f"{arguments.samples} samples of {arguments.pairs:,} pairs, {threads} threads, gate {arguments.gate}. Each setting runs them all.")
    print(f"{'scans at once':>13} {'threads each':>12} {'seconds':>8} {'pairs/s':>10} {'Linux CPU%':>11} {'Windows CPU%':>13} {'GPU%':>6} {'peak GB':>8}")
    for at_once in arguments.at_once:
        shutil.rmtree(base / "work" / "samples", ignore_errors=True)  # the indexes stay, the scans are done afresh
        settings = Settings(threads=threads, memory_gb=arguments.memory_gb or default_memory(), work=base / "work",
                            out=base / f"run-{at_once}", scan_threads=max(2, threads // at_once), samples_in_flight=at_once + 1,
                            reuse=False, gate=arguments.gate)
        asyncio.run(execute(dataset, settings, quiet=True))
        usage = json.loads((settings.out / "results.json").read_text(encoding="utf-8"))["run"]["usage"]
        seconds = usage["seconds"]
        print(f"{at_once:>13} {settings.scan_threads:>12} {seconds:>8.1f} {arguments.samples * arguments.pairs / seconds:>10,.0f} "
              f"{usage['cpu_mean']:>11} {usage.get('host_cpu_mean', '-'):>13} {usage.get('gpu_mean', '-'):>6} {usage['memory_peak_gb']:>8}")
    return 0


def command_doctor(arguments):
    import psutil
    telemetry = Telemetry()
    memory = psutil.virtual_memory()
    print(f"CPUs        {os.cpu_count()}  (load {os.getloadavg()[0]:.1f} now)")
    print(f"Memory      {memory.total / 1e9:.1f} GB, {memory.available / 1e9:.1f} GB free")
    print(f"GPU         {telemetry.gpu_name() or 'none visible'}")
    print(f"/dev/shm    {psutil.disk_usage('/dev/shm').total / 1e9:.1f} GB")
    print(f"Disk        {free_gb(arguments.work):,.0f} GB free where --work {arguments.work} lives")
    for name, version in tool_versions().items():
        print(f"{name:<11} {version}")
    return 0


def command_datasets(arguments):
    print("\n".join(datasets.names()))
    return 0


def command_denovo_scan(arguments):
    """Offline library-free breakpoint clustering & overhang assembly over a BAM or `.wra.cram`."""
    from . import denovo
    sites = denovo.discover_from_bam(
        arguments.input,
        min_clip=arguments.min_clip,
        min_reads=arguments.min_reads,
        max_gap=arguments.max_gap,
        region=arguments.region,
        reference_fasta=arguments.reference,
        q_mode=arguments.q_mode,
        include_mates=not arguments.no_mates,
    )
    if arguments.contigs_fa:
        denovo.write_contigs_fasta(sites, arguments.contigs_fa)
    if arguments.mmseqs_tsv:
        hits = denovo.parse_mmseqs_tsv(arguments.mmseqs_tsv)
        denovo.attach_external_hits(sites, hits)
    sample_name = arguments.sample or Path(arguments.input).name.split(".", 1)[0]
    payload = {
        "sample": sample_name,
        "input": str(arguments.input),
        "q_mode": denovo.detect_q_mode(arguments.input, q_mode=arguments.q_mode),
        "sites": sites,
        "loci": denovo.sites_to_loci(sample_name, sites),
    }
    if arguments.out:
        out_path = Path(arguments.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        results_module.write_json(out_path, payload, indent=2)
        print(f"wrote {len(sites)} denovo site(s) to {out_path}")
    else:
        print(json.dumps(payload, indent=2))
    return 0


def command_sentinel_scan(arguments):
    """Offline background species scan over unmapped/half-mapped reads of a `.wra.cram` or BAM."""
    from . import sentinel
    raw_idx = json.loads(Path(arguments.index).read_text(encoding="utf-8"))
    index = sentinel.build_index(raw_idx, k=arguments.k)
    rep = sentinel.scan_cram_unmapped(
        arguments.input, index, reference_fasta=arguments.reference, k=arguments.k, max_reads=arguments.max_reads
    )
    sample_name = arguments.sample or Path(arguments.input).name.split(".", 1)[0]
    payload = {sample_name: rep}
    if arguments.out:
        out_path = Path(arguments.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        results_module.write_json(out_path, payload, indent=2)
        print(f"wrote background species report ({rep['checked']:,} reads) to {out_path}")
    else:
        print(json.dumps(payload, indent=2))
    return 0


def command_rescan_archive(arguments):
    """Offline rescan of a saved `.wra.cram` archive against an add-on donor FASTA (never mutates screen_v5)."""
    import tempfile
    from . import denovo, evidence, loci as loci_mod
    effective_q = denovo.detect_q_mode(arguments.cram, q_mode=arguments.q_mode)
    sample_name = arguments.sample or Path(arguments.cram).name.split(".", 1)[0]
    with tempfile.TemporaryDirectory(prefix="wallaby-rescan-") as tmp:
        td = Path(tmp)
        r1, r2 = td / "r1.fq", td / "r2.fq"
        donor_bam = td / "donor.bam"
        recip_bam = td / "recip.bam"
        collated = td / "collated.bam"
        # Sequential read extraction grouped by pair QNAME
        subprocess.run(
            ["samtools", "collate", "-@", str(arguments.threads), "-o", str(collated),
             "--reference", str(arguments.reference), str(arguments.cram)],
            check=True,
        )
        subprocess.run(
            ["samtools", "fastq", "-@", str(arguments.threads), "-1", str(r1), "-2", str(r2),
             "-0", "/dev/null", "-s", "/dev/null", "-n", str(collated)],
            check=True,
        )
        with open(donor_bam, "wb") as out_fh:
            p1 = subprocess.Popen(["bwa", "mem", "-t", str(arguments.threads), "-Y", "-T", "20",
                                   str(arguments.addon_donor), str(r1), str(r2)], stdout=subprocess.PIPE)
            p2 = subprocess.Popen(["samtools", "view", "-b", "-o", "-", "-"], stdin=p1.stdout, stdout=out_fh)
            p1.stdout.close()
            if p2.wait() != 0 or p1.wait() != 0:
                raise RuntimeError("addon donor alignment failed")
        # Donor-first filter: only align hitting read pairs to hg38 (cuts zero-hit scans from ~25 min to ~30 s)
        import pysam
        hit_qnames = set()
        with pysam.AlignmentFile(str(donor_bam), "rb") as dbam:
            for rec in dbam.fetch(until_eof=True):
                if not rec.is_unmapped and not rec.is_secondary:
                    hit_qnames.add(rec.query_name)
        if not hit_qnames:
            found_loci = []
            totals = {"pairs": 0, "crossing": 0, "split": 0}
        else:
            r1_hit, r2_hit = td / "r1_hit.fq", td / "r2_hit.fq"
            for src_fq, dst_fq in ((r1, r1_hit), (r2, r2_hit)):
                with open(src_fq, encoding="utf-8", errors="replace") as inp, open(dst_fq, "w", encoding="utf-8", newline="\n") as out:
                    while True:
                        h = inp.readline()
                        if not h:
                            break
                        seq_l = inp.readline()
                        plus_l = inp.readline()
                        qual_l = inp.readline()
                        qn = h[1:].strip().split()[0]
                        if qn.endswith(("/1", "/2")):
                            qn = qn[:-2]
                        if qn in hit_qnames:
                            out.write(h + seq_l + plus_l + qual_l)
            donor_hit_bam = td / "donor_hit.bam"
            with open(donor_hit_bam, "wb") as out_fh:
                p1 = subprocess.Popen(["bwa", "mem", "-t", str(arguments.threads), "-Y", "-T", "20",
                                       str(arguments.addon_donor), str(r1_hit), str(r2_hit)], stdout=subprocess.PIPE)
                p2 = subprocess.Popen(["samtools", "view", "-b", "-o", "-", "-"], stdin=p1.stdout, stdout=out_fh)
                p1.stdout.close()
                if p2.wait() != 0 or p1.wait() != 0:
                    raise RuntimeError("addon donor filtered re-alignment failed")
            with open(recip_bam, "wb") as out_fh:
                p1 = subprocess.Popen(["bwa", "mem", "-t", str(arguments.threads), "-Y", "-T", "20",
                                       str(arguments.reference), str(r1_hit), str(r2_hit)], stdout=subprocess.PIPE)
                p2 = subprocess.Popen(["samtools", "view", "-b", "-o", "-", "-"], stdin=p1.stdout, stdout=out_fh)
                p1.stdout.close()
                if p2.wait() != 0 or p1.wait() != 0:
                    raise RuntimeError("recipient re-alignment failed")
            rescan_rules = Rules()
            manifest = Path(arguments.addon_donor).with_name("donors.json")
            if manifest.exists():
                try:
                    entries = json.loads(manifest.read_text(encoding="utf-8"))
                    circ = []
                    with pysam.AlignmentFile(str(donor_hit_bam), "rb") as dbam:
                        ref_lens = dict(zip(dbam.references, dbam.lengths))
                    for entry in entries if isinstance(entries, list) else ():
                        if isinstance(entry, dict) and entry.get("circular") and entry.get("name"):
                            nm = str(entry["name"])
                            ln = entry.get("length") or ref_lens.get(nm)
                            if ln:
                                circ.append((nm, int(ln)))
                    if circ:
                        rescan_rules = Rules(circular=tuple(circ))
                except (OSError, ValueError, TypeError):
                    pass
            ev, totals = evidence.read_evidence(sample_name, donor_hit_bam, recip_bam, rules=rescan_rules, q_mode=effective_q)
            found_loci = loci_mod.find_loci(ev, Calling())
    for loc in found_loci:
        loc["sample"] = sample_name
        loc["key"] = f"{sample_name}:rs{loc['id']}"
    payload = {"sample": sample_name, "q_mode": effective_q, "totals": totals, "loci": found_loci}
    out_path = Path(arguments.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    results_module.write_json(out_path, payload, indent=2)
    print(f"wrote {len(found_loci)} rescan loci to {out_path}")
    return 0


def command_longread_scan(arguments):
    """Aligns/scans HiFi or ONT R10.4.1 long reads for single-molecule host-insert-host + 5mC CpG proof."""
    from . import longread
    bam_path = Path(arguments.input)
    tmp_dir = None
    try:
        if arguments.align:
            import tempfile
            work_tmp = Path("/work/longread_tmp") if Path("/work").is_dir() else None
            if work_tmp is not None:
                work_tmp.mkdir(parents=True, exist_ok=True)
            tmp_dir = tempfile.TemporaryDirectory(prefix="wallaby-lr-", dir=str(work_tmp) if work_tmp else None)
            bam_path = Path(tmp_dir.name) / "aligned.bam"
            longread.align_long_reads(arguments.input, arguments.recipient, bam_path, platform=arguments.platform, threads=arguments.threads)
        hic_map = json.loads(Path(arguments.hic_json).read_text(encoding="utf-8")) if arguments.hic_json else None
        out = longread.call_insertions_from_bam(
            bam_path,
            min_insert_bp=arguments.min_insert_bp,
            min_flank_bp=arguments.min_flank_bp,
            min_mapq=arguments.min_mapq,
            min_q=arguments.min_q,
            cpg_islands=longread.load_cpg_islands(arguments.cpg_islands) if arguments.cpg_islands else None,
            hic_map=hic_map,
            sample=arguments.sample or Path(arguments.input).stem,
            mmseqs_db=arguments.mmseqs_db or None,
            threads=arguments.threads,
            platform=arguments.platform,
            mei_truth_bed=getattr(arguments, "mei_truth_bed", "") or None,
            donor_fa=getattr(arguments, "donor", "") or None,
        )
        if arguments.roi_bam and (out["regions"] or out.get("donor_unmapped_qnames")):
            longread.slice_roi_bam(bam_path, arguments.roi_bam, out["regions"], pad=5000, extra_qnames=out.get("donor_unmapped_qnames"))
    finally:
        if tmp_dir is not None:
            tmp_dir.cleanup()
    out_path = Path(arguments.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    results_module.write_json(out_path, out, indent=2)
    print(f"wrote {len(out['calls'])} long-read call(s) to {out_path}")
    return 0


def command_rerank(arguments):
    """Applies additive background-screen, denovo, long-read, and Hi-C sidecars via `results.rerank()` and rebuilds HTML."""
    doc = json.loads(Path(arguments.results).read_text(encoding="utf-8"))
    sample_reports = json.loads(Path(arguments.sentinel).read_text(encoding="utf-8")) if arguments.sentinel else None
    extra_loci = None
    if arguments.denovo:
        dn = json.loads(Path(arguments.denovo).read_text(encoding="utf-8"))
        extra_loci = dn.get("loci") if isinstance(dn, dict) else dn
    lr_sidecar = json.loads(Path(arguments.longread).read_text(encoding="utf-8")) if arguments.longread else None
    lr_summaries = None
    if isinstance(lr_sidecar, dict) and "by_transfer" in lr_sidecar:
        lr_summaries = lr_sidecar.get("sample_summaries")
        lr_sidecar = lr_sidecar["by_transfer"]
    hic_sidecar = json.loads(Path(arguments.hic).read_text(encoding="utf-8")) if arguments.hic else None
    cohort_plan = json.loads(Path(arguments.cohort_plan).read_text(encoding="utf-8")) if arguments.cohort_plan else None
    results_module.rerank(doc, sample_reports=sample_reports, extra_loci=extra_loci, longread_sidecar=lr_sidecar,
                          hic_sidecar=hic_sidecar, cohort_plan=cohort_plan, longread_summaries=lr_summaries,
                          archive_dir=getattr(arguments, "archive_dir", "") or None)
    out_dir = Path(arguments.out) if arguments.out else Path(arguments.results).parent
    results_module.write(doc, out_dir)
    tmp = out_dir / f".index.{os.getpid()}.html.tmp"
    report.write_page(doc, tmp)
    results_module.replace_file(tmp, out_dir / "index.html")
    print(out_dir / "index.html")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(prog="wallaby")
    commands = parser.add_subparsers(dest="command", required=True)

    def add_plan_options(each):
        each.add_argument("--threads", type=at_least(1), help="threads to use in all, default every one")
        each.add_argument("--work", default="/work", help="where scratch files and genome indexes go, best on fast disk")
        each.add_argument("--scan-threads", type=at_least(0), default=0, help="most threads one sample's scan may use, default shares the machine")
        each.add_argument("--in-flight", type=at_least(0), default=0, help="samples whose reads are on disk at once, default chosen from the threads")
        each.add_argument("--downloads", type=at_least(1), default=2, help="samples downloaded at once")
        each.add_argument("--source", choices=["auto", "ena", "sra"], default="auto",
                          help="where reads come from: the European archive's FASTQ files (ena), NCBI's copy of the SRA converted here (sra), "
                               "or sra where the European archive is slow from here (auto)")
        each.add_argument("--disk-gb", type=at_least(0, float), default=0, help="disk that the reads in flight may take, default 80%% of what is free")

    run = commands.add_parser("run", help="find gene transfers in a dataset")
    run.add_argument("dataset", help="a name from `wallaby datasets`, a folder of the old pipeline, a TOML file, or a simulated folder")
    add_plan_options(run)
    run.add_argument("--memory-gb", type=at_least(1, float), help="memory to use in all, default nearly all that is free")
    run.add_argument("--out", help="where results go, default outputs/<dataset>")
    run.add_argument("--reads-dir", help="a folder for the reads of the samples in flight, default a folder for each sample under --work. Best on a disk that gives "
                                         "space back as soon as files are deleted (Docker's own disk image grows with what is written to it and never shrinks)")
    run.add_argument("--convert", choices=["auto", "stream", "files"], default="auto",
                     help="how an SRA file becomes reads: stream it through the scan in slices, so that nothing but the SRA file is on disk (stream), "
                          "convert it to FASTQ files first, which takes up to 12 times its size on disk (files), or stream where the gate runs (auto)")
    run.add_argument("--samples", type=at_least(1), help="use only the first this many samples")
    run.add_argument("--aligner", choices=["auto", "bwa-mem2", "bwa"], default="auto",
                     help="for the donor: auto is bwa behind the gate (bwa-mem2 can drop a read that is alone in its batch) and bwa-mem2 without it")
    run.add_argument("--circular", action=argparse.BooleanOptionalAction, default=None,
                     help="treat the donor as circular or linear, where the dataset does not say")
    run.add_argument("--donor-seed", type=int, default=0,
                     help="shortest exact match that starts an alignment to the donor (bwa's own default is 19); the default chooses it from the size "
                          "of the donor: 15 for a virus, 19 or more for a library of many")
    run.add_argument("--donor-score", type=int, default=20, help="lowest alignment score the donor scan reports (bwa's own default is 30)")
    run.add_argument("--recipient-score", type=int, default=20, help="the same for the recipient (bwa's own default is 30)")
    run.add_argument("--recipient-aligner", choices=["auto", "bwa-mem2", "bwa"], default="auto",
                     help="auto uses bwa for a genome over 1 GB, as a bwa-mem2 index of one would need far more memory to build")
    run.add_argument("--gate", choices=["auto", "on", "off"], default="auto",
                     help="look at the raw reads first and trim and align only the pairs that share a stretch with the donor "
                          "(about 30 times less CPU); auto uses it where it can run")
    run.add_argument("--no-trim", action="store_true", help="do not trim reads")
    run.add_argument("--legacy", action="store_true", help="count pairs the way the old pipeline did")
    run.add_argument("--min-reads", type=int, default=3, help="alignments a locus needs (the old pipeline asked for 5)")
    run.add_argument("--gap", type=int, default=300, help="bases that may separate the reads of one locus (the old pipeline used 0)")
    run.add_argument("--min-fragments", type=at_least(1), default=2, help="distinct molecules a locus needs")
    run.add_argument("--alpha", type=at_least(0.0, float), default=0.05,
                     help="the expected number of places in the genome that chance may give: a place above it is marked not significant")
    run.add_argument("--serve", type=int, default=0, metavar="PORT", help="serve the results page and live status here")
    run.add_argument("--archive-dir", default=os.environ.get("WALLABY_ARCHIVE_DIR") or None,
                     help="folder to save Wallaby-lossless cleaned .wra.cram archives before deleting raw reads")
    run.add_argument("--archive-floor-gb", type=at_least(0, float), default=150.0,
                     help="skip archiving (without failing the sample) if free space on --archive-dir is below this many GB")
    run.add_argument("--mei-truth-bed", default="", help="optional known germline MEI truth BED for long-read recall calibration")
    run.add_argument("--keep", action="store_true", help="keep downloaded reads after the scan")
    run.add_argument("--reuse", action=argparse.BooleanOptionalAction, default=True,
                     help="skip steps that an earlier run finished with the same settings (default)")
    run.set_defaults(handler=command_run)

    planned = commands.add_parser("plan", help="when each sample would be downloaded, scanned and deleted, and what limits the run")
    planned.add_argument("dataset")
    add_plan_options(planned)
    planned.add_argument("--samples", type=at_least(1), help="plan only the first this many samples")
    planned.add_argument("--mbit", type=at_least(1, float), default=1000, help="speed of your internet line, in megabits a second")
    planned.add_argument("--scan-cpu-s", type=at_least(0.01, float), default=None,
                         help=f"CPU seconds a scan spends on a million pairs (default {SCAN_COST_GATE} with the gate, {SCAN_COST_CLASSIC} without: "
                              "measured 1.2 to 7, and 43 to 50)")
    planned.add_argument("--gate", choices=["auto", "on", "off"], default="auto", help="plan for a scan with the read gate or without it")
    planned.add_argument("--assume-gb", type=at_least(0.1, float), default=10, help="size to assume for a sample whose size is unknown")
    planned.add_argument("--offline", action="store_true", help="do not ask the archive for sizes")
    planned.add_argument("--csv", help="where to write the plan as a table, default outputs/<dataset>-plan.csv")
    planned.add_argument("--verify", action="store_true",
                         help="ask the archive for each run's files and check each with a HEAD request (nothing is downloaded)")
    planned.set_defaults(handler=command_plan)

    page = commands.add_parser("report", help="build the web page of a results folder")
    page.add_argument("folder")
    page.add_argument("--library", choices=["dna", "rna"], default="dna",
                      help="for results of the old pipeline, whether the reads were DNA or RNA")
    page.set_defaults(handler=command_report)

    bench = commands.add_parser("bench", help="time simulated samples with different numbers of scans at once")
    bench.add_argument("--pairs", type=int, default=1_000_000, help="read pairs in each sample")
    bench.add_argument("--samples", type=int, default=12)
    bench.add_argument("--at-once", type=int, nargs="+", default=[1, 2, 3, 4, 6], help="numbers of scans at once to try")
    bench.add_argument("--threads", type=at_least(1), help="threads to use in all, default every one")
    bench.add_argument("--memory-gb", type=float)
    bench.add_argument("--gate", choices=["auto", "on", "off"], default="auto", help="scan with the read gate, or the classic way")
    bench.add_argument("--work", default="/work")
    bench.set_defaults(handler=command_bench)

    doctor = commands.add_parser("doctor", help="show what this machine offers")
    doctor.add_argument("--work", default="/work")
    doctor.set_defaults(handler=command_doctor)
    commands.add_parser("datasets", help="list the datasets of the old pipeline").set_defaults(handler=command_datasets)

    dn_cmd = commands.add_parser("denovo-scan", help="library-free overhang assembly over a BAM or .wra.cram")
    dn_cmd.add_argument("--input", required=True)
    dn_cmd.add_argument("--reference", help="recipient FASTA (required for .wra.cram)")
    dn_cmd.add_argument("--sample", default="")
    dn_cmd.add_argument("--out", default="")
    dn_cmd.add_argument("--contigs-fa", default="", help="write candidate contigs FASTA for MMseqs2 (wallaby_nt_v2)")
    dn_cmd.add_argument("--mmseqs-tsv", default="", help="attach 6-col MMseqs2 (wallaby_nt_v2) TSV hits")
    dn_cmd.add_argument("--min-clip", type=at_least(5), default=15)
    dn_cmd.add_argument("--min-reads", type=at_least(2), default=3)
    dn_cmd.add_argument("--max-gap", type=at_least(1), default=30)
    dn_cmd.add_argument("--region", default=None)
    dn_cmd.add_argument("--q-mode", choices=["keep", "drop"], default=None)
    dn_cmd.add_argument("--no-mates", action="store_true")
    dn_cmd.set_defaults(handler=command_denovo_scan)

    sn_cmd = commands.add_parser("sentinel-scan", help="background species screen over unmapped/half-mapped reads of a .wra.cram or BAM")
    sn_cmd.add_argument("--input", required=True)
    sn_cmd.add_argument("--reference", help="recipient FASTA (required for .wra.cram)")
    sn_cmd.add_argument("--index", required=True, help="JSON {species: [seq, ...]} marker dictionary")
    sn_cmd.add_argument("--sample", default="")
    sn_cmd.add_argument("--out", default="")
    sn_cmd.add_argument("-k", type=at_least(15), default=25)
    sn_cmd.add_argument("--max-reads", type=at_least(100), default=50_000)
    sn_cmd.set_defaults(handler=command_sentinel_scan)

    rs_cmd = commands.add_parser("rescan-archive", help="rescan a .wra.cram archive against an add-on donor FASTA")
    rs_cmd.add_argument("--cram", required=True)
    rs_cmd.add_argument("--reference", required=True)
    rs_cmd.add_argument("--addon-donor", required=True)
    rs_cmd.add_argument("--sample", default="")
    rs_cmd.add_argument("--out", required=True)
    rs_cmd.add_argument("--threads", type=at_least(1), default=8)
    rs_cmd.add_argument("--q-mode", choices=["keep", "drop"], default=None)
    rs_cmd.set_defaults(handler=command_rescan_archive)

    lr_cmd = commands.add_parser("longread-scan", help="call single-molecule host-insert-host + 5mC CpG from HiFi/ONT")
    lr_cmd.add_argument("--input", required=True)
    lr_cmd.add_argument("--platform", choices=["hifi", "ont"], default="ont")
    lr_cmd.add_argument("--recipient", default="")
    lr_cmd.add_argument("--sample", default="")
    lr_cmd.add_argument("--out", required=True)
    lr_cmd.add_argument("--align", action="store_true")
    lr_cmd.add_argument("--threads", type=at_least(1), default=8)
    lr_cmd.add_argument("--roi-bam", default="", help="write ROI-only BAM slice for compact archival")
    lr_cmd.add_argument("--cpg-islands", default="", help="optional CpG island BED file")
    lr_cmd.add_argument("--hic-json", default="", help="optional matched cis Hi-C JSON sidecar")
    lr_cmd.add_argument("--mmseqs-db", default="", help="optional wallaby_nt_v2 MMseqs2 DB for standalone classification")
    lr_cmd.add_argument("--donor", default="", help="optional donor FASTA (e.g. screen_v5/donors.fa) to pre-screen soft-clips, complex SA gaps, and unmapped reads")
    lr_cmd.add_argument("--mei-truth-bed", default="", help="optional known germline MEI truth BED for recall calibration")
    lr_cmd.add_argument("--min-insert-bp", type=at_least(20), default=50)
    lr_cmd.add_argument("--min-flank-bp", type=at_least(50), default=200)
    lr_cmd.add_argument("--min-mapq", type=at_least(0), default=20)
    lr_cmd.add_argument("--min-q", type=at_least(0.0, float), default=20.0)
    lr_cmd.set_defaults(handler=command_longread_scan)

    rr_cmd = commands.add_parser("rerank", help="apply additive sidecars via rerank() and rebuild index.html")
    rr_cmd.add_argument("results")
    rr_cmd.add_argument("--out", default="")
    rr_cmd.add_argument("--sentinel", default="")
    rr_cmd.add_argument("--denovo", default="")
    rr_cmd.add_argument("--longread", default="")
    rr_cmd.add_argument("--hic", default="")
    rr_cmd.add_argument("--cohort-plan", default="", help="optional master cohort plan JSON listing all planned samples in order")
    rr_cmd.add_argument("--archive-dir", default="", help="optional archive directory with <sample>.wra.depth.gz for local VAF")
    rr_cmd.set_defaults(handler=command_rerank)

    commands.add_parser("simulate", help="write reads with planted gene transfers", add_help=False)
    commands.add_parser("score", help="compare results with the planted truth", add_help=False)

    arguments, rest = parser.parse_known_args(argv)
    if arguments.command == "simulate":
        from . import simulate
        return simulate.main(rest)
    if arguments.command == "score":
        from . import score
        return score.main(rest)
    if rest:
        parser.error(f"unrecognised arguments: {' '.join(rest)}")
    return arguments.handler(arguments)
