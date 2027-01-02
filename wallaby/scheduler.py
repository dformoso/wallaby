"""Starts work as soon as the threads and memory it needs are free, so that nothing waits while the machine idles.

A job asks for a least and a most number of threads and gets as many of those as are free when it starts,
so a lone job takes the whole machine and several jobs share it. Every job is also written down with its
start and end, which is what the run page draws.

Downloads are handled apart, by Space: they need no threads, but they fill the disk, so they go ahead in the
order the samples are listed for as long as there is room, and their reads leave the disk as soon as they are scanned.
"""
import asyncio
import sys
import time
from collections import deque
from contextlib import asynccontextmanager
from pathlib import Path

EPSILON = 1e-6  # of a gigabyte, so that adding and taking away the same amounts never leaves a request one rounding error short
ARCHIVE_JOB_KINDS = frozenset({"archive", "human-align", "save-cram", "longread"})


def _parse_cgroup_kv(path):
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].isdigit():
            out[parts[0]] = int(parts[1])
    return out


def _resolve_cgroup_dir(root="/sys/fs/cgroup"):
    """Resolve the process's own cgroup v2 directory via /proc/self/cgroup, falling back to `root`."""
    base = Path(root)
    if root != "/sys/fs/cgroup":
        return base
    try:
        for line in Path("/proc/self/cgroup").read_text(encoding="utf-8").splitlines():
            if line.startswith("0::"):
                rel = line[3:].strip().lstrip("/")
                if rel:
                    cand = base / rel
                    if (cand / "memory.max").exists():
                        return cand
    except OSError:
        pass
    return base


def read_cgroup_memory(root="/sys/fs/cgroup"):
    """Read live cgroup v2 non-reclaimable memory (anon + shmem), limit, and pressure events, or None if uncapped."""
    base = _resolve_cgroup_dir(root)
    try:
        raw_max = (base / "memory.max").read_text(encoding="utf-8").strip()
    except OSError:
        return None
    if not raw_max.isdigit():
        return None
    limit_gb = int(raw_max) / 1e9
    used_gb = None
    anon_gb = None
    try:
        stat = _parse_cgroup_kv(base / "memory.stat")
        if "anon" in stat:
            anon_gb = stat["anon"] / 1e9
            used_gb = (stat["anon"] + stat.get("shmem", 0)) / 1e9
    except OSError:
        pass
    if used_gb is None:
        try:
            raw_cur = (base / "memory.current").read_text(encoding="utf-8").strip()
            if not raw_cur.isdigit():
                return None
            used_gb = int(raw_cur) / 1e9
            anon_gb = used_gb
        except OSError:
            return None
    max_ev = high_ev = 0
    try:
        ev = _parse_cgroup_kv(base / "memory.events")
        max_ev = ev.get("max", 0)
        high_ev = ev.get("high", 0)
    except OSError:
        pass
    return {
        "limit_gb": limit_gb,
        "used_gb": used_gb,
        "anon_gb": anon_gb,
        "max_events": max_ev,
        "high_events": high_ev,
    }


class Budget:
    def __init__(self, threads, memory_gb, clock=time.monotonic, *, memory_probe=read_cgroup_memory,
                 headroom_gb=4.5, pressure_cooldown_s=30.0, pressure_poll_s=2.0):
        self.threads = threads
        self.memory_gb = memory_gb
        self.free_threads = threads
        self.free_memory = memory_gb
        self.condition = asyncio.Condition()
        self.queue = deque()  # the jobs that wait, the oldest first
        self.active = []  # (ticket, label, granted_threads, memory_gb) currently running
        self.clock = clock
        self.begun = clock()
        self.jobs = []  # one dict per finished or running job, for the timeline
        self.memory_probe = memory_probe
        self.headroom_gb = float(headroom_gb)
        self.pressure_cooldown_s = float(pressure_cooldown_s)
        self.pressure_poll_s = float(pressure_poll_s)
        self._observed_gb = {}
        self._pending_gb = {}
        self._last_pressure = None
        self._pressure_until = 0.0
        self._solo_track = None
        self._wait_logged = set()
        self.wait_reasons = {}

    def effective_memory_gb(self, label, requested_gb):
        obs = self._observed_gb.get(label, 0.0)
        eff = min(self.memory_gb, max(float(requested_gb), obs))
        if eff > float(requested_gb) + 0.5:
            key = ("observed", label, round(eff, 1))
            if key not in self._wait_logged:
                self._wait_logged.add(key)
                print(
                    f"  scheduler: {label} memory raised {requested_gb:.1f} -> {eff:.1f} GB from observed solo peak",
                    file=sys.stderr, flush=True,
                )
        return eff

    def _log_wait_once(self, label, sample, reason, msg):
        self.wait_reasons[sample or label] = reason
        key = (reason, label, sample)
        if key not in self._wait_logged:
            self._wait_logged.add(key)
            print(f"  scheduler: holding {sample or label} ({label}): {msg}", file=sys.stderr, flush=True)

    def _live_memory(self):
        if self.memory_probe is None:
            return None
        try:
            live = self.memory_probe()
        except (OSError, ValueError):
            return None
        if live is None:
            return None
        pressure = (int(live.get("max_events", 0)), int(live.get("high_events", 0)))
        if self._last_pressure is not None and (pressure[0] > self._last_pressure[0] or pressure[1] > self._last_pressure[1]):
            self._pressure_until = self.clock() + self.pressure_cooldown_s
            print(
                f"  scheduler: cgroup memory pressure event ({pressure}); pausing secondary admission for {self.pressure_cooldown_s:.0f}s",
                file=sys.stderr, flush=True,
            )
        self._last_pressure = pressure
        if self._solo_track is not None and len(self.active) == 1 and self.active[0][0] is self._solo_track[0]:
            anon = float(live.get("anon_gb", live["used_gb"]))
            self._solo_track[3] = max(self._solo_track[3], anon)
        return live

    def _can_start(self, entry, live=None, sample=""):
        _, label, least, _most, eff_mem = entry
        if self.free_threads < least or self.free_memory + EPSILON < eff_mem:
            return False
        head = self.queue[0]
        if head is entry:
            ok = True
        elif label in ARCHIVE_JOB_KINDS:
            ok = False
        else:
            arch_thr = sum(t for _, lbl, t, _ in self.active if lbl in ARCHIVE_JOB_KINDS)
            arch_mem = sum(m for _, lbl, _, m in self.active if lbl in ARCHIVE_JOB_KINDS)
            if not arch_thr and not arch_mem:
                ok = False
            else:
                _, _, h_least, _h_most, h_mem = head
                # Backfill only when the head job cannot possibly fit until the active archive finishes.
                ok = (self.memory_gb - arch_mem + EPSILON < h_mem) or (self.threads - arch_thr < h_least)
        if not ok:
            return False
        if self.active and live is not None:
            if self.clock() < self._pressure_until:
                self._log_wait_once(
                    label, sample, "cgroup_pressure",
                    f"memory pressure cooldown ({max(0.0, self._pressure_until - self.clock()):.0f}s left)",
                )
                return False
            ceiling_gb = max(0.0, float(live["limit_gb"]) - self.headroom_gb)
            if float(live["used_gb"]) + eff_mem > ceiling_gb + EPSILON:
                self._log_wait_once(
                    label, sample, "cgroup_headroom",
                    f"live {live['used_gb']:.1f} + {eff_mem:.1f} > ceiling {ceiling_gb:.1f} GB",
                )
                return False
        return True

    def _grant_threads(self, entry, live=None):
        _, label, least, most, eff_mem = entry
        avail = self.free_threads
        if most > self.threads // 2 and self.queue:
            rem_mem = max(0.0, self.free_memory - eff_mem)
            live_rem = (
                float(live["limit_gb"]) - self.headroom_gb - float(live["used_gb"]) - eff_mem
                if live is not None else None
            )
            need = 0
            for _, o_label, o_least, o_most, o_mem in self.queue:
                if o_mem > rem_mem + EPSILON or o_least > avail - least - need:
                    continue
                if live_rem is not None and o_mem > live_rem + EPSILON:
                    continue
                peer_t = min(o_most, max(o_least, self.threads // 2))
                need += min(peer_t, max(0, avail - least - need))
                rem_mem = max(0.0, rem_mem - o_mem)
                if live_rem is not None:
                    live_rem = max(0.0, live_rem - o_mem)
            need = min(need, max(0, avail - least))
            return min(most, max(least, avail - need))
        return min(most, avail)

    @asynccontextmanager
    async def reserve(self, label, sample="", least=1, most=None, memory_gb=0.0, **extra):
        """Waits for `least` threads and `memory_gb`, then yields how many threads were granted.

        Jobs are served in the order in which they asked: a job that fits is not let past an older one that does not (yet). Otherwise a large request,
        such as the alignment of reads to a human genome, which needs most of the memory, would wait for as long as small ones kept coming and
        taking the memory a piece at a time: the first four samples of a run waited that way, with their reads scanned, while the scans of
        every sample behind them went ahead. The one exception is when the head job cannot fit until a running archive finishes: lighter
        non-archive jobs that fit in the remaining headroom backfill instead of idling the machine behind the archive.
        """
        most = max(least, most or least)
        if least > self.threads or memory_gb > self.memory_gb:
            raise ValueError(f"{label} needs {least} threads and {memory_gb} GB, more than the {self.threads} threads "
                             f"and {self.memory_gb} GB this run may use")
        ticket = object()
        eff_mem = self.effective_memory_gb(label, memory_gb)
        entry = (ticket, label, least, most, eff_mem)
        async with self.condition:
            self.queue.append(entry)
            try:
                while True:
                    live = self._live_memory()
                    if self._can_start(entry, live, sample=sample):
                        break
                    if live is not None and self.active:
                        try:
                            await asyncio.wait_for(self.condition.wait(), timeout=self.pressure_poll_s)
                        except asyncio.TimeoutError:
                            pass
                    else:
                        await self.condition.wait()
            except BaseException:  # given up while waiting: the jobs behind it must not wait for it
                self.queue.remove(entry)
                self.condition.notify_all()
                raise
            self.queue.remove(entry)
            self.wait_reasons.pop(sample or label, None)
            self._wait_logged = {k for k in self._wait_logged if not (len(k) == 3 and k[1] == label and k[2] == sample)}
            granted = self._grant_threads(entry, live)
            act = (ticket, label, granted, eff_mem)
            self.active.append(act)
            self.free_threads -= granted
            self.free_memory = max(0.0, self.free_memory - eff_mem)
            if live is not None:
                if len(self.active) == 1:
                    anon = float(live.get("anon_gb", live["used_gb"]))
                    self._solo_track = [ticket, label, anon, anon, float(memory_gb)]
                else:
                    self._solo_track = None
            self.condition.notify_all()  # the job behind it may fit in what is left
        job = {"job": label, "sample": sample, "threads": granted, "start": self.clock() - self.begun, "end": None, **extra}
        self.jobs.append(job)
        try:
            yield granted
        finally:
            job["end"] = self.clock() - self.begun
            async with self.condition:
                live_end = self._live_memory()
                if self._solo_track is not None and self._solo_track[0] is ticket:
                    if live_end is not None:
                        anon_end = float(live_end.get("anon_gb", live_end["used_gb"]))
                        self._solo_track[3] = max(self._solo_track[3], anon_end)
                    delta = max(0.0, self._solo_track[3] - self._solo_track[2])
                    req_gb = self._solo_track[4]
                    if delta > req_gb:
                        prev_spike = self._pending_gb.get(label)
                        if prev_spike is not None:
                            confirmed = min(prev_spike, delta)
                            self._observed_gb[label] = max(self._observed_gb.get(label, 0.0) * 0.85, confirmed)
                            self._pending_gb.pop(label, None)
                        else:
                            self._pending_gb[label] = delta
                    elif delta > 0.5:
                        self._pending_gb.pop(label, None)
                        self._observed_gb[label] = max(self._observed_gb.get(label, 0.0) * 0.85, delta)
                    self._solo_track = None
                self.active.remove(act)
                self.free_threads += granted
                self.free_memory = min(self.memory_gb, self.free_memory + eff_mem)
                self.condition.notify_all()

    @asynccontextmanager
    async def track(self, label, sample="", **extra):
        """Writes a job into the timeline without reserving anything: for work that waits on the network or the disk."""
        job = {"job": label, "sample": sample, "threads": 0, "start": self.clock() - self.begun, "end": None, **extra}
        self.jobs.append(job)
        try:
            yield job
        finally:
            job["end"] = self.clock() - self.begun

    def busy_threads(self):
        """How many threads are reserved right now."""
        return self.threads - self.free_threads


class Space:
    """Lets samples put their reads on disk one after another, in the order they are listed.

    A sample holds its share of the disk from the start of its download until its reads are deleted. The number
    of samples that do so at once is limited as well as the bytes, so that downloads run ahead of the scans by a
    bounded amount: far enough that a scan never waits for reads, not so far that the disk fills.
    """

    def __init__(self, gigabytes, samples):
        self.total = self.free = gigabytes
        self.most = max(1, samples)
        self.holding = 0
        self.turn = 0  # the position in the list of the sample that may take disk next
        self.skipped = set()  # positions whose samples need no disk
        self.condition = asyncio.Condition()

    def _advance(self):
        while self.turn in self.skipped:
            self.skipped.discard(self.turn)
            self.turn += 1

    @asynccontextmanager
    async def hold(self, turn, gigabytes):
        """Waits for this sample's turn and for room, then holds `gigabytes` until the block ends. A sample bigger
        than the whole budget waits until it can have the disk to itself."""
        need = min(gigabytes, self.total)
        async with self.condition:
            try:
                await self.condition.wait_for(lambda: self.turn == turn and self.holding < self.most and self.free + EPSILON >= need)
            except BaseException:
                if turn >= self.turn:
                    self.skipped.add(turn)
                    self._advance()
                    self.condition.notify_all()
                raise
            self.free -= need
            self.holding += 1
            self.turn += 1
            self._advance()
            self.condition.notify_all()
        try:
            yield need
        finally:
            async with self.condition:
                self.free = min(self.total, self.free + need)
                self.holding -= 1
                self.condition.notify_all()

    async def skip(self, turn):
        """Gives up the turn of a sample that needs no disk (finished already, local files, or failed early)."""
        async with self.condition:
            if turn >= self.turn:
                self.skipped.add(turn)
                self._advance()
                self.condition.notify_all()
