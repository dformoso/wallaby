"""Starts work as soon as the threads and memory it needs are free, so that nothing waits while the machine idles.

A job asks for a least and a most number of threads and gets as many of those as are free when it starts,
so a lone job takes the whole machine and several jobs share it. Every job is also written down with its
start and end, which is what the run page draws.

Downloads are handled apart, by Space: they need no threads, but they fill the disk, so they go ahead in the
order the samples are listed for as long as there is room, and their reads leave the disk as soon as they are scanned.
"""
import asyncio
import time
from collections import deque
from contextlib import asynccontextmanager

EPSILON = 1e-6  # of a gigabyte, so that adding and taking away the same amounts never leaves a request one rounding error short


class Budget:
    def __init__(self, threads, memory_gb, clock=time.monotonic):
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

    def _can_start(self, entry):
        _, label, least, memory_gb = entry
        if self.free_threads < least or self.free_memory + EPSILON < memory_gb:
            return False
        head = self.queue[0]
        if head is entry:
            return True
        if label == "archive":
            return False
        arch_thr = sum(t for _, lbl, t, _ in self.active if lbl == "archive")
        arch_mem = sum(m for _, lbl, _, m in self.active if lbl == "archive")
        if not arch_thr and not arch_mem:
            return False
        _, _, h_least, h_mem = head
        # Backfill only when the head job cannot possibly fit until the active archive finishes.
        return (self.memory_gb - arch_mem + EPSILON < h_mem) or (self.threads - arch_thr < h_least)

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
        entry = (ticket, label, least, memory_gb)
        async with self.condition:
            self.queue.append(entry)
            try:
                await self.condition.wait_for(lambda: self._can_start(entry))
            except BaseException:  # given up while waiting: the jobs behind it must not wait for it
                self.queue.remove(entry)
                self.condition.notify_all()
                raise
            self.queue.remove(entry)
            granted = min(most, self.free_threads)
            act = (ticket, label, granted, memory_gb)
            self.active.append(act)
            self.free_threads -= granted
            self.free_memory = max(0.0, self.free_memory - memory_gb)
            self.condition.notify_all()  # the job behind it may fit in what is left
        job = {"job": label, "sample": sample, "threads": granted, "start": self.clock() - self.begun, "end": None, **extra}
        self.jobs.append(job)
        try:
            yield granted
        finally:
            job["end"] = self.clock() - self.begun
            async with self.condition:
                self.active.remove(act)
                self.free_threads += granted
                self.free_memory = min(self.memory_gb, self.free_memory + memory_gb)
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
