"""Turns an SRA file into the two mates of a FASTQ pair as a stream, so that no FASTQ is ever kept on disk.

fasterq-dump, the fast converter, writes the whole plain FASTQ and as much again in temporary parts: up to 12 times the size of the SRA file,
600 GB for the largest file of a screen. Here the spots (read pairs) of the file are cut into slices of a few hundred thousand. `fastq-dump` turns
each slice into plain FASTQ in memory, one process for each thread the scan may use, and the slices are poured in their order into two named
pipes, one for each mate, which the gate reads as if they were files. A slice is deleted as soon as it has gone through, and decoding stays only a
few slices ahead of the reader. What is held is the SRA file itself and a few hundred megabytes of slices in memory, and the pairs come out in the
order of the file. Nothing is compressed on the way, which is where most of the time of a conversion to gzipped files goes.

Nothing is taken on trust. The spots that were read must be all that the file says it has, and the pairs and single reads that came out must be
those that were written. Whatever goes wrong stops the stream with a line that is not a FASTQ record, so that the reader fails instead of taking a
stream that was cut short for a complete one.
"""
import asyncio
import os
import re
import shutil
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .stages import StageError, stop as stop_processes

# The threads that wait for a reader, or pour into a pipe, for as long as a scan lasts. They have a pool of their own so that they can never
# use up the threads of the loop's default pool, which the rest of the engine waits on (every process of every scan has a thread that waits for it).
THREADS = ThreadPoolExecutor(max_workers=32, thread_name_prefix="wallaby-feed")

TOOLS = ("fastq-dump", "sra-stat")
SLICE_BYTES = 250_000_000  # plain FASTQ in one slice
MIN_SLICE_SPOTS = 200_000  # a slice has at least this many spots: the start of each fastq-dump is then a small part of its work, and the first slice holds all
#                            the pairs that fastp reads for its first look (pipeline.FIRST), whatever the length of the reads. That matters: fastp finds the
#                            adapters in the first 10,000 or more reads of a file whatever --reads_to_process says, and in a file of 5,000 pairs it found none
SPARE = 3 # slices that may be decoded ahead beyond one for each decoder
MOST_DECODERS = 12  # more than this did not make the conversion faster
SLICE_RETRIES = 3  # retries per slice on transient fastq-dump I/O errors (e.g. filesystem hiccups)
SLICE_RETRY_BACKOFF = (1.5, 4.0)
BLOCK = 1 << 22  # bytes poured into a pipe at a time
POISON = b"@wallaby: the stream was stopped before its end\n"  # not a whole FASTQ record, so the gate refuses it
DECODE = ["fastq-dump", "--split-3", "--skip-technical"]
DEFLINES = ["--defline-seq", "@$ac.$si/$ri", "--defline-qual", "+"]  # the names fasterq-dump is asked for as well: ACCESSION.spot/1 and /2
READ = re.compile(rb"\bRead (\d+) spots")  # "Read 373134 spots for FILE" and "Written 373134 spots for FILE", which fastq-dump prints at its end
WRITTEN = re.compile(rb"\bWritten (\d+) spots")


def usable():
    """Whether the programs that cut an SRA file into slices are here."""
    return all(shutil.which(each) for each in TOOLS) and hasattr(os, "mkfifo")


SHM_MIN_FREE = 4 * (1 << 30)  # 4 GiB: Docker's default 64 MB /dev/shm overflows on the first 250 MB fastq-dump slice


def slices_folder(work):
    """Where slices wait for the scan: memory (/dev/shm) when it has >= 4 GiB free, else <work>/feed."""
    shm = Path("/dev/shm")
    if shm.is_dir() and os.access(shm, os.W_OK):
        try:
            if shutil.disk_usage(shm).free >= SHM_MIN_FREE:
                return shm
        except OSError:
            pass
    return Path(work) / "feed"


async def stats(sra):
    """(spots, bases, references) of an SRA file, from what it says of itself: `sra-stat --quick` reads only its metadata. `references` are the
    sequences it was stored against, [(name, url)], when it needs them from a server: a file of reads that were aligned (cSRA) holds only how they
    differ from the reference, which is needed to read them back. An empty list for a file of plain reads."""
    sess = {"start_new_session": True} if os.name != "nt" else {}
    process = await asyncio.create_subprocess_exec("sra-stat", "--xml", "--quick", str(sra), stdout=asyncio.subprocess.PIPE,
                                                   stderr=asyncio.subprocess.PIPE, **sess)
    try:
        out, error = await process.communicate()
    except BaseException:
        stop_processes([process])
        raise
    tag = re.search(rb"<Run\b[^>]*>", out)
    numbers = [re.search(rb'\b%s="(\d+)"' % name, tag[0]) if tag else None for name in (b"spot_count", b"base_count")]
    if process.returncode or not all(numbers) or not int(numbers[0][1]):
        raise StageError(f"sra-stat could not say how many spots {Path(sra).name} holds: {(error or out)[-300:].decode(errors='replace')}")
    references = []
    for each in re.findall(rb"<Ref\b[^>]*>", out):
        found = {name: re.search(rb'\b%s="([^"]*)"' % name, each) for name in (b"seqId", b"local", b"path")}
        if all(found.values()) and found[b"local"][1] == b"remote":
            references.append((found[b"seqId"][1].decode(), found[b"path"][1].decode()))
    return int(numbers[0][1]), int(numbers[1][1]), references


async def fetch_references(references, folder):
    """Fetches the reference sequences of an aligned run into the folder of its file, where fastq-dump looks for them first, and returns how many
    were fetched. Routed through fetch.run() so live bandwidth caps, transient retry/backoff, and cancel reaping apply."""
    from . import fetch

    folder = Path(folder)
    wanted = [
        (name, url)
        for name, url in references
        if not (folder / name).exists()
        or (folder / name).stat().st_size == 0
        or (folder / f"{name}.aria2").exists()
    ]
    if not wanted:
        return 0
    listing = folder / "references.txt"
    listing.write_text("".join(f"{url}\n  out={name}\n  dir={folder}\n" for name, url in wanted))
    cmd = [
        "aria2c", "-i", str(listing), "-j", "8", "-x", "4", "-s", "4", "-k", "4M",
        "--file-allocation=none", "--auto-file-renaming=false", "--allow-overwrite=true",
        "--continue=true", "--max-tries=10", "--retry-wait=5", "--timeout=60", "--connect-timeout=30",
        "--console-log-level=warn", "--summary-interval=0",
    ]
    try:
        await fetch.run(cmd, folder)
    except RuntimeError as error:
        raise StageError(f"the reference sequences of {folder.name} could not be fetched: {error}") from error
    missing = [
        name for name, _ in wanted
        if not (folder / name).exists()
        or (folder / name).stat().st_size == 0
        or (folder / f"{name}.aria2").exists()
    ]
    if missing:
        raise StageError(f"the reference sequences of {folder.name} could not be fetched (empty or incomplete): {', '.join(missing[:5])}")
    listing.unlink(missing_ok=True)
    return len(wanted)


def plan(spots, bases, target=None):
    """The spot ranges [(first, last)], counted from 1 and inclusive, that cover a file of `spots` spots in slices of about `target` bytes of FASTQ
    (SLICE_BYTES). The last range has no end, so that a miscount of the file cannot make it lose spots; the counts are checked afterwards."""
    per_spot = 2 * bases / spots + 70  # the letters and qualities of the reads, and the names and plus lines
    per = max(MIN_SLICE_SPOTS, int((target or SLICE_BYTES) / per_spot))
    return [(first, None if first + per > spots else first + per - 1) for first in range(1, spots + 1, per)]


async def blocking(function, *arguments):
    """Runs a function that may wait for a long time in a thread of the feeds' own pool."""
    return await asyncio.get_running_loop().run_in_executor(THREADS, function, *arguments)


def count_lines(path):
    lines = 0
    with open(path, "rb", buffering=0) as file:
        while block := file.read(BLOCK):
            lines += block.count(b"\n")
    return lines


def pour(path, descriptor):
    """Copies a file into a pipe, waiting for the reader as long as it takes, and returns how many lines it held. A slice with no pair has no file."""
    try:
        file = open(path, "rb", buffering=0)
    except FileNotFoundError:
        return 0
    lines = 0
    with file:
        while block := file.read(BLOCK):
            lines += block.count(b"\n")
            view = memoryview(block)
            while view:
                view = view[os.write(descriptor, view):]
    return lines


def say_stopped(descriptor):
    """Writes the line that is not a record into a pipe, without waiting more than a few seconds for a reader that does not read."""
    os.set_blocking(descriptor, False)
    view = memoryview(POISON)
    for _ in range(200):
        try:
            view = view[os.write(descriptor, view):]
        except BlockingIOError:
            time.sleep(0.02)
        except OSError:  # the reader is gone, which is the same as having been told
            return
        if not view:
            return


def drain(fifo, stop):
    """Reads and throws away whatever is poured into a pipe, until told to stop: it sets free a writer that waits for a reader."""
    descriptor = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)
    try:
        while not stop.is_set():
            try:
                if not os.read(descriptor, BLOCK):
                    time.sleep(0.02)  # no writer, or it has finished: look again
            except BlockingIOError:
                time.sleep(0.01)
    finally:
        os.close(descriptor)


_FATAL_DECODE_CODES = frozenset((-11, -6, -7, -9, 134, 135, 137, 139))


class Feed:
    """One SRA file on its way through two named pipes. Make it with `await Feed.open(sra, folder)`, give the pipes (`feed.mates`) to the reader,
    call `await feed.start(threads)`, and when the reader is done `await feed.finish()`, or `await feed.abort()` when anything went wrong."""

    def __init__(self, sra, spots, bases, folder):
        self.sra = Path(sra)
        self.accession = self.sra.stem
        self.spots, self.bases = spots, bases
        self.ranges = plan(spots, bases)
        Path(folder).mkdir(parents=True, exist_ok=True)
        self.folder = Path(tempfile.mkdtemp(prefix=f"wallaby-feed-{self.accession}-", dir=folder))
        self.mates = tuple(self.folder / f"R{number}.fastq" for number in (1, 2))
        for each in self.mates:
            os.mkfifo(each)
        self.lines = [0, 0]  # lines poured into each pipe
        self.singles = self.read = self.written = 0
        self.references = 0  # reference sequences that had to be fetched for an aligned run
        self.error = None
        self.decoders = 0
        self._failed = asyncio.Event()
        self._ready = [asyncio.Event() for _ in self.ranges]
        self._files = [None] * len(self.ranges)  # for each slice, {1: mate 1's file or None, 2: mate 2's}
        self._consumed = [0] * len(self.ranges)
        self._processes = set()
        self._tasks = []
        self._writers = []
        self._dispatcher = None

    @classmethod
    async def open(cls, sra, folder):
        spots, bases, references = await stats(sra)
        fetched = await fetch_references(references, Path(sra).parent)  # before any decoder starts: see fetch_references
        feed = cls(sra, spots, bases, folder)
        feed.references = fetched
        return feed

    def problem(self):
        """What went wrong first, in words, or None."""
        return str(self.error) if self.error else None

    def counts(self):
        """(consumed, decoded, total) slice counts for progress reporting."""
        return (
            sum(c >= 2 for c in self._consumed),
            sum(e.is_set() for e in self._ready),
            len(self.ranges),
        )

    def progress(self):
        """How far the slices have come, for the page: decoded of all."""
        _, done, total = self.counts()
        return f"{done} of {total} slices decoded"

    async def start(self, threads):
        """Begins decoding with `threads` decoders and returns the two files of the first slice, which are there for a first look at the reads
        (they are poured into the pipes later). The pipes are poured into once a reader opens them."""
        self.decoders = max(1, min(MOST_DECODERS, threads))
        self._permits = asyncio.Semaphore(self.decoders + SPARE)  # slices that exist at once, from decoding until they have gone through
        self._workers = asyncio.Semaphore(self.decoders)
        self._dispatcher = asyncio.create_task(self._dispatch())
        self._writers = [asyncio.create_task(self._write(mate)) for mate in (0, 1)]
        await self._until_ready(0)
        first = (self._files[0][1], self._files[0][2])
        if not all(first):
            self._fail(StageError(f"{self.accession} is not a paired run: its first {self.ranges[0][1] or self.spots:,} spots hold no read pairs"))
            await self._until_ready(0)
        return first

    async def _dispatch(self):
        """Starts the slices in their order, no more than the window allows."""
        for number, (first, last) in enumerate(self.ranges):
            await self._permits.acquire()
            await self._workers.acquire()
            if self._failed.is_set():
                self._workers.release()
                self._permits.release()
                return
            self._tasks.append(asyncio.create_task(self._decode(number, first, last)))

    async def _decode(self, number, first, last):
        folder = self.folder / f"s{number}"
        command = [*DECODE, "-N", str(first), *(["-X", str(last)] if last else []), *DEFLINES, "-O", str(folder), str(self.sra)]
        try:
            said, error = b"", b""
            for attempt in range(SLICE_RETRIES):
                shutil.rmtree(folder, ignore_errors=True)
                folder.mkdir(parents=True, exist_ok=True)
                process = await asyncio.create_subprocess_exec(
                    *command, stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE,
                    start_new_session=True,
                )
                self._processes.add(process)
                try:
                    said, error = await process.communicate()  # it says how many spots it read and wrote on its standard output
                finally:
                    if process.returncode is None:
                        stop_processes([process])
                        try:
                            await asyncio.wait_for(process.wait(), timeout=5.0)
                        except BaseException:
                            pass
                    self._processes.discard(process)
                if self._failed.is_set():
                    return
                if not process.returncode:
                    break
                if attempt + 1 < SLICE_RETRIES and process.returncode not in _FATAL_DECODE_CODES:
                    await asyncio.sleep(SLICE_RETRY_BACKOFF[min(attempt, len(SLICE_RETRY_BACKOFF) - 1)])
                    continue
                raw = (error or said).decode(errors="replace")
                detail = raw if len(raw) <= 750 else f"{raw[:500]} ... {raw[-250:]}"
                raise StageError(f"fastq-dump failed on spots {first:,} to {(last or self.spots):,} of {self.accession} (exit code {process.returncode}):\n{detail}")
            self.read += sum(int(each) for each in READ.findall(said + error))
            self.written += sum(int(each) for each in WRITTEN.findall(said + error))
            files = {1: None, 2: None}
            for each in sorted(folder.glob("*.fastq")):
                if each.name.endswith(("_1.fastq", "_2.fastq")):
                    files[int(each.name[-7])] = each
                elif each.name.endswith(".fastq") and not re.search(r"_\d\.fastq$", each.name):  # reads whose mate is missing do not go on
                    reads = await asyncio.to_thread(count_lines, each) // 4  # counted first: an `+=` that awaits would lose what another decoder added meanwhile
                    self.singles += reads
                    each.unlink()
                else:
                    raise StageError(f"{self.accession} has more than two reads in a spot: fastq-dump wrote {each.name}")
            self._files[number] = files
            self._ready[number].set()
        except asyncio.CancelledError:
            raise
        except Exception as error:
            self._fail(error if isinstance(error, StageError) else StageError(f"fastq-dump could not run: {error!r}"))
        finally:
            self._workers.release()

    async def _until_ready(self, number):
        """Waits for a slice to be decoded; raises what went wrong if something has."""
        if not self._failed.is_set() and not self._ready[number].is_set():
            waiting = [asyncio.ensure_future(self._ready[number].wait()), asyncio.ensure_future(self._failed.wait())]
            try:
                await asyncio.wait(waiting, return_when=asyncio.FIRST_COMPLETED)
            finally:
                for each in waiting:
                    each.cancel()
        if self._failed.is_set():
            raise self.error

    async def _write(self, mate):
        """Pours the slices into one mate's pipe in their order, and deletes each when it is through."""
        descriptor, clean = None, False
        try:
            descriptor = await blocking(os.open, self.mates[mate], os.O_WRONLY)  # waits for the reader to open the pipe
            for number in range(len(self.ranges)):
                await self._until_ready(number)
                path = self._files[number][mate + 1]  # None for a slice with no pair in it
                if path:
                    self.lines[mate] += await blocking(pour, path, descriptor)
                    path.unlink(missing_ok=True)
                self._consumed[number] += 1
                if self._consumed[number] == 2:  # both mates are through: the slice goes, and the window moves on
                    shutil.rmtree(self.folder / f"s{number}", ignore_errors=True)
                    self._permits.release()
            clean = True
        except BrokenPipeError:
            self._fail(StageError("the reader of the pipes stopped before the end of the reads"))
        except asyncio.CancelledError:
            raise
        except Exception as error:
            if self.error is None:
                self._fail(error if isinstance(error, StageError) else StageError(f"streaming the reads failed: {error!r}"))
        finally:
            if descriptor is not None:
                if not clean:
                    await blocking(say_stopped, descriptor)
                os.close(descriptor)

    def _fail(self, error):
        """Stops everything at once. The first error is the one that is kept."""
        if self.error is None:
            self.error = error
        self._failed.set()
        stop_processes(list(self._processes))
        if self._dispatcher:
            self._dispatcher.cancel()

    async def finish(self):
        """Once the reader is through, waits for the last slice and checks that the file's every spot has been through. Returns the counts."""
        await asyncio.gather(*self._writers, return_exceptions=True)
        await asyncio.gather(*([self._dispatcher] if self._dispatcher else []), *self._tasks, return_exceptions=True)
        if self.error:
            raise self.error
        pairs = self.lines[0] // 4
        if self.lines[0] != self.lines[1] or self.lines[0] % 4:
            raise StageError(f"{self.accession}: mate 1 came out with {self.lines[0] / 4:,.2f} reads and mate 2 with {self.lines[1] / 4:,.2f}")
        if self.read != self.spots:
            raise StageError(f"{self.accession}: {self.read:,} spots were read, and the file says it holds {self.spots:,}")
        if pairs + self.singles != self.written:
            raise StageError(f"{self.accession}: {self.written:,} spots were written, but {pairs:,} pairs and {self.singles:,} single reads came out")
        return {"pairs": pairs, "singles": self.singles, "spots": self.spots, "dropped": self.read - self.written}

    async def abort(self):
        """Stops decoding, sets the writers free and removes everything that was made. Safe to call at any time, and more than once."""
        self._fail(StageError("the stream was stopped"))
        stop = threading.Event()
        drains = [asyncio.create_task(blocking(drain, each, stop)) for each in self.mates if each.exists()]
        try:
            await asyncio.wait_for(asyncio.gather(*self._writers, return_exceptions=True), timeout=30)
        except asyncio.TimeoutError:
            pass
        stop.set()
        await asyncio.gather(*drains, return_exceptions=True)
        for each in self._tasks:
            each.cancel()
        await asyncio.gather(*self._tasks, return_exceptions=True)
        if self._processes:
            stop_processes(list(self._processes))
            await asyncio.gather(*(p.wait() for p in list(self._processes) if p.returncode is None), return_exceptions=True)
        self.close()

    def close(self):
        shutil.rmtree(self.folder, ignore_errors=True)
