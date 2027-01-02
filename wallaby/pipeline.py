"""Runs a dataset from reads to results, with every sample going through its steps side by side.

For each sample:
    download   the reads are fetched, in the order the samples are listed, while there is room on the disk
    scan       the reads are trimmed and checked by fastp and aligned to the donor as they stream past,
               and only the pairs with a mate on it are kept (every crossing needs one); the reads are then deleted
    recipient  those pairs, and only those, are aligned to the recipient
    evidence   mates are sorted by which genome they match, junctions are found, loci are called

Aligning the few pairs that touch the donor, not every pair, to the large recipient is what makes this fast.
Downloads run ahead of the scans by as much as the disk and the number of samples in flight allow (see
scheduler.Space), so the scans do not wait for reads and the disk does not fill. Each step leaves a stamp of
what it was made from, and a step whose stamp still fits is not done again: an interrupted run carries on.
"""
import asyncio
import ctypes
import gzip
import hashlib
import importlib.util
import json
import os
import re
import shutil
import sys
import threading
import time
import traceback
import urllib.error
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

from . import archive, fetch, stream
from .annotate import read_gene_track
from .datasets import circular_names, genome_name, open_text, read_labels
from .evidence import Rules, read_evidence
from .loci import Calling, alone_fragments, find_loci
from .results import Findings
from .scheduler import Space
from .stages import StageError, free_gb, run_chain, write_json
from .versions import package_versions
import math

SCHEMA = 4  # raise it when what a step makes changes its meaning, so that results of the old kind are not reused
EVIDENCE = 7  # the same for the last step alone (7: exact counted pairs, start/strand diversity, junction quality; 6: a reused gated scan is counted from the gate's report; 5: how far the reads of a breakpoint reach into each genome)
TRIM = [
    "--detect_adapter_for_pe",
    "--cut_front", "--cut_front_window_size", "1", "--cut_front_mean_quality", "3",
    "--cut_tail", "--cut_tail_window_size", "1", "--cut_tail_mean_quality", "3",
    "--cut_right", "--cut_right_window_size", "4", "--cut_right_mean_quality", "20",
    "--length_required", "10", "--disable_quality_filtering", "--n_base_limit", "50",
]  # what the old pipeline asked of Trimmomatic: LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:10
NO_TRIM = ["--disable_adapter_trimming", "--disable_quality_filtering", "--disable_length_filtering",
           "--n_base_limit", "50"]
BATCH = "100000000"  # bases the aligner takes at a time, which also fixes its results whatever the thread count
SCAN_GB = 6  # memory one scan reserves
GATE_GB = 3  # and one that starts with the gate, which holds a few blocks of text and a bitmap
GATE = 1  # raise it when the gate changes what it keeps, so that scans made with an older one are not reused
GATE_THREADS = 10  # least that a scan with the gate may be given at most, even when scans share the machine (a lone scan may use every thread). Unpacking two files is most of its work for a small donor, but a library of
# many viruses, or a sample with a virus in it by the hundred copies (BCBL-1 has KSHV), lets 1% of the pairs through, and the aligner behind the gate
# (6,700 reads a second a thread) then holds the gate back: a lone scan with one aligner thread needed 24 minutes for a 30x genome
FIRST = 200_000  # pairs that fastp reads as files before a gated scan: it finds the adapters in them, which it cannot on a pipe (1 M gave the same answers at three times the cost)
TWO_COLOURS = ("@FS", "@MN", "@SH", "@NS", "@NB", "@NDX", "@VL", "@VH", "@A", "@NA", "@LH")  # instruments that read G where there is no signal
UNKNOWN_GB = 20  # disk a download of unknown size is given
STREAM_HOLD = 1.05  # an SRA file that is streamed through its scan holds its own size on disk, and nothing else: the slices are in memory
STREAM_MARGIN_GB = 2  # and some to spare for the pieces of a download that is still being put together
DEPTH_BIN = 100  # bases of the donor in one figure of a sample's depth
PRESENCE_SCORE = 30  # the scan keeps alignments to the donor from a score of 20, to find the short overhangs of a junction, but only reads that score
# 30 or more say that the donor is in the sample: by chance a 20 to 29 base match turns up about as often as a read is long, and in a human genome
# 500,000 pairs reach 20 while about 150 reach 30, once what the human genome shares with the donors is masked
LIBRARY_BASES = 8_000_000  # most bases of donor sequence that the page carries: beyond it the library is listed without its sequences
TOOLS = ("fastp", "bwa", "bwa-mem2", "samtools")
DOWNLOAD_RETRY_ATTEMPTS = 3
DOWNLOAD_RETRY_WAIT_S = 60.0
SCAN_RETRY_ATTEMPTS = 3
SCAN_RETRY_WAIT_S = 45.0


def _is_transient_download_error(error, *, allow_exhausted=False):
    """Whether a download error is transient; exhausted inner aria2c retries require `allow_exhausted=True`."""
    if isinstance(error, (TimeoutError, ConnectionError, urllib.error.URLError)):
        return True
    if isinstance(error, RuntimeError):
        text = str(error)
        if not allow_exhausted and re.search(r"aria2c failed \(exit \d+\) after \d+ attempts:", text):
            return False
        match = re.search(r"aria2c failed \(exit (\d+)\)", text)
        if match and int(match.group(1)) in fetch.ARIA_TRANSIENT_CODES:
            return True
        if re.search(r"HTTP Error (?:403|408|429|5\d\d)\b", text):
            return True
    return False


_TRANSIENT_REF_OR_NET_RE = re.compile(
    r"reference sequences could not be fetched|connection reset|timed out|timeout"
    r"|failed to call external services|could not resolve host|network is unreachable",
    re.I,
)
_SRA_TOOL_RE = re.compile(r"\b(?:fastq-dump|fasterq-dump|sra-stat|vdb-validate)\b", re.I)


def _is_transient_ref_or_net_error(text):
    """True for transient cSRA reference-fetch or network reset/timeout failures."""
    return bool(text and _TRANSIENT_REF_OR_NET_RE.search(text))


_LR_CODES_RE = re.compile(r"Long-read alignment pipeline failed \(codes \(?(-?\d+),\s*(-?\d+)(?:,\s*(-?\d+))?\)?\)")
_BROKEN_PIPE_CODES = (-13, 141)


def _parse_lr_pipeline_codes(text):
    """Extracts the `(rc1, rc2, rc3)` or `(rc2, rc3)` exit-code tuple from a long-read pipeline error message."""
    m = _LR_CODES_RE.search(text or "")
    if not m:
        return None
    return tuple(int(g) for g in m.groups() if g is not None)


def _is_transient_scan_error(error):
    """Whether a scan error looks like a transient OOM / SIGKILL / pipe-death that may succeed on retry."""
    if isinstance(error, MemoryError):
        return True
    text = failure_text(error)
    codes = _parse_lr_pipeline_codes(text)
    if codes and any(rc in (-9, 137) for rc in codes):
        return True
    return any(marker in text for marker in ("exit code -9", "exit code 137", "reader of the pipes stopped", "Cannot allocate memory"))


_SRA_CRASH_CODES = (-11, 139, -6, 134, -7, 135)
_HARD_NON_SRA_RE = re.compile(
    r"\b(?:no space left on device|disk quota exceeded|enospc|cannot allocate memory|permission denied"
    r"|" + _TRANSIENT_REF_OR_NET_RE.pattern + r")\b",
    re.I,
)
_NON_SRA_FAILURE_RE = re.compile(
    r"(?:" + _HARD_NON_SRA_RE.pattern + r"|\b(?:killed|terminated)\b)",
    re.I,
)
_SRA_CORRUPTION_RE = re.compile(
    r"(?:SIGNAL\s*-\s*Segmentation fault|failed to resolve column|column\s+'READ'"
    r"|\b(?:corrupt(?:ed|ion)?|truncated|crc(?:\s+error)?|checksum\s+(?:mismatch|fail(?:ed|ure)?)"
    r"|invalid\s+(?:sra|vdb|archive|format)|bad\s+header)\b)",
    re.I,
)


def _is_non_sra_failure(text):
    """True for disk-full, quota, OOM, termination, network, permission, or ref-fetch errors (never .sra corruption)."""
    return bool(text and _NON_SRA_FAILURE_RE.search(text))


def _is_sra_failure(error):
    """Positive-signature check for genuine fastq-dump crash or VDB/.sra corruption.

    Only returns True for fatal crash signals (SIGSEGV/SIGABRT/SIGBUS) on fastq-dump itself
    regardless of downstream exit codes, or explicit corruption/VDB markers after excluding
    disk-full, OOM, cancellation, network, timeout, permission, and cSRA ref-fetch errors.
    """
    if isinstance(error, (InterruptedError, MemoryError)):
        return False
    text = failure_text(error)
    if _HARD_NON_SRA_RE.search(text):
        return False
    codes = _parse_lr_pipeline_codes(text)
    if codes is not None:
        if len(codes) == 2:
            return False
        rc1, rc2, rc3 = codes
        if rc1 in _SRA_CRASH_CODES:
            return True
        if rc1 in (0, -9, 137, -13, 141, -15, 143):
            return False
        if rc2 not in (0, *_BROKEN_PIPE_CODES) or rc3 not in (0, *_BROKEN_PIPE_CODES):
            return False
    else:
        if _is_non_sra_failure(text):
            return False
        mc = re.search(r"\bexit code (-?\d+)\b", text)
        if mc and int(mc.group(1)) in _SRA_CRASH_CODES and _SRA_TOOL_RE.search(text):
            return True
    if _is_non_sra_failure(text):
        return False
    return bool(_SRA_CORRUPTION_RE.search(text))


_is_sra_stream_crash = _is_sra_failure
_is_lr_sra_failure = _is_sra_failure


def _progress_pct(note):
    """Extracts a 0..99.9% progress percentage from a stream/stage note like '120 of 500 slices decoded'."""
    if not note:
        return None
    mp = re.search(r"(?<!\.)\b(\d+)\s*(?:of|/)\s*(\d+)\b(?!\.)", note)
    if mp and int(mp.group(2)) > 0:
        return round(min(99.9, 100.0 * int(mp.group(1)) / int(mp.group(2))), 1)
    mp2 = re.search(r"(\d+(?:\.\d+)?)\s*%", note)
    if mp2:
        return round(min(99.9, float(mp2.group(1))), 1)
    return None


@dataclass
class Settings:
    threads: int
    memory_gb: float
    work: Path
    out: Path
    rules: Rules = field(default_factory=Rules)
    calling: Calling = field(default_factory=Calling)
    donor_seed: int = 0  # shortest exact match that starts an alignment to the donor (bwa's own default is 19); 0 chooses it from the size of the donor
    donor_score: int = 20  # lowest alignment score the donor scan reports (bwa's own default is 30)
    recipient_score: int = 20  # the same for the recipient, so that an overhang of 20 to 29 bases on it is found (bwa's own is 30)
    scan_threads: int = 0  # most threads one scan may take; 0 shares the machine between the scans that run at once
    samples_in_flight: int = 0  # samples whose reads are on disk at once; 0 chooses from the threads
    downloads: int = 2  # samples downloaded at once
    source: str = "auto"  # where a run's reads come from: "ena" (the European archive's FASTQ files), "sra" (NCBI's open copy of the SRA, converted here),
    #                       "auto" is "sra" where the European archive gives one connection under 1.5 MB/s and the tools for it are here
    disk_gb: float = 0  # disk the reads of all samples in flight may take; 0 takes most of what is free
    reads: Path | None = None  # a folder for the reads of the samples in flight, in place of each sample's folder under `work`. Best on a disk that gives
    #                            space back when files are deleted: Docker's own disk image grows with what is written to it and never shrinks
    convert: str = "auto"  # how an SRA file becomes reads: "stream" (in slices, through the scan, so that nothing but the SRA file is on disk: see wallaby.stream),
    #                        "files" (fasterq-dump makes gzipped FASTQ files, which takes up to 12 times the SRA file on disk), "auto" streams where the gate runs
    aligner: str = "auto"  # for the donor: "auto" is bwa behind the gate, bwa-mem2 without it. bwa-mem2 can drop a read that is the only one with a
    #                         match in its batch of 512, which behind the gate only the last batch of a file can have, and bwa has no such flaw
    recipient_aligner: str = "auto"  # "auto" is bwa for a genome over 1 GB, whose bwa-mem2 index would need 28 bytes a base to build
    trim: bool = True
    gate: str = "auto"  # "on" starts every scan with the gate (wallaby.gate), "off" without it, "auto" with it where it can run
    archive_dir: Path | None = None  # optional folder to write Wallaby-lossless cleaned .wra.cram archives before deleting raw reads
    archive_floor_gb: float = archive.DEFAULT_FLOOR_GB  # skip archiving (without failing the sample) if free space falls below this floor
    mei_truth_bed: Path | None = None  # optional known germline MEI truth BED for long-read recall calibration
    keep: bool = False  # keep the reads after the scan
    reuse: bool = True  # do not repeat a step whose result from an earlier run still fits

    def __post_init__(self):
        for name in ("threads", "downloads"):
            if getattr(self, name) < 1:
                raise ValueError(f"{name} must be at least 1, not {getattr(self, name)}")
        if self.memory_gb <= 0:
            raise ValueError(f"memory_gb must be more than 0, not {self.memory_gb}")
        for name in ("scan_threads", "samples_in_flight", "disk_gb", "archive_floor_gb"):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} cannot be negative")
        if self.convert not in ("auto", "stream", "files"):
            raise ValueError(f"convert must be auto, stream or files, not {self.convert!r}")

    def resolved(self, samples, gate=False, donor_bases=0):
        """The settings with the automatic ones decided for a dataset of `samples` samples and a donor of `donor_bases` bases."""
        in_flight = self.samples_in_flight or max(2, min(6, self.threads // 8 + 1))
        at_once = max(1, min(in_flight, samples, 4))  # scans that will share the machine
        scan_threads = min(self.threads, self.scan_threads or max(GATE_THREADS if gate else 8, self.threads // at_once))
        disk = self.disk_gb or round(free_gb(self.reads or self.work) * 0.8, 1)
        aligner = self.aligner if self.aligner != "auto" else ("bwa" if gate else "bwa-mem2")
        return replace(self, samples_in_flight=in_flight, scan_threads=scan_threads, disk_gb=disk, aligner=aligner,
                       donor_seed=self.donor_seed or auto_seed(donor_bases))


def auto_seed(donor_bases, share=0.005):
    """The shortest exact match (15 to 31 bases) that lets chance pass no more than `share` of unrelated pairs on to the aligner.

    A pair has about 2 mates x 136 stretches x 2 strands x the donor's bases / 4**k chances to share a stretch of k bases with
    the donor. A virus of 9 kb stays at 15 (half a percent); all the viruses and transposons that are known, some megabases, need 19 or more.
    """
    seed = 15
    while 2 * 136 * 2 * donor_bases / 4 ** seed > share and seed < 31:
        seed += 1
    return seed


def split_threads(threads):
    """Threads for fastp, the aligner and samtools within one scan."""
    fastp = min(16, max(2, round(threads * 0.3)))
    samtools = 2 if threads > 4 else 1
    return fastp, max(1, threads - fastp - samtools), samtools


def digest(*parts):
    """A short fingerprint of what a step is made from: the step is redone when it changes."""
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:20]


def finished(folder, key):
    """What a folder recorded when its work was finished with this key, or None, when the step has to run."""
    mark = Path(folder) / "done.json"
    if mark.exists():
        try:
            found = json.loads(mark.read_text())
        except ValueError:  # cut off by a crash while it was written
            return None
        if found.get("key") == key:
            return found
    return None


def finish(folder, key, **info):
    """Records that a folder's work is complete. The file appears whole or not at all."""
    write_json(Path(folder) / "done.json", {"key": key, **info})


def file_key(*paths):
    return [[str(path), Path(path).stat().st_size, Path(path).stat().st_mtime_ns] for path in paths]


def _lr_file_fingerprint(path):
    """Stable content fingerprint (name, size, sha256 of first/last 64 KiB) immune to mount mtime drift."""
    p = Path(path)
    size = p.stat().st_size
    h = hashlib.sha256()
    chunk = 65536
    with p.open("rb") as fh:
        h.update(fh.read(chunk))
        if size > chunk:
            fh.seek(max(0, size - chunk))
            h.update(fh.read(chunk))
    return [p.name, size, h.hexdigest()]


def fasta_sequences(path):
    """{name: sequence} of a small FASTA file, plain or gzipped."""
    sequences, name = {}, None
    with open_text(path) as file:
        for line in file:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            elif name:
                sequences[name].append(line.strip())
    return {name: "".join(parts) for name, parts in sequences.items()}


def fasta_lengths(path):
    """{name: length} of each sequence in a small FASTA file."""
    return {name: len(sequence) for name, sequence in fasta_sequences(path).items()}


def write_extended(source, destination, padding=500, only=None):
    """Copies a small FASTA file with the first bases of each circular sequence repeated at its end.

    Reads that run over the end of a circular genome and on to its start then match in one piece. `only` names the
    sequences that are circular; the others are copied as they are, and None means all of them.
    """
    with open(destination, "w") as file:
        for name, sequence in fasta_sequences(source).items():
            extra = sequence[:padding] if only is None or name in only else ""
            file.write(f">{name}\n{sequence + extra}\n")


def check_fasta(path):
    """Fails with the reason when a genome file is not a FASTA file, before anything is made from it."""
    try:
        with open_text(path) as file:
            first = file.readline()
    except (OSError, EOFError, UnicodeDecodeError) as error:
        raise StageError(f"{path} cannot be read as a text file: {error}") from error
    if not first.startswith(">"):
        raise StageError(f"{path} does not look like a FASTA file: it should start with a line beginning with '>'")


def estimated_bases(path):
    """Bases in a genome file, judged from its size, as a gzipped one is not read to count them."""
    path = Path(path)
    return path.stat().st_size * (3.3 if path.suffix == ".gz" else 1)


class Index:
    """The aligner's index of one genome, built once and kept for later runs."""

    def __init__(self, fasta, cache, aligner, circular=False):
        fasta = Path(fasta)
        stamped = f"{fasta.resolve()}-{fasta.stat().st_size}-{fasta.stat().st_mtime_ns}-{aligner}-{circular}"
        self.folder = Path(cache) / f"{fasta.name.split('.')[0]}-{hashlib.sha1(stamped.encode()).hexdigest()[:10]}"
        self.fasta, self.aligner, self.circular = fasta, aligner, circular
        self.prefix = self.folder / fasta.name.removesuffix(".gz")

    @property
    def finished(self):
        return (self.folder / "done").exists()

    def memory_needed_gb(self):
        """Memory to build the index: bwa-mem2 needs about 28 bytes a base, bwa about 1.2 and some to spare."""
        bases = estimated_bases(self.fasta) / 1e9
        return 28 * bases if self.aligner == "bwa-mem2" else 2 + 1.2 * bases

    def check(self, budget):
        """Fails now, with the reason, if this index could not be built within the memory of the run."""
        needed = self.memory_needed_gb()
        if not self.finished and needed > budget.memory_gb:
            raise StageError(f"indexing {self.fasta.name} with {self.aligner} needs about {needed:.0f} GB, more than the "
                             f"{budget.memory_gb:.0f} GB this run may use. For a genome this size use bwa, which needs far less.")

    async def build(self, budget, settings):
        """Builds the index if it is missing, as a job in the schedule."""
        if self.finished:
            return self
        self.check(budget)
        self.folder.mkdir(parents=True, exist_ok=True)
        async with budget.reserve(f"index {self.fasta.stem}", least=1, most=1, memory_gb=max(2, self.memory_needed_gb())):
            if self.circular:
                write_extended(self.fasta, self.prefix, only=None if self.circular is True else set(self.circular))
            elif self.fasta.suffix == ".gz":  # the aligners need the plain text
                def _gunzip():
                    with gzip.open(self.fasta, "rb") as src, open(self.prefix, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                await asyncio.to_thread(_gunzip)
            elif not self.prefix.exists():
                self.prefix.symlink_to(self.fasta.resolve())
            await run_chain([["samtools", "faidx", self.prefix]], self.folder / "faidx.log", "samtools faidx")
            tool = ["bwa-mem2", "index"] if self.aligner == "bwa-mem2" else ["bwa", "index"]
            await run_chain([[*tool, self.prefix]], self.folder / "index.log", f"{tool[0]} index")
        (self.folder / "done").write_text("")
        return self

    def size_gb(self):
        """What the aligner loads: the index files, without the genome's own copy or sibling minimap2 indexes."""
        return sum(each.stat().st_size for each in self.folder.iterdir()
                   if each.is_file() and not each.is_symlink() and each != self.prefix
                   and each.suffix not in (".fai", ".log", ".mmi", ".done", ".tmp")
                   and ".mmi." not in each.name) / 1e9

    def chromosomes(self):
        """[(name, length)] from the index's .fai file."""
        return [(line.split("\t")[0], int(line.split("\t")[1])) for line in Path(f"{self.prefix}.fai").read_text().splitlines()]


def aligner_command(aligner, threads, prefix, seed=None, score=None):
    """bwa mem reading interleaved pairs from stdin. `seed` is its shortest exact match, `score` the least it reports."""
    tool = "bwa-mem2" if aligner == "bwa-mem2" else "bwa"
    options = (["-k", seed] if seed else []) + (["-T", score] if score else [])
    return [tool, "mem", "-t", threads, "-p", "-Y", "-K", BATCH, *options, prefix, "-"]


def gate_usable():
    """Whether the gate can run here: numba's compiler and the ISA-L library it unpacks gzip with are both present."""
    if importlib.util.find_spec("llvmlite") is None or importlib.util.find_spec("numba") is None:
        return False
    try:
        ctypes.CDLL("libisal.so.2")
    except OSError:
        return False
    return True


def gate_threads(granted):
    """Threads for the gate, fastp, the aligner and samtools in a scan that starts with the gate."""
    unpacking = 4 if granted >= 6 else 2 if granted >= 3 else 1
    return unpacking, 1, max(1, granted - unpacking - 2), 1


def told(report, first_file):
    """What fastp must be told when it reads from a pipe, where it finds neither adapters nor the kind of instrument:
    the adapters that it found in the first pairs, and poly-G trimming for instruments that read G where there is no signal."""
    found = json.loads(Path(report).read_text())["adapter_cutting"]
    with open_text(first_file) as file:
        options = ["--trim_poly_g"] if file.readline().startswith(TWO_COLOURS) else []
    for option, name in (("--adapter_sequence", "read1_adapter_sequence"), ("--adapter_sequence_r2", "read2_adapter_sequence")):
        if re.fullmatch("[ACGT]+", found.get(name, "")):
            options += [option, found[name]]
    return options


def check_scan_log(log, name):
    """fastp ignores the reads of the longer of two files that differ in length, and says so only in its log."""
    size = Path(log).stat().st_size
    with open(log, "rb") as file:
        file.seek(max(0, size - 5_000_000))
        text = file.read().decode(errors="replace")
    if "different read numbers" in text:
        raise StageError(f"the two read files of {name} do not hold the same number of reads, so they are not a matched "
                         "pair: fastp would ignore the extra reads of the longer one")


def scan_memory_gb(gate=False, donor_bases=0):
    """RAM reservation for one scan, scaling dynamically for large GPU/CPU gate tables (e.g. 125 Mb screen_v5 -> ~8.5 GB)."""
    if not gate:
        return SCAN_GB
    if donor_bases <= 20_000_000:
        return GATE_GB
    bits = max(8, math.ceil(math.log2(max(1, 2 * donor_bases))))
    table_gb = (24 * (1 << bits)) / 1e9
    return max(GATE_GB, round(table_gb + 3.5, 1))


async def scan(name, mates, donor, budget, settings, folder, key, gate=False, feed=None, donor_bases=0, gate_sem=None, mm2_index=None, on_start=None):
    """Trims and checks the reads, aligns them to the donor, keeps the pairs with a mate on it.

    With the gate the reads are first looked at as they are, and only the pairs that share a stretch with the donor are trimmed and
    aligned, so fastp and the aligner see about 1 pair in 200. The gate also counts the whole sample, which fastp then cannot.

    With a `feed` (wallaby.stream) the reads are not files: `mates` are its named pipes, and the scan's threads are lent to the decoders that fill them,
    so that the file is turned into reads as the gate reads them. Only the first slice is a file, for the first look.
    """
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "done.json").unlink(missing_ok=True)  # an earlier attempt that did not finish is not a finished one
    slim = TRIM if settings.trim else NO_TRIM
    mem_gb = scan_memory_gb(gate=gate, donor_bases=donor_bases)
    from contextlib import nullcontext
    gate_lock = gate_sem if (gate and gate_sem is not None) else nullcontext()
    auto_trim = None
    async with gate_lock, budget.reserve("scan", name, least=min(4 if gate else 8, settings.scan_threads), most=settings.scan_threads,
                                         memory_gb=min(mem_gb, budget.memory_gb)) as granted:
        if on_start is not None:
            on_start()
        try:
            first_files = await feed.start(granted) if feed else mates  # the files that fastp looks at first
            if settings.trim and mm2_index:
                auto_trim = await archive.detect_clip_async(
                    first_files[0], first_files[1], mm2_index, threads=min(4, max(1, granted // 2))
                )
            trim_front = archive.trim_front_flags(auto_trim)
            if gate:
                reading, trimming, aligning, writing = gate_threads(granted)
                first = ["fastp", "-i", first_files[0], "-I", first_files[1], "--reads_to_process", FIRST, "--thread", max(2, reading), "--json",
                         folder / "fastp.json", "--html", "/dev/null", *TRIM]
                await run_chain([first], folder / "first.log", f"first look at the reads of {name}")
                extra = told(folder / "fastp.json", first_files[0]) if settings.trim else []
                kept = [each for each in slim if each != "--detect_adapter_for_pe"]
                commands = [
                    [sys.executable, "-m", "wallaby.gate", mates[0], mates[1], "--donor", donor.prefix, "-k", settings.donor_seed,
                     "--threads", reading, "--out", "-", "--stats", folder / "gate.json"],
                    ["fastp", "--stdin", "--interleaved_in", "--stdout", "--thread", trimming, "--dont_eval_duplication", "--json",
                     "/dev/null", "--html", "/dev/null", *extra, *trim_front, *kept]]
            else:
                trimming, aligning, writing = split_threads(granted)
                commands = [["fastp", "-i", mates[0], "-I", mates[1], "--stdout", "--thread", trimming, "--json", folder / "fastp.json",
                             "--html", "/dev/null", *trim_front, *slim]]
            stages = await run_chain([
                *commands,
                aligner_command(settings.aligner, aligning, donor.prefix, settings.donor_seed, settings.donor_score),
                ["samtools", "view", "-@", writing, "-b", "-1", "-G", "12", "-o", folder / "donor_hits.bam", "-"],
            ], folder / "scan.log", f"scan of {name}")
            if feed:
                streamed = await feed.finish()
                counted = json.loads((folder / "gate.json").read_text())["pairs"]
                if counted != streamed["pairs"]:
                    raise StageError(f"{name}: {streamed['pairs']:,} pairs were converted and the gate counted {counted:,}")
        except BaseException as error:
            problem = feed.problem() if feed else None
            if feed:
                await feed.abort()
            if problem and isinstance(error, Exception) and not isinstance(error, asyncio.CancelledError):
                raise StageError(f"the reads of {name} could not be streamed: {problem}") from error  # that, and not the reader's complaint of a cut stream
            raise
    if not gate:
        check_scan_log(folder / "scan.log", name)
    profile = [each.summary() for each in stages]
    finish(folder, key, stages=profile, gate=gate, auto_trim=(list(auto_trim) if auto_trim is not None else None))
    return folder / "donor_hits.bam", folder / ("gate.json" if gate else "fastp.json"), profile


async def flagstat(bam):
    """What a BAM file holds: {records, primary, paired}, where paired counts the primary records that are one of a pair."""
    process = await asyncio.create_subprocess_exec("samtools", "flagstat", "-@", "2", "-O", "json", str(bam),
                                                   stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE)
    out, error = await process.communicate()
    if process.returncode:
        raise StageError(f"samtools flagstat failed on {Path(bam).name}: {error.decode(errors='replace')[-300:]}")
    counts = json.loads(out)["QC-passed reads"]
    return {"records": counts["total"], "primary": counts["primary"], "paired": counts["paired in sequencing"]}


def check_pairing(name, counts):
    """bwa pairs reads by name. When the two files name a pair's reads differently it aligns every read alone, and
    the scan would then keep every read as if it were a hit."""
    unpaired = counts["primary"] - counts["paired"]
    if counts["primary"] and unpaired > 0.005 * counts["primary"]:
        raise StageError(f"{unpaired:,} of the {counts['primary']:,} reads kept for {name} are not part of a pair. bwa "
                         "pairs reads by name, so the two files must name the two reads of a pair alike (a /1 and /2 at "
                         "the end is fine) and list the pairs in the same order.")
    return unpaired


async def align_recipient(name, hits, recipient, budget, settings, folder, key):
    """Aligns the pairs kept by the scan to the recipient, in the same order."""
    folder.mkdir(parents=True, exist_ok=True)
    done = finished(folder, key) if settings.reuse else None
    if done:
        return folder / "recipient_hits.bam", done.get("stages", [])
    (folder / "done.json").unlink(missing_ok=True)
    needed = recipient.size_gb() * 1.1 + 1
    # bwa against a human genome takes about a millisecond a read a thread, and a sample with a virus in it by the hundred copies sends millions of reads here:
    # take every thread that is free (the budget gives what the others leave), not half of them
    async with budget.reserve("recipient", name, least=min(4, settings.threads), most=settings.threads,
                              memory_gb=min(needed, budget.memory_gb)) as granted:
        samtools = 2 if granted > 4 else 1
        stages = await run_chain([
            ["samtools", "fastq", "-@", samtools, "-F", "0x900", hits],
            aligner_command(recipient.aligner, max(1, granted - 2 * samtools), recipient.prefix, score=settings.recipient_score),
            ["samtools", "view", "-@", samtools, "-b", "-1", "-o", folder / "recipient_hits.bam", "-"],
        ], folder / "recipient.log", f"recipient alignment of {name}")
    profile = [each.summary() for each in stages]
    finish(folder, key, stages=profile)
    return folder / "recipient_hits.bam", profile


def donor_depth(bam, circular, size=DEPTH_BIN, keep=25):
    """The mean depth of the reads aligned to the donor, for each `size` bases of each of its sequences, for drawing:
    {bin, mean, contigs: [{name, length, reads, strong, mean}]}, where `mean` is all the sequences one after the other and `strong` counts the reads
    that score PRESENCE_SCORE or more.

    A circular sequence is aligned with its first bases repeated at the end, so the depth there is folded back.
    """
    import numpy as np
    import pysam

    real = dict(circular)
    with pysam.AlignmentFile(str(bam)) as file:
        names = list(file.references)
        lengths = {name: real.get(name, length) for name, length in zip(file.references, file.lengths)}
        change = {name: np.zeros(lengths[name] + 1) for name in names}
        reads = dict.fromkeys(names, 0)
        strong = dict.fromkeys(names, 0)
        for read in file.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.reference_name not in change:
                continue
            name, length = read.reference_name, lengths[read.reference_name]
            begin, end = read.reference_start, read.reference_end
            pieces = [(begin, end)]
            if end > length:  # runs on past the end of a circular sequence
                pieces = [(begin, length), (0, end - length)] if begin < length else [(begin - length, end - length)]
            reads[name] += 1
            if read.has_tag("AS") and read.get_tag("AS") >= PRESENCE_SCORE:
                strong[name] += 1
            for left, right in pieces:
                change[name][left] += 1
                change[name][min(right, length)] -= 1
    contigs, joined = [], []
    crowded = len(names) > 50  # a screen of very many sequences: only those with reads are listed, and only the busiest keep their depth
    busiest = set(sorted(names, key=lambda name: -reads[name])[:keep]) if crowded else set(names)
    for name in names:
        if crowded and not reads[name]:
            continue
        means = []
        if name in busiest:
            depth = np.cumsum(change[name])[:lengths[name]]
            bins = -(-lengths[name] // size)
            padded = np.zeros(bins * size)
            padded[:lengths[name]] = depth
            means = [round(float(each), 2) for each in padded.reshape(bins, size).mean(axis=1)]
        contigs.append({"name": name, "length": lengths[name], "reads": reads[name], "strong": strong[name], "mean": means})
        joined += means
    if len(contigs) > 1:
        return {"bin": size, "contigs": contigs}
    return {"bin": size, "mean": joined, "contigs": contigs}


def analyse(name, donor_bam, recipient_bam, rules, calling):
    """Evidence, loci and the donor's depth for one sample. Runs in a worker process."""
    evidence, totals = read_evidence(name, donor_bam, recipient_bam, rules)
    loci = find_loci(evidence, calling)
    totals["passing"] = sum(each.passes for each in evidence)
    totals["alone"] = alone_fragments(evidence, calling)
    return loci, totals, donor_depth(donor_bam, rules.circular)


def read_gate_quality(path):
    """The figures of a whole sample from the gate's statistics: counts are exact, the rest is measured on a sample of the reads.
    The insert size is that of the first 200,000 pairs, which fastp read as files."""
    stats = json.loads(Path(path).read_text())
    first = Path(path).with_name("fastp.json")
    insert = json.loads(first.read_text())["insert_size"]["peak"] if first.exists() else None
    return {
        "sequenced": stats["pairs"], "trimmed": None, "mean_length": [stats["mean_length"][0], None],
        "gc": stats["gc"], "q30": stats["q30"], "duplication": stats["duplication"], "insert_peak": insert, "adapter_trimmed": None,
        "quality": [{"mate": mate, "trimmed": False, "points": [[cycle + 1, value] for cycle, value in enumerate(curve)]}
                    for mate, curve in enumerate(stats["quality"], 1)],
        "gate": {"k": stats["k"], "passed": stats["passed"], "expected_by_chance": stats["expected_by_chance"]},
    }


def read_quality(path):
    """Counts and per-base mean quality from fastp's JSON report, or from the gate's when the scan began with it."""
    if Path(path).name == "gate.json":
        return read_gate_quality(path)
    report = json.loads(Path(path).read_text())
    before, after = report["summary"]["before_filtering"], report["summary"]["after_filtering"]
    first, second = (report.get(f"read{mate}_before_filtering", {}).get("total_reads") for mate in (1, 2))
    if first != second:
        raise StageError(f"mate 1 has {first or 0:,} reads and mate 2 has {second or 0:,}: the files are not a matched pair")
    curves = []
    for mate in (1, 2):
        for trimmed, side in ((False, "before"), (True, "after")):
            found = report.get(f"read{mate}_{side}_filtering")
            if found:
                mean = found["quality_curves"]["mean"]
                curves.append({"mate": mate, "trimmed": trimmed,
                               "points": [[at + 1, round(value, 1)] for at, value in enumerate(mean)]})
    return {
        "sequenced": before["total_reads"] // 2, "trimmed": after["total_reads"] // 2,
        "mean_length": [before["read1_mean_length"], after["read1_mean_length"]],
        "gc": round(before["gc_content"], 4), "q30": round(before["q30_rate"], 4),
        "duplication": round(report["duplication"]["rate"], 4),
        "insert_peak": report["insert_size"]["peak"],
        "adapter_trimmed": report["adapter_cutting"]["adapter_trimmed_reads"] // 2,
        "quality": curves,
        "fastp": report["summary"]["fastp_version"],
    }


def failure_text(error):
    """What to show for a failed sample: a step's own message, or the kind of error and its message."""
    return str(error) if isinstance(error, StageError) else f"{type(error).__name__}: {error}"


class Run:
    """One run of a dataset: its settings, its schedule, and a record of how each sample is getting on."""

    def __init__(self, dataset, settings, budget, pool=None, genes=None, repeats=None):
        self.dataset, self.budget, self.pool, self.genes, self.repeats = dataset, budget, pool, genes, repeats
        self.gate = settings.gate == "on" or (settings.gate == "auto" and gate_usable())
        self.donor_bases = sum(fasta_lengths(dataset.donor).values())
        if settings.donor_seed == 0 and getattr(dataset, "donor_seed", 0):
            settings = replace(settings, donor_seed=dataset.donor_seed)
        self.settings = settings.resolved(len(dataset.samples), self.gate, self.donor_bases)
        # an SRA file is streamed through the scan, not converted to files, where the gate runs (it reads plain text from a pipe) and the tools are here
        self.streaming = self.settings.convert != "files" and self.gate and stream.usable() and fetch.stream_usable()
        self.donor_name = dataset.donor_title or genome_name(dataset.donor)
        self.recipient_name = dataset.recipient_title or genome_name(dataset.recipient)
        self.donor_length, self.chromosomes, self.contigs, self.library = 0, [], [], []
        self.donor_genes = read_gene_track(dataset.donor_annotation)
        self.status = {sample.name: {"stage": "waiting"} for sample in dataset.samples}
        self.results = {}  # finished samples, by name
        self.failures = {}
        self.warnings = []
        self._earlier = None  # the run record already on disk, read once, for a run that redoes nothing
        self._external_meta = None  # cached datasets/sample_metadata.json loaded once per Run
        self._source = None  # "ena" or "sra", decided once for the whole run
        self.sra = {}  # {accession: bytes of its SRA file} for the runs that are fetched that way
        self.begun = time.monotonic()
        self.on_change = None  # called with a sample's name and its result, or None when it failed
        self.space = Space(self.settings.disk_gb, self.settings.samples_in_flight)
        self.downloads = asyncio.Semaphore(self.settings.downloads)
        if self.gate and self.donor_bases > 40_000_000:
            if self.budget.memory_gb > 24:
                self.heavy_sem = None
                self.gate_sem = asyncio.Semaphore(1)
                from . import parabricks
                allow_two = self.budget.memory_gb >= 40 or (self.budget.memory_gb >= 36 and parabricks.parabricks_available())
                self.archive_sem = asyncio.Semaphore(2 if allow_two else 1)
            else:
                self.heavy_sem = asyncio.Semaphore(1)
                self.archive_sem = self.heavy_sem
                self.gate_sem = self.heavy_sem
        else:
            self.heavy_sem = None
            from . import parabricks
            allow_two = self.budget.memory_gb >= 40 or (self.budget.memory_gb >= 36 and parabricks.parabricks_available())
            self.archive_sem = asyncio.Semaphore(2 if allow_two else 1)
            self.gate_sem = None
        self._mm2_lock = asyncio.Lock()
        self.lookups = asyncio.Semaphore(8)  # questions to the archive at once
        self.files = {}  # the archive's list of files for each run, once asked
        self.tools = package_versions(TOOLS)

    def stage(self, name, stage, **more):
        prev = self.status.get(name)
        since = prev["since"] if (prev and prev.get("stage") == stage and "since" in prev) else round(time.monotonic() - self.begun, 1)
        self.status[name] = {"stage": stage, "since": since, **more}

    def earlier_run(self):
        """The record, in the results already on disk, of the run that did the work: {jobs, telemetry, usage}, or None."""
        if self._earlier is None:
            self._earlier = False
            try:
                document = json.loads((self.settings.out / "results.json").read_text(encoding="utf-8"))
                if document["meta"].get("dataset") == self.dataset.name and document["run"].get("jobs"):
                    self._earlier = {key: document["run"][key] for key in ("jobs", "telemetry", "usage")}
            except (OSError, ValueError, KeyError, TypeError):
                pass
        return self._earlier or None

    def findings(self, telemetry, versions, machine):
        """What the run has found so far, with how it used the machine. Copies what is still changing, so that the
        document can be built in another thread. A run that redid nothing (every sample was already finished) keeps the
        record of the run that did the work, so that asking for the page again does not replace it with an empty one."""
        jobs = [dict(job) for job in self.budget.jobs]
        earlier = self.earlier_run() if not jobs and self.results and len(self.results) == len(self.dataset.samples) else None
        span = (min((job["start"] for job in jobs), default=0), max((job["end"] or 0 for job in jobs), default=0))
        settings = self.settings
        sample_meta = {}
        if self._external_meta is None:
            meta_file = Path(__file__).resolve().parent.parent / "datasets" / "sample_metadata.json"
            if meta_file.exists():
                try:
                    self._external_meta = json.loads(meta_file.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    self._external_meta = {}
            else:
                self._external_meta = {}
        external_meta = self._external_meta
        for each in self.dataset.samples:
            merged = dict(external_meta.get(each.accession or each.name) or external_meta.get(each.name) or {})
            if each.study:
                merged["study"] = each.study
            if each.note:
                merged["description"] = each.note
            if each.modality and each.modality != "bulk":
                merged.setdefault("modality", each.modality)
            if each.wga:
                merged["wga"] = True
            if each.tissue_context:
                merged.setdefault("tissue_context", each.tissue_context)
            if merged:
                sample_meta[each.name] = merged
        from .scheduler import read_cgroup_memory
        cg = read_cgroup_memory()
        mem_limit_gb = round(cg["limit_gb"], 1) if cg and cg.get("limit_gb") else settings.memory_gb
        return Findings(
            dataset=self.dataset.name, samples=[each.name for each in self.dataset.samples], results=dict(self.results),
            donor_name=self.donor_name, donor_length=self.donor_length, donor_genes=self.donor_genes,
            recipient_name=self.recipient_name, chromosomes=list(self.chromosomes), calling=settings.calling,
            status={name: dict(each) for name, each in self.status.items()}, failures=dict(self.failures), genes=self.genes,
            settings={"threads": settings.threads, "memory_gb": settings.memory_gb, "memory_limit_gb": mem_limit_gb,
                      "aligner": settings.aligner,
                      "scan_threads": settings.scan_threads, "samples_in_flight": settings.samples_in_flight,
                      "downloads": settings.downloads, "disk_gb": settings.disk_gb, "gate": self.gate},
            jobs=earlier["jobs"] if earlier else jobs, series=earlier["telemetry"] if earlier else telemetry.series(),
            usage=earlier["usage"] if earlier else telemetry.summary(*span), versions=versions, machine=machine,
            library=self.dataset.library, warnings=list(self.warnings), circular=bool(self.dataset.donor_circular),
            contigs=[dict(each) for each in self.contigs], donor_library=self.library,
            sample_meta=sample_meta, repeats=self.repeats, cohort_target=self.dataset.cohort_target,
            dataset_title=self.dataset.dataset_title,
            cohort_plan=getattr(self.dataset, "cohort_plan", None),
            archive_dir=settings.archive_dir)

    def keys(self, sample, donor, recipient):
        """What each step of a sample is made from. A step is redone when its key is not the one it was stamped with."""
        settings = self.settings
        source = sample.accession or file_key(*sample.fastq)
        scan_key = digest("scan", SCHEMA, source, donor.folder.name, settings.trim, settings.aligner, settings.donor_seed,
                          settings.donor_score, BATCH, TRIM if settings.trim else NO_TRIM, self.tools, self.gate and GATE)
        recipient_key = digest("recipient", SCHEMA, scan_key, recipient.folder.name, recipient.aligner,
                               settings.recipient_score, BATCH, self.tools)
        evidence_key = digest("evidence", SCHEMA, EVIDENCE, recipient_key, asdict(settings.rules), asdict(settings.calling))
        return {"scan": scan_key, "recipient": recipient_key, "evidence": evidence_key}

    async def size_of(self, sample):
        """Gigabytes of disk the reads of a sample take while they wait for their scan."""
        if sample.accession:
            async with self.lookups:
                if sample.accession not in self.files:
                    self.files[sample.accession] = await fetch.file_report(sample.accession)
            files = self.files[sample.accession]
            if await self.source_of(sample) == "sra":
                self.sra[sample.accession] = await fetch.sra_bytes(sample.accession)
                if self.sra[sample.accession]:
                    if self.streaming:
                        return self.sra[sample.accession] * STREAM_HOLD / 1e9 + STREAM_MARGIN_GB  # the file, which is all that stays on disk
                    return self.sra[sample.accession] * fetch.SRA_PEAK / 1e9  # the most the conversion holds at once
            if files:
                return sum(size for _, _, size in files) / 1e9 * 1.02
            return sample.bytes / 1e9 if sample.bytes else UNKNOWN_GB
        if len(sample.fastq) == 1:  # an archive that is unpacked, to roughly four times its size
            return Path(sample.fastq[0]).stat().st_size * 4 / 1e9
        return 0.0

    async def source_of(self, sample):
        """"ena" or "sra": where the reads of this run come from. Decided once, from the setting or from how fast the European archive is."""
        if self._source is None:
            wanted = self.settings.source
            if wanted == "auto":
                files = self.files.get(sample.accession)
                if not files:
                    return "ena"
                slow = await fetch.ena_is_slow(files)
                wanted = "sra" if slow and (self.streaming or fetch.sra_usable()) else "ena"
                if wanted == "sra":
                    print("the European archive is slow from here: reads are fetched as SRA files from NCBI's open copy and "
                          + ("streamed through the scan" if self.streaming else "converted"))
            elif wanted == "sra" and not (self.streaming or fetch.sra_usable()):
                raise StageError("reads are to be fetched from NCBI's copy of the SRA, but aria2c, vdb-validate, fasterq-dump or pigz is missing")
            self._source = wanted
        return self._source

    def owns_reads(self, sample):
        """Whether the reads are copies made for this run, and so may be deleted, rather than the user's own files."""
        return bool(sample.accession) or len(sample.fastq) == 1

    def reads_folder(self, sample, scratch):
        """Where the reads of a sample are put: a folder of its own under the run's `reads` folder, or under the sample's scratch folder."""
        return self.settings.reads / self.dataset.name / sample.name if self.settings.reads else scratch / "reads"

    def _set_job_pct(self, sample_name, kind, pct):
        if pct is None:
            return
        for job in reversed(self.budget.jobs):
            if job.get("sample") == sample_name and job.get("job", "").split(" ")[0] == kind and job.get("end") is None:
                job["pct"] = round(min(100.0, max(0.0, float(pct))), 1)
                break

    async def _download_with_retry(self, sample, folder, expected_b, fetch_fn, size, *, note_prefix=""):
        """Runs a download coroutine under `self.downloads` + `budget.track('download')` with resume-aware progress & transient retries."""
        folder = Path(folder)

        async def dl_ticker():
            while True:
                await asyncio.sleep(2.0)
                done_b, ctrl_tot = fetch.downloaded_bytes(folder)
                denom = max(ctrl_tot, expected_b)
                if denom > 0:
                    pct = round(min(99.9, 100.0 * done_b / denom), 1)
                    self.stage(sample.name, "reading", note=f"{note_prefix}{done_b / 1e9:.1f}/{denom / 1e9:.1f} GB", pct=pct)
                    self._set_job_pct(sample.name, "download", pct)

        for dl_attempt in range(1, DOWNLOAD_RETRY_ATTEMPTS + 1):
            try:
                async with self.downloads, self.budget.track("download", sample.name, gb=round(size, 2)):
                    done_b, ctrl_tot = fetch.downloaded_bytes(folder)
                    denom = max(ctrl_tot, expected_b)
                    init_pct = round(min(99.9, 100.0 * done_b / denom), 1) if denom > 0 else 0.0
                    self.stage(sample.name, "reading", note=f"{note_prefix}{done_b / 1e9:.1f}/{denom / 1e9:.1f} GB", pct=init_pct)
                    self._set_job_pct(sample.name, "download", init_pct)
                    ticker = asyncio.create_task(dl_ticker())
                    try:
                        return await fetch_fn()
                    finally:
                        ticker.cancel()
            except Exception as error:
                if dl_attempt >= DOWNLOAD_RETRY_ATTEMPTS or not _is_transient_download_error(error):
                    raise
                wait_s = DOWNLOAD_RETRY_WAIT_S * dl_attempt
                label = note_prefix.strip() or "download"
                print(
                    f"  {sample.name}: transient {label} error ({failure_text(error)[:160]}); "
                    f"retrying ({dl_attempt + 1}/{DOWNLOAD_RETRY_ATTEMPTS}) in {wait_s:.0f}s",
                    file=sys.stderr, flush=True,
                )
                self.stage(sample.name, "waiting", note=f"retrying {label} ({dl_attempt + 1}/{DOWNLOAD_RETRY_ATTEMPTS})")
                await asyncio.sleep(wait_s)

    async def reads(self, sample, scratch, size):
        """Paths of the mates, downloading or unpacking them when needed. For an SRA file that is streamed through the scan: the file, as fetch.Streamed."""
        folder = self.reads_folder(sample, scratch)
        if sample.accession:
            if (
                folder.exists()
                and not (folder / f"{sample.accession}.sra").exists()
                and (any(folder.glob("*.fastq.gz")) or any(folder.glob("*.fastq.gz.aria2")))
            ):
                ena_files = self.files.get(sample.accession) or await fetch.file_report(sample.accession)
                if ena_files:
                    return await self._download_ena_fallback(sample, folder, ena_files, size)
            expected_b = (
                self.sra.get(sample.accession)
                or sum(sz for _, _, sz in (self.files.get(sample.accession) or ()))
                or int(sample.bytes or 0)
                or int(size * 1e9)
            )

            async def _fetch():
                if self.sra.get(sample.accession):
                    if self.streaming:
                        return fetch.Streamed(await fetch.download_sra(sample.accession, folder, validate=False))
                    return await fetch.fetch_run_sra(sample.accession, folder, threads=max(2, min(8, self.settings.threads // 2)))
                return await fetch.fetch_run(sample.accession, folder, files=self.files.get(sample.accession))

            return await self._download_with_retry(sample, folder, expected_b, _fetch, size)
        if len(sample.fastq) == 1:
            async with self.budget.reserve("unpack", sample.name, least=1, memory_gb=0.5, gb=round(size, 2)):
                self.stage(sample.name, "reading", note="unpacking")
                return await fetch.unpack(sample.fastq[0], folder)
        return sample.fastq

    @staticmethod
    def _existing_raw_source(accession, folder, expected_sra=None):
        """Returns a complete local raw read source (`Streamed(sra)` or paired `(r1, r2)` FASTQs) in `folder`, or None."""
        folder = Path(folder)
        if not folder.exists():
            return None
        if accession:
            sra_path = folder / f"{accession}.sra"
            if fetch.file_complete(sra_path, expected=expected_sra if expected_sra and expected_sra > 0 else None, unlink_sparse=False):
                return fetch.Streamed(sra_path)
            r1 = folder / f"{accession}_1.fastq.gz"
            r2 = folder / f"{accession}_2.fastq.gz"
            if fetch.file_complete(r1, unlink_sparse=False) and fetch.file_complete(r2, unlink_sparse=False):
                return (r1, r2)
        fqs = sorted(p for p in folder.iterdir() if p.is_file() and p.name.endswith(".fastq.gz"))
        r1s = [p for p in fqs if fetch.FIRST.search(p.name)]
        r2s = [p for p in fqs if fetch.SECOND.search(p.name)]
        if len(r1s) == 1 and len(r2s) == 1:
            if fetch.file_complete(r1s[0], unlink_sparse=False) and fetch.file_complete(r2s[0], unlink_sparse=False):
                return (r1s[0], r2s[0])
        return None

    def _record_archive_status(self, name, status):
        if not hasattr(self, "_archive_status"):
            self._archive_status = {}
        self._archive_status[name] = status

    async def _prefetch_csra_refs(self, name, raw_path, *, best_effort=False):
        """Prefetches remote cSRA reference sequences under `self.downloads` before holding compute/RAM slots."""
        if Path(raw_path).suffix.lower() != ".sra":
            return
        try:
            _, _, csra_refs = await stream.stats(raw_path)
        except StageError:
            if best_effort:
                return
            raise
        if csra_refs:
            async with self.downloads, self.budget.track("download", name, gb=0.0):
                self.stage(name, "reading", note=f"fetching {len(csra_refs)} cSRA ref(s)", pct=0.0)
                await stream.fetch_references(csra_refs, Path(raw_path).parent)

    async def _download_lr_ena(self, sample, folder, ena_files, raw_gb, size, *, before_download=None):
        """Validates single-file ENA delivery for a long-read run, then runs `before_download` and fetches it."""
        single = fetch.select_single_ena_file(ena_files, sample.accession)
        if single is None:
            return None
        url, md5, fsize = single
        if before_download is not None:
            before_download(url)
        return await self._download_with_retry(
            sample, folder, int(fsize or 0) or int(raw_gb * 1e9),
            lambda: fetch.fetch_file(url, md5, fsize, folder, 8),
            size, note_prefix="ENA fallback ",
        )

    async def maybe_archive(self, sample, raw_source, recipient, scratch, report_path, size, *, auto_trim=None):
        """Archive a Wallaby-lossless cleaned .wra.cram for `sample`, recording explicit archive_status and warning on failure."""
        name = sample.name
        archive_dir = self.settings.archive_dir
        if not archive_dir:
            return []
        if await archive.already_archived_async(archive_dir, name):
            self._record_archive_status(name, "ok")
            return []
        try:
            if isinstance(raw_source, fetch.Streamed):
                await self._prefetch_csra_refs(name, raw_source.sra)
            self.stage(name, "waiting", note="waiting for human-align slot")
            await recipient.ready
            async with self.archive_sem:
                mm2_index = await archive.ensure_mm2_index(recipient.prefix, self.budget, self._mm2_lock)
                src_bytes = self.sra.get(sample.accession) or int(sample.bytes or 0)
                summary = await archive.archive_sample(
                    name, raw_source, recipient.prefix, mm2_index, archive_dir, self.settings.work,
                    scratch / "scan", report_path, self.budget, self.settings,
                    trim=self.settings.trim, floor_gb=self.settings.archive_floor_gb,
                    accession=sample.accession, source_bytes=src_bytes, auto_trim=auto_trim,
                    check_existing=False,
                    on_stage=lambda st, p, n: (
                        self.stage(name, st, note=n, pct=p),
                        self._set_job_pct(name, "save-cram" if st == "saving" else "human-align", p),
                    ),
                )
                if summary is None:
                    self._record_archive_status(name, "ok" if await archive.already_archived_async(archive_dir, name) else "skipped")
                    return []
                if isinstance(summary, dict) and summary.get("skipped") == "low_disk":
                    self._record_archive_status(name, "skipped_low_disk")
                    msg = (
                        f"{name}: CRAM archive skipped (low disk: {summary['free_gb']:.1f} GB free "
                        f"< {summary['floor_gb']:.0f} GB floor); raw reads kept"
                    )
                    self.warnings.append(msg)
                    print(f"  WARNING {msg}", file=sys.stderr, flush=True)
                    return []
                self._record_archive_status(name, "ok")
                prof = summary.get("profile") or [] if isinstance(summary, dict) else []
                if prof:
                    if not hasattr(self, "_archive_profiles"):
                        self._archive_profiles = {}
                    self._archive_profiles[name] = prof
                return prof
        except Exception as error:
            msg = failure_text(error)
            self._record_archive_status(name, "failed")
            self.warnings.append(f"{name}: CRAM archive failed ({msg[:180]})")
            print(f"  {name}: WARNING archive failed ({msg[:180]})", file=sys.stderr, flush=True)
            try:
                scratch.mkdir(parents=True, exist_ok=True)
                (scratch / "archive_error.txt").write_text(traceback.format_exc(), encoding="utf-8")
            except OSError:
                pass
            return []

    async def _download_ena_fallback(self, sample, folder, ena_files, size):
        """Fetches paired ENA .fastq.gz files under download semaphore with retry + live progress (bypasses fastq-dump)."""
        expected_b = sum(int(sz or 0) for _, _, sz in ena_files) or int(size * 1e9)
        return await self._download_with_retry(
            sample, folder, expected_b,
            lambda: fetch.fetch_run(sample.accession, folder, files=ena_files),
            size, note_prefix="ENA fallback ",
        )

    async def read_and_scan(self, index, sample, donor, recipient, scratch, key):
        """Fetches the reads when it is the sample's turn and there is room, scans them, archives if asked, and deletes them."""
        name = sample.name
        size = await self.size_of(sample)
        self.stage(name, "waiting", note="waiting for disk")
        async with self.space.hold(index, size):
            self.stage(name, "waiting", note=f"queued ({size:.1f} GB)")
            raw_source = await self.reads(sample, scratch, size)  # a download that fails keeps its pieces, to carry on from
            mm2_index = None
            if self.settings.trim:
                mmi, marker = archive.mm2_index_paths(recipient.prefix)
                if marker.exists() and mmi.exists() and mmi.stat().st_size > 0:
                    mm2_index = mmi
                elif self.settings.archive_dir:
                    await recipient.ready
                    mm2_index = await archive.ensure_mm2_index(recipient.prefix, self.budget, self._mm2_lock)
            found = None
            scan_attempt = 0
            sra_redownloaded = False
            ena_fallback = False
            while True:
                scan_attempt += 1
                mates = raw_source
                self.stage(name, "waiting", note="waiting for scan slot")
                feed, ticker, retry_wait, need_redownload, need_ena = None, None, None, False, None
                try:
                    if isinstance(mates, fetch.Streamed):
                        await self._prefetch_csra_refs(name, mates.sra, best_effort=True)
                        feed = await stream.Feed.open(mates.sra, stream.slices_folder(self.settings.work))
                        mates = feed.mates

                        async def report():  # how far the file has come, for the page, while the scan is on
                            while True:
                                await asyncio.sleep(5)
                                prog = feed.progress()
                                pct = _progress_pct(prog)
                                self.stage(name, "scanning", note=prog, **({"pct": pct} if pct is not None else {}))
                                self._set_job_pct(name, "scan", pct)

                        def _start_scan():
                            nonlocal ticker
                            self.stage(name, "scanning")
                            ticker = asyncio.create_task(report())
                    else:
                        def _start_scan():
                            self.stage(name, "scanning")
                    found = await scan(
                        name, mates, donor, self.budget, self.settings, scratch / "scan", key, self.gate, feed=feed,
                        donor_bases=self.donor_bases, gate_sem=self.gate_sem, mm2_index=mm2_index,
                        on_start=_start_scan,
                    )
                    break
                except Exception as error:
                    if isinstance(raw_source, fetch.Streamed) and _is_sra_stream_crash(error):
                        ena_files = None
                        if not ena_fallback and sample.accession:
                            try:
                                ena_files = await fetch.file_report(sample.accession)
                            except Exception:
                                ena_files = None
                        if ena_files:
                            ena_fallback = True
                            need_ena = ena_files
                            print(f"  {name}: fastq-dump crashed mid-stream ({failure_text(error)[:160]}); "
                                  f"falling back to ENA paired FASTQ ({len(ena_files)} files)",
                                  file=sys.stderr, flush=True)
                        elif not sra_redownloaded:
                            sra_redownloaded = True
                            need_redownload = True
                            print(f"  {name}: corrupt .sra mid-stream ({failure_text(error)[:160]}); "
                                  f"deleting .sra and redownloading once",
                                  file=sys.stderr, flush=True)
                        else:
                            self.delete_reads(sample, scratch)
                            raise
                    elif scan_attempt < SCAN_RETRY_ATTEMPTS and _is_transient_scan_error(error):
                        retry_wait = SCAN_RETRY_WAIT_S * scan_attempt
                        print(f"  {name}: transient scan error ({failure_text(error)[:160]}); "
                              f"keeping reads and retrying scan ({scan_attempt + 1}/{SCAN_RETRY_ATTEMPTS}) in {retry_wait:.0f}s",
                              file=sys.stderr, flush=True)
                    elif isinstance(raw_source, fetch.Streamed) and _is_transient_ref_or_net_error(failure_text(error)):
                        raise
                    else:
                        self.delete_reads(sample, scratch)  # the reads of a failed sample do not stay on a disk that is counted as free
                        raise
                finally:
                    if ticker:
                        ticker.cancel()
                    if feed:
                        feed.close()
                if need_ena is not None:
                    shutil.rmtree(scratch / "scan", ignore_errors=True)
                    raw_source.sra.unlink(missing_ok=True)
                    Path(f"{raw_source.sra}.aria2").unlink(missing_ok=True)
                    folder = self.reads_folder(sample, scratch)
                    self.stage(name, "waiting", note="falling back to ENA FASTQ")
                    raw_source = await self._download_ena_fallback(sample, folder, need_ena, size)
                    scan_attempt = max(0, scan_attempt - 1)
                elif need_redownload:
                    shutil.rmtree(scratch / "scan", ignore_errors=True)
                    raw_source.sra.unlink(missing_ok=True)
                    Path(f"{raw_source.sra}.aria2").unlink(missing_ok=True)
                    self.stage(name, "waiting", note="redownloading corrupt .sra (1/1)")
                    raw_source = await self.reads(sample, scratch, size)
                    scan_attempt = max(0, scan_attempt - 1)
                elif retry_wait is not None:
                    shutil.rmtree(scratch / "scan", ignore_errors=True)
                    self.stage(name, "waiting", note=f"retrying scan ({scan_attempt + 1}/{SCAN_RETRY_ATTEMPTS})")
                    await asyncio.sleep(retry_wait)
            if self.settings.archive_dir:
                scan_meta = finished(scratch / "scan", key)
                detected_trim = tuple(scan_meta["auto_trim"]) if (scan_meta and scan_meta.get("auto_trim") is not None) else None
                await self.maybe_archive(sample, raw_source, recipient, scratch, found[1], size, auto_trim=detected_trim)
            if getattr(self, "_archive_status", {}).get(name) not in ("failed", "skipped_low_disk"):
                self.delete_reads(sample, scratch)  # failed or low-disk skipped archive keeps raw reads; a stopped run also keeps them
        return (*found, size)

    def delete_reads(self, sample, scratch):
        if self.owns_reads(sample) and not self.settings.keep:
            folder = self.reads_folder(sample, scratch)
            shutil.rmtree(folder, ignore_errors=True)
            if self.settings.reads:  # the dataset's folder goes with its last sample
                try:
                    folder.parent.rmdir()
                except OSError:
                    pass

    async def evidence(self, name, hits, found, primary):
        """Loci of one sample, found in a worker process. If that dies, the pool is made again and the work tried once more."""
        memory = min(self.budget.memory_gb * 0.5, 1 + primary / 2 * 1.8e-6)  # about 1.1 KB a pair, with room to spare
        async with self.budget.reserve("evidence", name, least=1, memory_gb=memory):
            for attempt in (1, 2):
                pool = self.pool
                try:
                    return await asyncio.get_running_loop().run_in_executor(
                        pool, analyse, name, hits, found, self.settings.rules, self.settings.calling)
                except BrokenProcessPool:
                    if attempt == 2:
                        raise
                    if self.pool is pool:
                        pool.shutdown(wait=False, cancel_futures=True)
                        self.pool = make_pool(self.settings.threads, self.settings.samples_in_flight)

    def _migrate_legacy_longread_partial(self, accession, folder):
        """Moves any partial .sra (+ .aria2) from legacy /work/longread_tmp/<acc>/ into `folder` without losing bytes."""
        if not accession:
            return False
        legacy_dir = self.settings.work / "longread_tmp" / accession
        src = legacy_dir / f"{accession}.sra"
        dst = Path(folder) / f"{accession}.sra"
        if not src.exists() or dst.exists():
            return False
        Path(folder).mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dst))
        aria_src = legacy_dir / f"{accession}.sra.aria2"
        if aria_src.exists():
            shutil.move(str(aria_src), str(Path(folder) / f"{accession}.sra.aria2"))
        try:
            legacy_dir.rmdir()
        except OSError:
            pass
        return True

    async def process_longread(self, index, sample, recipient, scratch, donor=None):
        """Runs a native PacBio HiFi or ONT sample through download, minimap2, 5mC/MMseqs2 calling, and ROI slicing."""
        from . import longread

        name, settings = sample.name, self.settings
        repo_root = Path(__file__).resolve().parent.parent
        cpg_path = repo_root / "data" / "annotation" / "hg38.cpgIslandExt.bed"
        mmseqs_base = repo_root / "data" / "mmseqs2_db" / "wallaby_nt_v2"
        mmseqs_path = str(mmseqs_base) if mmseqs_base.with_suffix(".dbtype").exists() else None
        prescreen_fa = repo_root / "data" / "mmseqs2_db" / "lr_prescreen_v2.fa"
        if prescreen_fa.exists() and prescreen_fa.stat().st_size > 0:
            donor_fa_path = str(prescreen_fa)
        else:
            donor_fa_path = str(donor.prefix) if (donor is not None and getattr(donor, "prefix", None) and Path(donor.prefix).exists()) else None
        mei_truth_path = getattr(settings, "mei_truth_bed", None) or os.environ.get("WALLABY_MEI_TRUTH_BED") or None
        if not mei_truth_path:
            for cand in (
                repo_root / "data" / "annotation" / "hg38.mei_truth.bed",
                repo_root / "data" / "annotation" / "mei_truth.bed",
            ):
                if cand.exists():
                    mei_truth_path = str(cand)
                    break
        mei_truth_path = str(mei_truth_path) if mei_truth_path else None
        source_id = sample.accession or file_key(*sample.fastq)
        lr_key = digest(
            "longread", SCHEMA, source_id, recipient.folder.name, sample.modality,
            *(_lr_file_fingerprint(p) if p and Path(p).exists() else None for p in (cpg_path, mmseqs_base if mmseqs_path else None, mei_truth_path, donor_fa_path)),
        )
        earlier = finished(scratch / "result", lr_key) if settings.reuse else None
        if earlier:
            self.delete_reads(sample, scratch)
            await self.space.skip(index)
            self.stage(name, "done", loci=len(earlier["result"]["loci"]), reused=True)
            return earlier["result"]
        if recipient.ready.done() and recipient.ready.exception():
            raise recipient.ready.exception()

        sra_len = await fetch.sra_bytes(sample.accession) if sample.accession else 0
        base_bytes = sra_len or int(sample.bytes or 0)
        if not base_bytes and sample.fastq:
            base_bytes = sum(Path(p).stat().st_size for p in sample.fastq if Path(p).exists())
        raw_gb = (base_bytes / 1e9) if base_bytes else float(UNKNOWN_GB)
        size = min(round(raw_gb * 3.0, 1), max(raw_gb, float(settings.disk_gb) * 0.85))
        self.stage(name, "waiting", note="waiting for disk")
        tmp_dir = scratch / "longread"
        folder = self.reads_folder(sample, scratch)
        cancelled = threading.Event()
        worker_active = threading.Event()
        try:
            async with self.space.hold(index, size):
                self.stage(name, "waiting", note=f"queued ({size:.1f} GB)")
                if sample.accession:
                    self._migrate_legacy_longread_partial(sample.accession, folder)
                    lr_partial_exts = (".bam", ".cram", ".fastq.gz", ".fq.gz", ".bam.aria2", ".cram.aria2", ".fastq.gz.aria2", ".fq.gz.aria2")
                    has_lr_ena_partial = (
                        folder.exists()
                        and not (folder / f"{sample.accession}.sra").exists()
                        and any(p.is_file() and p.name.lower().endswith(lr_partial_exts) for p in folder.iterdir())
                    )
                    if has_lr_ena_partial:
                        ena_files = await fetch.file_report_any(sample.accession)
                        raw_path = await self._download_lr_ena(sample, folder, ena_files, raw_gb, size)
                    else:
                        raw_path = None
                    if raw_path is None:
                        sra_cand = folder / f"{sample.accession}.sra"
                        if fetch.sra_complete(sample.accession, folder, expected=sra_len) or (
                            sra_len == 0 and fetch.file_complete(sra_cand, unlink_sparse=False)
                        ):
                            raw_path = sra_cand
                        else:
                            expected_b = base_bytes or int(raw_gb * 1e9)
                            raw_path = await self._download_with_retry(
                                sample, folder, expected_b,
                                lambda: fetch.fetch_longread(sample.accession, folder, connections=8, expected=sra_len),
                                size,
                            )
                else:
                    raw_path = Path(sample.fastq[0])

                await recipient.ready
                tmp_dir.mkdir(parents=True, exist_ok=True)
                tmp_bam = tmp_dir / "aligned.bam"
                lr_least = min(max(4, settings.threads // 2), max(1, settings.threads))
                lr_most = max(lr_least, settings.threads - 4 if settings.threads >= 12 else settings.threads)
                is_ont = str(sample.modality or "").strip().lower() == "ont"
                lr_mem = (
                    min(24.0, max(1.0, self.budget.memory_gb * 0.60))
                    if is_ont
                    else min(14.0, max(1.0, self.budget.memory_gb * 0.45))
                )
                t0 = time.monotonic()
                ena_lr_fallback = False
                lr_attempt = 0

                def _run_guarded(fn, *args, **kwargs):
                    worker_active.set()
                    try:
                        return fn(*args, **kwargs)
                    finally:
                        worker_active.clear()
                        if cancelled.is_set():
                            shutil.rmtree(tmp_dir, ignore_errors=True)

                while True:
                    lr_attempt += 1
                    phase = "align"
                    retry_wait = None
                    try:
                        await self._prefetch_csra_refs(name, raw_path)
                        loop = asyncio.get_running_loop()

                        def _on_lr_align(pct, note):
                            if cancelled.is_set():
                                return
                            def _upd():
                                if cancelled.is_set():
                                    return
                                self.stage(name, "longread", note=note, pct=pct)
                                self._set_job_pct(name, "longread", pct)
                            loop.call_soon_threadsafe(_upd)

                        def _on_lr_call(pct, note):
                            if cancelled.is_set():
                                return
                            def _upd():
                                if cancelled.is_set():
                                    return
                                self.stage(name, "evidence", note=note, pct=pct)
                                self._set_job_pct(name, "longread", pct)
                            loop.call_soon_threadsafe(_upd)

                        self.stage(name, "waiting", note="waiting for long-read slot")
                        async with self.archive_sem, self.budget.reserve("longread", name, least=lr_least, most=lr_most, memory_gb=lr_mem) as threads:
                            self.stage(name, "longread", note=f"checking {sample.modality} index")
                            async with self._mm2_lock:
                                await asyncio.to_thread(_run_guarded, longread.ensure_minimap2_index, recipient.prefix, platform=sample.modality, threads=threads)
                            self.stage(name, "longread", note=f"minimap2 ({sample.modality})", pct=0.0)
                            await asyncio.to_thread(
                                _run_guarded,
                                longread.align_long_reads, raw_path, recipient.prefix, tmp_bam,
                                platform=sample.modality, threads=threads, sort_mem="256M",
                                on_progress=_on_lr_align, cancelled=cancelled,
                                sample=name, raw_bytes=base_bytes, work_dir=self.settings.work,
                            )
                            phase = "call"
                            self.stage(name, "evidence", note="single-molecule + clip/SA + MMseqs2", pct=0.0)
                            cpg_map = longread.load_cpg_islands(str(cpg_path)) if cpg_path.exists() else None
                            out = await asyncio.to_thread(
                                _run_guarded,
                                longread.call_insertions_from_bam, tmp_bam,
                                platform=sample.modality, cpg_islands=cpg_map,
                                sample=name, mmseqs_db=mmseqs_path, threads=threads,
                                mei_truth_bed=mei_truth_path,
                                donor_fa=donor_fa_path,
                                on_progress=_on_lr_call,
                                cancelled=cancelled,
                            )
                            if settings.archive_dir and (out.get("regions") or out.get("donor_unmapped_qnames")):
                                roi_out = Path(settings.archive_dir) / "longread_roi" / f"{name}.roi.bam"
                                try:
                                    await asyncio.to_thread(
                                        _run_guarded, longread.slice_roi_bam, tmp_bam, roi_out,
                                        out.get("regions") or [], pad=5000,
                                        extra_qnames=out.get("donor_unmapped_qnames"),
                                    )
                                except Exception as roi_err:
                                    print(f"  {name}: warning: ROI BAM archive failed ({failure_text(roi_err)[:200]}); keeping longread results",
                                          file=sys.stderr, flush=True)
                        break
                    except BaseException as error:
                        if not isinstance(error, Exception):
                            cancelled.set()
                            raise
                        if phase == "align" and not ena_lr_fallback and not cancelled.is_set() and _is_lr_sra_failure(error) and sample.accession and Path(raw_path).suffix.lower() == ".sra":
                            try:
                                ena_files = await fetch.file_report_any(sample.accession)
                            except Exception:
                                ena_files = None
                            if ena_files:
                                def _cleanup_sra_before_ena(url):
                                    print(f"  {name}: long-read .sra align failed ({failure_text(error)[:160]}); "
                                          f"falling back to ENA {Path(url).name}",
                                          file=sys.stderr, flush=True)
                                    Path(raw_path).unlink(missing_ok=True)
                                    Path(f"{raw_path}.aria2").unlink(missing_ok=True)
                                    shutil.rmtree(tmp_dir, ignore_errors=True)
                                    tmp_dir.mkdir(parents=True, exist_ok=True)

                                ena_lr_fallback = True
                                raw_path = await self._download_lr_ena(
                                    sample, folder, ena_files, raw_gb, size,
                                    before_download=_cleanup_sra_before_ena,
                                )
                                lr_attempt = 0
                                continue
                        err_text = failure_text(error)
                        is_transient_lr = _is_transient_scan_error(error) or _is_transient_ref_or_net_error(err_text)
                        if lr_attempt < SCAN_RETRY_ATTEMPTS and not cancelled.is_set() and is_transient_lr:
                            retry_wait = SCAN_RETRY_WAIT_S * lr_attempt
                            print(f"  {name}: transient long-read {phase} error ({err_text[:160]}); "
                                  f"keeping reads and retrying ({lr_attempt + 1}/{SCAN_RETRY_ATTEMPTS}) in {retry_wait:.0f}s",
                                  file=sys.stderr, flush=True)
                        else:
                            raise
                    if retry_wait is not None:
                        shutil.rmtree(tmp_dir, ignore_errors=True)
                        tmp_dir.mkdir(parents=True, exist_ok=True)
                        self.stage(name, "waiting", note=f"retrying long-read ({lr_attempt + 1}/{SCAN_RETRY_ATTEMPTS})")
                        await asyncio.sleep(retry_wait)
                elapsed = round(time.monotonic() - t0, 2)
        except Exception as error:
            if not worker_active.is_set():
                shutil.rmtree(tmp_dir, ignore_errors=True)
            # Keep raw reads on transient/resumable failures; delete on permanent non-transient errors
            # so failing 100+ GB long-read samples do not leak disk across retry rounds.
            err_text = failure_text(error)
            resumable = (
                isinstance(error, InterruptedError)
                or _is_transient_download_error(error, allow_exhausted=True)
                or _is_transient_scan_error(error)
                or _is_transient_ref_or_net_error(err_text)
            )
            if not resumable:
                self.delete_reads(sample, scratch)
            raise
        except BaseException:
            # A run that is stopped/cancelled keeps its downloaded reads to resume from later.
            cancelled.set()
            if not worker_active.is_set():
                shutil.rmtree(tmp_dir, ignore_errors=True)
            raise

        if not worker_active.is_set():
            shutil.rmtree(tmp_dir, ignore_errors=True)

        summary = dict(out.get("summary") or {})
        loci = list(out.get("standalone_loci") or ())
        calls_list = list(out.get("calls") or ())
        by_transfer = dict(out.get("by_transfer") or {})
        regions_list = list(out.get("regions") or ())
        n_loci = len(loci)
        n_reads = int(summary.get("n_q20_reads") or 0)
        mean_len = summary.get("mean_q20_read_len")
        actual_gb = round((base_bytes or 0) / 1e9, 2) or None
        lr_sidecar = {
            "sample": name,
            "calls": calls_list,
            "by_transfer": by_transfer,
            "regions": regions_list,
            "standalone_loci": loci,
            "summary": summary,
        }
        (scratch / "result").mkdir(parents=True, exist_ok=True)
        for lr_dst in (
            scratch / "result" / "longread.json",
            settings.out.parent / "addons" / name / "longread.json",
        ):
            try:
                lr_dst.parent.mkdir(parents=True, exist_ok=True)
                write_json(lr_dst, lr_sidecar, indent=2)
            except OSError:
                pass
        result = {
            "name": name,
            "status": "done",
            "quality": {
                "sequenced": n_reads,
                "trimmed": None,
                "mean_length": [mean_len, None],
                "quality": [],
            },
            "totals": {
                "pairs": n_loci,
                "crossing": n_loci,
                "split": n_loci,
                "passing": n_loci,
                "alone": 0,
            },
            "loci": loci,
            "donor_pairs": sum(int(loc.get("fragments") or 0) for loc in loci) + int(summary.get("donor_screen_unmapped") or 0),
            "profile": {"longread": [{"name": f"minimap2 ({sample.modality})", "seconds": elapsed, "n_calls": len(calls_list)}]},
            "donor_depth": None,
            "accession": sample.accession,
            "input_gb": actual_gb,
            "unpaired": 0,
            "longread_summary": summary,
            "longread_by_transfer": by_transfer,
            "longread_calls": calls_list,
        }
        finish(scratch / "result", lr_key, result=result)
        self.delete_reads(sample, scratch)
        return result

    async def process(self, index, sample, donor, recipient, scratch):
        """Takes one sample through every step and returns its result."""
        name, settings = sample.name, self.settings
        missing = [str(each) for each in sample.fastq if not Path(each).exists()]
        if missing:
            raise StageError(f"missing read files: {', '.join(missing)}")
        if getattr(sample, "modality", "bulk") in ("hifi", "ont"):
            return await self.process_longread(index, sample, recipient, scratch, donor=donor)
        keys = self.keys(sample, donor, recipient)
        earlier = finished(scratch / "result", keys["evidence"]) if settings.reuse else None
        if earlier:  # the whole sample was done by an earlier run with these very settings
            earlier_res = earlier["result"]
            retry_arch = bool(
                settings.archive_dir
                and earlier_res.get("archive_status") == "failed"
                and not await archive.already_archived_async(settings.archive_dir, name)
            )
            if not retry_arch:
                self.delete_reads(sample, scratch)
                await self.space.skip(index)
                self.stage(name, "done", loci=len(earlier_res["loci"]), reused=True)
                return earlier_res
        if recipient.ready.done() and recipient.ready.exception():
            raise recipient.ready.exception()  # no point in fetching reads for a run that cannot finish
        scanned = finished(scratch / "scan", keys["scan"]) if settings.reuse else None
        if scanned:
            await self.space.skip(index)
            # a scan that began with the gate counted the whole sample in gate.json; fastp.json is then only the first look at the first pairs
            hits, profile = scratch / "scan" / "donor_hits.bam", scanned["stages"]
            report = scratch / "scan" / ("gate.json" if scanned.get("gate") and (scratch / "scan" / "gate.json").exists() else "fastp.json")
            size = 0.0
            if settings.archive_dir and not await archive.already_archived_async(settings.archive_dir, name):
                folder = self.reads_folder(sample, scratch)
                exp_sra = self.sra.get(sample.accession)
                if not exp_sra and sample.accession and (folder / f"{sample.accession}.sra").exists():
                    exp_sra = await fetch.sra_bytes(sample.accession)
                raw_source = self._existing_raw_source(sample.accession, folder, expected_sra=exp_sra)
                if raw_source is not None:
                    detected_trim = tuple(scanned["auto_trim"]) if scanned.get("auto_trim") is not None else None
                    await self.maybe_archive(sample, raw_source, recipient, scratch, report, size, auto_trim=detected_trim)
                else:
                    self._record_archive_status(name, "skipped")
                    msg = f"{name}: archive skipped on resume (no complete raw .sra or paired FASTQ found in {folder})"
                    self.warnings.append(msg)
                    print(f"  {msg}", file=sys.stderr, flush=True)
                arch_st = getattr(self, "_archive_status", {}).get(name)
                if arch_st in ("ok", "skipped"):
                    self.delete_reads(sample, scratch)
        else:
            hits, report, profile, size = await self.read_and_scan(index, sample, donor, recipient, scratch, keys["scan"])
        quality = read_quality(report)
        counts = await flagstat(hits)
        unpaired = check_pairing(name, counts)
        profiles = {"scan": profile}
        arch_prof = getattr(self, "_archive_profiles", {}).pop(name, None)
        if arch_prof:
            profiles["human_align"] = arch_prof
        pairs = counts["primary"] // 2
        if pairs:
            self.stage(name, "aligning")
            await recipient.ready
            found, profiles["recipient"] = await align_recipient(
                name, hits, recipient, self.budget, settings, scratch / "recipient", keys["recipient"])
            self.stage(name, "evidence")
            loci, totals, depth = await self.evidence(name, hits, found, counts["primary"])
        else:
            loci, totals, depth = [], {"pairs": 0, "crossing": 0, "split": 0, "passing": 0, "alone": 0}, None
        result = {"name": name, "status": "done", "quality": quality, "totals": totals, "loci": loci,
                  "donor_pairs": pairs, "profile": profiles, "donor_depth": depth, "accession": sample.accession,
                  "input_gb": round(size or sample.bytes / 1e9, 2), "unpaired": unpaired}
        arch_status = getattr(self, "_archive_status", {}).pop(name, None)
        if arch_status is not None:
            result["archive_status"] = arch_status
        if arch_status not in ("failed", "skipped_low_disk"):
            (scratch / "result").mkdir(parents=True, exist_ok=True)
            finish(scratch / "result", keys["evidence"], result=result)
            self.delete_reads(sample, scratch)
        return result

    def notify(self, name, result):
        if self.on_change:
            try:
                self.on_change(name, result)
            except Exception as error:  # reporting a sample must never undo it
                print(f"could not report {name}: {error!r}", file=sys.stderr)

    async def sample(self, index, sample, donor, recipient):
        """Takes one sample through every step. Failures are kept so that other samples carry on."""
        name = sample.name
        scratch = self.settings.work / "samples" / self.dataset.name / name
        result = None
        try:
            result = await self.process(index, sample, donor, recipient, scratch)
            self.results[name] = result
            if self.status[name].get("stage") != "done":
                self.stage(name, "done", loci=len(result["loci"]))
        except Exception as error:  # a failure in one sample must not stop the others
            self.failures[name] = failure_text(error)
            self.stage(name, "failed", message=self.failures[name][-400:])
            try:
                scratch.mkdir(parents=True, exist_ok=True)
                (scratch / "error.txt").write_text(traceback.format_exc())
            except OSError:
                pass
        finally:
            await self.space.skip(index)  # does nothing if the sample has had its turn
        self.notify(name, result)

    def recipient_aligner(self):
        settings = self.settings
        if settings.recipient_aligner != "auto":
            return settings.recipient_aligner
        return "bwa" if estimated_bases(self.dataset.recipient) > 1e9 else settings.aligner

    def check_inputs(self):
        """Fails before anything is fetched when the run cannot work."""
        dataset, settings = self.dataset, self.settings
        if not dataset.samples:
            raise StageError(f"{dataset.name} lists no samples")
        names = [each.name for each in dataset.samples]
        if len(set(names)) != len(names):
            raise StageError(f"{dataset.name} lists a sample name more than once")
        need = GATE_GB if self.gate else SCAN_GB
        if self.budget.memory_gb < need + 1:
            raise StageError(f"a scan needs {need} GB of memory and the run may use {self.budget.memory_gb:.1f}")
        if settings.convert == "stream" and not self.streaming:
            raise StageError("streaming the reads was asked for, but it needs the gate and the programs aria2c, fastq-dump and sra-stat")
        for each in (dataset.donor, dataset.recipient):
            if not Path(each).exists():
                raise StageError(f"genome file not found: {each}")
            check_fasta(each)
        known = [each.bytes / 1e9 for each in dataset.samples if each.bytes]
        if known and max(known) > settings.disk_gb:
            self.warnings.append(f"The largest sample needs {max(known):.0f} GB of disk and only {settings.disk_gb:.0f} GB "
                                 "was allowed for reads, so it will be fetched alone.")
        if str(settings.work.resolve()).startswith("/dev/shm"):
            self.warnings.append("The scratch files are kept in memory (/dev/shm): reads and indexes count against "
                                 "the memory the run may use.")

    async def prepare_recipient(self, recipient):
        await recipient.build(self.budget, self.settings)
        self.chromosomes = recipient.chromosomes()
        return recipient

    async def go(self, on_change=None):
        """Runs all samples and returns how long it took."""
        self.on_change = on_change
        dataset, settings = self.dataset, self.settings
        self.check_inputs()
        from . import parabricks
        parabricks.prune_orphan_workers()
        archive.prune_stale_archive_tmp(settings.work)
        prune_stale_scratch_tmp(settings.work, dataset.name)
        cache = settings.work / "indexes"
        donor = Index(dataset.donor, cache, settings.aligner, dataset.donor_circular)  # circular: True, False, or the names
        recipient = Index(dataset.recipient, cache, self.recipient_aligner())
        donor.check(self.budget)
        recipient.check(self.budget)
        await donor.build(self.budget, settings)
        recipient.ready = asyncio.create_task(self.prepare_recipient(recipient))
        sequences = fasta_sequences(dataset.donor)
        lengths = {name: len(sequence) for name, sequence in sequences.items()}
        self.donor_length = sum(lengths.values())
        labels = {**read_labels(dataset.donor), **(dataset.donor_labels or {})}
        circular = circular_names(dataset.donor_circular, lengths)
        kinds = dataset.donor_kinds or {}
        self.contigs = [{"name": name, "label": labels.get(name, name), "kind": kinds.get(name, "donor"), "length": length,
                         "circular": name in circular} for name, length in lengths.items()]
        if circular:
            settings.rules = replace(settings.rules, circular=tuple((name, lengths[name]) for name in circular))
        carried = self.donor_length <= LIBRARY_BASES
        info = dataset.donor_info or {}
        self.library = [{**each, "info": info.get(each["name"], {}), "sequence": sequences[each["name"]] if carried else ""} for each in self.contigs]
        self.notify("__init__", "ready")
        await asyncio.gather(*(self.sample(number, each, donor, recipient) for number, each in enumerate(dataset.samples)))
        try:
            await recipient.ready
        except Exception as error:  # each sample has already failed with the same message
            self.failures.setdefault("recipient index", failure_text(error))
        return time.monotonic() - self.begun


def prune_stale_scratch_tmp(work, dataset=None, *, orphan_age_s=300.0):
    """Removes dead `<work>/samples/<dataset>/*/longread/`, `<work>/longread_tmp/*`, and orphaned `wallaby-feed-*`
    dirs inside `/dev/shm` and `<work>/feed` at startup. Never touches `result/` caches or `/work/reads/`."""
    work = Path(work)
    removed = 0
    samples_root = (work / "samples" / dataset) if dataset else (work / "samples")
    if samples_root.exists():
        pattern = "*/longread" if dataset else "*/*/longread"
        for lr_dir in sorted(samples_root.glob(pattern)):
            if lr_dir.is_dir():
                shutil.rmtree(lr_dir, ignore_errors=True)
                removed += 1
    lr_tmp = work / "longread_tmp"
    if lr_tmp.exists():
        for child in sorted(lr_tmp.iterdir()):
            if child.is_dir():
                files = [item for item in child.rglob("*") if item.is_file()]
                has_resumable = any(item.name.lower().endswith((".sra", ".sra.aria2")) for item in files)
                if has_resumable:
                    for item in files:
                        if not item.name.lower().endswith((".sra", ".sra.aria2")):
                            item.unlink(missing_ok=True)
                            removed += 1
                else:
                    shutil.rmtree(child, ignore_errors=True)
                    removed += 1
            elif not child.name.lower().endswith((".sra", ".sra.aria2")):
                child.unlink(missing_ok=True)
                removed += 1
    now = time.time()
    for feed_root in (Path("/dev/shm"), work / "feed"):
        if not feed_root.is_dir():
            continue
        try:
            entries = sorted(feed_root.glob("wallaby-feed-*"))
        except OSError:
            continue
        for entry in entries:
            if not entry.is_dir():
                continue
            try:
                if orphan_age_s > 0 and (now - entry.stat().st_mtime) < orphan_age_s:
                    continue
            except OSError:
                continue
            shutil.rmtree(entry, ignore_errors=True)
            removed += 1
    return removed


def make_pool(threads, in_flight=0):
    cap = min(8, max(2, in_flight + 2)) if in_flight else threads
    return ProcessPoolExecutor(max_workers=max(1, min(threads, cap)))
