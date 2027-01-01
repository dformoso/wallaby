"""First pass over the raw reads: keeps the few pairs that could touch the donor, so that only those get trimmed and aligned.

A pair is kept when either mate shares k bases in a row with the donor, on either strand. The aligner starts every
alignment from an exact match of at least k bases (its option -k), and trimming only ever shortens a read, so every
pair that trimming and aligning all the reads would have placed on the donor is among the pairs kept here. The others
kept, about 1 in 100 with human DNA, match by chance, and the aligner drops most of them.

    python -m wallaby.gate R1.fastq.gz R2.fastq.gz --donor donor.fa -k 15 --out - --stats stats.json

`donor.fa` is the FASTA file that the aligner's index was built from. The pairs come out interleaved, untrimmed and in
their original order. What fastp would say of the whole sample goes to the stats file: how many reads and bases there
are is exact, GC, Q30 and the quality per cycle come from one read in SAMPLE, and the share of copies from following one
molecule in FOLLOWED through the whole file.

Each read is first packed to two bits a base and looked at every fourth base for a stretch of k - 3 bases that the donor
has. Any shared k bases contain such a stretch. The donor's are kept in a filter that says yes wrongly now and then but
never no. It takes 16 to 32 bytes per base of the donor, so it fits in the CPU's cache for one virus and for a library of
two million bases. Only the few reads that seem to have a stretch are then checked base by base for a full k. For one
virus all of that takes a third to two thirds of the time that unpacking the gzip file does, for a library about as long.
"""
import argparse
import ctypes
import json
import os
import queue
import resource
import signal
import sys
import threading
import time
from contextlib import suppress
from itertools import product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # numpy would start a thread per CPU, and they cost two CPU seconds
import numpy as np
from llvmlite import ir
from numba import njit, types
from numba.extending import intrinsic

SAMPLE = 16  # quality is measured on one read in this many
CYCLES = 1000  # and for no more than this many bases of a read
FOLLOWED = 128  # copies are counted among one molecule in this many
BLOCK = 2 << 20  # bytes of text handled at a time, small enough to stay in the CPU's cache
HEAD = 1 << 16  # room before each block for the end of the one before, so also the most bytes a record may have
SLACK = 64  # room after each block, because the fast code reads up to this far past the end
AHEAD = 3  # blocks that one step may be ahead of the next
EMPTY = np.uint64(2 ** 64 - 1)
MIX = np.uint64(0x9E3779B97F4A7C15)  # spreads k-mers over the table

CODE = np.full(256, 4, dtype=np.uint8)  # A 0, C 1, T 2, G 3, as bits 1 and 2 of the letters have it; 4 for anything else
for _number, _letters in enumerate(("Aa", "Cc", "Tt", "Gg")):
    CODE[[ord(each) for each in _letters]] = _number
AMBIGUOUS = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}

BYTE, WORD16, WORD64 = ir.IntType(8), ir.IntType(16), ir.IntType(64)


class GateError(RuntimeError):
    pass


# --- the donor -----------------------------------------------------------------------------------------------------

def read_fasta(path):
    """The sequences of a FASTA file, in upper case."""
    sequences = []
    with open(path) as file:
        for line in file:
            if line.startswith(">"):
                sequences.append([])
            elif line.strip():
                if not sequences:
                    raise GateError(f"{path} is not a FASTA file: it does not start with >")
                sequences[-1].append(line.strip().upper().replace("U", "T"))
    return ["".join(parts) for parts in sequences]


def distinct(numbers):
    """The different numbers in an array, sorted. For millions of them this is many times as fast as numpy's `unique`."""
    numbers = np.sort(numbers)
    return numbers[np.append(True, numbers[1:] != numbers[:-1])[:len(numbers)]]


def stretches(sequence, k):
    """Every stretch of k known bases on either strand, as integers with the first base in the lowest two bits."""
    codes, found = CODE[np.frombuffer(sequence.encode(), dtype=np.uint8)], []
    for strand in (codes, np.where(codes[::-1] < 4, codes[::-1] ^ 2, 4)):  # the complement flips the higher bit
        word = np.zeros(max(0, len(strand) - k + 1), dtype=np.uint64)
        known = np.ones(len(word), dtype=bool)
        for at in range(k):
            here = strand[at:at + len(word)]
            word |= (here & 3).astype(np.uint64) << np.uint64(2 * at)
            known &= here < 4
        found.append(word[known])
    return np.concatenate(found)


def words(sequences, k):
    """Every different stretch of k bases of the donor on either strand, sorted.

    A stretch with one or two ambiguous letters counts as each of the stretches it may stand for. With more than two it is
    left out: the aligner puts random bases in their place, so a match to them would mean nothing.
    """
    spelled = []
    for sequence in sequences:
        if len(sequence) >= k:
            odd = np.convolve(CODE[np.frombuffer(sequence.encode(), dtype=np.uint8)] == 4, np.ones(k, dtype=int), "valid")
            spelled += ["".join(letters) for start in np.flatnonzero((odd > 0) & (odd <= 2))
                        for letters in product(*(AMBIGUOUS.get(each, each) for each in sequence[start:start + k]))]
    return distinct(np.concatenate([stretches(each, k) for each in [*sequences, " ".join(spelled)]]))


def _close_memmap(arr):
    mm = getattr(arr, "_mmap", None) if isinstance(arr, np.memmap) else None
    if mm is not None:
        with suppress(Exception):
            mm.close()


class Donor:
    """What the scan looks up: a filter of the donor's stretches of k - 3 bases, and a hash table of its k-mers."""

    def __init__(self, path, k, cache=True):
        if not 11 <= k <= 31:
            raise GateError(f"k must be between 11 and 31, not {k}")
        p = Path(path)
        st = p.stat()
        self.k = k
        self.sieve = None
        self.table = None
        meta_p = Path(f"{p}.k{k}.meta.json")
        sieve_p = Path(f"{p}.k{k}.sieve.bin")
        table_p = Path(f"{p}.k{k}.table.bin")
        loaded = False
        if cache and meta_p.exists() and sieve_p.exists() and table_p.exists():
            try:
                meta = json.loads(meta_p.read_text(encoding="utf-8"))
                if (meta.get("size") == st.st_size and meta.get("mtime_ns") == st.st_mtime_ns
                        and meta.get("k") == k and int(meta.get("n_kmers", 0)) > 0):
                    bits = int(meta["bits"])
                    self.n_kmers = int(meta["n_kmers"])
                    self.kmers = np.empty(0, dtype=np.uint64)
                    self.mask = np.uint64((1 << 2 * (k - 3)) - 1)
                    self.sieve = np.memmap(sieve_p, dtype=np.uint64, mode="r")
                    self.table = np.memmap(table_p, dtype=np.uint64, mode="r")
                    if self.sieve.size == (1 << bits) and self.table.size == (2 << bits):
                        self.place = np.uint64(64 - bits)
                        self.shift = np.uint64(63 - bits)
                        loaded = True
                    else:
                        self.close()
            except (OSError, ValueError, KeyError, TypeError):
                self.close()
                loaded = False
        if not loaded:
            self.kmers = words(read_fasta(p), k)
            if not len(self.kmers):
                raise GateError(f"{path} has no stretch of {k} bases to look for")
            self.n_kmers = len(self.kmers)
            bits = max(8, int(np.ceil(np.log2(self.n_kmers))))
            self.mask = np.uint64((1 << 2 * (k - 3)) - 1)
            self.sieve, self.place = np.zeros(1 << bits, dtype=np.uint64), np.uint64(64 - bits)  # a word for each k-mer, or two
            self.table, self.shift = np.full(2 << bits, EMPTY, dtype=np.uint64), np.uint64(63 - bits)
            sift(self.sieve, self.kmers, self.mask, self.place)
            fill(self.table, self.kmers, self.shift)
            if cache and self.n_kmers >= 100_000:
                self._save_cache(p, st, bits, meta_p, sieve_p, table_p)

    def close(self):
        """Release read-only memmap file handles once arrays are no longer needed (e.g. after GPU upload or scan exit)."""
        _close_memmap(self.sieve)
        _close_memmap(self.table)
        self.sieve = None
        self.table = None

    def _save_cache(self, path, st, bits, meta_p, sieve_p, table_p):
        try:
            tmp_s = Path(f"{sieve_p}.tmp")
            tmp_t = Path(f"{table_p}.tmp")
            tmp_m = Path(f"{meta_p}.tmp")
            self.sieve.tofile(tmp_s)
            self.table.tofile(tmp_t)
            tmp_m.write_text(json.dumps({
                "source": path.name, "size": st.st_size, "mtime_ns": st.st_mtime_ns,
                "k": self.k, "n_kmers": self.n_kmers, "bits": bits,
            }) + "\n", encoding="utf-8")
            tmp_s.replace(sieve_p)
            tmp_t.replace(table_p)
            tmp_m.replace(meta_p)
        except OSError:
            for tmp in (Path(f"{sieve_p}.tmp"), Path(f"{table_p}.tmp"), Path(f"{meta_p}.tmp")):
                tmp.unlink(missing_ok=True)

    def by_chance(self, lengths):
        """The share of pairs with these two read lengths that would match if their bases were random."""
        windows = sum(max(0, each - self.k + 1) for each in lengths)
        return 1 - (1 - self.n_kmers / 4 ** self.k) ** windows


# --- the fast code -------------------------------------------------------------------------------------------------

@intrinsic
def newlines(typingctx, address):
    """Which of the 64 bytes at an address are newlines, as the bits of one number."""
    def build(context, builder, signature, arguments):
        vector = ir.VectorType(BYTE, 64)
        text = builder.load(builder.inttoptr(arguments[0], vector.as_pointer()), align=1)
        return builder.bitcast(builder.icmp_unsigned("==", text, ir.Constant(vector, [10] * 64)), WORD64)
    return types.uint64(types.int64), build


@intrinsic
def packed(typingctx, address):
    """The 32 letters at an address as one number, two bits a base with the first base lowest. Letters that are no base read as one."""
    def build(context, builder, signature, arguments):
        vector = ir.VectorType(WORD64, 4)

        def every(value):
            return ir.Constant(vector, [value] * 4)

        text = builder.load(builder.inttoptr(arguments[0], vector.as_pointer()), align=1)
        text = builder.and_(builder.lshr(text, every(1)), every(0x0303030303030303))
        text = builder.and_(builder.or_(text, builder.lshr(text, every(6))), every(0x000F000F000F000F))
        text = builder.and_(builder.or_(text, builder.lshr(text, every(12))), every(0x000000FF000000FF))
        text = builder.or_(text, builder.lshr(text, every(24)))
        return builder.bitcast(builder.trunc(text, ir.VectorType(WORD16, 4)), WORD64)
    return types.uint64(types.int64), build


@intrinsic
def number_at(typingctx, address):
    """The 8 bytes at an address as one number. They may begin anywhere."""
    def build(context, builder, signature, arguments):
        return builder.load(builder.inttoptr(arguments[0], WORD64.as_pointer()), align=1)
    return types.uint64(types.int64), build


@intrinsic
def lowest(typingctx, value):
    """The number of the lowest bit that is set."""
    def build(context, builder, signature, arguments):
        return builder.cttz(arguments[0], ir.Constant(ir.IntType(1), 1))
    return types.int64(types.uint64), build


@njit(nogil=True, cache=True)
def fill(table, kmers, shift):
    last = np.uint64(len(table) - 1)
    for word in kmers:
        slot = (word * MIX) >> shift
        while table[slot] != EMPTY:
            slot = (slot + np.uint64(1)) & last
        table[slot] = word


@njit(nogil=True)
def three_bits(mixed):
    """Which bits stand for a stretch in its word of the filter, from the product that also says which word that is."""
    six = np.uint64(63)
    return (mixed >> np.uint64(18)) & six, (mixed >> np.uint64(24)) & six, (mixed >> np.uint64(30)) & six


@njit(nogil=True, cache=True)
def sift(sieve, kmers, mask, place):
    """Enters the four stretches of k - 3 bases of every k-mer in the filter."""
    for word in kmers:
        for at in range(4):
            mixed = ((word >> np.uint64(2 * at)) & mask) * MIX
            for bit in three_bits(mixed):
                sieve[mixed >> place] |= np.uint64(1) << bit


@njit(nogil=True)
def next_newline(base, at, size):
    """Where the next newline is, or some place at or past `size` when there is none."""
    while at < size:
        found = newlines(base + at)
        if found:
            return at + lowest(found)
        at += 64
    return at


@njit(nogil=True)
def may_share(base, at, length, k, sieve, mask, place, tight):
    """Whether the bases at `at` have one of the donor's stretches of k - 3 at any fourth base. Can say yes wrongly, never no.

    They are packed into `tight` first, four to a byte, so that every fourth base begins a byte.
    """
    for number in range((length + 31) >> 5):
        tight[number] = packed(base + at + 32 * number)
    found, here = np.uint64(0), tight.ctypes.data
    for number in range(((length - k + 3) >> 2) + 1):
        mixed = (number_at(here + number) & mask) * MIX
        word, (one, two, three) = sieve[mixed >> place], three_bits(mixed)
        found |= (word >> one) & (word >> two) & (word >> three)
    return found & np.uint64(1) != 0


@njit(nogil=True)
def shares(text, at, length, k, table, shift):
    """Whether text[at:at + length] has k known bases in a row that the donor has too."""
    word, known, top, last = np.uint64(0), 0, np.uint64(2 * k - 2), np.uint64(len(table) - 1)
    for letter in text[at:at + length]:
        code = CODE[letter]
        if code > 3:
            known = 0
            continue
        word = (word >> np.uint64(2)) | (np.uint64(code) << top)
        known += 1
        if known >= k:
            slot = (word * MIX) >> shift
            while table[slot] != EMPTY:
                if table[slot] == word:
                    return True
                slot = (slot + np.uint64(1)) & last
    return False


@njit(nogil=True)
def measure(text, letters, qualities, length, totals, quality):
    """Adds one read to the totals: bases, G and C, bases of Q30 and better, and the quality at each cycle."""
    gc = good = 0
    for at in range(length):
        letter = text[letters + at] & 0xDF  # upper case
        gc += (letter == 67) | (letter == 71)
        good += text[qualities + at] >= 63
    for at in range(min(length, CYCLES)):
        quality[0, at] += text[qualities + at]
        quality[1, at] += 1
    totals[2] += length
    totals[3] += gc
    totals[4] += good


@njit(nogil=True, cache=True)
def scan(text, at, size, k, sieve, mask, place, table, shift, starts, hits, heads, totals, quality):
    """Reads the records in text[at:size] and marks the reads that share k bases with the donor.

    starts[n] is where read n begins and starts[n + 1] where it ends, and heads[n] is its first 32 bases as a number.
    Returns how many whole records there were, where the unfinished one after them begins, and 0, or 1 when the text
    there is not a FASTQ record.
    """
    base, reads, tight = text.ctypes.data, 0, np.empty(HEAD // 32 + 2, dtype=np.uint64)
    while at < size:
        name_end = next_newline(base, at, size)
        letters_end = next_newline(base, name_end + 1, size)
        plus_end = next_newline(base, letters_end + 1, size)
        letters, length = name_end + 1, letters_end - name_end - 1
        end = plus_end + 1 + length
        if end >= size:
            break
        if text[at] != 64 or text[letters_end + 1] != 43 or text[end] != 10:  # @ and + and the newline
            return reads, at, 1
        starts[reads] = at
        hits[reads] = length >= k and may_share(base, letters, length, k, sieve, mask, place, tight) and shares(text, letters, length, k, table, shift)
        heads[reads] = packed(base + letters) & (EMPTY if length >= 32 else (np.uint64(1) << np.uint64(2 * length)) - np.uint64(1))
        if totals[0] % SAMPLE == 0:
            measure(text, letters, plus_end + 1, length, totals, quality)
        totals[0] += 1
        totals[1] += length
        reads += 1
        at = end + 1
    starts[reads] = at
    return reads, at, 0


@njit(nogil=True, cache=True)
def scan_records(text, at, size, starts, heads, totals, quality):
    """Same record parsing and stats as `scan`, without k-mer matching (hits come from GpuGate)."""
    base, reads = text.ctypes.data, 0
    while at < size:
        name_end = next_newline(base, at, size)
        letters_end = next_newline(base, name_end + 1, size)
        plus_end = next_newline(base, letters_end + 1, size)
        letters, length = name_end + 1, letters_end - name_end - 1
        end = plus_end + 1 + length
        if end >= size:
            break
        if text[at] != 64 or text[letters_end + 1] != 43 or text[end] != 10:
            return reads, at, 1
        starts[reads] = at
        heads[reads] = packed(base + letters) & (EMPTY if length >= 32 else (np.uint64(1) << np.uint64(2 * length)) - np.uint64(1))
        if totals[0] % SAMPLE == 0:
            measure(text, letters, plus_end + 1, length, totals, quality)
        totals[0] += 1
        totals[1] += length
        reads += 1
        at = end + 1
    starts[reads] = at
    return reads, at, 0


@njit(nogil=True, cache=True)
def join(first, first_starts, first_hits, first_heads, i, second, second_starts, second_hits, second_heads, j, pairs, out, molecules):
    """Copies the pairs with a hit in either mate to `out`, and a number for one molecule in FOLLOWED to `molecules`.

    Two pairs get the same number when both their mates begin alike, so they are copies of one molecule. Returns the
    bytes and pairs copied, the molecules noted, and the first pair whose names differ, or -1.
    """
    used = kept = noted = 0
    for number in range(pairs):
        one, two = first_heads[i + number], second_heads[j + number]
        molecule = ((one * MIX) ^ (one >> np.uint64(32)) ^ two) * MIX
        if molecule >> np.uint64(32) < np.uint64(2 ** 32 // FOLLOWED) and one != EMPTY and two != EMPTY:  # not only G or N
            molecules[noted] = molecule
            noted += 1
        if not (first_hits[i + number] | second_hits[j + number]):
            continue
        a, b = first_starts[i + number], second_starts[j + number]
        while first[a] == second[b] and first[a] not in (32, 9, 47, 10):  # up to a space, a tab, / or the end of the line
            a, b = a + 1, b + 1
        if first[a] != second[b] and not (first[a] in (32, 9, 47, 10) and second[b] in (32, 9, 47, 10)):
            return used, kept, noted, number
        for text, start, end in ((first, first_starts[i + number], first_starts[i + number + 1]),
                                 (second, second_starts[j + number], second_starts[j + number + 1])):
            out[used:used + end - start] = text[start:end]
            used += end - start
        kept += 1
    return used, kept, noted, -1


# --- reading the files ---------------------------------------------------------------------------------------------

class InflateState(ctypes.Structure):
    """The start of ISA-L's struct inflate_state (igzip_lib.h, version 2 of the library). It keeps the rest to itself."""
    _fields_ = [("next_out", ctypes.c_void_p), ("avail_out", ctypes.c_uint32), ("total_out", ctypes.c_uint32),
                ("next_in", ctypes.c_void_p), ("read_in", ctypes.c_uint64), ("avail_in", ctypes.c_uint32),
                ("read_in_length", ctypes.c_int32), ("tables", ctypes.c_uint8 * 21120), ("block_state", ctypes.c_int32),
                ("dict_length", ctypes.c_uint32), ("bfinal", ctypes.c_uint32), ("crc_flag", ctypes.c_uint32),
                ("rest", ctypes.c_uint8 * (1 << 17))]


FINISHED, CHECK_GZIP = 5, 1  # ISAL_BLOCK_FINISH, ISAL_GZIP


class Gzip:
    """Unpacks a gzip file with ISA-L, the library behind igzip and fastp, checking the checksum of every part.

    It does in one thread what rapidgzip needs four for. The library is called from here, because reading it through a
    pipe from igzip would cost more.
    """

    def __init__(self, file, begun):
        self.library = ctypes.CDLL("libisal.so.2")
        self.file, self.state, self.input = file, InflateState(), np.empty(1 << 20, dtype=np.uint8)
        self.input[:len(begun)] = begun
        self.here = ctypes.byref(self.state)
        self.library.isal_inflate_init(self.here)
        self.state.crc_flag = CHECK_GZIP
        self.state.next_in, self.state.avail_in = self.input.ctypes.data, len(begun)

    def readinto(self, target):
        """Fills an array with text and returns how many bytes that was: fewer than fit only at the end of the file."""
        state = self.state
        state.next_out, state.avail_out = target.ctypes.data, len(target)
        while state.avail_out:
            if not state.avail_in:
                state.avail_in = self.file.readinto(self.input)
                state.next_in = self.input.ctypes.data
                if not state.avail_in:
                    if state.block_state != FINISHED:
                        raise GateError(f"{self.file.name} ends in the middle of its gzip data: is it complete?")
                    break
            if state.block_state == FINISHED:  # more follows, so another gzip part begins
                self.library.isal_inflate_reset(self.here)
            code = self.library.isal_inflate(self.here)
            if code:
                raise GateError(f"{self.file.name} is damaged: its gzip data cannot be unpacked (ISA-L error {code})")
        return len(target) - state.avail_out


def blocks(path, spare):
    """The text of a FASTQ file, gzipped or not, as (array, size) with the text at array[HEAD:size].

    Arrays come from the queue `spare` when it has any, so that memory is used again.
    """
    with open(path, "rb", buffering=0) as file:
        begun = file.read(2)
        while len(begun) == 1 and (more := file.read(1)):  # a pipe may give one byte at first
            begun += more
        begun = np.frombuffer(begun, dtype=np.uint8)
        zipped = begun[:2].tobytes() == b"\x1f\x8b"
        source = Gzip(file, begun) if zipped else file
        while True:
            try:
                text = spare.get_nowait()
            except queue.Empty:
                text = np.empty(HEAD + BLOCK + SLACK, dtype=np.uint8)
            size = HEAD
            if not zipped:
                text[size:size + len(begun)], size, begun = begun, size + len(begun), begun[:0]
            while size < HEAD + BLOCK:  # a pipe gives less than was asked for
                got = source.readinto(text[size:HEAD + BLOCK])
                if not got:
                    break
                size += got
            if size == HEAD:
                return
            yield text, size


GPU_AUTO_TABLE_MIN = 1 << 20  # auto-enable GPU k-mer gate when hash table has >= 1M slots (e.g. screen_v2+)


def maybe_gpu_gate(donor):
    """Returns (GpuGate, Lock) when GPU gating is enabled and available, else (None, None)."""
    mode = os.environ.get("WALLABY_GPU_GATE", "auto").strip().lower()
    if mode in ("0", "off", "false", "no"):
        return None, None
    force = mode in ("1", "on", "true", "yes")
    if not force and donor.table.size < GPU_AUTO_TABLE_MIN:
        return None, None
    try:
        from .gpu_gate import GpuGate, gpu_usable
        if not gpu_usable():
            return None, None
        return GpuGate(donor.sieve, donor.table, donor.k), threading.Lock()
    except Exception as error:
        print(f"gate: GPU unavailable ({error}), using CPU", file=sys.stderr, flush=True)
        return None, None


def scanned(path, texts, donor, totals, quality, gpu=None, gpu_lock=None):
    """The reads of one file, as (array, where each read starts, which ones hit, how each begins, how many) per block of text."""
    left = np.empty(0, dtype=np.uint8)
    scan_with = None if gpu is not None else (donor.k, donor.sieve, donor.mask, donor.place, donor.table, donor.shift)
    for text, size, last in with_last(texts):
        at = HEAD - len(left)
        text[at:HEAD] = left
        if last and text[size - 1] != 10:  # the last line may lack its newline
            text[size], size = 10, size + 1
        most = (size - at) // 6 + 2  # no record is shorter than six bytes
        starts, hits, heads = np.empty(most, dtype=np.int64), np.empty(most, dtype=np.uint8), np.empty(most, dtype=np.uint64)
        if gpu is not None:
            reads, end, wrong = scan_records(text, at, size, starts, heads, totals, quality)
            if reads:
                with gpu_lock:
                    hits[:reads] = gpu.match_chunk(text[at:end], expected_reads=reads)
        else:
            reads, end, wrong = scan(text, at, size, *scan_with, starts, hits, heads, totals, quality)
        blank = last and not text[end:size].tobytes().strip()  # empty lines after the last read do no harm
        if not blank and (wrong or last or size - end > HEAD):
            raise GateError(f"{path}: read {totals[0] + 1:,} is not a whole FASTQ record of four lines")
        left = text[end:size].copy()
        yield text, starts, hits, heads, reads


def with_last(items):
    """Adds to each (a, b) whether it is the last one."""
    items = iter(items)
    held = next(items, None)
    while held is not None:
        following = next(items, None)
        yield *held, following is None
        held = following


def ahead(items):
    """Runs a generator in a thread of its own, up to AHEAD items before they are asked for."""
    ready = queue.Queue(AHEAD)

    def run():
        with suppress(queue.ShutDown):  # raised when nobody wants the rest
            try:
                for each in items:
                    ready.put((each, None))
                ready.put((None, StopIteration))
            except Exception as error:
                ready.put((None, error))

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    try:
        while True:
            each, end = ready.get()
            if end is StopIteration:
                return
            if end is not None:
                raise end
            yield each
    finally:
        ready.shutdown(immediate=True)
        worker.join(timeout=5.0)


# --- the whole of it -----------------------------------------------------------------------------------------------

def gate(mates, donor_fasta, out, k=15, threads=2):
    """Writes the pairs that could touch the donor to the binary file `out`, and returns what was seen as a dict.

    One thread per file unpacks and scans. With four, unpacking and scanning get a thread each. More would not help: a
    gzip file has to be unpacked from start to end.
    """
    began, donor = time.monotonic(), Donor(donor_fasta, k)
    streams = []
    try:
        gpu, gpu_lock = maybe_gpu_gate(donor)
        if gpu is not None:
            donor.close()
            donor.kmers = np.empty(0, dtype=np.uint64)
        totals, quality = np.zeros((2, 5), dtype=np.int64), np.zeros((2, 2, CYCLES), dtype=np.int64)
        spares = [queue.SimpleQueue(), queue.SimpleQueue()]
        for number, path in enumerate(mates):
            texts = blocks(path, spares[number])
            reads = scanned(path, ahead(texts) if threads >= 4 else texts, donor, totals[number], quality[number], gpu, gpu_lock)
            streams.append(ahead(reads) if threads >= 2 else reads)
        result, molecules, noted = np.empty(2 * (HEAD + BLOCK), dtype=np.uint8), np.empty(HEAD + BLOCK, dtype=np.uint64), []
        pairs = passed = 0
        held, at = [None, None], [0, 0]
        while True:
            for each in (0, 1):
                while held[each] is None or at[each] == held[each][-1]:
                    if held[each] is not None:
                        spares[each].put(held[each][0])
                    held[each], at[each] = next(streams[each], None), 0
                    if held[each] is None:
                        break
            if held[0] is None or held[1] is None:
                break
            (*first, one), (*second, two) = held
            count = min(one - at[0], two - at[1])
            used, kept, found, unlike = join(*first, at[0], *second, at[1], count, result, molecules)
            if unlike >= 0:
                raise GateError(f"pair {pairs + unlike + 1:,} has two different names, so {mates[0]} and {mates[1]} are not in step")
            out.write(memoryview(result)[:used])
            noted.append(molecules[:found].copy())
            pairs, passed, at = pairs + count, passed + kept, [at[0] + count, at[1] + count]
        if held[0] is not held[1]:
            longer, shorter = (mates[0], mates[1]) if held[0] is not None else (mates[1], mates[0])
            raise GateError(f"{longer} has more reads than {shorter}, which has {pairs:,}: they are not two halves of the same pairs")
        out.flush()
        return summary(pairs, passed, totals, quality, np.concatenate([*noted, molecules[:0]]), donor, time.monotonic() - began, gpu is not None)
    finally:
        for stream in streams:
            with suppress(Exception):
                stream.close()
        donor.close()


def summary(pairs, passed, totals, quality, molecules, donor, seconds, gpu=False):
    """The stats file's content."""
    reads, bases, sampled, gc, good = totals.sum(axis=0).tolist()
    lengths = [int(mate[1]) / max(1, pairs) for mate in totals]
    used = resource.getrusage(resource.RUSAGE_SELF)
    return {
        "pairs": pairs, "passed": passed, "bases": totals[:, 1].tolist(), "mean_length": [round(each, 2) for each in lengths],
        "gc": round(gc / max(1, sampled), 5), "q30": round(good / max(1, sampled), 5),
        "quality": [[round(total / count - 33, 2) for total, count in zip(*mate.tolist()) if count] for mate in quality],
        "duplication": round(1 - len(distinct(molecules)) / len(molecules), 5) if len(molecules) else 0.0,
        "sampled_one_in": SAMPLE, "k": donor.k, "donor_kmers": donor.n_kmers if hasattr(donor, "n_kmers") else len(getattr(donor, "kmers", None) or ()),
        "expected_by_chance": round(donor.by_chance([round(each) for each in lengths]), 6),
        "seconds": round(seconds, 2), "cpu_seconds": round(used.ru_utime + used.ru_stime, 2),
        "gpu": gpu,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m wallaby.gate", description=__doc__.split("\n")[0])
    parser.add_argument("mates", nargs=2, metavar="FASTQ", help="the two files of a pair, gzipped or not")
    parser.add_argument("--donor", required=True, help="FASTA file of the donor, the one its index was built from")
    parser.add_argument("-k", type=int, default=15, help="bases in a row that a read must share with the donor; no more than the aligner's -k")
    parser.add_argument("--threads", type=int, default=2, help="1, 2 or 4: more do not help")
    parser.add_argument("--out", default="-", help="where the interleaved pairs go, - for standard output")
    parser.add_argument("--stats", help="JSON file for what was counted")
    options = parser.parse_args(argv)
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)  # stop quietly, as other programs do, when the next one in the pipe has stopped
    try:
        with open(1 if options.out == "-" else options.out, "wb", closefd=options.out != "-") as out:
            stats = gate(options.mates, options.donor, out, options.k, options.threads)
    except (GateError, OSError) as error:
        print(f"gate: {error}", file=sys.stderr, flush=True)
        return 1  # allow finally/atexit cleanup (e.g. gpu_gate temp/CUDA teardown)
    if options.stats:
        Path(options.stats).write_text(json.dumps(stats))
    device = "GPU" if stats.get("gpu") else "CPU"
    print(f"gate: {stats['passed']:,} of {stats['pairs']:,} pairs may touch the donor, in {stats['seconds']} s ({device})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
