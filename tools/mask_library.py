"""Masks, in a library of donor sequences, every stretch whose k-mers also occur in a genome, and drops sequences that are too much in it.

    python tools/mask_library.py data/ref_genomes/transposons/candidates_unmasked.fa data/ref_genomes/human/hg38.analysisSet.fa.gz \
        -k 25 --max-shared-share 0.02 --out nonhuman_tes.fa --report nonhuman_tes.report.tsv --summary nonhuman_tes.summary.json

A read that joins a donor element to human sequence says something only if the element is not already in the human genome. This
finds what is: every k-mer (default 20, both strands) of the library that also occurs in the genome. Each such stretch is replaced
by N in a copy of the library, and a sequence is dropped when
  * more than `--max-shared-share` of its k-mers are in the genome (default 1, which never drops; 0.02 is "a relative of a human
    element"), counting only k-mers that are not low-complexity, so that a poly(A) tail or a (TA)n run is neither held against a
    sequence nor needed to save it (a low-complexity k-mer that is in the genome is still masked); or
  * more than `--max-masked-fraction` of its bases are masked (default 0.5; 1 keeps everything that the first rule keeps).
Nothing else is changed (the output is upper case). A k-mer is low-complexity when its DUST-style score is at least `--dust`
(default 2.0, as the `dustmasker` default: the number of pairs of equal triplets in the k-mer, over the number of triplets less one;
poly(A) scores 11.5, (AT)n 5.5, a random k-mer 0.2; 0 turns the filter off).

How it stays small. Only the library's k-mers are kept in memory, in an open-addressing hash set (numpy arrays: a few MB for a 1 MB
library). The genome is read once, in chunks of `--chunk-bases` bases (plain or gzip, any number of files), every window of k bases
of a chunk is looked up in that set, and the chunk is forgotten. A k-mer is the smaller of its code and its reverse complement's, so
both strands are found; windows with a base that is not A, C, G or T (N, IUPAC codes) and windows that would join two sequences
are skipped; case is ignored. Neighbouring chunks overlap by k-1 bases so that no window is lost and none is counted twice.
The memory of a run is about 80 bytes per chunk base (80 MB for the default 1 M bases) plus about 50 bytes per distinct library k-mer
(15 MB for a 300 kb library), whatever the genome's size. Measured: a 60 Mb genome in 3.4 s and 140 MB, so about 3 minutes for 3.1 Gb.
It uses one thread. Running it on its own output, with nothing to drop, is the check that nothing shared is left (`windows_hit` is 0).

Outputs
    --out        the masked library, FASTA, 80 columns, headers as they were; dropped sequences are left out
    --report     TSV, one line per library sequence: length; windows (k-mers made of A, C, G, T) and windows_hit (those in the genome);
                 kmers and shared_kmers (the same without the low-complexity ones) and share; masked_bp, masked_fraction; action
                 (kept, masked or removed); intervals; max_genome_copies
    --intervals  TSV, one line per masked stretch (default: the report's name with .intervals.tsv): element, start, end (1-based,
                 inclusive), windows_hit, genome copies of its k-mers (min, max) and one place of the genome where it was found
                 (file:sequence:position, position of the k-mer's first base, 1-based): that is the reason for the mask.
    --summary    JSON: the settings, the genome files, and the totals (sequences, kept, masked, removed, windows shared).
"""
import argparse
import gzip
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

MAX_K = 31  # a k-mer is 2 bits a base in a uint64, and the all-ones value stays free to mark an empty slot
_MULTIPLIER = np.uint64(0x9E3779B97F4A7C15)  # Fibonacci hashing: the high bits of code * this spread any pattern of codes
_EMPTY = np.uint64(0xFFFFFFFFFFFFFFFF)
_CODES = np.full(256, 4, dtype=np.uint8)  # 0..3 for A, C, G, T in either case, 4 for every other byte
for _base, _code in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _CODES[_base] = _code


def window_codes(sequence, k):
    """The canonical code of every window of k bases of `sequence` (bytes) that holds only A, C, G, T.

    Returns (codes, starts): a uint64 array and the 0-based position of each window's first base. The canonical code is the smaller of
    the window's code and its reverse complement's (A=0, C=1, G=2, T=3, first base highest), so both strands give the same number.
    """
    bases = _CODES[np.frombuffer(sequence, dtype=np.uint8)]
    count = bases.size - k + 1
    if count <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.int64)
    bad = bases > 3
    if bad.any():
        running = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
        starts = np.flatnonzero(running[k:] - running[:-k] == 0)  # windows without a bad base
        bases = np.where(bad, 0, bases).astype(np.uint8)
    else:
        starts = np.arange(count, dtype=np.int64)
    if starts.size == 0:
        return np.empty(0, dtype=np.uint64), starts
    complement = (3 - bases).astype(np.uint8)
    forward = np.zeros(count, dtype=np.uint64)
    reverse = np.zeros(count, dtype=np.uint64)
    for at in range(k):
        forward <<= np.uint64(2)
        forward |= bases[at:at + count]
        reverse |= complement[at:at + count].astype(np.uint64) << np.uint64(2 * at)  # the reverse complement reads the other way
    return np.minimum(forward, reverse)[starts], starts


def dust_scores(sequence, k):
    """A DUST-style low-complexity score for every window of k bases (float array, one per window start).

    The score is the number of pairs of equal triplets inside the window divided by the number of triplets less one: poly(A) of 25
    scores 253 / 22 = 11.5, (AT)n 5.5, a repeat of period 4 about 2.5, one of period 6 about 1.5 and a random 25-mer about 0.2.
    A window with a base that is not A, C, G or T gets an arbitrary score (callers use only windows that `window_codes` gives).
    """
    bases = _CODES[np.frombuffer(sequence, dtype=np.uint8)].astype(np.int32)
    count = bases.size - k + 1
    if count <= 0:
        return np.empty(0, dtype=np.float64)
    triplets = bases[:-2] * 16 + bases[1:-1] * 4 + bases[2:]
    bad = (bases[:-2] > 3) | (bases[1:-1] > 3) | (bases[2:] > 3)
    triplets = np.where(bad, -1 - np.arange(triplets.size), triplets)  # a triplet with a bad base equals no other
    width = k - 2  # triplets in a window
    pairs = np.zeros(count, dtype=np.int64)
    for gap in range(1, width):  # the pair (i, i + gap) is inside the windows that start in [i + gap - width + 1, i]
        same = triplets[:-gap] == triplets[gap:]
        running = np.concatenate(([0], np.cumsum(same, dtype=np.int64)))
        pairs += running[width - gap:width - gap + count] - running[:count]
    return pairs / (width - 1)


class KmerSet:
    """A set of k-mer codes (uint64) as an open-addressing hash table of numpy arrays, with the position of each code as its value.

    `lookup` takes any number of codes and returns, for each, the index it had in the array the set was made from, or -1. Only the
    members are stored, so a genome of any size can be looked up in it chunk by chunk.
    """

    def __init__(self, codes):
        codes = np.asarray(codes, dtype=np.uint64)
        if codes.size and np.any(codes == _EMPTY):
            raise ValueError("the code 2**64-1 cannot be stored")
        self.bits = max(4, math.ceil(math.log2(max(2, 2 * codes.size))))  # at most half full, so a search ends after a probe or two
        self.mask = (1 << self.bits) - 1
        self.keys = np.full(1 << self.bits, _EMPTY, dtype=np.uint64)
        self.values = np.full(1 << self.bits, -1, dtype=np.int64)
        slot = self._slot(codes)
        pending = np.arange(codes.size)
        placed = np.zeros(codes.size, dtype=bool)
        while pending.size:  # every round puts one code in each empty slot that some pending code wants; the rest move to the next slot
            wanted = slot[pending]
            free = pending[self.keys[wanted] == _EMPTY]
            if free.size:
                _, first = np.unique(slot[free], return_index=True)
                chosen = free[first]
                self.keys[slot[chosen]] = codes[chosen]
                self.values[slot[chosen]] = chosen
                placed[chosen] = True
                pending = pending[~placed[pending]]
            slot[pending] = (slot[pending] + 1) & self.mask

    def _slot(self, codes):
        return ((codes * _MULTIPLIER) >> np.uint64(64 - self.bits)).astype(np.intp)

    def lookup(self, codes):
        codes = np.asarray(codes, dtype=np.uint64)
        found = np.full(codes.size, -1, dtype=np.int64)
        where = np.arange(codes.size)
        slot = self._slot(codes)
        while where.size:
            here = self.keys[slot]
            same = here == codes
            found[where[same]] = self.values[slot[same]]
            go_on = ~same & (here != _EMPTY)  # an empty slot ends the search: the code is not there
            where, codes, slot = where[go_on], codes[go_on], (slot[go_on] + 1) & self.mask
        return found


def open_binary(path):
    """A file opened for reading as bytes, unzipped when it starts with the gzip magic number (whatever its name)."""
    handle = open(path, "rb")
    magic = handle.read(2)
    handle.seek(0)
    if magic == b"\x1f\x8b":
        handle.close()
        return gzip.open(path, "rb")
    return handle


def read_fasta(path):
    """[(header line without '>', sequence as upper-case bytes)] of a (small) FASTA file."""
    records, header, parts = [], None, []
    with open_binary(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(b">"):
                if header is not None:
                    records.append((header, b"".join(parts).upper()))
                header, parts = line[1:].decode("utf-8", "replace"), []
            elif line and header is not None:
                parts.append(line)
    if header is not None:
        records.append((header, b"".join(parts).upper()))
    return records


def genome_chunks(path, k, chunk_bases):
    """Yield (sequence name, position of the chunk's first base, bytes) for a FASTA file, read in pieces of about `chunk_bases`.

    Pieces of one sequence overlap by k-1 bases (the windows that cross the join are in the later piece, and no window is in two),
    and a piece never holds bases of two sequences, so no window joins them.
    """
    keep = k - 1
    name, pieces, fresh, start = None, [], 0, 0

    def cut():
        nonlocal pieces, fresh, start
        data = b"".join(pieces)
        out = (name, start, data) if fresh and len(data) >= k else None
        tail = data[len(data) - keep:] if len(data) > keep else data
        start += len(data) - len(tail)
        pieces, fresh = ([tail] if tail else []), 0
        return out

    with open_binary(path) as handle:
        for line in handle:
            if line.startswith(b">"):
                out = cut()
                if out:
                    yield out
                name = line[1:].split(None, 1)[0].decode("utf-8", "replace") if line[1:].strip() else ""
                pieces, fresh, start = [], 0, 0
                continue
            line = line.strip()
            if line:
                pieces.append(line)
                fresh += len(line)
                if fresh >= chunk_bases:
                    out = cut()
                    if out:
                        yield out
    out = cut()
    if out:
        yield out


class Library:
    """The elements of the library and, for every window of k bases, the index of its canonical k-mer among the distinct ones.

    `counted[i]` says, for the windows of element i, whether each is counted in the share of k-mers (it is not low-complexity).
    """

    def __init__(self, records, k, dust=2.0):
        self.k, self.records = k, records
        coded = [window_codes(sequence, k) for _, sequence in records]
        every = np.concatenate([codes for codes, _ in coded]) if coded else np.empty(0, dtype=np.uint64)
        self.kmers, inverse = np.unique(every, return_inverse=True)
        self.starts, self.ids, self.counted, at = [], [], [], 0
        for (codes, starts), (_, sequence) in zip(coded, records):
            self.starts.append(starts)
            self.ids.append(inverse[at:at + codes.size])
            self.counted.append(dust_scores(sequence, k)[starts] < dust if dust else np.ones(starts.size, dtype=bool))
            at += codes.size


def scan_genomes(library, paths, chunk_bases=1_000_000, progress=None):
    """Look every window of every genome up in the library's k-mers.

    Returns (copies, first_at, bases): how many times each distinct k-mer of the library occurs in the genome files, where it was first
    found ("file:sequence:position", 1-based, or "" when it was not found), and how many bases were read.
    """
    k = library.k
    members = KmerSet(library.kmers)
    copies = np.zeros(library.kmers.size, dtype=np.int64)
    first_at = [""] * library.kmers.size
    bases = 0
    for path in paths:
        label = Path(path).name
        for name, start, data in genome_chunks(path, k, chunk_bases):
            bases += len(data) - (k - 1 if start else 0)
            codes, starts = window_codes(data, k)
            found = members.lookup(codes)
            hit = found >= 0
            if hit.any():
                ids, where = found[hit], starts[hit]
                distinct, first, count = np.unique(ids, return_index=True, return_counts=True)
                new = copies[distinct] == 0
                for each, one in zip(distinct[new], first[new]):
                    first_at[each] = f"{label}:{name}:{start + int(where[one]) + 1}"
                copies[distinct] += count
            if progress:
                progress(bases)
    return copies, first_at, bases


def intervals_of(covered):
    """[(start, end)] of the runs of True in a boolean array, 0-based, end exclusive."""
    edges = np.diff(np.concatenate(([0], covered.astype(np.int8), [0])))
    return list(zip(np.flatnonzero(edges == 1).tolist(), np.flatnonzero(edges == -1).tolist()))


def mask_library(library, copies, first_at, max_masked_fraction=0.5, max_shared_share=1.0):
    """Decide, for every element, what is masked and whether it stays.

    Returns [{name, length, windows, windows_hit, kmers, shared_kmers, share, masked, fraction, action, sequence, intervals}].
    """
    k, results = library.k, []
    for (header, sequence), starts, ids, counted in zip(library.records, library.starts, library.ids, library.counted):
        hit = copies[ids] > 0
        length = len(sequence)
        began = starts[hit]
        change = np.bincount(began, minlength=length + 1)[:length + 1] - np.bincount(began + k, minlength=length + 1)[:length + 1]
        covered = np.cumsum(change)[:length] > 0
        masked = int(covered.sum())
        fraction = masked / length if length else 0.0
        kmers, shared = int(counted.sum()), int((hit & counted).sum())
        share = shared / kmers if kmers else 0.0
        action = "removed" if (share > max_shared_share or fraction > max_masked_fraction) else ("masked" if masked else "kept")
        pieces = []
        masked_sequence = bytearray(sequence)
        for start, end in intervals_of(covered):
            inside = hit & (starts >= start) & (starts + k <= end)
            copy_counts = copies[ids[inside]]
            pieces.append({"start": start + 1, "end": end, "windows_hit": int(inside.sum()), "copies_min": int(copy_counts.min()),
                           "copies_max": int(copy_counts.max()), "found_at": first_at[int(ids[inside][0])]})
            masked_sequence[start:end] = b"N" * (end - start)
        results.append({"name": header, "length": length, "windows": int(starts.size), "windows_hit": int(hit.sum()), "kmers": kmers,
                        "shared_kmers": shared, "share": share, "masked": masked, "fraction": fraction, "action": action,
                        "sequence": bytes(masked_sequence), "intervals": pieces})
    return results


def write_outputs(results, out, report, intervals):
    with open(out, "w", encoding="utf-8", newline="\n") as fasta:
        for each in results:
            if each["action"] == "removed":
                continue
            fasta.write(f">{each['name']}\n")
            text = each["sequence"].decode("ascii", "replace")
            fasta.writelines(text[at:at + 80] + "\n" for at in range(0, len(text), 80))
    with open(report, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("element\tlength\twindows\twindows_hit\tkmers\tshared_kmers\tshare\tmasked_bp\tmasked_fraction\taction\tintervals\tmax_genome_copies\n")
        for each in results:
            name = each["name"].split(None, 1)[0]
            top = max((piece["copies_max"] for piece in each["intervals"]), default=0)
            handle.write(f"{name}\t{each['length']}\t{each['windows']}\t{each['windows_hit']}\t{each['kmers']}\t{each['shared_kmers']}\t"
                         f"{each['share']:.4f}\t{each['masked']}\t{each['fraction']:.4f}\t{each['action']}\t{len(each['intervals'])}\t{top}\n")
    with open(intervals, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("element\tstart\tend\tlength\twindows_hit\tgenome_copies_min\tgenome_copies_max\tfound_at\taction\n")
        for each in results:
            name = each["name"].split(None, 1)[0]
            for piece in each["intervals"]:
                handle.write(f"{name}\t{piece['start']}\t{piece['end']}\t{piece['end'] - piece['start'] + 1}\t{piece['windows_hit']}\t"
                             f"{piece['copies_min']}\t{piece['copies_max']}\t{piece['found_at']}\t{each['action']}\n")


def summary_of(results, arguments, paths, bases, seconds):
    """The settings and totals of a run, as a dict."""
    return {"k": arguments.k, "dust": arguments.dust, "max_shared_share": arguments.max_shared_share,
            "max_masked_fraction": arguments.max_masked_fraction, "library": str(arguments.library),
            "genomes": [{"file": Path(path).name, "bytes": Path(path).stat().st_size} for path in paths], "genome_bases_read": bases,
            "sequences": len(results), "kept": sum(each["action"] == "kept" for each in results),
            "masked": sum(each["action"] == "masked" for each in results), "removed": sum(each["action"] == "removed" for each in results),
            "windows": sum(each["windows"] for each in results), "windows_shared": sum(each["windows_hit"] for each in results),
            "windows_shared_in_written": sum(each["windows_hit"] for each in results if each["action"] != "removed"),
            "masked_bases": sum(each["masked"] for each in results if each["action"] != "removed"), "seconds": round(seconds, 1)}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mask_library", description=__doc__.split("\n\n")[0])
    parser.add_argument("library", help="FASTA of the library (plain or .gz)")
    parser.add_argument("genome", nargs="+", help="FASTA of the genome (plain or .gz); more than one file is read in turn")
    parser.add_argument("-k", type=int, default=20, help="k-mer length, 8 to 31 (default 20)")
    parser.add_argument("-o", "--out", help="masked library (default: LIBRARY.masked.fa beside the library)")
    parser.add_argument("-r", "--report", help="report per sequence (default: OUT.report.tsv)")
    parser.add_argument("--intervals", help="report per masked stretch (default: OUT.intervals.tsv)")
    parser.add_argument("--summary", help="JSON with the settings and totals (default: not written)")
    parser.add_argument("--max-shared-share", type=float, default=1.0,
                        help="drop sequences with more than this share of their (not low-complexity) k-mers in the genome (default 1: never)")
    parser.add_argument("--max-masked-fraction", type=float, default=0.5, help="drop sequences with more than this fraction masked (default 0.5; 1 keeps all)")
    parser.add_argument("--dust", type=float, default=2.0, help="DUST-style score from which a k-mer is low-complexity (default 2.0; 0 counts every k-mer)")
    parser.add_argument("--chunk-bases", type=int, default=1_000_000, help="genome bases looked up at a time (default 1,000,000)")
    parser.add_argument("-q", "--quiet", action="store_true", help="no progress lines")
    arguments = parser.parse_args(argv)
    if not 8 <= arguments.k <= MAX_K:
        parser.error(f"-k must be between 8 and {MAX_K}")
    if not 0 <= arguments.max_masked_fraction <= 1 or not 0 <= arguments.max_shared_share <= 1:
        parser.error("--max-masked-fraction and --max-shared-share must be between 0 and 1")
    if arguments.dust < 0:
        parser.error("--dust must not be negative")
    if arguments.chunk_bases < 2 * arguments.k:
        parser.error("--chunk-bases must be at least 2 * k")
    library_path = Path(arguments.library)
    out = Path(arguments.out) if arguments.out else library_path.with_name(library_path.name.removesuffix(".gz").rsplit(".", 1)[0] + ".masked.fa")
    report = Path(arguments.report) if arguments.report else out.with_name(out.stem + ".report.tsv")
    intervals = Path(arguments.intervals) if arguments.intervals else out.with_name(out.stem + ".intervals.tsv")

    records = read_fasta(library_path)
    if not records:
        parser.error(f"{library_path} holds no sequences")
    began = time.monotonic()
    library = Library(records, arguments.k, arguments.dust)
    say = (lambda text: None) if arguments.quiet else (lambda text: print(text, file=sys.stderr, flush=True))
    say(f"{len(records)} sequences, {sum(len(sequence) for _, sequence in records):,} bases, {library.kmers.size:,} distinct {arguments.k}-mers, "
        f"{sum(int(each.sum()) for each in library.counted):,} of {sum(each.size for each in library.counted):,} windows counted (not low-complexity)")
    last = [0]

    def progress(bases):
        if bases - last[0] >= 250_000_000:
            last[0] = bases
            say(f"  {bases / 1e9:.2f} Gbases read, {time.monotonic() - began:.0f} s")

    copies, first_at, bases = scan_genomes(library, arguments.genome, arguments.chunk_bases, progress)
    results = mask_library(library, copies, first_at, arguments.max_masked_fraction, arguments.max_shared_share)
    write_outputs(results, out, report, intervals)
    summary = summary_of(results, arguments, arguments.genome, bases, time.monotonic() - began)
    if arguments.summary:
        Path(arguments.summary).write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    say(f"{bases:,} genome bases read in {summary['seconds']:.0f} s: {int((copies > 0).sum()):,} of the library's {arguments.k}-mers occur in it "
        f"({summary['windows_shared']:,} of {summary['windows']:,} windows); {summary['kept']} sequences untouched, {summary['masked']} masked "
        f"({summary['masked_bases']:,} bases), {summary['removed']} removed; {summary['sequences'] - summary['removed']} written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
