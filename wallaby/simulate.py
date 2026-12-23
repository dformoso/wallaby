"""Simulates paired-end reads with planted donor integrations, and the truth about them.

Usage: python -m wallaby.simulate OUT_DIR [options]

Writes a synthetic recipient genome with its genes, a copy of the donor genome, gzipped
FASTQ files for a few samples, and the truth to score a pipeline against. Every random
choice comes from one seed, so the same options give the same files whatever the number
of threads (for one version of numpy).

All coordinates in the truth are 1-based and inclusive. A site is the recipient up to
left_junction, then the donor piece (reverse complemented when the orientation is "-"),
then the recipient from right_junction on. When a site has microhomology, the last
bases of the donor piece equal the last deleted recipient bases, so a mapper may place
the right junction up to that many bases earlier.

Reads are named sample_01.000000123/1 and /2. truth_fragments.tsv.gz has one row per
chimeric pair, named by qname (the read name without /1 or /2), with the junction it
was cut across ("L" or "R"), its kind ("split" when the junction lies inside a read,
"discordant" when it lies in the unsequenced part between the mates), the fragment
length, and the number of bases before the junction along the fragment, along read 1
and along read 2 (-1 when the read does not cover it). spans_both is 1 when the
fragment also crosses the site's other junction.
"""
import argparse
import bisect
import gzip
import json
import math
import os
import shutil
import time
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

ROOT = Path(__file__).resolve().parent.parent
DONOR = ROOT / "data" / "ref_genomes" / "hpv" / "hpv16.fa"

ADAPTERS = (b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA")
CHUNK_PAIRS = 200_000
CHROMOSOME_SHARES = (0.5, 0.3, 0.2)
GENES_PER_MEGABASE = 30
GENE_SPACE = 0.6
EDGE = 2000
DECOYS = 12
REPEAT_LENGTHS = (300, 700, 1500, 3000, 6000)
REPEAT_FRACTION = 0.02
TRACT_UNITS = (b"A", b"CA", b"A", b"CA", b"T", b"GT")
EXPECTED_FRAGMENTS = (6, 15, 40, 120)
FLANK = 800
MIN_OVERLAP = 5
MEAN_FRAGMENT, SD_FRAGMENT, MAX_FRAGMENT, MIN_SHORT_FRAGMENT = 300, 50, 700, 30
SHORT_FRACTION = 0.02
DUPLICATE_FRACTION = 0.08
COMPLEX_FRACTION = 0.0005
COMPLEX_TRACT = 1000
A_RICH_WINDOW = 80
QUALITY_START, QUALITY_END, QUALITY_DIP = 41, 30, 7
BAD_TAIL_FRACTION, BAD_TAIL_LENGTH = 0.03, 15
UNKNOWN_RATE = 1e-4
PHRED_OFFSET = 33
BLOCK_ROWS = 2048
FRAGMENT_COLUMNS = [
    "sample", "qname", "site_id", "junction", "kind", "fragment_length",
    "junction_offset", "read1_offset", "read2_offset", "spans_both",
]

BASES = np.frombuffer(b"ACGT", dtype=np.uint8)
BASE_TABLE = b"A" * 76 + b"T" * 76 + b"C" * 52 + b"G" * 52
COMPLEMENT = bytes.maketrans(b"ACGTN", b"TGCAN")
BASE_CODE = np.zeros(256, dtype=np.uint8)
BASE_CODE[BASES] = np.arange(4)
ERROR_PROBABILITY = 10.0 ** (-(np.arange(256) - PHRED_OFFSET) / 10)

WORKER = {}


@dataclass
class Recipient:
    """The synthetic host: chromosome names and lengths, with all their bases in one array."""
    names: list
    lengths: np.ndarray
    bases: np.ndarray

    def __post_init__(self):
        self.offsets = np.cumsum(self.lengths) - self.lengths
        self.weights = self.lengths / self.lengths.sum()

    def chromosome(self, name):
        """Returns the bases of one chromosome as a view, so writing to it edits the genome."""
        index = self.names.index(name)
        start = int(self.offsets[index])
        return self.bases[start:start + int(self.lengths[index])]


def translate(values, table):
    """Maps every byte of an array through a 256-byte table."""
    return np.frombuffer(bytearray(values.tobytes().translate(table)), dtype=np.uint8)


def reverse_complement(bases):
    """Returns the reverse complement of an array of bases."""
    return translate(bases[::-1], COMPLEMENT)


def random_bases(rng, count):
    """Returns count random bases, with about 41 percent of them G or C."""
    raw = rng.bit_generator.random_raw(-(-count // 8)).view(np.uint8)[:count]
    return translate(raw, BASE_TABLE)


def other_bases(rng, bases):
    """Returns for every base a different base chosen at random."""
    return BASES[(BASE_CODE[bases] + rng.integers(1, 4, bases.size)) % 4]


def write_text(path, text):
    """Writes text with plain newlines on every platform."""
    Path(path).write_bytes(text.encode())


def read_sequence(path):
    """Returns the first record of a FASTA file as an array of uppercase bases."""
    lines = Path(path).read_bytes().split(b">")[1].splitlines()[1:]
    return np.frombuffer(b"".join(lines).upper(), dtype=np.uint8)


def write_fasta(path, records, width=70):
    """Writes (name, bases) records as FASTA with lines of a fixed width."""
    with open(path, "wb") as file:
        for name, bases in records:
            file.write(f">{name}\n".encode())
            whole = bases.size // width * width
            lines = np.empty((whole // width, width + 1), dtype=np.uint8)
            lines[:, :width] = bases[:whole].reshape(-1, width)
            lines[:, width] = 10
            file.write(lines.tobytes())
            if whole < bases.size:
                file.write(bases[whole:].tobytes() + b"\n")


def make_recipient(rng, megabases):
    """Returns random chromosomes that hold 50, 30 and 20 percent of the requested size."""
    lengths = np.array([round(megabases * 1e6 * share) for share in CHROMOSOME_SHARES])
    names = [f"chr{number}" for number in range(1, len(lengths) + 1)]
    return Recipient(names, lengths, random_bases(rng, int(lengths.sum())))


def gene_shape(rng):
    """Draws the exon lengths, and the intron lengths between them, of one gene."""
    count = int(rng.integers(2, 9))
    exons = np.clip(rng.lognormal(math.log(160), 0.6, count), 90, 2000).astype(int)
    introns = np.clip(rng.lognormal(math.log(1500), 1.0, count - 1), 300, 30000).astype(int)
    return exons.tolist(), introns.tolist()


def chromosome_genes(rng, name, length, count):
    """Lays out up to count genes on a chromosome from left to right, with random gaps."""
    shapes = [gene_shape(rng) for _ in range(count)]
    sizes = np.array([sum(exons) + sum(introns) for exons, introns in shapes])
    space = length - 2 * EDGE
    fitting = int(np.searchsorted(np.cumsum(sizes), GENE_SPACE * space, side="right"))
    shapes, sizes = shapes[:fitting], sizes[:fitting]
    cuts = np.sort(rng.integers(0, space - sizes.sum() + 1, size=fitting))
    starts = EDGE + 1 + cuts + np.cumsum(sizes) - sizes
    genes = []
    for (exon_lengths, intron_lengths), start in zip(shapes, starts):
        exons, position = [], int(start)
        for index, size in enumerate(exon_lengths):
            exons.append((position, position + size - 1))
            position += size + (intron_lengths[index] if index < len(intron_lengths) else 0)
        strand = "+" if rng.random() < 0.5 else "-"
        genes.append({
            "chr": name, "start": exons[0][0], "end": exons[-1][1], "strand": strand, "exons": exons,
        })
    return genes


def make_genes(rng, recipient):
    """Returns the genes of every chromosome, numbered GENE00001 onward in genome order."""
    total = round(GENES_PER_MEGABASE * int(recipient.lengths.sum()) / 1e6)
    genes = []
    for name, share in zip(recipient.names, recipient.weights):
        length = len(recipient.chromosome(name))
        genes += chromosome_genes(rng, name, length, max(1, round(total * share)))
    if not genes:
        raise ValueError("the recipient is too small for genes")
    for number, gene in enumerate(genes, start=1):
        gene["id"] = f"GENE{number:05d}"
    return genes


def write_gtf(path, genes):
    """Writes the genes as GTF, each with one transcript and its exons."""
    lines = []
    for gene in genes:
        ids = f'gene_id "{gene["id"]}"; '
        names = f'gene_name "{gene["id"]}";'
        transcript = f'{ids}transcript_id "{gene["id"]}.1"; {names}'
        features = [("gene", gene["start"], gene["end"], ids + names)]
        features += [("transcript", gene["start"], gene["end"], transcript)]
        features += [("exon", start, end, transcript) for start, end in gene["exons"]]
        for feature, start, end, attributes in features:
            columns = [gene["chr"], "wallaby", feature, start, end, ".", gene["strand"], ".", attributes]
            lines.append("\t".join(map(str, columns)))
    write_text(path, "\n".join(lines) + "\n")


def overlapping(genes, chromosome, start, end):
    """Returns the genes that overlap an interval."""
    return [
        gene for gene in genes
        if gene["chr"] == chromosome and gene["start"] <= end and gene["end"] >= start
    ]


def reserve(taken, chromosome, start, end):
    """Marks an interval as used and returns True, unless it overlaps one that is already used."""
    used = taken[chromosome]
    index = bisect.bisect_left(used, (start, end))
    if index > 0 and used[index - 1][1] >= start:
        return False
    if index < len(used) and used[index][0] <= end:
        return False
    used.insert(index, (start, end))
    return True


def place(rng, recipient, taken, size):
    """Reserves a random free interval and returns its chromosome and start, or None if none is free."""
    for _ in range(200):
        name = recipient.names[int(rng.choice(len(recipient.names), p=recipient.weights))]
        room = len(recipient.chromosome(name)) - size + 1
        start = 1 + int(rng.integers(0, room)) if room > 0 else 0
        if start and reserve(taken, name, start, start + size - 1):
            return name, start
    return None


def write_bases(recipient, name, start, bases):
    """Writes bases into a chromosome from a 1-based start."""
    recipient.chromosome(name)[start - 1:start - 1 + bases.size] = bases


def make_decoys(rng, recipient, donor, taken):
    """Copies short pieces of the donor into the recipient, with up to two mismatches."""
    decoys = []
    for _ in range(DECOYS):
        size = int(rng.integers(40, 81))
        donor_start = int(rng.integers(1, donor.size - size + 2))
        piece = donor[donor_start - 1:donor_start - 1 + size].copy()
        mismatches = int(rng.integers(0, 3))
        changed = rng.choice(size, mismatches, replace=False)
        piece[changed] = other_bases(rng, piece[changed])
        spot = place(rng, recipient, taken, size)
        if spot is None:
            raise ValueError("the recipient is too small for the decoys")
        write_bases(recipient, *spot, piece)
        decoys.append({
            "chr": spot[0], "start": spot[1], "end": spot[1] + size - 1,
            "donor_start": donor_start, "donor_end": donor_start + size - 1, "mismatches": mismatches,
        })
    return decoys


def make_tracts(rng, recipient, taken):
    """Writes a few low-complexity tracts, poly-A and (CA)n among them, into the recipient."""
    tracts = []
    for unit in TRACT_UNITS:
        size = int(rng.integers(60, 201))
        spot = place(rng, recipient, taken, size)
        if spot is None:
            raise ValueError("the recipient is too small for the low-complexity tracts")
        write_bases(recipient, *spot, np.frombuffer((unit * size)[:size], dtype=np.uint8))
        tracts.append({"chr": spot[0], "start": spot[1], "end": spot[1] + size - 1, "unit": unit.decode()})
    return tracts


def plant_repeat(rng, recipient, taken, family, smallest):
    """Writes one diverged copy of a repeat family on a random strand and returns where it went."""
    consensus = family["consensus"]
    size = int(rng.integers(smallest, consensus.size + 1))
    first = int(rng.integers(0, consensus.size - size + 1))
    piece = consensus[first:first + size].copy()
    divergence = float(rng.uniform(0.05, 0.20))
    changed = rng.random(size) < divergence
    piece[changed] = other_bases(rng, piece[changed])
    strand = "+" if rng.random() < 0.5 else "-"
    spot = place(rng, recipient, taken, size)
    if spot is None:
        return None
    write_bases(recipient, *spot, piece if strand == "+" else reverse_complement(piece))
    return {
        "family": family["name"], "chr": spot[0], "start": spot[1], "end": spot[1] + size - 1,
        "strand": strand, "divergence": round(divergence, 3),
    }


def make_repeats(rng, recipient, taken):
    """Scatters diverged copies of five repeat families over about 2 percent of the recipient."""
    families = [
        {"name": f"repeat{number}", "consensus": random_bases(rng, length)}
        for number, length in enumerate(REPEAT_LENGTHS, start=1)
    ]
    budget = REPEAT_FRACTION * int(recipient.lengths.sum()) / len(families)
    copies = []
    for family in families:
        size = family["consensus"].size
        smallest = max(100, size // 3)
        for _ in range(max(2, round(budget / ((smallest + size) / 2)))):
            copy = plant_repeat(rng, recipient, taken, family, smallest)
            copies += [copy] if copy else []
    return families, copies


def donor_pieces(rng, length, count):
    """Returns donor pieces: the whole donor, one from its start, one to its end, then random ones."""
    pieces = []
    for number in range(count):
        size = length if number == 0 else int(rng.integers(min(300, length), min(4000, length) + 1))
        if number == 1:
            start = 1
        elif number == 2:
            start = length - size + 1
        else:
            start = int(rng.integers(1, length - size + 2))
        pieces.append((start, start + size - 1))
    return [pieces[index] for index in rng.permutation(count)]


def candidate_junction(rng, recipient, genes, context, deleted):
    """Draws a possible left junction inside an intron, inside an exon, or far from every gene."""
    if context == "intergenic":
        name = recipient.names[int(rng.choice(len(recipient.names), p=recipient.weights))]
        left = int(rng.integers(EDGE, len(recipient.chromosome(name)) - EDGE))
        near = overlapping(genes, name, left - EDGE, left + deleted + 1 + EDGE)
        return None if near else (name, left)
    gene = genes[int(rng.integers(len(genes)))]
    exons = gene["exons"]
    if context == "exon":
        (start, end), inset = exons[int(rng.integers(len(exons)))], 30
    else:
        index = int(rng.integers(len(exons) - 1))
        (start, end), inset = (exons[index][1] + 1, exons[index + 1][0] - 1), 50
    return gene["chr"], int(rng.integers(start + inset, end - inset - deleted))


def plant_site(rng, recipient, genes, taken, donor, plan):
    """Plants one insertion in the recipient and returns its truth and the local sequence around it."""
    deleted = int(rng.integers(0, 13))
    microhomology = int(rng.integers(0, min(6, deleted) + 1))
    for _ in range(1000):
        found = candidate_junction(rng, recipient, genes, plan["context"], deleted)
        if found and reserve(taken, found[0], found[1] - FLANK - 50, found[1] + deleted + FLANK + 51):
            break
    else:
        raise ValueError("the recipient is too small for the sites")
    name, left = found
    right = left + 1 + deleted
    insert = donor[plan["donor_start"] - 1:plan["donor_end"]]
    insert = insert if plan["orientation"] == "+" else reverse_complement(insert)
    chromosome = recipient.chromosome(name)
    if microhomology:
        chromosome[right - 1 - microhomology:right - 1] = insert[-microhomology:]
    local = np.concatenate([chromosome[left - FLANK:left], insert, chromosome[right - 1:right - 1 + FLANK]])
    site = {
        "id": plan["id"], "chr": name, "left_junction": left, "right_junction": right,
        "donor_start": plan["donor_start"], "donor_end": plan["donor_end"],
        "orientation": plan["orientation"], "microhomology": microhomology, "deleted_bases": deleted,
        "genes": [gene["id"] for gene in overlapping(genes, name, left, right)], "context": plan["context"],
    }
    return site, local


def make_sites(rng, count, recipient, genes, donor, taken):
    """Plants the sites, one in an intron, one in an exon and the rest between genes."""
    contexts = (["intron", "exon"] + ["intergenic"] * count)[:count]
    orientations = (["+", "-"] * count)[:count]
    contexts = [contexts[index] for index in rng.permutation(count)]
    orientations = [orientations[index] for index in rng.permutation(count)]
    pieces = donor_pieces(rng, donor.size, count)
    plans = [
        {"id": number, "context": context, "orientation": orientation,
         "donor_start": start, "donor_end": end}
        for number, (context, orientation, (start, end))
        in enumerate(zip(contexts, orientations, pieces), start=1)
    ]
    planted = [plant_site(rng, recipient, genes, taken, donor, plan) for plan in plans]
    return [site for site, _ in planted], [local for _, local in planted]


def complex_source(donor):
    """Returns poly-A, (CA)n and poly-A around the donor's most A-rich stretch, and where that is."""
    total = np.concatenate([[0], np.cumsum(donor == ord("A"))])
    best = int(np.argmax(total[A_RICH_WINDOW:] - total[:-A_RICH_WINDOW]))
    side = np.frombuffer(b"A" * ((COMPLEX_TRACT - A_RICH_WINDOW) // 2), dtype=np.uint8)
    tracts = [
        np.frombuffer(b"A" * COMPLEX_TRACT, dtype=np.uint8),
        np.frombuffer(b"CA" * (COMPLEX_TRACT // 2), dtype=np.uint8),
        np.concatenate([side, donor[best:best + A_RICH_WINDOW], side]),
    ]
    return np.concatenate(tracts), {"start": best + 1, "end": best + A_RICH_WINDOW}


def draw_expected(rng, sites, samples):
    """Returns the expected junction-spanning fragments of each site in each sample, 0 when absent."""
    roles = (["all", "one", "none"] + ["some"] * sites)[:sites]
    present = np.zeros((sites, samples), dtype=bool)
    for site, role in enumerate(rng.permutation(roles)):
        if role == "all":
            present[site] = True
        elif role == "one":
            present[site, rng.integers(samples)] = True
        elif role == "some":
            present[site] = rng.random(samples) < 0.5
    return rng.choice(EXPECTED_FRAGMENTS, size=(sites, samples)) * present


def plan_sample(rng, options, index, expected, sizes):
    """Decides what one sample holds and cuts it into chunk jobs; returns the sample and its jobs."""
    name = f"sample_{index + 1:02d}"
    wanted = np.where(expected > 0, np.maximum(1, rng.poisson(expected)), 0)
    split = [rng.multinomial(count, sizes / sizes.sum()) for count in wanted]
    sample = {
        "name": name, "pairs": options.pairs, "donor_only_pairs": 0, "duplicates": 0,
        "low_complexity_pairs": 0,
    }
    jobs = []
    for chunk, size in enumerate(sizes):
        chimeric = [int(counts[chunk]) for counts in split]
        rest = int(size) - sum(chimeric)
        donor_pairs = int(rng.binomial(max(rest, 0), options.donor_fraction))
        complex_pairs = int(rng.binomial(max(rest - donor_pairs, 0), COMPLEX_FRACTION))
        duplicates = int(rng.binomial(max(rest - donor_pairs - complex_pairs, 0), DUPLICATE_FRACTION))
        if rest - donor_pairs - complex_pairs - duplicates < 1:
            raise ValueError("--pairs is too small for the planted fragments")
        jobs.append({
            "sample": name, "seed": [options.seed, index + 1, chunk],
            "first_id": chunk * options.chunk_pairs + 1, "pairs": int(size), "donor_pairs": donor_pairs,
            "complex_pairs": complex_pairs, "duplicates": duplicates, "chimeric": chimeric,
        })
        sample["donor_only_pairs"] += donor_pairs
        sample["duplicates"] += duplicates
        sample["low_complexity_pairs"] += complex_pairs
    sample["chimeric_pairs"] = {str(number): int(count) for number, count in enumerate(wanted, start=1)}
    return sample, jobs


def plan_samples(rng, options, sites):
    """Plans every sample; returns the samples, their jobs and the expected fragments of each site."""
    expected = draw_expected(rng, len(sites), options.samples)
    sizes = np.full(-(-options.pairs // options.chunk_pairs), options.chunk_pairs)
    sizes[-1] = options.pairs - options.chunk_pairs * (len(sizes) - 1)
    planned = [
        plan_sample(rng, options, index, expected[:, index], sizes) for index in range(options.samples)
    ]
    return [sample for sample, _ in planned], [job for _, jobs in planned for job in jobs], expected


def install(parts, settings):
    """Prepares this process to cut reads: keeps every source with its reverse complement after it."""
    layout, arrays, offset = {}, [], 0
    for name, bases in parts.items():
        layout[name] = (offset, bases.size)
        arrays += [bases, reverse_complement(bases)]
        offset += 2 * bases.size
    windows = sliding_window_view(np.concatenate(arrays), settings["read_length"])
    steps = np.linspace(QUALITY_START, QUALITY_END, settings["read_length"])
    ceiling = np.rint(steps).astype(np.uint8) + PHRED_OFFSET
    WORKER.update(
        settings, layout=layout, windows=windows, quality_floor=ceiling - QUALITY_DIP,
        quality_words=np.tile(ceiling, BLOCK_ROWS).view(np.uint64),
    )
    WORKER["candidate_rate"] = ERROR_PROBABILITY[WORKER["quality_floor"]]


def fragment_lengths(rng, count):
    """Draws fragment lengths: Normal(300, 50) kept between read length + 20 and 700, a few much shorter."""
    low = WORKER["read_length"] + 20
    lengths = np.rint(rng.normal(MEAN_FRAGMENT, SD_FRAGMENT, count))
    lengths = np.clip(lengths, low, MAX_FRAGMENT).astype(np.int64)
    short = rng.random(count) < SHORT_FRACTION
    lengths[short] = rng.integers(MIN_SHORT_FRAGMENT, low, int(short.sum()))
    return lengths


def mate_starts(source, starts, lengths, strands):
    """Returns where the first and the second read of each fragment start in the array of all sources.

    Every source is followed by its reverse complement, so a read taken from the reverse strand is
    an ordinary forward read from the second half.
    """
    offset, total = WORKER["layout"][source]
    forward = offset + starts
    mirrored = offset + 2 * total - starts - lengths
    reverse = strands == 1
    return np.where(reverse, mirrored, forward), np.where(reverse, forward, mirrored)


def background_cuts(rng, count):
    """Draws fragments from anywhere on the recipient, so repeats give multi-mapping reads."""
    lengths = fragment_lengths(rng, count)
    chromosome = rng.choice(len(WORKER["chromosome_lengths"]), size=count, p=WORKER["chromosome_weights"])
    room = WORKER["chromosome_lengths"][chromosome] - lengths + 1
    starts = WORKER["chromosome_offsets"][chromosome] + (rng.random(count) * room).astype(np.int64)
    return starts, lengths, rng.integers(0, 2, count)


def donor_cuts(rng, count):
    """Draws fragments from the donor, piling up toward its 3-prime end as transcripts do."""
    lengths = fragment_lengths(rng, count)
    room = WORKER["layout"]["donor"][1] - lengths + 1
    starts = ((1 - rng.random(count) ** 2) * room).astype(np.int64)
    return starts, lengths, rng.integers(0, 2, count)


def complex_cuts(rng, count):
    """Draws fragments from poly-A, (CA)n and A-rich donor sequence."""
    lengths = fragment_lengths(rng, count)
    room = COMPLEX_TRACT - lengths + 1
    starts = rng.integers(0, 3, count) * COMPLEX_TRACT + (rng.random(count) * room).astype(np.int64)
    return starts, lengths, rng.integers(0, 2, count)


def chimeric_cuts(rng, counts):
    """Draws fragments that cross a junction of the sites, with MIN_OVERLAP bases or more on both sides."""
    site = np.repeat(np.arange(len(counts)), counts)
    lefts, rights = WORKER["junctions"]
    right = rng.random(site.size) < 0.5
    junction = np.where(right, rights[site], lefts[site])
    other = np.where(right, lefts[site], rights[site])
    lengths = fragment_lengths(rng, site.size)
    starts = junction + MIN_OVERLAP - lengths + rng.integers(0, lengths - 2 * MIN_OVERLAP + 1)
    crossing = {"site": site, "right": right, "junction": junction, "other": other}
    return (starts, lengths, rng.integers(0, 2, site.size)), crossing


def assign_rows(rng, job):
    """Shuffles the chunk and returns the output rows taken by each kind of pair."""
    kinds = [job["donor_pairs"], job["complex_pairs"], job["duplicates"], *job["chimeric"]]
    donor, complex_, duplicate, *rest = np.split(rng.permutation(job["pairs"]), np.cumsum(kinds))
    chimeric = rest[:-1]
    return {
        "donor": donor, "complex": complex_, "duplicate": duplicate, "background": rest[-1],
        "chimeric": np.concatenate(chimeric) if chimeric else np.empty(0, dtype=np.int64),
    }


def draw_cuts(rng, job, rows):
    """Draws the fragment of every pair: where each read starts, the lengths and the chimeric details."""
    first, second, lengths = (np.empty(job["pairs"], dtype=np.int64) for _ in range(3))
    chimeric, crossing = chimeric_cuts(rng, job["chimeric"])
    kinds = [
        ("recipient", rows["background"], background_cuts(rng, rows["background"].size)),
        ("donor", rows["donor"], donor_cuts(rng, rows["donor"].size)),
        ("complex", rows["complex"], complex_cuts(rng, rows["complex"].size)),
        ("sites", rows["chimeric"], chimeric),
    ]
    for source, where, (starts, kind_lengths, strands) in kinds:
        first[where], second[where] = mate_starts(source, starts, kind_lengths, strands)
        lengths[where] = kind_lengths
    original = rng.choice(rows["background"], size=rows["duplicate"].size)
    for array in (first, second, lengths):
        array[rows["duplicate"]] = array[original]
    return first, second, lengths, original, chimeric, crossing


def record_columns(sample, read_length):
    """Returns the column where the sequence starts, where the quality starts, and the record width."""
    sequence = len(sample) + 14
    quality = sequence + read_length + 3
    return sequence, quality, quality + read_length + 1


def empty_records(job, mate):
    """Returns one FASTQ record per row, with the names and the fixed characters in place."""
    read_length = WORKER["read_length"]
    sequence, quality, width = record_columns(job["sample"], read_length)
    records = np.empty((job["pairs"], width), dtype=np.uint8)
    prefix = np.frombuffer(f"@{job['sample']}.".encode(), dtype=np.uint8)
    records[:, :prefix.size] = prefix
    number = np.arange(job["first_id"], job["first_id"] + job["pairs"], dtype=np.uint32)
    for column in range(prefix.size + 8, prefix.size - 1, -1):
        records[:, column] = number % 10 + 48
        number //= 10
    records[:, prefix.size + 9:sequence] = np.frombuffer(f"/{mate}\n".encode(), dtype=np.uint8)
    records[:, quality - 3:quality] = np.frombuffer(b"\n+\n", dtype=np.uint8)
    records[:, -1] = 10
    return records


def add_adapters(rng, records, sequence, lengths, adapter):
    """Replaces what a read sequences past the end of a short fragment with adapter, then random bases."""
    read_length = WORKER["read_length"]
    rows = np.flatnonzero(lengths < read_length)
    if rows.size == 0:
        return
    past = np.arange(read_length) - lengths[rows, None]
    known = np.frombuffer(adapter, dtype=np.uint8)
    beyond = random_bases(rng, past.size).reshape(past.shape)
    tail = np.where(past < known.size, known[np.clip(past, 0, known.size - 1)], beyond)
    columns = slice(sequence, sequence + read_length)
    records[rows, columns] = np.where(past >= 0, tail, records[rows, columns])


def add_qualities(rng, records, quality):
    """Writes Phred+33 qualities that fall from about 38 to about 26 along the read.

    Every base sits 0 to 7 below a ceiling that falls from Q41 to Q30. The random dips and the
    subtraction work on eight bases at a time, as 64-bit words, which is several times faster.
    """
    read_length = WORKER["read_length"]
    for first in range(0, records.shape[0], BLOCK_ROWS):
        rows = min(BLOCK_ROWS, records.shape[0] - first)
        dips = rng.bit_generator.random_raw(-(-rows * read_length // 8))
        dips &= 0x0707070707070707
        np.subtract(WORKER["quality_words"][:dips.size], dips, out=dips)
        scores = dips.view(np.uint8)[:rows * read_length].reshape(rows, read_length)
        records[first:first + rows, quality:quality + read_length] = scores


def add_bad_tails(rng, records, quality):
    """Gives a few reads a bad tail of Q2 to Q10 and returns their rows."""
    rows = np.flatnonzero(rng.random(records.shape[0]) < BAD_TAIL_FRACTION)
    end = quality + WORKER["read_length"]
    tails = rng.integers(2, 11, (rows.size, BAD_TAIL_LENGTH), dtype=np.uint8)
    records[rows, end - BAD_TAIL_LENGTH:end] = PHRED_OFFSET + tails
    return rows


def substitute(rng, records, rows, columns):
    """Replaces the bases at the given places with different ones."""
    records[rows, columns] = other_bases(rng, records[rows, columns])


def add_errors(rng, records, sequence, quality, bad_rows):
    """Makes substitution errors, each base wrong with the probability its quality states.

    Candidates are drawn at the highest rate a column allows and kept in proportion to the
    probability of their own quality, so only a few thousand bases are looked at.
    """
    read_length = WORKER["read_length"]
    columns = np.repeat(np.arange(read_length), rng.binomial(records.shape[0], WORKER["candidate_rate"]))
    rows = rng.integers(0, records.shape[0], columns.size)
    scores = records[rows, quality + columns]
    chance = rng.random(columns.size) * WORKER["candidate_rate"][columns]
    wrong = (scores >= WORKER["quality_floor"][columns]) & (chance < ERROR_PROBABILITY[scores])
    substitute(rng, records, rows[wrong], sequence + columns[wrong])
    tail = np.arange(read_length - BAD_TAIL_LENGTH, read_length)
    scores = records[bad_rows[:, None], quality + tail]
    tail_rows, tail_columns = np.nonzero(rng.random(scores.shape) < ERROR_PROBABILITY[scores])
    substitute(rng, records, bad_rows[tail_rows], sequence + tail[tail_columns])


def add_unknowns(rng, records, sequence, quality):
    """Turns a few bases into N with quality 2."""
    read_length = WORKER["read_length"]
    count = rng.binomial(records.shape[0] * read_length, UNKNOWN_RATE)
    rows = rng.integers(0, records.shape[0], count)
    columns = rng.integers(0, read_length, count)
    records[rows, sequence + columns] = ord("N")
    records[rows, quality + columns] = PHRED_OFFSET + 2


def sequence_mate(rng, job, mate, starts, lengths, rows, original):
    """Builds the FASTQ records of one mate, gzipped, from where its reads start."""
    read_length = WORKER["read_length"]
    sequence, quality, _ = record_columns(job["sample"], read_length)
    records = empty_records(job, mate)
    windows = WORKER["windows"]
    records[:, sequence:sequence + read_length] = windows[np.minimum(starts, len(windows) - 1)]
    add_adapters(rng, records, sequence, lengths, ADAPTERS[mate - 1])
    add_qualities(rng, records, quality)
    add_errors(rng, records, sequence, quality, add_bad_tails(rng, records, quality))
    add_unknowns(rng, records, sequence, quality)
    records[rows["duplicate"], sequence:] = records[original, sequence:]
    return gzip.compress(records.reshape(-1).data, compresslevel=1, mtime=0)


def crossing_rows(job, rows, crossing, cuts):
    """Describes every chimeric pair of the chunk for the fragments table."""
    read_length = WORKER["read_length"]
    starts, lengths, strands = cuts
    reverse = strands == 1
    before = np.where(reverse, starts + lengths - crossing["junction"], crossing["junction"] - starts)
    other = np.where(reverse, starts + lengths - crossing["other"], crossing["other"] - starts)
    first = np.where(before < read_length, before, -1)
    second = np.where(lengths - before < read_length, lengths - before, -1)
    spans = (other >= MIN_OVERLAP) & (other <= lengths - MIN_OVERLAP)
    table = []
    for index, row in enumerate(rows["chimeric"]):
        kind = "split" if first[index] >= 0 or second[index] >= 0 else "discordant"
        table.append((
            job["sample"], f"{job['sample']}.{job['first_id'] + row:09d}", int(crossing["site"][index]) + 1,
            "R" if crossing["right"][index] else "L", kind, int(lengths[index]), int(before[index]),
            int(first[index]), int(second[index]), int(spans[index]),
        ))
    return table


def make_chunk(job):
    """Generates one chunk of read pairs: returns its sample, its two gzipped FASTQ parts, its truth rows."""
    rng = np.random.default_rng(job["seed"])
    rows = assign_rows(rng, job)
    first, second, lengths, original, chimeric, crossing = draw_cuts(rng, job, rows)
    mates = [
        sequence_mate(rng, job, mate, starts, lengths, rows, original)
        for mate, starts in ((1, first), (2, second))
    ]
    return job["sample"], mates, crossing_rows(job, rows, crossing, chimeric)


def run_chunks(jobs, threads, parts, settings):
    """Yields the result of every job in order, running them in as many processes as asked."""
    if threads == 1:
        install(parts, settings)
        yield from map(make_chunk, jobs)
        return
    with ProcessPoolExecutor(threads, initializer=install, initargs=(parts, settings)) as pool:
        pending = deque()
        for job in jobs:
            pending.append(pool.submit(make_chunk, job))
            if len(pending) >= 2 * threads:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def write_reads(out, jobs, threads, parts, settings):
    """Writes the FASTQ files chunk by chunk and returns the truth rows of the chimeric pairs."""
    files, table = {}, []
    with ExitStack() as stack:
        for sample, mates, rows in run_chunks(jobs, threads, parts, settings):
            for mate, data in enumerate(mates, start=1):
                if (sample, mate) not in files:
                    files[sample, mate] = stack.enter_context(open(out / f"{sample}_R{mate}.fastq.gz", "wb"))
                files[sample, mate].write(data)
            table += rows
    return table


def write_fragments(path, table):
    """Writes the chimeric pairs table as gzipped tab-separated text."""
    lines = ["\t".join(FRAGMENT_COLUMNS)] + ["\t".join(map(str, row)) for row in sorted(table)]
    Path(path).write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), compresslevel=1, mtime=0))


def copy_donor(options, out):
    """Copies the donor FASTA and annotation into the output folder; returns the annotation path."""
    gff = Path(options.donor_gff) if options.donor_gff else Path(options.donor).with_suffix(".gff")
    shutil.copyfile(options.donor, out / "donor.fa")
    if gff.exists():
        shutil.copyfile(gff, out / "donor.gff")
    else:
        write_text(out / "donor.gff", "")
    return gff


def describe(options, gff, donor, recipient, features, sites, samples):
    """Returns the truth as a dictionary ready for JSON."""
    families, copies = features["repeats"]
    chromosomes = [[name, int(size)] for name, size in zip(recipient.names, recipient.lengths)]
    return {
        "version": 1,
        "params": {**vars(options), "donor_gff": str(gff)},
        "donor": {"name": Path(options.donor).stem, "length": int(donor.size)},
        "recipient": {"name": "recipient", "chromosomes": chromosomes},
        "sites": sites,
        "decoys": features["decoys"],
        "repeats": {
            "families": [
                {"name": family["name"], "length": int(family["consensus"].size),
                 "consensus": family["consensus"].tobytes().decode(),
                 "copies": sum(copy["family"] == family["name"] for copy in copies)}
                for family in families
            ],
            "copies": copies,
        },
        "low_complexity": {
            "tracts": features["tracts"], "pairs_fraction": COMPLEX_FRACTION,
            "donor_a_rich": features["a_rich"],
        },
        "samples": samples,
    }


def check_options(options):
    """Raises ValueError when the options cannot give a sensible simulation."""
    problems = [
        (not Path(options.donor).is_file(), f"the donor FASTA {options.donor} does not exist"),
        (options.donor_gff and not Path(options.donor_gff).is_file(), "the donor annotation does not exist"),
        (options.recipient_mbp < 0.1, "--recipient-mbp must be at least 0.1"),
        (options.samples < 1, "--samples must be at least 1"),
        (not 1 <= options.pairs < 10 ** 9, "--pairs must be between 1 and 999,999,999"),
        (options.sites < 0, "--sites cannot be negative"),
        (not 30 <= options.read_length <= 300, "--read-length must be between 30 and 300"),
        (not 0 <= options.donor_fraction < 0.5, "--donor-fraction must be between 0 and 0.5"),
        (options.threads < 0, "--threads cannot be negative"),
        (options.chunk_pairs < 1, "--chunk-pairs must be at least 1"),
    ]
    for wrong, message in problems:
        if wrong:
            raise ValueError(message)


def build_world(rng, options, donor):
    """Makes the recipient and plants the sites, decoys, tracts and repeats in it."""
    recipient = make_recipient(rng, options.recipient_mbp)
    genes = make_genes(rng, recipient)
    taken = {name: [] for name in recipient.names}
    sites, locals_ = make_sites(rng, options.sites, recipient, genes, donor, taken)
    features = {
        "decoys": make_decoys(rng, recipient, donor, taken),
        "tracts": make_tracts(rng, recipient, taken),
        "repeats": make_repeats(rng, recipient, taken),
    }
    return recipient, genes, sites, locals_, features


def worker_settings(options, recipient, locals_):
    """Returns what every worker process needs to know besides the sequences."""
    sizes = np.array([local.size for local in locals_], dtype=np.int64)
    return {
        "read_length": options.read_length, "chromosome_lengths": recipient.lengths,
        "chromosome_offsets": recipient.offsets, "chromosome_weights": recipient.weights,
        "junctions": (np.cumsum(sizes) - sizes + FLANK, np.cumsum(sizes) - FLANK),
    }


def simulate(options):
    """Writes every file of a simulation and returns the truth and the seconds spent on the reads."""
    check_options(options)
    out = Path(options.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    gff = copy_donor(options, out)
    donor = read_sequence(options.donor)
    if donor.size < 1000:
        raise ValueError("the donor must be at least 1,000 bases")
    rng = np.random.default_rng(options.seed)
    recipient, genes, sites, locals_, features = build_world(rng, options, donor)
    write_fasta(out / "recipient.fa", [(name, recipient.chromosome(name)) for name in recipient.names])
    write_gtf(out / "recipient.gtf", genes)

    samples, jobs, expected = plan_samples(rng, options, sites)
    for site, counts in zip(sites, expected):
        site["expected_fragments"] = {sample["name"]: int(count) for sample, count in zip(samples, counts)}
    complex_bases, features["a_rich"] = complex_source(donor)
    parts = {
        "recipient": recipient.bases, "donor": donor, "complex": complex_bases,
        "sites": np.concatenate(locals_) if locals_ else donor[:0],
    }
    started = time.perf_counter()
    table = write_reads(out, jobs, options.threads, parts, worker_settings(options, recipient, locals_))
    seconds = time.perf_counter() - started
    write_fragments(out / "truth_fragments.tsv.gz", table)

    truth = describe(options, gff, donor, recipient, features, sites, samples)
    write_text(out / "truth.json", json.dumps(truth, indent=1, default=lambda value: value.item()) + "\n")
    return truth, seconds


def build_parser():
    """Returns the command line parser."""
    parser = argparse.ArgumentParser(
        prog="python -m wallaby.simulate", description=__doc__.split("\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("out_dir", help="folder to write to, created if needed")
    parser.add_argument("--recipient-mbp", type=float, default=60, help="recipient size in megabases")
    parser.add_argument("--samples", type=int, default=4, help="number of samples")
    parser.add_argument("--pairs", type=int, default=1_000_000, help="read pairs per sample")
    parser.add_argument("--sites", type=int, default=8, help="planted integrations")
    parser.add_argument("--seed", type=int, default=7, help="seed of every random choice")
    parser.add_argument("--read-length", type=int, default=100, help="bases per read")
    parser.add_argument("--donor-fraction", type=float, default=0.003,
                        help="share of pairs that come from donor transcripts")
    parser.add_argument("--donor", default=str(DONOR), help="donor FASTA")
    parser.add_argument("--donor-gff", help="donor annotation, by default the FASTA with a .gff extension")
    parser.add_argument("--threads", type=int, default=1, help="worker processes, 0 for all cores")
    parser.add_argument("--chunk-pairs", type=int, default=CHUNK_PAIRS,
                        help="pairs per chunk and per random stream")
    return parser


def main(argv=None):
    """Runs the simulator from the command line."""
    parser = build_parser()
    options = parser.parse_args(argv)
    options.threads = options.threads or os.cpu_count()
    try:
        truth, seconds = simulate(options)
    except ValueError as error:
        parser.error(str(error))
    total = options.samples * options.pairs
    print(f"wrote {options.samples} samples of {options.pairs:,} pairs and {options.sites} sites "
          f"to {options.out_dir}")
    print(f"reads: {total:,} pairs in {seconds:.1f} s, {total / seconds:,.0f} pairs per second "
          f"with {options.threads} thread(s)")


if __name__ == "__main__":
    main()
