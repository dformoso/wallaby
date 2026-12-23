"""Read filters that give the same answers as prinseq-lite did in the old pipeline.

prinseq was called with a shortest and longest length, a GC range, a lowest mean
quality and the DUST low-complexity score. It judged each mate on its own, and
the old pipeline kept a pair when either mate passed. The arithmetic below
follows prinseq-lite.pl line by line, so that the two agree on every read.
"""
from dataclasses import dataclass

import numpy as np

try:
    from numba import njit
except ImportError:  # the pure Python versions below give the same answers, only slower
    njit = None

WINDOW = 64  # DUST looks at windows of this many bases, moved on by STEP
STEP = 32
TRIPLETS = WINDOW - 2


@dataclass(frozen=True)
class ReadFilter:
    """The limits a read has to meet. The defaults are the old pipeline's."""
    min_length: int = 5
    max_length: int = 10000
    min_gc: int = 10  # percent, rounded down, as prinseq does
    max_gc: int = 90
    min_mean_quality: float = 20
    dust: int = 7  # reads scoring more than this are dropped; None switches the check off


def triplet_score(text, triplets):
    """Sum of c(c-1)/2 over how often each three-base word starts in the first `triplets` positions."""
    counts = {}
    for at in range(triplets):
        word = text[at:at + 3]
        counts[word] = counts.get(word, 0) + 1
    return sum(count * (count - 1) * 0.5 for count in counts.values())


def window_plan(length):
    """Number of full windows, and the length of the shorter stretch left at the end."""
    if length <= WINDOW:
        return 0, length
    steps = int((length - WINDOW) / STEP) + 1
    rest = length - steps * STEP
    if not rest > STEP:
        return steps - 1, rest + STEP
    return steps, rest


def dust_mean(sequence):
    """Mean DUST score of a read as prinseq-lite computes it, before it scales by 100/31."""
    steps, rest = window_plan(len(sequence))
    scores = [triplet_score(sequence[at * STEP:at * STEP + WINDOW], TRIPLETS) * (1 / TRIPLETS) for at in range(steps)]
    if rest > 5:
        tail = sequence[steps * STEP:steps * STEP + rest]
        triplets = rest - 2
        scores.append(triplet_score(tail, triplets) / (triplets - 1) * (TRIPLETS / triplets))
    else:
        scores.append(31)  # the highest score there is
    return sum(scores) / len(scores)


def passes_python(sequence, quality, limits=ReadFilter()):
    """Whether one read meets the limits. `quality` is the Phred+33 string."""
    sequence = sequence.upper()
    length = len(sequence)
    if length == 0 or length < limits.min_length or length > limits.max_length:
        return False
    if sum(ord(char) - 33 for char in quality) / length < limits.min_mean_quality:
        return False
    gc = int((sequence.count("G") + sequence.count("C")) * (100 / length))
    if gc < limits.min_gc or gc > limits.max_gc:
        return False
    return limits.dust is None or int(dust_mean(sequence) * 100 / 31) <= limits.dust


def _letters():
    """Each letter's number for the fast version: A, C, G, T as 0 to 3 and anything else as 4."""
    table = np.full(256, 4, dtype=np.int8)
    for number, letter in enumerate(b"ACGT"):
        table[letter] = number
    return table


LETTERS = _letters()


def _dust_mean_fast(bases):
    """dust_mean on an array of letter numbers."""
    length = len(bases)
    if length <= WINDOW:
        steps, rest = 0, length
    else:
        steps = int((length - WINDOW) / STEP) + 1
        rest = length - steps * STEP
        if not rest > STEP:
            steps -= 1
            rest += STEP
    total = 0.0
    values = 0
    counts = np.zeros(125, dtype=np.int32)
    for step in range(steps):
        counts[:] = 0
        first = step * STEP
        for at in range(first, first + TRIPLETS):
            counts[bases[at] * 25 + bases[at + 1] * 5 + bases[at + 2]] += 1
        score = 0.0
        for word in range(125):
            score += counts[word] * (counts[word] - 1) * 0.5
        total += score * (1 / TRIPLETS)
        values += 1
    if rest > 5:
        counts[:] = 0
        first = steps * STEP
        triplets = rest - 2
        for at in range(first, first + triplets):
            counts[bases[at] * 25 + bases[at + 1] * 5 + bases[at + 2]] += 1
        score = 0.0
        for word in range(125):
            score += counts[word] * (counts[word] - 1) * 0.5
        total += score / (triplets - 1) * (TRIPLETS / triplets)
    else:
        total += 31.0
    values += 1
    return total / values


def _passes_fast(bases, qualities, min_length, max_length, min_gc, max_gc, min_mean_quality, dust):
    """passes_python on arrays: letter numbers 0 to 4, and Phred scores."""
    length = len(bases)
    if length == 0 or length < min_length or length > max_length:
        return False
    if qualities.sum() / length < min_mean_quality:
        return False
    gc = 0
    for base in bases:
        if base == 1 or base == 2:
            gc += 1
    percent = int(gc * (100 / length))
    if percent < min_gc or percent > max_gc:
        return False
    return dust < 0 or int(_dust_mean_fast(bases) * 100 / 31) <= dust


if njit is not None:
    _dust_mean_fast = njit(cache=True)(_dust_mean_fast)
    _passes_fast = njit(cache=True)(_passes_fast)


def passes(sequence, quality, limits=ReadFilter()):
    """Whether one read meets the limits.

    `quality` is the Phred+33 string, an array of Phred scores, or None when the
    read has none, which skips the quality check.
    """
    bases = LETTERS[np.frombuffer(sequence.upper().encode(), dtype=np.uint8)]
    lowest = limits.min_mean_quality
    if quality is None:
        scores, lowest = np.zeros(len(bases), dtype=np.int64), -1.0
    elif isinstance(quality, str):
        scores = np.frombuffer(quality.encode(), dtype=np.uint8).astype(np.int64) - 33
    else:
        scores = np.asarray(quality, dtype=np.int64)
    if len(scores) != len(bases):
        raise ValueError(f"{len(bases)} bases but {len(scores)} quality scores")
    dust = -1 if limits.dust is None else limits.dust
    return bool(_passes_fast(bases, scores, limits.min_length, limits.max_length, limits.min_gc,
                             limits.max_gc, lowest, dust))
