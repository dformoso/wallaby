"""Checks that wallaby.filters agrees with prinseq-lite on the same reads.

The comparison with prinseq needs it on the path, as it is in the old tools
image, and is skipped otherwise:
    docker run --rm -v "$PWD:/w" -w /w -e PYTHONPATH=/w dformoso/wallaby-tools:2026.12 python tests/test_filters.py
"""
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from wallaby.filters import ReadFilter, dust_mean, passes, passes_python, window_plan

PRINSEQ = ["prinseq", "-out_good=stdout", "-out_bad=null", "-min_len=5", "-max_len=10000", "-min_gc=10",
           "-max_gc=90", "-min_qual_mean=20", "-lc_method=dust", "-lc_threshold=7"]


def random_reads(count, seed=3):
    """Reads of many lengths, GC contents, qualities and amounts of repetition."""
    rng = random.Random(seed)
    reads = []
    for number in range(count):
        length = rng.choice([rng.randint(1, 12), rng.randint(13, 64), 64, rng.randint(65, 100), 100,
                             rng.randint(101, 151), 150, rng.randint(152, 300)])
        gc = rng.choice([0.5, 0.41, rng.random(), rng.random() * 0.2, 0.8 + rng.random() * 0.2])
        kind = rng.random()
        if kind < 0.25:  # repeat of a short unit, with a few mistakes
            unit = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 6)))
            bases = list((unit * length)[:length])
            for _ in range(rng.randint(0, length // 10)):
                bases[rng.randrange(length)] = rng.choice("ACGT")
        elif kind < 0.3:
            bases = list("A" * length)
        else:
            bases = [rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(length)]
        for _ in range(rng.choice([0, 0, 0, 1, 3])):  # some Ns
            bases[rng.randrange(length)] = "N"
        centre = rng.uniform(12, 38)
        quality = "".join(chr(33 + max(2, min(41, round(rng.gauss(centre, 5))))) for _ in range(length))
        reads.append((f"read{number}", "".join(bases), quality))
    return reads


def run_prinseq(reads):
    """Names of the reads that prinseq lets through."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder, "reads.fastq")
        path.write_text("".join(f"@{name}\n{sequence}\n+\n{quality}\n" for name, sequence, quality in reads))
        out = subprocess.run([*PRINSEQ, f"-fastq={path}"], capture_output=True, text=True, check=True).stdout
    lines = out.splitlines()
    return {lines[at][1:] for at in range(0, len(lines), 4)}


@pytest.mark.skipif(shutil.which("prinseq") is None, reason="prinseq is not installed")
def test_same_reads_pass_as_in_prinseq():
    reads = random_reads(20000)
    kept = run_prinseq(reads)
    wrong = [(name, sequence, quality) for name, sequence, quality in reads
             if (name in kept) != passes_python(sequence, quality)]
    assert not wrong, f"{len(wrong)} of {len(reads)} reads disagree, first: {wrong[0]}"
    assert 0.2 < len(kept) / len(reads) < 0.9, "the test reads should include both passes and failures"


def test_fast_version_matches_plain_python():
    for _, sequence, quality in random_reads(3000, seed=11):
        assert passes(sequence, quality) == passes_python(sequence, quality)


def test_window_plan_for_typical_read_lengths():
    assert window_plan(50) == (0, 50)
    assert window_plan(64) == (0, 64)
    assert window_plan(100) == (2, 36)
    assert window_plan(150) == (3, 54)
    assert window_plan(96) == (1, 64)


def test_repeats_score_high_and_random_sequence_low():
    varied = "ACGTTGCATCGATCGGATTACAGGCTTAGCAGGGATTCGATCACGTACGATCAGCTAGCTAGGATCAGCGGGATTATCAGCTTAG"
    assert dust_mean("A" * 100) > 25
    assert dust_mean(varied) < 1.5
    assert not passes("A" * 100, "I" * 100)
    assert passes(varied, "I" * len(varied))


def test_low_quality_and_missing_quality():
    sequence = "ACGTTGCATCGATCGGATTACAGGCTTAGCAGGGATTCGATCACGTACGATCAGCTAGCTAGG"
    assert passes(sequence, "5" * len(sequence))  # '5' is Phred 20, the lowest mean allowed
    assert not passes(sequence, "4" * len(sequence))  # Phred 19
    assert not passes(sequence, "+" * len(sequence))
    assert passes(sequence, None)
    assert not passes(sequence, None, ReadFilter(min_length=100))


def test_gc_range_uses_whole_percent_rounded_down():
    sequence = "G" * 9 + "A" * 91  # 9 percent
    assert not passes(sequence, "I" * 100, ReadFilter(dust=None))
    assert passes("G" * 10 + "AT" * 45, "I" * 100, ReadFilter(dust=None))


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))


def test_lower_case_bases_count_as_upper_case():
    soft_masked = "acgttgcatcgatcggattacaggcttagcagggattcgatcacgtacgatcagctagctagg"
    assert passes(soft_masked, "I" * len(soft_masked)) == passes(soft_masked.upper(), "I" * len(soft_masked))
    assert passes_python(soft_masked, "I" * len(soft_masked)) == passes_python(soft_masked.upper(), "I" * len(soft_masked))
