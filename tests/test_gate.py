"""Checks the first pass over the reads: which pairs it keeps, what it counts, and what it refuses.

Needs numba and the ISA-L library, so it runs in the engine's container and is skipped elsewhere:
    docker compose run --rm --entrypoint python engine -m pytest tests/test_gate.py -q
"""
import gzip
import io
import json
import os
import random
import shutil
import subprocess
import sys
import threading
from pathlib import Path

import pytest

pytest.importorskip("numba")
pytest.importorskip("resource")

from wallaby import gate as g  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CHANCE = random.Random(3)
DONOR = "".join(CHANCE.choices("ACGT", k=900))


def some(length):
    return "".join(CHANCE.choices("ACGT", k=length))


def reverse(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def fastq(reads, mate, name="pair"):
    """FASTQ text for a list of sequences, or of (sequence, qualities)."""
    whole = [each if isinstance(each, tuple) else (each, "I" * len(each)) for each in reads]
    return "".join(f"@{name}.{number}/{mate}\n{letters}\n+\n{quality}\n" for number, (letters, quality) in enumerate(whole)).encode()


def put(folder, first, second, pack=lambda text: text):
    """Writes the two files of a pair and returns their paths."""
    paths = folder / "R1.fastq", folder / "R2.fastq"
    for path, text in zip(paths, (first, second)):
        path.write_bytes(pack(text))
    return paths


def passed(folder, first, second, donor=DONOR, k=15, threads=2, pack=lambda text: text):
    """What the gate writes and counts for two lists of reads, or two FASTQ texts."""
    first, second = (fastq(each, mate) if isinstance(each, list) else each for mate, each in ((1, first), (2, second)))
    (folder / "donor.fa").write_text(f">donor\n{donor}\n")
    out = io.BytesIO()
    stats = g.gate(put(folder, first, second, pack), folder / "donor.fa", out, k, threads)
    return out.getvalue(), stats


def numbers(text):
    """The numbers of the pairs in interleaved FASTQ text."""
    return [int(line[1:].split(b"/")[0].split(b".")[1]) for line in text.splitlines()[::8]]


def test_a_pair_is_kept_when_either_mate_shares_k_bases_on_either_strand(tmp_path):
    piece = DONOR[200:215]
    first = [some(40) + piece + some(45), some(40) + reverse(piece) + some(45), some(100), some(100), some(100), piece[:14] + "N" + some(85)]
    second = [some(100), some(100), piece + some(85), some(85) + reverse(piece), some(100), some(100)]
    text, stats = passed(tmp_path, first, second, donor=DONOR[150:260])
    assert numbers(text) == [0, 1, 2, 3]
    assert (stats["pairs"], stats["passed"]) == (6, 4)


@pytest.mark.parametrize("k", [11, 12, 13, 14, 15, 16, 19, 24, 31])
def test_it_agrees_with_a_plain_search_for_every_read_length(tmp_path, k):
    """The quick look at every fourth base must never miss what a search of every base finds."""
    known = {strand[at:at + k] for strand in (DONOR, reverse(DONOR)) for at in range(len(DONOR) - k + 1)}
    reads = []
    for length in range(1, 181):
        for _ in range(8):
            at = CHANCE.randrange(len(DONOR) - 40)
            piece = CHANCE.choice((DONOR, reverse(DONOR)))[at:at + k + CHANCE.randrange(-2, 4)][:length]
            left = CHANCE.choice((0, length - len(piece), CHANCE.randrange(length - len(piece) + 1)))
            reads.append(some(left) + piece + some(length - left - len(piece)))
    text, _ = passed(tmp_path, reads, ["A"] * len(reads), k=k)
    expected = [number for number, read in enumerate(reads) if any(read[at:at + k] in known for at in range(len(read) - k + 1))]
    assert len(expected) > 300
    assert numbers(text) == expected


def test_a_library_of_many_donors(tmp_path):
    """It is searched as exactly as one donor, and the filter grows with it, or nearly every read would need the slow look."""
    donors = [some(20_000) for _ in range(10)]
    known = {strand[at:at + 19] for donor in donors for strand in (donor, reverse(donor)) for at in range(len(donor) - 18)}
    pieces = [CHANCE.choice((donor, reverse(donor)))[at:at + CHANCE.choice((17, 18, 19, 20, 40))]
              for donor, at in ((CHANCE.choice(donors), CHANCE.randrange(19_900)) for _ in range(3000))]
    pieces += [one[-10:] + two[:10] for one, two in zip(donors, donors[1:])]  # no match goes on from one donor to the next
    reads = [some(left) + piece + some(100 - left - len(piece)) for piece in pieces for left in [CHANCE.randrange(101 - len(piece))]]
    text, _ = passed(tmp_path, reads, ["A"] * len(reads), donor="\n>next\n".join(donors), k=19)
    expected = [number for number, read in enumerate(reads) if any(read[at:at + 19] in known for at in range(82))]
    assert 1900 < len(expected) < 2500
    assert numbers(text) == expected
    assert g.np.bitwise_count(g.Donor(tmp_path / "donor.fa", 19).sieve).mean() < 64 * 0.05


def test_unknown_bases_and_lower_case(tmp_path):
    piece = DONOR[300:330]
    reads = [piece[:14] + "N" + piece[15:29],  # 14 known bases on each side
             piece[:14] + "N" + piece[15:30],  # 15 on the right
             piece.lower(), "N" * 60, some(20) + "NNNNN" + piece]
    text, _ = passed(tmp_path, reads, ["ACGT"] * len(reads), donor=piece)
    assert numbers(text) == [1, 2, 4]


def test_an_ambiguous_letter_of_the_donor_stands_for_each_of_its_bases(tmp_path):
    left, right = DONOR[100:110], DONOR[111:121]
    text, _ = passed(tmp_path, [left + base + right for base in "ACGT"], ["ACGT"] * 4, donor=left + "R" + right)
    assert numbers(text) == [0, 2]


def test_pairs_come_out_as_they_were_one_mate_after_the_other(tmp_path):
    first = b"@run.0 0 length=20\n" + DONOR[:20].encode() + b"\n+run.0\n" + b"#" * 20 + b"\n@run.1 1\nACGT\n+\nIIII\n"
    second = b"@run.0 0 length=3\nGGG\n+run.0\nABC\n@run.1 1\nAC\n+\nII\n"
    text, _ = passed(tmp_path, first, second)
    assert text == first[:first.index(b"@run.1")] + second[:second.index(b"@run.1")]


def in_parts(text):
    """The text as three gzip files one after the other, which is a gzip file too."""
    cuts = [0, len(text) // 3, len(text) // 2, len(text)]
    return b"".join(gzip.compress(text[start:end]) for start, end in zip(cuts, cuts[1:]))


@pytest.mark.parametrize("pack", [gzip.compress, in_parts, lambda text: text[:-1], lambda text: text + b"\n\n", lambda text: gzip.compress(text[:-1])],
                         ids=["gzip", "gzip in parts", "no last newline", "blank lines at the end", "gzip, no last newline"])
@pytest.mark.parametrize("threads", [1, 2, 4])
def test_the_kind_of_file_the_threads_and_the_block_size_change_nothing(tmp_path, monkeypatch, pack, threads):
    first = [some(CHANCE.randrange(20, 120)) for _ in range(3000)]
    second = [DONOR[:50] if number % 7 == 0 else some(60) for number in range(3000)]
    expected = passed(tmp_path, first, second)
    monkeypatch.setattr(g, "BLOCK", 5000)  # so that many records lie across two blocks
    found = passed(tmp_path, first, second, threads=threads, pack=pack)
    assert found[0] == expected[0] and set(numbers(expected[0])) >= set(range(0, 3000, 7))
    timing = ("seconds", "cpu_seconds")
    assert {key: value for key, value in found[1].items() if key not in timing} == {key: value for key, value in expected[1].items() if key not in timing}


@pytest.mark.parametrize("extra", [1, 5000])
def test_files_with_different_numbers_of_reads_fail(tmp_path, extra):
    with pytest.raises(g.GateError, match=r"R1.fastq has more reads than .*R2.fastq, which has 100"):
        passed(tmp_path, ["ACGTACGT"] * (100 + extra), ["ACGTACGT"] * 100)
    with pytest.raises(g.GateError, match=r"R2.fastq has more reads than"):
        passed(tmp_path, ["ACGTACGT"] * 100, ["ACGTACGT"] * (100 + extra))


def test_files_that_are_not_in_step_fail(tmp_path):
    with pytest.raises(g.GateError, match="two different names"):
        passed(tmp_path, fastq([DONOR[:50]] * 3, 1, "this"), fastq([DONOR[:50]] * 3, 2, "that"))


def broken(text, at):
    return text[:at] + bytes([text[at] ^ 0xFF]) + text[at:][1:]


@pytest.mark.parametrize("pack, reason", [
    (lambda text: gzip.compress(text)[:-3000], "ends in the middle"),
    (lambda text: broken(gzip.compress(text), 9000), "damaged|whole FASTQ record"),
    (lambda text: broken(gzip.compress(text), -6), "damaged"),  # only the checksum is wrong
    (lambda text: text[:-30], "whole FASTQ record"),
    (lambda text: text.replace(b"\n+\n", b"\n-\n", 1), "read 1 is not a whole FASTQ record"),
    (lambda text: b">a FASTA file\nACGT\n>two\nACGT\n", "read 1 is not a whole FASTQ record"),
], ids=["cut off", "damaged", "wrong checksum", "last record cut", "no plus line", "not FASTQ"])
def test_a_file_that_is_not_whole_fails(tmp_path, pack, reason):
    reads = [some(100) for _ in range(1000)]
    with pytest.raises(g.GateError, match=reason):
        passed(tmp_path, reads, reads, pack=pack)


@pytest.mark.parametrize("pack", [lambda text: text, gzip.compress])
def test_empty_files_hold_no_pairs(tmp_path, pack):
    text, stats = passed(tmp_path, b"", b"", pack=pack)
    assert text == b"" and stats["pairs"] == 0 and stats["quality"] == [[], []]
    json.dumps(stats, allow_nan=False)


@pytest.mark.parametrize("donor, k, reason", [("ACGT", 15, "no stretch of 15"), (DONOR, 8, "between 11 and 31"), (DONOR, 32, "between 11 and 31")])
def test_a_donor_or_a_k_it_cannot_use_fails(tmp_path, donor, k, reason):
    with pytest.raises(g.GateError, match=reason):
        passed(tmp_path, ["ACGT"], ["ACGT"], donor=donor, k=k)


def test_it_reads_from_pipes_that_are_filled_unevenly(tmp_path):
    """As when both files are still on their way."""
    first, second = ([DONOR[:60] if number % 9 == 0 else some(60) for number in range(20_000)] for _ in range(2))
    expected = passed(tmp_path, first, second)[0]
    pipes = [tmp_path / name for name in ("one", "two")]
    for pipe in pipes:
        os.mkfifo(pipe)

    def fill(pipe, text, step):
        with open(pipe, "wb", buffering=0) as file:
            file.write(text[:1])  # one byte is not enough to tell what kind of file it is
            for at in range(1, len(text), step):
                file.write(text[at:at + step])

    writers = [threading.Thread(target=fill, args=(pipe, gzip.compress(fastq(reads, mate)), step), daemon=True)
               for pipe, reads, mate, step in zip(pipes, (first, second), (1, 2), (700, 100_000))]
    for each in writers:
        each.start()
    out = io.BytesIO()
    g.gate(pipes, tmp_path / "donor.fa", out)
    for each in writers:
        each.join()
    assert out.getvalue() == expected


def test_what_it_counts(tmp_path):
    first = [(some(length), "".join(chr(33 + CHANCE.randrange(2, 41)) for _ in range(length))) for length in (CHANCE.randrange(30, 90) for _ in range(1600))]
    second = [(some(50), "?" * 50) for _ in range(1600)]  # every base is Q30
    _, stats = passed(tmp_path, first, second)
    assert stats["bases"] == [sum(len(letters) for letters, _ in first), 80000] and stats["mean_length"][1] == 50
    seen = first[::g.SAMPLE] + second[::g.SAMPLE]
    letters, quality = "".join(each for each, _ in seen), "".join(each for _, each in seen)
    assert stats["gc"] == pytest.approx(sum(each in "GC" for each in letters) / len(letters), abs=1e-5)
    assert stats["q30"] == pytest.approx(sum(each >= "?" for each in quality) / len(quality), abs=1e-5)
    fifth = [ord(quality[4]) - 33 for _, quality in first[::g.SAMPLE]]
    assert stats["quality"][0][4] == pytest.approx(sum(fifth) / len(fifth), abs=0.01)
    assert stats["quality"][1] == [30.0] * 50 and stats["duplication"] == 0


def test_the_share_of_copies(tmp_path):
    first, second = [some(40) for _ in range(60_000)], [some(40) for _ in range(60_000)]
    for copy in range(45_000, 60_000):  # a quarter are copies of an earlier pair
        original = CHANCE.randrange(3000, 45_000)
        first[copy], second[copy] = first[original], second[original]
    first[:3000], second[:3000] = ["G" * 40] * 3000, ["G" * 40] * 3000  # reads without a signal are not copies of a molecule
    assert passed(tmp_path, first, second)[1]["duplication"] == pytest.approx(15 / 57, abs=0.08)


def test_the_command_line(tmp_path):
    (tmp_path / "donor.fa").write_text(f">donor\n{DONOR}\n")
    paths = put(tmp_path, fastq([DONOR[:60], some(60)], 1), fastq([some(60), some(60)], 2), gzip.compress)
    command = [sys.executable, "-m", "wallaby.gate", *paths, "--donor", tmp_path / "donor.fa", "-k", "15", "--threads", "2", "--out", "-"]
    done = subprocess.run([*command, "--stats", tmp_path / "stats.json"], capture_output=True, cwd=ROOT)
    assert done.returncode == 0 and numbers(done.stdout) == [0]
    assert json.loads((tmp_path / "stats.json").read_text())["passed"] == 1
    paths[1].write_bytes(paths[1].read_bytes()[:-20])
    done = subprocess.run(command, capture_output=True, cwd=ROOT, text=True)
    assert done.returncode == 1 and done.stderr.startswith("gate: ") and "is it complete?" in done.stderr and "Traceback" not in done.stderr


def test_summary_duplication_is_zero_when_no_molecules_sampled():
    from types import SimpleNamespace
    import numpy as np
    totals = np.zeros((2, 5), dtype=np.int64)
    quality = np.zeros((2, 2, 10), dtype=np.int64)
    donor = SimpleNamespace(k=15, kmers=[1], by_chance=lambda _: 0.0)
    stats = g.summary(0, 0, totals, quality, np.empty(0, dtype=np.uint64), donor, 0.1)
    assert stats["duplication"] == 0.0


@pytest.mark.skipif(not all(shutil.which(each) for each in ("fastp", "bwa-mem2", "samtools")), reason="needs the engine's tools")
def test_every_pair_that_the_whole_scan_keeps_gets_through(tmp_path):
    """On simulated reads with planted transfers: trimming and aligning all the reads finds no pair that the gate drops."""
    sys.path.insert(0, str(ROOT / "tools"))
    import gate_bench
    from wallaby import datasets, simulate

    simulate.main([str(tmp_path / "data"), "--recipient-mbp", "2", "--samples", "1", "--pairs", "60000", "--sites", "4", "--seed", "5"])
    data = datasets.from_simulation(tmp_path / "data")
    donor = gate_bench.index(data.donor, tmp_path / "donor", data.donor_circular)
    out = io.BytesIO()
    stats = g.gate(data.samples[0].fastq, donor, out)
    names = {line[1:].split()[0].decode().removesuffix("/1") for line in out.getvalue().splitlines()[::8]}
    gate_bench.classic_scan(data.samples[0].fastq, donor, 4, tmp_path)
    kept = set(gate_bench.records(tmp_path / "donor_hits.bam"))
    assert len(kept) > 100 and kept <= names
    assert stats["pairs"] == 60000 and stats["passed"] == len(names) < 0.03 * stats["pairs"]


def test_option2a_gpu_gate_releases_host_sieve_and_table_and_matches_cpu(tmp_path, monkeypatch):
    piece = DONOR[200:215]
    first = [some(40) + piece + some(45), some(40) + reverse(piece) + some(45), some(100), some(100), some(100)]
    second = [some(100), some(100), piece + some(85), some(85) + reverse(piece), some(100)]
    donor_fa = tmp_path / "donor.fa"
    donor_fa.write_text(f">donor\n{DONOR[150:260]}\n", encoding="utf-8")
    mates = put(tmp_path, fastq(first, 1), fastq(second, 2))

    # Baseline CPU run
    out_cpu = io.BytesIO()
    monkeypatch.setenv("WALLABY_GPU_GATE", "off")
    stats_cpu = g.gate(mates, donor_fa, out_cpu, k=15, threads=2)
    assert stats_cpu["gpu"] is False

    # Mock GpuGate: snapshot donor k-mer arrays on init (like VRAM upload), then assert host refs are released
    captured = {}

    class MockGpuGate:
        def __init__(self, donor_obj):
            self.donor_obj = donor_obj
            self.k = donor_obj.k
            self.sieve = donor_obj.sieve.copy()
            self.mask = donor_obj.mask
            self.place = donor_obj.place
            self.table = donor_obj.table.copy()
            self.shift = donor_obj.shift
            self.saw_released = False

        def match_chunk(self, buf, expected_reads=None):
            assert self.donor_obj.sieve is None and self.donor_obj.table is None
            self.saw_released = True
            arr = g.np.frombuffer(buf, dtype=g.np.uint8)
            starts = g.np.empty(expected_reads + 2, dtype=g.np.int64)
            hits = g.np.empty(expected_reads + 2, dtype=g.np.uint8)
            heads = g.np.empty(expected_reads + 2, dtype=g.np.uint64)
            totals = g.np.zeros(5, dtype=g.np.int64)
            quality = g.np.zeros((2, g.CYCLES), dtype=g.np.int64)
            reads, _, _ = g.scan(arr, 0, arr.size, self.k, self.sieve, self.mask, self.place, self.table, self.shift, starts, hits, heads, totals, quality)
            assert reads == expected_reads
            return hits[:reads].copy()

    def fake_maybe_gpu(donor_obj):
        captured["donor"] = donor_obj
        captured["gpu"] = MockGpuGate(donor_obj)
        return captured["gpu"], threading.Lock()

    monkeypatch.setattr(g, "maybe_gpu_gate", fake_maybe_gpu)
    out_gpu = io.BytesIO()
    stats_gpu = g.gate(mates, donor_fa, out_gpu, k=15, threads=2)

    assert captured["donor"].sieve is None and captured["donor"].table is None
    assert captured["gpu"].saw_released is True
    assert stats_gpu["gpu"] is True
    assert out_gpu.getvalue() == out_cpu.getvalue()
    for key in ("pairs", "passed", "bases", "mean_length", "gc", "q30", "k", "donor_kmers", "expected_by_chance"):
        assert stats_gpu[key] == stats_cpu[key], key


def test_l8_1_cached_donor_uses_readonly_memmap_and_closes_cleanly(tmp_path, monkeypatch):
    piece = DONOR[200:215]
    donor_fa = tmp_path / "donor.fa"
    donor_fa.write_text(f">donor\n{DONOR[150:260]}\n", encoding="utf-8")

    # Force cache save even for small synthetic donor
    d0 = g.Donor(donor_fa, 15, cache=False)
    st = donor_fa.stat()
    bits = max(8, int(g.np.ceil(g.np.log2(d0.n_kmers))))
    d0._save_cache(
        donor_fa, st, bits,
        tmp_path / "donor.fa.k15.meta.json",
        tmp_path / "donor.fa.k15.sieve.bin",
        tmp_path / "donor.fa.k15.table.bin",
    )

    d1 = g.Donor(donor_fa, 15, cache=True)
    assert isinstance(d1.sieve, g.np.memmap) and d1.sieve.mode == "r"
    assert isinstance(d1.table, g.np.memmap) and d1.table.mode == "r"
    assert g.np.array_equal(d1.sieve, d0.sieve) and g.np.array_equal(d1.table, d0.table)
    d1.close()
    assert d1.sieve is None and d1.table is None

    # CPU gate() succeeds reading from read-only memmap and closes cleanly
    mates = put(tmp_path, fastq([some(40) + piece + some(45)], 1), fastq([some(100)], 2))
    monkeypatch.setenv("WALLABY_GPU_GATE", "off")
    out = io.BytesIO()
    stats = g.gate(mates, donor_fa, out, k=15, threads=2)
    assert stats["pairs"] == 1 and stats["passed"] == 1 and stats["gpu"] is False


def test_l3_gpu_gate_on_fails_loud_and_save_cache_pid_scoped(tmp_path, monkeypatch):
    import sys
    import types
    import os
    from wallaby import gate as g

    fake_donor = types.SimpleNamespace(table=g.np.zeros(8, dtype=g.np.uint64), sieve=g.np.zeros(8, dtype=g.np.uint64), k=25)
    monkeypatch.setenv("WALLABY_GPU_GATE", "on")
    fake_gpu_mod = types.SimpleNamespace(gpu_usable=lambda: False, GpuGate=lambda *a, **kw: None)
    monkeypatch.setitem(sys.modules, "wallaby.gpu_gate", fake_gpu_mod)
    with pytest.raises(g.GateError, match="WALLABY_GPU_GATE=on"):
        g.maybe_gpu_gate(fake_donor)

    # Verify PID-scoped temp paths in Donor._save_cache don't touch a peer's .tmp file
    peer_tmp = tmp_path / "d.sieve.tmp"
    peer_tmp.write_bytes(b"peer")
    sieve_p, table_p, meta_p = tmp_path / "d.sieve", tmp_path / "d.table", tmp_path / "d.meta.json"
    st = types.SimpleNamespace(st_size=10, st_mtime_ns=1)
    d = object.__new__(g.Donor)
    d.k, d.n_kmers = 25, 100
    d.sieve = g.np.zeros(4, dtype=g.np.uint64)
    d.table = g.np.zeros(4, dtype=g.np.uint64)
    d._save_cache(tmp_path / "d.fa", st, 8, meta_p, sieve_p, table_p)
    assert peer_tmp.exists() and peer_tmp.read_bytes() == b"peer"
    assert sieve_p.exists() and table_p.exists() and meta_p.exists()
    assert not (tmp_path / f"d.sieve.{os.getpid()}.tmp").exists()


