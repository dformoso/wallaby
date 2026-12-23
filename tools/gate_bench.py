"""Measures the first pass over the reads (wallaby/gate.py) against what it replaces, on the CPU and on the GPU.

    python tools/gate_bench.py data FOLDER                       reads to measure on, packed as the archives pack them
    python tools/gate_bench.py exact SIMULATION ...              does the pass lose anything?
    python tools/gate_bench.py human GENOME FOLDER --donor FASTA ...   what do reads of human DNA seem to match?
    python tools/gate_bench.py unpack FILE ...                   what gzip programs cost
    python tools/gate_bench.py speed R1 R2 --donor FASTA         the classic scan, the scan with the gate, and bbduk
    python tools/gate_bench.py model                             how long 30 genomes take, by the speed of the line
    python tools/gate_bench.py screen R1                         the gate's look-ups on both, by the size of the library
    python tools/gate_bench.py card-gate R1 R2 --donor FASTA     the gate on the GPU
    python tools/gate_bench.py gunzip FILE ...                   gzip on the GPU

It runs in the engine's container. The last three also need CuPy and nvCOMP; docs/gpu.md says how to add them to a
container that is thrown away afterwards, and what all of this measured. Inside a container the load of Windows does not
show, so give --host-log the file that tools/host-sampler.ps1 writes to have it printed beside each figure.
"""
import argparse
import asyncio
import ctypes
import fcntl
import functools
import json
import os
import queue
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from wallaby import datasets, gate, pipeline  # noqa: E402  (first, as it tells numpy how many threads to start)
import numpy as np  # noqa: E402
from numba import njit  # noqa: E402
from wallaby.evidence import Rules  # noqa: E402
from wallaby.loci import Calling  # noqa: E402
from wallaby.stages import run_chain  # noqa: E402

FIRST = 200_000  # pairs that fastp reads on its own, for the adapters and the insert size; a million say the same
SETTINGS = pipeline.Settings(threads=8, memory_gb=16, work=Path("/tmp"), out=Path("/tmp"))
FIXED = ("-I", "270,80")  # an insert size given to the aligner, which then does not estimate one per batch
TWO_COLOURS = ("@FS", "@MN", "@SH", "@NS", "@NB", "@NDX", "@VL", "@VH", "@A", "@NA", "@LH")  # names of instruments that read G where there is no signal, as fastp 1.4 has them


# --- the two ways to scan --------------------------------------------------------------------------------------------

@functools.lru_cache
def seed(fasta):
    """The shortest exact match that starts an alignment to this donor, or library of donors, as the pipeline chooses it from the size."""
    return SETTINGS.donor_seed or pipeline.auto_seed(sum(pipeline.fasta_lengths(fasta).values()))


def circles(fasta, otherwise=False):
    """Which of a donor file's sequences are circular: the names in the manifest beside it, if there is one, as for a library."""
    manifest = Path(fasta).with_suffix(".json")
    return datasets.read_manifest(manifest)[2] if manifest.exists() else otherwise


def run(commands, folder, label):
    """Runs a pipe of programs and returns how long it took and {program: CPU seconds}."""
    stages = asyncio.run(run_chain(commands, folder / f"{label}.log", label))
    called = {Path(sys.executable).name: "gate", "env": "bbduk"}
    return max(each.seconds for each in stages), {called.get(each.name, each.name): each.cpu_seconds for each in stages}


def to_donor(prefix, threads, samtools, folder, extra):
    """The end of both scans: the aligner that made the index, and samtools keeping the pairs with a mate on the donor."""
    align = pipeline.aligner_command(prefix.parent.name, threads, prefix, seed(prefix), SETTINGS.donor_score)
    return [[*align[:2], *extra, *align[2:]],
            ["samtools", "view", "-@", samtools, "-b", "-1", "-G", "12", "-o", folder / "donor_hits.bam", "-"]]


def classic_scan(mates, prefix, threads, folder, extra=()):
    """The scan of wallaby/pipeline.py without the gate: every read is trimmed and aligned."""
    fastp, aligner, samtools = pipeline.split_threads(threads)
    return run([["fastp", "-i", mates[0], "-I", mates[1], "--stdout", "--thread", fastp, "--json", folder / "fastp.json",
                 "--html", "/dev/null", *pipeline.TRIM], *to_donor(prefix, aligner, samtools, folder, extra)], folder, "classic")


def told(report, first_file):
    """What fastp needs to be told when it reads from a pipe, where it looks neither for adapters nor at the kind of instrument."""
    found = json.loads(Path(report).read_text())["adapter_cutting"]
    with datasets.open_text(first_file) as file:
        options = ["--trim_poly_g"] if file.readline().startswith(TWO_COLOURS) else []
    for option, name in (("--adapter_sequence", "read1_adapter_sequence"), ("--adapter_sequence_r2", "read2_adapter_sequence")):
        if re.fullmatch("[ACGT]+", found.get(name, "")):
            options += [option, found[name]]
    return options


def first_look(mates, threads, folder):
    """fastp on the first pairs of a sample, once: which adapters there are, and how long the fragments are."""
    return run([["fastp", "-i", mates[0], "-I", mates[1], "--reads_to_process", FIRST, "--thread", max(2, threads // 2),
                 "--dont_eval_duplication", "--json", folder / "fastp.json", "--html", "/dev/null", *pipeline.TRIM]], folder, "first")


def behind_the_gate(mates, prefix, threads, folder, extra=()):
    """The gate, and after it the same scan for the few pairs that it lets through. Needs what `first_look` found."""
    trim = [each for each in pipeline.TRIM if each != "--detect_adapter_for_pe"]
    return run([[sys.executable, "-m", "wallaby.gate", *mates, "--donor", prefix, "-k", seed(prefix),
                 "--threads", min(4, threads // 2), "--stats", folder / "gate.json"],
                ["fastp", "--stdin", "--interleaved_in", "--stdout", "--thread", 1, "--dont_eval_duplication", "--json", "/dev/null",
                 "--html", "/dev/null", *told(folder / "fastp.json", mates[0]), *trim],
                *to_donor(prefix, max(1, threads // 4), 1, folder, extra)], folder, "gated")


def gated_scan(mates, prefix, threads, folder, extra=()):
    """The scan with the gate in front, from the files to the pairs with a mate on the donor."""
    first_look(mates, threads, folder)
    return behind_the_gate(mates, prefix, threads, folder, extra)


def index(fasta, folder, circular=False, aligner="bwa-mem2"):
    """A copy of a genome with an aligner's index beside it, made as the pipeline makes it, in a folder named after the aligner.

    `circular` is True, False, or the names of the sequences that are.
    """
    prefix = folder / aligner / Path(fasta).name
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if not Path(f"{prefix}.pac").exists():
        pipeline.write_extended(fasta, prefix, 500 if circular else 0, None if circular is True else set(circular or ()))
        subprocess.run([aligner, "index", prefix], check=True, capture_output=True)
    return prefix


# --- exact: is anything lost? ------------------------------------------------------------------------------------------

def records(bam):
    """{pair: its alignments as text, without the pair's name}, for every pair in a BAM file.

    Leaves out the tag MQ, the mate's mapping quality, which bwa writes and bwa-mem2 does not.
    """
    pairs = {}
    text = subprocess.run(["samtools", "view", bam], check=True, capture_output=True, text=True).stdout
    for line in text.splitlines():
        name, rest = line.split("\t", 1)
        pairs.setdefault(name, []).append(re.sub(r"\tMQ:i:\d+", "", rest))
    return pairs


def on_known_bases(lines, donor, k):
    """Whether a pair matches k bases in a row of the donor, given as {name: bases}.

    Where a library is masked with N the aligner puts random bases, and some pairs match only those.
    """
    for fields in (line.split("\t") for line in lines):
        at = int(fields[2]) - 1
        for length, kind in re.findall(r"(\d+)([MIDNSHP=X])", fields[4]):
            if kind in "M=X" and re.search("[ACGT]{%d}" % k, donor[fields[1]][at:at + int(length)].upper()):
                return True
            at += int(length) if kind in "MDN=X" else 0
    return False


def difference(one, two):
    """In a few words, how the alignments of one pair differ between two runs."""
    def primaries(lines):
        fields = [line.split("\t") for line in lines]
        return [each for each in fields if not int(each[0]) & 0x900]

    def tag(fields, name):
        return next((each[5:] for each in fields[10:] if each.startswith(name)), None)

    def sequenced(fields):
        """The bases in the direction that the machine read them. An aligner turns reads on the other strand around."""
        return fields[8][::-1].translate(str.maketrans("ACGT", "TGCA")) if int(fields[0]) & 16 else fields[8]

    here, there = primaries(one), primaries(two)
    if [sequenced(each) for each in here] != [sequenced(each) for each in there]:
        return "trimmed differently"
    if [int(each[0]) & 4 for each in here] != [int(each[0]) & 4 for each in there]:
        return "a mate placed from its partner's position in one run only"
    if [(each[1:3], each[4]) for each in here] == [(each[1:3], each[4]) for each in there]:
        return "same place, other flags or mapping quality"
    if all(tag(a, "AS") == tag(b, "AS") for a, b in zip(here, there)):
        return "another place with the same score"
    return "another place with another score"


def downstream(name, folder, recipient, rules):
    """The loci and totals of a sample, from the pairs its scan kept."""
    run([["samtools", "fastq", "-F", "0x900", folder / "donor_hits.bam"],
         pipeline.aligner_command("bwa-mem2", 6, recipient, score=SETTINGS.recipient_score),
         ["samtools", "view", "-b", "-1", "-o", folder / "recipient_hits.bam", "-"]], folder, "recipient")
    loci, totals, *_ = pipeline.analyse(name, folder / "donor_hits.bam", folder / "recipient_hits.bam", rules, Calling())
    return loci, totals


def exact(options):
    """Runs both scans on simulated samples and compares all that comes out."""
    work = Path(options.work or tempfile.mkdtemp())
    lost = 0
    for source in options.simulations:
        data = datasets.from_simulation(source)
        base = work / data.name
        donor = options.donor or data.donor
        circular = circles(donor, data.donor_circular)
        donors = {way: index(donor, base / "donor", circular, aligner)
                  for way, aligner in (("classic", options.aligner), ("gated", options.gated_aligner or options.aligner))}
        recipient = index(data.recipient, base / "recipient")
        lengths, sequences = pipeline.fasta_lengths(donor), pipeline.fasta_sequences(donors["classic"])
        rules = Rules(circular=tuple((name, lengths[name]) for name in datasets.circular_names(circular, lengths)))
        planted = json.loads((Path(source) / "truth.json").read_text())["sites"]
        for sample in data.samples:
            print(f"\n{data.name} {sample.name}, donor scanned with {', behind the gate with '.join(dict.fromkeys(each.parent.name for each in donors.values()))}")
            kept = base / "kept.fastq"
            subprocess.run([sys.executable, "-m", "wallaby.gate", *sample.fastq, "--donor", donors["gated"], "-k", str(seed(donors["gated"])),
                            "--out", kept, "--stats", base / "gate.json"], check=True, stderr=subprocess.DEVNULL)
            stats = json.loads((base / "gate.json").read_text())
            with open(kept) as file:
                through = {line[1:].split()[0].removesuffix("/1") for number, line in enumerate(file) if number % 8 == 0}
            print(f"  the gate keeps {stats['passed']:,} of {stats['pairs']:,} pairs ({stats['passed'] / stats['pairs']:.3%}; "
                  f"chance alone would keep {stats['expected_by_chance']:.3%})")
            for title, extra in (("insert size estimated per batch, as in the pipeline", ()), ("insert size fixed for both", FIXED)):
                found = {}
                for way, scan in (("classic", classic_scan), ("gated", gated_scan)):
                    folder = base / way
                    folder.mkdir(exist_ok=True)
                    scan(sample.fastq, donors[way], 8, folder, extra)
                    found[way] = records(folder / "donor_hits.bam"), downstream(sample.name, folder, recipient, rules)
                (before, results), (after, new_results) = found["classic"], found["gated"]
                absent = set(before) - through
                missing = [each for each in absent if on_known_bases(before[each], sequences, seed(donor))]
                lost += len(missing)
                both = set(before) & set(after)
                unlike = Counter(difference(before[each], after[each]) for each in both if before[each] != after[each])
                print(f"  {title}:\n    the classic scan keeps {len(before):,} pairs, {len(missing)} of them not let through by the gate"
                      + (f", nor {len(absent) - len(missing)} that match only masked bases" if len(absent) > len(missing) else ""))
                print(f"    with the gate {len(after):,}: {len(set(before) - set(after))} fewer, {len(set(after) - set(before))} more, "
                      f"{len(both) - sum(unlike.values()):,} identical in every field, {dict(unlike)}")
                print(f"    order of the pairs the same: {[each for each in before if each in both] == [each for each in after if each in both]}; "
                      f"loci {len(results[0])} and {len(new_results[0])}, "
                      f"{'identical' if results == new_results else 'not identical: ' + loci_difference(results, new_results)}")
                here, there = (at_planted(loci, planted) for loci in (results[0], new_results[0]))
                print(f"    of {len(planted)} planted insertions {sum(map(bool, here))} show up in the classic scan and {sum(map(bool, there))} with the gate, "
                      f"{sum(a == b for a, b in zip(here, there) if a)} with all figures the same", flush=True)
    print(f"\npairs lost by the gate: {lost}")
    if not options.work:
        shutil.rmtree(work)
    return 1 if lost else 0


def at_planted(loci, sites):
    """For each insertion that the simulator planted, the loci found there, without their rank."""
    return [[{key: value for key, value in each.items() if key != "id"} for each in loci
             if each["chr"] == site["chr"] and each["start"] <= site["right_junction"] + 1000 and each["stop"] >= site["left_junction"] - 1000]
            for site in sites]


def loci_difference(one, two):
    """Which figures of which loci differ, and the totals when they do."""
    found = [] if one[1] == two[1] else [f"totals {one[1]} and {two[1]}"]
    places = [{(each["chr"], each["start"], each["stop"]): each for each in loci} for loci in (one[0], two[0])]
    for place in sorted(set(places[0]) | set(places[1])):
        a, b = places[0].get(place), places[1].get(place)
        if a is None or b is None:
            found.append(f"{place} only {'with' if a is None else 'without'} the gate")
        elif a != b:
            found.append(f"{place} {[(key, a[key], b[key]) for key in a if a[key] != b[key] and not isinstance(a[key], (list, dict))] or [key for key in a if a[key] != b[key]]}")
    return "; ".join(found)[:1500]


# --- human: reads without any donor in them --------------------------------------------------------------------------------

def chromosomes(genome):
    """(name, bases) of every sequence in a FASTA file, one at a time, as a human genome is too large to hold."""
    name, parts = None, []
    with datasets.open_text(genome) as file:
        for line in file:
            if line.startswith(">"):
                if parts:
                    yield name, np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    yield name, np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8)


def draw(genome, folder, pairs, length=150):
    """About this many read pairs from even places of the human genome, with 3 errors in 1,000 bases. Returns the two files."""
    mates = [folder / f"genome_R{mate}.fastq.gz" for mate in (1, 2)]
    if all(each.exists() for each in mates):
        return mates
    rng, letters, made, unknown = np.random.default_rng(7), np.frombuffer(b"ACGT", dtype=np.uint8), 0, ord("N")
    facing = np.full(256, unknown, dtype=np.uint8)
    facing[letters] = letters[::-1]
    packers = [subprocess.Popen(f"gzip -1 > '{each}'", shell=True, stdin=subprocess.PIPE) for each in mates]
    for name, bases in chromosomes(genome):
        parts = max(1, len(bases) // 50_000_000)
        for _ in range(0 if name == "chrEBV" or len(bases) < 1000 else parts):  # some copies of the genome hold a virus
            count = rng.poisson(pairs / 2.94e9 * len(bases) / parts)
            size = np.clip(rng.normal(400, 90, count), length, 900).astype(np.int64)
            start = (rng.random(count) * (len(bases) - size)).astype(np.int64)
            one, two = bases[start[:, None] + np.arange(length)], facing[bases[(start + size)[:, None] - 1 - np.arange(length)]]
            known = ~((one == unknown).any(1) | (two == unknown).any(1))
            one, two = one[known], two[known]
            for reads in (one, two):
                wrong = np.nonzero(rng.random(reads.shape) < 0.003)
                reads[wrong] = letters[rng.integers(0, 4, len(wrong[0]))]
            turned = rng.random(len(one)) < 0.5
            one[turned], two[turned] = two[turned].copy(), one[turned].copy()
            names = np.array([f"@h{number:09d}\n" for number in range(made, made + len(one))], dtype="S12").view(np.uint8).reshape(-1, 12)
            rest = np.tile(np.frombuffer(b"\n+\n" + b"F" * length + b"\n", dtype=np.uint8), (len(one), 1))
            for packer, reads in zip(packers, (one, two)):
                packer.stdin.write(np.concatenate([names, reads, rest], axis=1).tobytes())
            made += len(one)
    for packer in packers:
        packer.stdin.close()
        packer.wait()
    return mates


def human(options):
    """Runs both scans on reads of a human genome, and lists which donors they seem to match although none is in them."""
    folder = Path(options.folder)
    folder.mkdir(parents=True, exist_ok=True)
    mates = draw(options.genome, folder, options.pairs)
    for donor in options.donor:
        with tempfile.TemporaryDirectory(dir=folder) as scratch:
            noise(donor, mates, Path(scratch), options.gate_only)


def noise(donor, mates, folder, gate_only):
    """What the scans keep of reads that have nothing to do with a donor, or a library of donors."""
    manifest, prefix = Path(donor).with_suffix(".json"), index(donor, folder, circles(donor), "bwa")
    labels = datasets.read_manifest(manifest)[0] if manifest.exists() else {}
    gated_scan(mates, prefix, 8, folder)
    kept, stats = records(folder / "donor_hits.bam"), json.loads((folder / "gate.json").read_text())
    print(f"\n{donor}: {stats['passed']:,} of {stats['pairs']:,} pairs pass the gate ({stats['passed'] / stats['pairs']:.2%}; "
          f"{stats['expected_by_chance']:.2%} if bases were random)\n  the scan with the gate keeps {len(kept):,} pairs", flush=True)
    if not gate_only:
        classic_scan(mates, prefix, 8, folder)
        before, sequences = records(folder / "donor_hits.bam"), pipeline.fasta_sequences(prefix)
        absent = set(before) - set(kept)
        lost = [each for each in absent if on_known_bases(before[each], sequences, seed(donor))]
        print(f"  the classic scan keeps {len(before):,}; the gate loses {len(lost)} of them, and {len(absent) - len(lost)} that match only masked bases", flush=True)
    found, strong = Counter(), Counter()
    for lines in kept.values():
        hits = [each for each in (line.split("\t") for line in lines) if not int(each[0]) & 4]
        score, name = max((int(next(tag[5:] for tag in each[10:] if tag.startswith("AS:i:"))), each[1]) for each in hits)
        found[labels.get(name, name)] += 1
        strong[labels.get(name, name)] += score >= 30
    print(f"  with a score of 30 or more: {sum(strong.values()):,}\n  by donor (30 or more): " +
          ", ".join(f"{name} {count:,} ({strong[name]:,})" for name, count in found.most_common(20)), flush=True)


# --- speed -----------------------------------------------------------------------------------------------------------

HOST_LOG = None


def load(since=None):
    """How busy the PC was since a moment (or for the last few seconds), as Windows counts it when there is a log of that."""
    since = min(since or time.time(), time.time() - 6)  # the log has a line every two seconds
    if HOST_LOG:
        rows = [line.split(",") for line in Path(HOST_LOG).read_text().splitlines()[1:]]
        seen = [(float(row[1]), float(row[3] or 0)) for row in rows if len(row) == 6 and row[1] and float(row[0]) >= since]
        if seen:
            return "PC at {:.0f}% CPU, {:.0f}% GPU".format(*(sum(each) / len(each) for each in zip(*seen)))
    return f"load {os.getloadavg()[0]:.1f} in the container"


def middle(call, repeats):
    """The run of median length among several. `call` returns (wall seconds, {program: CPU seconds})."""
    runs = []
    for _ in range(repeats):
        began = time.time()
        wall, used = call()
        runs.append((wall, sum(used.values()), used, load(began)))
    return sorted(runs, key=lambda each: each[0])[repeats // 2]


def unpack(options):
    """What gzip programs cost when they are read through a pipe, and ISA-L when it is called directly, as the gate calls it."""
    programs = {"gzip": ["gzip", "-dc"], "pigz": ["pigz", "-dc"], "igzip": ["igzip", "-dc"]}
    programs |= {f"rapidgzip, {threads} thread{'s'[:threads > 1]}": ["rapidgzip", "-P", str(threads), "-dc"] for threads in (1, 2, 4, 8)}
    buffer = np.empty(gate.BLOCK, dtype=np.uint8)

    def own():
        used = resource.getrusage(resource.RUSAGE_SELF)
        return used.ru_utime + used.ru_stime

    def through_pipe(command, path):
        began, mine = time.perf_counter(), own()
        process = subprocess.Popen([*command, path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        fcntl.fcntl(process.stdout.fileno(), 1031, 1 << 20)  # F_SETPIPE_SZ: the largest pipe there is
        while size := os.readv(process.stdout.fileno(), [memoryview(buffer)]):
            total[0] += size
        _, code, usage = os.wait4(process.pid, 0)
        process.returncode = code
        assert code == 0, f"{command[0]} failed"
        return time.perf_counter() - began, {command[0]: usage.ru_utime + usage.ru_stime, "reader": own() - mine}

    def direct(path):
        began, mine = time.perf_counter(), own()
        with open(path, "rb", buffering=0) as file:
            source = gate.Gzip(file, np.empty(0, dtype=np.uint8))
            while size := source.readinto(buffer):
                total[0] += size
        return time.perf_counter() - began, {"ISA-L": own() - mine}

    for path in options.files:
        subprocess.run(["cat", path], stdout=subprocess.DEVNULL)  # so that every program finds the file in memory
        print(f"\n{path}: {os.path.getsize(path) / 1e6:.0f} MB")
        for name, call in [*((name, lambda command=command: through_pipe(command, path)) for name, command in programs.items()),
                           ("ISA-L, called directly", lambda: direct(path))]:
            if options.only and not name.startswith(tuple(options.only)):
                continue
            total = [0]
            wall, cpu, used, busy = middle(call, options.repeats)
            size = total[0] / options.repeats
            print(f"  {name:<24} {cpu:6.2f} CPU s {wall:6.2f} s   {size / wall / 1e9:5.2f} GB/s of text, {size / cpu / 1e9:5.2f} a CPU second   {busy}", flush=True)


def speed(options):
    """CPU and wall time of the classic scan, of the gate, of the scan behind it, and of bbduk as the gate."""
    folder = Path(tempfile.mkdtemp(dir=options.work))
    donor, behind = (index(options.donor, folder / "donor", circles(options.donor, options.circular), each) for each in (options.aligner, "bwa"))
    gate_command = [sys.executable, "-m", "wallaby.gate", *options.mates, "--donor", donor, "-k", seed(donor), "--stats", folder / "gate.json"]
    bbduk = options.bbduk and ["env", f"PATH={Path(options.bbduk).parent}:{os.environ['PATH']}", options.bbduk, "-Xmx2g", f"in={options.mates[0]}",
                               f"in2={options.mates[1]}", f"ref={donor}", "k=15", "mm=f", "hdist=0", "minkmerhits=1", "rcomp=t", "ordered=t"]
    run([[*gate_command, "--out", folder / "gate.fastq"]], folder, "gate")  # also compiles it, which happens once
    stats = json.loads((folder / "gate.json").read_text())
    pairs = stats["pairs"] / 1e6
    print(f"{options.mates[0]}: {pairs:.1f} million pairs of {stats['mean_length']} bases; the gate keeps {stats['passed'] / stats['pairs']:.3%}")
    ways = [(f"gate alone, {threads} thread{'s'[:threads > 1]}", 3, lambda threads=threads: run([[*gate_command, "--threads", threads, "--out", "/dev/null"]], folder, "gate"))
            for threads in (1, 2, 4)]
    for threads in options.threads:
        ways.append((f"fastp's first look, once, {threads} threads", 3, lambda threads=threads: first_look(options.mates, threads, folder)))
        ways.append((f"scan with the gate, {threads} threads", 3, lambda threads=threads: behind_the_gate(options.mates, behind, threads, folder)))
        if bbduk:
            ways.append((f"bbduk alone, {threads} threads", 1, lambda threads=threads: run([[*bbduk, f"threads={threads}", f"outm={folder / 'bbduk.fastq'}"]], folder, "bbduk")))
        ways.append((f"classic scan, {threads} threads", 1, lambda threads=threads: classic_scan(options.mates, donor, threads, folder)))
    print(f"{'':<38} {'wall s':>7} {'CPU s':>7} {'CPU s per million pairs':>24}")
    for title, repeats, call in ways:
        wall, cpu, used, busy = middle(call, repeats)
        print(f"{title:<38} {wall:7.1f} {cpu:7.1f} {cpu / pairs:24.2f}   {', '.join(f'{name} {value:.1f}' for name, value in used.items())}   {busy}", flush=True)
    if bbduk:
        names = [set(line[1:].split()[0].split("/")[0] for number, line in enumerate(open(folder / f"{way}.fastq")) if number % 8 == 0) for way in ("gate", "bbduk")]
        print(f"pairs kept by the gate {len(names[0]):,}, by bbduk {len(names[1]):,}, by both {len(names[0] & names[1]):,}")
    shutil.rmtree(folder)


# --- reads to measure on ----------------------------------------------------------------------------------------------

def data(options):
    """Simulated reads of 150 bases with HIV-1 in a synthetic host, each file one gzip member at level 6.

    old_*: the simulator's qualities, which vary at random as on instruments before 2017 and hardly shrink.
    nova_*: qualities of four values in runs, as on a NovaSeq, and names as the archives give them.
    """
    folder = Path(options.folder)
    folder.mkdir(parents=True, exist_ok=True)
    hiv = ROOT / "data" / "ref_genomes" / "hiv" / "hiv1"
    subprocess.run([sys.executable, "-m", "wallaby.simulate", folder / "sim", "--recipient-mbp", "40", "--samples", "1", "--pairs", str(options.pairs), "--sites", "8",
                    "--seed", "21", "--read-length", "150", "--threads", "8", "--donor", f"{hiv}.fa", "--donor-gff", f"{hiv}.gff"], check=True, cwd=ROOT)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda job: repack(*job), [(folder, mate, kind) for mate in (1, 2) for kind in ("old", "nova")]))


def repack(folder, mate, kind):
    """Writes one of the files that `data` makes from the simulator's."""
    source = subprocess.Popen(["igzip", "-dc", folder / "sim" / f"sample_01_R{mate}.fastq.gz"], stdout=subprocess.PIPE)
    with open(folder / f"{kind}_R{mate}.fastq.gz", "wb") as out:
        packer = subprocess.Popen(["gzip", "-6", "-n"], stdin=source.stdout if kind == "old" else subprocess.PIPE, stdout=out)
        if kind == "nova":
            rng, done, width, start, bases = np.random.default_rng([4, mate]), 0, 0, 0, 150
            while True:
                if not width:  # every record of the simulator is as long as the first
                    text = source.stdout.read(4096)
                    start = text.index(b"\n") + 1
                    width = start + 2 * bases + 4
                    text += source.stdout.read(65536 * width - len(text))
                else:
                    text = source.stdout.read(65536 * width)
                if not text:
                    break
                letters = np.frombuffer(text, dtype=np.uint8).reshape(-1, width)[:, start:start + bases]
                poor = rng.gamma(0.6, 1.0, len(letters))[:, None] * np.linspace(0.6, 2.2, bases)
                kind_of = np.where(rng.random(letters.shape) < 0.022 * poor, rng.choice([1, 1, 1, 2, 2, 3], size=letters.shape), 0)
                kind_of[:, 1:] = np.where((kind_of[:, 1:] == 0) & (rng.random(letters.shape) < 0.25)[:, 1:], kind_of[:, :-1], kind_of[:, 1:])
                quality = np.where(letters == ord("N"), ord("#"), np.frombuffer(b"F:,#", dtype=np.uint8)[kind_of]).astype(np.uint8)
                packer.stdin.write(b"".join(b"@SRR12345678.%d %d/%d\n%b\n+\n%b\n" % (done + n, done + n, mate, each.tobytes(), marks.tobytes())
                                            for n, (each, marks) in enumerate(zip(letters, quality), 1)))
                done += len(letters)
            packer.stdin.close()
    if packer.wait() or source.wait():
        raise RuntimeError(f"could not write {kind}_R{mate}.fastq.gz")


# --- how long a cohort takes -------------------------------------------------------------------------------------------

def model(options):
    """Hours for a cohort of whole genomes. The steps overlap, so the slowest of them sets the pace.

    CPU seconds are per million pairs, as `speed` measured them with the machine otherwise quiet. A core is counted once,
    although two threads share it, because the second thread adds only about a quarter.
    """
    print(f"{options.samples} samples of {options.pairs} million pairs, {options.cores} cores, reads of {options.gigabytes} GB a sample")
    seconds = {"classic scan, on the CPU": options.pairs * options.classic / options.cores,
               "scan with the gate, on the CPU": (options.pairs * options.gated + options.once) / options.cores,
               "aligning what is left, and evidence": options.after / options.cores}
    for name, each in seconds.items():
        print(f"  {name:<40} {each:6.0f} s a sample {each * options.samples / 3600:7.1f} h for all")
    print(f"  {'line':<14} {'download':>20} {'all, classic scan':>22} {'all, with the gate':>22}   what sets the pace: classic, with the gate")
    for megabits in options.lines:
        download = options.gigabytes * 8000 / megabits / options.efficiency
        rows = []
        for scan in ("classic scan, on the CPU", "scan with the gate, on the CPU"):
            cpu = seconds[scan] + seconds["aligning what is left, and evidence"]
            rows.append((max(download, cpu) * options.samples / 3600, "the line" if download > cpu else "the CPU", cpu / download))
        print(f"  {megabits:>5} Mbit/s {download:>10.0f} s a sample {rows[0][0]:>20.1f} h {rows[1][0]:>20.1f} h   "
              + ", ".join(f"{who} (CPU busy {min(1, share):.0%} of the time)" for _, who, share in rows))
    return 0


# --- on the GPU --------------------------------------------------------------------------------------------------------

CARD_GB = 2.5  # the most these measurements take of the card's memory, besides about 0.3 for CUDA itself

KERNELS = r"""
typedef unsigned long long u64; typedef unsigned char u8;
#define MIX 0x9E3779B97F4A7C15ULL
__device__ __forceinline__ int me() { return blockIdx.x * blockDim.x + threadIdx.x; }

// the newlines of a text, in two passes over pieces of 4096 bytes: how many each piece has, then where they are
extern "C" __global__ void count_lines(const u8* text, long long size, int* counts) {
  long long at = me() * 4096LL, end = min(at + 4096, size); int n = 0;
  for (; at + 8 <= end; at += 8) {
    u64 w = *(const u64*)(text + at) ^ 0x0A0A0A0A0A0A0A0AULL;
    n += __popcll(~(((w & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL) | w | 0x7F7F7F7F7F7F7F7FULL));
  }
  for (; at < end; at++) n += text[at] == 10;
  if (me() * 4096LL < size) counts[me()] = n;
}
extern "C" __global__ void list_lines(const u8* text, long long size, const int* ends, const int* counts, unsigned* line) {
  long long at = me() * 4096LL, end = min(at + 4096, size); if (at >= size) return;
  int n = ends[me()] - counts[me()];
  for (; at + 8 <= end; at += 8) {
    u64 w = *(const u64*)(text + at) ^ 0x0A0A0A0A0A0A0A0AULL;
    for (u64 found = ~(((w & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL) | w | 0x7F7F7F7F7F7F7F7FULL); found; found &= found - 1) line[n++] = at + ((__ffsll(found) - 1) >> 3);
  }
  for (; at < end; at++) if (text[at] == 10) line[n++] = at;
}
// the gate's quick test: is a stretch of k - 3 bases, at any fourth base, in the filter? The same filter and answers as may_share in wallaby/gate.py
__device__ __forceinline__ bool may_share(const u8* text, unsigned at, unsigned end, int k, const u64* sieve, int place) {
  u64 w = 0; int left = k - 3, top = 2 * left - 2; bool found = false;
  for (unsigned i = at; i < end; i++) {
    w = (w >> 2) | ((u64)((text[i] >> 1) & 3) << top);
    if (--left == 0) { u64 m = w * MIX, b = sieve[m >> place]; found |= (b >> ((m >> 18) & 63)) & (b >> ((m >> 24) & 63)) & (b >> ((m >> 30) & 63)) & 1; left = 4; }
  }
  return found;
}
extern "C" __global__ void screen(const u8* text, const unsigned* line, int reads, int k, const u64* sieve, int place, u8* hits) {
  int r = me(); if (r < reads) hits[r] = may_share(text, line[4 * r] + 1, line[4 * r + 1], k, sieve, place);
}
// and the whole gate: reads that pass are looked up again base by base, in the gate's own hash table
extern "C" __global__ void gate(const u8* text, const unsigned* line, int reads, int k, const u64* sieve, int place, const u64* table, int shift, u8* hits) {
  int r = me(); if (r >= reads) return;
  unsigned at = line[4 * r] + 1, end = line[4 * r + 1]; int known = 0; u64 w = 0, last = (1ULL << (64 - shift)) - 1; bool hit = false;
  if (may_share(text, at, end, k, sieve, place)) for (unsigned i = at; i < end && !hit; i++) {
    u8 c = text[i] & 0xDF; if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { known = 0; continue; }
    w = (w >> 2) | ((u64)((c >> 1) & 3) << (2 * k - 2));
    if (++known >= k) for (u64 slot = w * MIX >> shift; table[slot] != ~0ULL && !hit; slot = (slot + 1) & last) hit = table[slot] == w;
  }
  hits[r] = hit;
}
"""


def card():
    """CuPy with a limit on its memory, and the kernels."""
    import cupy
    cupy.get_default_memory_pool().set_limit(size=int(CARD_GB * 1e9))
    return cupy, cupy.RawModule(code=KERNELS)


def finish_times(cupy, call, least=0.4, warm=0.6):
    """The median time of a piece of GPU work in seconds. An idle card runs at a low clock, so it is kept busy first."""
    stream, times, began = cupy.cuda.get_current_stream(), [], time.perf_counter()
    while (now := time.perf_counter()) - began < warm + least or len(times) < 3:
        call()
        stream.synchronize()
        if now - began >= warm:
            times.append(time.perf_counter() - now)
    return sorted(times)[len(times) // 2]


def lines_on_card(cupy, kernels, text, size):
    """Where the newlines of a text on the card are."""
    pieces = -(-size // 4096)
    counts = cupy.zeros(pieces, dtype=cupy.int32)
    grid = ((-(-pieces // 128),), (128,))
    kernels.get_function("count_lines")(*grid, (text, cupy.int64(size), counts))
    ends = cupy.cumsum(counts, dtype=cupy.int32)
    line = cupy.empty(int(ends[-1]), dtype=cupy.uint32)
    kernels.get_function("list_lines")(*grid, (text, cupy.int64(size), ends, counts, line))
    return line


@njit(nogil=True)
def screen_cpu(text, starts, first, last, k, sieve, mask, place, hits):
    """The gate's quick test for the reads from `first` to `last`."""
    base, tight = text.ctypes.data, np.empty(gate.HEAD // 32 + 2, dtype=np.uint64)
    for read in range(first, last):
        at = gate.next_newline(base, starts[read], len(text)) + 1
        end = gate.next_newline(base, at, len(text))
        hits[read] = gate.may_share(base, at, end - at, k, sieve, mask, place, tight)


def unpacked(path, most=None):
    """The text of a FASTQ file as an array with room after it, cut after `most` bytes at the end of a record."""
    texts, left = [], most or float("inf")
    for text, size in gate.blocks(path, queue.SimpleQueue()):
        texts.append(text[gate.HEAD:size].copy())
        left -= size - gate.HEAD
        if left <= 0:
            break
    whole = np.concatenate(texts)
    ends = np.flatnonzero(whole == 10)
    size = int(ends[len(ends) // 4 * 4 - 1]) + 1
    return np.concatenate([whole[:size], np.zeros(64, dtype=np.uint8)]), size, ends[:len(ends) // 4 * 4]


def screen(options):
    """The gate's quick test for libraries of growing size, on the CPU and on the GPU, with the same filter and the same answers.

    The filters hold random bits, as many as the gate sets with a word of 64 bits for each k-mer.
    """
    cupy, kernels = card()
    text, size, ends = unpacked(options.reads, 128 << 20)
    reads, bases = len(ends) // 4, int((ends[1::4] - ends[0::4] - 1).sum())
    starts, hits = np.concatenate([[0], ends[3::4] + 1])[:reads], np.empty(reads, dtype=np.uint8)
    stream = cupy.cuda.get_current_stream()
    pinned = np.frombuffer(cupy.cuda.alloc_pinned_memory(len(text)), dtype=np.uint8, count=len(text))
    pinned[:] = text
    device, flags = cupy.empty(len(text), dtype=cupy.uint8), cupy.empty(reads, dtype=cupy.uint8)
    back = np.frombuffer(cupy.cuda.alloc_pinned_memory(reads), dtype=np.uint8, count=reads)
    up = finish_times(cupy, lambda: device.data.copy_from_host_async(pinned.ctypes.data, len(text), stream))
    slow = finish_times(cupy, lambda: device.data.copy_from_host(text.ctypes.data, len(text)))
    line = lines_on_card(cupy, kernels, device, size)
    assert bool((line == cupy.asarray(ends)).all())
    found = finish_times(cupy, lambda: lines_on_card(cupy, kernels, device, size))
    down = finish_times(cupy, lambda: flags.data.copy_to_host_async(back.ctypes.data, reads, stream))
    print(f"{reads:,} reads, {bases / 1e6:.0f} million bases, {size / 1e6:.0f} MB of text; {load()}")
    print(f"copy to the card {size / up / 1e9:.1f} GB/s from pinned memory, {size / slow / 1e9:.1f} from ordinary; "
          f"find the lines {size / found / 1e9:.0f} GB/s; flags back in {down * 1e3:.2f} ms")
    print("thousand million bases a second; 'end to end' adds the copy to the card, the lines and the flags")
    print(f"{'filter':>8} {'k-mers':>8} {'k':>3} {'CPU 1':>7} {'CPU 8':>7} {'GPU':>8} {'GPU end to end':>15} {'end to end / CPU 8':>19}  same answers")
    grid, work = ((-(-reads // 256),), (256,)), kernels.get_function("screen")
    rng = np.random.default_rng(1)
    with ThreadPoolExecutor(8) as pool:
        for power in options.powers:
            sieve, place = np.empty(1 << power - 6, dtype=np.uint64), np.uint64(70 - power)
            k = pipeline.auto_seed(len(sieve) / 2)  # each base of a library starts two k-mers, one on each strand
            mask = np.uint64((1 << 2 * (k - 3)) - 1)
            for piece in np.array_split(sieve, max(1, len(sieve) >> 22)):
                piece[:] = functools.reduce(np.bitwise_and, (rng.integers(0, 2 ** 64, len(piece), dtype=np.uint64) for _ in range(5)))  # one bit in 32

            def on_cpu(threads):
                cuts = np.linspace(0, reads, 8 * threads + 1).astype(int)
                began = time.perf_counter()
                run = (lambda i: screen_cpu(text, starts, cuts[i], cuts[i + 1], k, sieve, mask, place, hits))
                list(pool.map(run, range(8 * threads)) if threads > 1 else map(run, range(8)))
                return time.perf_counter() - began

            began = time.time()
            one, eight = (sorted(on_cpu(threads) for _ in range(9))[2] for threads in (1, 8))
            there = cupy.asarray(sieve)
            alone = finish_times(cupy, lambda: work(*grid, (device, line, cupy.int32(reads), cupy.int32(k), there, cupy.int32(int(place)), flags)))
            same = bool((flags.get() == hits).all())
            whole = up + found + alone + down
            print(f"{(1 << power - 3) / 2 ** 20:>5.4g} MB {len(sieve) / 1e6:>7.3g}M {k:>3} {bases / one / 1e9:>7.2f} {bases / eight / 1e9:>7.2f} {bases / alone / 1e9:>8.1f} "
                  f"{bases / whole / 1e9:>15.1f} {eight / whole:>19.1f}  {same}   {load(began)}", flush=True)
            del there, sieve
            cupy.get_default_memory_pool().free_all_blocks()


class GzipOptions(ctypes.Structure):
    """nvcompBatchedGzipDecompressOpts_t of nvCOMP 6.1."""
    _fields_ = [("backend", ctypes.c_int), ("algorithm", ctypes.c_int), ("sort", ctypes.c_int), ("reserved", ctypes.c_char * 52)]


def gunzip_on_card(cupy, packed, sizes_in, sizes_out, algorithm):
    """Unpacks gzip members that lie on the card one after the other, each from a multiple of 8 bytes. Returns the text and a function that does it again."""
    import nvidia.libnvcomp as home
    library = ctypes.CDLL(next(iter(Path(next(iter(home.__path__))).rglob("libnvcomp.so.*"))))
    size, pointer = ctypes.c_size_t, ctypes.c_void_p
    library.nvcompBatchedGzipDecompressGetTempSize.argtypes = [size, size, GzipOptions, ctypes.POINTER(size), size, pointer]
    library.nvcompBatchedGzipDecompressAsync.argtypes = [pointer, pointer, pointer, pointer, size, pointer, size, pointer, GzipOptions, pointer, pointer]
    stream, members, options, need = cupy.cuda.get_current_stream(), len(sizes_in), GzipOptions(0, algorithm, 0, b""), size()

    def places(sizes, base):
        room = (np.asarray(sizes, dtype=np.uint64) + np.uint64(7)) // np.uint64(8) * np.uint64(8)
        return cupy.asarray(np.concatenate([[0], np.cumsum(room)[:-1]]).astype(np.uint64) + np.uint64(base)), int(room.sum())

    out = cupy.empty(places(sizes_out, 0)[1] + 64, dtype=cupy.uint8)
    lengths = [cupy.asarray(np.asarray(each, dtype=np.uint64)) for each in (sizes_in, sizes_out)]
    sources, targets = places(sizes_in, packed.data.ptr)[0], places(sizes_out, out.data.ptr)[0]
    got, status = cupy.zeros(members, dtype=cupy.uint64), cupy.full(members, -1, dtype=cupy.int32)
    code = library.nvcompBatchedGzipDecompressGetTempSize(members, max(sizes_out), options, ctypes.byref(need), sum(sizes_out), stream.ptr)
    if code:
        raise RuntimeError(f"nvCOMP refuses: status {code}")
    scratch = cupy.empty(max(8, need.value), dtype=cupy.uint8)

    def work():
        code = library.nvcompBatchedGzipDecompressAsync(sources.data.ptr, lengths[0].data.ptr, lengths[1].data.ptr, got.data.ptr, members,
                                                        scratch.data.ptr, need.value, targets.data.ptr, options, status.data.ptr, stream.ptr)
        assert code == 0, f"nvCOMP: status {code}"

    work()
    stream.synchronize()
    if not (bool((status == 0).all()) and bool((got == lengths[1]).all())):
        raise RuntimeError("nvCOMP could not unpack the file")
    return out, work


def card_gate(options):
    """The whole gate on the GPU, from the gzip files to a flag for each pair, step by step and in one go."""
    cupy, kernels = card()
    stream, donor, look = cupy.cuda.get_current_stream(), gate.Donor(options.donor, seed(options.donor)), kernels.get_function("gate")
    known = (cupy.int32(donor.k), cupy.asarray(donor.sieve), cupy.int32(int(donor.place)), cupy.asarray(donor.table), cupy.int32(int(donor.shift)))
    print(f"{options.donor}: {len(donor.kmers):,} stretches of {donor.k} bases")
    room = 64 << 20
    pinned = np.frombuffer(cupy.cuda.alloc_pinned_memory(room), dtype=np.uint8, count=room)

    def send(path, there):
        with open(path, "rb", buffering=0) as file:
            at = 0
            while used := file.readinto(pinned):
                (there.data + at).copy_from_host_async(pinned.ctypes.data, used, stream)
                stream.synchronize()
                at += used

    def flags_of(text, line, hits):
        look((-(-len(hits) // 256),), (256,), (text, line, cupy.int32(len(hits)), *known, hits))

    flags, seconds = [], 0
    for path in options.mates:
        size_in = os.path.getsize(path)
        with open(path, "rb") as file:
            file.seek(-4, 2)
            size = int.from_bytes(file.read(4), "little")  # the length that a gzip file gives at its end, for one member below 4 GB
        there = cupy.empty((size_in + 7) // 8 * 8, dtype=cupy.uint8)
        up = finish_times(cupy, lambda: send(path, there))
        text, again = gunzip_on_card(cupy, there, [size_in], [size], 1)
        unpacking = finish_times(cupy, again, warm=1)
        line = lines_on_card(cupy, kernels, text, size)
        found = finish_times(cupy, lambda: lines_on_card(cupy, kernels, text, size))
        hits = cupy.empty(len(line) // 4, dtype=cupy.uint8)
        looking = finish_times(cupy, lambda: flags_of(text, line, hits))

        def all_of_it():
            send(path, there)
            again()
            flags_of(text, lines_on_card(cupy, kernels, text, size), hits)
            hits.get()

        whole = finish_times(cupy, all_of_it, least=2)
        seconds += whole
        flags.append(hits.get().astype(bool))
        same, at, target = True, 0, np.empty(16 << 20, dtype=np.uint8)
        with open(path, "rb", buffering=0) as file:
            source = gate.Gzip(file, target[:0])
            while used := source.readinto(target):
                same &= bool((cupy.asarray(target[:used]) == text[at:at + used]).all())
                at += used
        print(f"{Path(path).name}: {size_in / 1e6:.0f} MB, {size / 1e6:.0f} MB unpacked, {len(hits):,} reads\n"
              f"  file to card {up * 1e3:.0f} ms, unpack {unpacking * 1e3:.0f} ms ({size / unpacking / 1e9:.2f} GB/s of text), find the lines {found * 1e3:.1f} ms, "
              f"look up {looking * 1e3:.1f} ms; in one go {whole * 1e3:.0f} ms\n"
              f"  text the same as ISA-L's: {same and at == size}; {cupy.get_default_memory_pool().total_bytes() / 1e9:.2f} GB of the card's memory; {load()}", flush=True)
        del text, there, line, hits, again
        cupy.get_default_memory_pool().free_all_blocks()
    print(f"both mates {seconds:.2f} s; pairs kept: {int((flags[0] | flags[1]).sum()):,}")


def gunzip(options):
    """Gzip files on the GPU: one member as archives serve them, and the same text in blocks of 64 KB, as BGZF has it."""
    cupy, _ = card()
    for path in options.files:
        packed = np.fromfile(path, dtype=np.uint8)
        size = int(packed[-4:].view(np.uint32)[0])
        there = cupy.asarray(np.concatenate([packed, np.zeros(-len(packed) % 8, dtype=np.uint8)]))
        _, again = gunzip_on_card(cupy, there, [len(packed)], [size], 1)
        seconds = finish_times(cupy, again, warm=1)
        print(f"{Path(path).name}: one member, {len(packed) / 1e6:.0f} MB to {size / 1e6:.0f} MB in {seconds * 1e3:.0f} ms, {size / seconds / 1e9:.2f} GB/s of text", flush=True)
        del there, again, _
        cupy.get_default_memory_pool().free_all_blocks()
        text = unpacked(path, 512 << 20)[0].tobytes()
        with ThreadPoolExecutor(8) as pool:
            blocks = list(pool.map(lambda at: zlib.compress(text[at:at + 65280], 6, 31), range(0, len(text), 65280)))
        joined = b"".join(each + bytes(-len(each) % 8) for each in blocks)
        there, sizes = cupy.asarray(np.frombuffer(joined, dtype=np.uint8)), [len(text[at:at + 65280]) for at in range(0, len(text), 65280)]
        out, again = gunzip_on_card(cupy, there, [len(each) for each in blocks], sizes, 0)
        seconds = finish_times(cupy, again)
        same = bool((out[:len(text) // 65280 * 65280] == cupy.asarray(np.frombuffer(text, dtype=np.uint8))[:len(text) // 65280 * 65280]).all())
        print(f"{Path(path).name}: {len(blocks):,} members of 64 KB, {len(text) / 1e6:.0f} MB of text in {seconds * 1e3:.0f} ms, {len(text) / seconds / 1e9:.1f} GB/s; same text {same}; {load()}", flush=True)
        del there, out, again
        cupy.get_default_memory_pool().free_all_blocks()


def main(argv=None):
    global HOST_LOG
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--host-log", help="the file that tools/host-sampler.ps1 is writing")
    commands = parser.add_subparsers(dest="command", required=True)
    each = commands.add_parser("data", help="make reads to measure on")
    each.add_argument("folder")
    each.add_argument("--pairs", type=int, default=4_000_000)
    each.set_defaults(run=data)
    each = commands.add_parser("exact", help="compare the scan with and without the gate on simulated samples")
    each.add_argument("simulations", nargs="+", help="folders written by `wallaby simulate`")
    each.add_argument("--donor", help="scan for this donor, or library of donors, instead of the simulation's own")
    each.add_argument("--aligner", choices=["bwa-mem2", "bwa"], default="bwa-mem2", help="aligner for the donor")
    each.add_argument("--gated-aligner", choices=["bwa-mem2", "bwa"], help="another one for the scan behind the gate")
    each.add_argument("--work", help="folder to keep the files in")
    each.set_defaults(run=exact)
    each = commands.add_parser("human", help="both scans on reads drawn from a human genome, with no donor in them")
    each.add_argument("genome", help="FASTA file of the human genome, packed or not")
    each.add_argument("folder", help="folder for the reads, which are made once, and all other files")
    each.add_argument("--donor", nargs="+", required=True)
    each.add_argument("--pairs", type=int, default=4_000_000)
    each.add_argument("--gate-only", action="store_true", help="leave the classic scan out")
    each.set_defaults(run=human)
    each = commands.add_parser("unpack", help="what gzip programs cost")
    each.add_argument("files", nargs="+")
    each.add_argument("--only", nargs="+", help="programs to measure, by how their names begin")
    each.add_argument("--repeats", type=int, default=3)
    each.set_defaults(run=unpack)
    each = commands.add_parser("speed", help="the classic scan, the scan with the gate, and bbduk")
    each.add_argument("mates", nargs=2)
    each.add_argument("--donor", required=True)
    each.add_argument("--circular", action="store_true", help="the donor's ends are joined")
    each.add_argument("--aligner", choices=["bwa-mem2", "bwa"], default="bwa-mem2", help="the classic scan's aligner; behind the gate it is bwa, as in the pipeline")
    each.add_argument("--threads", type=int, nargs="+", default=[4, 8])
    each.add_argument("--bbduk", help="path of bbduk.sh, to compare it")
    each.add_argument("--work", help="folder for the files made on the way")
    each.set_defaults(run=speed)
    each = commands.add_parser("model", help="hours for a cohort, by the speed of the line")
    for name, value, help_text in (("samples", 30, "samples"), ("pairs", 300, "million pairs in each"), ("gigabytes", 60, "GB to download for each"),
                                   ("cores", 16, "cores of the CPU"), ("classic", 45.0, "CPU seconds of the classic scan per million pairs"),
                                   ("gated", 1.4, "CPU seconds of the scan with the gate per million pairs"), ("once", 6.0, "CPU seconds of fastp's first look at a sample"),
                                   ("after", 600.0, "CPU seconds a sample after the scan"), ("efficiency", 0.94, "share of the line that carries data")):
        each.add_argument(f"--{name}", type=type(value), default=value, help=help_text)
    each.add_argument("--lines", type=int, nargs="+", default=[100, 1000, 2500], help="megabits a second")
    each.set_defaults(run=model)
    each = commands.add_parser("screen", help="the gate's look-ups on the CPU and the GPU, by the size of the library (needs CuPy)")
    each.add_argument("reads", help="a FASTQ file")
    each.add_argument("--powers", type=int, nargs="+", default=[21, 23, 25, 27, 28, 29, 30, 31, 32, 33, 34], help="filter sizes, as powers of 2 bits")
    each.set_defaults(run=screen)
    each = commands.add_parser("card-gate", help="the gate on the GPU (needs CuPy and nvCOMP)")
    each.add_argument("mates", nargs=2, help="gzip files of one member below 4 GB of text")
    each.add_argument("--donor", required=True)
    each.set_defaults(run=card_gate)
    each = commands.add_parser("gunzip", help="gzip on the GPU (needs CuPy and nvCOMP)")
    each.add_argument("files", nargs="+")
    each.set_defaults(run=gunzip)
    options = parser.parse_args(argv)
    HOST_LOG = options.host_log
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
