#!/usr/bin/env python
"""Is anything of the donor library in the human genome?

    python tools/check_human.py LIBRARY.fa HUMAN.fa[.gz] [--human-index BWA_PREFIX] [--out report.json] [--threads 8]

Two ways round, both with bwa and the engine's own settings (the seed it chooses for a library of this size, a lowest score of 20):

  genome -> library   every window of the human genome is cut out as a read and aligned to the library. A window that aligns is a stretch of a library
                      sequence that the human genome has too, so a read from it would be taken for the library's in every sample.
  library -> genome   every window of every library sequence is aligned to the human genome (given its bwa index with --human-index). The share of a
                      sequence's windows that align is how much of it "is found" in the human genome.

An alignment counts as found when it covers at least --min-aligned bases (35) with at most --max-mismatch (10%) of them wrong. Shorter ones happen by chance in a
library of this size, and the report says how many to expect. The check passes when nothing is found; the exit status is 0 then, and 1 otherwise.
"""
import argparse
import gzip
import json
import re
import subprocess
import sys
import tempfile
import threading
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from wallaby.pipeline import Settings, auto_seed  # noqa: E402

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
BLOCK = 20000  # windows written to the aligner at a time


def read_fasta(path):
    """(name, sequence in capitals as bytes) of each record of a FASTA file, plain or gzipped."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name, lines = None, []
    with opener(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(lines).upper()
                name, lines = line[1:].split()[0].decode(), []
            else:
                lines.append(line.strip())
    if name is not None:
        yield name, b"".join(lines).upper()


def windows(sequence, size, step):
    """(start, window) along a sequence, leaving out windows that are more than a tenth unknown."""
    for start in range(0, len(sequence) - size + 1, step):
        window = sequence[start:start + size]
        if window.count(b"N") * 10 <= size:
            yield start, window


def parse(line):
    """A hit from a SAM line: window name, the sequence it aligned to, where, bases aligned, bases wrong, score."""
    fields = line.rstrip("\n").split("\t")
    aligned = sum(int(count) for count, op in CIGAR.findall(fields[5]) if op in "M=X")
    span = sum(int(count) for count, op in CIGAR.findall(fields[5]) if op in "MDN=X")  # bases of the target it covers
    tags = {tag[:2]: tag[5:] for tag in fields[11:]}
    name, _, start = fields[0].rpartition(":")
    return {"window": name, "start": int(start), "target": fields[2], "at": int(fields[3]), "span": span, "aligned": aligned,
            "wrong": int(tags.get("NM", 0)), "score": int(tags.get("AS", 0)), "reverse": bool(int(fields[1]) & 16)}


def align(source, index, threads, score, seed):
    """Aligns (name, sequence) windows given by `source` to a bwa index; returns the hits and how many windows were aligned."""
    command = ["bwa", "mem", "-t", str(threads), "-T", str(score), "-v", "1"] + (["-k", str(seed)] if seed else []) + [str(index), "/dev/stdin"]
    bwa = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    view = subprocess.Popen(["samtools", "view", "-F", "4", "-"], stdin=bwa.stdout, stdout=subprocess.PIPE, text=True)
    bwa.stdout.close()
    hits = []
    reader = threading.Thread(target=lambda: hits.extend(parse(line) for line in view.stdout), daemon=True)
    reader.start()
    count, block = 0, []
    quality = None
    for name, start, window in source:
        quality = quality if quality and len(quality) == len(window) else b"I" * len(window)
        block.append(b"@%s:%d\n%s\n+\n%s\n" % (name.encode(), start, window, quality))
        count += 1
        if len(block) >= BLOCK:
            bwa.stdin.write(b"".join(block))
            block = []
    bwa.stdin.write(b"".join(block))
    bwa.stdin.close()
    bwa.wait()
    reader.join()
    view.wait()
    if bwa.returncode:
        raise SystemExit(f"bwa stopped with status {bwa.returncode}")
    return hits, count


def regions(hits, size):
    """Hits on neighbouring windows of one sequence joined into regions: where in the windowed genome, and where in what it aligned to."""
    ordered = sorted(hits, key=lambda hit: (hit["window"], hit["start"]))
    joined = []
    for hit in ordered:
        last = joined[-1] if joined else None
        if last and last["window"] == hit["window"] and last["target"] == hit["target"] and hit["start"] - last["end"] <= size:
            last.update(end=hit["start"] + size, windows=last["windows"] + 1, aligned=last["aligned"] + hit["aligned"],
                        best=max(last["best"], hit["score"]), at=min(last["at"], hit["at"]), to=max(last["to"], hit["at"] + hit["aligned"]))
        else:
            joined.append({"window": hit["window"], "start": hit["start"], "end": hit["start"] + size, "target": hit["target"], "windows": 1,
                           "aligned": hit["aligned"], "best": hit["score"], "at": hit["at"], "to": hit["at"] + hit["aligned"]})
    return joined


def found(hits, minimum, wrong):
    return [hit for hit in hits if hit["aligned"] >= minimum and hit["wrong"] <= hit["aligned"] * wrong]


def spans_found(report_hits):
    """{target name: [(start, end)]} 0-based, end exclusive, of the stretches of the library that the human genome was found to have, joined where they touch."""
    found_spans = defaultdict(list)
    for hit in report_hits:
        found_spans[hit["target"]].append((hit["at"] - 1, hit["at"] - 1 + hit["span"]))
    joined = {}
    for name, each in found_spans.items():
        each.sort()
        merged = [list(each[0])]
        for start, end in each[1:]:
            if start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        joined[name] = [tuple(piece) for piece in merged]
    return joined


def chance(windows_checked, size, library_bases, minimum):
    """How many windows would align to the library by chance with an exact match of `minimum` bases: windows x places in a window x both strands x chance of one place."""
    return windows_checked * (size - minimum + 1) * 2 * library_bases / 4.0 ** minimum


def check(library, human, human_index=None, threads=8, size=150, step=150, minimum=35, wrong=0.1, score=None, seed=None, log=print, genome=True):
    """Both directions (with `genome` false, only library -> genome, which needs `human_index`). Returns the report as a dictionary."""
    began = time.time()
    records = list(read_fasta(library))
    bases = sum(len(sequence) for _, sequence in records)
    seed = seed or auto_seed(bases)
    score = score if score is not None else Settings.donor_score  # the default of the engine
    report = {"library": str(library), "sequences": len(records), "bases": bases, "human": str(human), "window": size, "step": step,
              "seed": seed, "score": score, "min_aligned": minimum, "max_wrong_share": wrong}
    hits, count = [], 0
    with tempfile.TemporaryDirectory() as scratch:
        if genome:
            fasta = Path(scratch) / "library.fa"
            fasta.write_text("".join(f">{name}\n{sequence.decode()}\n" for name, sequence in records))
            subprocess.run(["bwa", "index", "-p", str(Path(scratch) / "library"), str(fasta)], check=True, capture_output=True)
            log(f"genome -> library: cutting the human genome into windows of {size} bases every {step}, and aligning them to {len(records)} sequences ({bases:,} bases)")

            def genome_windows():
                for name, sequence in read_fasta(human):
                    for start, window in windows(sequence, size, step):
                        yield name, start, window

            hits, count = align(genome_windows(), Path(scratch) / "library", threads, score, seed)
    strong = found(hits, minimum, wrong)
    by_target = defaultdict(list)
    for hit in strong:
        by_target[hit["target"]].append(hit)
    report["found_spans"] = {name: [list(piece) for piece in pieces] for name, pieces in spans_found(strong).items()}
    report["genome_to_library"] = {
        "windows": count, "aligned_at_all": len(hits), "found": len(strong),
        "by_chance_expected": round(chance(count, size, bases, minimum), 4),
        "sequences": [{"name": name, "windows": len(each), "regions": regions(each, size)[:20]}
                      for name, each in sorted(by_target.items(), key=lambda item: -len(item[1]))]}
    log(f"  {count:,} windows, {len(hits):,} aligned at the lowest score, {len(strong):,} found (at least {minimum} bases, at most {wrong:.0%} wrong; "
        f"{report['genome_to_library']['by_chance_expected']} expected by chance)")
    if human_index:
        log(f"library -> genome: aligning every window of the library to the human genome ({human_index})")

        def library_windows():
            for name, sequence in records:
                for start, window in windows(sequence, size, max(1, step // 2)):
                    yield name, start, window

        hits, count = align(library_windows(), human_index, threads, 30, None)
        strong = found(hits, minimum, wrong)
        tested = defaultdict(int)
        for name, sequence in records:
            tested[name] = sum(1 for _ in windows(sequence, size, max(1, step // 2)))
        by_window = defaultdict(list)
        for hit in strong:
            by_window[hit["window"]].append(hit)
        report["library_to_genome"] = {
            "windows": count, "found": len(strong),
            "sequences": [{"name": name, "windows": tested[name], "found": len({hit["start"] for hit in by_window.get(name, [])}),
                           "share": round(len({hit["start"] for hit in by_window.get(name, [])}) / max(1, tested[name]), 4),
                           "human": [{"at": f'{hit["target"]}:{hit["at"]}', "aligned": hit["aligned"], "wrong": hit["wrong"]}
                                     for hit in by_window.get(name, [])[:5]]} for name, _ in records]}
        log(f"  {count:,} windows of the library, {len({(hit['window'], hit['start']) for hit in strong}):,} of them found in the human genome")
    report["passed"] = not report["genome_to_library"]["found"] and not report.get("library_to_genome", {}).get("found")
    report["seconds"] = round(time.time() - began)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("library")
    parser.add_argument("human")
    parser.add_argument("--human-index", help="the bwa index (prefix) of the human genome, to check the other way round as well")
    parser.add_argument("--out", default=str(ROOT / "outputs" / "human-check.json"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--library-only", action="store_true", help="only every window of the library against the genome (needs --human-index)")
    parser.add_argument("--window", type=int, default=150)
    parser.add_argument("--step", type=int, default=150)
    parser.add_argument("--min-aligned", type=int, default=35)
    parser.add_argument("--max-mismatch", type=float, default=0.1)
    options = parser.parse_args(argv)
    if options.library_only and not options.human_index:
        parser.error("--library-only needs --human-index")
    report = check(options.library, options.human, options.human_index, options.threads, options.window, options.step, options.min_aligned,
                   options.max_mismatch, genome=not options.library_only)
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text(json.dumps(report, indent=1))
    ones = report["genome_to_library"]["sequences"]
    if report["passed"]:
        print(f"PASSED: no window of the human genome aligns to the library, and no part of the library aligns to the human genome ({report['seconds']} s). {options.out}")
    else:
        print("FOUND IN THE HUMAN GENOME:")
        for each in ones[:30]:
            first = each["regions"][0]
            print(f"  {each['name']}: {each['windows']} windows, for example {first['window']}:{first['start']:,}-{first['end']:,} on {first['target']}:{first['at']:,}-{first['to']:,}")
        for each in report.get("library_to_genome", {}).get("sequences", []):
            if each["found"]:
                print(f"  {each['name']}: {each['found']} of {each['windows']} windows ({each['share']:.0%}) align to the human genome")
        print(options.out)
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
