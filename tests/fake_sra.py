"""Stands in for fastq-dump and sra-stat in tests, with a made-up "SRA file": a JSON file that says where its reads come from.

    {"spots": N}                          N spots made up on the spot, each a pair of 30 bases, named ACCESSION.spot/1 and /2
    {"r1": "a.fastq.gz", "r2": "b.fastq.gz"}   the reads of two real files, in their order
    "singles": [3, 9]                     spots (counted from 1) that have only one read, which fastq-dump --split-3 writes to ACCESSION.fastq
    "fail_from": 450                      a slice that reaches this spot or beyond fails with exit code 3
    "claimed": 990                        what sra-stat says the file holds, when that is not the truth
    "drop": 2                             spots a slice says it read but did not write
    "refs": ["NC_1.1"]                    an aligned run: sra-stat lists these references as remote, and fastq-dump fails unless they are next to the file
    "refs_unreachable": true              the references cannot be fetched
    "local_refs": ["NC_9.1"]              references that are held locally and are not to be fetched
"""
import json
import os
import random
import stat
import sys
from pathlib import Path

LENGTH = 30

DUMP = r'''#!{python}
import gzip, json, os, sys
args = sys.argv[1:]
first, last, out, path = 1, None, None, args[-1]
i = 0
while i < len(args) - 1:
    if args[i] == "-N": first = int(args[i + 1]); i += 2
    elif args[i] == "-X": last = int(args[i + 1]); i += 2
    elif args[i] == "-O": out = args[i + 1]; i += 2
    else: i += 1
spec = json.load(open(path))
accession = os.path.basename(path).split(".")[0]
for reference in spec.get("refs", []):  # an aligned run cannot be read without its references, next to the file
    if not os.path.exists(os.path.join(os.path.dirname(path), reference)):
        sys.stderr.write("fake fastq-dump: binary large object corrupt while reading binary large object - Error reading reference " + reference + "\n")
        sys.exit(3)
fail = spec.get("fail_from")
if fail and first <= fail and (last is None or last >= fail):
    sys.stderr.write("fake fastq-dump: cannot decode this part of the file\n")
    sys.exit(3)
singles = set(spec.get("singles", []))
os.makedirs(out, exist_ok=True)

def spots():
    if "r1" in spec:
        with gzip.open(spec["r1"], "rt") as one, gzip.open(spec["r2"], "rt") as two:
            number = 0
            while True:
                head = [one.readline() for _ in range(4)]
                tail = [two.readline() for _ in range(4)]
                if not head[0]:
                    return
                number += 1
                yield number, "".join(head), "".join(tail)
    else:
        import random
        for number in range(1, spec["spots"] + 1):
            rng = random.Random(number)
            seq = lambda: "".join(rng.choice("ACGT") for _ in range({length}))
            yield number, f"@{{accession}}.{{number}}/1\n{{seq()}}\n+\n{{'I' * {length}}}\n", f"@{{accession}}.{{number}}/2\n{{seq()}}\n+\n{{'I' * {length}}}\n"

read = written = 0
files = {{}}

def put(key, name, text):
    if key not in files:  # opened once: opening a file in "w" mode empties it
        files[key] = open(f"{{out}}/{{name}}", "w")
    files[key].write(text)

for number, a, b in spots():
    if number < first or (last is not None and number > last):
        continue
    read += 1
    if number in singles:
        put("s", f"{{accession}}.fastq", a)
    else:
        put(1, f"{{accession}}_1.fastq", a)
        put(2, f"{{accession}}_2.fastq", b)
    written += 1
for each in files.values():
    each.close()
written -= spec.get("drop", 0) if read else 0
sys.stdout.write(f"Read {{read}} spots for {{path}}\nWritten {{written}} spots for {{path}}\n")  # the real fastq-dump says this on its standard output
'''

STAT = r'''#!{python}
import json, sys
path = sys.argv[-1]
spec = json.load(open(path))
if spec.get("stat_fails"):
    sys.stderr.write("fake sra-stat: cannot read this file\n")
    sys.exit(1)
spots = spec.get("claimed") or spec.get("spots")
if spots is None:
    import gzip
    with gzip.open(spec["r1"], "rt") as handle:
        spots = sum(1 for _ in handle) // 4
print('<?xml version="1.0"?>')
print(f'<Run accession="{{path}}" spot_count="{{spots}}" base_count="{{spots * 2 * {length}}}" base_count_bio="{{spots * 2 * {length}}}" cmp_base_count="1">')
print("  <AlignInfo>")
host = "unreachable.invalid" if spec.get("refs_unreachable") else "example.invalid"
for name in spec.get("refs", []):
    print(f'    <Ref seqId="{{name}}" name="1" circular="false" local="remote" path="https://{{host}}/traces/refseq/{{name}}"/>')
for name in spec.get("local_refs", []):
    print(f'    <Ref seqId="{{name}}" name="2" circular="false" local="/somewhere/{{name}}" path="/somewhere/{{name}}"/>')
print("  </AlignInfo>")
print("</Run>")
'''

ARIA = r'''#!{python}
import os, sys
args = sys.argv[1:]
assert "-i" in args, "the fake aria2c only does lists"
lines = open(args[args.index("-i") + 1]).read().splitlines()
jobs, url = [], None
for line in lines:
    if line.startswith("  out="): jobs[-1]["out"] = line[6:]
    elif line.startswith("  dir="): jobs[-1]["dir"] = line[6:]
    elif line.strip():
        jobs.append({{"url": line.strip()}})
for job in jobs:
    if "unreachable" in job["url"]:
        sys.stderr.write("fake aria2c: could not connect to " + job["url"] + "\n")
        sys.exit(1)
for job in jobs:
    out = os.path.join(job["dir"], job["out"])
    open(out, "w").write("reference")
    if os.path.exists(out + ".aria2"):
        os.unlink(out + ".aria2")
'''


def install(folder, monkeypatch):
    """Puts the two fake programs first on the PATH. Returns their folder."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for name, text in (("fastq-dump", DUMP), ("sra-stat", STAT), ("aria2c", ARIA)):
        path = folder / name
        path.write_text(text.format(python=sys.executable, length=LENGTH))
        path.chmod(path.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{folder}{os.pathsep}{os.environ['PATH']}")
    return folder


def make_sra(folder, accession="SRRFAKE", **spec):
    """Writes the made-up SRA file and returns its path."""
    path = Path(folder) / f"{accession}.sra"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(spec))
    return path


def expected(accession, spots, mate, skip=()):
    """The text a mate's pipe must carry for a made-up file: every spot that is not in `skip` (the single reads), in order."""
    parts = []
    for number in range(1, spots + 1):
        if number in skip:
            continue
        rng = random.Random(number)
        one = "".join(rng.choice("ACGT") for _ in range(LENGTH))
        two = "".join(rng.choice("ACGT") for _ in range(LENGTH))
        parts.append(f"@{accession}.{number}/{mate}\n{one if mate == 1 else two}\n+\n{'I' * LENGTH}\n")
    return "".join(parts)
