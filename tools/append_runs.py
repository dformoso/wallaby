"""Appends the [[runs]] blocks of one dataset file to another, leaving out accessions that the target has already.
This is how the keep-going runner keeps ONE dataset, so that every genome is on one results page.

    python3.14 tools/append_runs.py datasets/lgt_ageing.toml datasets/queue_lgt/q001.toml"""
import re
import sys
from pathlib import Path

target, source = Path(sys.argv[1]), Path(sys.argv[2])
have = set(re.findall(r'(?m)^accession = "(\w+)"', target.read_text(encoding="utf-8")))
blocks = re.findall(r"(?ms)^\[\[runs\]\].*?(?=^\[\[runs\]\]|\Z)", source.read_text(encoding="utf-8"))
new = [block.rstrip() + "\n" for block in blocks if (m := re.search(r'(?m)^accession = "(\w+)"', block)) and m[1] not in have]
if new:
    with target.open("a", encoding="utf-8", newline="\n") as file:
        file.write("\n" + "\n".join(new))
print(f"{len(new)} runs appended to {target.name} ({len(blocks) - len(new)} were there already)")
