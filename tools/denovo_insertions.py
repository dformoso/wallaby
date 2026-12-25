"""CLI for library-free de novo insertion-first discovery from a recipient BAM.

Usage (inside engine container with pysam):
    python3 tools/denovo_insertions.py sample.sorted.bam --classify data/ref_genomes/screen_v2/donors.fa --out denovo.json
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from wallaby.denovo import build_classifier_index, discover_from_bam  # noqa: E402


def _read_fasta(path):
    open_fn = gzip.open if str(path).endswith(".gz") else open
    recs, name, parts = {}, None, []
    with open_fn(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    recs[name] = "".join(parts)
                name = line[1:].strip().split()[0]
                parts = []
            else:
                parts.append(line.strip())
    if name:
        recs[name] = "".join(parts)
    return recs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("bam", help="Coordinate-sorted recipient BAM")
    parser.add_argument("--classify", nargs="*", default=[], help="FASTA files to classify assembled contigs against")
    parser.add_argument("--min-clip", type=int, default=15)
    parser.add_argument("--min-reads", type=int, default=3)
    parser.add_argument("--max-gap", type=int, default=30)
    parser.add_argument("--region", default=None)
    parser.add_argument("--out", default="")
    args = parser.parse_args(argv)

    index = None
    if args.classify:
        labeled = {}
        for fa in args.classify:
            labeled.update(_read_fasta(fa))
        index = build_classifier_index(labeled, k=21)
    sites = discover_from_bam(args.bam, classifier_index=index, min_clip=args.min_clip,
                              min_reads=args.min_reads, max_gap=args.max_gap, region=args.region)
    text = json.dumps({"bam": args.bam, "sites": len(sites), "candidates": sites}, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
