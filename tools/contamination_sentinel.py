"""CLI for organism-flank contamination sentinel: scans background/unmapped reads against marker FASTAs.

Usage:
    python3.14 tools/contamination_sentinel.py --markers mouse:data/ref_genomes/transposons/nonhuman_tes.fa vector:data/ref_genomes/vectors/UniVec_Core.fa --reads sample_unmapped.fq.gz
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from wallaby.sentinel import build_index, scan_reads  # noqa: E402


def _read_fasta_seqs(path):
    open_fn = gzip.open if str(path).endswith(".gz") else open
    seqs, cur = [], []
    with open_fn(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def _read_fastq_seqs(path):
    open_fn = gzip.open if str(path).endswith(".gz") else open
    with open_fn(path, "rt", encoding="utf-8", errors="replace") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if seq:
                yield seq


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--markers", nargs="+", required=True, help="SPECIES:FASTA pairs")
    parser.add_argument("--reads", required=True, help="FASTQ(.gz) of unmapped/background reads")
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--max-reads", type=int, default=50_000)
    parser.add_argument("--stride", type=int, default=2)
    parser.add_argument("--out", default="")
    args = parser.parse_args(argv)

    species_seqs = {}
    for spec in args.markers:
        species, _, path = spec.partition(":")
        species_seqs.setdefault(species, []).extend(_read_fasta_seqs(path))
    index = build_index(species_seqs, k=args.k, stride=args.stride)
    rep = scan_reads(_read_fastq_seqs(args.reads), index, k=args.k, max_reads=args.max_reads)
    text = json.dumps(rep, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
