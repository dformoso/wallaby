"""Finds more public human whole-genome runs that may carry an integrated virus, with the ENA portal API (no model, no cost), and writes them as queue files.
Runs already in a dataset file or in the queue are left out; one run for each biological sample (the largest under 60 GB, at least 1 GB).

    python3.14 tools/find_wgs.py [--out datasets/queue] [--max 100] [--per-term 400] [--terms 8] [--dry]

tools/keep-going.ps1 calls it when the queue is empty. The studies are found by words in their title (a coarse net: the engine screens every sample against all
79 donors anyway, and a sample without a virus costs only its download)."""
import argparse
import csv
import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_queue import LIMIT, fastq_size, used_accessions, write_batches  # noqa: E402

# (words searched in the study title), most promising first
TERMS = [
    ["HPV", "papillomavirus", "cervical cancer", "cervical carcinoma", "HeLa", "SiHa", "CaSki"],
    ["hepatitis B", "HBV", "hepatocellular", "HepG2", "Hep3B"],
    ["HTLV", "adult T-cell", "T-cell leukemia"],
    ["Epstein-Barr", "EBV", "nasopharyngeal", "Burkitt", "lymphoblastoid"],
    ["Kaposi", "KSHV", "HHV-8", "primary effusion"],
    ["HHV-6", "herpesvirus 6", "adenovirus", "SV40", "polyomavirus", "Merkel cell"],
    ["head and neck", "oropharyngeal", "tonsil", "anal cancer", "vulvar"],
    ["HIV", "immunodeficiency virus", "latent reservoir", "proviral"],
]
BASE = 'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606)'
FIELDS = "run_accession,study_accession,sample_accession,study_title,sample_alias,base_count,fastq_bytes"


def ena(word, limit):
    query = f'{BASE} AND study_title="*{word}*"'
    url = "https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode({"result": "read_run", "query": query, "fields": FIELDS, "format": "tsv", "limit": limit})
    with urllib.request.urlopen(url, timeout=90) as response:
        return list(csv.DictReader(io.StringIO(response.read().decode("utf-8")), delimiter="\t"))


def main():
    ask = argparse.ArgumentParser()
    ask.add_argument("--out", default="datasets/queue")
    ask.add_argument("--max", type=int, default=100)
    ask.add_argument("--per-term", type=int, default=400)
    ask.add_argument("--terms", type=int, default=len(TERMS), help="use only the first this many groups of words")
    ask.add_argument("--dry", action="store_true")
    arguments = ask.parse_args()
    known = used_accessions()
    best = {}  # sample -> (priority, size, row)
    for priority, words in enumerate(TERMS[:arguments.terms]):
        for word in words:
            try:
                rows = ena(word, arguments.per_term)
            except Exception as error:  # a slow or refused query must not end the search
                print(f"  {word!r}: {error}")
                continue
            kept = 0
            for row in rows:
                size = fastq_size(row.get("fastq_bytes"))
                if row["run_accession"] in known or not 1e9 <= size <= LIMIT or int(row.get("base_count") or 0) < 2e9:
                    continue
                key = row["sample_accession"] or row["run_accession"]
                if key not in best or (priority, -size) < (best[key][0], -best[key][1]):
                    best[key] = (priority, size, row, word)
                    kept += 1
            print(f"  {word!r}: {len(rows)} runs, {kept} new samples kept")
    ranked = sorted(best.values(), key=lambda item: (item[0], item[1]))[:arguments.max]
    runs = [{"accession": row["run_accession"], "study": row["study_accession"], "bytes": size,
             "note": f'ENA search "{word}": {row["study_title"][:120]} | {row["sample_alias"][:40]} | {size / 1e9:.1f} GB'}
            for _, size, row, word in ranked]
    print(f"{len(runs)} new samples found")
    if runs:
        write_batches(runs, dry=arguments.dry, out=Path(arguments.out))


if __name__ == "__main__":
    main()
