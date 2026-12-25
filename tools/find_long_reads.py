"""Finds orthogonal PacBio HiFi / Oxford Nanopore (ONT) long-read runs in ENA for top candidate insertions.

Usage:
    python3.14 tools/find_long_reads.py outputs/virus_wgs/out/results.json --out outputs/virus_wgs/out/long_reads.json
    python3.14 tools/find_long_reads.py --studies PRJNA752995 PRJNA814425
"""
import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

FIELDS = "run_accession,study_accession,sample_accession,instrument_platform,instrument_model,library_strategy,library_layout,fastq_bytes,read_count,description"


def query_long_reads(study):
    q = f'study_accession="{study}" AND (instrument_platform="OXFORD_NANOPORE" OR instrument_platform="PACBIO_SMRT")'
    params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "json", "limit": 50})
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("results", nargs="?", help="Optional results.json to extract studies of top C+P hits")
    parser.add_argument("--studies", nargs="*", default=[], help="Explicit BioProject accessions")
    parser.add_argument("--top", type=int, default=20, help="Top transfers from results.json to inspect")
    parser.add_argument("--out", default="", help="Optional output JSON path")
    args = parser.parse_args(argv)

    studies = list(dict.fromkeys(args.studies))
    if args.results:
        doc = json.loads(Path(args.results).read_text(encoding="utf-8"))
        by_sample = {s["name"]: s.get("study", "") for s in doc.get("samples", [])}
        for t in doc.get("transfers", [])[:args.top]:
            if t.get("tier", 9) > 2:
                continue
            for s in t.get("samples", []):
                st = by_sample.get(s, "")
                if st and st not in studies:
                    studies.append(st)

    if not studies:
        parser.error("No studies provided or found in results.json")

    found = {}
    for study in studies:
        try:
            runs = query_long_reads(study)
            if runs:
                found[study] = runs
                print(f"{study}: {len(runs)} long-read run(s)", file=sys.stderr)
            else:
                print(f"{study}: none", file=sys.stderr)
        except Exception as exc:
            print(f"{study}: query error: {exc}", file=sys.stderr)
        time.sleep(0.2)

    out_obj = {"studies_queried": studies, "studies_with_long_reads": len(found), "runs_by_study": found}
    if args.out:
        Path(args.out).write_text(json.dumps(out_obj, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {args.out}")
    else:
        print(json.dumps(out_obj, indent=2))


if __name__ == "__main__":
    main()
