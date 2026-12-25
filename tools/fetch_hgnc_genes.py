"""Downloads HGNC complete gene set and writes a compact lookup JSON.gz for hover pop-overs.

    python3.14 tools/fetch_hgnc_genes.py [--out data/annotation/hgnc_genes.json.gz]
"""
import argparse
import csv
import gzip
import io
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"


def main(argv=None):
    parser = argparse.ArgumentParser(prog="fetch_hgnc_genes")
    parser.add_argument("--out", default="data/annotation/hgnc_genes.json.gz")
    parser.add_argument("--url", default=HGNC_URL)
    args = parser.parse_args(argv)

    out_path = ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")

    print(f"Downloading {args.url} ...", file=sys.stderr, flush=True)
    req = urllib.request.Request(args.url, headers={"User-Agent": "wallaby/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw = resp.read().decode("utf-8", errors="replace")

    reader = csv.DictReader(io.StringIO(raw), delimiter="\t")
    index = {}
    approved = 0
    for row in reader:
        if row.get("status") != "Approved":
            continue
        symbol = (row.get("symbol") or "").strip()
        if not symbol:
            continue
        approved += 1
        entry = {}
        name = (row.get("name") or "").strip()
        if name:
            entry["name"] = name
        ltype = (row.get("locus_type") or row.get("locus_group") or "").strip()
        if ltype:
            entry["type"] = ltype
        loc = (row.get("location") or "").strip()
        if loc:
            entry["location"] = loc
        group = (row.get("gene_group") or "").strip()
        if group:
            # gene_group can contain pipe-separated families; keep the first two cleanly
            groups = [g.strip() for g in group.strip('"').split("|") if g.strip()]
            entry["group"] = ", ".join(groups[:2])[:120]
        ncbi = (row.get("entrez_id") or "").strip()
        if ncbi:
            entry["ncbi"] = ncbi
        ens = (row.get("ensembl_gene_id") or "").strip()
        if ens:
            entry["ensembl"] = ens
        index[symbol] = entry
        if ens and ens not in index:
            index[ens] = entry

    with gzip.open(tmp_path, "wt", encoding="utf-8", compresslevel=6) as dst:
        json.dump(index, dst, separators=(",", ":"))
    tmp_path.replace(out_path)
    print(f"Wrote {approved:,} approved HGNC genes ({len(index):,} keys) to {out_path} ({out_path.stat().st_size / 1e6:.2f} MB)", file=sys.stderr, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
