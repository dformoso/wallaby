"""Downloads UCSC hg38 RepeatMasker annotations and writes a compact TE-only BED.gz for non-reference filtering.

Keeps LINE, SINE, LTR, DNA, Retroposon (SVA), and RC (Helitron) elements. Writes 4-column sorted gzipped TSV:
    chrom\tstart\tend\trepClass/repFamily:repName

    python3.14 tools/fetch_rmsk_te.py [--out data/annotation/hg38.rmsk.te.bed.gz]
"""
import argparse
import gzip
import shutil
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RMSK_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"
TE_CLASSES = {"LINE", "SINE", "LTR", "DNA", "Retroposon", "RC"}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="fetch_rmsk_te")
    parser.add_argument("--out", default="data/annotation/hg38.rmsk.te.bed.gz")
    parser.add_argument("--url", default=RMSK_URL)
    args = parser.parse_args(argv)

    out_path = ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_gz = out_path.parent / "rmsk.txt.gz.tmp"
    out_tmp = out_path.with_suffix(out_path.suffix + ".tmp")

    print(f"Downloading {args.url} -> {tmp_gz} ...", file=sys.stderr, flush=True)
    req = urllib.request.Request(args.url, headers={"User-Agent": "wallaby/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(tmp_gz, "wb") as dst:
        shutil.copyfileobj(resp, dst, length=1 << 20)
    print(f"Downloaded {tmp_gz.stat().st_size / 1e6:.1f} MB; filtering TE classes {sorted(TE_CLASSES)} ...", file=sys.stderr, flush=True)

    rows = []
    total = 0
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="replace") as src:
        for line in src:
            total += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 13:
                continue
            # UCSC rmsk columns: bin, swScore, milliDiv, milliDel, milliIns, genoName, genoStart, genoEnd, genoLeft, strand, repName, repClass, repFamily
            rep_class = parts[11]
            if rep_class not in TE_CLASSES:
                continue
            chrom = parts[5]
            start = int(parts[6])
            end = int(parts[7])
            rep_name = parts[10]
            rep_family = parts[12] or rep_class
            rows.append((chrom, start, end, f"{rep_class}/{rep_family}:{rep_name}"))

    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    with gzip.open(out_tmp, "wt", encoding="utf-8", compresslevel=6) as dst:
        for chrom, start, end, label in rows:
            dst.write(f"{chrom}\t{start}\t{end}\t{label}\n")
    out_tmp.replace(out_path)
    tmp_gz.unlink(missing_ok=True)
    print(f"Wrote {len(rows):,} TE intervals (of {total:,} rmsk rows) to {out_path} ({out_path.stat().st_size / 1e6:.1f} MB)", file=sys.stderr, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
