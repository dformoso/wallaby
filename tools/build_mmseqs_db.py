"""Builds the multi-kingdom nucleotide MMseqs2 target DB (`data/mmseqs2_db/wallaby_nt`).

Combines:
  * NCBI RefSeq Viral (`viral.1.1.genomic.fna.gz`, cached under `sources/`) -> `VIRAL|<acc>`
  * `data/ref_genomes/screen_v3/donors.unmasked.fa` -> `V3|<id>`
  * `data/ref_genomes/screen_v4_addon/donors.unmasked.fa` -> `V4ADDON|<id>`
  * `data/ref_genomes/sentinel/sentinel_markers.fa` -> `SENTINEL_<bucket>|<acc>`
  * `chrM` from `data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` -> `HUMAN_SELF|chrM`

Builds the MMseqs2 nucleotide DB via Docker (`wallaby-mmseqs2:local createdb --dbtype 2`)
and deletes the intermediate combined FASTA while keeping the cached RefSeq viral tarball.
"""
import argparse
import gzip
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VIRAL_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.1.genomic.fna.gz"


def _copy_fasta_prefixed(src_path, out_fh, prefix, seen, gz=False, keep_only=None):
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if gz else (lambda p: open(p, encoding="utf-8", errors="replace"))
    count = 0
    bases = 0
    writing = False
    with opener(src_path) as fh:
        for line in fh:
            if line.startswith(">"):
                token = line[1:].strip().split()[0]
                if keep_only is not None and token not in keep_only:
                    writing = False
                    continue
                new_id = token if (not prefix or token.startswith(prefix)) else f"{prefix}{token}"
                if new_id in seen:
                    writing = False
                    continue
                seen.add(new_id)
                out_fh.write(f">{new_id}\n")
                count += 1
                writing = True
            elif writing:
                s = line.strip()
                if s:
                    out_fh.write(s + "\n")
                    bases += len(s)
    return count, bases


def download_viral(dest):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000_000:
        print(f"Using cached {dest} ({dest.stat().st_size:,} bytes)", flush=True)
        return dest
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    print(f"Downloading {VIRAL_URL} -> {dest} ...", flush=True)
    req = urllib.request.Request(VIRAL_URL, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)
    print(f"Downloaded {dest.stat().st_size:,} bytes", flush=True)
    return dest


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_mmseqs_db")
    parser.add_argument("--out-dir", default="data/mmseqs2_db")
    parser.add_argument("--image", default="wallaby-mmseqs2:local")
    parser.add_argument("--skip-docker", action="store_true", help="only write combined wallaby_nt.fna")
    parser.add_argument("--keep-fna", action="store_true", help="keep intermediate wallaby_nt.fna after createdb")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    viral_gz = download_viral(out_dir / "sources" / "viral.1.1.genomic.fna.gz")

    v3_fa = ROOT / "data/ref_genomes/screen_v3/donors.unmasked.fa"
    v4_fa = ROOT / "data/ref_genomes/screen_v4_addon/donors.unmasked.fa"
    sent_fa = ROOT / "data/ref_genomes/sentinel/sentinel_markers.fa"
    human_gz = ROOT / "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz"
    for req_p in (v3_fa, v4_fa, sent_fa, human_gz):
        if not req_p.exists():
            raise SystemExit(f"Required input missing: {req_p}")

    combined = out_dir / "wallaby_nt.fna"
    seen = set()
    stats = {}
    with open(combined, "w", encoding="utf-8", newline="\n") as out_fh:
        stats["viral_refseq"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(viral_gz, out_fh, "VIRAL|", seen, gz=True)))
        stats["screen_v3"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(v3_fa, out_fh, "V3|", seen)))
        stats["screen_v4_addon"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(v4_fa, out_fh, "V4ADDON|", seen)))
        stats["sentinel"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(sent_fa, out_fh, "", seen)))
        stats["human_chrM"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(human_gz, out_fh, "HUMAN_SELF|", seen, gz=True, keep_only={"chrM"})))

    total_rec = sum(v["records"] for v in stats.values())
    total_bp = sum(v["bases"] for v in stats.values())
    summary = {"db": str(out_dir / "wallaby_nt"), "total_records": total_rec, "total_bases": total_bp, "sources": stats}
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Combined FASTA: {total_rec:,} records, {total_bp:,} bases -> {combined} ({combined.stat().st_size:,} bytes)", flush=True)

    if args.skip_docker:
        return 0

    mount = f"{out_dir.as_posix()}:/db"
    cmd = ["docker", "run", "--rm", "-v", mount, args.image, "createdb", "/db/wallaby_nt.fna", "/db/wallaby_nt", "--dbtype", "2"]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    if not args.keep_fna:
        combined.unlink(missing_ok=True)
    print(f"Built MMseqs2 nucleotide DB at {out_dir / 'wallaby_nt'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
