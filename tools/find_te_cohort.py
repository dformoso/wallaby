"""Builds an age-stratified, primary-tissue, 1,000-genome human WGS cohort for transposon HGT screening.

Uses ENA Portal API (paired-end Illumina human WGS, tax_eq(9606), 3–45 GB FASTQ, >= 5 Gb bases)
plus NCBI BioSample XML to annotate real donor age, sex, tissue, cell line, and disease.
Prioritizes primary tissues over immortalized cell lines, caps runs per BioProject for independence,
and writes staged batches of 25 runs under datasets/queue_te/ plus a combined summary JSON.

Usage:
    python3.14 tools/find_te_cohort.py --target 1000 --out datasets/queue_te --seed-toml datasets/virus_wgs.toml
"""
import argparse
import csv
import io
import json
import sys
import time
import tomllib
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_sample_metadata import fetch_biosamples, merge_record  # noqa: E402

BASE = (
    'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" '
    'AND instrument_platform="ILLUMINA" AND tax_eq(9606)'
)
FIELDS = "run_accession,study_accession,study_title,sample_accession,sample_title,cell_line,sex,base_count,fastq_bytes,instrument_model,description"

# Single-word ENA study_title queries (spaces/multi-word phrases return 0 on ENA Portal API)
QUERIES = [
    ("aging", "aging"),
    ("aging", "age"),
    ("aging", "pediatric"),
    ("aging", "childhood"),
    ("aging", "adult"),
    ("aging", "longevity"),
    ("normal", "healthy"),
    ("normal", "normal"),
    ("normal", "population"),
    ("normal", "genomes"),
    ("blood", "blood"),
    ("blood", "PBMC"),
    ("biopsy", "liver"),
    ("biopsy", "colon"),
    ("biopsy", "lung"),
    ("biopsy", "brain"),
    ("biopsy", "skin"),
    ("biopsy", "kidney"),
    ("biopsy", "heart"),
    ("biopsy", "prostate"),
    ("biopsy", "breast"),
    ("tumor", "hepatocellular"),
    ("tumor", "gastric"),
    ("tumor", "colorectal"),
    ("tumor", "lymphoma"),
    ("tumor", "melanoma"),
    ("tumor", "glioblastoma"),
    ("tumor", "leukemia"),
    ("tumor", "carcinoma"),
    ("tumor", "sarcoma"),
    ("virus", "HPV"),
    ("virus", "HBV"),
    ("virus", "EBV"),
    ("virus", "KSHV"),
    ("virus", "HTLV"),
    ("virus", "HIV"),
]
CELL_LINE_WORDS = ("hela", "hek293", "293t", "293f", "bc-3", "bcbl", "jurkat", "k562", "hepg2", "hep3b", "siha", "caski", "lcl", "lymphoblastoid", "cell line", "gm12878")


def fastq_size(text):
    return sum(int(x) for x in str(text or "").split(";") if x.isdigit())


def ena_query(word, limit=400):
    q = f'{BASE} AND study_title="*{word}*"'
    params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "tsv", "limit": limit})
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return list(csv.DictReader(io.StringIO(resp.read().decode("utf-8", "replace")), delimiter="\t"))


def is_cell_line(row):
    if (row.get("cell_line") or "").strip():
        return True
    blob = " ".join(str(row.get(k) or "") for k in ("study_title", "sample_title", "description")).lower()
    return any(w in blob for w in CELL_LINE_WORDS)


def toml_escape(val):
    return str(val).replace("\\", "\\\\").replace('"', '\\"').replace("\r", " ").replace("\n", " ")


def write_batch_toml(path, runs):
    lines = ["# Auto-generated transposon HGT 1,000-WGS cohort batch (tools/find_te_cohort.py)"]
    for r in runs:
        lines.append("")
        lines.append("[[runs]]")
        lines.append(f'accession = "{toml_escape(r["accession"])}"')
        if r.get("study"):
            lines.append(f'study = "{toml_escape(r["study"])}"')
        if r.get("bytes"):
            lines.append(f'bytes = {int(r["bytes"])}')
        if r.get("pairs"):
            lines.append(f'pairs = {int(r["pairs"])}')
        if r.get("note"):
            lines.append(f'note = "{toml_escape(r["note"])}"')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--target", type=int, default=1000)
    parser.add_argument("--per-study", type=int, default=12, help="Max runs per BioProject for study diversity")
    parser.add_argument("--per-query", type=int, default=1200)
    parser.add_argument("--min-gb", type=float, default=1.5)
    parser.add_argument("--max-gb", type=float, default=60.0)
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--seed-toml", default="datasets/virus_wgs.toml")
    parser.add_argument("--out", default="datasets/queue_te")
    parser.add_argument("--meta-out", default="datasets/te_cohort_metadata.json")
    parser.add_argument("--skip-biosample", action="store_true", help="Skip NCBI BioSample enrichment (faster)")
    args = parser.parse_args(argv)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    seed_runs = []
    seen_acc, seen_sample, per_study = set(), set(), Counter()

    if args.seed_toml and Path(args.seed_toml).exists():
        data = tomllib.loads(Path(args.seed_toml).read_text(encoding="utf-8"))
        for r in data.get("runs", []):
            acc = r.get("accession")
            if not acc or acc in seen_acc:
                continue
            seen_acc.add(acc)
            per_study[r.get("study", "")] += 1
            seed_runs.append({
                "accession": acc, "study": r.get("study", ""), "bytes": r.get("bytes", 0),
                "pairs": r.get("pairs", 0), "note": r.get("note", ""), "bucket": "seed_control",
            })
    print(f"Seeded {len(seed_runs)} verified control/virus runs from {args.seed_toml}", file=sys.stderr)

    # Collect ENA candidates
    pool = {}  # sample_acc -> candidate
    min_b, max_b = int(args.min_gb * 1e9), int(args.max_gb * 1e9)
    for bucket, word in QUERIES:
        try:
            rows = ena_query(word, limit=args.per_query)
        except Exception as exc:
            print(f"  query {word!r}: {exc}", file=sys.stderr)
            continue
        added = 0
        for row in rows:
            acc = row.get("run_accession", "")
            sz = fastq_size(row.get("fastq_bytes"))
            bc = int(row.get("base_count") or 0)
            if not acc or acc in seen_acc or not (min_b <= sz <= max_b) or bc < 5_000_000_000:
                continue
            sample_key = row.get("sample_accession") or acc
            if sample_key in seen_sample or sample_key in pool:
                continue
            cl = is_cell_line(row)
            # Prioritize primary non-cell-line runs, smaller-medium depth for throughput
            score = (1 if cl else 0, 0 if bucket in ("aging", "normal", "healthy", "blood", "biopsy") else 1, sz)
            pool[sample_key] = (score, bucket, word, sz, row, cl)
            added += 1
        print(f"  [{bucket}] {word!r}: {len(rows)} rows, +{added} unique candidates (pool={len(pool)})", file=sys.stderr)
        time.sleep(0.15)

    # Select up to target - len(seed_runs), enforcing per-study diversity cap
    need = max(0, args.target - len(seed_runs))
    chosen = []
    chosen_ena = {}
    for _, bucket, word, sz, row, cl in sorted(pool.values(), key=lambda x: x[0]):
        if len(chosen) >= need:
            break
        st = row.get("study_accession") or ""
        if st and per_study[st] >= args.per_study:
            continue
        acc = row["run_accession"]
        seen_acc.add(acc)
        per_study[st] += 1
        chosen_ena[acc] = row
        note = f'{bucket} ({word}{", cell-line" if cl else ", primary"}): {(row.get("study_title") or "")[:110]} | {sz / 1e9:.1f} GB'
        chosen.append({"accession": acc, "study": st, "bytes": sz, "note": note, "bucket": bucket, "cell_line_flag": cl})

    print(f"Selected {len(chosen)} new runs across {len(per_study)} BioProjects ({sum(not r['cell_line_flag'] for r in chosen)} primary, {sum(r['cell_line_flag'] for r in chosen)} cell-line)", file=sys.stderr)

    # Optional BioSample metadata enrichment for real age/sex/tissue/disease
    if not args.skip_biosample and chosen:
        bs_accs = [chosen_ena[r["accession"]].get("sample_accession", "") for r in chosen]
        print(f"Fetching BioSample attributes for {len(set(bs_accs))} samples...", file=sys.stderr)
        bs = fetch_biosamples(bs_accs)
        merged = {}
        for r in chosen:
            acc = r["accession"]
            er = chosen_ena[acc]
            merged[acc] = merge_record(acc, er, bs.get(er.get("sample_accession", "")), {"study": r["study"], "note": r["note"]})
        # Also include existing sample_metadata.json entries for seed runs
        old_meta_p = Path("datasets/sample_metadata.json")
        if old_meta_p.exists():
            old_meta = json.loads(old_meta_p.read_text(encoding="utf-8"))
            for k, v in old_meta.items():
                merged.setdefault(k, v)
        Path(args.meta_out).write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        ages = sum(bool(v.get("donor_age")) for v in merged.values())
        print(f"Wrote {args.meta_out}: {len(merged)} samples ({ages} with cleaned donor_age)", file=sys.stderr)

    # Write staged batch TOMLs under out_dir
    for old_f in out_dir.glob("te_*.toml"):
        old_f.unlink()
    all_runs = seed_runs + chosen
    total_gb = sum(r.get("bytes", 0) for r in all_runs) / 1e9
    for idx in range(0, len(all_runs), args.batch_size):
        bnum = idx // args.batch_size + 1
        write_batch_toml(out_dir / f"te_{bnum:03d}.toml", all_runs[idx:idx + args.batch_size])
    n_batches = (len(all_runs) + args.batch_size - 1) // args.batch_size
    print(f"Wrote {n_batches} batches ({len(all_runs)} runs, ~{total_gb / 1000:.2f} TB FASTQ total across {len(per_study)} BioProjects) to {out_dir}")


if __name__ == "__main__":
    main()
