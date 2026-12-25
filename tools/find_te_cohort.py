"""Builds an age-stratified, primary-tissue, human WGS cohort for transposon HGT screening.

Uses ENA Portal API (paired-end Illumina human WGS, tax_eq(9606), configurable FASTQ GB and base_count bounds)
plus NCBI BioSample XML to annotate real donor age, sex, tissue, cell line, and disease.
Prioritizes primary tissues over immortalized cell lines, caps runs per BioProject for independence,
and writes staged batches of 25 runs under datasets/queue_te/ plus a combined summary JSON.

Usage:
    python3.14 tools/find_te_cohort.py --target 300 --out datasets/queue_te --seed-toml datasets/virus_wgs.toml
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
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_sample_metadata import fetch_biosamples, merge_record  # noqa: E402

BLOCKLIST = {"ERR3242037"}  # known fastq-dump 3.4.1 segfault accession
READS_CACHE_DIR = Path("outputs/.reads/transposon_hgt_300")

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
    ("normal", "cohort"),
    ("normal", "biobank"),
    ("normal", "trio"),
    ("normal", "reference"),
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
    ("biopsy", "somatic"),
    ("biopsy", "pancreas"),
    ("biopsy", "stomach"),
    ("biopsy", "ovarian"),
    ("biopsy", "esophageal"),
    ("tumor", "hepatocellular"),
    ("tumor", "gastric"),
    ("tumor", "colorectal"),
    ("tumor", "lymphoma"),
    ("tumor", "melanoma"),
    ("tumor", "glioblastoma"),
    ("tumor", "leukemia"),
    ("tumor", "carcinoma"),
    ("tumor", "sarcoma"),
    ("tumor", "myeloma"),
    ("tumor", "glioma"),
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


def ena_query(word, limit=400, min_bases=0):
    q = f'{BASE} AND study_title="*{word}*"'
    if min_bases > 0:
        q += f" AND base_count>={int(min_bases)}"
    params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "tsv", "limit": limit})
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return list(csv.DictReader(io.StringIO(resp.read().decode("utf-8", "replace")), delimiter="\t"))


def ena_query_accessions(accessions, batch_size=25):
    out = {}
    uniq = sorted({a for a in accessions if a})
    for i in range(0, len(uniq), batch_size):
        chunk = uniq[i:i + batch_size]
        q = " OR ".join(f'run_accession="{acc}"' for acc in chunk)
        params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "tsv"})
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                for row in csv.DictReader(io.StringIO(resp.read().decode("utf-8", "replace")), delimiter="\t"):
                    if row.get("run_accession"):
                        out[row["run_accession"]] = row
        except Exception as exc:
            print(f"  seed ENA lookup warning ({chunk[0]}..): {exc}", file=sys.stderr)
        time.sleep(0.15)
    return out


def cached_sra_accessions(cache_dir=READS_CACHE_DIR):
    if not cache_dir.exists():
        return set()
    return {p.name for p in cache_dir.iterdir() if p.is_dir() and (p / f"{p.name}.sra").exists()}


def is_cell_line(row):
    if (row.get("cell_line") or "").strip():
        return True
    blob = " ".join(str(row.get(k) or "") for k in ("study_title", "sample_title", "description")).lower()
    return any(w in blob for w in CELL_LINE_WORDS)


def toml_escape(val):
    return str(val).replace("\\", "\\\\").replace('"', '\\"').replace("\r", " ").replace("\n", " ")


def write_batch_toml(path, runs):
    lines = ["# Auto-generated deep-only transposon HGT WGS cohort batch (tools/find_te_cohort.py)"]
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
    parser.add_argument("--min-bases", type=int, default=5_000_000_000, help="Minimum base_count (e.g. 80000000000 for ~26x human WGS)")
    parser.add_argument("--max-bases", type=int, default=0, help="Optional maximum base_count (0 = unlimited)")
    parser.add_argument("--target-bases", type=int, default=105_000_000_000, help="Preferred base_count (~34x) when selecting deep runs")
    parser.add_argument("--seed-min-bases", type=int, default=0, help="Filter seed-toml runs by ENA base_count (>= value)")
    parser.add_argument("--max-seed", type=int, default=0, help="Optional cap on seed runs kept (0 = keep all passing)")
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--seed-toml", default="datasets/virus_wgs.toml")
    parser.add_argument("--out", default="datasets/queue_te")
    parser.add_argument("--meta-out", default="datasets/te_cohort_metadata.json")
    parser.add_argument("--merge-into", default="", help="Optional existing metadata JSON to merge enriched entries into")
    parser.add_argument("--skip-biosample", action="store_true", help="Skip NCBI BioSample enrichment (faster)")
    args = parser.parse_args(argv)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    seed_runs = []
    seen_acc, seen_sample, per_study = set(), set(), Counter()
    chosen_ena = {}
    min_b, max_b = int(args.min_gb * 1e9), int(args.max_gb * 1e9)
    cached = cached_sra_accessions()

    if args.seed_toml and Path(args.seed_toml).exists():
        data = tomllib.loads(Path(args.seed_toml).read_text(encoding="utf-8"))
        raw_seeds = [r for r in data.get("runs", []) if r.get("accession") and r.get("accession") not in BLOCKLIST]
        seed_ena = ena_query_accessions([r["accession"] for r in raw_seeds]) if args.seed_min_bases > 0 else {}
        passing = []
        seen_raw = set()
        for r in raw_seeds:
            acc = r["accession"]
            if acc in seen_raw:
                continue
            seen_raw.add(acc)
            er = seed_ena.get(acc)
            bc = int((er or {}).get("base_count") or 0)
            sz = fastq_size((er or {}).get("fastq_bytes")) or int(r.get("bytes") or 0)
            if args.seed_min_bases > 0:
                if bc > 0 and bc < args.seed_min_bases:
                    continue
                if bc == 0 and sz < min_b:
                    continue
                if args.max_bases > 0 and bc > args.max_bases:
                    continue
            st = r.get("study") or (er or {}).get("study_accession") or ""
            note = r.get("note", "")
            if bc > 0 and f"~{bc / 3.1e9:.0f}x" not in note:
                note = f"{note} | ~{bc / 3.1e9:.0f}x ({bc / 1e9:.0f} Gb)"
            item = {
                "accession": acc, "study": st, "bytes": sz, "base_count": bc,
                "pairs": r.get("pairs", 0), "note": note, "bucket": "seed_control",
                "_cached": acc in cached, "_er": er,
                "_virus": note.split(":", 1)[0].strip().lower() if ":" in note else st,
            }
            passing.append(item)

        if args.max_seed > 0 and len(passing) > args.max_seed:
            # Prefer already-cached deep controls first, then diverse virus/study positive controls (<=2 per BioProject).
            def _seed_rank(x):
                v = x["_virus"]
                known = 0 if "[known_sites_published]" in x["note"] else (1 if "bcbl" in x["note"].lower() or "hiv" in x["note"].lower() else 2)
                return (0 if x["_cached"] else 1, known, abs((x["base_count"] or args.target_bases) - args.target_bases))

            ordered = sorted(passing, key=_seed_rank)
            picked = []
            seed_study_cnt = Counter()
            seed_virus_cnt = Counter()
            # First pass: take cached + 1 per virus / <=2 per study
            for pass_num in (0, 1):
                for item in ordered:
                    if len(picked) >= args.max_seed or item["accession"] in seen_acc:
                        continue
                    st = item["study"]
                    if not item["_cached"] and st and seed_study_cnt[st] >= 2:
                        continue
                    if pass_num == 0 and not item["_cached"] and seed_virus_cnt[item["_virus"]] >= 2:
                        continue
                    seen_acc.add(item["accession"])
                    seed_study_cnt[st] += 1
                    seed_virus_cnt[item["_virus"]] += 1
                    picked.append(item)
            passing = picked
        else:
            for item in passing:
                seen_acc.add(item["accession"])

        for item in passing:
            er = item.pop("_er", None)
            item.pop("_cached", None)
            item.pop("_virus", None)
            per_study[item["study"]] += 1
            if er:
                chosen_ena[item["accession"]] = er
                if er.get("sample_accession"):
                    seen_sample.add(er["sample_accession"])
            seed_runs.append(item)
    n_cached_seed = sum(r["accession"] in cached for r in seed_runs)
    print(f"Seeded {len(seed_runs)} verified control/virus runs from {args.seed_toml}"
          f"{f' (cached: {n_cached_seed})' if seed_runs else ''}", file=sys.stderr)

    # Collect ENA candidates
    pool = {}  # sample_acc -> candidate
    deep_mode = args.min_bases >= 50_000_000_000
    for bucket, word in QUERIES:
        try:
            rows = ena_query(word, limit=args.per_query, min_bases=args.min_bases)
        except Exception as exc:
            print(f"  query {word!r}: {exc}", file=sys.stderr)
            continue
        added = 0
        for row in rows:
            acc = row.get("run_accession", "")
            sz = fastq_size(row.get("fastq_bytes"))
            bc = int(row.get("base_count") or 0)
            if not acc or acc in seen_acc or acc in BLOCKLIST or not (min_b <= sz <= max_b) or bc < args.min_bases:
                continue
            if args.max_bases > 0 and bc > args.max_bases:
                continue
            sample_key = row.get("sample_accession") or acc
            if sample_key in seen_sample or sample_key in pool:
                continue
            cl = is_cell_line(row)
            if deep_mode:
                # Primary tissues near ~target_bases (~34x) first instead of preferring tiny low-pass files
                b_rank = 0 if bucket in ("aging", "normal", "healthy", "blood", "biopsy") else (1 if bucket == "tumor" else 2)
                score = (1 if cl else 0, b_rank, abs(bc - args.target_bases))
            else:
                score = (1 if cl else 0, 0 if bucket in ("aging", "normal", "healthy", "blood", "biopsy") else 1, sz)
            pool[sample_key] = (score, bucket, word, sz, bc, row, cl)
            added += 1
        print(f"  [{bucket}] {word!r}: {len(rows)} rows, +{added} unique candidates (pool={len(pool)})", file=sys.stderr)
        time.sleep(0.15)

    # Select up to target - len(seed_runs), enforcing per-study diversity cap
    need = max(0, args.target - len(seed_runs))
    chosen = []
    for _, bucket, word, sz, bc, row, cl in sorted(pool.values(), key=lambda x: x[0]):
        if len(chosen) >= need:
            break
        st = row.get("study_accession") or ""
        if st and per_study[st] >= args.per_study:
            continue
        acc = row["run_accession"]
        seen_acc.add(acc)
        per_study[st] += 1
        chosen_ena[acc] = row
        depth_x = bc / 3.1e9
        note = f'{bucket} ({word}{", cell-line" if cl else ", primary"}): {(row.get("study_title") or "")[:100]} | ~{depth_x:.0f}x ({bc / 1e9:.0f} Gb, {sz / 1e9:.1f} GB)'
        chosen.append({
            "accession": acc, "study": st, "bytes": sz, "base_count": bc,
            "note": note, "bucket": bucket, "cell_line_flag": cl,
        })

    print(f"Selected {len(chosen)} new runs across {len(per_study)} BioProjects ({sum(not r['cell_line_flag'] for r in chosen)} primary, {sum(r['cell_line_flag'] for r in chosen)} cell-line)", file=sys.stderr)

    # Optional BioSample metadata enrichment for real age/sex/tissue/disease
    all_runs = seed_runs + chosen
    if not args.skip_biosample and all_runs:
        bs_accs = [chosen_ena[r["accession"]].get("sample_accession", "") for r in all_runs if r["accession"] in chosen_ena]
        print(f"Fetching BioSample attributes for {len(set(bs_accs))} samples...", file=sys.stderr)
        bs = fetch_biosamples(bs_accs)
        merged = {}
        for r in all_runs:
            acc = r["accession"]
            er = chosen_ena.get(acc)
            rec = merge_record(acc, er, bs.get((er or {}).get("sample_accession", "")), {"study": r["study"], "note": r["note"]})
            bc = int(r.get("base_count") or (er or {}).get("base_count") or 0)
            sz = int(r.get("bytes") or fastq_size((er or {}).get("fastq_bytes")) or 0)
            if bc > 0:
                rec["base_count"] = bc
                rec["estimated_depth_x"] = round(bc / 3.1e9, 1)
            if sz > 0:
                rec["fastq_bytes"] = sz
            merged[acc] = rec
        # Include existing sample_metadata.json entries when not overwriting
        old_meta_p = Path("datasets/sample_metadata.json")
        old_meta = json.loads(old_meta_p.read_text(encoding="utf-8")) if old_meta_p.exists() else {}
        out_meta = dict(merged)
        for k, v in old_meta.items():
            out_meta.setdefault(k, v)
        Path(args.meta_out).write_text(json.dumps(out_meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        ages = sum(bool(v.get("donor_age")) for v in out_meta.values())
        print(f"Wrote {args.meta_out}: {len(out_meta)} samples ({ages} with cleaned donor_age)", file=sys.stderr)
        if args.merge_into:
            dest_p = Path(args.merge_into)
            dest = json.loads(dest_p.read_text(encoding="utf-8")) if dest_p.exists() else {}
            dest.update(merged)
            dest_p.write_text(json.dumps(dest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            d_ages = sum(bool(v.get("donor_age")) for v in dest.values())
            print(f"Merged into {dest_p}: {len(dest)} total samples ({d_ages} with cleaned donor_age)", file=sys.stderr)

    # Write staged batch TOMLs under out_dir
    for old_f in out_dir.glob("te_*.toml"):
        old_f.unlink()
    total_gb = sum(r.get("bytes", 0) for r in all_runs) / 1e9
    for idx in range(0, len(all_runs), args.batch_size):
        bnum = idx // args.batch_size + 1
        write_batch_toml(out_dir / f"te_{bnum:03d}.toml", all_runs[idx:idx + args.batch_size])
    n_batches = (len(all_runs) + args.batch_size - 1) // args.batch_size
    print(f"Wrote {n_batches} batches ({len(all_runs)} runs, ~{total_gb / 1000:.2f} TB FASTQ total across {len(per_study)} BioProjects) to {out_dir}")


if __name__ == "__main__":
    main()
