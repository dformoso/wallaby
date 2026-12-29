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
import re
import sys
import time
import tomllib
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fetch_sample_metadata import fetch_biosamples, merge_record, parse_age_years  # noqa: E402

BLOCKLIST = {"ERR3242037"}  # known fastq-dump 3.4.1 segfault accession
READS_CACHE_DIR = Path("outputs/.reads/transposon_hgt_300")

BASE = (
    'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" '
    'AND instrument_platform="ILLUMINA" AND tax_eq(9606)'
)
FIELDS = (
    "run_accession,study_accession,study_title,sample_accession,sample_title,"
    "sample_description,cell_line,cell_type,tissue_type,disease,dev_stage,sex,"
    "base_count,fastq_bytes,instrument_model,description"
)

AGE_STRATA = [(0, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 70), (70, 80), (80, 116)]

# Targeted single-word ENA study_title queries boosting age extremes & primary tissues
AGE_QUERIES = [
    ("aging", "aging"),
    ("aging", "age"),
    ("aging", "older"),
    ("aging", "postmortem"),
    ("aging", "Alzheimer"),
    ("aging", "Parkinson"),
    ("aging", "longevity"),
    ("aging", "pediatric"),
    ("aging", "paediatric"),
    ("aging", "infant"),
    ("aging", "newborn"),
    ("aging", "neonatal"),
    ("aging", "childhood"),
    ("aging", "child"),
    ("aging", "children"),
    ("aging", "juvenile"),
    ("aging", "adolescent"),
    ("aging", "youth"),
    ("aging", "adult"),
    ("normal", "normal"),
    ("normal", "healthy"),
    ("blood", "blood"),
    ("blood", "PBMC"),
    ("biopsy", "brain"),
    ("biopsy", "liver"),
    ("biopsy", "colon"),
    ("biopsy", "lung"),
    ("biopsy", "prostate"),
    ("biopsy", "breast"),
    ("biopsy", "somatic"),
    ("tumor", "colorectal"),
    ("tumor", "leukemia"),
    ("tumor", "myeloma"),
    ("tumor", "carcinoma"),
    ("tumor", "melanoma"),
    ("tumor", "glioblastoma"),
    ("tumor", "gastric"),
    ("tumor", "lymphoma"),
    ("normal", "trio"),
    ("normal", "cohort"),
    ("normal", "genomes"),
]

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

EXCLUDE_SUBSTRINGS = (
    # Cell lines / LCLs / cultured / organoids / stem cells / reference lines
    "hela", "hek293", "293t", "293f", "293ft", "bc-3", "bcbl", "jurkat", "k562",
    "hepg2", "hep3b", "siha", "caski", "lymphoblastoid", "cell line", "cell-line",
    "gm12878", "coriell", "ebv-transformed", "ebv transformed", "immortalized",
    "induced pluripotent", "pluripotent stem", "embryonic stem", "mesenchymal stem",
    "organoid", "xenograft", "in vitro", "passage", "1000 genomes", "polaris hiseq",
    "genome-in-a-bottle", "giab", "na12878", "hg001", "hg002", "hg003", "hg004", "hg005",
    "cultured cell", "fibroblast line", "clonal line",
    "derived stem", "ex vivo", "fibroblast", "bowhead",
    # Ancient / archaeological DNA
    "ancient", "archaeolog", "archeolog", "paleogenom", "neolithic", "bronze age",
    "iron age", "medieval", "pleistocene", "holocene", "mummy", "skeletal", "skeleton",
    "burial", "antiquity", "radiocarbon", "colony of", "prehistoric",
    # Synthetic / spike-in / non-WGS-artifact
    "spike", "synthetic", "dna ladder", "titration", "reference material", "metagenom",
    "bisulfite", "methylome", "chip-seq", "atac-seq", "amplicon", "exome",
    # Single-cell / WGA
    "single-cell", "single cell", "single-neuron", "single neuron", "single-nucleus",
    "single nucleus", "whole genome amplification", "whole-genome amplification",
    "malbac", "dop-pcr",
    # Fetal / embryo / prenatal
    "fetal", "fetus", "foetal", "embryo", "placenta", "chorionic", "amniotic", "gestation",
)
EXCLUDE_REGEX = re.compile(r"\b(?:lcl|ipsc|pdx|adna|wga|mda|pta|na\d{5}|hg\d{5}|gm\d{5})\b", re.IGNORECASE)
TUMOR_WORDS = ("tumor", "tumour", "cancer", "carcinoma", "leukemia", "leukaemia", "lymphoma", "melanoma", "glioma", "glioblastoma", "sarcoma", "myeloma", "neoplasm", "metastatic", "adenocarcinoma")


def is_wga_record(ena_row, bs_row=None):
    parts = [ena_row.get(k) or "" for k in ("study_title", "sample_title", "sample_description", "description")]
    if bs_row:
        parts.extend(bs_row.get(k) or "" for k in ("biosample_title", "comment"))
    blob = " ".join(str(x) for x in parts if x).lower()
    return bool(re.search(r"\b(?:wga|mda|pta|malbac|whole[- ]genome amplification)\b", blob))


def exclusion_reason(ena_row, bs_row=None, include_clonal=False):
    """Returns a short rejection reason string if a candidate should be excluded, else None."""
    if (ena_row.get("cell_line") or "").strip():
        return "ena_cell_line"
    if bs_row and (bs_row.get("cell_line") or "").strip():
        return "bs_cell_line"
    parts = [
        ena_row.get(k) or ""
        for k in ("study_title", "sample_title", "sample_description", "description", "cell_line", "cell_type", "tissue_type", "disease", "dev_stage")
    ]
    if bs_row:
        parts.extend(bs_row.get(k) or "" for k in ("biosample_title", "comment", "tissue", "cell_line", "cell_type", "disease"))
    blob = " ".join(str(x) for x in parts if x).lower()
    clonal_allowed = {"organoid", "colony of", "clonal line"} if include_clonal else set()
    for pat in EXCLUDE_SUBSTRINGS:
        if pat in clonal_allowed:
            continue
        if pat in blob:
            return f"kw:{pat}"
    m = EXCLUDE_REGEX.search(blob)
    if m:
        return f"re:{m.group(0).lower()}"
    return None


def is_tumor_record(bucket, ena_row, bs_row):
    if bucket == "tumor":
        return True
    blob = " ".join(str(x or "") for x in (
        ena_row.get("study_title"), ena_row.get("disease"),
        (bs_row or {}).get("disease"), (bs_row or {}).get("tissue"),
    )).lower()
    return any(w in blob for w in TUMOR_WORDS)


def stratum_index(age_years):
    for i, (lo, hi) in enumerate(AGE_STRATA):
        if lo <= age_years < hi:
            return i
    return None


def fastq_size(text):
    return sum(int(x) for x in str(text or "").split(";") if x.isdigit())


def ena_query(word=None, limit=400, min_bases=0, samn_only=False):
    q = BASE
    if min_bases > 0:
        q += f" AND base_count>={int(min_bases)}"
    if samn_only:
        q += ' AND sample_accession="SAMN*"'
    if word:
        q += f' AND study_title="*{word}*"'
    params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "json", "limit": limit})
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=90) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def ena_query_accessions(accessions, batch_size=25):
    out = {}
    uniq = sorted({a for a in accessions if a})
    for i in range(0, len(uniq), batch_size):
        chunk = uniq[i:i + batch_size]
        q = " OR ".join(f'run_accession="{acc}"' for acc in chunk)
        params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "json"})
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                for row in json.loads(resp.read().decode("utf-8", "replace")):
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
    parser.add_argument("--age-stratified", action="store_true", help="Fetch BioSample ages first and stratify across 9 human lifespan decades")
    parser.add_argument("--max-per-study-age", type=int, default=2, help="Max runs sharing (study, rounded age) in age-stratified mode")
    parser.add_argument("--pool-per-study", type=int, default=15, help="Max candidates per BioProject sent to BioSample fetch")
    parser.add_argument("--samn-only", action="store_true", help="Restrict ENA candidate search to SAMN* BioSamples")
    parser.add_argument("--include-clonal", action="store_true", help="Allow natural clonal expansions (organoid, colony of, clonal line); WGA/MDA/PTA remain excluded/flagged")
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

    need = max(0, args.target - len(seed_runs))
    chosen = []
    bs_cache = {}

    if args.age_stratified:
        # 1. Gather a diverse SAMN* deep-WGS candidate pool from ENA (broad + age-extreme targeted queries)
        raw_pool = {}  # sample_acc -> (bucket, word, sz, bc, row)
        samn_flag = True

        def _ingest(rows, bucket, word):
            added = 0
            for row in rows:
                acc = row.get("run_accession", "")
                sa = row.get("sample_accession") or ""
                try:
                    sz = fastq_size(row.get("fastq_bytes"))
                    bc = int(row.get("base_count") or 0)
                except (ValueError, TypeError):
                    continue
                if not acc or acc in seen_acc or acc in BLOCKLIST:
                    continue
                if samn_flag and not sa.startswith("SAMN"):
                    continue
                if not (min_b <= sz <= max_b) or bc < args.min_bases:
                    continue
                if args.max_bases > 0 and bc > args.max_bases:
                    continue
                if sa in seen_sample:
                    continue
                if exclusion_reason(row) is not None:
                    continue
                prev = raw_pool.get(sa)
                if prev is None or abs(bc - args.target_bases) < abs(prev[3] - args.target_bases):
                    raw_pool[sa] = (bucket, word, sz, bc, row)
                    if prev is None:
                        added += 1
            return added

        try:
            broad = ena_query(word=None, limit=6000, min_bases=args.min_bases, samn_only=samn_flag)
            n_add = _ingest(broad, "broad", "SAMN*")
            print(f"  [broad] SAMN*: {len(broad)} rows, +{n_add} clean candidates (pool={len(raw_pool)})", file=sys.stderr)
        except Exception as exc:
            print(f"  [broad] SAMN* warning: {exc}", file=sys.stderr)
        time.sleep(0.2)

        for bucket, word in AGE_QUERIES:
            try:
                rows = ena_query(word=word, limit=args.per_query, min_bases=args.min_bases, samn_only=samn_flag)
                n_add = _ingest(rows, bucket, word)
                print(f"  [{bucket}] {word!r}: {len(rows)} rows, +{n_add} clean candidates (pool={len(raw_pool)})", file=sys.stderr)
            except Exception as exc:
                print(f"  query {word!r}: {exc}", file=sys.stderr)
            time.sleep(0.15)

        # Cap candidates per BioProject (prioritizing runs closest to target_bases), round-robin across studies up to 4500
        by_study = defaultdict(list)
        for sa, entry in raw_pool.items():
            st = entry[4].get("study_accession") or ""
            by_study[st].append((abs(entry[3] - args.target_bases), sa, entry))
        for lst in by_study.values():
            lst.sort(key=lambda x: x[0])
        capped_pool = {}
        for k in range(args.pool_per_study):
            for st in sorted(by_study):
                if k < len(by_study[st]):
                    _, sa, entry = by_study[st][k]
                    capped_pool[sa] = entry
                if len(capped_pool) >= 4500:
                    break
            if len(capped_pool) >= 4500:
                break

        print(f"Fetching BioSample XML (batch-200 POST) for {len(capped_pool)} SAMN candidates across {len(by_study)} BioProjects...", file=sys.stderr)
        bs_cache = fetch_biosamples(list(capped_pool.keys()), batch_size=200)
        print(f"Received {len(bs_cache)} BioSample records.", file=sys.stderr)

        # Post-filter using BioSample attributes and group by 9 decade strata
        strata_cands = [[] for _ in AGE_STRATA]
        dropped_excl = 0
        dropped_no_age = 0
        for sa, (bucket, word, sz, bc, row) in capped_pool.items():
            bs_row = bs_cache.get(sa)
            if not bs_row:
                dropped_no_age += 1
                continue
            if exclusion_reason(row, bs_row) is not None:
                dropped_excl += 1
                continue
            title_blob = " ".join(str(x or "") for x in (
                row.get("study_title"), row.get("sample_title"), bs_row.get("biosample_title"), bs_row.get("comment"),
            )).lower()
            raw_age = bs_row.get("donor_age", "")
            raw_unit = bs_row.get("age_unit", "")
            infant_ctx = any(w in title_blob for w in ("infant", "infantile", "newborn", "neonate", "neonatal", "postnatal"))
            age_y = parse_age_years(raw_age, raw_unit, allow_zero=infant_ctx)
            if age_y is None:
                dropped_no_age += 1
                continue
            # Drop ambiguous gestational-week fetal entries (e.g. "18weeks") lacking postnatal/infant context
            age_hint = f"{raw_age} {raw_unit}".lower()
            if (any(tok in age_hint for tok in ("week", "wk")) or re.search(r"\d\s*w\b", age_hint)) and 0.15 <= age_y < 1.0 and not infant_ctx:
                dropped_excl += 1
                continue
            si = stratum_index(age_y)
            if si is None:
                dropped_no_age += 1
                continue
            tumor_flag = is_tumor_record(bucket, row, bs_row)
            has_tissue = 0 if (bs_row.get("tissue") or row.get("tissue_type")) else 1
            rank = (1 if tumor_flag else 0, has_tissue, abs(bc - args.target_bases))
            strata_cands[si].append((rank, age_y, bucket, word, sz, bc, row, bs_row, tumor_flag))

        for lst in strata_cands:
            lst.sort(key=lambda x: x[0])
        print(
            f"Aged clean pool: {sum(len(l) for l in strata_cands)} (dropped_excl={dropped_excl}, dropped_no_age={dropped_no_age}) | "
            + " ".join(f"{lo}-{hi - 1}:{len(strata_cands[i])}" for i, (lo, hi) in enumerate(AGE_STRATA)),
            file=sys.stderr,
        )

        # Compute base quotas summing to `need` (+1 on 60-69 and 70-79 when remainder allows)
        base_q = need // len(AGE_STRATA)
        rem = need % len(AGE_STRATA)
        quotas = [base_q] * len(AGE_STRATA)
        extra_order = [6, 7, 5, 4, 8, 3, 2, 1, 0]
        for idx in extra_order[:rem]:
            quotas[idx] += 1

        chosen_by_stratum = [[] for _ in AGE_STRATA]
        used_acc = set()
        used_donor = set()
        study_age_cnt = Counter()
        stratum_study_cnt = [Counter() for _ in AGE_STRATA]

        def _can_take(item, si, study_cap):
            _, age_y, _, _, _, _, row, bs_row, _ = item
            acc = row["run_accession"]
            if acc in used_acc or acc in seen_acc:
                return False
            st = row.get("study_accession") or ""
            if st and per_study[st] >= study_cap:
                return False
            did = (bs_row.get("donor_id") or "").strip().lower()
            if st and did and (st, did) in used_donor:
                return False
            if st and study_age_cnt[(st, int(round(age_y)))] >= args.max_per_study_age:
                return False
            return True

        def _take(item, si):
            _, age_y, bucket, word, sz, bc, row, bs_row, tumor_flag = item
            acc = row["run_accession"]
            st = row.get("study_accession") or ""
            did = (bs_row.get("donor_id") or "").strip().lower()
            used_acc.add(acc)
            seen_acc.add(acc)
            per_study[st] += 1
            stratum_study_cnt[si][st] += 1
            if st and did:
                used_donor.add((st, did))
            if st:
                study_age_cnt[(st, int(round(age_y)))] += 1
            chosen_ena[acc] = row
            depth_x = bc / 3.1e9
            age_lbl = f"{age_y:.1f}y" if age_y < 2 else f"{age_y:.0f}y"
            tissue_lbl = (bs_row.get("tissue") or row.get("tissue_type") or "").strip()[:30]
            kind_lbl = "tumor" if tumor_flag else "normal"
            note = (
                f'age={age_lbl} {kind_lbl}'
                f'{f" ({tissue_lbl})" if tissue_lbl else ""}: '
                f'{(row.get("study_title") or "")[:90]} | ~{depth_x:.0f}x ({bc / 1e9:.0f} Gb, {sz / 1e9:.1f} GB)'
            )
            chosen_by_stratum[si].append({
                "accession": acc, "study": st, "bytes": sz, "base_count": bc,
                "note": note, "bucket": bucket, "cell_line_flag": False,
                "donor_age_years": round(age_y, 2), "tumor_flag": tumor_flag,
            })

        # Pass 1: fill each stratum round-robin by study up to args.per_study
        for si in range(len(AGE_STRATA)):
            for k in range(args.per_study):
                if len(chosen_by_stratum[si]) >= quotas[si]:
                    break
                for item in strata_cands[si]:
                    if len(chosen_by_stratum[si]) >= quotas[si]:
                        break
                    st = item[6].get("study_accession") or ""
                    if stratum_study_cnt[si][st] > k:
                        continue
                    if _can_take(item, si, args.per_study):
                        _take(item, si)

        # Pass 2: relax per_study up to 12 (keeping max_per_study_age & donor_id caps) for any short strata
        relax_cap = max(args.per_study, 12)
        for si in range(len(AGE_STRATA)):
            for item in strata_cands[si]:
                if len(chosen_by_stratum[si]) >= quotas[si]:
                    break
                if _can_take(item, si, relax_cap):
                    _take(item, si)

        # Pass 3: if any extreme stratum is exhausted, fill remaining slots round-robin from other strata
        total_picked = sum(len(l) for l in chosen_by_stratum)
        while total_picked < need:
            progressed = False
            for si in range(len(AGE_STRATA)):
                if total_picked >= need:
                    break
                for item in strata_cands[si]:
                    if _can_take(item, si, relax_cap):
                        _take(item, si)
                        total_picked += 1
                        progressed = True
                        break
            if not progressed:
                break

        print(
            "Selected per stratum: "
            + " ".join(f"{lo}-{hi - 1}:{len(chosen_by_stratum[i])}/{quotas[i]}" for i, (lo, hi) in enumerate(AGE_STRATA)),
            file=sys.stderr,
        )

        # Interleave strata round-robin so every batch spans the full human lifespan
        max_len = max((len(l) for l in chosen_by_stratum), default=0)
        for r_idx in range(max_len):
            for si in range(len(AGE_STRATA)):
                if r_idx < len(chosen_by_stratum[si]):
                    chosen.append(chosen_by_stratum[si][r_idx])
    else:
        # Collect ENA candidates (legacy non-stratified mode)
        pool = {}  # sample_acc -> candidate
        deep_mode = args.min_bases >= 50_000_000_000
        for bucket, word in QUERIES:
            try:
                rows = ena_query(word, limit=args.per_query, min_bases=args.min_bases, samn_only=args.samn_only)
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
                    b_rank = 0 if bucket in ("aging", "normal", "healthy", "blood", "biopsy") else (1 if bucket == "tumor" else 2)
                    score = (1 if cl else 0, b_rank, abs(bc - args.target_bases))
                else:
                    score = (1 if cl else 0, 0 if bucket in ("aging", "normal", "healthy", "blood", "biopsy") else 1, sz)
                pool[sample_key] = (score, bucket, word, sz, bc, row, cl)
                added += 1
            print(f"  [{bucket}] {word!r}: {len(rows)} rows, +{added} unique candidates (pool={len(pool)})", file=sys.stderr)
            time.sleep(0.15)

        # Select up to target - len(seed_runs), enforcing per-study diversity cap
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

    # BioSample metadata enrichment for real age/sex/tissue/disease (reuse bs_cache when available)
    all_runs = seed_runs + chosen
    if not args.skip_biosample and all_runs:
        bs_accs = [chosen_ena[r["accession"]].get("sample_accession", "") for r in all_runs if r["accession"] in chosen_ena]
        missing_bs = [a for a in bs_accs if a and a not in bs_cache]
        if missing_bs:
            print(f"Fetching BioSample attributes for {len(set(missing_bs))} remaining samples...", file=sys.stderr)
            bs_cache.update(fetch_biosamples(missing_bs, batch_size=200))
        merged = {}
        for r in all_runs:
            acc = r["accession"]
            er = chosen_ena.get(acc)
            rec = merge_record(acc, er, bs_cache.get((er or {}).get("sample_accession", "")), {"study": r["study"], "note": r["note"]})
            bc = int(r.get("base_count") or (er or {}).get("base_count") or 0)
            sz = int(r.get("bytes") or fastq_size((er or {}).get("fastq_bytes")) or 0)
            if bc > 0:
                rec["base_count"] = bc
                rec["estimated_depth_x"] = round(bc / 3.1e9, 1)
            if sz > 0:
                rec["fastq_bytes"] = sz
            if r.get("donor_age_years") is not None:
                rec["donor_age_years"] = r["donor_age_years"]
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
