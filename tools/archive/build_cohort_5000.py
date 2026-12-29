"""Builds a stratified 5,000-genome deep human WGS cohort extending the existing ~300 TE runs.

Preserves existing runs in datasets/queue_te/done/te_001.toml, done/q_backfill_001.toml,
and datasets/queue_te/te_002.toml..te_012.toml at the front, then performs a complete
global ENA sweep of public paired-end Illumina human WGS (60-260 Gb, 10-140 GB FASTQ
or SRA-only fastq_bytes==0), plus targeted multi-field virus queries (>=45 Gb).

Fetches NCBI BioSample XML for ALL unique clean SAMN* candidates to extract real
postnatal donor age across all 9 lifespan decades (0-9 through 80+), classifies viruses
across all metadata fields, balances MECE clinical/tissue groups (Blood / saliva,
Solid tissue, Primary tumor, Virus-associated), interleaves batches te_013.toml..te_200.toml,
merges metadata into datasets/sample_metadata.json, writes cohort_5000_metadata.json and
cohort_5000_summary.{md,json}, and updates cohort_target in datasets/transposon_hgt_300.toml.

Usage:
    python3.14 tools/build_cohort_5000.py
"""
import argparse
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
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_sample_metadata import merge_record, parse_age_years, parse_biosample_xml  # noqa: E402
from find_te_cohort import (  # noqa: E402
    AGE_STRATA,
    BASE,
    BLOCKLIST,
    FIELDS,
    TUMOR_WORDS,
    exclusion_reason,
    fastq_size,
    stratum_index,
    write_batch_toml,
)

MIN_BASES = 60_000_000_000
MAX_BASES = 260_000_000_000
FALLBACK_MIN_BASES = 45_000_000_000
FALLBACK_MAX_BASES = 360_000_000_000
VIRUS_MIN_BASES = 45_000_000_000
TARGET_BASES = 102_000_000_000
MIN_BYTES = 10_000_000_000
MAX_BYTES = 140_000_000_000
FALLBACK_MIN_BYTES = 8_000_000_000
FALLBACK_MAX_BYTES = 180_000_000_000

VIRUS_QUERY_SPECS = [
    ("HPV", '(study_title="*HPV*" OR sample_title="*HPV*" OR description="*HPV*" OR study_title="*papillomavirus*" OR study_title="*cervical*")'),
    ("HBV", '(study_title="*HBV*" OR sample_title="*HBV*" OR description="*HBV*" OR study_title="*hepatitis*" OR study_title="*hepatocellular*")'),
    ("HCV", '(study_title="*HCV*" OR sample_title="*HCV*" OR description="*HCV*")'),
    ("EBV", '(study_title="*EBV*" OR sample_title="*EBV*" OR study_title="*Epstein*" OR study_title="*nasopharyngeal*" OR study_title="*Burkitt*")'),
    ("KSHV", '(study_title="*KSHV*" OR sample_title="*KSHV*" OR study_title="*Kaposi*" OR study_title="*HHV-8*" OR study_title="*HHV8*")'),
    ("HIV", '(study_title="*HIV*" OR sample_title="*HIV*" OR description="*HIV*")'),
    ("HTLV", '(study_title="*HTLV*" OR sample_title="*HTLV*" OR description="*HTLV*")'),
    ("HHV-6", '(study_title="*HHV6*" OR study_title="*HHV-6*" OR sample_title="*HHV6*" OR study_title="*HHV-6*")'),
    ("MCPyV", '(study_title="*Merkel*" OR study_title="*MCPyV*" OR sample_title="*MCPyV*")'),
    ("CMV", '(study_title="*CMV*" OR study_title="*cytomegalovirus*" OR sample_title="*CMV*")'),
    ("Polyomavirus", '(study_title="*polyomavirus*" OR study_title="*BKV*" OR study_title="*JCV*")'),
    ("Adenovirus", '(study_title="*adenovirus*" OR sample_title="*adenovirus*")'),
    ("Parvovirus", '(study_title="*parvovirus*" OR sample_title="*parvovirus*")'),
    ("Herpesvirus", '(study_title="*herpesvirus*" OR study_title="*HHV*" OR sample_title="*herpes*")'),
    ("Retrovirus", '(study_title="*retrovirus*" OR study_title="*retroviral*" OR study_title="*viral*" OR study_title="*virus*" OR description="*virus*")'),
]

VIRUS_PATTERNS = [
    ("HPV", re.compile(r"\b(?:hpv|hpv\d+|papillomavirus)\b|cervical\s+(?:cancer|carcinoma|tumor|tumour)", re.I)),
    ("HBV", re.compile(r"\b(?:hbv|hepatitis\s*b)\b|hepatocellular\s+(?:carcinoma|cancer)", re.I)),
    ("HCV", re.compile(r"\b(?:hcv|hepatitis\s*c)\b", re.I)),
    ("KSHV", re.compile(r"\b(?:kshv|hhv[- ]?8|kaposi)\b", re.I)),
    ("EBV", re.compile(r"\b(?:ebv|epstein[- ]barr)\b|nasopharyngeal\s+(?:carcinoma|cancer)|burkitt", re.I)),
    ("HIV", re.compile(r"\bhiv(?:[- ]?[12])?\b", re.I)),
    ("HTLV", re.compile(r"\bhtlv(?:[- ]?[12])?\b", re.I)),
    ("HHV-6", re.compile(r"\bhhv[- ]?6[ab]?\b", re.I)),
    ("MCPyV", re.compile(r"\b(?:mcpyv|merkel\s+cell)\b", re.I)),
    ("CMV", re.compile(r"\b(?:cmv|hcmv|cytomegalovirus)\b", re.I)),
    ("Polyomavirus", re.compile(r"\b(?:polyomavirus|bkv|jcv|bkpyv|jcpyv)\b", re.I)),
    ("Adenovirus", re.compile(r"\b(?:adenovirus|hadv)\b", re.I)),
    ("Parvovirus", re.compile(r"\b(?:parvovirus|b19v?)\b", re.I)),
    ("Herpesvirus", re.compile(r"\b(?:herpesvirus|hhv[- ]?[1-7]|hsv[- ]?[12]?|vzv)\b", re.I)),
    ("Retrovirus", re.compile(r"\b(?:retrovirus|retroviral)\b", re.I)),
]

BLOOD_WORDS = (
    "blood", "pbmc", "whole blood", "leukocyte", "lymphocyte", "monocyte",
    "b-cell", "t-cell", "b cell", "t cell", "saliva", "buccal", "marrow",
    "buffy", "plasma", "cord blood", "neutrophil", "granulocyte", "trio",
    "cohort", "population", "biobank", "healthy", "family", "pedigree",
)
SOLID_WORDS = (
    "brain", "cortex", "cerebell", "hippocamp", "liver", "hepat", "colon",
    "colorectal", "lung", "skin", "epiderm", "derm", "kidney", "renal",
    "heart", "myocard", "cardiac", "breast", "mammary", "prostate", "pancrea",
    "stomach", "gastric", "ovar", "esophag", "oesophag", "bladder", "thyroid",
    "muscle", "skeletal muscle", "adipose", "fat", "intestin", "duoden",
    "ileum", "rectum", "spleen", "uterus", "endometr", "cervix", "testis",
    "adrenal", "artery", "aorta", "nerve", "pituitary", "biopsy", "somatic",
    "postmortem", "normal tissue", "adjacent",
)


def ena_query_raw(extra_query, limit=25000):
    q = f"{BASE} AND {extra_query}" if extra_query else BASE
    params_dict = {"result": "read_run", "query": q, "fields": FIELDS, "format": "json", "limit": int(limit)}
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{urllib.parse.urlencode(params_dict)}"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=180) as resp:
                raw = resp.read().decode("utf-8", "replace").strip()
                return json.loads(raw) if raw else []
        except Exception as exc:
            if attempt == 2:
                print(f"  ENA query failed (limit={limit}, q={extra_query[:80]}...): {exc}", file=sys.stderr, flush=True)
                return []
            time.sleep(2.5 * (attempt + 1))
    return []


def ena_lookup_accessions(accessions, batch_size=25):
    out = {}
    uniq = sorted({a for a in accessions if a})
    for i in range(0, len(uniq), batch_size):
        chunk = uniq[i:i + batch_size]
        q = " OR ".join(f'run_accession="{acc}"' for acc in chunk)
        params = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": FIELDS, "format": "json"})
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        for attempt in range(2):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    raw = resp.read().decode("utf-8", "replace").strip()
                    if raw:
                        for row in json.loads(raw):
                            if row.get("run_accession"):
                                out[row["run_accession"]] = row
                break
            except Exception as exc:
                if attempt == 1:
                    print(f"  seed ENA lookup warning ({chunk[0]}..): {exc}", file=sys.stderr)
                else:
                    time.sleep(1.5)
        time.sleep(0.15)
    return out


def fetch_biosamples_retry(biosample_accs, batch_size=200):
    out = {}
    uniq = sorted({a for a in biosample_accs if a and a.startswith("SAMN")})
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    t0 = time.monotonic()
    for i in range(0, len(uniq), batch_size):
        chunk = uniq[i:i + batch_size]
        payload = urllib.parse.urlencode({"db": "biosample", "id": ",".join(chunk), "retmode": "xml"}).encode("utf-8")
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, data=payload, headers={"User-Agent": "wallaby/2026.12"})
                with urllib.request.urlopen(req, timeout=90) as resp:
                    text = resp.read().decode("utf-8", "replace")
                out.update(parse_biosample_xml(text))
                break
            except Exception as exc:
                if attempt == 2:
                    print(f"  BioSample batch failed ({chunk[0]}..): {exc}", file=sys.stderr, flush=True)
                else:
                    time.sleep(2.0 * (2 ** attempt))
        done = min(len(uniq), i + batch_size)
        if done % 1000 == 0 or done == len(uniq):
            print(f"  BioSample XML: {done:,}/{len(uniq):,} fetched ({len(out):,} parsed, {time.monotonic() - t0:.0f}s)", file=sys.stderr, flush=True)
        time.sleep(0.38)
    return out


def _meta_blob(ena_row, bs_row=None):
    parts = [
        ena_row.get(k) or ""
        for k in ("study_title", "sample_title", "sample_description", "disease", "tissue_type", "cell_type", "description")
    ]
    if bs_row:
        parts.extend(bs_row.get(k) or "" for k in ("biosample_title", "disease", "tissue", "cell_type", "comment"))
    return " ".join(str(x) for x in parts if x)


def detect_virus_family(ena_row, bs_row=None, hint=""):
    blob = _meta_blob(ena_row, bs_row)
    for fam, pat in VIRUS_PATTERNS:
        if pat.search(blob):
            return fam
    if hint and re.search(r"\b(?:virus|viral|infection|infected)\b", blob, re.I):
        return hint
    return ""


def classify_mece_group(ena_row, bs_row=None, virus_family=""):
    if virus_family:
        return "Virus-associated"
    blob = _meta_blob(ena_row, bs_row).lower()
    dis = f"{(ena_row or {}).get('disease') or ''} {(bs_row or {}).get('disease') or ''}".lower()
    is_solid = any(w in blob for w in SOLID_WORDS) and not any(w in blob for w in ("whole blood", "pbmc", "cord blood", "saliva"))
    if re.search(r"\b(?:normal|healthy|unaffected|non[- ]?(?:cancer\w*|tumou?r\w*)|tumou?r[- ]?free)\b", dis):
        return "Solid tissue" if is_solid else "Blood / saliva"
    if any(w in blob for w in TUMOR_WORDS):
        return "Primary tumor"
    if is_solid:
        return "Solid tissue"
    if any(w in blob for w in BLOOD_WORDS):
        return "Blood / saliva"
    return "Blood / saliva"


def valid_candidate(row, seen_acc, seen_sample, *, min_bases=MIN_BASES, max_bases=MAX_BASES, min_bytes=MIN_BYTES, max_bytes=MAX_BYTES):
    acc = row.get("run_accession", "")
    sa = row.get("sample_accession") or ""
    if not acc or acc in seen_acc or acc in BLOCKLIST:
        return None
    if sa and sa in seen_sample:
        return None
    try:
        sz = fastq_size(row.get("fastq_bytes"))
        bc = int(row.get("base_count") or 0)
    except (ValueError, TypeError):
        return None
    if not (min_bases <= bc <= max_bases):
        return None
    if sz == 0:
        sz = int(bc * 0.45)  # SRA-only run lacking ENA fastq_bytes mirror
    elif not (min_bytes <= sz <= max_bytes):
        return None
    if exclusion_reason(row) is not None:
        return None
    return sz, bc, sa


def load_existing_batches(queue_dir):
    existing_runs = []
    seen_acc = set()
    backfill_runs = []
    files = []
    done_dir = queue_dir / "done"
    for n in range(1, 13):
        for p in (done_dir / f"te_{n:03d}.toml", queue_dir / f"te_{n:03d}.toml"):
            if p.exists():
                files.append(p)
                break
    for p in files:
        data = tomllib.loads(p.read_text(encoding="utf-8"))
        for r in data.get("runs", []):
            acc = r.get("accession")
            if acc and acc not in seen_acc:
                seen_acc.add(acc)
                existing_runs.append(r)
    for bf in sorted(done_dir.glob("q_backfill_*.toml")):
        data = tomllib.loads(bf.read_text(encoding="utf-8"))
        for r in data.get("runs", []):
            acc = r.get("accession")
            if acc and acc not in seen_acc:
                seen_acc.add(acc)
                backfill_runs.append(r)
    return existing_runs, backfill_runs, seen_acc


def format_note(entry):
    bc = entry["base_count"]
    sz = entry["bytes"]
    depth_x = bc / 3.1e9
    parts = []
    if entry.get("virus_family"):
        parts.append(f'virus={entry["virus_family"]}')
    if entry.get("donor_age_years") is not None:
        ay = entry["donor_age_years"]
        parts.append(f'age={ay:.1f}y' if ay < 2 else f'age={ay:.0f}y')
    parts.append(entry["mece_group"])
    tissue = (entry.get("tissue") or "").strip()[:28]
    if tissue:
        parts.append(f"({tissue})")
    title = (entry["row"].get("study_title") or "").replace("\n", " ").strip()[:85]
    return f'{" ".join(parts)}: {title} | ~{depth_x:.0f}x ({bc / 1e9:.0f} Gb, {sz / 1e9:.1f} GB)'


def update_master_cohort_target(master_path, target):
    text = master_path.read_text(encoding="utf-8")
    new_text, count = re.subn(r"(?m)^cohort_target\s*=\s*\d+", f"cohort_target = {int(target)}", text, count=1)
    if count == 0:
        new_text = re.sub(r'(?m)^(name\s*=\s*"[^"]+"\s*\n)', rf"\1cohort_target = {int(target)}\n", text, count=1)
    tmp = master_path.with_suffix(".toml.tmp")
    tmp.write_text(new_text, encoding="utf-8", newline="\n")
    tmp.replace(master_path)


def write_json_atomic(path, payload):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)


def quantile(vals, q):
    if not vals:
        return 0.0
    s = sorted(vals)
    pos = (len(s) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return round(s[lo] + (s[hi] - s[lo]) * frac, 1)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--target", type=int, default=5000)
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--queue-dir", default="datasets/queue_te")
    parser.add_argument("--master-toml", default="datasets/transposon_hgt_300.toml")
    parser.add_argument("--sample-meta", default="datasets/sample_metadata.json")
    parser.add_argument("--out-meta", default="datasets/cohort_5000_metadata.json")
    parser.add_argument("--summary-md", default="datasets/cohort_5000_summary.md")
    parser.add_argument("--summary-json", default="datasets/cohort_5000_summary.json")
    parser.add_argument("--virus-target", type=int, default=650)
    args = parser.parse_args(argv)

    queue_dir = Path(args.queue_dir)
    sample_meta_path = Path(args.sample_meta)
    old_meta = json.loads(sample_meta_path.read_text(encoding="utf-8")) if sample_meta_path.exists() else {}

    existing_runs, backfill_runs, seen_acc = load_existing_batches(queue_dir)
    need_new = max(0, args.target - len(existing_runs))
    print(f"Existing te_001..te_012 runs: {len(existing_runs)} (+{len(backfill_runs)} backfill); need {need_new} new runs for target {args.target}", file=sys.stderr, flush=True)

    seen_sample = set()
    per_study = Counter()
    used_donor = set()
    for r in existing_runs + backfill_runs:
        st = r.get("study") or ""
        if st:
            per_study[st] += 1
        meta = old_meta.get(r["accession"]) or {}
        if meta.get("biosample"):
            seen_sample.add(meta["biosample"])
        if st and meta.get("donor_id"):
            used_donor.add((st, meta["donor_id"].strip().lower()))

    missing_existing = [r["accession"] for r in existing_runs if not old_meta.get(r["accession"], {}).get("biosample")]
    if missing_existing:
        print(f"Checking BioSample IDs for {len(missing_existing)} existing runs...", file=sys.stderr, flush=True)
        ex_ena = ena_lookup_accessions(missing_existing)
        for acc, er in ex_ena.items():
            if er.get("sample_accession"):
                seen_sample.add(er["sample_accession"])

    # ------------------------------------------------------------------
    # Phase 1: Single complete global ENA sweep (60-260 Gb) + rarer viruses (>=45 Gb)
    # ------------------------------------------------------------------
    print("\n=== Phase 1: Global ENA sweep (60-260 Gb, all BioSample prefixes) ===", file=sys.stderr, flush=True)
    global_rows = ena_query_raw(f"base_count>={MIN_BASES} AND base_count<={MAX_BASES}", limit=25000)
    print(f"  Global sweep returned {len(global_rows):,} rows", file=sys.stderr, flush=True)

    pool = {}  # sample_key -> (sz, bc, sa, row, virus_hint)
    for row in global_rows:
        res = valid_candidate(row, seen_acc, seen_sample, min_bases=MIN_BASES, max_bases=MAX_BASES)
        if not res:
            continue
        sz, bc, sa = res
        key = sa or row["run_accession"]
        prev = pool.get(key)
        if prev is None or abs(bc - TARGET_BASES) < abs(prev[1] - TARGET_BASES):
            pool[key] = (sz, bc, sa, row, "")
    print(f"  Clean unique samples after global sweep: {len(pool):,}", file=sys.stderr, flush=True)

    print("\n=== Phase 1b: Targeted multi-field virus queries (>=45 Gb) ===", file=sys.stderr, flush=True)
    for vfam, clause in VIRUS_QUERY_SPECS:
        rows = ena_query_raw(f"base_count>={VIRUS_MIN_BASES} AND base_count<={MAX_BASES} AND {clause}", limit=2000)
        added = 0
        tagged = 0
        for row in rows:
            res = valid_candidate(row, seen_acc, seen_sample, min_bases=VIRUS_MIN_BASES, max_bases=MAX_BASES)
            if not res:
                continue
            sz, bc, sa = res
            key = sa or row["run_accession"]
            prev = pool.get(key)
            if prev is None:
                pool[key] = (sz, bc, sa, row, vfam)
                added += 1
            elif not prev[4]:
                pool[key] = (prev[0], prev[1], prev[2], prev[3], vfam)
                tagged += 1
        print(f"  [virus:{vfam}] {len(rows)} rows, +{added} new, +{tagged} tagged (pool={len(pool):,})", file=sys.stderr, flush=True)
        time.sleep(0.15)

    # Phase 1c: Fallback deep-WGS top-up (45-60 Gb ~15-19.5x and 260-360 Gb ~84-115x) so we reach exact 5,000
    print("\n=== Phase 1c: Fallback ENA top-up (45-60 Gb and 260-360 Gb) ===", file=sys.stderr, flush=True)
    for label, clause in (
        ("45-60 Gb", f"base_count>={FALLBACK_MIN_BASES} AND base_count<{MIN_BASES}"),
        ("260-360 Gb", f"base_count>{MAX_BASES} AND base_count<={FALLBACK_MAX_BASES}"),
    ):
        rows = ena_query_raw(clause, limit=6000)
        added = 0
        for row in rows:
            res = valid_candidate(
                row, seen_acc, seen_sample,
                min_bases=FALLBACK_MIN_BASES, max_bases=FALLBACK_MAX_BASES,
                min_bytes=FALLBACK_MIN_BYTES, max_bytes=FALLBACK_MAX_BYTES,
            )
            if not res:
                continue
            sz, bc, sa = res
            key = sa or row["run_accession"]
            if key not in pool:
                pool[key] = (sz, bc, sa, row, "")
                added += 1
        print(f"  [fallback:{label}] {len(rows):,} rows, +{added:,} clean (pool={len(pool):,})", file=sys.stderr, flush=True)
        time.sleep(0.15)

    prefix_cnt = Counter((sa[:4] if sa else "NONE") for _, _, sa, _, _ in pool.values())
    print(f"  Combined clean pool: {len(pool):,} unique samples {dict(prefix_cnt)}", file=sys.stderr, flush=True)

    # ------------------------------------------------------------------
    # Phase 2: Full NCBI BioSample XML enrichment for ALL clean SAMN* candidates
    # ------------------------------------------------------------------
    samn_accs = sorted({sa for _, _, sa, _, _ in pool.values() if sa.startswith("SAMN")})
    print(f"\n=== Phase 2: Fetching BioSample XML for ALL {len(samn_accs):,} clean SAMN* candidates ===", file=sys.stderr, flush=True)
    bs_cache = fetch_biosamples_retry(samn_accs, batch_size=200)

    # Post-filter with BioSample attributes, classify virus + age + MECE group
    dropped_bs = 0
    virus_cands = defaultdict(list)
    strata_cands = [[] for _ in AGE_STRATA]
    mece_cands = defaultdict(list)

    for key, (sz, bc, sa, row, vhint) in pool.items():
        bs_row = bs_cache.get(sa) if sa else None
        if bs_row and exclusion_reason(row, bs_row) is not None:
            dropped_bs += 1
            continue
        vfam = detect_virus_family(row, bs_row, hint=vhint)
        age_y = None
        if bs_row:
            title_blob = " ".join(str(x or "") for x in (
                row.get("study_title"), row.get("sample_title"), bs_row.get("biosample_title"), bs_row.get("comment"),
            )).lower()
            raw_age = bs_row.get("donor_age", "")
            raw_unit = bs_row.get("age_unit", "")
            infant_ctx = any(w in title_blob for w in ("infant", "infantile", "newborn", "neonate", "neonatal", "postnatal"))
            age_y = parse_age_years(raw_age, raw_unit, allow_zero=infant_ctx)
            if age_y is not None:
                age_hint = f"{raw_age} {raw_unit}".lower()
                if (any(tok in age_hint for tok in ("week", "wk")) or re.search(r"\d\s*w\b", age_hint)) and 0.15 <= age_y < 1.0 and not infant_ctx:
                    dropped_bs += 1
                    continue
        mece = classify_mece_group(row, bs_row, virus_family=vfam)
        depth_rank = (0 if MIN_BASES <= bc <= MAX_BASES else 1, abs(bc - TARGET_BASES))
        item = (depth_rank, sa, sz, bc, row, bs_row, vfam, age_y, mece)
        if vfam:
            virus_cands[vfam].append(item)
        if age_y is not None:
            si = stratum_index(age_y)
            if si is not None:
                has_tissue = 0 if ((bs_row or {}).get("tissue") or row.get("tissue_type")) else 1
                strata_cands[si].append((has_tissue, item))
        mece_cands[mece].append(item)

    for lst in virus_cands.values():
        lst.sort(key=lambda x: x[0])
    for lst in strata_cands:
        lst.sort(key=lambda x: (x[0], x[1][0]))
    for lst in mece_cands.values():
        lst.sort(key=lambda x: x[0])

    print(f"  Post-BioSample dropped: {dropped_bs:,}", file=sys.stderr, flush=True)
    print(f"  Virus candidates: {sum(len(v) for v in virus_cands.values())} ({ {k: len(v) for k, v in sorted(virus_cands.items())} })", file=sys.stderr, flush=True)
    print(
        f"  Aged candidates: {sum(len(v) for v in strata_cands):,} | "
        + " ".join(f"{lo}-{hi - 1}:{len(strata_cands[i])}" for i, (lo, hi) in enumerate(AGE_STRATA)),
        file=sys.stderr,
        flush=True,
    )
    print(f"  MECE pool: { {k: len(v) for k, v in sorted(mece_cands.items())} }", file=sys.stderr, flush=True)

    # ------------------------------------------------------------------
    # Phase 3: Stratified selection up to EXACTLY 5,000 total runs
    # ------------------------------------------------------------------
    selected = []

    def _try_add(item, *, study_cap):
        _, sa, sz, bc, row, bs_row, vfam, age_y, mece = item
        acc = row["run_accession"]
        if acc in seen_acc:
            return False
        if sa and sa in seen_sample:
            return False
        st = row.get("study_accession") or ""
        if st and per_study[st] >= study_cap:
            return False
        did = ((bs_row or {}).get("donor_id") or "").strip().lower()
        if st and did and (st, did) in used_donor:
            return False
        tissue = ((bs_row or {}).get("tissue") or row.get("tissue_type") or "").strip()
        entry = {
            "accession": acc,
            "study": st,
            "bytes": sz,
            "base_count": bc,
            "sample_accession": sa,
            "row": row,
            "bs_row": bs_row,
            "virus_family": vfam,
            "mece_group": mece,
            "donor_age_years": round(age_y, 2) if age_y is not None else None,
            "tissue": tissue,
        }
        entry["note"] = format_note(entry)
        selected.append(entry)
        seen_acc.add(acc)
        if sa:
            seen_sample.add(sa)
        if st:
            per_study[st] += 1
        if st and did:
            used_donor.add((st, did))
        return True

    # 3a. Virus-associated deep WGS (balanced across families, cap 35 -> 60 -> 120)
    virus_picked = Counter()
    for study_cap in (35, 60, 120):
        progressed = True
        while len(selected) < min(need_new, args.virus_target) and progressed:
            progressed = False
            for vf in sorted(virus_cands):
                if len(selected) >= min(need_new, args.virus_target):
                    break
                while virus_cands[vf]:
                    it = virus_cands[vf].pop(0)
                    if _try_add(it, study_cap=study_cap):
                        virus_picked[vf] += 1
                        progressed = True
                        break
    print(f"\nSelected {len(selected)} virus-associated runs: {dict(sorted(virus_picked.items()))}", file=sys.stderr, flush=True)

    # 3b. Aged genomes across all 9 decades (sparse decades first)
    aged_picked = Counter()
    sparse_order = sorted(range(len(AGE_STRATA)), key=lambda i: len(strata_cands[i]))
    age_target_add = min(need_new - len(selected), 3200)
    decade_cap = max(350, (age_target_add + len(AGE_STRATA) - 1) // len(AGE_STRATA))
    cap_limit = len(selected) + age_target_add

    for study_cap in (35, 60, 120):
        for si in sparse_order:
            for _, it in strata_cands[si]:
                if len(selected) >= cap_limit:
                    break
                if aged_picked[si] >= decade_cap:
                    break
                if _try_add(it, study_cap=study_cap):
                    aged_picked[si] += 1
        progressed = True
        while progressed and len(selected) < cap_limit:
            progressed = False
            for si in sparse_order:
                if len(selected) >= cap_limit:
                    break
                for _, it in strata_cands[si]:
                    if _try_add(it, study_cap=study_cap):
                        aged_picked[si] += 1
                        progressed = True
                        break
    print(
        f"Selected {sum(aged_picked.values())} aged runs: "
        + " ".join(f"{lo}-{hi - 1}:{aged_picked[i]}" for i, (lo, hi) in enumerate(AGE_STRATA)),
        file=sys.stderr,
        flush=True,
    )

    # 3c. Balance remaining slots across MECE groups (relax study_cap only as needed to hit exact 5,000)
    mece_counts = Counter(e["mece_group"] for e in selected)
    mece_targets = {
        "Blood / saliva": int(args.target * 0.38),
        "Solid tissue": int(args.target * 0.27),
        "Primary tumor": int(args.target * 0.26),
    }
    for study_cap in (35, 60, 120, 300, 1000, 5000):
        if len(selected) >= need_new:
            break
        progressed = True
        while progressed and len(selected) < need_new:
            progressed = False
            order = sorted(
                ("Blood / saliva", "Solid tissue", "Primary tumor"),
                key=lambda g: (mece_targets.get(g, 0) - mece_counts[g]),
                reverse=True,
            )
            for grp in order:
                if len(selected) >= need_new:
                    break
                if study_cap == 35 and mece_counts[grp] >= mece_targets.get(grp, 0):
                    continue
                lst = mece_cands[grp]
                while lst:
                    it = lst.pop(0)
                    if _try_add(it, study_cap=study_cap):
                        mece_counts[grp] += 1
                        progressed = True
                        break
        # Fallback if a group met its soft target while total is still short
        if len(selected) < need_new:
            for grp in ("Blood / saliva", "Solid tissue", "Primary tumor", "Virus-associated"):
                lst = mece_cands[grp]
                while lst and len(selected) < need_new:
                    it = lst.pop(0)
                    if _try_add(it, study_cap=study_cap):
                        mece_counts[grp] += 1

    print(f"Total new selected: {len(selected):,} (need_new={need_new:,}) across {len(per_study):,} BioProjects", file=sys.stderr, flush=True)

    # ------------------------------------------------------------------
    # Phase 4: Interleave new runs round-robin across strata into te_013+
    # ------------------------------------------------------------------
    buckets = defaultdict(list)
    for e in selected:
        if e["virus_family"]:
            key = f"virus:{e['virus_family']}"
        elif e["donor_age_years"] is not None:
            si = stratum_index(e["donor_age_years"])
            key = f"age:{AGE_STRATA[si][0]}-{AGE_STRATA[si][1] - 1}" if si is not None else f"mece:{e['mece_group']}"
        else:
            key = f"mece:{e['mece_group']}"
        buckets[key].append(e)

    interleaved = []
    keys = sorted(buckets.keys())
    max_b = max((len(v) for v in buckets.values()), default=0)
    for i in range(max_b):
        for k in keys:
            if i < len(buckets[k]):
                interleaved.append(buckets[k][i])

    for old_p in queue_dir.glob("te_*.toml"):
        m = re.fullmatch(r"te_(\d+)\.toml", old_p.name)
        if m and int(m.group(1)) >= 13:
            old_p.unlink()

    start_batch = 13
    n_written = 0
    for idx in range(0, len(interleaved), args.batch_size):
        bnum = start_batch + idx // args.batch_size
        write_batch_toml(queue_dir / f"te_{bnum:03d}.toml", interleaved[idx:idx + args.batch_size])
        n_written += 1

    # ------------------------------------------------------------------
    # Phase 5: Merge metadata & write summaries
    # ------------------------------------------------------------------
    new_meta = {}
    for e in interleaved:
        acc = e["accession"]
        rec = merge_record(acc, e["row"], e["bs_row"], {"study": e["study"], "note": e["note"]})
        rec["base_count"] = e["base_count"]
        rec["estimated_depth_x"] = round(e["base_count"] / 3.1e9, 1)
        rec["fastq_bytes"] = e["bytes"]
        rec["cohort_group"] = e["mece_group"]
        if e["virus_family"]:
            rec["virus_category"] = e["virus_family"]
        if e["donor_age_years"] is not None:
            rec["donor_age_years"] = e["donor_age_years"]
        new_meta[acc] = rec

    out_meta = dict(old_meta)
    out_meta.update(new_meta)
    write_json_atomic(sample_meta_path, out_meta)

    cohort_meta = {r["accession"]: out_meta.get(r["accession"], {"accession": r["accession"], "study": r.get("study", "")}) for r in existing_runs}
    cohort_meta.update(new_meta)
    write_json_atomic(Path(args.out_meta), cohort_meta)

    all_depths = []
    all_bytes = []
    age_counts = Counter()
    mece_all = Counter()
    virus_all = Counter()
    studies_all = set()
    for acc, rec in cohort_meta.items():
        if rec.get("study"):
            studies_all.add(rec["study"])
        dx = rec.get("estimated_depth_x")
        if not dx and rec.get("base_count"):
            dx = rec["base_count"] / 3.1e9
        if dx:
            all_depths.append(float(dx))
        if rec.get("fastq_bytes"):
            all_bytes.append(int(rec["fastq_bytes"]))
        ay = rec.get("donor_age_years")
        if ay is not None:
            si = stratum_index(float(ay))
            if si is not None:
                lo, hi = AGE_STRATA[si]
                age_counts[f"{lo:02d}-{hi - 1:02d}" if hi < 116 else "80+"] += 1
        else:
            age_counts["No age"] += 1
        vc = rec.get("virus_category")
        if vc:
            virus_all[vc] += 1
        grp = rec.get("cohort_group")
        if not grp:
            desc = (rec.get("description") or "").lower()
            if "[known_sites_published]" in desc or "cell line" in desc or "cell-line" in desc:
                grp = "Controls (existing)"
            elif "tumor" in desc or "carcinoma" in desc or "leukemia" in desc or "lymphoma" in desc:
                grp = "Primary tumor"
            elif "blood" in desc or "pbmc" in desc or "saliva" in desc:
                grp = "Blood / saliva"
            else:
                grp = "Existing (te_001-012)"
        mece_all[grp] += 1

    total_tb = sum(all_bytes) / 1e12
    summary = {
        "total_runs": len(existing_runs) + len(interleaved),
        "existing_runs": len(existing_runs),
        "backfill_runs": len(backfill_runs),
        "new_runs": len(interleaved),
        "new_batches": n_written,
        "batch_range": f"te_{start_batch:03d}.toml..te_{start_batch + n_written - 1:03d}.toml" if n_written else "none",
        "unique_bioprojects": len(studies_all),
        "total_fastq_tb_known": round(total_tb, 2),
        "depth_x_quantiles": {
            "min": quantile(all_depths, 0.0),
            "p10": quantile(all_depths, 0.1),
            "p25": quantile(all_depths, 0.25),
            "median": quantile(all_depths, 0.5),
            "p75": quantile(all_depths, 0.75),
            "p90": quantile(all_depths, 0.9),
            "max": quantile(all_depths, 1.0),
        },
        "age_decades": dict(sorted(age_counts.items())),
        "mece_groups": dict(sorted(mece_all.items(), key=lambda kv: -kv[1])),
        "virus_categories": dict(sorted(virus_all.items(), key=lambda kv: -kv[1])),
    }
    write_json_atomic(Path(args.summary_json), summary)

    md_lines = [
        "# Wallaby 5,000-Genome Deep WGS Cohort Summary",
        "",
        f"- **Total runs (te_001..te_{start_batch + n_written - 1:03d}):** {summary['total_runs']:,} ({summary['existing_runs']} preserved + {summary['new_runs']:,} new across {n_written} batches)",
        f"- **Backfill runs retained in done/:** {summary['backfill_runs']}",
        f"- **Unique BioProjects:** {summary['unique_bioprojects']:,}",
        f"- **Known/estimated FASTQ volume:** {summary['total_fastq_tb_known']:.2f} TB (estimated cleaned `.wra.cram` archive: ~1.7–2.3 TB on `D:\\wallaby_archive`)",
        f"- **Depth quantiles (×):** min {summary['depth_x_quantiles']['min']} | p10 {summary['depth_x_quantiles']['p10']} | p25 {summary['depth_x_quantiles']['p25']} | median {summary['depth_x_quantiles']['median']} | p75 {summary['depth_x_quantiles']['p75']} | p90 {summary['depth_x_quantiles']['p90']} | max {summary['depth_x_quantiles']['max']}",
        "",
        "## MECE Groups",
        "",
        "| Group | Runs | Share |",
        "| --- | ---: | ---: |",
    ]
    denom = max(1, summary["total_runs"])
    for k, v in summary["mece_groups"].items():
        md_lines.append(f"| {k} | {v:,} | {v / denom * 100:.1f}% |")
    md_lines += [
        "",
        "## Postnatal Age Decades (BioSample XML)",
        "",
        "| Decade | Runs |",
        "| --- | ---: |",
    ]
    for k, v in summary["age_decades"].items():
        md_lines.append(f"| {k} | {v:,} |")
    md_lines += [
        "",
        "## Virus-Associated Deep WGS (New Runs)",
        "",
        "| Virus Category | Runs |",
        "| --- | ---: |",
    ]
    for k, v in summary["virus_categories"].items():
        md_lines.append(f"| {k} | {v:,} |")
    Path(args.summary_md).write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    update_master_cohort_target(Path(args.master_toml), summary["total_runs"])
    print(f"\nDONE: wrote {n_written} new batches ({summary['batch_range']}), {summary['total_runs']:,} total runs, summary -> {args.summary_md}")


if __name__ == "__main__":
    main()
