"""Detects failed WGS samples, updates the accession blocklist, optionally prunes them from the
master dataset TOML, retries transient local-FS read failures once, and queues age/group-matched
deep WGS replacements (with reserve metadata + live ENA/S3 fallback) to maintain cohort size.

Stdlib-only Python 3.14.

Usage:
    python3.14 tools/backfill_failed.py --dataset transposon_hgt_300 --queue-dir datasets/queue_te --target 4950 --prune-master
"""
import argparse
import concurrent.futures
import json
import math
import os
import re
import tempfile
import tomllib
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

DEFAULT_TARGET = 4950
DEFAULT_RESERVE = "datasets/backfill_reserve_metadata.json"
DEFAULT_FS_RETRIED = "outputs/queue/fs_retried.txt"
PRIMARY_GROUPS = {"primary_blood", "primary_solid", "primary_tumor"}
COHORT_GROUP_MAP = {
    "Primary tumor": "primary_tumor",
    "Blood / saliva": "primary_blood",
    "Solid tissue": "primary_solid",
}
MIN_DEPTH_X = 20.0
MIN_BASE_COUNT = 62_000_000_000
BASES_PER_1X = 3_100_000_000.0
SAMPLE_KEY_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
NON_SAMPLE_KEYS = {"recipient index", "donor index", "__init__"}
RUNS_HEADER_RE = re.compile(r"(?m)^\[\[runs\]\]\s*(?:#.*)?$")
NEXT_TABLE_RE = re.compile(r"(?m)^\[[^\[]")
BACKFILL_FILE_RE = re.compile(r"^q_backfill_(\d+)\.toml$")
RETRY_FILE_RE = re.compile(r"^q_retry_(\d+)\.toml$")
TRANSIENT_FS_RE = re.compile(
    r"rcFS,rcFile,rcReading|unknown while reading file within file system module|fastq-dump quit with error code 3",
    re.IGNORECASE,
)
EXCLUDE_CANDIDATE_RE = re.compile(r"\b(hela|hek293|293t|bc-3|pel|cell[- ]line|lymphoblastoid|wga|mda|pta|single[- ]cell|positive control|negative control|doid:526|lv-)\b", re.IGNORECASE)
TUMOR_RE = re.compile(r"\b(tumor|tumour|cancer|carcinoma|adenocarcinoma|leukemia|leukaemia|lymphoma|myeloma|sarcoma|melanoma|glioma|glioblastoma|neuroblastoma|metastatic|malignancy)\b", re.IGNORECASE)
BLOOD_RE = re.compile(r"\b(blood|pbmc|saliva|marrow|leukocyte|buffy|plasma|peripheral blood|whole blood)\b", re.IGNORECASE)
ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
S3_URL_TMPL = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}"
AGE_NUM_RE = re.compile(r"^\s*~?\s*(\d+(?:\.\d+)?)\s*(?:y|yr|yrs|year|years)?(?:\s*old)?\s*$", re.IGNORECASE)
AGE_RANGE_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*-\s*(\d+(?:\.\d+)?)\s*(?:y|yr|yrs|year|years)(?:\s*old)?\s*$", re.IGNORECASE)
AGE_MONTH_RE = re.compile(r"^\s*~?\s*(\d+(?:\.\d+)?)\s*(?:mo|mos|month|months)(?:\s*old)?\s*$", re.IGNORECASE)
AGE_WEEK_RE = re.compile(r"^\s*~?\s*(\d+(?:\.\d+)?)\s*(?:w|wk|wks|week|weeks)(?:\s*old)?\s*$", re.IGNORECASE)
AGE_DAY_RE = re.compile(r"^\s*~?\s*(\d+(?:\.\d+)?)\s*(?:d|day|days)(?:\s*old)?\s*$", re.IGNORECASE)
NOTE_AGE_RE = re.compile(r"\bage\s*=\s*(\d+(?:\.\d+)?)\s*y\b", re.IGNORECASE)


def is_sample_key(key):
    """Returns True if key looks like a real sample/accession ID rather than an engine pseudo-key."""
    if not isinstance(key, str):
        return False
    text = key.strip()
    if not text or text.lower() in NON_SAMPLE_KEYS:
        return False
    return bool(SAMPLE_KEY_RE.fullmatch(text))


def atomic_write_text(path, content):
    """Writes text atomically using a temporary file in the same directory."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(content)
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def toml_escape(value):
    return str(value).replace("\\", "\\\\").replace('"', '\\"').replace("\r", " ").replace("\n", " ")


def load_json(path):
    path = Path(path)
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def is_transient_fs_error(message):
    """Returns True if failure text indicates a transient filesystem/9p read hiccup."""
    return bool(TRANSIENT_FS_RE.search(str(message or "")))


def detect_failed_details(status_path=None, results_path=None):
    """Returns {sample_id: error_message} for failed samples from status.json and results.json."""
    failed = {}
    if status_path is not None:
        status = load_json(status_path)
        if isinstance(status, dict):
            samples = status.get("samples")
            if isinstance(samples, dict):
                for name, entry in samples.items():
                    if isinstance(entry, dict) and entry.get("stage") == "failed" and is_sample_key(name):
                        key = name.strip()
                        msg = str(entry.get("message") or entry.get("error") or "").strip()
                        if key not in failed or (not failed[key] and msg):
                            failed[key] = msg
    if results_path is not None:
        results = load_json(results_path)
        if isinstance(results, dict):
            failures = results.get("failures")
            if isinstance(failures, dict):
                for name, msg in failures.items():
                    if is_sample_key(name):
                        key = name.strip()
                        text = str(msg or "").strip()
                        if key not in failed or (not failed[key] and text):
                            failed[key] = text
    return failed


def detect_failed(status_path=None, results_path=None):
    """Returns a sorted list of failed sample/accession IDs from status.json and results.json."""
    return sorted(detect_failed_details(status_path, results_path))


def load_blocklist(path):
    """Reads non-empty, non-comment accession lines from the blocklist file."""
    path = Path(path)
    if not path.is_file():
        return set(), False
    raw = path.read_text(encoding="utf-8")
    entries = set()
    raw_lines = []
    for line in raw.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        raw_lines.append(stripped)
        if is_sample_key(stripped):
            entries.add(stripped)
    already_canonical = raw_lines == sorted(entries) and raw == ("\n".join(sorted(entries)) + ("\n" if entries else ""))
    return entries, already_canonical


def run_id(run):
    """Extracts the primary accession or sample name identifier from a parsed [[runs]] entry."""
    if not isinstance(run, dict):
        return ""
    for field in ("accession", "name"):
        val = run.get(field)
        if isinstance(val, str) and val.strip():
            return val.strip()
    return ""


def parse_toml_runs(path):
    """Parses [[runs]] entries from a TOML file, returning a list of dicts."""
    path = Path(path)
    if not path.is_file():
        return []
    text = path.read_text(encoding="utf-8")
    try:
        data = tomllib.loads(text)
    except tomllib.TOMLDecodeError:
        return []
    runs = data.get("runs")
    if not isinstance(runs, list):
        return []
    return [r for r in runs if isinstance(r, dict) and run_id(r)]


def split_runs_toml(text):
    """Splits a dataset TOML into (header, [(block_text, ids_set)], trailing_tables)."""
    matches = list(RUNS_HEADER_RE.finditer(text))
    if not matches:
        return text, [], ""
    header = text[:matches[0].start()]
    blocks = []
    trailing = ""
    for idx, match in enumerate(matches):
        start = match.start()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(text)
        chunk = text[start:end]
        if idx + 1 == len(matches):
            after_first = NEXT_TABLE_RE.search(chunk, match.end() - start)
            if after_first:
                trailing = chunk[after_first.start():]
                chunk = chunk[:after_first.start()]
        ids = set()
        try:
            parsed = tomllib.loads(chunk)
            for item in parsed.get("runs", []):
                if isinstance(item, dict):
                    for field in ("accession", "name"):
                        val = item.get(field)
                        if isinstance(val, str) and val.strip():
                            ids.add(val.strip())
        except tomllib.TOMLDecodeError:
            for field in ("accession", "name"):
                m = re.search(rf'(?m)^{field}\s*=\s*"([^"]+)"', chunk)
                if m:
                    ids.add(m.group(1).strip())
        blocks.append((chunk, ids))
    return header, blocks, trailing


def prune_master_toml(master_path, failed_set, dry_run=False):
    """Removes [[runs]] blocks matching failed_set from master_path, preserving header and other runs."""
    master_path = Path(master_path)
    if not master_path.is_file() or not failed_set:
        return []
    text = master_path.read_text(encoding="utf-8")
    header, blocks, trailing = split_runs_toml(text)
    if not blocks:
        return []
    kept = []
    pruned = []
    for chunk, ids in blocks:
        matched = sorted(ids & failed_set)
        if matched:
            pruned.extend(matched)
        else:
            kept.append(chunk)
    if not pruned:
        return []
    pruned = sorted(set(pruned))
    if not dry_run:
        parts = []
        if header.rstrip("\n"):
            parts.append(header.rstrip("\n"))
        parts.extend(chunk.rstrip("\n") for chunk in kept)
        rebuilt = "\n\n".join(parts)
        if trailing.strip("\n"):
            rebuilt = (rebuilt + "\n\n" if rebuilt else "") + trailing.strip("\n")
        rebuilt += "\n"
        atomic_write_text(master_path, rebuilt)
    return pruned


def parse_age_years(record, note=""):
    """Returns donor age in years (float) from metadata record (or note fallback), or None."""
    if isinstance(record, dict):
        raw_years = record.get("donor_age_years")
        if raw_years is not None and not isinstance(raw_years, bool):
            try:
                val = float(raw_years)
                if math.isfinite(val) and 0.0 <= val <= 120.0:
                    return val
            except (TypeError, ValueError):
                pass
        raw_age = record.get("donor_age")
        if raw_age is not None and not isinstance(raw_age, bool):
            text = str(raw_age).strip()
            if text:
                for pat, scale in ((AGE_NUM_RE, 1.0), (AGE_MONTH_RE, 1.0 / 12.0), (AGE_WEEK_RE, 7.0 / 365.25), (AGE_DAY_RE, 1.0 / 365.25)):
                    m = pat.match(text)
                    if m:
                        val = float(m.group(1)) * scale
                        if math.isfinite(val) and 0.0 <= val <= 120.0:
                            return val
                m = AGE_RANGE_RE.match(text)
                if m:
                    lo, hi = float(m.group(1)), float(m.group(2))
                    if hi >= lo and hi - lo <= 10:
                        mid = (lo + hi) / 2.0
                        if math.isfinite(mid) and 0.0 <= mid <= 120.0:
                            return mid
    if note:
        m = NOTE_AGE_RE.search(note)
        if m:
            val = float(m.group(1))
            if math.isfinite(val) and 0.0 <= val <= 120.0:
                return val
    return None


def age_decade(age_years):
    if age_years is None:
        return None
    return int(age_years // 10)


def parse_depth_x(record):
    """Returns estimated WGS depth in X from estimated_depth_x or base_count."""
    if not isinstance(record, dict):
        return 0.0
    raw = record.get("estimated_depth_x")
    if raw is not None and not isinstance(raw, bool):
        try:
            val = float(raw)
            if math.isfinite(val) and val >= 0.0:
                return val
        except (TypeError, ValueError):
            pass
    bc = parse_int(record.get("base_count"))
    return bc / BASES_PER_1X if bc > 0 else 0.0


def parse_int(value):
    if value is None or isinstance(value, bool):
        return 0
    try:
        val = int(value)
        return val if val > 0 else 0
    except (TypeError, ValueError):
        return 0


def is_deep_primary_candidate(record):
    """Returns True if record belongs to a primary cohort and meets deep WGS thresholds."""
    if not isinstance(record, dict):
        return False
    if record.get("sample_group") not in PRIMARY_GROUPS:
        return False
    depth = parse_depth_x(record)
    if depth > 0:
        return depth >= MIN_DEPTH_X
    return parse_int(record.get("base_count")) >= MIN_BASE_COUNT


def depth_distance(depth_x):
    """Distance from the preferred 30-35x band, with midpoint 32.5x deterministic tie-break."""
    if 30.0 <= depth_x <= 35.0:
        band_dist = 0.0
    else:
        band_dist = min(abs(depth_x - 30.0), abs(depth_x - 35.0))
    return (band_dist, abs(depth_x - 32.5))


def select_replacements(needed, metadata, used_set, study_counts, replace_targets):
    """Selects up to `needed` deterministic deep primary-cohort replacements."""
    if needed <= 0 or not isinstance(metadata, dict):
        return []
    candidates = {}
    for key, rec in metadata.items():
        if not isinstance(rec, dict):
            continue
        acc = str(rec.get("accession") or key).strip()
        if not acc or acc in used_set or not is_deep_primary_candidate(rec):
            continue
        age = parse_age_years(rec)
        candidates[acc] = {
            "accession": acc,
            "record": rec,
            "study": str(rec.get("study") or "").strip(),
            "group": rec.get("sample_group"),
            "age": age,
            "decade": age_decade(age),
            "depth": parse_depth_x(rec),
        }

    chosen = []
    local_studies = Counter(study_counts)
    local_used = set(used_set)

    for idx in range(needed):
        target_acc = replace_targets[idx]["accession"] if idx < len(replace_targets) else None
        target_group = replace_targets[idx]["group"] if idx < len(replace_targets) else None
        target_decade = replace_targets[idx]["decade"] if idx < len(replace_targets) else None

        best_key = None
        best_item = None
        for acc, item in candidates.items():
            if acc in local_used:
                continue
            group_rank = 0 if (target_group is None or item["group"] == target_group) else 1
            decade_rank = 0 if (target_decade is None or item["decade"] == target_decade) else 1
            study_rank = local_studies[item["study"]] if item["study"] else 0
            age_present_rank = 0 if item["age"] is not None else 1
            d_rank = depth_distance(item["depth"])
            sort_key = (group_rank, decade_rank, study_rank, age_present_rank, d_rank, acc)
            if best_key is None or sort_key < best_key:
                best_key = sort_key
                best_item = item

        if best_item is None:
            break
        local_used.add(best_item["accession"])
        if best_item["study"]:
            local_studies[best_item["study"]] += 1
        chosen.append((best_item, target_acc))
    return chosen


def normalize_record(rec):
    """Maps cohort_group -> sample_group when sample_group is missing."""
    if not isinstance(rec, dict):
        return None
    if rec.get("sample_group"):
        return rec
    mapped = COHORT_GROUP_MAP.get(str(rec.get("cohort_group") or "").strip())
    if mapped:
        copy = dict(rec)
        copy["sample_group"] = mapped
        return copy
    return rec


def merge_metadata(primary_map, reserve_map):
    """Merges reserve_map into primary_map without overwriting primary_map keys."""
    merged = {}
    if isinstance(primary_map, dict):
        for k, v in primary_map.items():
            norm = normalize_record(v)
            if isinstance(norm, dict):
                merged[k] = norm
    if isinstance(reserve_map, dict):
        for k, v in reserve_map.items():
            if k in merged:
                continue
            norm = normalize_record(v)
            if isinstance(norm, dict):
                merged[k] = norm
    return merged


def _s3_exists(accession, timeout=8):
    req = urllib.request.Request(S3_URL_TMPL.format(accession), method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status == 200 and int(resp.headers.get("Content-Length") or 0) > 0
    except Exception:
        return False


def _classify_ena_row(row):
    text = " ".join(str(row.get(k) or "") for k in ("sample_title", "sample_alias", "study_title", "description", "tissue_type"))
    if row.get("cell_line") or EXCLUDE_CANDIDATE_RE.search(text):
        return None
    if TUMOR_RE.search(text):
        return "primary_tumor"
    if BLOOD_RE.search(text):
        return "primary_blood"
    return "primary_solid"


def fetch_ena_reserve(reserve_path, used_set, need=20, dry_run=False, limit=600, max_keep=160):
    """Queries ENA Portal API for fresh deep paired Illumina human WGS candidates verified on NCBI S3."""
    reserve_path = Path(reserve_path)
    existing = load_json(reserve_path)
    reserve_map = dict(existing) if isinstance(existing, dict) else {}
    target_keep = min(max_keep, max(need * 4, 120))
    params = urllib.parse.urlencode({
        "result": "read_run",
        "query": 'tax_eq(9606) AND library_strategy="WGS" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND base_count>=75000000000',
        "fields": "run_accession,study_accession,study_title,sample_accession,sample_alias,sample_title,base_count,fastq_bytes,read_count,instrument_model,description,tissue_type,cell_line",
        "format": "json",
        "limit": str(limit),
    })
    url = f"{ENA_SEARCH_URL}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            rows = json.loads(resp.read().decode("utf-8", "replace"))
    except Exception:
        return reserve_map
    if not isinstance(rows, list):
        return reserve_map

    candidates = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        acc = str(row.get("run_accession") or "").strip()
        if not acc or not is_sample_key(acc) or acc in used_set or acc in reserve_map:
            continue
        grp = _classify_ena_row(row)
        if not grp:
            continue
        bc = parse_int(row.get("base_count"))
        if bc < MIN_BASE_COUNT:
            continue
        depth = bc / BASES_PER_1X
        fq_bytes_raw = str(row.get("fastq_bytes") or "").split(";")
        fq_bytes = sum(parse_int(x) for x in fq_bytes_raw)
        rec = {
            "accession": acc,
            "study": str(row.get("study_accession") or "").strip(),
            "study_title": str(row.get("study_title") or "").strip(),
            "biosample": str(row.get("sample_accession") or "").strip(),
            "tissue": str(row.get("tissue_type") or "").strip(),
            "donor_age": "",
            "instrument": str(row.get("instrument_model") or "").strip(),
            "base_count": bc,
            "fastq_bytes": fq_bytes,
            "pairs": parse_int(row.get("read_count")),
            "estimated_depth_x": round(depth, 1),
            "sample_group": grp,
        }
        age_y = parse_age_years(rec, str(row.get("description") or ""))
        if age_y is not None:
            rec["donor_age_years"] = age_y
        candidates.append(rec)
    candidates.sort(key=lambda r: (0 if r.get("donor_age_years") is not None else 1, depth_distance(r["estimated_depth_x"]), r["accession"]))

    added = 0
    pool = candidates[:target_keep * 2]
    if pool:
        with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
            results = list(ex.map(lambda r: (r, _s3_exists(r["accession"])), pool))
        for rec, ok in results:
            if not ok:
                continue
            reserve_map[rec["accession"]] = rec
            added += 1
            if added >= target_keep:
                break

    if added and not dry_run:
        atomic_write_text(reserve_path, json.dumps(reserve_map, indent=2, sort_keys=True) + "\n")
    return reserve_map


def next_numbered_path(queue_dir, prefix, regex):
    """Returns the next free <prefix>NNN.toml path, checking queue_dir and queue_dir/done."""
    queue_dir = Path(queue_dir)
    max_idx = 0
    for folder in (queue_dir, queue_dir / "done"):
        if not folder.is_dir():
            continue
        for entry in folder.iterdir():
            if not entry.is_file():
                continue
            m = regex.match(entry.name)
            if m:
                max_idx = max(max_idx, int(m.group(1)))
    return queue_dir / f"{prefix}{max_idx + 1:03d}.toml"


def next_backfill_path(queue_dir):
    """Returns the next free q_backfill_NNN.toml path, checking queue_dir and queue_dir/done."""
    return next_numbered_path(queue_dir, "q_backfill_", BACKFILL_FILE_RE)


def render_retry_toml(runs):
    """Renders original [[runs]] entries queued for a one-time transient-FS retry on /work/reads."""
    lines = ["# Auto-generated one-time retry batch for transient filesystem read errors (tools/backfill_failed.py)"]
    for run in runs:
        rid = run_id(run)
        if not rid:
            continue
        lines.append("")
        lines.append("[[runs]]")
        if run.get("accession"):
            lines.append(f'accession = "{toml_escape(run["accession"])}"')
        elif run.get("name"):
            lines.append(f'name = "{toml_escape(run["name"])}"')
        if run.get("study"):
            lines.append(f'study = "{toml_escape(run["study"])}"')
        size_bytes = parse_int(run.get("bytes"))
        if size_bytes:
            lines.append(f"bytes = {size_bytes}")
        pairs = parse_int(run.get("pairs"))
        if pairs:
            lines.append(f"pairs = {pairs}")
        note = str(run.get("note") or "").strip()
        if "[fs-retry]" not in note:
            note = f"{note} [fs-retry]".strip()
        lines.append(f'note = "{toml_escape(note)}"')
    content = "\n".join(lines) + "\n"
    tomllib.loads(content)
    return content


def format_note(item, replaced_acc=None):
    rec = item["record"]
    desc = str(rec.get("description") or "").strip()
    if not desc:
        age = item["age"]
        age_lbl = (f"{age:.1f}y" if age < 2 else f"{age:.0f}y") if age is not None else "unknown"
        kind_lbl = "tumor" if item["group"] == "primary_tumor" else "normal"
        tissue = str(rec.get("tissue") or "").strip()[:30]
        title = str(rec.get("study_title") or "").strip()[:90]
        bc = parse_int(rec.get("base_count"))
        sz = parse_int(rec.get("fastq_bytes") or rec.get("bytes"))
        depth = item["depth"]
        parts = []
        if depth > 0:
            parts.append(f"~{depth:.0f}x")
        metrics = []
        if bc > 0:
            metrics.append(f"{bc / 1e9:.0f} Gb")
        if sz > 0:
            metrics.append(f"{sz / 1e9:.1f} GB")
        if metrics:
            parts.append(f"({', '.join(metrics)})")
        tissue_part = f" ({tissue})" if tissue else ""
        head = f"age={age_lbl} {kind_lbl}{tissue_part}"
        desc = f"{head}: {title}" if title else head
        if parts:
            desc = f"{desc} | {' '.join(parts)}"
    tag = f"[backfill for {replaced_acc}]" if replaced_acc else "[backfill]"
    return f"{desc} {tag}" if tag not in desc else desc


def render_backfill_toml(chosen):
    """Renders selected replacements in the exact [[runs]] TOML schema of datasets/queue_te/te_*.toml."""
    lines = ["# Auto-generated deep-only backfill batch (tools/backfill_failed.py)"]
    for item, replaced_acc in chosen:
        rec = item["record"]
        size_bytes = parse_int(rec.get("fastq_bytes") or rec.get("bytes"))
        pairs = parse_int(rec.get("pairs"))
        note = format_note(item, replaced_acc)
        lines.append("")
        lines.append("[[runs]]")
        lines.append(f'accession = "{toml_escape(item["accession"])}"')
        if item["study"]:
            lines.append(f'study = "{toml_escape(item["study"])}"')
        if size_bytes:
            lines.append(f"bytes = {size_bytes}")
        if pairs:
            lines.append(f"pairs = {pairs}")
        if note:
            lines.append(f'note = "{toml_escape(note)}"')
    content = "\n".join(lines) + "\n"
    tomllib.loads(content)  # sanity check before writing
    return content


def run_backfill(
    dataset="transposon_hgt_300",
    queue_dir="datasets/queue_te",
    metadata="datasets/te_cohort_metadata.json",
    status=None,
    results=None,
    blocklist="outputs/queue/failed_accessions.txt",
    target=DEFAULT_TARGET,
    prune_master=False,
    dry_run=False,
    reserve_metadata=DEFAULT_RESERVE,
    fs_retried=DEFAULT_FS_RETRIED,
    fetch_ena=False,
):
    master_path = Path("datasets") / f"{dataset}.toml"
    queue_path = Path(queue_dir)
    meta_path = Path(metadata)
    reserve_path = Path(reserve_metadata) if reserve_metadata else None
    fs_retried_path = Path(fs_retried) if fs_retried else None
    status_path = Path(status) if status is not None else Path("outputs") / dataset / "out" / "status.json"
    results_path = Path(results) if results is not None else Path("outputs") / dataset / "out" / "results.json"
    blocklist_path = Path(blocklist)

    failed_details = detect_failed_details(status_path, results_path)
    existing_blocklist, blocklist_canonical = load_blocklist(blocklist_path)
    fs_retried_set, fs_retried_canonical = load_blocklist(fs_retried_path) if fs_retried_path else (set(), True)

    retry_candidates = []
    perm_failed = []
    for acc in sorted(failed_details):
        if is_transient_fs_error(failed_details[acc]) and acc not in fs_retried_set and acc not in existing_blocklist:
            retry_candidates.append(acc)
        else:
            perm_failed.append(acc)

    new_failed = perm_failed
    blocked = existing_blocklist | set(perm_failed)

    if not dry_run and blocked and (blocked != existing_blocklist or not blocklist_canonical or not blocklist_path.is_file()):
        atomic_write_text(blocklist_path, "\n".join(sorted(blocked)) + "\n")

    master_runs = parse_toml_runs(master_path)
    queue_runs = []
    if queue_path.is_dir():
        for toml_file in sorted(queue_path.glob("*.toml")):
            queue_runs.extend(parse_toml_runs(toml_file))
    done_runs = []
    done_dir = queue_path / "done"
    if done_dir.is_dir():
        for toml_file in sorted(done_dir.glob("*.toml")):
            done_runs.extend(parse_toml_runs(toml_file))

    master_by_id = {}
    for run in master_runs:
        rid = run_id(run)
        if rid and rid not in master_by_id:
            master_by_id[rid] = run
    queue_by_id = {}
    for run in queue_runs:
        rid = run_id(run)
        if rid and rid not in queue_by_id:
            queue_by_id[rid] = run
    done_by_id = {}
    for run in done_runs:
        rid = run_id(run)
        if rid and rid not in done_by_id:
            done_by_id[rid] = run
    done_accs = set(done_by_id)

    master_accs = set(master_by_id)
    queue_accs = set(queue_by_id)

    retried = []
    wrote_retry = None
    pruned = []
    if prune_master:
        to_prune = set(blocked)
        retry_runs = []
        for acc in retry_candidates:
            run = master_by_id.get(acc) or done_by_id.get(acc)
            if run:
                retry_runs.append(run)
                retried.append(acc)
                to_prune.add(acc)
        if to_prune:
            pruned = prune_master_toml(master_path, to_prune, dry_run=dry_run)
        if retry_runs and not dry_run:
            retry_path = next_numbered_path(queue_path, "q_retry_", RETRY_FILE_RE)
            atomic_write_text(retry_path, render_retry_toml(retry_runs))
            wrote_retry = retry_path.as_posix()
            if fs_retried_path is not None:
                updated_retried = fs_retried_set | set(retried)
                if not fs_retried_canonical or updated_retried != fs_retried_set:
                    atomic_write_text(fs_retried_path, "\n".join(sorted(updated_retried)) + "\n")

    active_set = ((master_accs - set(retried)) | queue_accs | set(retried)) - blocked
    active_count = len(active_set)
    needed = max(0, int(target) - active_count)

    meta_raw = load_json(meta_path)
    reserve_raw = load_json(reserve_path) if reserve_path is not None else None
    meta_map = merge_metadata(meta_raw, reserve_raw)

    study_counts = Counter()
    for acc in active_set:
        run = master_by_id.get(acc) or queue_by_id.get(acc) or {}
        rec = meta_map.get(acc) if isinstance(meta_map.get(acc), dict) else {}
        study = str(run.get("study") or rec.get("study") or "").strip()
        if study:
            study_counts[study] += 1

    # Order failed accessions that need replacement: newly failed first, then other blocked master/queue IDs
    replace_order = list(new_failed)
    for acc in sorted(blocked):
        if acc not in replace_order and acc in (master_accs | queue_accs):
            replace_order.append(acc)

    replace_targets = []
    for acc in replace_order:
        rec = meta_map.get(acc) if isinstance(meta_map.get(acc), dict) else {}
        run = master_by_id.get(acc) or queue_by_id.get(acc) or {}
        grp = rec.get("sample_group")
        age = parse_age_years(rec, str(run.get("note") or ""))
        replace_targets.append({
            "accession": acc,
            "group": grp if grp in PRIMARY_GROUPS else None,
            "decade": age_decade(age),
        })

    used_set = master_accs | queue_accs | done_accs | blocked
    unused_candidates = sum(
        1 for k, rec in meta_map.items()
        if str(rec.get("accession") or k).strip() not in used_set and is_deep_primary_candidate(rec)
    )
    if fetch_ena and reserve_path is not None and unused_candidates < max(needed, 20):
        reserve_raw = fetch_ena_reserve(reserve_path, used_set, need=max(needed, 20), dry_run=dry_run)
        meta_map = merge_metadata(meta_raw, reserve_raw)

    chosen = select_replacements(needed, meta_map, used_set, study_counts, replace_targets)

    wrote = None
    if chosen and not dry_run:
        out_path = next_backfill_path(queue_path)
        atomic_write_text(out_path, render_backfill_toml(chosen))
        wrote = out_path.as_posix()

    replacements = [
        {
            "accession": item["accession"],
            "replaces": replaced_acc,
            "study": item["study"],
            "sample_group": item["group"],
            "age_years": item["age"],
            "estimated_depth_x": round(item["depth"], 1),
        }
        for item, replaced_acc in chosen
    ]

    summary = {
        "failed": new_failed,
        "retried": retried,
        "pruned": pruned,
        "active": active_count,
        "needed": needed,
        "replacements": replacements,
        "wrote": wrote,
        "wrote_retry": wrote_retry,
    }
    if dry_run:
        summary["dry_run"] = True
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--dataset", default="transposon_hgt_300")
    parser.add_argument("--queue-dir", default="datasets/queue_te")
    parser.add_argument("--metadata", default="datasets/te_cohort_metadata.json")
    parser.add_argument("--reserve-metadata", default=DEFAULT_RESERVE)
    parser.add_argument("--fs-retried", default=DEFAULT_FS_RETRIED)
    parser.add_argument("--status", default=None, help="Path to status.json (default: outputs/<dataset>/out/status.json)")
    parser.add_argument("--results", default=None, help="Path to results.json (default: outputs/<dataset>/out/results.json)")
    parser.add_argument("--blocklist", default="outputs/queue/failed_accessions.txt")
    parser.add_argument("--target", type=int, default=DEFAULT_TARGET)
    parser.add_argument("--prune-master", action="store_true", help="Remove failed [[runs]] blocks from datasets/<dataset>.toml")
    parser.add_argument("--no-fetch-ena", action="store_true", help="Disable live ENA Portal API reserve replenishment")
    parser.add_argument("--dry-run", action="store_true", help="Print JSON plan without writing files")
    args = parser.parse_args(argv)

    summary = run_backfill(
        dataset=args.dataset,
        queue_dir=args.queue_dir,
        metadata=args.metadata,
        status=args.status,
        results=args.results,
        blocklist=args.blocklist,
        target=args.target,
        prune_master=args.prune_master,
        dry_run=args.dry_run,
        reserve_metadata=args.reserve_metadata,
        fs_retried=args.fs_retried,
        fetch_ena=not args.no_fetch_ena,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
