"""Rebalance lgt_ageing Waves 4+ and expand/interleave the long-read cohort.

Preserves Waves 0-3 (datasets/lgt_ageing.toml + rows 1..103 of lgt_ageing_plan.json) verbatim.
Replaces unaged bulk Waves 4-22 with stratified, age-annotated, non-FFPE, non-LCL, non-WGA
Clonal (~40%) + Aged/Barrier Primary Bulk WGS (~60%), rotating across all 5 age brackets and
tissues. Expands & interleaves PacBio HiFi + ONT PromethION (~180 runs) into Wave LR-0..LR-N
and unifies planned long-read rows into datasets/lgt_ageing_plan.json so #/samples displays
all 4 modalities live.

Usage:
    python3.14 tools/rebalance_lgt_waves.py
"""
from __future__ import annotations

import csv
import io
import json
import pathlib
import re
import time
import tomllib
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

REPO = pathlib.Path(__file__).resolve().parent.parent
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_FIELDS = (
    "run_accession,study_accession,sample_accession,secondary_sample_accession,"
    "study_title,sample_alias,sample_title,instrument_model,instrument_platform,"
    "library_strategy,library_layout,base_count,fastq_bytes,submitted_bytes,"
    "fastq_ftp,submitted_ftp"
)
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

BRACKETS = ("0-19", "20-39", "40-59", "60-79", "80+")
FFPE_RE = re.compile(r"\b(?:ffpe|formalin[- ]fixed|paraffin)\b", re.I)
WGA_RE = re.compile(r"\b(?:wga|mda|pta|malbac|multiple displacement|whole[- ]genome amplif)\b", re.I)
LCL_RE = re.compile(r"\b(?:lcl|lymphoblast|cell line|hela|hek293|293t|gm\d{4,}|na\d{4,}|hg0\d{3}|bc-3|bcbl)\b", re.I)
BAD_AGE_RE = re.compile(
    r"\b(?:restricted|missing|unknown|unclear|not\s+(?:applicable|available|collected|provided|reported)|"
    r"na|n/a|none|null|fetal|foetal|embryo|pcw|gestat|passage|div|bp|bc|bce)\b",
    re.I,
)
NORMAL_GUARD_RE = re.compile(
    r"\b(?:normal|non[- ]?cancer(?:ous)?|non[- ]?tumou?r|adjacent|matched\s+normal|"
    r"paracancer|healthy|unaffected|germline|benign)\b",
    re.I,
)
TUMOR_RE = re.compile(
    r"\b(?:tumou?r|cancer|carcinoma|sarcoma|leuka?emia|lymphoma|melanoma|myeloma|"
    r"glioma|glioblastoma|neoplasm|malignant|metasta\w*|hcc|pdac|crc|aml|cll|mds|nsclc)\b",
    re.I,
)
MUCOSAL_RE = re.compile(r"\b(?:colon|colorectal|rectum|gastric|stomach|esophag|oesophag|airway|bronch|mucosal|intestin|gut|duoden)\b", re.I)
ORAL_RE = re.compile(r"\b(?:saliva|buccal|oral|periodont|gingiv|plaque|tongue|pharyn)\b", re.I)

# Short-read studies for Waves 4-22 (strictly non-tumor, non-FFPE, non-LCL, aged)
SHORTREAD_CLONAL_STUDIES = [
    ("PRJNA1206464", "normal", "Phase 1 normal HSC clonal colony WGS"),
    ("PRJNA1058953", "post_chemo", "Phase 1 PBSC clonal colony WGS [post-chemo]"),
]

SHORTREAD_BULK_STUDIES = [
    # (bioproject, cap, ctx_override, require_normal_word, label)
    ("PRJNA788492", 95, "other", False, "Phase 1 aged blood WGS (80+ enriched)"),
    ("PRJNA799597", 105, "other", False, "Phase 1 deep somatic brain/DRG WGS (70-85)"),
    ("PRJNA636606", 10, "other", False, "Phase 1 aged brain/kidney/liver Illumina WGS (76-92)"),
    ("PRJNA681391", 55, "mucosal", True, "Phase 1 normal colon mucosa WGS"),
    ("PRJNA1053897", 20, "oral", True, "Phase 1 normal adjacent oral/mucosal epithelium WGS"),
    ("PRJNA521672", 30, "mucosal", True, "Phase 1 normal gastric mucosa WGS"),
    ("PRJNA984762", 25, "mucosal", True, "Phase 1 non-tumor adjacent esophagus WGS"),
    ("PRJNA504942", 50, "other", True, "Phase 1 matched non-cancerous liver WGS"),
    ("PRJNA985804", 50, "other", False, "Phase 1 normal prostate glands WGS"),
    ("PRJNA1116808", 25, "oral", False, "Phase 1 normal periodontium WGS"),
    ("PRJNA284338", 40, "other", False, "Phase 1 primary ageing blood/saliva WGS"),
    ("PRJNA630677", 40, "other", False, "Phase 1 primary human WGS"),
    ("PRJNA1173221", 50, "other", False, "Phase 1 young/mid-age blood/saliva WGS"),
]

# Long-read studies (~180 total interleaved: 2 HBV controls + ~78 HiFi + ~100 ONT)
HIFI_STUDIES = [
    ("PRJNA1108179", 56, "HiFi primary blood (Sequel IIe + Revio)"),
    ("PRJNA1069647", 10, "HiFi primary myometrium"),
    ("PRJNA1233893", 13, "HiFi young primary blood"),
]
ONT_STUDIES = [
    ("PRJNA636606", 40, "ONT aged brain/kidney/liver (76-92)"),
    ("PRJNA1480032", 30, "ONT primary peripheral blood (19-73, compact)"),
    ("PRJNA1108179", 20, "ONT primary blood (matched w/ HiFi study)"),
    ("PRJNA1083482", 18, "ONT aged frontal cortex (67-92)"),
    ("PRJNA1376494", 12, "ONT aged prefrontal cortex (70-89)"),
]


def _fetch_text(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby-rebalancer/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def ena_query(query: str, limit: int = 800) -> list[dict]:
    url = ENA_API + "?" + urllib.parse.urlencode({
        "result": "read_run",
        "query": query,
        "fields": ENA_FIELDS,
        "format": "tsv",
        "limit": limit,
    })
    for attempt in range(3):
        try:
            txt = _fetch_text(url, timeout=90)
            return list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
        except Exception as exc:
            if attempt == 2:
                print(f"  WARN ENA failed ({query[:60]}): {exc}")
                return []
            time.sleep(2 * (attempt + 1))
    return []


def parse_size(row: dict) -> int:
    for col in ("fastq_bytes", "submitted_bytes"):
        raw = (row.get(col) or "").strip()
        if not raw:
            continue
        vals = [int(x) for x in raw.split(";") if x.strip().isdigit()]
        if vals:
            return sum(vals)
    return 0


def parse_clean_age(raw: str) -> float | None:
    if not raw:
        return None
    s = str(raw).strip()
    if not s or BAD_AGE_RE.search(s):
        return None
    # Handle European decimal commas like "56,71"
    if re.match(r"^\d{1,3},\d{1,2}$", s):
        s = s.replace(",", ".")
    m = re.match(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)?\s*$", s, re.I)
    if m:
        val = float(m.group(1))
        return round(val, 1) if 0.0 <= val <= 115.0 else None
    mr = re.match(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:-|–|to)\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)?\s*$", s, re.I)
    if mr:
        a, b = float(mr.group(1)), float(mr.group(2))
        if 0.0 <= a <= b <= 115.0 and (b - a) <= 15.0:
            return round(0.5 * (a + b), 1)
    if re.match(r"^(?:>=\s*90|>\s*89|90\s*\+)\b", s, re.I):
        return 90.0
    return None


def age_bracket(age_y: float | None) -> str:
    if age_y is None:
        return "no_age"
    if age_y < 20:
        return "0-19"
    if age_y < 40:
        return "20-39"
    if age_y < 60:
        return "40-59"
    if age_y < 80:
        return "60-79"
    return "80+"


def is_tumor_sample(tissue: str, sample_title: str, disease: str, sample_alias: str = "", require_normal: bool = False) -> bool:
    """Rejects tumor/cancer samples while properly allowing 'non-cancerous' / 'non-tumor' / 'normal'."""
    primary_blob = " ".join([tissue or "", sample_title or "", sample_alias or ""])
    has_normal = bool(NORMAL_GUARD_RE.search(primary_blob))
    # Strip safe negated phrases before checking tumor keywords
    cleaned = re.sub(r"\b(?:non[- ]?cancer(?:ous)?|non[- ]?tumou?r|paracancer(?:ous)?|tumor[- ]?free|cancer[- ]?free|adjacent\s+normal|matched\s+normal)\b", " ", primary_blob, flags=re.I)
    if require_normal:
        if not has_normal:
            return True
        return bool(TUMOR_RE.search(cleaned))
    if TUMOR_RE.search(cleaned):
        return True
    if not has_normal and disease:
        d_clean = re.sub(r"\b(?:non[- ]?cancer(?:ous)?|non[- ]?tumou?r|healthy|normal)\b", " ", disease, flags=re.I)
        if re.search(r"\b(?:tumou?r|cancer\s+tissue|carcinoma\s+sample|primary\s+tumor|metasta\w*)\b", d_clean, re.I):
            return True
    return False


def infer_ctx(tissue: str, sample_title: str, fallback: str = "other") -> str:
    if fallback and fallback != "other":
        return fallback
    blob = f"{tissue} {sample_title}"
    if ORAL_RE.search(blob):
        return "oral"
    if MUCOSAL_RE.search(blob):
        return "mucosal"
    return "other"


def fetch_biosamples(accessions: list[str], cache: dict[str, dict]) -> dict[str, dict]:
    """Batch-fetch NCBI BioSample XML attributes (skipping accessions already in `cache`)."""
    out = dict(cache)
    todo = sorted({a for a in accessions if a and a.startswith("SAM") and a not in out})
    if not todo:
        return out
    print(f"  Fetching {len(todo)} BioSample XML records from NCBI...")
    for i in range(0, len(todo), 80):
        chunk = todo[i:i + 80]
        url = NCBI_EFETCH + "?" + urllib.parse.urlencode({"db": "biosample", "id": ",".join(chunk), "retmode": "xml"})
        try:
            xml_txt = _fetch_text(url, timeout=60)
            root = ET.fromstring(xml_txt)
        except Exception as exc:
            print(f"  WARN BioSample chunk {i}: {exc}")
            time.sleep(1.0)
            continue
        for bs in root.findall(".//BioSample"):
            acc = bs.attrib.get("accession", "")
            if not acc:
                continue
            attrs: dict[str, str] = {}
            for a in bs.findall(".//Attribute"):
                key = (a.attrib.get("harmonized_name") or a.attrib.get("attribute_name") or "").strip().lower()
                val = (a.text or "").strip()
                if key and val:
                    attrs[key] = val
            title = (bs.findtext(".//Description/Title") or "").strip()
            raw_age = ""
            for k in ("age", "host_age", "donor_age", "age_at_collection", "age_years"):
                if attrs.get(k):
                    raw_age = attrs[k]
                    break
            age_y = parse_clean_age(raw_age)
            blob = " ".join([title, *attrs.values()])
            tissue = attrs.get("tissue") or attrs.get("source_name") or attrs.get("body_site") or attrs.get("cell_type") or ""
            disease = attrs.get("disease") or attrs.get("disease_state") or attrs.get("phenotype") or ""
            cl = attrs.get("cell_line") or ""
            out[acc] = {
                "biosample": acc,
                "sample_title": title,
                "tissue": tissue,
                "disease": disease,
                "donor_sex": attrs.get("sex") or attrs.get("gender") or attrs.get("host_sex") or "",
                "cell_line": cl,
                "donor_age": raw_age if age_y is not None else "",
                "donor_age_years": age_y,
                "is_ffpe": bool(FFPE_RE.search(blob)),
                "is_wga": bool(WGA_RE.search(blob)),
                "is_lcl": bool(cl or LCL_RE.search(f"{tissue} {cl} {title}")),
                "raw_attrs": {k: attrs[k] for k in ("treatment", "chemo", "chemotherapy", "isolation_source", "sample_type") if k in attrs},
            }
        time.sleep(0.25)
    return out


def toml_escape(s: str) -> str:
    return str(s or "").replace("\\", "\\\\").replace('"', '\\"').replace("\n", " ").replace("\r", " ").strip()


def write_toml_runs(path: pathlib.Path, header: str, runs: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [header.rstrip(), ""]
    for r in runs:
        lines.append("[[runs]]")
        lines.append(f'accession = "{toml_escape(r["accession"])}"')
        if r.get("study"):
            lines.append(f'study = "{toml_escape(r["study"])}"')
        if r.get("bytes"):
            lines.append(f'bytes = {int(r["bytes"])}')
        if r.get("modality"):
            lines.append(f'modality = "{toml_escape(r["modality"])}"')
        if r.get("sample_group"):
            lines.append(f'sample_group = "{toml_escape(r["sample_group"])}"')
        if r.get("note"):
            lines.append(f'note = "{toml_escape(r["note"])}"')
        if r.get("fastq_ftp"):
            lines.append(f'# fastq_ftp = {r["fastq_ftp"]}')
        if r.get("submitted_ftp"):
            lines.append(f'# submitted_ftp = {r["submitted_ftp"]}')
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def stratified_distribute(items: list[dict], n_waves: int, sizes: list[int], tag_fn=None) -> list[list[dict]]:
    """Round-robin items stratified by (age_bracket, study/ctx) across waves up to `sizes`."""
    buckets: dict[tuple, list[dict]] = defaultdict(list)
    for it in items:
        key = tag_fn(it) if tag_fn else (age_bracket(it.get("donor_age_years")), it.get("tissue_context", "other"), it.get("study", ""))
        buckets[key].append(it)
    # Sort buckets so rare brackets (80+, 0-19) get placed evenly across all waves
    ordered_keys = sorted(buckets.keys(), key=lambda k: (BRACKETS.index(k[0]) if k[0] in BRACKETS else 9, str(k)))
    # Build flat interleaved sequence across buckets
    flat: list[dict] = []
    idxs = {k: 0 for k in ordered_keys}
    while True:
        moved = False
        for k in ordered_keys:
            b = buckets[k]
            if idxs[k] < len(b):
                flat.append(b[idxs[k]])
                idxs[k] += 1
                moved = True
        if not moved:
            break
    waves = [[] for _ in range(n_waves)]
    wi = 0
    for it in flat:
        tries = 0
        while tries < n_waves and len(waves[wi]) >= sizes[wi]:
            wi = (wi + 1) % n_waves
            tries += 1
        if tries >= n_waves:
            break
        waves[wi].append(it)
        wi = (wi + 1) % n_waves
    return waves


def summarize_group(title: str, items: list[dict]) -> None:
    mods = Counter(r.get("modality", "bulk") for r in items)
    ages = Counter(age_bracket(r.get("donor_age_years")) for r in items)
    ctxs = Counter(r.get("tissue_context", "other") for r in items)
    sts = Counter(r.get("study", "?") for r in items)
    print(f"  {title:12s} n={len(items):3d} mods={dict(mods)} ages={{'0-19':{ages['0-19']},'20-39':{ages['20-39']},'40-59':{ages['40-59']},'60-79':{ages['60-79']},'80+':{ages['80+']},'na':{ages['no_age']}}} ctx={dict(ctxs)} studies={len(sts)}")


def main() -> None:
    meta_path = REPO / "datasets" / "sample_metadata.json"
    meta: dict[str, dict] = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.exists() else {}

    # Seed BioSample cache from existing sample_metadata.json
    bs_cache: dict[str, dict] = {}
    for acc, v in meta.items():
        bs = v.get("biosample")
        if bs and bs.startswith("SAM") and (v.get("donor_age_years") is not None or v.get("tissue")):
            age_y = v.get("donor_age_years")
            if age_y is None and v.get("donor_age"):
                age_y = parse_clean_age(str(v.get("donor_age")))
            tissue = v.get("tissue") or ""
            title = v.get("sample_title") or ""
            cl = v.get("cell_line") or ""
            blob = f"{tissue} {title} {cl} {v.get('description') or ''}"
            bs_cache[bs] = {
                "biosample": bs,
                "sample_title": title,
                "tissue": tissue,
                "disease": v.get("disease") or "",
                "donor_sex": v.get("donor_sex") or "",
                "cell_line": cl,
                "donor_age": v.get("donor_age") or (str(int(age_y)) if age_y is not None else ""),
                "donor_age_years": age_y,
                "is_ffpe": bool(FFPE_RE.search(blob)),
                "is_wga": bool(WGA_RE.search(blob)),
                "is_lcl": bool(cl or LCL_RE.search(f"{tissue} {cl} {title}")),
                "raw_attrs": {},
            }

    # 1. Preserve Waves 0-3 verbatim
    w03_toml = tomllib.loads((REPO / "datasets" / "lgt_ageing.toml").read_text(encoding="utf-8"))
    w03_runs = w03_toml.get("runs", [])
    w03_accs = {r["accession"] for r in w03_runs}
    old_plan = json.loads((REPO / "datasets" / "lgt_ageing_plan.json").read_text(encoding="utf-8"))
    preserved_plan = [r for r in old_plan[:len(w03_runs)] if r.get("accession") in w03_accs]
    assert len(preserved_plan) == len(w03_runs) == 103, f"Expected 103 preserved Waves 0-3 rows, got {len(preserved_plan)}"
    seen_sr_accs = set(w03_accs)
    seen_sr_bs = {meta.get(a, {}).get("biosample") for a in w03_accs if meta.get(a, {}).get("biosample")}
    print(f"1/5 Preserved Waves 0-3: {len(preserved_plan)} runs ({len(seen_sr_bs)} unique BioSamples)")

    # Archive evicted old queue_lgt/ files (PRJEB15299, PRJNA1129131, etc.) into phase2 reserve
    q1 = REPO / "datasets" / "queue_lgt"
    q2 = REPO / "datasets" / "queue_lgt_phase2"
    q2.mkdir(parents=True, exist_ok=True)
    evicted_runs = []
    for old_f in sorted(q1.glob("lgt_*.toml")):
        d = tomllib.loads(old_f.read_text(encoding="utf-8"))
        for r in d.get("runs", []):
            if r.get("study") in ("PRJEB15299", "PRJNA1129131"):
                evicted_runs.append(r)

    # 2. Query ENA for all short-read Clonal + Bulk candidate studies
    print("2/5 Querying ENA for short-read Clonal & Aged/Barrier Bulk WGS studies...")
    all_sr_raw: dict[str, list[dict]] = {}
    for bp, _, _ in SHORTREAD_CLONAL_STUDIES:
        rows = ena_query(f'study_accession="{bp}" AND library_strategy="WGS" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606)', limit=1000)
        all_sr_raw[bp] = rows
        print(f"  {bp} (clonal pool): {len(rows)} ENA rows")
    for bp, cap, _, _, _ in SHORTREAD_BULK_STUDIES:
        rows = ena_query(f'study_accession="{bp}" AND library_strategy="WGS" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606)', limit=max(cap * 4, 300))
        all_sr_raw[bp] = rows
        print(f"  {bp} (bulk pool):   {len(rows)} ENA rows")

    # Query ENA for Long-read studies
    print("3/5 Querying ENA for PacBio HiFi & ONT PromethION studies...")
    old_lr_runs = tomllib.loads((REPO / "datasets" / "addons" / "lgt_longread_phase1.toml").read_text(encoding="utf-8")).get("runs", [])
    old_lr_accs = {r["accession"] for r in old_lr_runs}
    all_lr_raw: dict[tuple[str, str], list[dict]] = {}
    for bp, cap, _ in HIFI_STUDIES:
        rows = ena_query(f'study_accession="{bp}" AND tax_eq(9606) AND instrument_platform="PACBIO_SMRT"', limit=300)
        all_lr_raw[("hifi", bp)] = rows
        print(f"  {bp} (hifi): {len(rows)} ENA rows")
    for bp, cap, _ in ONT_STUDIES:
        rows = ena_query(f'study_accession="{bp}" AND tax_eq(9606) AND instrument_platform="OXFORD_NANOPORE"', limit=400)
        all_lr_raw[("ont", bp)] = rows
        print(f"  {bp} (ont):  {len(rows)} ENA rows")

    # Batch-fetch BioSample XML for everything not cached
    bs_needed = []
    for rows in list(all_sr_raw.values()) + list(all_lr_raw.values()):
        for r in rows:
            if r.get("sample_accession"):
                bs_needed.append(r["sample_accession"])
    bs_map = fetch_biosamples(bs_needed, bs_cache)
    print(f"  Total BioSample cache: {len(bs_map)} records")

    # 3. Filter & select 564 Short-read runs (target ~226 Clonal + ~338 Aged/Barrier Bulk)
    TOTAL_SR_NEED = 564  # 103 + 564 = 667 Phase 1 short-read target
    TARGET_CLONAL = 226  # ~40% of 564
    TARGET_BULK = TOTAL_SR_NEED - TARGET_CLONAL  # 338 (~60%)

    def make_sr_entry(row: dict, bp: str, mod: str, label: str, ctx_ovr: str = "other", disease_arm: str = "normal") -> dict | None:
        acc = row.get("run_accession", "")
        if not acc or acc in seen_sr_accs:
            return None
        sz = parse_size(row)
        if not (5e9 <= sz <= 140e9):
            return None
        bs_acc = row.get("sample_accession", "")
        bs = bs_map.get(bs_acc, {})
        if not bs or bs.get("is_ffpe") or bs.get("is_wga") or bs.get("is_lcl"):
            return None
        if bs.get("donor_age_years") is None:
            return None
        tis = bs.get("tissue") or ""
        stitle = bs.get("sample_title") or row.get("sample_title") or ""
        salias = row.get("sample_alias") or ""
        dis = bs.get("disease") or ""
        if FFPE_RE.search(f"{row.get('study_title','')} {stitle} {salias}") or WGA_RE.search(f"{stitle} {salias}"):
            return None
        return {
            "accession": acc,
            "study": bp,
            "study_title": row.get("study_title", ""),
            "biosample": bs_acc,
            "instrument": row.get("instrument_model", ""),
            "bytes": sz,
            "modality": mod,
            "wga": False,
            "tissue_context": infer_ctx(tis, stitle, ctx_ovr),
            "sample_group": "primary_blood" if re.search(r"blood|pbmc|saliva|buccal|marrow|stem cell|pbsc|hsc", f"{tis} {stitle}", re.I) else "primary_solid",
            "sample_title": stitle,
            "tissue": tis,
            "disease": dis,
            "donor_sex": bs.get("donor_sex", ""),
            "cell_line": "",
            "donor_age": bs.get("donor_age", ""),
            "donor_age_years": bs["donor_age_years"],
            "disease_arm": disease_arm,
            "note": f"{label} | {row.get('instrument_model', '')}",
            "fastq_ftp": row.get("fastq_ftp", ""),
            "submitted_ftp": row.get("submitted_ftp", ""),
        }

    # Clonal selection
    clonal_pool: list[dict] = []
    for bp, arm, label in SHORTREAD_CLONAL_STUDIES:
        by_bs: dict[str, dict] = {}
        for row in all_sr_raw[bp]:
            ent = make_sr_entry(row, bp, "clonal", label, "other", arm)
            if not ent or ent["biosample"] in seen_sr_bs:
                continue
            tis = ent["tissue"]
            stitle = ent["sample_title"]
            if is_tumor_sample(tis, stitle, ent["disease"], row.get("sample_alias", "")):
                continue
            cur = by_bs.get(ent["biosample"])
            if cur is None or ent["bytes"] < cur["bytes"]:
                by_bs[ent["biosample"]] = ent
        chosen = sorted(by_bs.values(), key=lambda x: (age_bracket(x["donor_age_years"]), x["bytes"], x["accession"]))
        # For PRJNA1058953 keep only what's flagged clonal in sample_metadata OR clearly colony/clone (avoid mixing bulk)
        if bp == "PRJNA1058953":
            pref = [x for x in chosen if (meta.get(x["accession"], {}).get("modality") == "clonal") or re.search(r"colon|clone|single|hsc|hpc|expanded", f"{x['sample_title']} {x['tissue']}", re.I)]
            if len(pref) >= 100:
                chosen = pref
        # Cap PRJNA1206464 at all available (or 143) so Waves 4-22 mix BOTH normal HSC + post-chemo PBSC
        if bp == "PRJNA1206464":
            chosen = chosen[:143]
        print(f"  Clonal {bp} ({arm}): {len(chosen)} clean aged unique BioSamples")
        for x in chosen:
            seen_sr_accs.add(x["accession"])
            seen_sr_bs.add(x["biosample"])
            clonal_pool.append(x)

    # Interleave clonal studies & trim to TARGET_CLONAL
    clonal_by_st = defaultdict(list)
    for x in clonal_pool:
        clonal_by_st[x["study"]].append(x)
    clonal_picked: list[dict] = []
    # Balance PRJNA1206464 (normal HSC) first, interleaved with PRJNA1058953 (post-chemo)
    c_keys = [bp for bp, _, _ in SHORTREAD_CLONAL_STUDIES if clonal_by_st[bp]]
    c_idx = {k: 0 for k in c_keys}
    while len(clonal_picked) < TARGET_CLONAL:
        moved = False
        for k in c_keys:
            if c_idx[k] < len(clonal_by_st[k]):
                clonal_picked.append(clonal_by_st[k][c_idx[k]])
                c_idx[k] += 1
                moved = True
                if len(clonal_picked) >= TARGET_CLONAL:
                    break
        if not moved:
            break
    # Note: PRJNA1206464/PRJNA1058953 unpicked stay available if needed? No, bulk fills exact rest.
    print(f"  Selected clonal: {len(clonal_picked)} (by study: {dict(Counter(x['study'] for x in clonal_picked))})")

    # Bulk selection (aged & barrier primary tissue)
    bulk_by_st: dict[str, list[dict]] = {}
    bulk_need = TOTAL_SR_NEED - len(clonal_picked)
    for bp, cap, ctx_ovr, req_norm, label in SHORTREAD_BULK_STUDIES:
        by_bs: dict[str, dict] = {}
        for row in all_sr_raw[bp]:
            ent = make_sr_entry(row, bp, "bulk", label, ctx_ovr, "normal")
            if not ent or ent["biosample"] in seen_sr_bs:
                continue
            if is_tumor_sample(ent["tissue"], ent["sample_title"], ent["disease"], row.get("sample_alias", ""), require_normal=req_norm):
                continue
            if bp == "PRJNA1116808" and re.search(r"periodontitis", ent["disease"], re.I):
                ent["tissue_context"] = "oral"
            cur = by_bs.get(ent["biosample"])
            if cur is None or ent["bytes"] < cur["bytes"]:
                by_bs[ent["biosample"]] = ent
        # Stratify inside each study across age brackets so we get full age span (incl. 80+ and 0-19!)
        cands = list(by_bs.values())
        if bp == "PRJNA788492":
            # Prioritize 80+ and 60-79 first from whole blood
            cands.sort(key=lambda x: (0 if x["donor_age_years"] >= 80 else (1 if x["donor_age_years"] >= 60 else 2), x["bytes"], x["accession"]))
        elif bp == "PRJNA1173221":
            # Prioritize young 0-19 and 20-39 to balance every wave
            cands.sort(key=lambda x: (0 if x["donor_age_years"] < 20 else (1 if x["donor_age_years"] < 40 else 2), x["bytes"], x["accession"]))
        else:
            cands.sort(key=lambda x: (age_bracket(x["donor_age_years"]), x["bytes"], x["accession"]))
        # Take up to cap
        chosen = cands[:cap]
        print(f"  Bulk   {bp}: {len(cands)} clean aged unique -> kept {len(chosen)} (80+={sum(x['donor_age_years']>=80 for x in chosen)}, 0-19={sum(x['donor_age_years']<20 for x in chosen)}, ctx={dict(Counter(x['tissue_context'] for x in chosen))})")
        bulk_by_st[bp] = chosen
        for x in chosen:
            seen_sr_accs.add(x["accession"])
            seen_sr_bs.add(x["biosample"])

    # Build bulk pool keeping ALL barrier-tissue (mucosal/oral) + ALL 80+ + ALL 0-19 first, then round-robin rest
    bulk_flat: list[dict] = []
    priority_bulk = []
    rest_by_st: dict[str, list[dict]] = defaultdict(list)
    for bp, items in bulk_by_st.items():
        for x in items:
            if x["tissue_context"] in ("mucosal", "oral") or x["donor_age_years"] >= 80 or x["donor_age_years"] < 20:
                priority_bulk.append(x)
            else:
                rest_by_st[bp].append(x)
    # Deduplicate priority_bulk cap only if it exceeds bulk_need
    bulk_flat.extend(priority_bulk[:bulk_need])
    # Round-robin remaining studies
    r_keys = list(rest_by_st.keys())
    r_idx = {k: 0 for k in r_keys}
    while len(bulk_flat) < bulk_need:
        moved = False
        for k in r_keys:
            if r_idx[k] < len(rest_by_st[k]):
                bulk_flat.append(rest_by_st[k][r_idx[k]])
                r_idx[k] += 1
                moved = True
                if len(bulk_flat) >= bulk_need:
                    break
        if not moved:
            break
    print(f"  Selected bulk:   {len(bulk_flat)} (target {bulk_need}; 80+={sum(x['donor_age_years']>=80 for x in bulk_flat)}, mucosal={sum(x['tissue_context']=='mucosal' for x in bulk_flat)}, oral={sum(x['tissue_context']=='oral' for x in bulk_flat)})")

    # Distribute Clonal (~12/wave) and Bulk (~18/wave) into 19 waves (lgt_004..lgt_022)
    wave_sizes = [30] * 18 + [24]  # sum = 564
    clonal_sizes = [round(sz * len(clonal_picked) / TOTAL_SR_NEED) for sz in wave_sizes]
    # Exact sum adjustment
    diff_c = len(clonal_picked) - sum(clonal_sizes)
    for i in range(abs(diff_c)):
        clonal_sizes[i % len(clonal_sizes)] += 1 if diff_c > 0 else -1
    bulk_sizes = [wave_sizes[i] - clonal_sizes[i] for i in range(len(wave_sizes))]

    clonal_waves = stratified_distribute(clonal_picked, len(wave_sizes), clonal_sizes, tag_fn=lambda x: (age_bracket(x["donor_age_years"]), x["study"]))
    bulk_waves = stratified_distribute(bulk_flat, len(wave_sizes), bulk_sizes, tag_fn=lambda x: (age_bracket(x["donor_age_years"]), x["tissue_context"], x["study"]))

    shortread_waves: list[list[dict]] = []
    for i in range(len(wave_sizes)):
        # Interleave Clonal and Bulk inside each wave
        cw, bw = clonal_waves[i], bulk_waves[i]
        merged: list[dict] = []
        ci = bi = 0
        while ci < len(cw) or bi < len(bw):
            if bi < len(bw):
                merged.append(bw[bi]); bi += 1
            if ci < len(cw):
                merged.append(cw[ci]); ci += 1
            if bi < len(bw) and len(bw) - bi > len(cw) - ci:
                merged.append(bw[bi]); bi += 1
        shortread_waves.append(merged)

    # 4. Build ~180 interleaved Long-read cohort (2 HBV controls + ~78 HiFi + ~100 ONT)
    print("4/5 Building interleaved HiFi/ONT long-read cohort (~180 runs)...")
    lr_controls = []
    seen_lr_accs = set()
    for r in old_lr_runs:
        if r.get("study") == "PRJNA956059":
            lr_controls.append({
                "accession": r["accession"],
                "study": "PRJNA956059",
                "modality": "ont",
                "bytes": int(r.get("bytes") or 120_000_000_000),
                "sample_group": "control_primary",
                "tissue": "stomach",
                "tissue_context": "mucosal",
                "donor_age": "",
                "donor_age_years": None,
                "biosample": "",
                "note": r.get("note") or "HBV gastric positive control (Wave LR-0)",
                "fastq_ftp": "",
                "submitted_ftp": "",
            })
            seen_lr_accs.add(r["accession"])

    def collect_lr_pool(specs: list[tuple[str, int, str]], mod: str, prefer_bs: set[str] | None = None) -> list[dict]:
        picked_all: list[dict] = []
        seen_bs_plat: set[str] = set()
        for bp, cap, label in specs:
            by_bs: dict[str, dict] = {}
            for row in all_lr_raw[(mod, bp)]:
                acc = row.get("run_accession", "")
                if not acc or acc in seen_lr_accs:
                    continue
                bs_acc = row.get("sample_accession", "") or acc
                bs = bs_map.get(bs_acc, {})
                tis = bs.get("tissue") or ""
                if re.search(r"restricted access", tis, re.I):
                    continue
                if bs.get("is_ffpe") or bs.get("is_lcl") or bs.get("is_wga"):
                    continue
                # For PRJNA1108179 keep existing queued runs even if age wasn't populated; otherwise require clean age
                age_y = bs.get("donor_age_years")
                if age_y is None and acc not in old_lr_accs:
                    continue
                sz = parse_size(row)
                if sz < 5_000_000_000:
                    continue
                ent = {
                    "accession": acc,
                    "study": bp,
                    "study_title": row.get("study_title", ""),
                    "biosample": bs_acc if bs_acc.startswith("SAM") else "",
                    "instrument": row.get("instrument_model", ""),
                    "bytes": sz,
                    "modality": mod,
                    "wga": False,
                    "tissue_context": infer_ctx(tis, bs.get("sample_title", "")),
                    "sample_group": "primary_blood" if re.search(r"blood|pbmc", tis, re.I) else "primary_solid",
                    "sample_title": bs.get("sample_title", ""),
                    "tissue": tis,
                    "disease": bs.get("disease", ""),
                    "donor_sex": bs.get("donor_sex", ""),
                    "donor_age": bs.get("donor_age", ""),
                    "donor_age_years": age_y,
                    "disease_arm": "normal",
                    "note": f"{label} | {row.get('instrument_model', '')}",
                    "fastq_ftp": row.get("fastq_ftp", ""),
                    "submitted_ftp": row.get("submitted_ftp", ""),
                }
                cur = by_bs.get(bs_acc)
                # Prefer already-queued accessions or deeper (median-range) run rather than tiny stub
                if cur is None or (acc in old_lr_accs and cur["accession"] not in old_lr_accs) or (
                    (acc in old_lr_accs) == (cur["accession"] in old_lr_accs) and sz > 0 and (cur["bytes"] == 0 or sz < cur["bytes"])
                ):
                    by_bs[bs_acc] = ent
            cands = [v for k, v in by_bs.items() if k not in seen_bs_plat]
            # Sort: matched BioSamples (for ONT in PRJNA1108179) -> existing queued -> compact size -> age span
            cands.sort(key=lambda x: (
                0 if (prefer_bs and x["biosample"] in prefer_bs) else 1,
                0 if x["accession"] in old_lr_accs else 1,
                age_bracket(x["donor_age_years"]),
                x["bytes"] or 9e15,
                x["accession"],
            ))
            # Stratify within study across age brackets if more than cap
            if len(cands) > cap:
                by_ab = defaultdict(list)
                for c in cands:
                    by_ab[age_bracket(c["donor_age_years"])].append(c)
                sub = []
                # Prefer matched BioSamples first
                if prefer_bs:
                    matched = [c for c in cands if c["biosample"] in prefer_bs][:cap]
                    sub.extend(matched)
                    used = {c["accession"] for c in matched}
                else:
                    used = set()
                ab_keys = sorted(by_ab.keys(), key=lambda k: BRACKETS.index(k) if k in BRACKETS else 9)
                ai = {k: 0 for k in ab_keys}
                while len(sub) < cap:
                    moved = False
                    for k in ab_keys:
                        while ai[k] < len(by_ab[k]) and by_ab[k][ai[k]]["accession"] in used:
                            ai[k] += 1
                        if ai[k] < len(by_ab[k]):
                            item = by_ab[k][ai[k]]
                            sub.append(item)
                            used.add(item["accession"])
                            ai[k] += 1
                            moved = True
                            if len(sub) >= cap:
                                break
                    if not moved:
                        break
                chosen = sub
            else:
                chosen = cands
            for x in chosen:
                seen_lr_accs.add(x["accession"])
                if x["biosample"]:
                    seen_bs_plat.add(x["biosample"])
            picked_all.extend(chosen)
            print(f"  LR {mod:4s} {bp}: {len(cands)} clean -> kept {len(chosen)} (60+={sum((x['donor_age_years'] or 0)>=60 for x in chosen)}, 80+={sum((x['donor_age_years'] or 0)>=80 for x in chosen)})")
        return picked_all

    hifi_pool = collect_lr_pool(HIFI_STUDIES, "hifi")
    hifi_bs_set = {x["biosample"] for x in hifi_pool if x["biosample"]}
    ont_pool = collect_lr_pool(ONT_STUDIES, "ont", prefer_bs=hifi_bs_set)
    # Build PRJNA1108179 & others excluding 1-spot stubs; verify final LR count & sizes
    if len(ont_pool) > 100:
        ont_pool = ont_pool[:100]

    # Interleave HiFi and ONT strictly across age brackets inside each wave
    hifi_by_ab = defaultdict(list)
    for x in hifi_pool:
        hifi_by_ab[age_bracket(x["donor_age_years"])].append(x)
    ont_by_ab = defaultdict(list)
    for x in ont_pool:
        ont_by_ab[age_bracket(x["donor_age_years"])].append(x)

    def drain_ab(d):
        keys = sorted(d.keys(), key=lambda k: BRACKETS.index(k) if k in BRACKETS else 9)
        out = []
        idxs = {k: 0 for k in keys}
        while True:
            moved = False
            for k in keys:
                if idxs[k] < len(d[k]):
                    out.append(d[k][idxs[k]]); idxs[k] += 1; moved = True
            if not moved:
                break
        return out

    h_ord = drain_ab(hifi_by_ab)
    o_ord = drain_ab(ont_by_ab)
    lr_interleaved: list[dict] = []
    hi = oi = 0
    while hi < len(h_ord) or oi < len(o_ord):
        if hi < len(h_ord):
            lr_interleaved.append(h_ord[hi]); hi += 1
        if oi < len(o_ord):
            lr_interleaved.append(o_ord[oi]); oi += 1
    lr_all = lr_controls + lr_interleaved

    # 5. Write queue files, long-read manifest, master plan, and updated metadata
    print("5/5 Writing rebalanced manifests, master plan, and metadata...")
    # Clear old unstarted queue_lgt/lgt_*.toml (never touch done/)
    for old_f in q1.glob("lgt_*.toml"):
        old_f.unlink()
    if evicted_runs:
        write_toml_runs(
            q2 / "lgt_p2_evicted_unaged.toml",
            f"# Evicted from Phase 1 Waves 4-22 (unaged PRJEB15299 / 5'-tagged unaged PRJNA1129131; {len(evicted_runs)} runs)",
            evicted_runs,
        )

    plan = list(preserved_plan)
    next_order = len(plan) + 1
    print("\n=== SHORT-READ WAVES 4-22 SUMMARY ===")
    for i, wave_runs in enumerate(shortread_waves):
        wnum = i + 4
        wlbl = f"Wave {wnum}"
        wpath = q1 / f"lgt_{wnum:03d}.toml"
        c_n = sum(r["modality"] == "clonal" for r in wave_runs)
        b_n = sum(r["modality"] == "bulk" for r in wave_runs)
        write_toml_runs(wpath, f"# Phase 1 {wlbl} ({len(wave_runs)} stratified WGS: {c_n} clonal + {b_n} aged/barrier bulk)", wave_runs)
        summarize_group(wlbl, wave_runs)
        for r in wave_runs:
            entry = {
                "order": next_order,
                "wave": wlbl,
                "name": r["accession"],
                "accession": r["accession"],
                "study": r["study"],
                "study_title": r.get("study_title", ""),
                "biosample": r.get("biosample", ""),
                "instrument": r.get("instrument", ""),
                "modality": r["modality"],
                "wga": False,
                "tissue_context": r.get("tissue_context", "other"),
                "sample_group": r.get("sample_group", ""),
                "sample_title": r.get("sample_title", ""),
                "tissue": r.get("tissue", ""),
                "disease": r.get("disease", ""),
                "donor_sex": r.get("donor_sex", ""),
                "donor_age": r.get("donor_age", ""),
                "donor_age_years": r.get("donor_age_years"),
                "disease_arm": r.get("disease_arm", "normal"),
                "description": r["note"],
            }
            plan.append(entry)
            meta[r["accession"]] = {**meta.get(r["accession"], {}), **{k: v for k, v in entry.items() if k not in ("order", "wave", "name")}}
            next_order += 1

    # Write long-read manifest (controls first, then interleaved Wave LR-1..N of 20 runs each)
    lr_header = (
        f"# Phase 1 Long-read cohort ({len(lr_all)} runs: 2 HBV controls FIRST [Wave LR-0], "
        f"then {len(h_ord)} HiFi + {len(o_ord)} ONT interleaved ~1:1 across all age brackets)"
    )
    write_toml_runs(REPO / "datasets" / "addons" / "lgt_longread_phase1.toml", lr_header, lr_all)

    print("\n=== LONG-READ WAVES SUMMARY ===")
    summarize_group("Wave LR-0", lr_controls)
    for r in lr_controls:
        entry = {
            "order": next_order,
            "wave": "Wave LR-0",
            "name": r["accession"],
            "accession": r["accession"],
            "study": r["study"],
            "modality": r["modality"],
            "wga": False,
            "tissue_context": r.get("tissue_context", "mucosal"),
            "sample_group": "control_primary",
            "tissue": r.get("tissue", "stomach"),
            "description": r["note"],
        }
        plan.append(entry)
        meta[r["accession"]] = {**meta.get(r["accession"], {}), **{k: v for k, v in entry.items() if k not in ("order", "wave", "name")}}
        next_order += 1

    lr_wave_size = 20
    for wi in range(0, len(lr_interleaved), lr_wave_size):
        chunk = lr_interleaved[wi:wi + lr_wave_size]
        wlbl = f"Wave LR-{wi // lr_wave_size + 1}"
        summarize_group(wlbl, chunk)
        for r in chunk:
            entry = {
                "order": next_order,
                "wave": wlbl,
                "name": r["accession"],
                "accession": r["accession"],
                "study": r["study"],
                "study_title": r.get("study_title", ""),
                "biosample": r.get("biosample", ""),
                "instrument": r.get("instrument", ""),
                "modality": r["modality"],
                "wga": False,
                "tissue_context": r.get("tissue_context", "other"),
                "sample_group": r.get("sample_group", ""),
                "sample_title": r.get("sample_title", ""),
                "tissue": r.get("tissue", ""),
                "disease": r.get("disease", ""),
                "donor_sex": r.get("donor_sex", ""),
                "donor_age": r.get("donor_age", ""),
                "donor_age_years": r.get("donor_age_years"),
                "disease_arm": r.get("disease_arm", "normal"),
                "description": r["note"],
            }
            plan.append(entry)
            meta[r["accession"]] = {**meta.get(r["accession"], {}), **{k: v for k, v in entry.items() if k not in ("order", "wave", "name")}}
            next_order += 1

    # Write updated master plan & metadata
    (REPO / "datasets" / "lgt_ageing_plan.json").write_text(json.dumps(plan, separators=(",", ":")), encoding="utf-8")
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    # Grand totals
    sr_new = [r for w in shortread_waves for r in w]
    print("\n=== GRAND TOTALS ===")
    summarize_group("SR W4-22", sr_new)
    summarize_group("LR ALL", lr_all)
    print(f"Total rows in lgt_ageing_plan.json: {len(plan)} (103 preserved W0-3 + {len(sr_new)} SR W4-22 + {len(lr_all)} LR)")
    print(f"Evicted to reserve: {len(evicted_runs)} runs -> datasets/queue_lgt_phase2/lgt_p2_evicted_unaged.toml")


if __name__ == "__main__":
    main()
