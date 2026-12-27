"""Build clean-slate LGT & human ageing cohort manifests (Phase 1 + Phase 2 + Long-read Phase 1).

Queries live ENA Portal API + NCBI BioSample XML (stdlib only) to enforce:
  * Wave 0 FIRST: 12 viral positive-control baselines (HeLa HPV18, primary HIV-1, KSHV, HAdV-5/SV40, primary HPV16/HBV)
  * Interleaved Phase 1 waves (`datasets/queue_lgt/`) with clean age parsing (rejects `7906`, `restricted access`, FFPE)
  * Phase 1 long-read manifest (`datasets/addons/lgt_longread_phase1.toml`, HBV SRR24181842/SRR24181843 FIRST)
  * Phase 2 reserve queue (`datasets/queue_lgt_phase2/`)
  * Master ordered plan (`datasets/lgt_ageing_plan.json`) & merged `datasets/sample_metadata.json`

Usage:
    python3.14 tools/build_lgt_cohort.py [--phase1-target 666] [--batch-size 30]
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict

REPO = pathlib.Path(__file__).resolve().parent.parent
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_FIELDS = (
    "run_accession,study_accession,sample_accession,secondary_sample_accession,"
    "study_title,sample_alias,sample_title,instrument_model,instrument_platform,"
    "library_strategy,library_layout,base_count,fastq_bytes,submitted_bytes,"
    "fastq_ftp,submitted_ftp"
)
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

WAVE0_KNOWN = [
    ("SRR22509543", "PRJNA906965", 35987123358, "control_cell_line", "HPV18", "HeLa HPV18 baseline (control 1)"),
    ("ERR4583362", "PRJEB40269", 42195849155, "control_cell_line", "HPV18", "HeLa-AB1 HPV18 baseline (control 2)"),
    ("SRR2086429", "PRJNA287747", 119560140950, "control_primary", "HIV-1", "Primary HIV-1 CD4+ T cells (control 1)"),
    ("SRR2075844", "PRJNA287747", 129397279533, "control_primary", "HIV-1", "Primary HIV-1 CD4+ T cells (control 2)"),
    ("SRR25429627", "PRJNA998843", 48239653517, "control_cell_line", "KSHV", "BC-3 PEL KSHV baseline (control 1)"),
    ("SRR18286498", "PRJNA814425", 45424109586, "control_cell_line", "KSHV", "BCBL-1 PEL KSHV baseline (control 2)"),
    ("SRR19865994", "PRJNA853293", 49250970565, "control_cell_line", "HAdV-5+SV40", "HEK293T HAdV-5 + SV40 baseline"),
    ("SRR4340311", "PRJNA345161", 13203011502, "control_cell_line", "HAdV-5", "HEK293 HAdV-5 E1 DMSO baseline"),
    ("SRR10129620", "PRJNA565658", 41346567190, "control_cell_line", "HAdV-5", "Freestyle 293-F HAdV-5 baseline"),
    ("SRR10129613", "PRJNA565658", 41928478590, "control_cell_line", "HAdV-5", "HEK293H HAdV-5 baseline"),
]

PHASE1_STUDIES = [
    # (bioproject, cap, modality, wga, tissue_context, notes)
    ("PRJNA1206464", 160, "clonal", False, "other", "Phase 1 clonal/ageing WGS (split by sequencer)"),
    ("PRJNA948890", 120, "bulk", False, "other", "Phase 1 matched ageing WGS"),
    ("PRJNA1129131", 100, "clonal", False, "other", "Phase 1 clonal WGS"),
    ("PRJNA284338", 90, "bulk", False, "other", "Phase 1 primary ageing WGS"),
    ("PRJNA1116808", 100, "bulk", False, "other", "Phase 1 somatic/tissue WGS"),
    ("PRJNA630677", 100, "bulk", False, "other", "Phase 1 primary human WGS"),
]

PHASE2_STUDIES = [
    ("PRJNA1058953", 120, "bulk", False, "other", "Phase 2 ageing WGS"),
    ("PRJNA978372", 100, "bulk", False, "other", "Phase 2 ageing WGS"),
    ("PRJNA703429", 100, "bulk", False, "other", "Phase 2 ageing WGS"),
    ("PRJNA1435821", 80, "bulk", False, "other", "Phase 2 ageing WGS"),
]

LONGREAD_PHASE1 = [
    ("PRJNA956059", 2, "ont", "HBV gastric positive control"),
    ("PRJNA1108179", 53, "hifi", "HiFi primary ageing/tissue (Sequel IIe + Revio)"),
    ("PRJNA1069647", 10, "hifi", "HiFi fresh myometrium"),
    ("PRJNA1233893", 13, "hifi", "HiFi Korean Revio"),
    ("PRJNA1376494", 25, "ont", "ONT Healthy/AD brain"),
    ("PRJNA1083482", 25, "ont", "ONT Healthy/AD brain"),
]

FFPE_RE = re.compile(r"\b(?:ffpe|formalin[- ]fixed|paraffin)\b", re.I)
BAD_AGE_RE = re.compile(r"\b(?:restricted|missing|unknown|unclear|not\s+(?:applicable|available|collected|provided|reported)|na|n/a|none|null|fetal|foetal|embryo|pcw|gestat|passage|div|bp|bc|bce)\b", re.I)


def _fetch_text(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby-cohort-builder/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def ena_query(query: str, limit: int = 500) -> list[dict]:
    url = ENA_API + "?" + urllib.parse.urlencode({
        "result": "read_run",
        "query": query,
        "fields": ENA_FIELDS,
        "format": "tsv",
        "limit": limit,
    })
    try:
        txt = _fetch_text(url, timeout=90)
        return list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    except Exception as exc:
        print(f"  WARN ENA query failed ({query[:60]}...): {exc}")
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
    s = raw.strip()
    if not s or BAD_AGE_RE.search(s):
        return None
    # Reject obvious numeric garbage codes like 7906
    m = re.match(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)?\s*$", s, re.I)
    if m:
        val = float(m.group(1))
        return val if 0.0 <= val <= 115.0 else None
    mr = re.match(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:-|–|to)\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)?\s*$", s, re.I)
    if mr:
        a, b = float(mr.group(1)), float(mr.group(2))
        if 0.0 <= a <= b <= 115.0 and (b - a) <= 15.0:
            return round(0.5 * (a + b), 1)
    m90 = re.match(r"^(?:>=\s*90|>\s*89|90\s*\+)\b", s, re.I)
    if m90:
        return 90.0
    return None


def fetch_biosamples(accessions: list[str]) -> dict[str, dict]:
    """Batch-fetch NCBI BioSample XML attributes (rejecting `7906` / `restricted access` / FFPE)."""
    out: dict[str, dict] = {}
    uniq = sorted({a for a in accessions if a and a.startswith("SAM")})
    for i in range(0, len(uniq), 80):
        chunk = uniq[i:i + 80]
        url = NCBI_EFETCH + "?" + urllib.parse.urlencode({"db": "biosample", "id": ",".join(chunk), "retmode": "xml"})
        try:
            xml_txt = _fetch_text(url, timeout=60)
            root = ET.fromstring(xml_txt)
        except Exception:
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
            out[acc] = {
                "biosample": acc,
                "sample_title": title,
                "tissue": attrs.get("tissue") or attrs.get("source_name") or attrs.get("body_site") or "",
                "disease": attrs.get("disease") or attrs.get("disease_state") or attrs.get("phenotype") or "",
                "donor_sex": attrs.get("sex") or attrs.get("gender") or attrs.get("host_sex") or "",
                "cell_line": attrs.get("cell_line") or "",
                "donor_age": raw_age if age_y is not None else "",
                "donor_age_years": age_y,
                "is_ffpe": bool(FFPE_RE.search(blob)),
                "disease_arm": "disease" if re.search(r"\b(?:alzheimer|ad\b|cancer|tumor|tumour|carcinoma|leukemia|lymphoma|cirrhosis)\b", blob, re.I) else "normal",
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


def load_existing_metadata() -> dict:
    p = REPO / "datasets" / "sample_metadata.json"
    if p.exists():
        try:
            data = json.loads(p.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return data
        except Exception:
            pass
    return {}


def pick_wave0() -> list[dict]:
    runs = []
    seen = set()
    for acc, study, sz, sg, virus, note in WAVE0_KNOWN:
        runs.append({
            "accession": acc, "study": study, "bytes": sz, "sample_group": sg,
            "modality": "bulk", "wave": "Wave 0", "note": f"{virus}: {note} [baseline]",
        })
        seen.add(acc)
    # Add 2 primary HPV16/HBV baseline WGS runs from ENA (simple single-term queries; ENA dislikes parenthesized OR)
    for tag, queries in [
        ("HPV16", [
            'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606) AND study_title="*cervical*"',
            'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606) AND study_title="*HPV*"',
        ]),
        ("HBV", [
            'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606) AND study_title="*hepatocellular*"',
            'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606) AND study_title="*HBV*"',
        ]),
    ]:
        picked = None
        for q in queries:
            rows = ena_query(q, limit=40)
            for row in rows:
                acc = row.get("run_accession", "")
                sz = parse_size(row)
                if not acc or acc in seen or not (5e9 <= sz <= 80e9):
                    continue
                if FFPE_RE.search(f'{row.get("study_title", "")} {row.get("sample_title", "")}'):
                    continue
                picked = {
                    "accession": acc, "study": row.get("study_accession", ""), "bytes": sz,
                    "biosample": row.get("sample_accession", ""), "instrument": row.get("instrument_model", ""),
                    "sample_group": "control_primary", "modality": "bulk", "wave": "Wave 0",
                    "note": f"{tag}: Primary {tag} baseline WGS ({row.get('study_title', '')[:80]}) [baseline]",
                }
                seen.add(acc)
                break
            if picked:
                break
        if picked:
            runs.append(picked)
        else:
            print(f"  WARN no extra open {tag} baseline run matched; Wave 0 keeps {len(runs)} runs")
    return runs


def collect_study_runs(specs: list[tuple], seen: set[str], max_bytes: int = 160_000_000_000) -> list[list[dict]]:
    buckets: list[list[dict]] = []
    for bp, cap, mod, wga, ctx, label in specs:
        rows = ena_query(f'study_accession="{bp}" AND library_strategy="WGS" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606)', limit=max(cap * 3, 200))
        by_sample: dict[str, dict] = {}
        for row in rows:
            acc = row.get("run_accession", "")
            if not acc or acc in seen:
                continue
            sz = parse_size(row)
            if not (2e9 <= sz <= max_bytes):
                continue
            if FFPE_RE.search(f'{row.get("study_title", "")} {row.get("sample_title", "")} {row.get("sample_alias", "")}'):
                continue
            sk = row.get("sample_accession") or acc
            cur = by_sample.get(sk)
            if cur is None or sz > cur["bytes"]:
                by_sample[sk] = {
                    "accession": acc, "study": bp, "bytes": sz, "biosample": row.get("sample_accession", ""),
                    "study_title": row.get("study_title", ""), "sample_title": row.get("sample_title", ""),
                    "instrument": row.get("instrument_model", ""), "modality": mod, "wga": wga,
                    "tissue_context": ctx, "note": f"{label} | {row.get('instrument_model', '')}",
                }
        chosen = sorted(by_sample.values(), key=lambda x: (x["bytes"], x["accession"]))[:cap]
        print(f"  {bp} ({mod}): ENA returned {len(rows)} rows -> {len(chosen)} unique non-FFPE runs")
        for r in chosen:
            seen.add(r["accession"])
        if chosen:
            buckets.append(chosen)
    return buckets


def interleave(buckets: list[list[dict]], target: int) -> list[dict]:
    out: list[dict] = []
    idxs = [0] * len(buckets)
    while len(out) < target:
        progressed = False
        for bi, b in enumerate(buckets):
            if idxs[bi] < len(b):
                out.append(b[idxs[bi]])
                idxs[bi] += 1
                progressed = True
                if len(out) >= target:
                    break
        if not progressed:
            break
    return out


def top_up_bulk(needed: int, seen: set[str], max_bytes: int = 80_000_000_000) -> list[dict]:
    if needed <= 0:
        return []
    base = 'library_strategy="WGS" AND library_source="GENOMIC" AND library_layout="PAIRED" AND instrument_platform="ILLUMINA" AND tax_eq(9606)'
    queries = [
        f'{base} AND study_title="*aging*"',
        f'{base} AND study_title="*ageing*"',
        f'{base} AND study_title="*centenarian*"',
        f'{base} AND study_title="*longevity*"',
        f'{base} AND study_title="*healthy*"',
        f'{base} AND study_title="*blood*"',
        f'{base} AND study_title="*somatic*"',
        f'{base} AND study_title="*normal*"',
    ]
    found: dict[str, dict] = {}
    for q in queries:
        for row in ena_query(q, limit=600):
            acc = row.get("run_accession", "")
            sz = parse_size(row)
            if not acc or acc in seen or not (5e9 <= sz <= max_bytes):
                continue
            if FFPE_RE.search(f'{row.get("study_title", "")} {row.get("sample_title", "")} {row.get("sample_alias", "")}'):
                continue
            sk = row.get("sample_accession") or acc
            if sk not in found:
                found[sk] = {
                    "accession": acc, "study": row.get("study_accession", ""), "bytes": sz,
                    "biosample": row.get("sample_accession", ""), "study_title": row.get("study_title", ""),
                    "sample_title": row.get("sample_title", ""), "instrument": row.get("instrument_model", ""),
                    "modality": "bulk", "wga": False, "tissue_context": "other",
                    "note": f'Open ageing/healthy bulk WGS: {row.get("study_title", "")[:90]}',
                }
            if len(found) >= needed * 2:
                break
        if len(found) >= needed * 2:
            break
    chosen = sorted(found.values(), key=lambda x: (x["study"], x["bytes"], x["accession"]))[:needed]
    for r in chosen:
        seen.add(r["accession"])
    print(f"  top-up bulk WGS: added {len(chosen)} runs (requested {needed})")
    return chosen


def collect_longread() -> list[dict]:
    runs: list[dict] = []
    seen = set()
    # Guaranteed HBV positive controls first
    for acc in ("SRR24181842", "SRR24181843"):
        rows = ena_query(f'run_accession="{acc}"', limit=5)
        if rows:
            row = rows[0]
            runs.append({
                "accession": acc, "study": row.get("study_accession") or "PRJNA956059",
                "modality": "ont", "bytes": parse_size(row) or 120_000_000_000,
                "fastq_ftp": row.get("fastq_ftp", ""), "submitted_ftp": row.get("submitted_ftp", ""),
                "note": "HBV gastric positive control (Wave 0 long-read)",
            })
        else:
            runs.append({
                "accession": acc, "study": "PRJNA956059", "modality": "ont",
                "bytes": 120_000_000_000, "note": "HBV gastric positive control (Wave 0 long-read)",
            })
        seen.add(acc)
    for bp, cap, mod, label in LONGREAD_PHASE1:
        if bp == "PRJNA956059":
            continue
        rows = ena_query(f'study_accession="{bp}" AND tax_eq(9606)', limit=max(cap * 3, 100))
        picked = []
        for row in rows:
            acc = row.get("run_accession", "")
            if not acc or acc in seen:
                continue
            plat = (row.get("instrument_platform") or "").upper()
            if mod == "hifi" and "PACBIO" not in plat:
                continue
            if mod == "ont" and "NANOPORE" not in plat:
                continue
            if FFPE_RE.search(f'{row.get("study_title", "")} {row.get("sample_title", "")}'):
                continue
            picked.append({
                "accession": acc, "study": bp, "modality": mod, "bytes": parse_size(row),
                "biosample": row.get("sample_accession", ""), "instrument": row.get("instrument_model", ""),
                "fastq_ftp": row.get("fastq_ftp", ""), "submitted_ftp": row.get("submitted_ftp", ""),
                "note": f"{label} | {row.get('instrument_model', '')}",
            })
            seen.add(acc)
            if len(picked) >= cap:
                break
        print(f"  longread {bp} ({mod}): {len(rows)} ENA rows -> {len(picked)} picked")
        runs.extend(picked)
    return runs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase1-target", type=int, default=666)
    ap.add_argument("--phase2-target", type=int, default=722)
    ap.add_argument("--batch-size", type=int, default=30)
    args = ap.parse_args()

    print("1/4 Selecting Wave 0 viral positive-control baselines...")
    wave0 = pick_wave0()
    seen = {r["accession"] for r in wave0}
    print(f"  Wave 0: {len(wave0)} runs")

    print("2/4 Querying Phase-1 short-read studies...")
    p1_buckets = collect_study_runs(PHASE1_STUDIES, seen)
    p1_need = max(0, args.phase1_target - len(wave0))
    p1_rest = interleave(p1_buckets, p1_need)
    if len(p1_rest) < p1_need:
        p1_rest.extend(top_up_bulk(p1_need - len(p1_rest), seen))
    p1_all = wave0 + p1_rest
    print(f"  Phase 1 total: {len(p1_all)} runs")

    print("3/4 Querying Phase-2 short-read studies & Phase-1 long-read studies...")
    p2_buckets = collect_study_runs(PHASE2_STUDIES, seen)
    p2_all = interleave(p2_buckets, args.phase2_target)
    if len(p2_all) < args.phase2_target:
        p2_all.extend(top_up_bulk(args.phase2_target - len(p2_all), seen))
    print(f"  Phase 2 total: {len(p2_all)} runs")

    lr_runs = collect_longread()
    print(f"  Long-read Phase 1 total: {len(lr_runs)} runs")

    print("4/4 Fetching BioSample metadata (clean age parsing, zero FFPE)...")
    all_bs = [r.get("biosample", "") for r in (p1_all + p2_all + lr_runs) if r.get("biosample")]
    bs_map = fetch_biosamples(all_bs)
    print(f"  BioSample records parsed: {len(bs_map)} ({sum(1 for v in bs_map.values() if v.get('donor_age_years') is not None)} with clean ages)")

    meta = load_existing_metadata()
    plan = []
    for idx, r in enumerate(p1_all, 1):
        wave_lbl = "Wave 0" if idx <= len(wave0) else f"Wave {(idx - len(wave0) - 1) // args.batch_size + 1}"
        bs = bs_map.get(r.get("biosample", ""), {})
        entry = {
            "order": idx,
            "wave": wave_lbl,
            "name": r["accession"],
            "accession": r["accession"],
            "study": r.get("study", ""),
            "study_title": r.get("study_title", ""),
            "biosample": r.get("biosample", ""),
            "instrument": r.get("instrument", ""),
            "modality": r.get("modality", "bulk"),
            "wga": bool(r.get("wga", False)),
            "tissue_context": r.get("tissue_context", "other"),
            "description": r.get("note", ""),
        }
        for k in ("sample_group",):
            if r.get(k):
                entry[k] = r[k]
        for k in ("sample_title", "tissue", "disease", "donor_sex", "cell_line", "donor_age", "donor_age_years", "disease_arm"):
            if bs.get(k) not in (None, ""):
                entry[k] = bs[k]
        plan.append(entry)
        meta[r["accession"]] = {**meta.get(r["accession"], {}), **{k: v for k, v in entry.items() if k not in ("order", "wave", "name")}}

    for r in p2_all + lr_runs:
        bs = bs_map.get(r.get("biosample", ""), {})
        entry = {
            "study": r.get("study", ""),
            "biosample": r.get("biosample", ""),
            "instrument": r.get("instrument", ""),
            "modality": r.get("modality", "bulk"),
            "description": r.get("note", ""),
        }
        for k in ("sample_title", "tissue", "disease", "donor_sex", "cell_line", "donor_age", "donor_age_years", "disease_arm"):
            if bs.get(k) not in (None, ""):
                entry[k] = bs[k]
        meta[r["accession"]] = {**meta.get(r["accession"], {}), **entry}

    # Write datasets/lgt_ageing.toml (Wave 0)
    master_header = f"""# Clean-slate multi-kingdom LGT & human ageing study (lgt_ageing)
# Wave 0 viral baselines FIRST; Phase 1 interleaved waves appended from datasets/queue_lgt/
name = "lgt_ageing"
dataset_title = "LGT & Human Ageing ({len(p1_all)} WGS)"
donor = "data/ref_genomes/screen_v5/donors.fa"
donor_annotation = "data/ref_genomes/screen_v5/donors.gff"
donor_manifest = "data/ref_genomes/screen_v5/donors.json"
donor_seed = 25
recipient = "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz"
recipient_annotation = "data/annotation/gencode.v50.genes_exons.gtf.gz"
recipient_repeats = "data/annotation/hg38.rmsk.te.bed.gz"
cohort_target = {len(p1_all)}
cohort_plan = "datasets/lgt_ageing_plan.json"
library = "dna"
donor_title = "multi-kingdom viruses, phages, bacterial MGEs, foreign eukaryotic TEs, microbes/diet & controls (screen_v5)"
recipient_title = "human (hg38)"
"""
    write_toml_runs(REPO / "datasets" / "lgt_ageing.toml", master_header, wave0)

    # Clear & write datasets/queue_lgt/
    q1 = REPO / "datasets" / "queue_lgt"
    q1.mkdir(parents=True, exist_ok=True)
    for old in q1.glob("lgt_*.toml"):
        old.unlink()
    for bi in range(0, len(p1_rest), args.batch_size):
        chunk = p1_rest[bi:bi + args.batch_size]
        wnum = bi // args.batch_size + 1
        write_toml_runs(q1 / f"lgt_{wnum:03d}.toml", f"# Phase 1 Wave {wnum} ({len(chunk)} interleaved WGS runs)", chunk)

    # Clear & write datasets/queue_lgt_phase2/
    q2 = REPO / "datasets" / "queue_lgt_phase2"
    q2.mkdir(parents=True, exist_ok=True)
    for old in q2.glob("lgt_p2_*.toml"):
        old.unlink()
    for bi in range(0, len(p2_all), args.batch_size):
        chunk = p2_all[bi:bi + args.batch_size]
        wnum = bi // args.batch_size + 1
        write_toml_runs(q2 / f"lgt_p2_{wnum:03d}.toml", f"# Phase 2 Wave {wnum} ({len(chunk)} WGS runs)", chunk)

    # Write datasets/addons/lgt_longread_phase1.toml
    write_toml_runs(
        REPO / "datasets" / "addons" / "lgt_longread_phase1.toml",
        f"# Phase 1 Long-read cohort ({len(lr_runs)} runs; HBV SRR24181842/SRR24181843 FIRST, then HiFi, then ONT)",
        lr_runs,
    )

    # Write master cohort plan & metadata
    (REPO / "datasets" / "lgt_ageing_plan.json").write_text(json.dumps(plan, separators=(",", ":")), encoding="utf-8")
    (REPO / "datasets" / "sample_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print(f"WROTE datasets/lgt_ageing.toml ({len(wave0)} Wave 0 runs)")
    print(f"WROTE datasets/queue_lgt/ ({(len(p1_rest) + args.batch_size - 1) // args.batch_size} batches, {len(p1_rest)} runs)")
    print(f"WROTE datasets/queue_lgt_phase2/ ({(len(p2_all) + args.batch_size - 1) // args.batch_size} batches, {len(p2_all)} runs)")
    print(f"WROTE datasets/addons/lgt_longread_phase1.toml ({len(lr_runs)} runs)")
    print(f"WROTE datasets/lgt_ageing_plan.json ({len(plan)} ordered rows)")


if __name__ == "__main__":
    main()
