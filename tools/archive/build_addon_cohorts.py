"""Discovers verified open-access add-on cohorts for cross-species transposon screening.

Queries the ENA Portal API strictly for open `fastq_ftp`/SRA runs across:
  1. `clonal`        -- natural clonal expansions / organoids / colonies (+ cell-line subclone fallback; flags WGA/MDA/PTA)
  2. `mucosal`       -- inflamed mucosal epithelia (IBD/CRC colon, H. pylori gastric, oral, CF lung) + intracellular pathogens
  3. `longread`      -- open PacBio HiFi & ONT R10.4.1 human WGS (prefers deposits mentioning duplex / 5mC MM/ML)

Separates verified open ENA runs from controlled-access dbGaP/EGA gaps (zero invented accessions).
Defaults to `--dry-run` so no files under `datasets/addons/` are written without `--write`.
"""
import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = "run_accession,study_accession,sample_accession,instrument_platform,instrument_model,library_strategy,library_layout,base_count,fastq_bytes,fastq_ftp,sample_title,study_title,tissue_type,disease,description"

WGA_RE = re.compile(r"\b(?:wga|mda|pta|malbac|single[- ]cell|whole[- ]genome amplification)\b", re.I)
DUPLEX_RE = re.compile(r"\b(?:duplex|r10\.4|dorado|5mc|mm/ml|methylat)\b", re.I)
RESTRICTED_RE = re.compile(r"\b(?:dbgap|phs\d+|egas\d+|egad\d+|controlled[- ]access)\b", re.I)

COHORT_SPECS = {
    "clonal": {
        "query": 'tax_eq(9606) AND library_strategy="WGS" AND (study_title="*organoid*" OR study_title="*crypt*" OR study_title="*clonal*")',
        "modality": "clonal",
        "context": "clonal",
        "fallback": "Open cell-line subclones (virus-positive and primary-derived) when clinical crypt cohorts sit in dbGaP/EGA.",
    },
    "mucosal": {
        "query": 'tax_eq(9606) AND library_strategy="WGS" AND (study_title="*colorectal*" OR study_title="*gastric*" OR study_title="*periodont*" OR study_title="*Chlamydia*" OR study_title="*Mycobacterium*")',
        "modality": "bulk",
        "context": "mucosal",
        "fallback": "Open tumor-normal tissue WGS with co-detected microbial reads when patient IBD/CF/intracellular WGS is controlled-access.",
    },
    "longread": {
        "query": 'tax_eq(9606) AND library_strategy="WGS" AND (instrument_platform="OXFORD_NANOPORE" OR instrument_platform="PACBIO_SMRT")',
        "modality": "longread",
        "context": "",
        "fallback": "Open HiFi / ONT R10.4.1 reference cell-line WGS (duplex ~5-20% of reads; prefer Q20+ simplex/duplex with MM/ML tags).",
    },
}


def classify_ena_row(row, cohort_kind):
    """Classifies one ENA row as open-access usable vs controlled-access skipped, adding modality/WGA tags."""
    blob = " ".join(str(row.get(k) or "") for k in ("study_title", "sample_title", "tissue_type", "disease", "description"))
    has_ftp = bool((row.get("fastq_ftp") or "").strip())
    is_restricted = bool(RESTRICTED_RE.search(blob)) or not has_ftp
    plat = str(row.get("instrument_platform") or "").upper()
    if cohort_kind == "longread":
        modality = "ont" if "NANOPORE" in plat else "hifi"
    else:
        modality = "clonal" if cohort_kind == "clonal" else "bulk"
    wga = bool(WGA_RE.search(blob))
    return {
        "accession": row.get("run_accession", ""),
        "study": row.get("study_accession", ""),
        "open_access": not is_restricted,
        "modality": modality,
        "wga": wga,
        "has_duplex_hint": bool(DUPLEX_RE.search(blob)),
        "bytes": sum(int(x) for x in str(row.get("fastq_bytes") or "").split(";") if x.isdigit()),
        "tissue_context": COHORT_SPECS[cohort_kind]["context"],
        "note": (row.get("sample_title") or row.get("study_title") or "")[:120],
    }


def query_ena(query, limit=50):
    params = urllib.parse.urlencode({"result": "read_run", "query": query, "fields": FIELDS, "format": "json", "limit": limit})
    url = f"{ENA_API}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def build_cohort_report(cohort_kind, rows):
    classified = [classify_ena_row(r, cohort_kind) for r in rows]
    open_runs = [c for c in classified if c["open_access"] and c["accession"]]
    skipped = [c for c in classified if not c["open_access"]]
    return {
        "cohort": cohort_kind,
        "open_runs": open_runs,
        "skipped_restricted_or_no_ftp": len(skipped),
        "wga_flagged": sum(c["wga"] for c in open_runs),
        "fallback_note": COHORT_SPECS[cohort_kind]["fallback"],
    }


def render_toml(report, donor_path="data/ref_genomes/screen_v3/donors.fa", recipient_path="data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz"):
    lines = [
        f'name = "addon_{report["cohort"]}"',
        f'donor = "{donor_path}"',
        f'recipient = "{recipient_path}"',
        'donor_manifest = "data/ref_genomes/screen_v3/donors.json"',
        "",
    ]
    for run in report["open_runs"]:
        note = run["note"].replace("\\", "\\\\").replace('"', '\\"').replace("\r", " ").replace("\n", " ")
        lines.append("[[runs]]")
        lines.append(f'accession = "{run["accession"]}"')
        lines.append(f'study = "{run["study"]}"')
        lines.append(f'bytes = {run["bytes"]}')
        lines.append(f'modality = "{run["modality"]}"')
        if run["wga"]:
            lines.append("wga = true")
        if run["tissue_context"]:
            lines.append(f'tissue_context = "{run["tissue_context"]}"')
        lines.append(f'note = "{note}"')
        lines.append("")
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_addon_cohorts")
    parser.add_argument("--cohort", choices=sorted(COHORT_SPECS), required=True)
    parser.add_argument("--limit", type=int, default=40)
    parser.add_argument("--input-json", default="", help="offline ENA JSON fixture instead of network query")
    parser.add_argument("--out-dir", default="datasets/addons")
    parser.add_argument("--write", action="store_true", help="write TOML (default is --dry-run JSON summary)")
    args = parser.parse_args(argv)

    rows = json.loads(Path(args.input_json).read_text(encoding="utf-8")) if args.input_json else query_ena(COHORT_SPECS[args.cohort]["query"], limit=args.limit)
    rep = build_cohort_report(args.cohort, rows)
    if not args.write:
        print(json.dumps({
            "cohort": rep["cohort"],
            "open_count": len(rep["open_runs"]),
            "skipped_restricted_or_no_ftp": rep["skipped_restricted_or_no_ftp"],
            "wga_flagged": rep["wga_flagged"],
            "fallback_note": rep["fallback_note"],
        }, indent=2))
        return 0
    out_dir = (ROOT / args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"addon_{args.cohort}.toml"
    dest.write_text(render_toml(rep), encoding="utf-8")
    print(f"Wrote {len(rep['open_runs'])} open runs to {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
