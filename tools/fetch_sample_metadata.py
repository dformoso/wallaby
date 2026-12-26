"""Fetches rich BioSample / ENA donor metadata (age, sex, tissue, cell line, disease, study title)
for all runs in one or more Wallaby dataset TOMLs and writes datasets/sample_metadata.json.

Usage:
    python3.14 tools/fetch_sample_metadata.py datasets/virus_wgs.toml --out datasets/sample_metadata.json
"""
import argparse
import json
import re
import sys
import time
import tomllib
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ENA_FIELDS = "run_accession,study_accession,study_title,sample_accession,secondary_sample_accession,sample_title,cell_line,cell_type,tissue_type,disease,sex,description,instrument_model,library_strategy"
BATCH = 25

_AGE_REJECT_WORDS = (
    "bp", "bc", "bce", "ago", "century", "passage", "div", "in vitro",
    "culture", "unclear", "unknown", "gestat", "pcw", "embryo", "fetal", "foetal",
)
_HIPAA_90_RE = re.compile(r"^(?:>=\s*90|>\s*89|>\s*90|90\s*\+|over\s+89|over\s+90|90\s+or\s+older)\b")
_COMPOUND_YM_RE = re.compile(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)\s*(?:,|and)?\s*(\d+(?:\.\d+)?)\s*(?:months?|mos?|mo|m)\b")
_COMPOUND_MD_RE = re.compile(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:months?|mos?|mo|m)\s*(?:,|and)?\s*(\d+(?:\.\d+)?)\s*(?:days?|d)\b")
_BARE_ZERO_RE = re.compile(r"^0+(?:\.0+)?\s*(?:years?|yrs?|yo|y)?$")
_RANGE_RE = re.compile(r"^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:[-–]|\bto\b)\s*(\d+(?:\.\d+)?)(\s*.*)$")
_SINGLE_NUM_RE = re.compile(r"^[~≈]?\s*(\d+(?:\.\d+)?)(\s*.*)$")
_AGE_SFX_RE = re.compile(r"^(?:[+*\s-]|(?:years?|yrs?|yo|y|months?|mos?|m|weeks?|wks?|wk|w|days?|d|hours?|hrs?|hr|h)\b)", re.I)


def _get(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", "replace")


def fetch_ena_runs(accessions):
    out = {}
    for i in range(0, len(accessions), BATCH):
        chunk = accessions[i:i + BATCH]
        query = " OR ".join(f'run_accession="{acc}"' for acc in chunk)
        params = urllib.parse.urlencode({"result": "read_run", "query": query, "fields": ENA_FIELDS, "format": "json"})
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        try:
            rows = json.loads(_get(url))
            for row in rows:
                out[row["run_accession"]] = row
        except Exception as exc:
            print(f"ENA batch warning ({chunk[0]}..): {exc}", file=sys.stderr)
        time.sleep(0.2)
    return out


def _clean_attr(val):
    v = str(val or "").strip()
    if v.lower() in ("", "not applicable", "not collected", "missing", "unknown", "na", "n/a", "none", "null", "not provided", "restricted access"):
        return ""
    return v


def _clean_age(val):
    v = _clean_attr(val)
    if not v or v.lower().startswith(("na ", "n/a ", "not ")) or "passage" in v.lower():
        return ""
    return v


def parse_age_years(val, unit="", allow_zero=False):
    """Parses a BioSample age string into postnatal float years in [0.0, 115.0], or None."""
    raw = _clean_age(val)
    if not raw:
        return None
    s = raw.lower().strip()
    u = _clean_attr(unit).lower().strip()
    if s in ("na", "n/a", "none", "null") or s.startswith(("na ", "n/a ", "not ")):
        return None
    combined = f"{s} {u}".strip()
    if any(re.search(rf"\b{re.escape(w)}\b" if " " not in w else re.escape(w), combined) for w in _AGE_REJECT_WORDS):
        return None
    if _HIPAA_90_RE.match(s):
        return 90.0
    if s in ("newborn", "neonate", "neonatal"):
        return 0.0
    if _BARE_ZERO_RE.match(s):
        return 0.0 if allow_zero else None
    # Reject other open-ended inequalities (e.g. ">18", ">50", "<65")
    if s[0] in (">", "<", "≥", "≤") or s.startswith(("over ", "under ", "older than ", "younger than ")):
        return None

    def _convert(num, suffix):
        sfx = suffix.strip()
        if re.search(r"\b(?:years?|yrs?|yo|y)\b", sfx):
            return num
        hint = f"{sfx} {u}".strip()
        if re.search(r"\b(?:months?|mos?|mo)\b", hint) or (sfx and re.match(r"^m\b", sfx) and not suffix.startswith(" ")) or (not sfx and re.match(r"^m\b", u)):
            return num / 12.0
        if re.search(r"\b(?:weeks?|wks?|wk|w)\b", hint) or re.match(r"^w\b", sfx):
            return num / 52.0
        if re.search(r"\b(?:days?|d)\b", hint) or re.match(r"^d\b", sfx):
            return num / 365.0
        if re.search(r"\b(?:hours?|hrs?|hr|h)\b", hint):
            return num / 8760.0
        return num

    m_ym = _COMPOUND_YM_RE.match(s)
    m_md = _COMPOUND_MD_RE.match(s)
    if m_ym:
        y = float(m_ym.group(1)) + float(m_ym.group(2)) / 12.0
    elif m_md:
        y = (float(m_md.group(1)) + float(m_md.group(2)) / 30.4375) / 12.0
    else:
        m = _RANGE_RE.match(s)
        if m:
            a, b, rest = float(m.group(1)), float(m.group(2)), m.group(3)
            ay, by = _convert(a, rest), _convert(b, rest)
            if b < a or (by - ay) > 10:
                return None
            y = (ay + by) / 2.0
        else:
            m = _SINGLE_NUM_RE.match(s)
            if not m or (m.group(2) and not _AGE_SFX_RE.match(m.group(2))):
                return None
            y = _convert(float(m.group(1)), m.group(2))

    if y < 0.0 or y > 120.0:
        return None
    if y == 0.0 and not allow_zero:
        return None
    return y


def parse_biosample_xml(xml_text):
    """Extracts {biosample_acc: {age, age_unit, sex, tissue, cell_line, cell_type, disease, ethnicity, donor_id, ...}}."""
    parsed = {}
    root = ET.fromstring(xml_text)
    for bs in root.findall(".//BioSample"):
        acc = bs.attrib.get("accession", "")
        if not acc:
            continue
        attrs = {}
        for el in bs.findall(".//Attributes/Attribute"):
            key = (el.attrib.get("harmonized_name") or el.attrib.get("attribute_name") or "").strip().lower()
            val = _clean_attr(el.text)
            if key and val:
                attrs[key] = val
        title = _clean_attr(bs.findtext(".//Description/Title"))
        comment = _clean_attr(" ".join(p.text or "" for p in bs.findall(".//Description/Comment/Paragraph")))
        pick = lambda *keys: next((attrs[k] for k in keys if attrs.get(k)), "")
        parsed[acc] = {
            "biosample": acc,
            "biosample_title": title,
            "donor_age": _clean_age(pick(
                "age", "host_age", "donor_age", "patient_age", "age_at_diagnosis",
                "age_at_collection", "age_at_death", "age_at_enrollment",
                "age_at_sampling", "age_in_years", "age_years", "donor_age_at_collection",
            )),
            "age_unit": pick("age_unit", "age_units", "host_age_unit"),
            "donor_sex": pick("sex", "host_sex", "gender", "donor_sex"),
            "tissue": pick("tissue", "tissue_type", "source_name", "body_site", "host_body_site", "biopsy_site"),
            "cell_line": pick("cell_line", "cultured_cells"),
            "cell_type": pick("cell_type"),
            "disease": pick("disease", "disease_state", "host_disease", "health_state", "host_health_state", "diagnosis", "phenotype", "cancer_type"),
            "ethnicity": pick("race", "ethnicity", "ancestry", "population"),
            "donor_id": pick("subject_id", "donor_id", "individual", "patient_id", "host_subject_id", "case_id", "individual_id", "donor"),
            "comment": comment[:240],
        }
    return parsed


def fetch_biosamples(biosample_accs, batch_size=200):
    out = {}
    uniq = sorted({a for a in biosample_accs if a})
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    for i in range(0, len(uniq), batch_size):
        chunk = uniq[i:i + batch_size]
        payload = urllib.parse.urlencode({"db": "biosample", "id": ",".join(chunk), "retmode": "xml"}).encode("utf-8")
        for attempt in (0, 1):
            try:
                req = urllib.request.Request(url, data=payload, headers={"User-Agent": "wallaby/2026.12"})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    text = resp.read().decode("utf-8", "replace")
                out.update(parse_biosample_xml(text))
                break
            except Exception as exc:
                if attempt == 0:
                    time.sleep(1.5)
                    continue
                print(f"BioSample batch warning ({chunk[0]}..): {exc}", file=sys.stderr)
        time.sleep(0.35)
    return out


def merge_record(acc, ena_row, bs_row, toml_run):
    rec = {"accession": acc}
    if toml_run.get("study"):
        rec["study"] = toml_run["study"]
    if toml_run.get("note"):
        rec["description"] = toml_run["note"]
    if ena_row:
        if ena_row.get("study_accession") and not rec.get("study"):
            rec["study"] = ena_row["study_accession"]
        if ena_row.get("study_title"):
            rec["study_title"] = ena_row["study_title"].strip()
        if ena_row.get("sample_accession"):
            rec["biosample"] = ena_row["sample_accession"]
        if ena_row.get("instrument_model"):
            rec["instrument"] = ena_row["instrument_model"].strip()
        if ena_row.get("cell_line") and _clean_attr(ena_row["cell_line"]):
            rec["cell_line"] = _clean_attr(ena_row["cell_line"])
        if ena_row.get("cell_type") and _clean_attr(ena_row["cell_type"]):
            rec["cell_type"] = _clean_attr(ena_row["cell_type"])
        if ena_row.get("tissue_type") and _clean_attr(ena_row["tissue_type"]):
            rec["tissue"] = _clean_attr(ena_row["tissue_type"])
        if ena_row.get("disease") and _clean_attr(ena_row["disease"]):
            rec["disease"] = _clean_attr(ena_row["disease"])
        if ena_row.get("sex") and _clean_attr(ena_row["sex"]):
            rec["donor_sex"] = _clean_attr(ena_row["sex"])
        if ena_row.get("description") and not rec.get("description"):
            rec["description"] = ena_row["description"].strip()
    if bs_row:
        for k in ("biosample", "donor_age", "donor_sex", "tissue", "cell_line", "cell_type", "disease", "ethnicity", "donor_id"):
            if bs_row.get(k) and not rec.get(k):
                rec[k] = bs_row[k]
        if bs_row.get("age_unit"):
            rec["age_unit"] = bs_row["age_unit"]
        if bs_row.get("biosample_title") and bs_row["biosample_title"] not in ("Human sample from Homo sapiens",):
            rec["sample_title"] = bs_row["biosample_title"]
        if bs_row.get("comment") and not rec.get("biosample_note"):
            rec["biosample_note"] = bs_row["comment"]
    if rec.get("donor_age"):
        y = parse_age_years(rec["donor_age"], (bs_row or {}).get("age_unit", rec.get("age_unit", "")))
        if y is not None:
            rec["donor_age_years"] = round(y, 2)
    return rec


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("tomls", nargs="+", help="Dataset TOML files")
    parser.add_argument("--out", default="datasets/sample_metadata.json")
    args = parser.parse_args(argv)

    runs_by_acc = {}
    for p in args.tomls:
        data = tomllib.loads(Path(p).read_text(encoding="utf-8"))
        for r in data.get("runs", []):
            if r.get("accession"):
                runs_by_acc[r["accession"]] = r

    accessions = sorted(runs_by_acc)
    print(f"Fetching ENA + BioSample metadata for {len(accessions)} runs...", file=sys.stderr)
    ena = fetch_ena_runs(accessions)
    bs_accs = [row.get("sample_accession", "") for row in ena.values()]
    bs = fetch_biosamples(bs_accs)
    merged = {acc: merge_record(acc, ena.get(acc), bs.get((ena.get(acc) or {}).get("sample_accession", "")), runs_by_acc[acc])
              for acc in accessions}

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    with_age = sum(bool(v.get("donor_age")) for v in merged.values())
    with_sex = sum(bool(v.get("donor_sex")) for v in merged.values())
    with_tissue = sum(bool(v.get("tissue")) for v in merged.values())
    with_cell = sum(bool(v.get("cell_line")) for v in merged.values())
    with_disease = sum(bool(v.get("disease")) for v in merged.values())
    print(f"Wrote {out_path}: {len(merged)} samples (age={with_age}, sex={with_sex}, tissue={with_tissue}, cell_line={with_cell}, disease={with_disease})")


if __name__ == "__main__":
    main()
