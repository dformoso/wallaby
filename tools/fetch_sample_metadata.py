"""Fetches rich BioSample / ENA donor metadata (age, sex, tissue, cell line, disease, study title)
for all runs in one or more Wallaby dataset TOMLs and writes datasets/sample_metadata.json.

Usage:
    python3.14 tools/fetch_sample_metadata.py datasets/virus_wgs.toml --out datasets/sample_metadata.json
"""
import argparse
import json
import sys
import time
import tomllib
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ENA_FIELDS = "run_accession,study_accession,study_title,sample_accession,secondary_sample_accession,sample_title,cell_line,sex,description,instrument_model,library_strategy"
BATCH = 25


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


def parse_biosample_xml(xml_text):
    """Extracts {biosample_acc: {age, sex, tissue, cell_line, disease, ethnicity, description, attrs}}."""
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
            "donor_age": _clean_age(pick("age", "host_age", "donor_age", "patient_age", "age_at_diagnosis", "age_at_collection")),
            "donor_sex": pick("sex", "host_sex", "gender", "donor_sex"),
            "tissue": pick("tissue", "tissue_type", "source_name", "body_site", "host_body_site", "biopsy_site"),
            "cell_line": pick("cell_line", "cell_type", "cultured_cells"),
            "disease": pick("disease", "disease_state", "host_disease", "health_state", "host_health_state", "diagnosis", "phenotype", "cancer_type"),
            "ethnicity": pick("race", "ethnicity", "ancestry", "population"),
            "comment": comment[:240],
        }
    return parsed


def fetch_biosamples(biosample_accs):
    out = {}
    uniq = sorted({a for a in biosample_accs if a})
    for i in range(0, len(uniq), BATCH):
        chunk = uniq[i:i + BATCH]
        params = urllib.parse.urlencode({"db": "biosample", "id": ",".join(chunk), "retmode": "xml"})
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"
        try:
            text = _get(url, timeout=45)
            out.update(parse_biosample_xml(text))
        except Exception as exc:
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
        if ena_row.get("sex") and _clean_attr(ena_row["sex"]):
            rec["donor_sex"] = _clean_attr(ena_row["sex"])
        if ena_row.get("description") and not rec.get("description"):
            rec["description"] = ena_row["description"].strip()
    if bs_row:
        for k in ("biosample", "donor_age", "donor_sex", "tissue", "cell_line", "disease", "ethnicity"):
            if bs_row.get(k) and not rec.get(k):
                rec[k] = bs_row[k]
        if bs_row.get("biosample_title") and bs_row["biosample_title"] not in ("Human sample from Homo sapiens",):
            rec["sample_title"] = bs_row["biosample_title"]
        if bs_row.get("comment") and not rec.get("biosample_note"):
            rec["biosample_note"] = bs_row["comment"]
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
