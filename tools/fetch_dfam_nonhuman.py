"""Fetches curated non-human transposable element consensus sequences from Dfam REST API
for building the large (~60 Mb) library where the RTX 5080 GPU k-mer gate beats CPU by ~4x.

Usage:
    python3.14 tools/fetch_dfam_nonhuman.py --out data/ref_genomes/dfam_nonhuman --limit 200
    python3.14 tools/fetch_dfam_nonhuman.py --out data/ref_genomes/dfam_nonhuman --clades Mus_musculus Drosophila_melanogaster Saccharomyces_cerevisiae Danio_rerio Zea_mays Caenorhabditis_elegans
"""
import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

DEFAULT_CLADES = [
    ("10090", "Mus musculus"),
    ("10116", "Rattus norvegicus"),
    ("7227", "Drosophila melanogaster"),
    ("6239", "Caenorhabditis elegans"),
    ("7955", "Danio rerio"),
    ("4932", "Saccharomyces cerevisiae"),
    ("4577", "Zea mays"),
    ("3702", "Arabidopsis thaliana"),
]
HUMAN_EXCLUDE = ("9606", "Homo sapiens", "Primates", "Catarrhini", "Hominidae", "Haplorrhini", "Euarchontoglires", "Eutheria", "Theria", "Mammalia", "Vertebrata")


def _get_json(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def fetch_clade(tax_id, species_name, limit=200, min_len=150, max_len=20000):
    params = urllib.parse.urlencode({"clade": tax_id, "clade_relatives": "descendants", "limit": limit, "format": "full"})
    url = f"https://www.dfam.org/api/families?{params}"
    data = _get_json(url, timeout=45)
    kept = []
    for fam in data.get("results", []):
        seq = (fam.get("consensus_sequence") or "").upper().replace("-", "")
        if not (min_len <= len(seq) <= max_len):
            continue
        clades = [c.get("name", "") if isinstance(c, dict) else str(c) for c in fam.get("clades", [])]
        if any(c in HUMAN_EXCLUDE for c in clades):
            continue
        kept.append({
            "id": fam["accession"],
            "name": fam.get("name") or fam["accession"],
            "class": fam.get("classification") or fam.get("repeat_type_name") or "transposon",
            "organism": species_name,
            "taxon_id": tax_id,
            "length": len(seq),
            "sequence": seq,
        })
    return kept


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", default="data/ref_genomes/dfam_nonhuman")
    parser.add_argument("--limit", type=int, default=200, help="Max families per clade")
    parser.add_argument("--target-mb", type=float, default=60.0, help="Stop once total bases reach this MB cap")
    args = parser.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    seen, entries, total_bp = set(), [], 0
    cap = int(args.target_mb * 1_000_000)

    for tax_id, name in DEFAULT_CLADES:
        if total_bp >= cap:
            break
        try:
            fams = fetch_clade(tax_id, name, limit=args.limit)
        except Exception as exc:
            print(f"{name} ({tax_id}): error {exc}", file=sys.stderr)
            continue
        added = 0
        for fam in fams:
            if fam["id"] in seen:
                continue
            seen.add(fam["id"])
            entries.append(fam)
            total_bp += fam["length"]
            added += 1
            if total_bp >= cap:
                break
        print(f"{name} ({tax_id}): +{added} families ({total_bp / 1e6:.2f} MB total)", file=sys.stderr)
        time.sleep(0.3)

    fa = out / "candidates_unmasked.fa"
    manifest = out / "manifest.json"
    with open(fa, "w", encoding="utf-8", newline="\n") as fh:
        for e in entries:
            fh.write(f">{e['id']} {e['name']} {e['organism'].replace(' ', '_')}\n")
            seq = e["sequence"]
            fh.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))
    meta = [{k: v for k, v in e.items() if k != "sequence"} for e in entries]
    manifest.write_text(json.dumps({"library": "dfam_nonhuman", "total_bp": total_bp, "elements": meta}, indent=1) + "\n", encoding="utf-8")
    print(f"Wrote {len(entries)} families ({total_bp:,} bp) to {fa}. Next: mask against hg38 + hs1 with tools/mask_library.py.")


if __name__ == "__main__":
    main()
