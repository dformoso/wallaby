"""Makes top200_results.json.gz: the 200 insertions that the engine ranked first in the real results of 42 samples (2026-12-24), with the places behind them and
60 stored read pairs of each place, packed as a page carries them (wallaby/pack.py). tests/test_ranking.py and tools/rank-table.mjs rank them with the page's own checks.

    python tests/fixtures/make_top200.py PATH/TO/results.json

Only what the checks and the page's list read is kept: no gene models, no tables made from the insertions, no depths, no bases of the donors.
"""
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from wallaby.pack import pack  # noqa: E402

TOP, KEPT_PAIRS = 200, 60


def slim(document):
    transfers = [{key: value for key, value in each.items() if key != "gene_models"} for each in document["transfers"][:TOP]]
    keys = {key for each in transfers for key in each["loci"]}
    loci = [{**each, "detail": each["detail"][:KEPT_PAIRS]} for each in document["loci"] if each["key"] in keys]
    samples = {name for each in transfers for name in each["samples"]}
    donors = {each["virus"] for each in transfers} | {name for each in transfers for name in each.get("viruses", {})}
    contigs = [each for each in document["donor"]["contigs"] if each["name"] in donors]
    return {
        "version": document["version"],
        "meta": {**{key: document["meta"][key] for key in ("title", "dataset", "library", "annotated", "calling", "tiers", "warnings", "note") if key in document["meta"]}, "finished": True,
                 "headline": f"The {TOP} insertions that the engine ranks first, of {len(document['samples'])} samples", "summary": "A slim copy of real results, for the tests of the page's ranking."},
        "donor": {**{key: document["donor"][key] for key in ("name", "length", "circular")}, "contigs": contigs, "genes": [each for each in document["donor"]["genes"] if each.get("contig") in donors]},
        "recipient": document["recipient"],
        "samples": [{"name": each["name"], "stage": "done", "alone": each.get("alone")} for each in document["samples"] if each["name"] in samples],
        "transfers": transfers, "loci": loci,
        "library": [{**each, "sequence": ""} for each in document["library"] if each["name"] in donors],
        "failures": {}, "run": {"jobs": [], "telemetry": [], "usage": {}},
    }


if __name__ == "__main__":
    document = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    target = Path(__file__).with_name("top200_results.json.gz")
    text = json.dumps(pack(slim(document)), separators=(",", ":")).encode()
    target.write_bytes(gzip.compress(text, compresslevel=9, mtime=0))
    print(target, len(text), "bytes of JSON,", target.stat().st_size, "bytes packed")
