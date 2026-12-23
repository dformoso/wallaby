"""Makes real_results.json, a small part of the real results of two public genomes (outputs/overnight_screen), so that the tests of the page have real
results to read on a fresh clone too. Every top-level key is there. Kept: every confirmed and probable insertion, the first possible and weak ones, and
the insertions of one hotspot, each with its loci; the reads of a few pairs; the depth of the donors that are joined. What is counted is counted again
from what is kept, and the insertions are numbered again, so that the file follows docs/results-format.md as a whole one does.

    python3.14 tests/fixtures/make_real_results.py [outputs/overnight_screen/out/results.json]
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "outputs" / "overnight_screen" / "out" / "results.json"
FEW = 12  # possible insertions, and weak ones
PAIRS = 12  # read pairs kept for each place


def small(doc):
    spots = doc["hotspots"][:1]
    wanted = {name for spot in spots for name in spot["transfers"]}
    for tier in (3, 4):
        wanted.update([each["id"] for each in doc["transfers"] if each["tier"] == tier][:FEW])
    transfers = [each for each in doc["transfers"] if each["tier"] <= 2 or each["id"] in wanted]
    order = {name: at for at, (name, _) in enumerate(doc["recipient"]["chromosomes"])}
    new = {each["id"]: at for at, each in enumerate(sorted(transfers, key=lambda each: (order[each["chr"]], each["start"], each["id"])), 1)}
    for rank, each in enumerate(transfers, 1):
        each.update(id=new[each["id"]], rank=rank)
    called = {key for each in transfers for key in each["loci"]}
    counted = {key for each in doc["transfers"] for key in each["loci"]}
    spare = [each["key"] for each in doc["loci"] if each["key"] not in counted][:3]  # places that make no insertion
    loci = [each for each in doc["loci"] if each["key"] in called or each["key"] in spare]
    for each in loci:
        each["detail"] = each["detail"][:PAIRS]

    def kept(row):
        row["transfers"] = [new[each] for each in row["transfers"] if each in new]
        return row

    by_id = {each["id"]: each for each in transfers}
    genes = [kept(row) for row in doc["genes"]]
    genes = [row for row in genes if row["transfers"]]
    for row in genes:
        found = [by_id[each] for each in row["transfers"]]
        names = {name for each in found for name in each["samples"]}
        row.update(n_transfers=len(found), samples=[name for name in row["samples"] if name in names], best_tier=min(each["tier"] for each in found),
                   positions=[{**each, "transfer": new[each["transfer"]]} for each in row["positions"] if each["transfer"] in new])
        row["n_samples"] = len(row["samples"])
    joined = {each["virus"] for each in transfers if each["tier"] <= 2}
    for sample in doc["samples"]:
        name, own = sample["name"], [row["tier"] for each in transfers for row in each["by_sample"] if row["sample"] == sample["name"]]
        depth = sample["donor_depth"]
        for each in depth["contigs"]:
            if each["name"] not in joined:
                each["mean"] = []
        depth["mean"] = [value for each in depth["contigs"] for value in each.get("mean") or []]
        sample.update(insertions=[each["id"] for each in transfers if name in each["samples"]], tiers={str(tier): own.count(tier) for tier in (1, 2, 3, 4)},
                      loci=sum(each["sample"] == name for each in loci))
    for each in doc["library"]:
        if each["name"] != "AF033819.3":  # the bases of one donor are enough
            each["sequence"] = ""
    doc.update(transfers=transfers, loci=loci, genes=genes, hotspots=[kept(row) for row in spots],
               donor_junctions=[{**row, "transfer": new[row["transfer"]]} for row in doc["donor_junctions"] if row["transfer"] in new])
    doc["cohort"]["by_tier"] = {str(tier): sum(each["tier"] == tier for each in transfers) for tier in (1, 2, 3, 4)}
    doc["run"]["telemetry"] = doc["run"]["telemetry"][:20]
    doc["meta"]["trimmed"] = "A small part of real results, for tests: see tests/fixtures/make_real_results.py"
    return doc


if __name__ == "__main__":
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else SOURCE
    target = HERE / "real_results.json"
    target.write_text(json.dumps(small(json.loads(source.read_text(encoding="utf-8"))), separators=(",", ":"), ensure_ascii=False), encoding="utf-8", newline="\n")
    print(target, f"{target.stat().st_size:,} bytes")
