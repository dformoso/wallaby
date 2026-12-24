"""Makes new_rule_results.json.gz: the real results of 42 samples (2026-12-24) as the engine writes them since its tier rule of 2026-12-25, slimmed for the tests of the page.

    python tests/fixtures/make_new_rule_results.py PATH/TO/results.json OUT.json     (in the engine image: the ranking needs numpy)
    python tests/fixtures/make_new_rule_results.py PATH/TO/results.json              (writes new_rule_results.json.gz beside this file)

The real run was ranked by the engine before that rule, so its results hold neither `held` nor `counted_pairs` nor the cautions `short_mates` and `donor_absent`. `new_rule` ranks its
transfers again with the engine as it is, fed as `results.assemble` feeds it (the places with the reads that the document kept; the samples' noise and their reads of each donor), and puts
what the ranking sets (tier, rank, why, cautions, `held`, `counted_pairs`, each sample's own tier) in place of the old values, the transfers in the new order and what the page reads
that depends on the tiers (the table of genes, the joins on the donor, the samples' own tiers, the cohort, the headline and the legend of the tiers) made again by the engine's own
functions. Used whole, that is a document for testing the page (the 42-sample overlay of the integration, 87 MB; it is never published). `slim` keeps what the tests of the page need:
every call of the first two levels (44), every call that a check lowered (98: they keep their reads), and the first of the others that keep theirs, with the places behind them and 60 read
pairs of each place, packed as a page carries them (wallaby/pack.py). Nothing is made up: every field is the engine's.
"""
import copy
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from wallaby import rank, results, significance  # noqa: E402
from wallaby.loci import Calling  # noqa: E402
from wallaby.pack import pack  # noqa: E402

KEPT_PAIRS, OTHERS = 60, 58
# what `rank_transfers` sets on a transfer, and what `merge_samples` gives it to begin with
RANKED = ("n_samples", "fragments", "resolved", "both_flanks", "orientation", "by_sample", "counted_pairs", "tier", "significant", "log10_e", "chance", "tier_label", "why", "flags", "held", "rank", "shared_end")
GIVEN = ("virus", "viruses", "chr", "start", "stop", "samples", "loci", "reads", "split", "discordant", "score", "confidence", "donor", "breakpoint", "joins")


def new_rule(document):
    """The document (as `results.json` has it, not packed) with its transfers ranked again by the engine as it is now."""
    calling = Calling(**document["meta"]["calling"])
    genome = sum(length for _, length in document["recipient"]["chromosomes"]) or 3.1e9
    noise = {"alone": {each["name"]: each.get("alone") or 0 for each in document["samples"]}, "genome": genome, "reach": significance.chain_reach(calling.gap),
             "strong": {each["name"]: {found["name"]: found["strong"] if found.get("strong") is not None else found["reads"] for found in each["donor_depth"]["contigs"]}
                        for each in document["samples"] if (each.get("donor_depth") or {}).get("contigs")}}
    labels = {each["name"]: each["label"] for each in document["donor"].get("contigs", [])}
    old = {each["id"]: each for each in document["transfers"]}
    feed = [{key: copy.deepcopy(each[key]) for key in GIVEN} for each in document["transfers"]]
    ranked = rank.rank_transfers(feed, document["loci"], calling, len(document["samples"]), document["donor"]["name"], noise, labels)
    rows = []
    for each in ranked:
        before = old[each["id"]]
        assert (before["chr"], before["start"], before["stop"]) == (each["chr"], each["start"], each["stop"]), f"id {each['id']} is not the same place"  # the ids follow the genome
        rows.append({**{key: value for key, value in before.items() if key not in RANKED}, **{key: each[key] for key in RANKED if key in each}})
    tables = {"genes": rank.gene_table(rows), "hotspots": rank.hotspots(rows), "donor_junctions": rank.donor_junctions(rows)}
    names = [each["name"] for each in document["samples"]]
    inserted = {name: [each for each in rows if name in each["samples"]] for name in names}
    own = {name: [row["tier"] for each in inserted[name] for row in each["by_sample"] if row["sample"] == name] for name in names}
    for sample in document["samples"]:
        if "insertions" in sample:
            sample["insertions"] = [each["id"] for each in inserted[sample["name"]]]
        if "tiers" in sample:
            sample["tiers"] = {str(tier): own[sample["name"]].count(tier) for tier in rank.LABELS}
    if document.get("screen"):  # the insertions of each donor in each sample, of the first two levels: made again from the new tiers
        relevant = Counter((each.get("virus"), name) for each in rows if each["tier"] <= 2 for name in each["samples"])
        cells, totals = [], {}
        for cell in document["screen"]["cells"]:
            found = relevant.get((cell["donor"], cell["sample"]), 0)
            if cell["reads"] or found:
                cells.append({**cell, "insertions": found})
                total = totals.setdefault(cell["donor"], {"donor": cell["donor"], "samples": 0, "reads": 0, "insertions": 0})
                total["samples"] += 1 if cell["reads"] else 0
                total["reads"] += cell["reads"]
                total["insertions"] += found
        document["screen"] = {**document["screen"], "cells": cells, "by_donor": sorted(totals.values(), key=lambda each: (-each["insertions"], -each["samples"], -each["reads"], each["donor"]))}
    headline, sentence = results.describe(rows, document["donor"]["name"], document["recipient"]["name"], document["samples"], document["loci"], document["meta"].get("annotated", True), labels)
    document["meta"].update(headline=headline, summary=sentence, tiers=rank.legend(calling))
    document["transfers"] = rows
    document.update(tables)
    document["cohort"] = results.cohort_summary(rows, document["samples"], tables)
    return document


def slim(document):
    """What the tests of the page keep of a document that `new_rule` has made."""
    rows = document["transfers"]
    reads = {each["key"] for each in document["loci"] if each["detail"]}
    ids = {each["id"] for each in rows if each["tier"] <= 2 or each.get("held")}
    ids |= {each["id"] for each in [each for each in rows if each["id"] not in ids and all(key in reads for key in each["loci"])][:OTHERS]}  # the others that keep their reads, by the engine's rank
    transfers = [{key: value for key, value in each.items() if key != "gene_models"} for each in rows if each["id"] in ids]
    keys = {key for each in transfers for key in each["loci"]}
    loci = [{**each, "detail": each["detail"][:KEPT_PAIRS]} for each in document["loci"] if each["key"] in keys]
    samples = {name for each in transfers for name in each["samples"]}
    donors = {each["virus"] for each in transfers} | {name for each in transfers for name in each.get("viruses", {})}
    return {
        "version": document["version"],
        "meta": {**{key: document["meta"][key] for key in ("title", "dataset", "library", "annotated", "calling", "tiers", "warnings", "note") if key in document["meta"]}, "finished": True,
                 "headline": f"{len(transfers)} of the {len(rows)} insertions of {len(document['samples'])} samples: the engine's {sum(each['tier'] <= 2 for each in rows)} confirmed or probable, "
                             f"the {sum(bool(each.get('held')) for each in rows)} that its checks lowered, and the first of the others that keep their reads",
                 "summary": "A slim copy of real results as the engine ranks them since its tier rule of 2026-12-25, for the tests of the page."},
        "donor": {**{key: document["donor"][key] for key in ("name", "length", "circular")}, "contigs": [each for each in document["donor"]["contigs"] if each["name"] in donors],
                  "genes": [each for each in document["donor"]["genes"] if each.get("contig") in donors]},
        "recipient": document["recipient"],
        "samples": [{"name": each["name"], "stage": "done", "alone": each.get("alone")} for each in document["samples"] if each["name"] in samples],
        "transfers": transfers, "loci": loci,
        "library": [{**each, "sequence": ""} for each in document["library"] if each["name"] in donors],
        "failures": {}, "run": {"jobs": [], "telemetry": [], "usage": {}},
    }


if __name__ == "__main__":
    document = new_rule(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")))
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(json.dumps(document, separators=(",", ":")), encoding="utf-8")
        print(sys.argv[2], "the whole document, as the page tests read it")
    else:
        target = Path(__file__).with_name("new_rule_results.json.gz")
        text = json.dumps(pack(slim(document)), separators=(",", ":")).encode()
        target.write_bytes(gzip.compress(text, compresslevel=9, mtime=0))
        print(target, len(text), "bytes of JSON,", target.stat().st_size, "bytes packed")
