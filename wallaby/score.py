"""Compares a results document with the gene transfers a simulation planted.

A transfer or locus is right when it lies within `tolerance` bases of a planted junction on the same
chromosome. A site counts as present in a sample when the simulation put reads across it there.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path
from statistics import median


def near(item, site, tolerance):
    """Whether an item with chr, start and stop lies close to either junction of a planted site."""
    if item["chr"] != site["chr"]:
        return False
    return any(item["start"] - tolerance <= site[junction] <= item["stop"] + tolerance
               for junction in ("left_junction", "right_junction"))


def donor_base(site, flank):
    """The donor base that should sit next to the recipient at one junction of a planted site."""
    forward = site["orientation"] == "+"
    if flank == "L":
        return site["donor_start"] if forward else site["donor_end"]
    return site["donor_end"] if forward else site["donor_start"]


def breakpoint_errors(transfer, site, donor_length=None):
    """(recipient error, donor error) in bases of a transfer's best breakpoint, or None if it has none.

    The donor error is None when the breakpoint, shown only by reads cut short, has no donor base.
    On a circular donor, given its length, the last base and the first are neighbours.
    """
    point = transfer.get("breakpoint")
    if not point:
        return None
    wanted = site["left_junction"] if point["flank"] == "L" else site["right_junction"]
    donor = point.get("donor")
    if donor is None:
        return abs(point["recipient"] - wanted), None
    apart = abs(donor - donor_base(site, point["flank"]))
    return abs(point["recipient"] - wanted), min(apart, donor_length - apart) if donor_length else apart


def fragment_recall(results, fragments):
    """How many of the planted chimeric fragments came back as evidence in a locus, overall and by kind.

    `fragments` is the table of truth_fragments.tsv.gz as dicts. Only loci that keep their read pairs count.
    """
    seen = {(each["sample"], row[1]) for each in results["loci"] for row in each["detail"]}
    totals, found = {}, {}
    for row in fragments:
        for key in ("all", row["kind"]):
            totals[key] = totals.get(key, 0) + 1
            found[key] = found.get(key, 0) + ((row["sample"], row["qname"]) in seen)
    return {key: {"planted": totals[key], "found": found[key], "recall": round(found[key] / totals[key], 3)} for key in totals}


def read_fragments(path):
    with gzip.open(path, "rt") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def places(item):
    """Bases where a transfer or locus says its joins are: all its joins, else its breakpoint, else none."""
    points = item.get("joins") or item.get("breakpoints") or ([item["breakpoint"]] if item.get("breakpoint") else [])
    return [point["recipient"] for point in points]


def hits(item, site, tolerance):
    """Whether a transfer or locus is at a planted site: a join of its within `tolerance` bases of a junction of the
    site, or, when it names no join, its span extended by `tolerance`."""
    if item["chr"] != site["chr"]:
        return False
    points = places(item)
    if points:
        return any(abs(point - site[junction]) <= tolerance for point in points for junction in ("left_junction", "right_junction"))
    return near(item, site, tolerance)


def score(results, truth, tolerance=300, fragments=None):
    """Recall and precision of a results document against the planted truth.

    Each planted site is claimed by the strongest transfer at it. Further transfers at a claimed site are
    duplicates and count as wrong, as do transfers at no site.
    """
    sites = truth["sites"]
    samples = [each["name"] for each in results["samples"]]
    present = {site["id"]: [name for name in samples if site["expected_fragments"].get(name, 0) > 0] for site in sites}
    real = [site for site in sites if present[site["id"]]]

    found, errors, claimed = {}, [], set()
    for site in real:
        at_site = sorted((each for each in results["transfers"] if hits(each, site, tolerance)),
                         key=lambda each: -each["score"])
        if at_site:
            found[site["id"]] = at_site[0]
            claimed.add(id(at_site[0]))
            error = breakpoint_errors(at_site[0], site, truth.get("donor", {}).get("length"))
            if error:
                errors.append(error)

    wrong = [each for each in results["transfers"] if id(each) not in claimed]
    by_tier = {}
    for each in results["transfers"]:
        row = by_tier.setdefault(str(each.get("tier", "?")), {"called": 0, "wrong": 0})
        row["called"] += 1
        row["wrong"] += id(each) not in claimed
    top = [each for each in results["transfers"] if 1 <= each.get("tier", 4) <= 2]
    duplicates = [each for each in wrong if any(hits(each, site, tolerance) for site in real)]
    by_decoy = [each for each in wrong if any(
        each["chr"] == decoy["chr"] and each["start"] - tolerance <= decoy["end"] and each["stop"] + tolerance >= decoy["start"]
        for decoy in truth.get("decoys", []))]

    per_sample_hits = per_sample_total = 0
    missing = []
    for site in real:
        for name in present[site["id"]]:
            per_sample_total += 1
            if any(each["sample"] == name and each["score"] > 0 and hits(each, site, tolerance) for each in results["loci"]):
                per_sample_hits += 1
            else:
                missing.append((site["id"], name, site["expected_fragments"][name]))
    absent_calls = sum(
        1 for site in sites for name in samples if name not in present[site["id"]]
        for each in results["loci"] if each["sample"] == name and each["score"] > 0 and hits(each, site, tolerance))

    def spread(values):
        values = [value for value in values if value is not None]
        return {"median": median(values), "max": max(values), "sites": len(values), "of": len(found)} if values else None

    return {
        "fragments": fragment_recall(results, fragments) if fragments else None,
        "sites_planted": len(sites), "sites_present": len(real),
        "sites_found": len(found), "site_recall": round(len(found) / len(real), 3) if real else None,
        "transfers_called": len(results["transfers"]), "transfers_wrong": len(wrong), "transfers_duplicate": len(duplicates),
        "transfers_on_decoys": len(by_decoy),
        "precision": round(1 - len(wrong) / len(results["transfers"]), 3) if results["transfers"] else None,
        "precision_tiers_1_2": round(1 - sum(id(each) not in claimed for each in top) / len(top), 3) if top else None,
        "by_tier": dict(sorted(by_tier.items())),
        "wrong_ranks": [each.get("rank") for each in wrong],
        "sample_calls_found": per_sample_hits, "sample_calls_expected": per_sample_total,
        "sample_recall": round(per_sample_hits / per_sample_total, 3) if per_sample_total else None,
        "calls_where_site_is_absent": absent_calls,
        "breakpoint_error_recipient": spread(error[0] for error in errors),
        "breakpoint_error_donor": spread(error[1] for error in errors),
        "missed": [{"site": site, "sample": name, "expected_fragments": expected} for site, name, expected in missing],
        "wrong": [{"chr": each["chr"], "start": each["start"], "stop": each["stop"], "samples": each["samples"],
                   "confidence": each["confidence"]} for each in wrong],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="wallaby score")
    parser.add_argument("results", help="results.json of a run")
    parser.add_argument("truth", help="truth.json written by `wallaby simulate`")
    parser.add_argument("--tolerance", type=int, default=300, help="bases from a planted junction that still count")
    parser.add_argument("--json", action="store_true")
    arguments = parser.parse_args(argv)
    table = Path(arguments.truth).with_name("truth_fragments.tsv.gz")
    found = score(json.load(open(arguments.results)), json.load(open(arguments.truth)), arguments.tolerance,
                  read_fragments(table) if table.exists() else None)
    if arguments.json:
        print(json.dumps(found, indent=2))
        return 0
    for key, value in found.items():
        if key not in ("missed", "wrong"):
            print(f"{key:<30} {value}")
    for each in found["missed"]:
        print("missed   ", each)
    for each in found["wrong"]:
        print("wrong    ", each)
    return 0
