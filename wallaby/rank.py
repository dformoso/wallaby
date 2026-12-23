"""Orders the putative insertions of a run by how much their evidence deserves attention, and says why in words.

An insertion is a "transfer": one place in the recipient where the evidence of all samples together points to
donor DNA. Its tier says how sure the evidence makes us (the rules are in docs/results-format.md), and the rank puts the
surest first, then the ones seen in the most samples, then the ones with the most fragments behind the best join.
The page lets a reader re-sort, but it opens in this order, and the command line and the CSV files use it too.
"""
from collections import Counter
from itertools import groupby

import math

from .loci import best_join
from .significance import describe as chance_words, log10_joint

LABELS = {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}
HOTSPOT_GAP = 50_000  # bases between neighbouring transfers that still make one stretch of chromosome
CONFIDENCE = {"low": 0, "medium": 1, "high": 2}


def chromosome_order(name):
    """Sorts 1 to 22 by number, then the rest by name."""
    short = name.removeprefix("chr")
    return (0, int(short), "") if short.isdigit() else (1, 0, short)


def legend(calling):
    """The four tiers with their rules in words, for the page to show."""
    many, some = calling.high_fragments, calling.confident_split
    rules = {
        1: f"the genomes meet at one exact base (split reads) in {many} or more separate fragments and a read pair "
           f"spans the join; or in {some} or more fragments and both ends of the insertion were found",
        2: f"the join is resolved to the base in {some} or more fragments, or {some + 2} or more read pairs span it",
        3: "2 fragments resolve the join, or a join or a cut plus a spanning pair, or 2 spanning pairs",
        4: "one uniquely placed read or pair is all there is, or too few fragments to rule out chance in a sample with this much noise",
    }
    return [{"tier": tier, "label": LABELS[tier], "rule": rules[tier]} for tier in LABELS]


def plural(count, word):
    return f"{count:,} {word}{'' if count == 1 else 's'}"


def resolved(point):
    """Whether a join is read through to the base on both genomes by split reads."""
    return bool(point) and point.get("donor") is not None and point.get("split", 0) > 0


def flanks(points):
    """The sides of the insertion on which a resolved join was found."""
    return {point["flank"] for point in points if resolved(point)}


MIN_REACH = 35  # bases that some read must match on each side of a join: a stretch shorter than this matches the other genome by chance somewhere


def short_overhang(point, discordant):
    """Whether every split read of a join stops short on one side, with hardly a pair across it.

    A real junction falls anywhere along its reads, so among a few fragments some run 35 or more bases into each genome (with 150-base reads a
    fragment is shorter than that on one side only about a quarter of the time, so two fragments both are in about one case in ten). A donor sequence that is in the sample in hundreds of copies is
    different: each of its reads carries the same 21 to 29 bases that happen to match some place in the human genome, whether or not DNA ever joined
    there, and counting the reads (2,000 of them at one base in a KSHV line) says nothing. Pairs with a mate on each genome are independent of this.
    """
    return bool(point) and resolved(point) and point.get("split", 0) >= 2 and bool(point.get("reach")) and min(point["reach"]) < MIN_REACH \
        and discordant < 3


def tier_of(point, discordant, both, calling):
    """1 to 4 from the best join, the pairs that span it, and whether both ends of the insertion were found.

    Only a join that is read through to the base on both genomes, or many pairs with one mate on each genome, can reach the
    first two tiers. A cut, where reads merely stop matching the recipient, never does: a stretch of the recipient that
    resembles the donor makes cuts of many fragments with hardly a spanning pair, while a real junction gives spanning pairs
    and split reads in comparable numbers.
    """
    fragments = point["fragments"] if point else 0
    solved = resolved(point)
    many, some = calling.high_fragments, calling.confident_split
    tier = 4
    if solved and ((fragments >= many and discordant >= 1) or (fragments >= some and both)):
        tier = 1
    elif (solved and fragments >= some) or discordant >= some + 2:
        tier = 2
    elif (solved and fragments >= 2) or discordant >= 2 or (fragments >= 1 and discordant >= 1):
        tier = 3
    if tier < 3 and short_overhang(point, discordant):
        tier = 3
    return tier


def per_sample(members, calling, noise=None):
    """One row for each sample that has loci in a transfer, with the tier that its own evidence alone would give."""
    rows = {}
    for locus in members:
        row = rows.setdefault(locus["sample"], {
            "sample": locus["sample"], "locus": locus["key"], "reads": 0, "fragments": 0, "split": 0, "discordant": 0,
            "score": 0.0, "confidence": "low", "points": [], "best": -1.0})
        for key in ("reads", "fragments", "split", "discordant"):
            row[key] += locus[key]
        row["score"] += locus["score"]
        row["points"].extend(locus["breakpoints"])
        row["confidence"] = max(row["confidence"], locus["confidence"], key=CONFIDENCE.get)
        if locus["score"] > row["best"]:
            row["locus"], row["best"] = locus["key"], locus["score"]
    found = []
    for row in rows.values():
        points = row.pop("points")
        row.pop("best")
        point = best_join(points, calling)
        row["breakpoint"] = {"recipient": point["recipient"], "donor": point.get("donor")} if point else None
        row["tier"] = tier_of(point, row["discordant"], {"L", "R"} <= flanks(points), calling)
        if noise:
            row["log10_e"] = round(log10_joint([(row["fragments"], noise["alone"].get(row["sample"], 0))], noise["genome"], noise["reach"]), 1)
            if row["log10_e"] >= math.log10(calling.alpha):
                row["tier"] = 4
        row["score"] = round(row["score"], 1)
        found.append(row)
    return sorted(found, key=lambda row: (row["tier"], -row["fragments"], row["sample"]))


def explain(transfer, total, donor, noise=None, labels=None):
    """Short reasons for a transfer's tier, strongest first. `labels` says what to call each of the donor's sequences."""
    point, why = transfer["breakpoint"], []
    donor = (labels or {}).get(transfer.get("virus"), donor)
    if point:
        place = f"{transfer['chr']}:{point['recipient']:,}"
        if transfer["resolved"]:
            text = f"{plural(point['split'], 'fragment')} with a split read join {place} to {donor}:{point['donor']:,}"
            if point["fragments"] > point["split"]:
                text += f"; {point['fragments']:,} fragments in all end at that base"
            why.append(text)
        else:
            why.append(f"{plural(point['fragments'], 'fragment')} end at {place}, but no read runs on into the {donor} to say where")
    if transfer["discordant"]:
        why.append(f"{plural(transfer['discordant'], 'read pair')} with one mate on each genome")
    if transfer["both_flanks"]:
        why.append("both ends of the insertion were found")
    if transfer["n_samples"] > 1:
        why.append(f"seen in {transfer['n_samples']} of {total} samples")
    if noise:
        why.append(f"unrelated fragments would pile up like this {chance_words(transfer['log10_e'])}")
    return why


def warn(transfer, members):
    """Cautions for a reader, as [{code, text}]."""
    flags, point = [], transfer["breakpoint"]
    if not transfer["resolved"]:
        span = transfer["stop"] - transfer["start"] + 1
        flags.append({"code": "unresolved", "text": f"The exact join is not read through, so the position is known only "
                                                    f"to within about {span:,} bases."})
    if point and point["fragments"] == 1:
        flags.append({"code": "single_fragment", "text": "The best join rests on a single fragment."})
    if short_overhang(point, transfer["discordant"]):
        flags.append({"code": "short_overhang", "text": f"No read runs further than {min(point['reach'])} bases into one of the two genomes at this join "
                                                        f"(a real junction has reads that reach {MIN_REACH} or more on both sides), however many reads there are: "
                                                        "the same few bases match here by chance, or by resemblance."})
    if transfer["resolved"] and not transfer["both_flanks"]:
        flags.append({"code": "one_sided", "text": "Only one end of the insertion was found."})
    if transfer["fragments"] and transfer["reads"] > 4 * transfer["fragments"]:
        flags.append({"code": "duplicates", "text": f"{transfer['reads']:,} reads come from {transfer['fragments']:,} "
                                                    "fragments: many are copies of the same molecules."})
    if not transfer.get("significant", True):
        flags.append({"code": "could_be_chance", "text": "This many fragments is within what chance gives in a sample with this "
                                                         "much stray donor DNA."})
    unique = sum(each["unique"] for each in members)
    if transfer["fragments"] and unique < 0.5 * transfer["fragments"]:
        flags.append({"code": "low_uniqueness", "text": "Most of the reads could belong to more than one place."})
    if transfer.get("shared_end"):
        flags.append({"code": "shared_donor_end", "text": f"The same donor base ({transfer['shared_end']['donor']:,}) is joined to {transfer['shared_end']['places']} other places of the "
                                                          "genome in this sample: a stretch at the end of the donor that matches the genome in many places gives this, "
                                                          "and so does an insertion that was copied (check that the reads run well into both genomes)."})
    joins = Counter((row["breakpoint"]["recipient"], row["breakpoint"]["donor"]) for row in transfer["by_sample"]
                    if row["breakpoint"] and row["breakpoint"]["donor"] is not None)
    if joins and joins.most_common(1)[0][1] > 1:
        flags.append({"code": "shared_junction", "text": "The same join, to the base, shows in several samples: check for "
                                                         "a shared origin or contamination."})
    return flags


def rank_transfers(transfers, loci, calling, total, donor, noise=None, labels=None):
    """Adds tier, rank, why, flags and the rest to each transfer and puts them in order of relevance.

    `loci` is every locus with its "key"; `total` the number of samples in the run. `noise` is {"alone": {sample: fragments
    that landed alone}, "genome": bases, "reach": bases}, from which the chance of each place is worked out (see significance.py);
    without it every place counts as significant. Returns the same list.
    """
    by_key = {each["key"]: each for each in loci}
    ends = Counter((sample, (each["breakpoint"] or {}).get("donor_chrom"), (each["breakpoint"] or {}).get("donor"))
                   for each in transfers if resolved(each["breakpoint"]) for sample in each["samples"])
    for transfer in transfers:
        members = [by_key[key] for key in transfer["loci"]]
        point_now = transfer["breakpoint"]
        if resolved(point_now):
            places = max(ends[(sample, point_now["donor_chrom"], point_now["donor"])] for sample in transfer["samples"]) - 1
            if places >= 2:
                transfer["shared_end"] = {"donor": point_now["donor"], "places": places}
        point = transfer["breakpoint"]
        transfer["n_samples"] = len(transfer["samples"])
        transfer["fragments"] = sum(each["fragments"] for each in members)
        transfer["resolved"] = resolved(point)
        transfer["both_flanks"] = {"L", "R"} <= flanks(transfer["joins"])
        transfer["orientation"] = point.get("orientation") if point else None
        transfer["by_sample"] = per_sample(members, calling, noise)
        transfer["tier"] = tier_of(point, transfer["discordant"], transfer["both_flanks"], calling)
        transfer["significant"] = True
        if noise:
            transfer["log10_e"] = round(log10_joint([(row["fragments"], noise["alone"].get(row["sample"], 0)) for row in transfer["by_sample"]],
                                                    noise["genome"], noise["reach"]), 1)
            transfer["chance"] = chance_words(transfer["log10_e"])
            transfer["significant"] = transfer["log10_e"] < math.log10(calling.alpha)
            if not transfer["significant"]:
                transfer["tier"] = 4
        if transfer["tier"] < 3 and not transfer["resolved"] and sum(each["unique"] for each in members) < 0.5 * transfer["fragments"]:
            transfer["tier"] = 3  # most of its reads could belong to other places and no split read says where the join is: it is only a place to look at
        transfer["tier_label"] = LABELS[transfer["tier"]]
        transfer["why"] = explain(transfer, total, donor, noise, labels)
        transfer["flags"] = warn(transfer, members)
    transfers.sort(key=lambda each: (each["tier"], -each["n_samples"], -(each["breakpoint"]["fragments"] if each["breakpoint"] else 0),
                                     -each["discordant"], -each["score"], chromosome_order(each["chr"]), each["start"]))
    for number, each in enumerate(transfers, 1):
        each["rank"] = number
    # identifiers follow the genome, so that they hold still while the ranking changes as samples finish
    for number, each in enumerate(sorted(transfers, key=lambda found: (chromosome_order(found["chr"]), found["start"])), 1):
        each["id"] = number
    return transfers


def gene_table(transfers):
    """The genes that transfers fall in: how many transfers and samples each has, strongest first."""
    table = {}
    for transfer in transfers:
        position = transfer["breakpoint"]["recipient"] if transfer["breakpoint"] else transfer["start"]
        for name in dict.fromkeys(each for each in transfer.get("genes", "").split(", ") if each):
            row = table.setdefault(name, {"gene": name, "n_transfers": 0, "n_samples": 0, "samples": set(), "transfers": [],
                                          "best_tier": 4, "positions": [], "where": Counter()})
            row["n_transfers"] += 1
            row["samples"].update(transfer["samples"])
            row["transfers"].append(transfer["id"])
            row["best_tier"] = min(row["best_tier"], transfer["tier"])
            row["positions"].append({"chr": transfer["chr"], "pos": position, "transfer": transfer["id"]})
            row["where"][transfer.get("where") or "unknown"] += 1
    rows = []
    for row in table.values():
        row["samples"] = sorted(row["samples"])
        row["n_samples"] = len(row["samples"])
        row["where"] = dict(row["where"])
        rows.append(row)
    return sorted(rows, key=lambda each: (each["best_tier"], -each["n_samples"], -each["n_transfers"], each["gene"]))


def hotspots(transfers):
    """Stretches of a chromosome where transfers of two or more samples gather, strongest first."""
    found = []
    for chrom, group in groupby(sorted(transfers, key=lambda each: (chromosome_order(each["chr"]), each["start"])),
                                key=lambda each: each["chr"]):
        cluster = []
        for transfer in [*group, None]:
            if cluster and (transfer is None or transfer["start"] - max(each["stop"] for each in cluster) > HOTSPOT_GAP):
                samples = sorted({name for each in cluster for name in each["samples"]})
                if len(cluster) > 1 and len(samples) > 1:
                    genes = dict.fromkeys(gene for each in cluster for gene in each.get("genes", "").split(", ") if gene)
                    found.append({"chr": chrom, "start": min(each["start"] for each in cluster),
                                  "stop": max(each["stop"] for each in cluster), "n_transfers": len(cluster),
                                  "n_samples": len(samples), "samples": samples, "transfers": [each["id"] for each in cluster],
                                  "genes": ", ".join(genes)})
                cluster = []
            if transfer is not None:
                cluster.append(transfer)
    found.sort(key=lambda each: (-each["n_samples"], -each["n_transfers"], chromosome_order(each["chr"]), each["start"]))
    for number, each in enumerate(found, 1):
        each["id"] = number
    return found


def donor_junctions(transfers):
    """Where on the donor each join that was read through lies, for a picture of the whole donor."""
    return [{"transfer": transfer["id"], "contig": join.get("donor_chrom") or transfer.get("virus", ""), "pos": join["donor"],
             "flank": join["flank"], "orientation": join.get("orientation"), "fragments": join["fragments"], "tier": transfer["tier"]}
            for transfer in transfers for join in transfer["joins"] if resolved(join)]
