"""Orders the putative insertions of a run by how much their evidence deserves attention, and says why in words.

An insertion is a "transfer": one place in the recipient where the evidence of all samples together points to
donor DNA. Its tier says how sure the evidence makes us (the rules are in docs/results-format.md), and the rank puts the
surest first, then the ones seen in the most samples, then the ones with the most fragments behind the best join.
The page lets a reader re-sort, but it opens in this order, and the command line and the CSV files use it too.
"""
from collections import Counter
from itertools import groupby

import math

from .evidence import KINDS
from .loci import Calling, best_join
from .significance import describe as chance_words, log10_joint

LABELS = {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}
HOTSPOT_GAP = 50_000  # bases between neighbouring transfers that still make one stretch of chromosome
CONFIDENCE = {"low": 0, "medium": 1, "high": 2}

MIN_REACH = 35  # bases that some read must match on each side of a join: a stretch shorter than this matches the other genome by chance somewhere
MIN_CLEAR = 30  # of the shorter side, bases that only that genome explains (the bases that both genomes share at the join say nothing): what the engine asks of any match (Rules.min_mapped)
MIN_MATE = 30  # bases of the human genome that a mate must match, where the pairs of a place are, for the pair to count: what the engine asks of any mate (Rules.min_mapped)
DONOR_MARGIN = 2  # a sample may have this many times more fragments of the donor at a place than it has reads that match the donor well
PAIR_KIND = KINDS.index("1Md_1Mr")  # the kind of a stored read pair (detail row) that has one mate on each genome
UNIQUE = 2  # the flag of a stored read pair that is uniquely placed


def chromosome_order(name):
    """Sorts 1 to 22 by number, then the rest by name."""
    short = name.removeprefix("chr")
    return (0, int(short), "") if short.isdigit() else (1, 0, short)


def legend(calling):
    """The four tiers with their rules in words, for the page to show."""
    many, some = calling.high_fragments, calling.confident_split
    donor = f"no sample that shows the place has more than {'twice' if DONOR_MARGIN == 2 else f'{DONOR_MARGIN} times'} as many fragments of the donor here as it has reads that match the donor"
    rules = {
        1: f"the genomes meet at one exact base (split reads) in {many} or more separate fragments and a read pair "
           f"spans the join; or in {some} or more fragments and both ends of the insertion were found; at each join some read "
           f"runs {MIN_REACH} or more bases into each genome, and {donor}",
        2: f"the join is resolved to the base in {some} or more fragments, with some read running {MIN_REACH} or more bases into each genome; "
           f"or {some + 2} or more read pairs span it, each with a human mate of {MIN_MATE} or more bases at that place; and {donor}",
        3: "2 fragments resolve the join, or a join or a cut plus a spanning pair, or 2 spanning pairs; also any place that would be better "
           "but fails a check of the two tiers above (its cautions say which)",
        4: "one uniquely placed read or pair is all there is, or too few fragments to rule out chance in a sample with this much noise",
    }
    return [{"tier": tier, "label": LABELS[tier], "rule": rules[tier]} for tier in LABELS]


def plural(count, word):
    return f"{count:,} {word}{'' if count == 1 else 's'}"


def resolved(point):
    """Whether a join is read through to the base on both genomes by split reads."""
    return bool(point) and point.get("donor") is not None and point.get("split", 0) > 0


def reach_of(point):
    """For the split reads of a join: (the bases of the shorter side that some read reaches, of them the bases that only that genome explains), or None when not kept."""
    reach = point.get("reach") if point else None
    if not reach:
        return None
    return min(reach), min(reach) - max(point.get("microhomology") or 0, 0)


def bases(count):
    """A number of bases for a sentence: a median can end in a half."""
    return f"{count:g}"


def proven(point):
    """Whether a join is read through to the base AND carries its own proof: some split read runs MIN_REACH bases into each genome.

    A real junction falls anywhere along its reads, so the longest overhang of its split reads grows with their number: the chance that k fragments of a
    real junction all stay under 35 bases on one given side is (15 / (L - 39)) to the power k for reads of L bases if it falls at a uniform place (0.135^k at 150
    bases, 0.25^k at 100; in the stored reads of the real calls of the 32-genome run the human side stops short about 1 time in 4 at 150 bases and the donor
    side 1 in 6, so such a call with 3 split fragments is missed about 2 times in 100, one with 5 about 1 in 1,000). Chance and repeats do not grow: of 5,112 joins that the chance model says chance alone could give, 0.2% have any read past 35 bases on their
    shorter side, and the thousands of reads at one base of a KSHV line all carry the same 23 bases. The bases that both genomes share at the join
    (the microhomology) are no proof of either, so of the shorter side MIN_CLEAR bases must be ones that only that genome explains. A join whose breakpoint
    has no stored reach (made before reach was kept) counts as it always did.
    """
    if not resolved(point):
        return False
    found = reach_of(point)
    return found is None or (found[0] >= MIN_REACH and found[1] >= MIN_CLEAR)


def flanks(points):
    """The sides of the insertion on which a join that is read through, and proven, was found."""
    return {point["flank"] for point in points if proven(point)}


def short_overhang(point, discordant):
    """The rule before 2026-12-25: whether every split read of a join stops short on one side, with hardly a pair across it.

    Kept for `tier_of(..., floor=False)` and so for `held`: it tells which calls the checks lowered. Three pairs were then taken to be independent of the
    short overhang; they are not always (see `real_pairs`), and a join with one split fragment was not judged at all.
    """
    return bool(point) and resolved(point) and point.get("split", 0) >= 2 and bool(point.get("reach")) and min(point["reach"]) < MIN_REACH \
        and discordant < 3


def tier_of(point, discordant, both, calling, pairs=None, floor=True):
    """1 to 4 from the best join, the pairs that span it, and whether both ends of the insertion were found.

    Only a join that is read through to the base on both genomes, or many pairs with one mate on each genome, can reach the
    first two tiers. A cut, where reads merely stop matching the recipient, never does: a stretch of the recipient that
    resembles the donor makes cuts of many fragments with hardly a spanning pair, while a real junction gives spanning pairs
    and split reads in comparable numbers.

    The evidence has to prove itself (`floor`). A join counts as read through only if it is `proven`, and no number of pairs makes up for that. A pair
    counts for the first two tiers only if it is one of the `pairs` that `real_pairs` found; without `pairs` every pair counts, as before. What fails the
    floor stays in the third tier when it has the reads for it. `floor=False` is the rule as it was, to tell what the floor changes.
    """
    fragments = point["fragments"] if point else 0
    solved = resolved(point)
    many, some = calling.high_fragments, calling.confident_split
    if floor:
        pairs = discordant if pairs is None else min(pairs, discordant)
        sure = proven(point)
    else:
        pairs, sure = discordant, solved
    tier = 4
    if sure and ((fragments >= many and pairs >= 1) or (fragments >= some and both)):
        tier = 1
    elif (sure and fragments >= some) or pairs >= some + 2:
        tier = 2
    elif (solved and fragments >= 2) or discordant >= 2 or (fragments >= 1 and discordant >= 1):
        tier = 3
    if not floor and tier < 3 and short_overhang(point, discordant):
        tier = 3
    return tier


def longest(parts, low=None, high=None):
    """The length of the longest of some stored parts [start, end, ...] (among those that touch low..high when given), or 0."""
    return max((each[1] - each[0] + 1 for each in parts if low is None or (each[0] <= high and each[1] >= low)), default=0)


def molecule(near, far):
    """What the copies of one molecule share: where it began on each match (the engine's own `fragment`), from the parts of a stored read pair."""
    return tuple(sorted((each[4], each[0] if each[4] == "+" else each[1]) for each in (*near, *far)))


def real_pairs(members):
    """How many of the pairs with one mate on each genome that some loci count are shown, by their stored reads, to be pairs at their place.

    A pair is placed in a locus by a match of the human genome, and the match that places it is not always its human mate: a read of a donor that
    is in the sample in hundreds of thousands of copies carries, about one time in five (a random-sequence estimate), a stretch of 21 bases that is found
    somewhere in the human genome by chance, and the pair is then counted there although its human mate lies elsewhere (30 bases, what a mate must match
    to count as on a genome: one read in 1.5 million). So a pair counts only if a human match of MIN_MATE bases or more lies in the locus and its donor
    mate matches as many (a locus narrower than that holds none, and needs no reads to say so), and copies of one molecule count once. Only the stored
    reads can be looked at (at most the 600 that a scan stores for a place, split reads first): the count is a lower bound where a place filled them. A locus whose
    reads were not kept counts as the engine counted it. Returns {"pairs": how many count, or None when no place could be looked at, "stored": how many of
    the pairs were looked at, "total": the pairs the engine counted}.
    """
    counted = unchecked = total = looked = stored = 0
    for locus in members:
        found = locus["discordant"]
        total += found
        if not found:
            continue
        if locus["stop"] - locus["start"] + 1 < MIN_MATE:
            looked += 1
            stored += found
            continue
        if not locus.get("detail"):
            unchecked += found
            continue
        looked += 1
        low, high = locus["start"] - 50, locus["stop"] + 50
        shown, counting = set(), set()
        for kind, _, near, far, flags in locus["detail"]:
            if kind != PAIR_KIND or not flags & UNIQUE:
                continue
            shown.add(molecule(near, far))
            if longest(near, low, high) >= MIN_MATE and longest(far) >= MIN_MATE:
                counting.add(molecule(near, far))
        counted += min(found, len(counting))
        stored += min(found, len(shown))
    return {"pairs": counted + unchecked if looked else None, "stored": stored + unchecked, "total": total}


def pairs_matter(transfer, calling):
    """Whether counting only the pairs that `real_pairs` shows to count gives the transfer a lower tier than counting every pair would."""
    if "counted_pairs" not in transfer:
        return False
    both, point = transfer["both_flanks"], transfer["breakpoint"]
    return tier_of(point, transfer["discordant"], both, calling) < tier_of(point, transfer["discordant"], both, calling, transfer["counted_pairs"])


def donor_control(members, contig, strong, calling):
    """The samples of a place in which the donor is not there: [(sample, fragments of the place, reads that match the donor well)], the widest gap first.

    Every fragment of an insertion has a read with some of the donor in it, and all but those with fewer than 30 bases of it are counted among `strong`, the reads
    that match a donor sequence over 30 bases or more. So a sample that holds an insertion has about as many such reads as the place has fragments, or more: simulated
    insertions of 30 to 60 bases give 1.1 to 1.3 fragments for each such read, longer ones fewer, and the sure calls of a real run 0.27 at most. A sample with more than
    DONOR_MARGIN times as many fragments of the donor at the place as it has such reads cannot hold that insertion: what the place shows there comes from the
    recipient and a short stretch of the donor that it resembles, and the same reads in the other samples prove no more. `strong` is {sample: {donor sequence: reads}};
    without it, or for a sample or a sequence it does not list, nothing is known and nothing is said. A sample needs `calling.confident_split` fragments for this:
    a stray one or two are what chance gives.
    """
    if not strong or not contig:
        return []
    found = Counter()
    for each in members:
        found[each["sample"]] += each.get("viruses", {}).get(contig, 0)
    out = []
    for sample, fragments in found.items():
        reads = (strong.get(sample) or {}).get(contig)
        if reads is not None and fragments >= calling.confident_split and fragments > DONOR_MARGIN * reads:
            out.append((sample, fragments, reads))
    return sorted(out, key=lambda each: (each[2] - each[1], each[0]))


def per_sample(members, calling, noise=None, absent=()):
    """One row for each sample that has loci in a transfer, with the tier that its own evidence alone would give.

    A sample in `absent` (see `donor_control`) is at most Possible: it cannot hold an insertion of a donor it does not have.
    """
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
        row["tier"] = tier_of(point, row["discordant"], {"L", "R"} <= flanks(points), calling,
                              real_pairs([locus for locus in members if locus["sample"] == row["sample"]])["pairs"])
        if row["sample"] in absent:
            row["tier"] = max(row["tier"], 3)
        if noise:
            row["log10_e"] = round(log10_joint([(row["fragments"], noise["alone"].get(row["sample"], 0))], noise["genome"], noise["reach"]), 1)
            if row["log10_e"] >= math.log10(calling.alpha):
                row["tier"] = 4
        row["score"] = round(row["score"], 1)
        found.append(row)
    return sorted(found, key=lambda row: (row["tier"], -row["fragments"], row["sample"]))


def explain(transfer, total, donor, noise=None, labels=None, calling=None, checked=None, control=()):
    """Short reasons for a transfer's tier, strongest first. `labels` says what to call each of the donor's sequences."""
    point, why = transfer["breakpoint"], []
    donor = (labels or {}).get(transfer.get("virus"), donor)
    if point:
        place = f"{transfer['chr']}:{point['recipient']:,}"
        if transfer["resolved"]:
            text = f"{plural(point['split'], 'fragment')} with a split read join {place} to {donor}:{point['donor']:,}"
            if point["fragments"] > point["split"]:
                text += f"; {point['fragments']:,} fragments in all end at that base"
            if not proven(point):
                weak, clear = reach_of(point)
                side = f"the {donor}" if point["reach"][1] == min(point["reach"]) else "the recipient"
                if weak < MIN_REACH:
                    text += f", but no read runs more than {bases(weak)} bases into {side} ({MIN_REACH} are needed for the join to count as read through)"
                else:
                    text += (f", but the two genomes share {bases(weak - clear)} bases there, so the longest read that only one genome explains runs {bases(clear)} bases into "
                             f"{side} ({MIN_CLEAR} are needed for the join to count as read through)")
            why.append(text)
        else:
            why.append(f"{plural(point['fragments'], 'fragment')} end at {place}, but no read runs on into the {donor} to say where")
    if transfer["discordant"]:
        text = f"{plural(transfer['discordant'], 'read pair')} with one mate on each genome"
        if calling and pairs_matter(transfer, calling):
            counted, stored = transfer["counted_pairs"], checked["stored"] if checked else transfer["discordant"]
            note = "" if stored >= transfer["discordant"] else " (none of their reads are stored)" if not stored else f" (the reads of {stored:,} are stored)"
            text += (f", but {'only ' + format(counted, ',') if counted else 'none'} can be shown to count{note}: a pair counts when its stored reads show a human mate "
                     f"of {MIN_MATE} or more bases at this place (a stretch of 21 bases is found in the genome by chance), and copies of one molecule count once")
        why.append(text)
    if transfer["both_flanks"]:
        why.append("both ends of the insertion were found")
    if transfer["n_samples"] > 1:
        why.append(f"seen in {transfer['n_samples']} of {total} samples")
    if control:
        sample, fragments, reads = control[0]
        said = "no read that matches" if not reads else f"{plural(reads, 'read')} that {'matches' if reads == 1 else 'match'}"
        more = f" ({plural(len(control) - 1, 'other sample')} too)" if len(control) > 1 else ""
        why.append(f"{sample} has {said} the {donor} well, yet {plural(fragments, 'fragment')} here match it{more}: a sample cannot hold an insertion of a donor "
                   "it does not have, so this place does not show one")
    if noise and not transfer.get("held"):  # the chance model assumes that fragments land at random, which a call that was held back has shown that they do not
        why.append(f"unrelated fragments would pile up like this {chance_words(transfer['log10_e'])}")
    return why


def warn(transfer, members, calling=None, control=()):
    """Cautions for a reader, as [{code, text}]."""
    flags, point = [], transfer["breakpoint"]
    if not transfer["resolved"]:
        span = transfer["stop"] - transfer["start"] + 1
        flags.append({"code": "unresolved", "text": f"The exact join is not read through, so the position is known only "
                                                    f"to within about {span:,} bases."})
    if point and point["fragments"] == 1:
        flags.append({"code": "single_fragment", "text": "The best join rests on a single fragment."})
    if resolved(point) and not proven(point):
        weak, clear = reach_of(point)
        if weak < MIN_REACH:
            text = (f"No read runs further than {bases(weak)} bases into one of the two genomes at this join (a real junction has reads that reach {MIN_REACH} or more "
                    "on both sides), however many reads there are, so the join is not counted as read through: the same few bases match here by chance, or by resemblance.")
        else:
            text = (f"The two genomes share {bases(weak - clear)} bases at this join, so the longest read that only one genome explains runs {bases(clear)} bases into one of them "
                    f"({MIN_CLEAR} or more are needed), and the join is not counted as read through: a read cannot say where one genome stops and the other starts.")
        flags.append({"code": "short_overhang", "text": text})
    if calling and pairs_matter(transfer, calling):
        flags.append({"code": "short_mates", "text": f"Too few of the read pairs here can be shown to count: a pair counts when its stored reads show a human mate of {MIN_MATE} or more "
                                                     "bases at this place (a stretch of 21 bases is found in the genome by chance, and then the mate that makes it a pair lies "
                                                     "elsewhere), and copies of one molecule count once."})
    if control:
        sample, fragments, reads = control[0]
        flags.append({"code": "donor_absent", "text": f"{plural(len(control), 'sample')} {'has' if len(control) == 1 else 'have'} more than {'twice' if DONOR_MARGIN == 2 else f'{DONOR_MARGIN} times'} "
                                                      f"as many fragments of the donor here as reads that match it well (for example {sample}: {fragments:,} fragments, {reads:,} reads). "
                                                      "A sample cannot hold an insertion of a donor it does not have, so a place that gives donor-like reads there does not show one."})
    if proven(point) and not transfer["both_flanks"]:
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
    without it every place counts as significant. It may also hold "strong": {sample: {donor sequence: reads that match it well}}, with which a place
    is checked against the samples that lack the donor (see `donor_control`). A transfer that the rule before 2026-12-25 made Confirmed or Probable
    and that the checks lowered has `held`, the tier it had, so that the reads behind it are kept for the page; `counted_pairs` says how many of its pairs
    can be shown to count when that is fewer than all. Returns the same list.
    """
    strong = (noise or {}).get("strong")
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
        control = donor_control(members, transfer.get("virus"), strong, calling)
        transfer["by_sample"] = per_sample(members, calling, noise, {each[0] for each in control})
        checked = real_pairs(members)
        if checked["pairs"] is not None and checked["pairs"] < transfer["discordant"]:
            transfer["counted_pairs"] = checked["pairs"]
        transfer["tier"] = tier_of(point, transfer["discordant"], transfer["both_flanks"], calling, checked["pairs"])
        before = tier_of(point, transfer["discordant"], {"L", "R"} <= {each["flank"] for each in transfer["joins"] if resolved(each)}, calling, floor=False)
        transfer["significant"] = True
        if noise:
            transfer["log10_e"] = round(log10_joint([(row["fragments"], noise["alone"].get(row["sample"], 0)) for row in transfer["by_sample"]],
                                                    noise["genome"], noise["reach"]), 1)
            transfer["chance"] = chance_words(transfer["log10_e"])
            transfer["significant"] = transfer["log10_e"] < math.log10(calling.alpha)
            if not transfer["significant"]:
                transfer["tier"] = before = 4
        if transfer["tier"] < 3 and not transfer["resolved"] and sum(each["unique"] for each in members) < 0.5 * transfer["fragments"]:
            transfer["tier"] = 3  # most of its reads could belong to other places and no split read says where the join is: it is only a place to look at
        if before < 3 and not transfer["resolved"] and sum(each["unique"] for each in members) < 0.5 * transfer["fragments"]:
            before = 3
        if control and transfer["tier"] < 3:
            transfer["tier"] = 3  # a sample that shows the place has too few reads of the donor to hold an insertion of it
        if before <= 2 < transfer["tier"]:
            transfer["held"] = before  # the rule as it was made it Confirmed or Probable: its reads stay for the page (results.py keep_reads)
        transfer["tier_label"] = LABELS[transfer["tier"]]
        transfer["why"] = explain(transfer, total, donor, noise, labels, calling, checked, control if transfer.get("held") else ())
        transfer["flags"] = warn(transfer, members, calling, control if transfer.get("held") else ())
    transfers.sort(key=lambda each: (each["tier"], bool(each.get("held")), -each["n_samples"], -(each["breakpoint"]["fragments"] if each["breakpoint"] else 0),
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
