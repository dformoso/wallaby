"""Packs a results document into the smaller form that the results page carries and reads, and unpacks it again (docs/results-format.md, "The packed form").

Nothing is found or ranked here. The same findings are written in columns instead of one object for each row, every repeated text once, the words of a
caution or a reason once with its numbers beside it, a gene once for all the insertions near it, and what follows from other fields is left out where
it does follow. At 40 samples there are some 17,000 insertions and 36,000 places: written out in full that is 85 MB, packed it is a fifth of that, and the
page builds the objects of a row only when the row is looked at. It is lossless except in one thing: the exons of a gene are kept as the stretches they cover
(`merge_exons`), because the gene strip draws no more than that. A whole number written with a decimal point (6.0) is written without it.

`pack` never raises: a document that is not what it should be is returned as it is, and the page reads that form too. Only the standard library is used.
"""
import json
import re
import threading
import weakref
from collections import Counter

FORMAT = 1
LABELS_V4 = {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}
LABELS = {
    1: "Tier 1 · Complete",
    2: "Tier 2 · Strong",
    3: "Tier 3 · Moderate",
    4: "Tier 4 · Low",
    5: "Tier 5 · Blocked",
}


def tier_labels_of(document):
    meta = (document or {}).get("meta") or {}
    tiers = meta.get("tiers")
    if isinstance(tiers, list) and tiers:
        mapped = {t["tier"]: t["label"] for t in tiers if isinstance(t, dict) and "tier" in t and "label" in t}
        if mapped:
            return mapped
    return LABELS if (meta.get("tier_schema") or 0) >= 5 else LABELS_V4
RANKS = ("low", "medium", "high")
NUMBER = re.compile(r"(?<![\d,])(?:[1-9]\d{0,2}(?:,\d{3})+|[1-9]\d*|0)(?!\d|,\d)")
HOLE = re.compile("[\x01\x02]")
SAMPLE_KEYS = {"sample", "locus", "reads", "fragments", "split", "discordant", "score", "confidence", "breakpoint", "tier", "log10_e"}
SAME_AS_LOCUS = ("reads", "fragments", "split", "discordant", "score", "confidence", "log10_e")
HALF = 0.5  # a field is left out of its column when it follows from other fields in at least this share of the rows; a column is sparse when it is in less

# The kind of each column: r the value as it is, b a true or false written 1 or 0, s a text (its number in the table of texts, -1 for none), ls a list of texts,
# ds a dictionary of texts to values written flat, se the two numbers of a "shared end", span the distance from the column `start` (for `stop`), near the distance
# from a place given for each row (the start of the place that a join belongs to)
TRANSFER_KINDS = {
    "id": "r", "rank": "r", "tier": "r", "tier_label": "s", "chr": "s", "start": "r", "stop": "span", "samples": "ls", "n_samples": "r", "reads": "r", "split": "r",
    "discordant": "r", "score": "r", "fragments": "r", "confidence": "s", "donor": "r", "virus": "s", "viruses": "ds", "genes": "s", "where": "s",
    "breakpoint_genes": "s", "resolved": "b", "both_flanks": "b", "orientation": "s", "significant": "b", "log10_e": "r", "chance": "s", "shared_end": "se",
    # V4 Automated 2-Axis columns (FORMAT = 1 compatible!)
    "ev_grade": "s", "ev_sub": "s", "disposition": "s", "disp_reasons": "ls", "origin_tag": "s", "proof_gap": "s", "log10_e_cohort": "r",
    "coh_sig": "b", "clipped_unverified": "b", "weak_unverified": "b", "co_donors": "ls", "clipped_mol_stats": "r",
    # Previously untyped live keys (typed for compression — mechanism_class alone saves ~40 KB!)
    "lab_tool_risk": "b", "outside_known_human_te": "b", "short_n_donor": "b", "long_homology_cap": "b", "clipped_mates": "b",
    "numt_paralog": "b", "masked_patch": "b", "ch_cancer_driver": "b", "is_vector": "b", "is_control": "b",
    "mechanism_class": "s", "compartment": "s",
    "counted_pairs_exact": "r", "counted_pairs": "r", "n_studies": "r", "held": "r", "raw_tier": "r", "te_fingerprint": "r", "human_repeat": "r",
}
LOCUS_KINDS = {
    "id": "r", "sample": "s", "chr": "s", "start": "r", "stop": "span", "reads": "r", "pairs": "r", "fragments": "r", "types": "ls", "kinds": "ds", "split": "r",
    "discordant": "r", "shared": "r", "unique": "r", "score": "r", "confidence": "s", "viruses": "ds", "donor": "r", "genes": "s", "where": "s", "nearest": "s",
    "distance": "r", "log10_e": "r", "significant": "b",
    "clipped_stats_all": "r", "max_dmatch": "r", "donor_spans": "r",
}
JOIN_KINDS = {
    "recipient": "near", "flank": "s", "orientation": "s", "donor_chrom": "s", "donor": "r", "reads": "r", "microhomology": "r", "reach": "r", "split": "r",
    "clipped": "r", "fragments": "r", "genes": "s", "where": "s",
}
HOTSPOT_KINDS = {"id": "r", "chr": "s", "start": "r", "stop": "span", "n_transfers": "r", "n_samples": "r", "samples": "ls", "transfers": "r", "genes": "s"}
JUNCTION_KINDS = {"transfer": "r", "contig": "s", "pos": "r", "flank": "s", "orientation": "s", "fragments": "r", "tier": "r"}
MODEL_KINDS = {"name": "s", "start": "r", "end": "span", "strand": "s", "ex": "r"}
# What an insertion has beyond its own fields: the keys that are written as relations to other tables
MEMBERS = ("loci", "joins", "breakpoint", "by_sample", "gene_models", "flags", "why")


class Texts:
    """Every text once, in the order it was first met."""

    def __init__(self):
        self.items, self.index = [], {}

    def __call__(self, text):
        if text is None:
            return -1
        if not isinstance(text, str):
            raise TypeError("not a text")
        at = self.index.get(text)
        if at is None:
            at = self.index[text] = len(self.items)
            self.items.append(text)
        return at


def lean(value):
    """The same numbers, a whole one written without its decimal point."""
    if isinstance(value, float):
        return int(value) if value.is_integer() and abs(value) < 2 ** 53 else value
    if isinstance(value, list):
        return [lean(each) for each in value]
    if isinstance(value, dict):
        return {key: lean(each) for key, each in value.items()}
    return value


# ---------- Words with numbers in them ----------

def numbered(text):
    """A text with each whole number in it taken out: (the text with a mark where each was, the numbers). \\x01 marks a plain number, \\x02 one with commas.
    A text that has one of the marks itself is kept as it is, after a \\x03."""
    if any(mark in text for mark in "\x01\x02\x03"):
        return "\x03" + text, []
    found = []

    def hole(match):
        found.append(int(match[0].replace(",", "")))
        return "\x02" if "," in match[0] else "\x01"
    template = NUMBER.sub(hole, text)
    if any(each >= 2 ** 53 for each in found):  # the page reads a number as a double, which holds no more than 2 ** 53 exactly: such a text is kept as it is
        return "\x03" + text, []
    return template, found


def filled(template, numbers):
    """The text again from its template and numbers."""
    if template.startswith("\x03"):
        return template[1:]
    given = iter(numbers)
    return HOLE.sub(lambda found: f"{next(given):,}" if found[0] == "\x02" else str(next(given)), template)


# ---------- Gene models ----------

def merge_exons(exons):
    """The stretches that a gene's exons cover, in order: exons of different transcripts that overlap are one. The gene strip draws no more than that."""
    merged = []
    for first, last in sorted((each[0], each[1]) for each in exons):
        if merged and first <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], last)
        else:
            merged.append([first, last])
    return merged


def deltas(stretches_):
    """[[a, b], [c, d]] as [a, b - a, c - b, d - c]: small numbers, which is what compresses."""
    out, before = [], None
    for first, last in stretches_:
        out += [first if before is None else first - before, last - first]
        before = last
    return out


def stretches(numbers):
    out, at = [], 0
    for place in range(0, len(numbers), 2):
        first = at + numbers[place]
        at = first + numbers[place + 1]
        out.append([first, at])
    return out


# ---------- Tables ----------

def encode(kind, value, texts):
    if value is None:
        return -1 if kind == "s" else None
    if kind == "s":
        return texts(value)
    if kind == "ls":
        if not isinstance(value, list):
            raise TypeError("not a list")
        return [texts(each) for each in value]
    if kind == "ds":
        if not isinstance(value, dict):
            raise TypeError("not a dictionary")
        return [part for key, each in value.items() for part in (texts(key), lean(each))]
    if kind == "b":
        if not isinstance(value, bool):
            raise TypeError("not a truth")
        return int(value)
    if kind == "se":
        if not isinstance(value, dict) or set(value) != {"donor", "places"}:
            raise TypeError("not a shared end")
        return [value["donor"], value["places"]]
    return lean(value)


def decode(kind, value, words):
    if kind == "s":
        return None if value < 0 else words[value]
    if value is None:
        return None
    if kind == "ls":
        return [words[each] for each in value]
    if kind == "ds":
        return {words[value[place]]: value[place + 1] for place in range(0, len(value), 2)}
    if kind == "b":
        return bool(value)
    if kind == "se":
        return {"donor": value[0], "places": value[1]}
    return value


def tabulate(rows, kinds, texts, start="start", bases=None):
    """Rows (dicts) as columns: {n, k: {column: kind}, c: {column: [the value of each row]}, m: {column: [the rows without it]}}; a column that most rows do not
    have is {at: [the rows that have it], v: [their values]} in `s`. A key that is not in `kinds` is kept as it is. A `span` column is the distance from `start`."""
    names = [name for name in kinds if any(name in each for each in rows)]
    names += [name for name in dict.fromkeys(key for each in rows for key in each) if name not in kinds]
    table = {"n": len(rows), "k": {name: kinds.get(name, "r") for name in names}, "c": {}}
    for name in names:
        kind = table["k"][name]
        if (kind == "span" and not all(isinstance(each.get(name), int) and isinstance(each.get(start), int) for each in rows if name in each)
                or kind == "near" and (bases is None or not all(isinstance(each.get(name), int) for each in rows if name in each))):
            kind = table["k"][name] = "r"
        has = [at for at, each in enumerate(rows) if name in each]
        plain = "r" if kind in ("span", "near") else kind

        def value(at, name=name, kind=kind, plain=plain):
            each = rows[at]
            return encode(plain, each[name] - each[start] if kind == "span" else each[name] - bases[at] if kind == "near" else each[name], texts)
        if len(has) < len(rows) * HALF:
            table.setdefault("s", {})[name] = {"at": has, "v": [value(at) for at in has]}
            continue
        table["c"][name] = [value(at) if name in rows[at] else (-1 if kind == "s" else None) for at in range(len(rows))]
        if len(has) < len(rows):
            table.setdefault("m", {})[name] = [at for at, each in enumerate(rows) if name not in each]
    return table


def untabulate(table, words, start="start", bases=None):
    """The rows of a table, as they were."""
    rows = [{} for _ in range(table["n"])]
    parts = [(name, kind, enumerate(table["c"][name]), set(table.get("m", {}).get(name, ()))) for name, kind in table["k"].items() if name in table["c"]]
    parts += [(name, table["k"][name], zip(found["at"], found["v"]), set()) for name, found in table.get("s", {}).items()]
    for name, kind, values, missing in parts:
        for at, value in values:
            if at not in missing:
                rows[at][name] = decode("r" if kind in ("span", "near") else kind, value, words)
    for name, kind in table["k"].items():
        for at, each in enumerate(rows):
            if name in each and kind == "span":
                each[name] += each[start]
            elif name in each and kind == "near":
                each[name] += bases[at]
    return rows


# ---------- What follows from the places behind an insertion ----------

def derived(name, members, at, transfer, labels=None):
    """What the field `name` of an insertion is when it only adds up its places (`members`: its loci, in its order); None when that cannot be said."""
    if name == "rank":
        return at + 1
    if name == "tier_label":
        return (labels or LABELS).get(transfer.get("tier"))
    if name == "shared_end":  # the words of the caution say the two numbers
        for flag in transfer.get("flags") or []:
            if flag.get("code") == "shared_donor_end":
                found = numbered(flag["text"])[1]
                return {"donor": found[0], "places": found[1]} if len(found) == 2 else None
        return None
    if name == "breakpoint_genes":
        point = transfer.get("breakpoint")
        return point.get("genes", "") if isinstance(point, dict) else None
    if not members:
        return None
    if name == "chr":
        return members[0].get("chr")
    if name == "start":
        return min(each["start"] for each in members)
    if name == "stop":
        return max(each["stop"] for each in members)
    if name == "samples":
        return sorted({each["sample"] for each in members})
    if name == "n_samples":
        return len({each["sample"] for each in members})
    if name in ("reads", "split", "discordant", "fragments", "score"):
        return sum(each[name] for each in members)
    if name == "confidence":
        return max((each["confidence"] for each in members), key=RANKS.index)
    if name == "donor":
        return [min(each["donor"][0] for each in members), max(each["donor"][1] for each in members)]
    if name == "genes":
        return ", ".join(dict.fromkeys(gene for each in members for gene in each.get("genes", "").split(", ") if gene))
    if name == "where":
        return members[0].get("where", "")
    return None


DERIVED = ("rank", "tier_label", "chr", "start", "stop", "samples", "n_samples", "reads", "split", "discordant", "fragments", "score", "confidence", "donor", "genes", "where", "shared_end", "breakpoint_genes")


def follow(rows, names, guess):
    """For each of `names` that follows from other fields in at least half of the rows: {x: [[row, value]] where it does not, a: [the rows that do not have it]}.
    The name is taken out of those rows."""
    out = {}
    for name in names:
        right, others, missing = 0, [], []
        for at, each in enumerate(rows):
            if name not in each:
                missing.append(at)
            elif each[name] is not None and guess(name, at, each) == each[name]:
                right += 1
            else:
                others.append([at, lean(each[name])])
        if right and len(others) + len(missing) <= len(rows) * HALF:
            out[name] = {"x": others, "a": missing}
    for name in out:
        for each in rows:
            each.pop(name, None)
    return out


def genes_table(transfers):
    """The table of genes that the engine writes (rank.gene_table), from the insertions alone."""
    table = {}
    for transfer in transfers:
        position = transfer["breakpoint"]["recipient"] if transfer["breakpoint"] else transfer["start"]
        for name in dict.fromkeys(each for each in transfer.get("genes", "").split(", ") if each):
            row = table.setdefault(name, {"gene": name, "n_transfers": 0, "n_samples": 0, "samples": set(), "transfers": [], "best_tier": transfer["tier"], "positions": [], "where": Counter()})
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


def junctions_table(transfers):
    """The table of joins on the donor that the engine writes (rank.donor_junctions), from the insertions alone."""
    return [{"transfer": transfer["id"], "contig": join.get("donor_chrom") or transfer.get("virus", ""), "pos": join["donor"], "flank": join["flank"],
             "orientation": join.get("orientation"), "fragments": join["fragments"], "tier": transfer["tier"]}
            for transfer in transfers for join in transfer.get("joins") or [] if join.get("donor") is not None and join.get("split", 0) > 0]


def numbered_read(detail, sample, start):
    """The reads of a place, each with its name as a number when it is the sample's name and a number, and its matches on the recipient counted from the place."""
    prefix = f"{sample}."
    out = []
    for each in detail:
        name = each[1]
        if not isinstance(name, str):
            raise TypeError("a read whose name is not a text")  # the page reads a number in this place as the number of a read of the sample
        rest = name[len(prefix):] if name.startswith(prefix) else ""
        out.append([each[0], int(rest) if rest.isascii() and rest.isdigit() and (rest == "0" or rest[0] != "0") and len(rest) < 16 else name,
                    [[part[0] - start, part[1] - start, *part[2:]] for part in each[2]], *each[3:]])
    return out


def named_read(detail, sample, start):
    return [[each[0], f"{sample}.{each[1]}" if isinstance(each[1], int) else each[1], [[part[0] + start, part[1] + start, *part[2:]] for part in each[2]], *each[3:]]
            for each in detail]


class Packer:
    """One document being packed."""

    def __init__(self, results):
        self.results, self.texts = results, Texts()
        self.flag_words, self.flag_index, self.why_words, self.why_index = [], {}, [], {}
        self.models, self.model_index = [], {}

    def flag(self, flag):
        if not isinstance(flag, dict) or set(flag) != {"code", "text"}:
            raise TypeError("a caution that is not a code and a text")  # what is not kept would be lost: the document is left as it is instead
        template, numbers = numbered(flag["text"])
        key = (flag["code"], template)
        if key not in self.flag_index:
            self.flag_index[key] = len(self.flag_words)
            self.flag_words.append([flag["code"], template])
        return [self.flag_index[key], *numbers]

    def why(self, line):
        template, numbers = numbered(line)
        if template not in self.why_index:
            self.why_index[template] = len(self.why_words)
            self.why_words.append(template)
        return [self.why_index[template], *numbers]

    def model(self, found):
        shaped = {key: value for key, value in found.items() if key != "exons"}
        if "exons" in found:
            shaped["ex"] = None if found["exons"] is None else deltas(merge_exons(found["exons"]))
        key = json.dumps(shaped, sort_keys=True)
        if key not in self.model_index:
            self.model_index[key] = len(self.models)
            self.models.append(shaped)
        return self.model_index[key]

    def share(self, entry, loci, place, keys):
        """A sample's share of an insertion as [its place's position among the insertion's, the level of its own evidence, which join of the place is its best (-1 none, -2 see
        the row), the row when it is more than the place says]."""
        at = keys.index(entry["locus"])
        locus = loci[place[entry["locus"]]]
        same = (set(entry) <= SAMPLE_KEYS and "tier" in entry and entry.get("sample") == locus.get("sample") and ("log10_e" in entry) == ("log10_e" in locus)
                and all((key in entry) == (key in locus) and entry.get(key) == locus.get(key) for key in SAME_AS_LOCUS))
        if same and entry.get("breakpoint") is None and "breakpoint" in entry:
            return [at, entry["tier"], -1, None]
        if same and isinstance(entry.get("breakpoint"), dict) and set(entry["breakpoint"]) == {"recipient", "donor"}:
            for index, join in enumerate(locus.get("breakpoints") or []):
                if join.get("recipient") == entry["breakpoint"]["recipient"] and join.get("donor") == entry["breakpoint"]["donor"]:
                    return [at, entry["tier"], index, None]
        return [at, 0, -2, lean(dict(entry))]

    def run(self):
        results, texts = self.results, self.texts
        transfers, loci = results.get("transfers") or [], results.get("loci") or []
        if not all(isinstance(each, dict) for each in [*transfers, *loci]):
            raise TypeError("rows are not dictionaries")
        place = {each["key"]: at for at, each in enumerate(loci)}
        if len(place) != len(loci):
            raise ValueError("two places have one key")
        for each in transfers:  # what is read as a list or a dictionary must be one, or it would come back as an empty one
            if any(name in each and not isinstance(each[name], list) for name in ("joins", "flags", "why", "by_sample", "gene_models")) or not isinstance(each.get("breakpoint"), (dict, type(None))):
                raise TypeError("a member of an insertion that is not what it should be")
        for each in loci:
            if any(name in each and not isinstance(each[name], list) for name in ("breakpoints", "detail")):
                raise TypeError("a member of a place that is not what it should be")
        packed = {key: value for key, value in results.items() if key not in ("transfers", "loci", "genes", "hotspots", "donor_junctions", "samples")}
        listed_in = {}
        for each in transfers:
            for name in each.get("samples") or []:
                listed_in.setdefault(name, []).append(each.get("id"))
        samples = list(results.get("samples") or [])
        derives = (any(isinstance(each, dict) and "insertions" in each for each in samples)
                   and all(isinstance(each, dict) and ("insertions" not in each or each["insertions"] == listed_in.get(each.get("name"), [])) for each in samples))
        donor_index = _donor_index(results)
        packed["samples"] = [shrunk(lean({key: value for key, value in each.items() if not (derives and key == "insertions")}), donor_index) for each in samples]
        had = [at for at, each in enumerate(samples) if "insertions" in each] if derives else []

        # the places, with their joins in one table and the reads of those that have them kept apart
        bare = [{key: value for key, value in each.items() if key not in ("breakpoints", "detail", "key")} for each in loci]
        locus_table = tabulate(bare, LOCUS_KINDS, texts)
        locus_table["nb"] = [-1 if "breakpoints" not in each else len(each["breakpoints"]) for each in loci]
        locus_table["keyed"] = all(each.get("key") == f"{each.get('sample')}:{each.get('id')}" for each in loci)
        if not locus_table["keyed"]:
            locus_table["keys"] = [each["key"] for each in loci]
        absent = [at for at, each in enumerate(loci) if "detail" not in each]
        if absent:
            locus_table["no_detail"] = absent
        details = [[at, numbered_read(each["detail"], each.get("sample"), each["start"])] for at, each in enumerate(loci) if each.get("detail")]
        owner, place_joins = [], []
        for at, each in enumerate(loci):
            for join in each.get("breakpoints") or []:
                owner.append(at)
                place_joins.append(dict(join))
        joins_follow = follow(place_joins, ("genes", "where"), lambda name, at, row: loci[owner[at]].get(name))
        joins_table = tabulate(place_joins, JOIN_KINDS, texts, bases=[loci[each]["start"] for each in owner])
        joins_table["follows"] = joins_follow

        # the insertions
        rows, loci_of, join_kind, best, shares, flags, whys, models, own_joins = [], [], [], [], [], [], [], [], []
        for at, each in enumerate(transfers):
            keys = each.get("loci") or []
            members = [loci[place[key]] for key in keys]
            loci_of.append([place[key] for key in keys] if "loci" in each else None)
            rows.append({key: value for key, value in each.items() if key not in MEMBERS})
            listed, point = each.get("joins"), each.get("breakpoint")
            if "joins" not in each:
                kind, listed = -3, []
            elif len(members) == 1 and listed == (members[0].get("breakpoints") or [])[:4] and (point is None or point in listed):
                kind = -1
            else:
                kind = len(listed)
            if "breakpoint" not in each:
                best.append(-3)
            elif point is None:
                best.append(-1)
            elif point in listed:
                best.append(listed.index(point))
            else:
                best.append(len(listed))  # the join follows the others in the table
            join_kind.append(kind)
            if kind != -1:
                own_joins += list(listed) + ([point] if best[-1] == len(listed) else [])
            shares.append(None if "by_sample" not in each else [self.share(entry, loci, place, keys) for entry in each["by_sample"]])
            flags.append(None if "flags" not in each else [self.flag(flag) for flag in each["flags"]])
            whys.append(None if "why" not in each else [self.why(line) for line in each["why"]])
            models.append(None if "gene_models" not in each else [self.model(found) for found in each["gene_models"]])
        members_of = [[loci[place[key]] for key in each.get("loci") or []] for each in transfers]
        tier_labels = tier_labels_of(results)
        follows = follow(rows, DERIVED, lambda name, at, row: derived(name, members_of[at], at, transfers[at], labels=tier_labels))
        table = tabulate(rows, TRANSFER_KINDS, texts)
        table["follows"] = follows
        table["rel"] = {"lo": loci_of, "jn": join_kind, "bk": best, "nb": [None if each is None else len(each) for each in shares], "fl": flags, "wy": whys, "gm": models}
        flat = [row for rows_ in shares if rows_ for row in rows_]
        by_sample = {"n": len(flat), "l": [row[0] for row in flat], "t": [row[1] for row in flat], "k": [row[2] for row in flat],
                     "x": [[at, row[3]] for at, row in enumerate(flat) if row[3] is not None]}
        box = {
            "v": FORMAT, "transfers": table, "loci": locus_table, "details": details, "place_joins": joins_table, "joins": tabulate(own_joins, JOIN_KINDS, texts),
            "by_sample": by_sample, "flags": self.flag_words, "why": self.why_words, "models": tabulate(self.models, MODEL_KINDS, texts, start="start"), "insertions": had,
        }
        box["hotspots"] = self.table("hotspots", HOTSPOT_KINDS)
        junctions = results.get("donor_junctions")
        box["donor_junctions"] = True if junctions is not None and junctions == junctions_table(transfers) else self.table("donor_junctions", JUNCTION_KINDS)
        genes = results.get("genes")
        box["genes"] = True if genes is not None and genes == genes_table(transfers) else self.table("genes", {"where": "ds", "samples": "ls"})
        box["texts"] = texts.items
        packed["pack"] = box
        return packed

    def table(self, name, kinds):
        rows = self.results.get(name)
        if rows is None:
            return None
        if not isinstance(rows, list) or not all(isinstance(each, dict) for each in rows):
            raise TypeError("a table that is not one")
        return tabulate(rows, kinds, self.texts)


def _donor_index(results):
    out = {}
    for i, c in enumerate((results.get("donor") or {}).get("contigs") or ()):
        if isinstance(c, dict) and isinstance(c.get("name"), str) and c["name"] not in out:
            clen = c.get("length")
            out[c["name"]] = (i, clen if isinstance(clen, int) and not isinstance(clen, bool) else None)
    return out


def _is_bare_empty_contig(entry):
    return (
        isinstance(entry, dict)
        and set(entry) == {"name", "length", "reads", "strong", "mean"}
        and entry["mean"] == []
        and isinstance(entry["name"], str)
        and isinstance(entry["length"], int) and not isinstance(entry["length"], bool)
        and isinstance(entry["reads"], int) and not isinstance(entry["reads"], bool)
        and isinstance(entry["strong"], int) and not isinstance(entry["strong"], bool)
    )


def shrunk(sample, donor_index=None):
    """A sample without what its other fields say again: the depth of all donors one after the other is the depth of each,
    and empty-mean donor_depth.contigs entries are stored losslessly in columnar form."""
    depth = sample.get("donor_depth")
    if not isinstance(depth, dict) or not isinstance(depth.get("contigs"), list):
        return sample
    out, new_depth = sample, depth
    if isinstance(depth.get("mean"), list):
        joined = [value for each in depth["contigs"] if isinstance(each, dict) for value in each.get("mean") or []]
        if joined == depth["mean"]:
            new_depth = {key: value for key, value in new_depth.items() if key != "mean"}
            out = {**out, "donor_depth": new_depth, "mean_of_contigs": True}
    if "empty" not in new_depth:
        contigs = new_depth["contigs"]
        if any(_is_bare_empty_contig(each) for each in contigs):
            di = donor_index or {}
            kept, kp, names, reads, strong, lengths = [], [], [], [], [], []
            prev = 0
            for pos, each in enumerate(contigs):
                if _is_bare_empty_contig(each):
                    idx = len(names)
                    nm = each["name"]
                    hit = di.get(nm)
                    if hit is not None:
                        cidx, clen = hit
                        names.append(cidx - prev)
                        prev = cidx
                        if each["length"] != clen:
                            lengths.extend((idx, each["length"]))
                    else:
                        names.append(nm)
                        lengths.extend((idx, each["length"]))
                    reads.append(each["reads"])
                    if each["strong"] != 0:
                        strong.extend((idx, each["strong"]))
                else:
                    kp.append(pos)
                    kept.append(each)
            empty = {"n": names, "r": reads}
            if strong:
                empty["s"] = strong
            if lengths:
                empty["l"] = lengths
            if kp:
                empty["p"] = kp
            new_depth = {**new_depth, "contigs": kept, "empty": empty}
            out = {**out, "donor_depth": new_depth}
    return out


def grown(sample, donor_contigs=None):
    depth = sample.get("donor_depth")
    if not isinstance(depth, dict):
        return sample
    has_empty = isinstance(depth.get("empty"), dict)
    has_mean_flag = bool(sample.get("mean_of_contigs"))
    if not has_empty and not has_mean_flag:
        return sample
    new_depth = depth
    if has_empty:
        em_box = depth["empty"]
        dc = donor_contigs or ()
        prev = 0
        em = []
        for ref, rd in zip(em_box["n"], em_box["r"]):
            if isinstance(ref, int) and not isinstance(ref, bool):
                prev += ref
                c = dc[prev]
                em.append({"name": c["name"], "length": c.get("length", 0), "reads": rd, "strong": 0, "mean": []})
            else:
                em.append({"name": ref, "length": 0, "reads": rd, "strong": 0, "mean": []})
        sv = em_box.get("s") or ()
        for i in range(0, len(sv), 2):
            em[sv[i]]["strong"] = sv[i + 1]
        lv = em_box.get("l") or ()
        for i in range(0, len(lv), 2):
            em[lv[i]]["length"] = lv[i + 1]
        kept = depth.get("contigs") or []
        kp = em_box.get("p") or ()
        if kept:
            full = []
            ki = ei = 0
            n_kp = len(kp)
            for pos in range(len(em) + len(kept)):
                if ki < n_kp and kp[ki] == pos:
                    full.append(kept[ki])
                    ki += 1
                else:
                    full.append(em[ei])
                    ei += 1
        else:
            full = em
        new_depth = {key: value for key, value in new_depth.items() if key != "empty"}
        new_depth["contigs"] = full
    if has_mean_flag:
        new_depth = {**new_depth, "mean": [value for each in new_depth["contigs"] for value in each.get("mean") or []]}
        return {**{key: value for key, value in sample.items() if key != "mean_of_contigs"}, "donor_depth": new_depth}
    return {**sample, "donor_depth": new_depth}


class _Packed(dict):
    """Weak-referenceable dict returned by pack() so reuse cache never pins documents in memory."""
    __slots__ = ("__weakref__",)


_last_lock = threading.Lock()
_last = [None, None]  # (doc_fingerprint, weakref.ref(_Packed)) — zero strong references kept


def _doc_fp(results):
    transfers = results.get("transfers")
    loci = results.get("loci")
    meta = results.get("meta") if isinstance(results.get("meta"), dict) else None
    return (
        id(results),
        id(transfers),
        len(transfers) if isinstance(transfers, list) else -1,
        id(loci),
        len(loci) if isinstance(loci, list) else -1,
        meta.get("dataset") if meta else None,
        meta.get("finished") if meta else None,
    )


def _clear_last_ref(ref):
    with _last_lock:
        if _last[1] is ref:
            _last[0] = _last[1] = None


def pack(results, reuse=False):
    """The document in its packed form, or as it is when it cannot be packed.

    A run packs one document twice at once, for results.page.json and for its page. The first call packs and keeps a weak
    reference to the packed form; the second says `reuse` and is given that form once while it is still alive and matches
    the same document (without holding strong references to either document). Without `reuse` the document is always packed anew."""
    if reuse and isinstance(results, dict):
        fp = _doc_fp(results)
        with _last_lock:
            ref = _last[1] if _last[0] == fp else None
            _last[0] = _last[1] = None
        packed = ref() if ref is not None else None
        if packed is not None:
            return packed
    try:
        if not isinstance(results, dict) or "pack" in results or not isinstance(results.get("transfers"), list) or not isinstance(results.get("loci") or [], list):
            return results
        packed = _Packed(Packer(results).run())
    except (KeyError, TypeError, ValueError, AttributeError, IndexError):
        return results
    if not reuse:
        fp = _doc_fp(results)
        with _last_lock:
            _last[0] = fp
            _last[1] = weakref.ref(packed, _clear_last_ref)
    return packed


def unpack(packed):
    """The document that `pack` was given (the exons of a gene as the stretches they cover), or the document itself when it was not packed."""
    if not isinstance(packed, dict) or "pack" not in packed:
        return packed
    box, words = packed["pack"], packed["pack"]["texts"]
    if box.get("v") != FORMAT:
        raise ValueError(f"these results are packed in form {box.get('v')}, and this code reads form {FORMAT}")
    results = {key: value for key, value in packed.items() if key != "pack"}
    donor_contigs = (packed.get("donor") or {}).get("contigs") or ()
    results["samples"] = [grown(each, donor_contigs) for each in packed.get("samples") or []]
    # the places
    table = box["loci"]
    loci = untabulate(table, words)
    owners = [number for number, count in enumerate(table["nb"]) for _ in range(max(count, 0))]
    joins_of = untabulate(box["place_joins"], words, bases=[loci[each]["start"] for each in owners])
    at = 0
    for locus, count in zip(loci, table["nb"]):
        if count >= 0:
            locus["breakpoints"] = joins_of[at:at + count]
            at += count
    for name, found in box["place_joins"].get("follows", {}).items():
        others, missing = dict(found["x"]), set(found["a"])
        for number, join in enumerate(joins_of):
            if number in others:
                join[name] = others[number]
            elif number not in missing:
                join[name] = loci[owners[number]][name]
    without = set(table.get("no_detail", ()))
    for number, locus in enumerate(loci):
        locus["key"] = f"{locus.get('sample')}:{locus.get('id')}" if table.get("keyed") else table["keys"][number]
        if number not in without:
            locus["detail"] = []
    for number, detail in box["details"]:
        loci[number]["detail"] = named_read(detail, loci[number].get("sample"), loci[number]["start"])
    # the insertions
    table = box["transfers"]
    rows = untabulate(table, words)
    own_joins = untabulate(box["joins"], words)
    models = untabulate(box["models"], words)
    for found in models:
        if "ex" in found:
            found["exons"] = None if found["ex"] is None else stretches(found["ex"])
            del found["ex"]
    by = box["by_sample"]
    exact = dict(by["x"])
    joined, shared = 0, 0
    follows = {name: ({at: value for at, value in found["x"]}, set(found["a"])) for name, found in table.get("follows", {}).items()}
    tier_labels = tier_labels_of(packed)
    rel = table["rel"]
    for at, each in enumerate(rows):
        indexes = rel["lo"][at]
        members = [loci[number] for number in indexes] if indexes is not None else []
        if indexes is not None:
            each["loci"] = [loci[number]["key"] for number in indexes]
        kind, point = rel["jn"][at], rel["bk"][at]
        listed = None
        if kind == -1:
            listed = (members[0].get("breakpoints") or [])[:4]
        elif kind >= 0:
            listed = own_joins[joined:joined + kind]
            joined += kind
        if listed is not None:
            each["joins"] = listed
        if point == -1:
            each["breakpoint"] = None
        elif point >= 0:
            if listed is not None and point < len(listed):
                each["breakpoint"] = listed[point]
            else:
                each["breakpoint"] = own_joins[joined]
                joined += 1
        count = rel["nb"][at]
        if count is not None:
            rows_ = []
            for number in range(shared, shared + count):
                locus = members[by["l"][number]]
                if number in exact:
                    rows_.append(exact[number])
                    continue
                row = {"sample": locus["sample"], "locus": locus["key"], **{key: locus[key] for key in SAME_AS_LOCUS if key in locus}, "tier": by["t"][number]}
                join = by["k"][number]
                row["breakpoint"] = None if join < 0 else {"recipient": locus["breakpoints"][join]["recipient"], "donor": locus["breakpoints"][join].get("donor")}
                rows_.append(row)
            each["by_sample"] = rows_
            shared += count
        for name, source, make in (("flags", "fl", lambda part: {"code": box["flags"][part[0]][0], "text": filled(box["flags"][part[0]][1], part[1:])}),
                                   ("why", "wy", lambda part: filled(box["why"][part[0]], part[1:])),
                                   ("gene_models", "gm", lambda number: dict(models[number]))):
            value = rel[source][at]
            if value is not None:
                each[name] = [make(part) for part in value]
        for name, (others, missing) in follows.items():
            if at in others:
                each[name] = others[at]
            elif at not in missing:
                each[name] = derived(name, members, at, each, labels=tier_labels)
    results["transfers"], results["loci"] = rows, loci
    if box.get("insertions"):
        listed_in = {}
        for each in rows:
            for name in each.get("samples") or []:
                listed_in.setdefault(name, []).append(each.get("id"))
        for at in box["insertions"]:
            results["samples"][at]["insertions"] = listed_in.get(results["samples"][at].get("name"), [])
    if box.get("hotspots") is not None:
        results["hotspots"] = untabulate(box["hotspots"], words)
    if box.get("donor_junctions") is True:
        results["donor_junctions"] = junctions_table(rows)
    elif box.get("donor_junctions") is not None:
        results["donor_junctions"] = untabulate(box["donor_junctions"], words)
    if box.get("genes") is True:
        results["genes"] = genes_table(rows)
    elif box.get("genes") is not None:
        results["genes"] = untabulate(box["genes"], words)
    return results
