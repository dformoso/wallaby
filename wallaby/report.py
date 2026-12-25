"""Turns a results document (results.json, version 3; version 2 still reads) into one web page that opens without a server.

The page holds the whole document, packed (pack.py) and compressed, and draws it in the browser: the table of putative insertions, the reads behind each of them, the
samples and their quality, the donors, and the run. Served over http, the page also follows a run in progress by reading status.json and results.page.json from its own
folder (the packed form that a run writes beside results.json; the whole results.json when there is none). The answer (how many putative insertions, how sure they are,
and the first of them) is also written into the page as plain HTML, so that it shows before the script has run and for a reader without one. Every number in it that
counts insertions carries what it counts, as the page's own addresses say it (data-plain="tier=1"), so that a test, and the page itself, can hold it against the results.

The script is kept as several files in site/js, read in the order of their names, then site/app.js; they are joined into the one
script of the page. A run reads the files of site/ each time it writes the page, so site/index.html may only use the slots that write_page fills.
"""
import base64
from collections import Counter
import gzip
import html
import json
import math
import re
from pathlib import Path
from urllib.parse import quote

from .pack import pack, unpack

SITE = Path(__file__).parent / "site"
SLOT = re.compile(r"\{\{(\w+)\}\}")
SHOWN = 10  # insertions listed in the plain-HTML answer
LEVELS = {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}

# The library calls some viruses by the name of their file; the page writes them as people do. The same list is in site/js/10-model.js.
VIRUS_NAMES = {"hpv16": "HPV16", "hpv18": "HPV18", "hbv": "HBV", "htlv1": "HTLV-1", "ebv": "EBV", "kshv": "KSHV", "hhv6a": "HHV-6A", "hhv6b": "HHV-6B", "mcpyv": "MCPyV", "sv40": "SV40", "aav2": "AAV2", "hadv5": "HAdV-5"}


def scripts():
    """The script files in the order they are joined: site/js/*.js by name, then site/app.js."""
    return [*sorted((SITE / "js").glob("*.js")), SITE / "app.js"]


SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def plural(count, word):
    return f"{count:,} {word}{'' if count == 1 else 's'}"


def tidy(text):
    """The engine writes a power of ten as 10^24; the page writes it as 10²⁴."""
    return re.sub(r"10\^(\d+)", lambda found: "10" + found[1].translate(SUPERSCRIPT), text or "")


def level(transfer):
    """The evidence level of an insertion, 1 to 4, as the page has it: what chance explains is weak, whatever else is said of it. 0 without tiers."""
    tier = transfer.get("tier")
    return 0 if tier not in LEVELS else 4 if transfer.get("significant") is False else tier


def main_levels(transfers):
    """The levels that the first table opens with: confirmed and probable, or the possible ones when there is nothing better. None: the document has no levels."""
    have = {level(each) for each in transfers}
    if transfers and have == {0}:
        return None
    return (3,) if 3 in have and not have & {1, 2} else (1, 2)


def prelude(results):
    """The answer as plain HTML, for the moment before the script draws the page, or without it."""
    try:
        return answer(results)
    except (TypeError, ValueError, AttributeError, KeyError):  # a document that is not what it should be still gets its page
        return "<h1>Putative insertions</h1>"


def answer(results):
    transfers = sorted((each for each in results.get("transfers") or [] if isinstance(each, dict)), key=lambda each: each.get("rank") or 0)
    samples, main = results.get("samples") or [], main_levels(transfers)
    shown = [each for each in transfers if main is None or level(each) in main]
    if not shown:
        title = "No confirmed, probable or possible insertion" if transfers else "No putative insertion found"
        return f"<h1>{title}</h1>" + (levels_line(transfers) if transfers else "")
    where = {name for each in shown for name in each.get("samples") or []}
    kind = "possible" if main == (3,) else "putative"
    title = f"<h1><b data-plain=\"\">{len(shown):,}</b> {kind} insertion{'' if len(shown) == 1 else 's'} in {'1 sample' if len(samples) == 1 else f'{len(where):,} of {plural(len(samples), "sample")}'}</h1>"
    return title + (levels_line(transfers) if main else "") + held_line(transfers, shown) + donors_line(results, shown) + table(results, shown)


def held_line(transfers, shown):
    """How many calls the engine's checks held back (its earlier rule made them confirmed or probable, and a check lowered them to possible), when the table does not list them.

    The number carries what it counts, as an address of the page says it (caution=held, at every level), so that the page itself can hold it against its lists."""
    held, listed = [each for each in transfers if each.get("held") in (1, 2)], {id(each) for each in shown}
    if not held or any(id(each) in listed for each in held):
        return ""
    many = len(held) != 1
    return (f"<p><b data-plain=\"{html.escape('caution=held&tier=all')}\">{len(held):,}</b> more {'were' if many else 'was'} held back by the checks: the engine's earlier rule called "
            f"{'them' if many else 'it'} confirmed or probable, and its checks lowered {'them' if many else 'it'} to possible. The page itself, with its script, lists {'them' if many else 'it'}.</p>")


def levels_line(transfers):
    """How many insertions there are at each evidence level."""
    counts = {tier: sum(level(each) == tier for each in transfers) for tier in LEVELS}
    return "<ul class=\"levels\">" + "".join(f"<li><b data-plain=\"tier={tier}\">{count:,}</b> {LEVELS[tier].lower()}</li>" for tier, count in counts.items()) + "</ul>"


def donor_labels(results):
    """What to call each donor sequence, when there is more than one."""
    contigs = [each for each in (results.get("donor") or {}).get("contigs") or [] if isinstance(each, dict)]
    return {each.get("name"): str(each.get("label") or each.get("name")) for each in contigs} if len(contigs) > 1 else {}


def donors_line(results, shown):
    """How many of the insertions shown are of each donor, most first."""
    labels, counts = donor_labels(results), {}
    for each in shown:
        counts[each.get("virus")] = counts.get(each.get("virus"), 0) + 1
    if not labels or not all(name in labels for name in counts):
        return ""
    label_counts = Counter(labels.values())
    repeated = {label for label, n in label_counts.items() if n > 1}  # an address then says the name of the sequence
    items = [f"<li><b data-plain=\"{html.escape('donor=' + quote(name if labels[name] in repeated else labels[name], safe=''))}\">{count:,}</b> {html.escape(VIRUS_NAMES.get(labels[name], labels[name]))}</li>"
             for name, count in sorted(counts.items(), key=lambda each: -each[1])]
    return "<ul class=\"levels\">" + "".join(items) + "</ul>"


def table(results, shown):
    """The first insertions, with the columns of the page's own table."""
    labels, loci = donor_labels(results), {each.get("key"): each for each in results.get("loci") or [] if isinstance(each, dict)}
    rows = []
    for each in shown[:SHOWN]:
        names, samples = [name for name in (each.get("genes") or "").split(", ") if name], each.get("samples") or []
        pairs = sum((loci.get(key) or {}).get("pairs") or 0 for key in each.get("loci") or []) or each.get("reads") or 0
        cells = [f"{samples[0]}{f' and {len(samples) - 1:,} more' if len(samples) > 1 else ''}" if samples else "", str(each.get("id", "")), each.get("chr", ""), f"{int(each.get('start') or 0):,}", f"{int(each.get('stop') or 0):,}",
                 f"{pairs:,}", names[0] + (f" and {len(names) - 1} more" if len(names) > 1 else "") if names else "", *([VIRUS_NAMES.get(labels.get(each.get("virus")), labels.get(each.get("virus"), ""))] if labels else []), LEVELS.get(level(each), "")]
        rows.append("<tr>" + "".join(f"<td>{html.escape(str(cell))}</td>" for cell in cells) + "</tr>")
    heads = ["Sample", "Locus ID", "Chromosome", "Start", "End", "Read pairs that cross", "Gene", *(["Donor"] if labels else []), "Evidence"]
    more = (f"<p>The first {SHOWN} of <b data-plain=\"\">{len(shown):,}</b>, in the engine's order.</p>" if len(shown) > SHOWN else "<p>In the engine's order.</p>") + "<p>The page itself, with its script, opens in the order of its checks.</p>"
    return "<div class=\"tablewrap\"><table><thead><tr>" + "".join(f"<th scope=\"col\">{head}</th>" for head in heads) + f"</tr></thead><tbody>{''.join(rows)}</tbody></table></div>{more}"


def finite(value):
    """The document with every number that JSON cannot hold (NaN, infinity) made null."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {key: finite(each) for key, each in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite(each) for each in value]
    return value


def encode(results):
    try:
        return json.dumps(results, separators=(",", ":"), allow_nan=False)
    except ValueError:  # JSON has no NaN: a page that holds one cannot read its own data
        return json.dumps(finite(results), separators=(",", ":"), allow_nan=False)


def write_page(results, path):
    """Writes the page for a results document, as one file that opens without a server."""
    results = unpack(results)  # a document that is already packed is first read as the whole one: the answer written into the page is made from that
    script = "\n".join(file.read_text(encoding="utf-8") for file in scripts() if file.exists())
    # The page carries the packed form (pack.py): the same findings, much smaller. A site that is kept as it was (WALLABY_SITE) may be one from before it could read that form:
    # it gets the whole document, as it always had.
    meta, text = results.get("meta") or {}, encode(pack(results, reuse=True) if "function inflate(" in script else results).encode()
    packed = gzip.compress(text, compresslevel=9 if len(text) < 3e7 else 6, mtime=0)  # the last percent is not worth many seconds of a large run
    parts = {
        "title": html.escape(str(meta.get("title") or "Gene transfers")), "headline": html.escape(str(meta.get("headline") or "")),
        "summary": html.escape(tidy(str(meta.get("summary") or ""))), "prelude": prelude(results),
        "style": (SITE / "style.css").read_text(encoding="utf-8"), "script": script.replace("</script", "<\\/script"),
        "data": base64.b64encode(packed).decode(),
    }
    page = (SITE / "index.html").read_text(encoding="utf-8")
    # One pass, so that text put into the page is never searched for more slots
    Path(path).write_text(SLOT.sub(lambda slot: parts[slot[1]], page), encoding="utf-8", newline="\n")
    return path
