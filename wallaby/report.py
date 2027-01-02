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
PAGE_CODE_LIMIT = 720_000  # hard cap on single-file HTML bundle size without embedded data
SLOT = re.compile(r"\{\{(\w+)\}\}")
SHOWN = 10  # insertions listed in the plain-HTML answer
LEVELS = {1: "Tier 1 · Complete", 2: "Tier 2 · Strong", 3: "Tier 3 · Moderate", 4: "Tier 4 · Low", 5: "Tier 5 · Blocked"}
LEGACY_LEVELS = {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}
_REGEX_PREFIX_WORDS = frozenset({"return", "throw", "case", "delete", "void", "typeof", "yield", "await", "in", "instanceof", "new", "of", "do", "else", "export", "default", "extends"})
_COND_WORDS = frozenset({"if", "while", "for", "with"})
_REGEX_AFTER_PUNCT = frozenset("([{,;:=!?~&|^+-*%<>}")
_JS_COMPACT_PUNCT = frozenset(",=:&|?(<>+-*/%!~^{}") | frozenset(";[])")
_JS_OP_GUARD = frozenset("+-*/%<>&|^!?=.")
_JS_TWO_CHAR_OPS = frozenset({
    "++", "--", "**", "//", "/*", "*/", "&&", "||", "??", "?.", "..",
    "==", "!=", "<=", ">=", "=>", "<<", ">>", "+=", "-=", "*=", "/=", "%=", "&=", "|=", "^=", "<!",
})


def _js_pair_needs_space(prev, after):
    return (prev + after) in _JS_TWO_CHAR_OPS or (after == "=" and prev in _JS_OP_GUARD)


def _line_blank_before(out):
    for chunk in reversed(out):
        for ch in reversed(chunk):
            if ch == "\n":
                return True
            if ch not in " \t\r":
                return False
    return True


def _trim_blank_tail(out):
    while out:
        tail = out[-1].rstrip(" \t\r")
        if tail:
            out[-1] = tail
            return
        out.pop()


def _last_char(out):
    for chunk in reversed(out):
        if chunk:
            return chunk[-1]
    return ""


def strip_css_comments(text):
    """Removes CSS /* ... */ comments while preserving quoted strings and token boundaries."""
    out, i, n = [], 0, len(text)
    while i < n:
        ch = text[i]
        if ch in ("'", '"'):
            quote, start = ch, i
            i += 1
            while i < n:
                if text[i] == "\\":
                    i += 2
                    continue
                if text[i] == quote:
                    i += 1
                    break
                i += 1
            out.append(text[start:i])
        elif ch == "/" and i + 1 < n and text[i + 1] == "*":
            end = text.find("*/", i + 2)
            end = n if end == -1 else end + 2
            if _line_blank_before(out):
                pos = end
                while pos < n and text[pos] in " \t\r":
                    pos += 1
                if pos == n or text[pos] == "\n":
                    _trim_blank_tail(out)
                    i = pos + (1 if pos < n else 0)
                    continue
            prev, nxt = _last_char(out), (text[end] if end < n else "")
            if prev and nxt and not prev.isspace() and not nxt.isspace() and prev not in "{};:,(" and nxt not in "{};:,)":
                out.append(" ")
            i = end
        else:
            out.append(ch)
            i += 1
    css = "".join(out)
    # Collapse redundant whitespace and leading zero decimals (0.x -> .x) outside quoted strings.
    comp, j, m = [], 0, len(css)
    plain = []

    def flush_plain():
        if plain:
            comp.append(re.sub(r"(?<![\d.])0\.(\d)", r".\1", "".join(plain)))
            plain.clear()

    while j < m:
        ch = css[j]
        if ch in ("'", '"'):
            flush_plain()
            quote, start = ch, j
            j += 1
            while j < m:
                if css[j] == "\\":
                    j += 2
                    continue
                if css[j] == quote:
                    j += 1
                    break
                j += 1
            comp.append(css[start:j])
        elif ch in " \t\r\n":
            k = j
            while k < m and css[k] in " \t\r\n":
                k += 1
            prev = plain[-1][-1] if plain and plain[-1] else (comp[-1][-1] if comp and comp[-1] else "")
            nxt = css[k] if k < m else ""
            if prev not in "{};,>:" and nxt not in "{};,>" and prev and nxt:
                plain.append(" ")
            j = k
        elif ch == "}":
            while plain and plain[-1] == ";":
                plain.pop()
            plain.append(ch)
            j += 1
        else:
            plain.append(ch)
            j += 1
    flush_plain()
    return "".join(comp)


def strip_js_comments(text):
    """Removes JS // and /* ... */ comments outside backtick template literals, strings, and regex literals."""
    out, i, n = [], 0, len(text)
    state, brace_stack, paren_cond = "code", [], []
    line_start, indent = True, ""
    regex_allowed, after_dot, prev_word = True, False, ""

    def flush():
        nonlocal line_start, indent
        indent = ""
        line_start = False

    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if state == "code":
            if ch == "\n":
                indent = ""
                if not line_start:
                    last = _last_char(out)
                    if last not in ";,{[(":
                        k = i + 1
                        while k < n and text[k] in " \t\r":
                            k += 1
                        collapse_brace = last == "}" and (
                            (k < n and text[k] == "}")
                            or (text.startswith("else", k) and (k + 4 >= n or not (text[k + 4].isalnum() or text[k + 4] in "_$")))
                        )
                        if not collapse_brace:
                            out.append("\n")
                line_start = True
                i += 1
            elif ch in " \t\r":
                if line_start:
                    indent += ch
                    i += 1
                else:
                    j = i + 1
                    while j < n and text[j] in " \t\r":
                        j += 1
                    prev = _last_char(out)
                    after = text[j] if j < n else ""
                    if after in ("", "\n"):
                        pass
                    elif (prev in _JS_COMPACT_PUNCT or after in _JS_COMPACT_PUNCT) and not _js_pair_needs_space(prev, after):
                        pass
                    else:
                        out.append(" ")
                    i = j
            elif ch == "/" and nxt == "/":
                end = text.find("\n", i + 2)
                if end == -1:
                    end = n
                if line_start and not brace_stack:
                    indent = ""
                    i = end + (1 if end < n else 0)
                else:
                    _trim_blank_tail(out)
                    i = end
            elif ch == "/" and nxt == "*":
                end = text.find("*/", i + 2)
                end = n if end == -1 else end + 2
                prev = _last_char(out)
                after = text[end] if end < n else ""
                if not line_start and prev and after and ((prev.isalnum() or prev in "_$") and (after.isalnum() or after in "_$") or _js_pair_needs_space(prev, after)):
                    out.append(" ")
                i = end
            elif ch == "'":
                flush()
                state = "squote"
                out.append(ch)
                after_dot, prev_word = False, ""
                i += 1
            elif ch == '"':
                flush()
                state = "dquote"
                out.append(ch)
                after_dot, prev_word = False, ""
                i += 1
            elif ch == "`":
                flush()
                state = "template"
                out.append(ch)
                after_dot, prev_word = False, ""
                i += 1
            elif ch == "/":
                flush()
                if regex_allowed:
                    j, in_class, closed = i + 1, False, False
                    while j < n:
                        rc = text[j]
                        if rc == "\n":
                            break
                        if rc == "\\":
                            j += 2
                            continue
                        if rc == "[":
                            in_class = True
                        elif rc == "]":
                            in_class = False
                        elif rc == "/" and not in_class:
                            j += 1
                            while j < n and text[j].isalpha():
                                j += 1
                            closed = True
                            break
                        j += 1
                    if closed:
                        out.append(text[i:j])
                        i = j
                        regex_allowed, after_dot, prev_word = False, False, ""
                        continue
                out.append(ch)
                regex_allowed, after_dot, prev_word = True, False, ""
                i += 1
            elif ch.isalpha() or ch in "_$":
                flush()
                j = i + 1
                while j < n and (text[j].isalnum() or text[j] in "_$"):
                    j += 1
                word = text[i:j]
                out.append(word)
                if not after_dot and word in _REGEX_PREFIX_WORDS:
                    regex_allowed, prev_word = True, word
                else:
                    regex_allowed, prev_word = False, ("" if after_dot else word)
                after_dot = False
                i = j
            elif ch.isdigit() or (ch == "." and nxt.isdigit()):
                flush()
                j = i + 1
                while j < n and (text[j].isalnum() or text[j] in "._"):
                    j += 1
                out.append(text[i:j])
                regex_allowed, after_dot, prev_word = False, False, ""
                i = j
            elif ch == ".":
                flush()
                out.append(ch)
                regex_allowed, after_dot, prev_word = False, True, ""
                i += 1
            elif ch == "(" :
                flush()
                out.append(ch)
                paren_cond.append(prev_word in _COND_WORDS)
                regex_allowed, after_dot, prev_word = True, False, ""
                i += 1
            elif ch == ")":
                flush()
                out.append(ch)
                regex_allowed = paren_cond.pop() if paren_cond else False
                after_dot, prev_word = False, ""
                i += 1
            elif ch == "{" and brace_stack:
                flush()
                out.append(ch)
                brace_stack[-1] += 1
                regex_allowed, after_dot, prev_word = True, False, ""
                i += 1
            elif ch == "}" and brace_stack:
                flush()
                out.append(ch)
                if brace_stack[-1] == 0:
                    brace_stack.pop()
                    state = "template"
                else:
                    brace_stack[-1] -= 1
                    regex_allowed = True
                after_dot, prev_word = False, ""
                i += 1
            elif ch in ("+", "-") and nxt == ch:
                flush()
                out.append(text[i:i + 2])
                after_dot, prev_word = False, ""
                i += 2
            else:
                flush()
                out.append(ch)
                regex_allowed = ch in _REGEX_AFTER_PUNCT
                after_dot, prev_word = False, ""
                i += 1
        elif state == "squote":
            if ch == "\\":
                out.append(text[i:i + 2])
                i += 2
            else:
                out.append(ch)
                if ch == "'":
                    state, regex_allowed = "code", False
                i += 1
        elif state == "dquote":
            if ch == "\\":
                out.append(text[i:i + 2])
                i += 2
            else:
                out.append(ch)
                if ch == '"':
                    state, regex_allowed = "code", False
                i += 1
        elif state == "template":
            if ch == "\\":
                out.append(text[i:i + 2])
                i += 2
            elif ch == "`":
                out.append(ch)
                state, regex_allowed = "code", False
                i += 1
            elif ch == "$" and nxt == "{":
                out.append("${")
                brace_stack.append(0)
                state, regex_allowed, line_start, indent = "code", True, False, ""
                i += 2
            else:
                out.append(ch)
                i += 1
    if indent:
        out.append(indent)
    return "".join(out)

# The library calls some viruses by the name of their file; the page writes them as people do. The same list is in site/js/10-model.js.
VIRUS_NAMES = {"hpv16": "HPV16", "hpv18": "HPV18", "hbv": "HBV", "htlv1": "HTLV-1", "ebv": "EBV", "kshv": "KSHV", "hhv6a": "HHV-6A", "hhv6b": "HHV-6B", "mcpyv": "MCPyV", "sv40": "SV40", "aav2": "AAV2", "hadv5": "HAdV-5", "hpv31": "HPV31", "hpv33": "HPV33", "hpv45": "HPV45", "hpv52": "HPV52", "hpv58": "HPV58", "bkpyv": "BKPyV", "jcpyv": "JCPyV", "b19v": "B19V", "phage_lambda": "Phage λ", "phage_mu": "Phage Mu", "phage_p1": "Phage P1", "crassphage": "crAssphage"}


def scripts():
    """The script files in the order they are joined: site/js/*.js by name, then site/app.js."""
    return [*sorted((SITE / "js").glob("*.js")), SITE / "app.js"]


SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def plural(count, word):
    return f"{count:,} {word}{'' if count == 1 else 's'}"


def tidy(text):
    """The engine writes a power of ten as 10^24; the page writes it as 10²⁴."""
    return re.sub(r"10\^(\d+)", lambda found: "10" + found[1].translate(SUPERSCRIPT), text or "")


def _is_v4_schema(results):
    meta = results.get("meta") or {}
    return (meta.get("tier_schema") or 0) >= 6 or any(isinstance(t, dict) and t.get("disposition") for t in (results.get("transfers") or []))


def _is_five_tier(results):
    meta = results.get("meta") or {}
    if meta.get("tier_schema") == 5:
        return True
    tiers = meta.get("tiers") or []
    if len(tiers) >= 5 or any((t.get("tier") == 5) for t in tiers if isinstance(t, dict)):
        return True
    return any(isinstance(t, dict) and t.get("tier") == 5 for t in (results.get("transfers") or []))


def _levels_map(results):
    return LEVELS if _is_five_tier(results) else LEGACY_LEVELS


def level(transfer):
    """The evidence level of an insertion, 1 to 5 (or 1 to 4 for legacy docs). Tier 5 (Blocked) stays 5 even when not significant; 0 without tiers."""
    tier = transfer.get("tier")
    if tier not in LEVELS:
        return 0
    if tier == 5:
        return 5
    return 4 if transfer.get("significant") is False else tier


def main_levels(transfers, five_tier=None):
    """The levels that the first table opens with: Tier 1–2, fallback Tier 3, then (for 5-tier) Tier 4; NEVER auto-opens Tier 5. None: no levels."""
    have = {level(each) for each in transfers}
    if transfers and have == {0}:
        return None
    if have & {1, 2}:
        return (1, 2)
    if 3 in have:
        return (3,)
    if five_tier is None:
        five_tier = 5 in have
    if five_tier and 4 in have:
        return (4,)
    return (1, 2)


def prelude(results):
    """The answer as plain HTML, for the moment before the script draws the page, or without it."""
    try:
        return answer(results)
    except (TypeError, ValueError, AttributeError, KeyError):  # a document that is not what it should be still gets its page
        return "<h1>Putative insertions</h1>"


def answer(results):
    transfers = sorted((each for each in results.get("transfers") or [] if isinstance(each, dict)), key=lambda each: each.get("rank") or 0)
    v4 = _is_v4_schema(results)
    five = _is_five_tier(results)
    lmap = _levels_map(results)
    samples = results.get("samples") or []
    if v4:
        pass_trs = [each for each in transfers if each.get("disposition") == "pass"]
        shown = pass_trs if pass_trs else [each for each in transfers if each.get("disposition") == "sub_threshold"]
        if not shown:
            title = "No putative insertion found" if not transfers else "No passing biological insertion found"
            return f"<h1>{title}</h1>" + (disps_line(transfers) if transfers else "")
        where = {name for each in shown for name in each.get("samples") or []}
        kind = "passing" if pass_trs else "sub-threshold"
        done = [each for each in samples if isinstance(each, dict) and each.get("stage") == "done"]
        partial = 0 < len(done) < len(samples)
        denom, word = (len(done), "processed sample") if partial else (len(samples), "sample")
        in_who = f"1 {word}" if denom == 1 else f"{len(where):,} of {plural(denom, word)}" if denom else plural(len(where), "sample")
        title = f"<h1><b data-plain=\"\">{len(shown):,}</b> {kind} insertion{'' if len(shown) == 1 else 's'} in {in_who}</h1>"
        return title + disps_line(transfers) + donors_line(results, shown, v4_default=bool(pass_trs)) + table(results, shown, lmap)
    main = main_levels(transfers, five_tier=five)
    shown = [each for each in transfers if main is None or level(each) in main]
    if not shown:
        if not transfers:
            title = "No putative insertion found"
        elif five:
            title = "No clean biological insertion found"
        else:
            title = "No confirmed, probable or possible insertion"
        return f"<h1>{title}</h1>" + (levels_line(transfers, lmap) if transfers else "")
    where = {name for each in shown for name in each.get("samples") or []}
    if main == (3,):
        kind = "moderate" if five else "possible"
    elif main == (4,):
        kind = "low-support"
    else:
        kind = "putative"
    done = [each for each in samples if isinstance(each, dict) and each.get("stage") == "done"]
    partial = 0 < len(done) < len(samples)
    denom, word = (len(done), "processed sample") if partial else (len(samples), "sample")
    in_who = f"1 {word}" if denom == 1 else f"{len(where):,} of {plural(denom, word)}" if denom else plural(len(where), "sample")
    title = f"<h1><b data-plain=\"\">{len(shown):,}</b> {kind} insertion{'' if len(shown) == 1 else 's'} in {in_who}</h1>"
    return title + (levels_line(transfers, lmap) if main else "") + donors_line(results, shown) + table(results, shown, lmap)


def disps_line(transfers):
    """Single canonical V4 verdict summary (`data-plain="disp=..."`, no duplicated tier= nodes)."""
    items = (("pass", "pass"), ("sub_threshold", "sub-threshold"), ("ambiguous", "ambiguous"), ("compartment", "compartment"), ("control", "decoy / vector"), ("artifact", "artifact"))
    return "<ul class=\"levels\">" + "".join(
        f"<li><b data-plain=\"disp={key}\">{sum(t.get('disposition') == key for t in transfers):,}</b> {lbl}</li>"
        for key, lbl in items
    ) + "</ul>"


def levels_line(transfers, lmap=None):
    """How many insertions there are at each evidence level."""
    lmap = lmap or (LEVELS if any(level(each) == 5 for each in transfers) else LEGACY_LEVELS)
    counts = {tier: sum(level(each) == tier for each in transfers) for tier in lmap}
    return "<ul class=\"levels\">" + "".join(f"<li><b data-plain=\"tier={tier}\">{count:,}</b> {lmap[tier].lower()}</li>" for tier, count in counts.items()) + "</ul>"


def donor_labels(results):
    """What to call each donor sequence, when there is more than one."""
    out = {}
    for src in ((results.get("donor") or {}).get("contigs"), results.get("library"), (results.get("screen") or {}).get("donors")):
        for each in src or []:
            if isinstance(each, dict) and each.get("name") and each["name"] not in out:
                out[each["name"]] = str(each.get("label") or each["name"])
    return out if len(out) > 1 else {}


def donors_line(results, shown, v4_default=False):
    """How many of the insertions shown are of each donor, most first."""
    labels, counts = donor_labels(results), {}
    for each in shown:
        counts[each.get("virus")] = counts.get(each.get("virus"), 0) + 1
    if not labels or not counts:
        return ""
    label_counts = Counter(labels.values())
    repeated = {label for label, n in label_counts.items() if n > 1}  # an address then says the name of the sequence
    items = []
    sorted_counts = sorted(counts.items(), key=lambda each: -each[1])
    pfx = "disp=pass&" if v4_default else ""
    for name, count in sorted_counts[:10]:
        lbl = labels.get(name, str(name or "unknown"))
        if name is None:
            items.append(f"<li><b>{count:,}</b> {html.escape(VIRUS_NAMES.get(lbl, lbl))}</li>")
        else:
            key = name if name not in labels or labels[name] in repeated else lbl
            items.append(f"<li><b data-plain=\"{html.escape(pfx + 'donor=' + quote(str(key), safe=''))}\">{count:,}</b> {html.escape(VIRUS_NAMES.get(lbl, lbl))}</li>")
    if len(sorted_counts) > 10:
        items.append(f"<li>+{len(sorted_counts) - 10:,} more donors</li>")
    return "<ul class=\"levels\">" + "".join(items) + "</ul>"


def table(results, shown, lmap=None):
    """The first insertions, with the columns of the page's own table."""
    lmap = lmap or _levels_map(results)
    labels, loci = donor_labels(results), {each.get("key"): each for each in results.get("loci") or [] if isinstance(each, dict)}
    rows = []
    for each in shown[:SHOWN]:
        names, samples = [name for name in (each.get("genes") or "").split(", ") if name], each.get("samples") or []
        pairs = sum((loci.get(key) or {}).get("pairs") or 0 for key in each.get("loci") or []) or each.get("reads") or 0
        pairs = int(pairs) if isinstance(pairs, (int, float)) and math.isfinite(pairs) else 0
        d_lbl = labels.get(each.get("virus")) or ""
        cells = [f"{samples[0]}{f' and {len(samples) - 1:,} more' if len(samples) > 1 else ''}" if samples else "", str(each.get("id", "")), each.get("chr") or "", f"{int(each.get('start') or 0):,}", f"{int(each.get('stop') or 0):,}",
                 f"{pairs:,}", names[0] + (f" and {len(names) - 1} more" if len(names) > 1 else "") if names else "", *([VIRUS_NAMES.get(d_lbl, d_lbl)] if labels else []), lmap.get(level(each), "")]
        rows.append("<tr>" + "".join(f"<td>{html.escape(str(cell))}</td>" for cell in cells) + "</tr>")
    heads = ["Sample", "Locus ID", "Chromosome", "Start", "End", "Crossing pairs", "Gene", *(["Donor"] if labels else []), "Evidence"]
    more = f"<p>Top {SHOWN} of <b data-plain=\"\">{len(shown):,}</b>.</p>" if len(shown) > SHOWN else ""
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
    script = strip_js_comments("\n".join(file.read_text(encoding="utf-8") for file in scripts() if file.exists()))
    # The page carries the packed form (pack.py): the same findings, much smaller. A site that is kept as it was (WALLABY_SITE) may be one from before it could read that form:
    # it gets the whole document, as it always had.
    meta, text = results.get("meta") or {}, encode(pack(results, reuse=True) if "function inflate(" in script else results).encode()
    packed = gzip.compress(text, compresslevel=9 if len(text) < 3e7 else 6, mtime=0)  # the last percent is not worth many seconds of a large run
    parts = {
        "title": html.escape(str(meta.get("title") or "Gene transfers")), "headline": html.escape(str(meta.get("headline") or "")),
        "summary": html.escape(tidy(str(meta.get("summary") or ""))), "prelude": prelude(results),
        "style": strip_css_comments((SITE / "style.css").read_text(encoding="utf-8")), "script": script.replace("</script", "<\\/script"),
        "data": base64.b64encode(packed).decode(),
    }
    page = re.sub(r">\n+<", "><", (SITE / "index.html").read_text(encoding="utf-8"))
    # One pass, so that text put into the page is never searched for more slots
    Path(path).write_text(SLOT.sub(lambda slot: parts[slot[1]], page), encoding="utf-8", newline="\n")
    return path
