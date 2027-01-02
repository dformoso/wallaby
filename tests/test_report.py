"""Checks the results page: that write_page makes one self-contained file that holds the whole document, that the page code
stays small, that nothing is fetched from the network, that the numbers written into the page are those of the results, and that every
made-up document of tools/make_fixture.py follows docs/results-format.md (version 3), which is also the contract that the page reads.
The numbers that the page's script draws are checked by the page itself, in a browser: open it at #/check."""
import ast
import base64
import copy
import gzip
import importlib.util
import inspect
import json
import re
import shutil
import subprocess
import sys
from html import unescape
from pathlib import Path
from urllib.parse import parse_qsl

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wallaby import pack, report  # noqa: E402

PAGE_CODE_LIMIT = report.PAGE_CODE_LIMIT  # bytes of the page without its data
DATA = re.compile(r'<script id="data" type="text/plain">([^<]*)</script>')
STAGES = {"queued", "waiting", "reading", "scanning", "human_align", "saving", "archiving", "longread", "aligning", "evidence", "done", "failed"}
JOB_KINDS = {"download", "unpack", "scan", "human-align", "save-cram", "archive", "longread", "mm2-index", "recipient", "evidence", "index"}
DONOR_KINDS = {"virus", "transposon", "donor", "foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "human_te_control", "negative_control", "bacterial_te", "shared_te", "vector", "control"}


def load_generator():
    """tools/make_fixture.py, which is a script and not a package."""
    spec = importlib.util.spec_from_file_location("make_fixture", ROOT / "tools" / "make_fixture.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GENERATOR = load_generator()
SCENES = list(GENERATOR.SCENES)


def recover(page_text, packed=False):
    """The document that a page holds, read back out of it (the page holds it packed: wallaby/pack.py; `packed`: as the page has it)."""
    found = DATA.search(page_text)
    assert found, "the page has no data slot"
    held = json.loads(gzip.decompress(base64.b64decode(found[1])))
    return held if packed else pack.unpack(held)


def as_packed(document):
    """A document as a page holds it: the same, with the exons of each gene as the stretches they cover (the gene strip draws no more than that)."""
    held = copy.deepcopy(document)
    for each in held.get("transfers") or []:
        for model in each.get("gene_models") or []:
            if model.get("exons") is not None:
                model["exons"] = pack.merge_exons(model["exons"])
    return held


def without_data(page_text):
    return DATA.sub('<script id="data" type="text/plain"></script>', page_text)


def plain_numbers(page_text):
    """The numbers of the plain-HTML answer: {what each counts, as an address of the page says it: the number}."""
    found = [(unescape(ask), int(number.replace(",", ""))) for ask, number in re.findall(r'<b data-plain="([^"]*)">([\d,]+)</b>', page_text)]
    assert len({(ask, number) for ask, number in found}) == len({ask for ask, _ in found}), "one thing is counted twice, and differently"
    return dict(found)


def counted(document, ask):
    """How many insertions the results have for what a number of the page says that it counts, from the document alone."""
    asked, rows = dict(parse_qsl(ask)), document["transfers"]
    v4 = (document.get("meta", {}).get("tier_schema") or 0) >= 6 or any(each.get("disposition") for each in rows)
    if v4:
        if "disp" in asked:
            want_d = set(asked["disp"].split(","))
            rows = [each for each in rows if each.get("disposition") in want_d]
        if "ev" in asked and asked["ev"] != "all":
            want_e = set(asked["ev"].split(","))
            rows = [each for each in rows if each.get("ev_grade") in want_e]
        if "disp" not in asked and "ev" not in asked:
            pass_trs = [each for each in rows if each.get("disposition") == "pass"]
            rows = pass_trs if pass_trs else [each for each in rows if each.get("disposition") == "sub_threshold"]
    else:
        levels = {each["id"]: 5 if each.get("tier") == 5 else 4 if each.get("tier") and each.get("significant") is False else each.get("tier") for each in rows}
        if any(levels.values()):
            have = set(levels.values())
            five = document.get("meta", {}).get("tier_schema") == 5 or len(document.get("meta", {}).get("tiers") or []) >= 5 or 5 in have
            all_t = {1, 2, 3, 4, 5} if five else {1, 2, 3, 4}
            if asked.get("tier") == "all":
                wanted = all_t
            elif "tier" in asked:
                wanted = {int(asked["tier"])}
            elif have & {1, 2}:
                wanted = {1, 2}
            elif 3 in have:
                wanted = {3}
            elif five and 4 in have:
                wanted = {4}
            else:
                wanted = {1, 2}
            rows = [each for each in rows if levels[each["id"]] in wanted]
    if asked.get("caution") == "held":  # the calls that the engine's checks lowered (docs/results-format.md: held)
        rows = [each for each in rows if each.get("held") in (1, 2)]
    if "donor" in asked:
        names = {each["name"] for each in document["donor"]["contigs"] if asked["donor"] in (each["label"], each["name"])}
        assert len(names) == 1, f"the page counts {asked['donor']}, which is not one donor of the results"
        rows = [each for each in rows if each["virus"] in names]
    return len(rows)


def tiny(**more):
    """The smallest document that has everything the page reads first."""
    document = {
        "version": 3,
        "meta": {"title": "HIV-1 into hg38", "headline": "1 putative HIV-1 gene transfer into hg38, in 1 of 1 samples", "summary": "It is confirmed.",
                 "dataset": "tiny", "library": "dna", "note": "", "warnings": [], "annotated": True, "calling": {"alpha": 0.05},
                 "tiers": [{"tier": 1, "label": "Confirmed", "rule": "a rule"}], "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [{"name": "gag", "start": 336, "end": 1838, "strand": "+", "kind": "gene"}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 248956422]]},
        "samples": [{"name": "S1", "stage": "done"}],
        "transfers": [{"id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 100, "stop": 900, "samples": ["S1"], "n_samples": 1,
                       "loci": ["S1:1"], "genes": "MCL1", "where": "intron", "breakpoint": {"recipient": 500, "donor": 8632, "flank": "L", "orientation": "+"}}],
        "loci": [], "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {"jobs": [], "telemetry": [], "usage": {}},
    }
    document.update(more)
    return document


# ---------- write_page ----------

def test_write_page_has_the_signature_the_engine_calls():
    assert list(inspect.signature(report.write_page).parameters) == ["results", "path"]


def test_write_page_writes_exactly_the_path_it_is_given(tmp_path):
    target = tmp_path / "index.html.tmp"  # the engine writes to a temporary name and renames it
    assert report.write_page(tiny(), target) == target
    assert [each.name for each in tmp_path.iterdir()] == ["index.html.tmp"]


def test_the_page_holds_the_document_it_was_made_from(tmp_path):
    document = tiny()
    report.write_page(document, tmp_path / "index.html")
    assert recover((tmp_path / "index.html").read_text(encoding="utf-8")) == as_packed(document)


def test_the_page_stays_under_the_size_limit(tmp_path):
    report.write_page(tiny(), tmp_path / "index.html")
    text = (tmp_path / "index.html").read_text(encoding="utf-8")
    assert len(without_data(text).encode()) < PAGE_CODE_LIMIT
    assert all(file.exists() for file in report.scripts())


def test_the_page_fetches_nothing_from_the_network(tmp_path):
    report.write_page(tiny(), tmp_path / "index.html")
    code = without_data((tmp_path / "index.html").read_text(encoding="utf-8"))
    code = code.replace("http://www.w3.org/2000/svg", "")  # a name in the markup of drawings, never fetched
    assert not re.search(r"https?://", code), "an address is written into the page"
    assert not re.search(r"<link\b|@import|\bsrc=\"|\burl\((?!#)", code)
    # the page may ask for files beside it (status.json, results.json, addons_status.json) but nothing else
    assert set(re.findall(r'fetch\(\s*([^,)]+)', code)) <= {"url", '"addons_status.json"'}


def test_the_answer_is_written_into_the_page_for_a_reader_without_the_script(tmp_path):
    report.write_page(tiny(), tmp_path / "index.html")
    text = without_data((tmp_path / "index.html").read_text(encoding="utf-8"))
    assert '<b data-plain="">1</b> putative insertion in 1 sample' in text
    assert 'document.documentElement.classList.add("js")' in text and ".js .prelude{display:none}" in text
    assert "<td>S1</td><td>1</td><td>chr1</td><td>100</td><td>900</td>" in text and "<td>MCL1</td>" in text and "<td>Confirmed</td>" in text


def test_the_template_asks_only_for_what_every_writer_gives():
    """A run reads site/ from the disk each time it writes its page, with the write_page that it loaded when it began: a slot that this one
    does not know would leave a run that is going without its page."""
    template = (report.SITE / "index.html").read_text(encoding="utf-8")
    assert set(re.findall(r"\{\{(\w+)\}\}", template)) <= {"title", "headline", "summary", "prelude", "style", "script", "data"}


def test_what_a_list_shows_is_remembered_nowhere_but_in_the_address():
    """The page once kept a donor filter of its own beside the filter in the address: its headings counted with one and its list with both, so that they
    said 2 above an empty list. What the page may remember is a habit of the reader, never what a list shows."""
    code = "\n".join(file.read_text(encoding="utf-8") for file in report.scripts())
    kept = set(re.findall(r"store\.set\(\s*([^,]+),", code))
    assert kept == {'"watch"', '"theme"', '"genome-mode"', "`fold.${remember}`"}
    assert set(re.findall(r"localStorage\.\w+", code)) == {"localStorage.getItem", "localStorage.setItem"} and "sessionStorage" not in code
    # and one function decides which insertions a list holds: the others ask it
    assert len(re.findall(r"function select\(", code)) == 1 and re.search(r"const count = filter => select\(filter\)\.length;", code)


def test_text_of_the_document_cannot_break_out_of_the_page(tmp_path):
    hostile = '</script><script>alert(1)</script><img src=x onerror=alert(2)>'
    document = tiny()
    document["meta"].update(title=hostile, headline=hostile, summary=hostile)
    document["transfers"][0]["genes"] = hostile
    report.write_page(document, tmp_path / "index.html")
    text = without_data((tmp_path / "index.html").read_text(encoding="utf-8"))
    assert "<script>alert" not in text and "<img src=x" not in text
    assert recover((tmp_path / "index.html").read_text(encoding="utf-8"))["meta"]["title"] == hostile


def test_without_tiers_all_are_listed_without_a_level(tmp_path):
    """A version 2 document has no tiers: nothing can be called weaker, so everything is listed and nothing is said of how sure it is."""
    document = tiny()
    for each in document["transfers"]:
        for key in ("tier", "tier_label", "rank", "n_samples"):
            each.pop(key)
    report.write_page(document, tmp_path / "index.html")
    text = without_data((tmp_path / "index.html").read_text(encoding="utf-8"))
    assert plain_numbers(text) == {"": 1} and "<td>MCL1</td>" in text and "<td>Confirmed</td>" not in text


def test_when_nothing_is_confirmed_or_probable_the_possible_ones_are_listed():
    document = tiny()
    document["transfers"][0].update(tier=3, tier_label="Possible")
    assert "</b> possible insertion in 1 sample" in report.prelude(document) and "MCL1" in report.prelude(document)
    for weak in ({"tier": 4, "tier_label": "Weak"}, {"tier": 1, "significant": False}):  # what chance explains is not an answer, whatever its tier
        document["transfers"][0].update(weak)
        text = report.prelude(document)
        assert "No confirmed, probable or possible insertion" in text and "MCL1" not in text
        assert plain_numbers(text) == {"tier=1": 0, "tier=2": 0, "tier=3": 0, "tier=4": 1}
    assert "No putative insertion found" in report.prelude(tiny(transfers=[]))


def held_document():
    """The smallest document with calls that the engine's checks lowered: one confirmed, two held back (from confirmed and from probable), one possible that was never better."""
    document = tiny()
    base = document["transfers"][0]
    document["transfers"] += [{**base, "id": 2, "rank": 2, "tier": 3, "tier_label": "Possible", "held": 1, "flags": [{"code": "short_overhang", "text": "No read runs far enough."}]},
                              {**base, "id": 3, "rank": 3, "tier": 3, "tier_label": "Possible", "held": 2, "counted_pairs": 1}, {**base, "id": 4, "rank": 4, "tier": 3, "tier_label": "Possible"}]
    return document


def test_the_plain_answer_says_how_many_calls_the_checks_held_back_when_the_table_does_not_list_them():
    """Single-assessment UI: the plain-HTML prelude omits the dual-assessment 'held back' summary even when held calls exist."""
    document = held_document()
    text = report.prelude(document)
    assert plain_numbers(text) == {"": 1, "tier=1": 1, "tier=2": 0, "tier=3": 3, "tier=4": 0}
    assert "held back" not in text and "caution=held" not in text
    assert "held back" not in report.prelude(tiny()) and "caution=held" not in report.prelude(tiny())


def test_where_the_held_calls_are_in_the_table_the_answer_does_not_say_that_more_were_held():
    """Single-assessment UI: held calls never add a 'more were held back' line even when listed directly."""
    document = held_document()
    del document["transfers"][0]
    text = report.prelude(document)
    assert "held back" not in text and "caution=held&tier=all" not in plain_numbers(text)


def test_a_page_written_twice_from_a_document_that_changed_in_between_holds_the_change(tmp_path):
    document = json.loads(REAL.read_text(encoding="utf-8"))
    report.write_page(document, tmp_path / "first.html")
    document["transfers"][0]["tier"] = 4 if document["transfers"][0]["tier"] != 4 else 3
    report.write_page(document, tmp_path / "second.html")
    assert recover((tmp_path / "second.html").read_text(encoding="utf-8"))["transfers"][0]["tier"] == document["transfers"][0]["tier"]


def test_a_site_that_cannot_read_the_packed_form_is_given_the_whole_document(tmp_path, monkeypatch):
    """A run is given a copy of site/ to keep (WALLABY_SITE): one from before the page could read the packed form would draw nothing of packed results."""
    kept = tmp_path / "site"
    shutil.copytree(report.SITE, kept)
    (kept / "js" / "05-pack.js").unlink()
    monkeypatch.setattr(report, "SITE", kept)
    document = json.loads(REAL.read_text(encoding="utf-8"))
    report.write_page(document, tmp_path / "index.html")
    held = recover((tmp_path / "index.html").read_text(encoding="utf-8"), packed=True)
    assert "pack" not in held and held == document


def test_a_document_with_numbers_that_json_cannot_hold_still_gets_its_page(tmp_path):
    """NaN and infinity are not JSON: the page would not be able to read its own data, so they become null."""
    document = tiny()
    document["samples"][0]["viral_fraction"] = float("nan")
    document["run"]["usage"] = {"cpu_mean": float("inf")}
    document["meta"]["title"] = None
    report.write_page(document, tmp_path / "index.html")
    found = recover((tmp_path / "index.html").read_text(encoding="utf-8"))
    assert found["samples"][0]["viral_fraction"] is None and found["run"]["usage"]["cpu_mean"] is None


@pytest.mark.parametrize("name", ["report.py", "pack.py"])
def test_report_uses_only_the_standard_library(name):
    names = set()
    for node in ast.walk(ast.parse((ROOT / "wallaby" / name).read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            names.update(each.name.split(".")[0] for each in node.names)
        elif isinstance(node, ast.ImportFrom) and not node.level:
            names.add(node.module.split(".")[0])
    assert names <= set(sys.stdlib_module_names)


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_script_parses(tmp_path):
    joined = tmp_path / "page.mjs"
    joined.write_text("\n".join(file.read_text(encoding="utf-8") for file in report.scripts()), encoding="utf-8")
    done = subprocess.run(["node", "--check", str(joined)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_write_page_strips_comments_safely_and_preserves_templates_and_svg_ns(tmp_path, monkeypatch):
    # Synthetic site covers tricky lexer cases: template literals with // lines, nested ${...},
    # escaped backticks/backslashes, regexes holding quotes and */, strings holding /*, and CSS comments.
    fake = tmp_path / "site"
    (fake / "js").mkdir(parents=True)
    (fake / "index.html").write_text("<html><head><style>{{style}}</style></head><body>{{prelude}}<script id=\"data\" type=\"text/plain\">{{data}}</script><script type=\"module\">{{script}}</script></body></html>", encoding="utf-8")
    (fake / "style.css").write_text(
        "/* full-line CSS comment */\n"
        "/* multi-line\n   CSS comment */\n"
        ".a { border: 1px/*sep*/solid red; content: \"/* keep css string */\"; }\n"
        ".b { color: blue; /* inline CSS comment */ opacity: 0.5; margin: 10.5px 0.25rem; }\n"
        ".c :hover { color: red; }\n",
        encoding="utf-8",
    )
    (fake / "js" / "05-pack.js").write_text(
        "// leading JS comment\n"
        "  // indented JS comment\n"
        "function inflate(x) { return x; } // keep inline comment\n"
        "const ns = \"http://www.w3.org/2000/svg\";\n"
        "const tpl = `line1\n"
        "// keep inside template\n"
        "  // keep indented inside template\n"
        "\\` // still inside template \\\\\n"
        "${`inner\n"
        "// keep inside nested template\n${\n  1 + 2\n}`}`;\n"
        "const tpl2 = `ends with backslash \\\\`;\n"
        "// comment right after escaped-backslash template close\n"
        "const re1 = /[&<>\"']/g;\n"
        "const re2 = /\\d[\\d,]*/g;\n"
        "const pathLike = \"chrUn/*_random/*_alt\";\n"
        "const neg = -1; const ok = re1 && !re2;\n"
        "const frac = ok ? .5 : 1;\n"
        "const ltNeg = neg < -2; const fn = (a) => a > 0 ? a : -a;\n"
        "function adv(a, b) {\n"
        "  const p = a + +b;\n"
        "  const m = a - -b;\n"
        "  const d = a / /re/.source.length;\n"
        "  if (p > m) return /abc/g;\n"
        "  if (d < 0) return -a;\n"
        "  const x = a\n"
        "  const y = b\n"
        "  return x + y;\n"
        "}\n"
        "// trailing JS comment after tricky tokens\n",
        encoding="utf-8",
    )
    (fake / "app.js").write_text("export { inflate, ns, tpl, tpl2, re1, re2, pathLike, neg, ok, frac, ltNeg, fn, adv };\n", encoding="utf-8")
    monkeypatch.setattr(report, "SITE", fake)
    document = json.loads(REAL.read_text(encoding="utf-8"))
    out = tmp_path / "synthetic.html"
    report.write_page(document, out)
    html_text = out.read_text(encoding="utf-8")
    style = re.search(r"<style>(.*?)</style>", html_text, re.S)[1]
    script = re.search(r'<script type="module">(.*?)</script>', html_text, re.S)[1]
    assert "full-line CSS comment" not in style and "multi-line" not in style and "inline CSS comment" not in style
    assert 'content:"/* keep css string */"' in style and "border:1px solid red;" in style and ".c :hover{color:red}" in style
    assert "opacity:.5" in style and "10.5px .25rem" in style
    assert "// leading JS comment" not in script and "// indented JS comment" not in script and "// trailing JS comment" not in script
    assert "// comment right after escaped-backslash template close" not in script
    assert "function inflate(x){return x;}" in script and "// keep inline comment" not in script
    assert "http://www.w3.org/2000/svg" in script
    assert "\n// keep inside template\n  // keep indented inside template\n" in script
    assert "\\` // still inside template \\\\\n" in script
    assert "`ends with backslash \\\\`;" in script
    assert "\n// keep inside nested template\n" in script
    assert "/[&<>\"']/g" in script and r"/\d[\d,]*/g" in script and '"chrUn/*_random/*_alt"' in script
    assert "ok?.5" not in script and "a++b" not in script and "a--b" not in script and "a//re/" not in script
    assert "return/abc/g" in script or "return /abc/g" in script
    assert "pack" in recover(html_text, packed=True), 'comment stripping must keep "function inflate(" detection working'
    if shutil.which("node") is not None:
        mjs = tmp_path / "synthetic.mjs"
        mjs.write_text(script, encoding="utf-8")
        done = subprocess.run(["node", "--check", str(mjs)], capture_output=True, text=True)
        assert done.returncode == 0, done.stderr

    # Now verify on the real site assets: emitted <script> parses cleanly, preserves SVG ns, and frees budget.
    monkeypatch.undo()
    real_out = tmp_path / "real.html"
    report.write_page(document, real_out)
    real_html = real_out.read_text(encoding="utf-8")
    real_style = re.search(r"<style>(.*?)</style>", real_html, re.S)[1]
    real_script = re.search(r'<script type="module">(.*?)</script>', real_html, re.S)[1]
    raw_css = (report.SITE / "style.css").read_text(encoding="utf-8")
    raw_js = "\n".join(file.read_text(encoding="utf-8") for file in report.scripts())
    assert "http://www.w3.org/2000/svg" in real_script
    assert len(real_style.encode()) < len(raw_css.encode()) - 1_500 and len(real_script.encode()) < len(raw_js.encode()) - 30_000
    assert not re.search(r"(?m)^\s*//", real_script), "no full-line // comments remain in the real site script"
    assert len(without_data(real_html).encode()) < PAGE_CODE_LIMIT
    assert "pack" in recover(real_html, packed=True)
    if shutil.which("node") is not None:
        real_mjs = tmp_path / "real.mjs"
        real_mjs.write_text(real_script, encoding="utf-8")
        done = subprocess.run(["node", "--check", str(real_mjs)], capture_output=True, text=True)
        assert done.returncode == 0, done.stderr


def test_every_view_the_router_names_is_written():
    code = "\n".join(file.read_text(encoding="utf-8") for file in report.scripts())
    router = re.search(r"const VIEWS = \{(.*?)\};", code, re.S)[1]
    views = re.findall(r"\b(\w*): (view\w+)", router)
    assert {"insertions", "insertion", "samples", "sample", "quality", "donors", "donor", "genes", "genome", "run", "help", "check"} <= {name for name, _ in views}
    for _, name in views:
        assert re.search(rf"function {name}\(", code), f"{name} is not defined"


# ---------- The contract: docs/results-format.md ----------

def number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def check_document(doc):
    """What a reader may rely on in a version 3 document, as a list of what is wrong with it."""
    wrong = []

    def need(condition, message):
        if not condition:
            wrong.append(message)

    need(doc.get("version") == 3, "version is 3")
    meta = doc.get("meta", {})
    for key in ("title", "headline", "summary", "dataset", "note"):
        need(isinstance(meta.get(key), str), f"meta.{key} is a string")
    need(meta.get("library") in ("dna", "rna"), "meta.library is dna or rna")
    need(isinstance(meta.get("warnings"), list) and all(isinstance(each, str) for each in meta["warnings"]), "meta.warnings is a list of strings")
    need(isinstance(meta.get("annotated"), bool) and isinstance(meta.get("finished"), bool), "meta.annotated and meta.finished are booleans")
    need(number(meta.get("calling", {}).get("alpha")), "meta.calling.alpha is a number")
    tiers = meta.get("tiers", [])
    tier_nums = [each.get("tier") for each in tiers]
    five_tier = meta.get("tier_schema") == 5 or tier_nums == [1, 2, 3, 4, 5]
    valid_tiers = (1, 2, 3, 4, 5) if five_tier else (1, 2, 3, 4)
    need(tier_nums == list(valid_tiers) and all(isinstance(each.get("label"), str) and isinstance(each.get("rule"), str) for each in tiers),
         "meta.tiers has the expected tiers, with label and rule")

    donor = doc.get("donor", {})
    need(isinstance(donor.get("name"), str) and isinstance(donor.get("length"), int) and donor["length"] > 0 and isinstance(donor.get("circular"), bool), "donor has name, length, circular")
    for gene in donor.get("genes", []):
        need(isinstance(gene.get("name"), str) and isinstance(gene.get("start"), int) and isinstance(gene.get("end"), int) and gene["start"] <= gene["end"], f"donor gene {gene.get('name')} has name, start, end")
        need(gene.get("kind") in ("gene", "LTR"), f"donor gene {gene.get('name')} has a kind")
        for first, last in gene.get("parts", []):
            need(first <= last, f"a part of {gene.get('name')} is a stretch")
    contigs = donor.get("contigs") or []
    lengths = {each.get("name"): each.get("length") for each in contigs}
    if contigs:
        need(len(lengths) == len(contigs) and all(isinstance(each.get("label"), str) and isinstance(each.get("length"), int) and each["length"] > 0 and isinstance(each.get("circular"), bool) for each in contigs),
             "donor.contigs have name, label, length, circular")
        need(all(each.get("kind", "donor") in DONOR_KINDS for each in contigs), "donor.contigs have a known kind")
        need(sum(lengths.values()) == donor.get("length"), "the length of the donor is the sum of its sequences")
        for gene in donor.get("genes", []):
            circular = next((each["circular"] for each in contigs if each["name"] == gene.get("contig")), False)  # a gene may run across the end of a circular sequence
            need(gene.get("contig") in lengths and gene.get("end", 0) <= lengths.get(gene.get("contig"), 0) * (2 if circular else 1), f"donor gene {gene.get('name')} lies on one of the sequences")

    def room(name):
        """How many bases the donor sequence `name` has (the whole donor when it has one sequence)."""
        return lengths.get(name, donor.get("length", 0)) if name in lengths or not lengths else 0

    recipient = doc.get("recipient", {})
    need(isinstance(recipient.get("name"), str) and recipient.get("chromosomes") and all(isinstance(name, str) and isinstance(length, int) for name, length in recipient["chromosomes"]), "recipient has name and chromosomes [[name, length]]")
    chromosomes = {name for name, _ in recipient.get("chromosomes", [])}

    samples = doc.get("samples", [])
    names = [each.get("name") for each in samples]
    need(len(set(names)) == len(names) and all(isinstance(name, str) for name in names), "sample names are distinct strings")
    failures = doc.get("failures", {})
    need(isinstance(failures, dict) and all(isinstance(key, str) and isinstance(value, str) for key, value in failures.items()), "failures maps names to messages")
    transfers, loci = doc.get("transfers", []), doc.get("loci", [])
    by_id = {each.get("id"): each for each in transfers}
    need(len(by_id) == len(transfers), "transfer ids are distinct")
    need(sorted(by_id) == list(range(1, len(transfers) + 1)), "transfer ids are 1 to n")
    need(sorted(each.get("rank") for each in transfers) == list(range(1, len(transfers) + 1)), "ranks are 1 to n")
    need([each.get("rank") for each in transfers] == list(range(1, len(transfers) + 1)), "transfers come in order of rank")
    order = {name: at for at, (name, _) in enumerate(recipient.get("chromosomes", []))}
    along = [(order.get(each.get("chr"), 99), each.get("start")) for each in sorted(transfers, key=lambda found: found.get("id", 0))]
    need(along == sorted(along), "ids follow the genome")
    keys = {each.get("key") for each in loci}
    need(len(keys) == len(loci) and all(re.fullmatch(r".+:\d+", str(key)) for key in keys), "locus keys are sample:number")
    for locus in loci:
        need(locus.get("sample") in names and locus["key"] == f"{locus['sample']}:{locus.get('id')}", f"locus {locus.get('key')} belongs to a sample")
        need(isinstance(locus.get("significant"), bool) and number(locus.get("log10_e")), f"locus {locus.get('key')} has significant and log10_e")
        need(isinstance(locus.get("detail"), list) and isinstance(locus.get("breakpoints"), list), f"locus {locus.get('key')} has detail and breakpoints")
        if contigs:
            need(isinstance(locus.get("viruses"), dict) and set(locus["viruses"]) <= set(lengths), f"locus {locus.get('key')} has its viruses")
        need(all(each[0] in (0, 1, 2, 3) for each in locus.get("detail", [])), f"locus {locus.get('key')} has pair kinds 0 to 3")

    own_tiers = {name: {t: 0 for t in valid_tiers} for name in names}
    for each in transfers:
        label = f"transfer {each.get('id')}"
        need(each.get("tier") in valid_tiers and each.get("tier_label") == tiers[each["tier"] - 1]["label"] if each.get("tier") in valid_tiers and tiers else False, f"{label} has a tier and its label")
        need(each.get("chr") in chromosomes and isinstance(each.get("start"), int) and each["start"] <= each.get("stop", -1), f"{label} has a place")
        need(isinstance(each.get("samples"), list) and each.get("n_samples") == len(each.get("samples", [])) and set(each.get("samples", [])) <= set(names), f"{label} has samples")
        need(all(key in keys for key in each.get("loci", [])) and each.get("loci"), f"{label} has loci that exist")
        for key in ("reads", "fragments", "split", "discordant"):
            need(isinstance(each.get(key), int), f"{label}.{key} is an integer")
        need(number(each.get("score")) and each.get("confidence") in ("high", "medium", "low"), f"{label} has score and confidence")
        need(isinstance(each.get("donor"), list) and len(each["donor"]) == 2, f"{label}.donor is [lo, hi]")
        need(each.get("breakpoint") is None or isinstance(each["breakpoint"].get("recipient"), int), f"{label}.breakpoint is a join or null")
        need(isinstance(each.get("joins"), list) and len(each["joins"]) <= 4, f"{label} has at most 4 joins")
        for join in each.get("joins", []):
            need(join.get("flank") in ("L", "R") and join.get("orientation") in ("+", "-", None) and (join.get("donor") is None or 1 <= join["donor"] <= room(join.get("donor_chrom", each.get("virus")))), f"{label} has well formed joins")
        if contigs:
            need(each.get("virus") in lengths and isinstance(each.get("viruses"), dict) and each["virus"] in each["viruses"] and set(each["viruses"]) <= set(lengths), f"{label} has the virus it holds, and the fragments of each")
        need(isinstance(each.get("resolved"), bool) and isinstance(each.get("both_flanks"), bool) and each.get("orientation") in ("+", "-", None), f"{label} has resolved, both_flanks, orientation")
        need(isinstance(each.get("genes"), str) and isinstance(each.get("where"), str), f"{label} has genes and where as text")
        need(isinstance(each.get("why"), list) and all(isinstance(text, str) for text in each["why"]), f"{label}.why is a list of texts")
        need(isinstance(each.get("flags"), list) and all(isinstance(flag.get("code"), str) and isinstance(flag.get("text"), str) for flag in each["flags"]), f"{label}.flags are {{code, text}}")
        need(isinstance(each.get("significant"), bool) and number(each.get("log10_e")) and isinstance(each.get("chance"), str), f"{label} has significant, log10_e and chance")
        if not each.get("significant", True):
            need(each.get("tier") in ((4, 5) if five_tier else (4,)) and any(flag["code"] == "could_be_chance" for flag in each.get("flags", [])), f"{label} is not significant, so it is tier 4 (or blocked tier 5) and carries the caution")
        rows = each.get("by_sample", [])
        need({row.get("sample") for row in rows} == set(each.get("samples", [])), f"{label}.by_sample covers its samples")
        for row in rows:
            need(row.get("tier") in valid_tiers and number(row.get("log10_e")) and row.get("locus") in keys and isinstance(row.get("fragments"), int), f"{label}.by_sample has a tier of its own, log10_e and a locus")
            need(row.get("breakpoint") is None or isinstance(row["breakpoint"].get("recipient"), int), f"{label}.by_sample breakpoint")
            if row.get("sample") in own_tiers and row.get("tier") in valid_tiers:
                own_tiers[row["sample"]][row["tier"]] += 1
        for model in each.get("gene_models", []):
            need(isinstance(model.get("name"), str) and model.get("start") <= model.get("end") and all(first <= last for first, last in model.get("exons", [])), f"{label} has gene models")
        need(len(each.get("gene_models", [])) <= 3, f"{label} has at most 3 gene models")
        if not meta.get("annotated", True):
            need(each.get("genes") == "" and each.get("gene_models") == [], f"{label} names no gene without annotation")

    for sample in samples:
        label = f"sample {sample['name']}"
        need(sample.get("stage") in STAGES, f"{label} has a stage")
        need((sample["name"] in failures) == (sample.get("stage") == "failed") or not failures, f"{label}: failed and listed in failures go together")
        if sample.get("stage") != "done":
            continue
        for key in ("sequenced", "trimmed", "donor_pairs", "crossing", "split", "loci", "alone"):
            need(isinstance(sample.get(key), int) or (key == "trimmed" and sample.get(key) is None), f"{label}.{key} is an integer")
        need(sample.get("viral_fraction") is None or number(sample["viral_fraction"]) and float(f"{sample['viral_fraction']:.4g}") == sample["viral_fraction"], f"{label}.viral_fraction has 4 significant digits")
        depth = sample.get("donor_depth", {})
        covers = lambda mean, length: len(mean) * depth["bin"] >= length > (len(mean) - 1) * depth["bin"]
        if contigs:
            need(isinstance(depth.get("bin"), int) and isinstance(depth.get("contigs"), list), f"{label}.donor_depth has bin and contigs")
            kept = [each for each in depth.get("contigs", []) if each.get("mean")]
            need(all(each.get("name") in lengths and isinstance(each.get("reads"), int) and each["reads"] >= 0 for each in depth.get("contigs", [])), f"{label}.donor_depth.contigs name a sequence and count its reads")
            need(all(covers(each["mean"], lengths[each["name"]]) for each in kept), f"{label}.donor_depth.contigs cover their sequence in steps of bin")
            need(depth.get("mean") == [value for each in kept for value in each["mean"]], f"{label}.donor_depth.mean is every sequence's one after the other")
        else:
            need(isinstance(depth.get("bin"), int) and depth.get("mean") and covers(depth["mean"], donor.get("length", 0)), f"{label}.donor_depth covers the donor in steps of bin")
        need(isinstance(sample.get("accession"), str), f"{label}.accession is a string")
        need(all(each in by_id and sample["name"] in by_id[each]["samples"] for each in sample.get("insertions", [])), f"{label}.insertions are insertions it takes part in")
        need(sample.get("insertions") == [each["id"] for each in transfers if sample["name"] in each["samples"]], f"{label}.insertions are in rank order")
        need(sample.get("tiers") == {str(tier): count for tier, count in own_tiers[sample["name"]].items()}, f"{label}.tiers count its own tiers")
        need(sample.get("loci") == sum(each.get("sample") == sample["name"] for each in loci), f"{label}.loci counts its loci")

    for row in doc.get("genes", []):
        found = [by_id[each] for each in row.get("transfers", []) if each in by_id]
        need(found and len(found) == row.get("n_transfers") and row.get("best_tier") == min(each["tier"] for each in found), f"gene {row.get('gene')} counts its transfers and has the best tier")
        need(row.get("n_samples") == len(row.get("samples", [])) == len({name for each in found for name in each["samples"]}), f"gene {row.get('gene')} counts its samples")
    for row in doc.get("hotspots", []):
        need(row.get("n_samples", 0) >= 2 and row.get("n_transfers", 0) >= 2 and all(each in by_id for each in row.get("transfers", [])), f"hotspot {row.get('id')} has two samples and two transfers")
    for row in doc.get("donor_junctions", []):
        need(row.get("transfer") in by_id and 1 <= row.get("pos", 0) <= room(row.get("contig", by_id.get(row.get("transfer"), {}).get("virus"))) and row.get("tier") == by_id[row["transfer"]]["tier"] and row.get("flank") in ("L", "R"), "a donor junction is on the donor and has its transfer's tier")
        if contigs:
            need(row.get("contig") in lengths, "a donor junction names its sequence")

    if contigs:  # the numbers by virus, over the relevant (tier 1 and 2) insertions
        relevant = [each for each in transfers if each["tier"] <= 2]
        counted = doc.get("cohort", {}).get("by_virus", {})
        need(counted == {name: {"insertions": sum(each["virus"] == name for each in relevant), "samples": len({sample for each in relevant if each["virus"] == name for sample in each["samples"]})}
                         for name in dict.fromkeys(each["virus"] for each in relevant)}, "cohort.by_virus counts the relevant insertions of each virus")
    screen = doc.get("screen")
    if screen is not None:
        need(len(contigs) > 1 and [each.get("name") for each in screen.get("donors", [])] == [each["name"] for each in contigs], "screen.donors are the donor's sequences")
        counted = {}
        for each in transfers:
            if each["tier"] <= 2:
                for sample in each["samples"]:
                    counted[(each["virus"], sample)] = counted.get((each["virus"], sample), 0) + 1
        seen = set()
        for cell in screen.get("cells", []):
            key = (cell.get("donor"), cell.get("sample"))
            need(key[0] in lengths and key[1] in names and key not in seen and isinstance(cell.get("reads"), int) and number(cell.get("per_million")) and cell.get("insertions") == counted.get(key, 0) and (cell["reads"] or cell["insertions"]),
                 f"screen cell {key} names a donor and a sample once, and has reads or an insertion")
            seen.add(key)
        need(all(counted_key in seen for counted_key in counted), "every insertion has a cell in the screen")
        ranked = screen.get("by_donor", [])
        need(all(each.get("donor") in lengths for each in ranked), "screen.by_donor names donors")
        need([(-each["insertions"], -each["samples"]) for each in ranked] == sorted((-each["insertions"], -each["samples"]) for each in ranked), "screen.by_donor is ranked by insertions, then samples")
        for each in ranked:
            mine = [cell for cell in screen.get("cells", []) if cell["donor"] == each["donor"]]
            need(each["reads"] == sum(cell["reads"] for cell in mine) and each["insertions"] == sum(cell["insertions"] for cell in mine) and each["samples"] == sum(bool(cell["reads"]) for cell in mine), f"screen.by_donor adds up the cells of {each['donor']}")
    library = doc.get("library", [])
    if library:
        need([each.get("name") for each in library] == [each["name"] for each in contigs], "library has every donor sequence, in order")
        for each in library:
            need(isinstance(each.get("info"), dict) and all(isinstance(key, str) and isinstance(value, str) for key, value in each["info"].items()), f"library {each.get('name')} has facts as text")
            need(each.get("sequence") == "" or (len(each["sequence"]) == each.get("length") == lengths.get(each.get("name")) and re.fullmatch(r"[ACGTNacgtn]+", each["sequence"])), f"library {each.get('name')} has its bases, as many as its length")
            need(each.get("kind") in DONOR_KINDS and isinstance(each.get("circular"), bool) and isinstance(each.get("label"), str), f"library {each.get('name')} has kind, label, circular")

    run = doc.get("run", {})
    for job in run.get("jobs", []):
        need(job.get("job", "").split(" ")[0] in JOB_KINDS and number(job.get("start")) and number(job.get("end")) and job["end"] >= job["start"], f"job {job.get('job')} has start and end")
        if job.get("job") == "download":
            need(job.get("threads") == 0, "a download uses no threads")
    need(all(number(reading.get("t")) and number(reading.get("cpu")) for reading in run.get("telemetry", [])), "telemetry has t and cpu")
    return wrong


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """Every scene of the generator, as results and as the page made from them."""
    folder = tmp_path_factory.mktemp("fixtures")
    GENERATOR.main([str(folder)])
    return folder


@pytest.mark.parametrize("scene", SCENES)
def test_a_made_up_document_follows_the_contract(made, scene):
    document = json.loads((made / scene / "results.json").read_text(encoding="utf-8"))
    assert document["meta"]["fixture"] is True, "a made-up document says so"
    assert check_document(document) == []


@pytest.mark.parametrize("scene", SCENES)
def test_a_made_up_page_holds_its_document_and_stays_small(made, scene):
    text = (made / scene / "index.html").read_text(encoding="utf-8")
    assert recover(text) == as_packed(json.loads((made / scene / "results.json").read_text(encoding="utf-8")))
    assert len(without_data(text).encode()) < PAGE_CODE_LIMIT


def test_an_older_document_without_the_new_fields_still_gets_its_page(made, tmp_path):
    """Version 2 had no tiers, ranks, chance, by_sample, gene models, tables of genes or samples' own figures."""
    document = json.loads((made / "trio" / "results.json").read_text(encoding="utf-8"))
    document["version"] = 2
    for key in ("genes", "hotspots", "donor_junctions"):
        document.pop(key)
    for key in ("tiers", "fixture", "annotated", "tier_schema"):
        document["meta"].pop(key, None)
    for each in document["transfers"]:
        for key in ("tier", "tier_label", "rank", "n_samples", "fragments", "resolved", "both_flanks", "orientation", "by_sample", "why", "flags",
                    "gene_models", "significant", "log10_e", "chance", "ev_grade", "ev_sub", "disposition", "disp_reasons", "origin_tag", "proof_gap", "log10_e_cohort", "coh_sig"):
            each.pop(key, None)
    for each in document["samples"]:
        for key in ("accession", "input_gb", "viral_fraction", "donor_depth", "insertions", "tiers", "alone"):
            each.pop(key)
    for each in document["loci"]:
        each.pop("significant"), each.pop("log10_e")
    report.write_page(document, tmp_path / "index.html")
    text = (tmp_path / "index.html").read_text(encoding="utf-8")
    assert recover(text) == as_packed(document) and plain_numbers(without_data(text)) == {"": len(document["transfers"])}


def test_the_running_scene_has_a_status_file_that_the_page_can_follow(made):
    status = json.loads((made / "running" / "status.json").read_text(encoding="utf-8"))
    document = json.loads((made / "running" / "results.json").read_text(encoding="utf-8"))
    assert document["meta"]["finished"] is False
    assert set(status) >= {"time", "dataset", "threads", "busy", "started", "samples", "telemetry"}
    assert set(status["samples"]) == {each["name"] for each in document["samples"]}
    assert all(each["stage"] in STAGES for each in status["samples"].values())
    assert any(each.get("note") for each in status["samples"].values()), "a waiting or reading sample says what it waits for"


def test_the_first_paint_names_the_virus_only_when_there_are_several(made):
    def first_table(scene):
        return without_data((made / scene / "index.html").read_text(encoding="utf-8")).split("<table>")[1].split("</table>")[0]

    many = json.loads((made / "multivirus" / "results.json").read_text(encoding="utf-8"))
    assert any(f"<td>{each['label']}</td>" in first_table("multivirus") for each in many["donor"]["contigs"]) and ">Donor</th>" in first_table("multivirus"), "with six viruses the table says which"
    assert "HIV-1" not in first_table("cohort") and ">Donor</th>" not in first_table("cohort"), "with one virus it does not"


# ---------- The numbers written into the page ----------

REDO = ROOT / "outputs" / "website_redo"  # real results of two genomes, and 34 samples made from them; not in the repository
REAL = ROOT / "tests" / "fixtures" / "real_results.json"  # a small part of the same real results, which is (made by make_real_results.py beside it)


def check_plain_numbers(document, text):
    """Every number of the plain answer against the results. Returns them."""
    numbers = plain_numbers(text)
    assert numbers == {ask: counted(document, ask) for ask in numbers}
    if any(ask.startswith("disp=") and (ask.count("&") == 0 or ask == "disp=pass&ev=all") for ask in numbers):
        assert sum(number for ask, number in numbers.items() if ask.startswith("disp=") and (ask.count("&") == 0 or ask == "disp=pass&ev=all")) == len(document["transfers"]), "the six V4 outcomes add up to all transfers"
    elif any(each.get("tier") for each in document["transfers"]):
        assert sum(number for ask, number in numbers.items() if ask.startswith("tier=")) == len(document["transfers"]), "the levels are all there is"
    donors = [number for ask, number in numbers.items() if ask.startswith("donor=")]
    assert not donors or sum(donors) == numbers[""] or "more donor" in text, "the donors add up to the headline"
    assert text.count("<tr>") - 1 == min(report.SHOWN, numbers.get("", 0)) or "" not in numbers, "as many rows as the headline says, up to the first ten"
    return numbers


@pytest.mark.parametrize("scene", SCENES)
def test_the_numbers_written_into_a_made_up_page_are_those_of_its_results(made, scene):
    document = json.loads((made / scene / "results.json").read_text(encoding="utf-8"))
    numbers = check_plain_numbers(document, without_data((made / scene / "index.html").read_text(encoding="utf-8")))
    assert numbers or not document["transfers"]


def real_page(source, folder):
    """The page of real results: the numbers of its plain answer, checked, and its text."""
    document = json.loads(source.read_text(encoding="utf-8"))
    report.write_page(document, folder / "index.html")
    text = (folder / "index.html").read_text(encoding="utf-8")
    assert recover(text) == as_packed(document)
    return check_plain_numbers(document, without_data(text)), without_data(text)


def test_the_numbers_written_into_the_real_page_are_those_of_its_results(tmp_path):
    whole = REDO / "work" / "results.json"
    numbers, _ = real_page(whole if whole.exists() else REAL, tmp_path)
    few = {"tier=3": 811, "tier=4": 1223} if whole.exists() else {ask: numbers[ask] for ask in ("tier=3", "tier=4")}
    assert numbers == {"": 7, "tier=1": 4, "tier=2": 3, **few, "donor=kshv": 4, "donor=HIV-1": 2, "donor=hhv6a": 1}


def test_the_small_real_results_follow_the_contract_and_have_every_part(tmp_path):
    document = json.loads(REAL.read_text(encoding="utf-8"))
    assert check_document(document) == [] and REAL.stat().st_size < 500_000
    assert set(document) >= {"meta", "donor", "recipient", "samples", "transfers", "loci", "genes", "hotspots", "donor_junctions", "cohort", "screen", "library", "failures", "run"}
    numbers, _ = real_page(REAL, tmp_path)
    assert numbers[""] == 7 and numbers["tier=3"] and numbers["tier=4"]


def test_viruses_are_written_as_people_write_them(tmp_path):
    """The library calls some viruses by the name of their file (kshv). The page says KSHV, in the plain answer and in what the script draws."""
    _, text = real_page(REAL, tmp_path)
    assert "</b> KSHV</li>" in text and "<td>HHV-6A</td>" in text and "<td>hhv6a</td>" not in text
    listed = re.search(r"const VIRUS_NAMES = \{(.*?)\};", (report.SITE / "js" / "10-model.js").read_text(encoding="utf-8"))[1]
    assert dict(re.findall(r'(\w+): "([^"]+)"', listed)) == report.VIRUS_NAMES


def test_a_run_that_fell_silent_is_not_called_running():
    """The page of a stopped run once said "Running" for ever, because it only counted the seconds since it was opened."""
    code = (report.SITE / "app.js").read_text(encoding="utf-8")
    assert "Date.now() / 1000 - status.time" in code and 'stalled ? "Stopped?" : "Running"' in code


@pytest.mark.skipif(not (REDO / "scale" / "results.json").exists(), reason="the file of 34 samples is not here: outputs/website_redo/scale/make_scale.py makes it")
def test_the_numbers_of_34_samples_are_those_of_the_results():
    document = json.loads((REDO / "scale" / "results.json").read_text(encoding="utf-8"))
    assert len(document["samples"]) == 34 and check_plain_numbers(document, report.prelude(document))[""] > report.SHOWN


@pytest.mark.parametrize("scene", SCENES)
def test_every_confirmed_or_probable_insertion_keeps_the_reads_that_its_page_draws(made, scene):
    document = json.loads((made / scene / "results.json").read_text(encoding="utf-8"))
    loci = {each["key"]: each for each in document["loci"]}
    assert all(loci[key]["detail"] for each in document["transfers"] if each["tier"] <= 2 for key in each["loci"])
    assert sum(bool(each["detail"]) for each in loci.values()) >= min(300, len(loci)), "and the places after them fill the 300"


def test_the_scenes_cover_what_the_page_has_to_show(made):
    def load(scene):
        return json.loads((made / scene / "results.json").read_text(encoding="utf-8"))

    cohort, weak, empty, failures, plain = load("cohort"), load("weak"), load("empty"), load("failures"), load("unannotated")
    tiers = {each["tier"] for each in cohort["transfers"]}
    assert {1, 2, 3, 4} <= tiers <= {1, 2, 3, 4, 5} and len(cohort["samples"]) >= 30
    assert any(not each["significant"] for each in cohort["transfers"]), "some place is not significant"
    assert any(not each["significant"] for each in cohort["loci"])
    assert any(each["key"] not in {key for found in cohort["transfers"] for key in found["loci"]} for each in cohort["loci"]), "some locus makes no transfer"
    assert {each["tier"] for each in weak["transfers"]} <= {3, 4, 5} and weak["transfers"], "nothing is high confidence (tier 1-2)"
    assert empty["transfers"] == [] and empty["loci"]
    assert any(key not in {each["name"] for each in failures["samples"]} for key in failures["failures"]), "a failure that belongs to the run"
    assert plain["meta"]["annotated"] is False
    assert any(gene.get("parts") for gene in cohort["donor"]["genes"]) and {"gene", "LTR"} <= {gene["kind"] for gene in cohort["donor"]["genes"]}


def test_the_multivirus_scene_has_six_viruses_of_very_different_sizes(made):
    doc = json.loads((made / "multivirus" / "results.json").read_text(encoding="utf-8"))
    contigs = doc["donor"]["contigs"]
    assert [each["label"] for each in contigs] == ["HBV", "HPV16", "HPV18", "HTLV-1", "MCPyV", "EBV"] and len(doc["samples"]) == 30
    assert {each["circular"] for each in contigs} == {True, False} and min(each["length"] for each in contigs) < 4000 < 100_000 < max(each["length"] for each in contigs)
    by_virus = doc["cohort"]["by_virus"]
    assert len(by_virus) == 6 and max(by_virus, key=lambda name: by_virus[name]["insertions"]) == "NC_003977.2", "HBV is the commonest"
    assert all(len(each["sequence"]) == each["length"] for each in doc["library"]), "the library carries the bases"


def test_the_transposons_scene_has_forty_elements_with_long_names(made):
    doc = json.loads((made / "transposons" / "results.json").read_text(encoding="utf-8"))
    assert len(doc["donor"]["contigs"]) == 40 and max(len(each["label"]) for each in doc["donor"]["contigs"]) > 14
    assert {each["kind"] for each in doc["donor"]["contigs"]} == {"transposon"} and len({each["virus"] for each in doc["transfers"]}) > 8


def test_the_screen_scene_is_mostly_empty_and_has_the_cases_that_matter(made):
    doc = json.loads((made / "screen" / "results.json").read_text(encoding="utf-8"))
    screen, names = doc["screen"], {each["name"]: each for each in doc["donor"]["contigs"]}
    assert len(screen["donors"]) == 113 and sum(each["kind"] == "virus" for each in screen["donors"]) == 13 and len(doc["samples"]) == 30
    assert len(screen["cells"]) < 0.1 * 113 * 30, "most cells are empty"
    joined = {each["donor"] for each in screen["by_donor"] if each["insertions"]}
    assert {names[name]["label"] for name in joined} == {"HPV16", "HBV"}
    tool = next(name for name, each in names.items() if each["label"] == "piggyBac")
    assert {cell["sample"] for cell in screen["cells"] if cell["donor"] == tool} and all(cell["insertions"] == 0 for cell in screen["cells"] if cell["donor"] == tool), "a tool is present in samples as a vector"
    assert sum(cell["donor"] == names_of("HHV-6A", names) for cell in screen["cells"]) == 30, "HHV-6 is in every sample, joined to none"
    kept = max(sum(bool(each["mean"]) for each in sample["donor_depth"]["contigs"]) for sample in doc["samples"])
    assert kept <= 25, "only the busiest donors carry their depth"


def names_of(label, names):
    return next(name for name, each in names.items() if each["label"] == label)


def test_donors_line_handles_synthesized_contigs_and_library():
    doc = {
        "donor": {"contigs": [{"name": "NC_001", "label": "HPV16"}]},
        "library": [{"name": "assembled_1", "label": "Asm1"}],
        "screen": {"donors": [{"name": "SCR_1", "label": "Scr1"}]},
    }
    html_out = report.donors_line(doc, [{"virus": "assembled_1"}, {"virus": "unknown_syn"}])
    assert "Asm1" in html_out and "unknown_syn" in html_out
    assert "donor=Asm1" in html_out and "donor=unknown_syn" in html_out


def test_prelude_handles_none_nan_and_empty_samples():
    doc = {
        "samples": [],
        "donor": {"contigs": [{"name": "A", "label": "A"}, {"name": "B", "label": "B"}]},
        "transfers": [{"id": 1, "rank": 1, "tier": 1, "chr": None, "virus": None, "start": 10, "stop": 20, "reads": float("nan"), "samples": ["S1"]}],
        "loci": [],
    }
    html_out = report.prelude(doc)
    assert "None" not in html_out
    assert "nan" not in html_out.lower()
    assert "in 1 sample" in html_out and "of 0 samples" not in html_out


def test_strip_css_comments_drops_semicolon_before_brace_only_outside_quotes():
    css = 'a { color: red; }\nb::after { content: ";}"; margin: 0;; }\nc { ; }'
    out = report.strip_css_comments(css)
    assert "a{color:red}" in out
    assert 'content:";}";margin:0}' in out
    assert "c{}" in out


def test_donors_line_caps_at_ten_donors():
    contigs = [{"name": f"D{i}", "label": f"D{i}"} for i in range(15)]
    doc = {"donor": {"contigs": contigs}}
    shown = [{"virus": f"D{i}"} for i in range(15)]
    out = report.donors_line(doc, shown)
    assert out.count('data-plain="donor=') == 10
    assert "+5 more donors" in out


def test_five_tier_prelude_level_and_never_auto_opens_tier_5():
    from wallaby.rank import legend
    doc = tiny()
    doc["meta"]["tier_schema"] = 5
    doc["meta"]["tiers"] = legend()
    # Tier 5 stays level 5 even when significant is False
    assert report.level({"tier": 5, "significant": False}) == 5
    assert report.level({"tier": 1, "significant": False}) == 4
    # Fallback order: (1, 2) -> (3,) -> (4,), NEVER auto-opens Tier 5
    doc["transfers"][0].update(tier=4, tier_label="Tier 4 · Low")
    text4 = report.prelude(doc)
    assert "low-support insertion" in text4 and "MCL1" in text4
    assert plain_numbers(text4) == {"": 1, "tier=1": 0, "tier=2": 0, "tier=3": 0, "tier=4": 1, "tier=5": 0}
    # Only Tier 5 present -> NEVER auto-opened!
    doc["transfers"][0].update(tier=5, tier_label="Tier 5 · Blocked", significant=False)
    text5 = report.prelude(doc)
    assert "No clean biological insertion found" in text5 and "MCL1" not in text5
    assert plain_numbers(text5) == {"tier=1": 0, "tier=2": 0, "tier=3": 0, "tier=4": 0, "tier=5": 1}
    assert report.main_levels([{"tier": 5}], five_tier=True) == (1, 2)


def test_l1_12a_prelude_processed_sample_denominator():
    doc = tiny()
    doc["samples"] = [
        {"name": "S1", "stage": "done"},
        {"name": "S2", "stage": "done"},
        {"name": "S3", "stage": "queued"},
        {"name": "S4", "stage": "reading"},
    ]
    partial = report.prelude(doc)
    assert "in 1 of 2 processed samples" in partial and "of 4 samples" not in partial
    # When all samples are done, keep the standard denominator
    for s in doc["samples"]:
        s["stage"] = "done"
    full = report.prelude(doc)
    assert "in 1 of 4 samples" in full and "processed" not in full


def test_u4_v4_prelude_defaults_to_pass_all_grades():
    doc = tiny()
    doc["meta"]["tier_schema"] = 6
    doc["transfers"] = [
        {**doc["transfers"][0], "id": 1, "disposition": "pass", "ev_grade": "P1", "tier": 1},
        {**doc["transfers"][0], "id": 2, "disposition": "pass", "ev_grade": "P3", "tier": 3},
        {**doc["transfers"][0], "id": 3, "disposition": "control", "ev_grade": "P2", "tier": 5},
        {**doc["transfers"][0], "id": 4, "disposition": "artifact", "ev_grade": "P4", "tier": 5},
    ]
    pre = report.prelude(doc)
    assert 'data-plain="disp=pass"' in pre
    assert "decoy / vector" in pre
    nums = check_plain_numbers(doc, pre)
    assert nums[""] == 2  # All Pass (P1 + P3) headline
    assert nums["disp=pass"] == 2
    assert nums["disp=control"] == 1
    assert nums["disp=artifact"] == 1


def test_l4_14_no_h_tag_class_shorthand_collision():
    bad = []
    pat = re.compile(r'\bh\(\s*["\'][a-zA-Z0-9_-]+\.[^"\']+["\']\s*,\s*\{[^}]*\bclass\s*:')
    for path in report.scripts():
        txt = path.read_text(encoding="utf-8")
        for m in pat.finditer(txt):
            bad.append(f"{path.name}: {m.group(0)}")
    assert not bad, f"h('tag.cls', {{class:...}}) collisions found: {bad}"


def test_l7_8_minifier_op_guard_and_else_word_boundary():
    # Word-boundary guard: `}\nelse {` collapses to `}else{`, while `}\nelsewhere()` MUST keep newline (ASI-safe!)
    assert report.strip_js_comments("if(a){\n  x()\n}\nelse {\n  y()\n}\n") == "if(a){x()\n}else{y()\n}\n"
    keep_elsewhere = report.strip_js_comments("function f(){\n  return 1\n}\nelsewhere()\n")
    assert "}\nelsewhere()" in keep_elsewhere, keep_elsewhere
    assert report.strip_js_comments("if(a){\n  if(b){\n    x()\n  }\n}\n") == "if(a){if(b){x()\n}}\n"

    # Adversarial operator pairs: adjacent tokens that would form a different JS token/comment MUST keep a space
    assert "+ +" in report.strip_js_comments("const x = a + +b;")
    assert "- -" in report.strip_js_comments("const x = a - -b;")
    assert "/ /" in report.strip_js_comments("const x = a / /re/;")
    assert "< !" in report.strip_js_comments("const x = a < !b;")
    assert "? ." in report.strip_js_comments("const x = ok ? .5 : -1;")
    assert "?.5" not in report.strip_js_comments("const x = ok ? .5 : -1;")
    # Safe non-combining pairs collapse space
    assert report.strip_js_comments("const x = a & !b;").strip() == "const x=a&!b;"
    assert report.strip_js_comments("const x = a = -1;").strip() == "const x=a=-1;"




