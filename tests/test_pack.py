"""Checks the packed form of a results document (wallaby/pack.py): that it holds the same findings, that it is much smaller, that what cannot be packed is left
as it is, and that the page's own reader (wallaby/site/js/05-pack.js) makes the same rows of it as the document had."""
import copy
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wallaby import pack, results  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_results.json"


def load_generator():
    spec = importlib.util.spec_from_file_location("make_fixture", ROOT / "tools" / "make_fixture.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GENERATOR = load_generator()


def as_packed(document):
    """A document as the packed form holds it: the exons of each gene as the stretches they cover (the gene strip draws no more than that)."""
    held = copy.deepcopy(document)
    for each in held.get("transfers") or []:
        for model in each.get("gene_models") or []:
            if model.get("exons") is not None:
                model["exons"] = pack.merge_exons(model["exons"])
    return held


def size(document):
    return len(json.dumps(document, separators=(",", ":")))


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    folder = tmp_path_factory.mktemp("packed")
    GENERATOR.main([str(folder)])
    return folder


@pytest.mark.parametrize("scene", list(GENERATOR.SCENES))
def test_a_made_up_document_comes_back_from_its_packed_form(made, scene):
    document = json.loads((made / scene / "results.json").read_text(encoding="utf-8"))
    packed = pack.pack(document)
    assert "pack" in packed or not document["transfers"], "a document of this shape is packed"
    assert pack.unpack(json.loads(json.dumps(packed))) == as_packed(document)


def test_the_real_results_come_back_from_their_packed_form_and_are_much_smaller():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    packed = pack.pack(document)
    assert pack.unpack(json.loads(json.dumps(packed))) == as_packed(document)
    held = size(packed["pack"])  # everything that was written in rows: the insertions, the places and the tables made from them
    assert held * 2 < sum(size(document[name]) for name in ("transfers", "loci", "genes", "hotspots", "donor_junctions")), "packed, the rows are less than half"
    assert size(packed["pack"]["transfers"]) * 10 < size(document["transfers"]), "the insertions themselves are far smaller still"


def test_a_packed_document_is_not_packed_again_and_an_unpacked_one_is_not_unpacked():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    packed = pack.pack(document)
    assert pack.pack(packed) is packed
    assert pack.unpack(document) is document
    assert pack.pack(document) is packed, "a run that writes the results and the page packs the document once"


@pytest.mark.parametrize("odd", [
    None, [], {"transfers": [1, 2]}, {"transfers": [{"loci": ["nowhere:1"]}], "loci": []}, {"transfers": "no", "loci": []}, {"transfers": [], "loci": [{"key": "a"}, {"key": "a"}]},
    {"transfers": [{"samples": "S1"}], "loci": [{"key": "S1:1", "sample": "S1", "id": 1}]},
])
def test_a_document_that_cannot_be_packed_is_left_as_it_is(odd):
    assert pack.pack(odd) is odd


def test_a_document_without_most_of_its_fields_is_packed_and_comes_back():
    """Version 2 had no tiers, ranks, chance, by_sample, gene models, flags or reasons."""
    document = {"version": 2, "meta": {}, "samples": [{"name": "S1"}], "loci": [{"key": "S1:1", "sample": "S1", "id": 1, "chr": "chr1", "start": 5, "stop": 90, "breakpoints": []}],
                "transfers": [{"id": 1, "chr": "chr1", "start": 5, "stop": 90, "samples": ["S1"], "loci": ["S1:1"], "breakpoint": None}]}
    packed = pack.pack(document)
    assert "pack" in packed and pack.unpack(json.loads(json.dumps(packed))) == document


def test_words_with_numbers_in_them_come_back_exactly():
    for text in ["", "no number", "25 split reads from 9 fragments meet at chr1:150,578,493 and hpv16:7,269", "about 1 in 10^166", "0.05 of 1,2345 and 007", "-1 and 1,000", "3,", "chrX:5-6",
                 "No read runs further than 22 bases", "1,234,567.89", "a\x01b", "\x03 7", "\x02"]:
        template, numbers = pack.numbered(text)
        assert pack.filled(template, numbers) == text
    assert pack.numbered("seen in 3 of 12 samples") == ("seen in \x01 of \x01 samples", [3, 12])
    assert pack.numbered("1,500 reads") == ("\x02 reads", [1500])


def test_exons_that_overlap_are_one_stretch_and_the_stretches_are_written_as_small_steps():
    exons = [[100, 200], [150, 300], [500, 600], [600, 650], [10, 20]]
    assert pack.merge_exons(exons) == [[10, 20], [100, 300], [500, 650]]
    assert pack.stretches(pack.deltas(pack.merge_exons(exons))) == [[10, 20], [100, 300], [500, 650]]


def test_what_follows_from_the_places_is_left_out_and_what_does_not_is_kept():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    table = pack.pack(document)["pack"]["transfers"]
    assert {"rank", "start", "reads", "samples", "genes"} <= set(table["follows"]), "these are the sums and the union of an insertion's places"
    assert "start" not in table["k"] and "id" in table["k"] and "tier" in table["k"], "its level and its number are its own"
    changed = copy.deepcopy(document)
    changed["transfers"][0]["reads"] += 1
    again = pack.pack(changed)["pack"]["transfers"]["follows"]["reads"]["x"]
    assert [0] == [at for at, _ in again][:1], "an insertion whose reads are not the sum of its places says its own"
    assert pack.unpack(pack.pack(changed))["transfers"][0]["reads"] == changed["transfers"][0]["reads"]


def test_a_run_writes_the_packed_results_beside_the_whole_ones(made, tmp_path):
    document = json.loads((made / "cohort" / "results.json").read_text(encoding="utf-8"))
    results.write(document, tmp_path)
    assert (tmp_path / "results.json").exists()
    held = json.loads((tmp_path / "results.page.json").read_text(encoding="utf-8"))
    assert "pack" in held and pack.unpack(held) == as_packed(document)


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_page_reads_the_packed_form_as_the_document_it_was_made_from():
    done = subprocess.run(["node", str(ROOT / "tools" / "check-pack.mjs"), str(REAL)], capture_output=True, text=True, env={**os.environ, "PYTHON": sys.executable}, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr
