"""Checks the packed form of a results document (wallaby/pack.py): that it holds the same findings, that it is much smaller, that what cannot be packed is left
as it is, and that the page's own reader (wallaby/site/js/05-pack.js) makes the same rows of it as the document had."""
import copy
import gzip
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
NEW_RULE = ROOT / "tests" / "fixtures" / "new_rule_results.json.gz"  # real results as the engine ranks them since its tier rule of 2026-12-25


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
    assert pack.pack(document) is not packed, "a document is packed anew each time it is asked for"
    again = pack.pack(document)
    assert pack.pack(document, reuse=True) is again, "a run that writes the results and then its page packs the document once"
    assert pack.pack(document, reuse=True) is not again, "and that form is given once"


def test_a_document_that_was_changed_in_place_is_packed_anew():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    before = pack.pack(document)
    document["transfers"][0]["tier"] = 4 if document["transfers"][0]["tier"] != 4 else 3
    after = pack.pack(document)
    assert after is not before and pack.unpack(after)["transfers"][0]["tier"] == document["transfers"][0]["tier"]
    assert pack.unpack(pack.pack(document, reuse=True))["transfers"][0]["tier"] == document["transfers"][0]["tier"], "also the form that is asked for again"


@pytest.mark.parametrize("odd", [
    None, [], {"transfers": [1, 2]}, {"transfers": [{"loci": ["nowhere:1"]}], "loci": []}, {"transfers": "no", "loci": []}, {"transfers": [], "loci": [{"key": "a"}, {"key": "a"}]},
    {"transfers": [{"samples": "S1"}], "loci": [{"key": "S1:1", "sample": "S1", "id": 1}]},
    {"transfers": [{"id": 1, "loci": [], "flags": {}}], "loci": []}, {"transfers": [{"id": 1, "loci": [], "breakpoint": ""}], "loci": []},
    {"transfers": [], "loci": [{"key": "S1:1", "sample": "S1", "id": 1, "start": 5, "stop": 9, "detail": None}]},
    {"transfers": [], "loci": [{"key": "S1:1", "sample": "S1", "id": 1, "start": 5, "stop": 9, "detail": [[0, 1.5, [], [], 2]]}]},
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


def test_a_number_that_a_page_cannot_hold_exactly_stays_in_its_words():
    for text in ["12345678901234567890 reads", "9,007,199,254,740,993 bases", "about 1 in 10^300 and 9007199254740992"]:
        template, numbers = pack.numbered(text)
        assert pack.filled(template, numbers) == text and numbers == [], text
    assert pack.numbered("9007199254740991 bases") == ("\x01 bases", [9007199254740991]), "the largest whole number that is held exactly is a number as before"


def test_a_caution_with_a_field_that_would_be_lost_leaves_the_document_as_it_is():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    flagged = next(each for each in document["transfers"] if each.get("flags"))
    flagged["flags"][0]["weight"] = 3
    assert pack.pack(document) is document, "what cannot be kept is not packed"


def test_a_document_whose_insertions_have_no_joins_but_a_table_of_them_is_packed_and_comes_back():
    document = json.loads(REAL.read_text(encoding="utf-8"))
    for each in document["transfers"]:
        each.pop("joins", None)
    packed = pack.pack(document)
    assert "pack" in packed and pack.unpack(json.loads(json.dumps(packed))) == as_packed(document)


def test_packed_results_of_another_form_are_not_guessed_at():
    packed = json.loads(json.dumps(pack.pack(json.loads(REAL.read_text(encoding="utf-8")))))
    packed["pack"]["v"] = 2
    with pytest.raises(ValueError):
        pack.unpack(packed)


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


def test_a_stale_packed_file_is_removed_when_the_document_can_no_longer_be_packed(made, tmp_path):
    """The page of a run in progress reads results.page.json: one that an earlier write left must not stand in for the results of this one."""
    document = json.loads((made / "cohort" / "results.json").read_text(encoding="utf-8"))
    results.write(document, tmp_path)
    assert (tmp_path / "results.page.json").exists()
    odd = copy.deepcopy(document)
    next(each for each in odd["transfers"] if each.get("flags"))["flags"][0]["weight"] = 3
    results.write(odd, tmp_path)
    assert not (tmp_path / "results.page.json").exists()
    assert json.loads((tmp_path / "results.json").read_text(encoding="utf-8")) == odd


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_page_reads_the_packed_form_as_the_document_it_was_made_from():
    done = subprocess.run(["node", str(ROOT / "tools" / "check-pack.mjs"), str(REAL)], capture_output=True, text=True, env={**os.environ, "PYTHON": sys.executable}, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
@pytest.mark.parametrize("scene", list(GENERATOR.SCENES))
def test_the_page_reads_every_made_up_document_as_the_document_it_was_made_from(made, scene):
    done = subprocess.run(["node", str(ROOT / "tools" / "check-pack.mjs"), str(made / scene / "results.json")], capture_output=True, text=True, env={**os.environ, "PYTHON": sys.executable}, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr


def new_rule_document():
    return pack.unpack(json.loads(gzip.decompress(NEW_RULE.read_bytes())))


def test_what_the_engines_new_rule_writes_comes_back_from_the_packed_form():
    """`held` and `counted_pairs` are on some insertions only (sparse columns), and the cautions short_overhang (as it is said now), short_mates and donor_absent are words with numbers in them."""
    document = new_rule_document()
    assert sum(bool(each.get("held")) for each in document["transfers"]) == 98 and any("counted_pairs" in each for each in document["transfers"])
    assert {"short_overhang", "short_mates", "donor_absent"} <= {flag["code"] for each in document["transfers"] for flag in each["flags"]}
    packed = pack.pack(document)
    assert "pack" in packed and {"held", "counted_pairs"} <= set(packed["pack"]["transfers"]["k"])
    assert pack.unpack(json.loads(json.dumps(packed))) == as_packed(document)


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_page_reads_what_the_engines_new_rule_writes_as_it_was_written(tmp_path):
    path = tmp_path / "results.json"
    path.write_text(json.dumps(new_rule_document()), encoding="utf-8")
    done = subprocess.run(["node", str(ROOT / "tools" / "check-pack.mjs"), str(path)], capture_output=True, text=True, env={**os.environ, "PYTHON": sys.executable}, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr


def test_numbered_read_keeps_non_ascii_digits_as_string():
    detail = [[0, "S1.\u0661", [[100, 150, 0, 0, "+"]], [[1, 50, 0, 0, "+"]], 2]]
    packed = pack.numbered_read(detail, "S1", 90)
    assert packed[0][1] == "S1.\u0661"
    assert pack.named_read(packed, "S1", 90)[0][1] == "S1.\u0661"


def test_l1_12b_five_tier_and_legacy_four_tier_both_elide_tier_label():
    from wallaby.rank import LABELS as RANK_LABELS, legend

    doc5 = {
        "version": 3,
        "meta": {"tier_schema": 5, "tiers": legend()},
        "samples": [{"name": "S1"}],
        "loci": [{"key": "S1:1", "sample": "S1", "id": 1, "chr": "chr1", "start": 100, "stop": 200, "breakpoints": []}],
        "transfers": [
            {"id": i, "rank": i, "tier": t, "tier_label": RANK_LABELS[t], "chr": "chr1", "start": 100, "stop": 200,
             "samples": ["S1"], "loci": ["S1:1"], "breakpoint": None}
            for i, t in enumerate((1, 2, 3, 4, 5), 1)
        ],
    }
    p5 = pack.pack(doc5)
    assert "tier_label" in p5["pack"]["transfers"]["follows"]
    assert "tier_label" not in p5["pack"]["transfers"]["k"]
    assert pack.unpack(json.loads(json.dumps(p5))) == doc5

    doc4 = json.loads(REAL.read_text(encoding="utf-8"))
    p4 = pack.pack(doc4)
    assert "tier_label" in p4["pack"]["transfers"]["follows"]
    assert pack.unpack(json.loads(json.dumps(p4))) == as_packed(doc4)


def test_l8_17_same_as_locus_key_presence_and_weakref_cache_releases_memory():
    import gc

    # 1. Key absent on locus (default None) vs explicitly present as None on by_sample entry must NOT be conflated
    doc = {
        "version": 3, "meta": {}, "samples": [{"name": "S1"}],
        "loci": [{"key": "S1:1", "sample": "S1", "id": 1, "chr": "chr1", "start": 100, "stop": 200,
                  "reads": 5, "fragments": 5, "split": 3, "discordant": 2, "score": 10.0, "breakpoints": []}],
        "transfers": [{"id": 1, "chr": "chr1", "start": 100, "stop": 200, "samples": ["S1"], "loci": ["S1:1"],
                       "breakpoint": None,
                       "by_sample": [{"sample": "S1", "locus": "S1:1", "tier": 2, "reads": 5, "fragments": 5,
                                      "split": 3, "discordant": 2, "score": 10.0, "confidence": None, "breakpoint": None}]}],
    }
    packed = pack.pack(doc)
    assert pack.unpack(json.loads(json.dumps(packed))) == doc

    # 2. _last holds zero strong references once caller drops packed dict
    doc2 = json.loads(REAL.read_text(encoding="utf-8"))
    p2 = pack.pack(doc2)
    assert pack._last[1] is not None and pack._last[1]() is p2
    del p2
    gc.collect()
    assert pack._last[1] is None


def test_l10_3_and_l10_6_lossless_columnar_empty_donor_depth_and_check_pack(tmp_path):
    contigs = [
        {"name": f"D{i}", "label": f"Donor {i}", "kind": "foreign_euk_te", "length": 1000 + i}
        for i in range(60)
    ]
    # Interleaved empty-mean and non-empty-mean contigs, including:
    # - strong == 0 (most common) and strong != 0
    # - length mismatch vs doc.donor.contigs
    # - contig pruned from doc.donor.contigs (string fallback)
    # - both legacy (with top-level mean) and L10-6 multi-contig (without top-level mean)
    s1_contigs = [
        {"name": "D0", "length": 1000, "reads": 2, "strong": 0, "mean": []},
        {"name": "D2", "length": 1002, "reads": 40, "strong": 38, "mean": [1.5, 2.25]},
        {"name": "D5", "length": 1005, "reads": 4, "strong": 3, "mean": []},
        {"name": "D10", "length": 9999, "reads": 1, "strong": 0, "mean": []},  # length differs from donor.contigs
        {"name": "PRUNED_X", "length": 777, "reads": 3, "strong": 2, "mean": []},  # absent from donor.contigs
        {"name": "D59", "length": 1059, "reads": 50, "strong": 50, "mean": [0.5]},
    ]
    s2_contigs = [
        {"name": "D1", "length": 1001, "reads": 5, "strong": 0, "mean": []},
        {"name": "D3", "length": 1003, "reads": 12, "strong": 12, "mean": [3.0]},
    ]
    doc = {
        "version": 3,
        "meta": {},
        "donor": {"name": "screen_v5", "length": 60000, "contigs": contigs, "genes": []},
        "samples": [
            {"name": "S_LEGACY", "donor_depth": {"bin": 100, "mean": [1.5, 2.25, 0.5], "contigs": s1_contigs}},
            {"name": "S_L10_6", "donor_depth": {"bin": 100, "contigs": s2_contigs}},
            {"name": "S_SINGLE", "donor_depth": {"bin": 100, "mean": [4.0], "contigs": [{"name": "D0", "length": 1000, "reads": 8, "strong": 8, "mean": [4.0]}]}},
        ],
        "loci": [{"key": "S_LEGACY:1", "sample": "S_LEGACY", "id": 1, "chr": "chr1", "start": 100, "stop": 200, "breakpoints": []}],
        "transfers": [{"id": 1, "chr": "chr1", "start": 100, "stop": 200, "samples": ["S_LEGACY"], "loci": ["S_LEGACY:1"], "breakpoint": None}],
    }
    packed = pack.pack(doc)
    p_s1 = packed["samples"][0]["donor_depth"]
    p_s2 = packed["samples"][1]["donor_depth"]
    assert "empty" in p_s1 and len(p_s1["contigs"]) == 2 and p_s1["empty"]["p"] == [1, 5]
    assert "PRUNED_X" in p_s1["empty"]["n"] and "mean" not in p_s1
    assert "empty" in p_s2 and "mean" not in p_s2 and "mean_of_contigs" not in packed["samples"][1]
    assert pack.unpack(json.loads(json.dumps(packed))) == doc

    # Verify JS 05-pack.js inflate() matches 100% losslessly via check-pack.mjs
    if shutil.which("node"):
        path = tmp_path / "l10_3.json"
        path.write_text(json.dumps(doc), encoding="utf-8")
        done = subprocess.run(["node", str(ROOT / "tools" / "check-pack.mjs"), str(path)], capture_output=True, text=True, env={**os.environ, "PYTHON": sys.executable}, cwd=ROOT)
        assert done.returncode == 0, done.stdout + done.stderr


