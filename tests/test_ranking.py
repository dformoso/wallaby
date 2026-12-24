"""Checks the order that the page's own checks give the putative insertions (wallaby/site/js/13-checks.js), on slim copies of real results: the 200 insertions that the engine
ranked first in 42 samples (tests/fixtures/make_top200.py), and the same run as the engine ranks it since its tier rule of 2026-12-25 (tests/fixtures/make_new_rule_results.py:
the calls of the first two levels, those that its checks lowered, a few more). The page's modules run under Node (tools/rank-table.mjs), so most of these tests need it."""
import gzip
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wallaby import pack  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "top200_results.json.gz"  # real results ranked by the engine before its tier rule of 2026-12-25
NEW_RULE = ROOT / "tests" / "fixtures" / "new_rule_results.json.gz"  # the same run as the engine ranks it since (tests/fixtures/make_new_rule_results.py)
OLD_ORDER = ROOT / "tests" / "fixtures" / "old_document_order.json"  # what the page gave the first before it learned that rule
needs_node = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")


def ranked(*more, fixture=FIXTURE):
    done = subprocess.run(["node", str(ROOT / "tools" / "rank-table.mjs"), str(fixture), *more], capture_output=True, text=True, cwd=ROOT)
    return done


def test_the_slim_fixture_is_the_first_200_insertions_of_real_results_as_a_page_carries_them():
    held = json.loads(gzip.decompress(FIXTURE.read_bytes()))
    assert "pack" in held and FIXTURE.stat().st_size < 400_000
    document = pack.unpack(held)
    assert [each["rank"] for each in document["transfers"]] == list(range(1, 201))
    assert {key for each in document["transfers"] for key in each["loci"]} == {each["key"] for each in document["loci"]}
    assert all(len(each["detail"]) <= 60 for each in document["loci"]) and any(each["detail"] for each in document["loci"])


@needs_node
def test_the_known_sites_are_in_the_first_15_and_the_pile_ups_are_not_in_the_first_10():
    done = ranked("--accept")
    assert done.returncode == 0, done.stdout + done.stderr
    assert json.loads(done.stdout)["problems"] == []


@needs_node
def test_each_check_fails_for_the_insertions_that_it_is_about():
    found = {each["id"]: each for each in json.loads(ranked("--json").stdout)}
    assert found[1242]["fingerprint"] == "++++++++*" and found[1242]["place"] == 1, "an HIV-1 join read through at the end of its LTR, with both ends, is first"
    assert found[16023]["states"]["clean"] == "fail" and "mitochondrial" in found[16023]["cautions"], "a place on the mitochondrial genome"
    assert found[6770]["states"]["reach"] == "fail" and "short_donor_overhang" in found[6770]["cautions"], "best join reach [123, 24] against 35"
    assert found[1715]["states"]["joined"] == "fail" and found[1715]["states"]["pairs"] == "fail" and "recurs_like_repeat" in found[1715]["cautions"] and "pairs_one_stretch" in found[1715]["cautions"], \
        "pairs on one 20-base stretch of the donor, at one place in 13 samples, no join read through"
    assert found[2566]["states"]["joined"] == "fail", "no split read"
    assert all(found[each]["place"] > 20 for each in (1715, 2566, 6770, 16023)), "none of them is among the first insertions"


@needs_node
def test_a_call_without_stored_reads_is_never_above_one_with_reads_and_the_engine_order_stays_a_choice():
    rows = json.loads(ranked("--json").stdout)
    assert [each["reads"] for each in rows] == sorted((each["reads"] for each in rows), reverse=True), "reads first"
    assert [each["place"] for each in rows] == list(range(1, len(rows) + 1))
    assert any(each["engine"] != each["place"] for each in rows) and {each["engine"] for each in rows} == set(range(1, 201))


# ---------- Results made with the engine's tier rule of 2026-12-25: the page owes it the cautions, the check of the donor, and a way to the calls that it held back ----------

def new_rule_document():
    return pack.unpack(json.loads(gzip.decompress(NEW_RULE.read_bytes())))


def test_the_new_rule_fixture_is_the_real_run_as_the_engine_ranks_it_now():
    document = new_rule_document()
    rows = document["transfers"]
    assert NEW_RULE.stat().st_size < 300_000
    assert sum(each["tier"] <= 2 for each in rows) == 44 and sum(each["tier"] == 1 for each in rows) == 29, "the engine's 44 confirmed and probable calls, 29 of them confirmed"
    held = [each for each in rows if each.get("held")]
    assert len(held) == 98 and {each["tier"] for each in held} == {3} and {each["held"] for each in held} <= {1, 2}, "98 calls that the checks lowered to possible"
    causes = {"short_overhang", "short_mates", "donor_absent"}
    assert all(causes & {flag["code"] for flag in each["flags"]} for each in held), "each says which check lowered it"
    assert all(each["counted_pairs"] <= each["discordant"] for each in rows if "counted_pairs" in each)
    assert {each["id"] for each in held} >= {16023, 6770, 1715, 2566}, "the places of the real run that the checks lowered"
    assert all(loci["detail"] for each in held for loci in document["loci"] if loci["key"] in each["loci"]), "a held call keeps its reads"
    from wallaby.loci import Calling
    from wallaby.rank import legend
    assert document["meta"]["tiers"] == legend(Calling(**document["meta"]["calling"])), "its legend of the tiers is the engine's"


def test_the_page_knows_a_document_of_the_new_rule_by_the_words_of_its_legend_and_not_an_older_one():
    """The page cannot ask an older document for what only the new engine knows, so it tells them apart by the legend of the tiers (13-checks.js, NEW_TIER_RULE). This holds the words
    of the page to the words of the engine."""
    from wallaby.loci import Calling
    from wallaby.rank import legend
    code = (ROOT / "wallaby" / "site" / "js" / "13-checks.js").read_text(encoding="utf-8")
    marker = re.compile(re.search(r"const NEW_TIER_RULE = /(.+)/;", code)[1])
    now = legend(Calling())
    assert marker.search(now[0]["rule"]) and marker.search(now[1]["rule"]), "the engine's legend of the first two tiers has the words that the page looks for"
    before = pack.unpack(json.loads(gzip.decompress(FIXTURE.read_bytes())))["meta"]["tiers"]
    assert not any(marker.search(each["rule"]) for each in before), "the legend of the engine before the rule does not"


@needs_node
def test_results_of_an_older_engine_are_ranked_and_marked_exactly_as_before():
    """The page gave these 200 insertions this order, these marks and these cautions before it learned the engine's new rule (old_document_order.json). It must give them still."""
    golden = json.loads(OLD_ORDER.read_text(encoding="utf-8"))
    rows = json.loads(ranked("--json").stdout)
    now = [[each["id"], each["place"], each["level"], each["failed"], each["applicable"], each["fingerprint"], int(bool(each["reads"])), ",".join(each["cautions"])] for each in rows]
    assert golden["columns"] == ["id", "place", "level", "failed", "applicable", "fingerprint", "reads", "cautions"] and len(now) == 200
    assert now == golden["rows"]
    assert all(len(each["states"]) == 8 and "donor" not in each["states"] for each in rows), "there is no check of the donor for what the engine did not say: not 'passed', not there"
    assert all(each["held"] == 0 and "held" not in each["cautions"] for each in rows)


@needs_node
def test_what_the_engine_says_of_its_checks_is_held_to_the_page_and_the_default_list_is_the_engines():
    done = ranked("--accept", fixture=NEW_RULE)
    assert done.returncode == 0, done.stdout + done.stderr
    found = json.loads(done.stdout)
    assert found["problems"] == [] and found["default_list"] == 44 and found["held"] == 98
    lists = json.loads(ranked("--lists", fixture=NEW_RULE).stdout)
    assert lists["engine_checks"] is True and len(lists["default"]) == 44
    assert len(lists["held"]) == 98 and lists["held"] == lists["held_old_address"] and lists["possible_held"] == 98, "the filter, in both forms of the address, lists the calls that were held back"
    assert not set(lists["held"]) & set(lists["default"]), "none of them is in the default list"
    assert lists["all"] == len(new_rule_document()["transfers"]) and lists["possible"] >= lists["possible_held"]


@needs_node
def test_a_held_call_is_possible_says_that_it_was_held_back_first_and_fails_the_check_that_the_engine_names():
    found = {each["id"]: each for each in json.loads(ranked("--json", fixture=NEW_RULE).stdout)}
    for each in (16023, 6770, 1715, 2566):
        assert found[each]["held"] in (1, 2) and found[each]["level"] == 3 and found[each]["cautions"][0] == "held", each
    assert found[6770]["held"] == 1 and found[2566]["held"] == 2, "6770 was confirmed by the rule before and 2566 probable"
    assert found[6770]["states"]["reach"] == "fail" and found[6770]["states"]["pairs"] == "fail" and found[6770]["states"]["donor"] == "fail", "it has the three cautions of the engine's checks"
    assert found[2566]["states"]["pairs"] == "fail" and found[2566]["states"]["donor"] == "pass", "short_mates, and the donor is in every sample that shows the place"
    assert found[1715]["states"]["donor"] == "fail" and "donor_absent" in found[1715]["cautions"]
    assert found[1242]["states"]["donor"] == "pass" and found[1242]["fingerprint"] == "+++++++++*" and found[1242]["place"] == 1 and found[1242]["held"] == 0, "a confirmed call passes the engine's checks too"
    assert all(each["place"] > 40 for each in (found[16023], found[6770], found[1715], found[2566])), "none of them is among the first calls"
    assert all(len(each["states"]) == 9 for each in found.values())


@needs_node
def test_among_calls_that_fail_as_many_checks_a_held_call_never_comes_before_one_that_is_not():
    rows = json.loads(ranked("--json", fixture=NEW_RULE).stdout)
    seen = {}
    for each in rows:
        group = (each["reads"], each["resolved"], each["failed"])  # what the order compares before it asks whether a call was held back
        if each["held"]:
            seen.setdefault(group, each["id"])
        else:
            assert group not in seen, f'{each["id"]} is not held back and stands below {seen.get(group)}, which is, and fails as many checks'
    assert any(each["held"] for each in rows) and any(not each["held"] for each in rows)
