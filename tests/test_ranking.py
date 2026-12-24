"""Checks the order that the page's own checks give the putative insertions (wallaby/site/js/13-checks.js), on a slim copy of real results: the 200 insertions that the
engine ranked first in 42 samples (tests/fixtures/make_top200.py). The page's modules run under Node (tools/rank-table.mjs), so these tests need it."""
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wallaby import pack  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "top200_results.json.gz"
needs_node = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")


def ranked(*more):
    done = subprocess.run(["node", str(ROOT / "tools" / "rank-table.mjs"), str(FIXTURE), *more], capture_output=True, text=True, cwd=ROOT)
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
