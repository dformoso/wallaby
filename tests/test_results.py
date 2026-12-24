"""Checks what results.py chooses to keep for the page: which places keep the read pairs behind them."""
import importlib.util
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from wallaby.results import keep_reads  # noqa: E402


def places(*names):
    """Loci in the order of their score, strongest first, each with one read pair."""
    return [{"key": name, "detail": [[0, f"read of {name}", [], [], 2]]} for name in names]


def kept(loci):
    return [each["key"] for each in loci if each["detail"]]


def test_the_places_of_the_surest_insertions_keep_their_reads_first():
    """By score alone the pile-ups of a noisy sample would take all the room."""
    loci = places("noise 1", "noise 2", "noise 3", "confirmed", "possible")
    transfers = [{"rank": 2, "tier": 3, "loci": ["possible"]}, {"rank": 1, "tier": 1, "loci": ["confirmed"]}]
    keep_reads(loci, transfers, most=3)
    assert kept(loci) == ["noise 1", "confirmed", "possible"]


def test_confirmed_and_probable_insertions_keep_theirs_even_beyond_the_limit():
    loci = places("a", "b", "c", "d")
    keep_reads(loci, [{"rank": 1, "tier": 1, "loci": ["b", "c"]}, {"rank": 2, "tier": 2, "loci": ["d"]}], most=1)
    assert kept(loci) == ["b", "c", "d"]


def test_places_that_never_had_reads_take_no_room():
    loci = places("a", "b", "c")
    loci[0]["detail"] = []
    keep_reads(loci, [], most=2)
    assert kept(loci) == ["b", "c"]


def test_everything_is_kept_when_there_is_room():
    loci = places("a", "b")
    keep_reads(loci, [{"rank": 1, "tier": 4, "loci": ["b"]}])
    assert kept(loci) == ["a", "b"]


def test_an_insertion_that_the_checks_lowered_keeps_its_reads_so_that_the_reader_can_see_why():
    loci = places("noise 1", "possible", "held")
    transfers = [{"rank": 1, "tier": 3, "loci": ["possible"]}, {"rank": 2, "tier": 3, "held": 2, "loci": ["held"]}]
    keep_reads(loci, transfers, most=1)
    assert kept(loci) == ["held"]  # it ranks below another possible insertion and below a pile-up of noise, and it still keeps its reads


def test_a_run_whose_only_sample_has_no_reads_of_the_donor_holds_every_insertion_back_and_keeps_their_reads(monkeypatch):
    """`assemble` hands the ranking the reads of each donor in each sample (`noise["strong"]`): in a made-up run, with the donor taken out of its one sample."""
    spec = importlib.util.spec_from_file_location("make_fixture", Path(__file__).resolve().parents[1] / "tools" / "make_fixture.py")
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    made = generator.result_of

    def without_donor(*arguments, **more):
        found = made(*arguments, **more)
        for each in found["donor_depth"]["contigs"]:
            each["reads"] = 0
        return found

    monkeypatch.setattr(generator, "result_of", without_donor)
    document = generator.SCENES["single"](random.Random("single 1"))
    held = [each for each in document["transfers"] if each.get("held")]
    assert held and all(each["tier"] == 3 and each["held"] in (1, 2) for each in held)
    assert all(any(flag["code"] == "donor_absent" for flag in each["flags"]) for each in held)
    assert document["cohort"]["by_tier"]["1"] == 0 and document["cohort"]["by_tier"]["2"] == 0
    loci = {each["key"]: each for each in document["loci"]}
    assert all(loci[key]["detail"] for each in held for key in each["loci"])  # the reader can still see the reads behind a call that was held back
