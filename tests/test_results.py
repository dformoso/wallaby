"""Checks what results.py chooses to keep for the page: which places keep the read pairs behind them."""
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
