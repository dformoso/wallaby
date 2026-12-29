"""Focused Round 5 regression tests for tools/fetch_sample_metadata.py, build_phage_is_addon.py, and build_sentinel_index.py."""
import gzip
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_fetch_metadata_parse_age_years_word_boundaries():
    fm = _load("fetch_sample_metadata", "tools/fetch_sample_metadata.py")
    # False positives must stay in years, not months/hours/days
    assert fm.parse_age_years("30 m") == 30.0
    assert fm.parse_age_years("50 moderate") == 50.0
    assert fm.parse_age_years("50 homozygous") == 50.0
    assert fm.parse_age_years("50", unit="mostly") == 50.0
    assert fm.parse_age_years("50 chronic") == 50.0
    assert fm.parse_age_years("50 birthday") == 50.0
    # Valid units still convert
    assert fm.parse_age_years("24 months") == 2.0
    assert fm.parse_age_years("6", unit="m") == 0.5
    assert fm.parse_age_years("6m") == 0.5
    assert fm.parse_age_years("52 weeks") == 1.0
    assert fm.parse_age_years("365 days") == 1.0
    assert round(fm.parse_age_years("876 hours"), 4) == 0.1
    assert fm.parse_age_years("42 yr") == 42.0
    # Round 8 parity with 10-model.js
    assert fm.parse_age_years("2 to 5 years") == 3.5
    assert round(fm.parse_age_years("1-20 months"), 4) == 0.875
    assert fm.parse_age_years("116") == 116.0
    assert fm.parse_age_years("120") == 120.0
    assert fm.parse_age_years("121") is None
    for bad in ("50f", "50x", "50%", "50kg"):
        assert fm.parse_age_years(bad) is None, bad
    # Round 9 unicode/tab whitespace parity with JS /^\s/
    assert fm.parse_age_years("50\u00a0m") == 50.0
    assert fm.parse_age_years("50\tm") == 50.0
    assert fm.parse_age_years("20-30\u00a0m") == 25.0


def test_build_phage_is_addon_avoids_is_substring():
    bp = _load("build_phage_is_addon", "tools/archive/build_phage_is_addon.py")
    manifest = bp.build_addon_manifest([
        ("phage_p1_lysis", "phage_island", "ACGT" * 20),
        ("phage_IS26_comp", "phage_IS26", "ACGT" * 20),
    ])["entries"]
    assert manifest[0]["kind"] == "virus" and manifest[0]["info"]["Family"] == "transducing phage"
    assert manifest[1]["kind"] == "bacterial_te" and manifest[1]["info"]["Family"] == "phage+IS composite"


def test_build_sentinel_index_reads_gzipped_vectors(tmp_path):
    bs = _load("build_sentinel_index", "tools/build_sentinel_index.py")
    with gzip.open(tmp_path / "vec.fa.gz", "wt", encoding="utf-8") as fh:
        fh.write(">pTest\nACGTACGTACGT\n")
    loaded = bs.load_local_vectors(tmp_path)
    assert loaded == [("pTest", "ACGTACGTACGT")]
