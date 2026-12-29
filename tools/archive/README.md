# Archived Historical Builders

One-off dataset, queue, and earlier donor-panel builders kept for provenance and tests.
Active runs use `datasets/lgt_ageing.toml`, `datasets/queue_lgt/`, and `tools/build_screen_v5.py`.

| Script | Original Role | Notes |
| --- | --- | --- |
| `build_screen_v3.py` | Earlier `screen_v3` donor panel builder | Helper functions are still imported by `tools/build_screen_v5.py` |
| `build_phage_is_addon.py` | Phage + IS composite add-on builder | Superseded by `screen_v5`; tested by `tests/test_addon_cohorts.py`, `tests/test_round5_tools.py` |
| `build_cohort_5000.py` | Legacy 5,000-WGS cohort builder | Superseded by `tools/build_lgt_cohort.py`; tested by `tests/test_round6_tools.py` |
| `find_te_cohort.py` | Legacy `transposon_hgt_300` cohort finder | Helper functions imported by `build_cohort_5000.py` |
| `build_addon_cohorts.py` | Clonal/long-read add-on cohort builder | Tested by `tests/test_addon_cohorts.py`, `tests/test_round6_tools.py` |
| `fetch_dfam_nonhuman.py` | Early Dfam non-human family fetcher | Superseded by `build_screen_v5.py` |
| `find_wgs.py` | Endless ENA viral WGS queue filler | Optional fallback when `keep-going.ps1` runs without `-StopWhenEmpty` |
| `make_queue.py` | Batch queue writer | Helper functions imported by `find_wgs.py`; tested by `tests/test_round6_tools.py` |
