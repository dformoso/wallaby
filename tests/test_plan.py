"""Checks the planner that says when samples are fetched, scanned and deleted."""
import pytest

from wallaby.plan import clock, format_plan, simulate

COMMON = dict(threads=32, scan_threads=8, downloads=2, in_flight=4, scan_cpu_s_per_mpair=40, efficiency=1.0, after_s=0)


def sample(name, gb, pairs=100e6):
    return {"name": name, "gb": gb, "pairs": int(pairs)}


def test_one_sample_is_a_download_then_a_scan():
    plan = simulate([sample("a", 10)], mbit=800, disk_gb=100, **COMMON)  # 10 GB at 0.1 GB/s: 100 s; 100 Mpairs x 40 / 8 threads: 500 s
    row = plan["rows"][0]
    assert row["download_start"] == 0 and row["download_end"] == pytest.approx(100)
    assert row["scan_start"] == pytest.approx(100) and row["scan_end"] == pytest.approx(600)


def test_downloads_share_the_line_and_keep_the_order():
    plan = simulate([sample("a", 10), sample("b", 10)], mbit=800, disk_gb=100, **COMMON)
    ends = [row["download_end"] for row in plan["rows"]]
    assert ends == [pytest.approx(200), pytest.approx(200)]  # the two share 0.1 GB/s, each gets half


def test_a_small_disk_keeps_the_next_sample_waiting_until_a_scan_has_ended():
    plan = simulate([sample("a", 10), sample("b", 10), sample("c", 10)], mbit=8000, disk_gb=15, **COMMON)
    rows = plan["rows"]
    assert rows[1]["download_start"] >= rows[0]["scan_end"] - 1e-6  # 10 + 10 does not fit in 15
    assert rows[2]["download_start"] >= rows[1]["scan_end"] - 1e-6
    assert plan["summary"]["peak_disk_gb"] <= 15 + 1e-6
    assert "disk" in plan["summary"]["limit"]


def test_a_slow_line_is_what_limits_a_run_of_many_small_samples():
    plan = simulate([sample(str(number), 20, pairs=10e6) for number in range(12)], mbit=200, disk_gb=500, **COMMON)
    assert "line" in plan["summary"]["limit"] and plan["summary"]["network_busy_share"] > 0.9


def test_slow_scans_are_what_limits_a_run_on_a_fast_line():
    plan = simulate([sample(str(number), 5, pairs=600e6) for number in range(12)], mbit=10000, disk_gb=500, **COMMON)
    assert "CPU" in plan["summary"]["limit"]


def test_a_sample_bigger_than_the_disk_is_fetched_alone_not_forever():
    plan = simulate([sample("a", 5), sample("big", 50), sample("c", 5)], mbit=8000, disk_gb=20, **COMMON)
    assert all("done" in row for row in plan["rows"])
    assert plan["rows"][1]["download_start"] >= plan["rows"][0]["scan_end"] - 1e-6


def test_the_table_has_a_line_for_each_sample_and_clock_formats_hours():
    plan = simulate([sample("a", 10), sample("b", 5)], mbit=800, disk_gb=100, **COMMON)
    text = format_plan(plan, "assumptions")
    assert text.count("\n") > 6 and "a " in text and "limits the run" in text
    assert clock(3725) == "1:02:05"
