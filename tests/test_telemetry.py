"""Checks how the Windows sampler's file is read."""
import time

from wallaby.telemetry import Telemetry


def telemetry():
    each = Telemetry.__new__(Telemetry)  # without the machine's own readings
    each.host, each._host_offset, each._host_columns = [], 0, None
    each.begun_epoch = time.time() - 10
    each.samples = []
    return each


def test_a_figure_that_cannot_be_read_loses_only_itself(tmp_path):
    now = time.time()
    path = tmp_path / "host.csv"
    path.write_text("epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts\n"
                    f"{now:.1f},40.0,20.00,,,\n"
                    f"{now + 1:.1f},50.0,21.00,12.0,1.50,70.0\n")
    each = telemetry()
    assert each.attach_host(path)
    assert [round(found[1]["host_cpu"]) for found in each.host] == [40, 50]
    assert "gpu" not in each.host[0][1] and each.host[1][1]["gpu"] == 12.0


def test_a_half_written_line_is_read_when_it_is_whole(tmp_path):
    now = time.time()
    path = tmp_path / "host.csv"
    path.write_text("epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts\n" + f"{now:.1f},40.0,20.00,1.0,1.00,5.0\n" + f"{now + 1:.1f},50.0,2")
    each = telemetry()
    each.attach_host(path)
    assert len(each.host) == 1
    with open(path, "a") as file:
        file.write("1.00,3.0,1.00,5.0\n")
    each.attach_host(path)
    assert len(each.host) == 2 and each.host[1][1]["host_memory_gb"] == 21.0


def test_a_restarted_sampler_is_read_from_its_start(tmp_path):
    now = time.time()
    path = tmp_path / "host.csv"
    header = "epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts\n"
    path.write_text(header + "".join(f"{now + number:.1f},10.0,5.00,0.0,1.00,3.0\n" for number in range(5)))
    each = telemetry()
    each.attach_host(path)
    path.write_text(header + f"{now + 9:.1f},99.0,5.00,0.0,1.00,3.0\n")
    each.attach_host(path)
    assert each.host[-1][1]["host_cpu"] == 99.0


def test_a_summary_without_graphics_readings_still_gives_the_cpu(tmp_path):
    now = time.time()
    path = tmp_path / "host.csv"
    path.write_text("epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts\n" + "".join(f"{now + number:.1f},60.0,8.00,,,\n" for number in range(4)))
    each = telemetry()
    each.attach_host(path)
    each.samples = [{"t": number + 10.0, "cpu": 50.0, "cores": [50], "memory_gb": 4.0, "read_mb_s": 0.0, "write_mb_s": 0.0}
                    for number in range(4)]
    summary = each.summary()
    assert summary["host_cpu_mean"] == 60.0 and "gpu_mean" not in summary


def test_down_mbps_sampling_summary_and_series(monkeypatch):
    from types import SimpleNamespace
    from wallaby import telemetry as tel_mod

    state = {"rx": 1_000_000, "lo": 50_000_000}
    monkeypatch.setattr(tel_mod.psutil, "cpu_percent", lambda percpu=True: [25.0, 75.0])
    monkeypatch.setattr(tel_mod.psutil, "virtual_memory", lambda: SimpleNamespace(total=16_000_000_000, available=12_000_000_000))
    monkeypatch.setattr(tel_mod.psutil, "disk_io_counters", lambda: SimpleNamespace(read_bytes=0, write_bytes=0))
    monkeypatch.setattr(
        tel_mod.psutil,
        "net_io_counters",
        lambda pernic=True: {
            "lo": SimpleNamespace(bytes_recv=state["lo"]),
            "eth0": SimpleNamespace(bytes_recv=state["rx"]),
        },
    )
    each = telemetry()
    each.gpu = None
    each._io = SimpleNamespace(read_bytes=0, write_bytes=0)
    r0 = each.sample(1.0, 0.0)
    assert r0["down_mbps"] == 0.0
    state["rx"] += 5_000_000  # 40 Mbps over 1 s
    state["lo"] += 100_000_000  # loopback must be ignored
    r1 = each.sample(1.0, 1.0)
    assert r1["down_mbps"] == 40.0
    state["rx"] += 2_500_000  # 10 Mbps over 2 s
    r2 = each.sample(2.0, 3.0)
    assert r2["down_mbps"] == 10.0
    each.samples = [r0, r1, r2]
    summary = each.summary()
    assert summary["down_mbps_now"] == 10.0
    assert summary["down_mbps_peak"] == 40.0
    assert summary["down_mbps_mean"] == 16.7
    thinned = each.series(points=1)
    assert len(thinned) == 1 and thinned[0]["down_mbps"] == 16.7


def test_summary_p95_interpolates_and_series_unions_partial_keys():
    each = telemetry()
    each.samples = [
        {"t": 0.0, "cpu": 10.0, "memory_gb": 2.0, "read_mb_s": 0.0, "write_mb_s": 0.0, "cores": [10]},
        {"t": 10.0, "cpu": 20.0, "memory_gb": 2.0, "read_mb_s": 0.0, "write_mb_s": 0.0, "cores": [20]},
    ]
    each.host = [(each.begun_epoch, {"gpu": 50.0})]
    s = each.summary()
    assert s["cpu_p95"] == 19.5
    assert s["gpu_mean"] == 50.0
    thinned = each.series(points=1)
    assert thinned[0]["gpu"] == 50.0


def test_wallaby_cgroup_and_gpu_stat_actuals(tmp_path, monkeypatch):
    import json
    import os
    from types import SimpleNamespace
    from wallaby import telemetry as tel_mod

    cg = tmp_path / "cg"
    cg.mkdir()
    (cg / "cpu.stat").write_text("usage_usec 10000000\nuser_usec 9000000\n", encoding="utf-8")
    (cg / "memory.stat").write_text("anon 12000000000\nshmem 1500000000\nfile 9000000000\n", encoding="utf-8")
    (cg / "io.stat").write_text("8:48 rbytes=50000000 wbytes=20000000 rios=10 wios=5\n", encoding="utf-8")
    gstat = tmp_path / "wallaby_gpu.json"
    gstat.write_text(json.dumps({"pid": os.getpid(), "ts": time.time(), "vram_gb": 6.45, "busy_s": 1.0}), encoding="utf-8")

    # Host psutil figures intentionally differ from cgroup actuals!
    monkeypatch.setattr(tel_mod.psutil, "cpu_percent", lambda percpu=True: [99.0, 99.0])
    monkeypatch.setattr(tel_mod.psutil, "virtual_memory", lambda: SimpleNamespace(total=64_000_000_000, available=20_000_000_000))
    monkeypatch.setattr(tel_mod.psutil, "disk_io_counters", lambda: SimpleNamespace(read_bytes=999_000_000, write_bytes=999_000_000))
    monkeypatch.setattr(tel_mod.psutil, "net_io_counters", lambda pernic=True: {})

    t = tel_mod.Telemetry.__new__(tel_mod.Telemetry)
    t.host, t._host_offset, t._host_columns = [], 0, None
    t.begun_epoch = time.time() - 10
    t.samples = []
    t.gpu = object()
    t.cgroup_root = cg
    t.gpu_stat_path = gstat
    t._cg_cpu_usec = 8_000_000  # +2.0s CPU over 2.0s wall & 2 cores = 50.0%
    t._cg_io = (30_000_000, 10_000_000)  # +20 MB r, +10 MB w over 2.0s = 10.0 / 5.0 MB/s
    t._io = SimpleNamespace(read_bytes=0, write_bytes=0)
    t._gpu_busy = (os.getpid(), 0.2)  # +0.8s GPU busy over 2.0s = 40.0%

    r1 = t.sample(2.0, 2.0)
    assert r1["cpu"] == 50.0
    assert r1["memory_gb"] == 13.5  # anon + shmem only, excludes page cache and host psutil
    assert r1["read_mb_s"] == 10.0 and r1["write_mb_s"] == 5.0
    assert r1["gpu"] == 40.0 and r1["gpu_memory_gb"] == 6.45

    # Windows host.csv must NOT overwrite Wallaby's own gpu / gpu_memory_gb
    t.samples = [r1]
    t.host = [(t.begun_epoch + 2.0, {"host_cpu": 88.0, "host_memory_gb": 51.0, "gpu": 7.0, "gpu_memory_gb": 4.3})]
    m = t.merged()
    assert m[0]["gpu"] == 40.0 and m[0]["gpu_memory_gb"] == 6.45
    assert m[0]["host_cpu"] == 88.0 and m[0]["host_memory_gb"] == 51.0

    # Summary includes memory_mean_gb and computes GPU stats even without host.csv
    t.host = []
    s = t.summary()
    assert s["memory_mean_gb"] == 13.5
    assert s["gpu_mean"] == 40.0 and s["gpu_peak"] == 40.0 and s["gpu_memory_peak_gb"] == 6.45

    # Dead PID / missing stat file reports Wallaby GPU idle (0.0, 0.0)
    gstat.write_text(json.dumps({"pid": 999999999, "ts": time.time(), "vram_gb": 8.0, "busy_s": 5.0}), encoding="utf-8")
    r2 = t.sample(1.0, 3.0)
    assert r2["gpu"] == 0.0 and r2["gpu_memory_gb"] == 0.0
