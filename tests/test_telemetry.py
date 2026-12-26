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
