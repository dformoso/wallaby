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
