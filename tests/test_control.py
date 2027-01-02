"""Unit tests for tools/wallaby_control.py (Workstream 1) and cli.py TelemetryHistory (Workstream 2).

All tests use an isolated temp directory and a mocked SystemBridge so live Docker containers
and live host PowerShell daemons are never touched.
"""
from __future__ import annotations

import datetime as dt
import http.client
import importlib.util
import json
import os
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_control_module():
    path = REPO_ROOT / "tools" / "wallaby_control.py"
    spec = importlib.util.spec_from_file_location("wallaby_control", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    sys.modules["wallaby_control"] = mod
    spec.loader.exec_module(mod)
    return mod


wc = _load_control_module()


class FakeBridge:
    def __init__(self):
        self.containers = [
            {"id": "aaa111", "name": "wallaby-engine-run-1234", "state": "running", "status": "Up 10m"},
            {"id": "bbb222", "name": "wallaby-static", "state": "running", "status": "Up 2d"},
            {"id": "ccc333", "name": "unrelated-rollie-app", "state": "running", "status": "Up 5d"},
            {"id": "ddd444", "name": "wallaby-longread-dl", "state": "running", "status": "Up 5m"},
        ]
        self.processes: dict[int, str] = {
            1001: "powershell -File tools\\keep-going.ps1 -Run -Dataset lgt_ageing",
            1002: "powershell -File tools\\watch_archive.ps1 -Watch",
            1003: "powershell -File tools\\run_longread_cohort.ps1 -NightOnly",
            1004: "powershell -File tools\\bandwidth-schedule.ps1 -Run",
            9999: "python3 rollie_v2_worker.py",
        }
        self.docker_calls: list[tuple[str, str]] = []
        self.stopped_pids: list[int] = []
        self.spawned: list[list[str]] = []
        self._next_pid = 2000

    def list_containers(self):
        return [dict(c) for c in self.containers]

    def docker_action(self, action, cid, timeout=45.0):
        self.docker_calls.append((action, cid))
        for c in list(self.containers):
            if c["id"] == cid:
                if action == "pause":
                    c["state"] = "paused"
                elif action == "unpause":
                    c["state"] = "running"
                elif action == "stop":
                    self.containers.remove(c)
                return True, ""
        return False, "not found"

    def get_process_cmdlines(self, pids):
        return {pid: self.processes[pid] for pid in pids if pid in self.processes}

    def stop_pid(self, pid):
        self.stopped_pids.append(pid)
        self.processes.pop(pid, None)
        return True

    def spawn_daemon(self, ps_args):
        self.spawned.append(list(ps_args))
        self._next_pid += 1
        pid = self._next_pid
        self.processes[pid] = "powershell " + " ".join(ps_args)
        return pid


def _seed_pid_files(repo: Path, mapping: dict[str, int]):
    for name, pid in mapping.items():
        p = repo / wc.DAEMON_SPECS[name]["pid_file"]
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"{pid}\n", encoding="ascii")


def _http_req(port: int, method: str, path: str, headers: dict[str, str] | None = None, body: str = ""):
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
    try:
        conn.request(method, path, body=body.encode("utf-8") if body else None, headers=headers or {})
        resp = conn.getresponse()
        raw = resp.read().decode("utf-8")
        return resp.status, dict(resp.getheaders()), json.loads(raw) if raw else None
    finally:
        conn.close()


def test_control_pause_resume_stop_restart_and_safety(tmp_path):
    bridge = FakeBridge()
    _seed_pid_files(tmp_path, {
        "keep_going": 1001,
        "watch_archive": 1002,
        "bandwidth_schedule": 1004,
    })
    clock = [dt.datetime(2026, 12, 29, 14, 0, 0)]  # daytime 14:00
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: clock[0])

    # Initial status: running, scheduled mode, wallaby-static and unrelated containers excluded
    st0 = engine.status()
    assert st0["state"] == "running"
    assert st0["bandwidth_mode"] == "scheduled"
    assert [c["name"] for c in st0["containers"]] == ["wallaby-engine-run-1234"]
    assert all(v["alive"] for v in st0["daemons"].values())

    # Pause: writes .paused, pauses ONLY wallaby-engine-run* (never wallaby-static or unrelated)
    p = engine.pause()
    assert p["ok"] is True
    assert p["state"] == "paused"
    assert (tmp_path / "outputs" / ".paused").exists()
    assert bridge.docker_calls == [("pause", "aaa111")]
    assert any(c["id"] == "bbb222" and c["state"] == "running" for c in bridge.containers)
    assert any(c["id"] == "ccc333" and c["state"] == "running" for c in bridge.containers)

    # Resume from pause: removes .paused, unpauses engine container, does not respawn alive daemons
    r1 = engine.resume()
    assert r1["ok"] is True
    assert r1["state"] == "running"
    assert not (tmp_path / "outputs" / ".paused").exists()
    assert ("unpause", "aaa111") in bridge.docker_calls
    assert bridge.spawned == []

    # Verify PID command-line protection: if keep-going.pid points to Rollie v2 (9999), NEVER stop it!
    _seed_pid_files(tmp_path, {"keep_going": 9999})
    st_hijack = engine.status()
    assert st_hijack["daemons"]["keep_going"]["alive"] is False
    assert st_hijack["daemons"]["keep_going"]["pid"] is None

    # Restore valid PID and test Stop (also pause first to ensure unpause-before-stop works)
    _seed_pid_files(tmp_path, {"keep_going": 1001})
    engine.pause()
    bridge.docker_calls.clear()
    s = engine.stop()
    assert s["ok"] is True
    assert s["state"] == "stopped"
    assert (tmp_path / "outputs" / ".stopped").exists()
    assert not (tmp_path / "outputs" / ".paused").exists()
    assert sorted(bridge.stopped_pids) == [1001, 1002, 1004]
    assert 9999 not in bridge.stopped_pids
    assert 9999 in bridge.processes
    # Engine container unpaused+stopped, longread-dl stopped, wallaby-static & unrelated untouched
    assert ("unpause", "aaa111") in bridge.docker_calls
    assert ("stop", "aaa111") in bridge.docker_calls
    assert ("stop", "ddd444") in bridge.docker_calls
    remaining = {c["id"] for c in bridge.containers}
    assert remaining == {"bbb222", "ccc333"}

    # Pause while already stopped is a safe no-op
    p2 = engine.pause()
    assert p2["state"] == "stopped"
    assert p2["changed"] is False
    assert not (tmp_path / "outputs" / ".paused").exists()

    # Restart from full stop: clears .stopped, spawns exact 3 unified lgt_ageing daemons
    r2 = engine.resume()
    assert r2["ok"] is True
    assert r2["from_stopped"] is True
    assert not (tmp_path / "outputs" / ".stopped").exists()
    assert len(bridge.spawned) == 3
    flat = " | ".join(" ".join(args) for args in bridge.spawned)
    assert "-Dataset lgt_ageing" in flat
    assert "-QueueDir datasets\\queue_lgt" in flat
    assert "-ArchiveMount D:\\wallaby_archive" in flat
    assert "-OutRoot outputs\\lgt_ageing" in flat
    assert "run_longread_cohort.ps1" not in flat
    assert "-DayMbps 50" in flat
    assert wc.STOPPABLE_CONTAINER_RE.match("wallaby-longread-scan")
    assert wc.STOPPABLE_CONTAINER_RE.match("wallaby-longread-dl")


def test_bandwidth_toggle_immediate_day_and_night(tmp_path):
    bridge = FakeBridge()
    clock = [dt.datetime(2026, 12, 29, 14, 0, 0)]  # daytime 14:00
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: clock[0])

    # Toggle to full_24_7 during daytime -> removes limit file immediately
    lim = tmp_path / "outputs" / ".download_limit_kbps"
    lim.parent.mkdir(parents=True, exist_ok=True)
    lim.write_text("1017\n", encoding="ascii")
    res = engine.set_bandwidth("full_24_7")
    assert res["bandwidth_mode"] == "full_24_7"
    assert res["limit_kbps"] is None
    assert not lim.exists()
    assert (tmp_path / "outputs" / ".bandwidth_mode").read_text(encoding="ascii").strip() == "full_24_7"

    # Toggle back to scheduled during daytime -> immediately writes 1017 KB/s
    res2 = engine.set_bandwidth("scheduled")
    assert res2["bandwidth_mode"] == "scheduled"
    assert res2["limit_kbps"] == 1017
    assert lim.read_text(encoding="ascii").strip() == "1017"

    # Toggle to scheduled during nighttime (23:00) -> immediately removes limit file
    clock[0] = dt.datetime(2026, 12, 29, 23, 0, 0)
    res3 = engine.set_bandwidth("scheduled")
    assert res3["in_night_window"] is True
    assert res3["limit_kbps"] is None
    assert not lim.exists()


def test_dynamic_bandwidth_cap_splits_across_active_downloads(tmp_path):
    import time

    bridge = FakeBridge()
    clock = [dt.datetime(2026, 12, 29, 14, 0, 0)]  # daytime 14:00
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: clock[0])
    status_path = tmp_path / "outputs" / "lgt_ageing" / "out" / "status.json"
    status_path.parent.mkdir(parents=True, exist_ok=True)

    # Missing status.json -> safe fallback to max_downloads (6 -> 1017 KB/s)
    assert wc.active_downloads_from_status(status_path, 6) == 6
    assert engine.set_bandwidth("scheduled")["limit_kbps"] == 1017

    # 2 active reading samples (excluding "waiting for disk") -> 3051 KB/s
    status_path.write_text(
        json.dumps({
            "samples": {
                "R1": {"stage": "reading", "note": "95.0/107.3 GB"},
                "R2": {"stage": "reading", "note": "78.1/120.9 GB"},
                "W1": {"stage": "reading", "note": "waiting for disk"},
                "S1": {"stage": "scanning", "note": "10/50 slices"},
                "D1": {"stage": "done"},
            }
        }),
        encoding="utf-8",
    )
    assert wc.active_downloads_from_status(status_path, 6) == 2
    assert engine.set_bandwidth("scheduled")["limit_kbps"] == 3051

    # 1 active reading sample -> 6103 KB/s
    status_path.write_text(
        json.dumps({"samples": {"R1": {"stage": "reading", "note": "5.0/20.0 GB"}}}),
        encoding="utf-8",
    )
    assert wc.active_downloads_from_status(status_path, 6) == 1
    assert engine.set_bandwidth("scheduled")["limit_kbps"] == 6103

    # Stale status.json (>180s old) -> safe fallback to 6 -> 1017 KB/s
    old = time.time() - 300
    os.utime(status_path, (old, old))
    assert wc.active_downloads_from_status(status_path, 6) == 6
    assert engine.set_bandwidth("scheduled")["limit_kbps"] == 1017


def test_http_server_security_origin_host_methods(tmp_path):
    bridge = FakeBridge()
    _seed_pid_files(tmp_path, {"keep_going": 1001})
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: dt.datetime(2026, 12, 29, 12, 0, 0))
    # Refuses non-loopback bind
    with pytest.raises(ValueError):
        wc.build_server(engine, host="0.0.0.0", port=0)

    server = wc.build_server(engine, host="127.0.0.1", port=0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        # GET /status allowed from localhost:8770 and echoes CORS header
        code, hdrs, body = _http_req(port, "GET", "/api/control/status", {"Origin": "http://127.0.0.1:8770"})
        assert code == 200 and body["state"] == "running"
        assert hdrs.get("Access-Control-Allow-Origin") == "http://127.0.0.1:8770"

        # GET /status rejects evil Origin
        code, _, _ = _http_req(port, "GET", "/api/control/status", {"Origin": "https://evil.example"})
        assert code == 403

        # DNS rebinding Host rejected
        code, _, _ = _http_req(port, "GET", "/api/control/status", {"Host": "evil.example:8771"})
        assert code == 403

        # GET on state-changing endpoint returns 405
        code, _, _ = _http_req(port, "GET", "/api/control/pause", {"Origin": "http://127.0.0.1:8770"})
        assert code == 405

        # POST without Origin rejected (CSRF protection)
        code, _, _ = _http_req(port, "POST", "/api/control/pause", {})
        assert code == 403

        # POST with evil Origin rejected
        code, _, _ = _http_req(port, "POST", "/api/control/pause", {"Origin": "http://evil.example:8770"})
        assert code == 403

        # OPTIONS preflight from allowed Origin succeeds
        code, hdrs, _ = _http_req(port, "OPTIONS", "/api/control/bandwidth", {"Origin": "http://localhost:8770"})
        assert code == 204
        assert hdrs.get("Access-Control-Allow-Origin") == "http://localhost:8770"

        # POST /bandwidth validates mode
        code, _, _ = _http_req(
            port, "POST", "/api/control/bandwidth",
            {"Origin": "http://localhost:8770", "Content-Type": "application/json"},
            body=json.dumps({"mode": "bogus"}),
        )
        assert code == 400

        # Valid POST /bandwidth succeeds
        code, _, body = _http_req(
            port, "POST", "/api/control/bandwidth",
            {"Origin": "http://localhost:8770", "Content-Type": "application/json"},
            body=json.dumps({"mode": "full_24_7"}),
        )
        assert code == 200 and body["bandwidth_mode"] == "full_24_7"
    finally:
        server.shutdown()
        server.server_close()


def test_system_bridge_reads_own_cmdline(tmp_path):
    bridge = wc.SystemBridge(tmp_path)
    cmds = bridge.get_process_cmdlines([os.getpid()])
    assert os.getpid() in cmds
    assert len(cmds[os.getpid()]) > 0


def test_telemetry_history_24h_persistence_and_host_backfill(tmp_path):
    from wallaby import cli

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    now = 1_800_000_000.0

    # 1. Seed older results.json (no history file yet) from 6 hours ago -> bootstrap recovers it
    prior_start = now - 6 * 3600
    prior_doc = {
        "meta": {"dataset": "lgt_ageing", "generated": dt.datetime.fromtimestamp(prior_start + 3600, dt.timezone.utc).isoformat()},
        "run": {
            "started": prior_start,
            "telemetry": [
                {"t": 0.0, "cpu": 40.0, "cores": [40, 40], "memory_gb": 12.0, "down_mbps": 50.0},
                {"t": 1800.0, "cpu": 55.0, "cores": [55, 55], "memory_gb": 14.0, "down_mbps": 48.0},
                {"t": 3600.0, "cpu": 60.0, "cores": [60, 60], "memory_gb": 15.0, "down_mbps": 49.0},
            ],
        },
    }
    (out_dir / "results.json").write_text(json.dumps(prior_doc), encoding="utf-8")

    h1 = cli.TelemetryHistory(out_dir, dataset_name="lgt_ageing")
    assert h1.load(now_epoch=now) == 3

    # 2. Simulate new container with a 50s stall in Telemetry.samples while host.csv kept ticking every 1s
    fake_tel = SimpleNamespace(
        begun_epoch=now - 100.0,
        samples=[
            {"t": 1.0, "cpu": 50.0, "cores": [50, 50], "memory_gb": 16.0, "down_mbps": 200.0, "disk_used_gb": 512.4},
            {"t": 16.0, "cpu": 52.0, "cores": [52, 52], "memory_gb": 16.2, "down_mbps": 205.0, "disk_used_gb": 515.8},
            # 55-second container stall here (16.0 -> 71.0)
            {"t": 71.0, "cpu": 80.0, "cores": [80, 80], "memory_gb": 18.0, "down_mbps": 190.0, "disk_used_gb": 520.2},
            {"t": 86.0, "cpu": 82.0, "cores": [82, 82], "memory_gb": 18.1, "down_mbps": 195.0, "disk_used_gb": 521.0},
        ],
        host=[
            (now - 100.0 + sec, {"host_cpu": 65.0, "gpu": 18.0, "gpu_memory_gb": 7.5})
            for sec in range(0, 90)
        ],
    )
    fake_tel.merged = lambda rows=None: [
        {**r, "host_cpu": 65.0, "gpu": 18.0, "gpu_memory_gb": 7.5}
        for r in (fake_tel.samples if rows is None else rows)
    ]

    added = h1.record(fake_tel, force=True)
    assert added >= 4  # original buckets + host-backfilled buckets across the 55s stall
    stall_filled = [r for r in h1.records if (now - 84.0) < r["ep"] < (now - 29.0)]
    assert len(stall_filled) >= 2
    assert all(r.get("gpu") == 18.0 and r.get("cpu") == 65.0 and r.get("disk_used_gb") == 515.8 for r in stall_filled)

    # 3. Reload in a brand-new TelemetryHistory (simulating next batch container restart) -> full span survives!
    h2 = cli.TelemetryHistory(out_dir, dataset_name="lgt_ageing")
    assert h2.load(now_epoch=now + 60.0) == len(h1.records)
    exported = h2.export()
    assert exported[0]["ep"] == pytest.approx(prior_start, abs=1.0)
    assert exported[-1]["ep"] >= now - 20.0
    assert exported[-1]["disk_used_gb"] == 521.0
    # Entries older than 24h are pruned
    h3 = cli.TelemetryHistory(out_dir, dataset_name="lgt_ageing")
    h3.load(now_epoch=prior_start + 86400.0 + 100.0)
    assert all(r["ep"] >= prior_start + 100.0 for r in h3.records)


def test_l1_7_and_l1_8_stoppable_longread_scan_and_failed_stop_keeps_pid(tmp_path):
    class FailingStopBridge(FakeBridge):
        def __init__(self):
            super().__init__()
            self.containers.append({"id": "eee555", "name": "wallaby-longread-scan", "state": "running", "status": "Up 2m"})
            self.fail_pids = {1002}

        def stop_pid(self, pid):
            if pid in self.fail_pids:
                return False
            return super().stop_pid(pid)

    bridge = FailingStopBridge()
    _seed_pid_files(tmp_path, {"keep_going": 1001, "watch_archive": 1002})
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: dt.datetime(2026, 12, 29, 14, 0, 0))
    res = engine.stop()
    assert res["ok"] is False
    # wallaby-longread-scan is stopped; wallaby-static and unrelated remain untouched
    assert ("stop", "eee555") in bridge.docker_calls
    assert {c["id"] for c in bridge.containers} == {"bbb222", "ccc333"}
    # keep_going stopped -> pid file unlinked; watch_archive failed stop -> pid file KEPT and still alive!
    assert not (tmp_path / wc.DAEMON_SPECS["keep_going"]["pid_file"]).exists()
    assert (tmp_path / wc.DAEMON_SPECS["watch_archive"]["pid_file"]).exists()
    assert res["daemons"]["watch_archive"]["alive"] is True
    # resume() must NOT spawn a duplicate watch_archive while it is still alive
    r = engine.resume()
    assert "watch_archive" not in r["started_daemons"]
    assert "keep_going" in r["started_daemons"]


def test_l3_9_control_handles_archive_and_longread_scan_containers(tmp_path):
    bridge = FakeBridge()
    bridge.containers.extend([
        {"id": "lr111", "name": "wallaby-longread-scan", "state": "running", "status": "Up 2m"},
        {"id": "ar111", "name": "wallaby-archive-denovo-4321", "state": "running", "status": "Up 3m"},
        {"id": "ar222", "name": "wallaby-archive-sentinel-9876", "state": "running", "status": "Up 1m"},
        {"id": "ar333", "name": "wallaby-archive-rescan-555", "state": "running", "status": "Up 1m"},
        {"id": "ar444", "name": "wallaby-archive-rerank-777", "state": "running", "status": "Up 1m"},
        {"id": "ar555", "name": "wallaby-archive-mmseqs2-333", "state": "running", "status": "Up 1m"},
    ])
    engine = wc.ControlEngine(tmp_path, bridge=bridge, now_fn=lambda: dt.datetime(2026, 12, 30, 10, 0, 0))
    p = engine.pause()
    assert p["ok"] is True
    for cid in ("aaa111", "lr111", "ar111", "ar222", "ar333", "ar444", "ar555"):
        assert ("pause", cid) in bridge.docker_calls
    assert ("pause", "bbb222") not in bridge.docker_calls
    assert ("pause", "ccc333") not in bridge.docker_calls
    bridge.docker_calls.clear()
    s = engine.stop()
    assert s["ok"] is True
    for cid in ("aaa111", "ddd444", "lr111", "ar111", "ar222", "ar333", "ar444", "ar555"):
        assert ("stop", cid) in bridge.docker_calls
    assert {c["id"] for c in bridge.containers} == {"bbb222", "ccc333"}


def test_l8_6_and_l8_17_telemetry_lock_and_corrupt_sidecar_resilience(tmp_path):
    import importlib.util
    import threading
    from wallaby import cli

    # L8-6: concurrent TelemetryHistory.record() calls never duplicate or lose _last_idx
    out_dir = tmp_path / "hist"
    out_dir.mkdir()
    h = cli.TelemetryHistory(out_dir, dataset_name="lgt_ageing")
    now = 1_800_000_000.0
    tel = SimpleNamespace(
        begun_epoch=now,
        samples=[{"t": float(i), "cpu": 50.0, "memory_gb": 10.0} for i in range(1, 120)],
        host=[],
    )
    tel.merged = lambda rows=None: list(tel.samples if rows is None else rows)
    counts = []
    threads = [threading.Thread(target=lambda: counts.append(h.record(tel, force=True))) for _ in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert sum(counts) == len(h.records) and h._last_idx == len(tel.samples)

    # L8-17: merge_addon_sidecars skips corrupt JSON without aborting valid siblings
    spec = importlib.util.spec_from_file_location("merge_addon_sidecars", Path(__file__).resolve().parents[1] / "tools" / "merge_addon_sidecars.py")
    mas = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mas)
    out_root = tmp_path / "out_root"
    s1 = out_root / "addons" / "S1"
    s1.mkdir(parents=True)
    (s1 / "sentinel.json").write_text("{bad json", encoding="utf-8")
    (s1 / "rescan_v4.json").write_text(json.dumps({"loci": [{"key": "S1:1"}]}), encoding="utf-8")
    s2 = out_root / "addons" / "S2"
    s2.mkdir(parents=True)
    (s2 / "sentinel.json").write_text(json.dumps({"S2": {"ok": True}}), encoding="utf-8")
    lr_root = tmp_path / "lr_root"
    (lr_root / "S_BAD").mkdir(parents=True)
    (lr_root / "S_BAD" / "longread.json").write_text("truncated", encoding="utf-8")
    res = mas.merge_sidecars(out_root, lr_root)
    assert res["samples_sentinel"] == 1 and res["rescan_v4_loci"] == 1


def test_spawn_daemon_windows_flags_omit_detached_process(tmp_path, monkeypatch):
    seen = {}

    class DummyProc:
        pid = 12345

    def fake_popen(cmd, **kwargs):
        seen["cmd"] = cmd
        seen["kwargs"] = kwargs
        return DummyProc()

    monkeypatch.setattr(wc.os, "name", "nt")
    monkeypatch.setattr(wc.subprocess, "Popen", fake_popen)
    bridge = wc.SystemBridge(tmp_path)
    pid = bridge.spawn_daemon(["-NoProfile", "-File", "tools\\keep-going.ps1", "-Run"])
    assert pid == 12345
    flags = seen["kwargs"]["creationflags"]
    create_new_group = getattr(wc.subprocess, "CREATE_NEW_PROCESS_GROUP", 0x200)
    create_no_window = getattr(wc.subprocess, "CREATE_NO_WINDOW", 0x08000000)
    detached = getattr(wc.subprocess, "DETACHED_PROCESS", 0x8)
    assert flags & create_new_group
    assert flags & create_no_window
    assert not (flags & detached)



