"""Localhost-only Wallaby run & bandwidth control server (stdlib-only, Python 3.14).

Binds strictly to 127.0.0.1:8771 with Host/Origin validation and POST-only state changes:
  GET  /api/control/status    -> live run state, bandwidth mode, containers, verified daemon PIDs
  POST /api/control/pause     -> write outputs/.paused, docker pause wallaby-engine-run*
  POST /api/control/stop      -> write outputs/.stopped, stop verified Wallaby daemon PIDs,
                                 docker stop wallaby-engine-run* (+ wallaby-longread-dl/scan)
  POST /api/control/resume    -> clear flags, docker unpause paused engine containers,
                                 relaunch dead lgt_ageing daemons with exact HANDOVER flags
  POST /api/control/bandwidth -> persist outputs/.bandwidth_mode ("scheduled"|"full_24_7")
                                 and immediately apply outputs/.download_limit_kbps

Safety guarantees:
  - Loopback binding only (127.0.0.1); strict Host & Origin allowlist (prevents DNS rebinding/CSRF).
  - Never touches wallaby-static or unrelated containers.
  - Never stops processes by name; verifies PID + PowerShell script command line before stopping.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import os
import re
import subprocess
import threading
import time
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable

DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8771
DEFAULT_UI_PORT = 8770
MAX_BODY_BYTES = 8192

ENGINE_CONTAINER_RE = re.compile(r"^(?:wallaby-engine-run|wallaby-longread-scan$|wallaby-pb-(?:fq2bam|mm2)-|wallaby-archive-(?:sentinel|denovo|mmseqs2|rescan|rerank)-\d+$)")
STOPPABLE_CONTAINER_RE = re.compile(r"^(?:wallaby-engine-run|wallaby-longread-(?:dl|scan)$|wallaby-pb-(?:fq2bam|mm2)-|wallaby-archive-(?:sentinel|denovo|mmseqs2|rescan|rerank)-\d+$)")
VALID_BANDWIDTH_MODES = frozenset({"scheduled", "full_24_7"})

DAEMON_SPECS: dict[str, dict[str, Any]] = {
    "keep_going": {
        "pid_file": "outputs/queue/keep-going.pid",
        "match": "keep-going.ps1",
        "args": [
            "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", "tools\\keep-going.ps1",
            "-Run", "-Dataset", "lgt_ageing", "-QueueDir", "datasets\\queue_lgt",
            "-Threads", "32", "-DiskGB", "750", "-Downloads", "6", "-InFlight", "14",
            "-ArchiveMount", "D:\\wallaby_archive", "-ArchiveDir", "/archive", "-StopWhenEmpty",
        ],
    },
    "watch_archive": {
        "pid_file": "outputs/lgt_ageing/addons/watch-archive.pid",
        "match": "watch_archive.ps1",
        "args": [
            "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", "tools\\watch_archive.ps1",
            "-Watch", "-OutRoot", "outputs\\lgt_ageing", "-LongreadRoot", "outputs\\lgt_longread",
            "-Threads", "4",
        ],
    },
    "bandwidth_schedule": {
        "pid_file": "outputs/queue/bandwidth-schedule.pid",
        "match": "bandwidth-schedule.ps1",
        "args": [
            "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", "tools\\bandwidth-schedule.ps1",
            "-Run", "-DayMbps", "50", "-Downloads", "6",
            "-StartHour", "7", "-EndHour", "22", "-PollSeconds", "15",
        ],
    },
}


def atomic_write_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    tmp.write_text(content, encoding="ascii")
    os.replace(tmp, path)


def safe_unlink(path: Path) -> bool:
    try:
        path.unlink()
        return True
    except FileNotFoundError:
        return False
    except OSError:
        return False


def is_daytime(hour: int, start_hour: int = 7, end_hour: int = 22) -> bool:
    if start_hour < end_hour:
        return start_hour <= hour < end_hour
    return hour >= start_hour or hour < end_hour


def compute_limit_kbps(day_mbps: int = 50, downloads: int = 6) -> int:
    return max(100, math.floor(day_mbps * 1_000_000.0 / 8.0 / 1024.0 / max(1, downloads)))


def active_downloads_from_status(status_path: Path, max_downloads: int = 6, max_age_s: float = 180.0) -> int:
    """Count active reading samples in a fresh status.json, clamped to [1, max_downloads]; default max_downloads."""
    fallback = max(1, int(max_downloads))
    try:
        st_stat = status_path.stat()
        if (time.time() - st_stat.st_mtime) > max_age_s:
            return fallback
        data = json.loads(status_path.read_text(encoding="utf-8"))
        samples = data.get("samples") if isinstance(data, dict) else None
        if not isinstance(samples, dict):
            return fallback
        active = sum(
            1
            for v in samples.values()
            if isinstance(v, dict) and v.get("stage") == "reading" and v.get("note") != "waiting for disk"
        )
        if active >= 1:
            return min(fallback, active)
    except (OSError, ValueError, TypeError):
        pass
    return fallback


class SystemBridge:
    """Thin OS/Docker adapter so unit tests can mock Docker & PowerShell without touching live processes."""

    def __init__(self, repo: Path):
        self.repo = Path(repo)

    def run_cmd(self, cmd: list[str], timeout: float = 30.0) -> tuple[int, str, str]:
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(self.repo),
                capture_output=True,
                text=True,
                timeout=timeout,
            )
            return proc.returncode, proc.stdout or "", proc.stderr or ""
        except (OSError, subprocess.TimeoutExpired) as exc:
            return 1, "", str(exc)

    def list_containers(self) -> list[dict[str, str]]:
        rc, out, _ = self.run_cmd(
            ["docker", "ps", "--format", "{{.ID}}\t{{.Names}}\t{{.State}}\t{{.Status}}"],
            timeout=15.0,
        )
        if rc != 0:
            return []
        rows = []
        for line in out.splitlines():
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            rows.append({
                "id": parts[0].strip(),
                "name": parts[1].strip(),
                "state": parts[2].strip().lower(),
                "status": parts[3].strip() if len(parts) > 3 else "",
            })
        return rows

    def docker_action(self, action: str, cid: str, timeout: float = 45.0) -> tuple[bool, str]:
        if action == "stop":
            cmd = ["docker", "stop", "-t", "15", cid]
        elif action in ("pause", "unpause"):
            cmd = ["docker", action, cid]
        else:
            raise ValueError(f"Unsupported docker action: {action}")
        rc, out, err = self.run_cmd(cmd, timeout=timeout)
        return rc == 0, (err or out).strip()

    def get_process_cmdlines(self, pids: list[int]) -> dict[int, str]:
        valid = sorted({int(p) for p in pids if isinstance(p, int) and p > 0})
        if not valid:
            return {}
        if os.name == "nt":
            flt = " OR ".join(f"ProcessId={p}" for p in valid)
            ps = (
                "$r = @{}; "
                f"Get-CimInstance Win32_Process -Filter '{flt}' -ErrorAction SilentlyContinue | "
                "ForEach-Object { $r[[string]$_.ProcessId] = [string]$_.CommandLine }; "
                "$r | ConvertTo-Json -Compress"
            )
            rc, out, _ = self.run_cmd(
                ["powershell", "-NoProfile", "-Command", ps],
                timeout=15.0,
            )
            if rc != 0 or not out.strip():
                return {}
            try:
                parsed = json.loads(out)
            except ValueError:
                return {}
            if not isinstance(parsed, dict):
                return {}
            return {int(k): str(v or "") for k, v in parsed.items() if str(k).isdigit()}
        found: dict[int, str] = {}
        for pid in valid:
            p = Path(f"/proc/{pid}/cmdline")
            if p.exists():
                try:
                    found[pid] = p.read_bytes().replace(b"\x00", b" ").decode("utf-8", errors="replace")
                except OSError:
                    pass
        return found

    def stop_pid(self, pid: int) -> bool:
        if pid <= 0:
            return False
        if os.name == "nt":
            rc, _, _ = self.run_cmd(
                ["powershell", "-NoProfile", "-Command", f"Stop-Process -Id {int(pid)} -Force -ErrorAction SilentlyContinue"],
                timeout=15.0,
            )
            return rc == 0
        try:
            os.kill(pid, 15)
            return True
        except OSError:
            return False

    def spawn_daemon(self, ps_args: list[str]) -> int | None:
        cmd = ["powershell", *ps_args]
        kwargs: dict[str, Any] = {
            "cwd": str(self.repo),
            "stdin": subprocess.DEVNULL,
            "stdout": subprocess.DEVNULL,
            "stderr": subprocess.DEVNULL,
        }
        if os.name == "nt":
            # Do NOT combine DETACHED_PROCESS with CREATE_NO_WINDOW: Windows PowerShell 5.1 exits immediately with rc 0.
            base_flags = (
                getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x200)
                | getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
            )
            breakaway = getattr(subprocess, "CREATE_BREAKAWAY_FROM_JOB", 0x01000000)
            for flags in (base_flags | breakaway, base_flags):
                try:
                    proc = subprocess.Popen(cmd, creationflags=flags, **kwargs)
                    return proc.pid
                except OSError:
                    continue
            return None
        try:
            proc = subprocess.Popen(cmd, start_new_session=True, **kwargs)
            return proc.pid
        except OSError:
            return None


class ControlEngine:
    """Thread-safe controller for Wallaby pause/stop/resume/bandwidth state."""

    def __init__(
        self,
        repo: Path,
        bridge: SystemBridge | None = None,
        day_mbps: int = 50,
        downloads: int = 6,
        start_hour: int = 7,
        end_hour: int = 22,
        now_fn: Callable[[], _dt.datetime] | None = None,
        log_file: Path | None = None,
    ):
        self.repo = Path(repo)
        self.outputs = self.repo / "outputs"
        self.bridge = bridge or SystemBridge(self.repo)
        self.day_mbps = int(day_mbps)
        self.downloads = int(downloads)
        self.start_hour = int(start_hour)
        self.end_hour = int(end_hour)
        self.now_fn = now_fn or _dt.datetime.now
        self.log_file = log_file or (self.outputs / "queue" / "wallaby-control.log")
        self._lock = threading.Lock()
        self._spawns_lock = threading.Lock()
        self._recent_spawns: dict[str, tuple[int, float]] = {}

    @property
    def paused_file(self) -> Path:
        return self.outputs / ".paused"

    @property
    def stopped_file(self) -> Path:
        return self.outputs / ".stopped"

    @property
    def bandwidth_mode_file(self) -> Path:
        return self.outputs / ".bandwidth_mode"

    @property
    def limit_file(self) -> Path:
        return self.outputs / ".download_limit_kbps"

    def _log(self, msg: str) -> None:
        try:
            self.log_file.parent.mkdir(parents=True, exist_ok=True)
            ts = self.now_fn().strftime("%Y-%m-%d %H:%M:%S")
            with self.log_file.open("a", encoding="utf-8") as fh:
                fh.write(f"{ts}  {msg}\n")
        except OSError:
            pass

    def read_bandwidth_mode(self) -> str:
        try:
            raw = self.bandwidth_mode_file.read_text(encoding="utf-8").strip().lower()
            if raw in VALID_BANDWIDTH_MODES:
                return raw
        except OSError:
            pass
        return "scheduled"

    def read_limit_kbps(self) -> int | None:
        try:
            raw = self.limit_file.read_text(encoding="utf-8").strip()
            if raw.isdigit() and int(raw) > 0:
                return int(raw)
        except OSError:
            pass
        return None

    def apply_bandwidth_mode(self, mode: str) -> dict[str, Any]:
        if mode not in VALID_BANDWIDTH_MODES:
            raise ValueError(f"Invalid bandwidth mode: {mode!r}")
        atomic_write_text(self.bandwidth_mode_file, mode + "\n")
        now = self.now_fn()
        day = is_daytime(now.hour, self.start_hour, self.end_hour)
        if mode == "full_24_7" or not day:
            safe_unlink(self.limit_file)
            limit = None
        else:
            active = active_downloads_from_status(self.repo / "outputs" / "lgt_ageing" / "out" / "status.json", self.downloads)
            limit = compute_limit_kbps(self.day_mbps, active)
            atomic_write_text(self.limit_file, f"{limit}\n")
        self._log(f"bandwidth mode={mode} day={day} limit_kbps={limit}")
        return {"bandwidth_mode": mode, "limit_kbps": limit, "in_night_window": not day}

    def _read_pid_file(self, rel_path: str) -> int | None:
        p = self.repo / rel_path
        if not p.exists():
            return None
        try:
            raw = p.read_text(encoding="utf-8").strip()
            return int(raw) if raw.isdigit() and int(raw) > 0 else None
        except OSError:
            return None

    def _inspect_daemons(self) -> dict[str, dict[str, Any]]:
        now_mono = time.monotonic()
        pid_map: dict[str, int | None] = {}
        pids_to_query: list[int] = []
        for name, spec in DAEMON_SPECS.items():
            pid = self._read_pid_file(spec["pid_file"])
            if pid is None:
                with self._spawns_lock:
                    sp = self._recent_spawns.get(name)
                    if sp is not None:
                        sp_pid, sp_ts = sp
                        if now_mono - sp_ts <= 15.0:
                            pid = sp_pid
                        else:
                            self._recent_spawns.pop(name, None)
            pid_map[name] = pid
            if pid is not None:
                pids_to_query.append(pid)

        cmdlines = self.bridge.get_process_cmdlines(pids_to_query)
        result: dict[str, dict[str, Any]] = {}
        for name, spec in DAEMON_SPECS.items():
            pid = pid_map[name]
            cmdline = cmdlines.get(pid, "") if pid is not None else ""
            matched = bool(pid is not None and cmdline and spec["match"].lower() in cmdline.lower())
            result[name] = {
                "pid": pid if matched else None,
                "alive": matched,
                "pid_file": spec["pid_file"],
                "raw_pid": pid,
            }
        return result

    def _engine_containers(self) -> list[dict[str, str]]:
        return [
            c for c in self.bridge.list_containers()
            if c.get("name") != "wallaby-static" and ENGINE_CONTAINER_RE.match(c.get("name", ""))
        ]

    def _stoppable_containers(self) -> list[dict[str, str]]:
        return [
            c for c in self.bridge.list_containers()
            if c.get("name") != "wallaby-static" and STOPPABLE_CONTAINER_RE.match(c.get("name", ""))
        ]

    def _compute_state(
        self,
        containers: list[dict[str, str]],
        daemons: dict[str, dict[str, Any]],
        paused_flag: bool,
        stopped_flag: bool,
    ) -> str:
        running_c = [c for c in containers if c.get("state") == "running"]
        paused_c = [c for c in containers if c.get("state") == "paused"]
        core_alive = any(daemons[k]["alive"] for k in ("keep_going", "watch_archive"))
        if stopped_flag and not running_c and not paused_c and not core_alive:
            return "stopped"
        if paused_flag or (paused_c and not running_c):
            return "paused"
        if running_c or core_alive:
            return "running"
        return "stopped"

    def status(self) -> dict[str, Any]:
        containers = self._engine_containers()
        daemons = self._inspect_daemons()
        paused_flag = self.paused_file.exists()
        stopped_flag = self.stopped_file.exists()
        mode = self.read_bandwidth_mode()
        limit = self.read_limit_kbps()
        now = self.now_fn()
        state = self._compute_state(containers, daemons, paused_flag, stopped_flag)
        return {
            "ok": True,
            "state": state,
            "bandwidth_mode": mode,
            "limit_kbps": limit,
            "day_mbps": self.day_mbps,
            "schedule_window": f"{self.end_hour:02d}:00-{self.start_hour:02d}:00",
            "in_night_window": not is_daytime(now.hour, self.start_hour, self.end_hour),
            "paused_file": paused_flag,
            "stopped_file": stopped_flag,
            "containers": [
                {"id": c["id"], "name": c["name"], "state": c["state"]}
                for c in containers
            ],
            "daemons": {
                k: {"pid": v["pid"], "alive": v["alive"], "pid_file": v["pid_file"]}
                for k, v in daemons.items()
            },
            "timestamp": round(time.time(), 1),
        }

    def pause(self) -> dict[str, Any]:
        with self._lock:
            cur = self.status()
            if cur["state"] == "stopped":
                return {**cur, "action": "pause", "changed": False, "note": "Already stopped; use Restart to start."}
            atomic_write_text(self.paused_file, f"{self.now_fn().isoformat(timespec='seconds')}\n")
            paused_ids: list[str] = []
            errors: list[str] = []
            for c in self._engine_containers():
                if c.get("state") == "running":
                    ok, err = self.bridge.docker_action("pause", c["id"])
                    if ok:
                        paused_ids.append(c["id"])
                    else:
                        errors.append(f"pause {c['id']}: {err}")
            self._log(f"pause: paused_containers={paused_ids} errors={errors}")
            res = self.status()
            res.update({"action": "pause", "paused_containers": paused_ids, "errors": errors})
            if errors:
                res["ok"] = False
            return res

    def stop(self) -> dict[str, Any]:
        with self._lock:
            atomic_write_text(self.stopped_file, f"{self.now_fn().isoformat(timespec='seconds')}\n")
            safe_unlink(self.paused_file)
            daemons = self._inspect_daemons()
            stopped_daemons: dict[str, int] = {}
            errors: list[str] = []
            for name in ("keep_going", "watch_archive", "bandwidth_schedule"):
                info = daemons[name]
                stop_ok = True
                if info["alive"] and info["pid"] is not None:
                    stop_ok = self.bridge.stop_pid(info["pid"])
                    if stop_ok:
                        stopped_daemons[name] = info["pid"]
                    else:
                        errors.append(f"stop daemon {name} pid {info['pid']} failed")
                if not info["alive"] or stop_ok:
                    safe_unlink(self.repo / DAEMON_SPECS[name]["pid_file"])
                    with self._spawns_lock:
                        self._recent_spawns.pop(name, None)

            stopped_containers: list[str] = []
            for c in self._stoppable_containers():
                cid = c["id"]
                if c.get("state") == "paused":
                    self.bridge.docker_action("unpause", cid)
                ok, err = self.bridge.docker_action("stop", cid)
                if ok:
                    stopped_containers.append(cid)
                else:
                    errors.append(f"stop {cid}: {err}")
            self._log(
                f"stop: daemons={stopped_daemons} containers={stopped_containers} errors={errors}"
            )
            res = self.status()
            res.update({
                "action": "stop",
                "stopped_daemons": stopped_daemons,
                "stopped_containers": stopped_containers,
                "errors": errors,
            })
            if errors:
                res["ok"] = False
            return res

    def resume(self) -> dict[str, Any]:
        with self._lock:
            was_stopped = self.stopped_file.exists()
            safe_unlink(self.paused_file)
            safe_unlink(self.stopped_file)
            self.apply_bandwidth_mode(self.read_bandwidth_mode())

            unpaused_containers: list[str] = []
            errors: list[str] = []
            for c in self._engine_containers():
                if c.get("state") == "paused":
                    ok, err = self.bridge.docker_action("unpause", c["id"])
                    if ok:
                        unpaused_containers.append(c["id"])
                    else:
                        errors.append(f"unpause {c['id']}: {err}")

            daemons = self._inspect_daemons()
            started_daemons: dict[str, int] = {}
            for name in ("bandwidth_schedule", "keep_going", "watch_archive"):
                if not daemons[name]["alive"]:
                    pid = self.bridge.spawn_daemon(DAEMON_SPECS[name]["args"])
                    if pid is not None:
                        started_daemons[name] = pid
                        with self._spawns_lock:
                            self._recent_spawns[name] = (pid, time.monotonic())
                    else:
                        errors.append(f"failed to launch {name}")

            self._log(
                f"resume (from_stopped={was_stopped}): unpaused={unpaused_containers} "
                f"started={started_daemons} errors={errors}"
            )
            res = self.status()
            res.update({
                "action": "resume",
                "from_stopped": was_stopped,
                "unpaused_containers": unpaused_containers,
                "started_daemons": started_daemons,
                "errors": errors,
            })
            if errors:
                res["ok"] = False
            return res

    def set_bandwidth(self, mode: str) -> dict[str, Any]:
        with self._lock:
            applied = self.apply_bandwidth_mode(mode)
            res = self.status()
            res.update({"action": "bandwidth", **applied})
            return res


def make_handler(engine: ControlEngine, allowed_origins: set[str], allowed_hosts: set[str]):
    class ControlHandler(BaseHTTPRequestHandler):
        server_version = "WallabyControl/1.0"

        def log_message(self, fmt: str, *args: Any) -> None:
            pass

        def _send_json(self, code: int, payload: dict[str, Any], origin: str | None = None, extra_headers: dict[str, str] | None = None) -> None:
            body = json.dumps(payload, separators=(",", ":")).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            if origin and origin in allowed_origins:
                self.send_header("Access-Control-Allow-Origin", origin)
                self.send_header("Vary", "Origin")
            if extra_headers:
                for k, v in extra_headers.items():
                    self.send_header(k, v)
            self.end_headers()
            self.wfile.write(body)

        def _check_host(self) -> bool:
            host = (self.headers.get("Host") or "").strip().lower()
            if host in allowed_hosts:
                return True
            self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Forbidden host"})
            return False

        def _check_origin(self, required: bool) -> tuple[bool, str | None]:
            origin = (self.headers.get("Origin") or "").strip()
            if not origin:
                if required:
                    self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Origin header required"})
                    return False, None
                return True, None
            if origin not in allowed_origins:
                self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Forbidden origin"})
                return False, None
            return True, origin

        def do_OPTIONS(self) -> None:
            if not self._check_host():
                return
            ok, origin = self._check_origin(required=True)
            if not ok:
                return
            self.send_response(HTTPStatus.NO_CONTENT)
            self.send_header("Access-Control-Allow-Origin", origin or "")
            self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.send_header("Access-Control-Max-Age", "600")
            self.send_header("Vary", "Origin")
            self.send_header("Cache-Control", "no-store")
            self.end_headers()

        def do_GET(self) -> None:
            if not self._check_host():
                return
            ok, origin = self._check_origin(required=False)
            if not ok:
                return
            path = self.path.split("?", 1)[0]
            if path == "/api/control/status":
                self._send_json(HTTPStatus.OK, engine.status(), origin=origin)
                return
            if path in ("/api/control/pause", "/api/control/stop", "/api/control/resume", "/api/control/bandwidth"):
                self._send_json(
                    HTTPStatus.METHOD_NOT_ALLOWED,
                    {"ok": False, "error": "Method not allowed; use POST"},
                    origin=origin,
                    extra_headers={"Allow": "POST, OPTIONS"},
                )
                return
            self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": "Not found"}, origin=origin)

        def do_POST(self) -> None:
            if not self._check_host():
                return
            ok, origin = self._check_origin(required=True)
            if not ok:
                return
            path = self.path.split("?", 1)[0]
            if path == "/api/control/status":
                self._send_json(
                    HTTPStatus.METHOD_NOT_ALLOWED,
                    {"ok": False, "error": "Method not allowed; use GET"},
                    origin=origin,
                    extra_headers={"Allow": "GET, OPTIONS"},
                )
                return
            raw_len = (self.headers.get("Content-Length") or "0").strip()
            try:
                length = int(raw_len) if raw_len else 0
            except ValueError:
                self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Invalid Content-Length"}, origin=origin)
                return
            if length < 0 or length > MAX_BODY_BYTES:
                self._send_json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"ok": False, "error": "Body too large"}, origin=origin)
                return
            raw = self.rfile.read(length) if length > 0 else b""
            if path == "/api/control/pause":
                self._send_json(HTTPStatus.OK, engine.pause(), origin=origin)
                return
            if path == "/api/control/stop":
                self._send_json(HTTPStatus.OK, engine.stop(), origin=origin)
                return
            if path == "/api/control/resume":
                self._send_json(HTTPStatus.OK, engine.resume(), origin=origin)
                return
            if path == "/api/control/bandwidth":
                try:
                    data = json.loads(raw.decode("utf-8")) if raw else {}
                except (UnicodeDecodeError, ValueError):
                    self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Invalid JSON"}, origin=origin)
                    return
                mode = data.get("mode") if isinstance(data, dict) else None
                if mode not in VALID_BANDWIDTH_MODES:
                    self._send_json(
                        HTTPStatus.BAD_REQUEST,
                        {"ok": False, "error": "mode must be 'scheduled' or 'full_24_7'"},
                        origin=origin,
                    )
                    return
                self._send_json(HTTPStatus.OK, engine.set_bandwidth(mode), origin=origin)
                return
            self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": "Not found"}, origin=origin)

    return ControlHandler


def build_server(
    engine: ControlEngine,
    host: str = DEFAULT_HOST,
    port: int = DEFAULT_PORT,
    extra_origins: list[str] | None = None,
) -> ThreadingHTTPServer:
    if host not in ("127.0.0.1", "localhost"):
        raise ValueError(f"Refusing non-loopback bind host: {host!r}")
    allowed_origins = {
        f"http://127.0.0.1:{DEFAULT_UI_PORT}",
        f"http://localhost:{DEFAULT_UI_PORT}",
        *(extra_origins or []),
    }
    allowed_hosts = {"127.0.0.1", "localhost"}
    server = ThreadingHTTPServer(("127.0.0.1", int(port)), make_handler(engine, allowed_origins, allowed_hosts))
    actual_port = server.server_address[1]
    allowed_hosts.update({f"127.0.0.1:{actual_port}", f"localhost:{actual_port}"})
    allowed_origins.update({f"http://127.0.0.1:{actual_port}", f"http://localhost:{actual_port}"})
    return server


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Localhost-only Wallaby run & bandwidth control server")
    parser.add_argument("--host", default=DEFAULT_HOST, help="Bind host (127.0.0.1 only)")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT, help="Bind port (default 8771)")
    parser.add_argument("--repo", default=str(Path(__file__).resolve().parent.parent), help="Wallaby repo root")
    parser.add_argument("--pid-file", default="", help="Optional PID file path")
    parser.add_argument("--day-mbps", type=int, default=50)
    parser.add_argument("--downloads", type=int, default=6)
    parser.add_argument("--start-hour", type=int, default=7)
    parser.add_argument("--end-hour", type=int, default=22)
    parser.add_argument("--allow-origin", action="append", default=[], help="Extra allowed Origin")
    args = parser.parse_args(argv)

    repo = Path(args.repo).resolve()
    engine = ControlEngine(
        repo=repo,
        day_mbps=args.day_mbps,
        downloads=args.downloads,
        start_hour=args.start_hour,
        end_hour=args.end_hour,
    )
    server = build_server(engine, host=args.host, port=args.port, extra_origins=args.allow_origin)
    pid_path = Path(args.pid_file) if args.pid_file else (repo / "outputs" / "queue" / "wallaby-control.pid")
    atomic_write_text(pid_path, f"{os.getpid()}\n")
    engine._log(f"wallaby_control started pid={os.getpid()} bind=127.0.0.1:{server.server_address[1]}")
    print(f"wallaby_control listening on http://127.0.0.1:{server.server_address[1]}", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        safe_unlink(pid_path)
        engine._log("wallaby_control stopped")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
