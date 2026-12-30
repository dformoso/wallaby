"""Write compact addons_status.json for the live website Run page."""
from __future__ import annotations

import datetime as dt
import json
import os
import pathlib
import re
import shutil
import subprocess
import time

REPO = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = REPO / "datasets" / "addons" / "lgt_longread_phase1.toml"
LR_ROOT = REPO / "outputs" / "lgt_longread"
ARCHIVE_DIR = pathlib.Path(r"D:\wallaby_archive")
ROI_DIR = ARCHIVE_DIR / "longread_roi"
OUT_ROOT = REPO / "outputs" / "lgt_ageing"
ADDONS_DIR = OUT_ROOT / "addons"
ENRICHED_HTML = OUT_ROOT / "out_enriched" / "index.html"


def _pid_alive(pid_file: pathlib.Path, match: str = "") -> bool:
    try:
        pid = int(pid_file.read_text(encoding="utf-8").strip())
    except Exception:
        return False
    if pid <= 0:
        return False
    if os.name == "nt":
        try:
            if match:
                r = subprocess.run(
                    ["powershell", "-NoProfile", "-Command", f"(Get-CimInstance Win32_Process -Filter 'ProcessId={pid}').CommandLine"],
                    capture_output=True, text=True, timeout=5,
                )
                return r.returncode == 0 and match.lower() in (r.stdout or "").lower()
            r = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True, timeout=5)
            return str(pid) in r.stdout and "No tasks" not in r.stdout
        except Exception:
            return False
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    if match:
        cmdline_p = pathlib.Path(f"/proc/{pid}/cmdline")
        if cmdline_p.exists():
            try:
                cmd = cmdline_p.read_bytes().replace(b"\x00", b" ").decode("utf-8", errors="ignore")
                return match.lower() in cmd.lower()
            except OSError:
                return False
    return True


def _tail_line(path: pathlib.Path, max_len: int = 160) -> str:
    try:
        lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines() if ln.strip()]
        if not lines:
            return ""
        # Strip leading timestamp if present (YYYY-MM-DD HH:MM:SS  ...)
        line = re.sub(r"^\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2}\s+", "", lines[-1])
        return line[:max_len]
    except Exception:
        return ""


def _parse_manifest() -> tuple[int, int, int]:
    if not MANIFEST.exists():
        return 0, 0, 0
    txt = MANIFEST.read_text(encoding="utf-8", errors="ignore")
    mods = re.findall(r'(?m)^modality\s*=\s*"([^"]+)"', txt)
    hifi = sum(1 for m in mods if m.lower() == "hifi")
    ont = sum(1 for m in mods if m.lower() == "ont")
    return len(re.findall(r"(?m)^\[\[runs\]\]", txt)), hifi, ont


def _count_glob(base: pathlib.Path, pattern: str) -> int:
    if not base.exists():
        return 0
    return sum(1 for p in base.glob(pattern) if p.is_file())


def build_status() -> dict:
    target, hifi, ont = _parse_manifest()
    lr_done = _count_glob(LR_ROOT, "*/longread.json")
    roi_bams = _count_glob(ROI_DIR, "*.roi.bam")
    lr_running = _pid_alive(LR_ROOT / "longread-runner.pid", match="run_longread_cohort.ps1")
    lr_note = _tail_line(LR_ROOT / "longread-runner.log")
    if LR_ROOT.exists():
        active_dl = sorted(LR_ROOT.glob("*/download.log"), key=lambda p: p.stat().st_mtime, reverse=True)
        if active_dl and lr_running:
            dl_tail = _tail_line(active_dl[0], 120)
            if "MiB/s" in dl_tail or "KiB/s" in dl_tail or "%" in dl_tail:
                lr_note = f"{active_dl[0].parent.name}: {dl_tail}"

    crams = list(ARCHIVE_DIR.glob("*.wra.cram")) if ARCHIVE_DIR.exists() else []
    cram_gb = round(sum(p.stat().st_size for p in crams if p.is_file()) / 1e9, 1)
    disk_total_gb = disk_free_gb = None
    try:
        if ARCHIVE_DIR.drive and pathlib.Path(ARCHIVE_DIR.drive + "\\").exists():
            du = shutil.disk_usage(ARCHIVE_DIR.drive + "\\")
            disk_total_gb = round(du.total / 1e9)
            disk_free_gb = round(du.free / 1e9)
    except Exception:
        pass

    enriched_ready = ENRICHED_HTML.exists()
    enriched_updated = None
    if enriched_ready:
        enriched_updated = dt.datetime.fromtimestamp(ENRICHED_HTML.stat().st_mtime).astimezone().isoformat(timespec="seconds")

    return {
        "time": int(time.time()),
        "longread": {
            "target": target,
            "hifi": hifi,
            "ont": ont,
            "done": lr_done,
            "roi_bams": roi_bams,
            "running": lr_running,
            "note": lr_note,
        },
        "archive": {
            "crams": len(crams),
            "cram_gb": cram_gb,
            "disk_total_gb": disk_total_gb,
            "disk_free_gb": disk_free_gb,
            "watcher_running": _pid_alive(ADDONS_DIR / "watch-archive.pid", match="watch_archive.ps1"),
            "sentinel": _count_glob(ADDONS_DIR, "*/sentinel.json"),
            "denovo": _count_glob(ADDONS_DIR, "*/denovo.json"),
            "mmseqs": _count_glob(ADDONS_DIR, "*/mmseqs.tsv"),
            "rescan_v4": _count_glob(ADDONS_DIR, "*/rescan_v4.json"),
            "screened": _count_glob(ADDONS_DIR, "*/done.json"),
        },
        "enriched": {
            "ready": enriched_ready,
            "updated": enriched_updated,
        },
    }


def write_atomic(path: pathlib.Path, data: dict) -> None:
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(data, separators=(",", ":")), encoding="utf-8")
    os.replace(tmp, path)


def main() -> None:
    data = build_status()
    written = []
    for sub in ("out", "out_enriched"):
        d = OUT_ROOT / sub
        if d.exists():
            out_path = d / "addons_status.json"
            write_atomic(out_path, data)
            written.append(str(out_path))
    print(json.dumps({"wrote": written, "status": data}, separators=(",", ":")))


if __name__ == "__main__":
    main()
