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
PLAN_FILE = REPO / "datasets" / "lgt_ageing_plan.json"
STATUS_FILE = REPO / "outputs" / "lgt_ageing" / "out" / "status.json"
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


def _parse_manifest() -> tuple[int, int, int, bool, set[str]]:
    if MANIFEST.exists():
        txt = MANIFEST.read_text(encoding="utf-8", errors="ignore")
        mods = re.findall(r'(?m)^modality\s*=\s*"([^"]+)"', txt)
        hifi = sum(1 for m in mods if m.lower() == "hifi")
        ont = sum(1 for m in mods if m.lower() == "ont")
        accs = set(re.findall(r'(?m)^accession\s*=\s*"([^"]+)"', txt))
        return len(re.findall(r"(?m)^\[\[runs\]\]", txt)), hifi, ont, False, accs
    if PLAN_FILE.exists():
        try:
            plan = json.loads(PLAN_FILE.read_text(encoding="utf-8"))
        except Exception:
            plan = []
        if isinstance(plan, list):
            lr_rows = [r for r in plan if isinstance(r, dict) and str(r.get("modality") or "").lower() in ("hifi", "ont")]
            hifi = sum(1 for r in lr_rows if str(r.get("modality") or "").lower() == "hifi")
            ont = sum(1 for r in lr_rows if str(r.get("modality") or "").lower() == "ont")
            accs = {str(r.get("accession") or r.get("name")) for r in lr_rows if r.get("accession") or r.get("name")}
            return len(lr_rows), hifi, ont, bool(lr_rows), accs
    return 0, 0, 0, False, set()


def _count_glob(base: pathlib.Path, pattern: str) -> int:
    if not base.exists():
        return 0
    return sum(1 for p in base.glob(pattern) if p.is_file())


_RUNTIME_DISK_HISTORY = ADDONS_DIR / "runtime_disk_24h.jsonl"
_RUNTIME_DISK_WINDOW_S = 86400.0
_RUNTIME_DISK_MAX_POINTS = 240
_RUNTIME_DISK_PROBE_PY = (
    "import json,os,shutil;"
    "from pathlib import Path;"
    "raw=['/work','/wallaby/outputs/lgt_ageing'];"
    "shm=Path('/dev/shm');"
    "raw+=[str(p) for p in shm.iterdir() if p.name.startswith('wallaby')] if shm.is_dir() else [];"
    "roots=[];"
    "[roots.append(c) for c in sorted({os.path.abspath(x) for x in raw},key=len) "
    "if not any(os.path.commonpath([r,c])==r for r in roots)];"
    "seen=set()\n"
    "def sz(p):\n"
    " tot=0;st=[p]\n"
    " while st:\n"
    "  cur=st.pop()\n"
    "  try:\n"
    "   if os.path.islink(cur): continue\n"
    "   if os.path.isdir(cur):\n"
    "    with os.scandir(cur) as it:\n"
    "     for e in it:\n"
    "      try:\n"
    "       if e.is_symlink(): continue\n"
    "       if e.is_dir(follow_symlinks=False): st.append(e.path)\n"
    "       elif e.is_file(follow_symlinks=False):\n"
    "        s=e.stat(follow_symlinks=False)\n"
    "        if s.st_nlink>1:\n"
    "         k=(s.st_dev,s.st_ino)\n"
    "         if k in seen: continue\n"
    "         seen.add(k)\n"
    "        b=getattr(s,'st_blocks',0); tot+=(b*512) if b>0 else s.st_size\n"
    "      except OSError: pass\n"
    "   elif os.path.isfile(cur):\n"
    "    s=os.lstat(cur)\n"
    "    if s.st_nlink>1:\n"
    "     k=(s.st_dev,s.st_ino)\n"
    "     if k in seen: return 0\n"
    "     seen.add(k)\n"
    "    b=getattr(s,'st_blocks',0); tot+=(b*512) if b>0 else s.st_size\n"
    "  except OSError: pass\n"
    " return tot\n"
    "wb=sum(sz(r) for r in roots if r=='/work' or r.startswith('/work/'));"
    "sb=sum(sz(r) for r in roots if r.startswith('/dev/shm/'));"
    "ob=sum(sz(r) for r in roots if r.startswith('/wallaby/'));"
    "tot=wb+sb+ob;"
    "du=shutil.disk_usage('/work');"
    "print(json.dumps({'used_gb':round(tot/1e9,1),'total_gb':round(du.total/1e9,1),"
    "'work_gb':round(wb/1e9,1),'shm_gb':round(sb/1e9,1),'outputs_gb':round(ob/1e9,1)}))"
)


def _thin_disk_series(pts: list[list[float]], max_points: int = _RUNTIME_DISK_MAX_POINTS) -> list[list[float]]:
    if len(pts) <= max_points:
        return pts
    step = (len(pts) - 1) / (max_points - 1)
    idxs = sorted({round(i * step) for i in range(max_points)})
    return [pts[i] for i in idxs]


def _measure_runtime_disk() -> dict | None:
    try:
        ps = subprocess.run(
            ["docker", "ps", "--filter", "name=wallaby-engine-run", "--filter", "status=running", "--format", "{{.ID}}"],
            capture_output=True, text=True, timeout=5,
        )
        if ps.returncode != 0:
            return None
        cid = next((ln.strip() for ln in ps.stdout.splitlines() if ln.strip()), "")
        if not cid:
            return None
        ex = subprocess.run(
            ["docker", "exec", cid, "python3", "-c", _RUNTIME_DISK_PROBE_PY],
            capture_output=True, text=True, timeout=8,
        )
        if ex.returncode != 0 or not ex.stdout.strip():
            return None
        info = json.loads(ex.stdout.strip().splitlines()[-1])
        used_gb = float(info["used_gb"])
        total_gb = float(info["total_gb"])
        now_ep = round(time.time(), 1)
        cutoff = now_ep - _RUNTIME_DISK_WINDOW_S
        pts: list[list[float]] = []
        if _RUNTIME_DISK_HISTORY.exists():
            for ln in _RUNTIME_DISK_HISTORY.read_text(encoding="utf-8", errors="ignore").splitlines():
                if not ln.strip():
                    continue
                try:
                    rec = json.loads(ln)
                    ep = float(rec["ep"])
                    gb = float(rec["gb"])
                except (ValueError, KeyError, TypeError):
                    continue
                if cutoff <= ep <= now_ep + 10.0:
                    pts.append([round(ep, 1), round(gb, 1)])
        pts.sort(key=lambda pair: pair[0])
        if not pts or (now_ep - pts[-1][0]) >= 10.0:
            pts.append([now_ep, round(used_gb, 1)])
            _RUNTIME_DISK_HISTORY.parent.mkdir(parents=True, exist_ok=True)
            tmp = _RUNTIME_DISK_HISTORY.with_name(f"{_RUNTIME_DISK_HISTORY.name}.{os.getpid()}.tmp")
            tmp.write_text("\n".join(json.dumps({"ep": ep, "gb": gb}, separators=(",", ":")) for ep, gb in pts) + "\n", encoding="utf-8")
            os.replace(tmp, _RUNTIME_DISK_HISTORY)
        return {
            "used_gb": round(used_gb, 1),
            "total_gb": round(total_gb, 1),
            "ts": now_ep,
            "series": _thin_disk_series(pts),
        }
    except Exception:
        return None


def build_status() -> dict:
    target, hifi, ont, unified, lr_accs = _parse_manifest()
    lr_done_names = set()
    if LR_ROOT.exists():
        for p in LR_ROOT.glob("*/longread.json"):
            if p.is_file():
                lr_done_names.add(p.parent.name)
    if unified and lr_accs and STATUS_FILE.exists():
        try:
            st_doc = json.loads(STATUS_FILE.read_text(encoding="utf-8"))
            for name, info in (st_doc.get("samples") or {}).items():
                if name in lr_accs and isinstance(info, dict) and info.get("stage") == "done":
                    lr_done_names.add(name)
        except Exception:
            pass
    lr_done = len(lr_done_names)
    roi_bams = _count_glob(ROI_DIR, "*.roi.bam")
    lr_running = False if unified else _pid_alive(LR_ROOT / "longread-runner.pid", match="run_longread_cohort.ps1")
    lr_note = "" if unified else _tail_line(LR_ROOT / "longread-runner.log")
    if not unified and LR_ROOT.exists():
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

    runtime_disk = _measure_runtime_disk()
    enriched_ready = ENRICHED_HTML.exists()
    enriched_updated = None
    if enriched_ready:
        enriched_updated = dt.datetime.fromtimestamp(ENRICHED_HTML.stat().st_mtime).astimezone().isoformat(timespec="seconds")

    result = {
        "time": int(time.time()),
        "longread": {
            "target": target,
            "hifi": hifi,
            "ont": ont,
            "done": lr_done,
            "roi_bams": roi_bams,
            "running": lr_running,
            "unified": unified,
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
    if runtime_disk is not None:
        result["runtime_disk"] = runtime_disk
    return result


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
