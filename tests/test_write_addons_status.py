"""Unit tests for tools/write_addons_status.py decimal GB reporting."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace


def _load_module():
    path = Path(__file__).resolve().parents[1] / "tools" / "write_addons_status.py"
    spec = importlib.util.spec_from_file_location("write_addons_status", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_build_status_uses_decimal_gb(tmp_path, monkeypatch):
    mod = _load_module()
    archive = tmp_path / "archive"
    archive.mkdir()
    cram = archive / "S1.wra.cram"
    cram.write_bytes(b"0" * 1000)
    monkeypatch.setattr(mod, "ARCHIVE_DIR", archive)
    monkeypatch.setattr(mod, "ROI_DIR", archive / "roi")
    monkeypatch.setattr(mod, "LR_ROOT", tmp_path / "lr")
    monkeypatch.setattr(mod, "ADDONS_DIR", tmp_path / "addons")
    monkeypatch.setattr(mod, "MANIFEST", tmp_path / "missing.toml")
    monkeypatch.setattr(mod, "ENRICHED_HTML", tmp_path / "missing.html")
    # 1_000_000_000 bytes = 1.0 GB (decimal), not 0.9 GiB; disk 4_000_733_724_672 -> 4001 GB
    fake_stat = SimpleNamespace(st_size=9_880_418_391)
    orig_stat = Path.stat
    monkeypatch.setattr(Path, "stat", lambda self, *a, **kw: fake_stat if self == cram else orig_stat(self, *a, **kw))
    monkeypatch.setattr(mod.shutil, "disk_usage", lambda _p: SimpleNamespace(total=4_000_733_724_672, free=3_990_825_730_048))
    if not archive.drive:
        monkeypatch.setattr(Path, "exists", lambda self: True if str(self).endswith("\\") else Path.is_dir(self) or Path.is_file(self))
    st = mod.build_status()
    assert st["archive"]["cram_gb"] == 9.9
    if archive.drive:
        assert st["archive"]["disk_total_gb"] == 4001
        assert st["archive"]["disk_free_gb"] == 3991


def test_l8_17_pid_alive_checks_cmdline_match(tmp_path, monkeypatch):
    import os
    mod = _load_module()
    pid_file = tmp_path / "daemon.pid"
    pid_file.write_text(str(os.getpid()), encoding="utf-8")

    if os.name == "nt":
        monkeypatch.setattr(
            mod.subprocess, "run",
            lambda *a, **kw: SimpleNamespace(returncode=0, stdout="powershell.exe -File tools/watch_archive.ps1\n"),
        )
        assert mod._pid_alive(pid_file, match="watch_archive.ps1") is True
        assert mod._pid_alive(pid_file, match="run_longread_cohort.ps1") is False
    else:
        # On Linux, /proc/<pid>/cmdline holds pytest/python, not unrelated_daemon.ps1
        assert mod._pid_alive(pid_file, match="python") is True
        assert mod._pid_alive(pid_file, match="unrelated_daemon.ps1") is False

