"""Tests for tools/prune_archive.py nested sidecars and word-boundary protection rules."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load_prune():
    spec = importlib.util.spec_from_file_location("prune_archive", ROOT / "tools" / "prune_archive.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_scan_archive_detects_nested_and_flat_sidecars(tmp_path):
    pa = _load_prune()
    adir = tmp_path / "archive"
    adir.mkdir()
    (adir / "S_NEST.wra.cram").write_bytes(b"cram")
    (adir / "S_FLAT.wra.cram").write_bytes(b"cram")
    (adir / "S_MISS.wra.cram").write_bytes(b"cram")

    sdir = tmp_path / "addons"
    (sdir / "S_NEST").mkdir(parents=True)
    (sdir / "S_NEST" / "sentinel.json").write_text("{}", encoding="utf-8")
    (sdir / "S_NEST" / "denovo.json").write_text("{}", encoding="utf-8")
    (sdir / "S_FLAT.sentinel.json").write_text("{}", encoding="utf-8")
    (sdir / "S_FLAT.denovo.json").write_text("{}", encoding="utf-8")

    meta = {k: {"sample_group": "primary_blood", "tissue": "whole blood"} for k in ("S_NEST", "S_FLAT", "S_MISS")}
    plan = {row["sample"]: row for row in pa.scan_archive(adir, meta, sentinel_dir=sdir, denovo_dir=sdir)}
    assert plan["S_NEST"]["prunable"] is True
    assert plan["S_FLAT"]["prunable"] is True
    assert plan["S_MISS"]["prunable"] is False and plan["S_MISS"]["reason"] == "waiting_for_sentinel_and_denovo_sidecars"


def test_is_prunable_uses_word_boundaries_and_negations(tmp_path):
    pa = _load_prune()
    cram = tmp_path / "S1.wra.cram"
    cram.write_bytes(b"x")
    clean_cases = [
        {"sample_group": "primary_blood", "tissue": "whole blood", "description": "mcf7-free cfDNA HIV-negative non-cancerous tumor-free non-IBD"},
        {"sample_group": "primary_blood", "tissue": "plasma", "description": "scFv CFI pcf HPV negative"},
    ]
    for meta in clean_cases:
        ok, reason = pa.is_prunable(cram, meta, sentinel_done=True, denovo_done=True)
        assert ok is True, (meta, reason)

    protected_cases = [
        {"sample_group": "primary_blood", "disease": "cystic fibrosis"},
        {"sample_group": "primary_blood", "disease": "CF"},
        {"sample_group": "primary_blood", "tissue": "colon"},
        {"sample_group": "primary_blood", "disease": "HIV-1 positive"},
        {"sample_group": "primary_blood", "disease": "breast cancer"},
    ]
    for meta in protected_cases:
        ok, _ = pa.is_prunable(cram, meta, sentinel_done=True, denovo_done=True)
        assert ok is False, meta
