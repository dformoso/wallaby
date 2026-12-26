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


def test_round10_is_prunable_reads_nested_filter_and_blocks_missing_group(tmp_path):
    import json
    pa = _load_prune()
    cram = tmp_path / "SRR_REAL.wra.cram"
    cram.write_bytes(b"x")
    # [C2a] Real archive.py schema nests total_pairs & reasons under sc["filter"]
    cram.with_name("SRR_REAL.wra.json").write_text(json.dumps({
        "schema": 1, "filter": {"total_pairs": 1000, "reasons": {"unmapped": 200}},
    }), encoding="utf-8")
    ok, reason = pa.is_prunable(cram, {"sample_group": "primary_blood", "tissue": "whole blood"}, sentinel_done=False, denovo_done=False)
    assert ok is False and reason == "protected_unscreened_high_unmapped"
    # [C2b] Missing/empty metadata must NOT be pruned
    clean_cram = tmp_path / "NO_META.wra.cram"
    clean_cram.write_bytes(b"x")
    for meta in (None, {}, {"tissue": "whole blood"}):
        ok, reason = pa.is_prunable(clean_cram, meta, sentinel_done=True, denovo_done=True)
        assert ok is False and reason == "protected_non_blood_group", (meta, reason)
    # [R11 C2] Non-dict JSON sidecar ([], null) returns protected_unreadable_sidecar instead of AttributeError
    for raw in ("[]", "null"):
        clean_cram.with_name("NO_META.wra.json").write_text(raw, encoding="utf-8")
        ok, reason = pa.is_prunable(clean_cram, {"sample_group": "primary_blood"}, sentinel_done=True, denovo_done=True)
        assert ok is False and reason == "protected_unreadable_sidecar", (raw, reason)
