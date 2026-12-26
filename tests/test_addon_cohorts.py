"""Tests for build_addon_cohorts.py, build_phage_is_addon.py, and prune_archive.py."""
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load(rel):
    spec = importlib.util.spec_from_file_location(Path(rel).stem, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_build_addon_cohorts_separates_open_vs_restricted_and_flags_wga():
    mod = _load("tools/build_addon_cohorts.py")
    rows = [
        {"run_accession": "SRR1", "study_accession": "PRJ1", "fastq_ftp": "ftp.sra/1.fq.gz", "fastq_bytes": "1000", "study_title": "Colon organoid clonal WGS", "instrument_platform": "ILLUMINA"},
        {"run_accession": "SRR2", "study_accession": "PRJ2", "fastq_ftp": "ftp.sra/2.fq.gz", "fastq_bytes": "2000", "study_title": "Single-cell MDA WGA clonal", "instrument_platform": "ILLUMINA"},
        {"run_accession": "SRR3", "study_accession": "phs000123", "fastq_ftp": "", "study_title": "dbGaP controlled-access IBD", "instrument_platform": "ILLUMINA"},
    ]
    rep = mod.build_cohort_report("clonal", rows)
    assert len(rep["open_runs"]) == 2
    assert rep["skipped_restricted_or_no_ftp"] == 1
    assert rep["wga_flagged"] == 1
    toml = mod.render_toml(rep)
    assert 'modality = "clonal"' in toml and "wga = true" in toml


def test_phage_is_addon_never_touches_screen_v3_and_warns_seed_shift():
    mod = _load("tools/build_phage_is_addon.py")
    built = mod.build_addon_manifest(
        [("Salm_prophage_IS", "phage_IS_composite", "ACGT" * 200)],
        base_screen_v3_bytes=99_999_500,
    )
    assert built["auto_seed_warning"] is True
    assert built["entries"][0]["info"]["Family"] == "phage+IS composite"
    assert built["genes"][0]["kind"] in ("IS", "phage")


def test_prune_archive_safety_guards(tmp_path):
    mod = _load("tools/prune_archive.py")
    # Protected mucosal run even when sidecars done
    c_muc = tmp_path / "S_MUC.wra.cram"
    c_muc.write_bytes(b"x" * 100)
    assert mod.is_prunable(c_muc, {"tissue": "saliva", "sample_group": "primary_blood"}, False, True, True)[0] is False

    # Protected unscreened high-unmapped blood run
    c_un = tmp_path / "S_UN.wra.cram"
    c_un.write_bytes(b"x" * 100)
    c_un.with_name("S_UN.wra.json").write_text(json.dumps({"total_pairs": 100, "reasons": {"unmapped": 20}}), encoding="utf-8")
    assert mod.is_prunable(c_un, {"tissue": "blood", "sample_group": "primary_blood"}, False, False, True)[0] is False

    # Prunable ONLY when clean blood, no ROI hit, AND both sentinel + denovo sidecars finished
    c_ok = tmp_path / "S_OK.wra.cram"
    c_ok.write_bytes(b"x" * 100)
    assert mod.is_prunable(c_ok, {"tissue": "blood", "sample_group": "primary_blood"}, False, True, False)[0] is False
    assert mod.is_prunable(c_ok, {"tissue": "blood", "sample_group": "primary_blood"}, True, True, True)[0] is False
    assert mod.is_prunable(c_ok, {"tissue": "blood", "sample_group": "primary_blood"}, False, True, True)[0] is True
