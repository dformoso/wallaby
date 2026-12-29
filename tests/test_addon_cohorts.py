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
    mod = _load("tools/archive/build_addon_cohorts.py")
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
    mod = _load("tools/archive/build_phage_is_addon.py")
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


def test_build_sentinel_index_skip_mask_and_merge_addon_sidecars(tmp_path):
    smod = _load("tools/build_sentinel_index.py")
    summary = smod.build_sentinel_bundle(
        [("kitome_reagent", "K1", "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTG"), ("vector", "V1", "GGCCAATTGCTAGCGATCGTACGTTAGCGCTTAGC")],
        tmp_path / "sent",
        skip_mask=True,
    )
    assert summary["buckets"] == 2 and summary["total_markers"] == 2
    assert (tmp_path / "sent" / "sentinel_index.json").exists()
    assert ">SENTINEL_kitome_reagent|K1" in (tmp_path / "sent" / "sentinel_markers.fa").read_text(encoding="utf-8")

    mmod = _load("tools/merge_addon_sidecars.py")
    out_root = tmp_path / "run"
    sdir = out_root / "addons" / "S1"
    sdir.mkdir(parents=True)
    (sdir / "sentinel.json").write_text(json.dumps({"S1": {"checked": 100, "species": {}}}), encoding="utf-8")
    site_foreign = {
        "chr": "chr1", "left_pos": 1004, "right_pos": 1001, "tsd_bp": 4,
        "left_clips": 4, "right_clips": 4, "total_clips": 8, "distinct_starts": 8,
        "left_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTG",
        "right_contig": "CTAGCATGGCCAATTGCTAGCGATCGTACGTTA",
        "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCATGGCCAATTGCTAGCGATCGTACGTTA", "merged": True, "overlap_bp": 16,
        "assembly_mode": "merged", "mean_agreement": 0.99, "max_depth": 4,
        "overhang_mismatch_rate": 0.01, "low_complexity": False, "consensus_ok": True,
        "supported_contig": True, "q_mode": "drop", "baseq_mean": None, "contig_id": "c_foreign",
    }
    site_chrm = {**site_foreign, "left_pos": 2004, "right_pos": 2001, "contig_id": "c_chrm"}
    site_unk = {**site_foreign, "left_pos": 3004, "right_pos": 3001, "contig_id": "c_unknown"}
    site_msat = {**site_foreign, "left_pos": 4004, "right_pos": 4001, "merged_contig": "ATAT" * 15, "contig_id": "c_msat"}
    site_highn = {**site_foreign, "left_pos": 5004, "right_pos": 5001, "merged_contig": "ACGTTAGCGCTTAGCTAGGCTAGCA" + "N" * 30, "contig_id": "c_highn"}
    (sdir / "denovo.json").write_text(json.dumps({"sample": "S1", "sites": [site_foreign, site_chrm, site_unk, site_msat, site_highn], "loci": []}), encoding="utf-8")
    (sdir / "mmseqs.tsv").write_text(
        "c_foreign\tVIRAL|NC_001\t99.0\t52\t1e-16\t88\t1\t52\t52\t100\t151\n"
        "c_chrm\tHUMAN_SELF|chrM\t100.0\t52\t1e-16\t90\t1\t52\t52\t10\t61\n"
        "c_msat\tVIRAL|NC_002\t95.0\t52\t1e-16\t88\t1\t52\t52\t1\t52\n"
        "c_highn\tVIRAL|NC_003\t95.0\t52\t1e-16\t88\t1\t52\t52\t1\t52\n",
        encoding="utf-8",
    )
    (sdir / "rescan_v4.json").write_text(json.dumps({"sample": "S1", "loci": [{"key": "S1:rs1", "sample": "S1", "id": 1}]}), encoding="utf-8")
    lr_root = tmp_path / "lr"
    (lr_root / "LR1").mkdir(parents=True)
    (lr_root / "LR1" / "longread.json").write_text(json.dumps({"calls": [{"id": 1}], "by_transfer": {"chr1:1000": {"meth": {"ok": True}}}}), encoding="utf-8")

    rep = mmod.merge_sidecars(out_root, lr_root)
    assert rep["samples_sentinel"] == 1
    assert rep["denovo_total_sites"] == 5
    assert rep["denovo_foreign_loci"] == 1  # HUMAN_SELF|chrM, assembled_unknown, microsatellite, and high-N excluded!
    assert rep["rescan_v4_loci"] == 1
    assert rep["longread_calls"] == 1
    extra = json.loads((out_root / "addons" / "merged_extra_loci.json").read_text(encoding="utf-8"))
    assert len(extra["loci"]) == 2
    assert all("assembled_unknown" not in (loc.get("viruses") or {}) for loc in extra["loci"])
