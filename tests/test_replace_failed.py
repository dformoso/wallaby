import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import replace_failed_lgt as rfl  # noqa: E402


MASTER_TEXT = """# Master header line 1
# Keep this comment
name = "lgt_ageing"
cohort_target = 4

[[runs]]
accession = "SRR_CTRL1"
study = "PRJNA170908"
bytes = 1000
modality = "bulk"
sample_group = "control_cell_line"
note = "HIV-1 baseline [baseline]"

[[runs]]
accession = "SRR_CLONE1"
study = "PRJNA1206464"
bytes = 2000
modality = "clonal"
note = "Phase 1 clonal WGS"

[[runs]]
accession = "SRR_BULK1"
study = "PRJNA284338"
bytes = 3000
modality = "bulk"
note = "Phase 1 primary ageing WGS"

[[runs]]
accession = "SRR_DONE1"
study = "PRJNA284338"
bytes = 4000
modality = "bulk"
note = "Phase 1 primary ageing WGS"
"""

RESERVE_TEXT = """# Phase 2 reserve header

[[runs]]
accession = "SRR_DONE1"
study = "PRJNA284338"
bytes = 4000
modality = "bulk"
note = "Already in master"

[[runs]]
accession = "SRR_RCLONE"
study = "PRJNA1206464"
bytes = 5000
modality = "clonal"
note = "Skip non-bulk reserve"

[[runs]]
accession = "SRR_REP1"
study = "PRJNA1058953"
bytes = 6000
modality = "bulk"
note = "Phase 2 ageing WGS"

[[runs]]
accession = "SRR_REP2"
study = "PRJNA1058953"
bytes = 7000
modality = "bulk"
note = "Phase 2 ageing WGS 2"
"""


def _setup_repo(tmp_path):
    (tmp_path / "datasets" / "queue_lgt_phase2").mkdir(parents=True)
    (tmp_path / "outputs" / "lgt_ageing" / "out").mkdir(parents=True)
    (tmp_path / "outputs" / "queue").mkdir(parents=True)
    (tmp_path / "datasets" / "lgt_ageing.toml").write_text(MASTER_TEXT, encoding="utf-8")
    (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_001.toml").write_text(RESERVE_TEXT, encoding="utf-8")
    status = {
        "samples": {
            "SRR_CTRL1": {"stage": "failed", "message": "exit code -9"},
            "SRR_CLONE1": {"stage": "failed", "message": "exit code -9"},
            "SRR_BULK1": {"stage": "failed", "message": "aria2c failed (exit 1)"},
            "SRR_DONE1": {"stage": "done"},
        }
    }
    (tmp_path / "outputs" / "lgt_ageing" / "out" / "status.json").write_text(json.dumps(status), encoding="utf-8")
    (tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").write_text(
        json.dumps({"SRR_DONE1": 1}), encoding="utf-8"
    )


def test_round1_increments_and_round2_swaps_bulk_preserving_headers(tmp_path):
    _setup_repo(tmp_path)
    r1 = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert r1["protected_retry"] == ["SRR_CLONE1", "SRR_CTRL1"]
    assert r1["pending_retry"] == ["SRR_BULK1"]
    assert r1["replaced"] == []
    assert r1["needs_retry"] is True
    counts1 = json.loads((tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").read_text(encoding="utf-8"))
    assert "SRR_DONE1" not in counts1
    assert counts1 == {"SRR_BULK1": 1, "SRR_CLONE1": 1, "SRR_CTRL1": 1}

    r2 = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert r2["protected_retry"] == ["SRR_CLONE1", "SRR_CTRL1"]
    assert r2["pending_retry"] == []
    assert len(r2["replaced"]) == 1
    assert r2["replaced"][0]["old_accession"] == "SRR_BULK1"
    assert r2["replaced"][0]["new_accession"] == "SRR_REP1"
    assert r2["replaced"][0]["reserve_file"] == "lgt_p2_001.toml"
    assert r2["needs_retry"] is True

    master_after = (tmp_path / "datasets" / "lgt_ageing.toml").read_text(encoding="utf-8")
    assert master_after.startswith("# Master header line 1\n# Keep this comment\n")
    assert "SRR_BULK1" not in master_after
    assert "SRR_REP1" in master_after
    assert "SRR_CLONE1" in master_after
    assert "SRR_CTRL1" in master_after

    reserve_after = (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_001.toml").read_text(encoding="utf-8")
    assert reserve_after.startswith("# Phase 2 reserve header\n")
    assert "SRR_REP1" not in reserve_after
    assert "SRR_REP2" in reserve_after

    counts2 = json.loads((tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").read_text(encoding="utf-8"))
    assert "SRR_BULK1" not in counts2
    assert counts2 == {"SRR_CLONE1": 2, "SRR_CTRL1": 2}
    log = json.loads((tmp_path / "outputs" / "queue" / "lgt_ageing_replaced.json").read_text(encoding="utf-8"))
    assert len(log) == 1 and log[0]["new_accession"] == "SRR_REP1"


def test_dry_run_makes_no_changes(tmp_path):
    _setup_repo(tmp_path)
    (tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").write_text(
        json.dumps({"SRR_BULK1": 1}), encoding="utf-8"
    )
    summary = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2, dry_run=True)
    assert len(summary["replaced"]) == 1
    assert "SRR_BULK1" in (tmp_path / "datasets" / "lgt_ageing.toml").read_text(encoding="utf-8")
    assert "SRR_REP1" in (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_001.toml").read_text(encoding="utf-8")
    assert not (tmp_path / "outputs" / "queue" / "lgt_ageing_replaced.json").exists()
    counts = json.loads((tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").read_text(encoding="utf-8"))
    assert counts == {"SRR_BULK1": 1}


def test_done_resets_previous_failure_count(tmp_path):
    _setup_repo(tmp_path)
    status = {"samples": {"SRR_BULK1": {"stage": "done"}, "SRR_DONE1": {"stage": "done"}}}
    (tmp_path / "outputs" / "lgt_ageing" / "out" / "status.json").write_text(json.dumps(status), encoding="utf-8")
    (tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").write_text(
        json.dumps({"SRR_BULK1": 1}), encoding="utf-8"
    )
    summary = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert summary["failed"] == []
    assert summary["needs_retry"] is False
    counts = json.loads((tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").read_text(encoding="utf-8"))
    assert counts == {}


def test_l2_15_quality_control_bulk_not_protected_and_stale_status_not_double_counted(tmp_path):
    # Ordinary bulk WGS run whose study title contains "Quality Control" must NOT be falsely protected
    qc_block = (
        '[[runs]]\naccession = "SRR_QC1"\nstudy = "PRJNA489865"\nmodality = "bulk"\n'
        'note = "Sequence Quality Control Phase 2"\n'
    )
    assert rfl.is_protected_block(qc_block) is False
    pos_ctrl_block = '[[runs]]\naccession = "SRR_PC1"\nmodality = "bulk"\nnote = "HPV16 positive control"\n'
    assert rfl.is_protected_block(pos_ctrl_block) is True

    # Stale status.json (unchanged `time` after a crash before status.json rewrite) must NOT double-increment
    _setup_repo(tmp_path)
    status_p = tmp_path / "outputs" / "lgt_ageing" / "out" / "status.json"
    status_p.write_text(json.dumps({
        "time": 1700000100.5,
        "samples": {"SRR_BULK1": {"stage": "failed", "message": "oom"}},
    }), encoding="utf-8")
    r1 = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert r1["stale_status"] is False and r1["pending_retry"] == ["SRR_BULK1"] and r1["replaced"] == []
    # Second call with identical status.json `time` must NOT increment count to 2 or replace SRR_BULK1
    r2 = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert r2["stale_status"] is True and r2["pending_retry"] == ["SRR_BULK1"] and r2["replaced"] == []
    # Fresh run updates `time` -> now increments to 2 and replaces SRR_BULK1
    status_p.write_text(json.dumps({
        "time": 1700000900.0,
        "samples": {"SRR_BULK1": {"stage": "failed", "message": "oom again"}},
    }), encoding="utf-8")
    r3 = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert r3["stale_status"] is False and len(r3["replaced"]) == 1 and r3["replaced"][0]["old_accession"] == "SRR_BULK1"


def test_l6_4_excludes_queue_lgt_collisions_evicted_and_unaged_and_updates_plan(tmp_path):
    _setup_repo(tmp_path)
    (tmp_path / "datasets" / "queue_lgt").mkdir(parents=True, exist_ok=True)
    # Waiting wave contains SRR_IN_Q5
    (tmp_path / "datasets" / "queue_lgt" / "lgt_005.toml").write_text(
        '[[runs]]\naccession = "SRR_IN_Q5"\nstudy = "PRJNA284338"\nmodality = "bulk"\n', encoding="utf-8"
    )
    # Evicted file must be skipped entirely
    (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_evicted_unaged.toml").write_text(
        '[[runs]]\naccession = "SRR_EVICT"\nstudy = "PRJEB15299"\nmodality = "bulk"\n', encoding="utf-8"
    )
    # Reserve file contains collision, unaged, clonal-in-metadata, and finally a clean aged bulk run
    (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_001.toml").write_text(
        "# Reserve\n\n"
        '[[runs]]\naccession = "SRR_IN_Q5"\nstudy = "PRJNA284338"\nmodality = "bulk"\n\n'
        '[[runs]]\naccession = "SRR_UNAGED"\nstudy = "PRJNA284338"\nmodality = "bulk"\n\n'
        '[[runs]]\naccession = "SRR_META_CLONAL"\nstudy = "PRJNA1206464"\nmodality = "bulk"\n\n'
        '[[runs]]\naccession = "SRR_CLEAN_AGED"\nstudy = "PRJNA284338"\nmodality = "bulk"\nnote = "Clean reserve"\n',
        encoding="utf-8",
    )
    (tmp_path / "datasets" / "sample_metadata.json").write_text(json.dumps({
        "SRR_EVICT": {"study": "PRJEB15299", "modality": "bulk", "donor_age_years": 50.0},
        "SRR_IN_Q5": {"study": "PRJNA284338", "modality": "bulk", "donor_age_years": 52.0},
        "SRR_UNAGED": {"study": "PRJNA284338", "modality": "bulk"},
        "SRR_META_CLONAL": {"study": "PRJNA1206464", "modality": "clonal", "donor_age_years": 60.0},
        "SRR_CLEAN_AGED": {"study": "PRJNA284338", "modality": "bulk", "donor_age_years": 64.0, "tissue": "Blood", "disease_arm": "normal"},
    }), encoding="utf-8")
    (tmp_path / "datasets" / "lgt_ageing_plan.json").write_text(json.dumps([
        {"order": 1, "wave": "Wave 0", "name": "SRR_CTRL1", "accession": "SRR_CTRL1"},
        {"order": 3, "wave": "Wave 1", "name": "SRR_BULK1", "accession": "SRR_BULK1", "study": "PRJNA284338", "donor_age_years": 40.0},
    ]), encoding="utf-8")
    (tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").write_text(
        json.dumps({"SRR_BULK1": 1}), encoding="utf-8"
    )

    res = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert len(res["replaced"]) == 1
    assert res["replaced"][0]["old_accession"] == "SRR_BULK1"
    assert res["replaced"][0]["new_accession"] == "SRR_CLEAN_AGED"

    plan_after = json.loads((tmp_path / "datasets" / "lgt_ageing_plan.json").read_text(encoding="utf-8"))
    swapped = [r for r in plan_after if r["accession"] == "SRR_CLEAN_AGED"]
    assert len(swapped) == 1
    assert swapped[0]["order"] == 3 and swapped[0]["wave"] == "Wave 1"
    assert swapped[0]["donor_age_years"] == 64.0
    assert not any(r["accession"] == "SRR_BULK1" for r in plan_after)


def test_l7_1_reserve_meta_filters_nonbulk_tumor_wga_lcl_pbsc_keeps_matched_pbmcs(tmp_path):
    _setup_repo(tmp_path)
    candidates = [
        ("SRR_PBSC", {"study": "PRJNA1058953", "modality": "bulk", "donor_age_years": 55.0, "tissue": "PBSC", "disease_arm": "normal"}),
        ("SRR_CRC", {"study": "PRJNA662695", "modality": "bulk", "donor_age_years": 62.0, "tissue": "colorectal cancer", "disease_arm": "normal"}),
        ("SRR_AML", {"study": "PRJNA1435821", "modality": "bulk", "donor_age_years": 60.0, "tissue": "bone marrow", "disease": "acute myeloid leukemia", "study_title": "AML paired tumor and normal PBMC WGS"}),
        ("SRR_HCC", {"study": "PRJNA273421", "modality": "bulk", "donor_age_years": 58.0, "tissue": "hepatocellular carcinoma"}),
        ("SRR_WGA", {"study": "PRJNA245456", "modality": "bulk", "donor_age_years": 42.0, "tissue": "brain", "study_title": "Single-neuron MDA WGA"}),
        ("SRR_LCL", {"study": "PRJNA489865", "modality": "bulk", "donor_age_years": 45.0, "tissue": "lymphoblastoid cell line"}),
        ("SRR_CELL", {"study": "PRJNA1452926", "modality": "bulk", "donor_age_years": 35.0, "cell_line": "HDF3", "tissue": "skin"}),
        ("SRR_MSC", {"study": "PRJNA481756", "modality": "bulk", "donor_age_years": 50.0, "tissue": "passaged mesenchymal stem cells"}),
        ("SRR_MIX", {"study": "PRJNA489865", "modality": "bulk", "donor_age_years": 40.0, "tissue": "DNA mix", "study_title": "SEQC2 benchmark"}),
        ("SRR_PBMC_OK", {"study": "PRJNA1435821", "modality": "bulk", "donor_age_years": 64.0, "tissue": "PBMC", "disease": "normal control", "study_title": "AML paired tumor and normal PBMC WGS"}),
    ]
    blocks = ["# Reserve\n"]
    for acc, m in candidates:
        blocks.append(f'[[runs]]\naccession = "{acc}"\nstudy = "{m["study"]}"\nmodality = "bulk"\n')
    (tmp_path / "datasets" / "queue_lgt_phase2" / "lgt_p2_001.toml").write_text("\n".join(blocks), encoding="utf-8")
    (tmp_path / "datasets" / "sample_metadata.json").write_text(
        json.dumps(dict(candidates)), encoding="utf-8"
    )
    (tmp_path / "outputs" / "queue" / "lgt_ageing_failed_counts.json").write_text(
        json.dumps({"SRR_BULK1": 1}), encoding="utf-8"
    )
    res = rfl.process_failed("lgt_ageing", tmp_path, reserve_dir="datasets/queue_lgt_phase2", max_fails=2)
    assert len(res["replaced"]) == 1
    assert res["replaced"][0]["new_accession"] == "SRR_PBMC_OK"


