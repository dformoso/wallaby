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
