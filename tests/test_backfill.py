"""Unit tests for tools/backfill_failed.py and the removed donor-bases warning in wallaby/pipeline.py."""
import importlib.util
import json
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load_backfill():
    spec = importlib.util.spec_from_file_location("backfill_failed", ROOT / "tools" / "backfill_failed.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_toml(path, header, runs):
    lines = [header] if header else []
    for run in runs:
        if lines:
            lines.append("")
        lines.append("[[runs]]")
        for key, value in run.items():
            if isinstance(value, str):
                lines.append(f'{key} = "{value}"')
            else:
                lines.append(f"{key} = {value}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def test_detect_failed_ignores_non_sample_keys(tmp_path):
    bf = _load_backfill()
    status_p = tmp_path / "status.json"
    results_p = tmp_path / "results.json"
    status_p.write_text(
        json.dumps(
            {
                "samples": {
                    "SRR100": {"stage": "done"},
                    "SRR101": {"stage": "failed", "message": "boom"},
                    "recipient index": {"stage": "failed"},
                    "__init__": {"stage": "failed"},
                }
            }
        ),
        encoding="utf-8",
    )
    results_p.write_text(
        json.dumps(
            {
                "failures": {
                    "SRR102": "fastq-dump failed",
                    "SRR101": "duplicate failure",
                    "recipient index": "index error",
                    "donor index": "bad donor",
                }
            }
        ),
        encoding="utf-8",
    )
    assert bf.detect_failed(status_p, results_p) == ["SRR101", "SRR102"]


def test_blocklist_persistence_and_deduplication(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    queue_dir = tmp_path / "datasets" / "queue_te"
    queue_dir.mkdir(parents=True)
    blocklist = tmp_path / "outputs" / "queue" / "failed_accessions.txt"
    blocklist.parent.mkdir(parents=True)
    blocklist.write_text("# header comment\nSRR900\n\nSRR200\nSRR900\n", encoding="utf-8")

    status_p = tmp_path / "outputs" / "demo" / "out" / "status.json"
    status_p.parent.mkdir(parents=True)
    status_p.write_text(json.dumps({"samples": {"SRR200": {"stage": "failed"}, "SRR100": {"stage": "failed"}}}), encoding="utf-8")
    meta_p = tmp_path / "datasets" / "meta.json"
    meta_p.write_text("{}", encoding="utf-8")

    summary = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "missing_results.json"),
        blocklist=str(blocklist),
        target=0,
    )
    assert summary["failed"] == ["SRR100", "SRR200"]
    assert blocklist.read_text(encoding="utf-8").splitlines() == ["SRR100", "SRR200", "SRR900"]

    # Already-canonical blocklist must still persist newly permanently failed accessions
    status_p.write_text(json.dumps({"samples": {"SRR950": {"stage": "failed", "message": "fatal"}}}), encoding="utf-8")
    summary2 = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "missing_results.json"),
        blocklist=str(blocklist),
        target=0,
    )
    assert summary2["failed"] == ["SRR950"]
    assert blocklist.read_text(encoding="utf-8").splitlines() == ["SRR100", "SRR200", "SRR900", "SRR950"]


def test_prune_master_preserves_header_and_survivors(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    header = '# Header line 1\n# Header line 2\nname = "demo"\ncohort_target = 3'
    master_p = tmp_path / "datasets" / "demo.toml"
    _write_toml(
        master_p,
        header,
        [
            {"accession": "SRR001", "study": "PRJ1", "bytes": 1000, "note": "keep 1"},
            {"accession": "SRR002", "study": "PRJ2", "bytes": 2000, "note": "drop acc"},
            {"name": "sample_bad", "study": "PRJ3", "bytes": 3000, "note": "drop name"},
            {"accession": "SRR003", "study": "PRJ4", "bytes": 4000, "note": "keep 2"},
        ],
    )
    status_p = tmp_path / "status.json"
    status_p.write_text(
        json.dumps({"samples": {"SRR002": {"stage": "failed"}, "sample_bad": {"stage": "failed"}}}),
        encoding="utf-8",
    )
    queue_dir = tmp_path / "datasets" / "queue_te"
    queue_dir.mkdir(parents=True)
    meta_p = tmp_path / "meta.json"
    meta_p.write_text("{}", encoding="utf-8")

    summary = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "none.json"),
        blocklist=str(tmp_path / "outputs" / "queue" / "failed_accessions.txt"),
        target=2,
        prune_master=True,
    )
    assert summary["pruned"] == ["SRR002", "sample_bad"]
    assert summary["active"] == 2
    assert summary["needed"] == 0

    rebuilt = master_p.read_text(encoding="utf-8")
    assert rebuilt.startswith("# Header line 1\n# Header line 2\n")
    parsed = tomllib.loads(rebuilt)
    assert parsed["name"] == "demo"
    assert [r["accession"] for r in parsed["runs"]] == ["SRR001", "SRR003"]


def test_selection_matching_filters_and_tiebreakers(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    master_p = tmp_path / "datasets" / "demo.toml"
    _write_toml(
        master_p,
        'name = "demo"',
        [
            {"accession": "SRR_KEEP1", "study": "PRJ_OVER", "bytes": 50_000_000_000, "note": "keep"},
            {"accession": "SRR_KEEP2", "study": "PRJ_OVER", "bytes": 50_000_000_000, "note": "keep"},
            {"accession": "SRR_FAIL", "study": "PRJ_OLD", "bytes": 50_000_000_000, "note": "failed blood 40s"},
        ],
    )
    queue_dir = tmp_path / "datasets" / "queue_te"
    done_dir = queue_dir / "done"
    done_dir.mkdir(parents=True)
    _write_toml(done_dir / "te_001.toml", "# done", [{"accession": "SRR_DONE", "study": "PRJ_X", "bytes": 1}])
    _write_toml(done_dir / "q_backfill_001.toml", "# prior backfill", [{"accession": "SRR_OLD_BF", "study": "PRJ_X", "bytes": 1}])

    blocklist = tmp_path / "outputs" / "queue" / "failed_accessions.txt"
    blocklist.parent.mkdir(parents=True)
    blocklist.write_text("SRR_BLOCKED\n", encoding="utf-8")

    metadata = {
        "SRR_FAIL": {"accession": "SRR_FAIL", "study": "PRJ_OLD", "sample_group": "primary_blood", "donor_age_years": 44.0, "estimated_depth_x": 32.0},
        # Rejected candidates
        "SRR_SHALLOW": {"accession": "SRR_SHALLOW", "study": "PRJ_A", "sample_group": "primary_blood", "donor_age_years": 42.0, "estimated_depth_x": 15.0, "base_count": 46_000_000_000},
        "SRR_CTRL_CELL": {"accession": "SRR_CTRL_CELL", "study": "PRJ_A", "sample_group": "control_cell_line", "donor_age_years": 42.0, "estimated_depth_x": 32.0},
        "SRR_CTRL_PRIM": {"accession": "SRR_CTRL_PRIM", "study": "PRJ_A", "sample_group": "control_primary", "donor_age_years": 42.0, "estimated_depth_x": 32.0},
        "SRR_DONE": {"accession": "SRR_DONE", "study": "PRJ_A", "sample_group": "primary_blood", "donor_age_years": 42.0, "estimated_depth_x": 32.0},
        "SRR_BLOCKED": {"accession": "SRR_BLOCKED", "study": "PRJ_A", "sample_group": "primary_blood", "donor_age_years": 42.0, "estimated_depth_x": 32.0},
        # Wrong group / wrong decade
        "SRR_SOLID_40": {"accession": "SRR_SOLID_40", "study": "PRJ_A", "sample_group": "primary_solid", "donor_age_years": 45.0, "estimated_depth_x": 32.0},
        "SRR_BLOOD_70": {"accession": "SRR_BLOOD_70", "study": "PRJ_A", "sample_group": "primary_blood", "donor_age_years": 72.0, "estimated_depth_x": 32.0},
        # Matching group + decade, over-represented study
        "SRR_OVER": {"accession": "SRR_OVER", "study": "PRJ_OVER", "sample_group": "primary_blood", "donor_age_years": 45.0, "estimated_depth_x": 32.0},
        # Matching group + decade, low study count, depth farther from 30-35x
        "SRR_FAR": {"accession": "SRR_FAR", "study": "PRJ_NEW", "sample_group": "primary_blood", "donor_age_years": 41.0, "estimated_depth_x": 45.0, "base_count": 139_500_000_000},
        # Matching group + decade, low study count, depth in 30-35x -> tie-break by accession
        "SRR_BEST_B": {"accession": "SRR_BEST_B", "study": "PRJ_NEW", "sample_group": "primary_blood", "donor_age_years": 48.0, "estimated_depth_x": 33.0, "base_count": 102_300_000_000, "fastq_bytes": 50_000_000_000, "pairs": 340_000_000, "description": "age=48y normal (blood): Cohort B | ~33x (102 Gb, 50.0 GB)"},
        "SRR_BEST_A": {"accession": "SRR_BEST_A", "study": "PRJ_NEW", "sample_group": "primary_blood", "donor_age": "42 years", "estimated_depth_x": 32.5, "base_count": 100_750_000_000, "fastq_bytes": 49_000_000_000, "description": "age=42y normal (blood): Cohort A | ~33x (101 Gb, 49.0 GB)"},
        # Passes via base_count >= 60e9 even without estimated_depth_x
        "SRR_BC_ONLY": {"accession": "SRR_BC_ONLY", "study": "PRJ_BC", "sample_group": "primary_blood", "donor_age_years": 49.0, "base_count": 62_000_000_000},
    }
    meta_p = tmp_path / "datasets" / "te_cohort_metadata.json"
    meta_p.write_text(json.dumps(metadata), encoding="utf-8")
    status_p = tmp_path / "outputs" / "demo" / "out" / "status.json"
    status_p.parent.mkdir(parents=True)
    status_p.write_text(json.dumps({"samples": {"SRR_FAIL": {"stage": "failed"}}}), encoding="utf-8")

    # Dry run writes nothing
    dry = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "none.json"),
        blocklist=str(blocklist),
        target=3,
        prune_master=True,
        dry_run=True,
    )
    assert dry["dry_run"] is True
    assert dry["wrote"] is None
    assert dry["needed"] == 1
    assert dry["replacements"][0]["accession"] == "SRR_BEST_A"
    assert not list(queue_dir.glob("q_backfill_*.toml"))
    assert "SRR_FAIL" in master_p.read_text(encoding="utf-8")
    assert "SRR_FAIL" not in blocklist.read_text(encoding="utf-8")

    # Real run selects SRR_BEST_A, writes q_backfill_002.toml (001 already in done/), prunes SRR_FAIL
    first = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "none.json"),
        blocklist=str(blocklist),
        target=3,
        prune_master=True,
    )
    assert first["failed"] == ["SRR_FAIL"]
    assert first["pruned"] == ["SRR_FAIL"]
    assert first["active"] == 2
    assert first["needed"] == 1
    assert [r["accession"] for r in first["replacements"]] == ["SRR_BEST_A"]
    wrote_p = Path(first["wrote"])
    assert wrote_p.name == "q_backfill_002.toml"
    assert wrote_p.is_file()

    toml_text = wrote_p.read_text(encoding="utf-8")
    parsed = tomllib.loads(toml_text)
    assert len(parsed["runs"]) == 1
    entry = parsed["runs"][0]
    assert entry["accession"] == "SRR_BEST_A"
    assert entry["study"] == "PRJ_NEW"
    assert entry["bytes"] == 49_000_000_000
    assert "[backfill for SRR_FAIL]" in entry["note"]
    # Also matches tools/append_runs.py extraction regex
    assert re.findall(r'(?m)^accession = "(\w+)"', toml_text) == ["SRR_BEST_A"]

    # Idempotency: second run sees needed == 0 and writes no extra file
    second = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(status_p),
        results=str(tmp_path / "none.json"),
        blocklist=str(blocklist),
        target=3,
        prune_master=True,
    )
    assert second["pruned"] == []
    assert second["active"] == 3
    assert second["needed"] == 0
    assert second["replacements"] == []
    assert second["wrote"] is None
    assert [p.name for p in queue_dir.glob("q_backfill_*.toml")] == ["q_backfill_002.toml"]


def test_selection_prefers_recorded_age_and_base_count_fallback(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    _write_toml(tmp_path / "datasets" / "demo.toml", 'name = "demo"', [])
    queue_dir = tmp_path / "datasets" / "queue_te"
    queue_dir.mkdir(parents=True)
    meta_p = tmp_path / "meta.json"
    meta_p.write_text(
        json.dumps(
            {
                "SRR_NO_AGE": {"accession": "SRR_NO_AGE", "study": "PRJ1", "sample_group": "primary_solid", "estimated_depth_x": 32.0},
                "SRR_WITH_AGE": {"accession": "SRR_WITH_AGE", "study": "PRJ1", "sample_group": "primary_solid", "donor_age_years": 55.0, "base_count": 65_000_000_000},
            }
        ),
        encoding="utf-8",
    )
    summary = bf.run_backfill(
        dataset="demo",
        queue_dir=str(queue_dir),
        metadata=str(meta_p),
        status=str(tmp_path / "none.json"),
        results=str(tmp_path / "none.json"),
        blocklist=str(tmp_path / "block.txt"),
        target=1,
    )
    assert [r["accession"] for r in summary["replacements"]] == ["SRR_WITH_AGE"]


def test_pipeline_no_longer_emits_donor_bases_warning():
    source = (ROOT / "wallaby" / "pipeline.py").read_text(encoding="utf-8")
    assert "more than the page carries" not in source
    assert "carried = self.donor_length <= LIBRARY_BASES" in source
    assert 'sequences[each["name"]] if carried else ""' in source


def test_transient_fs_failure_retries_once_then_blocklists_on_repeat(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    master_p = tmp_path / "datasets" / "demo.toml"
    _write_toml(master_p, 'name = "demo"', [{"accession": "SRR_FLAKY", "study": "PRJ1", "bytes": 1000, "note": "clonal"}])
    queue_dir = tmp_path / "datasets" / "queue_te"
    queue_dir.mkdir(parents=True)
    blocklist = tmp_path / "outputs" / "queue" / "failed_accessions.txt"
    fs_retried = tmp_path / "outputs" / "queue" / "fs_retried.txt"
    status_p = tmp_path / "status.json"
    status_p.write_text(
        json.dumps({"samples": {"SRR_FLAKY": {"stage": "failed", "message": "fastq-dump quit with error code 3"}}}),
        encoding="utf-8",
    )
    meta_p = tmp_path / "meta.json"
    meta_p.write_text(
        json.dumps({"SRR_REP": {"accession": "SRR_REP", "study": "PRJ2", "cohort_group": "Blood / saliva", "estimated_depth_x": 32.0}}),
        encoding="utf-8",
    )

    # Without --prune-master, leave transient-FS failure alone for the post-batch pass
    held = bf.run_backfill(
        dataset="demo", queue_dir=str(queue_dir), metadata=str(meta_p), reserve_metadata=None,
        fs_retried=str(fs_retried), status=str(status_p), results=str(tmp_path / "none.json"),
        blocklist=str(blocklist), target=1, prune_master=False,
    )
    assert held["failed"] == [] and held["retried"] == [] and not fs_retried.exists()

    # First post-batch pass: prunes master, writes q_retry_001.toml, does NOT blocklist
    first = bf.run_backfill(
        dataset="demo", queue_dir=str(queue_dir), metadata=str(meta_p), reserve_metadata=None,
        fs_retried=str(fs_retried), status=str(status_p), results=str(tmp_path / "none.json"),
        blocklist=str(blocklist), target=1, prune_master=True,
    )
    assert first["failed"] == []
    assert first["retried"] == ["SRR_FLAKY"]
    assert first["pruned"] == ["SRR_FLAKY"]
    assert first["needed"] == 0
    assert Path(first["wrote_retry"]).name == "q_retry_001.toml"
    assert fs_retried.read_text(encoding="utf-8").splitlines() == ["SRR_FLAKY"]
    assert not blocklist.exists()

    # Second failure after retry: permanently blocklists and replaces from normalized cohort_group metadata
    second = bf.run_backfill(
        dataset="demo", queue_dir=str(queue_dir), metadata=str(meta_p), reserve_metadata=None,
        fs_retried=str(fs_retried), status=str(status_p), results=str(tmp_path / "none.json"),
        blocklist=str(blocklist), target=1, prune_master=True,
    )
    assert second["failed"] == ["SRR_FLAKY"]
    assert blocklist.read_text(encoding="utf-8").splitlines() == ["SRR_FLAKY"]
    assert [r["accession"] for r in second["replacements"]] == ["SRR_REP"]


def test_reserve_metadata_and_mocked_ena_and_default_target(tmp_path, monkeypatch):
    bf = _load_backfill()
    monkeypatch.chdir(tmp_path)
    assert bf.DEFAULT_TARGET == 4950
    _write_toml(tmp_path / "datasets" / "demo.toml", 'name = "demo"', [])
    queue_dir = tmp_path / "datasets" / "queue_te"
    queue_dir.mkdir(parents=True)
    meta_p = tmp_path / "meta.json"
    meta_p.write_text("{}", encoding="utf-8")
    reserve_p = tmp_path / "reserve.json"
    reserve_p.write_text("{}", encoding="utf-8")

    def fake_fetch(path, used_set, need=20, dry_run=False):
        data = {"SRR_ENA1": {"accession": "SRR_ENA1", "study": "PRJ_E", "cohort_group": "Solid tissue", "estimated_depth_x": 31.0, "base_count": 96_000_000_000}}
        path.write_text(json.dumps(data), encoding="utf-8")
        return data

    monkeypatch.setattr(bf, "fetch_ena_reserve", fake_fetch)
    summary = bf.run_backfill(
        dataset="demo", queue_dir=str(queue_dir), metadata=str(meta_p), reserve_metadata=str(reserve_p),
        status=str(tmp_path / "none.json"), results=str(tmp_path / "none.json"),
        blocklist=str(tmp_path / "block.txt"), target=1, fetch_ena=True,
    )
    assert [r["accession"] for r in summary["replacements"]] == ["SRR_ENA1"]
    assert summary["replacements"][0]["sample_group"] == "primary_solid"


def test_round3_backfill_min_base_count_and_age_range_bounds():
    bf = _load_backfill()
    assert bf.MIN_BASE_COUNT == 62_000_000_000
    assert bf.parse_age_years({"donor_age": "10-90 years"}) is None
    assert bf.parse_age_years({"donor_age": "100-50 years"}) is None
    assert bf.parse_age_years({"donor_age": "40-48 years"}) == 44.0
