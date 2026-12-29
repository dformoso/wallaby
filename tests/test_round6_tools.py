"""Focused Round 6 regression tests for build_cohort_5000.py, make_queue.py/find_wgs.py, and build_addon_cohorts.py."""
import ast
import importlib.util
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load(name, rel):
    if str(ROOT / "tools") not in sys.path:
        sys.path.insert(0, str(ROOT / "tools"))
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_build_cohort_5000_disease_normal_healthy_overrides_study_title():
    bc = _load("build_cohort_5000", "tools/archive/build_cohort_5000.py")
    assert bc.classify_mece_group({"disease": "Normal", "study_title": "Lung cancer cohort", "tissue_type": "whole blood"}) == "Blood / saliva"
    assert bc.classify_mece_group({"disease": "Healthy", "study_title": "Breast carcinoma WGS", "tissue_type": "colon"}) == "Solid tissue"
    assert bc.classify_mece_group({"disease": "Prostate cancer", "study_title": "Cancer WGS"}) == "Primary tumor"


def test_make_queue_write_batches_respects_out_and_find_wgs_passes_it(tmp_path):
    mq = _load("make_queue", "tools/archive/make_queue.py")
    custom = tmp_path / "custom_queue"
    names = mq.write_batches([{"accession": "SRR1", "study": "PRJ1", "bytes": 1000, "note": "ok"}], out=custom)
    assert names == ["queue_001"]
    assert (custom / "q001.toml").exists()
    assert (custom / "done").is_dir()
    assert mq.next_number(custom) == 2

    src = (ROOT / "tools" / "archive" / "find_wgs.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "write_batches"]
    assert len(calls) == 1
    assert any(kw.arg == "out" for kw in calls[0].keywords)


def test_build_addon_cohorts_render_toml_escapes_special_chars():
    ba = _load("build_addon_cohorts", "tools/archive/build_addon_cohorts.py")
    rep = {
        "cohort": "demo",
        "open_runs": [{
            "accession": "SRR1", "study": "PRJ1", "bytes": 123, "modality": "bulk", "wga": False,
            "tissue_context": "", "note": 'path C:\\tmp\\x\r\nline2 "q"',
        }],
    }
    text = ba.render_toml(rep, "d.fa", "r.fa")
    parsed = tomllib.loads(text)
    assert parsed["runs"][0]["note"] == 'path C:\\tmp\\x  line2 "q"'
