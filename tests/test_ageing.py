"""Tests for wallaby.ageing: verdict states, Poisson bounds, calibration gate, locus selection, and cohort plan."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from wallaby.ageing import (  # noqa: E402
    CH_DRIVER_GENES,
    background_poisson_ub,
    canonical_kind,
    compute_ageing,
    garwood_poisson_ub,
)
from wallaby.results import _apply_cohort_plan, _compact_donor_catalog  # noqa: E402


def _base_doc(samples, transfers=(), contigs=None):
    return {
        "donor": {
            "contigs": contigs or [
                {"name": "v1", "label": "HPV18", "kind": "virus"},
                {"name": "fe1", "label": "Mariner", "kind": "foreign_euk_te"},
                {"name": "nc1", "label": "Archaea", "kind": "negative_control"},
                {"name": "ht1", "label": "L1HS", "kind": "human_te_control"},
            ]
        },
        "samples": samples,
        "transfers": list(transfers),
    }


def test_garwood_and_background_poisson_ub():
    assert abs(garwood_poisson_ub(0, 0.05) - 2.995732) < 1e-4
    assert garwood_poisson_ub(3, 0.05) > 7.0
    assert background_poisson_ub(0, 0.0, 0.05) == garwood_poisson_ub(0, 0.05)
    assert background_poisson_ub(2, 2.0, 0.05) < garwood_poisson_ub(2, 0.05)


def test_canonical_kind_aliases():
    assert canonical_kind("bacterial_te") == "bacterial_mge"
    assert canonical_kind("vector") == "negative_control"
    assert canonical_kind("control") == "negative_control"
    assert canonical_kind("foreign_euk_te") == "foreign_euk_te"
    assert canonical_kind("human_te_control") == "human_te_control"


def test_calibration_gate_and_ruled_out_verdict():
    # 50 HiFi samples at age 70 (~510 n_eff_70) with 0 foreign hits -> UB < 0.01/cell once calibrated
    samples = [
        {"name": "CTL1", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        *[
            {
                "name": f"H{i}", "stage": "done", "study": "S1", "tissue": "blood",
                "modality": "hifi", "donor_age_years": 70.0, "sample_group": "primary_blood",
                "longread_summary": {"n_eff_lr": 10.2, "germline_mei_recall": 0.92, "neg_ctrl_k": 0},
            }
            for i in range(50)
        ],
    ]
    viral_hit = {"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL1"], "mechanism_class": "break_capture"}
    ag = compute_ageing(_base_doc(samples, [viral_hit]))
    assert ag["calibration"]["passed"] is True
    assert ag["kpis"]["n_eff_70"] >= 500.0
    assert ag["verdict"]["status"] in ("ruled_out_driver", "ruled_out_minor")

    # Without viral baseline hit, calibration blocks ruled_out verdict
    ag_uncal = compute_ageing(_base_doc(samples, []))
    assert ag_uncal["calibration"]["passed"] is False
    assert ag_uncal["verdict"]["status"] == "gathering_power"


def test_locus_selection_gate_and_ch_driver_exclusion():
    samples = [{"name": "S1", "stage": "done", "study": "ST1", "tissue": "blood", "modality": "hifi", "donor_age_years": 60.0}]
    # 29 hits -> underpowered; add 1 CH driver -> still 29 non-CH hits (underpowered)
    transfers = [
        {"id": i + 1, "tier": 1, "virus": "fe1", "samples": ["S1"], "where": "intron", "genes": "FOO"}
        for i in range(29)
    ]
    transfers.append({"id": 30, "tier": 1, "virus": "fe1", "samples": ["S1"], "where": "exon", "genes": next(iter(CH_DRIVER_GENES))})
    ag = compute_ageing(_base_doc(samples, transfers))
    assert ag["locus_selection"]["powered"] is False
    assert ag["locus_selection"]["ch_drivers_excluded"]["count"] == 1
    assert ag["locus_selection"]["n_hits"] == 29

    # Add 1 more non-CH hit -> powered (30 hits)
    transfers.append({"id": 31, "tier": 2, "virus": "fe1", "samples": ["S1"], "where": "intergenic", "genes": ""})
    ag2 = compute_ageing(_base_doc(samples, transfers))
    assert ag2["locus_selection"]["powered"] is True
    assert ag2["locus_selection"]["n_hits"] == 30


def test_cohort_plan_and_catalog_compaction():
    plan = [
        {"order": 1, "wave": "Wave 0", "name": "CTL1", "study": "P0"},
        {"order": 2, "wave": "Wave 1", "name": "S2", "study": "P1"},
        {"order": 3, "wave": "Wave 1", "name": "S3", "study": "P1"},
    ]
    merged = _apply_cohort_plan([{"name": "S2", "stage": "done"}], plan, failures={"S3": "net"})
    assert [r["name"] for r in merged] == ["CTL1", "S2", "S3"]
    assert [r["stage"] for r in merged] == ["queued", "done", "failed"]
    assert merged[1]["wave"] == "Wave 1"

    # Also verify Path input loads JSON safely (as passed by pipeline.py)
    import json, tempfile
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "plan.json"
        p.write_text(json.dumps(plan), encoding="utf-8")
        merged_p = _apply_cohort_plan([{"name": "S2", "stage": "done"}], p)
        assert [r["name"] for r in merged_p] == ["CTL1", "S2", "S3"]
        assert _apply_cohort_plan([{"name": "S2", "stage": "done"}], Path(td) / "missing.json") == [{"name": "S2", "stage": "done"}]

    big_contigs = [{"name": f"d{i}", "label": f"D{i}", "kind": "foreign_euk_te"} for i in range(2500)]
    big_lib = [{"name": f"d{i}", "label": f"D{i}", "sequence": "ACGT" * 20} for i in range(2500)]
    big_screen = {"donors": [{"name": f"d{i}"} for i in range(2500)], "cells": []}
    comp_c, comp_l, comp_s, total, counts = _compact_donor_catalog(big_contigs, big_lib, [{"virus": "d7"}], big_screen, max_contigs=2000)
    assert total == 2500
    assert len(comp_c) == 2500
    assert len(comp_l) == 2500 and all(e["sequence"] == "" for e in comp_l)
    assert len(comp_s["donors"]) == 2500 and comp_s["total_donors"] == 2500
    assert counts["foreign_euk_te"] == 2500


def test_canonicalize_document_donors_merges_aliases():
    from wallaby.results import _canonicalize_document_donors

    aliases = {
        "NC_001802.1": "K03455.1",
        "gnl|uv|J02400.1:1-5243-49": "NC_001669.1",
    }
    doc = {
        "donor": {
            "contigs": [
                {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719},
                {"name": "NC_001802.1", "label": "Human immunodeficiency virus 1", "kind": "virus", "length": 9181},
                {"name": "NC_001669.1", "label": "sv40", "kind": "virus", "length": 5243},
                {"name": "gnl|uv|J02400.1:1-5243-49", "label": "Simian virus 40", "kind": "negative_control", "length": 5292},
            ],
        },
        "library": [
            {"name": "K03455.1", "label": "HIV-1", "sequence": ""},
            {"name": "NC_001802.1", "label": "Human immunodeficiency virus 1", "sequence": ""},
            {"name": "NC_001669.1", "label": "sv40", "sequence": ""},
            {"name": "gnl|uv|J02400.1:1-5243-49", "label": "Simian virus 40", "sequence": ""},
        ],
        "screen": {
            "donors": [
                {"name": "K03455.1"},
                {"name": "NC_001802.1"},
                {"name": "NC_001669.1"},
                {"name": "gnl|uv|J02400.1:1-5243-49"},
            ],
            "total_donors": 4,
            "cells": [],
        },
        "samples": [
            {
                "name": "S1",
                "donor_depth": {
                    "contigs": [
                        {"name": "K03455.1", "length": 9719, "reads": 403, "strong": 400, "mean": [1.0, 2.0]},
                        {"name": "NC_001802.1", "length": 9181, "reads": 328, "strong": 325, "mean": [0.5, 1.0]},
                        {"name": "gnl|uv|J02400.1:1-5243-49", "length": 5292, "reads": 10, "strong": 9},
                        {"name": "NC_001669.1", "length": 5243, "reads": 5, "strong": 5},
                    ]
                },
            }
        ],
        "loci": [
            {
                "key": "S1:1",
                "viruses": {"NC_001802.1": 3, "K03455.1": 2},
                "breakpoints": [{"donor_chrom": "NC_001802.1", "donor": 9067}],
                "detail": [[2, "S1.1", [[100, 149, 0, 0, "+"]], [[9067, 9133, 84, 0, "+", "NC_001802.1"]], 3]],
            },
        ],
        "transfers": [
            {"id": 1, "virus": "NC_001802.1", "viruses": {"NC_001802.1": 3, "K03455.1": 2}, "joins": [{"donor_chrom": "NC_001802.1", "donor": 9067}], "breakpoint": {"donor_chrom": "NC_001802.1", "donor": 9067}},
        ],
    }
    _canonicalize_document_donors(doc, aliases, offsets={"NC_001802.1": 454})
    assert [c["name"] for c in doc["donor"]["contigs"]] == ["K03455.1", "NC_001669.1"]
    assert [e["name"] for e in doc["library"]] == ["K03455.1", "NC_001669.1"]
    assert [d["name"] for d in doc["screen"]["donors"]] == ["K03455.1", "NC_001669.1"]
    assert doc["screen"]["total_donors"] == 2
    assert doc["donor"]["library_counts"] == {"virus": 2}
    dd = {c["name"]: c for c in doc["samples"][0]["donor_depth"]["contigs"]}
    assert set(dd) == {"K03455.1", "NC_001669.1"}
    assert dd["K03455.1"]["reads"] == 731 and dd["K03455.1"]["strong"] == 725
    assert dd["K03455.1"]["mean"] == [1.5, 3.0]
    assert dd["NC_001669.1"]["reads"] == 15 and dd["NC_001669.1"]["length"] == 5243
    assert doc["loci"][0]["viruses"] == {"K03455.1": 5}
    assert doc["loci"][0]["breakpoints"][0] == {"donor_chrom": "K03455.1", "donor": 9521}
    assert doc["loci"][0]["detail"][0][3][0] == [9521, 9587, 84, 0, "+", "K03455.1"]
    tr = doc["transfers"][0]
    assert tr["virus"] == "K03455.1" and tr["viruses"] == {"K03455.1": 5}
    assert tr["joins"][0] == {"donor_chrom": "K03455.1", "donor": 9521}
    assert tr["breakpoint"] == {"donor_chrom": "K03455.1", "donor": 9521}
