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


def test_schema_v2_and_strict_json_no_nan_inf():
    import json

    samples = [
        {"name": "CTL1", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        {"name": "C1", "stage": "done", "study": "PRJNA1206464", "tissue": "blood", "modality": "clonal",
         "donor_age_years": 45.0, "donor_sex": "female", "sample_group": "primary_blood", "sequenced": 400_000_000},
    ]
    viral_hit = {"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL1"], "mechanism_class": "break_capture"}
    ag = compute_ageing(_base_doc(samples, [viral_hit]))
    assert ag["schema_version"] == 2
    assert set(("qa_status", "qa_headline", "qb_status", "qb_headline", "causal_boundary")) <= set(ag["verdict"])
    assert set(("n_eff_60plus", "ub95_60plus", "ub95_60plus_lethal_adj", "ub95_60plus_lethal_50",
                "score_stat", "score_p", "mh_rr", "mh_p", "neg_ctrl_raw_k")) <= set(ag["kpis"])
    assert isinstance(ag["funnel"], list) and len(ag["funnel"]) == 5
    assert isinstance(ag["bulk_lane"], dict)
    assert isinstance(ag["study_coverage"], list)
    # Strict JSON check: zero NaN/Infinity anywhere in payload
    dumped = json.dumps(ag, allow_nan=False)
    assert '"schema_version": 2' in dumped


def test_bug1_numerator_denominator_lock_and_bulk_lane():
    samples = [
        {"name": "C1", "stage": "done", "study": "S_CLON", "tissue": "blood", "modality": "clonal",
         "donor_age_years": 70.0, "sample_group": "primary_blood", "sequenced": 400_000_000},
        {"name": "B1", "stage": "done", "study": "PRJNA630677", "tissue": "coronary artery", "modality": "bulk",
         "donor_age_years": 54.0, "sample_group": "primary_solid", "sequenced": 400_000_000},
        {"name": "B2", "stage": "done", "study": "PRJNA1116808", "tissue": "Periodontium", "modality": "bulk",
         "donor_age_years": 68.0, "sample_group": "primary_solid", "sequenced": 400_000_000},
    ]
    transfers = [
        {"id": 1, "tier": 1, "virus": "fe1", "samples": ["B1"], "chr": "chr4", "start": 1000, "where": "intron", "genes": "FOO"},
        {"id": 2, "tier": 2, "virus": "fe1", "samples": ["B2"], "chr": "chr2", "start": 2000, "where": "intergenic", "genes": ""},
    ]
    ag = compute_ageing(_base_doc(samples, transfers))
    # Bulk calls MUST NOT leak into single-cell foreign_k or locus_selection
    assert ag["kpis"]["foreign_k"] == 0
    assert ag["kpis"]["n_samples_aged"] == 1
    assert ag["kpis"]["n_eff_70"] == 0.85
    assert ag["funnel"] == [2, 2, 2, 0, 0]
    assert ag["locus_selection"]["n_hits"] == 0
    # Bulk calls go cleanly to bulk_lane
    bl = ag["bulk_lane"]
    assert bl["n_samples_aged"] == 2
    assert bl["n_studies"] == 2
    assert bl["foreign_k_tier12"] == 2
    assert bl["vaf_available"] is False
    assert [h["id"] for h in bl["hits"]] == [1, 2]


def test_bug2_excludes_control_lab_tool_numt_and_cross_donor_preserves_intradonor_clone():
    contigs = [
        {"name": "v1", "label": "HPV18", "kind": "virus"},
        {"name": "pb", "label": "piggyBac", "kind": "foreign_euk_te", "info": {"lab_tool_risk": "true"}},
        {"name": "pig_mt", "label": "Sus_scrofa_mt", "kind": "euk_microbe_diet"},
        {"name": "fe1", "label": "DF000006143", "kind": "foreign_euk_te"},
    ]
    samples = [
        {"name": "CTRL", "stage": "done", "study": "P0", "modality": "clonal", "donor_age_years": 50.0, "sample_group": "control_cell_line"},
        # Two colonies from the SAME biological donor in PRJNA1206464 (45F)
        {"name": "D1_A", "stage": "done", "study": "PRJNA1206464", "biosample": "SAMN1", "modality": "clonal",
         "donor_age_years": 45.0, "donor_sex": "female", "sample_group": "primary_blood"},
        {"name": "D1_B", "stage": "done", "study": "PRJNA1206464", "biosample": "SAMN2", "modality": "clonal",
         "donor_age_years": 45.0, "donor_sex": "female", "sample_group": "primary_blood"},
        # A different biological donor (55M)
        {"name": "D2_A", "stage": "done", "study": "PRJNA1206464", "biosample": "SAMN3", "modality": "clonal",
         "donor_age_years": 55.0, "donor_sex": "male", "sample_group": "primary_blood"},
    ]
    transfers = [
        # 1. Engineered piggyBac in control_cell_line -> excluded
        {"id": 1, "tier": 1, "virus": "pb", "samples": ["CTRL"], "lab_tool_risk": True, "where": "exon", "genes": "TP53"},
        # 2. Lab tool even in primary sample -> excluded
        {"id": 2, "tier": 1, "virus": "pb", "samples": ["D1_A"], "where": "intron", "genes": "FOO"},
        # 3. mtDNA hitting human NUMT MTATP6P14 -> excluded (even without explicit numt_paralog flag)
        {"id": 3, "tier": 2, "virus": "pig_mt", "samples": ["D1_A"], "where": "intron", "genes": "MTATP6P14"},
        # 4. Explicit numt_paralog flag -> excluded
        {"id": 4, "tier": 2, "virus": "fe1", "samples": ["D1_A"], "flags": [{"code": "numt_paralog", "text": "NUMT"}], "where": "intron", "genes": "BAR"},
        # 5. Cross-donor shared polymorphic germline repeat (D1_A + D2_A = 2 unrelated donors) -> excluded
        {"id": 5, "tier": 2, "virus": "fe1", "samples": ["D1_A", "D2_A"], "where": "intron", "genes": "BAZ"},
        # 6. Genuine intra-donor somatic lineage clone shared by two colonies of SAME donor (D1_A + D1_B) -> KEPT once!
        {"id": 6, "tier": 1, "virus": "fe1", "samples": ["D1_A", "D1_B"], "where": "intron", "genes": "REAL1"},
    ]
    ag = compute_ageing(_base_doc(samples, transfers, contigs=contigs))
    assert ag["kpis"]["foreign_k"] == 1
    assert ag["locus_selection"]["n_hits"] == 1
    assert ag["funnel"] == [6, 6, 2, 2, 1]
    # NUMT calls map to human_paralog in mechanism_matrix
    mm = ag["mechanism_matrix"]
    paralog_row = mm["rows"].index("human_paralog")
    diet_col = mm["cols"].index("euk_microbe_diet")
    assert mm["all"][paralog_row][diet_col] == 1


def test_bug3_calibration_mei_scope_and_neg_ctrl_raw_alarm():
    contigs = [
        {"name": "v1", "label": "HPV18", "kind": "virus"},
        {"name": "nc_arc", "label": "Pyrolobus", "kind": "negative_control", "info": {"sub_kind": "extremophile_archaea"}},
        {"name": "nc_vec", "label": "pFosill-2", "kind": "negative_control", "info": {"sub_kind": "lab_vector"}},
    ]
    # Short-read-only cohort: MEI recall is scoped to long-read (longread_pending), so Wave 0 viral pass calibrates short-read
    sr_samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        {"name": "C1", "stage": "done", "study": "S1", "modality": "clonal", "donor_age_years": 70.0, "sample_group": "primary_blood"},
    ]
    # pFosill lab_vector held at T3/T5 must NOT trigger neg_ctrl_raw_k alarm
    transfers_clean = [
        {"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL"]},
        {"id": 2, "tier": 5, "raw_tier": 1, "held": 1, "is_vector": True, "virus": "nc_vec", "samples": ["C1"]},
    ]
    ag = compute_ageing(_base_doc(sr_samples, transfers_clean, contigs=contigs))
    assert ag["calibration"]["passed"] is True
    assert ag["calibration"]["germline_mei_required"] is False
    assert ag["calibration"]["mei_scope"] == "longread_pending"
    assert ag["kpis"]["neg_ctrl_raw_k"] == 0
    assert ag["kpis"]["neg_ctrl_k"] == 0

    # Non-vector archaea negative control with raw_tier <= 2 (5-tier blocked) triggers label-blind alarm & widens bound!
    transfers_alarm = [
        *transfers_clean,
        {"id": 3, "tier": 5, "raw_tier": 2, "is_control": True, "virus": "nc_arc", "samples": ["C1"]},
    ]
    ag_alarm = compute_ageing(_base_doc(sr_samples, transfers_alarm, contigs=contigs))
    assert ag_alarm["kpis"]["neg_ctrl_raw_k"] == 1
    assert ag_alarm["kpis"]["neg_ctrl_k"] == 1
    assert ag_alarm["calibration"]["neg_ctrl_floor_ok"] is False
    assert ag_alarm["kpis"]["bound_method"] == "zech_helene_bg"

    # Once HiFi samples exist without a configured truth BED, mei_scope is longread_no_truth (non-blocking)
    lr_samples = [
        *sr_samples,
        {"name": "H1", "stage": "done", "study": "S2", "modality": "hifi", "donor_age_years": 70.0, "sample_group": "primary_blood",
         "longread_summary": {"n_eff_lr": 6.6, "germline_mei_recall": None, "germline_mei_hits": 1200, "neg_ctrl_k": 0}},
    ]
    ag_lr = compute_ageing(_base_doc(lr_samples, transfers_clean, contigs=contigs))
    assert ag_lr["calibration"]["germline_mei_required"] is False
    assert ag_lr["calibration"]["mei_scope"] == "longread_no_truth"
    assert ag_lr["calibration"]["germline_mei_hits_total"] == 1200
    assert ag_lr["calibration"]["passed"] is True
    # L5-5: per-modality slice mod:hifi honors mei_required=False matching global calibration
    assert ag_lr["slices"]["mod:hifi"]["verdict"]["status"] != "gathering_power" or ag_lr["verdict"]["status"] == "gathering_power"

    # When a truth BED IS configured and recall < 85%, calibration blocks as expected
    lr_samples_fail = [
        *sr_samples,
        {"name": "H1", "stage": "done", "study": "S2", "modality": "hifi", "donor_age_years": 70.0, "sample_group": "primary_blood",
         "longread_summary": {"n_eff_lr": 6.6, "germline_mei_recall": 0.72, "neg_ctrl_k": 0}},
    ]
    ag_lr_fail = compute_ageing(_base_doc(lr_samples_fail, transfers_clean, contigs=contigs))
    assert ag_lr_fail["calibration"]["germline_mei_required"] is True
    assert ag_lr_fail["calibration"]["mei_scope"] == "longread"
    assert ag_lr_fail["calibration"]["passed"] is False


def test_bug4_real_gencode_v50_and_loeuf_locus_selection():
    from wallaby.loeuf_genes import GENCODE_V50_FRACS, LOEUF_CONSTRAINED_GENES, WITHIN_EXON_ESSENTIAL_FRAC

    assert len(LOEUF_CONSTRAINED_GENES) >= 3000
    assert {"DYNC1H1", "KMT2D", "CHD7", "CREBBP", "CTCF"} <= LOEUF_CONSTRAINED_GENES
    assert abs(sum(GENCODE_V50_FRACS.values()) - 1.0) < 1e-4
    # Must NOT be the bogus hardcoded 8% + 2% = 10%
    assert GENCODE_V50_FRACS["essential_coding_ccre"] < 0.015
    assert 0.10 < WITHIN_EXON_ESSENTIAL_FRAC < 0.20

    # Powered test (30 hits: 6 constrained exons [real HGNC symbols without essential_gene flag], 6 other exons, 18 introns)
    samples = [
        {"name": "Y1", "stage": "done", "study": "S1", "modality": "hifi", "donor_age_years": 25.0},
        {"name": "O1", "stage": "done", "study": "S1", "modality": "hifi", "donor_age_years": 75.0},
    ]
    constrained_syms = ["DYNC1H1", "KMT2D", "CHD7", "SCN1A", "CREBBP", "EP300"]
    transfers = []
    tid = 1
    for g in constrained_syms:
        transfers.append({"id": tid, "tier": 1, "virus": "fe1", "samples": ["Y1"], "where": "exon", "genes": g})
        tid += 1
    for i in range(6):
        transfers.append({"id": tid, "tier": 1, "virus": "fe1", "samples": ["O1"], "where": "exon", "genes": f"OR4F{i + 1}"})
        tid += 1
    for i in range(9):
        transfers.append({"id": tid, "tier": 2, "virus": "fe1", "samples": ["Y1"], "where": "intron", "genes": "INTR1"})
        tid += 1
    for i in range(9):
        transfers.append({"id": tid, "tier": 2, "virus": "fe1", "samples": ["O1"], "where": "intron", "genes": "INTR2"})
        tid += 1

    ag = compute_ageing(_base_doc(samples, transfers))
    ls = ag["locus_selection"]
    assert ls["powered"] is True
    assert ls["n_hits"] == 30
    assert "open chromatin" not in ls["adjustment"].lower()
    assert "mappability covariate model is applied" in ls["adjustment"].lower()
    by_b = {b["key"]: b for b in ls["bins"]}
    assert by_b["essential_coding_ccre"]["obs"] == 6
    assert by_b["nonessential_exon"]["obs"] == 6
    assert by_b["harmless_intron"]["obs"] == 18
    assert ls["within_exon"]["essential_obs"] == 6
    assert ls["within_exon"]["nonessential_obs"] == 6
    assert ls["within_exon"]["or_essential_vs_nonessential"] > 1.0
    assert ls["within_exon"]["p_value"] < 0.01
    # Young has 6/15 constrained, Old has 0/15 constrained -> shift OR = 0.0, Fisher p < 0.05
    assert ls["young_vs_old_shift"]["young_essential"] == 6
    assert ls["young_vs_old_shift"]["old_essential"] == 0
    assert ls["young_vs_old_shift"]["or_old_vs_young"] == 0.0
    assert ls["young_vs_old_shift"]["p_value"] < 0.05


def test_bug5_biological_donor_clustering_prjna1206464_and_prjna948890():
    from wallaby.ageing import biological_donor_id

    # Reproduce PRJNA1206464's exact 160-colony, 6-donor structure (unique SAMN per colony!)
    donor_specs = [
        (19.0, "female", "Illumina NovaSeq X", 24),
        (45.0, "female", "Illumina NovaSeq X", 33),
        (48.0, "male", "Illumina NovaSeq X", 39),
        (55.0, "male", "Illumina NovaSeq X", 30),
        (64.0, "female", "Illumina NovaSeq 6000", 19),
        (68.0, "female", "Illumina NovaSeq X", 15),
    ]
    samples = []
    idx = 0
    for age, sex, inst, cnt in donor_specs:
        for _ in range(cnt):
            idx += 1
            samples.append({
                "name": f"SRR_{idx}", "stage": "done", "study": "PRJNA1206464",
                "study_title": "Clonal evolution of hematopoietic stem cells in normal donor samples",
                "biosample": f"SAMN_{idx}", "tissue": "peripheral blood stem cell apheresis",
                "modality": "clonal", "donor_age_years": age, "donor_sex": sex,
                "instrument": inst, "disease_arm": "disease", "sample_group": "primary_blood",
            })
    # Plus PRJNA948890's 6 bulk liver runs across 3 biological donors (PHH + HHO pairs)
    for tag, age, sex in (("PY39a", 39.0, "female"), ("PY53", 53.0, "male"), ("PY61", 61.0, "female")):
        for kind in ("PHH", "HHO"):
            idx += 1
            samples.append({
                "name": f"LIV_{idx}", "stage": "done", "study": "PRJNA948890",
                "biosample": f"SAMN_{idx}", "tissue": "Liver", "modality": "bulk",
                "donor_age_years": age, "donor_sex": sex, "sample_title": f"{kind},{tag},{sex},{int(age)} yr.",
                "sample_group": "primary_solid",
            })

    assert len({biological_donor_id(s) for s in samples if s["study"] == "PRJNA1206464"}) == 6
    assert len({biological_donor_id(s) for s in samples if s["study"] == "PRJNA948890"}) == 3

    ag = compute_ageing(_base_doc(samples, []))
    cov = {r["study"]: r for r in ag["study_coverage"]}
    assert cov["PRJNA1206464"]["n_plan"] == 160
    assert cov["PRJNA1206464"]["n_donors"] == 6
    assert "disease_arm" not in cov["PRJNA1206464"]["confounds"]
    assert "low_donor_n" in cov["PRJNA1206464"]["confounds"]
    assert "sequencer_by_donor" in cov["PRJNA1206464"]["confounds"]
    assert cov["PRJNA948890"]["n_donors"] == 3
    assert cov["PRJNA948890"]["role"] == "bulk_clonal_lane"

    # NovaSeq X (141 colonies, 5 donors) -> paired_strata with low_donor_n; NovaSeq 6000 (19 colonies, 1 donor) -> upper_bound_only
    assert len(ag["paired_strata"]) == 1
    assert ag["paired_strata"][0]["n_samples"] == 141
    assert ag["paired_strata"][0]["n_donors"] == 5
    assert "low_donor_n" in ag["paired_strata"][0]["confounds"]
    assert len(ag["upper_bound_only_strata"]) == 1
    assert ag["upper_bound_only_strata"][0]["n_donors"] == 1


def test_a1_exact_stratified_poisson_score_test_k0_rising_and_negctrl_cancel():
    from wallaby.ageing import stratified_poisson_score_test

    # 1. k=0 across multiple strata -> zero score, p=1.0, slope=0.0 (NO IVW divide-by-zero!)
    z_strata = [
        [(f"A{i}", 20.0 + 10.0 * i, 10.0, 0, 0) for i in range(6)],
        [(f"B{i}", 15.0 + 10.0 * i, 5.0, 0, 0) for i in range(6)],
    ]
    res0 = stratified_poisson_score_test(z_strata)
    assert res0["score_stat"] == 0.0
    assert res0["score_p"] == 1.0
    assert res0["slope_per_10y"] == 0.0
    assert res0["ci95"] == [0.0, 0.0]

    # 2. Equal rise in k_foreign and k_negctrl -> cancels jointly!
    cancel_strata = [[(f"D{i}", 20.0 + 10.0 * i, 10.0, i, i) for i in range(6)]]
    res_cancel = stratified_poisson_score_test(cancel_strata)
    assert res_cancel["score_stat"] == 0.0
    assert res_cancel["slope_per_10y"] == 0.0
    assert res_cancel["score_p"] == 1.0

    # 3. Genuine linear rise across 2 independent calibrated cohorts -> verdict "supported" / qa "rising" / qb "plausible_test_selection"
    samples = [{"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000}]
    transfers = [{"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL"]}]
    tid = 2
    for study, mod, n_eff in (("ST_A", "hifi", 10.0), ("ST_B", "clonal", 0.85)):
        for i in range(10):
            age = 15.0 + 7.0 * i  # 15..78 yr
            sname = f"{study}_{i}"
            s = {
                "name": sname, "stage": "done", "study": study, "biosample": f"BIO_{sname}",
                "tissue": "blood", "modality": mod, "donor_age_years": age, "sample_group": "primary_blood",
            }
            if mod == "hifi":
                s["longread_summary"] = {"n_eff_lr": n_eff, "germline_mei_recall": 0.92, "neg_ctrl_k": 0}
            samples.append(s)
            # Monotonically rising hits with age
            n_hits = max(0, i - 5)  # 0 for young, 1..4 for oldest
            for _ in range(n_hits):
                transfers.append({"id": tid, "tier": 1, "virus": "fe1", "samples": [sname], "where": "intron", "genes": "G"})
                tid += 1

    ag = compute_ageing(_base_doc(samples, transfers))
    assert ag["kpis"]["n_studies_paired"] == 2
    assert ag["kpis"]["score_stat"] > 0
    assert ag["kpis"]["score_p"] < 0.01
    assert ag["kpis"]["slope_per_10y"] > 0
    assert ag["verdict"]["status"] == "supported"
    assert ag["verdict"]["qa_status"] == "rising"
    assert ag["verdict"]["qb_status"] == "plausible_test_selection"


def test_a3_dual_age70_and_age60plus_ceilings_and_ont_zero():
    # Young-only HiFi cohort (age 25): tight Age-70 linear ceiling, but ZERO Age 60+ coverage!
    young_samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        *[
            {"name": f"Y{i}", "stage": "done", "study": "S_Y", "modality": "hifi", "donor_age_years": 25.0,
             "sample_group": "primary_blood", "longread_summary": {"n_eff_lr": 10.0, "germline_mei_recall": 0.92, "neg_ctrl_k": 0}}
            for i in range(10)
        ],
    ]
    ag_y = compute_ageing(_base_doc(young_samples, [{"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL"]}]))
    assert ag_y["kpis"]["n_eff_70"] > 35.0
    assert ag_y["kpis"]["ub95_70"] is not None
    assert ag_y["kpis"]["n_eff_60plus"] == 0.0
    assert ag_y["kpis"]["ub95_60plus"] is None

    # Elderly ONT brain cohort (no duplex BAMs -> n_eff = 0.0 strictly!)
    ont_samples = [
        {"name": f"ONT{i}", "stage": "done", "study": "PRJNA1376494", "tissue": "prefrontal cortex",
         "modality": "ont", "donor_age_years": 70.0 + i, "sample_group": "primary_solid",
         "longread_summary": {"n_eff_lr": 0.0, "germline_mei_recall": None, "neg_ctrl_k": 0}}
        for i in range(12)
    ]
    # Also ONT without longread_summary must STILL get 0.0
    ont_samples.append({
        "name": "ONT_NOSUM", "stage": "done", "study": "PRJNA1376494", "tissue": "prefrontal cortex",
        "modality": "ont", "donor_age_years": 85.0, "sample_group": "primary_solid", "sequenced": 100_000_000,
    })
    ag_ont = compute_ageing(_base_doc(ont_samples, []))
    assert ag_ont["kpis"]["n_eff_70"] == 0.0
    assert ag_ont["kpis"]["n_eff_70_ont"] == 0.0
    assert ag_ont["kpis"]["n_eff_60plus"] == 0.0
    assert ag_ont["kpis"]["ub95_60plus"] is None
    assert ag_ont["study_coverage"][0]["role"] == "ont_uncalibrated"

    # Elderly HiFi cohort (age 75, 10 samples * 8.0 n_eff = 80 elderly cells, 85.71 age-70 cells)
    old_hifi = [
        {"name": f"O{i}", "stage": "done", "study": "S_O", "modality": "hifi", "donor_age_years": 75.0,
         "sample_group": "primary_blood", "longread_summary": {"n_eff_lr": 8.0, "germline_mei_recall": 0.92, "neg_ctrl_k": 0}}
        for i in range(10)
    ]
    ag_o = compute_ageing(_base_doc(old_hifi, []))
    assert ag_o["kpis"]["n_eff_60plus"] == 80.0
    assert abs(ag_o["kpis"]["ub95_60plus"] - (garwood_poisson_ub(0) / 80.0)) < 1e-4
    assert abs(ag_o["kpis"]["ub95_60plus_lethal_50"] - (2.0 * garwood_poisson_ub(0) / 80.0)) < 1e-4


def test_a4_stratified_young_vs_old_exact_conditional_binomial():
    from wallaby.ageing import stratified_young_old_test

    # k < 3 -> None
    assert stratified_young_old_test([(1, 10.0, 1, 10.0)]) == (None, None)
    # 1 stratum equal exposure, 5 old vs 0 young -> exact one-sided p = 0.5^5 = 0.03125, finite Haldane RR
    rr, p = stratified_young_old_test([(0, 10.0, 5, 10.0)])
    assert rr is not None and rr > 5.0
    assert abs(p - 0.03125) < 1e-5
    # 2 strata with positive young & old hits -> exact MH RR
    rr2, p2 = stratified_young_old_test([(1, 10.0, 5, 10.0), (1, 20.0, 4, 20.0)])
    assert abs(rr2 - 4.5) < 1e-4
    assert p2 < 0.05


def test_longread_lr_flanks_tsd_spanning_factor_ont_zero_and_lr_1mol_reachable(tmp_path, monkeypatch):
    import pytest
    from wallaby import longread
    from wallaby.loci import Calling, merge_samples
    from wallaby.rank import rank_transfers

    pysam = pytest.importorskip("pysam")

    # 1. Spanning geometry factor math: max(0, L_read - L_ins - 1000) / L_read
    assert longread.read_span_factor(15_000, flank_bp=500) == pytest.approx((13 + 12 + 11 + 10 + 9) / (5 * 15))
    assert longread.read_span_factor(12_000, flank_bp=500) == pytest.approx((10 + 9 + 8 + 7 + 6) / (5 * 12))
    assert longread.read_span_factor(1_500, flank_bp=500) == 0.0
    # Genome-scale 30x HiFi (93 Gb) scaled by spanning geometry vs ONT strictly 0.0
    span_bp_12kb = 93e9 * longread.read_span_factor(12_000, flank_bp=500)
    assert longread.compute_n_eff_lr(span_bp_12kb, platform="hifi") == pytest.approx(7.65, abs=0.05)
    assert longread.compute_n_eff_lr(span_bp_12kb, platform="ont") == 0.0

    # 2. Build indexed BAM with 1 SA-split HiFi spanning read carrying a 4 bp piggyBac TSD (host_delta=+4)
    #    plus 15 background host-only reads so local_depth >= 12 (low-VAF gate passes for single_mol_verified!)
    bam_p = tmp_path / "hifi_sa.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50_000}]}
    ins_len = 2000
    flank_l = 6500
    flank_r = 6500
    # 15,000 bp total read: seg A covers ref [1000, 7504) (6504 bp), seg B covers ref [7500, 14000) (6500 bp) -> host_delta = +4!
    with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out:
        # 15 background host reads spanning pos 7504 (for local_depth >= 12)
        for i in range(15):
            bg = pysam.AlignedSegment(out.header)
            bg.query_name = f"bg_{i}"
            bg.reference_id = 0
            bg.reference_start = 1000
            bg.flag = 0
            bg.mapping_quality = 60
            bg.cigar = [(0, 15_000)]
            bg.query_sequence = "A" * 15_000
            bg.query_qualities = pysam.qualitystring_to_array("?" * 15_000)
            out.write(bg)
        # 1 spanning SA-split read (primary = left flank 6504M + 8496S, SA = right flank 8504S + 6496M at 1-based 7501)
        sp = pysam.AlignedSegment(out.header)
        sp.query_name = "hifi_span_1"
        sp.reference_id = 0
        sp.reference_start = 1000
        sp.flag = 0
        sp.mapping_quality = 60
        sp.cigar = [(0, 6504), (4, 8496)]
        sp.query_sequence = "A" * 6504 + ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 50)[:ins_len] + "G" * 6496
        sp.query_qualities = pysam.qualitystring_to_array("?" * 15_000)
        sp.set_tag("SA", "chr1,7501,+,8504S6496M,60,0;")
        out.write(sp)
    pysam.index(str(bam_p))

    # Fake MMseqs2 classification returning canonical Mariner/piggyBac outer termini (1..2000)
    def _fake_cls(calls, mmseqs_db, threads=4, **_kw):
        for c in calls:
            c["classification"] = {
                "target": "MARINER_TEST", "pident": 99.0, "alnlen": 2000, "evalue": 1e-100, "bits": 3500.0,
                "qstart": 1, "qend": 2000, "qlen": 2000, "tstart": 1, "tend": 2000,
            }
        return {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}

    monkeypatch.setattr(longread, "_classify_lr_inserts", _fake_cls)

    # Also test optional MEI truth BED recall
    mei_bed = tmp_path / "mei_truth.bed"
    mei_bed.write_text("chr1\t7490\t7520\nchr1\t30000\t30050\n", encoding="utf-8")

    res_hifi = longread.call_insertions_from_bam(
        bam_p, min_insert_bp=50, min_flank_bp=500, sample="HIFI1",
        mmseqs_db="dummy", platform="hifi", mei_truth_bed=mei_bed,
    )
    assert res_hifi["summary"]["span_geometry_factor"] == pytest.approx(55.0 / 75.0, abs=1e-3)
    assert res_hifi["summary"]["n_eff_lr"] >= 0.0
    assert res_hifi["summary"]["germline_mei_recall"] == 0.5
    assert len(res_hifi["standalone_loci"]) == 1
    loc = res_hifi["standalone_loci"][0]
    bps = {bp["flank"]: bp for bp in loc["breakpoints"]}
    assert set(bps) == {"L", "R"}
    assert bps["L"]["recipient"] - bps["R"]["recipient"] + 1 == 4
    assert loc["observed_tsd_bp"] == 4

    # Feed standalone_locus through merge_samples -> rank_transfers and prove single_mol_verified (lr_1mol -> Tier <= 2) IS REACHABLE!
    transfers = merge_samples([loc], Calling())
    # Copy meth onto transfer as results.py does via longread_sidecar
    transfers[0]["meth"] = loc["meth"]
    contigs = [{"name": "MARINER_TEST", "label": "IS5", "kind": "bacterial_mge", "length": 2000}]
    rank_transfers(transfers, [loc], Calling(), 1, "MARINER_TEST", contigs=contigs)
    tr = transfers[0]
    assert tr["both_flanks"] is True
    assert tr["te_fingerprint"]["termini_ok"] is True
    assert tr["te_fingerprint"]["observed_tsd_bp"] == 4
    assert tr["te_fingerprint"]["tsd_match"] is True
    assert tr["tier"] <= 2  # single_mol_verified (lr_1mol) reached!

    # 3. ONT on the exact same BAM MUST report n_eff_lr == 0.0 strictly!
    res_ont = longread.call_insertions_from_bam(
        bam_p, min_insert_bp=50, min_flank_bp=500, sample="ONT1",
        mmseqs_db="dummy", platform="ont",
    )
    assert res_ont["summary"]["n_eff_lr"] == 0.0
    assert res_ont["summary"]["germline_mei_recall"] is None

    # 4. CIGAR I read with hidden 4 bp TSD ("TTAA") at 3' edge of insert matching left host flank
    cigar_bam = tmp_path / "hifi_cigar.bam"
    with pysam.AlignmentFile(str(cigar_bam), "wb", header=header) as out:
        r = pysam.AlignedSegment(out.header)
        r.query_name = "cigar_tsd"
        r.reference_id = 0
        r.reference_start = 1000
        r.flag = 0
        r.mapping_quality = 60
        left_seq = "A" * 596 + "TTAA"
        ins_body = ("ATGCTACGTTAGCGCAATTCGGAATCCTAGCTTGACGATC" * 3)[:100] + "TTAA"
        right_seq = "G" * 600
        r.cigar = [(0, 600), (1, 104), (0, 600)]
        r.query_sequence = left_seq + ins_body + right_seq
        r.query_qualities = pysam.qualitystring_to_array("?" * len(r.query_sequence))
        out.write(r)

    def _fake_cls_cigar(calls, mmseqs_db, threads=4, **_kw):
        for c in calls:
            c["classification"] = {
                "target": "IS5_TEST", "pident": 99.0, "alnlen": 100, "evalue": 1e-40, "bits": 200.0,
                "qstart": 1, "qend": 100, "qlen": 104, "tstart": 1, "tend": 100,
            }
        return {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}

    monkeypatch.setattr(longread, "_classify_lr_inserts", _fake_cls_cigar)
    res_cig = longread.call_insertions_from_bam(
        cigar_bam, min_insert_bp=50, min_flank_bp=500, sample="HIFI_CIG",
        mmseqs_db="dummy", platform="hifi",
    )
    loc_c = res_cig["standalone_loci"][0]
    bps_c = {bp["flank"]: bp for bp in loc_c["breakpoints"]}
    assert set(bps_c) == {"L", "R"}
    assert loc_c["observed_tsd_bp"] == 4
    assert bps_c["L"]["recipient"] - bps_c["R"]["recipient"] + 1 == 4


def test_l1_13_unrounded_or_log_and_clonal_donor_clustering_and_dedup_guards():
    import importlib.util
    from wallaby.ageing import biological_donor_id

    # 1. Tiny raw_or (< 0.0005, rounds to 0.000) with ess_obs=1 must NOT raise ValueError: math domain error
    samples = [{"name": "H1", "stage": "done", "study": "S1", "modality": "hifi", "donor_age_years": 60.0}]
    transfers = [{"id": 1, "tier": 1, "virus": "fe1", "samples": ["H1"], "where": "exon", "genes": "DYNC1H1"}]
    # ~350,000 bp/3e9 = ~0.0067 exp_ess_frac; 1 / 400000 / 0.0067 -> raw_or ~ 0.00037 -> round(raw_or, 3) == 0.0!
    # Use 300_000 harmless hits? Too slow; call _compute_locus_selection directly or construct enough hits cleanly
    # Actually 300_000 would be slow; 250_000 is unnecessary if we test 250? Wait: exp_ess_frac/exp_harm_frac = 0.00688 -> need harm_obs > 1/(0.0005*0.00688) ~ 291,000.
    # Let's test via monkeypatching GENCODE_V50_FRACS or directly verifying raw_or < 0.0005 with 2500 hits!
    from wallaby import ageing as ageing_mod
    orig_fracs = dict(ageing_mod.GENCODE_V50_FRACS)
    try:
        ageing_mod.GENCODE_V50_FRACS = {**orig_fracs, "essential_coding_ccre": 0.50, "harmless_intron": 0.25, "harmless_intergenic": 0.25}
        tr_many = [
            {"id": 1, "tier": 1, "virus": "fe1", "samples": ["H1"], "where": "exon", "genes": "DYNC1H1"},
            *({"id": i + 2, "tier": 1, "virus": "fe1", "samples": ["H1"], "where": "intron", "genes": "INTR"} for i in range(2500)),
        ]
        ag = compute_ageing(_base_doc(samples, tr_many))
        ls = ag["locus_selection"]
        assert ls["or_essential_vs_harmless"] == 0.0
        assert ls["or_ci95"] is not None and ls["or_ci95"][1] > 0.0
    finally:
        ageing_mod.GENCODE_V50_FRACS = orig_fracs

    # 2. General clonal colony clustering guard (any new clonal study without donor_id) + cultured_cells confound
    c_a = {"name": "R1", "study": "PRJ_NEW", "modality": "clonal", "biosample": "SAMN1", "donor_age_years": 62.0, "donor_sex": "male"}
    c_b = {"name": "R2", "study": "PRJ_NEW", "modality": "clonal", "biosample": "SAMN2", "donor_age_years": 62.0, "donor_sex": "male"}
    c_c = {"name": "R3", "study": "PRJ_NEW", "modality": "clonal", "biosample": "SAMN3", "donor_age_years": 62.0, "donor_sex": "male", "donor_id": "D_EXPLICIT"}
    assert biological_donor_id(c_a) == biological_donor_id(c_b) == "PRJ_NEW:62_male"
    assert biological_donor_id(c_c) == "PRJ_NEW:D_EXPLICIT"

    enu = [
        {"name": f"E{i}", "stage": "done", "study": "PRJNA1129131", "modality": "clonal", "biosample": f"SAMN_E{i}",
         "tissue": "lung", "donor_sex": "female", "study_title": "ENU primary fibroblasts induced by N-ethyl-N-nitrosourea"}
        for i in range(4)
    ]
    assert len({biological_donor_id(s) for s in enu}) == 1
    ag_enu = compute_ageing(_base_doc(enu, []))
    assert "cultured_cells" in ag_enu["study_coverage"][0]["confounds"]

    # 3. L1-1 dedup_screen_v5 forbids >1.25x asymmetric containment & cross-kind negative_control merges
    spec = importlib.util.spec_from_file_location("dedup_screen_v5", ROOT / "tools" / "dedup_screen_v5.py")
    d5 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d5)
    # Deterministic non-periodic 600 bp sequences (>= 500 unique 25-mers)
    import random
    rng = random.Random(42)
    core_is = "".join(rng.choice("ACGT") for _ in range(600))
    core_vir = "".join(rng.choice("ACGT") for _ in range(600))
    flank_l = "".join(rng.choice("ACGT") for _ in range(1200))
    flank_r = "".join(rng.choice("ACGT") for _ in range(1200))
    tail_30 = "".join(rng.choice("ACGT") for _ in range(30))
    donors = [
        {"name": "ARC_LONG", "kind": "negative_control", "length": 3000, "label": "Archaeon"},
        {"name": "IS_SHORT", "kind": "bacterial_mge", "length": 600, "label": "IS"},
        {"name": "VEC_SAME", "kind": "negative_control", "length": 600, "label": "Vec"},
        {"name": "VIR_A", "kind": "virus", "length": 600, "label": "VirA", "info": {"Virus": "HIV-1"}},
        {"name": "VIR_B", "kind": "virus", "length": 630, "label": "VirB", "info": {}},
    ]
    seqs = {
        "ARC_LONG": flank_l + core_is + flank_r,
        "IS_SHORT": core_is,
        "VEC_SAME": core_is,
        "VIR_A": core_vir,
        "VIR_B": core_vir + tail_30,
    }
    pairs = d5.find_duplicate_pairs(donors, seqs, threshold=0.98)
    aliases, _ = d5.build_aliases(donors, pairs)
    assert "ARC_LONG" not in aliases and "IS_SHORT" not in aliases
    assert "VEC_SAME" not in aliases
    assert aliases.get("VIR_B") == "VIR_A"


def test_l2_3_sequencing_adapter_excluded_from_nonvector_neg_ctrl():
    from wallaby.ageing import _is_nonvector_neg_ctrl
    adapter_contig = {
        "name": "gnl|uv|JX069762.1:1-134",
        "label": "Cloning vector pFosill-2",
        "kind": "negative_control",
        "length": 134,
        "info": {"sub_kind": "sequencing_adapter"},
    }
    archaea_contig = {
        "name": "NC_005213.1",
        "label": "Nanoarchaeum equitans",
        "kind": "negative_control",
        "length": 490885,
        "info": {"sub_kind": "archaeon"},
    }
    tr_ad = {"id": 1, "virus": adapter_contig["name"], "tier": 5, "raw_tier": 1, "samples": ["S1"]}
    tr_ar = {"id": 2, "virus": archaea_contig["name"], "tier": 5, "raw_tier": 1, "samples": ["S1"]}
    assert _is_nonvector_neg_ctrl(tr_ad, adapter_contig) is False
    assert _is_nonvector_neg_ctrl(tr_ar, archaea_contig) is True
    samples = [{"name": "S1", "stage": "done", "study": "P1", "modality": "bulk", "donor_age_years": 55.0}]
    doc = _base_doc(samples, [tr_ad])
    doc["donor"]["contigs"].append(adapter_contig)
    ag = compute_ageing(doc)
    assert ag["calibration"]["neg_ctrl_raw_k"] == 0


def test_l5_5_locus_selection_and_human_te_honor_v4_disposition_and_coh_sig():
    samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        {"name": "C1", "stage": "done", "study": "S_SEL", "biosample": "B1", "modality": "clonal", "donor_age_years": 65.0, "sample_group": "primary_blood"},
    ]
    # Transfer 1: V4 Pass P1 with coh_sig=False (cohort FWER fail) still carries legacy tier=1 -> MUST be excluded from Method B2!
    # Transfer 2: V4 Pass P1 with coh_sig=True -> MUST be counted in Method B2!
    # Transfer 3: human_te_control V4 Pass P1 with coh_sig=False -> MUST be excluded from human_te counts!
    # Transfer 4: human_te_control V4 Pass P1 with coh_sig=True -> MUST be counted!
    transfers = [
        {"id": 10, "tier": 1, "disposition": "pass", "ev_grade": "P1", "coh_sig": False, "virus": "fe1", "samples": ["C1"], "where": "intron", "genes": "G1"},
        {"id": 11, "tier": 1, "disposition": "pass", "ev_grade": "P1", "coh_sig": True, "virus": "fe1", "samples": ["C1"], "where": "intron", "genes": "G2"},
        {"id": 12, "tier": 1, "disposition": "pass", "ev_grade": "P1", "coh_sig": False, "virus": "ht1", "samples": ["C1"], "where": "intron", "genes": "G3"},
        {"id": 13, "tier": 1, "disposition": "pass", "ev_grade": "P1", "coh_sig": True, "virus": "ht1", "samples": ["C1"], "where": "intron", "genes": "G4"},
    ]
    from wallaby.ageing import _compute_slice_kpis

    doc = _base_doc(samples, transfers)
    ag = compute_ageing(doc)
    assert ag["kpis"]["foreign_k"] == 1
    assert ag["locus_selection"]["n_hits"] == 1, "L5-5: Method B2 must exclude coh_sig=False calls"
    by_c = {c["name"]: c for c in doc["donor"]["contigs"]}
    by_s = {s["name"]: s for s in samples}
    _, _, _, _, human_te_by_s = _compute_slice_kpis(samples, transfers, by_c, by_s)
    assert human_te_by_s["C1"] == 1, "L5-5: human_te_control must exclude coh_sig=False calls"


def test_l6_7_disease_arm_quarantine_and_l6_8_biological_donor_ids():
    from wallaby.ageing import _is_cross_donor_shared, biological_donor_id

    # L6-8: PRJNA799597 (ID08/ID06/7669) & PRJNA636606 (PD donor -N in tissue or title)
    s_799 = [
        {"name": "S1", "study": "PRJNA799597", "biosample": "SAMN1", "sample_title": "ID08-Brain-L-CB2-10"},
        {"name": "S2", "study": "PRJNA799597", "biosample": "SAMN2", "sample_title": "ID08-Heart-RA18-6"},
        {"name": "S3", "study": "PRJNA799597", "biosample": "SAMN3", "sample_title": "ID06-DRG-L1-L-4_30x"},
        {"name": "S4", "study": "PRJNA799597", "biosample": "SAMN4", "sample_title": "7669-Br-L-2-antPut"},
    ]
    assert {biological_donor_id(s) for s in s_799} == {
        "PRJNA799597:ID08", "PRJNA799597:ID06", "PRJNA799597:7669"
    }
    # Intra-donor mosaic hit across two ID08 tissues must NOT be dropped as cross-donor shared
    by_s799 = {s["name"]: s for s in s_799}
    assert _is_cross_donor_shared({"samples": ["S1", "S2"]}, by_s799) is False
    assert _is_cross_donor_shared({"samples": ["S1", "S3"]}, by_s799) is True

    s_636 = [
        {"name": "P1", "study": "PRJNA636606", "biosample": "SAMN10", "sample_title": "Human sample from Homo sapiens", "tissue": "brain - PD donor -3"},
        {"name": "P2", "study": "PRJNA636606", "biosample": "SAMN11", "sample_title": "Human sample from Homo sapiens", "tissue": "brain - PD donor -3"},
        {"name": "P3", "study": "PRJNA636606", "biosample": "SAMN12", "sample_title": "brain - PD donor -10", "tissue": "Brain"},
    ]
    assert [biological_donor_id(s) for s in s_636] == [
        "PRJNA636606:PD_donor_3", "PRJNA636606:PD_donor_3", "PRJNA636606:PD_donor_10"
    ]

    # L6-7: post_chemo & clinical disease arms are quarantined from primary healthy ageing & surfaced in sensitivity
    samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        *[
            {"name": f"N{i}", "stage": "done", "study": "PRJNA1206464", "biosample": f"BN{i}",
             "modality": "clonal", "donor_age_years": 20.0 + 5.0 * i, "donor_sex": "female",
             "disease_arm": "normal", "sample_group": "primary_blood"}
            for i in range(10)
        ],
        *[
            {"name": f"C{i}", "stage": "done", "study": "PRJNA1058953", "biosample": f"BC{i}",
             "modality": "clonal", "donor_age_years": 20.0 + 5.0 * i, "donor_sex": "male",
             "disease_arm": "post_chemo", "sample_group": "primary_blood"}
            for i in range(10)
        ],
        *[
            {"name": f"U{i}", "stage": "done", "study": "PRJNA1069647", "biosample": f"BU{i}",
             "modality": "hifi", "donor_age_years": 40.0 + 6.0 * i, "disease": "uLMS",
             "sample_group": "primary_solid",
             "longread_summary": {"n_eff_lr": 6.6, "germline_mei_recall": 0.90, "neg_ctrl_k": 0}}
            for i in range(5)
        ],
    ]
    transfers = [
        {"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL"]},
        {"id": 2, "tier": 1, "virus": "fe1", "samples": ["C8"], "where": "intron", "genes": "G1"},
        {"id": 3, "tier": 1, "virus": "fe1", "samples": ["C9"], "where": "intron", "genes": "G2"},
        {"id": 4, "tier": 1, "virus": "fe1", "samples": ["U4"], "where": "exon", "genes": "DYNC1H1"},
    ]
    ag = compute_ageing(_base_doc(samples, transfers))
    # Primary KPIs & B2 count ONLY normal-arm PRJNA1206464 (0 hits, 0 HiFi exposure)
    assert ag["kpis"]["foreign_k"] == 0
    assert ag["kpis"]["n_eff_70_hifi"] == 0.0
    assert ag["locus_selection"]["n_hits"] == 0
    assert all(st["disease_arm"] == "normal" for st in ag["paired_strata"])
    # Sensitivity surfaces quarantined arms & all-arms comparison
    sens = ag["sensitivity"]
    assert sens["quarantined_samples_done"] == 15
    arms_by_st = {a["study"]: a for a in sens["non_normal_arms"]}
    assert arms_by_st["PRJNA1058953"]["disease_arm"] == "post_chemo"
    assert arms_by_st["PRJNA1058953"]["foreign_k"] == 2
    assert arms_by_st["PRJNA1069647"]["disease_arm"] == "ulms"
    assert arms_by_st["PRJNA1069647"]["foreign_k"] == 1
    assert sens["all_arms_kpis"]["foreign_k"] == 3
    assert sens["all_arms_kpis"]["n_eff_70_direct_lr"] > 0.0

    # L7-9: all-non-normal single-cell/LR cohorts receive role="sensitivity_only" (never trend_eligible)
    cov_by_st = {c["study"]: c for c in ag["study_coverage"]}
    assert cov_by_st["PRJNA1058953"]["role"] == "sensitivity_only"
    assert cov_by_st["PRJNA1069647"]["role"] == "sensitivity_only"
    assert cov_by_st["PRJNA1206464"]["role"] == "trend_eligible"


def test_l7_2_longread_neg_ctrl_single_counted_vaf_unbiased():
    # High-VAF (or <12x) negative-control FP emitted via standalone_loci -> transfer is counted ONCE (not 2x, not hidden)
    samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        {
            "name": "H1", "stage": "done", "study": "PRJ_LR", "biosample": "BL1",
            "modality": "hifi", "donor_age_years": 60.0, "sample_group": "primary_blood",
            "longread_summary": {"n_eff_lr": 6.6, "germline_mei_recall": 0.90, "neg_ctrl_k": 0},
        },
    ]
    transfers = [
        {"id": 1, "tier": 1, "virus": "v1", "samples": ["CTL"]},
        {"id": 2, "tier": 5, "raw_tier": 1, "virus": "nc1", "samples": ["H1"]},
    ]
    ag = compute_ageing(_base_doc(samples, transfers))
    assert ag["kpis"]["neg_ctrl_k"] == 1
    assert ag["calibration"]["neg_ctrl_raw_k"] == 1


def test_l10_1_addon_prefix_lookup_and_fallbacks():
    from wallaby.rank import _contig_kind

    samples = [
        {"name": "CTL", "stage": "done", "sample_group": "control_cell_line", "sequenced": 1000},
        {
            "name": "H1", "stage": "done", "study": "PRJ_LR", "biosample": "BL1",
            "modality": "hifi", "donor_age_years": 65.0, "sample_group": "primary_blood",
            "longread_summary": {"n_eff_lr": 6.6, "germline_mei_recall": 0.90, "neg_ctrl_k": 0},
        },
    ]
    contigs = [
        {"name": "NC_001526.4", "label": "HPV16", "kind": "virus"},
        {"name": "SYN_DECOY_1", "label": "Decoy1", "kind": "negative_control", "info": {"sub_kind": "synthetic_decoy"}},
    ]
    # V5|HPV16 (in contigs), VIRAL|NC_003977.2 (RefSeq-only virus), V5|SYN_DECOY_1 (neg ctrl),
    # SENTINEL_vector|pUC19 (vector), SENTINEL_archaea|A1 (control), DFAM_EUK|DF001 (foreign_euk_te)
    transfers = [
        {"id": 1, "tier": 1, "virus": "V5|NC_001526.4", "samples": ["CTL", "H1"]},
        {"id": 2, "tier": 1, "virus": "VIRAL|NC_003977.2", "samples": ["H1"]},
        {"id": 3, "tier": 5, "raw_tier": 1, "virus": "V5|SYN_DECOY_1", "samples": ["H1"]},
        {"id": 4, "tier": 5, "raw_tier": 1, "virus": "SENTINEL_vector|pUC19", "samples": ["H1"]},
        {"id": 5, "tier": 5, "raw_tier": 1, "virus": "SENTINEL_archaea|A1", "samples": ["H1"]},
        {"id": 6, "tier": 1, "virus": "DFAM_EUK|DF001", "samples": ["H1"]},
    ]
    ag = compute_ageing(_base_doc(samples, transfers, contigs=contigs))
    # Viral baselines recognized via V5| prefix; only DFAM_EUK|DF001 counts as foreign_k (viruses & vectors excluded)
    assert ag["calibration"]["viral_pos_ctrl_ok"] is True
    assert ag["kpis"]["foreign_k"] == 1
    # Both V5|SYN_DECOY_1 and SENTINEL_archaea|A1 count as non-vector neg-ctrl alarms; SENTINEL_vector|pUC19 excluded
    assert ag["kpis"]["neg_ctrl_k"] == 2
    assert ag["calibration"]["neg_ctrl_raw_k"] == 2

    # Verify rank._contig_kind prefix fallbacks match ageing._lookup_contig
    by_c = {c["name"]: c for c in contigs}
    assert _contig_kind(by_c, "V5|NC_001526.4")[1] == "virus"
    assert _contig_kind(by_c, "VIRAL|NC_003977.2")[1] == "virus"
    assert _contig_kind(by_c, "DFAM_EUK|DF001")[1] == "foreign_euk_te"
    assert _contig_kind(by_c, "SENTINEL_vector|pUC19")[1] == "vector"
    assert _contig_kind(by_c, "V5|gnl|uv|NGB001")[1] == "vector"
    assert _contig_kind(by_c, "SENTINEL_archaea|A1")[1] == "control"


def test_l2_mei_scope_longread_no_truth_when_lr_done():
    samples = [
        {
            "name": "ONT_CTRL", "stage": "done", "sample_group": "control_cell_line",
            "modality": "ont", "longread_summary": {"n_eff_lr": 0.0, "germline_mei_hits": 729, "neg_ctrl_k": 0},
        },
    ]
    ag = compute_ageing(_base_doc(samples, []))
    assert ag["calibration"]["germline_mei_hits_total"] == 729
    assert ag["calibration"]["mei_scope"] == "longread_no_truth"


def test_is_done_sample_respects_explicit_stage_over_longread_summary():
    from wallaby.ageing import _is_done_sample
    assert _is_done_sample({"name": "S1", "stage": "reading", "longread_summary": {"n_eff_lr": 9.5}}) is False
    assert _is_done_sample({"name": "S2", "stage": "longread", "sequenced": 1000}) is False
    assert _is_done_sample({"name": "S3", "stage": "done"}) is True
    assert _is_done_sample({"name": "S4", "longread_summary": {"n_eff_lr": 1.0}}) is True






