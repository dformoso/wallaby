"""Regression tests: long-read evidence attaches only to its own sample (or a paired same-donor sample)."""
import importlib.util
import json
from pathlib import Path

from wallaby.loci import Calling, merge_samples
from wallaby.rank import ev_grade_of, rank_transfers, sample_host_cov
from wallaby.results import _lr_matches_transfer, rerank

ROOT = Path(__file__).resolve().parent.parent
METH = {"n_span": 3, "n_simplex_q20": 3, "n_duplex": 0, "host_pct": 70.0, "ins_pct": 68.0, "n_cpg": 10,
        "ok": True, "cgi_masked": False, "min_flank": 900, "min_mapq": 60, "platform": "ont"}
LR_READ = ["r1", 5000, [0, 2000, "+"], [2000, 3000, "+", 0], [3000, 5000, "+"], 0, ""]


def _doc(samples):
    bp = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
          "reads": 6, "split": 6, "clipped": 0, "fragments": 6, "microhomology": 2, "reach": [70, 70]}
    return {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [],
                  "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": samples,
        "transfers": [{
            "id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 900, "stop": 1200,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 7, "split": 6, "discordant": 1,
            "score": 13.0, "confidence": "high", "donor": [1, 100], "virus": "HIV-1", "viruses": {"HIV-1": 7},
            "genes": "", "where": "", "breakpoint": bp, "joins": [bp],
            # stale cross-sample evidence left by the old flat merge
            "meth": {**METH, "n_span": 9},
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 900, "stop": 1200,
            "reads": 7, "pairs": 7, "fragments": 7, "types": ["split"], "kinds": {"1Md_1Mr": 1},
            "split": 6, "discordant": 1, "shared": 0, "unique": 7, "score": 13.0, "confidence": "high",
            "donor": [1, 100], "viruses": {"HIV-1": 7}, "breakpoints": [bp], "detail": [],
            "long_reads": [LR_READ],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }


def _samples(lr_study="PRJ_B", lr_donor="D2"):
    return [
        {"name": "S1", "stage": "done", "alone": 10, "study": "PRJ_A", "donor_id": "D1"},
        {"name": "LR9", "stage": "done", "alone": 0, "study": lr_study, "donor_id": lr_donor, "modality": "ont"},
    ]


def test_cross_sample_lr_entry_is_rejected_and_stale_evidence_purged():
    doc = _doc(_samples())
    rerank(doc, longread_sidecar={"chr1:1010": [{"lr_sample": "LR9", "meth": METH, "long_reads": [LR_READ]}]})
    tr = doc["transfers"][0]
    assert "meth" not in tr
    assert "long_reads" not in doc["loci"][0]


def test_paired_same_donor_lr_entry_attaches_and_names_its_sample():
    doc = _doc(_samples(lr_study="PRJ_A", lr_donor="D1"))
    rerank(doc, longread_sidecar={"chr1:1010": [{"lr_sample": "LR9", "target": "VIRAL|HIV-1", "meth": METH,
                                                  "long_reads": [LR_READ]}]})
    tr = doc["transfers"][0]
    assert tr["meth"]["n_span"] == 3 and tr["meth"]["lr_sample"] == "LR9"
    assert doc["loci"][0]["long_reads"] == [LR_READ]


def test_lr_entry_with_other_donor_target_is_rejected():
    doc = _doc(_samples(lr_study="PRJ_A", lr_donor="D1"))
    rerank(doc, longread_sidecar={"chr1:1010": [{"lr_sample": "LR9", "target": "DF000003087", "meth": METH}]})
    assert "meth" not in doc["transfers"][0]


def test_matcher_requires_nonempty_study_and_donor():
    tr = {"samples": ["S1"], "virus": "HIV-1", "viruses": {"HIV-1": 1}}
    meta = {"S1": {"study": "", "donor_id": "D1"}, "LR9": {"study": "", "donor_id": "D1"}}
    assert not _lr_matches_transfer({"lr_sample": "LR9"}, tr, meta)
    assert _lr_matches_transfer({"lr_sample": "S1"}, tr, meta)
    assert not _lr_matches_transfer({"meth": {}}, tr, meta)
    assert _lr_matches_transfer({"meth": {}}, tr, meta, allow_untagged=True)


def test_merge_samples_marks_longread_only_transfers():
    base = {"chr": "chr1", "start": 100, "stop": 200, "split": 2, "discordant": 0, "reads": 2, "fragments": 2,
            "score": 10.0, "confidence": "high", "donor": [1, 50], "viruses": {"X": 2}, "breakpoints": [], "detail": []}
    lr_only = merge_samples([{**base, "sample": "L1", "key": "L1:lr1", "source": "longread"}], Calling())
    mixed = merge_samples([{**base, "sample": "L1", "key": "L1:lr1", "source": "longread"},
                           {**base, "sample": "S1", "key": "S1:1"}], Calling())
    assert lr_only[0]["source"] == "longread"
    assert "source" not in mixed[0]


def test_ev_grade_long_read_span_without_scar_is_p1b():
    assert ev_grade_of(None, 0, 0, 0, False, Calling(), lr_rep=True, canonical_scar=False)[:2] == ("P1", "P1b")
    assert ev_grade_of(None, 0, 0, 0, False, Calling(), lr_rep=True, canonical_scar=True)[:2] == ("P1", "P1a")


def test_sample_host_cov_uses_long_read_q20_bases():
    assert abs(sample_host_cov({"sequenced": 5, "longread_summary": {"total_q20_bp": 72.21e9}}) - 72.21e9 / 3.1e9) < 1e-9


def test_merge_addon_sidecars_keeps_colliding_samples_and_drops_human_self(tmp_path):
    spec = importlib.util.spec_from_file_location("merge_addon_sidecars", ROOT / "tools" / "merge_addon_sidecars.py")
    mmod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mmod)
    out_root = tmp_path / "out"
    for name, tgt in (("LRA", "VIRAL|NC_001"), ("LRB", "VIRAL|NC_002"), ("LRC", "HUMAN_SELF|L1HS")):
        d = out_root / "addons" / name
        d.mkdir(parents=True)
        calls = [{"chr": "chr1", "pos": 1000, "classification": {"target": tgt}},
                 {"chr": "chr2", "pos": 5, "meth": {}}]
        by_t = {"chr1:1000": {"meth": {"n_span": 2}}, "chr2:5": {"meth": {"n_span": 1}}}
        (d / "longread.json").write_text(json.dumps({"sample": name, "calls": calls, "by_transfer": by_t}), encoding="utf-8")
    mmod.merge_sidecars(out_root, None)
    merged = json.loads((out_root / "addons" / "merged_longread.json").read_text(encoding="utf-8"))["by_transfer"]
    assert set(merged) == {"chr1:1000"}  # unclassified chr2:5 dropped
    assert [(e["lr_sample"], e["target"]) for e in merged["chr1:1000"]] == [("LRA", "VIRAL|NC_001"), ("LRB", "VIRAL|NC_002")]


def test_longread_only_locus_never_flags_clipped_unverified_and_rerank_drops_source_when_mixed():
    bp = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
          "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [900, 300]}
    bp_r = {**bp, "recipient": 1005, "flank": "R"}
    loc_lr = {
        "id": 1, "key": "LR1:lr1", "sample": "LR1", "chr": "chr1", "start": 950, "stop": 1055,
        "reads": 2, "pairs": 2, "fragments": 2, "types": ["longread"], "kinds": {"longread": 2},
        "split": 2, "discordant": 0, "shared": 0, "unique": 2, "score": 10.0, "confidence": "high",
        "donor": [50, 350], "viruses": {"HIV-1": 2}, "breakpoints": [bp, bp_r], "detail": [],
        "source": "longread", "meth": METH, "long_reads": [LR_READ],
    }
    tr = merge_samples([loc_lr], Calling())[0]
    assert tr["source"] == "longread"
    contigs = [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "genes": [], "info": {}}]
    ranked = rank_transfers([tr], [loc_lr], Calling(), 1, "HIV-1", contigs=contigs)[0]
    assert not ranked.get("clipped_unverified")
    assert (ranked["ev_grade"], ranked["ev_sub"]) == ("P1", "P1b")

    # Mixing a short-read locus into a pure-LR transfer via rerank(extra_loci=...) clears transfer["source"]
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": contigs},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "LR1", "stage": "done", "alone": 0, "modality": "ont"},
                    {"name": "S1", "stage": "done", "alone": 10}],
        "transfers": [{**tr, "genes": "", "where": "", "gene_models": []}],
        "loci": [loc_lr],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    sr_extra = {**loc_lr, "id": 2, "key": "S1:1", "sample": "S1", "types": ["split"], "kinds": {"1Md_1Mr": 2},
                "source": "shortread"}
    rerank(doc, extra_loci=[sr_extra])
    assert "source" not in doc["transfers"][0]

