"""Checks what results.py chooses to keep for the page: which places keep the read pairs behind them."""
import importlib.util
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from wallaby.results import keep_reads, rerank  # noqa: E402


def places(*names):
    """Loci in the order of their score, strongest first, each with one read pair."""
    return [{"key": name, "detail": [[0, f"read of {name}", [], [], 2]]} for name in names]


def kept(loci):
    return [each["key"] for each in loci if each["detail"]]


def test_the_places_of_the_surest_insertions_keep_their_reads_first():
    """By score alone the pile-ups of a noisy sample would take all the room."""
    loci = places("noise 1", "noise 2", "noise 3", "confirmed", "possible")
    transfers = [{"rank": 2, "tier": 3, "loci": ["possible"]}, {"rank": 1, "tier": 1, "loci": ["confirmed"]}]
    keep_reads(loci, transfers, most=3)
    assert kept(loci) == ["noise 1", "confirmed", "possible"]


def test_confirmed_and_probable_insertions_keep_theirs_even_beyond_the_limit():
    loci = places("a", "b", "c", "d")
    keep_reads(loci, [{"rank": 1, "tier": 1, "loci": ["b", "c"]}, {"rank": 2, "tier": 2, "loci": ["d"]}], most=1)
    assert kept(loci) == ["b", "c", "d"]


def test_places_that_never_had_reads_take_no_room():
    loci = places("a", "b", "c")
    loci[0]["detail"] = []
    keep_reads(loci, [], most=2)
    assert kept(loci) == ["b", "c"]


def test_everything_is_kept_when_there_is_room():
    loci = places("a", "b")
    keep_reads(loci, [{"rank": 1, "tier": 4, "loci": ["b"]}])
    assert kept(loci) == ["a", "b"]


def test_an_insertion_that_the_checks_lowered_keeps_its_reads_so_that_the_reader_can_see_why():
    loci = places("noise 1", "possible", "held")
    transfers = [{"rank": 1, "tier": 3, "loci": ["possible"]}, {"rank": 2, "tier": 3, "held": 2, "loci": ["held"]}]
    keep_reads(loci, transfers, most=1)
    assert kept(loci) == ["held"]  # it ranks below another possible insertion and below a pile-up of noise, and it still keeps its reads


def made_up_runs():
    """The generator of the made-up runs (tools/make_fixture.py), which builds each document with the engine's own `assemble`."""
    spec = importlib.util.spec_from_file_location("make_fixture", Path(__file__).resolve().parents[1] / "tools" / "make_fixture.py")
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    return generator


def test_a_run_whose_only_sample_has_no_reads_of_the_donor_holds_every_insertion_back_and_keeps_their_reads(monkeypatch):
    """`assemble` hands the ranking the reads of each donor in each sample (`noise["strong"]`): in a made-up run, with the donor taken out of its one sample."""
    generator = made_up_runs()
    made = generator.result_of

    def without_donor(*arguments, **more):
        found = made(*arguments, **more)
        for each in found["donor_depth"]["contigs"]:
            each["reads"] = 0
        return found

    monkeypatch.setattr(generator, "result_of", without_donor)
    document = generator.SCENES["single"](random.Random("single 1"))
    held = [each for each in document["transfers"] if each.get("held")]
    assert held and all(each["tier"] == 5 and each["held"] in (1, 2) for each in held)
    assert all(any(flag["code"] == "donor_absent" for flag in each["flags"]) for each in held)
    assert document["cohort"]["by_tier"]["1"] == 0 and document["cohort"]["by_tier"]["2"] == 0
    loci = {each["key"]: each for each in document["loci"]}
    assert all(loci[key]["detail"] for each in held for key in each["loci"])  # the reader can still see the reads behind a call that was held back


def test_a_donor_is_in_a_sample_by_the_reads_that_score_30_or_more_and_not_by_all_the_reads_that_align_to_it(monkeypatch):
    """`donor_depth` has every read that aligns to a donor sequence from a score of 20 (`reads`: a human genome has hundreds of thousands of them) and those from 30 (`strong`);
    only the second says that the donor is in the sample, and `assemble` must hand the ranking that one."""
    generator = made_up_runs()
    made = generator.result_of

    def with_depth(reads, strong):
        def result_of(*arguments, **more):
            found = made(*arguments, **more)
            for each in found["donor_depth"]["contigs"]:
                each["reads"], each["strong"] = reads, strong
            return found
        return result_of

    monkeypatch.setattr(generator, "result_of", with_depth(89531, 0))  # a sample whose reads of the donor are all chance matches
    document = generator.SCENES["single"](random.Random("single 1"))
    held = [each for each in document["transfers"] if each.get("held")]
    assert held and all(any(flag["code"] == "donor_absent" for flag in each["flags"]) for each in held)
    assert document["cohort"]["by_tier"]["1"] == 0 and document["cohort"]["by_tier"]["2"] == 0
    monkeypatch.setattr(generator, "result_of", with_depth(89531, 89531))  # and one that has the donor
    document = generator.SCENES["single"](random.Random("single 1"))
    assert not [each for each in document["transfers"] if each.get("held")] and document["cohort"]["by_tier"] == {"1": 2, "2": 1, "3": 5, "4": 4, "5": 0}


def test_no_made_up_run_has_a_call_that_the_checks_lowered():
    """A made-up sample has at least as many reads of a donor as the fragments of it that its places hold, as a real one has (tools/make_fixture.py, `result_of`); without that the
    engine's own check of the donor would lower the calls of the made-up runs, which are made to show Confirmed and Probable ones."""
    generator = made_up_runs()
    for name in generator.SCENES:
        if name == "large":  # 600 insertions: the same code as the others, five seconds
            continue
        document = generator.build(name)[0]
        assert not [each["id"] for each in document["transfers"] if each.get("held")], name


def test_rerank_updates_tables_cohort_screen_and_preserves_metadata():
    from wallaby import pack
    document = {
        "version": 3,
        "meta": {
            "title": "panel into hg38", "headline": "old", "summary": "old", "dataset": "test", "library": "dna",
            "note": "", "warnings": [], "calling": {"gap": 300, "confident_split": 3, "high_fragments": 5, "alpha": 0.05},
            "annotated": True, "tiers": [], "finished": True, "cohort_target": 300,
        },
        "donor": {
            "name": "panel", "length": 17376, "circular": False, "genes": [],
            "contigs": [
                {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "circular": False},
                {"name": "Tn3", "label": "Tn3", "kind": "bacterial_te", "length": 4957, "circular": False},
                {"name": "L09137.2", "label": "pUC19", "kind": "vector", "length": 2700, "circular": True},
            ],
        },
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 248956422], ["chr2", 242193529], ["chrM", 16569]]},
        "samples": [{
            "name": "S1", "stage": "done", "study": "PRJ1", "donor_age": "45y", "sequenced": 100_000_000, "alone": 10,
            "donor_depth": {"bin": 100, "mean": [], "contigs": [
                {"name": "K03455.1", "length": 9719, "reads": 200, "strong": 200, "mean": []},
                {"name": "Tn3", "length": 4957, "reads": 20, "strong": 20, "mean": []},
                {"name": "L09137.2", "length": 2700, "reads": 150, "strong": 150, "mean": []},
            ]},
            "insertions": [1, 2, 3], "tiers": {"1": 3, "2": 0, "3": 0, "4": 0},
        }],
        "loci": [
            {"key": "S1:1", "id": 1, "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1400, "reads": 20, "pairs": 12, "fragments": 12,
             "types": ["split", "1Md_1Mr"], "kinds": {"1Md_1Mr": 4}, "split": 8, "discordant": 4, "shared": 0, "unique": 12, "score": 20.0,
             "confidence": "high", "donor": [1, 635], "viruses": {"K03455.1": 12}, "genes": "RCOR3", "where": "intron",
             "breakpoints": [
                 {"recipient": 1200, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "donor": 635, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
                 {"recipient": 1204, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "donor": 1, "reads": 5, "microhomology": 0, "reach": [90, 90], "split": 5, "clipped": 0, "fragments": 5},
             ], "detail": [[0, "S1.1", [[1050, 1150, 0, 0, "+"]], [[10, 110, 0, 0, "-"]], 2]]},
            {"key": "S1:2", "id": 2, "sample": "S1", "chr": "chr2", "start": 5000, "stop": 5400, "reads": 18, "pairs": 10, "fragments": 10,
             "types": ["split", "1Md_1Mr"], "kinds": {"1Md_1Mr": 4}, "split": 6, "discordant": 4, "shared": 0, "unique": 10, "score": 16.0,
             "confidence": "high", "donor": [100, 2600], "viruses": {"Tn3": 4, "L09137.2": 6}, "genes": "LRP1B", "where": "intron",
             "breakpoints": [
                 {"recipient": 5100, "flank": "R", "orientation": "-", "donor_chrom": "L09137.2", "donor": 1500, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
             ], "detail": [[0, "S1.2", [[5150, 5250, 0, 0, "-"]], [[1510, 1610, 0, 0, "+"]], 2]]},
            {"key": "S1:3", "id": 3, "sample": "S1", "chr": "chrM", "start": 3000, "stop": 3400, "reads": 15, "pairs": 8, "fragments": 8,
             "types": ["split", "1Md_1Mr"], "kinds": {"1Md_1Mr": 3}, "split": 5, "discordant": 3, "shared": 0, "unique": 8, "score": 13.0,
             "confidence": "high", "donor": [100, 900], "viruses": {"K03455.1": 8}, "genes": "MT-ND1", "where": "exon",
             "breakpoints": [
                 {"recipient": 3200, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "donor": 500, "reads": 5, "microhomology": 0, "reach": [90, 90], "split": 5, "clipped": 0, "fragments": 5},
             ], "detail": [[0, "S1.3", [[3050, 3150, 0, 0, "+"]], [[510, 610, 0, 0, "-"]], 2]]},
        ],
        "transfers": [
            {"id": 1, "rank": 1, "tier": 1, "chr": "chr1", "start": 1000, "stop": 1400, "samples": ["S1"], "loci": ["S1:1"],
             "reads": 20, "split": 8, "discordant": 4, "score": 20.0, "confidence": "high", "donor": [1, 635], "virus": "K03455.1",
             "viruses": {"K03455.1": 12}, "genes": "RCOR3", "where": "intron", "gene_models": [],
             "breakpoint": {"recipient": 1200, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "donor": 635, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
             "joins": [
                 {"recipient": 1200, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "donor": 635, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
                 {"recipient": 1204, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "donor": 1, "reads": 5, "microhomology": 0, "reach": [90, 90], "split": 5, "clipped": 0, "fragments": 5},
             ]},
            {"id": 2, "rank": 2, "tier": 1, "chr": "chr2", "start": 5000, "stop": 5400, "samples": ["S1"], "loci": ["S1:2"],
             "reads": 18, "split": 6, "discordant": 4, "score": 16.0, "confidence": "high", "donor": [100, 2600], "virus": "Tn3",
             "viruses": {"Tn3": 4, "L09137.2": 6}, "genes": "LRP1B", "where": "intron", "gene_models": [],
             "human_repeat": {"name": "L1PA16", "family": "LINE/L1", "distance": 20, "inside": False},
             "breakpoint": {"recipient": 5100, "flank": "R", "orientation": "-", "donor_chrom": "L09137.2", "donor": 1500, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
             "joins": [
                 {"recipient": 5100, "flank": "R", "orientation": "-", "donor_chrom": "L09137.2", "donor": 1500, "reads": 6, "microhomology": 0, "reach": [90, 90], "split": 6, "clipped": 0, "fragments": 6},
             ]},
            {"id": 3, "rank": 3, "tier": 1, "chr": "chrM", "start": 3000, "stop": 3400, "samples": ["S1"], "loci": ["S1:3"],
             "reads": 15, "split": 5, "discordant": 3, "score": 13.0, "confidence": "high", "donor": [100, 900], "virus": "K03455.1",
             "viruses": {"K03455.1": 8}, "genes": "MT-ND1", "where": "exon", "gene_models": [],
             "breakpoint": {"recipient": 3200, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "donor": 500, "reads": 5, "microhomology": 0, "reach": [90, 90], "split": 5, "clipped": 0, "fragments": 5},
             "joins": [
                 {"recipient": 3200, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "donor": 500, "reads": 5, "microhomology": 0, "reach": [90, 90], "split": 5, "clipped": 0, "fragments": 5},
             ]},
        ],
        "genes": [], "hotspots": [], "donor_junctions": [],
        "gene_info": {"RCOR3": {"name": "REST corepressor 3"}},
        "cohort": {"cohort_target": 300},
        "screen": {"donors": [], "cells": [], "by_donor": []},
        "library": [], "failures": {}, "run": {"threads": 8, "jobs": [], "telemetry": [], "usage": {}},
    }
    rerank(document)
    by_chr = {t["chr"]: t for t in document["transfers"]}
    assert document["meta"]["tier_schema"] == 6
    assert [t["tier"] for t in document["meta"]["tiers"]] == [1, 2, 3, 4, 5]
    assert by_chr["chr1"]["ev_grade"] == "P1" and by_chr["chr1"]["disposition"] == "pass"
    assert by_chr["chr2"]["disposition"] == "control" and by_chr["chrM"]["disposition"] == "compartment"
    assert by_chr["chr1"]["tier"] == 1 and by_chr["chr1"]["te_fingerprint"]["verdict"] == "canonical_transposition"
    assert by_chr["chr2"]["tier"] == 5 and by_chr["chr2"]["disposition"] == "control" and by_chr["chr2"]["virus"] == "L09137.2"
    assert by_chr["chr2"]["human_repeat"]["name"] == "L1PA16"  # preserved without RepeatMasker BED
    assert by_chr["chrM"]["tier"] == 5 and by_chr["chrM"]["disposition"] == "compartment"
    assert document["cohort"]["by_tier"] == {"1": 1, "2": 0, "3": 0, "4": 0, "5": 2}
    assert document["cohort"]["cohort_target"] == 300
    assert document["samples"][0]["tiers"] == {"1": 1, "2": 0, "3": 0, "4": 0, "5": 2}
    assert document["samples"][0]["study"] == "PRJ1" and document["samples"][0]["donor_age"] == "45y"
    assert document["gene_info"] == {"RCOR3": {"name": "REST corepressor 3"}}
    assert {c["donor"]: c["insertions"] for c in document["screen"]["cells"]} == {"K03455.1": 1, "Tn3": 0, "L09137.2": 0}
    assert "1 putative HIV-1 gene transfer" in document["meta"]["headline"]
    assert all(loc["detail"] for loc in document["loci"])  # held calls preserve reads
    packed = pack.pack(document)
    assert "pack" in packed and pack.unpack(packed)["transfers"][0]["chr"] == "chr1"


def test_classify_sample_group_and_assemble_propagation(tmp_path):
    from types import SimpleNamespace
    from wallaby.loci import Calling
    from wallaby.results import assemble, classify_sample_group

    assert classify_sample_group({}) == ""
    assert classify_sample_group({"sample_group": "primary_tumor", "tissue": "blood"}) == "primary_tumor"
    assert classify_sample_group({"cell_line": "HeLa", "donor_age_years": 31}) == "control_cell_line"
    assert classify_sample_group({"disease": "HIV-1 infection", "description": "positive control"}) == "control_primary"
    assert classify_sample_group({"tissue": "whole blood", "disease": "prostate cancer", "donor_age_years": 65}) == "primary_blood"
    assert classify_sample_group({"tissue": "PBMC", "disease": "AML", "donor_age_years": 52}) == "primary_tumor"
    assert classify_sample_group({"tissue": "Adjacent normal tissue", "disease": "Wilms tumor", "donor_age_years": 7}) == "primary_solid"
    assert classify_sample_group({"tissue": "Brain", "disease": "Neuroepithelioma", "donor_age_years": 14}) == "primary_tumor"
    assert classify_sample_group({"tissue": "Mullerian adenosarcoma", "donor_age_years": 60}) == "primary_tumor"
    assert classify_sample_group({"tissue": "formalin-fixed biopsy (tumoral mass)", "disease": "NSCLC", "donor_age_years": 63}) == "primary_tumor"
    assert classify_sample_group({"tissue": "Colon", "donor_age_years": 55}) == "primary_solid"

    found = SimpleNamespace(
        dataset="t", library="dna", donor_name="panel", donor_length=1000, circular=False,
        contigs=[{"name": "hpv18", "label": "HPV18", "kind": "virus", "length": 1000, "circular": True}],
        donor_genes=[], donor_library=[], recipient_name="hg38", chromosomes=[("chr1", 10000)],
        genes=None, repeats=None, calling=Calling(), machine={}, versions={}, cohort_target=0,
        samples=["S1", "S2", "S3"],
        status={"S1": {"stage": "waiting"}, "S2": {"stage": "waiting"}, "S3": {"stage": "waiting"}},
        results={},
        sample_meta={
            "S1": {"cell_line": "HeLa"},
            "S2": {"tissue": "whole blood", "disease": "prostate cancer", "donor_age_years": 65},
            "S3": {"tissue": "Brain", "disease": "Neuroepithelioma", "donor_age_years": 14},
        },
        warnings=[], failures={}, settings={}, jobs=[], series=[], usage={},
    )
    doc = assemble(found)
    groups = {s["name"]: s["sample_group"] for s in doc["samples"]}
    assert groups == {"S1": "control_cell_line", "S2": "primary_blood", "S3": "primary_tumor"}


def test_rerank_accepts_additive_sidecars():
    from wallaby import pack
    bp = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
          "reads": 6, "split": 6, "clipped": 0, "fragments": 6, "microhomology": 2, "reach": [70, 70]}
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "tissue": "colon", "modality": "ont", "alone": 10}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 900, "stop": 1200,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 7, "split": 6, "discordant": 1,
            "score": 13.0, "confidence": "high", "donor": [1, 100], "virus": "HIV-1", "viruses": {"HIV-1": 7},
            "genes": "", "where": "", "breakpoint": bp, "joins": [bp],
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "source": "longread", "chr": "chr1", "start": 900, "stop": 1200,
            "reads": 7, "pairs": 7, "fragments": 7, "types": ["split"], "kinds": {"1Md_1Mr": 1},
            "split": 6, "discordant": 1, "shared": 0, "unique": 7, "score": 13.0, "confidence": "high",
            "donor": [1, 100], "viruses": {"HIV-1": 7}, "breakpoints": [bp], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    lr_sidecar = {
        "1": {
            "meth": {"n_span": 3, "n_simplex_q20": 2, "n_duplex": 1, "host_pct": 78.0, "ins_pct": 71.0, "n_cpg": 25, "ok": True, "cgi_masked": False},
            "long_reads": [["r1", 5000, [0, 2000, "+"], [2000, 3000, "+", 0], [3000, 5000, "+"], 1, "789" * 10 + "78"]],
        }
    }
    hic_sidecar = {"1": {"cis_confirmed": True, "cis_contacts": 9, "trans_contacts": 1, "ratio": 9.0}}
    rerank(doc, longread_sidecar=lr_sidecar, hic_sidecar=hic_sidecar)
    tr = doc["transfers"][0]
    assert tr["tier"] == 1 and "grade" not in tr
    assert tr["meth"]["n_duplex"] == 1
    assert len(doc["loci"][0]["long_reads"]) == 1
    # Ensure FORMAT=1 pack/unpack preserves transfer.meth and locus.long_reads verbatim
    packed = pack.pack(doc)
    assert packed["pack"]["v"] == 1
    unpacked = pack.unpack(packed)
    assert unpacked["transfers"][0]["meth"] == tr["meth"]
    assert unpacked["loci"][0]["long_reads"] == doc["loci"][0]["long_reads"]


def test_l5_attach_lr_hit_never_pollutes_sr_locus():
    from wallaby.results import _attach_lr_hit

    sr_loc = {"key": "SR1:1", "sample": "SR1", "source": None, "chr": "chr5", "start": 100, "stop": 200, "detail": []}
    lr_loc = {"key": "LR1:lr1", "sample": "LR1", "source": "longread", "chr": "chr5", "start": 100, "stop": 200, "detail": []}
    tr = {"id": 1370, "chr": "chr5", "start": 100, "stop": 200, "samples": ["SR1", "LR1"], "loci": ["SR1:1", "LR1:lr1"]}
    hit = {"lr_sample": "LR1", "meth": {"n_span": 1, "platform": "ont"}, "long_reads": [["LR1.1/1", 5000, [0, 2000, "+"], [2000, 3000, "+", 0], [3000, 5000, "+"], 0, ""]]}
    _attach_lr_hit(tr, hit, {"SR1:1": sr_loc, "LR1:lr1": lr_loc})
    assert "long_reads" not in sr_loc
    assert lr_loc["long_reads"] == hit["long_reads"]
    assert tr["meth"]["n_span"] == 1
    # Mixed transfer where LR locus is absent: SR locus must stay clean
    sr_only_loc = {"key": "SR2:1", "sample": "SR2", "chr": "chr5", "start": 100, "stop": 200}
    tr2 = {"id": 2000, "chr": "chr5", "start": 100, "stop": 200, "samples": ["SR2"], "loci": ["SR2:1"]}
    _attach_lr_hit(tr2, hit, {"SR2:1": sr_only_loc})
    assert "long_reads" not in sr_only_loc
    assert tr2["meth"]["lr_sample"] == "LR1"
    # L6-1: Paired donor LR sample B must NEVER leak long_reads onto LR sample A's locus
    lr_a = {"key": "A:lr1", "sample": "A", "source": "longread", "chr": "chr5", "start": 100, "stop": 200}
    tr3 = {"id": 2001, "chr": "chr5", "start": 100, "stop": 200, "samples": ["A"], "loci": ["A:lr1"]}
    hit_b = {"lr_sample": "B", "meth": {"n_span": 1}, "long_reads": [["B.read1", 10000]]}
    _attach_lr_hit(tr3, hit_b, {"A:lr1": lr_a})
    assert "long_reads" not in lr_a, "L6-1: paired LR sample B must not write long_reads onto A's locus"


def test_round3_rerank_c4_c5_c6():
    bp = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
          "reads": 6, "split": 6, "clipped": 0, "fragments": 6, "microhomology": 2, "reach": [70, 70]}
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": True, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "tissue": "whole blood", "alone": 10}, {"name": "S2", "stage": "done", "tissue": "whole blood", "alone": 10}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 900, "stop": 1200,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 7, "split": 6, "discordant": 1,
            "score": 13.0, "confidence": "high", "donor": [1, 100], "virus": "HIV-1", "viruses": {"HIV-1": 7},
            "genes": "GENE1", "where": "intron", "gene_models": [{"name": "GENE1"}], "breakpoint": bp, "joins": [bp],
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 900, "stop": 1200,
            "reads": 7, "pairs": 7, "fragments": 7, "types": ["split"], "kinds": {"1Md_1Mr": 1},
            "split": 6, "discordant": 1, "shared": 0, "unique": 7, "score": 13.0, "confidence": "high",
            "donor": [1, 100], "viruses": {"HIV-1": 7}, "breakpoints": [bp], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    extra = [{
        "id": 2, "key": "S2:dn1", "sample": "S2", "chr": "chr1", "start": 980, "stop": 1050,
        "reads": 5, "pairs": 5, "fragments": 5, "types": ["split"], "kinds": {"assembled": 5},
        "split": 5, "discordant": 0, "shared": 0, "unique": 5, "score": 10.0, "confidence": "medium",
        "donor": [1, 80], "viruses": {"HIV-1": 5}, "breakpoints": [bp], "detail": [],
    }]
    # [C5] Offset by +35 bp (within +-50 bp tolerance), carrying hic inside longread_sidecar
    lr_sidecar = {
        "chr1:1035": {
            "meth": {"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0, "host_pct": 60.0, "ins_pct": 58.0, "n_cpg": 10, "ok": True, "cgi_masked": False},
            "hic": {"cis_confirmed": True, "cis_contacts": 7, "trans_contacts": 1, "ratio": 7.0},
        }
    }
    # [C6] 4 low-risk species before 1 high-risk species in insertion order
    sr = {"S1": {"checked": 1000, "species": {
        "low1": {"risk": "low", "reads": 50},
        "low2": {"risk": "low", "reads": 40},
        "low3": {"risk": "low", "reads": 30},
        "low4": {"risk": "low", "reads": 20},
        "mouse": {"risk": "high", "reads": 15},
    }}}
    rerank(doc, sample_reports=sr, extra_loci=extra, longread_sidecar=lr_sidecar)
    # [C4] Merged into the existing transfer, keeping genes/where/gene_models and updating samples/n_samples
    assert len(doc["transfers"]) == 1
    tr = doc["transfers"][0]
    assert tr["samples"] == ["S1", "S2"] and tr["n_samples"] == 2
    assert tr["genes"] == "GENE1" and tr["where"] == "intron" and tr["gene_models"] == [{"name": "GENE1"}]
    # [C5] ±50 bp match applied meth and hic from longread_sidecar
    assert tr["meth"]["n_cpg"] == 10 and tr["hic"]["cis_confirmed"] is True
    # [C6] High-risk species ranks first in sentinel unexpected[:4]
    unexp = doc["samples"][0]["sentinel"]["unexpected"]
    assert len(unexp) == 4 and unexp[0]["sp"] == "mouse" and unexp[0]["risk"] == "high"


def test_round5_rerank_extra_loci_preserves_genes_and_where():
    bp1 = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
           "reads": 6, "split": 6, "clipped": 0, "fragments": 6, "microhomology": 2, "reach": [70, 70], "genes": "TP53"}
    bp2 = {**bp1, "recipient": 1010, "genes": "WRAP53"}
    bp3 = {**bp1, "recipient": 9000, "genes": "BRCA1"}
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": True, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 10}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 900, "stop": 1200,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 6, "split": 6, "discordant": 0,
            "score": 12.0, "confidence": "high", "donor": [1, 100], "virus": "HIV-1", "viruses": {"HIV-1": 6},
            "genes": "TP53", "where": "exon", "breakpoint_genes": "TP53", "gene_models": [], "breakpoint": bp1, "joins": [bp1],
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 900, "stop": 1200,
            "reads": 6, "pairs": 6, "fragments": 6, "types": ["split"], "kinds": {"1Md_1Mr": 1},
            "split": 6, "discordant": 0, "shared": 0, "unique": 6, "score": 12.0, "confidence": "high",
            "donor": [1, 100], "viruses": {"HIV-1": 6}, "genes": "TP53", "where": "exon", "breakpoints": [bp1], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    extra = [
        {"id": 2, "key": "S1:rs2", "sample": "S1", "chr": "chr1", "start": 980, "stop": 1050,
         "reads": 3, "pairs": 3, "fragments": 3, "types": ["split"], "kinds": {"1Md_1Mr": 1},
         "split": 3, "discordant": 0, "shared": 0, "unique": 3, "score": 6.0, "confidence": "medium",
         "donor": [1, 80], "viruses": {"HIV-1": 3}, "genes": "WRAP53", "where": "intron", "breakpoints": [bp2], "detail": []},
        {"id": 3, "key": "S1:rs3", "sample": "S1", "chr": "chr1", "start": 8900, "stop": 9100,
         "reads": 5, "pairs": 5, "fragments": 5, "types": ["split"], "kinds": {"1Md_1Mr": 1},
         "split": 5, "discordant": 0, "shared": 0, "unique": 5, "score": 10.0, "confidence": "high",
         "donor": [1, 80], "viruses": {"HIV-1": 5}, "genes": "BRCA1", "where": "exon", "breakpoints": [bp3], "detail": []},
    ]
    rerank(doc, extra_loci=extra)
    assert len(doc["transfers"]) == 2
    by_start = sorted(doc["transfers"], key=lambda t: t["start"])
    assert "TP53" in by_start[0]["genes"] and "WRAP53" in by_start[0]["genes"]
    assert by_start[0]["breakpoint_genes"] in ("TP53", "WRAP53")
    assert by_start[1]["genes"] == "BRCA1" and by_start[1]["where"] == "exon" and by_start[1]["breakpoint_genes"] == "BRCA1"

    # [C1] If the winning merged breakpoint lacks "genes", stale breakpoint_genes is cleared
    bp_no_g = {k: v for k, v in bp1.items() if k != "genes"}
    bp_no_g.update(recipient=1150, fragments=20, split=20, reads=20)
    extra_strong = [{
        "id": 4, "key": "S1:rs4", "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1200,
        "reads": 20, "pairs": 20, "fragments": 20, "types": ["split"], "kinds": {"1Md_1Mr": 1},
        "split": 20, "discordant": 0, "shared": 0, "unique": 20, "score": 40.0, "confidence": "high",
        "donor": [1, 80], "viruses": {"HIV-1": 20}, "breakpoints": [bp_no_g], "detail": [],
    }]
    rerank(doc, extra_loci=extra_strong)
    merged_tr = sorted(doc["transfers"], key=lambda t: t["start"])[0]
    assert merged_tr["breakpoint"]["recipient"] == 1150
    assert merged_tr["breakpoint_genes"] == ""

    # [C2] counted_pairs_exact is popped when an extra locus omits it, and recomputed when all members carry it
    doc["transfers"][0]["counted_pairs_exact"] = 1
    doc["loci"][0]["counted_pairs_exact"] = 1
    rerank(doc, extra_loci=[{
        "id": 5, "key": "S1:rs5", "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1100,
        "reads": 5, "pairs": 5, "fragments": 5, "types": ["discordant"], "kinds": {"1Md_1Mr": 1},
        "split": 0, "discordant": 5, "shared": 0, "unique": 5, "score": 5.0, "confidence": "low",
        "donor": [1, 80], "viruses": {"HIV-1": 5}, "breakpoints": [], "detail": [],
    }])
    assert "counted_pairs_exact" not in sorted(doc["transfers"], key=lambda t: t["start"])[0]

    doc_b = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 10}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 2, "tier_label": "Probable", "chr": "chr1", "start": 900, "stop": 1200,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 5, "split": 0, "discordant": 5,
            "counted_pairs_exact": 1, "score": 5.0, "confidence": "low", "donor": [1, 100], "virus": "HIV-1",
            "viruses": {"HIV-1": 5}, "genes": "", "where": "", "gene_models": [], "breakpoint": None, "joins": [],
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 900, "stop": 1200,
            "reads": 5, "pairs": 5, "fragments": 5, "types": ["discordant"], "kinds": {"1Md_1Mr": 1},
            "split": 0, "discordant": 5, "shared": 0, "unique": 5, "counted_pairs_exact": 1,
            "score": 5.0, "confidence": "low", "donor": [1, 100], "viruses": {"HIV-1": 5}, "breakpoints": [], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    rerank(doc_b, extra_loci=[{
        "id": 2, "key": "S1:rs2", "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1100,
        "reads": 5, "pairs": 5, "fragments": 5, "types": ["discordant"], "kinds": {"1Md_1Mr": 1},
        "split": 0, "discordant": 5, "shared": 0, "unique": 5, "counted_pairs_exact": 5,
        "score": 5.0, "confidence": "low", "donor": [1, 80], "viruses": {"HIV-1": 5}, "breakpoints": [], "detail": [],
    }])
    assert doc_b["transfers"][0]["counted_pairs_exact"] == 6


def test_round10_standalone_extra_loci_does_not_collide_sidecar_id():
    bp1 = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
           "reads": 5, "split": 5, "clipped": 0, "fragments": 5, "microhomology": 2, "reach": [70, 70]}
    bp2 = {**bp1, "recipient": 50000}
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "HIV-1", "length": 9181, "circular": False, "genes": [], "contigs": [{"name": "HIV-1", "label": "HIV-1", "kind": "virus", "length": 9181, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000], ["chr2", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 10}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 1, "tier_label": "Confirmed", "chr": "chr1", "start": 950, "stop": 1050,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 5, "split": 5, "discordant": 0,
            "score": 10.0, "confidence": "high", "donor": [1, 100], "virus": "HIV-1", "viruses": {"HIV-1": 5},
            "genes": "", "where": "", "gene_models": [], "breakpoint": bp1, "joins": [bp1],
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 950, "stop": 1050,
            "reads": 5, "pairs": 5, "fragments": 5, "types": ["split"], "kinds": {"1Md_1Mr": 1},
            "split": 5, "discordant": 0, "shared": 0, "unique": 5, "score": 10.0, "confidence": "high",
            "donor": [1, 100], "viruses": {"HIV-1": 5}, "breakpoints": [bp1], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    standalone = [{
        "id": 2, "key": "S1:dn1", "sample": "S1", "chr": "chr2", "start": 49950, "stop": 50050,
        "reads": 5, "pairs": 5, "fragments": 5, "types": ["split"], "kinds": {"assembled": 5},
        "split": 5, "discordant": 0, "shared": 0, "unique": 5, "score": 10.0, "confidence": "medium",
        "donor": [1, 80], "viruses": {"HIV-1": 5}, "breakpoints": [bp2], "detail": [],
    }]
    lr_sc = {"1": {"meth": {"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0, "host_pct": 70.0, "ins_pct": 68.0, "n_cpg": 10, "ok": True, "cgi_masked": False}}}
    hic_sc = {"1": {"cis_confirmed": True, "cis_contacts": 8, "trans_contacts": 1, "ratio": 8.0}}
    rerank(doc, extra_loci=standalone, longread_sidecar=lr_sc, hic_sidecar=hic_sc)
    by_chr = {t["chr"]: t for t in doc["transfers"]}
    assert by_chr["chr1"]["meth"]["n_cpg"] == 10 and by_chr["chr1"]["hic"]["cis_confirmed"] is True
    assert "meth" not in by_chr["chr2"] and "hic" not in by_chr["chr2"]


def test_timeline_extends_open_jobs_to_now():
    from wallaby.results import timeline

    out = timeline([
        {"job": "scan", "sample": "S1", "threads": 10, "start": 10.0, "end": 50.0},
        {"job": "archive", "sample": "S1", "threads": 20, "start": 50.0, "end": None},
    ], now=120.5)
    assert out[0]["end"] == 50.0 and "live" not in out[0]
    assert out[1]["end"] == 120.5 and out[1]["live"] is True


def test_rerank_preserves_clipped_mates_when_detail_stripped_and_writes_5tier_csv(tmp_path):
    from wallaby.results import write

    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": True, "finished": True},
        "donor": {"name": "panel", "length": 1500, "circular": False, "genes": [],
                  "contigs": [{"name": "IS1", "label": "IS1", "kind": "bacterial_mge", "length": 1500, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 5}],
        "transfers": [{
            "id": 1, "rank": 1, "tier": 3, "chr": "chr1", "start": 1000, "stop": 1040,
            "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 4, "split": 0, "discordant": 4,
            "score": 4.0, "confidence": "low", "donor": [1, 100], "virus": "IS1", "viruses": {"IS1": 4},
            "genes": "", "where": "", "gene_models": [], "breakpoint": None, "joins": [],
            "clipped_mates": True,
        }],
        "loci": [{
            "id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1040,
            "reads": 4, "pairs": 4, "fragments": 4, "types": ["1Md_1Mr"], "kinds": {"1Md_1Mr": 4},
            "split": 0, "discordant": 4, "shared": 0, "unique": 4, "score": 4.0, "confidence": "low",
            "donor": [1, 100], "viruses": {"IS1": 4}, "breakpoints": [], "detail": [],
        }],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    rerank(doc)
    tr = doc["transfers"][0]
    assert tr["clipped_mates"] is True and tr["tier"] == 5 and tr["tier_label"] == "Tier 5 · Blocked"
    assert "clipped_mates" in {f["code"] for f in tr["flags"]}
    write(doc, tmp_path)
    header = (tmp_path / "samples.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "tier1_complete,tier2_strong,tier3_moderate,tier4_low,tier5_blocked" in header


def test_l1_5_per_sample_index_hop_veto_and_shared_donor_guards():
    from wallaby.loci import Calling
    from wallaby.rank import rank_transfers

    calling = Calling()
    bp_hi = {"recipient": 1000, "flank": "L", "orientation": "+", "donor_chrom": "HIV-1", "donor": 50,
             "reads": 50, "split": 50, "clipped": 0, "fragments": 50, "microhomology": 0, "reach": [80, 80]}
    bp_hop = {**bp_hi, "recipient": 1002, "reads": 4, "split": 4, "fragments": 4}  # within tolerance=3, crosses //3 boundary (1000//3=333 vs 1002//3=334)

    # 1. Multi-sample merged transfer in same study: S_hi (50 frags) stays Tier 2; S_hop (4 frags, >=10x lower, diff donor) -> Tier 5 index_hop_veto
    l_hi = {"key": "S_hi:1", "id": 1, "sample": "S_hi", "chr": "chr1", "start": 950, "stop": 1150,
            "reads": 50, "pairs": 50, "fragments": 50, "types": ["split"], "kinds": {"1Md_1Mr": 5},
            "split": 50, "discordant": 5, "shared": 0, "unique": 50, "score": 100.0, "confidence": "high",
            "donor": [1, 200], "viruses": {"HIV-1": 50}, "breakpoints": [bp_hi], "detail": []}
    l_hop = {**l_hi, "key": "S_hop:1", "id": 2, "sample": "S_hop", "reads": 4, "pairs": 4, "fragments": 4,
             "split": 4, "discordant": 2, "unique": 4, "score": 8.0, "viruses": {"HIV-1": 4}, "breakpoints": [bp_hop]}
    l_same_donor = {**l_hop, "key": "S_sib:1", "id": 3, "sample": "S_sib"}
    tr_multi = {
        "chr": "chr1", "start": 950, "stop": 1150, "samples": ["S_hi", "S_hop", "S_sib"],
        "loci": ["S_hi:1", "S_hop:1", "S_sib:1"], "reads": 58, "split": 58, "discordant": 9,
        "score": 116.0, "confidence": "high", "donor": [1, 200], "virus": "HIV-1",
        "viruses": {"HIV-1": 58}, "breakpoint": bp_hi, "joins": [bp_hi], "genes": "", "where": "",
    }
    studies = {"S_hi": "PRJ_A", "S_hop": "PRJ_A", "S_sib": "PRJ_A"}
    smeta = {
        "S_hi": {"name": "S_hi", "study": "PRJ_A", "donor_id": "D1"},
        "S_sib": {"name": "S_sib", "study": "PRJ_A", "donor_id": "D1"},  # same biological donor as S_hi -> NOT hopped!
        "S_hop": {"name": "S_hop", "study": "PRJ_A", "donor_id": "D2"},
    }
    ranked = rank_transfers([tr_multi], [l_hi, l_hop, l_same_donor], calling, 3, "HIV-1",
                            sample_studies=studies, sample_meta=smeta)
    by_s = {r["sample"]: r for r in ranked[0]["by_sample"]}
    assert ranked[0]["tier"] == 2 and not ranked[0].get("index_hop_veto")
    assert by_s["S_hi"]["tier"] == 2 and not by_s["S_hi"].get("index_hop_veto")
    assert by_s["S_sib"]["tier"] == 3 and not by_s["S_sib"].get("index_hop_veto")
    assert by_s["S_hop"]["tier"] == 5 and by_s["S_hop"].get("index_hop_veto") is True

    # 2. Genuine shared control: >=2 distinct biological donors with high counts -> low-count third donor is NOT falsely vetoed
    l_hi2 = {**l_hi, "key": "S_hi2:1", "id": 4, "sample": "S_hi2", "reads": 40, "fragments": 40, "unique": 40, "viruses": {"HIV-1": 40}}
    tr_shared = {
        **tr_multi, "samples": ["S_hi", "S_hi2", "S_hop"], "loci": ["S_hi:1", "S_hi2:1", "S_hop:1"],
        "reads": 94, "split": 94, "discordant": 12,
    }
    studies2 = {"S_hi": "PRJ_A", "S_hi2": "PRJ_A", "S_hop": "PRJ_A"}
    smeta2 = {
        "S_hi": {"name": "S_hi", "study": "PRJ_A", "donor_id": "D1"},
        "S_hi2": {"name": "S_hi2", "study": "PRJ_A", "donor_id": "D3"},
        "S_hop": {"name": "S_hop", "study": "PRJ_A", "donor_id": "D2"},
    }
    ranked_shared = rank_transfers([tr_shared], [l_hi, l_hi2, l_hop], calling, 3, "HIV-1",
                                   sample_studies=studies2, sample_meta=smeta2)
    by_s2 = {r["sample"]: r for r in ranked_shared[0]["by_sample"]}
    assert not by_s2["S_hop"].get("index_hop_veto") and by_s2["S_hop"]["tier"] == 3

    # 3. Single-sample transfer hopping from another transfer in same study -> transfer itself becomes Tier 5 + index_hop_veto flag
    tr_src = {**tr_multi, "samples": ["S_hi"], "loci": ["S_hi:1"], "reads": 50, "split": 50, "discordant": 5}
    tr_dst = {**tr_multi, "samples": ["S_hop"], "loci": ["S_hop:1"], "reads": 4, "split": 4, "discordant": 2, "breakpoint": bp_hop, "joins": [bp_hop]}
    ranked_pair = rank_transfers([tr_src, tr_dst], [l_hi, l_hop], calling, 2, "HIV-1",
                                 sample_studies=studies, sample_meta=smeta)
    by_samp_tr = {t["samples"][0]: t for t in ranked_pair}
    assert by_samp_tr["S_hi"]["tier"] == 2
    assert by_samp_tr["S_hop"]["tier"] == 5 and by_samp_tr["S_hop"]["index_hop_veto"] is True
    assert "index_hop_veto" in {f["code"] for f in by_samp_tr["S_hop"]["flags"]}


def test_l1_6_keep_reads_then_rerank_is_idempotent_for_clipped_mates_and_multilocus_dedup():
    from wallaby.loci import UNIQUE

    dbl = [[0, f"c{i}", [[1000 + i * 20, 1029 + i * 20, 20, 30, "+"]], [[10 + i * 20, 109 + i * 20, 0, 0, "+"]], UNIQUE] for i in range(4)]
    shared_r1 = [0, "BR1", [[2050, 2100, 0, 0, "+"]], [[10, 60, 0, 0, "+"]], UNIQUE]
    shared_r2 = [0, "BR2", [[2055, 2105, 0, 0, "+"]], [[15, 65, 0, 0, "+"]], UNIQUE]
    doc = {
        "version": 3,
        "meta": {"calling": {"alpha": 0.05}, "annotated": False, "finished": True},
        "donor": {"name": "panel", "length": 1500, "circular": False, "genes": [],
                  "contigs": [{"name": "IS1", "label": "IS1", "kind": "bacterial_mge", "length": 1500, "circular": False}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000], ["chr2", 100000]]},
        "samples": [{"name": "S1", "stage": "done", "alone": 10}],
        "loci": [
            {"id": 1, "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 1000, "stop": 1060,
             "reads": 4, "pairs": 4, "fragments": 4, "types": ["1Md_1Mr"], "kinds": {"1Md_1Mr": 4},
             "split": 0, "discordant": 4, "shared": 0, "unique": 4, "score": 4.0, "confidence": "low",
             "donor": [1, 100], "viruses": {"IS1": 4}, "breakpoints": [], "detail": dbl},
            {"id": 2, "key": "S1:2", "sample": "S1", "chr": "chr2", "start": 2000, "stop": 2120,
             "reads": 3, "pairs": 3, "fragments": 3, "types": ["1Md_1Mr"], "kinds": {"1Md_1Mr": 3},
             "split": 0, "discordant": 3, "shared": 0, "unique": 3, "score": 3.0, "confidence": "low",
             "donor": [1, 100], "viruses": {"IS1": 3}, "breakpoints": [], "detail": [shared_r1, shared_r2]},
            {"id": 3, "key": "S1:3", "sample": "S1", "chr": "chr2", "start": 2300, "stop": 2420,
             "reads": 3, "pairs": 3, "fragments": 3, "types": ["1Md_1Mr"], "kinds": {"1Md_1Mr": 3},
             "split": 0, "discordant": 3, "shared": 0, "unique": 2, "score": 3.0, "confidence": "low",
             "donor": [1, 100], "viruses": {"IS1": 3}, "breakpoints": [], "detail": [shared_r1, shared_r2]},
        ],
        "transfers": [
            {"id": 1, "rank": 1, "tier": 4, "chr": "chr1", "start": 1000, "stop": 1060,
             "samples": ["S1"], "n_samples": 1, "loci": ["S1:1"], "reads": 4, "split": 0, "discordant": 4,
             "score": 4.0, "confidence": "low", "donor": [1, 100], "virus": "IS1", "viruses": {"IS1": 4},
             "genes": "", "where": "", "gene_models": [], "breakpoint": None, "joins": []},
            {"id": 2, "rank": 2, "tier": 4, "chr": "chr2", "start": 2000, "stop": 2420,
             "samples": ["S1"], "n_samples": 1, "loci": ["S1:2", "S1:3"], "reads": 4, "split": 0, "discordant": 4,
             "score": 6.0, "confidence": "low", "donor": [1, 100], "virus": "IS1", "viruses": {"IS1": 6},
             "genes": "", "where": "", "gene_models": [], "breakpoint": None, "joins": []},
        ],
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    rerank(doc)
    # Force-clear detail on all non-T1/T2 loci (simulating >300 loci budget)
    keep_reads(doc["loci"], doc["transfers"], most=0)
    assert all(not loc["detail"] for loc in doc["loci"])
    snap1 = {
        t["chr"]: (t["tier"], t["fragments"], t.get("clipped_mates"), t.get("log10_e"),
                   [(r["sample"], r["tier"], r["fragments"], r["discordant"], r.get("log10_e")) for r in t["by_sample"]])
        for t in doc["transfers"]
    }
    rerank(doc)
    snap2 = {
        t["chr"]: (t["tier"], t["fragments"], t.get("clipped_mates"), t.get("log10_e"),
                   [(r["sample"], r["tier"], r["fragments"], r["discordant"], r.get("log10_e")) for r in t["by_sample"]])
        for t in doc["transfers"]
    }
    assert snap1 == snap2
    assert snap2["chr1"][0] == 5 and snap2["chr1"][2] is True and snap2["chr1"][4][0][1] == 5
    assert snap2["chr2"][1] == 4 and snap2["chr2"][4][0][2] == 4


def test_l1_16_canonicalize_shifts_locus_and_transfer_donor_ranges():
    from wallaby.results import _canonicalize_document_donors

    aliases = {"NC_001802.1": "K03455.1"}
    offsets = {"NC_001802.1": 454}
    doc = {
        "donor": {"contigs": [
            {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719},
            {"name": "NC_001802.1", "label": "HIV-1 RefSeq", "kind": "virus", "length": 9181},
        ]},
        "samples": [],
        "loci": [{
            "key": "S1:1",
            "donor": [50, 8697],
            "viruses": {"NC_001802.1": 4},
            "breakpoints": [{"donor_chrom": "NC_001802.1", "donor": 8625}],
            "detail": [[2, "S1.1", [[100, 150, 0, 0, "+"]], [[8625, 8697, 0, 0, "+"]], 3]],
        }],
        "transfers": [{
            "id": 1, "loci": ["S1:1"], "donor": [50, 8697],
            "virus": "NC_001802.1", "viruses": {"NC_001802.1": 4},
            "joins": [{"donor_chrom": "NC_001802.1", "donor": 8625}],
            "breakpoint": {"donor_chrom": "NC_001802.1", "donor": 8625},
        }],
    }
    _canonicalize_document_donors(doc, aliases, offsets)
    loc = doc["loci"][0]
    tr = doc["transfers"][0]
    assert loc["donor"] == [504, 9151]
    assert loc["detail"][0][3][0][:2] == [9079, 9151]
    assert tr["donor"] == [504, 9151]
    assert tr["breakpoint"]["donor"] == 9079
    assert tr["donor"][0] <= tr["breakpoint"]["donor"] <= tr["donor"][1]


def test_l2_3_adapter_quarantine_strips_pure_rescues_mixed_and_preserves_screen(monkeypatch):
    from wallaby import results as results_mod

    pfos = "gnl|uv|JX069762.1:1-134"
    bio = "NC_001526.4"
    monkeypatch.setattr(results_mod, "_load_donor_aliases", lambda path=None: {})
    monkeypatch.setattr(results_mod, "_load_donor_sub_kinds", lambda path=None: {pfos: "sequencing_adapter"})

    contigs = [
        {"name": pfos, "label": "Cloning vector pFosill-2", "kind": "negative_control", "length": 134,
         "info": {"sub_kind": "lab_vector"}},  # stale sub_kind in saved results.json -> synced to sequencing_adapter
        {"name": bio, "label": "HPV16", "kind": "virus", "length": 7906, "info": {}},
    ]
    loc_pure = {
        "id": 1, "sample": "S1", "key": "S1:1", "chr": "chr1", "start": 1000, "stop": 1150,
        "reads": 8, "pairs": 8, "fragments": 8, "types": ["split"], "kinds": {"split": 8},
        "split": 8, "discordant": 0, "shared": 0, "unique": 8,
        "viruses": {pfos: 8}, "donor": [1, 134], "score": 16.0, "confidence": "high",
        "breakpoints": [{"recipient": 1050, "flank": "L", "orientation": "+", "donor_chrom": pfos, "donor": 50,
                         "reads": 8, "split": 8, "clipped": 8, "fragments": 8, "microhomology": 0, "reach": [80, 60]}],
        "detail": [],
    }
    loc_mixed = {
        "id": 2, "sample": "S1", "key": "S1:2", "chr": "chr2", "start": 5000, "stop": 5200,
        "reads": 10, "pairs": 10, "fragments": 10, "types": ["split"], "kinds": {"split": 10},
        "split": 10, "discordant": 0, "shared": 0, "unique": 10,
        "viruses": {pfos: 6, bio: 5}, "donor": [20, 3200], "score": 20.0, "confidence": "high",
        "breakpoints": [
            {"recipient": 5100, "flank": "L", "orientation": "+", "donor_chrom": pfos, "donor": 40,
             "reads": 6, "split": 6, "clipped": 6, "fragments": 6, "microhomology": 0, "reach": [80, 60]},
            {"recipient": 5102, "flank": "L", "orientation": "+", "donor_chrom": bio, "donor": 3100,
             "reads": 5, "split": 5, "clipped": 5, "fragments": 5, "microhomology": 0, "reach": [80, 60]},
        ],
        "detail": [],
    }
    tr_pure = {
        "id": 1, "chr": "chr1", "start": 1000, "stop": 1150, "samples": ["S1"], "n_samples": 1,
        "loci": ["S1:1"], "reads": 8, "fragments": 8, "split": 8, "discordant": 0,
        "score": 16.0, "confidence": "high", "donor": [1, 134], "virus": pfos, "viruses": {pfos: 8},
        "breakpoint": loc_pure["breakpoints"][0], "joins": list(loc_pure["breakpoints"]),
    }
    tr_mixed = {
        "id": 2, "chr": "chr2", "start": 5000, "stop": 5200, "samples": ["S1"], "n_samples": 1,
        "loci": ["S1:2"], "reads": 10, "fragments": 10, "split": 10, "discordant": 0,
        "score": 20.0, "confidence": "high", "donor": [20, 3200], "virus": pfos,
        "viruses": {pfos: 6, bio: 5},
        "breakpoint": loc_mixed["breakpoints"][0], "joins": list(loc_mixed["breakpoints"]),
    }
    doc = {
        "version": 3,
        "meta": {"title": "t", "headline": "", "summary": "", "dataset": "t", "library": "dna", "note": "",
                 "warnings": [], "annotated": False, "finished": True, "calling": {"alpha": 0.05}},
        "donor": {"name": "panel", "length": 8040, "circular": False, "genes": [], "contigs": contigs},
        "library": [dict(c) for c in contigs],
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000], ["chr2", 100000]]},
        "samples": [{
            "name": "S1", "stage": "done", "alone": 5, "sequenced": 1000000, "loci": 2,
            "donor_depth": {"contigs": [{"name": pfos, "reads": 4200, "strong": 4000}, {"name": bio, "reads": 500, "strong": 480}]},
        }],
        "transfers": [tr_pure, tr_mixed],
        "loci": [loc_pure, loc_mixed],
        "screen": {"donors": [], "cells": {}},
        "genes": [], "hotspots": [], "donor_junctions": [], "failures": {}, "run": {},
    }
    results_mod.rerank(doc)
    # 1. Pure-adapter locus & transfer dropped; mixed transfer rescued onto biological HPV16
    assert len(doc["loci"]) == 1 and doc["loci"][0]["key"] == "S1:2"
    assert len(doc["transfers"]) == 1
    tr = doc["transfers"][0]
    assert tr["chr"] == "chr2" and tr["loci"] == ["S1:2"]
    assert tr["virus"] == bio
    assert tr["viruses"] == {bio: 5}
    assert tr["breakpoint"]["donor_chrom"] == bio and tr["breakpoint"]["donor"] == 3100
    assert all(j["donor_chrom"] == bio for j in tr["joins"])
    assert tr["donor"] == [3100, 3100]
    assert not tr.get("is_vector")
    assert doc["samples"][0]["loci"] == 1
    # 2. Adapter contig & screen.cells preserved for QC, and meta.adapter_filtered recorded
    assert any(c["name"] == pfos and c["info"]["sub_kind"] == "sequencing_adapter" for c in doc["donor"]["contigs"])
    assert any(d["name"] == pfos for d in doc["screen"]["donors"])
    assert doc["meta"]["adapter_filtered"] == {
        "contigs": 1, "reads": 4200, "transfers_suppressed": 1, "loci_suppressed": 1,
    }
    # 3. Ageing v2 neg_ctrl_raw_k stays 0 and second rerank() is idempotent
    assert doc["ageing"]["calibration"]["neg_ctrl_raw_k"] == 0
    results_mod.rerank(doc)
    assert doc["meta"]["adapter_filtered"]["transfers_suppressed"] == 1
    assert doc["meta"]["adapter_filtered"]["loci_suppressed"] == 1


def test_l3_2_canonicalize_locus_remaps_donor_spans_with_offsets():
    from wallaby import results as results_mod
    loc = {
        "key": "S1:1", "sample": "S1", "chr": "chr1", "start": 100, "stop": 200,
        "viruses": {"ALIAS_A": 4, "CANON": 2}, "virus": "ALIAS_A",
        "donor": [10, 300],
        "donor_spans": {"ALIAS_A": [10, 80], "CANON": [200, 300]},
        "breakpoints": [],
    }
    out = results_mod._canonicalize_locus(loc, {"ALIAS_A": "CANON"}, {"ALIAS_A": 50})
    assert out["virus"] == "CANON"
    assert out["donor_spans"] == {"CANON": [60, 300]}


def test_l4_4_and_u8_keep_reads_atomic_io_fetch_and_source_of(tmp_path, monkeypatch):
    import asyncio
    import json
    from pathlib import Path
    from types import SimpleNamespace
    from wallaby import fetch, pipeline, results as results_mod

    # U8-py: keep_reads retains full detail for Pass (P1-P3) and Clonal Ambiguous even beyond most=0, while clearing Artifact
    det = [[0, "r1", [[100, 150, 0, 0, "+"]], [[10, 60, 0, 0, "+"]], 2]]
    loci = [
        {"key": "S_BULK:1", "sample": "S_BULK", "detail": list(det), "viruses": {"V1": 3}},
        {"key": "S_CLONE:2", "sample": "S_CLONE", "detail": list(det), "viruses": {"V1": 3}},
        {"key": "S_BULK:3", "sample": "S_BULK", "detail": list(det), "viruses": {"V1": 3}},
    ]
    transfers = [
        {"id": 1, "rank": 1, "tier": 3, "ev_grade": "P3", "disposition": "pass", "samples": ["S_BULK"], "loci": ["S_BULK:1"]},
        {"id": 2, "rank": 2, "tier": 5, "ev_grade": "P4", "disposition": "ambiguous", "samples": ["S_CLONE"], "loci": ["S_CLONE:2"]},
        {"id": 3, "rank": 3, "tier": 5, "ev_grade": "P4", "disposition": "artifact", "samples": ["S_BULK"], "loci": ["S_BULK:3"]},
    ]
    samples = {"S_BULK": {"modality": "bulk"}, "S_CLONE": {"modality": "clonal"}}
    results_mod.keep_reads(loci, transfers, most=0, samples=samples)
    assert len(loci[0]["detail"]) == 1, "Pass P3 must keep reads"
    assert len(loci[1]["detail"]) == 1, "Clonal Ambiguous must keep reads"
    assert loci[2]["detail"] == [], "Bulk Artifact cleared when beyond most"

    # L4-4: write_json & write_table write atomically without leaving .tmp files
    jp = tmp_path / "sidecar.json"
    results_mod.write_json(jp, {"ok": True}, indent=2)
    assert json.loads(jp.read_text(encoding="utf-8")) == {"ok": True}
    assert not list(tmp_path.glob("*.tmp"))

    # L4-4: fetch_file does NOT skip aria2c or unlink partial when .aria2 sidecar exists even if st_size == size
    fq = tmp_path / "x.fq.gz"
    fq.write_bytes(b"12345678")
    Path(f"{fq}.aria2").write_bytes(b"ctrl")
    aria_called = []

    async def fake_run(cmd, folder):
        aria_called.append(cmd)
        Path(f"{fq}.aria2").unlink(missing_ok=True)

    monkeypatch.setattr(fetch, "run", fake_run)
    monkeypatch.setattr(fetch, "md5_of", lambda p: "goodmd5")
    got = asyncio.run(fetch.fetch_file("https://example.org/x.fq.gz", "goodmd5", 8, tmp_path, 4))
    assert got == fq and len(aria_called) == 1

    # L4-4: Run.source_of does NOT permanently lock "ena" when sample 0 has files == []
    run_obj = object.__new__(pipeline.Run)
    run_obj._source = None
    run_obj.settings = SimpleNamespace(source="auto")
    run_obj.streaming = True
    run_obj.files = {"S0": [], "S1": [("https://ena/a.fq.gz", "md5", 100)]}
    monkeypatch.setattr(fetch, "ena_is_slow", lambda files: asyncio.sleep(0, result=True))
    assert asyncio.run(run_obj.source_of(SimpleNamespace(accession="S0"))) == "ena"
    assert run_obj._source is None, "must not lock _source when sample 0 had files=[]"
    assert asyncio.run(run_obj.source_of(SimpleNamespace(accession="S1"))) == "sra"
    assert run_obj._source == "sra"
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump failed to resolve column 'READ' idx '4'")) is True
    assert pipeline._is_sra_stream_crash(RuntimeError("fastq-dump exit code 3")) is False


def test_apply_cohort_plan_drops_stale_queued_rows():
    from wallaby.results import _apply_cohort_plan

    existing = [
        {"name": "S_DONE", "stage": "done", "order": 1, "wave": "Wave 0"},
        {"name": "S_ACTIVE", "stage": "reading", "order": 2, "wave": "Wave 1"},
        {"name": "S_FAILED", "stage": "failed", "order": 3, "wave": "Wave 1"},
        {"name": "S_STALE_Q", "stage": "queued", "order": 4, "wave": "Wave 4"},
    ]
    new_plan = [
        {"name": "S_DONE", "order": 1, "wave": "Wave 0", "modality": "bulk"},
        {"name": "S_NEW", "order": 2, "wave": "Wave 4", "modality": "clonal"},
        {"name": "S_LR", "order": 3, "wave": "Wave LR-1", "modality": "hifi"},
    ]
    merged = _apply_cohort_plan(existing, new_plan)
    names = {r["name"] for r in merged}
    assert "S_DONE" in names and "S_ACTIVE" in names and "S_FAILED" in names
    assert "S_NEW" in names and "S_LR" in names
    assert "S_STALE_Q" not in names


def test_l6_3_rerank_attaches_longread_after_cohort_plan_and_finished_ignores_lr_queued():
    from wallaby import results as results_mod

    # 1. _apply_cohort_plan backfills disease_arm and donor_id onto active/done samples
    existing = [{"name": "SRR_CHEMO", "stage": "waiting", "order": 10, "wave": "Wave 4"}]
    plan = [
        {"name": "SRR_CHEMO", "order": 10, "wave": "Wave 4", "modality": "clonal", "disease_arm": "post_chemo", "donor_id": "D42"},
        {"name": "SRR_HIFI_DONE", "order": 668, "wave": "Wave LR-1", "modality": "hifi", "donor_age_years": 65.0, "sample_group": "primary_blood"},
        {"name": "SRR_ONT_QUEUED", "order": 669, "wave": "Wave LR-2", "modality": "ont", "donor_age_years": 70.0, "sample_group": "primary_solid"},
    ]
    merged = results_mod._apply_cohort_plan(existing, plan)
    by_n = {s["name"]: s for s in merged}
    assert by_n["SRR_CHEMO"]["disease_arm"] == "post_chemo"
    assert by_n["SRR_CHEMO"]["donor_id"] == "D42"

    # 2. rerank() attaches longread_summaries AFTER _apply_cohort_plan and promotes queued LR rows -> done
    base_doc = {
        "meta": {"dataset": "lgt_ageing", "calling": {"alpha": 0.05, "gap": 500, "merge_gap": 100}},
        "donor": {"name": "screen_v5", "length": 10000, "genes": [], "contigs": [{"name": "fe1", "label": "FE1", "kind": "foreign_euk_te", "length": 5000}]},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 100000]]},
        "samples": [{"name": "SRR_WGS1", "stage": "done", "sequenced": 100000, "modality": "bulk"}],
        "loci": [],
        "transfers": [],
        "places": [],
    }
    lr_sums = {"SRR_HIFI_DONE": {"n_eff_lr": 6.6, "germline_mei_recall": 0.91, "neg_ctrl_k": 0}}
    plan_for_rerank = [
        {"name": "SRR_WGS1", "order": 1, "wave": "Wave 0", "modality": "bulk"},
        {"name": "SRR_HIFI_DONE", "order": 2, "wave": "Wave LR-1", "modality": "hifi", "donor_age_years": 65.0, "sample_group": "primary_blood"},
        {"name": "SRR_ONT_QUEUED", "order": 3, "wave": "Wave LR-2", "modality": "ont", "donor_age_years": 70.0, "sample_group": "primary_solid"},
    ]
    out = results_mod.rerank(base_doc, cohort_plan=plan_for_rerank, longread_summaries=lr_sums)
    out_by_n = {s["name"]: s for s in out["samples"]}
    assert out_by_n["SRR_HIFI_DONE"]["stage"] == "done"
    assert out_by_n["SRR_HIFI_DONE"]["longread_summary"]["n_eff_lr"] == 6.6
    assert out_by_n["SRR_ONT_QUEUED"]["stage"] == "queued"
    assert out["ageing"]["kpis"]["n_eff_70_hifi"] > 0.0

    # 3. assemble() ignores queued Wave LR-* placeholders when computing WGS meta["finished"]
    done_payload = {
        "name": "SRR_WGS1", "sequenced": 10000, "donor_pairs": 0, "loci": [],
        "totals": {"crossing": 0, "split": 0, "alone": 0}, "quality": {},
    }
    found_lr_only = results_mod.Findings(
        dataset="lgt_ageing", donor_name="d", donor_length=1000, donor_genes=[], circular=False,
        recipient_name="hg38", chromosomes=[("chr1", 10000)],
        samples=["SRR_WGS1"], results={"SRR_WGS1": done_payload},
        status={"SRR_WGS1": {"stage": "done"}}, failures={}, calling=results_mod.Calling(),
        cohort_plan=[
            {"name": "SRR_WGS1", "order": 1, "wave": "Wave 0", "modality": "bulk"},
            {"name": "SRR_ONT_QUEUED", "order": 2, "wave": "Wave LR-1", "modality": "ont"},
        ],
    )
    doc_lr_only = results_mod.assemble(found_lr_only)
    assert doc_lr_only["meta"]["finished"] is True
    found_sr_queued = results_mod.Findings(
        dataset="lgt_ageing", donor_name="d", donor_length=1000, donor_genes=[], circular=False,
        recipient_name="hg38", chromosomes=[("chr1", 10000)],
        samples=["SRR_WGS1"], results={"SRR_WGS1": done_payload},
        status={"SRR_WGS1": {"stage": "done"}}, failures={}, calling=results_mod.Calling(),
        cohort_plan=[
            {"name": "SRR_WGS1", "order": 1, "wave": "Wave 0", "modality": "bulk"},
            {"name": "SRR_WGS_QUEUED", "order": 2, "wave": "Wave 5", "modality": "bulk"},
            {"name": "SRR_ONT_QUEUED", "order": 3, "wave": "Wave LR-1", "modality": "ont"},
        ],
    )
    doc_sr_queued = results_mod.assemble(found_sr_queued)
    assert doc_sr_queued["meta"]["finished"] is False


def test_l10_2_longread_key_preserved_and_rerank_dedups_longread_loci():
    from wallaby import results as results_mod

    lr_locus = {
        "id": 2, "key": "S_HIFI:lr2", "sample": "S_HIFI", "source": "longread",
        "chr": "chr2", "start": 1000, "stop": 1001, "reads": 2, "fragments": 2,
        "split": 2, "discordant": 0, "score": 10.0, "confidence": "high",
        "donor": [10, 510], "virus": "fe1", "viruses": {"fe1": 2},
        "types": {"split": 2}, "kinds": {"split": 2},
        "breakpoints": [{"recipient": 1000, "donor": 10, "donor_chrom": "fe1", "flank": "L", "orientation": "+", "reads": 2, "split": 2, "clipped": 0, "fragments": 2}],
        "detail": [],
    }
    done_payload = {
        "name": "S_HIFI", "sequenced": 10000, "donor_pairs": 2, "loci": [dict(lr_locus)],
        "totals": {"crossing": 0, "split": 2, "alone": 0}, "quality": {"sequenced": 10000},
    }
    found = results_mod.Findings(
        dataset="lgt_ageing", donor_name="screen_v5", donor_length=5000, donor_genes=[], circular=False,
        recipient_name="hg38", chromosomes=[("chr2", 100000)],
        contigs=[{"name": "fe1", "label": "FE1", "kind": "foreign_euk_te", "length": 5000}],
        samples=["S_HIFI"], results={"S_HIFI": done_payload},
        status={"S_HIFI": {"stage": "done"}}, failures={}, calling=results_mod.Calling(),
    )
    doc = results_mod.assemble(found)
    # 1. assemble() preserves locus["key"] ("S_HIFI:lr2") instead of overwriting to "S_HIFI:2"
    assert [l["key"] for l in doc["loci"]] == ["S_HIFI:lr2"]
    assert doc["transfers"][0]["reads"] == 2 and doc["transfers"][0]["split"] == 2

    # 2. rerank() with same sidecar locus does NOT double-count (key match)
    out1 = results_mod.rerank(doc, extra_loci=[dict(lr_locus)])
    assert len(out1["loci"]) == 1 and out1["transfers"][0]["reads"] == 2 and out1["transfers"][0]["split"] == 2

    # 3. Legacy results.json with overwritten key ("S_HIFI:2") still defensively dedups source=="longread" by (sample, chr, start, stop)
    legacy_doc = {
        **out1,
        "loci": [{**out1["loci"][0], "key": "S_HIFI:2"}],
        "transfers": [{**out1["transfers"][0], "loci": ["S_HIFI:2"]}],
    }
    out2 = results_mod.rerank(legacy_doc, extra_loci=[dict(lr_locus)])
    assert len(out2["loci"]) == 1
    assert out2["transfers"][0]["reads"] == 2 and out2["transfers"][0]["split"] == 2 and out2["transfers"][0]["score"] == 10.0


def test_l2_best_lr_meth_prefers_dual_end_regardless_of_order():
    from wallaby.loci import best_lr_meth, is_lr_single_junction

    m_single = {"meth": {"n_span": 23, "junction_type": "single_junction", "n_duplex": 0}}
    m_dual = {"meth": {"n_span": 19, "n_duplex": 0}}
    m_dup = {"meth": {"n_span": 1, "sv_type": "duplication", "n_duplex": 0}}
    m_tr = {"meth": {"n_span": 19, "sv_type": "translocation", "n_duplex": 0}}
    assert best_lr_meth([m_single, m_dual])["n_span"] == 19
    assert best_lr_meth([m_dual, m_single])["n_span"] == 19
    # Non-collinear sa_complex SVs outrank single_junction clips while staying below dual-end collinear calls
    assert best_lr_meth([m_single, m_dup])["sv_type"] == "duplication"
    assert best_lr_meth([m_dup, m_single])["sv_type"] == "duplication"
    assert best_lr_meth([m_single, m_tr])["sv_type"] == "translocation"
    assert best_lr_meth([m_dual, m_dup])["n_span"] == 19
    assert is_lr_single_junction(m_dup["meth"]) is True
    assert is_lr_single_junction(m_single["meth"]) is True
    assert is_lr_single_junction(m_dual["meth"]) is False


def test_l4_rerank_strips_stale_copied_long_reads_from_sr_locus():
    from wallaby import results as results_mod

    sr_loc = {
        "key": "SR1:1", "sample": "SR1", "chr": "chr5", "start": 100, "stop": 200,
        "fragments": 2, "reads": 2, "split": 2, "discordant": 0, "shared": 0, "pairs": 2,
        "long_reads": [["ONT1.1/1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]],
        "viruses": {"D1": 2}, "breakpoints": [], "score": 1.0, "confidence": "medium", "detail": [],
    }
    lr_loc = {
        "key": "ONT1:lr1", "sample": "ONT1", "source": "longread", "chr": "chr5", "start": 120, "stop": 180,
        "fragments": 1, "reads": 1, "split": 1, "discordant": 0, "shared": 0, "pairs": 1,
        "meth": {"n_span": 1, "local_depth": 39, "platform": "ont"},
        "long_reads": [["ONT1.1/1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]],
        "viruses": {"D1": 1}, "breakpoints": [], "score": 1.0, "confidence": "medium", "detail": [],
    }
    doc = {
        "version": 1,
        "calling": {},
        "donor": {"title": "D", "contigs": [{"name": "D1", "length": 1000, "label": "D1"}]},
        "recipient": {"title": "H"},
        "samples": [{"name": "SR1", "modality": "bulk"}, {"name": "ONT1", "modality": "ont"}],
        "loci": [sr_loc, lr_loc],
        "transfers": [{
            "id": 1, "chr": "chr5", "start": 100, "stop": 200, "samples": ["SR1", "ONT1"],
            "loci": ["SR1:1", "ONT1:lr1"], "meth": dict(lr_loc["meth"]), "breakpoint": None,
            "joins": [], "virus": "D1", "viruses": {"D1": 3},
            "discordant": 0, "split": 3, "reads": 3, "fragments": 3, "shared": 0, "pairs": 3, "score": 2.0,
        }],
    }
    out = results_mod.rerank(doc)
    by_k = {loc["key"]: loc for loc in out["loci"]}
    assert "long_reads" not in by_k["SR1:1"]
    assert len(by_k["ONT1:lr1"]["long_reads"]) == 1


def test_l9_assemble_persists_archive_dir():
    """L9: results.assemble() persists archive_dir in document['run'] so subsequent rerank() keeps VAF annotation."""
    from wallaby.results import Findings, assemble
    found = Findings(
        dataset="t", samples=[], results={}, donor_name="D", donor_length=1000, donor_genes=[],
        recipient_name="H", chromosomes=[("chr1", 10000)], archive_dir="/mnt/d/wallaby_archive",
    )
    out = assemble(found)
    assert out["run"]["archive_dir"] == "/mnt/d/wallaby_archive"


def test_l10_cross_donor_lr_meth_blocked_and_rerank_keeps_donors_separate():
    """L10-A1 (P0) + L10-3 (P1): unrelated LR locus never leaks `meth` or escalates SR transfer; rerank splits donors."""
    from wallaby.loci import Calling, best_lr_meth, merge_samples
    from wallaby.rank import rank_transfers
    from wallaby import results as results_mod

    sr_loc = {
        "key": "SR1:1", "sample": "SR1", "chr": "chr8", "start": 1000, "stop": 1200,
        "reads": 3, "pairs": 3, "fragments": 3, "split": 2, "discordant": 1, "shared": 0, "unique": 3,
        "viruses": {"NC_001806.2": 3}, "donor": [100, 200], "score": 10.0, "confidence": "high",
        "breakpoints": [{
            "recipient": 1100, "flank": "L", "orientation": "+", "donor_chrom": "NC_001806.2", "donor": 100,
            "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [100, 20],
        }],
        "detail": [],
    }
    lr_loc = {
        "key": "LR1:lr1", "sample": "LR1", "source": "longread", "chr": "chr8", "start": 1050, "stop": 1150,
        "reads": 2, "pairs": 2, "fragments": 2, "split": 2, "discordant": 0, "shared": 0, "unique": 2,
        "viruses": {"VIRAL|NC_001407.1": 2}, "donor": [50, 500], "score": 10.0, "confidence": "high",
        "breakpoints": [{
            "recipient": 1100, "flank": "L", "orientation": "+", "donor_chrom": "VIRAL|NC_001407.1", "donor": 50,
            "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [600, 450],
        }],
        "meth": {"n_span": 2, "n_duplex": 0, "min_flank": 600, "min_mapq": 60, "platform": "hifi"},
        "long_reads": [], "detail": [],
    }
    assert best_lr_meth([sr_loc, lr_loc], target_donor="NC_001806.2") is None
    assert best_lr_meth([sr_loc, lr_loc], target_donor="NC_001407.1")["n_span"] == 2
    merged = merge_samples([sr_loc, lr_loc], Calling())
    assert "meth" not in merged[0]

    # Even if a stale transfer dict already carries cross-donor `meth`, rank_transfers must not promote it
    merged[0]["meth"] = dict(lr_loc["meth"])
    rank_transfers(
        merged, [sr_loc, lr_loc], Calling(), 2, "D",
        noise=None, labels={}, contigs=[
            {"name": "NC_001806.2", "length": 150000, "label": "HSV-1", "kind": "virus"},
            {"name": "NC_001407.1", "length": 35000, "label": "AdV", "kind": "virus"},
        ],
    )
    assert merged[0]["ev_grade"] != "P1"

    # rerank(extra_loci=...) must NOT merge an incompatible-donor LR locus onto an existing transfer
    doc = {
        "version": 1,
        "meta": {"calling": {}},
        "donor": {"name": "D", "contigs": [
            {"name": "NC_001806.2", "length": 150000, "label": "HSV-1", "kind": "virus"},
            {"name": "NC_001407.1", "length": 35000, "label": "AdV", "kind": "virus"},
        ]},
        "recipient": {"name": "H"},
        "samples": [{"name": "SR1", "modality": "bulk"}, {"name": "LR1", "modality": "hifi"}],
        "loci": [sr_loc],
        "transfers": merge_samples([sr_loc], Calling()),
    }
    out = results_mod.rerank(doc, extra_loci=[lr_loc])
    assert len(out["transfers"]) == 2
    assert {t["virus"] for t in out["transfers"]} == {"NC_001806.2", "VIRAL|NC_001407.1"}


def test_rerank_without_sidecar_purges_stale_cross_donor_meth():
    from wallaby import results as results_mod
    from wallaby.loci import Calling, merge_samples

    sr_loc = {
        "id": 1, "key": "SR1:1", "sample": "SR1", "chr": "chrM", "start": 100, "stop": 200,
        "reads": 5, "pairs": 5, "fragments": 5, "split": 4, "discordant": 1, "shared": 0, "unique": 5,
        "score": 10.0, "confidence": "high", "donor": [10, 200], "viruses": {"NC_006853.1": 5},
        "types": ["split"], "kinds": {"split": 5},
        "breakpoints": [{"recipient": 150, "donor": 50, "donor_chrom": "NC_006853.1", "flank": "L", "orientation": "+", "reads": 4, "split": 4, "clipped": 4, "fragments": 4, "microhomology": 0, "reach": [60, 60]}],
        "detail": [],
    }
    lr_loc = {
        "id": 2, "key": "LR1:lr2", "sample": "LR1", "source": "longread", "chr": "chrM", "start": 100, "stop": 200,
        "reads": 2, "pairs": 2, "fragments": 2, "split": 2, "discordant": 0, "shared": 0, "unique": 2,
        "score": 10.0, "confidence": "high", "donor": [10, 200], "viruses": {"NC_000845.1": 2},
        "types": ["longread"], "kinds": {"longread": 2},
        "breakpoints": [{"recipient": 150, "donor": 50, "donor_chrom": "NC_000845.1", "flank": "L", "orientation": "+", "reads": 2, "split": 2, "clipped": 0, "fragments": 2, "microhomology": 0, "reach": [600, 600]}],
        "meth": {"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0, "platform": "ont", "min_flank": 600, "min_mapq": 60, "target": "NC_000845.1"},
        "detail": [],
    }
    tr = merge_samples([sr_loc], Calling())[0]
    tr["loci"].append("LR1:lr2")
    tr["samples"] = ["SR1", "LR1"]
    tr["n_samples"] = 2
    tr["meth"] = dict(lr_loc["meth"])  # stale cross-donor meth leaked onto NC_006853.1 transfer
    doc = {
        "version": 3,
        "meta": {"calling": {}},
        "donor": {"name": "D", "contigs": [
            {"name": "NC_006853.1", "length": 16338, "label": "Cow mtDNA", "kind": "sentinel"},
            {"name": "NC_000845.1", "length": 16613, "label": "Pig mtDNA", "kind": "sentinel"},
        ]},
        "recipient": {"name": "hg38"},
        "samples": [{"name": "SR1", "modality": "bulk", "stage": "done"}, {"name": "LR1", "modality": "ont", "stage": "done"}],
        "loci": [sr_loc, lr_loc],
        "transfers": [tr],
    }
    out = results_mod.rerank(doc)  # longread_sidecar=None
    assert "meth" not in out["transfers"][0]


def test_merge_addon_sidecars_skips_active_samples_and_rerank_preserves_totals(tmp_path):
    import importlib.util
    import json
    from wallaby import results as results_mod

    spec = importlib.util.spec_from_file_location("merge_addon_sidecars", Path(__file__).resolve().parents[1] / "tools" / "merge_addon_sidecars.py")
    mas = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mas)

    out_root = tmp_path / "out_root"
    (out_root / "out").mkdir(parents=True)
    (out_root / "out" / "results.json").write_text(json.dumps({
        "samples": [
            {"name": "DONE_LR", "stage": "done", "modality": "hifi"},
            {"name": "ACT_LR", "stage": "reading", "modality": "ont"},
        ]
    }), encoding="utf-8")
    for s in ("DONE_LR", "ACT_LR"):
        sd = out_root / "addons" / s
        sd.mkdir(parents=True)
        (sd / "longread.json").write_text(json.dumps({
            "sample": s,
            "calls": [{"chr": "chr1", "pos": 100, "classification": {"target": "V5|NC_001357.1"}}],
            "by_transfer": {"chr1:100": {"lr_sample": s, "meth": {"n_span": 2}}},
            "standalone_loci": [{"key": f"{s}:lr1", "sample": s, "chr": "chr1", "start": 50, "stop": 150, "source": "longread"}],
            "summary": {"n_eff_lr": 1.0},
        }), encoding="utf-8")
    mas.merge_sidecars(out_root, None)
    merged_lr = json.loads((out_root / "addons" / "merged_longread.json").read_text(encoding="utf-8"))
    assert "DONE_LR" in merged_lr["sample_summaries"]
    assert "ACT_LR" not in merged_lr["sample_summaries"]

    # _attach_lr_hit persists target into meth
    tr = {"samples": ["SR1"], "loci": []}
    results_mod._attach_lr_hit(tr, {"lr_sample": "DONE_LR", "target": "NC_001357.1", "meth": {"n_span": 3}}, {})
    assert tr["meth"]["target"] == "NC_001357.1"
    assert tr["meth"]["lr_sample"] == "DONE_LR"

    # rerank preserves screen.total_donors and skips longread_summary on reading sample
    doc = {
        "meta": {"calling": {"gap": 500, "merge_gap": 1000, "alpha": 0.05}},
        "donor": {"name": "panel", "contigs": [{"name": "A", "label": "A", "kind": "virus"}, {"name": "B", "label": "B", "kind": "virus"}], "total_contigs": 999},
        "recipient": {"name": "hg38", "chromosomes": [["chr1", 10000]]},
        "screen": {"donors": [], "total_donors": 999},
        "samples": [{"name": "ACT_LR", "stage": "reading", "modality": "ont"}],
        "loci": [],
        "transfers": [],
    }
    res = results_mod.rerank(doc, longread_summaries={"ACT_LR": {"n_eff_lr": 9.0}})
    assert res["screen"]["total_donors"] == 999
    assert "longread_summary" not in res["samples"][0]
    assert res["samples"][0]["stage"] == "reading"








