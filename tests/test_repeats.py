"""Tests for RepeatMasker human-TE annotation, shared_te non-reference filtering, and negative controls."""
from wallaby.loci import Calling
from wallaby.rank import rank_transfers
from wallaby.repeats import Repeats


def _make_transfer(tid, virus, pos, start=None, stop=None, sample="S1"):
    start = pos - 100 if start is None else start
    stop = pos + 100 if stop is None else stop
    key = f"{sample}:{tid}"
    join = {
        "recipient": pos, "donor": 100, "flank": "L", "orientation": "+",
        "donor_chrom": virus, "fragments": 6, "split": 6, "clipped": 0,
        "reads": 6, "microhomology": 0, "reach": [80, 80],
    }
    locus = {
        "key": key, "id": tid, "sample": sample, "chr": "chr1", "start": start, "stop": stop,
        "reads": 8, "fragments": 8, "unique": 8, "split": 6, "discordant": 2, "score": 10.0,
        "confidence": "high", "breakpoints": [join], "viruses": {virus: 8},
    }
    transfer = {
        "id": tid, "chr": "chr1", "start": start, "stop": stop, "samples": [sample],
        "loci": [key], "reads": 8, "split": 6, "discordant": 2, "score": 10.0,
        "donor": [1, 500], "virus": virus, "breakpoint": join, "joins": [join],
    }
    return transfer, locus


def test_repeats_overlap_inside_flank_outside_and_chr_spelling():
    rep = Repeats({"chr1": [(1000, 1500, "DNA/TcMar-Tigger:Tigger1"), (5000, 5600, "LINE/L1:L1HS")]})
    assert rep.te_bed_only is True and rep.has_non_te_repeats is False
    inside = rep.overlap("chr1", 1200, 1200, flank=500)
    assert inside == {"name": "Tigger1", "family": "DNA/TcMar-Tigger", "repeat_class": "TE", "distance": 0, "inside": True}

    near = rep.overlap("1", 1800, 1800, flank=500)
    assert near == {"name": "Tigger1", "family": "DNA/TcMar-Tigger", "repeat_class": "TE", "distance": 300, "inside": False}

    assert rep.overlap("chr1", 3000, 3100, flank=500) is None
    assert rep.overlap("chr2", 1200, 1200, flank=500) is None


def test_audit6_repeats_non_te_classes_and_te_bed_only_flag():
    full_rep = Repeats({"chr1": [
        (100, 200, "Simple_repeat:(CA)n"),
        (1000, 1200, "Satellite/centr:ALR/Alpha"),
        (2000, 2200, "Satellite:SATR1"),
        (3000, 3200, "Low_complexity:A-rich"),
        (4000, 4200, "rRNA:LSU-rRNA_Hsa"),
        (5000, 5200, "LINE/L1:L1HS"),
    ]})
    assert full_rep.has_non_te_repeats is True and full_rep.te_bed_only is False
    assert full_rep.overlap("chr1", 150, 150)["repeat_class"] == "simple_repeat"
    assert full_rep.overlap("chr1", 1100, 1100)["repeat_class"] == "centromeric"
    assert full_rep.overlap("chr1", 2100, 2100)["repeat_class"] == "satellite"
    assert full_rep.overlap("chr1", 3100, 3100)["repeat_class"] == "low_complexity"
    assert full_rep.overlap("chr1", 4100, 4100)["repeat_class"] == "rRNA"
    assert full_rep.overlap("chr1", 5100, 5100)["repeat_class"] == "TE"

    contigs = [{"name": "is1_1", "label": "IS1", "kind": "bacterial_te", "length": 768}]
    t1, l1 = _make_transfer(1, "is1_1", 15000)
    r_full = rank_transfers([t1], [l1], Calling(), total=1, donor="panel", contigs=contigs, repeats=full_rep)[0]
    assert r_full.get("outside_known_human_te") is True and "te_bed_only" not in r_full

    te_only = Repeats({"chr1": [(5000, 5200, "LINE/L1:L1HS")]})
    t2, l2 = _make_transfer(2, "is1_1", 15000)
    r_te = rank_transfers([t2], [l2], Calling(), total=1, donor="panel", contigs=contigs, repeats=te_only)[0]
    assert r_te.get("outside_known_human_te") is True and r_te.get("te_bed_only") is True


def test_rank_demotes_shared_te_inside_human_repeat_and_keeps_outside():
    rep = Repeats({"chr1": [(1000, 1500, "DNA/TcMar-Tigger:Tigger1")]})
    contigs = [
        {"name": "is630_1", "label": "IS630", "kind": "shared_te", "length": 1159},
        {"name": "is1_1", "label": "IS1", "kind": "bacterial_te", "length": 768},
        {"name": "ctrl_Ac", "label": "Ac", "kind": "control", "length": 4565},
    ]
    t_in, l_in = _make_transfer(1, "is630_1", 1200)
    t_out, l_out = _make_transfer(2, "is630_1", 9000)
    t_bact, l_bact = _make_transfer(3, "is1_1", 15000)
    t_ctrl, l_ctrl = _make_transfer(4, "ctrl_Ac", 20000)

    ranked = rank_transfers(
        [t_in, t_out, t_bact, t_ctrl],
        [l_in, l_out, l_bact, l_ctrl],
        Calling(),
        total=1,
        donor="panel",
        contigs=contigs,
        repeats=rep,
    )
    by_virus_pos = {(t["virus"], t["breakpoint"]["recipient"]): t for t in ranked}

    in_call = by_virus_pos[("is630_1", 1200)]
    assert in_call["tier"] == 5 and in_call.get("held") == 2
    assert in_call["human_repeat"]["name"] == "Tigger1"
    assert any(f["code"] == "known_human_te_site" for f in in_call["flags"])

    out_call = by_virus_pos[("is630_1", 9000)]
    assert out_call["tier"] == 2 and not out_call.get("held")
    assert out_call.get("outside_known_human_te") is True and out_call.get("te_bed_only") is True
    assert not any(f["code"] == "known_human_te_site" for f in out_call["flags"])

    bact_call = by_virus_pos[("is1_1", 15000)]
    assert bact_call["tier"] == 2
    assert bact_call.get("outside_known_human_te") is True and bact_call.get("te_bed_only") is True

    ctrl_call = by_virus_pos[("ctrl_Ac", 20000)]
    assert ctrl_call.get("is_control") is True
    assert any(f["code"] == "negative_control" for f in ctrl_call["flags"])
    assert ctrl_call["rank"] > bact_call["rank"] and ctrl_call["rank"] > out_call["rank"]


def test_saved_repeats_preserves_te_bed_only():
    from wallaby.results import _SavedRepeats

    te_only = Repeats({"chr1": [(1000, 1500, "LINE/L1:L1HS")]})
    contigs = [{"name": "is1_1", "label": "IS1", "kind": "bacterial_te", "length": 768}]
    t1, l1 = _make_transfer(1, "is1_1", 15000)
    first = rank_transfers([t1], [l1], Calling(), total=1, donor="panel", contigs=contigs, repeats=te_only)
    assert first[0].get("outside_known_human_te") is True and first[0].get("te_bed_only") is True

    saved = _SavedRepeats(first)
    assert saved.te_bed_only is True
    second = rank_transfers([t1], [l1], Calling(), total=1, donor="panel", contigs=contigs, repeats=saved)
    assert second[0].get("outside_known_human_te") is True and second[0].get("te_bed_only") is True
