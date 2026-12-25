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
    inside = rep.overlap("chr1", 1200, 1200, flank=500)
    assert inside == {"name": "Tigger1", "family": "DNA/TcMar-Tigger", "distance": 0, "inside": True}

    near = rep.overlap("1", 1800, 1800, flank=500)
    assert near == {"name": "Tigger1", "family": "DNA/TcMar-Tigger", "distance": 300, "inside": False}

    assert rep.overlap("chr1", 3000, 3100, flank=500) is None
    assert rep.overlap("chr2", 1200, 1200, flank=500) is None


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
    assert in_call["tier"] == 3 and in_call.get("held") == 1
    assert in_call["human_repeat"]["name"] == "Tigger1"
    assert any(f["code"] == "known_human_te_site" for f in in_call["flags"])

    out_call = by_virus_pos[("is630_1", 9000)]
    assert out_call["tier"] == 1 and not out_call.get("held")
    assert out_call.get("outside_known_human_te") is True
    assert not any(f["code"] == "known_human_te_site" for f in out_call["flags"])

    bact_call = by_virus_pos[("is1_1", 15000)]
    assert bact_call["tier"] == 1
    assert bact_call.get("outside_known_human_te") is True

    ctrl_call = by_virus_pos[("ctrl_Ac", 20000)]
    assert ctrl_call.get("is_control") is True
    assert any(f["code"] == "negative_control" for f in ctrl_call["flags"])
    assert ctrl_call["rank"] > bact_call["rank"] and ctrl_call["rank"] > out_call["rank"]
