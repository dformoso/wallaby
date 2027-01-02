"""Checks how read pairs are classified and gathered into loci, on small hand-made alignments."""
import random

import pytest

pytest.importorskip("pysam")

from wallaby.evidence import Rules, kind_of, mate_status, read_evidence  # noqa: E402
from wallaby.loci import Calling, find_loci, merge_samples  # noqa: E402
from wallaby.segments import Segment  # noqa: E402

RNG = random.Random(5)
DONOR = ("donor", 7906)
RECIPIENT = ("chr1", 1_000_000)


def dna(length):
    return "".join(RNG.choice("ACGT") for _ in range(length))


def write_sam(path, reference, records):
    """SAM file with one reference. A record is (name, flag, position, mapq, cigar)."""
    lines = ["@HD\tVN:1.6\tSO:unsorted", f"@SQ\tSN:{reference[0]}\tLN:{reference[1]}"]
    for name, flag, position, mapq, cigar, sequence in records:
        mapped = not flag & 4
        lines.append("\t".join([name, str(flag), reference[0] if position else "*", str(position), str(mapq), cigar if mapped else "*",
                                "*", "0", "0", sequence, "I" * len(sequence), "AS:i:90" if mapped else "XX:i:0"]))
    path.write_text("\n".join(lines) + "\n")
    return path


def pair_files(tmp_path, pairs):
    """Donor and recipient SAM files from pairs given as (name, donor records, recipient records)."""
    donor, recipient = [], []
    for name, on_donor, on_recipient in pairs:
        sequences = (dna(100), dna(100))
        donor += [(name, flag, position, mapq, cigar, sequences[number]) for number, (flag, position, mapq, cigar) in enumerate(on_donor)]
        recipient += [(name, flag, position, mapq, cigar, sequences[number]) for number, (flag, position, mapq, cigar) in enumerate(on_recipient)]
    return write_sam(tmp_path / "donor.sam", DONOR, donor), write_sam(tmp_path / "recipient.sam", RECIPIENT, recipient)


UNMAPPED_MATE = (133, 0, 0, "*")  # mate 2 unmapped, its mate 1 forward
DISCORDANT = ("discordant", [(73, 1000, 60, "100M"), UNMAPPED_MATE], [(69, 0, 0, "*"), (137, 5000, 60, "100M")])
SPLIT = ("split", [(73, 3000, 60, "60M40S"), UNMAPPED_MATE], [(99, 9000, 60, "60S40M"), (147, 9150, 60, "100M")])
REVERSE_DISCORDANT = ("reverse", [(89, 200, 60, "100M"), (165, 0, 0, "*")], [(69, 0, 0, "*"), (137, 7000, 60, "100M")])
PURE_DONOR = ("donor_only", [(99, 500, 60, "100M"), (147, 600, 60, "100M")], [(77, 0, 0, "*"), (141, 0, 0, "*")])
HOMOLOGY = ("homology", [(99, 500, 60, "100M"), (147, 600, 60, "100M")], [(99, 40, 60, "100M"), (147, 140, 60, "100M")])


def test_kinds_follow_the_old_buckets():
    assert kind_of("MM", "MU") == kind_of("MM", "UM") == "2Md_1Mr"
    assert kind_of("MU", "MM") == kind_of("UM", "MM") == "1Md_2Mr"
    assert kind_of("MU", "UM") == kind_of("UM", "MU") == "1Md_1Mr"
    assert kind_of("MU", "MU") == kind_of("MM", "MM") == kind_of("MM", "UU") == kind_of("UU", "MM") == ""


def segment(strand="+"):
    return Segment("chr1", 1, 100, strand, 0, 100, 60, 100, True, 0, 0)


def test_status_of_a_pair_and_the_old_strand_rule():
    assert mate_status((segment(),), ()) == "MU"
    assert mate_status((), (segment(),)) == "UM"
    assert mate_status((segment("-"),), ()) == "MU"
    assert mate_status((segment("-"),), (), legacy_flags=True) == "UU"
    assert mate_status((segment("-"),), (segment(),), legacy_flags=True) == "MM"


def test_pairs_are_classified(tmp_path):
    donor, recipient = pair_files(tmp_path, [DISCORDANT, SPLIT, PURE_DONOR, HOMOLOGY])
    found, totals = read_evidence("s", donor, recipient)
    assert totals["pairs"] == 4
    assert [(each.name, each.kind, len(each.junctions)) for each in found] == [("discordant", "1Md_1Mr", 0), ("split", "1Md_2Mr", 1)]
    assert all(each.passes for each in found)


def test_split_read_junction_is_found_with_its_orientation(tmp_path):
    donor, recipient = pair_files(tmp_path, [SPLIT])
    (evidence,), _ = read_evidence("s", donor, recipient)
    junction, = evidence.junctions
    # the read goes donor then recipient, both forward: the donor sits left of the recipient base
    assert (junction.recipient, junction.flank, junction.orientation) == (9000, "R", "+")
    assert junction.donor == 3059 and junction.overlap == 0


def test_the_old_pipeline_loses_reverse_strand_pairs(tmp_path):
    donor, recipient = pair_files(tmp_path, [REVERSE_DISCORDANT])
    found, _ = read_evidence("s", donor, recipient)
    assert [each.kind for each in found] == ["1Md_1Mr"]
    found, _ = read_evidence("s", donor, recipient, Rules(legacy_flags=True))
    assert found == []


def test_files_out_of_step_are_an_error(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    donor, _ = pair_files(tmp_path / "a", [DISCORDANT, SPLIT])
    _, recipient = pair_files(tmp_path / "b", [SPLIT, DISCORDANT])
    with pytest.raises(ValueError, match="out of step"):
        read_evidence("s", donor, recipient)


def pile(count, junction_every=3):
    """Pairs that stack up at chr1:5000: a few split reads at one junction and discordant pairs around it."""
    pairs = []
    for number in range(count):
        offset = RNG.randrange(0, 150)
        if number % junction_every == 0:  # donor then recipient, recipient starting at 5000
            pairs.append((f"split{number}", [(73, 3000 + number % 4, 60, "60M40S"), UNMAPPED_MATE],
                          [(99, 5000, 60, "60S40M"), (147, 5100 + offset, 60, "100M")]))
        else:
            pairs.append((f"disc{number}", [(73, 1000 + offset, 60, "100M"), UNMAPPED_MATE],
                          [(69, 0, 0, "*"), (137, 4950 + offset, 60, "100M")]))
    return pairs


def test_a_pile_of_reads_becomes_one_locus_with_its_breakpoint(tmp_path):
    donor, recipient = pair_files(tmp_path, pile(30))
    found, totals = read_evidence("s", donor, recipient)
    (locus,) = find_loci(found)
    assert locus["chr"] == "chr1" and 4900 < locus["start"] <= 5000 and locus["stop"] > 5000
    assert locus["pairs"] == 30 and locus["reads"] >= 30
    assert set(locus["types"]) == {"1Md_1Mr", "1Md_2Mr", "split"}
    point = locus["breakpoints"][0]
    assert (point["recipient"], point["flank"], point["orientation"]) == (5000, "R", "+")
    assert point["reads"] == 10
    assert locus["confidence"] in {"high", "medium"}
    assert locus["detail"][0][4] & 1, "pairs with a junction are listed first"


def test_a_few_reads_are_not_a_locus(tmp_path):
    donor, recipient = pair_files(tmp_path, pile(3))
    found, _ = read_evidence("s", donor, recipient)
    assert find_loci(found, Calling(min_reads=5)) == []  # the old pipeline's cut
    assert len(find_loci(found, Calling(min_reads=1, gap=0, min_fragments=1))) == 2  # without the gap, the reads fall in separate places
    assert len(find_loci(found, Calling(min_reads=1, gap=500))) == 1


def test_loci_of_different_samples_merge_into_one_transfer(tmp_path):
    donor, recipient = pair_files(tmp_path, pile(30))
    found, _ = read_evidence("s", donor, recipient)
    loci = []
    for sample in ("one", "two"):
        for locus in find_loci(found):
            loci.append({**locus, "sample": sample, "key": f"{sample}:{locus['id']}"})
    (transfer,) = merge_samples(loci)
    assert transfer["samples"] == ["one", "two"] and transfer["breakpoint"]["recipient"] == 5000
    assert transfer["reads"] == 2 * loci[0]["reads"]


def test_a_split_read_is_not_also_counted_as_a_pair_across(tmp_path):
    # mate 1 matches the donor for 25 bases (too few to count as mapped there) and the recipient for 75; mate 2 is on the donor
    split = [(f"s{number}", [(99, 3000, 60, "25M75S"), (147, 3200 + number, 60, "100M")],
              [(73, 9000 + number, 60, "25S75M"), (133, 0, 0, "*")]) for number in range(4)]
    donor, recipient = pair_files(tmp_path, split)
    found, _ = read_evidence("s", donor, recipient)
    assert all(each.kind == "1Md_1Mr" and each.junctions for each in found)
    (locus,) = find_loci(found, Calling(min_reads=3))
    assert (locus["split"], locus["discordant"]) == (4, 0)
    assert locus["score"] == 8.0


def test_copies_of_one_molecule_are_not_a_locus(tmp_path):
    same = [(f"copy{number}", [(73, 1000, 60, "100M"), UNMAPPED_MATE], [(69, 0, 0, "*"), (137, 5000, 60, "100M")])
            for number in range(3)]
    donor, recipient = pair_files(tmp_path, same)
    found, _ = read_evidence("s", donor, recipient)
    assert find_loci(found) == []  # three reads, one molecule
    assert len(find_loci(found, Calling(min_fragments=1))) == 1


def point(position, fragments, donor=None, orientation=None, flank="L"):
    return {"recipient": position, "flank": flank, "orientation": orientation, "donor_chrom": donor and "d", "donor": donor,
            "reads": fragments, "microhomology": None, "split": fragments if donor else 0,
            "clipped": 0 if donor else fragments, "fragments": fragments}


def locus_with(sample, points, key=None):
    return {"chr": "chr1", "start": 900, "stop": 1300, "sample": sample, "key": key or sample, "reads": 9, "split": 1,
            "discordant": 1, "score": 3.0, "confidence": "low", "donor": [1, 100], "breakpoints": points}


def test_breakpoints_a_base_apart_in_two_samples_are_added_together():
    loci = [locus_with("a", [point(1004, 4, donor=50, orientation="+")]), locus_with("b", [point(1005, 4, donor=50, orientation="+")]),
            locus_with("c", [point(1200, 6)])]
    (transfer,) = merge_samples(loci)
    assert transfer["breakpoint"]["recipient"] == 1004 and transfer["breakpoint"]["fragments"] == 8


def test_a_resolved_join_is_shown_instead_of_a_cut_beside_it():
    # the real example: a cut at ...494 in 134 fragments, and beside it a join with both bases in 64
    loci = [locus_with("a", [point(150578494, 134), point(150578493, 64, donor=7269, orientation="-")])]
    (transfer,) = merge_samples(loci)
    assert (transfer["breakpoint"]["recipient"], transfer["breakpoint"]["donor"]) == (150578493, 7269)
    assert [each["recipient"] for each in transfer["joins"]] == [150578494, 150578493]
    far = [locus_with("a", [point(150578494, 134), point(150578300, 64, donor=7269, orientation="-")])]
    (transfer,) = merge_samples(far)
    assert transfer["breakpoint"]["recipient"] == 150578494  # too far apart to be the same join


def test_l5_4_best_join_prefers_nearby_proven_split_over_unproven_resolved_join():
    # Case 1 (#2651 style): joins[0] is resolved (donor != None) with higher frags yet reach=[133,27] (<35 -> unproven),
    # while joins[1] 18 bp away has split=20 and reach=[126,45] (proven) -> best_join must pick joins[1].
    j_unproven = {**point(48907823, 30, donor=100, orientation="+"), "split": 27, "reach": [133, 27], "microhomology": 0}
    j_proven = {**point(48907841, 20, donor=120, orientation="-"), "split": 20, "reach": [126, 45], "microhomology": 2}
    (tr1,) = merge_samples([locus_with("a", [j_unproven, j_proven])])
    assert tr1["breakpoint"]["recipient"] == 48907841 and tr1["breakpoint"]["reach"] == [126, 45]

    # Case 2 (#2605 style): joins[0] has split=1, reach=[30,60] (unproven) while joins[1] 39 bp away has split=2, reach=[42,55].
    j_low = {**point(99966181, 2, donor=50, orientation="+"), "split": 1, "reach": [30, 60], "microhomology": 0}
    j_ok = {**point(99966220, 2, donor=90, orientation="+"), "split": 2, "reach": [42, 55], "microhomology": 0}
    (tr2,) = merge_samples([locus_with("a", [j_low, j_ok])])
    assert tr2["breakpoint"]["recipient"] == 99966220 and tr2["breakpoint"]["split"] == 2


def test_fragments_that_landed_alone_are_counted_as_the_noise_of_a_sample(tmp_path):
    from wallaby.loci import alone_fragments, clusters
    lone = [(f"lone{number}", [(73, 1000 + number, 60, "100M"), UNMAPPED_MATE], [(69, 0, 0, "*"), (137, 50_000 * (number + 1), 60, "100M")])
            for number in range(4)]
    together = [(f"together{number}", [(73, 2000 + number, 60, "100M"), UNMAPPED_MATE],
                 [(69, 0, 0, "*"), (137, 400_000 + 40 * number, 60, "100M")]) for number in range(3)]
    donor, recipient = pair_files(tmp_path, lone + together)
    found, _ = read_evidence("s", donor, recipient)
    assert alone_fragments(found) == 4
    assert sorted(len({found[index].fragment for index in indexes}) for *_, indexes in clusters(found, Calling())) == [1, 1, 1, 1, 3]


def test_round7_dup_dc_only_deducts_unique_discordant_pairs():
    from wallaby.loci import dedup_sample_counts
    # Shared discordant pair "shared_u0" has flags=0 (not UNIQUE); counted_pairs_exact must NOT subtract it
    l1 = {
        "chr": "chr1", "start": 900, "stop": 1000, "sample": "S1", "key": "S1:1",
        "reads": 3, "fragments": 3, "split": 0, "discordant": 3, "score": 3.0, "confidence": "low",
        "donor": [1, 50], "counted_pairs_exact": 2, "breakpoints": [],
        "detail": [[0, "shared_u0", [], [], 0], [0, "u1", [], [], 2], [0, "u2", [], [], 2]],
    }
    l2 = {
        "chr": "chr1", "start": 1050, "stop": 1150, "sample": "S1", "key": "S1:2",
        "reads": 3, "fragments": 3, "split": 0, "discordant": 3, "score": 3.0, "confidence": "low",
        "donor": [1, 50], "counted_pairs_exact": 2, "breakpoints": [],
        "detail": [[0, "shared_u0", [], [], 0], [0, "u3", [], [], 2], [0, "u4", [], [], 2]],
    }
    counts = dedup_sample_counts([l1, l2])
    assert counts["dup_d"] == 0 and counts["dup_dc"] == 0
    (tr,) = merge_samples([l1, l2])
    assert tr["discordant"] == 6 and tr["counted_pairs_exact"] == 4


def test_round9_dedup_sample_counts_requires_unique_and_nonzero_kind():
    from wallaby.loci import dedup_sample_counts
    # Non-unique shared discordant (flags=0) and non-unique shared junction (flags=1) must not subtract from unique totals
    la = {
        "chr": "chr1", "start": 100, "stop": 200, "sample": "S1", "key": "S1:a",
        "reads": 3, "fragments": 3, "split": 1, "discordant": 1, "score": 3.0, "confidence": "low",
        "donor": [1, 50], "breakpoints": [],
        "detail": [[0, "nu_d", [], [], 0], [1, "nu_s", [], [], 1], [1, "u_s1", [], [], 3], [0, "u_d1", [], [], 2]],
    }
    lb = {
        "chr": "chr1", "start": 250, "stop": 350, "sample": "S1", "key": "S1:b",
        "reads": 3, "fragments": 3, "split": 1, "discordant": 1, "score": 3.0, "confidence": "low",
        "donor": [1, 50], "breakpoints": [],
        "detail": [[0, "nu_d", [], [], 0], [1, "nu_s", [], [], 1], [1, "u_s2", [], [], 3], [0, "u_d2", [], [], 2]],
    }
    c = dedup_sample_counts([la, lb])
    assert c["split"] == 2 and c["discordant"] == 2 and c["dup_d"] == 0 and c["dup_dc"] == 0
    # Cross-locus UNIQUE|JUNCTION sitting in a locus with split==0 must not deduct from the locus with split==1
    lc = {"chr": "chr1", "start": 100, "stop": 200, "sample": "S1", "key": "S1:c", "reads": 1, "fragments": 1, "split": 0, "discordant": 1, "detail": [[1, "x", [], [], 3]]}
    ld = {"chr": "chr1", "start": 250, "stop": 350, "sample": "S1", "key": "S1:d", "reads": 1, "fragments": 1, "split": 1, "discordant": 0, "detail": [[1, "x", [], [], 3]]}
    assert dedup_sample_counts([lc, ld])["split"] == 1
    # L6-2: LR full lr_read_ids dedup beyond [:10] preview, bounded by LR sums, and SR saved_dedup still applies
    ids23 = [f"r{i}" for i in range(23)]
    lr1 = {"key": "M:lr1", "sample": "M", "source": "longread", "reads": 23, "fragments": 23, "split": 23, "discordant": 0, "unique": 23,
           "long_reads": [[rid] for rid in ids23[:10]], "lr_read_ids": ids23}
    lr2 = {"key": "M:lr2", "sample": "M", "source": "longread", "reads": 19, "fragments": 19, "split": 19, "discordant": 0, "unique": 19,
           "long_reads": [[rid] for rid in ids23[:10]], "lr_read_ids": ids23[:19]}
    c_lr = dedup_sample_counts([lr1, lr2])
    assert c_lr["reads"] == 23 and c_lr["fragments"] == 23 and c_lr["split"] == 23 and c_lr["unique"] == 23
    sr1 = {"key": "M:sr1", "sample": "M", "reads": 10, "fragments": 8, "split": 2, "discordant": 6, "unique": 8}
    sr2 = {"key": "M:sr2", "sample": "M", "reads": 7, "fragments": 5, "split": 1, "discordant": 4, "unique": 5}
    lr_a = {"key": "M:lra", "sample": "M", "source": "longread", "reads": 2, "fragments": 2, "split": 2, "discordant": 0, "unique": 2, "lr_read_ids": ["lrx", "lry"]}
    lr_b = {"key": "M:lrb", "sample": "M", "source": "longread", "reads": 2, "fragments": 2, "split": 2, "discordant": 0, "unique": 2, "lr_read_ids": ["lrx", "lry"]}
    c_mix = dedup_sample_counts([sr1, sr2, lr_a, lr_b], saved_dedup={"M": {"loci": ["M:sr1", "M:sr2"], "dup": [1, 0, 1, 1, 1]}})
    assert c_mix["reads"] == 18 and c_mix["fragments"] == 14 and c_mix["discordant"] == 9 and c_mix["split"] == 5


def test_l7_3_summarise_persists_max_dmatch_by_chrom_on_multi_contig_locus():
    from types import SimpleNamespace
    from wallaby.loci import summarize

    def seg(chrom, start, end, strand="+"):
        return SimpleNamespace(chrom=chrom, start=start, end=end, length=end - start + 1, before=0, after=0, strand=strand, primary=True, mapq=60)

    pairs = [
        SimpleNamespace(
            name="r1", fragment="f1", kind="1Md_1Mr", junctions=[], unique=True,
            baseq_mean=35.0, mismatch_rate=0.0,
            recipient=((seg("chr1", 1000, 1149),), ()),
            donor=((), (seg("DF007625749", 10, 40),)),
        ),
        SimpleNamespace(
            name="r2", fragment="f2", kind="1Md_1Mr", junctions=[], unique=True,
            baseq_mean=35.0, mismatch_rate=0.0,
            recipient=((seg("chr1", 1010, 1159),), ()),
            donor=((), (seg("NC_009333.1", 100, 250),)),
        ),
        SimpleNamespace(
            name="r3", fragment="f3", kind="1Md_1Mr", junctions=[], unique=True,
            baseq_mean=35.0, mismatch_rate=0.0,
            recipient=((seg("chr1", 1020, 1169),), ()),
            donor=((), (seg("NC_009333.1", 110, 255),)),
        ),
    ]
    loc = summarize("chr1", 1000, 1169, [0, 1, 2], pairs, Calling())
    assert loc["max_dmatch"] == 151
    assert loc["max_dmatch_by_chrom"] == {"DF007625749": 31, "NC_009333.1": 151}

