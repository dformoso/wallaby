"""Checks the strand and orientation rules of wallaby.segments against reads built by hand.

Each test builds the integrated sequence (recipient, inserted donor, recipient),
takes a read from either strand across a join, works out by plain geometry
which stretches of the read match which genome, and asks wallaby for the join.
"""
import itertools

import pytest

from wallaby.segments import Segment, fold, join, junctions, segment_of, unwrap

LEFT = 1000  # the last recipient base before the insert
DONOR_START, DONOR_END = 200, 900  # the donor bases that were inserted


def seg(chrom, start, end, strand, read_start, read_end, mapq=60):
    return Segment(chrom, start, end, strand, read_start, read_end, mapq, read_end - read_start, True, 0, 0)


def read_across(junction_side, orientation, read_strand, recipient_bases=40, donor_bases=60):
    """Segments of a read across one join, and the join wallaby should report.

    junction_side "L" is the join between the left recipient flank and the insert,
    "R" the one between the insert and the right flank.
    """
    x, y = recipient_bases, donor_bases
    right_first = LEFT + 1  # first recipient base after the insert
    if junction_side == "L":
        recipient = ("chr", LEFT - x + 1, LEFT)
        # the insert's left end, seen on the recipient's forward strand
        donor = (DONOR_START, DONOR_START + y - 1) if orientation == "+" else (DONOR_END - y + 1, DONOR_END)
        donor_strand_forward_read = "+" if orientation == "+" else "-"
        expected_recipient = LEFT
        expected_donor = DONOR_START if orientation == "+" else DONOR_END
        order_forward = "recipient first"
    else:
        recipient = ("chr", right_first, right_first + x - 1)
        donor = (DONOR_END - y + 1, DONOR_END) if orientation == "+" else (DONOR_START, DONOR_START + y - 1)
        donor_strand_forward_read = "+" if orientation == "+" else "-"
        expected_recipient = right_first
        expected_donor = DONOR_END if orientation == "+" else DONOR_START
        order_forward = "donor first"
    if read_strand == "+":
        flip = lambda strand: strand
        recipient_first = order_forward == "recipient first"
    else:
        flip = lambda strand: "-" if strand == "+" else "+"
        recipient_first = order_forward != "recipient first"
    recipient_strand, donor_strand = flip("+"), flip(donor_strand_forward_read)
    if recipient_first:
        recipient_segment = seg(recipient[0], recipient[1], recipient[2], recipient_strand, 0, x)
        donor_segment = seg("donor", donor[0], donor[1], donor_strand, x, x + y)
    else:
        donor_segment = seg("donor", donor[0], donor[1], donor_strand, 0, y)
        recipient_segment = seg(recipient[0], recipient[1], recipient[2], recipient_strand, y, y + x)
    return donor_segment, recipient_segment, (junction_side, orientation, expected_recipient, expected_donor)


@pytest.mark.parametrize("side,orientation,read_strand", list(itertools.product("LR", "+-", "+-")))
def test_join_matches_the_geometry(side, orientation, read_strand):
    donor, recipient, (flank, expected_orientation, recipient_base, donor_base) = read_across(side, orientation, read_strand)
    found = join(1, donor, recipient)
    assert found is not None
    assert (found.flank, found.orientation, found.recipient, found.donor) == (flank, expected_orientation, recipient_base, donor_base)
    assert found.overlap == 0


def test_microhomology_is_reported_as_overlap_and_extra_bases_as_negative():
    donor = seg("donor", 200, 259, "+", 0, 60)
    recipient = seg("chr", 1001, 1040, "+", 55, 95)  # five bases that both sides explain
    assert join(1, donor, recipient).overlap == 5
    gapped = seg("chr", 1001, 1040, "+", 63, 103)  # three bases that neither explains
    assert join(1, donor, gapped).overlap == -3
    far = seg("chr", 1001, 1040, "+", 70, 110)  # too many
    assert join(1, donor, far) is None
    long_overlap = seg("chr", 1001, 1040, "+", 20, 60)
    assert join(1, donor, long_overlap) is None


def test_a_match_that_only_repeats_the_other_is_not_a_join():
    # the donor explains the whole read; the recipient matches the last 31 bases of it, the donor's own
    donor = seg("donor", 200, 299, "+", 0, 100)
    recipient = seg("chr", 5000, 5030, "+", 70, 101)
    assert join(1, donor, recipient, min_unique=0) is not None
    assert join(1, donor, recipient) is None
    # with the 15 bases of its own that a real join gives each side, it is one
    honest = seg("donor", 200, 262, "+", 0, 63)
    assert join(1, honest, seg("chr", 5000, 5049, "+", 50, 100)).overlap == 13


def test_matches_that_cover_the_same_part_of_the_read_do_not_join():
    donor = seg("donor", 200, 299, "+", 0, 100)
    recipient = seg("chr", 5000, 5099, "+", 0, 100)
    assert join(1, donor, recipient) is None


def test_short_matches_are_ignored():
    donor = seg("donor", 200, 214, "+", 40, 55)
    recipient = seg("chr", 1001, 1040, "+", 0, 40)
    assert junctions(1, [donor], [recipient]) == []
    assert junctions(1, [donor], [recipient], min_segment=10)


def test_a_match_over_the_end_of_a_circular_genome_is_cut_in_two():
    # 100 bases starting 30 before the end of a 7906 base genome, so 70 run on past it
    forward = seg("donor", 7877, 7976, "+", 0, 100)
    first, second = unwrap(forward, 7906)
    assert (first.start, first.end, first.read_start, first.read_end) == (7877, 7906, 0, 30)
    assert (second.start, second.end, second.read_start, second.read_end) == (1, 70, 30, 100)
    # the same stretch matched on the other strand is read the other way: the 70 past the end come first
    reverse = seg("donor", 7877, 7976, "-", 0, 100)
    first, second = unwrap(reverse, 7906)
    assert (first.start, first.end, first.read_start, first.read_end) == (7877, 7906, 70, 100)
    assert (second.start, second.end, second.read_start, second.read_end) == (1, 70, 0, 70)
    inside = seg("donor", 100, 199, "+", 0, 100)
    assert unwrap(inside, 7906) == [inside]
    in_the_copy = seg("donor", 7910, 8009, "+", 0, 100)
    assert unwrap(in_the_copy, 7906)[0].start == 4
    assert fold(7919, 7906) == 13 and fold(7906, 7906) == 7906 and fold(1, 7906) == 1


def test_segment_of_reads_clips_on_both_strands():
    forward = segment_of("chr", 100, 0, "30S70M", 60, 70)
    assert (forward.start, forward.end, forward.strand) == (100, 169, "+")
    assert (forward.read_start, forward.read_end, forward.before, forward.after) == (30, 100, 30, 0)
    reverse = segment_of("chr", 100, 16, "30S70M", 60, 70)
    # reverse complemented in the record, so along the read as sequenced the match is the first 70 bases
    assert (reverse.read_start, reverse.read_end, reverse.strand) == (0, 70, "-")
    assert (reverse.before, reverse.after) == (30, 0)
    split = segment_of("chr", 100, 2048, "20H40M40S", 60, 70)
    assert not split.primary
    assert (split.read_start, split.read_end) == (20, 60)
    deletion = segment_of("chr", 100, 0, "50M2D50M", 60, 70)
    assert deletion.end == 100 + 102 - 1
    assert deletion.read_end - deletion.read_start == 100


def test_a_hard_clip_beside_a_soft_one_counts_with_it():
    both = segment_of("chr", 100, 0, "5H10S50M", 60)
    assert (both.before, both.read_start, both.read_end) == (15, 15, 65)
    after = segment_of("chr", 100, 0, "50M10S5H", 60)
    assert (after.after, after.read_start, after.read_end) == (15, 0, 50)


def test_unwrap_handles_indels_with_cigar_and_clamps_without_cigar():
    # 1 bp deletion before circular origin (7905): 20M1D80M spans 7855..7955 (101 ref, 100 read)
    fwd = seg("donor", 7855, 7955, "+", 0, 100)
    f1, f2 = unwrap(fwd, 7905, cigar="20M1D80M")
    assert (f1.read_start, f1.read_end) == (0, 50)
    assert (f2.read_start, f2.read_end) == (50, 100)
    # 1 bp insertion before origin: 20M1I79M spans 7855..7953 (99 ref, 100 read)
    fi1, fi2 = unwrap(seg("donor", 7855, 7953, "+", 0, 100), 7905, cigar="20M1I79M")
    assert (fi1.read_start, fi1.read_end) == (0, 52)
    assert (fi2.read_start, fi2.read_end) == (52, 100)
    # Extreme 11 bp deletion without cigar clamps instead of emitting negative lengths
    for strand in ("+", "-"):
        a, b = unwrap(seg("donor", 7885, 7915, strand, 0, 20), 7905)
        assert a.length >= 0 and b.length >= 0
        assert a.read_start >= 0 and b.read_start >= 0 and a.read_end <= 20 and b.read_end <= 20
