"""The stretches of a read that match a genome, and where two such stretches join.

A read that crosses from one genome into the other matches the first genome
along one part of it and the second genome along the rest. Each match is a
Segment. Positions along the read are counted as the read was sequenced, so
the parts of a read can be compared even when they matched opposite strands.
"""
import re
from itertools import takewhile
from typing import NamedTuple

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_OPERATIONS = "MDN=X"
READ_OPERATIONS = "MIS=XH"


class Segment(NamedTuple):
    chrom: str
    start: int  # first base of the genome matched, counting from 1
    end: int  # last base of the genome matched
    strand: str  # "+" or "-"
    read_start: int  # first base of the read matched, counting from 0 along the read as sequenced
    read_end: int  # one past the last
    mapq: int
    score: int
    primary: bool
    before: int  # bases of the read cut off before the match, seen on the genome's forward strand
    after: int  # and after it

    @property
    def length(self):
        return self.read_end - self.read_start


def segment_of(chrom, position, flag, cigar, mapq, score=0):
    """Segment for one alignment record. `position` counts from 1, as in SAM."""
    operations = [(int(size), operation) for size, operation in CIGAR.findall(cigar)]
    on_genome = sum(size for size, operation in operations if operation in REFERENCE_OPERATIONS)
    in_read = sum(size for size, operation in operations if operation in READ_OPERATIONS)
    before = sum(size for size, _ in takewhile(lambda each: each[1] in "SH", operations))  # a hard clip may sit beside a soft one
    after = sum(size for size, _ in takewhile(lambda each: each[1] in "SH", reversed(operations)))
    reverse = bool(flag & 16)
    # The record shows a reverse match as its reverse complement, so the read runs the other way
    read_start, read_end = (after, in_read - before) if reverse else (before, in_read - after)
    return Segment(chrom, position, position + on_genome - 1, "-" if reverse else "+", read_start, read_end,
                   mapq, score, not flag & 0x900, before, after)


def fold(position, length):
    """Where a position counted past the end of a circular genome of `length` bases really is, from 1 to length."""
    return (position - 1) % length + 1


def unwrap(segment, length, cigar=None):
    """The segment of a circular genome as one or two segments that stay within 1..length.

    The genome was aligned with its first bases repeated at the end, so that a read that runs over
    the end and on to the start matches in one piece. Such a segment is cut at the end here.
    When `cigar` is supplied, the split walks CIGAR ops so indels before `length` do not shift read coordinates.
    """
    if segment.start > length:
        return [segment._replace(start=segment.start - length, end=segment.end - length)]
    if segment.end <= length:
        return [segment]
    if cigar:
        ref_pos, inside = segment.start, 0
        for size_s, op in CIGAR.findall(cigar):
            size = int(size_s)
            if op in "M=X":
                if ref_pos + size - 1 <= length:
                    inside += size
                    ref_pos += size
                else:
                    inside += max(0, length - ref_pos + 1)
                    break
            elif op in "DN":
                ref_pos += size
                if ref_pos > length:
                    break
            elif op == "I" and ref_pos <= length:
                inside += size
    else:
        inside = length - segment.start + 1  # bases of the segment before the end of the genome
    inside = max(0, min(segment.length, inside))
    if segment.strand == "+":  # the read runs along the genome, so it meets the end part first
        cut = segment.read_start + inside
        before_end, after_end = (segment.read_start, cut), (cut, segment.read_end)
    else:  # the read runs against the genome, so it meets the part after the start first
        cut = segment.read_end - inside
        before_end, after_end = (cut, segment.read_end), (segment.read_start, cut)
    first = segment._replace(end=length, after=0, read_start=before_end[0], read_end=before_end[1])
    second = segment._replace(start=1, end=segment.end - length, before=0, read_start=after_end[0], read_end=after_end[1])
    return [first, second]


class Junction(NamedTuple):
    """Where one read passes from the recipient into the donor, or back."""
    mate: int
    chrom: str
    recipient: int  # the recipient base next to the join
    flank: str  # "L" when the recipient lies left of the inserted donor sequence on its forward strand, else "R"
    orientation: str  # "+" when the donor sequence reads forward along the recipient's forward strand
    donor_chrom: str
    donor: int  # the donor base next to the join
    overlap: int  # bases that either side could explain; below zero, bases that neither explains
    mapq: int  # of the recipient match
    donor_segment: Segment
    recipient_segment: Segment


def opposite(strand):
    return "-" if strand == "+" else "+"


def join(mate, donor, recipient, *, max_overlap=30, max_gap=5, min_unique=15):
    """The Junction where a donor match and a recipient match continue each other along a read, or None.

    Each match has to explain at least `min_unique` bases that the other does not. Otherwise one genome
    explains the read and the other only happens to match a stretch of it, as where the genomes share a sequence.
    """
    if donor.read_end <= recipient.read_start + max_overlap and recipient.read_start - donor.read_end <= max_gap \
            and donor.read_start < recipient.read_start:
        donor_first, gap = True, recipient.read_start - donor.read_end
    elif recipient.read_end <= donor.read_start + max_overlap and donor.read_start - recipient.read_end <= max_gap \
            and recipient.read_start < donor.read_start:
        donor_first, gap = False, donor.read_start - recipient.read_end
    else:
        return None
    shared = max(0, -gap)
    if donor.length - shared < min_unique or recipient.length - shared < min_unique:
        return None
    if donor_first:
        # The read runs donor then recipient. The recipient's first base along the read touches the join.
        recipient_base = recipient.start if recipient.strand == "+" else recipient.end
        donor_base = donor.end if donor.strand == "+" else donor.start
    else:
        recipient_base = recipient.end if recipient.strand == "+" else recipient.start
        donor_base = donor.start if donor.strand == "+" else donor.end
    # On the recipient's forward strand the read runs the same way if it matched "+", else the other way,
    # so the recipient lies left of the insert when the read leaves it going forward.
    leaves_recipient_forward = (recipient.strand == "+") != donor_first
    flank = "L" if leaves_recipient_forward else "R"
    orientation = donor.strand if recipient.strand == "+" else opposite(donor.strand)
    return Junction(mate, recipient.chrom, recipient_base, flank, orientation, donor.chrom, donor_base, -gap,
                    recipient.mapq, donor, recipient)


def junctions(mate, donor_segments, recipient_segments, *, min_segment=20, max_overlap=30, max_gap=5, min_unique=15):
    """Every Junction between the matches of one mate, the best matched recipient parts first."""
    found = []
    for donor in donor_segments:
        if donor.length < min_segment:
            continue
        for recipient in recipient_segments:
            if recipient.length < min_segment:
                continue
            junction = join(mate, donor, recipient, max_overlap=max_overlap, max_gap=max_gap, min_unique=min_unique)
            if junction:
                found.append(junction)
    return sorted(found, key=lambda each: (-each.mapq, -each.recipient_segment.score, each.recipient))
