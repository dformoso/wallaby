"""Which read pairs cross between the donor and the recipient, and how.

A pair crosses when its two mates, taken together, match both genomes. The old
pipeline sorted them into three kinds by how many mates matched each genome:

    1Md_1Mr  one mate on each genome, the other mate on neither
    1Md_2Mr  one mate on the donor, both mates on the recipient
    2Md_1Mr  both mates on the donor, one mate on the recipient

A mate that matches both genomes in two parts, one after the other, is a split
read, and the point where its two parts meet is a junction.
"""
from dataclasses import dataclass, field

from .filters import ReadFilter, passes
from .segments import fold, junctions, segment_of, unwrap

KINDS = ["1Md_1Mr", "1Md_2Mr", "2Md_1Mr"]


@dataclass(frozen=True)
class Rules:
    min_segment: int = 20  # shortest match that can be one side of a junction
    max_overlap: int = 30  # bases that both sides of a junction may match
    max_gap: int = 5  # bases that neither side matches
    min_unique: int = 15  # bases each side must match that the other does not
    min_mapped: int = 30  # bases a mate must match for the pair to count as having a mate on that genome
    unique_mapq: int = 20  # recipient matches at least this sure count as unique
    legacy_flags: bool = False  # reproduce the old pipeline: a lone mate only counts if it matched the forward strand
    limits: ReadFilter = field(default_factory=ReadFilter)
    circular: tuple = ()  # (name, length) of each circular donor sequence, aligned with its start repeated at its end


@dataclass(slots=True)
class Evidence:
    sample: str
    name: str
    kind: str  # one of KINDS, or "" for a split read whose pair is not one of them
    junctions: list
    donor: tuple  # the segments of mate 1 and of mate 2 on the donor
    recipient: tuple  # and on the recipient
    unique: bool  # some recipient match is sure enough
    passes: bool  # some mate meets the read filters
    fragment: tuple  # equal for pairs that start at the same places, which are copies of one molecule
    mismatch_rate: float = 0.0  # approximate mismatches per aligned base across primary recipient alignments
    baseq_mean: float | None = 0.0  # mean PHRED base quality across primary mates (None when q_mode='drop', 0 when missing)
    overhang_mismatch_rate: float | None = None  # approximate mismatches per aligned base across primary donor alignments


def mate_status(first, second, legacy_flags=False, min_mapped=0):
    """"MM", "MU", "UM" or "UU": which mates of a pair have a primary match of at least `min_mapped` bases."""
    one = next((each for each in first if each.primary and each.length >= min_mapped), None)
    two = next((each for each in second if each.primary and each.length >= min_mapped), None)
    if one and two:
        return "MM"
    if legacy_flags and (one or two) and (one or two).strand == "-":
        return "UU"  # the old pipeline asked for the exact flags of a forward match, so it dropped these
    return "MU" if one else "UM" if two else "UU"


def kind_of(donor_status, recipient_status):
    """The crossing kind of a pair, from how its mates matched each genome, or "" if it is none."""
    single = ("MU", "UM")
    if donor_status == "MM" and recipient_status in single:
        return "2Md_1Mr"
    if donor_status in single and recipient_status == "MM":
        return "1Md_2Mr"
    if (donor_status, recipient_status) in (("MU", "UM"), ("UM", "MU")):
        return "1Md_1Mr"
    return ""


def start_of(segment):
    """Where the molecule began on this strand: the end of the read that the sequencer started from."""
    return (segment.chrom, segment.strand, segment.start if segment.strand == "+" else segment.end)


def classify(sample, name, donor, recipient, passed, rules=Rules(), kind=None, mismatch_rate=0.0, baseq_mean=0.0, overhang_mismatch_rate=None, donor_cigars=None):
    """Evidence for one pair, or None when it neither crosses nor contains a junction.

    `donor` and `recipient` each hold the segments of mate 1 and mate 2. `kind` fixes the pair's kind
    when something else has already decided it, as the old pipeline did for its results.
    """
    if kind is None:
        kind = kind_of(mate_status(*donor, rules.legacy_flags, rules.min_mapped),
                       mate_status(*recipient, rules.legacy_flags, rules.min_mapped))
    found = []
    for number in (0, 1):
        found += junctions(number + 1, donor[number], recipient[number], min_segment=rules.min_segment,
                           max_overlap=rules.max_overlap, max_gap=rules.max_gap, min_unique=rules.min_unique)
    if not kind and not found:
        return None
    if rules.circular:  # junctions needed the unbroken match, but everything kept is cut at the end of the genome
        lengths = dict(rules.circular)
        found = [each._replace(donor=fold(each.donor, lengths[each.donor_chrom])) if each.donor_chrom in lengths else each
                 for each in found]
        donor = tuple(tuple(part for i, each in enumerate(mate) for part in (unwrap(each, lengths[each.chrom], donor_cigars.get((mi, i)) if donor_cigars else None) if each.chrom in lengths else [each]))
                      for mi, mate in enumerate(donor))
    primary = [each for each in (*donor[0], *donor[1], *recipient[0], *recipient[1]) if each.primary]
    return Evidence(
        sample, name, kind, found, donor, recipient,
        any(each.mapq >= rules.unique_mapq for each in (*recipient[0], *recipient[1]) if each.primary),
        passed, tuple(sorted(start_of(each) for each in primary)),
        mismatch_rate, baseq_mean, overhang_mismatch_rate,
    )


def read_groups(path):
    """Yields (name, records) for each run of records with the same name in a BAM file."""
    import pysam
    with pysam.AlignmentFile(str(path), "r", check_sq=False) as bam:
        name, group = None, []
        for record in bam.fetch(until_eof=True):
            if record.query_name != name:
                if group:
                    yield name, group
                name, group = record.query_name, []
            group.append(record)
        if group:
            yield name, group


def mates_of(group):
    """The segments of each mate in a group of records, and the primary record of each mate."""
    segments, primaries = ([], []), [None, None]
    for record in group:
        number = 1 if record.is_read2 else 0
        if record.is_unmapped:
            if not record.is_secondary and not record.is_supplementary:
                primaries[number] = record
            continue
        score = record.get_tag("AS") if record.has_tag("AS") else 0
        segments[number].append(segment_of(record.reference_name, record.reference_start + 1, record.flag,
                                           record.cigarstring, record.mapping_quality, score))
        if not record.is_secondary and not record.is_supplementary:
            primaries[number] = record
    return (tuple(segments[0]), tuple(segments[1])), primaries


def read_evidence(sample, donor_bam, recipient_bam, rules=Rules(), q_mode="keep"):
    """Evidence for every crossing pair, reading the two BAM files together.

    Both files list the same pairs in the same order: the recipient was aligned from reads taken
    in order from the donor file. Set `q_mode="drop"` when rescanning Profile B `.wra.cram`
    archives so synthetic Q40 `'I'` qualities are recorded as `baseq_mean=None`.
    """
    recipient_groups = read_groups(recipient_bam)
    totals = {"pairs": 0, "crossing": 0, "split": 0}
    found = []
    for name, group in read_groups(donor_bam):
        other_name, other = next(recipient_groups, (None, None))
        if other_name != name:
            raise ValueError(f"{recipient_bam} is out of step with {donor_bam} at {name}: found {other_name}")
        totals["pairs"] += 1
        donor, primaries = mates_of(group)
        recipient, recip_primaries = mates_of(other)
        if not any(recipient[0]) and not any(recipient[1]):
            continue
        passed = any(passes(record.query_sequence, record.query_qualities, rules.limits)
                     for record in primaries if record is not None and record.query_sequence)
        nm_total = aln_total = 0
        for rec in other:
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                continue
            if rec.has_tag("NM") and rec.query_alignment_length:
                nm_total += rec.get_tag("NM")
                aln_total += rec.query_alignment_length
        mm_rate = round(nm_total / aln_total, 4) if aln_total else 0.0
        d_nm = d_aln = 0
        for rec in group:
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                continue
            if rec.has_tag("NM") and rec.query_alignment_length:
                d_nm += rec.get_tag("NM")
                d_aln += rec.query_alignment_length
        donor_mm_rate = round(d_nm / d_aln, 4) if d_aln else None
        if q_mode == "drop":
            bq_mean = None
        else:
            quals = [q for rec in primaries if rec is not None and rec.query_qualities for q in rec.query_qualities]
            bq_mean = round(sum(quals) / len(quals), 1) if quals else 0.0
        donor_cigars, seg_idx = {}, [0, 0]
        for rec in group:
            if not rec.is_unmapped:
                mi = 1 if rec.is_read2 else 0
                donor_cigars[(mi, seg_idx[mi])] = rec.cigarstring
                seg_idx[mi] += 1
        evidence = classify(
            sample, name, donor, recipient, passed, rules,
            mismatch_rate=mm_rate, baseq_mean=bq_mean, overhang_mismatch_rate=donor_mm_rate,
            donor_cigars=donor_cigars,
        )
        if evidence:
            found.append(evidence)
            totals["crossing"] += bool(evidence.kind)
            totals["split"] += bool(evidence.junctions)
    return found, totals
