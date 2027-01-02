"""Loci: stretches of the recipient where crossing reads pile up, and the transfers they add up to.

The first part follows the old R script: every matched mate of a crossing pair
is an interval on the recipient, overlapping intervals merge into a locus, and
a locus is kept when enough reads, of enough kinds, fall in it. (The old script
used a gap of 0 and 5 reads; Calling(gap=0, min_reads=5) gives its loci.) The
rest is new: where the two genomes join, how the donor sits, and how sure to be.
"""
from collections import Counter
from dataclasses import dataclass
from itertools import groupby
from statistics import median

from .ageing import strip_donor_prefix
from .clonality import diversity_and_strand
from .evidence import KINDS

SPLIT = "split"
EXACT_MIN_MATE = 30  # matches rank.MIN_MATE for exact non-truncated pair counting
EXACT_MARGIN = 50
EXACT_MAX_DOUBLE_CLIP = 5  # bases clipped on both ends of a human match (embedded island)


@dataclass(frozen=True)
class Calling:
    gap: int = 300  # bases that may separate two reads of one locus: about one fragment, so that both sides of a join meet
    min_reads: int = 3  # matches a locus needs
    min_fragments: int = 2  # distinct molecules a locus needs, so that copies of one molecule are not a locus
    min_types: int = 1  # kinds of evidence a locus needs
    tolerance: int = 3  # bases within which junctions count as one breakpoint
    breakpoint_mapq: int = 20  # a recipient match less sure than this cannot place a breakpoint
    min_clip: int = 5  # unmatched bases at the end of a match that show a cut
    min_clip_fragments: int = 3  # fragments cut at one base that make a breakpoint without a split read
    merge_gap: int = 500  # bases within which loci of different samples are one transfer
    confident_split: int = 3  # distinct fragments on one breakpoint for a medium confidence
    high_fragments: int = 5  # and for a high one, which also needs a pair across
    resolved_share: float = 0.25  # share of the strongest breakpoint's support that a resolved neighbour needs to be shown instead
    shown_pairs: int = 600  # read pairs kept per locus for the page
    alpha: float = 0.05  # the expected number of places in the genome that chance may give; above it a place is not significant


def clusters(usable, calling):
    """Stretches of the recipient where the matches of the pairs chain, as (chrom, start, stop, indexes of their pairs)."""
    spans = sorted((segment.chrom, segment.start, segment.end, index)
                   for index, each in enumerate(usable) for mate in each.recipient for segment in mate
                   if segment.primary)
    found = []
    for chrom, group in groupby(spans, key=lambda span: span[0]):
        current = None
        for _, start, end, index in group:
            if current and start <= current[1] + calling.gap + 1:
                current[1] = max(current[1], end)
                current[2].append(index)
            else:
                if current:
                    found.append((chrom, *current))
                current = [start, end, [index]]
        if current:
            found.append((chrom, *current))
    return found


def find_loci(evidence, calling=Calling(), only_passing=True):
    """Loci of one sample, as dicts, strongest first. `evidence` is a list of Evidence."""
    usable = [each for each in evidence if each.passes or not only_passing]
    found = []
    for chrom, start, stop, indexes in clusters(usable, calling):
        locus = summarize(chrom, start, stop, indexes, usable, calling)
        if (locus["reads"] >= calling.min_reads and len(locus["types"]) >= calling.min_types
                and locus["fragments"] >= calling.min_fragments):
            found.append(locus)
    found.sort(key=lambda each: (-each["score"], -each["reads"], each["chr"], each["start"]))
    for number, locus in enumerate(found, 1):
        locus["id"] = number
    return found


def alone_fragments(evidence, calling=Calling(), only_passing=True):
    """How many fragments of a sample landed alone, with no other fragment within reach: the noise that chance makes."""
    usable = [each for each in evidence if each.passes or not only_passing]
    return sum(1 for *_, indexes in clusters(usable, calling) if len({usable[index].fragment for index in indexes}) == 1)


def summarize(chrom, start, stop, indexes, usable, calling):
    """Everything known about one locus. `indexes` has an entry per matched mate, so a pair can appear twice."""
    reads = len(indexes)
    pairs = [usable[index] for index in sorted(set(indexes))]
    kinds = Counter(each.kind for each in pairs if each.kind)

    def here(each):
        """Whether a pair has a split read whose join is in this locus: a pair can touch two places."""
        return any(found.chrom == chrom and start - 50 <= found.recipient <= stop + 50 for found in each.junctions)

    splitting = [each for each in pairs if here(each)]
    types = sorted(set(kinds) | ({SPLIT} if splitting else set()))
    fragments = {}
    for each in pairs:
        fragments.setdefault(each.fragment, each)
    sure = [each for each in fragments.values() if each.unique]
    discordant = sum(1 for each in sure if each.kind == "1Md_1Mr" and not here(each))  # a split read counts once, as split
    shared = sum(1 for each in sure if each.kind and each.kind != "1Md_1Mr" and not here(each))
    split = sum(1 for each in sure if here(each))
    points = breakpoints(pairs, chrom, calling, start, stop)
    best = points[0]["fragments"] if points else 0
    donor_by_chrom = {}
    max_dmatch = 0
    max_dmatch_by_chrom = {}
    for each in pairs:
        for mate in each.donor:
            for segment in mate:
                donor_by_chrom.setdefault(segment.chrom, []).extend((segment.start, segment.end))
                dlen = segment.end - segment.start + 1
                if dlen > max_dmatch:
                    max_dmatch = dlen
                if dlen > max_dmatch_by_chrom.get(segment.chrom, 0):
                    max_dmatch_by_chrom[segment.chrom] = dlen
    donor_spans = {}
    for dc, coords in donor_by_chrom.items():
        coords.sort()
        donor_spans[dc] = [coords[int(len(coords) * 0.02)], coords[min(len(coords) - 1, int(len(coords) * 0.98))]]
    viruses = Counter(name for each in fragments.values() for name in {segment.chrom for mate in each.donor for segment in mate})
    top_donor_chrom = viruses.most_common(1)[0][0] if viruses else None
    donor_span = donor_spans[top_donor_chrom] if top_donor_chrom in donor_spans else [0, 0]
    mols_clip = {}
    for each in pairs:
        if not each.unique:
            continue
        h_parts = [s for mate in each.recipient for s in mate if _keep_recipient(s, chrom, start, stop)]
        if not h_parts:
            continue
        d_parts = [s for mate in each.donor for s in mate]
        mk = molecule_key([(s.start, s.end, s.strand) for s in h_parts], [(s.start, s.end, s.strand) for s in d_parts])
        mols_clip[mk] = mols_clip.get(mk, False) or any(s.before >= 5 and s.after >= 5 for s in h_parts)
    k_mol_clip, n_mol_clip = sum(mols_clip.values()), len(mols_clip)
    # Exact non-truncated count of unique 1Md_1Mr molecules with >=30 bp on host here and >=30 bp on donor
    exact_pairs = sum(
        1 for each in sure
        if each.kind == "1Md_1Mr" and not here(each)
        and any(s.chrom == chrom and s.start <= stop + EXACT_MARGIN and s.end >= start - EXACT_MARGIN
                and s.length >= EXACT_MIN_MATE
                and not (s.before >= EXACT_MAX_DOUBLE_CLIP and s.after >= EXACT_MAX_DOUBLE_CLIP)
                for mate in each.recipient for s in mate)
        and any(s.length >= EXACT_MIN_MATE for mate in each.donor for s in mate)
    )
    div = diversity_and_strand(pairs)
    bq_vals = [each.baseq_mean for each in pairs if each.baseq_mean is not None and each.baseq_mean > 0]
    dropped_q = bool(pairs) and all(each.baseq_mean is None for each in pairs)
    mm_vals = [each.mismatch_rate for each in pairs if (each.baseq_mean is not None and each.baseq_mean > 0) or each.mismatch_rate > 0 or dropped_q]
    oh_vals = [each.overhang_mismatch_rate for each in pairs if getattr(each, "overhang_mismatch_rate", None) is not None]
    jqual = None
    if bq_vals or dropped_q:
        jqual = {
            "baseq_mean": None if dropped_q else round(sum(bq_vals) / len(bq_vals), 1),
            "mismatch_rate": round(sum(mm_vals) / len(mm_vals), 4) if mm_vals else 0.0,
        }
        if oh_vals:
            jqual["overhang_mismatch_rate"] = round(sum(oh_vals) / len(oh_vals), 4)
    out = {
        "chr": chrom, "start": start, "stop": stop, "reads": reads, "pairs": len(pairs),
        "fragments": len(fragments), "types": types, "kinds": dict(kinds),
        "split": split, "discordant": discordant, "shared": shared, "unique": len(sure),
        "counted_pairs_exact": exact_pairs,
        "diversity": div,
        "breakpoints": points, "viruses": dict(viruses.most_common()),
        "donor": donor_span,
        **({"donor_spans": donor_spans} if len(donor_spans) > 1 else {}),
        **({"clipped_stats_all": [k_mol_clip, n_mol_clip]} if n_mol_clip > 0 else {}),
        **({"max_dmatch": max_dmatch} if max_dmatch > 0 else {}),
        **({"max_dmatch_by_chrom": max_dmatch_by_chrom} if len(max_dmatch_by_chrom) > 1 else {}),
        "score": 2 * split + discordant + 0.5 * shared,
        "confidence": confidence(best, discordant, split, calling),
        "detail": detail(pairs, chrom, calling, start, stop),
    }
    if dropped_q:
        out["q_mode"] = "drop"
    if jqual:
        out["junction_quality"] = jqual
    return out


def confidence(best_breakpoint, discordant, split, calling):
    """"high" with a breakpoint in many fragments and a pair across it, "medium" with several or many pairs across, else "low"."""
    if best_breakpoint >= calling.high_fragments and discordant >= 1:
        return "high"
    if best_breakpoint >= calling.confident_split or discordant >= calling.confident_split + 2:
        return "medium"
    return "low"


def clip_cuts(pairs, chrom, calling):
    """Fragments whose recipient match stops short with an unmatched end, by (flank, base next to the cut)."""
    cuts = {}
    for each in pairs:
        for mate in each.recipient:
            for segment in mate:
                if not segment.primary or segment.chrom != chrom or segment.mapq < calling.breakpoint_mapq:
                    continue
                if segment.after >= calling.min_clip:  # the rest of the read lies right of the match, so the recipient is on the left
                    cuts.setdefault(("L", segment.end), set()).add(each.fragment)
                if segment.before >= calling.min_clip:
                    cuts.setdefault(("R", segment.start), set()).add(each.fragment)
    return cuts


def breakpoints(pairs, chrom, calling, start, stop):
    """Places in start..stop where reads pass from one genome to the other, as dicts, best supported first.

    A breakpoint is shown by split reads, whose two parts match the two genomes and so give both bases
    and the orientation, and by reads cut short at the same base. Counts are distinct fragments, not
    reads, so that copies of one molecule count once.
    """
    groups = {}
    for each in pairs:
        for mate in (1, 2):
            mine = [found for found in each.junctions if found.mate == mate and found.chrom == chrom
                    and found.mapq >= calling.breakpoint_mapq and start - 50 <= found.recipient <= stop + 50]
            if mine:
                found = mine[0]
                groups.setdefault((found.flank, found.orientation), []).append((found, each))
    points = []
    for (flank, orientation), items in groups.items():
        items.sort(key=lambda item: item[0].recipient)
        run = [items[0]]
        for item in items[1:] + [None]:
            if item is not None and item[0].recipient - run[-1][0].recipient <= calling.tolerance:
                run.append(item)
                continue
            where = Counter(found.recipient for found, _ in run).most_common(1)[0][0]
            on_donor = Counter((found.donor_chrom, found.donor) for found, _ in run).most_common(1)[0][0]
            points.append({
                "recipient": where, "flank": flank, "orientation": orientation,
                "donor_chrom": on_donor[0], "donor": on_donor[1], "reads": len(run),
                "microhomology": median(found.overlap for found, _ in run),
                "reach": [max(found.recipient_segment.length for found, _ in run), max(found.donor_segment.length for found, _ in run)],
                "split": {each.fragment for _, each in run}, "clipped": set(),
            })
            run = [item] if item is not None else []
    cuts = clip_cuts(pairs, chrom, calling)
    for point in points:
        point["clipped"] = cuts.pop((point["flank"], point["recipient"]), set())
    for (flank, position), fragments in sorted(cuts.items()):  # cuts with no split read at the same base
        if len(fragments) >= calling.min_clip_fragments and start - 50 <= position <= stop + 50:
            points.append({"recipient": position, "flank": flank, "orientation": None, "donor_chrom": None,
                           "donor": None, "reads": len(fragments), "microhomology": None, "reach": None,
                           "split": set(), "clipped": fragments})
    for point in points:
        point["fragments"] = len(point["split"] | point["clipped"])
        point["split"], point["clipped"] = len(point["split"]), len(point["clipped"])
    return sorted(points, key=lambda point: (-point["fragments"], point["recipient"]))


JUNCTION, UNIQUE = 1, 2  # the bits of the flags of a stored pair: it has a split read (whose junction may lie in another place); a recipient match of it is uniquely placed


def molecule_key(near, far):
    """Canonical molecule fingerprint from `(start, end, strand)` parts (shared by `loci` and `rank`)."""
    return tuple(sorted((strand, start if strand == "+" else end) for start, end, strand in (*near, *far)))


def part(segment, with_chrom=False):
    """A match as `detail` stores it: [first base, last base, bases of the read cut off before it, bases cut off after it, strand]
    (with donor contig name appended as a 6th element when a locus touches multiple donor contigs)."""
    row = [segment.start, segment.end, segment.before, segment.after, segment.strand]
    if with_chrom:
        row.append(segment.chrom)
    return row


def read_part(stored):
    """(first base, last base, strand) of a part as `part` stores it (5 elements, or 6 with donor contig name).
    Raises ValueError or TypeError when it is not laid out so (the layout is kept here, beside what writes it)."""
    if not isinstance(stored, (list, tuple)) or len(stored) not in (5, 6):
        raise ValueError("not a stored match part")
    start, end, _, _, strand = stored[:5]
    if not isinstance(start, (int, float)) or isinstance(start, bool) or not isinstance(end, (int, float)) or isinstance(end, bool):
        raise TypeError("match coordinates are not numbers")
    return start, end, strand


def read_row(stored):
    """(kind number, parts on the recipient, parts on the donor, flags) of a row as `detail` stores it. ValueError when it is not laid out so."""
    kind, _, near, far, flags = stored
    return kind, near, far, flags


def _keep_recipient(segment, chrom, start, stop):
    if segment.chrom != chrom:
        return False
    if start is not None and stop is not None and not getattr(segment, "primary", True):
        if segment.end - segment.start + 1 < EXACT_MIN_MATE and (segment.end < start - 1000 or segment.start > stop + 1000):
            return False
    return True


def detail(pairs, chrom, calling, start=None, stop=None):
    """Per pair, for drawing: [kind number, name, parts on the recipient, parts on the donor, flags].

    Flags add up JUNCTION for a split read and UNIQUE for a unique recipient match. Pairs that show a junction come first.
    When the locus touches more than one donor contig, each donor part carries `segment.chrom` as a 6th element.
    The page draws from these rows and `rank.real_pairs` reads them back (`read_row`, `read_part`): change the layout in all of them or in none.
    """
    ranked = sorted(pairs, key=lambda each: (not each.junctions, not each.unique, each.name))
    multi_donor = len({segment.chrom for each in pairs for mate in each.donor for segment in mate}) > 1
    return [
        [KINDS.index(each.kind) if each.kind else 3, each.name,
         [part(segment) for mate in each.recipient for segment in mate if _keep_recipient(segment, chrom, start, stop)],
         [part(segment, with_chrom=multi_donor) for mate in each.donor for segment in mate],
         JUNCTION * bool(each.junctions) + UNIQUE * each.unique]
        for each in ranked[:calling.shown_pairs]
    ]


def pool_breakpoints(members, tolerance):
    """Breakpoints of a transfer's loci, as dicts, strongest first.

    Those on the same flank and orientation that lie within `tolerance` bases of one another, in one sample or
    in several, are added together. Breakpoints shown only by cut-short reads have no orientation, so they stay
    apart from the ones that split reads resolved.
    """
    groups = {}
    for locus in members:
        for point in locus["breakpoints"]:
            groups.setdefault((point["flank"], point["orientation"], point.get("donor_chrom")), []).append(point)
    pooled = []
    for points in groups.values():
        points.sort(key=lambda point: point["recipient"])
        run = [points[0]]
        for point in points[1:] + [None]:
            if point is not None and point["recipient"] - run[-1]["recipient"] <= tolerance:
                run.append(point)
                continue
            strongest = max(run, key=lambda each: each["fragments"])
            def _num(v):
                return isinstance(v, (int, float)) and not isinstance(v, bool)
            r_cands = [each for each in run if isinstance(each.get("reach"), (list, tuple)) and len(each["reach"]) == 2 and _num(each["reach"][0]) and _num(each["reach"][1])]
            if r_cands:
                best_r = max(r_cands, key=lambda each: (
                    min(each["reach"]) >= 35 and min(each["reach"]) - max(each["microhomology"] if _num(each.get("microhomology")) else 0, 0) >= 30,
                    min(each["reach"]), sum(each["reach"])))
                r_fields = {"reach": list(best_r["reach"]), "microhomology": best_r.get("microhomology")}
            else:
                r_fields = {"reach": strongest.get("reach") if run and any(each.get("reach") is not None for each in run) else None}
            pooled.append({**strongest, **{key: sum(each[key] for each in run) for key in ("reads", "split", "clipped", "fragments")}, **r_fields})
            run = [point] if point is not None else []
    return sorted(pooled, key=lambda point: (-point["fragments"], point["recipient"]))


def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _proven_join(point):
    if not point or point.get("donor") is None:
        return False
    reach = point.get("reach")
    if not (isinstance(reach, (list, tuple)) and len(reach) == 2 and all(_is_num(x) for x in reach)):
        return False
    mh = point.get("microhomology")
    clear = min(reach) - max(mh if _is_num(mh) else 0, 0)
    return min(reach) >= 35 and clear >= 30


def best_join(points, calling):
    """The breakpoint to show for a transfer.

    The strongest, unless it is unproven (or has <2 split reads) and a proven split join (within `merge_gap`)
    lies beside it, or it is shown only by cut-short reads and a resolved neighbour on the same flank
    (within `tolerance` and `resolved_share`) lies beside it.
    """
    if not points:
        return None
    strongest = points[0]
    if not _proven_join(strongest) or (strongest.get("split") or 0) < 2:
        proven_splits = [
            point for point in points[1:]
            if _proven_join(point) and (point.get("split") or 0) >= 2
            and abs(point["recipient"] - strongest["recipient"]) <= calling.merge_gap
        ]
        if proven_splits:
            return proven_splits[0]
    if strongest["donor"] is None:
        resolved = [point for point in points[1:] if point["donor"] is not None and point["flank"] == strongest["flank"]
                    and abs(point["recipient"] - strongest["recipient"]) <= calling.tolerance
                    and point["fragments"] >= calling.resolved_share * strongest["fragments"]]
        if resolved:
            return resolved[0]
    return strongest


def dedup_sample_counts(sample_loci, saved_dedup=None):
    """Sums counts for one sample's loci, subtracting bridging pairs shared across `detail` (or persisted `saved_dedup`)."""
    totals = {k: sum(l.get(k, l.get("reads", 0) if k == "fragments" else 0) for l in sample_loci) for k in ("reads", "fragments", "split", "discordant")}
    totals["unique"] = sum(l.get("unique", l.get("fragments", l.get("reads", 0))) for l in sample_loci)
    totals["dup_d"] = 0
    totals["dup_dc"] = 0
    totals["dup"] = (0, 0, 0, 0, 0)
    with_det = [l for l in sample_loci if l.get("detail")]
    lr_loci = [l for l in sample_loci if l.get("source") == "longread"]
    lr_with_ids = [l for l in lr_loci if l.get("lr_read_ids") or l.get("long_reads")]
    lr_dup = (0, 0, 0, 0, 0)
    if len(lr_with_ids) >= 2:
        seen_lr = set()
        raw_dup_lr = 0
        for l in lr_with_ids:
            ids = set(l["lr_read_ids"]) if l.get("lr_read_ids") else {row[0] for row in l.get("long_reads") or () if row and row[0]}
            raw_dup_lr += len(ids & seen_lr)
            seen_lr |= ids
        if raw_dup_lr:
            lr_sums = {k: sum(l.get(k, l.get("reads", 0) if k == "fragments" else 0) for l in lr_loci) for k in ("reads", "fragments", "split", "unique")}
            dup_lr_r = min(raw_dup_lr, lr_sums["reads"], lr_sums["fragments"])
            dup_lr_s = min(raw_dup_lr, lr_sums["split"])
            dup_lr_u = min(raw_dup_lr, lr_sums["unique"])
            totals["reads"] = max(0, totals["reads"] - dup_lr_r)
            totals["fragments"] = max(0, totals["fragments"] - dup_lr_r)
            totals["split"] = max(0, totals["split"] - dup_lr_s)
            totals["unique"] = max(0, totals["unique"] - dup_lr_u)
            lr_dup = (dup_lr_r, dup_lr_s, 0, 0, dup_lr_u)
            totals["dup"] = lr_dup
    if len(with_det) < 2:
        if saved_dedup and sample_loci:
            sname = sample_loci[0].get("sample")
            entry = saved_dedup.get(sname) if isinstance(saved_dedup, dict) else None
            if isinstance(entry, dict):
                lkeys = entry.get("loci") or ()
                dup = entry.get("dup")
                present = {l.get("key") for l in sample_loci}
                if isinstance(dup, (list, tuple)) and len(dup) == 5 and lkeys and set(lkeys) <= present:
                    dup_r, dup_s, dup_d, dup_dc, dup_u = (int(x) for x in dup)
                    for key, d_val in (("reads", dup_r), ("fragments", dup_r), ("split", dup_s), ("discordant", dup_d), ("unique", dup_u)):
                        totals[key] = max(0, totals[key] - d_val)
                    totals["dup_d"] = dup_d
                    totals["dup_dc"] = dup_dc
                    totals["dup"] = (dup_r + lr_dup[0], dup_s + lr_dup[1], dup_d, dup_dc, dup_u + lr_dup[4])
        return totals
    seen_r, seen_s, seen_d, seen_dc, seen_u = set(), set(), set(), set(), set()
    dup_r = dup_s = dup_d = dup_dc = dup_u = 0
    for l in with_det:
        lr, ls, ld, ldc, lu = set(), set(), set(), set(), set()
        has_split = l.get("split", 0) > 0
        has_disc = l.get("discordant", 0) > 0
        for row in l["detail"]:
            try:
                kind, name, flags = row[0], row[1], row[4]
            except (TypeError, IndexError):
                continue
            if not name:
                continue
            lr.add(name)
            if flags & JUNCTION:
                if (flags & UNIQUE) and has_split:
                    ls.add(name)
            elif kind == 0:
                if (flags & UNIQUE) and has_disc:
                    ld.add(name)
                    ldc.add(name)
            if flags & UNIQUE:
                lu.add(name)
        dup_r += len(lr & seen_r)
        dup_s += len(ls & seen_s)
        dup_d += len(ld & seen_d)
        dup_dc += len(ldc & seen_dc)
        dup_u += len(lu & seen_u)
        seen_r |= lr
        seen_s |= ls
        seen_d |= ld
        seen_dc |= ldc
        seen_u |= lu
    for key, dup in (("reads", dup_r), ("fragments", dup_r), ("split", dup_s), ("discordant", dup_d), ("unique", dup_u)):
        totals[key] = max(0, totals[key] - dup)
    totals["dup_d"] = dup_d
    totals["dup_dc"] = dup_dc
    totals["dup"] = (dup_r + lr_dup[0], dup_s + lr_dup[1], dup_d, dup_dc, dup_u + lr_dup[4])
    return totals


def is_lr_noncollinear_sv(meth):
    """True when an LR `meth` dict represents a non-collinear `sa_complex` SV rather than a collinear insertion."""
    sv_type = meth.get("sv_type")
    host_delta = meth.get("host_delta")
    return bool(
        sv_type in ("deletion", "duplication", "inversion", "translocation")
        or (sv_type and isinstance(host_delta, (int, float)) and abs(host_delta) > 30)
    )


def is_lr_single_junction(meth):
    """True when an LR `meth` dict is a single-junction clip or non-collinear `sa_complex` SV."""
    return bool(meth.get("junction_type") == "single_junction" or is_lr_noncollinear_sv(meth))


def lr_meth_rank(meth, n_span=None):
    """Sort key: dual-end collinear (2) > non-collinear sa_complex (1) > single_junction (0), then duplex, n_span."""
    tier = 1 if is_lr_noncollinear_sv(meth) else (0 if meth.get("junction_type") == "single_junction" else 2)
    span = int(meth.get("n_span") or 0) if n_span is None else int(n_span)
    return (tier, int((meth.get("n_duplex") or 0) > 0), span)


def donor_canon(name, aliases=None):
    """Canonical prefix-stripped, alias-resolved donor identifier for cross-donor matching."""
    raw = str(name or "")
    if not raw:
        return ""
    stripped = strip_donor_prefix(raw)
    if aliases:
        return aliases.get(raw) or aliases.get(stripped) or stripped
    return stripped


def locus_donors(locus, aliases=None):
    """Set of canonical donor identifiers associated with a locus (from `viruses` and `breakpoints`)."""
    out = set()
    for name in (locus.get("viruses") or {}):
        c = donor_canon(name, aliases)
        if c:
            out.add(c)
    for bp in (locus.get("breakpoints") or ()):
        c = donor_canon(bp.get("donor_chrom"), aliases)
        if c:
            out.add(c)
    return out


def best_lr_meth(members, target_donor=None, aliases=None):
    """Picks the strongest representative LR `meth` dict across `members` (dual-end > single_junction > sa_complex).

    When `target_donor` is supplied, restricts candidates to LR loci whose donor matches `target_donor`
    (prefix-stripped and alias-resolved) so an unrelated LR locus at the same host window never leaks `meth`.
    """
    want = donor_canon(target_donor, aliases) if target_donor else ""
    cands = []
    for m in members:
        meth = m.get("meth")
        if not (isinstance(meth, dict) and meth):
            continue
        if want and want not in locus_donors(m, aliases):
            continue
        cands.append(meth)
    if not cands:
        return None
    return dict(max(cands, key=lr_meth_rank))


def aggregate_transfer(members, calling=Calling(), saved_dedup=None, aliases=None, keep_virus=None):
    """Aggregates transfer-level fields from `members` (shared by `merge_samples()` and `results.rerank()`)."""
    joins = pool_breakpoints(members, calling.tolerance)
    viruses = Counter()
    for locus in members:
        viruses.update(locus.get("viruses", {}))
    by_samp = {}
    for locus in members:
        by_samp.setdefault(locus["sample"], []).append(locus)
    s_counts = [dedup_sample_counts(sl, saved_dedup=saved_dedup) for sl in by_samp.values()]
    dup_dc = sum(c["dup_dc"] for c in s_counts)
    donor_by_chrom = {}
    for locus in members:
        ds = locus.get("donor_spans")
        if isinstance(ds, dict):
            for dc, sp in ds.items():
                if isinstance(sp, (list, tuple)) and len(sp) == 2:
                    prev = donor_by_chrom.get(dc)
                    donor_by_chrom[dc] = [min(prev[0], sp[0]), max(prev[1], sp[1])] if prev else [sp[0], sp[1]]
        elif locus.get("viruses") and isinstance(locus.get("donor"), (list, tuple)) and len(locus["donor"]) == 2:
            dc = next(iter(locus["viruses"]))
            sp = locus["donor"]
            prev = donor_by_chrom.get(dc)
            donor_by_chrom[dc] = [min(prev[0], sp[0]), max(prev[1], sp[1])] if prev else [sp[0], sp[1]]
    top_v = keep_virus or (viruses.most_common(1)[0][0] if viruses else "")
    tr_donor = donor_by_chrom.get(top_v) or [min(locus["donor"][0] for locus in members), max(locus["donor"][1] for locus in members)]
    rank = {"low": 0, "medium": 1, "high": 2}
    item = {
        "virus": top_v, "viruses": dict(viruses.most_common()),
        "start": min(locus["start"] for locus in members),
        "stop": max(locus["stop"] for locus in members),
        "samples": sorted(by_samp),
        "n_samples": len(by_samp),
        "loci": [locus["key"] for locus in members],
        "reads": sum(c["reads"] for c in s_counts),
        "split": sum(c["split"] for c in s_counts),
        "discordant": sum(c["discordant"] for c in s_counts),
        "score": sum(locus.get("score", 0.0) for locus in members),
        "confidence": max((locus.get("confidence", "low") for locus in members), key=rank.get),
        "donor": tr_donor,
        "breakpoint": best_join(joins, calling),
        "joins": joins[:4],
    }
    if all("counted_pairs_exact" in locus for locus in members):
        item["counted_pairs_exact"] = max(0, sum(locus["counted_pairs_exact"] for locus in members) - dup_dc)
    if members and all(locus.get("source") == "longread" for locus in members):
        item["source"] = "longread"
    best_meth = best_lr_meth(members, target_donor=top_v, aliases=aliases)
    if best_meth:
        item["meth"] = best_meth
    return item


def merge_samples(loci, calling=Calling()):
    """Transfers: loci of all samples that sit within `merge_gap` of one another, as dicts, strongest first.

    Each locus needs its "sample" and "key". A transfer needs a uniquely placed split read, or a uniquely
    placed pair with a mate on each genome: reads that one genome explains alone, with a stretch of the other
    that happens to match, are what repeats and genes shared by the genomes give. Loci without such reads
    stay in the table of loci but are not transfers.
    """
    transfers = []
    ordered = sorted((each for each in loci if each["split"] + each["discordant"] > 0),
                     key=lambda each: (each["chr"], each["start"]))
    for chrom, group in groupby(ordered, key=lambda each: each["chr"]):
        current = None
        for locus in group:
            if current and locus["start"] <= current["stop"] + calling.merge_gap:
                current["stop"] = max(current["stop"], locus["stop"])
                current["loci"].append(locus)
            else:
                if current:
                    transfers.append(current)
                current = {"chr": chrom, "start": locus["start"], "stop": locus["stop"], "loci": [locus]}
        if current:
            transfers.append(current)
    merged = []
    for each in transfers:
        item = aggregate_transfer(each["loci"], calling)
        item["chr"] = each["chr"]
        item["start"] = each["start"]
        item["stop"] = each["stop"]
        item.pop("n_samples", None)
        merged.append(item)
    merged.sort(key=lambda each: (-each["score"], each["chr"], each["start"]))
    for number, each in enumerate(merged, 1):
        each["id"] = number
    return merged
