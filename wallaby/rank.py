"""Orders the putative insertions of a run by how much their evidence deserves attention, and says why in words.

An insertion is a "transfer": one place in the recipient where the evidence of all samples together points to
donor DNA. Its tier says how sure the evidence makes us (the rules are in docs/results-format.md), and the rank puts the
surest first, then the ones seen in the most samples, then the ones with the most fragments behind the best join.
The page lets a reader re-sort, but it opens in this order, and the command line and the CSV files use it too.
"""
from collections import Counter
from itertools import groupby
from pathlib import Path

import math
import re

from .ageing import CH_DRIVER_GENES, NUMT_GENE_RE, biological_donor_id, canonical_kind
from .evidence import KINDS
from .loci import UNIQUE, best_join, dedup_sample_counts, molecule_key, pool_breakpoints, read_part, read_row
from .report import plural
from .sentinel import annotate_contamination
from .significance import describe as chance_words, log10_cohort, log10_joint
from .transposon import END_TOLERANCE, fingerprint_transfer, has_plasmid_backbone_markers

TIER_SCHEMA = 6
LABELS = {
    1: "Tier 1 · Complete",
    2: "Tier 2 · Strong",
    3: "Tier 3 · Moderate",
    4: "Tier 4 · Low",
    5: "Tier 5 · Blocked",
}
EV_RANK = {"P1": 1, "P2": 2, "P3": 3, "P4": 4}
DISP_ORDER = ("pass", "sub_threshold", "ambiguous", "compartment", "control", "artifact")
DISP_RANK = {d: i for i, d in enumerate(DISP_ORDER)}
_DIETARY_MT_RE = re.compile(r"(?:^|_)mt(?:$|_)|mitochondri|NC_001224|NC_006853|NC_000845|NC_002084", re.IGNORECASE)
_CHREBV_RE = re.compile(r"^(?:chr)?EBV$", re.IGNORECASE)
_CELL_LINE_RE = re.compile(r"\b(?:hela|hek293|293t?|bc-?3|jurkat|k562|hap1|positive.?control|wave.?0)\b", re.IGNORECASE)
_HUMAN_CHRM_DONOR_RE = re.compile(r"(?:^|\|)(?:chrM|MT|NC_012920(?:\.\d+)?)(?:\||$)", re.IGNORECASE)
_DONOR_ABSENT_P0 = 1.3 / 2.3  # exact 0.5652... from short-insert ratio (rank.py:341)
HOTSPOT_GAP = 50_000  # bases between neighbouring transfers that still make one stretch of chromosome
CONFIDENCE = {"low": 0, "medium": 1, "high": 2}

MIN_REACH = 35  # bases that some read must match on each side of a join: a stretch shorter than this matches the other genome by chance somewhere
MIN_CLEAR = 30  # of the shorter side, bases that only that genome explains (the bases that both genomes share at the join say nothing): what the engine asks of any match (Rules.min_mapped)
MIN_MATE = 30  # bases of the human genome that a mate must match, where the pairs of a place are, for the pair to count: what the engine asks of any mate (Rules.min_mapped)
MIN_DOUBLE_CLIP = 5  # bases clipped on both ends of a human match (embedded short cross-match inside a foreign read)
MARGIN = 50  # bases beside a place that still count as at it, as `loci` counts them when it asks whether a junction lies in a place
DONOR_MARGIN = 2  # a sample may have this many times more fragments of the donor at a place than it has reads that match the donor well
PAIR_KIND = KINDS.index("1Md_1Mr")  # the kind of a stored read pair (detail row) that has one mate on each genome
MITOCHONDRIAL = re.compile(r"^(?:chr)?(?:M|MT)$", re.IGNORECASE)
UNPLACED_CONTIG = re.compile(r"^(?:(?:chr)?Un(?:_|$)|chrEBV$|EBV$|hs37d5$|HLA-|GL\d|KI\d)|_(?:random|alt|fix|decoy)$", re.IGNORECASE)
MT_DONOR_RE = re.compile(r"(?:^|_)mt(?:$|_)|mitochondri", re.IGNORECASE)
TE_KINDS = frozenset({"transposon", "bacterial_te", "shared_te", "bacterial_mge", "foreign_euk_te"})


def chromosome_order(name):
    """Sorts 1 to 22 by number, then the rest by name."""
    short = name.removeprefix("chr")
    return (0, int(short), "") if short.isdigit() else (1, 0, short)


def legend(calling=None):
    """The five MECE tiers with their exact rules in words, for the page and API consumers."""
    many = calling.high_fragments if calling else 5
    some = calling.confident_split if calling else 3
    pairs_only_min = some + 2
    rules = {
        1: "Both ends (≥2 split each, ≥1 pair) + TSD & outer ends, or ≥2 spanning long reads",
        2: f"Both ends base-resolved (≥2 split each, ≥1 pair), ≥{many} junction frags (≥2 split) + ≥2 pairs, or 1-mol verified HiFi/duplex",
        3: f"Incomplete: ≥{some} junction frags (≥2 split) only, ≥{pairs_only_min} pairs only, or verified assembled contig",
        4: f"Clean biological call passing all gates (<{some} frags & <{pairs_only_min} pairs, or within chance)",
        5: "Failed hard gate (vector, neg. control, NUMT, repeat, chrM, unplaced, artifact) or proof floor",
    }
    return [{"tier": tier, "label": LABELS[tier], "rule": rules[tier]} for tier in LABELS]


def resolved(point):
    """Whether a join is read through to the base on both genomes by split reads."""
    return bool(point) and point.get("donor") is not None and point.get("split", 0) > 0


def reach_of(point):
    """For the split reads of a join: (the bases of the shorter side that some read reaches, of them the bases that only that genome explains), or None when not kept.

    A reach (or a microhomology) that is not made of numbers, or a reach that is not the two numbers that a scan stores (the longest match on each genome), is as good as none:
    the join is not judged by it, as before reach was kept, instead of stopping the run.
    """
    reach = point.get("reach") if point else None
    try:
        if len(reach) != 2:
            return None
        return min(reach), min(reach) - max(point.get("microhomology") or 0, 0)
    except (TypeError, ValueError):
        return None


def bases(count):
    """A number of bases for a sentence: a median can end in a half."""
    return f"{count:g}"


def proven(point):
    """Whether a join is read through to the base AND carries its own proof: some split read runs MIN_REACH bases into each genome.

    A real junction falls anywhere along its reads, so the longest overhang of its split reads grows with their number: the chance that k fragments of a
    real junction all stay under 35 bases on one given side is (15 / (L - 39)) to the power k for reads of L bases if it falls at a uniform place (0.135^k at 150
    bases, 0.25^k at 100; in the stored reads of the real calls of the 32-genome run the human side stops short about 1 time in 4 at 150 bases and the donor
    side 1 in 6, so such a call with 3 split fragments is missed about 2 times in 100, one with 5 about 1 in 1,000). Chance and repeats do not grow: of 5,112 joins that the chance model says chance alone could give, 0.2% have any read past 35 bases on their
    shorter side, and the thousands of reads at one base of a KSHV line all carry the same 23 bases. The bases that both genomes share at the join
    (the microhomology) are no proof of either, so of the shorter side MIN_CLEAR bases must be ones that only that genome explains. A join whose breakpoint
    has no stored reach (made before reach was kept) counts as it always did.
    """
    if not resolved(point):
        return False
    found = reach_of(point)
    return found is None or (found[0] >= MIN_REACH and found[1] >= MIN_CLEAR)


def flanks(points):
    """The sides of the insertion on which a join that is read through, and proven, was found."""
    return {point["flank"] for point in points if proven(point)}


def is_sandwich(left, right, start, stop):
    """Whether L and R joins enclose the entire host span of the locus (L > R with all reads inside [R-5, L+5]):
    hallmark of a short host patch sandwiched between donor matches (masked-repeat patch), not an insertion."""
    if not (left and right and start is not None and stop is not None):
        return False
    l_pos, r_pos = left["recipient"], right["recipient"]
    return l_pos > r_pos and start >= r_pos - 5 and stop <= l_pos + 5


def _matching_flank_pairs(points, start=None, stop=None, check=proven, sandwich=True, min_split=1):
    """Yields `(left, right)` flank pairs passing `check` (and `split >= min_split`) that share donor contig & orientation within 500 bp."""
    lefts = [point for point in points if point.get("flank") == "L" and check(point) and (point.get("split") or 0) >= min_split]
    rights = [point for point in points if point.get("flank") == "R" and check(point) and (point.get("split") or 0) >= min_split]
    for left in lefts:
        for right in rights:
            if left.get("donor_chrom") and right.get("donor_chrom") and left["donor_chrom"] != right["donor_chrom"]:
                continue
            if left.get("orientation") and right.get("orientation") and left["orientation"] != right["orientation"]:
                continue
            if abs(left["recipient"] - right["recipient"]) > 500:
                continue
            if sandwich and is_sandwich(left, right, start, stop):
                continue
            yield left, right


def has_both_flanks(points, start=None, stop=None, check=proven, sandwich=True, min_split=1):
    """Whether L and R joins passing `check` (and split >= min_split) share donor contig & orientation within 500 bp and (when `sandwich`) are not a masked patch."""
    return any(_matching_flank_pairs(points, start=start, stop=stop, check=check, sandwich=sandwich, min_split=min_split))


def has_canonical_scar(joins, start, stop, contig=None, fp=None, check=proven, sandwich=True, min_split=2):
    """Whether a transfer shows a canonical mechanistic transposition scar (TIR/LTR, 5'-truncated polyA, zero-TSD TE, or unprofiled TE outer-end fallback)."""
    pairs = list(_matching_flank_pairs(joins, start=start, stop=stop, check=check, sandwich=sandwich, min_split=min_split))
    if not pairs:
        return False
    if fp and fp.get("termini_ok") is True and fp.get("tsd_match") is True and fp.get("motif_match") is not False:
        return True
    contig_kind = (contig or {}).get("kind") or ""
    clen = (contig or {}).get("length") or 0
    if contig_kind in TE_KINDS and (fp is None or fp.get("termini_ok") is None) and clen > 0:
        for left, right in pairs:
            tsd = left["recipient"] - right["recipient"] + 1
            if not (2 <= tsd <= 20):
                continue
            ld, rd = left.get("donor"), right.get("donor")
            if ld is not None and rd is not None and min(abs(ld - 1), abs(ld - clen)) <= END_TOLERANCE and min(abs(rd - 1), abs(rd - clen)) <= END_TOLERANCE:
                return True
    return False


def numt_genes_of(transfer, contig=None):
    """Returns human nuclear mitochondrial pseudogene (NUMT) symbols when donor is mtDNA, else []."""
    info = (contig or {}).get("info") or {}
    donor_fields = (
        transfer.get("virus") or "",
        (contig or {}).get("label") or "",
        (contig or {}).get("kind") or "",
        str(info.get("Organism") or ""),
        str(info.get("sub_kind") or ""),
        str(info.get("Description") or ""),
    )
    if not any(MT_DONOR_RE.search(text) for text in donor_fields if text):
        return []
    genes = [g.strip() for g in str(transfer.get("genes") or "").split(",") if g.strip()]
    return [g for g in genes if NUMT_GENE_RE.match(g)]


def is_masked_patch(points, start, stop, discordant):
    """Whether resolved L and R joins on the same donor contig enclose the entire locus span with no discordant pairs."""
    if discordant != 0:
        return False
    lefts = [point for point in points if point.get("flank") == "L" and resolved(point)]
    rights = [point for point in points if point.get("flank") == "R" and resolved(point)]
    for left in lefts:
        for right in rights:
            if left.get("donor_chrom") and right.get("donor_chrom") and left["donor_chrom"] != right["donor_chrom"]:
                continue
            if is_sandwich(left, right, start, stop):
                return True
    return False


def short_overhang(point, discordant):
    """Legacy pre-2026-12-25 helper retained for backwards compatibility."""
    found = reach_of(point)
    return resolved(point) and point.get("split", 0) >= 2 and found is not None and found[0] < MIN_REACH and discordant < 3


def tier_of(point, discordant, both, calling, pairs=None, floor=True, canonical_scar=False,
            is_assembled=False, contig_unverified=False, lr_rep=False, lr_1mol=False,
            hard_blocked=False, significant=True):
    """MECE 5-tier classification (1=Complete, 2=Strong, 3=Moderate, 4=Low, 5=Blocked) in strict priority order.

    1) Tier 5 · Blocked: `hard_blocked` OR `proof_failed` (`((is_short_overhang and eff_pairs < pairs_only_min) or is_short_mates) and not (lr_rep or lr_1mol)`), where `pairs_only_min = calling.confident_split + 2` and `is_short_overhang = resolved(bp) and not proven(bp)`.
    2) Tier 4 · Low: `(not significant) and not (lr_rep or lr_1mol)`.
    3) Tier 1 · Complete: `lr_rep` OR `(not is_assembled and proven(bp) and both_flanks_2 and bp.fragments >= some and eff_pairs >= 1 and canonical_scar)`.
    4) Tier 2 · Strong: `lr_1mol` OR `(not is_assembled and proven(bp) and ((both_flanks_2 and bp.fragments >= some and eff_pairs >= 1) or (bp.fragments >= many and bp.split >= 2 and eff_pairs >= 2)))`.
    5) Tier 3 · Moderate: `(proven(bp) and bp.fragments >= some and bp.split >= 2) or eff_pairs >= pairs_only_min or (is_assembled and not contig_unverified)`.
    6) Tier 4 · Low: all remaining clean biological calls.

    With `floor=False`, ignores `hard_blocked` and `proof_failed` and uses `resolved(point)` and `discordant` to compute `pre_gate_tier` (for `held`).
    """
    fragments = point["fragments"] if point else 0
    split = point.get("split", 0) if point else 0
    many, some = calling.high_fragments, calling.confident_split
    pairs_only_min = some + 2
    if floor:
        eff_pairs = discordant if pairs is None else min(pairs, discordant)
        sure = proven(point)
        is_short_overhang = resolved(point) and not sure
        is_short_mates = (
            pairs is not None
            and eff_pairs < discordant
            and not sure
            and discordant >= pairs_only_min
            and eff_pairs < pairs_only_min
        )
        proof_failed = bool(((is_short_overhang and eff_pairs < pairs_only_min) or is_short_mates) and not (lr_rep or lr_1mol))
        if hard_blocked or proof_failed:
            return 5
    else:
        eff_pairs = discordant
        sure = resolved(point)
    if (not significant) and not (lr_rep or lr_1mol):
        return 4
    if lr_rep or (not is_assembled and sure and both and fragments >= some and eff_pairs >= 1 and canonical_scar):
        return 1
    if lr_1mol or (not is_assembled and sure and ((both and fragments >= some and eff_pairs >= 1) or (fragments >= many and split >= 2 and eff_pairs >= 2))):
        return 2
    if (sure and fragments >= some and split >= 2) or eff_pairs >= pairs_only_min or (is_assembled and not contig_unverified):
        return 3
    return 4


def longest(spans, low=None, high=None):
    """The length of the longest of some stored parts, read as (first base, last base, strand) (among those that touch low..high when given), or 0."""
    return max((end - start + 1 for start, end, _ in spans if low is None or (start <= high and end >= low)), default=0)


def molecule(near, far):
    """What the copies of one molecule share: where it began on each match, from the parts of a stored read pair (read as (first base, last base, strand))."""
    return molecule_key(near, far)


def binom_sf(k, n, p):
    """Log-space exact one-sided upper-tail binomial probability P(Bin(n, p) >= k), overflow-safe for large n."""
    if k <= 0:
        return 1.0
    if k > n or n <= 0 or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    log_p, log_q = math.log(p), math.log1p(-p)
    lg_n1 = math.lgamma(n + 1)
    # Normal tail shortcut only when n is huge and k is far past mean (avoids looping 100k terms)
    if n > 20000:
        mu = n * p
        sd = math.sqrt(n * p * (1.0 - p))
        z = (k - 0.5 - mu) / sd if sd > 0 else 0.0
        return 0.5 * math.erfc(z / math.sqrt(2.0))
    total = 0.0
    for i in range(k, n + 1):
        lp = lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
        if lp > -745.0:
            total += math.exp(lp)
    return min(1.0, total)


def sample_read_len(sample):
    """Sample read length L from `sample.quality` (`max(p[0])`), falling back to 150 if missing or < 50 bp."""
    if not isinstance(sample, dict):
        return 150
    best = 0
    for q in sample.get("quality") or ():
        if not isinstance(q, dict):
            continue
        for pt in q.get("points") or ():
            if isinstance(pt, (list, tuple)) and pt and isinstance(pt[0], (int, float)) and not isinstance(pt[0], bool):
                if pt[0] > best:
                    best = int(pt[0])
    return best if best >= 50 else 150


def sample_host_cov(sample, read_len=None):
    """Estimated host sequencing coverage (`sequenced * 2 * L / 3.1e9`), matching `10-model.js:sampleDepthX`."""
    if not isinstance(sample, dict):
        return 0.0
    lr_bp = (sample.get("longread_summary") or {}).get("total_q20_bp") if isinstance(sample.get("longread_summary"), dict) else None
    if isinstance(lr_bp, (int, float)) and not isinstance(lr_bp, bool) and lr_bp > 0:
        return lr_bp / 3.1e9  # long reads: Q20 bases over the genome, not read pairs
    seq = sample.get("sequenced") or 0
    if not isinstance(seq, (int, float)) or isinstance(seq, bool) or seq <= 0:
        return 0.0
    L = read_len if (isinstance(read_len, (int, float)) and read_len >= 50) else sample_read_len(sample)
    return (seq * 2.0 * L) / 3.1e9


def legacy_tier(ev_grade, disp, disp_reasons=()):
    """Exact guarded V4 -> legacy 5-tier mapping (pure function, compatible with old URLs and reports)."""
    if disp == "pass":
        return {"P1": 1, "P2": 2, "P3": 3}.get(ev_grade, 5)
    if disp == "sub_threshold" and disp_reasons and set(disp_reasons) <= {"unproven_sparse", "within_chance"}:
        return 4
    return 5


def clipped_mol_counts(members):
    """Canonical molecule-deduplicated `[k_mol, n_mol, has_data]` across ALL `flags & UNIQUE` (`UNIQUE = 2`) rows (any `kind`).

    Uses `loci.read_row`, `loci.read_part`, and `molecule(near, far)` keyed by `(sample, molecule)` when `detail` is
    present, falling back to persisted `clipped_stats_all: [k_mol, n_mol]` when `detail` was cleared by `keep_reads()`.
    """
    mols = {}
    saved_k = saved_n = 0
    has_data = False
    for loc in members:
        rows = loc.get("detail")
        if isinstance(rows, (list, tuple)) and rows:
            has_data = True
            sname = loc.get("sample") or ""
            for row in rows:
                try:
                    _, near, far, flags = read_row(row)
                except (ValueError, TypeError):
                    continue
                if not isinstance(flags, int) or isinstance(flags, bool) or not (flags & UNIQUE):
                    continue
                h_parts = [st for st in near if isinstance(st, (list, tuple)) and len(st) in (5, 6)]
                if not h_parts:
                    continue
                d_parts = [st for st in far if isinstance(st, (list, tuple)) and len(st) in (5, 6)]
                try:
                    mk = (sname, molecule([read_part(st) for st in h_parts], [read_part(st) for st in d_parts]))
                except (ValueError, TypeError):
                    continue
                clipped = any(
                    isinstance(st[2], (int, float)) and isinstance(st[3], (int, float))
                    and not isinstance(st[2], bool) and not isinstance(st[3], bool)
                    and st[2] >= MIN_DOUBLE_CLIP and st[3] >= MIN_DOUBLE_CLIP
                    for st in h_parts
                )
                mols[mk] = mols.get(mk, False) or clipped
            continue
        st_all = loc.get("clipped_stats_all")
        if isinstance(st_all, (list, tuple)) and len(st_all) == 2:
            ck, cn = st_all
            if isinstance(ck, int) and isinstance(cn, int) and not isinstance(ck, bool) and not isinstance(cn, bool) and cn >= 0:
                has_data = True
                saved_k += ck
                saved_n += cn
    return sum(mols.values()) + saved_k, len(mols) + saved_n, has_data


def locus_max_dmatch(members, donor_chrom=None):
    """Returns `(max_dmatch, has_data)` from `detail` donor parts (or persisted `max_dmatch`)."""
    best = 0
    has_data = False
    for loc in members:
        rows = loc.get("detail")
        if isinstance(rows, (list, tuple)) and rows:
            has_data = True
            for row in rows:
                try:
                    _, _, far, _ = read_row(row)
                except (ValueError, TypeError):
                    continue
                for st in far:
                    if not isinstance(st, (list, tuple)) or len(st) not in (5, 6):
                        continue
                    if donor_chrom and len(st) == 6 and st[5] != donor_chrom:
                        continue
                    a, b = st[0], st[1]
                    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
                        dlen = int(b - a + 1)
                        if dlen > best:
                            best = dlen
            continue
        if donor_chrom:
            dm_by = loc.get("max_dmatch_by_chrom")
            if isinstance(dm_by, dict):
                val = dm_by.get(donor_chrom)
                if isinstance(val, int) and not isinstance(val, bool) and val > 0:
                    has_data = True
                    if val > best:
                        best = val
                continue
            ds = loc.get("donor_spans")
            if isinstance(ds, dict) and donor_chrom not in ds:
                continue
            vir = loc.get("viruses")
            if isinstance(vir, dict) and vir and donor_chrom not in vir:
                continue
            dm = loc.get("max_dmatch")
            if isinstance(dm, int) and not isinstance(dm, bool) and dm > 0:
                if isinstance(ds, dict) and donor_chrom in ds:
                    sp = ds[donor_chrom]
                    if isinstance(sp, (list, tuple)) and len(sp) == 2 and sp[1] >= sp[0] > 0:
                        dm = min(dm, int(sp[1] - sp[0] + 1))
                has_data = True
                if dm > best:
                    best = dm
            continue
        dm = loc.get("max_dmatch")
        if isinstance(dm, int) and not isinstance(dm, bool) and dm > 0:
            has_data = True
            if dm > best:
                best = dm
    return best, has_data


def donor_span_for(transfer, members, contig_name, contig_len=0):
    """Per-contig donor span `[lo, hi]` for `contig_name`, resolving each member locus independently."""
    if not contig_name:
        d = transfer.get("donor")
        return list(d) if isinstance(d, (list, tuple)) and len(d) == 2 else [0, 0]

    def _fits(a, b):
        return a > 0 and b >= a and (contig_len <= 0 or b <= contig_len)

    lo_hi = []
    fallback_lo_hi = []
    for loc in members:
        ds = loc.get("donor_spans")
        if isinstance(ds, dict) and contig_name in ds:
            sp = ds[contig_name]
            if isinstance(sp, (list, tuple)) and len(sp) == 2 and _fits(int(sp[0]), int(sp[1])):
                lo_hi.extend((int(sp[0]), int(sp[1])))
                continue
        v = loc.get("viruses") or {}
        top_v = (next(iter(v), None) if len(v) == 1 else None) if v else contig_name
        rows = loc.get("detail")
        if isinstance(rows, (list, tuple)) and rows:
            loc_coords = []
            for row in rows:
                try:
                    _, _, far, _ = read_row(row)
                except (ValueError, TypeError):
                    continue
                for st in far:
                    if not isinstance(st, (list, tuple)) or len(st) not in (5, 6):
                        continue
                    if len(st) == 6:
                        if st[5] != contig_name:
                            continue
                    elif top_v != contig_name:
                        continue
                    if isinstance(st[0], (int, float)) and isinstance(st[1], (int, float)):
                        a, b = int(st[0]), int(st[1])
                        if _fits(a, b):
                            loc_coords.extend((a, b))
            if loc_coords:
                lo_hi.extend((min(loc_coords), max(loc_coords)))
                continue
        sp = loc.get("donor")
        if isinstance(sp, (list, tuple)) and len(sp) == 2 and _fits(int(sp[0]), int(sp[1])):
            if len(v) == 1 and contig_name in v:
                lo_hi.extend((int(sp[0]), int(sp[1])))
            elif not v or contig_name in v:
                fallback_lo_hi.extend((int(sp[0]), int(sp[1])))
    if lo_hi:
        return [min(lo_hi), max(lo_hi)]
    if fallback_lo_hi:
        return [min(fallback_lo_hi), max(fallback_lo_hi)]
    bp_coords = [
        int(j["donor"]) for j in (transfer.get("joins") or ())
        if isinstance(j, dict) and (j.get("donor_chrom") or transfer.get("virus")) == contig_name
        and isinstance(j.get("donor"), (int, float)) and not isinstance(j.get("donor"), bool)
        and _fits(int(j["donor"]), int(j["donor"]))
    ]
    if bp_coords:
        return [min(bp_coords), max(bp_coords)]
    d = transfer.get("donor")
    if isinstance(d, (list, tuple)) and len(d) == 2 and _fits(int(d[0]), int(d[1])):
        return [int(d[0]), int(d[1])]
    return [0, 0]


def has_gen_masked_patch(joins, start, stop, ep, mol_clip_frac=0.0, both_flanks_2=False, canonical_scar=False):
    """Generalized host-patch sandwich: exempts `both_flanks_2 ∧ canonical_scar`; catches cut-only & wide inward sandwiches."""
    if both_flanks_2 and canonical_scar:
        return False
    if not (ep == 0 or (ep <= 1 and mol_clip_frac >= 0.40)):
        return False
    if start is None or stop is None:
        return False
    lefts = [j for j in joins if j.get("flank") == "L" and ((j.get("split") or 0) >= 2 or (j.get("clipped") or 0) >= 2)]
    rights = [j for j in joins if j.get("flank") == "R" and ((j.get("split") or 0) >= 2 or (j.get("clipped") or 0) >= 2)]
    for left in lefts:
        for right in rights:
            ldc, rdc = left.get("donor_chrom"), right.get("donor_chrom")
            if ldc and rdc and ldc != rdc:
                continue
            gap = left["recipient"] - right["recipient"]
            if 0 < gap <= 150 and start >= right["recipient"] - 60 and stop <= left["recipient"] + 60:
                return True
    return False


def _is_control_sample_meta(sample):
    if not isinstance(sample, dict):
        return False
    sg = sample.get("sample_group") or ""
    if sg in ("control_cell_line", "control_primary"):
        return True
    if sample.get("control"):
        return True
    if str(sample.get("wave") or "").strip().lower() == "wave 0":
        return True
    text = f"{sample.get('study_title') or ''} {sample.get('sample_title') or ''} {sample.get('tissue') or ''} {sample.get('cell_line') or ''} {sample.get('notes') or ''}"
    return bool(_CELL_LINE_RE.search(text))


def _donor_weak_info(members, contig_name, strong, screen_weak=None, ep=0, exempt=False):
    """Sample-local weak-donor check returning `(is_weak_only, weak_unverified, fail_samples)`.

    Per supporting sample: fails if `(reads >= 50 and reads / max(1, strong) > 10)` OR `(strong == 0 and reads >= 10 and ep < 5)`.
    Excludes transfer iff ALL observed supporting samples fail (when `not exempt`).
    """
    if exempt or not contig_name:
        return False, False, []
    samps = sorted({m.get("sample") for m in members if m.get("sample")})
    if not samps:
        return False, False, []
    checked = 0
    failed = []
    missing = 0
    for sn in samps:
        s_strong = (strong or {}).get(sn) or {}
        sw_map = (screen_weak or {}).get(sn) or {}
        if contig_name in sw_map:
            r_strong, r_weak = sw_map[contig_name]
            r_total = r_strong + r_weak
            checked += 1
        elif contig_name in s_strong:
            r_strong = s_strong[contig_name]
            r_total = r_strong
            checked += 1
        else:
            missing += 1
            continue
        if (r_total >= 50 and r_total / max(1, r_strong) > 10.0) or (r_strong == 0 and r_total >= 10 and ep < 5):
            failed.append(sn)
    if checked == 0:
        return False, bool(missing > 0), []
    all_fail = len(failed) == checked
    return all_fail, bool(missing > 0 and not all_fail), failed


def _donor_absent_v4(members, contig_name, strong, calling):
    """Unified smooth conditional binomial `donor_absent` with `DONOR_MARGIN = 2` floor."""
    if not strong or not contig_name:
        return []
    found = Counter()
    for each in members:
        found[each["sample"]] += each.get("viruses", {}).get(contig_name, 0)
    out = []
    for sample, fr in found.items():
        reads = (strong.get(sample) or {}).get(contig_name)
        if reads is None:
            continue
        min_fr = max(6, DONOR_MARGIN * reads + 1)
        if fr >= min_fr and binom_sf(fr, fr + reads, _DONOR_ABSENT_P0) < 0.05:
            out.append((sample, fr, reads))
    return sorted(out, key=lambda each: (each[2] - each[1], each[0]))


def _origin_tag_of(transfer, contig, contig_kind, sample_meta=None, strong=None, screen_weak=None):
    """Exact 7-class priority donor-origin metadata (tooltip & CSV only; non-blocking)."""
    if transfer.get("lab_tool_risk") or transfer.get("is_vector"):
        return "lab_tool"
    cname = transfer.get("virus") or ""
    clabel = (contig or {}).get("label") or ""
    info = (contig or {}).get("info") or {}
    if any(_DIETARY_MT_RE.search(s) for s in (cname, clabel, str(info.get("Organism") or ""), str(info.get("sub_kind") or "")) if s):
        return "dietary_mt"
    if contig_kind == "virus":
        clen = int((contig or {}).get("length") or 0)
        if clen > 0:
            for sn in transfer.get("samples") or ():
                s_val = ((strong or {}).get(sn) or {}).get(cname)
                if s_val is None and screen_weak and sn in screen_weak and cname in screen_weak[sn]:
                    s_val = screen_weak[sn][cname][0]
                if not s_val:
                    continue
                s_obj = (sample_meta or {}).get(sn) or {}
                L = sample_read_len(s_obj)
                viral_cov = (s_val * L) / clen
                hcov = sample_host_cov(s_obj, L)
                if viral_cov >= 50.0 or (hcov > 0.0 and (viral_cov / hcov) >= 3.0):
                    return "viral_episome_risk"
        return "viral_provirus"
    if contig_kind in ("bacterial_mge", "bacterial_te", "transposon"):
        return "bacterial_mge"
    if contig_kind == "foreign_euk_te":
        return "foreign_euk_te"
    return "other"


def ev_grade_of(point, bp_fr, bp_sp, ep, both_flanks_2, calling, *, canonical_scar=False,
                is_assembled=False, contig_unverified=False, lr_rep=False, lr_1mol=False,
                mol_clip_frac=0.0, gen_masked_patch=False, clipped_mates_any=False,
                te_internal_fragment=False, left_right_gap=None):
    """Axis 1: strictly physical, label-blind, compartment-blind, noise-model-blind grade (`P1..P4`, `ev_sub`, `proof_gap`)."""
    many = calling.high_fragments if calling else 5
    some = calling.confident_split if calling else 3
    pairs_only_min = some + 2
    proven_35 = proven(point)
    reach = reach_of(point) if resolved(point) else None
    mh_val = (point or {}).get("microhomology")
    mh_num = mh_val if isinstance(mh_val, (int, float)) and not isinstance(mh_val, bool) else 0.0
    # P1a: Canonical TE / LTR scar (short reads, or >=2 spanning long reads that also show it)
    if (lr_rep and canonical_scar) or (not is_assembled and proven_35 and both_flanks_2 and bp_fr >= some and ep >= 1 and canonical_scar):
        return "P1", "P1a", ""
    # P1b (long reads): >=2 spanning single molecules without a canonical scar
    if lr_rep:
        return "P1", "P1b", ""
    # P1b: Clean NHEJ break-capture architecture
    nhej_gap_ok = (left_right_gap is not None and left_right_gap <= 100) or ep >= 5
    nhej_frag_ok = (not te_internal_fragment) or ep >= 10
    if (
        not is_assembled and proven_35 and both_flanks_2 and bp_fr >= some and ep >= 2
        and mh_num <= 10 and not gen_masked_patch and not clipped_mates_any
        and mol_clip_frac < 0.20 and nhej_gap_ok and nhej_frag_ok
    ):
        return "P1", "P1b", ""
    # P2: Strong
    if lr_1mol or (not is_assembled and proven_35 and (
        (both_flanks_2 and bp_fr >= some and ep >= 1)
        or (bp_fr >= many and bp_sp >= 2 and ep >= 2)
    )):
        return "P2", "P2", ""
    # P3: Moderate (includes low-VAF somatic 2 splits + 1 pair — purely physical!)
    if (
        (proven_35 and bp_fr >= some and bp_sp >= 2)
        or (proven_35 and bp_fr >= 2 and bp_sp >= 2 and ep >= 1)
        or ep >= pairs_only_min
        or (is_assembled and not contig_unverified)
    ):
        return "P3", "P3", ""
    # P4: Low — record exact physical proof gap
    if not resolved(point):
        gap = f"unresolved_ep{ep}_of_{pairs_only_min}"
    elif reach is not None and reach[0] < MIN_REACH:
        gap = f"overhang_{bases(reach[0])}_of_{MIN_REACH}"
    elif reach is not None and reach[1] < MIN_CLEAR:
        gap = f"clear_{bases(reach[1])}_of_{MIN_CLEAR}"
    elif bp_sp < 2:
        gap = f"split_{bp_sp}_of_2"
    else:
        gap = f"frags_{bp_fr}_of_{some}"
    return "P4", "P4", gap


def eval_disp(ev_grade, flags, *, ignore_neg_ctrl=False):
    """Axis 2: strict 7-level MECE automated disposition from boolean reason dict (zero manual review!)."""
    # 1. Control
    r = []
    if not ignore_neg_ctrl and flags.get("negative_control"):
        r.append("negative_control")
    for k in ("lab_vector", "index_hop_veto", "kitome_demoted"):
        if flags.get(k):
            r.append(k)
    if r:
        return "control", r
    # 2. Compartment (organellar / endogenous — precedes Artifact)
    for k in ("chrM_self", "germline_numt", "somatic_mtdna_transfer", "chrEBV", "shared_te_inside"):
        if flags.get(k):
            r.append(k)
    if r:
        return "compartment", r
    # 3. Artifact
    for k in (
        "chimera_dup", "contig_unverified", "donor_weak_only", "gen_masked_patch",
        "clipped_mates_any", "short_n_donor", "long_homology_cap", "cross_study_poly",
        "short_overhang_sub28",
    ):
        if flags.get(k):
            r.append(k)
    if r:
        return "artifact", r
    # 4. Compartment (unplaced contigs — after Artifact so weak chrUn junk goes to Artifact)
    if flags.get("unplaced_alt"):
        return "compartment", ["unplaced_alt"]
    # 5. Ambiguous
    for k in ("low_uniqueness", "short_donor_footprint", "donor_absent"):
        if flags.get(k):
            r.append(k)
    if r:
        return "ambiguous", r
    # 6. Sub-threshold (clean P4 ALWAYS routes here — Pass · P4 == 0!)
    if ev_grade == "P4":
        r.append("unproven_sparse")
    for k in ("within_chance", "near_overhang_28_34", "short_mates"):
        if flags.get(k):
            r.append(k)
    if r:
        return "sub_threshold", r
    # 7. Pass (strictly P1-P3!)
    return "pass", []


def pairs_in(rows, low, high):
    """From the stored rows of a place: (the molecules of its uniquely placed pairs with one mate on each genome, those of them that count).

    A pair counts if a human match of MIN_MATE bases or more touches low..high and its donor mate matches as many. A row is read as `loci.detail` lays it out;
    one that is not raises ValueError, TypeError or IndexError.
    """
    shown, counting = set(), set()
    for row in rows:
        kind, near, far, flags = read_row(row)
        if kind != PAIR_KIND or not flags & UNIQUE:
            continue
        near, far = [read_part(each) for each in near], [read_part(each) for each in far]
        found = molecule(near, far)
        shown.add(found)
        if longest(near, low, high) >= MIN_MATE and longest(far) >= MIN_MATE:
            counting.add(found)
    return shown, counting


def clipped_counts(members):
    """Returns (clipped, total) across uniquely placed `1Md_1Mr` human parts from `detail` or persisted `clipped_stats`."""
    total = clipped = 0
    for locus in members:
        rows = locus.get("detail")
        if isinstance(rows, (list, tuple)) and rows:
            for row in rows:
                try:
                    kind, near, _, flags = read_row(row)
                except (ValueError, TypeError):
                    continue
                if not isinstance(flags, int) or isinstance(flags, bool) or kind != PAIR_KIND or not flags & UNIQUE:
                    continue
                for stored in near:
                    if not isinstance(stored, (list, tuple)) or len(stored) not in (5, 6):
                        continue
                    before, after = stored[2], stored[3]
                    if isinstance(before, bool) or isinstance(after, bool) or not isinstance(before, (int, float)) or not isinstance(after, (int, float)):
                        continue
                    total += 1
                    if before >= MIN_DOUBLE_CLIP and after >= MIN_DOUBLE_CLIP:
                        clipped += 1
            continue
        stats = locus.get("clipped_stats")
        if isinstance(stats, (list, tuple)) and len(stats) == 2:
            c_val, t_val = stats
            if isinstance(c_val, int) and isinstance(t_val, int) and not isinstance(c_val, bool) and not isinstance(t_val, bool):
                clipped += c_val
                total += t_val
    return clipped, total


def clipped_island(members):
    """Whether most human-side matches of uniquely placed pairs in `detail` are clipped on both ends (>= MIN_DOUBLE_CLIP)."""
    clipped, total = clipped_counts(members)
    if total > 0:
        return total >= 3 and clipped >= 0.5 * total
    return any(bool(locus.get("clipped_mates")) for locus in members)


def real_pairs(members):
    """How many of the pairs with one mate on each genome that some loci count are shown, by their stored reads, to be pairs at their place.

    A pair is placed in a locus by a match of the human genome, and the match that places it is not always its human mate: a read of a donor that
    is in the sample in hundreds of thousands of copies carries, about one time in five (a random-sequence estimate), a stretch of 21 bases that is found
    somewhere in the human genome by chance, and the pair is then counted there although its human mate lies elsewhere (30 bases, what a mate must match
    to count as on a genome: one read in 1.5 million). So a pair counts only if a human match of MIN_MATE bases or more lies in the locus (or within MARGIN bases of
    it) and its donor mate matches as many (a locus narrower than that holds none, and needs no reads to say so), and copies of one molecule count once (see `molecule`).

    A stored row that also carries a junction (flag JUNCTION) counts like any other: the engine left such a pair out of `discordant` where its junction lies in
    the place, and the stored row cannot say where the junction lies, but leaving these rows out would leave a deep place, whose rows are mostly junction rows (split
    reads are stored first), with no pairs to show, and the count is never more than the engine's own (`discordant`) for the place.

    Only the stored reads can be looked at (at most the 600 that a scan stores for a place, split reads first): the count is a lower bound where a place filled them.
    A locus whose reads were not kept, or whose rows are not laid out as `loci.detail` lays them out, counts as the engine counted it. Returns {"pairs": how many
    count, or None when no place could be looked at, "stored": how many of the pairs were looked at, "total": the pairs the engine counted}.
    """
    counted = unchecked = total = looked = stored = 0
    for locus in members:
        found = locus["discordant"]
        total += found
        if not found:
            continue
        if "counted_pairs_exact" in locus:
            looked += 1
            counted += min(found, int(locus["counted_pairs_exact"]))
            stored += found
            continue
        if locus["stop"] - locus["start"] + 1 < MIN_MATE:
            looked += 1
            stored += found
            continue
        if not locus.get("detail"):
            unchecked += found
            continue
        try:
            shown, counting = pairs_in(locus["detail"], locus["start"] - MARGIN, locus["stop"] + MARGIN)
        except (ValueError, TypeError, IndexError):  # not rows as `loci.detail` writes them: nothing can be said of this place
            unchecked += found
            continue
        looked += 1
        counted += min(found, len(counting))
        stored += min(found, len(shown))
    return {"pairs": counted + unchecked if looked else None, "stored": stored + unchecked, "total": total}


def pairs_matter(transfer, calling, both_flanks_2=None, canonical_scar=False):
    """Whether counting only the pairs that `real_pairs` shows to count gives the transfer a lower tier than counting every pair would."""
    if "counted_pairs" not in transfer:
        return False
    point = transfer["breakpoint"]
    if both_flanks_2 is None:
        both_flanks_2 = has_both_flanks(transfer.get("joins") or [], transfer.get("start"), transfer.get("stop"), min_split=2)
    is_asm = transfer.get("source") == "assembled"
    unv = bool(transfer.get("contig_unverified"))
    with_all = tier_of(point, transfer["discordant"], both_flanks_2, calling, pairs=None, floor=True,
                       canonical_scar=canonical_scar, is_assembled=is_asm, contig_unverified=unv)
    with_real = tier_of(point, transfer["discordant"], both_flanks_2, calling, pairs=transfer["counted_pairs"], floor=True,
                        canonical_scar=canonical_scar, is_assembled=is_asm, contig_unverified=unv)
    return with_all < with_real


def donor_control(members, contig, strong, calling):
    """The samples of a place in which the donor is not there: [(sample, fragments of the place, reads that match the donor well)], the widest gap first.

    Every fragment of an insertion has a read with some of the donor in it, and all but those with fewer than 30 bases of it are counted among `strong`, the reads
    that match a donor sequence over 30 bases or more. So a sample that holds an insertion has about as many such reads as the place has fragments, or more: simulated
    insertions of 30 to 60 bases give 1.1 to 1.3 fragments for each such read, longer ones fewer, and the sure calls of a real run 0.27 at most. A sample with more than
    DONOR_MARGIN times as many fragments of the donor at the place as it has such reads cannot hold that insertion: what the place shows there comes from the
    recipient and a short stretch of the donor that it resembles, and the same reads in the other samples prove no more. `strong` is {sample: {donor sequence: reads}};
    without it, or for a sample or a sequence it does not list, nothing is known and nothing is said. A sample needs `calling.confident_split` fragments for this:
    a stray one or two are what chance gives.

    One donor sequence is judged in every sample: `contig`, the one that most of the fragments of the place match (`virus`), which is not always the sequence of the join
    (`breakpoint.donor_chrom`, 58 of the 16,691 places of the 32-genome run) and not always the one that a sample's own fragments there mostly match. Judging each sample
    by its own sequence would have lowered one more call of that run, and judging the join's sequence another, neither a known real one; neither was adopted, to
    keep the answer and to keep a stray sample from vetoing a call by a sequence that is not the call's (`docs/results-format.md`, "The checks of the first two tiers").
    """
    if not strong or not contig:
        return []
    found = Counter()
    for each in members:
        found[each["sample"]] += each.get("viruses", {}).get(contig, 0)
    out = []
    for sample, fragments in found.items():
        reads = (strong.get(sample) or {}).get(contig)
        if reads is not None and fragments >= calling.confident_split and fragments > DONOR_MARGIN * reads:
            out.append((sample, fragments, reads))
    return sorted(out, key=lambda each: (each[2] - each[1], each[0]))


def _bio_donor_for(sname, sample_meta=None):
    if sample_meta and sname in sample_meta:
        return biological_donor_id(sample_meta[sname])
    return sname


def _is_sample_index_hopped(sname, point, frags, chrom, default_donor, calling, study_joins, sample_studies=None, sample_meta=None, points=None):
    if not study_joins:
        return False
    if points is not None:
        candidates = [p for p in points if resolved(p)]
    elif isinstance(point, (list, tuple)):
        candidates = [p for p in point if resolved(p)]
    elif resolved(point):
        candidates = [point]
    else:
        return False
    if not candidates:
        return False
    st = (sample_studies or {}).get(sname) or sname
    inst = ((sample_meta or {}).get(sname) or {}).get("instrument") or ((sample_meta or {}).get(sname) or {}).get("sequencer") or ""
    tol = calling.tolerance
    thresh = max(10, 10 * max(1, frags))
    bd = _bio_donor_for(sname, sample_meta)
    for cand in candidates:
        dc = cand.get("donor_chrom") or default_donor or ""
        if inst:
            exact = study_joins.get((st, inst, dc, chrom))
            unk = study_joins.get((st, "", dc, chrom))
            entries = (exact + unk) if (exact and unk) else (exact or unk)
        else:
            entries = study_joins.get((st, "*", dc, chrom)) or study_joins.get((st, "", dc, chrom))
        if not entries:
            continue
        pos = cand["recipient"]
        near = [e for e in entries if abs(e[0] - pos) <= tol]
        if not near:
            continue
        max_cnt = max(e[3] for e in near)
        if max_cnt < thresh:
            continue
        # Distinct biological donors independently showing high support (not >=10x below max)
        high_donors = {e[2] for e in near if e[3] >= 10 and e[3] * 10 > max_cnt}
        if len(high_donors) == 1 and any(e[2] != bd and e[3] >= thresh for e in near):
            return True
    return False


def per_sample(members, calling, noise=None, absent=(), hard_blocked=False, contig=None,
               is_assembled=False, contig_unverified=False, lr_rep=False, lr_1mol=False,
               saved_dedup=None, was_clipped_mates=False, study_joins=None, sample_studies=None,
               sample_meta=None, chrom="", default_donor="", strong=None, screen_weak=None):
    """One row for each sample that has loci in a transfer, with the MECE 5-tier classification of its own evidence."""
    rows = {}
    for locus in members:
        row = rows.setdefault(locus["sample"], {
            "sample": locus["sample"], "locus": locus["key"], "reads": 0, "fragments": 0, "split": 0, "discordant": 0,
            "score": 0.0, "confidence": "low", "points": [], "best": -1.0, "unique": 0})
        for key in ("reads", "fragments", "split", "discordant"):
            row[key] += locus[key]
        row["unique"] += locus.get("unique", locus["fragments"])
        row["score"] += locus["score"]
        row["points"].extend(locus["breakpoints"])
        row["confidence"] = max(row["confidence"], locus["confidence"], key=CONFIDENCE.get)
        if locus["score"] > row["best"]:
            row["locus"], row["best"] = locus["key"], locus["score"]
    found = []
    single_sample = len(rows) == 1
    for row in rows.values():
        row.pop("points")
        row.pop("best")
        row.pop("unique")
        sample_loci = [locus for locus in members if locus["sample"] == row["sample"]]
        counts = dedup_sample_counts(sample_loci, saved_dedup=saved_dedup)
        for key in ("reads", "fragments", "split", "discordant"):
            row[key] = counts[key]
        unique = counts["unique"]
        points = pool_breakpoints(sample_loci, calling.tolerance)
        point = best_join(points, calling)
        row["breakpoint"] = (
            {"recipient": point["recipient"], "donor": point.get("donor"),
             **({"donor_chrom": point["donor_chrom"]} if point.get("donor_chrom") else {})}
            if point else None
        )
        sample_start = min(locus["start"] for locus in sample_loci)
        sample_stop = max(locus["stop"] for locus in sample_loci)
        sample_hopped = _is_sample_index_hopped(
            row["sample"], point, row["fragments"],
            chrom or sample_loci[0].get("chr") or "",
            default_donor or (contig or {}).get("name") or "",
            calling, study_joins, sample_studies=sample_studies, sample_meta=sample_meta,
            points=points,
        )
        if sample_hopped:
            row["index_hop_veto"] = True
        sample_lr_rep = bool(lr_rep and (single_sample or any(locus.get("long_reads") for locus in sample_loci)))
        sample_lr_1mol = bool(lr_1mol and not sample_hopped and (single_sample or any(locus.get("long_reads") for locus in sample_loci)))
        sample_bf2 = has_both_flanks(points, sample_start, sample_stop, min_split=2)
        s_contig = default_donor or (contig or {}).get("name") or (point or {}).get("donor_chrom") or ""
        sample_fp = fingerprint_transfer({"virus": s_contig, "breakpoint": point, "joins": points}, contig) if (contig and sample_bf2) else None
        sample_canon = has_canonical_scar(points, sample_start, sample_stop, contig=contig, fp=sample_fp, min_split=2) if sample_bf2 else False
        sample_masked = is_masked_patch(points, sample_start, sample_stop, row["discordant"])
        sample_low_uniq = bool(row["fragments"] and unique < 0.5 * row["fragments"])
        s_checked = real_pairs(sample_loci)
        s_ep = row["discordant"] if s_checked["pairs"] is None else min(s_checked["pairs"], row["discordant"])
        s_km, s_nm, s_has_m = clipped_mol_counts(sample_loci)
        s_clip_frac = (s_km / s_nm) if s_has_m and s_nm > 0 else 0.0
        if s_has_m:
            sample_clipped = bool(not (sample_lr_rep or sample_canon) and s_nm >= 3 and s_clip_frac >= 0.55 and binom_sf(s_km, s_nm, 0.20) < 0.01)
        else:
            sample_has_clip = any(each.get("clipped_stats") or each.get("clipped_mates") for each in sample_loci)
            sample_clipped = bool(not resolved(point) and (clipped_island(sample_loci) if sample_has_clip else was_clipped_mates))
        sample_gen_masked = has_gen_masked_patch(
            points, sample_start, sample_stop, s_ep,
            mol_clip_frac=s_clip_frac, both_flanks_2=sample_bf2, canonical_scar=sample_canon,
        )
        s_clen = int((contig or {}).get("length") or 0)
        s_span = donor_span_for({"donor": None, "joins": points, "virus": s_contig}, sample_loci, s_contig, s_clen)
        s_dspan = max(0, s_span[1] - s_span[0] + 1) if (len(s_span) == 2 and s_span[1] >= s_span[0] and s_span[0] > 0) else 0
        s_max_dm, s_has_dm = locus_max_dmatch(sample_loci, donor_chrom=(point or {}).get("donor_chrom") or s_contig)
        if s_ep >= 1:
            s_dspan_lim, s_dm_lim = 80, 60
        else:
            L_s = sample_read_len((sample_meta or {}).get(row["sample"]))
            s_dspan_lim, s_dm_lim = min(80, L_s // 2), min(60, int(0.45 * L_s))
        sample_is_lr = bool(sample_loci) and all(locus.get("source") == "longread" for locus in sample_loci)
        sample_short_donor_fp = bool(
            not sample_bf2 and not (sample_is_lr and s_dspan >= 50)
            and s_clen >= 500 and s_dspan > 0 and s_dspan < s_dspan_lim
            and ((s_has_dm and s_max_dm < s_dm_lim) or (not s_has_dm and s_dspan > 1))
        )
        s_weak_exempt = bool(sample_bf2 or sample_canon or sample_lr_rep)
        sample_donor_weak_only, _, _ = _donor_weak_info(sample_loci, s_contig, strong, screen_weak=screen_weak, ep=s_ep, exempt=s_weak_exempt)
        sample_absent = bool((row["sample"] in absent) and not (sample_lr_rep or sample_lr_1mol))
        sample_blocked = bool(
            hard_blocked or sample_absent or sample_low_uniq or sample_clipped or sample_masked
            or sample_gen_masked or sample_short_donor_fp or sample_donor_weak_only or sample_hopped
        )
        sample_sig = True
        if noise and not (sample_lr_rep or sample_lr_1mol or sample_is_lr):
            raw_sample_e = log10_joint([(row["fragments"], noise["alone"].get(row["sample"], 0))], noise["genome"], noise["reach"])
            row["log10_e"] = round(raw_sample_e, 1)
            sample_sig = raw_sample_e < math.log10(calling.alpha)
        row["tier"] = tier_of(
            point, row["discordant"], sample_bf2, calling,
            pairs=s_checked["pairs"],
            floor=True,
            canonical_scar=sample_canon,
            is_assembled=is_assembled,
            contig_unverified=contig_unverified,
            lr_rep=sample_lr_rep,
            lr_1mol=sample_lr_1mol,
            hard_blocked=sample_blocked,
            significant=sample_sig,
        )
        row["score"] = round(row["score"], 1)
        found.append(row)
    return sorted(found, key=lambda row: (row["tier"], -row["fragments"], row["sample"]))


def explain(transfer, total, donor, noise=None, labels=None, calling=None, checked=None, control=(), both_flanks_2=None, canonical_scar=False):
    """Short reasons for a transfer's tier, strongest first. `labels` says what to call each of the donor's sequences, and `donor` what to call one that it does not name.

    The sentences about the join name the join's own donor sequence (`breakpoint.donor_chrom`), which can differ from the sequence that most of the fragments of the
    place match (`virus`); the sentence about the samples that lack the donor names the one that `donor_control` looked at, which is that second one.
    """
    point, why = transfer["breakpoint"], []
    named = labels or {}
    def _label(key):
        if not key:
            return donor
        if key in named:
            return named[key]
        bare = key
        for pfx in _ADDON_PREFIXES:
            if bare.startswith(pfx):
                bare = bare[len(pfx):]
                break
        if bare == key and bare.startswith("SENTINEL_") and "|" in bare:
            bare = bare.split("|", 1)[1]
        if bare in named:
            return named[bare]
        if bare != key or named:
            return bare
        return donor

    joined = _label((point or {}).get("donor_chrom") or transfer.get("virus"))
    checked_donor = _label(transfer.get("virus"))
    if point:
        place = f"{transfer['chr']}:{point['recipient']:,}"
        if transfer["resolved"]:
            text = f"{plural(point['split'], 'fragment')} with a split read join {place} to {joined}:{point['donor']:,}"
            if point["fragments"] > point["split"]:
                text += f"; {point['fragments']:,} fragments in all end at that base"
            if not proven(point):
                weak, clear = reach_of(point)
                side = f"the {joined}" if point["reach"][1] == min(point["reach"]) else "the recipient"
                if weak < MIN_REACH:
                    text += f", but no read runs more than {bases(weak)} bases into {side} ({MIN_REACH} are needed for the join to count as read through)"
                else:
                    text += (f", but the two genomes share {bases(weak - clear)} bases there, so the longest read that only one genome explains runs {bases(clear)} bases into "
                             f"{side} ({MIN_CLEAR} are needed for the join to count as read through)")
            why.append(text)
        else:
            why.append(f"{plural(point['fragments'], 'fragment')} end at {place}, but no read runs on into the {joined} to say where")
    if transfer["discordant"]:
        text = f"{plural(transfer['discordant'], 'read pair')} with one mate on each genome"
        if calling and pairs_matter(transfer, calling, both_flanks_2=both_flanks_2, canonical_scar=canonical_scar):
            counted, stored = transfer["counted_pairs"], checked["stored"] if checked else transfer["discordant"]
            note = "" if stored >= transfer["discordant"] else " (none of their reads are stored)" if not stored else f" (the reads of {stored:,} are stored)"
            text += (f", but {'only ' + format(counted, ',') if counted else 'none'} can be shown to count{note}: a pair counts when its stored reads show a human mate "
                     f"of {MIN_MATE} or more bases at this place (a stretch of 21 bases is found in the genome by chance), and copies of one molecule count once")
        why.append(text)
    if transfer["both_flanks"]:
        why.append("both ends of the insertion were found")
    if transfer["n_samples"] > 1:
        n_studies = transfer.get("n_studies")
        if n_studies and n_studies < transfer["n_samples"]:
            why.append(f"seen in {transfer['n_samples']} of {total} samples ({n_studies:,} {'study' if n_studies == 1 else 'studies'})")
        else:
            why.append(f"seen in {transfer['n_samples']} of {total} samples")
    if control:
        sample, fragments, reads = control[0]
        said = "no read that matches" if not reads else f"{plural(reads, 'read')} that {'matches' if reads == 1 else 'match'}"
        more = f" ({plural(len(control) - 1, 'other sample')} too)" if len(control) > 1 else ""
        why.append(f"{sample} has {said} the {checked_donor} well, yet {plural(fragments, 'fragment')} here match it{more}: a sample cannot hold an insertion of a donor "
                   "it does not have, so this place does not show one")
    if noise and transfer.get("tier") != 5 and transfer.get("disposition", "pass") in ("pass", "sub_threshold") and "log10_e" in transfer:
        # Show chance sentence for pass & clean Tier-4 sub-threshold calls; suppress on blocked/tier-5 calls.
        why.append(f"unrelated fragments would pile up like this {chance_words(transfer['log10_e'])}")
    return why


def warn(transfer, members, calling=None, control=(), contig_kind="", both_flanks_2=None, canonical_scar=False,
         shared_te_inside=False, numt_genes=(), donor_label="", contig=None):
    """Cautions for a reader, as [{code, text}]."""
    flags, point = [], transfer["breakpoint"]
    if not transfer["resolved"]:
        span = transfer["stop"] - transfer["start"] + 1
        flags.append({"code": "unresolved", "text": f"The exact join is not read through, so the position is known only "
                                                    f"to within about {span:,} bases."})
    if point and point["fragments"] == 1:
        flags.append({"code": "single_fragment", "text": "The best join rests on a single fragment."})
    if resolved(point) and not proven(point):
        weak, clear = reach_of(point)
        if weak < MIN_REACH:
            text = (f"No read runs further than {bases(weak)} bases into one of the two genomes at this join (a real junction has reads that reach {MIN_REACH} or more "
                    "on both sides), however many reads there are, so the join is not counted as read through: the same few bases match here by chance, or by resemblance.")
        else:
            text = (f"The two genomes share {bases(weak - clear)} bases at this join, so the longest read that only one genome explains runs {bases(clear)} bases into one of them "
                    f"({MIN_CLEAR} or more are needed), and the join is not counted as read through: a read cannot say where one genome stops and the other starts.")
        flags.append({"code": "short_overhang", "text": text})
    if calling and pairs_matter(transfer, calling, both_flanks_2=both_flanks_2, canonical_scar=canonical_scar):
        flags.append({"code": "short_mates", "text": f"Too few of the read pairs here can be shown to count: a pair counts when its stored reads show a human mate of {MIN_MATE} or more "
                                                     "bases at this place (a stretch of 21 bases is found in the genome by chance, and then the mate that makes it a pair lies "
                                                     "elsewhere), and copies of one molecule count once."})
    if control:
        sample, fragments, reads = control[0]
        flags.append({"code": "donor_absent", "text": f"{plural(len(control), 'sample')} {'has' if len(control) == 1 else 'have'} more than {'twice' if DONOR_MARGIN == 2 else f'{DONOR_MARGIN} times'} "
                                                      f"as many fragments of the donor here as reads that match it well (for example {sample}: {plural(fragments, 'fragment')}, {plural(reads, 'read')}). "
                                                      "A sample cannot hold an insertion of a donor it does not have, so a place that gives donor-like reads there does not show one."})
    if proven(point) and not transfer["both_flanks"]:
        flags.append({"code": "one_sided", "text": "Only one end of the insertion was found."})
    if transfer["fragments"] and transfer["reads"] > 4 * transfer["fragments"]:
        flags.append({"code": "duplicates", "text": f"{transfer['reads']:,} reads come from {transfer['fragments']:,} "
                                                    "fragments: many are copies of the same molecules."})
    if not transfer.get("significant", True):
        flags.append({"code": "could_be_chance", "text": "This many fragments is within what chance gives in a sample with this "
                                                         "much stray donor DNA."})
    by_samp = {}
    for each in members:
        by_samp.setdefault(each["sample"], []).append(each)
    unique = sum(dedup_sample_counts(sl, saved_dedup=transfer.get("detail_dedup"))["unique"] for sl in by_samp.values())
    if transfer["fragments"] and unique < 0.5 * transfer["fragments"]:
        flags.append({"code": "low_uniqueness", "text": "Most of the reads could belong to more than one place."})
    if transfer.get("shared_end"):
        flags.append({"code": "shared_donor_end", "text": f"The same donor base ({transfer['shared_end']['donor']:,}) is joined to {transfer['shared_end']['places']} other places of the "
                                                          "genome in this sample: a stretch at the end of the donor that matches the genome in many places gives this, "
                                                          "and so does an insertion that was copied (check that the reads run well into both genomes)."})
    joins = Counter((row["breakpoint"].get("donor_chrom") or transfer.get("virus"), row["breakpoint"]["recipient"], row["breakpoint"]["donor"])
                    for row in transfer["by_sample"]
                    if row["breakpoint"] and row["breakpoint"]["donor"] is not None)
    if joins and joins.most_common(1)[0][1] > 1:
        flags.append({"code": "shared_junction", "text": "The same join, to the base, shows in several samples: check for "
                                                         "a shared origin or contamination."})
    if MITOCHONDRIAL.match(transfer["chr"]):
        flags.append({"code": "mitochondrial", "text": "Lies on the mitochondrial genome (chrM/MT), not the nuclear genome; mitochondrial DNA cross-maps to many viruses and transposons."})
    if UNPLACED_CONTIG.search(transfer["chr"]):
        flags.append({"code": "unplaced_contig", "text": "Lies on an unplaced, alternate, or decoy contig rather than a primary nuclear chromosome."})
    if transfer.get("is_vector"):
        if _is_vector_contig(contig, contig_kind):
            vec_text = "Matches a lab vector or plasmid-backbone decoy sequence (engineered construct or plasmid carry-over, not a natural cross-species transfer)."
        else:
            vec_text = "Internal break in a lab-vector/plasmid-backbone element (not at its TIR terminus): characteristic of plasmid carry-over or engineered construct rather than active transposition."
        flags.append({"code": "lab_vector", "text": vec_text})
    if transfer.get("masked_patch"):
        flags.append({"code": "masked_patch", "text": "Reads span only a short host segment enclosed by donor matches with no flanking host pairs: hallmark of a masked repeat patch inside the donor rather than an insertion."})
    if transfer.get("short_n_donor"):
        flags.append({"code": "short_n_donor", "text": "Donor reference is a short N-heavy fragment (<500 bp with >=25% N or <150 non-N bases): prone to cross-mapping near endogenous repeats."})
    if transfer.get("clipped_mates"):
        flags.append({"code": "clipped_mates", "text": "Most human-side matches of these unresolved pairs are clipped on both ends (an embedded short match inside foreign/bacterial reads, not a full human mate)."})
    if transfer["both_flanks"] and any(each.get("diversity", {}).get("strand_biased") for each in members):
        flags.append({"code": "strand_bias", "text": "Strong strand imbalance among distinct human-side fragments (two-sided binomial p < 0.001): check for alignment or library bias."})
    hr = transfer.get("human_repeat")
    if hr and (contig_kind in ("shared_te", "bacterial_te") or shared_te_inside):
        where_text = "inside" if hr.get("inside") else f"within {hr['distance']:,} bp of"
        flags.append({"code": "known_human_te_site", "text": f"Breakpoint lies {where_text} a known human reference transposon ({hr.get('family')}: {hr.get('name')}): verify this is a bacterial insertion and not an endogenous human repeat."})
    if transfer.get("is_control"):
        flags.append({"code": "negative_control", "text": "Matches a negative-control element (extremophile archaea, synthetic decoy, or non-human TE): expected absent from human DNA; indicates cross-mapping or contamination."})
    if transfer.get("numt_paralog"):
        hit_str = ", ".join(numt_genes) if numt_genes else "human NUMT pseudogene"
        d_str = donor_label or transfer.get("virus") or "mtDNA"
        flags.append({"code": "numt_paralog", "text": f"Mitochondrial donor ({d_str}) aligns to a known human nuclear mitochondrial pseudogene ({hit_str}): cross-mapping to an endogenous NUMT rather than a de novo transfer."})
    if transfer.get("index_hop_veto"):
        flags.append({"code": "index_hop_veto", "text": "Identical join appears in another sample from the same study at >=10x higher fragment count: likely index hopping between multiplexed libraries."})
    if transfer.get("lab_tool_risk"):
        flags.append({"code": "lab_tool_risk", "text": "Common lab transposon tool (piggyBac/Tol2/SleepingBeauty/Minos): verify against engineered vector carry-over."})
    if transfer.get("ch_cancer_driver"):
        flags.append({"code": "ch_cancer_driver", "text": "Falls in a clonal hematopoiesis / myeloid cancer driver gene (excluded from neutral harmless-locus selection test)."})
    if transfer.get("contig_unverified"):
        flags.append({"code": "contig_unverified", "text": "Reference-free assembled contig lacks full support (needs >=5 fragments, both flanks with target coordinates, low-complexity-free consensus >=0.90 agreement, and a strong MMseqs2/BLAST hit or read/long-read support)."})
    if transfer.get("long_homology_cap"):
        flags.append({"code": "long_homology_cap", "text": "Shared microhomology at the join exceeds 20 bp, which exceeds typical MMEJ repair and mimics homologous cross-mapping."})
    if transfer.get("chimera_dup"):
        flags.append({"code": "chimera_dup", "text": "Heavy PCR duplication (>4x reads per fragment) collapsed onto a single human start site."})
    contam = transfer.get("contamination") or []
    if contam:
        unexpected = [h for h in contam if h.get("role") != "expected_flora"]
        if unexpected:
            top_hit = max(unexpected, key=lambda h: h.get("fraction", 0.0))
            flags.append({"code": "organism_background", "text": f"Bulk {top_hit['species']} DNA detected in {len(unexpected)} sample(s) ({top_hit.get('fraction', 0.0)*100:.2f}%): unexpected background species DNA."})
        else:
            top_hit = max(contam, key=lambda h: h.get("fraction", 0.0))
            flags.append({"code": "flora_chimera_risk", "text": f"Expected {top_hit['species']} sample flora detected in {len(contam)} sample(s) ({top_hit.get('fraction', 0.0)*100:.2f}%): elevated chimera risk; verify with single-molecule proof."})
    return flags


_ADDON_PREFIXES = ("V5|", "DFAM_EUK|", "V3|", "V4ADDON|", "VIRAL|")
_MASKED_N_RE = re.compile(r"(\d[\d,]*)\s+bases?\b.*\bmasked\s*\(N\)", re.IGNORECASE)
_SHORT_N_CACHE = None


def _is_vector_contig(contig, kind):
    return kind == "vector" or (
        kind == "negative_control"
        and ((contig or {}).get("info") or {}).get("sub_kind") in ("lab_vector", "sequencing_adapter")
    )


def _screen_v5_short_n_map():
    """Lazily indexes `screen_v5/donors.fa` entries with len < 500 and N > 0 as `{name: (length, n_bases)}`."""
    global _SHORT_N_CACHE
    if _SHORT_N_CACHE is not None:
        return _SHORT_N_CACHE
    found = {}
    fa = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "screen_v5" / "donors.fa"
    if fa.exists():
        name = None
        length = n_bases = 0
        try:
            with fa.open("r", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith(">"):
                        if name is not None and 0 < length < 500 and n_bases > 0:
                            found[name] = (length, n_bases)
                        name = line[1:].strip().split()[0]
                        length = n_bases = 0
                    else:
                        s = line.strip().upper()
                        length += len(s)
                        if length < 500:
                            n_bases += s.count("N")
                if name is not None and 0 < length < 500 and n_bases > 0:
                    found[name] = (length, n_bases)
        except OSError:
            pass
    _SHORT_N_CACHE = found
    return _SHORT_N_CACHE


def _is_short_n_heavy_donor(contig):
    """True for short N-heavy donor fragments (`len < 500` with N>0 and `>=25% N` or `non_N < 150 bp`).
    Preserves long human-masked contigs (`>=500 bp`, e.g. NC_001224.1 `85.8 kb`) and clean 0-N contigs."""
    if not isinstance(contig, dict):
        return False
    seq = contig.get("sequence")
    if isinstance(seq, str) and seq:
        length = len(seq)
        if length >= 500:
            return False
        n_bases = seq.upper().count("N")
    else:
        length = int(contig.get("length") or 0)
        if length <= 0 or length >= 500:
            return False
        n_bases = contig.get("n_bases")
        if not isinstance(n_bases, int) or isinstance(n_bases, bool):
            n_bases = None
            hg = str(((contig.get("info") or {}).get("Human genome")) or "")
            m = _MASKED_N_RE.search(hg)
            if m:
                n_bases = int(m.group(1).replace(",", ""))
            else:
                hit = _screen_v5_short_n_map().get(contig.get("name") or "")
                if hit:
                    length, n_bases = hit
    if not n_bases or n_bases <= 0 or length <= 0 or length >= 500:
        return False
    non_n = length - n_bases
    return (n_bases / length) >= 0.25 or non_n < 150


def _lookup_contig(by_contig, name):
    if not name:
        return None
    hit = by_contig.get(name)
    if hit is not None:
        return hit
    for pfx in _ADDON_PREFIXES:
        if name.startswith(pfx):
            hit = by_contig.get(name[len(pfx):])
            if hit is not None:
                return hit
    return None


def _contig_kind(by_contig, name):
    contig = _lookup_contig(by_contig, name)
    kind = (contig or {}).get("kind") or ""
    if kind:
        return contig, kind
    if not name:
        return None, ""
    raw = name
    for pfx in _ADDON_PREFIXES:
        if raw.startswith(pfx):
            raw = raw[len(pfx):]
            break
    if raw.startswith("gnl|uv|") or name.startswith("SENTINEL_vector|"):
        return contig, "vector"
    if name.startswith("SENTINEL_"):
        return contig, "control"
    if name.startswith("VIRAL|"):
        return contig, "virus"
    if name.startswith("DFAM_EUK|"):
        return contig, "foreign_euk_te"
    return contig, ""


def _supported_assembled_contig(transfer, members=()):
    asm = transfer.get("assembly") or {}
    cls = asm.get("classification") or {}
    if not (
        asm.get("consensus_ok")
        and not asm.get("low_complexity")
        and transfer.get("both_flanks")
        and transfer.get("fragments", 0) >= 5
        and cls.get("status") == "known_match"
    ):
        return False
    has_reads = any(m.get("detail") for m in members)
    has_lr = int((transfer.get("meth") or {}).get("n_span", 0) or 0) >= 2
    if has_reads or has_lr:
        return True
    if cls.get("source") == "mmseqs2" or "bits" in cls or "evalue" in cls:
        aln = cls.get("hits") or cls.get("alnlen") or 0
        bits = cls.get("bits")
        ev = cls.get("evalue")
        return bool(
            aln >= 50
            and bits is not None and bits >= 75.0
            and ev is not None and ev <= 1e-10
        )
    return True


def _unexpected_kitome_hits(transfer):
    return [h for h in (transfer.get("contamination") or ()) if h.get("role") != "expected_flora"]


def _build_screen_weak(sample_meta=None, screen_cells=None):
    """Maps `{sample: {donor: (strong_reads, weak_reads)}}` from `donor_depth` and optional `screen.cells`."""
    out = {}
    for sn, s in (sample_meta or {}).items():
        dd = (s.get("donor_depth") or {}).get("contigs") or ()
        if not dd:
            continue
        m = out.setdefault(sn, {})
        for c in dd:
            cn = c.get("name")
            if not cn:
                continue
            r_all = int(c.get("reads") or 0)
            r_strong = int(c.get("strong", r_all) or 0)
            m[cn] = (r_strong, max(0, r_all - r_strong))
    for cell in screen_cells or ():
        sn, cn = cell.get("sample"), cell.get("donor")
        if sn and cn:
            out.setdefault(sn, {}).setdefault(cn, (int(cell.get("reads") or 0), int(cell.get("weak") or 0)))
    return out


def _cross_study_poly_set(transfers, sample_studies=None, sample_meta=None, tol=10):
    """Returns set of transfer list indices seen across >=3 unrelated non-control studies (±10 bp resolved / overlap unresolved)."""
    if not sample_studies:
        return set()
    non_ctrl_studies = {}
    for i, tr in enumerate(transfers):
        sts = {
            sample_studies[sn]
            for sn in (tr.get("samples") or ())
            if sn in sample_studies and sample_studies[sn] != sn
            and not _is_control_sample_meta((sample_meta or {}).get(sn))
        }
        non_ctrl_studies[i] = sts
    res_buckets = {}
    unres_buckets = {}
    for i, tr in enumerate(transfers):
        sts = non_ctrl_studies[i]
        if not sts:
            continue
        pt = tr.get("breakpoint")
        ch = tr.get("chr") or ""
        if resolved(pt):
            dc = pt.get("donor_chrom") or tr.get("virus") or ""
            ori = pt.get("orientation") or ""
            res_buckets.setdefault((ch, dc, ori), []).append((pt["recipient"], i, sts))
        else:
            dc = tr.get("virus") or ""
            unres_buckets.setdefault((ch, dc), []).append((tr.get("start", 0), tr.get("stop", 0), i, sts))
    poly = {i for i, sts in non_ctrl_studies.items() if len(sts) >= 3}
    for items in res_buckets.values():
        if len(items) < 2:
            continue
        items.sort(key=lambda x: x[0])
        for a in range(len(items)):
            pos_a, idx_a, sts_a = items[a]
            seen = set(sts_a)
            b = a + 1
            while b < len(items) and items[b][0] - pos_a <= tol:
                seen |= items[b][2]
                b += 1
            if len(seen) >= 3:
                for k in range(a, b):
                    poly.add(items[k][1])
    for items in unres_buckets.values():
        if len(items) < 2:
            continue
        items.sort(key=lambda x: x[0])
        for a in range(len(items)):
            s_a, e_a, idx_a, sts_a = items[a]
            seen = set(sts_a)
            group = [idx_a]
            for b in range(a + 1, len(items)):
                s_b, e_b, idx_b, sts_b = items[b]
                if s_b > e_a:
                    break
                seen |= sts_b
                group.append(idx_b)
            if len(seen) >= 3:
                poly.update(group)
    return poly


def rank_transfers(transfers, loci, calling, total, donor, noise=None, labels=None, contigs=None, sample_studies=None,
                   repeats=None, sample_reports=None, sample_meta=None, screen_cells=None, n_done=None):
    """Adds V4 2-axis (`ev_grade`, `disposition`, `origin_tag`) plus guarded `tier` (`legacy_tier`), rank, why & flags."""
    strong = (noise or {}).get("strong")
    screen_weak = _build_screen_weak(sample_meta, screen_cells)
    by_key = {each["key"]: each for each in loci}
    by_contig = {c["name"]: c for c in (contigs or ())}
    n_done_eff = int(n_done) if (isinstance(n_done, int) and n_done > 0) else (
        sum(1 for s in (sample_meta or {}).values() if isinstance(s, dict) and s.get("stage") == "done") or total or 1
    )
    if sample_reports:
        annotate_contamination(transfers, sample_reports, contigs or (), sample_meta=sample_meta)
    for each in transfers:
        joins = each.get("joins") or []
        if joins and (each.get("breakpoint") or {}).get("donor") is None:
            better = best_join(joins, calling)
            if better is not None:
                each["breakpoint"] = better
    ends = Counter((sample, (each["breakpoint"] or {}).get("donor_chrom"), (each["breakpoint"] or {}).get("donor"))
                   for each in transfers if resolved(each["breakpoint"]) for sample in each["samples"])
    # Track per-sample resolved joins per (study, instrument, donor_chrom, chr) for batch-scoped index-hopping veto
    study_joins = {}
    for each in transfers:
        t_members = [by_key[k] for k in each["loci"] if k in by_key]
        t_by_s = {}
        for m in t_members:
            t_by_s.setdefault(m["sample"], []).append(m)
        t_chr = each.get("chr") or ""
        for sname, sl in t_by_s.items():
            pts = pool_breakpoints(sl, calling.tolerance)
            res_pts = [p for p in pts if resolved(p)]
            if not res_pts:
                continue
            st = (sample_studies or {}).get(sname) or sname
            inst = ((sample_meta or {}).get(sname) or {}).get("instrument") or ((sample_meta or {}).get(sname) or {}).get("sequencer") or ""
            bd = _bio_donor_for(sname, sample_meta)
            cnt = dedup_sample_counts(sl, saved_dedup=each.get("detail_dedup"))["fragments"]
            for p in res_pts:
                dc = p.get("donor_chrom") or each.get("virus") or ""
                entry = (p["recipient"], sname, bd, cnt)
                study_joins.setdefault((st, inst, dc, t_chr), []).append(entry)
                study_joins.setdefault((st, "*", dc, t_chr), []).append(entry)
    poly_idxs = _cross_study_poly_set(transfers, sample_studies=sample_studies, sample_meta=sample_meta, tol=10)
    for t_idx, transfer in enumerate(transfers):
        was_clipped_mates = bool(transfer.get("clipped_mates"))
        for stale in ("held", "raw_tier", "counted_pairs", "shared_end", "te_fingerprint", "is_vector", "is_control", "numt_paralog", "human_repeat", "outside_known_human_te", "masked_patch", "clipped_mates",
                      "short_n_donor", "grade", "compartment", "q_mode_dropped", "contig_unverified", "long_homology_cap", "chimera_dup", "kitome_demoted",
                      "mechanism_class", "ch_cancer_driver", "lab_tool_risk", "index_hop_veto",
                      "ev_grade", "ev_sub", "proof_gap", "disposition", "disp_reasons", "origin_tag", "log10_e_cohort", "coh_sig",
                      "clipped_unverified", "weak_unverified", "co_donors", "clipped_mol_stats"):
            transfer.pop(stale, None)
        members = [by_key[key] for key in transfer["loci"]]
        by_samp = {}
        for each in members:
            by_samp.setdefault(each["sample"], []).append(each)
        saved_dedup = transfer.get("detail_dedup")
        s_counts = [dedup_sample_counts(sl, saved_dedup=saved_dedup) for sl in by_samp.values()]
        dedup_frags = sum(c["fragments"] for c in s_counts)
        dedup_uniq = sum(c["unique"] for c in s_counts)
        point_now = transfer["breakpoint"]
        if resolved(point_now):
            places = max(ends[(sample, point_now["donor_chrom"], point_now["donor"])] for sample in transfer["samples"]) - 1
            if places >= 2:
                transfer["shared_end"] = {"donor": point_now["donor"], "places": places}
        point = transfer["breakpoint"]
        transfer["n_samples"] = len(transfer["samples"])
        transfer["n_studies"] = len({(sample_studies or {}).get(s) or s for s in transfer["samples"]})
        transfer["fragments"] = dedup_frags
        transfer["resolved"] = resolved(point)
        transfer["both_flanks"] = has_both_flanks(transfer["joins"], transfer["start"], transfer["stop"])
        transfer["orientation"] = point.get("orientation") if point else None
        orig_virus = transfer.get("virus") or ""
        contig, contig_kind = _contig_kind(by_contig, orig_virus)
        fp = fingerprint_transfer(transfer, contig) if contig else None
        viruses = transfer.get("viruses")
        if not viruses:
            agg = Counter()
            for each in members:
                agg.update(each.get("viruses", {}))
            viruses = dict(agg)
        if by_contig or contig_kind:
            bp_chrom = point.get("donor_chrom") if resolved(point) else None
            bp_contig, bp_kind = _contig_kind(by_contig, bp_chrom)
            contig_is_vec = _is_vector_contig(contig, contig_kind)
            bp_is_vec = _is_vector_contig(bp_contig, bp_kind) or has_plasmid_backbone_markers(bp_contig)
            vec_joins = []
            for j in (transfer.get("joins") or []):
                if resolved(j) and (j.get("split") or 0) >= 2:
                    j_contig, j_kind = _contig_kind(by_contig, j.get("donor_chrom"))
                    if _is_vector_contig(j_contig, j_kind) or has_plasmid_backbone_markers(j_contig):
                        vec_joins.append(j)
            vec_join = max(
                vec_joins,
                key=lambda j: (j.get("donor_chrom") in viruses, j.get("split") or 0, j.get("fragments") or 0),
                default=None,
            )
            tot_votes = sum(viruses.values())
            vec_entries = [(name, cnt) for name, cnt in viruses.items() if _is_vector_contig(*_contig_kind(by_contig, name)) and cnt > 0]
            vec_votes = sum(cnt for _, cnt in vec_entries)
            is_vector = (
                contig_is_vec
                or has_plasmid_backbone_markers(contig)
                or (bp_is_vec and (point.get("split") or 0) >= 2)
                or (vec_join is not None)
                or (tot_votes > 0 and vec_votes >= 0.35 * tot_votes and vec_votes >= 5)
                or (bool((fp or {}).get("vector_risk")) and contig_kind != "foreign_euk_te" and (fp or {}).get("termini_ok") is False)
            )
            if is_vector:
                transfer["is_vector"] = True
                if not contig_is_vec:
                    vj_chrom = vec_join.get("donor_chrom") if vec_join else None
                    if bp_chrom and bp_is_vec and bp_chrom in viruses:
                        best_vec = bp_chrom
                    elif vj_chrom and vj_chrom in viruses:
                        best_vec = vj_chrom
                    elif vj_chrom:
                        best_vec = vj_chrom
                    elif vec_entries:
                        best_vec = max(vec_entries, key=lambda kv: kv[1])[0]
                    else:
                        best_vec = None
                    if best_vec:
                        # Preserve non-winning biological co-donors (e.g. HIV-1 LTR alongside vector swap in #2796)
                        co = [nm for nm in viruses if nm != best_vec][:4]
                        if co:
                            transfer["co_donors"] = co
                        transfer["virus"] = best_vec
                        contig, contig_kind = _contig_kind(by_contig, best_vec)
                        fp = fingerprint_transfer(transfer, contig) if contig else None
            elif contig_kind in ("control", "negative_control"):
                transfer["is_control"] = True
            if (fp or {}).get("lab_tool_risk"):
                transfer["lab_tool_risk"] = True
        # Fix per-contig donor span overflow (#2937, #1508, #2957)
        win_contig = transfer.get("virus") or ""
        win_len = int((contig or {}).get("length") or 0)
        fixed_span = donor_span_for(transfer, members, win_contig, win_len)
        transfer["donor"] = fixed_span
        if repeats is not None:
            r_start = point["recipient"] if resolved(point) else transfer["start"]
            r_stop = point["recipient"] if resolved(point) else transfer["stop"]
            hit = repeats.overlap(transfer["chr"], r_start, r_stop, flank=500)
            if hit:
                transfer["human_repeat"] = hit
            elif contig_kind in ("shared_te", "bacterial_te", "bacterial_mge", "foreign_euk_te"):
                transfer["outside_known_human_te"] = True
        if fp:
            transfer["te_fingerprint"] = fp
        tr_genes = [g.strip().upper() for g in str(transfer.get("genes") or "").split(",") if g.strip()]
        if any(g in CH_DRIVER_GENES for g in tr_genes):
            transfer["ch_cancer_driver"] = True
        numt_hits = numt_genes_of(transfer, contig)
        numt_paralog = bool(numt_hits)
        if numt_paralog:
            transfer["numt_paralog"] = True
        is_mito = bool(MITOCHONDRIAL.match(transfer["chr"]))
        if is_mito:
            transfer["compartment"] = "mitochondrial"
        is_chrebv = bool(_CHREBV_RE.match(transfer["chr"]))
        is_unplaced = bool(UNPLACED_CONTIG.search(transfer["chr"])) and not is_chrebv
        if any(each.get("q_mode") == "drop" for each in members):
            transfer["q_mode_dropped"] = True
        # Verified pairs (computed early so V4 gates use exact ep)
        checked = real_pairs(members)
        ep = transfer["discordant"] if checked["pairs"] is None else min(checked["pairs"], transfer["discordant"])
        if checked["pairs"] is not None and checked["pairs"] < transfer["discordant"]:
            transfer["counted_pairs"] = checked["pairs"]
        # Canonical molecule-deduplicated clipped counts (literal UNIQUE = 2!)
        k_mol, n_mol, has_clip_mol = clipped_mol_counts(members)
        mol_clip_frac = (k_mol / n_mol) if n_mol > 0 else 0.0
        if has_clip_mol and n_mol > 0:
            transfer["clipped_mol_stats"] = [k_mol, n_mol]
        # Clipped-mate checks are short-read only: long-read loci have no mates and no stored detail
        sr_members = [loc for loc in members if loc.get("source") != "longread"]
        clipped_unverified = bool(not has_clip_mol and any(loc.get("clipped_mates") for loc in sr_members))
        if sr_members and not has_clip_mol and not any(loc.get("clipped_stats") for loc in sr_members) and transfer["resolved"]:
            clipped_unverified = bool(was_clipped_mates)
        if not has_clip_mol and any(not loc.get("detail") and "clipped_stats_all" not in loc for loc in sr_members):
            clipped_unverified = True
        both_flanks_2 = has_both_flanks(transfer["joins"], transfer["start"], transfer["stop"], min_split=2)
        canonical_scar = has_canonical_scar(transfer["joins"], transfer["start"], transfer["stop"], contig=contig, fp=fp, min_split=2)
        canonical_scar_raw = has_canonical_scar(transfer["joins"], transfer["start"], transfer["stop"], contig=contig, fp=fp, check=resolved, sandwich=True, min_split=2)
        meth = transfer.get("meth") or {}
        n_lr_span = int(meth.get("n_span", 0) or 0)
        is_single_junc = (meth.get("junction_type") == "single_junction")
        has_lr_span = (n_lr_span >= 2) and not is_single_junc
        # Upgraded 6-gate Single-Molecule Verified (allows NHEJ/viral/zero-TSD + CpG-poor bacterial MGEs)
        lr_local_d = meth.get("local_depth")
        lr_is_low_vaf = (lr_local_d is not None and lr_local_d >= 12 and (n_lr_span / lr_local_d) < 0.20)
        lr_flank_ok = int(meth.get("min_flank", 0) or 0) >= 500 and int(meth.get("min_mapq", 0) or 0) >= 30
        lr_1end_rep = bool(n_lr_span >= 2 and lr_flank_ok and is_single_junc)
        lr_plat_ok = (meth.get("platform") == "hifi") or int(meth.get("n_duplex", 0) or 0) >= 1
        ck_norm = canonical_kind(contig_kind, (contig or {}).get("info"))
        host_delta = meth.get("host_delta")
        nhej_lr_clean = (
            (host_delta is None or (isinstance(host_delta, (int, float)) and abs(host_delta) <= 30))
            and lr_flank_ok
        )
        lr_tsd_ok = has_canonical_scar(transfer["joins"], transfer["start"], transfer["stop"], contig=contig, fp=fp, min_split=1) or nhej_lr_clean
        lr_bact_5mc_ok = True if ck_norm != "bacterial_mge" or not meth.get("modbase_available") else (meth.get("ok") is not False)
        single_mol_base = bool(
            n_lr_span == 1 and lr_plat_ok and lr_flank_ok and lr_is_low_vaf
            and lr_tsd_ok and lr_bact_5mc_ok and not is_single_junc
        )
        lr_p2_ok = single_mol_base or lr_1end_rep
        # Generalized masked-patch sandwich & molecule-deduped clipped_mates_any
        masked = is_masked_patch(transfer["joins"], transfer["start"], transfer["stop"], transfer["discordant"])
        gen_masked = has_gen_masked_patch(transfer["joins"], transfer["start"], transfer["stop"], ep,
                                          mol_clip_frac=mol_clip_frac, both_flanks_2=both_flanks_2, canonical_scar=canonical_scar)
        if masked or gen_masked:
            transfer["masked_patch"] = True
        short_n_donor = _is_short_n_heavy_donor(contig)
        if short_n_donor:
            transfer["short_n_donor"] = True
        if has_clip_mol:
            clipped_mates_any = bool(
                not (has_lr_span or canonical_scar)
                and n_mol >= 3 and (k_mol / n_mol) >= 0.55 and binom_sf(k_mol, n_mol, 0.20) < 0.01
            )
            clipped_mates_legacy = bool(not transfer["resolved"] and clipped_mates_any)
        else:
            has_legacy_clip = any(each.get("clipped_stats") or each.get("clipped_mates") for each in members)
            clipped_mates_legacy = bool(not transfer["resolved"] and (clipped_island(members) if has_legacy_clip else was_clipped_mates))
            clipped_mates_any = bool(not (has_lr_span or canonical_scar) and clipped_mates_legacy)
        if clipped_mates_any:
            transfer["clipped_mates"] = True
        low_uniq = bool(dedup_frags and dedup_uniq < 0.5 * dedup_frags)
        shared_te_inside = bool(
            (contig_kind == "shared_te" or (contig_kind == "bacterial_mge" and str(((contig or {}).get("info") or {}).get("human_superfamily_overlap") or "").lower() == "true"))
            and transfer.get("human_repeat")
            and transfer["human_repeat"].get("inside")
            and not (has_lr_span or (both_flanks_2 and canonical_scar))
        )
        mh_val = (point or {}).get("microhomology")
        long_mh_cap = bool(resolved(point) and isinstance(mh_val, (int, float)) and not isinstance(mh_val, bool) and mh_val > 20 and not has_lr_span)
        if long_mh_cap:
            transfer["long_homology_cap"] = True
        is_assembled = transfer.get("source") == "assembled" or any(each.get("source") == "assembled" for each in members)
        if is_assembled:
            transfer["source"] = "assembled"
            if "assembly" not in transfer:
                transfer["assembly"] = next((each["assembly"] for each in members if each.get("assembly")), {})
        contig_unverified = bool(is_assembled and not _supported_assembled_contig(transfer, members=members))
        if contig_unverified:
            transfer["contig_unverified"] = True
        chimera_dup = any(
            each["fragments"] >= 2 and each["reads"] > 4 * each["fragments"]
            and (each.get("diversity") or {}).get("distinct_human_starts") == 1
            for each in members
        )
        if chimera_dup:
            transfer["chimera_dup"] = True
        kitome_hits = _unexpected_kitome_hits(transfer)
        if kitome_hits:
            transfer["kitome_demoted"] = 5
        # Compute L/R gap for P1b NHEJ check
        left_right_gap = None
        lr_pairs = list(_matching_flank_pairs(transfer["joins"], transfer["start"], transfer["stop"], check=proven, sandwich=True, min_split=2))
        if lr_pairs:
            left_right_gap = min(abs(l["recipient"] - r["recipient"]) for l, r in lr_pairs)
        bp_fr = point["fragments"] if point else 0
        bp_sp = point.get("split", 0) if point else 0
        te_internal = bool((fp or {}).get("verdict") == "internal_fragment")
        # Axis 1: strictly physical, label-blind, compartment-blind, noise-model-blind!
        ev_grade, ev_sub, proof_gap = ev_grade_of(
            point, bp_fr, bp_sp, ep, both_flanks_2, calling,
            canonical_scar=canonical_scar, is_assembled=is_assembled, contig_unverified=contig_unverified,
            lr_rep=has_lr_span, lr_1mol=lr_p2_ok,
            mol_clip_frac=mol_clip_frac, gen_masked_patch=bool(masked or gen_masked),
            clipped_mates_any=clipped_mates_any, te_internal_fragment=te_internal,
            left_right_gap=left_right_gap,
        )
        # Check short_donor_footprint (post donor_spans fix; persisted max_dmatch; L-normalized for ep==0)
        dspan = max(0, fixed_span[1] - fixed_span[0] + 1) if (len(fixed_span) == 2 and fixed_span[1] >= fixed_span[0] and fixed_span[0] > 0) else 0
        max_dm, has_dm = locus_max_dmatch(members, donor_chrom=(point or {}).get("donor_chrom") or win_contig)
        if ep >= 1:
            dspan_lim, dm_lim = 80, 60
        else:
            L_samp = max((sample_read_len((sample_meta or {}).get(sn)) for sn in transfer["samples"]), default=150)
            dspan_lim, dm_lim = min(80, L_samp // 2), min(60, int(0.45 * L_samp))
        is_lr = (transfer.get("source") == "longread") or (bool(members) and all(m.get("source") == "longread" for m in members))
        short_donor_fp = bool(
            not both_flanks_2 and not (is_lr and dspan >= 50)
            and win_len >= 500 and dspan > 0 and dspan < dspan_lim
            and ((has_dm and max_dm < dm_lim) or (not has_dm and dspan > 1))
        )
        # Sample-local donor_weak_only & unified smooth binomial donor_absent
        weak_exempt = bool(both_flanks_2 or canonical_scar or has_lr_span or lr_1end_rep)
        donor_weak_only, weak_unverified, _ = _donor_weak_info(members, win_contig, strong, screen_weak=screen_weak, ep=ep, exempt=weak_exempt)
        if weak_unverified and not donor_weak_only:
            transfer["weak_unverified"] = True
        if clipped_unverified and not has_clip_mol:
            transfer["clipped_unverified"] = True
        control = _donor_absent_v4(members, win_contig, strong, calling)
        single_mol_blind = bool(
            lr_p2_ok
            and not (transfer.get("is_vector") or numt_paralog or long_mh_cap or kitome_hits or short_n_donor)
        )
        single_mol_verified = bool(single_mol_blind and not transfer.get("is_control"))
        sample_hard_blocked = bool(
            transfer.get("is_vector") or transfer.get("is_control") or numt_paralog or is_mito or is_unplaced or is_chrebv
            or shared_te_inside or long_mh_cap or contig_unverified or chimera_dup or bool(kitome_hits) or short_n_donor
            or t_idx in poly_idxs
        )
        transfer["by_sample"] = per_sample(
            members, calling, noise, {each[0] for each in control},
            hard_blocked=sample_hard_blocked, contig=contig,
            is_assembled=is_assembled, contig_unverified=contig_unverified,
            lr_rep=has_lr_span, lr_1mol=single_mol_verified,
            saved_dedup=saved_dedup,
            was_clipped_mates=bool(was_clipped_mates and not has_clip_mol),
            study_joins=study_joins,
            sample_studies=sample_studies,
            sample_meta=sample_meta,
            chrom=transfer.get("chr") or "",
            default_donor=win_contig,
            strong=strong,
            screen_weak=screen_weak,
        )
        index_hop_veto = bool(transfer["by_sample"]) and all(row.get("index_hop_veto") for row in transfer["by_sample"])
        if index_hop_veto:
            transfer["index_hop_veto"] = True
            single_mol_blind = False
            single_mol_verified = False
            if ev_grade == "P2" and not (not is_assembled and proven(point) and ((both_flanks_2 and bp_fr >= calling.confident_split and ep >= 1) or (bp_fr >= calling.high_fragments and bp_sp >= 2 and ep >= 2))):
                ev_grade, ev_sub, proof_gap = ev_grade_of(
                    point, bp_fr, bp_sp, ep, both_flanks_2, calling,
                    canonical_scar=canonical_scar, is_assembled=is_assembled, contig_unverified=contig_unverified,
                    lr_rep=has_lr_span, lr_1mol=False,
                    mol_clip_frac=mol_clip_frac, gen_masked_patch=bool(masked or gen_masked),
                    clipped_mates_any=clipped_mates_any, te_internal_fragment=te_internal,
                    left_right_gap=left_right_gap,
                )
        donor_absent = bool(control and not (has_lr_span or single_mol_verified))
        # Significance (two un-gamed exact stats: unrounded per-sample log10_e + cohort-level log10_e_cohort)
        transfer["significant"] = True
        coh_sig = True
        if noise and not (has_lr_span or single_mol_verified or is_lr):
            raw_log10_e = log10_joint(
                [(row["fragments"], noise["alone"].get(row["sample"], 0)) for row in transfer["by_sample"]],
                noise["genome"], noise["reach"],
            )
            transfer["log10_e"] = round(raw_log10_e, 1)
            transfer["chance"] = chance_words(transfer["log10_e"])
            transfer["significant"] = raw_log10_e < math.log10(calling.alpha)
            m_samp = len(transfer["by_sample"]) or 1
            raw_coh = log10_cohort(raw_log10_e, n_done_eff, m_samp)
            transfer["log10_e_cohort"] = round(raw_coh, 2)
            coh_sig = raw_coh < math.log10(calling.alpha)
        transfer["coh_sig"] = coh_sig
        # Somatic human chrM transfer into nuclear non-NUMT locus (activates once human-chrM panel is enabled)
        somatic_mtdna = bool(
            _HUMAN_CHRM_DONOR_RE.search(win_contig)
            and not is_mito and not numt_paralog and not is_unplaced and not is_chrebv
            and (transfer.get("vaf") is None or transfer.get("vaf") < 0.20)
            and transfer["n_samples"] == 1
        )
        # Overhang split: <28 (or clear<22) = Artifact; 28-34 (clear>=22) = Sub-threshold
        pairs_only_min = calling.confident_split + 2
        reach = reach_of(point) if (resolved(point) and not proven(point)) else None
        short_oh_sub28 = bool(reach is not None and ep < pairs_only_min and not (has_lr_span or single_mol_verified) and (reach[0] < 28 or reach[1] < 22))
        near_oh_28_34 = bool(reach is not None and ep < pairs_only_min and not (has_lr_span or single_mol_verified) and (28 <= reach[0] <= 34 and reach[1] >= 22))
        short_mates = bool(
            checked["pairs"] is not None and ep < transfer["discordant"]
            and not proven(point) and transfer["discordant"] >= pairs_only_min and ep < pairs_only_min
            and not (has_lr_span or single_mol_verified)
        )
        # Axis 2: strict 7-level MECE automated disposition!
        gate_flags = {
            "negative_control": bool(transfer.get("is_control")),
            "lab_vector": bool(transfer.get("is_vector")),
            "index_hop_veto": index_hop_veto,
            "kitome_demoted": bool(kitome_hits),
            "chrM_self": is_mito,
            "germline_numt": numt_paralog,
            "somatic_mtdna_transfer": somatic_mtdna,
            "chrEBV": is_chrebv,
            "shared_te_inside": shared_te_inside,
            "chimera_dup": chimera_dup,
            "contig_unverified": contig_unverified,
            "donor_weak_only": donor_weak_only,
            "gen_masked_patch": bool(masked or gen_masked),
            "clipped_mates_any": clipped_mates_any,
            "short_n_donor": short_n_donor,
            "long_homology_cap": long_mh_cap,
            "cross_study_poly": t_idx in poly_idxs,
            "short_overhang_sub28": short_oh_sub28,
            "unplaced_alt": is_unplaced,
            "low_uniqueness": low_uniq,
            "short_donor_footprint": short_donor_fp,
            "donor_absent": donor_absent,
            "within_chance": not transfer["significant"],
            "near_overhang_28_34": near_oh_28_34,
            "short_mates": short_mates,
        }
        disp, disp_reasons = eval_disp(ev_grade, gate_flags, ignore_neg_ctrl=False)
        transfer["ev_grade"] = ev_grade
        transfer["ev_sub"] = ev_sub
        if proof_gap:
            transfer["proof_gap"] = proof_gap
        transfer["disposition"] = disp
        transfer["disp_reasons"] = disp_reasons
        # Axis 3: 7-class donor-origin metadata (tooltip & CSV only)
        transfer["origin_tag"] = _origin_tag_of(transfer, contig, contig_kind, sample_meta=sample_meta, strong=strong, screen_weak=screen_weak)
        # Guarded legacy_tier (1..5) for backward compatibility
        transfer["tier"] = legacy_tier(ev_grade, disp, disp_reasons)
        if transfer.get("is_control"):
            cf_disp, cf_reasons = eval_disp(ev_grade, gate_flags, ignore_neg_ctrl=True)
            cf_tier = legacy_tier(ev_grade, cf_disp, cf_reasons)
            transfer["raw_tier"] = cf_tier if (cf_disp != "pass" or coh_sig) else 4
        if EV_RANK[ev_grade] <= 2 and disp != "pass":
            transfer["held"] = EV_RANK[ev_grade]  # keep reads for audit (results.py keep_reads)
        # Assign canonical 5-row mechanism_class
        if index_hop_veto or kitome_hits or chimera_dup or transfer.get("is_vector") or transfer.get("is_control"):
            mech_cls = "chimera_artifact"
        elif masked or gen_masked or short_n_donor or shared_te_inside or long_mh_cap or numt_paralog or donor_absent:
            mech_cls = "human_paralog"
        elif canonical_scar or ((fp or {}).get("termini_ok") is True and (fp or {}).get("tsd_match") is True):
            mech_cls = "canonical_te"
        elif disp == "pass" and EV_RANK[ev_grade] <= 2 and (ev_sub == "P1b" or (fp or {}).get("termini_ok") is False or ck_norm == "virus" or has_lr_span):
            mech_cls = "break_capture"
        else:
            mech_cls = "unresolved"
        transfer["mechanism_class"] = mech_cls
        transfer["tier_label"] = LABELS[transfer["tier"]]
        donor_label = (contig or {}).get("label") or (labels or {}).get(transfer.get("virus")) or transfer.get("virus") or ""
        transfer["why"] = explain(transfer, total, donor, noise, labels, calling, checked, control if donor_absent else (),
                                  both_flanks_2=both_flanks_2, canonical_scar=canonical_scar)
        transfer["flags"] = warn(transfer, members, calling, control if donor_absent else (), contig_kind=contig_kind,
                                 both_flanks_2=both_flanks_2, canonical_scar=canonical_scar,
                                 shared_te_inside=shared_te_inside, numt_genes=numt_hits, donor_label=donor_label, contig=contig)
    transfers.sort(key=lambda each: (DISP_RANK.get(each.get("disposition"), 9), EV_RANK.get(each.get("ev_grade"), 9),
                                     bool(each.get("is_vector")) or bool(each.get("is_control")), -each["n_studies"], -each["n_samples"],
                                     -(each["breakpoint"]["fragments"] if each["breakpoint"] else 0), -each["discordant"], -each["score"],
                                     chromosome_order(each["chr"]), each["start"]))
    for number, each in enumerate(transfers, 1):
        each["rank"] = number
    # identifiers follow the genome, so that they hold still while the ranking changes as samples finish
    for number, each in enumerate(sorted(transfers, key=lambda found: (chromosome_order(found["chr"]), found["start"])), 1):
        each["id"] = number
    return transfers


def gene_table(transfers):
    """The genes that transfers fall in: how many transfers and samples each has, strongest first."""
    table = {}
    for transfer in transfers:
        position = transfer["breakpoint"]["recipient"] if transfer["breakpoint"] else transfer["start"]
        for name in dict.fromkeys(each for each in transfer.get("genes", "").split(", ") if each):
            row = table.setdefault(name, {"gene": name, "n_transfers": 0, "n_samples": 0, "samples": set(), "transfers": [],
                                          "best_tier": transfer["tier"], "positions": [], "where": Counter()})
            row["n_transfers"] += 1
            row["samples"].update(transfer["samples"])
            row["transfers"].append(transfer["id"])
            row["best_tier"] = min(row["best_tier"], transfer["tier"])
            row["positions"].append({"chr": transfer["chr"], "pos": position, "transfer": transfer["id"]})
            row["where"][transfer.get("where") or "unknown"] += 1
    rows = []
    for row in table.values():
        row["samples"] = sorted(row["samples"])
        row["n_samples"] = len(row["samples"])
        row["where"] = dict(row["where"])
        rows.append(row)
    return sorted(rows, key=lambda each: (each["best_tier"], -each["n_samples"], -each["n_transfers"], each["gene"]))


def hotspots(transfers):
    """Stretches of a chromosome where transfers of two or more samples gather, strongest first."""
    found = []
    for chrom, group in groupby(sorted(transfers, key=lambda each: (chromosome_order(each["chr"]), each["start"])),
                                key=lambda each: each["chr"]):
        cluster = []
        for transfer in [*group, None]:
            if cluster and (transfer is None or transfer["start"] - max(each["stop"] for each in cluster) > HOTSPOT_GAP):
                samples = sorted({name for each in cluster for name in each["samples"]})
                if len(cluster) > 1 and len(samples) > 1:
                    genes = dict.fromkeys(gene for each in cluster for gene in each.get("genes", "").split(", ") if gene)
                    found.append({"chr": chrom, "start": min(each["start"] for each in cluster),
                                  "stop": max(each["stop"] for each in cluster), "n_transfers": len(cluster),
                                  "n_samples": len(samples), "samples": samples, "transfers": [each["id"] for each in cluster],
                                  "genes": ", ".join(genes)})
                cluster = []
            if transfer is not None:
                cluster.append(transfer)
    found.sort(key=lambda each: (-each["n_samples"], -each["n_transfers"], chromosome_order(each["chr"]), each["start"]))
    for number, each in enumerate(found, 1):
        each["id"] = number
    return found


def donor_junctions(transfers):
    """Where on the donor each join that was read through lies, for a picture of the whole donor."""
    return [{"transfer": transfer["id"], "contig": join.get("donor_chrom") or transfer.get("virus", ""), "pos": join["donor"],
             "flank": join["flank"], "orientation": join.get("orientation"), "fragments": join["fragments"], "tier": transfer["tier"]}
            for transfer in transfers for join in transfer["joins"] if resolved(join)]
