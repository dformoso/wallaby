"""Library-free de novo insertion-first discovery.

Instead of aligning reads to a pre-chosen donor library, discovers candidate insertions directly
from opposing soft-clip breakpoints in a recipient BAM, checks for target-site duplications (TSDs),
locally assembles the overhanging inserted sequence via greedy overlap-layout-consensus, and
classifies assembled contigs against any donor / vector / Dfam / contaminant k-mer index.

Core clustering, assembly, and classification use the standard library only; `discover_from_bam`
imports `pysam` lazily.
"""
from collections import Counter, defaultdict

from .sentinel import canonical_kmers


def _revcomp(seq):
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _best_overlap(left, right, min_overlap=12, max_mismatches=1):
    """Longest suffix of `left` matching prefix of `right` (>= min_overlap), allowing small mismatch rate."""
    cap = min(len(left), len(right))
    for ov in range(cap, min_overlap - 1, -1):
        a = left[len(left) - ov:]
        b = right[:ov]
        mm = sum(1 for x, y in zip(a, b) if x != y)
        if mm <= max_mismatches:
            return ov
    return 0


def consensus_sequence(seqs):
    """Column-wise majority consensus for pre-aligned equal-offset overhang strings (from a shared breakpoint)."""
    if not seqs:
        return ""
    max_len = max(len(s) for s in seqs)
    out = []
    for i in range(max_len):
        col = Counter(s[i] for s in seqs if i < len(s) and s[i] in "ACGT")
        if not col:
            out.append("N")
            continue
        base, cnt = col.most_common(1)[0]
        total = sum(col.values())
        out.append(base if cnt / total >= 0.6 or total == 1 else "N")
    return "".join(out)


def assemble_flanks(left_seqs, right_seqs, min_overlap=12):
    """Builds consensus contigs from left-breakpoint (3' overhang) and right-breakpoint (5' overhang) clips.

    Note: `right_seqs` are stored 5'->3' pointing leftward into the insertion (suffix ends at breakpoint),
    so their consensus runs from insertion end leftward; if a left overhang overlaps the right overhang,
    the two join into one full-length inserted sequence.
    """
    left_cons = consensus_sequence([s.upper() for s in left_seqs if s])
    # Align right overhangs anchored at their 3' breakpoint end
    rev_rights = [s.upper()[::-1] for s in right_seqs if s]
    right_cons = consensus_sequence(rev_rights)[::-1] if rev_rights else ""
    merged = ""
    overlap = 0
    if left_cons and right_cons:
        overlap = _best_overlap(left_cons, right_cons, min_overlap=min_overlap)
        if overlap:
            merged = left_cons + right_cons[overlap:]
        else:
            # Also try if assembler received already-oriented sequences or single-strand overlap
            ov2 = _best_overlap(right_cons, left_cons, min_overlap=min_overlap)
            if ov2:
                merged = right_cons + left_cons[ov2:]
                overlap = ov2
    return {
        "left_contig": left_cons,
        "right_contig": right_cons,
        "merged_contig": merged,
        "merged": bool(merged),
        "overlap_bp": overlap,
    }


def pair_break_clusters(left_clips, right_clips, min_reads=3, max_gap=30, tol=3):
    """Pairs opposing soft-clip breakpoints into candidate insertion sites with TSD estimates.

    `left_clips` / `right_clips`: list of (chrom, pos_1based, overhang_seq).
    Returns candidates sorted by total supporting clips descending.
    """
    def group(clips):
        by_chr = defaultdict(list)
        for chrom, pos, seq in clips:
            by_chr[chrom].append((pos, seq))
        clusters = defaultdict(list)
        for chrom, items in by_chr.items():
            items.sort(key=lambda x: x[0])
            run = [items[0]]
            for item in items[1:] + [None]:
                if item is not None and item[0] - run[-1][0] <= tol:
                    run.append(item)
                    continue
                pos = Counter(p for p, _ in run).most_common(1)[0][0]
                seqs = [s for _, s in run]
                clusters[chrom].append({"pos": pos, "count": len(seqs), "seqs": seqs})
                run = [item] if item is not None else []
        return clusters

    lefts = group(left_clips)
    rights = group(right_clips)
    candidates = []
    for chrom in sorted(set(lefts) & set(rights)):
        for l_cl in lefts[chrom]:
            if l_cl["count"] < min_reads:
                continue
            for r_cl in rights[chrom]:
                if r_cl["count"] < min_reads:
                    continue
                gap = abs(l_cl["pos"] - r_cl["pos"])
                if gap > max_gap:
                    continue
                tsd_bp = l_cl["pos"] - r_cl["pos"] + 1
                asm = assemble_flanks(l_cl["seqs"], r_cl["seqs"])
                candidates.append({
                    "chr": chrom,
                    "left_pos": l_cl["pos"],
                    "right_pos": r_cl["pos"],
                    "tsd_bp": tsd_bp,
                    "left_clips": l_cl["count"],
                    "right_clips": r_cl["count"],
                    "total_clips": l_cl["count"] + r_cl["count"],
                    **asm,
                })
    candidates.sort(key=lambda c: (-int(c["merged"]), -c["total_clips"], c["chr"], c["left_pos"]))
    return candidates


def build_classifier_index(labeled_sequences, k=21):
    """Builds {canonical_kmer: {label, ...}} for classifying assembled insertion contigs."""
    idx = defaultdict(set)
    for label, seq in labeled_sequences.items():
        for code in canonical_kmers(seq, k):
            idx[code].add(label)
    return dict(idx)


def classify_contig(seq, index, k=21, min_hits=3):
    """Classifies one assembled contig sequence against `index` (both strands via canonical k-mers)."""
    if not index or len(seq) < k:
        return {"status": "novel_or_unclassified", "top_hit": None, "hits": 0, "kmer_fraction": 0.0, "matches": []}
    codes = list(canonical_kmers(seq, k))
    if not codes:
        return {"status": "novel_or_unclassified", "top_hit": None, "hits": 0, "kmer_fraction": 0.0, "matches": []}
    tally = Counter()
    for code in codes:
        for label in index.get(code, ()):
            tally[label] += 1
    if not tally:
        return {"status": "novel_or_unclassified", "top_hit": None, "hits": 0, "kmer_fraction": 0.0, "matches": []}
    matches = [{"label": lbl, "hits": n, "kmer_fraction": round(n / len(codes), 4)} for lbl, n in tally.most_common(5)]
    top = matches[0]
    status = "known_match" if top["hits"] >= min_hits else "weak_match"
    return {"status": status, "top_hit": top["label"], "hits": top["hits"], "kmer_fraction": top["kmer_fraction"], "matches": matches}


def discover_from_bam(bam_path, classifier_index=None, min_clip=15, min_reads=3, max_gap=30, k=21, mapq_min=20, region=None):
    """Scans a coordinate-sorted BAM for opposing soft-clip breakpoints, assembles overhangs, and classifies contigs."""
    import pysam
    left_clips, right_clips = [], []
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        it = bam.fetch(region=region) if region else bam.fetch(until_eof=True)
        for rec in it:
            if rec.is_unmapped or rec.is_secondary or rec.is_duplicate or rec.mapping_quality < mapq_min:
                continue
            ops = rec.cigartuples
            seq = rec.query_sequence
            if not ops or not seq:
                continue
            chrom = rec.reference_name
            if ops[0][0] == 4 and ops[0][1] >= min_clip:
                right_clips.append((chrom, rec.reference_start + 1, seq[:ops[0][1]]))
            if ops[-1][0] == 4 and ops[-1][1] >= min_clip:
                left_clips.append((chrom, rec.reference_end, seq[-ops[-1][1]:]))
    sites = pair_break_clusters(left_clips, right_clips, min_reads=min_reads, max_gap=max_gap)
    if classifier_index is not None:
        for site in sites:
            probe = site["merged_contig"] or (site["left_contig"] + "N" + site["right_contig"])
            site["classification"] = classify_contig(probe, classifier_index, k=k)
    return sites
