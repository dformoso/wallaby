"""Library-free de novo insertion-first discovery.

Instead of aligning reads to a pre-chosen donor library, discovers candidate insertions directly
from opposing soft-clip breakpoints in a recipient BAM or Wallaby-lossless `.wra.cram`, allows
both small host deletions (-25 bp) and target-site duplications (+30 bp), locally assembles
the overhanging inserted sequence via consensus + mate-anchored greedy OLC extension, and
classifies assembled contigs against a k-mer index or external MMseqs2 / BLAST TSV hits.

Core clustering, assembly, and classification use the standard library only; `discover_from_bam`
imports `pysam` lazily.
"""
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

from .longread import _revcomp
from .sentinel import canonical_kmers

_CRAM_SUFFIXES = (".cram", ".wra.cram")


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


def _window_dust(clean):
    """NCBI SDUST-style 3-mer low-complexity score over one ACGT sequence window."""
    length = len(clean) - 2
    if length <= 1:
        return 0.0
    counts = Counter("".join(clean[i:i + 3]) for i in range(length))
    return sum(v * (v - 1) / 2.0 for v in counts.values()) / (length - 1)


def _non_n_frac(seq):
    """Fraction of ACGT (non-N) bases in a raw consensus sequence."""
    if not seq:
        return 0.0
    s = seq.upper()
    return sum(1 for ch in s if ch in "ACGT") / len(s)


def _is_low_complexity(
    seq,
    max_homopolymer=8,
    min_entropy=1.2,
    max_mean_dust=2.0,
    max_win_dust=4.0,
    min_di_entropy=2.6,
    max_tandem_match=0.72,
):
    """Returns True for homopolymers, tandem satellites (p=2..12), low 1-mer/2-mer entropy, or elevated sliding-window SDUST."""
    clean = [b for b in seq.upper() if b in "ACGT"]
    n = len(clean)
    if n < 12:
        return n > 0 and len(set(clean)) <= 1
    run = 1
    eff_hp = max_homopolymer if n < 100 else max(max_homopolymer, min(25, n // 6))
    for i in range(1, n):
        if clean[i] == clean[i - 1]:
            run += 1
            if run >= eff_hp:
                return True
        else:
            run = 1
    if n >= 16:
        dinucs = Counter("".join(clean[i:i + 2]) for i in range(0, n - 1, 2))
        if dinucs.most_common(1)[0][1] / max(1, sum(dinucs.values())) >= 0.80:
            return True
        dinucs_shift = Counter("".join(clean[i:i + 2]) for i in range(1, n - 1, 2))
        if dinucs_shift and dinucs_shift.most_common(1)[0][1] / max(1, sum(dinucs_shift.values())) >= 0.80:
            return True
    if n >= 24:
        for period in range(3, 13):
            if n < 3 * period:
                continue
            span = n - period
            matches = sum(1 for i in range(period, n) if clean[i] == clean[i - period])
            if matches / span >= max_tandem_match:
                return True
    counts = Counter(clean)
    entropy = -sum((c / n) * math.log2(c / n) for c in counts.values() if c > 0)
    if entropy < min_entropy:
        return True
    if n >= 24:
        di_all = Counter("".join(clean[i:i + 2]) for i in range(n - 1))
        m = n - 1
        h2 = -sum((c / m) * math.log2(c / m) for c in di_all.values() if c > 0)
        if h2 < min_di_entropy:
            return True
    if n <= 64:
        return _window_dust(clean) >= max_mean_dust
    vals = [_window_dust(clean[i:i + 64]) for i in range(0, n - 63, 16)]
    vals.append(_window_dust(clean[-64:]))
    return (sum(vals) / len(vals)) >= max_mean_dust or max(vals) >= max_win_dust


def _overhang_matches_ref(overhang, ref_slice, max_mm_rate=0.15):
    """Returns True if an overhang's prefix or suffix matches a deleted host reference slice."""
    oh = overhang.upper()
    ref = (ref_slice or "").upper()
    if len(ref) < 6 or len(oh) < 6:
        return False
    check_len = min(len(oh), len(ref))
    for target in (ref[:check_len], ref[-check_len:]):
        compared = sum(1 for b in target if b in "ACGT")
        if compared < 6:
            continue
        for window in (oh[:check_len], oh[-check_len:]):
            if len(window) < 6:
                continue
            mm = sum(1 for a, b in zip(window, target) if a != b and b in "ACGT")
            if mm / compared <= max_mm_rate:
                return True
    return False


def consensus_sequence(seqs, min_agree=0.85, deep_agree=0.95, deep_depth=20, return_stats=False):
    """Column-wise majority consensus for pre-aligned equal-offset overhang strings.

    Uses `min_agree` (0.85) below `deep_depth` (20) so a single sequencing error at 5-19x does not
    mask k=21 k-mers, and tightens to `deep_agree` (0.95) at depth >= `deep_depth`.
    When `return_stats=True`, returns `(contig, mean_agreement, max_depth, overhang_mismatch_rate)`.
    """
    if not seqs:
        return ("", 0.0, 0, 0.0) if return_stats else ""
    max_len = max(len(s) for s in seqs)
    out = []
    agreements = []
    max_depth = 0
    mismatches = 0
    total_bases = 0
    for i in range(max_len):
        col = Counter(s[i] for s in seqs if i < len(s) and s[i] in "ACGT")
        if not col:
            out.append("N")
            continue
        base, cnt = col.most_common(1)[0]
        total = sum(col.values())
        max_depth = max(max_depth, total)
        frac = cnt / total
        agreements.append(frac)
        mismatches += total - cnt
        total_bases += total
        thresh = deep_agree if total >= deep_depth else min_agree
        out.append(base if total == 1 or frac >= thresh else "N")
    contig = "".join(out)
    if not return_stats:
        return contig
    mean_agree = round(sum(agreements) / len(agreements), 4) if agreements else 0.0
    mm_rate = round(mismatches / total_bases, 4) if total_bases else 0.0
    return contig, mean_agree, max_depth, mm_rate


def _extend_with_mates(left_contig, right_contig, mate_seqs, min_overlap=15, max_rounds=6):
    """Bounded greedy OLC extension bridging stub contigs >~200 bp via mate-anchored sequences."""
    pool = [s.upper() for s in (mate_seqs or ()) if s and len(s) >= min_overlap and not _is_low_complexity(s)]
    pool = list(dict.fromkeys(pool))[:64]
    if not pool:
        return left_contig, right_contig
    used = set()
    left = left_contig
    right = right_contig
    for _ in range(max_rounds):
        extended = False
        if left:
            best = (0, -1, "")
            for idx, cand in enumerate(pool):
                if idx in used:
                    continue
                for oriented in (cand, _revcomp(cand)):
                    ov = _best_overlap(left, oriented, min_overlap=min_overlap)
                    if ov > best[0] and len(oriented) > ov:
                        best = (ov, idx, oriented)
            if best[0] > 0:
                left = left + best[2][best[0]:]
                used.add(best[1])
                extended = True
        if right:
            best = (0, -1, "")
            for idx, cand in enumerate(pool):
                if idx in used:
                    continue
                for oriented in (cand, _revcomp(cand)):
                    ov = _best_overlap(oriented, right, min_overlap=min_overlap)
                    if ov > best[0] and len(oriented) > ov:
                        best = (ov, idx, oriented)
            if best[0] > 0:
                right = best[2][:len(best[2]) - best[0]] + right
                used.add(best[1])
                extended = True
        if left and right and _best_overlap(left, right, min_overlap=min_overlap):
            break
        if not extended:
            break
    return left, right


_STUB_SPACER = "N" * 20
_STUB_SPACER_LEN = len(_STUB_SPACER)


def assemble_flanks(
    left_seqs,
    right_seqs,
    min_overlap=12,
    min_agree=0.85,
    deep_agree=0.95,
    deep_depth=20,
    min_mean_agree=0.90,
    mate_seqs=None,
):
    """Builds consensus contigs from left-breakpoint (3' overhang) and right-breakpoint (5' overhang) clips.

    Note: `right_seqs` are stored 5'->3' pointing leftward into the insertion (suffix ends at breakpoint),
    so their consensus runs from insertion end leftward; if a left overhang overlaps the right overhang
    (directly or via bounded mate-anchored extension), the two join into one inserted contig.
    """
    clean_left = [s.upper() for s in left_seqs if s]
    clean_right = [s.upper() for s in right_seqs if s]
    left_cons, l_agree, l_depth, l_mm = consensus_sequence(
        clean_left, min_agree=min_agree, deep_agree=deep_agree, deep_depth=deep_depth, return_stats=True
    )
    rev_rights = [s[::-1] for s in clean_right]
    right_rev, r_agree, r_depth, r_mm = consensus_sequence(
        rev_rights, min_agree=min_agree, deep_agree=deep_agree, deep_depth=deep_depth, return_stats=True
    )
    right_cons = right_rev[::-1] if right_rev else ""

    merged = ""
    overlap = 0
    mode = "two_flank_stubs"
    if left_cons and right_cons:
        overlap = _best_overlap(left_cons, right_cons, min_overlap=min_overlap)
        if overlap:
            merged = left_cons + right_cons[overlap:]
            mode = "merged"
    if not merged and mate_seqs and (left_cons or right_cons):
        ext_l, ext_r = _extend_with_mates(left_cons, right_cons, mate_seqs, min_overlap=max(12, min_overlap))
        if ext_l and ext_r:
            ov = _best_overlap(ext_l, ext_r, min_overlap=min_overlap)
            if ov:
                merged = ext_l + ext_r[ov:]
                overlap = ov
                mode = "mate_bridged"
        if not merged and (len(ext_l) > len(left_cons) or len(ext_r) > len(right_cons)):
            left_cons, right_cons = ext_l, ext_r

    agree_parts = [a for a, c in ((l_agree, left_cons), (r_agree, right_cons)) if c]
    mean_agree = round(sum(agree_parts) / len(agree_parts), 4) if agree_parts else 0.0
    mm_parts = [m for m, c in ((l_mm, left_cons), (r_mm, right_cons)) if c]
    mm_rate = round(sum(mm_parts) / len(mm_parts), 4) if mm_parts else 0.0
    probe = merged or (left_cons + _STUB_SPACER + right_cons if left_cons and right_cons else left_cons or right_cons)
    flank_parts = [merged] if merged else [c for c in (left_cons, right_cons) if c]
    non_n_ok = bool(flank_parts) and all(_non_n_frac(c) >= 0.80 for c in flank_parts)
    low_comp = _is_low_complexity(probe) if probe else True
    consensus_ok = bool(mean_agree >= min_mean_agree and not low_comp and non_n_ok)
    return {
        "left_contig": left_cons,
        "right_contig": right_cons,
        "merged_contig": merged,
        "merged": bool(merged),
        "overlap_bp": overlap,
        "assembly_mode": mode,
        "mean_agreement": mean_agree,
        "max_depth": max(l_depth, r_depth),
        "overhang_mismatch_rate": mm_rate,
        "low_complexity": low_comp,
        "consensus_ok": consensus_ok,
    }


def _dedup_cluster_clips(items):
    """Deduplicates identical (read_start, seq) clips when 4/5-tuples are supplied; keeps 3-tuples intact."""
    has_starts = any(len(it) >= 4 and it[3] is not None for it in items)
    if not has_starts:
        host_lens = [it[4] for it in items if len(it) >= 5 and isinstance(it[4], int) and it[4] > 0]
        return [it[2] for it in items], len(items), (max(host_lens) if host_lens else None)
    seen_pairs = set()
    distinct_starts = set()
    kept_seqs = []
    host_lens = []
    for it in items:
        seq = it[2]
        start = it[3] if len(it) >= 4 else None
        key = (start, seq.upper())
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        distinct_starts.add(start)
        kept_seqs.append(seq)
        if len(it) >= 5 and isinstance(it[4], int) and it[4] > 0:
            host_lens.append(it[4])
    return kept_seqs, len(distinct_starts), (max(host_lens) if host_lens else None)


def pair_break_clusters(
    left_clips,
    right_clips,
    min_reads=3,
    max_gap=30,
    tol=3,
    min_tsd=-25,
    max_tsd=30,
    ref_getter=None,
    mate_anchors=None,
    min_mean_agree=0.90,
    max_cluster_size=100,
):
    """Pairs opposing soft-clip breakpoints into candidate insertion sites with TSD / deletion estimates.

    `left_clips` / `right_clips`: list of `(chrom, pos_1based, overhang_seq)` or
    `(chrom, pos_1based, overhang_seq, read_start)`.
    Allows `-25 <= tsd_bp <= 30` (capturing 1-25 bp NHEJ/MMEJ deletions when overhangs do not match
    the deleted host reference slice via `ref_getter`).
    Caps each cluster at `max_cluster_size` distinct clips (longest overhangs kept deterministically)
    to prevent consensus/overlap stalls on noisy repeat-adjacent pileups.
    """
    def group(clips):
        by_chr = defaultdict(list)
        for item in clips:
            by_chr[item[0]].append(item)
        clusters = defaultdict(list)
        for chrom, items in by_chr.items():
            items.sort(key=lambda x: x[1])
            run = [items[0]]
            for item in items[1:] + [None]:
                if item is not None and item[1] - run[-1][1] <= tol:
                    run.append(item)
                    continue
                pos = Counter(it[1] for it in run).most_common(1)[0][0]
                seqs, n_starts, host_len = _dedup_cluster_clips(run)
                raw_count = len(seqs)
                capped = bool(max_cluster_size and raw_count > max_cluster_size)
                if capped:
                    seqs = sorted(seqs, key=lambda s: (-len(s), s))[:max_cluster_size]
                clusters[chrom].append({
                    "pos": pos, "count": len(seqs), "raw_count": raw_count,
                    "cluster_capped": capped, "distinct_starts": n_starts,
                    "seqs": seqs, "host_len": host_len,
                })
                run = [item] if item is not None else []
        return clusters

    lefts = group(left_clips)
    rights = group(right_clips)
    candidates = []
    warned_ref_error = False
    for chrom in sorted(set(lefts) & set(rights)):
        for l_cl in lefts[chrom]:
            if l_cl["distinct_starts"] < min_reads:
                continue
            for r_cl in rights[chrom]:
                if r_cl["distinct_starts"] < min_reads:
                    continue
                gap = abs(l_cl["pos"] - r_cl["pos"])
                if gap > max_gap:
                    continue
                tsd_bp = l_cl["pos"] - r_cl["pos"] + 1
                if tsd_bp < min_tsd or tsd_bp > max_tsd:
                    continue
                mate_seqs = None
                if mate_anchors:
                    b0 = l_cl["pos"] // 1000
                    mate_seqs = []
                    for bk in (b0 - 1, b0, b0 + 1):
                        mate_seqs.extend(mate_anchors.get((chrom, bk), ()))
                asm = assemble_flanks(l_cl["seqs"], r_cl["seqs"], min_mean_agree=min_mean_agree, mate_seqs=mate_seqs)
                if tsd_bp < 0 and ref_getter is not None:
                    del_start = l_cl["pos"] + 1
                    del_end = r_cl["pos"] - 1
                    if del_end >= del_start:
                        try:
                            ref_slice = ref_getter(chrom, del_start, del_end)
                        except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
                            if not warned_ref_error:
                                print(f"warning: ref_getter failed at {chrom}:{del_start}-{del_end}: {error}", file=sys.stderr)
                                warned_ref_error = True
                            ref_slice = ""
                        if ref_slice and (
                            _overhang_matches_ref(asm["left_contig"], ref_slice)
                            or _overhang_matches_ref(asm["right_contig"], ref_slice)
                        ):
                            continue
                total_clips = l_cl["count"] + r_cl["count"]
                distinct_starts = l_cl["distinct_starts"] + r_cl["distinct_starts"]
                supported = bool(
                    asm["consensus_ok"]
                    and distinct_starts >= 5
                    and l_cl["distinct_starts"] >= min_reads
                    and r_cl["distinct_starts"] >= min_reads
                )
                cand = {
                    "chr": chrom,
                    "left_pos": l_cl["pos"],
                    "right_pos": r_cl["pos"],
                    "tsd_bp": tsd_bp,
                    "left_clips": l_cl["count"],
                    "right_clips": r_cl["count"],
                    "total_clips": total_clips,
                    "left_raw_clips": l_cl["raw_count"],
                    "right_raw_clips": r_cl["raw_count"],
                    "raw_total_clips": l_cl["raw_count"] + r_cl["raw_count"],
                    "cluster_capped": bool(l_cl["cluster_capped"] or r_cl["cluster_capped"]),
                    "distinct_starts": distinct_starts,
                    "source": "assembled",
                    "supported_contig": supported,
                    **asm,
                }
                if l_cl.get("host_len") is not None:
                    cand["left_host_len"] = l_cl["host_len"]
                if r_cl.get("host_len") is not None:
                    cand["right_host_len"] = r_cl["host_len"]
                candidates.append(cand)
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


def detect_q_mode(bam_path, q_mode=None):
    """Detects `q_mode` ('drop' or 'keep') from explicit override or sibling `.wra.json` sidecar."""
    if q_mode in ("drop", "keep"):
        return q_mode
    path = Path(bam_path)
    name = path.name
    candidates = []
    if name.endswith(".wra.cram"):
        candidates.append(path.with_name(name[:-len(".wra.cram")] + ".wra.json"))
    candidates.append(path.with_suffix(".wra.json"))
    for sidecar in candidates:
        if sidecar.exists():
            try:
                data = json.loads(sidecar.read_text(encoding="utf-8"))
                qm = data.get("q_mode")
                if qm in ("drop", "keep"):
                    return qm
            except (OSError, ValueError):
                pass
    return "keep"


def _is_cram_path(bam_path):
    return str(bam_path).lower().endswith(_CRAM_SUFFIXES)


def discover_from_bam(
    bam_path,
    classifier_index=None,
    min_clip=15,
    min_reads=3,
    max_gap=30,
    k=21,
    mapq_min=20,
    region=None,
    reference_fasta=None,
    q_mode=None,
    include_mates=True,
    max_mates_per_bin=40,
    drop_failed_consensus=True,
    min_mean_agree=0.90,
):
    """Scans a coordinate-sorted BAM or `.wra.cram` sequentially with per-chromosome flushing."""
    import pysam

    is_cram = _is_cram_path(bam_path)
    if is_cram and not reference_fasta:
        raise ValueError(f"reference_fasta is required to read CRAM archive {bam_path}")
    effective_q = detect_q_mode(bam_path, q_mode=q_mode)
    open_mode = "rc" if is_cram else "rb"
    open_kwargs = {"reference_filename": str(reference_fasta)} if is_cram else {}

    fasta = pysam.FastaFile(str(reference_fasta)) if reference_fasta and Path(reference_fasta).exists() else None
    ref_getter = None
    if fasta is not None:
        def ref_getter(chrom, start_1, end_1):
            return fasta.fetch(chrom, max(0, start_1 - 1), end_1)

    sites = []

    def flush(cur_left, cur_right, cur_mates):
        if cur_left and cur_right:
            found = pair_break_clusters(
                cur_left,
                cur_right,
                min_reads=min_reads,
                max_gap=max_gap,
                ref_getter=ref_getter,
                mate_anchors=cur_mates if include_mates else None,
                min_mean_agree=min_mean_agree,
            )
            sites.extend(found)

    try:
        with pysam.AlignmentFile(str(bam_path), open_mode, **open_kwargs) as bam:
            it = bam.fetch(region=region) if region else bam.fetch(until_eof=True)
            cur_chrom = None
            cur_left, cur_right = [], []
            cur_mates = defaultdict(list)
            for rec in it:
                if rec.is_unmapped or rec.is_secondary or rec.is_duplicate:
                    continue
                chrom = rec.reference_name
                if chrom is None:
                    continue
                if cur_chrom is not None and chrom != cur_chrom:
                    flush(cur_left, cur_right, cur_mates)
                    cur_left, cur_right = [], []
                    cur_mates = defaultdict(list)
                cur_chrom = chrom
                seq = rec.query_sequence
                if not seq:
                    continue
                if include_mates and rec.mate_is_unmapped:
                    bk = (chrom, rec.reference_start // 1000)
                    bucket = cur_mates[bk]
                    if len(bucket) < max_mates_per_bin:
                        bucket.append(seq)
                if rec.mapping_quality < mapq_min:
                    continue
                ops = rec.cigartuples
                if not ops:
                    continue
                host_len = max(0, (rec.reference_end or rec.reference_start) - rec.reference_start)
                if ops[0][0] == 4 and ops[0][1] >= min_clip:
                    cur_right.append((chrom, rec.reference_start + 1, seq[:ops[0][1]], rec.reference_end, host_len))
                if ops[-1][0] == 4 and ops[-1][1] >= min_clip:
                    cur_left.append((chrom, rec.reference_end, seq[-ops[-1][1]:], rec.reference_start, host_len))
            flush(cur_left, cur_right, cur_mates)
    finally:
        if fasta is not None:
            fasta.close()

    if drop_failed_consensus:
        sites = [s for s in sites if s.get("consensus_ok", True)]
    for site in sites:
        site["q_mode"] = effective_q
        site["baseq_mean"] = None if effective_q == "drop" else site.get("baseq_mean")
        if classifier_index is not None:
            probe = site["merged_contig"] or (site["left_contig"] + _STUB_SPACER + site["right_contig"])
            site["classification"] = classify_contig(probe, classifier_index, k=k)
    sites.sort(key=lambda c: (-int(c["merged"]), -c["total_clips"], c["chr"], c["left_pos"]))
    return sites


def write_contigs_fasta(sites, fasta_path):
    """Writes assembled candidate contigs to FASTA for offline MMseqs2 / BLAST classification."""
    path = Path(fasta_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for i, site in enumerate(sites, 1):
            contig_id = site.get("contig_id") or f"{site['chr']}:{site['left_pos']}-{site['right_pos']}#{i}"
            site["contig_id"] = contig_id
            seq = site.get("merged_contig") or (site.get("left_contig", "") + _STUB_SPACER + site.get("right_contig", ""))
            if seq:
                fh.write(f">{contig_id}\n{seq}\n")
    return path


def _merge_intervals(intervals):
    """Merges 1-indexed inclusive `(lo, hi)` intervals."""
    if not intervals:
        return []
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals)
    merged = [list(ordered[0])]
    for lo, hi in ordered[1:]:
        if lo <= merged[-1][1] + 1:
            if hi > merged[-1][1]:
                merged[-1][1] = hi
        else:
            merged.append([lo, hi])
    return [(lo, hi) for lo, hi in merged]


def parse_mmseqs_tsv(
    tsv_path,
    min_pident=85.0,
    min_alnlen=50,
    min_bits=75.0,
    max_evalue=1e-10,
    human_margin=25.0,
    min_qcov=0.0,
):
    """Parses 6- or 11-column MMseqs2/BLAST TSV (`query target pident alnlen evalue bits [qstart qend qlen tstart tend]`).

    Merges non-overlapping query HSPs per `(query, target)` so circularly split viral inserts combine
    coverage and bitscore, applies bitscore/E-value/length/qcov floors (with a strict chimeric exemption
    for >=150 bp, >=150 bits, <=1e-20 foreign spans), and vetoes foreign hits only when a `HUMAN_SELF|`
    hit scoring within `human_margin` bits overlaps >=50% of the shorter span (or has no coords).
    """
    hits = {}
    human_raw = {}
    grouped = {}
    path = Path(tsv_path)
    if not path.exists():
        return hits
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 6:
                continue
            qid, target = cols[0], cols[1]
            try:
                pident = float(cols[2])
                alnlen = int(float(cols[3]))
                evalue = float(cols[4])
                bits = float(cols[5])
            except ValueError:
                continue
            qstart = qend = qlen = tstart = tend = None
            if len(cols) >= 11:
                try:
                    qstart = int(float(cols[6]))
                    qend = int(float(cols[7]))
                    qlen = int(float(cols[8]))
                    tstart = int(float(cols[9]))
                    tend = int(float(cols[10]))
                except ValueError:
                    qstart = qend = qlen = tstart = tend = None
            is_human = target.startswith("HUMAN_SELF|")
            if is_human:
                if qstart is not None and qend is not None and qstart > 0 and qend > 0:
                    human_raw.setdefault(qid, []).append((min(qstart, qend), max(qstart, qend), bits))
                else:
                    human_raw.setdefault(qid, []).append((None, None, bits))
            if pident < min_pident or alnlen < min_alnlen or bits < min_bits or evalue > max_evalue:
                continue
            entry = {
                "target": target,
                "pident": pident,
                "alnlen": alnlen,
                "evalue": evalue,
                "bits": bits,
            }
            if qstart is not None and qend is not None:
                entry["qstart"] = qstart
                entry["qend"] = qend
                entry["qlen"] = qlen
                entry["tstart"] = tstart
                entry["tend"] = tend
            grouped.setdefault(qid, {}).setdefault(target, []).append(entry)

    def _merge_target_hsps(hsps):
        coord_hsps = [h for h in hsps if (h.get("qstart") or 0) > 0 and (h.get("qend") or 0) > 0]
        if not coord_hsps:
            return max(hsps, key=lambda h: h["bits"])
        best_hsp = max(coord_hsps, key=lambda h: h["bits"])
        intervals = _merge_intervals([(h["qstart"], h["qend"]) for h in coord_hsps])
        merged_qspan = sum(hi - lo + 1 for lo, hi in intervals)
        # Greedily sum bits only for HSPs mostly non-overlapping with higher-scoring ones
        chosen = []
        merged_bits = 0.0
        for h in sorted(coord_hsps, key=lambda x: x["bits"], reverse=True):
            lo, hi = min(h["qstart"], h["qend"]), max(h["qstart"], h["qend"])
            hlen = max(1, hi - lo + 1)
            ov = sum(max(0, min(hi, chi) - max(lo, clo) + 1) for clo, chi in chosen)
            if ov <= 0.25 * hlen:
                chosen.append((lo, hi))
                merged_bits += h["bits"]
        return {
            "target": best_hsp["target"],
            "pident": best_hsp["pident"],
            "alnlen": max(best_hsp["alnlen"], merged_qspan),
            "evalue": best_hsp["evalue"],
            "bits": merged_bits,
            "qstart": best_hsp["qstart"],
            "qend": best_hsp["qend"],
            "qlen": best_hsp.get("qlen") or 0,
            "tstart": best_hsp.get("tstart"),
            "tend": best_hsp.get("tend"),
            "merged_qspan": merged_qspan,
            "q_intervals": intervals,
        }

    def _vetoed_by_human(cand, h_hits):
        if not h_hits:
            return False
        f_ints = cand.get("q_intervals")
        f_span = cand.get("merged_qspan") or 0
        thresh = cand["bits"] - human_margin
        for h_lo, h_hi, h_bits in h_hits:
            if h_bits < thresh:
                continue
            if h_lo is None or not f_ints or f_span <= 0:
                return True
            ov = sum(max(0, min(h_hi, hi) - max(h_lo, lo) + 1) for lo, hi in f_ints)
            if ov >= 0.50 * min(f_span, max(1, h_hi - h_lo + 1)):
                return True
        return False

    for qid, by_target in grouped.items():
        foreign_cands = []
        best_human_entry = None
        for target, hsps in by_target.items():
            cand = _merge_target_hsps(hsps)
            if target.startswith("HUMAN_SELF|"):
                if best_human_entry is None or cand["bits"] > best_human_entry["bits"]:
                    best_human_entry = cand
                continue
            qlen = cand.get("qlen") or 0
            eff_qspan = cand.get("merged_qspan", cand["alnlen"])
            if min_qcov > 0.0 and qlen > 0:
                qcov_ok = (eff_qspan / qlen) >= min_qcov
                chimeric_ok = (
                    eff_qspan >= 150
                    and cand["bits"] >= 150.0
                    and cand["evalue"] <= 1e-20
                    and cand["pident"] >= min_pident
                )
                if not (qcov_ok or chimeric_ok):
                    continue
            foreign_cands.append(cand)
        foreign_cands.sort(key=lambda c: c["bits"], reverse=True)
        h_hits = human_raw.get(qid)
        winner = next((c for c in foreign_cands if not _vetoed_by_human(c, h_hits)), None)
        if winner is not None:
            hits[qid] = winner
        elif best_human_entry is not None and (
            not foreign_cands or best_human_entry["bits"] >= foreign_cands[0]["bits"]
        ):
            hits[qid] = best_human_entry
    return hits


def _aligned_flank_len(site, hit):
    """Returns effective aligned-query denominator (merged contig len, or aligned flank len for stubs)."""
    if site.get("merged"):
        return len(site.get("merged_contig") or "")
    l_len = len(site.get("left_contig") or "")
    r_len = len(site.get("right_contig") or "")
    if hit.get("qstart") and hit.get("qend"):
        qs, qe = min(hit["qstart"], hit["qend"]), max(hit["qstart"], hit["qend"])
        if qe <= l_len and l_len > 0:
            return l_len
        if qs > l_len + _STUB_SPACER_LEN and r_len > 0:
            return r_len
        return max(l_len, r_len)
    lo, hi = min(l_len, r_len), max(l_len, r_len)
    return hi if (lo == 0 or hit["alnlen"] > lo) else lo


def attach_external_hits(sites, hits, min_qcov=0.50):
    """Attaches parsed MMseqs2/BLAST hits to candidate sites using `contig_id` and flank-aware `qcov`."""
    matched = 0
    for site in sites:
        cid = site.get("contig_id") or f"{site['chr']}:{site['left_pos']}-{site['right_pos']}"
        hit = hits.get(cid)
        denom = _aligned_flank_len(site, hit) if hit else 0
        qcov = (hit["alnlen"] / denom) if (hit and denom > 0) else None
        if hit and (qcov is None or qcov >= min_qcov):
            cls = {
                "status": "known_match",
                "top_hit": hit["target"],
                "hits": hit["alnlen"],
                "pident": hit["pident"],
                "evalue": hit["evalue"],
                "bits": hit["bits"],
                "source": "mmseqs2",
            }
            if qcov is not None:
                cls["qcov"] = round(qcov, 4)
            for key in ("qstart", "qend", "qlen", "tstart", "tend"):
                if key in hit:
                    cls[key] = hit[key]
            site["classification"] = cls
            matched += 1
        elif hit is not None or "classification" not in site:
            site["classification"] = {"status": "novel_or_unclassified", "top_hit": None, "hits": 0, "kmer_fraction": 0.0, "matches": []}
    return matched


def sites_to_loci(sample_name, sites, start_id=1):
    """Converts assembled denovo sites into `loci.py`-compatible dicts for `results.rerank()`."""
    loci = []
    for offset, site in enumerate(sites):
        lid = start_id + offset
        cls = site.get("classification") or {}
        donor_name = cls.get("top_hit") or "assembled_unknown"
        l_len = len(site.get("left_contig") or "")
        r_len = len(site.get("right_contig") or "")
        merged_len = len(site.get("merged_contig") or "")
        tstart = cls.get("tstart")
        tend = cls.get("tend")
        has_coords = isinstance(tstart, int) and isinstance(tend, int) and tstart >= 1 and tend >= 1
        if has_coords:
            qs, qe = cls.get("qstart"), cls.get("qend")
            q_fwd = (qs <= qe) if (isinstance(qs, int) and isinstance(qe, int)) else True
            orient = "+" if (q_fwd == (tstart <= tend)) else "-"
            if isinstance(qs, int) and isinstance(qe, int) and qs >= 1 and qe >= 1:
                qlo, qhi = min(qs, qe), max(qs, qe)
                t_lo, t_hi = (tstart, tend) if qs <= qe else (tend, tstart)
                if site.get("merged"):
                    left_donor = t_lo if qlo <= 3 else None
                    right_donor = t_hi if (merged_len > 0 and qhi >= merged_len - 2) else None
                else:
                    left_donor = t_lo if (l_len > 0 and qlo <= 3) else None
                    right_donor = t_hi if (r_len > 0 and qhi >= l_len + _STUB_SPACER_LEN + r_len - 2) else None
            else:
                left_donor, right_donor = None, None
            locus_donor = [min(tstart, tend), max(tstart, tend)]
        else:
            orient = None
            left_donor, right_donor = None, None
            locus_donor = [0, 0]
        bp_left = {
            "recipient": site["left_pos"],
            "flank": "L",
            "orientation": orient if left_donor is not None else None,
            "donor_chrom": donor_name,
            "donor": left_donor,
            "reads": site["left_clips"],
            "split": site["left_clips"],
            "clipped": site["left_clips"],
            "fragments": site["left_clips"],
            "microhomology": None,
            "reach": [site["left_host_len"], min(150, l_len)] if site.get("left_host_len") else None,
        }
        bp_right = {
            "recipient": site["right_pos"],
            "flank": "R",
            "orientation": orient if right_donor is not None else None,
            "donor_chrom": donor_name,
            "donor": right_donor,
            "reads": site["right_clips"],
            "split": site["right_clips"],
            "clipped": site["right_clips"],
            "fragments": site["right_clips"],
            "microhomology": None,
            "reach": [site["right_host_len"], min(150, r_len)] if site.get("right_host_len") else None,
        }
        q_mode = site.get("q_mode") or "keep"
        loci.append({
            "id": lid,
            "sample": sample_name,
            "key": f"{sample_name}:dn{lid}",
            "chr": site["chr"],
            "start": max(1, min(site["left_pos"], site["right_pos"]) - 50),
            "stop": max(site["left_pos"], site["right_pos"]) + 50,
            "reads": site["total_clips"],
            "pairs": site["total_clips"],
            "fragments": site["total_clips"],
            "types": ["split"],
            "kinds": {"assembled": site["total_clips"]},
            "split": site["total_clips"],
            "discordant": 0,
            "shared": 0,
            "unique": site["total_clips"],
            "viruses": {donor_name: site["total_clips"]},
            "donor": locus_donor,
            "score": float(2 * site["total_clips"]),
            "confidence": "medium" if site.get("supported_contig") else "low",
            "breakpoints": [bp_left, bp_right] if site["left_clips"] >= site["right_clips"] else [bp_right, bp_left],
            "detail": [],
            "source": "assembled",
            "q_mode": q_mode,
            "diversity": {
                "distinct_human_starts": site.get("distinct_starts", site["total_clips"]),
                "strand_biased": False,
                "dup_ratio": 1.0,
            },
            "junction_quality": {
                "baseq_mean": None if q_mode == "drop" else site.get("baseq_mean"),
                "mismatch_rate": site.get("overhang_mismatch_rate", 0.0),
                "overhang_mismatch_rate": site.get("overhang_mismatch_rate", 0.0),
            },
            "assembly": {
                "assembly_mode": site.get("assembly_mode", "two_flank_stubs"),
                "merged": site.get("merged", False),
                "mean_agreement": site.get("mean_agreement", 0.0),
                "max_depth": site.get("max_depth", 0),
                "low_complexity": site.get("low_complexity", False),
                "consensus_ok": site.get("consensus_ok", False),
                "supported_contig": site.get("supported_contig", False),
                "tsd_bp": site.get("tsd_bp", 0),
                "contig_len": len(site.get("merged_contig") or max(site.get("left_contig") or "", site.get("right_contig") or "", key=len)),
                "contig_seq": (site.get("merged_contig") or max(site.get("left_contig") or "", site.get("right_contig") or "", key=len))[:600],
                "classification": cls,
            },
        })
    return loci
