"""Clonality, allele-fraction, start-position diversity, and strand-balance metrics.

Computes metrics that distinguish clonal/germline insertions from PCR duplicates, single-strand
sequencing artifacts, and ultra-low-fraction contamination chimeras. Standard library only
(pysam is imported lazily only when querying a BAM directly).
"""
import math


def binomial_two_sided_p(k, n, p=0.5):
    """Exact two-sided binomial p-value for small/medium n, normal approximation for large n."""
    if n <= 0:
        return 1.0
    k = max(0, min(n, int(k)))
    if n <= 200:
        probs = [math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                          + i * math.log(p) + (n - i) * math.log(1 - p))
                 for i in range(n + 1)]
        target = probs[k] * (1 + 1e-12)
        return min(1.0, sum(pr for pr in probs if pr <= target))
    mean = n * p
    sd = math.sqrt(n * p * (1 - p))
    z = abs(k - mean) / max(sd, 1e-9)
    return min(1.0, math.erfc(z / math.sqrt(2.0)))


def wilson_ci(k, n, z=1.959963984540054):
    """95% Wilson score interval for proportion k/n."""
    if n <= 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def diversity_and_strand(pairs):
    """Start-position diversity and strand balance across Evidence objects or stored `detail` rows.

    Returns dict with distinct_human_starts, distinct_donor_starts, human_plus, human_minus,
    donor_plus, donor_minus, strand_bias_p, and dup_ratio.
    """
    h_starts, d_starts = set(), set()
    h_plus = h_minus = d_plus = d_minus = 0
    seen_frag = set()
    total = 0
    for item in pairs:
        total += 1
        if isinstance(item, (list, tuple)) and len(item) >= 4:
            # detail row: [kind, name, near, far, flags]
            near = [(None, p[0], p[1], p[4]) for p in item[2]]
            far = [(None, p[0], p[1], p[4]) for p in item[3]]
            key = tuple(sorted((side, st, s if st == "+" else e) for side, group in ((0, near), (1, far)) for _, s, e, st in group))
        else:
            # Evidence object
            near = [(s.chrom, s.start, s.end, s.strand) for mate in item.recipient for s in mate if s.primary]
            far = [(s.chrom, s.start, s.end, s.strand) for mate in item.donor for s in mate if s.primary]
            key = tuple(sorted((side, c, st, s if st == "+" else e) for side, group in ((0, near), (1, far)) for c, s, e, st in group))
        if key in seen_frag:
            continue
        seen_frag.add(key)
        for c, s, e, st in near:
            h_starts.add((c, st, s if st == "+" else e) if c is not None else (st, s if st == "+" else e))
            if st == "+":
                h_plus += 1
            elif st == "-":
                h_minus += 1
        for c, s, e, st in far:
            d_starts.add((c, st, s if st == "+" else e) if c is not None else (st, s if st == "+" else e))
            if st == "+":
                d_plus += 1
            elif st == "-":
                d_minus += 1
    unique_frags = len(seen_frag)
    h_total = h_plus + h_minus
    p_val = binomial_two_sided_p(h_plus, h_total, 0.5) if h_total >= 4 else 1.0
    return {
        "distinct_human_starts": len(h_starts),
        "distinct_donor_starts": len(d_starts),
        "human_plus": h_plus,
        "human_minus": h_minus,
        "donor_plus": d_plus,
        "donor_minus": d_minus,
        "strand_bias_p": round(p_val, 5),
        "strand_biased": bool(h_total >= 6 and p_val < 0.001),
        "dup_ratio": round(total / unique_frags, 2) if unique_frags else 0.0,
    }


def allele_fraction(alt_fragments, ref_depth):
    """Estimates variant allele fraction (VAF) and clonality class from alt fragments vs ref depth."""
    alt = max(0, int(alt_fragments))
    if ref_depth is None:
        return {"vaf": None, "ci_low": None, "ci_high": None, "alt": alt, "ref": None, "clonality": "unknown_archive_depth"}
    ref = max(0, int(ref_depth))
    total = alt + ref
    if total == 0:
        return {"vaf": None, "ci_low": None, "ci_high": None, "alt": alt, "ref": ref, "clonality": "unknown"}
    vaf = alt / total
    lo, hi = wilson_ci(alt, total)
    if hi >= 0.45 and vaf >= 0.30:
        clonality = "germline_like"
    elif vaf >= 0.10:
        clonality = "clonal_somatic"
    elif vaf >= 0.02:
        clonality = "subclonal"
    else:
        clonality = "low_af_or_artifact"
    return {
        "vaf": round(vaf, 4),
        "ci_low": lo,
        "ci_high": hi,
        "alt": alt,
        "ref": ref,
        "clonality": clonality,
    }


def is_archive_cram(bam_path):
    """Returns True for Wallaby-lossless `.wra.cram` archives that drop clean ref-spanning pairs."""
    import json
    from pathlib import Path
    path = Path(bam_path)
    name = path.name
    if name.lower().endswith(".wra.cram"):
        return True
    sidecars = [path.with_suffix(".wra.json")]
    if name.lower().endswith(".cram"):
        sidecars.insert(0, path.with_name(name[:-len(".cram")] + ".wra.json"))
    for sc in sidecars:
        if sc.exists():
            try:
                meta = json.loads(sc.read_text(encoding="utf-8"))
                if "schema" in meta and "reasons" in meta:
                    return True
            except (OSError, ValueError):
                pass
    return False


def local_ref_depth(bam_path, chrom, pos, window=20, reference_fasta=None, allow_archive=False):
    """Counts properly aligned reference-spanning reads across [pos-window, pos+window].

    Returns `None` on Wallaby Profile B `.wra.cram` archives unless `allow_archive=True`, because
    clean reference-spanning pairs were stripped during archiving.
    """
    if not allow_archive and is_archive_cram(bam_path):
        return None
    import pysam
    target = max(0, int(pos) - 1)
    start = max(0, target - window)
    end = target + window + 1
    is_cram = str(bam_path).lower().endswith(".cram")
    if is_cram and not reference_fasta:
        raise ValueError(f"reference_fasta is required to read CRAM file {bam_path}")
    open_mode = "rc" if is_cram else "rb"
    open_kwargs = {"reference_filename": str(reference_fasta)} if is_cram else {}
    count = 0
    with pysam.AlignmentFile(str(bam_path), open_mode, **open_kwargs) as bam:
        for rec in bam.fetch(chrom, start, end):
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
                continue
            if rec.mapping_quality >= 20 and rec.reference_start <= target and (rec.reference_end or 0) >= target + 1:
                count += 1
    return count
