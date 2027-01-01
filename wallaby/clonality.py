"""Clonality, allele-fraction, start-position diversity, and strand-balance metrics.

Computes metrics that distinguish clonal/germline insertions from PCR duplicates, single-strand
sequencing artifacts, and ultra-low-fraction contamination chimeras. Standard library only
(pysam is imported lazily only when querying a BAM directly).
"""
import math
from pathlib import Path


def _log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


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


def genotype_likelihood(alt, ref, beta=0.05):
    """Sniffles2-style diploid binomial genotype call returning `(gt, gq)`.

    Evaluates 0/0 (`p=beta`), 0/1 (`p=0.5`), and 1/1 (`p=1-beta`) in log space and returns
    the MAP genotype and Phred-scaled posterior quality capped at 99.
    """
    a, r = max(0, int(alt)), max(0, int(ref))
    if a + r == 0:
        return "./.", 0
    b = min(0.499999, max(1e-6, float(beta)))
    lls = {
        "0/0": a * math.log(b) + r * math.log1p(-b),
        "0/1": (a + r) * math.log(0.5),
        "1/1": a * math.log1p(-b) + r * math.log(b),
    }
    gt = max(lls, key=lls.get)
    ll_best = lls[gt]
    others = [v for k, v in lls.items() if k != gt]
    m_other = max(others)
    log_other = m_other + math.log(sum(math.exp(v - m_other) for v in others))
    log_all = max(ll_best, log_other) + math.log1p(math.exp(-abs(ll_best - log_other)))
    gq = min(99, max(0, int(round(-10.0 * (log_other - log_all) / math.log(10.0)))))
    return gt, gq


def binomial_two_sided_p(k, n, p=0.5, exact=False):
    """Two-sided binomial p-value (exact for n <= 200 or when `exact=True`, else normal approx)."""
    k, n = int(k), int(n)
    if exact:
        if n <= 0 or not (0.0 < p < 1.0):
            return 1.0
        if k < 0 or k > n:
            return 0.0
        lp, lq = math.log(p), math.log(1.0 - p)
        probs = [math.exp(_log_comb(n, i) + i * lp + (n - i) * lq) for i in range(n + 1)]
        p_obs = probs[k]
        return min(1.0, sum(pr for pr in probs if pr <= p_obs + 1e-12))
    if n <= 0:
        return 1.0
    k = max(0, min(n, k))
    if n <= 200:
        probs = [math.exp(_log_comb(n, i) + i * math.log(p) + (n - i) * math.log(1 - p))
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


def _clonality_class(vaf, ci_high):
    if ci_high >= 0.45 and vaf >= 0.30:
        return "germline_like"
    if vaf >= 0.10:
        return "clonal_somatic"
    if vaf >= 0.02:
        return "subclonal"
    return "low_af_or_artifact"


def allele_fraction(alt_fragments, ref_span):
    """Estimates VAF (`alt / (alt + ref_span)`) strictly from alt vs uninterrupted ref-spanning alleles.

    Do NOT pass total sequencing depth as `ref_span`; use `vaf_from_total_depth()` for total-depth tracks.
    """
    alt = max(0, int(alt_fragments))
    if ref_span is None:
        return {"vaf": None, "ci_low": None, "ci_high": None, "alt": alt, "ref": None, "clonality": "unknown_archive_depth"}
    ref = max(0, int(ref_span))
    total = alt + ref
    if total == 0:
        return {"vaf": None, "ci_low": None, "ci_high": None, "alt": alt, "ref": ref, "clonality": "unknown"}
    vaf = alt / total
    lo, hi = wilson_ci(alt, total)
    return {
        "vaf": round(vaf, 4),
        "ci_low": lo,
        "ci_high": hi,
        "alt": alt,
        "ref": ref,
        "clonality": _clonality_class(vaf, hi),
    }


def vaf_from_total_depth(alt_fragments, total_depth):
    """Estimates VAF (`min(1.0, alt / total_depth)`) from alt fragments and TOTAL pre-archive depth.

    Avoids double-counting `alt` in the denominator. Flags `vaf_depth_mismatch=True` when
    `alt > total_depth` (e.g. 1-kb bin smoothing mismatch) without diluting the denominator.
    """
    alt = max(0, int(alt_fragments))
    if total_depth is None:
        return {
            "vaf": None, "ci_low": None, "ci_high": None,
            "alt": alt, "ref": None, "total_depth": None,
            "clonality": "unknown_archive_depth", "vaf_depth_mismatch": False,
        }
    total = max(0, int(total_depth))
    if total == 0:
        return {
            "vaf": None, "ci_low": None, "ci_high": None,
            "alt": alt, "ref": 0, "total_depth": 0,
            "clonality": "unknown", "vaf_depth_mismatch": False,
        }
    mismatch = alt > total
    eff_alt = min(alt, total)
    vaf = eff_alt / total
    lo, hi = wilson_ci(eff_alt, total)
    return {
        "vaf": round(vaf, 4),
        "ci_low": lo,
        "ci_high": hi,
        "alt": alt,
        "ref": max(0, total - alt),
        "total_depth": total,
        "clonality": _clonality_class(vaf, hi),
        "vaf_depth_mismatch": mismatch,
    }


def is_archive_cram(bam_path):
    """Returns True for Wallaby-lossless `.wra.cram` archives that drop clean ref-spanning pairs."""
    import json
    from pathlib import Path
    path = Path(bam_path)
    name = path.name
    low = name.lower()
    if low.endswith(".wra.cram"):
        return True
    sidecars = [path.with_suffix(".wra.json")]
    if low.endswith(".cram"):
        stem = name[:-len(".wra.cram")] if low.endswith(".wra.cram") else name[:-len(".cram")]
        sidecars.insert(0, path.with_name(stem + ".wra.json"))
    for sc in sidecars:
        if sc.exists():
            try:
                meta = json.loads(sc.read_text(encoding="utf-8"))
                if "schema" in meta and (
                    "reasons" in meta or isinstance((meta.get("filter") or {}).get("reasons"), dict)
                ):
                    return True
            except (OSError, ValueError):
                pass
    return False


_DEPTH_CACHE = {}


def _sibling_depth_path(bam_path):
    path = Path(bam_path)
    name = path.name
    if name.lower().endswith(".wra.cram"):
        return path.with_name(name[:-len(".wra.cram")] + ".wra.depth.gz")
    if name.lower().endswith(".cram"):
        return path.with_name(name[:-len(".cram")] + ".wra.depth.gz")
    return path.with_suffix(".wra.depth.gz")


def read_depth_track(depth_path, chrom, pos):
    """Reads estimated per-base depth at 1-based `(chrom, pos)` from a `.wra.depth.gz` 1-kb uint16 track."""
    import gzip
    import json
    import struct
    from pathlib import Path
    p = Path(depth_path)
    if not p.exists():
        return None
    st = p.stat()
    cache_key = (str(p), st.st_size, st.st_mtime_ns)
    loaded = _DEPTH_CACHE.get(cache_key)
    if loaded is None:
        with gzip.open(p, "rb") as fh:
            hdr = json.loads(fh.readline().decode("utf-8"))
            raw = fh.read()
        bin_bp = int(hdr.get("bin_bp", 1024))
        mean_rl = float(hdr.get("mean_read_len", 150.0))
        offsets = {}
        off = 0
        for cname, n_bins in hdr.get("chroms") or []:
            nb = int(n_bins)
            offsets[cname] = (off, nb)
            off += nb * 2
        loaded = (bin_bp, mean_rl, offsets, raw)
        if len(_DEPTH_CACHE) >= 4:
            _DEPTH_CACHE.clear()
        _DEPTH_CACHE[cache_key] = loaded
    bin_bp, mean_rl, offsets, raw = loaded
    span = offsets.get(chrom)
    if span is None:
        return None
    off, n_bins = span
    bi = max(0, (int(pos) - 1) // bin_bp)
    if bi >= n_bins:
        return None
    val_off = off + bi * 2
    if val_off + 2 > len(raw):
        return None
    cnt = struct.unpack_from("<H", raw, val_off)[0]
    return int(round(cnt * mean_rl / bin_bp))


def local_ref_depth(bam_path, chrom, pos, window=20, reference_fasta=None, allow_archive=False):
    """Counts properly aligned reference-spanning reads across [pos-window, pos+window].

    On Wallaby Profile B `.wra.cram` archives, reads the pre-archive 1-kb coverage track
    (`<sample>.wra.depth.gz`) when available; otherwise returns `None` unless `allow_archive=True`.
    """
    if not allow_archive and is_archive_cram(bam_path):
        dp = _sibling_depth_path(bam_path)
        if dp.exists():
            return read_depth_track(dp, chrom, pos)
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


MIN_VAF_REF_DEPTH = 8


def annotate_transfer_vaf(transfers, archive_dir, loci=None, *, min_ref_depth=MIN_VAF_REF_DEPTH):
    """Attaches `vaf` and `clonality` to transfers using archived `<sample>.wra.depth.gz` 1-kb TOTAL-depth tracks.

    Uses `vaf_from_total_depth()` so `alt` is never double-counted in the denominator, and guards on
    `total_depth >= min_ref_depth` (default 8) so zero-MAPQ or unmappable regions never emit spurious
    `vaf = 1.0`. Flags `vaf_depth_mismatch=True` when `alt > total_depth`. Returns count of annotated transfers.
    """
    if not archive_dir or not transfers:
        return 0
    from pathlib import Path
    root = Path(archive_dir)
    if not root.is_dir():
        return 0
    depth_files = {}
    for dp in root.glob("*.wra.depth.gz"):
        if dp.is_file():
            depth_files[dp.name[:-len(".wra.depth.gz")]] = dp
    if not depth_files:
        return 0

    by_loc = {loc["key"]: loc for loc in (loci or ()) if isinstance(loc, dict) and loc.get("key")}
    annotated = 0
    for tr in transfers:
        chrom = tr.get("chr") or ""
        if not chrom:
            continue
        bp = tr.get("breakpoint") or {}
        pos = bp.get("recipient")
        if pos is None:
            start = tr.get("start")
            stop = tr.get("stop")
            if start is None or stop is None:
                continue
            pos = (int(start) + int(stop)) // 2

        sample_frags = {}
        if tr.get("by_sample"):
            for row in tr["by_sample"]:
                sn = row.get("sample")
                if sn:
                    sample_frags[sn] = sample_frags.get(sn, 0) + int(row.get("fragments") or 0)
        elif by_loc and tr.get("loci"):
            for key in tr["loci"]:
                loc = by_loc.get(key)
                if loc and loc.get("sample"):
                    sn = loc["sample"]
                    sample_frags[sn] = sample_frags.get(sn, 0) + int(loc.get("fragments") or 0)
        elif tr.get("samples"):
            samps = list(tr["samples"])
            if len(samps) == 1:
                sample_frags[samps[0]] = int(tr.get("fragments") or 0)

        matched_tracks = [sn for sn in sample_frags if sn in depth_files]
        if not matched_tracks:
            continue

        alt_sum = 0
        total_depth_sum = 0
        used_any = False
        for sn in matched_tracks:
            td = read_depth_track(depth_files[sn], chrom, pos)
            if td is None or td < min_ref_depth:
                continue
            alt_sum += max(0, int(sample_frags[sn]))
            total_depth_sum += int(td)
            used_any = True

        if not used_any or total_depth_sum < min_ref_depth:
            tr.pop("vaf", None)
            tr.pop("clonality", None)
            tr.pop("vaf_depth_mismatch", None)
            continue
        af = vaf_from_total_depth(alt_sum, total_depth_sum)
        if af["vaf"] is not None:
            tr["vaf"] = af["vaf"]
            tr["clonality"] = af["clonality"]
            if af["vaf_depth_mismatch"]:
                tr["vaf_depth_mismatch"] = True
            else:
                tr.pop("vaf_depth_mismatch", None)
            annotated += 1
        else:
            tr.pop("vaf", None)
            tr.pop("clonality", None)
            tr.pop("vaf_depth_mismatch", None)
    return annotated
