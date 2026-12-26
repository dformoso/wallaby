"""Long-read sibling engine for PacBio HiFi and Oxford Nanopore (ONT R10.4.1) WGS.

Provides:
  * Align command builders (`minimap2 -ax map-hifi`; ONT piped via `samtools fastq -T MM,ML,Mm,Ml,dx | minimap2 -ax map-ont -Y -y`)
  * Strict mammalian 5mC CpG parser for `MM`/`ML` (`Mm`/`Ml`) tags that handles reverse-strand reads
    and explicitly discards bacterial 6mA (`A+a`) and 4mC (`C+21839`) modifications
  * Single-read uninterrupted `host-insert-host` calling with CpG-island masking and duplex (`dx:i:1`) tracking
  * Locked compact JSON sidecar (`transfer.meth` + `locus.long_reads`, <=10 reads/locus, <=32-char `cpg_bins`)
  * ROI-only BAM slicer so `D:\\wallaby_archive` keeps MBs instead of 30-100 GB per long-read run
  * Optional matched-sample cis Hi-C confirmation hook (skips low-VAF somatic inserts; trans-only never confirms)
"""
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MM_HEAD_RE = re.compile(r"^([ACGTUN])([+-])([a-zA-Z]+|\d+)([.?]?)$")


def _revcomp(seq):
    return seq.translate(_TRANS)[::-1]


def build_align_cmd(input_path, recipient_ref, platform="ont", threads=8):
    """Returns `(fastq_cmd_or_None, minimap2_cmd)` preserving `MM`/`ML`/`dx` tags.

    Uses lowercase `-y` to copy FASTQ header comments to SAM tags and uppercase `-Y` so
    supplementary alignments are soft-clipped rather than hard-clipped.
    """
    inp = str(input_path)
    is_bam = inp.lower().endswith((".bam", ".ubam", ".cram", ".sam"))
    is_sra = inp.lower().endswith(".sra")
    preset = "map-hifi" if platform == "hifi" else "map-ont"
    tags = "MM,ML,Mm,Ml,dx" if platform == "ont" else "MM,ML,Mm,Ml"
    if is_bam:
        fq_cmd = ["samtools", "fastq", "-T", tags, inp]
        mm_cmd = ["minimap2", "-ax", preset, "-Y", "-y", "--secondary=no", "-t", str(threads), str(recipient_ref), "-"]
        return fq_cmd, mm_cmd
    if is_sra:
        fq_cmd = ["fastq-dump", "--stdout", "--skip-technical", inp]
        mm_cmd = ["minimap2", "-ax", preset, "-Y", "-y", "--secondary=no", "-t", str(threads), str(recipient_ref), "-"]
        return fq_cmd, mm_cmd
    mm_cmd = ["minimap2", "-ax", preset, "-Y", "-y", "--secondary=no", "-t", str(threads), str(recipient_ref), inp]
    return None, mm_cmd


def align_long_reads(input_path, recipient_ref, out_bam, platform="ont", threads=8):
    """Aligns HiFi or ONT reads to `recipient_ref` while preserving `MM`/`ML`/`dx`, coordinate-sorted & indexed."""
    fq_cmd, mm_cmd = build_align_cmd(input_path, recipient_ref, platform=platform, threads=threads)
    out_bam = str(out_bam)
    sort_cmd = ["samtools", "sort", "-@", str(max(1, min(4, threads))), "-o", out_bam, "-"]
    if fq_cmd is not None:
        p1 = subprocess.Popen(fq_cmd, stdout=subprocess.PIPE)
        p2 = subprocess.Popen(mm_cmd, stdin=p1.stdout, stdout=subprocess.PIPE)
        p1.stdout.close()
        p3 = subprocess.Popen(sort_cmd, stdin=p2.stdout)
        p2.stdout.close()
        rc3, rc2, rc1 = p3.wait(), p2.wait(), p1.wait()
        if rc1 or rc2 or rc3:
            raise RuntimeError(f"Long-read alignment pipeline failed (codes {rc1}, {rc2}, {rc3})")
    else:
        p2 = subprocess.Popen(mm_cmd, stdout=subprocess.PIPE)
        p3 = subprocess.Popen(sort_cmd, stdin=p2.stdout)
        p2.stdout.close()
        rc3, rc2 = p3.wait(), p2.wait()
        if rc2 or rc3:
            raise RuntimeError(f"Long-read alignment pipeline failed (codes {rc2}, {rc3})")
    subprocess.run(["samtools", "index", out_bam], check=True)
    return Path(out_bam)


def extract_5mc_cpg_positions(seq, mm_tag, ml_tag, is_reverse=False, prob_threshold=0.5):
    """Extracts mammalian 5mC CpG calls from SAM `MM`/`ML` tags in aligned-read coordinates.

    Returns list of `(aligned_pos, prob_0_to_1)`.
    Explicitly discards bacterial 6mA (`A+a`), 4mC (`C+21839`), 5hmC (`C+h`), and non-CpG 5mC.
    When `is_reverse=True`, decodes `MM` offsets along the original 5'->3' read (`_revcomp(seq)`)
    and maps each qualifying CpG position back onto the aligned `seq` coordinate.
    """
    if not seq or not mm_tag or ml_tag is None:
        return []
    probs = list(ml_tag)
    orig = _revcomp(seq.upper()) if is_reverse else seq.upper()
    n = len(orig)
    if n == 0:
        return []

    ml_idx = 0
    hits = []
    for entry in mm_tag.strip().split(";"):
        if not entry:
            continue
        parts = entry.split(",")
        header = parts[0]
        m = _MM_HEAD_RE.match(header)
        if not m:
            continue
        base, strand, code, _mode = m.groups()
        deltas = [int(x) for x in parts[1:] if x != ""]
        stride = 1 if (not code or code.isdigit()) else len(code)
        raw_block = probs[ml_idx:ml_idx + len(deltas) * stride]
        ml_idx += len(deltas) * stride

        # Keep strictly mammalian 5mC (`m`): C+m (fwd CpG C) or G-m (rev CpG G), incl. concatenated multi-mod codes (e.g. C+hm)
        has_m = code == "m" or (not code.isdigit() and "m" in code)
        is_c_plus_m = base == "C" and strand == "+" and has_m
        is_g_minus_m = base == "G" and strand == "-" and has_m
        if not (is_c_plus_m or is_g_minus_m):
            continue
        m_off = 0 if code == "m" else code.index("m")
        block_probs = raw_block[m_off::stride]

        # Precompute positions of target canonical base in original 5'->3' read orientation
        positions = [i for i, ch in enumerate(orig) if ch == base]
        cursor = -1
        for delta, raw_p in zip(deltas, block_probs):
            cursor += delta + 1
            if cursor >= len(positions):
                break
            orig_pos = positions[cursor]
            # Strict CpG dinucleotide context in original 5'->3' read
            if is_c_plus_m:
                if orig_pos + 1 >= n or orig[orig_pos + 1] != "G":
                    continue
            else:
                if orig_pos <= 0 or orig[orig_pos - 1] != "C":
                    continue
            prob = max(0.0, min(1.0, raw_p / 255.0))
            if prob_threshold is not None and prob < prob_threshold:
                continue
            aligned_pos = (n - 1 - orig_pos) if is_reverse else orig_pos
            hits.append((aligned_pos, prob))
    hits.sort(key=lambda pair: pair[0])
    return hits


def is_cpg_island(seq):
    """Gardiner-Garden & Frommer heuristic: GC >= 50%, Obs/Exp CpG >= 0.60, length >= 200 bp."""
    s = (seq or "").upper()
    n = sum(1 for ch in s if ch in "ACGT")
    if n < 200:
        return False
    c_cnt = s.count("C")
    g_cnt = s.count("G")
    cg_cnt = sum(1 for i in range(len(s) - 1) if s[i:i + 2] == "CG")
    gc = (c_cnt + g_cnt) / n
    obs_exp = (cg_cnt * n) / max(1, c_cnt * g_cnt)
    return gc >= 0.50 and obs_exp >= 0.60


def load_cpg_islands(bed_path):
    """Loads CpG island intervals from a BED file as `{chrom: [(start_0, end_0), ...]}`."""
    out = defaultdict(list)
    path = Path(bed_path)
    if not path.exists():
        return out
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) >= 3:
                try:
                    out[cols[0]].append((int(cols[1]), int(cols[2])))
                except ValueError:
                    pass
    for chrom in out:
        out[chrom].sort()
    return out


def _overlaps_cgi(chrom, start, end, cpg_islands):
    if not cpg_islands:
        return False
    for s, e in cpg_islands.get(chrom, ()):
        if s <= end and e >= start:
            return True
    return False


def encode_cpg_bins(cpg_hits, read_len, n_bins=32):
    """Encodes per-base 5mC CpG probabilities into a <=32-char decile string (`0`-`9`, `.` = no CpG)."""
    if read_len <= 0 or n_bins <= 0:
        return ""
    width = min(32, n_bins)
    bins = [[] for _ in range(width)]
    for pos, prob in cpg_hits:
        idx = min(width - 1, max(0, int((pos / max(1, read_len)) * width)))
        bins[idx].append(prob)
    chars = []
    for bucket in bins:
        if not bucket:
            chars.append(".")
        else:
            mean_p = sum(bucket) / len(bucket)
            chars.append(str(min(9, max(0, int(mean_p * 10)))))
    return "".join(chars)


def _mean_phred(rec):
    quals = rec.query_qualities
    if quals is None or len(quals) == 0:
        return None
    return sum(quals) / len(quals)


def _extract_tags(rec):
    mm = None
    ml = None
    for k in ("MM", "Mm"):
        if rec.has_tag(k):
            mm = rec.get_tag(k)
            break
    for k in ("ML", "Ml"):
        if rec.has_tag(k):
            ml = rec.get_tag(k)
            break
    dx = int(rec.get_tag("dx")) if rec.has_tag("dx") else 0
    return mm, ml, 1 if dx == 1 else 0


def score_hic_cis_support(cis_contacts, trans_contacts, expected_cis_bg=0.5, vaf=None, min_cis=3, min_ratio=3.0, min_vaf=0.15):
    """Scores matched-sample cis Hi-C support for an integration.

    Skips low-VAF somatic inserts (`vaf < min_vaf`). Trans-only contacts (`cis_contacts == 0`)
    never confirm an insertion.
    """
    cis = max(0, int(cis_contacts))
    trans = max(0, int(trans_contacts))
    if vaf is not None and vaf < min_vaf:
        return {"cis_confirmed": False, "skipped_low_vaf": True, "cis_contacts": cis, "trans_contacts": trans, "ratio": 0.0}
    denom = max(float(expected_cis_bg), 0.1)
    ratio = round(cis / denom, 2)
    confirmed = bool(cis >= min_cis and ratio >= min_ratio and cis > trans)
    return {
        "cis_confirmed": confirmed,
        "skipped_low_vaf": False,
        "cis_contacts": cis,
        "trans_contacts": trans,
        "ratio": ratio,
    }


def _find_large_insertions(rec, min_insert_bp, min_flank_bp):
    """Finds uninterrupted single-read `host-insert-host` events encoded as large CIGAR `I` ops."""
    ops = rec.cigartuples or ()
    ref_pos = rec.reference_start
    q_pos = 0
    events = []
    q_len = len(rec.query_sequence or "")
    for op, length in ops:
        if op == 1 and length >= min_insert_bp:
            left_flank = q_pos
            right_flank = q_len - (q_pos + length)
            if left_flank >= min_flank_bp and right_flank >= min_flank_bp:
                events.append((ref_pos + 1, q_pos, q_pos + length, length))
        if op in (0, 7, 8, 2, 3):
            ref_pos += length
        if op in (0, 7, 8, 1, 4):
            q_pos += length
    return events


def call_insertions_from_bam(
    bam_path,
    min_insert_bp=50,
    min_flank_bp=200,
    min_mapq=20,
    min_q=20.0,
    cpg_islands=None,
    hic_map=None,
    sample="longread",
    max_long_reads=10,
    cluster_gap=200,
):
    """Scans an aligned HiFi/ONT BAM for uninterrupted `host-insert-host` reads and 5mC CpG concordance."""
    import pysam

    raw_events = defaultdict(list)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary or rec.mapping_quality < min_mapq:
                continue
            seq = rec.query_sequence
            if not seq:
                continue
            mean_q = _mean_phred(rec)
            mm, ml, dx = _extract_tags(rec)
            if not dx and mean_q is not None and mean_q < min_q:
                continue
            events = _find_large_insertions(rec, min_insert_bp, min_flank_bp)
            if not events:
                continue
            cpg_hits = extract_5mc_cpg_positions(seq, mm, ml, is_reverse=rec.is_reverse, prob_threshold=None)
            cpg_bins = encode_cpg_bins(cpg_hits, len(seq), n_bins=32)
            strand = "-" if rec.is_reverse else "+"
            for ref_1, ins_q0, ins_q1, ins_len in events:
                host_probs = [p for pos, p in cpg_hits if all(pos < q0 or pos >= q1 for _, q0, q1, _ in events)]
                ins_probs = [p for pos, p in cpg_hits if ins_q0 <= pos < ins_q1]
                cgi_masked = _overlaps_cgi(rec.reference_name, max(0, ref_1 - 500), ref_1 + 500, cpg_islands) or is_cpg_island(seq[max(0, ins_q0 - 250):ins_q1 + 250])
                raw_events[rec.reference_name].append({
                    "name": rec.query_name,
                    "chr": rec.reference_name,
                    "pos": ref_1,
                    "read_len": len(seq),
                    "strand": strand,
                    "dx": dx,
                    "ins_q0": ins_q0,
                    "ins_q1": ins_q1,
                    "ins_len": ins_len,
                    "host_probs": host_probs,
                    "ins_probs": ins_probs,
                    "cgi_masked": cgi_masked,
                    "cpg_bins": cpg_bins,
                })

    clusters = []
    for chrom in sorted(raw_events):
        evs = sorted(raw_events[chrom], key=lambda it: it["pos"])
        run = [evs[0]]
        for ev in evs[1:] + [None]:
            if ev is not None and ev["pos"] - run[-1]["pos"] <= cluster_gap:
                run.append(ev)
                continue
            clusters.append((chrom, run))
            run = [ev] if ev is not None else []

    calls = []
    by_transfer = {}
    regions = []
    for chrom, items in clusters:
        mid_pos = sorted(it["pos"] for it in items)[len(items) // 2]
        n_duplex = sum(it["dx"] for it in items)
        n_simplex_q20 = len(items) - n_duplex
        all_host = [p for it in items for p in it["host_probs"]]
        all_ins = [p for it in items for p in it["ins_probs"]]
        cgi_masked = any(it["cgi_masked"] for it in items)
        n_cpg = len(all_host) + len(all_ins)
        host_pct = round(100.0 * sum(all_host) / len(all_host), 1) if all_host else None
        ins_pct = round(100.0 * sum(all_ins) / len(all_ins), 1) if all_ins else None
        if cgi_masked or not all_host or not all_ins:
            meth_ok = None
        else:
            meth_ok = abs(host_pct - ins_pct) <= 25.0
        meth = {
            "n_span": len(items),
            "n_simplex_q20": n_simplex_q20,
            "n_duplex": n_duplex,
            "host_pct": host_pct,
            "ins_pct": ins_pct,
            "n_cpg": n_cpg,
            "ok": meth_ok,
            "cgi_masked": cgi_masked,
        }
        # Locked compact long_reads tuple: [name, read_len, hL, donor_span, hR, dx, cpg_bins]
        long_reads = [
            [
                it["name"],
                it["read_len"],
                [0, it["ins_q0"], it["strand"]],
                [it["ins_q0"], it["ins_q1"], it["strand"], 0],
                [it["ins_q1"], it["read_len"], it["strand"]],
                it["dx"],
                it["cpg_bins"],
            ]
            for it in items[:max_long_reads]
        ]
        key = f"{chrom}:{mid_pos}"
        entry = {"sample": sample, "chr": chrom, "pos": mid_pos, "meth": meth, "long_reads": long_reads}
        if hic_map and key in hic_map:
            entry["hic"] = score_hic_cis_support(**hic_map[key])
        calls.append(entry)
        by_transfer[key] = {"meth": meth, "long_reads": long_reads, **({"hic": entry["hic"]} if "hic" in entry else {})}
        regions.append([chrom, max(1, mid_pos - 500), mid_pos + 500])
    return {"sample": sample, "calls": calls, "by_transfer": by_transfer, "regions": regions}


def slice_roi_bam(in_bam, out_bam, regions, pad=5000):
    """Extracts only candidate ROI windows into a compact sorted/indexed BAM for `D:\\wallaby_archive`."""
    import pysam

    out_path = Path(out_bam)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with pysam.AlignmentFile(str(in_bam), "rb") as src:
        with pysam.AlignmentFile(str(out_path), "wb", template=src) as dst:
            for chrom, start, end in regions:
                if chrom not in src.references:
                    continue
                s0 = max(0, int(start) - pad)
                e0 = min(src.get_reference_length(chrom), int(end) + pad)
                for rec in src.fetch(chrom, s0, e0):
                    rk = (rec.query_name, rec.reference_start, rec.flag)
                    if rk in seen:
                        continue
                    seen.add(rk)
                    dst.write(rec)
    sorted_tmp = out_path.with_suffix(".sorted.bam")
    pysam.sort("-o", str(sorted_tmp), str(out_path))
    sorted_tmp.replace(out_path)
    pysam.index(str(out_path))
    return out_path
