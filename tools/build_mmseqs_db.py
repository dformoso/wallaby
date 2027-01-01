"""Builds the multi-kingdom nucleotide MMseqs2 target DB (`data/mmseqs2_db/wallaby_nt`).

Combines:
  * NCBI RefSeq Viral (`viral.1.1.genomic.fna.gz`, human-masked via `bwa mem` against hg38 and cached
    at `sources/viral.1.1.human_masked.fna.gz`) -> `VIRAL|<acc>`, with HERV records redirected to `HUMAN_SELF|<acc>`
  * `data/ref_genomes/screen_v3/donors.fa` (preferred; fallback `donors.unmasked.fa`) -> `V3|<id>`
  * `data/ref_genomes/screen_v4_addon/donors.fa` (preferred; fallback `donors.unmasked.fa`) -> `V4ADDON|<id>`
  * `data/ref_genomes/sentinel/sentinel_markers.fa` -> `SENTINEL_<bucket>|<acc>`
  * `chrM` from `data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` -> `HUMAN_SELF|chrM`
  * Up to 3 clean RepeatMasker exemplars per subfamily from `data/annotation/hg38.rmsk.te.bed.gz`
    -> `HUMAN_SELF|rmsk|<subfamily>#<idx>`

Builds the MMseqs2 nucleotide DB via Docker (`wallaby-mmseqs2:local createdb --dbtype 2`)
and deletes the intermediate combined FASTA while keeping the cached RefSeq viral tarballs.
"""
import argparse
import gzip
import heapq
import json
import re
import subprocess
import sys
import threading
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VIRAL_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.1.genomic.fna.gz"
HERV_RE = re.compile(r"human endogenous retrovirus|\bHERV\b|endogenous retrovirus.*human", re.IGNORECASE)
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
SAFE_NAME_RE = re.compile(r"[^A-Za-z0-9_.:-]+")
DEFAULT_HUMAN_REF = "/work/indexes/hg38-977b85a30d/hg38.analysisSet.noEBV.fa"
WATCH_ACCESSIONS = ("NC_032111.1", "NC_055235.1", "NC_022518.1", "NC_021858.1", "NC_055561.1", "NC_071046.1", "NC_025471.1")
WATCH_DFAM = ("DF000003087", "DF003450210", "DF007624959", "DF003894085", "DF000003871", "DF000003855")


def is_herv_header(header_line):
    return bool(HERV_RE.search(header_line))


def select_donor_fasta(dir_path):
    """Prefer human-masked `donors.fa`, falling back to `donors.unmasked.fa`."""
    d = Path(dir_path)
    masked = d / "donors.fa"
    if masked.exists():
        return masked
    return d / "donors.unmasked.fa"


def iter_fasta(path, gz=False):
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if gz else (lambda p: open(p, encoding="utf-8", errors="replace"))
    header = None
    chunks = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                s = line.strip()
                if s:
                    chunks.append(s)
    if header is not None:
        yield header, "".join(chunks)


def _write_wrapped(out_fh, seq, width=80):
    for i in range(0, len(seq), width):
        out_fh.write(seq[i:i + width] + "\n")


def _copy_fasta_prefixed(src_path, out_fh, prefix, seen, gz=False, keep_only=None, herv_prefix=None):
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if gz else (lambda p: open(p, encoding="utf-8", errors="replace"))
    count = 0
    bases = 0
    herv_count = 0
    herv_bases = 0
    writing = False
    is_herv = False
    with opener(src_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
                token = header.split()[0]
                if keep_only is not None and token not in keep_only:
                    writing = False
                    continue
                is_herv = bool(herv_prefix and is_herv_header(header))
                use_prefix = herv_prefix if is_herv else prefix
                new_id = token if (not use_prefix or token.startswith(use_prefix)) else f"{use_prefix}{token}"
                if new_id in seen:
                    writing = False
                    continue
                seen.add(new_id)
                out_fh.write(f">{new_id}\n")
                count += 1
                if is_herv:
                    herv_count += 1
                writing = True
            elif writing:
                s = line.strip()
                if s:
                    out_fh.write(s + "\n")
                    bases += len(s)
                    if is_herv:
                        herv_bases += len(s)
    if herv_prefix:
        return count, bases, herv_count, herv_bases
    return count, bases


def iter_tiles(seq, tile_len=150, step=100, min_non_n=30):
    """Yield `(start_offset, tile_seq)` covering `seq` with `tile_len` windows every `step` bp."""
    n = len(seq)
    if n < min_non_n:
        return
    if n <= tile_len:
        if len(seq) - seq.count("N") - seq.count("n") >= min_non_n:
            yield 0, seq
        return
    starts = list(range(0, n - tile_len + 1, step))
    if starts[-1] + tile_len < n:
        starts.append(n - tile_len)
    for st in starts:
        tile = seq[st:st + tile_len]
        if len(tile) - tile.count("N") - tile.count("n") >= min_non_n:
            yield st, tile


def merge_intervals(intervals, max_len=None):
    if not intervals:
        return []
    clipped = []
    for st, en in intervals:
        s = max(0, st)
        e = min(max_len, en) if max_len is not None else en
        if e > s:
            clipped.append((s, e))
    if not clipped:
        return []
    clipped.sort()
    merged = [clipped[0]]
    for s, e in clipped[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def apply_mask(seq, intervals):
    """Replace intervals `[start, end)` in `seq` with `N`. Returns `(masked_seq, masked_bp)`."""
    merged = merge_intervals(intervals, max_len=len(seq))
    if not merged:
        return seq, 0
    buf = bytearray(seq.upper().encode("ascii", errors="replace"))
    masked_bp = 0
    for s, e in merged:
        buf[s:e] = b"N" * (e - s)
        masked_bp += e - s
    return buf.decode("ascii"), masked_bp


def parse_sam_tile_hits(sam_lines, pad_bp=25, min_aligned=30):
    """Parse `bwa mem` SAM stream for `<rec_idx>|<offset>` tiles into `{rec_idx: [(start, end), ...]}`."""
    hits = {}
    for line in sam_lines:
        if not line or line[0] == "@":
            continue
        parts = line.split("\t", 6)
        if len(parts) < 6:
            continue
        qname, flag_s, cigar = parts[0], parts[1], parts[5]
        if cigar == "*":
            continue
        try:
            flag = int(flag_s)
        except ValueError:
            continue
        if flag & 4:
            continue
        ops = [(int(length), op) for length, op in CIGAR_RE.findall(cigar)]
        if not ops:
            continue
        q_aligned = sum(n for n, op in ops if op in ("M", "I", "=", "X"))
        if q_aligned < min_aligned:
            continue
        lead_clip = 0
        for n, op in ops:
            if op in ("S", "H"):
                lead_clip += n
            else:
                break
        trail_clip = 0
        for n, op in reversed(ops):
            if op in ("S", "H"):
                trail_clip += n
            else:
                break
        q_start = trail_clip if (flag & 16) else lead_clip
        q_end = q_start + q_aligned
        try:
            rec_s, off_s = qname.split("|", 1)
            rec_idx = int(rec_s)
            offset = int(off_s)
        except ValueError:
            continue
        s = max(0, offset + q_start - pad_bp)
        e = offset + q_end + pad_bp
        hits.setdefault(rec_idx, []).append((s, e))
    return hits


def mask_fasta_against_human(
    src_fa,
    masked_gz,
    human_ref,
    threads=16,
    pad_bp=25,
    min_score=30,
    max_masked_frac=0.50,
    tile_len=150,
    step=100,
    force=False,
    gz=True,
    herv_redirect=True,
    label="viral RefSeq",
    watch_accessions=WATCH_ACCESSIONS,
):
    """Stream-tile `src_fa` into `bwa mem` vs `human_ref`, mask hits, drop `>max_masked_frac`, cache gzip."""
    src_fa = Path(src_fa)
    masked_gz = Path(masked_gz)
    stats_path = masked_gz.with_suffix("").with_suffix(".stats.json")
    if not force and masked_gz.exists() and stats_path.exists() and masked_gz.stat().st_size > 100_000:
        print(f"Using cached masked {label} FASTA {masked_gz} ({masked_gz.stat().st_size:,} bytes)", flush=True)
        return json.loads(stats_path.read_text(encoding="utf-8"))

    cmd = ["bwa", "mem", "-t", str(threads), "-T", str(min_score), str(human_ref), "-"]
    print(f"Masking {label} against {human_ref} ({' '.join(cmd)}) ...", flush=True)
    proc = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1 << 20,
    )

    feed_state = {"tiles": 0, "error": None}
    stderr_tail = []

    def feed_tiles():
        try:
            for rec_idx, (header, seq) in enumerate(iter_fasta(src_fa, gz=gz)):
                if herv_redirect and is_herv_header(header):
                    continue
                upper = seq.upper()
                for offset, tile in iter_tiles(upper, tile_len=tile_len, step=step, min_non_n=min_score):
                    proc.stdin.write(f">{rec_idx}|{offset}\n{tile}\n")
                    feed_state["tiles"] += 1
        except BaseException as exc:  # propagate cleanly after closing stdin
            feed_state["error"] = exc
        finally:
            try:
                proc.stdin.close()
            except OSError:
                pass

    def drain_stderr():
        for line in proc.stderr:
            if len(stderr_tail) >= 30:
                stderr_tail.pop(0)
            stderr_tail.append(line.rstrip())

    t_in = threading.Thread(target=feed_tiles, daemon=True)
    t_err = threading.Thread(target=drain_stderr, daemon=True)
    t_in.start()
    t_err.start()
    hits = parse_sam_tile_hits(proc.stdout, pad_bp=pad_bp, min_aligned=min_score)
    proc.stdout.close()
    t_in.join()
    t_err.join()
    rc = proc.wait()
    if feed_state["error"] is not None:
        raise RuntimeError(f"Error feeding {label} tiles to bwa mem: {feed_state['error']}")
    if rc != 0:
        raise RuntimeError(f"bwa mem failed (exit {rc}): {' | '.join(stderr_tail[-10:])}")

    masked_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp_gz = masked_gz.with_suffix(masked_gz.suffix + ".tmp")
    kept = 0
    masked_records = 0
    dropped = 0
    herv_kept = 0
    total_masked_bp = 0
    watch = {}
    top_masked = []

    with gzip.open(tmp_gz, "wt", encoding="utf-8", newline="\n", compresslevel=5) as out_fh:
        for rec_idx, (header, seq) in enumerate(iter_fasta(src_fa, gz=gz)):
            acc = header.split()[0]
            seq_len = len(seq)
            if herv_redirect and is_herv_header(header):
                out_fh.write(f">{header}\n")
                _write_wrapped(out_fh, seq.upper())
                herv_kept += 1
                if acc in watch_accessions:
                    watch[acc] = {"action": "herv_redirected", "length": seq_len, "masked_bp": 0, "masked_frac": 0.0}
                continue
            rec_hits = hits.get(rec_idx)
            if rec_hits:
                masked_seq, masked_bp = apply_mask(seq, rec_hits)
                masked_frac = (masked_bp / seq_len) if seq_len else 0.0
            else:
                masked_seq, masked_bp, masked_frac = seq.upper(), 0, 0.0
            if masked_frac > max_masked_frac:
                dropped += 1
                action = "dropped"
            else:
                out_fh.write(f">{header}\n")
                _write_wrapped(out_fh, masked_seq)
                kept += 1
                if masked_bp > 0:
                    masked_records += 1
                    total_masked_bp += masked_bp
                action = "masked" if masked_bp > 0 else "kept"
            if acc in watch_accessions:
                watch[acc] = {
                    "action": action,
                    "length": seq_len,
                    "masked_bp": masked_bp,
                    "masked_frac": round(masked_frac, 4),
                    "intervals": len(merge_intervals(rec_hits or [], max_len=seq_len)),
                }
            if masked_bp > 0:
                entry = (masked_bp, masked_frac, acc, action, seq_len)
                if len(top_masked) < 15:
                    heapq.heappush(top_masked, entry)
                elif entry > top_masked[0]:
                    heapq.heapreplace(top_masked, entry)

    tmp_gz.replace(masked_gz)
    stats = {
        "human_ref": str(human_ref),
        "threads": threads,
        "pad_bp": pad_bp,
        "min_score": min_score,
        "max_masked_frac": max_masked_frac,
        "tiles_searched": feed_state["tiles"],
        "records_with_hits": len(hits),
        "records_kept": kept,
        "records_masked": masked_records,
        "records_dropped": dropped,
        "herv_preserved_for_human_self": herv_kept,
        "total_masked_bp": total_masked_bp,
        "watched_accessions": watch,
        "top_masked": [
            {"accession": acc, "action": act, "length": length, "masked_bp": mbp, "masked_frac": round(mfrac, 4)}
            for mbp, mfrac, acc, act, length in sorted(top_masked, reverse=True)
        ],
    }
    stats_path.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(
        f"Masked {label}: {kept:,} kept ({masked_records:,} masked, {total_masked_bp:,} bp -> N), "
        f"{dropped:,} dropped (>{max_masked_frac:.0%}), {herv_kept:,} HERV preserved -> {masked_gz}",
        flush=True,
    )
    return stats


def mask_viral_against_human(*args, **kwargs):
    """Backwards-compatible alias for `mask_fasta_against_human`."""
    return mask_fasta_against_human(*args, **kwargs)


def mask_low_complexity_sdust(
    combined_fa,
    out_fa,
    skip_prefixes=("HUMAN_SELF|",),
    window=64,
    threshold=20,
    max_masked_frac=0.80,
    min_non_n=50,
):
    """Masks low-complexity intervals in non-`skip_prefixes` records using C-speed `sdust`."""
    import shutil
    import tempfile

    sdust_bin = shutil.which("sdust")
    if sdust_bin is None:
        return {"skipped": True, "reason": "sdust not found on PATH"}
    combined_fa = Path(combined_fa)
    out_fa = Path(out_fa)
    checked = masked_records = dropped = total_masked_bp = 0
    with tempfile.TemporaryDirectory(prefix="wallaby-sdust-") as td:
        nonhuman_fa = Path(td) / "nonhuman.fa"
        with open(nonhuman_fa, "w", encoding="utf-8", newline="\n") as nh_fh:
            for header, seq in iter_fasta(combined_fa, gz=False):
                rec_id = header.split()[0]
                if rec_id.startswith(skip_prefixes):
                    continue
                nh_fh.write(f">{rec_id}\n{seq}\n")
                checked += 1
        print(f"Running sdust -w {window} -t {threshold} on {checked:,} non-human target records ...", flush=True)
        intervals = {}
        proc = subprocess.Popen(
            [sdust_bin, "-w", str(window), "-t", str(threshold), str(nonhuman_fa)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        for line in proc.stdout:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            try:
                intervals.setdefault(parts[0], []).append((int(parts[1]), int(parts[2])))
            except ValueError:
                continue
        err = proc.stderr.read()
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"sdust failed (exit {rc}): {err[-400:]}")
    tmp_out = out_fa.with_suffix(out_fa.suffix + ".tmp")
    with open(tmp_out, "w", encoding="utf-8", newline="\n") as out_fh:
        for header, seq in iter_fasta(combined_fa, gz=False):
            rec_id = header.split()[0]
            if rec_id.startswith(skip_prefixes):
                out_fh.write(f">{rec_id}\n")
                _write_wrapped(out_fh, seq)
                continue
            ivs = intervals.get(rec_id)
            if ivs:
                new_seq, mbp = apply_mask(seq, ivs)
                if mbp > 0:
                    masked_records += 1
                    total_masked_bp += mbp
            else:
                new_seq = seq.upper()
            n_cnt = new_seq.count("N")
            non_n = len(new_seq) - n_cnt
            if non_n < min_non_n or (len(new_seq) > 0 and (n_cnt / len(new_seq)) > max_masked_frac):
                dropped += 1
                continue
            out_fh.write(f">{rec_id}\n")
            _write_wrapped(out_fh, new_seq)
    tmp_out.replace(out_fa)
    stats = {
        "window": window,
        "threshold": threshold,
        "max_masked_frac": max_masked_frac,
        "min_non_n": min_non_n,
        "records_checked": checked,
        "records_masked": masked_records,
        "records_dropped": dropped,
        "total_masked_bp": total_masked_bp,
    }
    print(
        f"SDUST low-complexity masking: {masked_records:,}/{checked:,} records masked "
        f"({total_masked_bp:,} bp -> N), {dropped:,} dropped",
        flush=True,
    )
    return stats


def extract_rmsk_exemplars(rmsk_bed, fasta_path, out_fh, seen, max_per_subfamily=3, min_len=100, max_len=6000, max_n_frac=0.05):
    """Write up to `max_per_subfamily` longest clean RepeatMasker exemplars/subfamily as `HUMAN_SELF|rmsk|<subfamily>#<idx>`."""
    rmsk_bed = Path(rmsk_bed)
    fasta_path = Path(fasta_path)
    if not rmsk_bed.exists():
        return {"records": 0, "bases": 0, "subfamilies": 0, "skipped_reason": f"missing rmsk BED: {rmsk_bed}"}
    if not fasta_path.exists():
        return {"records": 0, "bases": 0, "subfamilies": 0, "skipped_reason": f"missing human ref: {fasta_path}"}
    try:
        import pysam
    except ImportError:
        return {"records": 0, "bases": 0, "subfamilies": 0, "skipped_reason": "pysam unavailable"}

    pool_per_sub = max(max_per_subfamily * 4, 12)
    candidates = {}
    with pysam.FastaFile(str(fasta_path)) as fa:
        ref_lengths = dict(zip(fa.references, fa.lengths))
        opener = gzip.open if rmsk_bed.suffix == ".gz" else open
        with opener(rmsk_bed, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                chrom = parts[0]
                ref_len = ref_lengths.get(chrom)
                if ref_len is None:
                    continue
                try:
                    start = max(0, int(parts[1]))
                    end = min(ref_len, int(parts[2]))
                except ValueError:
                    continue
                length = end - start
                if length < min_len or length > max_len:
                    continue
                name = parts[3].strip()
                if not name:
                    continue
                heap = candidates.setdefault(name, [])
                item = (length, chrom, start, end)
                if len(heap) < pool_per_sub:
                    heapq.heappush(heap, item)
                elif length > heap[0][0]:
                    heapq.heapreplace(heap, item)

        records = 0
        bases = 0
        subfamilies_written = 0
        for name in sorted(candidates):
            sanitized = SAFE_NAME_RE.sub("_", name).strip("_") or "repeat"
            picked = 0
            for _length, chrom, start, end in sorted(candidates[name], reverse=True):
                seq = fa.fetch(chrom, start, end).upper()
                if not seq or (seq.count("N") / len(seq)) >= max_n_frac:
                    continue
                picked += 1
                rec_id = f"HUMAN_SELF|rmsk|{sanitized}#{picked}"
                if rec_id in seen:
                    continue
                seen.add(rec_id)
                out_fh.write(f">{rec_id}\n")
                _write_wrapped(out_fh, seq)
                records += 1
                bases += len(seq)
                if picked >= max_per_subfamily:
                    break
            if picked:
                subfamilies_written += 1

    return {"records": records, "bases": bases, "subfamilies": subfamilies_written, "max_per_subfamily": max_per_subfamily}


def download_viral(dest):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000_000:
        print(f"Using cached {dest} ({dest.stat().st_size:,} bytes)", flush=True)
        return dest
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    print(f"Downloading {VIRAL_URL} -> {dest} ...", flush=True)
    req = urllib.request.Request(VIRAL_URL, headers={"User-Agent": "wallaby/2026.12"})
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)
    print(f"Downloaded {dest.stat().st_size:,} bytes", flush=True)
    return dest


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_mmseqs_db")
    parser.add_argument("--out-dir", default="data/mmseqs2_db")
    parser.add_argument("--image", default="wallaby-mmseqs2:local")
    parser.add_argument("--human-ref", default=DEFAULT_HUMAN_REF)
    parser.add_argument("--rmsk-bed", default="data/annotation/hg38.rmsk.te.bed.gz")
    parser.add_argument("--mask-threads", type=int, default=16)
    parser.add_argument("--pad-bp", type=int, default=25)
    parser.add_argument("--min-score", type=int, default=30)
    parser.add_argument("--max-masked-frac", type=float, default=0.50)
    parser.add_argument("--skip-mask", action="store_true", help="skip bwa mem human masking of viral RefSeq")
    parser.add_argument("--force-mask", action="store_true", help="rebuild cached viral.1.1.human_masked.fna.gz")
    parser.add_argument("--skip-docker", action="store_true", help="only write combined wallaby_nt.fna")
    parser.add_argument("--local-createdb", action="store_true", help="run `mmseqs createdb` directly in current environment")
    parser.add_argument("--skip-sdust", action="store_true", help="skip sdust low-complexity masking of non-human targets")
    parser.add_argument("--sdust-threshold", type=int, default=20)
    parser.add_argument("--db-name", default="wallaby_nt", help="Output MMseqs2 DB base name")
    parser.add_argument("--use-v5", action="store_true", help="Build wallaby_nt_v2 from screen_v5 + sentinel_v2 + full Dfam + human firewall")
    parser.add_argument("--keep-fna", action="store_true", help="keep intermediate fasta after createdb")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    viral_raw_gz = download_viral(out_dir / "sources" / "viral.1.1.genomic.fna.gz")

    mask_stats = None
    dfam_mask_stats = None
    viral_input_gz = viral_raw_gz
    if not args.skip_mask:
        human_ref_p = Path(args.human_ref)
        if not human_ref_p.exists():
            raise SystemExit(f"Human reference for viral masking not found: {human_ref_p} (pass --human-ref or --skip-mask)")
        masked_gz = out_dir / "sources" / "viral.1.1.human_masked.fna.gz"
        mask_stats = mask_fasta_against_human(
            viral_raw_gz,
            masked_gz,
            human_ref_p,
            threads=args.mask_threads,
            pad_bp=args.pad_bp,
            min_score=args.min_score,
            max_masked_frac=args.max_masked_frac,
            force=args.force_mask,
            gz=True,
            herv_redirect=True,
            label="viral RefSeq",
            watch_accessions=WATCH_ACCESSIONS,
        )
        viral_input_gz = masked_gz

    db_name = args.db_name
    if args.use_v5 and db_name == "wallaby_nt":
        db_name = "wallaby_nt_v2"
    v5_fa = ROOT / "data/ref_genomes/screen_v5/donors.fa"
    sent_v2_fa = ROOT / "data/ref_genomes/sentinel_v2/sentinel_markers.fa"
    dfam_all_fa = ROOT / "data/ref_genomes/screen_v5/sources/dfam_nonhuman_all.fa"
    dfam_input_fa = dfam_all_fa
    dfam_input_gz = False
    if args.use_v5 and dfam_all_fa.exists() and not args.skip_mask:
        dfam_masked_gz = out_dir / "sources" / "dfam_nonhuman_all.human_masked.fna.gz"
        dfam_mask_stats = mask_fasta_against_human(
            dfam_all_fa,
            dfam_masked_gz,
            Path(args.human_ref),
            threads=args.mask_threads,
            pad_bp=args.pad_bp,
            min_score=args.min_score,
            max_masked_frac=args.max_masked_frac,
            force=args.force_mask,
            gz=False,
            herv_redirect=False,
            label="dfam_nonhuman_all",
            watch_accessions=WATCH_DFAM,
        )
        dfam_input_fa = dfam_masked_gz
        dfam_input_gz = True
    dfam_hum_fa = ROOT / "data/ref_genomes/screen_v5/sources/dfam_human.fa"
    gencode_cds_fa = ROOT / "data/ref_genomes/screen_v5/sources/gencode_cds.fa"
    v3_fa = select_donor_fasta(ROOT / "data/ref_genomes/screen_v3")
    v4_fa = select_donor_fasta(ROOT / "data/ref_genomes/screen_v4_addon")
    sent_fa = sent_v2_fa if (args.use_v5 and sent_v2_fa.exists()) else ROOT / "data/ref_genomes/sentinel/sentinel_markers.fa"
    human_gz = ROOT / "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz"
    req_list = [v5_fa, sent_fa, human_gz] if args.use_v5 else [v3_fa, v4_fa, sent_fa, human_gz]
    for req_p in req_list:
        if not req_p.exists():
            raise SystemExit(f"Required input missing: {req_p}")

    combined = out_dir / f"{db_name}.fna"
    seen = set()
    stats = {}
    with open(combined, "w", encoding="utf-8", newline="\n") as out_fh:
        v_rec, v_bp, h_rec, h_bp = _copy_fasta_prefixed(
            viral_input_gz, out_fh, "VIRAL|", seen, gz=True, herv_prefix="HUMAN_SELF|"
        )
        stats["viral_refseq"] = {"records": v_rec - h_rec, "bases": v_bp - h_bp, "file": viral_input_gz.name}
        stats["viral_herv_to_human_self"] = {"records": h_rec, "bases": h_bp}
        if args.use_v5:
            stats["screen_v5"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(v5_fa, out_fh, "V5|", seen)))
            stats["screen_v5"]["file"] = v5_fa.name
            if dfam_input_fa.exists():
                stats["dfam_nonhuman_all"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(dfam_input_fa, out_fh, "DFAM_EUK|", seen, gz=dfam_input_gz)))
                stats["dfam_nonhuman_all"]["file"] = dfam_input_fa.name
            if dfam_hum_fa.exists():
                stats["human_dfam_firewall"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(dfam_hum_fa, out_fh, "HUMAN_SELF|", seen)))
            if gencode_cds_fa.exists():
                stats["human_gencode_cds"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(gencode_cds_fa, out_fh, "HUMAN_SELF|", seen)))
        else:
            stats["screen_v3"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(v3_fa, out_fh, "V3|", seen)))
            stats["screen_v3"]["file"] = v3_fa.name
            stats["screen_v4_addon"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(v4_fa, out_fh, "V4ADDON|", seen)))
            stats["screen_v4_addon"]["file"] = v4_fa.name
        stats["sentinel"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(sent_fa, out_fh, "", seen)))
        stats["human_chrM"] = dict(zip(("records", "bases"), _copy_fasta_prefixed(human_gz, out_fh, "HUMAN_SELF|", seen, gz=True, keep_only={"chrM", "chrUn_GL000220v1", "chr22_KI270733v1_random", "chrUn_KI270744v1"})))
        rmsk_bed_p = Path(args.rmsk_bed)
        if not rmsk_bed_p.is_absolute():
            rmsk_bed_p = ROOT / rmsk_bed_p
        stats["human_rmsk_exemplars"] = extract_rmsk_exemplars(rmsk_bed_p, args.human_ref, out_fh, seen)

    lc_stats = {"skipped": True}
    if not args.skip_sdust:
        lc_stats = mask_low_complexity_sdust(combined, combined, threshold=args.sdust_threshold)

    total_rec = sum(v["records"] for v in stats.values())
    total_bp = sum(v["bases"] for v in stats.values())
    summary = {
        "db": str(out_dir / db_name),
        "total_records": total_rec,
        "total_bases": total_bp,
        "human_masking": mask_stats if mask_stats is not None else {"skipped": True},
        "dfam_human_masking": dfam_mask_stats if dfam_mask_stats is not None else {"skipped": True},
        "low_complexity_masking": lc_stats,
        "sources": stats,
    }
    (out_dir / f"{db_name}.summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Combined FASTA: {total_rec:,} records, {total_bp:,} bases -> {combined} ({combined.stat().st_size:,} bytes)", flush=True)

    if args.skip_docker:
        return 0

    if args.local_createdb:
        cmd = ["mmseqs", "createdb", str(combined), str(out_dir / db_name), "--dbtype", "2"]
    else:
        mount = f"{out_dir.as_posix()}:/db"
        cmd = ["docker", "run", "--rm", "-v", mount, args.image, "createdb", f"/db/{db_name}.fna", f"/db/{db_name}", "--dbtype", "2"]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    if not args.keep_fna:
        combined.unlink(missing_ok=True)
    print(f"Built MMseqs2 nucleotide DB at {out_dir / db_name}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
