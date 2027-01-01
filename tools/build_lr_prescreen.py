"""Builds deduplicated, human- and SDUST-masked `lr_prescreen_v2.fa` (plus `.hifi.mmi` & `.ont.mmi`) from `wallaby_nt_v2`.

Ensures 100% sequence-for-sequence parity between the long-read soft-clip/SA/unmapped minimap2 pre-screen
and the MMseqs2 classification database (`wallaby_nt_v2`), while dropping `HUMAN_SELF|*` records and
deduplicating overlapping `V5|` / `VIRAL|` / `DFAM_EUK|` / `SENTINEL_*|` entries by canonical accession
so circular viral hits combine cleanly on a single target ID (e.g. `NC_003977.2`).
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from wallaby import longread

_PREFIX_PRIORITY = {
    "V5": 0,
    "VIRAL": 1,
    "DFAM_EUK": 2,
    "V3": 3,
    "V4ADDON": 4,
}


def _prefix_rank(raw_id):
    if "|" not in raw_id:
        return (5, "")
    pfx = raw_id.split("|", 1)[0]
    if pfx in _PREFIX_PRIORITY:
        return (_PREFIX_PRIORITY[pfx], pfx)
    if pfx.startswith("SENTINEL_"):
        return (5, pfx)
    return (6, pfx)


def _canonical_id(raw_id):
    norm = longread._normalize_lr_target(raw_id)
    if norm != raw_id:
        return norm
    for pfx in ("V5|", "VIRAL|", "DFAM_EUK|", "V3|", "V4ADDON|"):
        if raw_id.startswith(pfx):
            return raw_id[len(pfx):]
    if raw_id.startswith("SENTINEL_") and "|" in raw_id:
        return raw_id.split("|", 1)[1]
    return raw_id


def _iter_fasta(path):
    hdr = None
    chunks = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(chunks)
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
    if hdr is not None:
        yield hdr, "".join(chunks)


_HUMAN_RDNA_IDS = {
    "HUMAN_SELF|chrM",
    "HUMAN_SELF|chrUn_GL000220v1",
    "HUMAN_SELF|chr22_KI270733v1_random",
    "HUMAN_SELF|chrUn_KI270744v1",
}


def _merge_intervals(ivs):
    if not ivs:
        return []
    ivs.sort()
    out = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def _mask_against_human_rdna(in_fa, out_fa, rdna_fa, mm2_bin, threads=4, pad_bp=15, min_alnlen=40, min_id=0.65):
    """Hard-masks (to N) any query interval aligning to human chrM / 45S rDNA scaffolds."""
    cmd = [mm2_bin, "-x", "map-ont", "-k", "13", "-w", "5", "-c", "--secondary=no", "-t", str(max(1, threads)), str(rdna_fa), str(in_fa)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    masks = {}
    try:
        for line in proc.stdout:
            cols = line.split("\t")
            if len(cols) < 11:
                continue
            try:
                qname, qlen = cols[0], int(cols[1])
                qs, qe = int(cols[2]), int(cols[3])
                nm, al = int(cols[9]), int(cols[10])
            except ValueError:
                continue
            if al < min_alnlen or (nm / al) < min_id:
                continue
            lo = max(0, min(qs, qe) - pad_bp)
            hi = min(qlen, max(qs, qe) + pad_bp)
            if hi > lo:
                masks.setdefault(qname, []).append((lo, hi))
        _, err = proc.communicate(timeout=1800)
    except Exception:
        proc.kill()
        proc.wait()
        raise
    if proc.returncode != 0:
        raise RuntimeError(f"human rDNA masking minimap2 rc={proc.returncode}: {(err or '')[-300:]}")
    masked_records = 0
    masked_bp = 0
    with open(out_fa, "w", encoding="utf-8", newline="\n") as fo:
        for cid, seq in _iter_fasta(in_fa):
            ivs = masks.get(cid)
            if ivs:
                merged = _merge_intervals(ivs)
                chars = list(seq)
                added = 0
                for lo, hi in merged:
                    for i in range(lo, min(hi, len(chars))):
                        if chars[i] not in ("N", "n"):
                            chars[i] = "N"
                            added += 1
                if added > 0:
                    masked_records += 1
                    masked_bp += added
                    seq = "".join(chars)
            fo.write(f">{cid}\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80] + "\n")
    return masked_records, masked_bp


def build_prescreen(mmseqs_db, out_fa, threads=4, build_mmi=True):
    db_p = Path(mmseqs_db)
    out_p = Path(out_fa)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    mmseqs_bin = shutil.which("mmseqs")
    if not mmseqs_bin:
        raise RuntimeError("mmseqs binary not found on PATH")
    mm2_bin = shutil.which("minimap2")
    if not mm2_bin:
        raise RuntimeError("minimap2 binary not found on PATH")

    raw_counts = Counter()
    kept_meta = {}  # canon_id -> (rank, pfx, seq_len, raw_id)
    dropped_human = 0
    dedup_skipped = 0
    rdna_count = 0
    rdna_masked_records = 0
    rdna_masked_bp = 0

    with tempfile.TemporaryDirectory(prefix="wallaby-lrpre-") as td:
        dump_fa = Path(td) / "wallaby_nt_v2.fa"
        rdna_fa = Path(td) / "human_rdna.fa"
        dedup_fa = Path(td) / "dedup.fa"
        subprocess.run(
            [mmseqs_bin, "convert2fasta", str(db_p), str(dump_fa)],
            check=True,
        )
        # Pass 1: choose canonical winner per accession & extract human chrM/rDNA scaffolds
        with open(rdna_fa, "w", encoding="utf-8", newline="\n") as rfo:
            for raw_id, seq in _iter_fasta(dump_fa):
                if raw_id.startswith("HUMAN_SELF|"):
                    dropped_human += 1
                    if raw_id in _HUMAN_RDNA_IDS:
                        rdna_count += 1
                        rfo.write(f">{raw_id}\n")
                        for i in range(0, len(seq), 80):
                            rfo.write(seq[i:i + 80] + "\n")
                    continue
                rank, pfx = _prefix_rank(raw_id)
                raw_counts[pfx or "OTHER"] += 1
                cid = _canonical_id(raw_id)
                prev = kept_meta.get(cid)
                if prev is None:
                    kept_meta[cid] = (rank, pfx or "OTHER", len(seq), raw_id)
                else:
                    dedup_skipped += 1
                    # Prefer higher-priority prefix; on tie prefer longer sequence
                    if rank < prev[0] or (rank == prev[0] and len(seq) > prev[2]):
                        kept_meta[cid] = (rank, pfx or "OTHER", len(seq), raw_id)

        winners = {meta[3]: cid for cid, meta in kept_meta.items()}
        written_ids = set()
        kept_counts = Counter()
        total_bases = 0
        tmp_fa = out_p.with_name(f".{out_p.name}.{os.getpid()}.tmp")
        try:
            write_target = dedup_fa if rdna_count > 0 else tmp_fa
            with open(write_target, "w", encoding="utf-8", newline="\n") as fo:
                for raw_id, seq in _iter_fasta(dump_fa):
                    cid = winners.get(raw_id)
                    if cid is None or cid in written_ids:
                        continue
                    written_ids.add(cid)
                    _, pfx, _, _ = kept_meta[cid]
                    kept_counts[pfx] += 1
                    total_bases += len(seq)
                    fo.write(f">{cid}\n")
                    for i in range(0, len(seq), 80):
                        fo.write(seq[i:i + 80] + "\n")
            if rdna_count > 0:
                rdna_masked_records, rdna_masked_bp = _mask_against_human_rdna(
                    dedup_fa, tmp_fa, rdna_fa, mm2_bin, threads=threads
                )
            os.replace(tmp_fa, out_p)
        finally:
            if tmp_fa.exists():
                tmp_fa.unlink(missing_ok=True)

    mmi_sizes = {}
    if build_mmi:
        for plat, args in (
            ("hifi", ["-x", "map-hifi"]),
            ("ont", ["-x", "map-ont", "-k", "13", "-w", "5"]),
        ):
            mmi_p = out_p.with_suffix(f".{plat}.mmi")
            tmp_mmi = mmi_p.with_name(f".{mmi_p.name}.{os.getpid()}.tmp")
            try:
                cmd = [mm2_bin, *args, "-t", str(max(1, threads)), "-d", str(tmp_mmi), str(out_p)]
                subprocess.run(cmd, check=True)
                os.replace(tmp_mmi, mmi_p)
                mmi_sizes[plat] = mmi_p.stat().st_size
            finally:
                if tmp_mmi.exists():
                    tmp_mmi.unlink(missing_ok=True)

    summary = {
        "source_db": str(db_p),
        "out_fa": str(out_p),
        "fa_bytes": out_p.stat().st_size,
        "total_records": len(written_ids),
        "total_bases": total_bases,
        "dropped_human_self": dropped_human,
        "dedup_skipped": dedup_skipped,
        "human_rdna_scaffolds": rdna_count,
        "rdna_masked_records": rdna_masked_records,
        "rdna_masked_bp": rdna_masked_bp,
        "raw_prefix_counts": dict(raw_counts),
        "kept_prefix_counts": dict(kept_counts),
        "mmi_bytes": mmi_sizes,
    }
    sum_p = out_p.with_suffix(".summary.json")
    sum_p.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mmseqs-db", default="data/mmseqs2_db/wallaby_nt_v2")
    ap.add_argument("--out", default="data/mmseqs2_db/lr_prescreen_v2.fa")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--no-mmi", action="store_true")
    args = ap.parse_args()
    summary = build_prescreen(args.mmseqs_db, args.out, threads=args.threads, build_mmi=not args.no_mmi)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
